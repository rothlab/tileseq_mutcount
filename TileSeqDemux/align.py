"""Running bowtie2 and reading what it writes: one alignment per read, joined to the reads as they stream past
(slices C and D of ticket 1.4).

    Alignment        where a mate aligned: its first position, the length of its sequence and the template it covers
    AlignmentStream  the SAM lines of one bowtie2 run, which answers "how did this read align?" read by read
    ReferenceIndex   the bowtie2 index of the template, built once for a run
    MateAligner      one bowtie2 process, aligning the reads of one mate, with the checks that make the join safe

bowtie2 is run with --reorder, so its records come in the order of the input reads, and with --no-unal, so reads that
did not align have no record. A read has therefore aligned exactly when the next record carries its name, and the join
needs no read IDs held in memory. The caller checks at the end that the stream was used up (`leftover`) and that its
count agrees with bowtie2's own summary.

bowtie2 gets the flags tileseq_mut uses (alignment.py): local alignment with gap penalties 12,1, R1 on the forward strand
only and R2 on the reverse strand only. --reorder keeps the output in input order and --no-unal leaves unaligned reads
out, which is what lets the join work without holding read IDs.

Standard library only; nothing here imports another module of the package.
"""
import os
import re
import subprocess
from typing import NamedTuple

REF_OPS = b"MDN=X"                                # CIGAR operations that use up template (reference) bases
CIGAR = re.compile(rb"(\d+)([MIDNSHP=X])")
BOWTIE2_FLAGS = ("--no-head", "--no-sq", "--no-unal", "--reorder", "--local", "--rdg", "12,1", "--rfg", "12,1")
STRAND_FLAGS = {1: ("--norc",), 2: ("--nofw",)}   # as in tileseq_mut, unless it is told to use both strands
SUMMARY_TOTAL = re.compile(r"(\d+) reads; of these:")
SUMMARY_ALIGNED = re.compile(r"(\d+) \([\d.]+%\) aligned (?:exactly 1 time|>1 times)")


class AlignerError(Exception):
    """bowtie2 or its index could not be run, or what it produced cannot be trusted. The message says why."""


class AlignmentFormatError(Exception):
    """A line of bowtie2's output cannot be read as an alignment."""


class Alignment(NamedTuple):
    position: int     # POS: the 1-based template position of the first aligned base
    length: int       # the length of SEQ, as in tileseq_mut's test of where a read ends
    span: int         # the template bases the alignment covers, from its CIGAR


def parse_sam_line(line):
    """The Alignment described by one SAM line (bytes)."""
    fields = line.split(b"\t", 10)
    try:
        span = sum(int(count) for count, operation in CIGAR.findall(fields[5]) if operation in REF_OPS)
        return Alignment(int(fields[3]), len(fields[9]), span)
    except (IndexError, ValueError):
        raise AlignmentFormatError(f"cannot read this SAM line: {line[:80]!r}") from None


class AlignmentStream:
    """The SAM lines of one bowtie2 run, taken one read at a time. `lines` is anything that yields lines as bytes,
    such as the stdout of the bowtie2 process or a list in a test."""

    def __init__(self, lines):
        self._lines = iter(lines)
        self._line = None
        self._name = None
        self.records_read = 0               # SAM lines seen so far, compared with bowtie2's summary at the end
        self.reads_aligned = 0              # reads that were given an alignment, compared with bowtie2's summary at the end
        self._advance()

    def _advance(self):
        self._line = next(self._lines, None)
        if self._line is None:
            self._name = None
            return
        self.records_read += 1
        tab = self._line.find(b"\t")
        if tab < 0:
            raise AlignmentFormatError(f"cannot read this SAM line: {self._line[:80]!r}")
        self._name = self._line[:tab]

    def take(self, read_id):
        """The Alignment of the read called `read_id`, or None if it did not align. Call it for every read in order."""
        if self._name != read_id:
            return None
        alignment = parse_sam_line(self._line)
        while self._name == read_id:        # any further lines for the same read are skipped
            self._advance()
        return alignment

    @property
    def leftover(self):
        """The first line that was never matched to a read, or None when the stream was used up. A line left over means
        the output was not in input order or the read names do not match."""
        return self._line



def aligner_version(executable="bowtie2"):
    """The first line of `bowtie2 --version`, such as "bowtie2-align-s version 2.5.1"."""
    try:
        completed = subprocess.run([executable, "--version"], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                   universal_newlines=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired) as error:
        raise AlignerError(f"cannot run {executable} --version: {getattr(error, 'strerror', None) or error}") from error
    lines = completed.stdout.splitlines()
    if completed.returncode or not lines:
        raise AlignerError(f"{executable} --version failed with exit code {completed.returncode}")
    return lines[0].strip()


class ReferenceIndex:
    """The bowtie2 index of the template, the sheet's Sequence. It is built once and every job of a run uses it."""
    NAME = "gene"

    def __init__(self, sequence, folder, builder="bowtie2-build"):
        self.sequence = sequence
        self.folder = folder
        self.builder = builder
        self.prefix = os.path.join(folder, self.NAME)

    def build(self):
        """Write the template as FASTA and index it. Returns the index prefix that bowtie2 takes with -x."""
        os.makedirs(self.folder, exist_ok=True)
        fasta = self.prefix + ".fasta"
        with open(fasta, "w") as handle:
            handle.write(f">{self.NAME}\n{self.sequence}\n")
        try:
            completed = subprocess.run([self.builder, "--quiet", "-f", fasta, self.prefix], stdout=subprocess.DEVNULL,
                                       stderr=subprocess.PIPE, universal_newlines=True)
        except OSError as error:
            raise AlignerError(f"cannot run {self.builder}: {error.strerror or error}") from error
        if completed.returncode:
            raise AlignerError(f"{self.builder} exited with code {completed.returncode}: {completed.stderr.strip()[:300]}")
        return self.prefix


class MateAligner:
    """One bowtie2 process, aligning the reads of one mate to the template. Use it as a context manager: leaving it
    stops the process if it is still running, so an error never leaves bowtie2 behind.

    start() launches bowtie2 and returns at once, and stream() gives the AlignmentStream of its output. Start both
    mates before reading either, so that they work side by side. When the pass is over, check() makes sure the join
    can be trusted: the stream was used up, bowtie2 exited cleanly, and its own summary agrees with what the pass saw."""

    def __init__(self, index_prefix, fastq_path, mate, threads, log_path, executable="bowtie2", both_strands=False):
        self.mate = mate
        self.log_path = log_path
        strand = () if both_strands else STRAND_FLAGS[mate]
        self.command = [executable, *BOWTIE2_FLAGS, *strand, "-p", str(threads), "-x", index_prefix,
                        "-U", os.path.abspath(fastq_path)]
        self._process = None
        self._log = None

    def __enter__(self):
        return self

    def __exit__(self, *error):
        self.close()

    def start(self):
        """Launch bowtie2. It begins working at once."""
        self._log = open(self.log_path, "w")                 # stderr goes to a file, never into the SAM stream
        try:
            self._process = subprocess.Popen(self.command, stdout=subprocess.PIPE, stderr=self._log, bufsize=1 << 20)
        except OSError as error:
            self._log.close()
            raise AlignerError(f"cannot run {self.command[0]}: {error.strerror or error}") from error

    def stream(self):
        """The AlignmentStream of bowtie2's output. Making it waits for bowtie2's first line, or for it to finish."""
        return AlignmentStream(self._process.stdout)

    def raise_if_failed(self):
        """Raise at once if bowtie2 has already exited with an error, instead of finding out at the end of the pass."""
        code = self._process.poll()
        if code not in (None, 0):
            raise AlignerError(self._exit_message(code))

    def check(self, stream, pairs_seen):
        """Call when the pass is over. Returns the number of reads bowtie2 aligned, or raises AlignerError."""
        if stream.leftover is not None:
            self.close()
            raise AlignerError(f"R{self.mate}: bowtie2 output is not in input order or its read names do not match "
                               f"the FASTQ (left over: {stream.leftover[:80]!r})")
        code = self._process.wait()
        self._log.close()
        if code:
            raise AlignerError(self._exit_message(code))
        total, aligned = self._summary()
        if total != pairs_seen or aligned != stream.reads_aligned:
            raise AlignerError(f"R{self.mate}: bowtie2 reports {total} reads and {aligned} aligned, but the pass saw "
                               f"{pairs_seen} reads and {stream.reads_aligned} aligned; see {self.log_path}")
        return aligned

    def close(self):
        """Stop the process if it is still running, and release its pipe and its log."""
        if self._process is not None:
            if self._process.poll() is None:
                self._process.kill()
            self._process.wait()
            self._process.stdout.close()
        if self._log is not None:
            self._log.close()

    def _exit_message(self, code):
        return f"bowtie2 for R{self.mate} exited with code {code}; see {self.log_path}"

    def _summary(self):
        with open(self.log_path) as handle:
            text = handle.read()
        total = SUMMARY_TOTAL.search(text)
        if total is None:
            raise AlignerError(f"R{self.mate}: no alignment summary in {self.log_path}")
        return int(total.group(1)), sum(int(count) for count in SUMMARY_ALIGNED.findall(text))