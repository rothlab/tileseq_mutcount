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

Each bowtie2 is started as the leader of its own process group. The bowtie2 command is a wrapper that starts the real
aligner as another process, so stopping only the wrapper would leave the aligner running; stopping the group stops both.

bowtie2 gets the flags tileseq_mut uses (alignment.py): local alignment with gap penalties 12,1, R1 on the forward strand
only and R2 on the reverse strand only. --reorder keeps the output in input order and --no-unal leaves unaligned reads
out, which is what lets the join work without holding read IDs.

Standard library only, and the only module of the package that this imports is rules.py.
"""
import os
import re
import signal
import subprocess
from dataclasses import dataclass
from typing import NamedTuple, Optional

from TileSeqDemux.rules import Rule, RuleSet

REF_OPS = b"MDN=X"                                # CIGAR operations that use up template (reference) bases
CIGAR = re.compile(rb"(\d+)([MIDNSHP=X])")
BOWTIE2_FLAGS = ("--no-head", "--no-sq", "--no-unal", "--reorder", "--local", "--rdg", "12,1", "--rfg", "12,1")
STRAND_FLAGS = {1: ("--norc",), 2: ("--nofw",)}   # as in tileseq_mut, unless it is told to use both strands
SUMMARY_TOTAL = re.compile(r"(\d+) reads; of these:")
SUMMARY_ALIGNED = re.compile(r"(\d+) \([\d.]+%\) aligned (?:exactly 1 time|>1 times)")
VERSION_LINE = re.compile(r"([^\s/\\]+) version (\S+)")       # the program's name without its folder, and its version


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
        self.reads_aligned += 1
        while self._name == read_id:        # any further lines for the same read are skipped
            self._advance()
        return alignment

    @property
    def leftover(self):
        """The first line that was never matched to a read, or None when the stream was used up. A line left over means
        the output was not in input order or the read names do not match."""
        return self._line



def aligner_version(executable="bowtie2"):
    """Which bowtie2 this is, such as "bowtie2-align-s version 2.5.5". It comes from the first line of `bowtie2 --version`,
    which begins with the folder the program is in. That says nothing about the version, and it would make the same bowtie2
    look different when it is installed somewhere else, so it is left out. A line that is not in the usual form is returned
    as it is."""
    try:
        completed = subprocess.run([executable, "--version"], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                   universal_newlines=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired) as error:
        raise AlignerError(f"cannot run {executable} --version: {getattr(error, 'strerror', None) or error}") from error
    lines = completed.stdout.splitlines()
    if completed.returncode or not lines:
        raise AlignerError(f"{executable} --version failed with exit code {completed.returncode}")
    first_line = lines[0].strip()
    found = VERSION_LINE.search(first_line)
    return f"{found.group(1)} version {found.group(2)}" if found else first_line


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


EXIT_MESSAGE = "bowtie2 for R{mate} exited with code {exit_code}; see {log_path}"


@dataclass(frozen=True)
class AlignerOutcome:
    """What is known about one bowtie2 run once the pass is over."""
    mate: int
    log_path: str
    leftover: Optional[bytes]            # the first SAM line that nobody asked for, if the stream was not used up
    exit_code: int
    reported_total: Optional[int]        # the reads and the aligned reads in bowtie2's own summary; None if it wrote none
    reported_aligned: Optional[int]
    pairs_seen: int                      # the reads the pass handled
    reads_aligned: int                   # the reads the pass gave an alignment to

    def details(self, context=None):
        return {"mate": self.mate, "log_path": self.log_path, "leftover": (self.leftover or b"")[:80],
                "exit_code": self.exit_code, "total": self.reported_total, "aligned": self.reported_aligned,
                "pairs": self.pairs_seen, "joined": self.reads_aligned}


# What can be wrong with a bowtie2 run, in the order it makes sense to look. Every rule blocks, because each later one
# means nothing if an earlier one is broken: a stream that was not used up means the process was stopped, so its exit code
# says nothing, and a run that failed has no summary worth comparing.
ALIGNER_RULES = RuleSet(
    details=("mate", "log_path", "leftover", "exit_code", "total", "aligned", "pairs", "joined"),
    rules=[
        Rule("not_used_up", "R{mate}: bowtie2 output is not in input order or its read names do not match the FASTQ "
                            "(left over: {leftover!r})",
             lambda outcome, context: outcome.leftover is not None),
        Rule("bad_exit", EXIT_MESSAGE, lambda outcome, context: outcome.exit_code != 0),
        Rule("no_summary", "R{mate}: no alignment summary in {log_path}",
             lambda outcome, context: outcome.reported_total is None),
        Rule("counts_differ", "R{mate}: bowtie2 reports {total} reads and {aligned} aligned, but the pass saw {pairs} reads "
                              "and {joined} aligned; see {log_path}",
             lambda outcome, context: (outcome.reported_total, outcome.reported_aligned)
             != (outcome.pairs_seen, outcome.reads_aligned)),
    ])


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
            self._process = subprocess.Popen(self.command, stdout=subprocess.PIPE, stderr=self._log, bufsize=1 << 20,
                                             start_new_session=True)
        except OSError as error:
            self._log.close()
            raise AlignerError(f"cannot run {self.command[0]}: {error.strerror or error}") from error

    def stream(self):
        """The AlignmentStream of bowtie2's output. Making it waits for bowtie2's first line, or for it to finish."""
        self._require_started()
        return AlignmentStream(self._process.stdout)

    def raise_if_failed(self):
        """Raise at once if bowtie2 has already exited with an error, instead of finding out at the end of the pass."""
        self._require_started()
        code = self._process.poll()
        if code not in (None, 0):
            raise AlignerError(EXIT_MESSAGE.format(mate=self.mate, exit_code=code, log_path=self.log_path))

    def check(self, stream, pairs_seen):
        """Call when the pass is over. Returns the number of reads bowtie2 aligned, or raises AlignerError."""
        self._require_started()
        leftover = stream.leftover
        if leftover is not None:
            self.close()                    # bowtie2 is blocked on a full pipe and would never finish by itself
        exit_code = self._process.wait()
        self._log.close()
        total, aligned = self._read_summary()
        outcome = AlignerOutcome(self.mate, self.log_path, leftover, exit_code, total, aligned, pairs_seen,
                                 stream.reads_aligned)
        problems = ALIGNER_RULES.check(outcome).problems
        if problems:
            raise AlignerError(problems[0])
        return aligned

    def close(self):
        """Stop bowtie2 and everything it started if it is still running, and release its pipe and its log."""
        if self._process is not None:
            if self._process.poll() is None:
                self._stop_process_group()
            self._process.wait()
            self._process.stdout.close()
        if self._log is not None:
            self._log.close()

    def _stop_process_group(self):
        """The command is a wrapper that starts bowtie2-align-s as another process, so the whole group is stopped."""
        try:
            os.killpg(self._process.pid, signal.SIGKILL)       # it leads its own group, because of start_new_session
        except ProcessLookupError:
            # There is no such group: stop the process itself, so that waiting for it cannot hang. If it has finished,
            # this does nothing.
            self._process.kill()

    def _require_started(self):
        if self._process is None:
            raise ValueError("start() must be called first")

    def _read_summary(self):
        """The reads and the aligned reads in bowtie2's summary in the log, or (None, None) if there is none."""
        with open(self.log_path) as handle:
            text = handle.read()
        total = SUMMARY_TOTAL.search(text)
        if total is None:
            return None, None
        return int(total.group(1)), sum(int(count) for count in SUMMARY_ALIGNED.findall(text))