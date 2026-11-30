"""A stand-in for bowtie2 and bowtie2-build, and test reads that carry their own alignment, for testing the job code
without the real tool (slice D of ticket 1.4). This is a helper, not a test file.

The stand-in reads a gzipped FASTQ and writes one SAM line for each read that "aligned". Where a mate aligned is written in
the read's name: <label>__m1-<POS>-<CIGAR>__m2-<POS>-<CIGAR>, with m1-none or m2-none for a mate that did not align. It
writes bowtie2's summary to stderr, as bowtie2 does. Its behaviour is set by the lines of mode.txt next to it, each
`option=value`, and an option can be limited to one mate by adding _R1 or _R2 to its name:

    crash_after=N       exit with code 1 after N reads
    stall_after=N       stop writing after N reads and sleep for half a minute
    disorder=1          write the first two SAM lines in the wrong order
    extra_line=1        write a second, secondary line for the first aligned read
    lie_total=K         report K more reads than it processed
    lie_aligned=K       report K more aligned reads than it wrote
    exit_code=C         exit with code C at the end
    no_summary=1        write no summary
    version_fail=1      fail on --version
    version_text=T      print T as the version
    fail_build=1        (bowtie2-build) fail
    only_for=ID         behave as set only for the files of sample ID (the file name starts with ID_)

It records how it was called in calls.log (and build_calls.log), and its process ID in pid.R1 and pid.R2. Like the real
bowtie2, the command is a wrapper that starts the aligner as another process, and the process ID is the aligner's.
"""
import gzip
import os
import stat
import sys
import time

CDS_START = 111          # the CDS start of the sheet in test_demux_sheet.make_sheet

READ_MODE = r'''
mode = {}
mode_path = os.path.join(here, "mode.txt")
if os.path.exists(mode_path):
    with open(mode_path) as handle:
        for line in handle:
            if "=" in line:
                key, value = line.strip().split("=", 1)
                mode[key] = value
'''

BOWTIE2_SCRIPT = '''
import gzip, os, sys, time
here = os.path.dirname(os.path.abspath(__file__))
args = sys.argv[1:]
''' + READ_MODE + r'''
if "--version" in args:
    if mode.get("version_fail"):
        sys.exit(1)
    print(mode.get("version_text", "/standin/bowtie2-align-s version 2.5.1-standin"))
    print("64-bit")
    sys.exit(0)

fastq = args[args.index("-U") + 1]
mate = 1 if "_R1_" in os.path.basename(fastq) else 2


def option(name):
    if mode.get("only_for") and not os.path.basename(fastq).startswith(mode["only_for"] + "_"):
        return None
    return mode.get("%s_R%d" % (name, mate), mode.get(name))


with open(os.path.join(here, "calls.log"), "a") as calls:
    calls.write("R%d %s\n" % (mate, " ".join(args)))
with open(os.path.join(here, "pid.R%d" % mate), "w") as handle:
    handle.write(str(os.getpid()))

state = {"held": [], "swapped": False, "extra": False}


def emit(line):
    if option("disorder") and not state["swapped"]:
        state["held"].append(line)
        if len(state["held"]) == 2:
            sys.stdout.write(state["held"][1] + state["held"][0])
            state["swapped"] = True
        sys.stdout.flush()
        return
    sys.stdout.write(line)
    if option("extra_line") and not state["extra"]:
        sys.stdout.write(line.replace("\t0\t", "\t256\t", 1))
        state["extra"] = True
    sys.stdout.flush()


total = aligned = 0
with gzip.open(fastq, "rt") as handle:
    while True:
        header = handle.readline()
        if not header:
            break
        sequence = handle.readline().strip()
        handle.readline()
        quality = handle.readline().strip()
        name = header[1:].split()[0]
        total += 1
        fields = [part for part in name.split("__") if part.startswith("m%d-" % mate)][0].split("-")
        if fields[1] != "none":
            aligned += 1
            emit("\t".join([name, "0", "gene", fields[1], "42", fields[2], "*", "0", "0", sequence, quality, "NM:i:0"]) + "\n")
        if option("crash_after") and total == int(option("crash_after")):
            sys.exit(1)
        if option("stall_after") and total == int(option("stall_after")):
            time.sleep(30)

if len(state["held"]) == 1:
    sys.stdout.write(state["held"][0])
sys.stdout.flush()
if not option("no_summary"):
    shown_total = total + int(option("lie_total") or 0)
    shown_aligned = aligned + int(option("lie_aligned") or 0)
    sys.stderr.write("%d reads; of these:\n  %d (100.00%%) were unpaired; of these:\n    %d (0.00%%) aligned 0 times\n"
                     "    %d (0.00%%) aligned exactly 1 time\n    0 (0.00%%) aligned >1 times\n0.00%% overall alignment rate\n"
                     % (shown_total, shown_total, shown_total - shown_aligned, shown_aligned))
sys.exit(int(option("exit_code") or 0))
'''

BUILD_SCRIPT = '''
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
''' + READ_MODE + r'''
with open(os.path.join(here, "build_calls.log"), "a") as calls:
    calls.write(" ".join(sys.argv[1:]) + "\n")
if mode.get("fail_build"):
    sys.stderr.write("Error: the stand-in index build failed\n")
    sys.exit(1)
sys.exit(0)
'''

def is_alive(pid):
    """True if the process exists and is not a zombie. A process that has died stays a zombie until whatever started it
    collects it, and that can take a moment, so os.kill(pid, 0) alone cannot tell the two apart."""
    try:
        with open(f"/proc/{pid}/stat") as handle:
            return handle.read().rsplit(")", 1)[1].split()[0] != "Z"
    except FileNotFoundError:
        return False
    except OSError:                                  # no /proc on this system: all that is left is to ask
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            return False
        return True


class StandIn:
    """The two stand-in programs in a folder. `bowtie2` and `build` are the paths to give the code under test."""

    def __init__(self, directory):
        self.directory = directory
        self.bowtie2 = self._install("bowtie2", BOWTIE2_SCRIPT)
        self.build = self._install("bowtie2-build", BUILD_SCRIPT)

    def _install(self, name, script):
        script_path = os.path.join(self.directory, name + "_standin.py")
        with open(script_path, "w") as handle:
            handle.write(script)
        wrapper = os.path.join(self.directory, name)
        with open(wrapper, "w") as handle:
             handle.write(f'#!/bin/sh\n"{sys.executable}" "{script_path}" "$@"\nexit $?\n')
        os.chmod(wrapper, os.stat(wrapper).st_mode | stat.S_IXUSR)
        return wrapper

    def set_mode(self, **options):
        with open(os.path.join(self.directory, "mode.txt"), "w") as handle:
            handle.writelines(f"{name}={value}\n" for name, value in options.items())

    def calls(self):
        return self._lines("calls.log")

    def build_calls(self):
        return self._lines("build_calls.log")

    @staticmethod
    def is_gone(pid, seconds=5):
        """True if the process is dead, allowing a moment for a signal that was just sent to take effect."""
        deadline = time.time() + seconds
        while is_alive(pid) and time.time() < deadline:
            time.sleep(0.02)
        return not is_alive(pid)
    

    def pid(self, mate):
        path = os.path.join(self.directory, f"pid.R{mate}")
        return int(open(path).read()) if os.path.exists(path) else None

    def _lines(self, name):
        path = os.path.join(self.directory, name)
        return open(path).read().splitlines() if os.path.exists(path) else []


def read_name(label, first, second):
    """The name of a read pair. `first` and `second` are None, or (CDS position, length) of where each mate aligns."""
    def part(mate, alignment):
        if alignment is None:
            return f"m{mate}-none"
        return f"m{mate}-{CDS_START + alignment[0] - 1}-{alignment[1]}M"
    return f"{label}__{part(1, first)}__{part(2, second)}"


def write_fastq_pair(folder, shared_id, cases):
    """Write <id>_S<id>_R1_001.fastq.gz and _R2_ for a list of (label, first, second) and return the two paths."""
    paths = []
    for mate in (1, 2):
        path = os.path.join(folder, f"{shared_id}_S{shared_id}_R{mate}_001.fastq.gz")
        with gzip.open(path, "wt") as handle:
            for label, first, second in cases:
                alignment = (first, second)[mate - 1]
                length = 50 if alignment is None else alignment[1]
                sequence = ("ACGT" * 100)[:length]
                handle.write(f"@{read_name(label, first, second)} {mate}:N:0:AAAA\n{sequence}\n+\n{'I' * length}\n")
        paths.append(path)
    return paths


# Job 97 shares an index between tile 1 (sample 97, CDS 4 to 39) and tile 12 (sample 193, CDS 1117 to 1188).
JOB_97_CASES = [
    ("t1a", (4, 41), (4, 41)), ("t1b", (4, 41), (4, 41)), ("t1c", (4, 41), (4, 41)),
    ("t12a", (1117, 72), (1117, 72)), ("t12b", (1117, 72), (1117, 72)),
    ("off", (481, 60), (481, 60)),                          # both mates inside tile 6
    ("u1", None, (4, 41)), ("u2", (4, 41), None), ("u3", None, None),
]
# Job 98 shares an index between tile 2 (sample 98, CDS 40 to 147) and tile 11 (sample 194, CDS 1012 to 1116).
JOB_98_CASES = [
    ("t2a", (40, 108), (40, 108)), ("t2b", (40, 108), (40, 108)),
    ("t11a", (1012, 105), (1012, 105)), ("t11b", (1012, 105), (1012, 105)),
]