"""Everything tileseq_demux checks before it does any work.

    ToolChecker           are bowtie2 and bowtie2-build installed and runnable?
    FastqFolderChecker    does each shared sample have exactly one R1 and one R2 file, and no clashing files?
    DemuxInputsValidator  runs those two checks and the SheetReader, and reports everything together
    TileGeometryChecker   warns about a job whose two tiles lie so close that one pair can be counted for both (ticket 3.3)
    InputValidationError  what DemuxInputsValidator raises; its message lists every problem by section

The command line calls DemuxInputsValidator first and does nothing else until it passes. The three checks are
independent: each one is a small object that can be replaced by a fake in a test, and the validator only gathers
what they report. The FASTQ folder is checked only when the sheet is valid, because it needs the sheet to know which
samples to look for.

Users never call this module: `tileseq_demux` (cli.py) does. To see what a run would do without running it, use
`tileseq_demux --dry-run`.
"""
import itertools
import os
import shutil
import subprocess
from dataclasses import dataclass
from typing import Optional

from TileSeqDemux import naming
from TileSeqDemux.fastq import longest_read
from TileSeqDemux.rules import Rule, RuleSet
from TileSeqDemux.sheet import TILE_DISTANCE_RULES, SheetError, SheetReader, TileDistance


class InputValidationError(Exception):
    """tileseq_demux cannot start. `sections` is a list of (heading, [problem, ...])."""

    HEADER = "tileseq_demux cannot start. Fix these and run it again:"

    def __init__(self, sections):
      self.sections = [(heading, list(problems)) for heading, problems in sections]

    def __str__(self):
        blocks = [self._format_section(heading, problems) for heading, problems in self.sections]
        return self.HEADER + "\n\n" + "\n\n".join(blocks)
    
    @staticmethod
    def _format_section(heading, problems):
        bullets = "\n".join("  - " + problem for problem in problems)
        return heading + "\n" + bullets


def _run_command(cmd, timeout=60):
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True, timeout=timeout)


def _last_line(text):
    """The last non-empty line of a tool's output. Warnings usually come first and the error last."""
    return next((line.strip() for line in reversed((text or "").splitlines()) if line.strip()), "no output")

@dataclass(frozen=True)
class ToolProbe:
    """What happened when one tool was looked for on PATH and asked for its version."""
    tool: str
    path: Optional[str]            # None when the tool is not on PATH
    status: Optional[int] = None   # its exit status, or None when it could not be run
    output: str = ""               # what it printed; its version is in here
    error: str = ""                # why it could not be run, or ""

    def details(self, context):
        return {"tool": self.tool, "path": self.path, "status": self.status, "error": self.error,
                "last_line": _last_line(self.output)}


TOOL_RULES = RuleSet(
    details=("tool", "path", "status", "error", "last_line"),
    rules=[
        Rule("not_found", "{tool} was not found on PATH.",
             lambda probe, context: probe.path is None),
        Rule("cannot_run", "{tool} ({path}) could not be run: {error}",
             lambda probe, context: probe.error != ""),
        Rule("bad_exit", "{tool} ({path}) exited with status {status} when asked for its version: {last_line}",
             lambda probe, context: probe.status != 0),
    ])

class ToolChecker:
    """Checks that the tools tileseq_demux calls are on PATH and run.

    Two jobs on the cluster failed this way during ticket 1.2: one ran under a Python without bowtie2 on its path.
    A job inherits the environment of the shell that submitted it, which is what the hint says.
    `run` and `which` can be replaced, which is how the tests avoid needing real tools."""

    HINT = ("Activate the environment that has these tools before running or submitting; "
            "an sbatch job inherits the environment of the shell that submitted it.")

    def __init__(self, tools=("bowtie2", "bowtie2-build"), run=None, which=None):
        self._tools = tuple(tools)
        self._run = run or _run_command
        self._which = which or shutil.which

    def check(self):
        """Return a list of problems, empty when every tool is usable."""
        problems = []
        for tool in self._tools:
            problems += TOOL_RULES.check(self._probe(tool), None).problems
        return problems

    def _probe(self, tool):
        """Look for `tool` on PATH and, if it is there, ask it for its version."""
        path = self._which(tool)
        if not path:
            return ToolProbe(tool, None)
        try:
            result = self._run([tool, "--version"])
        except (OSError, subprocess.TimeoutExpired) as err:
            return ToolProbe(tool, path, error=str(err))
        return ToolProbe(tool, path, result.returncode, result.stdout)


class FastqFolderChecker:
    """Checks the raw FASTQ folder against the parameter sheet. It only lists file names and never reads them.

    Each shared sample needs exactly one R1 and one R2 file. No file may already exist for a unique sample, because
    the demultiplexed output would collide with it. The folder is listed once and the names are grouped by sample ID,
    the first "_" token, which is how tileseq_mut reads them (naming.py states those rules)."""

    def check(self, sheet, folder):
        """Return a list of problems, empty when the folder is fine."""
        if not os.path.isdir(folder):
            what = "is not a folder" if os.path.exists(folder) else "does not exist"
            return ["FASTQ folder %s %s" % (folder, what)]
        files = naming.group_by_sample_id(sorted(os.listdir(folder)))
        problems = []
        for shared, mate in itertools.product(sheet.shared_ids, (1, 2)):
            problems += self._mate_problems(files, shared, mate, folder)
        for unique in sheet.unique_ids:
            problems += self._clash_problems(files, unique, folder)
        return problems

    @staticmethod
    def _mate_problems(files, shared, mate, folder):
        hits = [name for name in files.get(shared, []) if naming.is_mate_file(name, shared, mate)]
        if len(hits) == 1:
            return []
        listed = (": " + ", ".join(hits)) if hits else ""
        return ["shared sample %s: expected one R%d file in %s, found %d%s" % (shared, mate, folder, len(hits), listed)]

    @staticmethod
    def _clash_problems(files, unique, folder):
        clash = files.get(unique, [])
        if not clash:
            return []
        return ["unique sample %s already has files in %s (%s); the demultiplexed output would collide with them"
                % (unique, folder, ", ".join(clash[:3]))]


@dataclass(frozen=True)
class OutputFolderPaths:
    """The raw FASTQ folder and the folder tileseq_demux is asked to write to."""
    input_folder: str
    output_folder: str

    @property
    def parent(self):
        return os.path.dirname(os.path.abspath(self.output_folder))

    def details(self, context):
        return {"output": self.output_folder, "input": self.input_folder, "parent": self.parent}


OUTPUT_FOLDER_RULES = RuleSet(
    details=("output", "input", "parent"),
    rules=[
        Rule("not_a_folder", "output path {output} exists and is not a folder",
             lambda paths, context: os.path.exists(paths.output_folder) and not os.path.isdir(paths.output_folder)),
        Rule("same_as_input", "output folder {output} is the same folder as the raw FASTQ folder {input}; the output must be a "
                              "different folder, because a pooled sample's tile file can have its raw file's name and would overwrite it",
             lambda paths, context: os.path.realpath(paths.output_folder) == os.path.realpath(paths.input_folder)),
        Rule("no_parent", "the folder {parent}, which should hold the output folder, does not exist",
             lambda paths, context: not os.path.isdir(paths.parent)),
    ])


class OutputFolderChecker:
    """Checks the output folder against the raw folder before anything is written. What the folder already holds, and
    what --resume and --force do with it, is decided later by OutputFolder."""

    def check(self, input_folder, output_folder):
        """Return a list of problems, empty when the output folder can be used."""
        return OUTPUT_FOLDER_RULES.check(OutputFolderPaths(input_folder, output_folder)).problems


class DemuxInputsValidator:
    """Runs every check and reports everything found in one message.

    Collaborators are passed in, so a test can replace any of them. `validate()` returns the ParameterSheet when all
    checks pass, so the caller never has to read the sheet a second time."""

    def __init__(self, sheet_path, fastq_dir, output_dir=None, tool_checker=None, sheet_reader=None, folder_checker=None,
                 output_checker=None):
        self._sheet_path = sheet_path
        self._fastq_dir = fastq_dir
        self._output_dir = output_dir
        self._tools = tool_checker or ToolChecker()
        self._reader = sheet_reader or SheetReader()
        self._folder = folder_checker or FastqFolderChecker()
        self._output = output_checker or OutputFolderChecker()

    def validate(self):
        """Return the ParameterSheet, or raise InputValidationError listing every problem."""
        sheet, sheet_problems = self._read_sheet()
        checks = [("Tools", self._tool_problems()),
                  ("Parameter sheet (%s)" % self._sheet_path, sheet_problems),
                  ("Input files (%s)" % self._fastq_dir, self._folder_problems(sheet)),
                  ("Output folder (%s)" % self._output_dir, self._output_problems())]
        failed = [(heading, problems) for heading, problems in checks if problems]
        if failed:
            raise InputValidationError(failed)
        return sheet

    def _tool_problems(self):
        problems = self._tools.check()
        return problems + [ToolChecker.HINT] if problems else []

    def _read_sheet(self):
        """(sheet, []) when the sheet is valid, (None, problems) when it is not."""
        try:
            return self._reader.read(self._sheet_path), []
        except SheetError as err:
            return None, err.problems
        except OSError as err:
            return None, ["cannot read %s: %s" % (self._sheet_path, err.strerror or err)]

    def _folder_problems(self, sheet):
        if sheet is None:
            return ["not checked until the parameter sheet is valid"]
        return self._folder.check(sheet, self._fastq_dir)

    def _output_problems(self):
        if self._output_dir is None:
            return []
        return self._output.check(self._fastq_dir, self._output_dir)


class TileGeometryChecker:
    """Warns about a job whose two tiles lie so close that tileseq_mut can count one pair for both (ticket 3.3).

    It only warns, and it is a look and not a proof: the tiles are compared by where they lie on the gene (their start and
    end), on the assumption that they are laid out along it, and never by their numbers. The longest read of a job is
    taken from the first records of its R1 and R2 files, unless the read length is given. The minimum coverage is the
    sheet's, because that is what tileseq_mut will use."""
    RECORDS = 1000
    UNREADABLE = ("job %s: the read length could not be taken from the first reads of its files, so the distance between "
                  "its tiles was not checked (--read-length gives it)")

    def __init__(self, read_length=None, measure=None):
        self._read_length = read_length
        self._measure = measure or longest_read

    def distances(self, sheet, folder):
        """(job, TileDistance) for every pair of tiles of every job, in the order of the jobs; (job, None) for a job whose
        read length cannot be taken."""
        files = naming.group_by_sample_id(sorted(os.listdir(folder)))
        for group in sheet.groups:
            length = self._length_of(group.shared, files, folder)
            if length is None:
                yield group.shared, None
                continue
            tiles = [sheet.tile_of(member) for member in group.members]
            for first, second in itertools.combinations(tiles, 2):
                yield group.shared, TileDistance(group.shared, first, second, length, sheet.min_cover)

    def check(self, sheet, folder):
        """The warnings, in the order of the jobs: empty when no job has tiles that lie too close."""
        warnings = []
        for job, distance in self.distances(sheet, folder):
            if distance is None:
                warnings.append(self.UNREADABLE % job)
            else:
                warnings += TILE_DISTANCE_RULES.check(distance).warnings
        return warnings

    def close_jobs(self, sheet, folder):
        """({job: [TileDistance, ...]} for the jobs with a pair of tiles that lie too close, and the warnings for the jobs
        whose read length could not be taken, which are left as they are asked)."""
        close, warnings = {}, []
        for job, distance in self.distances(sheet, folder):
            if distance is None:
                warnings.append(self.UNREADABLE % job)
            elif distance.too_close:
                close.setdefault(job, []).append(distance)
        return close, warnings

    def _length_of(self, shared, files, folder):
        if self._read_length is not None:
            return self._read_length
        lengths = [self._measure(os.path.join(folder, name), self.RECORDS)
                   for mate in (1, 2) for name in files.get(shared, []) if naming.is_mate_file(name, shared, mate)]
        lengths = [length for length in lengths if length is not None]
        return max(lengths) if lengths else None
    