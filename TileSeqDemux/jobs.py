"""Running the jobs of a run (slice D of ticket 1.4).

    RunSettings       what the user chose: threads, minimum coverage, ambiguity policy and so on
    DemuxJob          one index group: aligns both mates, classifies every pair and writes the tile files under .tmp names
    DemuxJobManager   a whole run: prepares the output folder, runs every job that is not already complete, commits each
                      one, and when something goes wrong leaves the folder so that --resume can finish the rest

A job reads the pooled R1 and R2 files once. Two bowtie2 processes align the mates to the whole gene, and their output is
joined to the reads as it streams past, so memory does not depend on the size of the files. Each pair is classified and
written to the file of its tile, and a pair that fits none of the tiles is written to the job's off-tile files, when the plan
has them. When the pass is over, the job checks that bowtie2 behaved and that every count agrees.
Only then does the manager give the job's files their final names, and write the job's record as the very last step.

Settings are checked before anything is touched, so a mistyped option or an impossible minimum coverage stops the run at
once instead of surfacing as a failed job, or worse as a run that quietly assigns nothing. What a failed job's message says
comes from one table, FAILURE_REASONS, and what makes --resume refuse comes from the rules below, so a new check or a new
kind of error is one new entry.

The record of a finished job holds a fingerprint of everything its result depends on: the template, the tiles, the
minimum coverage, the ambiguity policy, the versions of the tools, the group and the sizes of the input files. --resume
trusts a finished job only if the fingerprint still matches and its files still have the sizes recorded, and otherwise
refuses and says what changed. Raw FASTQ files are only ever read.
"""
import datetime
import hashlib
import itertools
import json
import logging
import os
import resource
import signal
import threading
import time
from contextlib import ExitStack, contextmanager
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from TileSeqDemux import naming
from TileSeqDemux.align import AlignerError, AlignmentFormatError, MateAligner, ReferenceIndex, aligner_version
from TileSeqDemux.classify import DEFAULT_POLICY, LIES_IN, OFF_TILE, OVERLAP, POLICIES, RULES, STRICT, PairClassifier, Tally
from TileSeqDemux.fastq import FastqFormatError, FastqPairReader, TileOutputs
from TileSeqDemux.output import FolderState, OutputFolderError, RunMode
from TileSeqDemux.report import IntegrityError
from TileSeqDemux.rules import REPORTS, Rule, RuleSet
from TileSeqDemux.sheet import switch_notice
from TileSeqDemux.validation import TileGeometryChecker

LOGGER_NAME = "tileseq_demux"
LOG_FILE_NAME = "demux.log"
REFERENCE_FOLDER = "ref"


class JobFailed(Exception):
    """A job failed. The output folder is left so that --resume can do the rest."""

    def __init__(self, job, reason, complete, total):
        self.job = job
        self.reason = reason
        super().__init__(f"job {job} failed: {reason}\n{complete} of {total} jobs are complete. "
                         f"After fixing the problem, rerun with --resume to finish the rest, or with --force to start over.")


class JobCheckError(Exception):
    """A job's own counts disagree, so its result cannot be trusted."""


class ResumeRefused(OutputFolderError):
    """--resume was asked for, but a finished job no longer matches this run."""


class RunCancelled(KeyboardInterrupt):
    """The run was stopped by a signal, such as scancel or a time limit on the cluster."""


class SettingsError(Exception):
    """The settings cannot be used. `problems` holds every problem found."""

    def __init__(self, problems):
        self.problems = list(problems)
        super().__init__(f"{len(self.problems)} {'problem' if len(self.problems) == 1 else 'problems'} in the settings:\n"
                         + "\n".join(f"  - {problem}" for problem in self.problems))


# What to record as the reason a job failed, for each kind of error. An error that is not here is reported with its type,
# and an error that is a subclass of one that is here uses its entry, so a new kind of error is one new line.
FAILURE_REASONS = {
    RunCancelled: str,                                  # an interrupt too, so it needs its own entry to keep its message
    KeyboardInterrupt: lambda error: "interrupted",
    AlignerError: str,
    AlignmentFormatError: str,
    FastqFormatError: str,
    JobCheckError: str,
    IntegrityError: str,
    OutputFolderError: str,
}


def describe_failure(error):
    """The reason to record for a job that failed with `error`, from the closest kind in FAILURE_REASONS."""
    for kind in type(error).__mro__:
        if kind in FAILURE_REASONS:
            return FAILURE_REASONS[kind](error)
    return f"{type(error).__name__}: {error}"


@dataclass(frozen=True)
class RunSettings:
    """What the user chose for a run. A minimum coverage of None means the sheet's own."""
    threads: int = 1                    # for each bowtie2 process; there are two for a job
    min_cover: Optional[float] = None
    ambiguous: Optional[str] = None     # for a pair that more than one tile takes; None: the tile rule's own (see policy)
    tile_rule: str = LIES_IN             # which rule says what a tile a pair: see classify.RULES
    keep_tmp: bool = False              # keep the .tmp files of a job that failed, for looking at
    both_strands: bool = False          # align both strands, like tileseq_mut -rc
    bowtie2: str = "bowtie2"
    bowtie2_build: str = "bowtie2-build"
    tool_version: str = ""              # tileseq_demux's own version, recorded and part of the fingerprint
    verify_all: bool = False            # --resume also re-reads the files of finished jobs, not only their sizes
    read_length: Optional[int] = None   # the read length of the data (--read-length); None: taken from the files

    @property
    def policy(self):
        """What is done with a pair that more than one tile takes: the setting, or else the default of the tile rule."""
        return self.ambiguous if self.ambiguous is not None else DEFAULT_POLICY.get(self.tile_rule, "drop")

    def details(self, context=None):
        return {"threads": self.threads, "min_cover": self.min_cover, "ambiguous": self.ambiguous,
                "choices": ", ".join(sorted(POLICIES)), "tile_rule": self.tile_rule, "rules": ", ".join(RULES)}


SETTINGS_RULES = RuleSet(
    details=("threads", "min_cover", "ambiguous", "choices", "tile_rule", "rules"),
    rules=[
        Rule("threads_below_one", "threads must be at least 1, not {threads}",
             lambda settings, context: settings.threads < 1, REPORTS),
        Rule("min_cover_out_of_range", "min_cover must be above 0 and at most 1, not {min_cover}",
             lambda settings, context: settings.min_cover is not None and not 0 < settings.min_cover <= 1, REPORTS),
        Rule("unknown_ambiguous", "ambiguous must be one of {choices}, not {ambiguous!r}",
             lambda settings, context: settings.ambiguous is not None and settings.ambiguous not in POLICIES, REPORTS),
        Rule("unknown_tile_rule", "tile_rule must be one of {rules}, not {tile_rule!r}",
             lambda settings, context: settings.tile_rule not in RULES, REPORTS),
    ])


def check_settings(settings):
    """Raise SettingsError listing every problem, or return if the settings can be used."""
    problems = SETTINGS_RULES.check(settings).problems
    if problems:
        raise SettingsError(problems)


@dataclass(frozen=True)
class TileFiles:
    """The two files of one tile for a job: the names they end up with, and the .tmp paths they are written to."""
    final_names: Tuple[str, str]
    tmp_paths: Tuple[str, str]


@dataclass(frozen=True)
class JobFiles:
    """Everything a job reads and writes: the raw pair, the files of each tile (by tile number), the files of the pairs that
    fit no tile (None when the plan has none), and the bowtie2 logs."""
    raw: Tuple[str, str]
    tiles: Dict[str, TileFiles]
    logs: Tuple[str, str]
    off_tile: Optional[TileFiles] = None


@dataclass
class JobResult:
    """What a job found, as plain data."""
    job: str
    tally: dict                         # Tally.summary()
    aligned: Tuple[int, int]            # reads bowtie2 aligned, for R1 and for R2
    files: Dict[str, dict]              # final name -> {"size": bytes, "pairs": pairs in it}
    wall_seconds: float
    cpu_seconds: Dict[str, float]       # "python" and "bowtie2" (the children of this process)
    peak_rss_mb: Dict[str, float]       # the peak so far of this process and of its largest child
    logs: Tuple[str, str] = ()
    off_tile_files: Dict[str, dict] = field(default_factory=dict)       # like `files`, for the off-tile pairs

    def to_record(self, fingerprint, started, finished):
        """The job's record, demux_logs/jobs/<job>/job.json."""
        return {"job": self.job, "status": "complete", "started": started, "finished": finished,
                "fingerprint": fingerprint, "pairs_in": self.tally["pairs_in"], "tally": self.tally,
                "aligned": {"r1": self.aligned[0], "r2": self.aligned[1]}, "files": self.files,
                "off_tile_files": self.off_tile_files, "wall_seconds": self.wall_seconds,
                "cpu_seconds": self.cpu_seconds, "peak_rss_mb": self.peak_rss_mb,
                "bowtie2_logs": [os.path.basename(path) for path in self.logs]}


@dataclass
class RunResult:
    results: List[JobResult] = field(default_factory=list)      # the jobs run now, in order
    skipped: List[str] = field(default_factory=list)            # the jobs that an earlier run had finished


def effective_min_cover(sheet, settings):
    return sheet.min_cover if settings.min_cover is None else settings.min_cover


def job_fingerprint(sheet, group, raw_inputs, settings, bowtie2_version, off_tile=False, tile_rule=None):
    """What a finished job's result depends on, and a digest of it. `raw_inputs` is {"R1": [name, size], "R2": [...]};
    `off_tile` says whether the job also writes the pairs that go to no tile; `tile_rule` is the rule that this job uses
    when it is not the one of the settings (a job whose tiles lie too close uses lies-in instead of overlap)."""
    components = {
        "sequence_sha256": hashlib.sha256(sheet.sequence.encode()).hexdigest(),
        "cds_start": sheet.cds_start,
        "tiles": {number: [tile.start_aa, tile.end_aa] for number, tile in sheet.tiles.items()},
        "min_cover": effective_min_cover(sheet, settings),
        "ambiguous": settings.policy,
        "tile_rule": tile_rule or settings.tile_rule,
        "both_strands": settings.both_strands,
        "off_tile": off_tile,
        "bowtie2": bowtie2_version,
        "tool_version": settings.tool_version,
        "group": {"shared": group.shared, "unique": list(group.unique),
                  "tiles": {member: sheet.samples[member].tile for member in group.members}},
        "inputs": raw_inputs,
    }
    digest = hashlib.sha256(json.dumps(components, sort_keys=True).encode()).hexdigest()
    return {"components": components, "digest": digest}


def describe_differences(recorded, current):
    """One line for each part of two fingerprints' components that is not the same."""
    lines = []
    for name in sorted(set(recorded) | set(current)):
        if recorded.get(name) != current.get(name):
            lines.append(f"{name} was {_shorten(recorded.get(name))}, now {_shorten(current.get(name))}")
    return lines


def _shorten(value, limit=70):
    text = json.dumps(value, sort_keys=True)
    return text if len(text) <= limit else text[:limit - 3] + "..."


@dataclass(frozen=True)
class FinishedJob:
    """A job that has a record in the output folder, set against the plan of this run."""
    job: str
    record_path: str
    record: dict
    in_sheet: bool

    def details(self, context=None):
        return {"job": self.job, "record_path": self.record_path}


@dataclass(frozen=True)
class RecordedFile:
    """A file that a job's record lists, set against what is in the output folder now."""
    job: str
    name: str
    path: str
    recorded_size: Optional[int]

    @property
    def exists(self):
        return os.path.isfile(self.path)

    @property
    def size(self):
        return os.path.getsize(self.path)

    def details(self, context=None):
        actual = self.size if self.exists else None
        return {"job": self.job, "name": self.name, "recorded": self.recorded_size, "actual": actual}


# What makes a finished job unusable for --resume. Both rules block, because the record cannot be compared with anything
# if the job is not in the sheet or if its record cannot be read.
FINISHED_JOB_RULES = RuleSet(
    details=("job", "record_path"),
    rules=[
        Rule("not_in_sheet", "job {job} is complete in the folder but is no longer in the sheet",
             lambda finished, context: not finished.in_sheet),
        Rule("unreadable_record", "job {job}: its record {record_path} is empty or cannot be read",
             lambda finished, context: not finished.record),
    ])

# What makes a file of a finished job unusable. A missing file blocks, so the size of a file that is not there is never
# asked.
RECORDED_FILE_RULES = RuleSet(
    details=("job", "name", "recorded", "actual"),
    rules=[
        Rule("missing", "job {job}: {name} is missing", lambda file, context: not file.exists),
        Rule("wrong_size", "job {job}: {name} has {actual} bytes, not the {recorded} recorded",
             lambda file, context: file.size != file.recorded_size),
    ])


def _timestamp():
    return datetime.datetime.now().isoformat(timespec="seconds")


def _cpu_seconds():
    own, children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    return {"python": own.ru_utime + own.ru_stime, "bowtie2": children.ru_utime + children.ru_stime}


def _peak_megabytes():
    """ru_maxrss is in kilobytes on Linux. It is the peak so far, not the peak of one job."""
    own, children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    return {"python": own.ru_maxrss / 1024.0, "bowtie2": children.ru_maxrss / 1024.0}


class DemuxJob:
    """Demultiplexes one index group. It writes the tile files under their .tmp names and leaves committing them to
    the manager. Anything that goes wrong raises, and the manager deals with the folder."""
    CHECK_EVERY = 1_000_000      # pairs between a progress line and a check that bowtie2 has not died

    def __init__(self, job, sheet, group, files, reference_prefix, settings, log, tile_rule=None):
        self.job = job
        self.files = files
        self._reference_prefix = reference_prefix
        self._settings = settings
        self._log = log
        tiles = [sheet.tile_of(member) for member in group.members]
        self._tile_numbers = [tile.number for tile in tiles]
        self._classifier = PairClassifier(tiles, sheet.cds_start, effective_min_cover(sheet, settings), settings.policy,
                                          regions=list(sheet.tiles.values()), tile_rule=tile_rule or settings.tile_rule)

    def run(self):
        """Do the pass and return a JobResult, or raise."""
        started = time.perf_counter()
        cpu_before = _cpu_seconds()
        tally = Tally(self._tile_numbers)
        paths = {tile: files.tmp_paths for tile, files in self.files.tiles.items()}
        if self.files.off_tile is not None:
            paths[OFF_TILE] = self.files.off_tile.tmp_paths               # a tile number is never called "off_tile"
        outputs = TileOutputs(paths)
        with ExitStack() as stack:
            aligners = [stack.enter_context(self._aligner(mate)) for mate in (1, 2)]
            for aligner in aligners:
                aligner.start()                       # both mates work side by side
            streams = [aligner.stream() for aligner in aligners]
            reader = stack.enter_context(FastqPairReader(*self.files.raw))
            stack.enter_context(outputs)
            self._pass(reader, streams, tally, outputs, aligners)
            aligned = [aligner.check(stream, tally.pairs_in) for aligner, stream in zip(aligners, streams)]
        self._check_counts(tally, outputs)
        cpu_after = _cpu_seconds()
        return JobResult(job=self.job, tally=tally.summary(), aligned=tuple(aligned), files=self._file_sizes(tally),
                         wall_seconds=round(time.perf_counter() - started, 2),
                         cpu_seconds={name: round(cpu_after[name] - cpu_before[name], 2) for name in cpu_after},
                         peak_rss_mb={name: round(size, 1) for name, size in _peak_megabytes().items()},
                         logs=self.files.logs, off_tile_files=self._off_tile_sizes(tally))

    def _aligner(self, mate):
        return MateAligner(self._reference_prefix, self.files.raw[mate - 1], mate, self._settings.threads,
                           self.files.logs[mate - 1], executable=self._settings.bowtie2,
                           both_strands=self._settings.both_strands)

    def _pass(self, reader, streams, tally, outputs, aligners):
        first_stream, second_stream = streams
        classify, record, write = self._classifier.classify, tally.add, outputs.write
        keep_off_tile = self.files.off_tile is not None
        for count, pair in enumerate(reader.pairs(), 1):
            assignment = classify(first_stream.take(pair.read_id), second_stream.take(pair.read_id))
            record(assignment)
            for tile in assignment.tiles:
                write(tile, pair)
            if keep_off_tile and not assignment.tiles:                # a pair that goes to no tile file goes here
                write(OFF_TILE, pair)
            if count % self.CHECK_EVERY == 0:
                self._check_in(count, aligners)

    def _check_in(self, count, aligners):
        for aligner in aligners:
            aligner.raise_if_failed()
        self._log.info("job %s: %s pairs so far", self.job, f"{count:,}")

    @staticmethod
    def _check_counts(tally, outputs):
        expected = dict(tally.written)
        if OFF_TILE in outputs.counts:
            expected[OFF_TILE] = tally.no_tile
        if outputs.counts != expected:
            raise JobCheckError(f"pairs written {outputs.counts} do not agree with pairs counted {expected}")

    def _file_sizes(self, tally):
        files = {}
        for tile, tile_files in self.files.tiles.items():
            for name, path in zip(tile_files.final_names, tile_files.tmp_paths):
                files[name] = {"size": os.path.getsize(path), "pairs": tally.written[tile]}
        return files

    def _off_tile_sizes(self, tally):
        """Like _file_sizes, for the files of the off-tile pairs: empty when the job does not write them."""
        if self.files.off_tile is None:
            return {}
        pairs = tally.no_tile
        return {name: {"size": os.path.getsize(path), "pairs": pairs}
                for name, path in zip(self.files.off_tile.final_names, self.files.off_tile.tmp_paths)}


@contextmanager
def _cancel_on_sigterm():
    """Turn SIGTERM, which is what scancel and a time limit send, into RunCancelled, so the job can clean up."""
    if threading.current_thread() is not threading.main_thread():
        yield
        return

    def cancel(signal_number, frame):
        raise RunCancelled(f"cancelled by signal {signal.Signals(signal_number).name}")

    previous = signal.signal(signal.SIGTERM, cancel)
    try:
        yield
    finally:
        signal.signal(signal.SIGTERM, previous)

NO_COMMIT = "unknown"         # what report.repository_state() gives when it cannot find the commit; a test keeps them equal


def code_changed(before, after):
    """Whether two records of the running code, {"git_commit", "git_dirty"}, are known to be different versions of it. With
    no commit on either side nothing can be compared, and uncommitted changes on both sides count as the same."""
    if NO_COMMIT in (before["git_commit"], after["git_commit"]):
        return False
    return (before["git_commit"], before["git_dirty"]) != (after["git_commit"], after["git_dirty"])


def describe_code(state):
    """A commit as it is shown in a message: its first ten characters, and a note if the checkout had uncommitted changes."""
    return state["git_commit"][:10] + (" plus uncommitted changes" if state["git_dirty"] else "")

class DemuxJobManager:
    """Runs the jobs of a plan in an output folder. The caller makes the manifest and calls folder.finish() afterwards.

    `integrity_check(job, files, result)`, if given, is called after a job's pass and before its files are committed. It
    raises if the files cannot be trusted. `finished_check(job, record)`, if given, is used when --resume is asked to
    re-read the finished jobs too (settings.verify_all). It returns a list of problems, empty when the files are fine.
    `code_state()`, if given, returns {"commit", "dirty"} for the code that is running. Each start of the run is then
    recorded in the run record, and --resume warns when the run was last worked on with other code.
    `close_jobs`, if given, is {job: [TileDistance, ...]} for the jobs whose tiles lie so close that one pair could be
    written to both: with the overlap rule they use lies-in instead. By default it is worked out from the raw files when
    it is needed."""

    def __init__(self, sheet, plan, folder, raw_folder, settings=None, integrity_check=None, finished_check=None,
                 code_state=None, close_jobs=None):
        self.sheet = sheet
        self.plan = plan
        self.folder = folder
        self.raw_folder = raw_folder
        self.settings = settings or RunSettings()
        self._integrity_check = integrity_check
        self._finished_check = finished_check
        self._code_state = code_state
        self._close_jobs = close_jobs
        self._groups = {group.shared: group for group in sheet.groups}
        self._bowtie2_version = None
        self._reference = None
        self.log = logging.getLogger(LOGGER_NAME)

    def run(self, mode):
        """Prepare the folder and run every job that is not already complete. Returns a RunResult. Raises
        OutputFolderError if the folder cannot be used as asked, AlreadyComplete when --resume has nothing to do,
        ResumeRefused when a finished job no longer matches, SettingsError for settings that cannot be used (before
        anything is touched), and JobFailed when a job fails."""
        check_settings(self.settings)
        self._bowtie2_version = aligner_version(self.settings.bowtie2)
        if mode is RunMode.RESUME and self.folder.state is FolderState.INCOMPLETE:
            self._refuse_unless_resumable()
        self.folder.prepare(mode)
        with self._file_log(), _cancel_on_sigterm():
            return self._run_jobs(mode)

    # -- the rule of a job --------------------------------------------------------------------------------------
    @property
    def close_jobs(self):
        """{job: [TileDistance, ...]} for the jobs whose tiles lie too close for the overlap rule. Empty for other rules."""
        if self._close_jobs is None:
            self._close_jobs = {}
            if self.settings.tile_rule == OVERLAP:
                self._close_jobs = TileGeometryChecker(read_length=self.settings.read_length).close_jobs(
                    self.sheet, self.raw_folder)[0]
        return self._close_jobs

    def tile_rule_of(self, job):
        """The rule that a job uses: the one asked for, except that a job whose tiles lie too close uses lies-in instead of
        overlap, because with overlap nearly every pair of such a job goes to both tiles."""
        return LIES_IN if job in self.close_jobs else self.settings.tile_rule

    # -- resuming -----------------------------------------------------------------------------------------------
    def _refuse_unless_resumable(self):
        per_job = (self._job_problems(job) for job in sorted(self.folder.recorded_jobs()))
        problems = list(itertools.chain.from_iterable(per_job))
        if problems:
            raise ResumeRefused(f"cannot resume {self.folder.path}: a finished job no longer matches this run:\n"
                                + "\n".join(f"  - {problem}" for problem in problems)
                                + "\nUse --force to start over, or put the sheet and the settings back as they were.")

    def _job_problems(self, job):
        """Every reason a finished job cannot be trusted, as lines of text."""
        finished = FinishedJob(job, self.folder.job_record_path(job), self.folder.read_job_record(job),
                               in_sheet=job in self.plan.jobs)
        verdict = FINISHED_JOB_RULES.check(finished)
        if verdict.blocked:
            return verdict.problems
        return self._changed_inputs(finished) + self._changed_files(finished)

    def _changed_inputs(self, finished):
        recorded = finished.record.get("fingerprint", {}).get("components", {})
        current = self._fingerprint(finished.job)["components"]
        return [f"job {finished.job}: {line}" for line in describe_differences(recorded, current)]

    def _changed_files(self, finished):
        recorded = {**finished.record.get("files", {}), **finished.record.get("off_tile_files", {})}
        files = (RecordedFile(finished.job, name, self.folder.path_of(name), info.get("size"))
                 for name, info in recorded.items())
        problems = list(itertools.chain.from_iterable(RECORDED_FILE_RULES.check(file).problems for file in files))
        if self.settings.verify_all and self._finished_check is not None and not problems:      # re-read what is there
            problems += self._finished_check(finished.job, finished.record)
        return problems

    # -- running ------------------------------------------------------------------------------------------------
    def _run_jobs(self, mode):
        done = self.folder.completed_jobs()
        pending = [job for job in self.plan.jobs if job not in done]
        self.folder.update_run_record(bowtie2=self._bowtie2_version, settings={
            "threads": self.settings.threads, "min_cover": effective_min_cover(self.sheet, self.settings),
            "ambiguous": self.settings.policy, "tile_rule": self.settings.tile_rule,
            "both_strands": self.settings.both_strands, "off_tile": self.plan.has_off_tile}, **self._code_fields(mode))
        self.log.info("run %s: %d jobs, %d to run, %d already complete; %s", mode.value, len(self.plan.jobs),
                      len(pending), len(done), self._bowtie2_version)
        if self.settings.tile_rule == OVERLAP:
            self.log.info("tile rule overlap: a pair goes to every tile of its job that a mate overlaps; "
                          "the minimum coverage and tileseq_mut's reach test are not used")
        for job in pending:
            for distance in self.close_jobs.get(job, [])[:1]:
                self.log.warning("%s", switch_notice(distance))
        if self.close_jobs:
            self.folder.update_run_record(jobs_using_lies_in=sorted(self.close_jobs))
        results = [self._run_one(job) for job in pending]
        return RunResult(results=results, skipped=[job for job in self.plan.jobs if job in done])

    def _code_fields(self, mode):
        """The run record's code_history with this start added: which commit of tileseq_demux started or resumed the run, and
        when. A resumed run whose last worker was other code gets a warning and not a refusal: the version number in the
        fingerprint refuses a change that is known to matter, and this catches a change that nobody wrote down."""
        if self._code_state is None:
            return {}
        state = self._code_state()
        now = {"git_commit": state["commit"], "git_dirty": state["dirty"]}
        history = self.folder.read_run_record().get("code_history", [])
        if history and code_changed(history[-1], now):                 # only a resumed run has a history to compare with
            self.log.warning("this run was last worked on with tileseq_demux commit %s and is being resumed with commit %s; "
                             "if the code changed in between, the jobs that are finished may not match the rest. "
                             "To start over, run with --force.", describe_code(history[-1]), describe_code(now))
        return {"code_history": history + [{"event": mode.value, "time": _timestamp(), **now}]}

    def _run_one(self, job):
        try:
            return self._run_and_commit(job)
        except Exception as error:
            reason = self._fail(job, error)
            raise JobFailed(job, reason, len(self.folder.completed_jobs()), len(self.plan.jobs)) from error
        except BaseException as error:              # a signal or Ctrl-C: clean up, then let it go on
            self._fail(job, error)
            raise

    def _run_and_commit(self, job):
        started = _timestamp()
        self.folder.note_progress(running_job=job)
        files = self._job_files(job)
        fingerprint = self._fingerprint(job)
        self.log.info("job %s: started, reading %s and %s", job, *self.plan.raw_pairs[job])
        result = DemuxJob(job, self.sheet, self._groups[job], files, self._reference_index().prefix, self.settings,
                          self.log, tile_rule=self.tile_rule_of(job)).run()
        if self._integrity_check is not None:
            self._integrity_check(job, files, result)
        self.folder.commit_job(job)
        record = result.to_record(fingerprint, started, _timestamp())
        record["tile_rule"] = self.tile_rule_of(job)
        if job in self.close_jobs:
            record["tile_rule_note"] = switch_notice(self.close_jobs[job][0])
        self.folder.write_job_record(job, record)
        self.folder.note_progress()
        self.log.info("job %s: complete, %s pairs, %s assigned, %s unassigned, %.0f s", job,
                      f"{result.tally['pairs_in']:,}", f"{result.tally['assigned']:,}", f"{result.tally['unassigned']:,}",
                      result.wall_seconds)
        return result

    def _fail(self, job, error):
        reason = describe_failure(error)
        self.log.error("job %s failed: %s", job, reason)
        self.folder.mark_failed(job, reason, keep_tmp=self.settings.keep_tmp)
        return reason

    # -- what a job needs ---------------------------------------------------------------------------------------
    def _reference_index(self):
        """The index of the template, built the first time a job needs it."""
        if self._reference is None:
            self._reference = ReferenceIndex(self.sheet.sequence, os.path.join(self.folder.logs, REFERENCE_FOLDER),
                                             builder=self.settings.bowtie2_build)
            self._reference.build()
        return self._reference

    def _job_files(self, job):
        raw = tuple(os.path.join(self.raw_folder, name) for name in self.plan.raw_pairs[job])
        entries = {entry.name: entry for entry in self.plan.tile_files(job)}
        tiles = {}
        for member in self._groups[job].members:
            names = tuple(naming.tile_file_name(member, mate) for mate in (1, 2))
            tmp_paths = tuple(self.folder.path_of(entries[name].tmp_name) for name in names)
            tiles[self.sheet.samples[member].tile] = TileFiles(final_names=names, tmp_paths=tmp_paths)
        os.makedirs(self.folder.job_folder(job), exist_ok=True)
        logs = tuple(os.path.join(self.folder.job_folder(job), f"bowtie2_R{mate}.log") for mate in (1, 2))
        return JobFiles(raw=raw, tiles=tiles, logs=logs, off_tile=self._off_tile_files(job))

    def _off_tile_files(self, job):
        """The final names and .tmp paths of the job's off-tile files, or None when the plan has none. Their folder is
        made."""
        if not self.plan.off_tile_files(job):
            return None
        names = tuple(naming.off_tile_file_name(job, mate) for mate in (1, 2))
        entries = {entry.name: entry for entry in self.plan.off_tile_files(job)}
        tmp_paths = tuple(self.folder.path_of(entries[name].tmp_name) for name in names)
        os.makedirs(os.path.dirname(tmp_paths[0]), exist_ok=True)
        return TileFiles(final_names=names, tmp_paths=tmp_paths)

    def _fingerprint(self, job):
        raw_inputs = {f"R{mate}": [name, os.path.getsize(os.path.join(self.raw_folder, name))]
                      for mate, name in enumerate(self.plan.raw_pairs[job], 1)}
        return job_fingerprint(self.sheet, self._groups[job], raw_inputs, self.settings, self._bowtie2_version,
                               off_tile=bool(self.plan.off_tile_files(job)), tile_rule=self.tile_rule_of(job))

    @contextmanager
    def _file_log(self):
        """Send this run's log lines to demux_logs/demux.log as well as wherever else logging goes."""
        handler = logging.FileHandler(os.path.join(self.folder.logs, LOG_FILE_NAME))
        handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
        previous_level = self.log.level
        self.log.setLevel(min(previous_level or logging.INFO, logging.INFO))
        self.log.addHandler(handler)
        try:
            yield
        finally:
            self.log.removeHandler(handler)
            handler.close()
            self.log.setLevel(previous_level)