"""The tileseq_demux command line.

    tileseq_demux -p sheet.csv -f raw_fastq/ -o demux/ [--threads N] [--resume | --force] ...

DemuxLauncher turns a command line into a run: it checks the inputs, makes the output plan and folder, runs the jobs with the
integrity check, and writes the manifest. The pieces do the work; this module only connects them, chooses the exit code and,
when something went wrong, says what to run next. bin/tileseq_demux calls it and nothing else.

Unlike bin/tileseq_mut it takes the arguments from argparse and nothing before it: with no arguments at all it prints
the usage and exits with 2, where reading sys.argv[1] first would fail with an IndexError.
"""
import argparse
import difflib
import logging
import os
import re
import shlex
import sys

from TileSeqDemux import __version__
from TileSeqDemux.align import AlignerError
from TileSeqDemux.classify import DEFAULT_POLICY, LIES_IN, OVERLAP, POLICIES, RULES, STRICT
from TileSeqDemux.jobs import LOGGER_NAME, DemuxJobManager, JobFailed, RunCancelled, RunSettings, SettingsError
from TileSeqDemux.output import AlreadyComplete, OutputFolder, OutputFolderError, OutputPlan, PlanError, RunMode
from TileSeqDemux.report import IntegrityChecker, IntegrityError, ReportError, RunFinisher, repository_state
from TileSeqDemux.sheet import switch_notice
from TileSeqDemux.validation import DemuxInputsValidator, InputValidationError, TileGeometryChecker

PROGRAM = "tileseq_demux"
LOG_LEVELS = ["DEBUG", "INFO", "WARNING", "ERROR"]
LOG_FORMAT = "%(asctime)s %(levelname)s %(message)s"

# What each kind of error ends the command with. The closest kind in the error's parent classes is used, so a new kind of
# error is one new line, and an error that is not here is a bug and shows its traceback.
EXIT_CODES = {
    AlreadyComplete: 0,                 # nothing to do is not a failure
    RunCancelled: 143,                  # before KeyboardInterrupt in meaning: it is the signal that scancel sends
    KeyboardInterrupt: 130,
    InputValidationError: 1,
    SettingsError: 1,
    OutputFolderError: 1,               # also ResumeRefused
    PlanError: 1,
    JobFailed: 1,
    AlignerError: 1,
    ReportError: 1,
    IntegrityError: 1,
}

# What to run next after each kind of failure: a line to say, and the flag to put on the command that failed (None: the same
# command). The refusals of OutputFolderError say what to do in their own messages, because which flag helps depends on the
# state of the folder: for a folder that tileseq_demux did not make, neither does.
RERUN = ("When that is fixed, run the same command again:", None)
FINISH = ("To finish the rest, run:", "--resume")
START_OVER = ("To start over, run:", "--force")
NEXT_STEPS = {
    InputValidationError: (RERUN,),
    SettingsError: (RERUN,),
    PlanError: (RERUN,),
    AlignerError: (RERUN,),
    JobFailed: (FINISH, START_OVER),
    IntegrityError: (FINISH, START_OVER),
    ReportError: (FINISH, START_OVER),
    RunCancelled: (FINISH, START_OVER),
    KeyboardInterrupt: (FINISH, START_OVER),
    OutputFolderError: (),
}
MODES = {"resume": RunMode.RESUME, "force": RunMode.FORCE}       # the flag that was given; with neither it is a new run
MODE_FLAGS = ("--resume", "--force")

EPILOG = """\
Read direction: like tileseq_mut, R1 is aligned to the forward strand and R2 to the reverse strand. If a library runs the
other way round, almost every pair comes out unmapped; --rc then aligns both strands of both mates, as tileseq_mut -rc does.

Exit codes: 0 done (also when nothing needed doing), 1 refused or failed (the message ends with the command to run next),
130 interrupted with Ctrl-C, 143 cancelled by SIGTERM, which is what scancel sends.
"""


def closest(table, error, default=None):
    """The entry of `table` for the nearest class among the error's parent classes, or `default`."""
    return next((table[kind] for kind in type(error).__mro__ if kind in table), default)


# A number after an option, such as -0.5, is a value and not an option that the parser does not know.
NEGATIVE_NUMBER = re.compile(r"^-\d")


class _Parser(argparse.ArgumentParser):
    """An ArgumentParser whose errors also name the words that it could not place, such as a mistyped option.

    argparse reports a missing required option before it reports a word it does not recognize, so a user who wrote
    --outptu is told only that -o/--output is missing. The note says what was not recognized, and which option it
    looks like."""

    unplaced_note = ""            # set before parsing, from describe_unplaced

    def error(self, message):
        if self.unplaced_note:
            # argparse's own "unrecognized arguments" says less than the note does, so the note takes its place
            if message.startswith("unrecognized arguments"):
                message = self.unplaced_note
            else:
                message = f"{message}. {self.unplaced_note}"
        super().error(message)

    def expand_attached_values(self, argv):
        """`argv` with every attached value, such as -fraw, written as two words, -f raw. argparse before Python 3.8 does
        not read the attached form when allow_abbrev is False, so the command line is made the same for every version.
        A value joined with = (--output=demux, -o=demux) is understood by every version and is left as it is."""
        known = self._option_string_actions
        expanded = []
        for word in argv:
            attached = len(word) > 2 and "=" not in word and word[:2] in known
            if attached and known[word[:2]].nargs != 0:             # a flag without a value, such as -v, is not split
                expanded += [word[:2], word[2:]]
            else:
                expanded.append(word)
        return expanded

    def describe_unplaced(self, argv):
        """A note about the words of `argv` that no option of this parser claims, or an empty string."""
        unknown, stray = self._unplaced_words(argv)
        reports = (("Not recognized: {}.", [self._with_suggestion(flag) for flag in unknown]),
                   ("No option in front of: {} (the sheet goes after -p, the FASTQ folder after -f, "
                    "the output folder after -o).", stray))
        return " ".join(template.format(", ".join(words)) for template, words in reports if words)

    def _unplaced_words(self, argv):
        """(the words that look like options but are not ours, the words with no option in front of them)."""
        unknown, stray, index = [], [], 0
        while index < len(argv):
            word = argv[index]
            action, value_inside = self._claimed_by(word)
            following = argv[index + 1] if index + 1 < len(argv) else None
            has_value_next = following is not None and not self._looks_like_option(following)
            if action is not None:                       # one of ours: the word after it is its value, if it needs one
                index += 2 if action.nargs != 0 and not value_inside and has_value_next else 1
            elif self._looks_like_option(word):
                unknown.append(word.split("=", 1)[0])
                index += 2 if "=" not in word and has_value_next else 1     # the word after an unknown option is its value
            else:
                stray.append(word)
                index += 1
        return unknown, stray

    def _claimed_by(self, word):
        """(the option that `word` belongs to, or None; whether its value is written inside the same word)."""
        known = self._option_string_actions              # every option string of the parser, and the action it belongs to
        name, equals, _ = word.partition("=")
        if name in known:
            return known[name], bool(equals)
        return None, False

    @staticmethod
    def _looks_like_option(word):
        return word.startswith("-") and word != "-" and not NEGATIVE_NUMBER.match(word)

    def _with_suggestion(self, flag):
        long_options = [name for name in self._option_string_actions if name.startswith("--")]
        close = difflib.get_close_matches(flag, long_options, n=1)
        return f"{flag} (did you mean {close[0]}?)" if close else flag


def _whole_number_from_1(text):
    """argparse type: a whole number of at least 1."""
    try:
        number = int(text)
    except ValueError:
        number = 0
    if number < 1:
        raise argparse.ArgumentTypeError(f"{text!r} is not a whole number of at least 1")
    return number


class DemuxLauncher:
    """Runs one tileseq_demux command line. `tool_checker` replaces the check for bowtie2 in tests."""

    def __init__(self, tool_checker=None):
        self.tool_checker = tool_checker

    # -- the command line --------------------------------------------------------------------------------------------
    def build_parser(self):
        parser = _Parser(
            prog=PROGRAM, allow_abbrev=False, formatter_class=argparse.RawDescriptionHelpFormatter, epilog=EPILOG,
            description="Split FASTQ pairs in which two tiles share one sequencing index into one pair per sample, "
                        "before tileseq_mut runs.")
        parser.add_argument("-p", "--param", required=True, help="the parameter sheet (CSV), with an Index Samples section")
        parser.add_argument("-f", "--fastq", required=True,
                            help="the folder with the raw FASTQ files; nothing in it is changed")
        parser.add_argument("-o", "--output", required=True,
                            help="the folder to make (unlike tileseq_mut's -o, it is made here); "
                                 "it must not be the FASTQ folder")
        parser.add_argument("--threads", type=int, default=1,
                            help="threads for each bowtie2 process; there are two for a job")
        parser.add_argument("--min-cover", type=float, help="override the sheet's Minimum coverage")
        parser.add_argument("--read-length", type=_whole_number_from_1,
                            help="the read length of the data, for the warning about two tiles of a group that lie too "
                                 "close; by default the longest of the first 1,000 reads of the files of each group")
        parser.add_argument("--ambiguous", choices=sorted(POLICIES), default=None,
                            help="what to do with a pair that more than one tile takes: both (write it to the files of "
                                 "every tile that takes it) or drop (write it to no tile); only the strict and overlap tile "
                                 "rules have such pairs; default: both with overlap, drop with strict")
        parser.add_argument("--tile-rule", choices=RULES, default=LIES_IN,
                            help="what says which tile takes a pair: lies-in (the pair goes to the tile it lies in, if "
                                 "tileseq_mut's own test passes for it), strict (each mate must also overlap the tile "
                                 "by the minimum coverage, as in 1.x) or overlap (the pair goes to every tile of its index "
                                 "group that at least one mate overlaps by one aligned base, with no other test; "
                                 "--min-cover is not used); default: lies-in")
        parser.add_argument("--rc", action="store_true", help="align both strands for both mates, like tileseq_mut -rc")
        off_tile = parser.add_mutually_exclusive_group()
        off_tile.add_argument("--no-off-tile", action="store_true",
                              help="do not write the off-tile files: the pairs that go to no tile (default: they are "
                                   "written, to off_tile/)")
        off_tile.add_argument("--off-tile", action="store_true",
                              help="does nothing: the off-tile files are written by default; kept so that scripts for "
                                   "tileseq_demux 1.1 still run")
        mode = parser.add_mutually_exclusive_group()
        mode.add_argument("--resume", action="store_true",
                          help="finish an unfinished run, redoing only what is not complete")
        mode.add_argument("--force", action="store_true", help="start over in a folder an earlier run made")
        parser.add_argument("--keep-tmp", action="store_true", help="keep the .tmp files of a job that failed")
        parser.add_argument("--verify-all", action="store_true", help="--resume also re-reads the files of finished jobs")
        parser.add_argument("--skip-verify", action="store_true",
                            help="do not re-read the new files before they get their names")
        parser.add_argument("--checksums", action="store_true", help="put a SHA-256 for every file in the manifest")
        parser.add_argument("--dry-run", action="store_true", help="check the inputs, print what would be written and stop")
        parser.add_argument("--bowtie2", default="bowtie2", help="the bowtie2 command (default: the one on the PATH)")
        parser.add_argument("--bowtie2-build", default="bowtie2-build",
                            help="the bowtie2-build command (default: the one on the PATH)")
        parser.add_argument("--log-level", default="INFO", choices=LOG_LEVELS,
                            help="what is shown on screen; the log file keeps INFO")
        parser.add_argument("-v", "--version", action="version", version=f"TileSeqDemux release {__version__}")
        return parser

    def parse(self, argv):
        """The parsed arguments of `argv`. A mistake ends the command with exit code 2 and a message that names what was not
        recognized."""
        parser = self.build_parser()
        words = parser.expand_attached_values(argv)
        parser.unplaced_note = parser.describe_unplaced(words)
        return parser.parse_args(words)

    # -- the exit code and what to say after a failure -------------------------------------------------------------------
    @staticmethod
    def exit_code_for(error):
        """The exit code for `error`, or None if this command does not know the kind of error."""
        return closest(EXIT_CODES, error)

    @staticmethod
    def command_with(argv, flag):
        """The command line that was given, with `flag` instead of --resume or --force, ready to be copied."""
        words = [PROGRAM] + [word for word in argv if word not in MODE_FLAGS] + ([flag] if flag else [])
        return " ".join(shlex.quote(word) for word in words)

    def explain(self, error, argv):
        """What to print for an error: its message, then the commands to run next."""
        lines = [str(error) or "interrupted"]
        for sentence, flag in closest(NEXT_STEPS, error, default=()):
            lines += [sentence, f"  {self.command_with(argv, flag)}"]
        return "\n".join(lines)

    # -- running -----------------------------------------------------------------------------------------------------
    def main(self, argv=None):
        """Run the command line `argv` (default: the real one) and return the exit code."""
        argv = sys.argv[1:] if argv is None else list(argv)
        args = self.parse(argv)
        with self._console_log(args.log_level):
            try:
                self.run(args, command=[PROGRAM] + argv)
            except BaseException as error:
                code = self.exit_code_for(error)
                if code is None:
                    raise
                print(self.explain(error, argv), file=sys.stdout if code == 0 else sys.stderr)
                return code
        return 0

    def run(self, args, command=None):
        """Do what the arguments ask for. Raises the errors that EXIT_CODES knows about."""
        sheet = DemuxInputsValidator(args.param, args.fastq, args.output, tool_checker=self.tool_checker).validate()
        for warning in sheet.warnings:
            print("warning:", warning)
        print("\n".join(sheet.describe(args.min_cover)))
        if not sheet.needs_demultiplexing:
            print("nothing to do: no samples share an index")
            return
        close_jobs, messages = self._tile_distance_messages(sheet, args)
        for message in messages:
            print(message)
        if args.off_tile:
            print("warning: --off-tile does nothing now: the off-tile files are written by default "
                  "(--no-off-tile skips them)")
        plan = OutputPlan.build(sheet, args.fastq, sorted(os.listdir(args.fastq)), off_tile=not args.no_off_tile)
        if args.dry_run:
            print("\n".join(plan.describe()))
            return
        folder = OutputFolder(args.output, plan)
        settings = RunSettings(threads=args.threads, min_cover=args.min_cover, ambiguous=args.ambiguous,
                               tile_rule=args.tile_rule,
                               keep_tmp=args.keep_tmp, both_strands=args.rc, bowtie2=args.bowtie2,
                               bowtie2_build=args.bowtie2_build, verify_all=args.verify_all, tool_version=__version__,
                               read_length=args.read_length)
        checker = None if args.skip_verify else IntegrityChecker(folder.path)
        manager = DemuxJobManager(sheet, plan, folder, args.fastq, settings,
                                  integrity_check=checker.check_job if checker else None,
                                  finished_check=checker.problems_in_finished_job if checker else None,
                                  code_state=repository_state, close_jobs=close_jobs)
        mode = next((MODES[name] for name in MODES if getattr(args, name)), RunMode.NEW)
        result = manager.run(mode)
        RunFinisher(sheet, plan, folder, args.fastq, settings, checker=checker, checksums=args.checksums,
                    command=command).finish(result)
        self._print_summary(folder, plan, result)

    @staticmethod
    def _tile_distance_messages(sheet, args):
        """(close_jobs, messages) about the jobs whose tiles lie so close that one pair can be counted for both. With the
        overlap rule such a job uses lies-in instead, whatever the policy, and there is a notice for each. With the strict
        rule and the policy both the jobs only get a warning. With lies-in, or strict and drop, no pair is written to two
        tiles and nothing is checked."""
        policy = args.ambiguous or DEFAULT_POLICY.get(args.tile_rule, "drop")
        checker = TileGeometryChecker(read_length=args.read_length)
        if args.tile_rule == OVERLAP:
            close, warnings = checker.close_jobs(sheet, args.fastq)
            return close, ["warning: " + warning for warning in warnings] + [
                "notice: " + switch_notice(distances[0]) for distances in close.values()]
        if args.tile_rule == STRICT and policy == "both":
            return {}, ["warning: " + warning for warning in checker.check(sheet, args.fastq)]
        return {}, []

    @staticmethod
    def _print_summary(folder, plan, result):
        print(f"run complete: {len(result.results)} job(s) run now, {len(result.skipped)} already complete")
        for job in plan.jobs:
            tally = folder.read_job_record(job)["tally"]
            print(f"  job {job}: {tally['pairs_in']:,} pairs in, {tally['assigned']:,} assigned, "
                  f"{tally['unassigned']:,} unassigned")
        print(f"manifest: {os.path.join(folder.path, 'demux_manifest.tsv')}")

    @staticmethod
    def _console_log(level_name):
        """A context in which the log goes to stderr at `level_name`. The log file of the run keeps INFO whatever this is."""
        return _ConsoleLog(level_name)


class _ConsoleLog:
    """Puts a stderr handler with its own level on the package's logger, and takes it and the logger's level away again."""

    def __init__(self, level_name):
        self.level = getattr(logging, level_name)
        self.logger = logging.getLogger(LOGGER_NAME)
        self.handler = logging.StreamHandler(sys.stderr)
        self.handler.setLevel(self.level)
        self.handler.setFormatter(logging.Formatter(LOG_FORMAT))
        self.previous_level = self.logger.level

    def __enter__(self):
        self.logger.setLevel(min(self.level, logging.INFO))        # DEBUG gets through; INFO always does, for the log file
        self.logger.addHandler(self.handler)
        return self

    def __exit__(self, *error):
        self.logger.removeHandler(self.handler)
        self.logger.setLevel(self.previous_level)


def main():
    """Run the command line that was typed and return the exit code. bin/tileseq_demux and python -m TileSeqDemux
    both start here."""
    return DemuxLauncher().main(sys.argv[1:])