"""A developer command that runs tileseq_demux from start to finish (slice F of ticket 1.4, the acceptance runs).

      python prototypes/demux/dev_run.py SHEET FASTQ_DIR -o OUTPUT [--threads N] [--min-cover C] [--resume | --force] ...

It only wires together what the earlier slices built: the input checks, the output plan and folder, the job manager with
the integrity checker, and the run finisher that writes the manifest. It has no logic of its own, so what it shows is
what the pieces do together on real files. Ticket 1.5 replaces it with the real command, with its own flags, exit codes and
README, and this file is deleted then. It lives in prototypes/demux/ and not in the package because it is temporary:
nothing in TileSeqDemux uses it and it is not installed with it. It finds the package in the checkout it sits in, so it can
be run from anywhere. The checks of the tools look for bowtie2 and bowtie2-build on the PATH.

Exit codes: 0 when the run completed, was already complete, or there was nothing to do; 1 for every refusal and failure,
with the reason printed; 130 after Ctrl-C and 143 after SIGTERM, which is what scancel sends.
"""
import argparse
import logging
import os
import sys

# This file is not in the package, so the checkout it sits in is put first on the path for the imports below.
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))

from TileSeqDemux.align import AlignerError
from TileSeqDemux.classify import POLICIES
from TileSeqDemux.jobs import DemuxJobManager, JobFailed, RunCancelled, RunSettings, SettingsError
from TileSeqDemux.output import AlreadyComplete, OutputFolder, OutputFolderError, OutputPlan, PlanError, RunMode
from TileSeqDemux.report import IntegrityChecker, IntegrityError, ReportError, RunFinisher
from TileSeqDemux.validation import DemuxInputsValidator, InputValidationError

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
MODES = {"resume": RunMode.RESUME, "force": RunMode.FORCE}       # the flag that was given; with neither it is a new run


def exit_code_for(error):
    """The exit code for `error`, or None if this command does not know the kind of error."""
    for kind in type(error).__mro__:
        if kind in EXIT_CODES:
            return EXIT_CODES[kind]
    return None


def build_parser():
    parser = argparse.ArgumentParser(description="Developer command: demultiplex pooled-index FASTQ files, end to end.")
    parser.add_argument("sheet", help="the parameter sheet, with an Index Samples section")
    parser.add_argument("fastq_dir", help="the folder with the raw FASTQ files")
    parser.add_argument("-o", "--output", required=True, help="the folder to make; it must not be the FASTQ folder")
    parser.add_argument("--threads", type=int, default=1, help="threads for each bowtie2 process; there are two for a job")
    parser.add_argument("--min-cover", type=float, help="override the sheet's Minimum coverage")
    parser.add_argument("--ambiguous", choices=sorted(POLICIES), default="drop", help="pairs that pass two tiles")
    parser.add_argument("--rc", action="store_true", help="align both strands for both mates, like tileseq_mut -rc")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--resume", action="store_true", help="finish an unfinished run, redoing only what is not complete")
    mode.add_argument("--force", action="store_true", help="start over in a folder an earlier run made")
    parser.add_argument("--keep-tmp", action="store_true", help="keep the .tmp files of a job that failed")
    parser.add_argument("--verify-all", action="store_true", help="--resume also re-reads the files of finished jobs")
    parser.add_argument("--skip-verify", action="store_true",
                        help="do not re-read the new files before they get their names")
    parser.add_argument("--checksums", action="store_true", help="put a SHA-256 for every file in the manifest")
    parser.add_argument("--dry-run", action="store_true", help="check the inputs, print what would be written and stop")
    parser.add_argument("--bowtie2", default="bowtie2", help="the bowtie2 command (the default is the one on the PATH)")
    parser.add_argument("--bowtie2-build", default="bowtie2-build", help="the bowtie2-build command")
    parser.add_argument("--log-level", default="INFO", choices=["DEBUG", "INFO", "WARNING", "ERROR"])
    return parser


def run(args, tool_checker=None, command=None):
    """Do what the arguments ask for. Raises the errors that EXIT_CODES knows about."""
    sheet = DemuxInputsValidator(args.sheet, args.fastq_dir, args.output, tool_checker=tool_checker).validate()
    for warning in sheet.warnings:
        print("warning:", warning)
    print("\n".join(sheet.describe(args.min_cover)))
    if not sheet.needs_demultiplexing:
        print("nothing to do: no samples share an index")
        return
    plan = OutputPlan.build(sheet, args.fastq_dir, sorted(os.listdir(args.fastq_dir)))
    if args.dry_run:
        print("\n".join(plan.describe()))
        return
    folder = OutputFolder(args.output, plan)
    settings = RunSettings(threads=args.threads, min_cover=args.min_cover, ambiguous=args.ambiguous, keep_tmp=args.keep_tmp,
                           both_strands=args.rc, bowtie2=args.bowtie2, bowtie2_build=args.bowtie2_build,
                           verify_all=args.verify_all)
    checker = None if args.skip_verify else IntegrityChecker(folder.path)
    manager = DemuxJobManager(sheet, plan, folder, args.fastq_dir, settings,
                              integrity_check=checker.check_job if checker else None,
                              finished_check=checker.problems_in_finished_job if checker else None)
    mode = next((MODES[name] for name in MODES if getattr(args, name)), RunMode.NEW)
    result = manager.run(mode)
    RunFinisher(sheet, plan, folder, args.fastq_dir, settings, checker=checker, checksums=args.checksums,
                command=command).finish(result)
    print_summary(folder, plan, result)


def print_summary(folder, plan, result):
    print(f"run complete: {len(result.results)} job(s) run now, {len(result.skipped)} already complete")
    for job in plan.jobs:
        tally = folder.read_job_record(job)["tally"]
        print(f"  job {job}: {tally['pairs_in']:,} pairs in, {tally['assigned']:,} assigned, "
              f"{tally['unassigned']:,} unassigned")
    print(f"manifest: {os.path.join(folder.path, 'demux_manifest.tsv')}")


def main(argv=None, tool_checker=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    args = build_parser().parse_args(argv)
    logging.basicConfig(level=args.log_level, format="%(asctime)s %(levelname)s %(message)s")
    try:
        run(args, tool_checker, command=["tileseq_demux (developer command)"] + argv)
    except BaseException as error:
        code = exit_code_for(error)
        if code is None:
            raise
        print(str(error) or "interrupted", file=sys.stdout if code == 0 else sys.stderr)
        return code
    return 0


if __name__ == "__main__":
    sys.exit(main())