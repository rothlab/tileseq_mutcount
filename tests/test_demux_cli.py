# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for the tileseq_demux command line (ticket 1.5): that it wires the pieces in the right order, that each flag reaches
the piece it is for, that every refusal and failure ends it with the right exit code and a reason, and that a failure ends
with the exact command to run next. They use a stand-in for bowtie2 (standin_aligner.py), so nothing here needs the real tool.

Run with:  python -m pytest tests/test_demux_cli.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import argparse
import contextlib
import io
import logging
import os
import re
import shlex
import unittest
from unittest import mock

from TileSeqDemux import __version__
from TileSeqDemux import cli as C
from TileSeqDemux import jobs as J
from TileSeqDemux import output as O
from TileSeqDemux import report as R
from test_demux_jobs import FILES_97, FILES_98, RunTestCase
from test_demux_report import damage_in_the_middle
from test_demux_sheet import make_sheet
from test_demux_validation import good_tool_checker


class CliTestCase(RunTestCase):
    def setUp(self):
        super().setUp()
        self.sheet_path = os.path.join(self.root, "sheet.csv")
        self.touch(self.sheet_path, make_sheet())

    def command(self, *extra, sheet=None):
        return ["-p", sheet or self.sheet_path, "-f", self.raw, "-o", self.out, "--bowtie2", self.standin.bowtie2,
                "--bowtie2-build", self.standin.build, "--log-level", "ERROR", *extra]

    def run_command(self, *extra, sheet=None):
        """Run the command and return (exit code, what it printed, what it printed as errors)."""
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = C.DemuxLauncher(tool_checker=good_tool_checker()).main(self.command(*extra, sheet=sheet))
        return code, out.getvalue(), err.getvalue()

    def manifest_text(self):
        with open(self.path(O.MANIFEST_NAME)) as handle:
            return handle.read()

    def run_record(self):
        folder = O.OutputFolder(self.out, O.OutputPlan.build(self.parsed_sheet(), self.raw, sorted(os.listdir(self.raw))))
        return folder._read_json(folder.run_record)

    def parsed_sheet(self):
        from TileSeqDemux.sheet import SheetReader
        return SheetReader().read(self.sheet_path)

    def interrupted_run(self):
        """A run in which job 98 failed, so the folder is unfinished and job 97 is complete."""
        with mock.patch.object(J.DemuxJobManager, "_run_and_commit", autospec=True,
                               side_effect=self.fail_second_job()):
            code, _, _ = self.run_command()
        self.assertEqual(code, 1)

    def fail_second_job(self):
        original = J.DemuxJobManager._run_and_commit

        def run(manager, job):
            if job == "98":
                raise J.JobCheckError("stopped for the test")
            return original(manager, job)
        return run


class NormalRunTests(CliTestCase):
    def test_a_run_completes_and_exits_0(self):
        code, out, err = self.run_command()
        self.assertEqual((code, err), (0, ""))
        self.assertIn("run complete: 2 job(s) run now, 0 already complete", out)

    def test_the_folder_is_complete_and_has_everything(self):
        self.run_command()
        folder = O.OutputFolder(self.out, O.OutputPlan.build(self.parsed_sheet(), self.raw, sorted(os.listdir(self.raw))))
        self.assertEqual(folder.state, O.FolderState.COMPLETE)
        for name in FILES_97 + FILES_98 + [O.MANIFEST_NAME]:
            self.assertTrue(os.path.isfile(self.path(name)), name)
        self.assertTrue(os.path.islink(self.path("99_S99_R1_001.fastq.gz")))
        self.assertFalse(os.path.exists(self.path(O.MARKER_NAME)))

    def test_it_prints_the_sheets_tiles_and_a_line_for_each_job(self):
        _, out, _ = self.run_command()
        self.assertIn("minimum coverage 0.9, CDS start 111", out)
        self.assertIn("job 97: 9 pairs in, 5 assigned, 4 unassigned", out)
        self.assertIn("job 98: 4 pairs in, 4 assigned, 0 unassigned", out)
        self.assertIn("manifest:", out)

    def test_the_manifest_is_the_one_the_finisher_writes(self):
        self.run_command()
        self.assertIn("## categories", self.manifest_text())
        self.assertIn("97\toff_tile\t1\t11.11", self.manifest_text())

    def test_the_command_is_recorded_in_the_run_record(self):
        self.run_command("--threads", "2")
        command = self.run_record()["command"]
        self.assertEqual(command[0], "tileseq_demux")
        self.assertIn("--threads", command)

    def test_nothing_is_left_running_or_unfinished(self):
        self.run_command()
        self.assertEqual([name for name in os.listdir(self.out) if name.endswith(".tmp")], [])


class FlagTests(CliTestCase):
    def test_threads_reach_bowtie2(self):
        self.run_command("--threads", "3")
        self.assertTrue(all("-p 3" in call for call in self.standin.calls()))

    def test_rc_reaches_bowtie2_and_the_run_record(self):
        self.run_command("--rc")
        self.assertFalse(any("--norc" in call or "--nofw" in call for call in self.standin.calls()))
        self.assertIn("both strands for both mates", self.manifest_text())

    def test_min_cover_reaches_the_classifier_and_the_printed_tiles(self):
        _, out, _ = self.run_command("--min-cover", "0.5")
        self.assertIn("minimum coverage 0.5", out)
        self.assertEqual(self.run_record()["settings"]["min_cover"], 0.5)

    def test_ambiguous_reaches_the_run_record(self):
        self.run_command("--ambiguous", "both")
        self.assertEqual(self.run_record()["settings"]["ambiguous"], "both")

    def test_the_tile_rule_is_lies_in_unless_asked(self):
        self.run_command()
        self.assertEqual(self.run_record()["settings"]["tile_rule"], "lies-in")
        self.assertIn("# tile rule: lies-in", self.manifest_text())

    def test_tile_rule_strict_reaches_the_run_record_and_the_manifest(self):
        code, _, _ = self.run_command("--tile-rule", "strict")
        self.assertEqual(code, 0)
        self.assertEqual(self.run_record()["settings"]["tile_rule"], "strict")
        self.assertIn("# tile rule: strict", self.manifest_text())

    def test_the_help_says_which_rule_is_the_default_and_the_parser_agrees(self):
        parser = C.DemuxLauncher().build_parser()
        self.assertEqual(parser.parse_args(self.command()).tile_rule, "lies-in")
        self.assertEqual(parser.parse_args(self.command("--tile-rule", "strict")).tile_rule, "strict")
        self.assertIn("default: lies-in", " ".join(parser.format_help().split()))      # the help is wrapped

    def test_an_unknown_tile_rule_is_refused(self):
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as caught:
                C.DemuxLauncher().build_parser().parse_args(self.command("--tile-rule", "loose"))
        self.assertEqual(caught.exception.code, 2)

    def test_checksums_reach_the_manifest(self):
        self.run_command("--checksums")
        self.assertIn("r1_sha256", self.manifest_text())
        self.assertTrue(self.run_record()["checksums"])

    def test_without_checksums_the_manifest_has_none(self):
        self.run_command()
        self.assertNotIn("r1_sha256", self.manifest_text())

    def test_skip_verify_switches_the_integrity_check_off_and_says_so(self):
        self.run_command("--skip-verify")
        self.assertEqual(self.run_record()["verification"]["new_files"], "not re-read (checking was switched off)")

    def test_the_integrity_check_is_on_by_default(self):
        self.run_command()
        self.assertEqual(self.run_record()["verification"]["new_files"], "re-read before they got their final names")

    def test_dry_run_prints_the_plan_and_writes_nothing(self):
        code, out, _ = self.run_command("--dry-run")
        self.assertEqual(code, 0)
        self.assertIn("job 97: reads 97_S97_R1_001.fastq.gz and 97_S97_R2_001.fastq.gz", out)
        self.assertIn("links to raw files", out)
        self.assertFalse(os.path.exists(self.out))
        self.assertEqual(self.standin.calls(), [])

    def test_resume_and_force_cannot_be_given_together(self):
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as caught:
                C.DemuxLauncher().build_parser().parse_args(self.command("--resume", "--force"))
        self.assertEqual(caught.exception.code, 2)

    def test_keep_tmp_reaches_the_job_manager(self):
        stop = mock.patch.object(J.DemuxJobManager, "__init__", side_effect=RuntimeError("stop here"), autospec=True)
        with stop as patched:
            with self.assertRaises(RuntimeError):
                self.run_command("--keep-tmp", "--verify-all", "--threads", "5")
        settings = patched.call_args[0][5]
        self.assertEqual((settings.keep_tmp, settings.verify_all, settings.threads), (True, True, 5))


class NothingToDoTests(CliTestCase):
    def test_a_sheet_without_an_index_samples_section_does_nothing_and_exits_0(self):
        plain = os.path.join(self.root, "plain.csv")
        self.touch(plain, make_sheet(index=False))
        code, out, _ = self.run_command(sheet=plain)
        self.assertEqual(code, 0)
        self.assertIn("nothing to do: no samples share an index", out)
        self.assertFalse(os.path.exists(self.out))

    def test_a_sheet_without_an_index_samples_section_says_so_as_a_warning(self):
        plain = os.path.join(self.root, "plain.csv")
        self.touch(plain, make_sheet(index=False))
        _, out, _ = self.run_command(sheet=plain)
        self.assertIn("warning:", out)


class RefusalTests(CliTestCase):
    def test_an_input_problem_exits_1_and_says_what_it_is(self):
        code, _, err = self.run_command(sheet=os.path.join(self.root, "missing.csv"))
        self.assertEqual(code, 1)
        self.assertIn("missing.csv", err)

    def test_a_bad_setting_exits_1_before_the_folder_is_made(self):
        code, _, err = self.run_command("--min-cover", "1.5")
        self.assertEqual(code, 1)
        self.assertIn("min_cover must be above 0 and at most 1, not 1.5", err)
        self.assertFalse(os.path.exists(self.out))

    def test_the_raw_folder_as_output_exits_1(self):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = C.DemuxLauncher(tool_checker=good_tool_checker()).main(
                ["-p", self.sheet_path, "-f", self.raw, "-o", self.raw, "--log-level", "ERROR"])
        self.assertEqual(code, 1)
        self.assertIn("same folder as the raw FASTQ folder", err.getvalue())

    def test_a_file_where_the_fastq_folder_should_be_exits_1_and_says_it_is_not_a_folder(self):
        argv = self.command()
        argv[argv.index("-f") + 1] = self.sheet_path
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = C.DemuxLauncher(tool_checker=good_tool_checker()).main(argv)
        self.assertEqual(code, 1)
        self.assertIn("is not a folder", err.getvalue())
        self.assertNotIn("does not exist", err.getvalue())

    def test_an_unfinished_folder_is_refused_without_a_flag_and_the_message_names_the_flags(self):
        self.interrupted_run()
        code, _, err = self.run_command()
        self.assertEqual(code, 1)
        self.assertIn("--resume", err)
        self.assertIn("--force", err)

    def test_a_complete_folder_is_refused_without_a_flag(self):
        self.run_command()
        code, _, err = self.run_command()
        self.assertEqual(code, 1)
        self.assertIn("already holds a complete run", err)

    def test_a_folder_that_is_not_ours_is_refused_even_with_force(self):
        os.mkdir(self.out)
        self.touch(os.path.join(self.out, "notes.txt"), "mine")
        code, _, err = self.run_command("--force")
        self.assertEqual(code, 1)
        self.assertIn("was not made by tileseq_demux", err)
        self.assertTrue(os.path.isfile(os.path.join(self.out, "notes.txt")))


class FailureTests(CliTestCase):
    def test_a_failed_job_exits_1_and_names_the_job_and_how_to_go_on(self):
        self.standin.set_mode(exit_code=3)
        code, _, err = self.run_command()
        self.assertEqual(code, 1)
        self.assertIn("job 97 failed: bowtie2 for R1 exited with code 3", err)
        self.assertIn("--resume", err)
        self.assertTrue(os.path.exists(self.path(O.MARKER_NAME)))

    def test_a_missing_bowtie2_exits_1(self):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = C.DemuxLauncher(tool_checker=good_tool_checker()).main(
                self.command() + ["--bowtie2", os.path.join(self.root, "nope")])
        self.assertEqual(code, 1)
        self.assertIn("cannot run", err.getvalue())

    def test_an_error_this_command_does_not_know_shows_its_traceback(self):
        with mock.patch.object(J.DemuxJobManager, "run", side_effect=ZeroDivisionError("a bug")):
            with self.assertRaises(ZeroDivisionError):
                self.run_command()

    def test_an_interrupt_exits_130(self):
        with mock.patch.object(J.DemuxJobManager, "run", side_effect=KeyboardInterrupt()):
            code, _, err = self.run_command()
        self.assertEqual((code, err.splitlines()[0]), (130, "interrupted"))

    def test_a_cancellation_by_signal_exits_143_and_says_which_signal(self):
        with mock.patch.object(J.DemuxJobManager, "run", side_effect=J.RunCancelled("cancelled by signal SIGTERM")):
            code, _, err = self.run_command()
        self.assertEqual((code, err.splitlines()[0]), (143, "cancelled by signal SIGTERM"))


class ResumeTests(CliTestCase):
    def test_resume_finishes_only_what_is_left(self):
        self.interrupted_run()
        started = len(self.standin.calls())
        code, out, _ = self.run_command("--resume")
        self.assertEqual(code, 0)
        self.assertIn("run complete: 1 job(s) run now, 1 already complete", out)
        self.assertEqual(len(self.standin.calls()) - started, 2)                  # only job 98's two mates were started

    def test_a_resumed_folder_is_complete(self):
        self.interrupted_run()
        self.run_command("--resume")
        self.assertTrue(os.path.isfile(self.path(O.MANIFEST_NAME)))
        self.assertFalse(os.path.exists(self.path(O.MARKER_NAME)))

    def test_resume_on_a_complete_folder_says_there_is_nothing_to_do_and_exits_0(self):
        self.run_command()
        code, out, _ = self.run_command("--resume")
        self.assertEqual(code, 0)
        self.assertIn("nothing to do", out)

    def test_resume_with_other_settings_is_refused_and_says_what_changed(self):
        self.interrupted_run()
        code, _, err = self.run_command("--resume", "--min-cover", "0.7")
        self.assertEqual(code, 1)
        self.assertIn("min_cover was 0.9, now 0.7", err)

    def test_force_starts_over(self):
        self.run_command()
        code, out, _ = self.run_command("--force")
        self.assertEqual(code, 0)
        self.assertIn("run complete: 2 job(s) run now, 0 already complete", out)

    def test_verify_all_refuses_a_damaged_finished_file_that_has_its_size(self):
        self.interrupted_run()
        damage_in_the_middle(self.path("193_S193_R1_001.fastq.gz"))
        code, _, err = self.run_command("--resume", "--verify-all")
        self.assertEqual(code, 1)
        self.assertIn("193_S193_R1_001.fastq.gz and 193_S193_R2_001.fastq.gz cannot be read", err)

    def test_without_verify_all_the_same_damage_is_not_noticed(self):
        self.interrupted_run()
        damage_in_the_middle(self.path("193_S193_R1_001.fastq.gz"))
        code, _, _ = self.run_command("--resume")
        self.assertEqual(code, 0)


class ExitCodeTests(unittest.TestCase):
    def test_each_kind_of_error_has_its_code(self):
        cases = [(O.AlreadyComplete("x"), 0), (J.RunCancelled("x"), 143), (KeyboardInterrupt(), 130),
                 (J.JobFailed("97", "x", 0, 2), 1), (J.SettingsError(["x"]), 1), (O.OutputFolderError("x"), 1),
                 (J.ResumeRefused("x"), 1), (O.PlanError("x"), 1), (R.IntegrityError(["x"]), 1), (R.ReportError("x"), 1)]
        for error, code in cases:
            with self.subTest(type(error).__name__):
                self.assertEqual(C.DemuxLauncher.exit_code_for(error), code)

    def test_an_already_complete_folder_is_not_a_failure_although_it_is_a_folder_error(self):
        self.assertIsInstance(O.AlreadyComplete("x"), O.OutputFolderError)
        self.assertEqual(C.DemuxLauncher.exit_code_for(O.AlreadyComplete("x")), 0)

    def test_an_unknown_error_has_no_code(self):
        self.assertIsNone(C.DemuxLauncher.exit_code_for(ZeroDivisionError()))


class NextStepTests(CliTestCase):
    """Every failure ends with the exact command to run next, or says in its own message what to do."""

    def expected(self, flag=None, *extra, sheet=None):
        """The line a failure should end with: the command that was run, with `flag` instead of --resume or --force."""
        given = [word for word in self.command(*extra, sheet=sheet) if word not in ("--resume", "--force")]
        words = ["tileseq_demux"] + given + ([flag] if flag else [])
        return "  " + " ".join(shlex.quote(word) for word in words)

    @staticmethod
    def command_lines(text):
        return [line for line in text.splitlines() if line.startswith("  tileseq_demux")]

    def test_a_failed_job_ends_with_the_commands_to_finish_and_to_start_over(self):
        self.standin.set_mode(exit_code=3)
        code, _, err = self.run_command()
        self.assertEqual(code, 1)
        self.assertEqual(err.rstrip().splitlines()[-4:], ["To finish the rest, run:", self.expected("--resume"),
                                                          "To start over, run:", self.expected("--force")])

    def test_a_flag_that_was_given_is_replaced_and_not_repeated(self):
        self.interrupted_run()
        self.standin.set_mode(exit_code=3)
        code, _, err = self.run_command("--resume")
        self.assertEqual(code, 1)
        finish, start_over = self.command_lines(err)
        self.assertEqual((finish, start_over), (self.expected("--resume", "--resume"), self.expected("--force", "--resume")))
        self.assertEqual(finish.split().count("--resume"), 1)
        self.assertNotIn("--resume", start_over.split())

    def test_an_input_problem_ends_with_the_same_command_to_run_again(self):
        missing = os.path.join(self.root, "missing.csv")
        code, _, err = self.run_command(sheet=missing)
        self.assertEqual(code, 1)
        self.assertEqual(err.rstrip().splitlines()[-2:],
                         ["When that is fixed, run the same command again:", self.expected(sheet=missing)])

    def test_a_bad_setting_ends_with_the_same_command_to_run_again(self):
        code, _, err = self.run_command("--min-cover", "1.5")
        self.assertEqual(code, 1)
        self.assertEqual(err.rstrip().splitlines()[-2:],
                         ["When that is fixed, run the same command again:", self.expected(None, "--min-cover", "1.5")])

    def test_an_interrupt_ends_with_the_commands_to_finish_and_to_start_over(self):
        with mock.patch.object(J.DemuxJobManager, "run", side_effect=KeyboardInterrupt()):
            code, _, err = self.run_command()
        self.assertEqual(code, 130)
        self.assertEqual(err.splitlines(), ["interrupted", "To finish the rest, run:", self.expected("--resume"),
                                            "To start over, run:", self.expected("--force")])

    def test_a_cancellation_by_signal_ends_with_the_commands_to_finish_and_to_start_over(self):
        with mock.patch.object(J.DemuxJobManager, "run", side_effect=J.RunCancelled("cancelled by signal SIGTERM")):
            code, _, err = self.run_command()
        self.assertEqual(code, 143)
        self.assertEqual(err.splitlines(), ["cancelled by signal SIGTERM", "To finish the rest, run:",
                                            self.expected("--resume"), "To start over, run:", self.expected("--force")])

    def test_a_refusal_about_an_unfinished_folder_names_the_flags_itself(self):
        self.interrupted_run()
        _, _, err = self.run_command()
        self.assertEqual(self.command_lines(err), [])
        self.assertIn("Rerun with --resume to finish the rest, or with --force to start over.", err)

    def test_a_refusal_about_a_complete_folder_names_the_way_on_itself(self):
        self.run_command()
        _, _, err = self.run_command()
        self.assertEqual(self.command_lines(err), [])
        self.assertIn("Use --force to start over, or choose another folder.", err)

    def test_a_refusal_about_a_folder_that_is_not_ours_does_not_suggest_a_flag_that_would_not_help(self):
        os.mkdir(self.out)
        self.touch(os.path.join(self.out, "notes.txt"), "mine")
        _, _, err = self.run_command("--force")
        self.assertEqual(self.command_lines(err), [])
        self.assertIn("Choose another folder", err)

    def test_a_refusal_to_resume_with_other_settings_says_how_to_go_on_itself(self):
        self.interrupted_run()
        _, _, err = self.run_command("--resume", "--min-cover", "0.7")
        self.assertEqual(self.command_lines(err), [])
        self.assertIn("Use --force to start over", err)

    def test_nothing_to_do_is_not_followed_by_commands(self):
        self.run_command()
        code, out, err = self.run_command("--resume")
        self.assertEqual((code, err), (0, ""))
        self.assertIn("nothing to do", out)
        self.assertEqual(self.command_lines(out), [])

    def test_a_path_with_a_space_is_quoted_so_that_the_command_can_be_copied(self):
        spaced = os.path.join(self.root, "my sheet.csv")
        self.touch(spaced, make_sheet())
        self.standin.set_mode(exit_code=3)
        _, _, err = self.run_command(sheet=spaced)
        self.assertIn(self.expected("--resume", sheet=spaced), err)
        self.assertIn("'" + spaced + "'", err)

    def test_options_cannot_be_abbreviated(self):
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as caught:
                C.DemuxLauncher().build_parser().parse_args(self.command("--res"))
        self.assertEqual(caught.exception.code, 2)


class LogTests(CliTestCase):
    @staticmethod
    def logger():
        return logging.getLogger(J.LOGGER_NAME)

    def log_file_text(self):
        with open(os.path.join(self.out, "demux_logs", "demux.log")) as handle:
            return handle.read()

    def test_the_log_file_keeps_info_lines_while_the_screen_shows_only_errors(self):
        code, _, err = self.run_command()                       # the command has --log-level ERROR
        self.assertEqual((code, err), (0, ""))
        self.assertIn("run new: 2 jobs", self.log_file_text())
        self.assertIn("job 97: complete", self.log_file_text())

    def test_the_screen_shows_info_lines_by_default(self):
        argv = self.command()
        position = argv.index("--log-level")
        del argv[position:position + 2]
        err = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err):
            code = C.DemuxLauncher(tool_checker=good_tool_checker()).main(argv)
        self.assertEqual(code, 0)
        self.assertIn("run new: 2 jobs", err.getvalue())
        self.assertIn("job 97: complete", err.getvalue())

    def start_from_a_known_logger(self):
        """The logger at a level that a run would change, so that a level that is not put back can be seen."""
        logger = self.logger()
        self.addCleanup(logger.setLevel, logger.level)
        logger.setLevel(logging.WARNING)
        return list(logger.handlers), logger.level

    def test_nothing_is_left_on_the_logger_after_a_run(self):
        before = self.start_from_a_known_logger()
        self.run_command()
        self.assertEqual((list(self.logger().handlers), self.logger().level), before)

    def test_nothing_is_left_on_the_logger_after_a_failure(self):
        before = self.start_from_a_known_logger()
        self.standin.set_mode(exit_code=3)
        self.run_command()
        self.assertEqual((list(self.logger().handlers), self.logger().level), before)


class RecordedTests(CliTestCase):
    def test_the_run_record_has_the_version_of_the_package(self):
        self.run_command()
        self.assertEqual(self.run_record()["tool_version"], __version__)

    def test_the_version_is_at_least_2_because_the_default_output_changed(self):
        self.assertGreaterEqual(int(__version__.split(".")[0]), 2)

    def test_a_run_with_another_tool_version_cannot_be_resumed(self):
        self.interrupted_run()
        with mock.patch.object(C, "__version__", "9.9.9"):
            code, _, err = self.run_command("--resume")
        self.assertEqual(code, 1)
        self.assertIn(f'tool_version was "{__version__}", now "9.9.9"', err)

class CodeStateTests(CliTestCase):
    """The run record names the code that worked on a run, and --resume warns when it was other code."""

    @staticmethod
    def code(commit, dirty=False):
        return mock.patch.object(C, "repository_state", return_value={"commit": commit, "dirty": dirty})

    def log_file_text(self):
        with open(os.path.join(self.out, "demux_logs", "demux.log")) as handle:
            return handle.read()

    def test_a_run_records_the_commit_of_the_code(self):
        with self.code("c" * 40):
            self.run_command()
        entry = self.run_record()["code_history"][0]
        self.assertEqual((entry["event"], entry["git_commit"], entry["git_dirty"]), ("new", "c" * 40, False))

    def test_resuming_with_other_code_warns_on_the_screen_when_warnings_are_shown(self):
        with self.code("a" * 40):
            self.interrupted_run()
        with self.code("b" * 40):
            code, _, err = self.run_command("--resume", "--log-level", "WARNING")
        self.assertEqual(code, 0)
        self.assertIn("is being resumed with commit " + "b" * 10, err)

    def test_the_warning_is_kept_in_the_log_file_when_the_screen_shows_only_errors(self):
        with self.code("a" * 40):
            self.interrupted_run()
        with self.code("b" * 40):
            code, _, err = self.run_command("--resume")                  # the command has --log-level ERROR
        self.assertEqual((code, err), (0, ""))
        self.assertIn("is being resumed with commit " + "b" * 10, self.log_file_text())

    def test_resuming_with_the_same_code_does_not_warn(self):
        with self.code("a" * 40):
            self.interrupted_run()
            code, _, err = self.run_command("--resume", "--log-level", "WARNING")
        self.assertEqual((code, err), (0, ""))
        self.assertEqual([entry["event"] for entry in self.run_record()["code_history"]], ["new", "resume"])

class AttachedValueTests(CliTestCase):
    """A value written against its option, -fraw, is the same as -f raw on every Python version."""

    def attached(self):
        return [f"-p{self.sheet_path}", f"-f{self.raw}", f"-o{self.out}", "--bowtie2", self.standin.bowtie2,
                "--bowtie2-build", self.standin.build, "--log-level", "ERROR"]

    @staticmethod
    def run_words(argv):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = C.DemuxLauncher(tool_checker=good_tool_checker()).main(argv)
        return code, out.getvalue(), err.getvalue()

    def test_a_run_with_the_values_attached_works_like_one_with_spaces(self):
        code, out, err = self.run_words(self.attached())
        self.assertEqual((code, err), (0, ""))
        self.assertIn("run complete: 2 job(s) run now, 0 already complete", out)

    @unittest.skipUnless(hasattr(argparse.ArgumentParser, "_get_option_tuples"), "this argparse has no _get_option_tuples")
    def test_the_values_are_understood_where_argparse_cannot_read_them(self):
        """Python 3.7, which the cluster runs, does not read -fraw when allow_abbrev is False; this imitates that."""
        with mock.patch.object(argparse.ArgumentParser, "_get_option_tuples", return_value=[]):
            code, out, err = self.run_words(self.attached())
        self.assertEqual((code, err), (0, ""))
        self.assertIn("run complete: 2 job(s) run now, 0 already complete", out)

    def test_the_next_command_keeps_the_words_as_they_were_typed(self):
        argv = self.attached()
        missing = os.path.join(self.root, "no_such_folder")
        argv[1] = f"-f{missing}"
        code, _, err = self.run_words(argv)
        self.assertEqual(code, 1)
        self.assertIn(f"-f{missing} ", err.rstrip().splitlines()[-1])
        self.assertNotIn(f"-f {missing}", err)

    def test_each_attached_value_is_written_as_two_words(self):
        parser = C.DemuxLauncher().build_parser()
        self.assertEqual(parser.expand_attached_values(["-psheet.csv", "-fraw", "-oout", "--rc"]),
                         ["-p", "sheet.csv", "-f", "raw", "-o", "out", "--rc"])

    def test_other_words_are_left_alone(self):
        words = ["--output=demux", "-o=demux", "--min-cover", "-0.5", "-v", "-vx", "-zzz", "plain", "--threads", "4", "-p"]
        self.assertEqual(C.DemuxLauncher().build_parser().expand_attached_values(words), words)

class UsageTests(unittest.TestCase):
    FULL = ["-p", "sheet.csv", "-f", "raw", "-o", "out"]

    def call(self, argv):
        """Run main() with `argv`, which has to end in SystemExit. Returns (exit code, what it printed, what it printed as errors)."""
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            with self.assertRaises(SystemExit) as caught:
                C.DemuxLauncher().main(argv)
        return caught.exception.code, out.getvalue(), err.getvalue()

    def test_version_prints_the_release_and_exits_0(self):
        for flag in ("--version", "-v"):
            with self.subTest(flag):
                self.assertEqual(self.call([flag])[:2], (0, f"TileSeqDemux release {__version__}\n"))

    def test_the_version_is_a_release_number(self):
        self.assertRegex(__version__, r"^\d+\.\d+\.\d+$")

    def test_no_arguments_print_the_usage_and_exit_2(self):
        code, _, err = self.call([])
        self.assertEqual(code, 2)
        self.assertIn("usage: tileseq_demux", err)
        self.assertIn("the following arguments are required", err)

    def test_each_of_the_three_required_options_is_required(self):
        for option, long_name in (("-p", "--param"), ("-f", "--fastq"), ("-o", "--output")):
            with self.subTest(option):
                position = self.FULL.index(option)
                argv = self.FULL[:position] + self.FULL[position + 2:]
                code, _, err = self.call(argv)
                self.assertEqual(code, 2)
                self.assertIn(long_name, err)

    def test_the_help_names_every_option_the_read_direction_and_the_exit_codes(self):
        code, out, _ = self.call(["--help"])
        self.assertEqual(code, 0)
        options = ("--param", "--fastq", "--output", "--threads", "--min-cover", "--ambiguous", "--rc", "--resume", "--force",
                   "--keep-tmp", "--verify-all", "--skip-verify", "--checksums", "--dry-run", "--log-level", "--version")
        for option in options:
            with self.subTest(option):
                self.assertIn(option, out)
        self.assertIn("R1 is aligned to the forward strand and R2 to the reverse strand", out)
        self.assertIn("Exit codes", out)

    def test_the_options_of_the_old_design_are_gone(self):
        _, out, _ = self.call(["--help"])
        for gone in ("--min-identity", "--min-aligned-frac"):
            self.assertNotIn(gone, out)

    def test_a_mistyped_option_is_named_with_the_one_it_looks_like(self):
        code, _, err = self.call(["-p", "sheet.csv", "-f", "raw", "--outptu", "demux"])
        self.assertEqual(code, 2)
        self.assertIn("the following arguments are required: -o/--output", err)
        self.assertIn("Not recognized: --outptu (did you mean --output?).", err)
        self.assertNotIn("No option in front of", err)             # demux is the value of --outptu, not a word on its own

    def test_an_abbreviation_is_named_with_the_full_option(self):
        _, _, err = self.call(["-p", "sheet.csv", "-f", "raw", "--out", "demux"])
        self.assertIn("Not recognized: --out (did you mean --output?).", err)

    def test_an_option_that_is_like_none_of_ours_is_named_without_a_guess(self):
        code, _, err = self.call(self.FULL + ["--zzzzzz"])
        self.assertEqual(code, 2)
        self.assertIn("Not recognized: --zzzzzz.", err)
        self.assertNotIn("did you mean", err)

    def test_the_note_takes_the_place_of_argparses_unrecognized_arguments(self):
        _, _, err = self.call(self.FULL + ["--thread", "4"])
        self.assertIn("Not recognized: --thread (did you mean --threads?).", err)
        self.assertNotIn("unrecognized arguments", err)
        self.assertNotIn("No option in front of", err)

    def test_words_with_no_option_in_front_are_named_and_the_options_are_explained(self):
        _, _, err = self.call(["sheet.csv", "raw", "-o", "demux"])
        self.assertIn("the following arguments are required: -p/--param, -f/--fastq", err)
        self.assertIn("No option in front of: sheet.csv, raw (the sheet goes after -p", err)

    def test_a_word_after_all_the_options_is_named(self):
        _, _, err = self.call(self.FULL + ["extra"])
        self.assertIn("No option in front of: extra", err)

    def test_several_mistakes_are_all_named(self):
        _, _, err = self.call(["sheet.csv", "--outptu", "demux", "--thread", "2"])
        self.assertIn("Not recognized: --outptu (did you mean --output?), --thread (did you mean --threads?).", err)
        self.assertIn("No option in front of: sheet.csv", err)

    def test_the_values_of_options_are_not_taken_for_words_with_no_option(self):
        _, _, err = self.call(["-p", "sheet.csv", "-f", "raw"])
        self.assertIn("the following arguments are required: -o/--output", err)
        self.assertNotIn("Not recognized", err)
        self.assertNotIn("No option in front of", err)

    def test_an_option_without_its_value_does_not_blame_the_option_after_it(self):
        _, _, err = self.call(["-p", "-f", "raw", "-o", "demux"])
        self.assertIn("argument -p/--param: expected one argument", err)
        self.assertNotIn("No option in front of", err)
        self.assertNotIn("Not recognized", err)

    def test_a_negative_number_is_a_value_and_not_an_unknown_option(self):
        _, _, err = self.call(["-p", "a.csv", "-f", "raw", "--min-cover", "-0.5"])
        self.assertIn("the following arguments are required: -o/--output", err)
        self.assertNotIn("Not recognized", err)

    def test_values_written_with_an_equals_sign_or_attached_are_understood(self):
        _, _, err = self.call(["--param=a.csv", "-fraw"])
        self.assertIn("the following arguments are required: -o/--output", err)
        self.assertNotIn("Not recognized", err)
        self.assertNotIn("No option in front of", err)

    def test_a_mistyped_option_with_an_equals_sign_is_named_without_its_value(self):
        _, _, err = self.call(["-p", "a.csv", "-f", "raw", "--outptu=demux"])
        self.assertIn("Not recognized: --outptu (did you mean --output?).", err)

    def test_an_error_gets_no_note_when_every_word_is_placed(self):
        _, _, err = self.call(self.FULL + ["--threads", "two"])
        self.assertIn("invalid int value", err)
        self.assertNotIn("Not recognized", err)

    def test_resume_and_force_cannot_be_given_together(self):
        code, _, err = self.call(self.FULL + ["--resume", "--force"])
        self.assertEqual(code, 2)
        self.assertIn("not allowed with", err)


if __name__ == "__main__":
    unittest.main()