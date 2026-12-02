# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for the developer command that runs everything (slice F of ticket 1.4): that it wires the pieces in the right order,
that each flag reaches the piece it is for, and that every refusal and failure ends it with the right exit code and a
reason. They use a stand-in for bowtie2 (standin_aligner.py), so nothing here needs the real tool.

Run with:  python -m pytest tests/test_demux_dev_run.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import io
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

from TileSeqDemux import jobs as J
from TileSeqDemux import output as O
from TileSeqDemux import report as R
from prototype_tools import TOOLS, load_tool
from test_demux_jobs import FILES_97, FILES_98, RunTestCase
from test_demux_report import damage_in_the_middle
from test_demux_sheet import make_sheet
from test_demux_validation import good_tool_checker

D = load_tool("dev_run")         # a script of prototypes/demux/, not a module of the package


class DevRunTestCase(RunTestCase):
    def setUp(self):
        super().setUp()
        self.sheet_path = os.path.join(self.root, "sheet.csv")
        self.touch(self.sheet_path, make_sheet())

    def command(self, *extra, sheet=None):
        return [sheet or self.sheet_path, self.raw, "-o", self.out, "--bowtie2", self.standin.bowtie2,
                "--bowtie2-build", self.standin.build, "--log-level", "ERROR", *extra]

    def run_command(self, *extra, sheet=None):
        """Run the command and return (exit code, what it printed, what it printed as errors)."""
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = D.main(self.command(*extra, sheet=sheet), tool_checker=good_tool_checker())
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


class NormalRunTests(DevRunTestCase):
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
        self.assertEqual(command[0], "tileseq_demux (developer command)")
        self.assertIn("--threads", command)

    def test_nothing_is_left_running_or_unfinished(self):
        self.run_command()
        self.assertEqual([name for name in os.listdir(self.out) if name.endswith(".tmp")], [])


class FlagTests(DevRunTestCase):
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
                D.build_parser().parse_args(self.command("--resume", "--force"))
        self.assertEqual(caught.exception.code, 2)

    def test_keep_tmp_reaches_the_job_manager(self):
        with mock.patch.object(J.DemuxJobManager, "__init__", side_effect=RuntimeError("stop here"), autospec=True) as patched:
            with self.assertRaises(RuntimeError):
                self.run_command("--keep-tmp", "--verify-all", "--threads", "5")
        settings = patched.call_args[0][5]
        self.assertEqual((settings.keep_tmp, settings.verify_all, settings.threads), (True, True, 5))


class NothingToDoTests(DevRunTestCase):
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


class RefusalTests(DevRunTestCase):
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
            code = D.main([self.sheet_path, self.raw, "-o", self.raw, "--log-level", "ERROR"], tool_checker=good_tool_checker())
        self.assertEqual(code, 1)
        self.assertIn("same folder as the raw FASTQ folder", err.getvalue())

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


class FailureTests(DevRunTestCase):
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
            code = D.main(self.command() + ["--bowtie2", os.path.join(self.root, "nope")], tool_checker=good_tool_checker())
        self.assertEqual(code, 1)
        self.assertIn("cannot run", err.getvalue())

    def test_an_error_this_command_does_not_know_shows_its_traceback(self):
        with mock.patch.object(J.DemuxJobManager, "run", side_effect=ZeroDivisionError("a bug")):
            with self.assertRaises(ZeroDivisionError):
                self.run_command()

    def test_an_interrupt_exits_130(self):
        with mock.patch.object(J.DemuxJobManager, "run", side_effect=KeyboardInterrupt()):
            code, _, err = self.run_command()
        self.assertEqual((code, err.strip()), (130, "interrupted"))

    def test_a_cancellation_by_signal_exits_143_and_says_which_signal(self):
        with mock.patch.object(J.DemuxJobManager, "run", side_effect=J.RunCancelled("cancelled by signal SIGTERM")):
            code, _, err = self.run_command()
        self.assertEqual((code, err.strip()), (143, "cancelled by signal SIGTERM"))


class ResumeTests(DevRunTestCase):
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
        cases = [(O.AlreadyComplete("x"), 0), (J.RunCancelled("x"), 143), (KeyboardInterrupt(), 130), (J.JobFailed("97", "x", 0, 2), 1),
                 (J.SettingsError(["x"]), 1), (O.OutputFolderError("x"), 1), (J.ResumeRefused("x"), 1), (O.PlanError("x"), 1),
                 (R.IntegrityError(["x"]), 1), (R.ReportError("x"), 1)]
        for error, code in cases:
            with self.subTest(type(error).__name__):
                self.assertEqual(D.exit_code_for(error), code)

    def test_an_already_complete_folder_is_not_a_failure_although_it_is_a_folder_error(self):
        self.assertIsInstance(O.AlreadyComplete("x"), O.OutputFolderError)
        self.assertEqual(D.exit_code_for(O.AlreadyComplete("x")), 0)

    def test_an_unknown_error_has_no_code(self):
        self.assertIsNone(D.exit_code_for(ZeroDivisionError()))


class RunAsAScriptTests(unittest.TestCase):
    """It is not in the package, so it has to find the package itself, wherever it is run from."""

    def run_script(self, *arguments):
        environment = {name: value for name, value in os.environ.items() if name != "PYTHONPATH"}
        with tempfile.TemporaryDirectory() as elsewhere:
            script = os.path.join(TOOLS, "dev_run.py")
            return subprocess.run([sys.executable, script, *arguments], cwd=elsewhere, env=environment,
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)

    def test_it_runs_from_another_folder_without_the_package_being_on_the_path(self):
        completed = self.run_script("--help")
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertIn("Developer command: demultiplex pooled-index FASTQ files", completed.stdout)

    def test_it_uses_the_checkout_it_sits_in(self):
        completed = self.run_script("nope.csv", "nope_dir", "-o", "nope_out")
        self.assertEqual(completed.returncode, 1)
        self.assertIn("nope.csv", completed.stderr)                         # the input checks ran, so the package was found

    def test_the_package_does_not_contain_it(self):
        package = os.path.join(TOOLS, "..", "..", "TileSeqDemux")
        self.assertFalse(os.path.exists(os.path.join(package, "dev_run.py")))


if __name__ == "__main__":
    unittest.main()