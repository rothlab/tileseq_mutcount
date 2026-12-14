# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for the --jobs option of check_off_tile.py (ticket 2.6), which checks only some of the jobs (index groups) of a run so
that a whole plate can be checked in pieces. The run is the stand-in run of test_demux_check_off_tile.py: job 97 has two
off-tile pairs and job 98 has none.

Run with:  python -m pytest tests/test_demux_check_off_tile_jobs.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_check_off_tile_jobs.py"
"""
import contextlib
import io
import os
import unittest
from unittest import mock

import test_demux_check_off_tile as base

TOOL = base.TOOL


def files_of(*folders):
    """{path: size} of every file under the folders, to see that a check wrote nothing."""
    return {os.path.join(root, name): os.path.getsize(os.path.join(root, name))
            for folder in folders for root, _, names in os.walk(folder) for name in names}


class JobsOptionTests(base.CheckOffTileTestCase):
    def setUp(self):
        super().setUp()
        self.generate()                                  # a finished run: job 97 with two off-tile pairs, job 98 with none

    def check_jobs(self, *jobs, output=None):
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            code = TOOL.main(["--output", output or self.out, "--raw", self.raw, "--jobs", *jobs])
        return code, shown.getvalue(), errors.getvalue()

    def job_lines(self, text):
        return [line for line in text.splitlines() if line.startswith("job ")]

    # -- which jobs are checked ------------------------------------------------------------------------------------------
    def test_only_the_jobs_named_are_checked(self):
        code, shown, errors = self.check_jobs("98")
        self.assertEqual((code, errors), (0, ""))
        self.assertIn("job 98: 0 off-tile pairs: PASS", shown)
        self.assertNotIn("job 97", shown)

    def test_the_last_line_says_how_many_jobs_the_run_has_when_some_are_selected(self):
        _, shown, _ = self.check_jobs("98")
        self.assertIn("PASS: 1 job(s) checked (of 2 with off-tile files)", shown)

    def test_without_the_option_the_last_line_has_no_note(self):
        code, shown, _ = self.check()
        self.assertEqual(code, 0)
        self.assertIn("PASS: 2 job(s) checked", shown)
        self.assertNotIn("(of", shown)

    def test_naming_every_job_checks_the_same_as_naming_none(self):
        _, everything, _ = self.check()
        _, named, _ = self.check_jobs("97", "98")
        self.assertEqual(self.job_lines(named), self.job_lines(everything))
        self.assertIn("PASS: 2 job(s) checked (of 2 with off-tile files)", named)

    def test_a_job_that_is_not_selected_is_not_read(self):
        self.edit_both(lambda items: items[:1])          # job 97 now has one pair, and its manifest says two
        code, shown, _ = self.check_jobs("98")
        self.assertEqual(code, 0)
        self.assertNotIn("FAIL", shown)
        code, shown, _ = self.check_jobs("97")
        self.assertEqual(code, 1)
        self.assertIn("FAIL", shown)

    def test_the_pieces_together_say_what_the_whole_run_says(self):
        _, everything, _ = self.check()
        _, first, _ = self.check_jobs("97")
        _, second, _ = self.check_jobs("98")
        self.assertEqual(self.job_lines(first) + self.job_lines(second), self.job_lines(everything))

    # -- order and repeats -----------------------------------------------------------------------------------------------
    def test_the_jobs_are_checked_in_the_order_of_the_manifest_whatever_the_order_given(self):
        _, shown, _ = self.check_jobs("98", "97")
        self.assertLess(shown.index("job 97:"), shown.index("job 98:"))

    def test_a_job_given_twice_is_checked_once(self):
        _, shown, _ = self.check_jobs("97", "97")
        self.assertEqual(shown.count("job 97:"), 1)
        self.assertIn("PASS: 1 job(s) checked", shown)

    # -- errors, said before anything is read ------------------------------------------------------------------------------
    def test_an_unknown_job_is_an_error_before_anything_is_checked(self):
        code, shown, errors = self.check_jobs("97", "999")
        self.assertEqual(code, 1)
        self.assertEqual(shown, "")
        self.assertIn("job 999 is not in the manifest", errors)
        self.assertIn("97, 98", errors)

    def test_every_unknown_job_is_named(self):
        _, _, errors = self.check_jobs("998", "97", "999")
        self.assertIn("job 998, 999 is not in the manifest", errors)

    def test_the_error_names_only_so_many_jobs_and_counts_the_rest(self):
        rows = [{"job": str(number)} for number in range(1, 31)]
        with self.assertRaises(TOOL.CheckError) as raised:
            TOOL.select_jobs(rows, ["999"], "OUT")
        self.assertIn("1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 and 18 more", str(raised.exception))

    def test_a_run_without_off_tile_files_has_no_job_to_select(self):
        other = os.path.join(self.root, "none")
        self.out = other
        self.assertEqual(self.run_command("--no-off-tile")[0], 0)
        code, shown, errors = self.check_jobs("97", output=other)
        self.assertEqual((code, shown), (1, ""))
        self.assertIn("wrote no off-tile files", errors)

    # -- what is reported, and when ------------------------------------------------------------------------------------
    def test_each_job_is_reported_before_the_next_one_is_checked(self):
        reported, started = [], []
        original = TOOL.check_job

        def spy(job, *args, **kwargs):
            started.append((job, list(reported)))
            return original(job, *args, **kwargs)
        with mock.patch.object(TOOL, "check_job", spy):
            TOOL.run(self.out, self.raw, report=reported.append)
        self.assertEqual(started[0], ("97", []))
        self.assertEqual(started[1][0], "98")
        self.assertTrue(any(line.startswith("job 97:") for line in started[1][1]), started[1][1])

    def test_a_run_that_stops_on_an_unreadable_file_keeps_what_it_has_reported(self):
        os.remove(self.path(base.JOB_98_R1))
        code, shown, errors = self.check()
        self.assertEqual(code, 1)
        self.assertIn("job 97: 2 off-tile pairs: PASS", shown)
        self.assertNotIn("PASS:", shown)
        self.assertNotEqual(errors, "")

    def test_the_lines_returned_are_the_lines_reported(self):
        reported = []
        lines, problems, checked = TOOL.run(self.out, self.raw, jobs=["97"], report=reported.append)
        self.assertEqual((lines, problems, checked), (reported, 0, 1))

    # -- what it does not do -----------------------------------------------------------------------------------------------
    def test_nothing_is_written_to_the_output_or_the_raw_folder(self):
        before = files_of(self.out, self.raw)
        self.check_jobs("97")
        self.check_jobs("98", "97")
        self.assertEqual(files_of(self.out, self.raw), before)

    def test_the_option_is_in_the_help(self):
        shown = io.StringIO()
        with contextlib.redirect_stdout(shown), self.assertRaises(SystemExit):
            TOOL.main(["--help"])
        self.assertIn("--jobs", shown.getvalue())


if __name__ == "__main__":
    unittest.main()
