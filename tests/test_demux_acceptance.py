# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for the tools of the acceptance runs (slice F of ticket 1.4), which live in prototypes/demux/: the checker that
compares a manifest with expected counts, and the tool that adds the second index group to the check-B sheet. The
tables of expected counts are checked against the totals recorded in 1.2.

Run with:  python -m pytest tests/test_demux_acceptance_tools.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import io
import os
import unittest

from TileSeqDemux import output as O
from TileSeqDemux.sheet import SheetReader
from prototype_tools import TOOLS, load_tool
from test_demux_dev_run import DevRunTestCase
from test_demux_sheet import make_sheet

CHECK = load_tool("check_acceptance")
SHEET_TOOL = load_tool("make_two_group_sheet")

# what the stand-in gives for the two jobs of the test sheet
EXPECTED_97 = "assigned:1\t3\nassigned:12\t2\noff_tile\t1\nr1_unmapped\t1\nr2_unmapped\t1\nboth_unmapped\t1\n"
EXPECTED_98 = "assigned:2\t2\nassigned:11\t2\n"


class CheckerTestCase(DevRunTestCase):
    def setUp(self):
        super().setUp()
        self.run_command()
        self.manifest = self.path(O.MANIFEST_NAME)

    def expected(self, name, text):
        path = os.path.join(self.root, name)
        self.touch(path, text)
        return path

    def check(self, *arguments):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = CHECK.main([self.manifest, *arguments])
        return code, out.getvalue()


class CompareTests(CheckerTestCase):
    def test_counts_that_agree_are_accepted(self):
        code, out = self.check("--job", "97=" + self.expected("a.tsv", EXPECTED_97), "--job", "98=" + self.expected("b.tsv", EXPECTED_98))
        self.assertEqual(code, 0)
        self.assertIn("job 97: PASS", out)
        self.assertIn("job 98: PASS", out)
        self.assertTrue(out.rstrip().endswith("ACCEPTED"))

    def test_a_count_that_differs_by_one_pair_is_refused_and_the_difference_is_shown(self):
        code, out = self.check("--job", "97=" + self.expected("a.tsv", EXPECTED_97.replace("off_tile\t1", "off_tile\t2")))
        self.assertEqual(code, 1)
        self.assertIn("job 97: FAIL", out)
        self.assertIn("off_tile", out)
        self.assertIn("differs by -1", out)
        self.assertTrue(out.rstrip().endswith("NOT ACCEPTED"))

    def test_counts_that_differ_in_their_categories_but_add_up_to_the_same_total_are_refused(self):
        """Only the comparison of each category can see this: one pair is in a different category."""
        moved = EXPECTED_97.replace("off_tile\t1", "off_tile\t0").replace("r1_unmapped\t1", "r1_unmapped\t2")
        code, out = self.check("--job", "97=" + self.expected("a.tsv", moved))
        self.assertEqual(code, 1)
        self.assertIn("differs by +1", out)
        self.assertIn("differs by -1", out)

    def test_a_manifest_whose_jobs_table_disagrees_with_its_categories_is_refused(self):
        with open(self.manifest) as handle:
            text = handle.read()
        with open(self.manifest, "w") as handle:
            handle.write(text.replace("\n98\t4\t4\t0", "\n98\t5\t4\t0"))
        code, out = self.check("--job", "98=" + self.expected("b.tsv", EXPECTED_98))
        self.assertEqual(code, 1)
        self.assertIn("pairs in", out)
        self.assertIn("differs by +1", out)

    def test_a_category_left_out_of_the_expected_file_counts_as_zero(self):
        code, out = self.check("--job", "97=" + self.expected("a.tsv", EXPECTED_97))      # no ambiguous line, and the manifest has 0
        self.assertEqual(code, 0)

    def test_a_category_that_is_expected_but_empty_in_the_manifest_is_refused(self):
        code, out = self.check("--job", "98=" + self.expected("b.tsv", EXPECTED_98 + "off_tile\t5\n"))
        self.assertEqual(code, 1)
        self.assertIn("differs by -5", out)

    def test_expected_pairs_in_that_disagree_with_the_manifest_are_refused(self):
        code, out = self.check("--job", "98=" + self.expected("b.tsv", "assigned:2\t2\nassigned:11\t1\n"))
        self.assertEqual(code, 1)
        self.assertIn("pairs in", out)

    def test_comments_and_blank_lines_in_the_expected_file_are_ignored(self):
        code, _ = self.check("--job", "98=" + self.expected("b.tsv", "# the numbers\n\n" + EXPECTED_98 + "\n# done\n"))
        self.assertEqual(code, 0)

    def test_a_job_that_is_not_in_the_manifest_is_refused_and_the_jobs_it_has_are_listed(self):
        code, out = self.check("--job", "55=" + self.expected("a.tsv", EXPECTED_97))
        self.assertEqual(code, 1)
        self.assertIn("job 55: FAIL, it is not in the manifest (it has ['97', '98'])", out)

    def test_a_job_that_was_not_asked_about_is_named_as_not_compared(self):
        _, out = self.check("--job", "97=" + self.expected("a.tsv", EXPECTED_97))
        self.assertIn("not compared: 98", out)

    def test_the_assigned_categories_come_first(self):
        _, out = self.check("--job", "97=" + self.expected("a.tsv", EXPECTED_97))
        lines = [line.split()[0] for line in out.splitlines() if line.startswith("  ") and "category" not in line and "pairs in" not in line]
        self.assertEqual(lines[:2], ["assigned:1", "assigned:12"])

    def test_the_numbers_are_the_manifests_own(self):
        counts, pairs_in = CHECK.manifest_counts(self.manifest)
        self.assertEqual(counts["97"]["off_tile"], 1)
        self.assertEqual(pairs_in, {"97": 9, "98": 4})


class FolderTests(CheckerTestCase):
    def test_a_finished_folder_passes(self):
        code, out = self.check("--job", "98=" + self.expected("b.tsv", EXPECTED_98), "--folder")
        self.assertEqual(code, 0)
        self.assertIn("folder: PASS", out)

    def test_a_leftover_temporary_file_is_found(self):
        self.touch(self.path("97_S97_R1_001.fastq.gz.tmp"), "x")
        self.assertEqual(CHECK.folder_problems(self.manifest), ["97_S97_R1_001.fastq.gz.tmp is a leftover temporary file"])

    def test_the_marker_is_found(self):
        self.touch(self.path("INCOMPLETE_RUN.txt"), "x")
        self.assertEqual(CHECK.folder_problems(self.manifest), ["INCOMPLETE_RUN.txt is still there"])

    def test_a_run_that_is_not_marked_complete_is_found(self):
        record = os.path.join(self.out, "demux_logs", "demux_run.json")
        with open(record) as handle:
            text = handle.read()
        with open(record, "w") as handle:
            handle.write(text.replace('"status": "complete"', '"status": "running"'))
        self.assertEqual(CHECK.folder_problems(self.manifest), ["the run record says 'running', not 'complete'"])

    def test_a_file_that_the_manifest_lists_but_is_gone_is_found(self):
        os.remove(self.path("194_S194_R2_001.fastq.gz"))
        self.assertEqual(CHECK.folder_problems(self.manifest),
                         ["194_S194_R2_001.fastq.gz is listed in the manifest but is not in the folder"])

    def test_a_folder_problem_fails_the_whole_check_even_when_the_counts_agree(self):
        self.touch(self.path("INCOMPLETE_RUN.txt"), "x")
        code, out = self.check("--job", "98=" + self.expected("b.tsv", EXPECTED_98), "--folder")
        self.assertEqual(code, 1)
        self.assertIn("job 98: PASS", out)
        self.assertIn("folder: FAIL", out)

    def test_without_the_flag_the_folder_is_not_looked_at(self):
        self.touch(self.path("INCOMPLETE_RUN.txt"), "x")
        code, _ = self.check("--job", "98=" + self.expected("b.tsv", EXPECTED_98))
        self.assertEqual(code, 0)


class ExpectedTableTests(unittest.TestCase):
    def table(self, name):
        return CHECK.read_expected(os.path.join(TOOLS, "expected", name))

    def test_the_table_for_sample_97_adds_up_to_the_pairs_recorded_in_1_2(self):
        table = self.table("plate2_97_full.tsv")
        self.assertEqual(sum(table.values()), 10351886)
        self.assertEqual((table["assigned:1"], table["assigned:12"]), (4657621, 5493189))
        self.assertEqual(table["off_tile"] + table["r1_unmapped"] + table["r2_unmapped"] + table["both_unmapped"], 201076)

    def test_the_table_for_sample_102_adds_up_to_the_pairs_recorded_in_1_2(self):
        table = self.table("plate2_102_full.tsv")
        self.assertEqual(sum(table.values()), 9170493)
        self.assertEqual((table["assigned:6"], table["assigned:7"]), (4812411, 4156003))
        self.assertEqual(table["off_tile"] + table["r1_unmapped"] + table["r2_unmapped"] + table["both_unmapped"], 202079)

    def test_each_table_names_the_tiles_of_its_sample(self):
        self.assertEqual(sorted(name for name in self.table("plate2_97_full.tsv") if name.startswith("assigned")), ["assigned:1", "assigned:12"])
        self.assertEqual(sorted(name for name in self.table("plate2_102_full.tsv") if name.startswith("assigned")), ["assigned:6", "assigned:7"])


class TwoGroupSheetTests(unittest.TestCase):
    @staticmethod
    def check_b_sheet(ending="\n"):
        """Like the check-B sheet: one index group, 97 with 193."""
        text = make_sheet().replace("98,2,QC,1,1\n", "").replace("194,11,QC,1,1\n", "").replace("98,194,,,\n", "")
        return text.replace("\n", ending)

    def groups(self, text):
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "two_group_test_sheet.csv")
        with open(path, "w", newline="") as handle:
            handle.write(text)
        try:
            return SheetReader().read(path)
        finally:
            os.remove(path)

    def test_the_second_group_is_added_and_the_sheet_still_reads(self):
        sheet = self.groups(SHEET_TOOL.with_second_group(self.check_b_sheet()))
        self.assertEqual([(group.shared, group.unique) for group in sheet.groups], [("97", ("193",)), ("102", ("198",))])

    def test_the_new_samples_are_in_the_right_tiles(self):
        sheet = self.groups(SHEET_TOOL.with_second_group(self.check_b_sheet()))
        self.assertEqual([sheet.samples[sample].tile for sample in ("97", "193", "102", "198")], ["1", "12", "6", "7"])
        tile_6, tile_7 = sheet.tiles["6"], sheet.tiles["7"]
        self.assertEqual((tile_6.begins, tile_6.ends, tile_6.min_map(0.9)), (481, 585, 94))
        self.assertEqual((tile_7.begins, tile_7.ends, tile_7.min_map(0.9)), (586, 687, 91))

    def test_nothing_else_changes(self):
        before = self.check_b_sheet()
        after = SHEET_TOOL.with_second_group(before)
        self.assertEqual([line for line in after.splitlines() if line not in before.splitlines()],
                         ["102,6,QC,1,1", "198,7,QC,1,1", "102,198,,,"])
        self.assertEqual(len(after.splitlines()), len(before.splitlines()) + 3)

    def test_windows_line_endings_are_kept(self):
        after = SHEET_TOOL.with_second_group(self.check_b_sheet("\r\n"))
        self.assertNotIn("\n\n", after.replace("\r\n", ""))
        self.assertEqual(after.count("\r\n"), after.count("\n"))
        self.assertIn("102,198,,,\r\n", after)

    def test_a_sheet_that_already_has_the_group_is_refused(self):
        once = SHEET_TOOL.with_second_group(self.check_b_sheet())
        with self.assertRaisesRegex(ValueError, "already has a sample 102 or 198"):
            SHEET_TOOL.with_second_group(once)

    def test_a_sheet_that_is_not_the_check_b_sheet_is_refused_and_says_what_is_missing(self):
        with self.assertRaisesRegex(ValueError, r"expected one line '193,12,QC,1,1' in the sheet, found 0"):
            SHEET_TOOL.with_second_group(self.check_b_sheet().replace("193,12,QC,1,1", "193,12,QC,1,2"))

    def test_the_command_writes_the_file_and_leaves_the_original_alone(self):
        directory = os.path.dirname(os.path.abspath(__file__))
        source, target = os.path.join(directory, "source_sheet_test.csv"), os.path.join(directory, "target_sheet_test.csv")
        original = self.check_b_sheet()
        try:
            with open(source, "w", newline="") as handle:
                handle.write(original)
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                code = SHEET_TOOL.main([source, target])
            with open(source, newline="") as handle, open(target, newline="") as made:
                unchanged, text = handle.read(), made.read()
        finally:
            for path in (source, target):
                if os.path.exists(path):
                    os.remove(path)
        self.assertEqual((code, unchanged), (0, original))
        self.assertIn("102,198,,,", text)
        self.assertIn("added samples 102, 198", out.getvalue())

    def test_the_wrong_number_of_arguments_prints_the_help_and_exits_2(self):
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(SHEET_TOOL.main(["only_one"]), 2)


if __name__ == "__main__":
    unittest.main()