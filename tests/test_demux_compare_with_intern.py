# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for compare_with_intern.py (ticket 1.8), the tool in prototypes/demux/ that compares the output of a whole-plate
tileseq_demux run with the per-tile files of the first demultiplexer, sample by sample. The FASTQ files here have a few
records each, with read IDs chosen so that every overlap, every missing pair and every pair in two tiles is known.

Run with:  python -m pytest tests/test_demux_compare_with_intern.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import csv
import gzip
import io
import multiprocessing
import os
import shutil
import signal
import sys
import tempfile
import unittest
import unittest.mock

from prototype_tools import load_tool

TOOL = load_tool("compare_with_intern")
sys.modules.setdefault(TOOL.__name__, TOOL)          # the worker processes find the tool's functions by its name
SHEET = "\n".join([
    "Sequencing samples,,,,", "Sample ID,Tile ID,Condition,Time point,Replicate",
    "97,1,NonSelect,1,4", "98,2,NonSelect,1,4", "193,12,NegControl,1,3", "194,11,NegControl,1,3", ",,,,",
    "Index Samples,,,,", "Shared Sample ID,Unique Sample ID,,,", "98,194,,,", "97,193,,,", ""])

@contextlib.contextmanager
def time_limit(seconds):
    """Fails the test, and does not let the run hang, if the block takes longer than `seconds` (where SIGALRM exists)."""
    if not hasattr(signal, "SIGALRM"):
        yield
        return

    def too_slow(signum, frame):
        raise AssertionError(f"still running after {seconds} seconds")
    previous = signal.signal(signal.SIGALRM, too_slow)
    signal.alarm(seconds)
    try:
        yield
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous)


def die(task):
    """A task whose worker process ends at once, without an answer."""
    os._exit(3)

def ids(first, last):
    return [f"READ{number:04d}" for number in range(first, last + 1)]


def fastq_text(read_ids, mate=1, suffix=""):
    return "".join(f"@{name}{suffix} {mate}:N:0:ACGT\nACGT\n+\nIIII\n" for name in read_ids)


class CompareTestCase(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="compare_")
        self.addCleanup(shutil.rmtree, self.root, True)
        self.old, self.new = os.path.join(self.root, "old"), os.path.join(self.root, "new")
        os.mkdir(self.old)
        os.mkdir(self.new)
        self.sheet = os.path.join(self.root, "sheet.csv")
        with open(self.sheet, "w") as handle:
            handle.write(SHEET)
        self.out = os.path.join(self.root, "result.tsv")

    def put(self, side, sample, read_ids, mate=1, plain=False, cut=False, suffix=""):
        """Write a FASTQ file of one sample on the old or the new side."""
        folder = self.old if side == "old" else self.new
        path = os.path.join(folder, f"{sample}_S{sample}_R{mate}_001.fastq.gz")
        text = fastq_text(read_ids, mate, suffix)
        if plain:
            with open(path, "w") as handle:
                handle.write(text)
            return path
        with gzip.open(path, "wt") as handle:
            handle.write(text)
        if cut:
            with open(path, "rb") as handle:
                data = handle.read()
            with open(path, "wb") as handle:
                handle.write(data[:len(data) // 2])
        return path

    def put_both_mates(self, side, sample, read_ids):
        self.put(side, sample, read_ids, mate=1)
        self.put(side, sample, read_ids, mate=2)

    def fill_all(self):
        """Every sample on both sides with the same 10 pairs, and no pair in two samples of a group."""
        for number, sample in enumerate(("97", "193", "98", "194")):
            for side in ("old", "new"):
                self.put_both_mates(side, sample, ids(100 * number + 1, 100 * number + 10))

    def run_tool(self, *extra):
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            try:
                code = TOOL.main(["--sheet", self.sheet, "--old", self.old, "--new", self.new, "--out", self.out, *extra])
            except SystemExit as stop:
                code = stop.code
        return code, shown.getvalue(), errors.getvalue()

    def rows(self):
        with open(self.out, newline="") as handle:
            return {row["sample"]: row for row in csv.DictReader(handle, delimiter="\t")}


class PlanTests(CompareTestCase):
    def test_the_groups_and_tiles_come_from_the_sheet_in_numeric_order(self):
        plan, tiles = TOOL.read_plan(self.sheet)
        self.assertEqual(plan, [("97", ["193"]), ("98", ["194"])])
        self.assertEqual(tiles, {"97": "1", "98": "2", "193": "12", "194": "11"})

    def test_a_shared_sample_can_have_more_than_one_unique_sample(self):
        with open(self.sheet, "w") as handle:
            handle.write(SHEET.replace("97,193,,,", "97,193,,,\n97,195,,,"))
        self.assertEqual(TOOL.read_plan(self.sheet)[0][0], ("97", ["193", "195"]))

    def test_only_the_groups_asked_for_are_planned(self):
        self.assertEqual(TOOL.read_plan(self.sheet, ["98"])[0], [("98", ["194"])])

    def test_a_group_that_is_not_in_the_sheet_is_refused(self):
        with self.assertRaisesRegex(TOOL.CompareError, "no such shared sample in the sheet: 55"):
            TOOL.read_plan(self.sheet, ["55"])

    def test_a_sheet_without_an_index_section_is_refused(self):
        with open(self.sheet, "w") as handle:
            handle.write(SHEET.split("Index Samples")[0])
        with self.assertRaisesRegex(TOOL.CompareError, "no 'Index Samples' section"):
            TOOL.read_plan(self.sheet)

    def test_a_sheet_without_a_sample_table_is_refused(self):
        with open(self.sheet, "w") as handle:
            handle.write("Index Samples,,,,\nShared Sample ID,Unique Sample ID,,,\n97,193,,,\n")
        with self.assertRaisesRegex(TOOL.CompareError, "no sample table"):
            TOOL.read_plan(self.sheet)


class ReadingTests(CompareTestCase):
    def test_a_read_name_is_what_the_two_mates_share(self):
        for header in (b"@READ1 1:N:0:ACGT\n", b"@READ1/1\n", b"@READ1/2 extra words\n", b"@READ1\n"):
            self.assertEqual(TOOL.read_name(header), b"READ1")

    def test_the_ids_records_and_repeats_of_a_file_are_counted(self):
        path = self.put("old", "97", ["A", "B", "C", "B", "B"])
        self.assertEqual(TOOL.read_ids(path), ({b"A", b"B", b"C"}, 5, 2, None))

    def test_a_plain_text_file_under_a_gz_name_is_read(self):
        path = self.put("old", "97", ids(1, 6), plain=True)
        found, records, _, error = TOOL.read_ids(path)
        self.assertEqual((len(found), records, error), (6, 6, None))

    def test_a_cut_off_gzip_file_reports_where_it_ended_and_keeps_what_it_read(self):
        path = self.put("old", "97", ids(1, 20000), cut=True)
        found, records, _, error = TOOL.read_ids(path)
        self.assertIn("after", error)
        self.assertEqual((len(found), records > 0), (records, True))
        self.assertLess(records, 20000)

    def test_the_gz_file_is_preferred_and_a_plain_fastq_is_the_fallback_with_a_note(self):
        gz = self.put("old", "97", ids(1, 3))
        self.assertEqual(TOOL.find_file(self.old, "97", 1), (gz, ""))
        os.remove(gz)
        with open(os.path.join(self.old, "97_S97_R1_001.fastq"), "w") as handle:
            handle.write(fastq_text(ids(1, 3)))
        path, note = TOOL.find_file(self.old, "97", 1)
        self.assertTrue(path.endswith("97_S97_R1_001.fastq"))
        self.assertEqual(note, "plain .fastq used")

    def test_a_file_that_is_not_there_gives_no_path(self):
        self.assertEqual(TOOL.find_file(self.old, "97", 1), (None, ""))


class NumbersTests(CompareTestCase):
    def test_pairs_in_both_missing_and_added_are_counted_from_the_ids(self):
        self.fill_all()
        self.put_both_mates("old", "97", ids(1, 10))
        self.put_both_mates("new", "97", ids(1, 9) + ["EXTRA001"])
        self.assertEqual(self.run_tool()[0], 0)
        row = self.rows()["97"]
        self.assertEqual((row["in_both"], row["only_old"], row["only_new"]), ("9", "1", "1"))
        self.assertEqual((float(row["recovered_percent"]), float(row["added_percent"])), (90.0, 10.0))
        self.assertEqual((row["status"], row["role"], row["tile"], row["group"]), ("ok", "shared", "1", "97"))

    def test_the_percentages_are_taken_over_the_old_pairs_when_the_sides_differ_in_size(self):
        self.fill_all()
        self.put_both_mates("old", "97", ids(1, 10))
        self.put_both_mates("new", "97", ids(1, 15))                       # all ten old pairs, and five more
        self.put_both_mates("old", "98", ids(201, 210))
        self.put_both_mates("new", "98", ids(201, 206))                    # six of the ten old pairs, nothing more
        self.run_tool()
        rows = self.rows()
        self.assertEqual((rows["97"]["in_both"], rows["97"]["only_old"], rows["97"]["only_new"]), ("10", "0", "5"))
        self.assertEqual((float(rows["97"]["recovered_percent"]), float(rows["97"]["added_percent"])), (100.0, 50.0))
        self.assertEqual((rows["98"]["in_both"], rows["98"]["only_old"], rows["98"]["only_new"]), ("6", "4", "0"))
        self.assertEqual((float(rows["98"]["recovered_percent"]), float(rows["98"]["added_percent"])), (60.0, 0.0))

    def test_identical_sides_recover_everything_and_add_nothing(self):
        self.fill_all()
        self.run_tool()
        for row in self.rows().values():
            self.assertEqual((float(row["recovered_percent"]), float(row["added_percent"])), (100.0, 0.0))

    def test_a_repeated_id_in_the_old_output_counts_once_and_is_reported(self):
        self.fill_all()
        self.put_both_mates("old", "97", ids(1, 10) + ["READ0001", "READ0002"])
        self.run_tool()
        row = self.rows()["97"]
        self.assertEqual((row["old_records"], row["old_duplicate_ids"], row["in_both"], row["only_old"]),
                         ("12", "2", "10", "0"))

    def test_ids_that_differ_only_by_the_mate_suffix_are_the_same_pair(self):
        self.fill_all()
        self.put("new", "97", ids(1, 10), mate=1, suffix="/1")
        self.run_tool()
        self.assertEqual(float(self.rows()["97"]["recovered_percent"]), 100.0)

    def test_the_rows_come_in_the_order_of_the_sample_numbers(self):
        self.fill_all()
        self.run_tool()
        self.assertEqual(list(self.rows()), ["97", "98", "193", "194"])

    def test_the_result_file_has_the_columns_in_the_documented_order(self):
        self.fill_all()
        self.run_tool()
        with open(self.out) as handle:
            self.assertEqual(handle.readline().rstrip("\n").split("\t"), list(TOOL.COLUMNS))


class GroupTests(CompareTestCase):
    def test_a_pair_in_two_tiles_of_a_group_is_counted_for_the_old_output_only(self):
        self.fill_all()
        self.put_both_mates("old", "97", ids(1, 10))
        self.put_both_mates("old", "193", ids(8, 17))                  # READ0008 to READ0010 are in both tiles
        self.put_both_mates("new", "193", ids(11, 20))
        self.run_tool()
        rows = self.rows()
        for sample in ("97", "193"):
            self.assertEqual((rows[sample]["group_pairs_in_two_tiles_old"], rows[sample]["group_pairs_in_two_tiles_new"]),
                             ("3", "0"))
        self.assertEqual(rows["98"]["group_pairs_in_two_tiles_old"], "0")

    def test_a_group_with_a_sample_that_cannot_be_compared_gets_no_such_count(self):
        self.fill_all()
        os.remove(os.path.join(self.old, "193_S193_R1_001.fastq.gz"))
        self.run_tool()
        rows = self.rows()
        self.assertEqual((rows["97"]["group_pairs_in_two_tiles_old"], rows["97"]["status"]), ("", "ok"))
        self.assertEqual(rows["98"]["group_pairs_in_two_tiles_old"], "0")

    def test_only_the_groups_asked_for_are_compared(self):
        self.fill_all()
        self.run_tool("--groups", "98")
        self.assertEqual(sorted(self.rows()), ["194", "98"])


class DamageTests(CompareTestCase):
    def test_a_missing_old_file_is_noted_for_its_sample_and_the_others_go_on(self):
        self.fill_all()
        os.remove(os.path.join(self.old, "193_S193_R1_001.fastq.gz"))
        self.assertEqual(self.run_tool()[0], 0)
        rows = self.rows()
        self.assertEqual(rows["193"]["status"], "old missing")
        self.assertEqual(rows["193"]["recovered_percent"], "")
        self.assertEqual(rows["97"]["status"], "ok")

    def test_a_cut_off_new_file_is_noted_as_damaged(self):
        self.fill_all()
        self.put("new", "98", ids(1, 20000), cut=True)
        self.put("old", "98", ids(1, 20000))
        self.run_tool()
        row = self.rows()["98"]
        self.assertEqual(row["status"], "new damaged")
        self.assertIn("R1:", row["note"])

    def test_the_summary_lists_what_was_not_compared_and_ignores_it_in_the_totals(self):
        self.fill_all()
        os.remove(os.path.join(self.old, "193_S193_R1_001.fastq.gz"))
        _, shown, _ = self.run_tool()
        self.assertIn("4 samples in 2 groups compared; 3 readable on both sides", shown)
        self.assertIn("not compared: sample 193 (old missing)", shown)
        self.assertIn("old pairs (distinct IDs): 30;", shown)

    def test_a_run_where_nothing_can_be_compared_still_gives_a_summary(self):
        code, shown, _ = self.run_tool()
        self.assertEqual(code, 0)
        self.assertIn("0 readable on both sides", shown)


class PairingTests(CompareTestCase):
    def test_r2_that_lists_the_ids_of_r1_in_order_is_in_agreement(self):
        self.fill_all()
        self.run_tool()
        for row in self.rows().values():
            self.assertEqual((row["r2_agrees_old"], row["r2_agrees_new"]), ("yes", "yes"))

    def test_an_r2_file_with_one_id_changed_is_reported_for_its_side(self):
        self.fill_all()
        self.put("old", "98", ids(201, 205) + ["CHANGED"], mate=2)
        self.put("old", "98", ids(201, 210), mate=1)
        _, shown, _ = self.run_tool()
        row = self.rows()["98"]
        self.assertEqual((row["r2_agrees_old"], row["r2_agrees_new"]), ("no", "yes"))
        self.assertIn("sample 98: R2 does not agree with R1 in the old output (no)", shown)
        self.assertIn("old output 3 of 4 samples; new output 4 of 4 samples", shown)

    def test_the_order_of_the_ids_matters(self):
        self.fill_all()
        self.put("new", "97", list(reversed(ids(1, 10))), mate=2)
        self.run_tool()
        self.assertEqual(self.rows()["97"]["r2_agrees_new"], "no")

    def test_an_r2_file_that_is_not_there_is_unreadable_and_not_a_crash(self):
        self.fill_all()
        os.remove(os.path.join(self.new, "97_S97_R2_001.fastq.gz"))
        self.assertEqual(self.run_tool()[0], 0)
        self.assertEqual(self.rows()["97"]["r2_agrees_new"], "unreadable")

    def test_the_pairing_check_can_be_left_out(self):
        self.fill_all()
        _, shown, _ = self.run_tool("--no-pairing")
        for row in self.rows().values():
            self.assertEqual((row["r2_agrees_old"], row["r2_agrees_new"]), ("not checked", "not checked"))
        self.assertNotIn("R2 listing the same IDs", shown)


class SummaryTests(CompareTestCase):
    def test_the_summary_has_the_totals_the_lowest_samples_the_tiles_and_the_pairs_in_two_tiles(self):
        self.fill_all()
        self.put_both_mates("new", "193", ids(101, 108) + ["NEW0001", "NEW0002"])
        _, shown, _ = self.run_tool()
        self.assertIn("4 samples in 2 groups compared; 4 readable on both sides", shown)
        self.assertIn("old pairs (distinct IDs): 40; in the new output as well: 38 (95.0000%); not in the new output: 2; "
                      "added by the new output: 2 (5.00% of the old)", shown)
        self.assertIn("recovered per sample: lowest 80.0000%, median 100.0000%, highest 100.0000%", shown)
        lowest = shown.split("the five samples with the lowest recovery:\n")[1].splitlines()
        self.assertEqual(lowest[0].strip(), "sample 193 (tile 12): 80.0000%, 2 old pairs not in the new output")
        self.assertEqual(len(lowest[:4]), 4)
        self.assertRegex(shown, r"12\s+1\s+80\.0000\s+20\.00")
        self.assertIn("pairs in more than one tile of their group: old output 0 pairs in 0 groups; "
                      "new output 0 pairs in 0 groups", shown)

    def test_the_tiles_are_listed_in_numeric_order(self):
        self.fill_all()
        _, shown, _ = self.run_tool()
        table = shown.split("by tile")[1]
        positions = [table.index(f"\n  {tile:>4} ") for tile in (1, 2, 11, 12)]
        self.assertEqual(positions, sorted(positions))


class WorkersAndRefusalTests(CompareTestCase):
    @unittest.skipUnless("fork" in multiprocessing.get_all_start_methods(), "needs fork, to give the workers the tool")
    def test_several_workers_give_the_same_rows_as_one(self):
        self.fill_all()
        self.put_both_mates("new", "98", ids(201, 207))
        self.run_tool()
        single = open(self.out).read()
        os.remove(self.out)
        with time_limit(60):
            self.assertEqual(self.run_tool("--workers", "2")[0], 0)
        self.assertEqual(open(self.out).read(), single)

    @unittest.skipUnless("fork" in multiprocessing.get_all_start_methods(), "needs fork, to give the workers the tool")
    def test_a_worker_that_dies_ends_in_an_error_and_not_in_a_hang(self):
        self.fill_all()
        with unittest.mock.patch.object(TOOL, "compare_group", die), time_limit(60):
            code, _, errors = self.run_tool("--workers", "2")
        self.assertEqual(code, 1)
        self.assertIn("a worker process stopped unexpectedly", errors)
        self.assertFalse(os.path.exists(self.out))

    def test_an_existing_result_file_is_not_overwritten(self):
        self.fill_all()
        open(self.out, "w").write("keep me")
        code, _, errors = self.run_tool()
        self.assertEqual(code, 1)
        self.assertIn("already exists", errors)
        self.assertEqual(open(self.out).read(), "keep me")

    def test_a_folder_that_does_not_exist_is_named(self):
        shutil.rmtree(self.old)
        code, _, errors = self.run_tool()
        self.assertEqual(code, 1)
        self.assertIn("the old folder", errors)

    def test_a_sheet_that_cannot_be_read_is_an_error_and_not_a_traceback(self):
        os.remove(self.sheet)
        code, _, errors = self.run_tool()
        self.assertEqual(code, 1)
        self.assertIn("sheet.csv", errors)

    def test_zero_workers_are_refused(self):
        code, _, errors = self.run_tool("--workers", "0")
        self.assertEqual(code, 1)
        self.assertIn("--workers must be at least 1", errors)

    def test_nothing_is_written_to_either_folder(self):
        self.fill_all()
        before = (sorted(os.listdir(self.old)), sorted(os.listdir(self.new)))
        self.run_tool()
        self.assertEqual((sorted(os.listdir(self.old)), sorted(os.listdir(self.new))), before)


if __name__ == "__main__":
    unittest.main()