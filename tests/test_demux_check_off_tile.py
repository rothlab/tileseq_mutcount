# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for check_off_tile.py (ticket 1.8), the script in prototypes/demux/ that checks the off-tile files of a finished run
against the manifest, the tile files and the raw FASTQ files. Each test runs the command on the stand-in for bowtie2 and
then, mostly, damages the output in one way that the script has to find. In these runs job 97 has two off-tile pairs ("off"
and "off2"), so that the order of the pairs can be tested, and job 98 has none.

Run with:  python -m pytest tests/test_demux_check_off_tile.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import gzip
import io
import os
import tempfile
import unittest

from prototype_tools import load_tool
from standin_aligner import JOB_97_CASES, write_fastq_pair
from test_demux_cli import CliTestCase

TOOL = load_tool("check_off_tile")
OFF_R1 = os.path.join("off_tile", "97_S97_off_tile_R1_001.fastq.gz")
OFF_R2 = os.path.join("off_tile", "97_S97_off_tile_R2_001.fastq.gz")
JOB_98_R1 = os.path.join("off_tile", "98_S98_off_tile_R1_001.fastq.gz")


def records(path):
    """The records of a gzipped FASTQ file, each as its four lines in one string."""
    with gzip.open(path, "rt") as handle:
        lines = handle.read().splitlines(keepends=True)
    return ["".join(lines[start:start + 4]) for start in range(0, len(lines), 4)]


def write_records(path, items):
    with gzip.open(path, "wt") as handle:
        handle.write("".join(items))


class CheckOffTileTestCase(CliTestCase):
    def setUp(self):
        super().setUp()
        write_fastq_pair(self.raw, "97", [case for case in JOB_97_CASES if not case[0].startswith("u")]
                         + [("off2", (481, 60), (481, 60))])          # two pairs that go to no tile: off and off2

    def run_and_check(self, *extra):
        self.assertEqual(self.run_command(*extra)[0], 0)
        return self.check()

    def generate(self, *extra):
        """Run the command, which writes the files that these tests are about."""
        self.assertEqual(self.run_command(*extra)[0], 0)

    def check(self, raw=None, output=None):
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            code = TOOL.main(["--output", output or self.out, "--raw", raw or self.raw])
        return code, shown.getvalue(), errors.getvalue()

    def edit(self, name, change):
        """Rewrite an output file with `change` applied to the list of its records."""
        path = self.path(name)
        write_records(path, change(records(path)))

    def edit_both(self, change):
        self.edit(OFF_R1, change)
        self.edit(OFF_R2, change)

    def raw_record(self, mate, label):
        path = os.path.join(self.raw, f"97_S97_R{mate}_001.fastq.gz")
        return next(record for record in records(path) if record.startswith(f"@{label}__"))

    def change_manifest(self, old, new):
        path = self.path("demux_manifest.tsv")
        with open(path) as handle:
            text = handle.read()
        self.assertEqual(text.count(old), 1, old)
        with open(path, "w") as handle:
            handle.write(text.replace(old, new))


class GoodRunTests(CheckOffTileTestCase):
    def test_a_good_run_passes_and_says_how_many_pairs_each_job_has(self):
        code, shown, errors = self.run_and_check()
        self.assertEqual((code, errors), (0, ""))
        self.assertIn("job 97: 2 off-tile pairs: PASS", shown)
        self.assertIn("job 98: 0 off-tile pairs: PASS", shown)
        self.assertIn("PASS: 2 job(s) checked", shown)

    def test_a_run_made_with_no_off_tile_has_nothing_to_check(self):
        code, shown, _ = self.run_and_check("--no-off-tile")
        self.assertEqual(code, 0)
        self.assertIn("nothing to check", shown)
        self.assertNotIn("PASS:", shown)

    def test_the_stand_in_run_has_the_two_off_tile_pairs_that_the_tests_rely_on(self):
        self.generate()
        self.assertEqual([record.split("__")[0] for record in records(self.path(OFF_R1))], ["@off", "@off2"])


class DamageTests(CheckOffTileTestCase):
    def test_fewer_pairs_than_the_manifest_says_are_found(self):
        self.generate()
        self.edit_both(lambda items: items[:1])
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertIn("holds 1 pairs, the manifest says 2", shown)
        self.assertIn("FAIL", shown)

    def test_a_pair_in_a_job_that_has_none_is_found(self):
        self.generate()
        self.edit(JOB_98_R1, lambda items: [self.raw_record(1, "off")])
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertIn("job 98", shown)
        self.assertIn("holds 1 pairs, the manifest says 0", shown)

    def test_r1_and_r2_that_do_not_list_the_same_ids_are_found(self):
        self.generate()
        self.edit(OFF_R2, lambda items: [items[0], self.raw_record(2, "t1a")])
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertIn("do not list the same read IDs in the same order", shown)

    def test_a_pair_that_is_also_in_a_tile_file_is_found(self):
        self.generate()
        self.edit(OFF_R1, lambda items: [items[0], self.raw_record(1, "t1a")])
        self.edit(OFF_R2, lambda items: [items[0], self.raw_record(2, "t1a")])
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertIn("1 off-tile pairs are also in 97_S97_R1_001.fastq.gz", shown)

    def test_a_pair_that_is_also_in_the_tile_file_of_the_second_sample_is_found(self):
        self.generate()
        self.edit(OFF_R1, lambda items: [items[0], self.raw_record(1, "t12a")])
        self.edit(OFF_R2, lambda items: [items[0], self.raw_record(2, "t12a")])
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertIn("1 off-tile pairs are also in 193_S193_R1_001.fastq.gz", shown)
        self.assertNotIn("also in 97_S97_R1_001.fastq.gz", shown)

    def test_a_record_of_r2_that_differs_from_the_raw_one_is_found(self):
        self.generate()
        self.edit(OFF_R2, lambda items: [items[0].replace("ACGT", "TTTT", 1), items[1]])
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertRegex(shown, r"the off-tile pair off__\S+ differs from the raw record")

    def test_a_record_that_differs_from_the_raw_one_is_found(self):
        self.generate()
        self.edit(OFF_R1, lambda items: [items[0].replace("ACGT", "TTTT", 1), items[1]])
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertRegex(shown, r"the off-tile pair off__\S+ differs from the raw record")
        self.assertNotIn("not in the raw files", shown)

    def test_a_pair_that_is_not_in_the_raw_files_is_found(self):
        self.generate()
        for mate, name in ((1, OFF_R1), (2, OFF_R2)):
            self.edit(name, lambda items: [items[0].replace("@off__", "@zzz__", 1), items[1]])
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertIn("job 97: 1 off-tile pairs are not in the raw files", shown)
        self.assertNotIn("differs", shown)                     # the other pair is still looked up and found right

    def test_pairs_in_another_order_than_the_raw_files_are_found(self):
        self.generate()
        self.edit_both(lambda items: list(reversed(items)))
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertIn("job 97: the off-tile pairs are not in the order of the raw files", shown)
        self.assertNotIn("not in the raw files", shown)

    def test_a_pair_listed_twice_is_found(self):
        self.generate()
        self.edit_both(lambda items: [items[0], items[0]])
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertIn("job 97: 1 off-tile pairs are listed more than once", shown)

    def test_a_missing_pair_does_not_make_the_pairs_after_it_look_missing(self):
        self.generate()
        for name in (OFF_R1, OFF_R2):
            self.edit(name, lambda items: [items[0].replace("@off__", "@zzz__", 1), items[1]])
        _, shown, _ = self.check()
        self.assertIn("1 off-tile pairs are not in the raw files", shown)
        self.assertNotIn("2 off-tile pairs are not in the raw files", shown)

    def test_only_a_few_differing_pairs_are_named_and_the_rest_are_counted(self):
        self.generate()
        write_fastq_pair(self.raw, "97", [case for case in JOB_97_CASES if not case[0].startswith("u")]
                         + [(f"off{number}", (481, 60), (481, 60)) for number in range(8)])
        self.generate("--force")
        self.edit(OFF_R1, lambda items: [item.replace("ACGT", "TTTT", 1) for item in items])
        _, shown, _ = self.check()
        self.assertEqual(shown.count("differs from the raw record"), TOOL.SHOWN)
        self.assertIn("and 4 more off-tile pairs differ from the raw records", shown)

    def test_a_manifest_whose_two_tables_disagree_is_found(self):
        self.generate()
        self.change_manifest("97\toff_tile\t2\t", "97\toff_tile\t5\t")
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertIn("lists 2 pairs in `off_tile_files`, but 5 pairs that go to no tile in `categories`", shown)

    def test_every_problem_is_reported_and_the_other_job_is_still_checked(self):
        self.generate()
        self.edit_both(lambda items: items[:1])
        self.edit(JOB_98_R1, lambda items: [self.raw_record(1, "off")])
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertIn("job 97: 1 off-tile pairs: 2 problem(s)", shown)             # R1 and R2 each hold 1 pair, not 2
        self.assertRegex(shown, r"job 98: 1 off-tile pairs: \d problem\(s\)")
        self.assertRegex(shown, r"FAIL: \d+ problem\(s\) in 2 job\(s\)")


class PairsThatGoToNoTileTests(CheckOffTileTestCase):
    """The off-tile files hold every pair that goes to no tile: those that fit no tile, those with an unmapped mate, and the
    ambiguous pairs that were dropped. Here job 97 has the stand-in's own cases: off, and u1, u2, u3 (unmapped mates)."""

    def setUp(self):
        super().setUp()
        write_fastq_pair(self.raw, "97", JOB_97_CASES)

    def test_the_unmapped_pairs_are_checked_with_the_others_and_a_good_run_passes(self):
        self.generate()
        code, shown, errors = self.check()
        self.assertEqual((code, errors), (0, ""))
        self.assertIn("job 97: 4 off-tile pairs: PASS", shown)

    def test_the_manifest_is_checked_against_the_unmapped_categories_too(self):
        self.generate()
        self.change_manifest("97\tr1_unmapped\t1\t", "97\tr1_unmapped\t3\t")
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertIn("lists 4 pairs in `off_tile_files`, but 6 pairs that go to no tile in `categories`", shown)

    def test_dropped_ambiguous_pairs_are_counted_and_written_ones_are_not(self):
        self.generate()
        self.change_manifest("97\tambiguous\t0\t", "97\tambiguous\t3\t")
        code, shown, _ = self.check()
        self.assertEqual(code, 1)
        self.assertIn("lists 4 pairs in `off_tile_files`, but 7 pairs that go to no tile in `categories`", shown)
        self.change_manifest("# ambiguous pairs: dropped, written to no tile",
                             "# ambiguous pairs: written to every tile that takes them")
        code, shown, _ = self.check()
        self.assertEqual(code, 0)
        self.assertIn("job 97: 4 off-tile pairs: PASS", shown)


class UnusableInputTests(CheckOffTileTestCase):
    def test_a_missing_off_tile_file_is_an_error_and_not_a_traceback(self):
        self.generate()
        os.remove(self.path(OFF_R1))
        code, _, errors = self.check()
        self.assertEqual(code, 1)
        self.assertIn("cannot be read", errors)

    def test_a_cut_off_file_is_an_error(self):
        self.generate()
        with open(self.path(OFF_R1), "rb") as handle:
            data = handle.read()
        with open(self.path(OFF_R1), "wb") as handle:
            handle.write(data[:len(data) // 2])
        code, _, errors = self.check()
        self.assertEqual(code, 1)
        self.assertIn(OFF_R1, errors)

    def test_a_raw_folder_without_the_files_is_an_error(self):
        self.generate()
        with tempfile.TemporaryDirectory() as empty:
            code, _, errors = self.check(raw=empty)
        self.assertEqual(code, 1)
        self.assertIn("cannot be read", errors)

    def test_a_folder_that_is_not_a_finished_run_is_refused(self):
        with tempfile.TemporaryDirectory() as empty:
            code, _, errors = self.check(output=empty)
        self.assertEqual(code, 1)
        self.assertIn("is not a finished tileseq_demux run", errors)

    def test_a_table_that_is_not_there_has_no_rows(self):
        self.assertEqual(TOOL.manifest_table("## jobs\njob\n97\n", "off_tile_files"), [])

    def test_nothing_is_written_to_the_output_or_the_raw_folder(self):
        self.generate()
        listing = lambda folder: sorted((root, sorted(names)) for root, _, names in os.walk(folder))
        before = (listing(self.out), listing(self.raw))
        self.check()
        self.assertEqual((listing(self.out), listing(self.raw)), before)


if __name__ == "__main__":
    unittest.main()
