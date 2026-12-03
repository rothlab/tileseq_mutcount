# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for make_spread_subset.py (ticket 1.6), the tool in prototypes/demux/ that takes every Nth read pair of whole samples,
so that the subset of an acceptance run spans the whole file and not only its first flowcell tiles. The files here are
small and built in code: 1,000 pairs in four tiles of 250.

Run with:  python -m pytest tests/test_demux_spread_subset.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import gzip
import io
import os
import shutil
import tempfile
import unittest
from unittest import mock

from prototype_tools import load_tool

TOOL = load_tool("make_spread_subset")
PAIRS, PER_TILE = 1000, 250


def pair_name(number):
    return f"SIM:1:FC:1:{1101 + number // PER_TILE}:{number:05d}:{number % 97:05d}"


def record(name, number, mate):
    sequence = "ACGT"[number % 4] * 20
    return f"@{name} {mate}:N:0:ACGT\n{sequence}\n+\n{'I' * 20}\n"


def write_gz(path, text):
    with gzip.open(path, "wt") as handle:
        handle.write(text)


def read_text(path):
    with gzip.open(path, "rt") as handle:
        return handle.read()


def records_of(path):
    lines = read_text(path).splitlines()
    return ["\n".join(lines[start:start + 4]) + "\n" for start in range(0, len(lines), 4)]


class SpreadTestCase(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="spread_")
        self.addCleanup(shutil.rmtree, self.root, True)
        self.raw, self.out = os.path.join(self.root, "raw"), os.path.join(self.root, "subset")
        os.mkdir(self.raw)
        self.write_sample("97")

    def write_sample(self, sample, pairs=PAIRS, name=pair_name):
        for mate in (1, 2):
            write_gz(os.path.join(self.raw, f"{sample}_S{sample}_R{mate}_001.fastq.gz"),
                     "".join(record(name(number), number, mate) for number in range(pairs)))

    def raw_path(self, sample, mate):
        return os.path.join(self.raw, f"{sample}_S{sample}_R{mate}_001.fastq.gz")

    def out_path(self, sample, mate):
        return os.path.join(self.out, f"{sample}_S{sample}_R{mate}_001.fastq.gz")

    def run_tool(self, *extra, samples=("97",), out=None):
        argv = [self.raw, out or self.out, "--samples", *samples, *extra]
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            try:
                code = TOOL.main(argv)
            except SystemExit as stop:                  # argparse ends a mistake in the command line this way
                code = stop.code
        return code, shown.getvalue(), errors.getvalue()


class SelectionTests(SpreadTestCase):
    def test_it_keeps_every_nth_pair_from_the_offset(self):
        code, _, errors = self.run_tool("--every", "40", "--offset", "20")
        self.assertEqual((code, errors), (0, ""))
        expected = [record(pair_name(number), number, 1) for number in range(20, PAIRS, 40)]
        self.assertEqual(len(expected), 25)
        self.assertEqual(records_of(self.out_path("97", 1)), expected)

    def test_both_mates_are_kept_together_unchanged_and_in_order(self):
        self.run_tool("--every", "40", "--offset", "20")
        for mate in (1, 2):
            expected = [record(pair_name(number), number, mate) for number in range(20, PAIRS, 40)]
            self.assertEqual(records_of(self.out_path("97", mate)), expected)

    def test_every_one_keeps_every_pair(self):
        self.run_tool("--every", "1", "--offset", "0")
        for mate in (1, 2):
            self.assertEqual(read_text(self.out_path("97", mate)), read_text(self.raw_path("97", mate)))

    def test_the_files_have_the_names_of_the_inputs(self):
        self.run_tool()
        self.assertEqual(sorted(os.listdir(self.out)), ["97_S97_R1_001.fastq.gz", "97_S97_R2_001.fastq.gz"])

    def test_only_the_samples_asked_for_are_taken(self):
        self.write_sample("98")
        self.run_tool()
        self.assertEqual(sorted(os.listdir(self.out)), ["97_S97_R1_001.fastq.gz", "97_S97_R2_001.fastq.gz"])

    def test_two_samples_in_one_run(self):
        self.write_sample("98", pairs=500)
        code, shown, _ = self.run_tool("--every", "50", "--offset", "0", samples=("97", "98"))
        self.assertEqual(code, 0)
        self.assertEqual((len(records_of(self.out_path("97", 1))), len(records_of(self.out_path("98", 1)))), (20, 10))
        self.assertIn("wrote 4 files", shown)

    def test_a_slash_one_and_slash_two_on_the_names_is_not_a_disagreement(self):
        for mate in (1, 2):
            write_gz(self.raw_path("97", mate), "".join(
                f"@read{number}/{mate}\nACGT\n+\nIIII\n" for number in range(100)))
        code, _, errors = self.run_tool("--every", "10", "--offset", "0")
        self.assertEqual((code, errors), (0, ""))

    def test_the_same_input_gives_the_same_bytes_at_any_time(self):
        second = os.path.join(self.root, "again")
        with mock.patch("time.time", return_value=1_000_000_000):         # gzip writes the time unless it is told not to
            self.run_tool()
        with mock.patch("time.time", return_value=2_000_000_000):
            self.run_tool(out=second)
        for mate in (1, 2):
            with open(self.out_path("97", mate), "rb") as first, open(os.path.join(second, os.path.basename(
                    self.out_path("97", mate))), "rb") as other:
                self.assertEqual(first.read(), other.read())


class ReportTests(SpreadTestCase):
    def test_the_subset_reaches_every_tile_while_the_first_pairs_reach_one(self):
        _, shown, _ = self.run_tool("--every", "40", "--offset", "20", "--first", "250")
        self.assertIn("sample 97: 1,000 pairs, kept 25 (every 40th, from pair 20)", shown)
        self.assertIn("lane and tile combinations: whole sample 4, first 250 pairs 1, kept pairs 4", shown)

    def test_names_that_are_not_illumina_names_are_still_subset_and_say_so(self):
        for mate in (1, 2):
            write_gz(self.raw_path("97", mate), "".join(f"@read{number}\nACGT\n+\nIIII\n" for number in range(100)))
        code, shown, _ = self.run_tool("--every", "10", "--offset", "0")
        self.assertEqual(code, 0)
        self.assertIn("not in Illumina format", shown)
        self.assertEqual(len(records_of(self.out_path("97", 1))), 10)


class RefusalTests(SpreadTestCase):
    def assert_refused(self, code, errors, *expected):
        self.assertEqual(code, 1)
        for text in expected:
            self.assertIn(text, errors)

    def test_it_will_not_write_into_the_fastq_folder(self):
        before = read_text(self.raw_path("97", 1))
        code, _, errors = self.run_tool(out=self.raw)
        self.assert_refused(code, errors, "is the FASTQ folder")
        self.assertEqual(read_text(self.raw_path("97", 1)), before)

    def test_it_will_not_overwrite_a_file_that_is_there(self):
        self.run_tool()
        code, _, errors = self.run_tool()
        self.assert_refused(code, errors, "already exists")

    def test_names_that_disagree_stop_it_at_the_pair_and_leave_no_file_behind(self):
        text = "".join(record(pair_name(number) if number != 6 else "OTHER:1:FC:1:1101:00006:00006", number, 2)
                       for number in range(PAIRS))
        write_gz(self.raw_path("97", 2), text)
        code, _, errors = self.run_tool()
        self.assert_refused(code, errors, "disagree at pair 7")
        self.assertEqual(os.listdir(self.out), [])

    def test_an_r2_file_that_ends_early_is_reported(self):
        write_gz(self.raw_path("97", 2), "".join(record(pair_name(number), number, 2) for number in range(900)))
        code, _, errors = self.run_tool()
        self.assert_refused(code, errors, "same number of pairs", "after pair 900")
        self.assertEqual(os.listdir(self.out), [])

    def test_a_file_cut_off_in_a_record_is_reported(self):
        text = "".join(record(pair_name(number), number, 1) for number in range(PAIRS))
        write_gz(self.raw_path("97", 1), text[:-30])
        code, _, errors = self.run_tool()
        self.assert_refused(code, errors, "cut off", "record 1000")
        self.assertEqual(os.listdir(self.out), [])

    def test_a_sample_with_no_files_names_the_sample_and_the_folder(self):
        code, _, errors = self.run_tool(samples=("97", "55"))
        self.assert_refused(code, errors, "sample 55", "found 0", self.raw)
        self.assertFalse(os.path.exists(self.out))

    def test_two_files_for_one_mate_are_refused(self):
        shutil.copy(self.raw_path("97", 1), os.path.join(self.raw, "97_S97_R1_002.fastq.gz"))
        code, _, errors = self.run_tool()
        self.assert_refused(code, errors, "expected one R1 file", "found 2")

    def test_numbers_that_cannot_work_are_refused_and_nothing_is_written(self):
        for argument in (("--every", "0"), ("--every", "40", "--offset", "40"), ("--every", "40", "--offset", "-1")):
            with self.subTest(argument):
                code, _, errors = self.run_tool(*argument)
                self.assertEqual(code, 1)
                self.assertIn("--every must be at least 1", errors)
                self.assertFalse(os.path.exists(self.out))

    def test_a_command_line_without_samples_is_a_usage_error(self):
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            with self.assertRaises(SystemExit) as stop:
                TOOL.main([self.raw, self.out])
        self.assertEqual(stop.exception.code, 2)
        self.assertIn("--samples", errors.getvalue())


if __name__ == "__main__":
    unittest.main()