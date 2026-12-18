"""Tests of prototypes/demux/fastq_length_histogram.py: do the reads of every sample have the same length?

The files are made here with known lengths (a uniform sample, a sample with a few short reads, an R2 file) so that every number
the script prints can be worked out by hand. matplotlib is used only when it is installed.
"""
import ast
import contextlib
import csv
import gzip
import io
import os
import shutil
import sys
import tempfile
import unittest
from collections import Counter, OrderedDict
from unittest import mock

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "prototypes", "demux"))

import fastq_length_histogram as L  # noqa: E402

try:
    import matplotlib  # noqa: F401
    HAVE_MATPLOTLIB = True
except ImportError:
    HAVE_MATPLOTLIB = False


def write_fastq(path, lengths):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "wt") as handle:
        for number, length in enumerate(lengths):
            handle.write("@read%d\n%s\n+\n%s\n" % (number, "A" * length, "I" * length))


class Workspace(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.folder, True)

    def path(self, name):
        return os.path.join(self.folder, name)

    def fastq(self, name, lengths):
        write_fastq(self.path(name), lengths)
        return self.path(name)


class NameTests(unittest.TestCase):
    def test_the_mate_comes_from_the_file_name(self):
        self.assertEqual(L.mate_of("/data/21_S21_L001_R1_001.fastq.gz"), 1)
        self.assertEqual(L.mate_of("/data/21_S21_L001_R2_001.fastq.gz"), 2)
        self.assertEqual(L.mate_of("sample_R1.fastq"), 1)
        self.assertEqual(L.mate_of("sample_R2.fq.gz"), 2)

    def test_a_name_without_a_mate_gives_none(self):
        self.assertIsNone(L.mate_of("reads.fastq"))
        self.assertIsNone(L.mate_of("/data/R1_reads.fastq"))        # R1 must stand between underscores or before a dot

    def test_the_mate_is_taken_from_the_name_and_not_from_the_folder(self):
        self.assertIsNone(L.mate_of("/runs/_R1_/reads.fastq"))

    def test_the_sample_is_the_part_before_the_first_underscore(self):
        self.assertEqual(L.sample_of("/data/21_S21_L001_R1_001.fastq.gz"), "21")
        self.assertEqual(L.sample_of("Undetermined_S0_R1_001.fastq.gz"), "Undetermined")


class CountTests(Workspace):
    def test_the_lengths_are_counted_in_a_plain_file(self):
        path = self.fastq("a.fastq", [100, 100, 98, 100, 50])
        self.assertEqual(L.lengths_of(path), Counter({100: 3, 98: 1, 50: 1}))

    def test_the_lengths_are_counted_in_a_gzipped_file(self):
        path = self.fastq("a.fastq.gz", [151] * 7 + [150])
        self.assertEqual(L.lengths_of(path), Counter({151: 7, 150: 1}))

    def test_max_reads_stops_after_that_many_reads(self):
        path = self.fastq("a.fastq", [100] * 5 + [30] * 5)
        self.assertEqual(L.lengths_of(path, 5), Counter({100: 5}))
        self.assertEqual(L.lengths_of(path, 7), Counter({100: 5, 30: 2}))

    def test_an_empty_file_gives_no_reads(self):
        self.assertEqual(L.lengths_of(self.fastq("a.fastq", [])), Counter())

    def test_a_file_that_is_not_fastq_is_refused(self):
        path = self.path("a.fastq")
        with open(path, "w") as handle:
            handle.write(">fasta\nACGT\n")
        with self.assertRaises(L.LengthError):
            L.lengths_of(path)

    def test_a_record_whose_third_line_is_not_a_plus_is_refused(self):
        path = self.path("a.fastq")
        with open(path, "w") as handle:
            handle.write("@r\nACGT\nACGT\nIIII\n")
        with self.assertRaises(L.LengthError):
            L.lengths_of(path)

    def test_a_record_cut_short_is_refused(self):
        path = self.path("a.fastq")
        with open(path, "w") as handle:
            handle.write("@r\nACGT\n+\n")
        with self.assertRaises(L.LengthError):
            L.lengths_of(path)

    def test_a_missing_file_is_refused_with_a_message(self):
        with self.assertRaises(L.LengthError):
            L.lengths_of(self.path("missing.fastq"))

    def test_a_damaged_gzip_file_is_refused_with_a_message(self):
        path = self.fastq("a.fastq.gz", [100] * 200)
        with open(path, "rb") as handle:
            data = handle.read()
        with open(path, "wb") as handle:
            handle.write(data[:len(data) // 2])
        with self.assertRaises(L.LengthError):
            L.lengths_of(path)


class SummaryTests(Workspace):
    def result(self):
        return OrderedDict([
            (self.fastq("21_S21_L001_R1_001.fastq", [151] * 99 + [120]), None),
            (self.fastq("21_S21_L001_R2_001.fastq", [151] * 100), None),
            (self.fastq("26_S26_L001_R1_001.fastq", [151] * 100), None),
        ])

    def surveyed(self):
        return L.survey(list(self.result()))

    def test_describe_gives_reads_shortest_longest_commonest_and_share(self):
        self.assertEqual(L.describe(Counter({151: 99, 120: 1})), (100, 120, 151, 151, 0.99))

    def test_describe_of_nothing_is_zeros(self):
        self.assertEqual(L.describe(Counter()), (0, 0, 0, 0, 0.0))

    def test_the_totals_are_counted_by_mate(self):
        by_mate = L.totals(self.surveyed())
        self.assertEqual(by_mate[1], Counter({151: 199, 120: 1}))
        self.assertEqual(by_mate[2], Counter({151: 100}))
        self.assertEqual(by_mate[0], Counter())

    def test_a_file_without_a_mate_in_its_name_is_counted_under_zero(self):
        path = self.fastq("reads.fastq", [10, 10])
        self.assertEqual(L.totals(L.survey([path]))[0], Counter({10: 2}))

    def test_uniform_files_say_every_read_has_the_same_length(self):
        paths = [self.fastq("1_S1_R1_001.fastq", [151] * 10), self.fastq("2_S2_R1_001.fastq", [151] * 10)]
        lines = L.summary_lines(L.survey(paths))
        self.assertIn("Every read has the same length.", lines)
        self.assertIn("1 length found: 151", lines)

    def test_one_short_read_makes_the_verdict_say_the_lengths_differ(self):
        lines = L.summary_lines(self.surveyed())
        self.assertIn("The reads do NOT all have the same length.", lines)
        self.assertIn("2 lengths found: 120, 151", lines)

    def test_the_line_of_a_file_has_its_numbers(self):
        line = [line for line in L.summary_lines(self.surveyed()) if line.startswith("21_S21_L001_R1_001")][0]
        self.assertEqual(line.split()[1:], ["100", "120", "151", "151", "99.00%"])

    def test_the_total_lines_come_for_each_mate_that_has_reads(self):
        lines = L.summary_lines(self.surveyed())
        self.assertTrue(any(line.startswith("all R1 ") for line in lines))
        self.assertTrue(any(line.startswith("all R2 ") for line in lines))
        self.assertFalse(any(line.startswith("all (no mate") for line in lines))

    def test_the_table_has_one_row_for_each_length_of_each_file(self):
        path = os.path.join(self.folder, "table.tsv")
        L.write_table(path, self.surveyed())
        with open(path, newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        self.assertEqual(rows[0], ["file", "sample", "mate", "length", "reads"])
        self.assertEqual(rows[1:], [["21_S21_L001_R1_001.fastq", "21", "1", "120", "1"], ["21_S21_L001_R1_001.fastq", "21", "1", "151", "99"],
                                    ["21_S21_L001_R2_001.fastq", "21", "2", "151", "100"], ["26_S26_L001_R1_001.fastq", "26", "1", "151", "100"]])

    def test_the_text_histogram_lists_the_lengths_in_order_with_the_largest_bar_longest(self):
        lines = L.text_histogram(Counter({151: 1000, 120: 10}), width=40)
        self.assertEqual([line.split()[0] for line in lines], ["120", "151"])
        self.assertEqual(lines[1].split()[1], "#" * 40)
        self.assertEqual(len(lines[0].split()[1]), 13)             # int(40 * log10(11) / log10(1001)): a log scale, not a linear one
        self.assertEqual(L.text_histogram(Counter()), [])


class FigureTests(Workspace):
    def uniform(self):
        return [self.fastq("1_S1_R1_001.fastq", [151] * 20), self.fastq("1_S1_R2_001.fastq", [151] * 20),
                self.fastq("2_S2_R1_001.fastq", [151] * 19 + [140]), self.fastq("2_S2_R2_001.fastq", [151] * 20)]

    @unittest.skipUnless(HAVE_MATPLOTLIB, "matplotlib is not installed")
    def test_the_figure_is_written_as_a_png(self):
        png = self.path("figure.png")
        self.assertTrue(L.draw(L.survey(self.uniform()), png))
        with open(png, "rb") as handle:
            self.assertEqual(handle.read(8), b"\x89PNG\r\n\x1a\n")

    @unittest.skipUnless(HAVE_MATPLOTLIB, "matplotlib is not installed")
    def test_a_single_length_still_draws(self):
        png = self.path("single.png")
        paths = [self.fastq("1_S1_R1_001.fastq", [151] * 5)]
        self.assertTrue(L.draw(L.survey(paths), png))
        self.assertTrue(os.path.getsize(png) > 1000)

    def test_without_matplotlib_the_figure_is_skipped_and_false_is_returned(self):
        png = self.path("none.png")
        with mock.patch.dict(sys.modules, {"matplotlib": None, "matplotlib.pyplot": None}):
            self.assertFalse(L.draw(L.survey(self.uniform()), png))
        self.assertFalse(os.path.exists(png))


class CommandLineTests(Workspace):
    def call(self, args):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                code = L.main(args)
            except SystemExit as stop:
                code = stop.code
        return code, out.getvalue(), err.getvalue()

    def test_the_run_writes_the_table_and_prints_the_verdict(self):
        paths = [self.fastq("1_S1_R1_001.fastq.gz", [151] * 30), self.fastq("1_S1_R2_001.fastq.gz", [151] * 30)]
        prefix = self.path("lengths")
        code, out, err = self.call(paths + ["--out", prefix])
        self.assertEqual(code, 0, err)
        self.assertIn("Every read has the same length.", out)
        self.assertTrue(os.path.exists(prefix + ".tsv"))

    def test_without_matplotlib_the_text_histogram_is_printed(self):
        paths = [self.fastq("1_S1_R1_001.fastq", [151] * 30 + [100] * 3)]
        with mock.patch.dict(sys.modules, {"matplotlib": None, "matplotlib.pyplot": None}):
            code, out, err = self.call(paths + ["--out", self.path("x")])
        self.assertEqual(code, 0, err)
        self.assertIn("matplotlib is not installed", out)
        self.assertIn("   100 ", out)

    def test_max_reads_is_passed_on(self):
        paths = [self.fastq("1_S1_R1_001.fastq", [151] * 10 + [100] * 10)]
        code, out, err = self.call(paths + ["--out", self.path("x"), "--max-reads", "10"])
        self.assertEqual(code, 0, err)
        self.assertIn("Every read has the same length.", out)

    def test_a_missing_file_returns_two_with_a_message(self):
        code, out, err = self.call([self.path("missing.fastq"), "--out", self.path("x")])
        self.assertEqual((code, out), (2, ""))
        self.assertIn("is not a file", err)

    def test_a_file_that_is_not_fastq_returns_two(self):
        path = self.path("bad.fastq")
        with open(path, "w") as handle:
            handle.write("hello\n")
        code, _, err = self.call([path, "--out", self.path("x")])
        self.assertEqual(code, 2)
        self.assertIn("fastq_length_histogram:", err)

    def test_no_files_is_an_error(self):
        self.assertNotEqual(self.call(["--out", "x"])[0], 0)


class HygieneTests(unittest.TestCase):
    SOURCE = os.path.join(ROOT, "prototypes", "demux", "fastq_length_histogram.py")

    def test_the_source_has_no_line_wider_than_125_columns(self):
        with open(self.SOURCE, encoding="utf-8") as handle:
            wide = [number for number, line in enumerate(handle, 1) if len(line.rstrip("\n")) > 125]
        self.assertEqual(wide, [])

    @unittest.skipIf(sys.version_info < (3, 8), "feature_version needs Python 3.8 or later")
    def test_the_source_parses_as_python_37(self):
        with open(self.SOURCE, encoding="utf-8") as handle:
            ast.parse(handle.read(), feature_version=(3, 7))

    def test_the_source_imports_only_the_standard_library_at_the_top(self):
        with open(self.SOURCE, encoding="utf-8") as handle:
            tree = ast.parse(handle.read())
        modules = set()
        for node in tree.body:
            if isinstance(node, ast.Import):
                modules.update(alias.name.split(".")[0] for alias in node.names)
            elif isinstance(node, ast.ImportFrom):
                modules.add(node.module.split(".")[0])
        self.assertTrue(modules <= {"argparse", "csv", "gzip", "os", "re", "sys", "collections"}, modules)


if __name__ == "__main__":
    unittest.main()