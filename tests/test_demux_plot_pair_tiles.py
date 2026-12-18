"""Tests of prototypes/demux/plot_pair_tiles.py: in which tile do the pairs that are not of a sample's own tile lie?

The tables are made here with numbers that can be added up by hand. matplotlib is used only when it is installed.
"""
import ast
import contextlib
import csv
import io
import os
import shutil
import sys
import tempfile
import unittest
from unittest import mock

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "prototypes", "demux"))

import plot_pair_tiles as P  # noqa: E402

try:
    import matplotlib  # noqa: F401
    HAVE_MATPLOTLIB = True
except ImportError:
    HAVE_MATPLOTLIB = False

HEADER = ["sample", "tile", "category", "the_pair_lies", "relation", "pairs"]
# two samples of tile 3 and one of tile 4; the mapped pairs are 1,000 + 1,000 for tile 3 and 500 for tile 4
ROWS = [
    ["1", "3", "own", "3", "own", "900"],
    ["1", "3", "depth_only", "6", "later", "8"],
    ["1", "3", "depth_only", "9", "partner", "2"],
    ["1", "3", "recovered", "4", "later", "10"],
    ["1", "3", "not_counted", "2", "earlier", "80"],
    ["11", "3", "own", "3", "own", "950"],
    ["11", "3", "depth_only", "6", "later", "12"],
    ["11", "3", "depth_only", "mixed", "mixed", "3"],
    ["11", "3", "not_counted", "2", "earlier", "35"],
    ["2", "4", "own", "4", "own", "480"],
    ["2", "4", "depth_only", "9", "partner", "5"],
    ["2", "4", "not_counted", "2", "earlier", "15"],
]


class Workspace(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.folder, True)

    def path(self, name):
        return os.path.join(self.folder, name)

    def table(self, rows=None, header=None, name="regions.tsv"):
        with open(self.path(name), "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(header or HEADER)
            writer.writerows(ROWS if rows is None else rows)
        return self.path(name)


class ReadTests(Workspace):
    def test_the_rows_are_read_with_the_pairs_as_numbers(self):
        rows = P.read_regions(self.table())
        self.assertEqual(len(rows), 12)
        self.assertEqual(rows[1]["pairs"], 8)
        self.assertEqual(rows[1]["the_pair_lies"], "6")

    def test_a_table_without_a_column_is_refused_and_the_column_is_named(self):
        path = self.table(header=["sample", "tile", "category", "the_pair_lies", "pairs"], rows=[["1", "3", "own", "3", "5"]])
        with self.assertRaises(P.PlotError) as caught:
            P.read_regions(path)
        self.assertIn("relation", str(caught.exception))

    def test_a_pairs_value_that_is_not_a_number_is_refused_with_its_line(self):
        path = self.table(rows=[["1", "3", "own", "3", "own", "5"], ["1", "3", "own", "3", "own", "many"]])
        with self.assertRaises(P.PlotError) as caught:
            P.read_regions(path)
        self.assertIn("line 3", str(caught.exception))

    def test_an_empty_table_is_refused(self):
        with self.assertRaises(P.PlotError):
            P.read_regions(self.table(rows=[]))

    def test_a_missing_file_is_refused_with_a_message(self):
        with self.assertRaises(P.PlotError):
            P.read_regions(self.path("missing.tsv"))


class NumbersTests(Workspace):
    def rows(self):
        return P.read_regions(self.table())

    def test_tile_labels_sort_as_numbers_first_and_the_other_labels_after(self):
        self.assertEqual(sorted(["10", "mixed", "2", "9", "none"], key=P.tile_key), ["2", "9", "10", "mixed", "none"])

    def test_the_pairs_of_a_kind_are_added_up_by_tile_and_split_by_the_partner(self):
        self.assertEqual(P.by_tile(self.rows(), "depth_only"),
                         {"6": {"partner": 0, "other": 20}, "9": {"partner": 7, "other": 0}, "mixed": {"partner": 0, "other": 3}})

    def test_the_set_aside_pairs_are_added_up_by_tile(self):
        self.assertEqual(P.by_tile(self.rows(), "not_counted"), {"2": {"partner": 0, "other": 130}})

    def test_a_kind_with_no_pairs_gives_an_empty_table(self):
        self.assertEqual(P.by_tile(self.rows(), "nothing"), {})

    def test_the_mapped_pairs_of_the_samples_of_a_tile_are_those_of_every_kind(self):
        mapped = P.mapped_by_sample_tile(self.rows())
        self.assertEqual(mapped["3"], 1000 + 1000)       # sample 1: 900+8+2+10+80; sample 11: 950+12+3+35
        self.assertEqual(mapped["4"], 500)

    def test_the_shares_are_of_the_mapped_pairs_of_the_samples_of_that_tile(self):
        cells = P.shares(self.rows())
        self.assertAlmostEqual(cells[("3", "6")], 100.0 * 20 / 2000)
        self.assertAlmostEqual(cells[("3", "9")], 100.0 * 2 / 2000)
        self.assertAlmostEqual(cells[("4", "9")], 100.0 * 5 / 500)
        self.assertNotIn(("3", "3"), cells)               # own pairs are not depth-only

    def test_the_table_rows_give_the_percent_of_all_the_mapped_pairs(self):
        rows = {(row[0], row[1]): row for row in P.table_rows(self.rows())}
        self.assertEqual(rows[("depth_only", "6")], ["depth_only", "6", 0, 20, 20, "%.4f" % (100.0 * 20 / 2500)])
        self.assertEqual(rows[("depth_only", "9")], ["depth_only", "9", 7, 0, 7, "%.4f" % (100.0 * 7 / 2500)])
        self.assertEqual(rows[("not_counted", "2")][4], 130)

    def test_the_table_lists_the_depth_only_tiles_in_order_with_the_non_numbers_last(self):
        tiles = [row[1] for row in P.table_rows(self.rows()) if row[0] == "depth_only"]
        self.assertEqual(tiles, ["6", "9", "mixed"])

    def test_the_text_lines_have_a_header_and_a_line_for_each_row(self):
        lines = P.text_lines(self.rows())
        self.assertTrue(lines[0].startswith("kind"))
        self.assertEqual(len(lines), 1 + len(P.table_rows(self.rows())))

    def test_the_table_file_has_the_rows(self):
        path = self.path("out.tsv")
        P.write_table(path, self.rows())
        with open(path, newline="") as handle:
            written = list(csv.reader(handle, delimiter="\t"))
        self.assertEqual(written[0], ["category", "the_pair_lies", "partner_tile", "other_tiles", "pairs", "percent_of_mapped_pairs"])
        self.assertEqual(len(written) - 1, len(P.table_rows(self.rows())))


class FigureTests(Workspace):
    @unittest.skipUnless(HAVE_MATPLOTLIB, "matplotlib is not installed")
    def test_the_figure_is_written_as_a_png(self):
        png = self.path("figure.png")
        self.assertTrue(P.draw(P.read_regions(self.table()), png))
        with open(png, "rb") as handle:
            self.assertEqual(handle.read(8), b"\x89PNG\r\n\x1a\n")

    @unittest.skipUnless(HAVE_MATPLOTLIB, "matplotlib is not installed")
    def test_a_table_with_no_depth_only_pairs_still_draws(self):
        png = self.path("none.png")
        rows = P.read_regions(self.table(rows=[["1", "3", "own", "3", "own", "10"], ["1", "3", "not_counted", "2", "earlier", "2"]]))
        self.assertTrue(P.draw(rows, png))
        self.assertTrue(os.path.getsize(png) > 1000)

    def test_without_matplotlib_the_figure_is_skipped(self):
        png = self.path("skipped.png")
        with mock.patch.dict(sys.modules, {"matplotlib": None, "matplotlib.pyplot": None}):
            self.assertFalse(P.draw(P.read_regions(self.table()), png))
        self.assertFalse(os.path.exists(png))


class CommandLineTests(Workspace):
    def call(self, args):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                code = P.main(args)
            except SystemExit as stop:
                code = stop.code
        return code, out.getvalue(), err.getvalue()

    def test_the_run_writes_the_table_and_prints_it(self):
        prefix = self.path("tiles")
        code, out, err = self.call([self.table(), "--out", prefix])
        self.assertEqual(code, 0, err)
        self.assertIn("depth_only", out)
        self.assertTrue(os.path.exists(prefix + ".tsv"))

    def test_without_matplotlib_only_the_table_is_written(self):
        prefix = self.path("tiles")
        with mock.patch.dict(sys.modules, {"matplotlib": None, "matplotlib.pyplot": None}):
            code, out, err = self.call([self.table(), "--out", prefix])
        self.assertEqual(code, 0, err)
        self.assertIn("matplotlib is not installed", out)
        self.assertFalse(os.path.exists(prefix + ".png"))

    def test_a_bad_table_returns_two_with_a_message(self):
        code, out, err = self.call([self.path("missing.tsv"), "--out", self.path("x")])
        self.assertEqual((code, out), (2, ""))
        self.assertIn("plot_pair_tiles:", err)

    def test_the_out_prefix_is_required(self):
        self.assertNotEqual(self.call([self.table()])[0], 0)


class HygieneTests(unittest.TestCase):
    SOURCE = os.path.join(ROOT, "prototypes", "demux", "plot_pair_tiles.py")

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
        self.assertTrue(modules <= {"argparse", "csv", "sys", "collections"}, modules)


if __name__ == "__main__":
    unittest.main()