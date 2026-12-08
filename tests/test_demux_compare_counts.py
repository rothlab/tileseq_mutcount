# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for compare_counts.py (ticket 1.8), the tool in prototypes/demux/ that compares the counts_sample_<ID>.csv files that
tileseq_mut made from two sets of FASTQ files of the same samples. The files here have the layout of a real one: # header
lines (including the long one with the positions outside of the tile), then a table of variants with the columns HGVS and
count.

Run with:  python -m pytest tests/test_demux_compare_counts.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import io
import os
import shutil
import tempfile
import unittest

from prototype_tools import load_tool

TOOL = load_tool("compare_counts")


def write_counts(folder, sample, variants, depth=100000, with_mutations=5000, tile="1", raw_depth=None,
                 nested="run_1/run_1_mut_count"):
    """A counts file in the layout of tileseq_mut's, in a folder inside `folder`, as the real runs have them."""
    directory = os.path.join(folder, nested)
    os.makedirs(directory, exist_ok=True)
    lines = [f"#Sample:{sample}", f"#Tile:{tile}", "#Tile Starts:4", "#Tile Ends:39", "#Condition:QC", "#Replicate:1",
             "#Timepoint:1", "#Posterior cutoff:0.9", "#min cover %:0.9", f"#Raw read depth:{raw_depth or depth}",
             "#Number of read pairs without mutations:0", "#Number of read pairs did not map to gene:0",
             "#Mutation positions outside of the tile:{1: 1, 2: 1, 3: 1, 40: 1, 42: 1}",
             "#Number of reads outside of the tile:0",
             f"#Final read-depth:{depth}", f"#Total read pairs with mutations:{with_mutations}",
             "#Comment: Total read pairs with mutations = Read pairs with mutations that passed the posterior threshold",
             "#Read len for R1: 150", "#Read len for R2: 150", "HGVS,count"]
    lines += [f"{variant},{count}" for variant, count in variants.items()]
    path = os.path.join(directory, f"counts_sample_{sample}.csv")
    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")
    return path


def variants_like(count=40, reads=100):
    return {f"c.{position}A>T": reads for position in range(5, 5 + count)}


class ComparisonTestCase(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="counts_")
        self.addCleanup(shutil.rmtree, self.root, True)
        self.old, self.new = os.path.join(self.root, "old"), os.path.join(self.root, "new")

    def make(self, old_variants, new_variants, sample="97", **keywords):
        write_counts(self.old, sample, old_variants, **{**keywords.get("both", {}), **keywords.get("old", {})})
        write_counts(self.new, sample, new_variants, **{**keywords.get("both", {}), **keywords.get("new", {})})

    def summary(self, *samples, min_count=20):
        lines, tables = TOOL.compare(self.old, self.new, list(samples) or ["97"], min_count)
        return "\n".join(lines), tables

    def run_tool(self, *arguments):
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            try:
                code = TOOL.main(list(arguments))
            except SystemExit as stop:
                code = stop.code
        return code, shown.getvalue(), errors.getvalue()


class ReadingTests(ComparisonTestCase):
    def test_a_counts_file_is_read_with_its_header_and_its_variants(self):
        path = write_counts(self.old, "97", {"c.5A>T": 12, "c.[6A>T;9C>G]": 3}, depth=116063, with_mutations=9573, tile="1")
        counts = TOOL.read_counts(path)
        self.assertEqual((counts.depth, counts.number("Raw read depth"), counts.number("Total read pairs with mutations")),
                         (116063, 116063, 9573))
        self.assertEqual((counts.tile, counts.variants), ("1", {"c.5A>T": 12, "c.[6A>T;9C>G]": 3}))

    def test_the_long_line_of_positions_outside_the_tile_does_not_confuse_the_header(self):
        counts = TOOL.read_counts(write_counts(self.old, "97", {"c.5A>T": 1}))
        self.assertIn("{1: 1, 2: 1", counts.header["Mutation positions outside of the tile"])
        self.assertEqual(counts.variants, {"c.5A>T": 1})

    def test_a_variant_listed_on_two_lines_has_its_counts_added(self):
        path = write_counts(self.old, "97", {"c.5A>T": 12})
        open(path, "a").write("c.5A>T,8\n")
        self.assertEqual(TOOL.read_counts(path).variants, {"c.5A>T": 20})

    def test_a_file_without_variants_is_fine(self):
        self.assertEqual(TOOL.read_counts(write_counts(self.old, "97", {})).variants, {})

    def test_the_share_of_read_pairs_with_mutations_is_taken_of_the_final_depth(self):
        counts = TOOL.read_counts(write_counts(self.old, "97", {}, depth=1000, with_mutations=50, raw_depth=2000))
        self.assertAlmostEqual(counts.mutated_share, 5.0)

    def test_the_file_is_found_however_deep_it_lies(self):
        path = write_counts(self.old, "97", {}, nested="a/b/c")
        self.assertEqual(TOOL.find_counts_file(self.old, "97"), path)

    def test_a_sample_with_no_file_is_named(self):
        write_counts(self.old, "97", {})
        with self.assertRaisesRegex(TOOL.CountsError, "there is no counts_sample_193.csv under"):
            TOOL.find_counts_file(self.old, "193")

    def test_a_sample_with_two_files_is_refused(self):
        write_counts(self.old, "97", {}, nested="run_1")
        write_counts(self.old, "97", {}, nested="run_2")
        with self.assertRaisesRegex(TOOL.CountsError, "more than one counts_sample_97.csv"):
            TOOL.find_counts_file(self.old, "97")

    def test_the_files_of_the_reads_of_one_mate_are_not_taken_for_the_sample(self):
        write_counts(self.old, "97", {})
        with open(os.path.join(self.old, "run_1", "run_1_mut_count", "counts_sample_97_r1.csv"), "w") as handle:
            handle.write("#Raw read depth:1\nHGVS,count\n")
        self.assertTrue(TOOL.find_counts_file(self.old, "97").endswith("counts_sample_97.csv"))

    def test_a_header_without_a_needed_line_is_refused_and_names_it(self):
        path = write_counts(self.old, "97", {})
        text = open(path).read().replace("#Raw read depth:100000\n", "")
        open(path, "w").write(text)
        with self.assertRaisesRegex(TOOL.CountsError, "the header has no 'Raw read depth'"):
            TOOL.read_counts(path)

    def test_a_count_that_is_not_a_number_is_refused(self):
        path = write_counts(self.old, "97", {"c.5A>T": 3})
        open(path, "a").write("c.6A>T,many\n")
        with self.assertRaisesRegex(TOOL.CountsError, "cannot be read"):
            TOOL.read_counts(path)


class RankTests(unittest.TestCase):
    def test_the_rank_correlation_of_known_lists(self):
        self.assertAlmostEqual(TOOL.spearman([1, 2, 3, 4], [10, 20, 30, 45]), 1.0)
        self.assertAlmostEqual(TOOL.spearman([1, 2, 3, 4], [9, 7, 5, 1]), -1.0)
        self.assertAlmostEqual(TOOL.spearman([1, 2, 3, 4, 5], [2, 1, 4, 3, 5]), 0.8)

    def test_equal_values_get_the_mean_rank(self):
        self.assertEqual(TOOL.ranks([5, 1, 5, 9]), [1.5, 0.0, 1.5, 3.0])

    def test_it_is_not_defined_for_too_few_values_or_no_variation(self):
        self.assertIsNone(TOOL.spearman([1, 2], [1, 2]))
        self.assertIsNone(TOOL.spearman([1, 1, 1], [1, 2, 3]))


class ComparisonTests(ComparisonTestCase):
    def test_two_identical_runs_agree_in_everything(self):
        self.make(variants_like(), variants_like())
        text, _ = self.summary()
        self.assertIn("final read depth       old 100,000   new 100,000   (+0.00%)", text)
        self.assertIn("median new/old 1.000, rank correlation", text)
        self.assertIn("that differ by more than the noise (|z| > 4): 0", text)

    def test_more_reads_with_the_same_frequencies_is_not_a_difference(self):
        self.make(variants_like(reads=100), variants_like(reads=120), old={"depth": 100000}, new={"depth": 120000})
        text, _ = self.summary()
        self.assertIn("(+20.00%)", text)
        self.assertIn("median new/old 1.000", text)
        self.assertIn("that differ by more than the noise (|z| > 4): 0", text)

    def test_a_variant_that_is_much_more_frequent_in_the_new_counts_is_listed(self):
        new = variants_like()
        new["c.7A>T"] = 500
        self.make(variants_like(), new)
        text, _ = self.summary()
        self.assertIn("that differ by more than the noise (|z| > 4): 1", text)
        self.assertRegex(text, r"c\.7A>T: old 100 reads, new 500 reads, new/old frequency 5\.00, z = \+\d+")

    def test_a_variant_that_is_much_less_frequent_is_listed_too(self):
        new = variants_like()
        new["c.7A>T"] = 5
        self.make(variants_like(), new)
        self.assertRegex(self.summary()[0], r"c\.7A>T: old 100 reads, new 5 reads, new/old frequency 0\.05, z = -\d+")

    def test_a_difference_within_the_noise_of_the_counts_is_not_listed(self):
        new = variants_like()
        new["c.7A>T"] = 120                                     # 100 against 120 reads: z of about 1.4
        self.make(variants_like(), new)
        self.assertIn("that differ by more than the noise (|z| > 4): 0", self.summary()[0])

    def test_a_variant_with_few_reads_is_not_judged_however_large_its_ratio(self):
        old, new = variants_like(), variants_like()
        old["c.99A>T"], new["c.99A>T"] = 3, 15
        self.make(old, new)
        text, tables = self.summary()
        self.assertIn("judged (at least 20 reads in one run): 40 variants", text)
        self.assertIn("that differ by more than the noise (|z| > 4): 0", text)
        self.assertTrue(any(row["variant"] == "c.99A>T" for row in tables[0][1]))        # but it is in the table

    def test_the_minimum_can_be_changed(self):
        old, new = variants_like(), variants_like()
        old["c.99A>T"], new["c.99A>T"] = 3, 60
        self.make(old, new)
        self.assertIn("that differ by more than the noise (|z| > 4): 0", self.summary(min_count=100)[0])
        self.assertIn("that differ by more than the noise (|z| > 4): 1", self.summary(min_count=20)[0])

    def test_a_variant_only_in_the_new_counts_is_listed_as_new_only_when_it_has_enough_reads(self):
        new = variants_like()
        new["c.99A>T"] = 200
        self.make(variants_like(), new)
        text, _ = self.summary()
        self.assertIn("only old 0   only new 1", text)
        self.assertIn("c.99A>T: old 0 reads, new 200 reads, new/old frequency new only", text)

    def test_the_share_of_reads_with_mutations_is_compared_in_percentage_points(self):
        self.make(variants_like(), variants_like(), old={"with_mutations": 5000}, new={"with_mutations": 6000})
        self.assertIn("reads with mutations   old 5.00%   new 6.00%   (+1.00 percentage points)", self.summary()[0])

    def test_a_shift_of_every_frequency_shows_in_the_median_ratio(self):
        self.make(variants_like(reads=100), variants_like(reads=150))
        self.assertIn("median new/old 1.500", self.summary()[0])

    def test_a_different_tile_in_the_two_runs_is_warned_about(self):
        self.make(variants_like(), variants_like(), old={"tile": "1"}, new={"tile": "12"})
        self.assertIn("WARNING: the tile is 1 in the old counts and 12 in the new", self.summary()[0])

    def test_the_samples_come_in_the_order_given(self):
        self.make(variants_like(), variants_like(), sample="193")
        self.make(variants_like(), variants_like(), sample="97")
        text, _ = self.summary("193", "97")
        self.assertLess(text.index("sample 193"), text.index("sample 97"))

    def test_the_counts_of_the_two_runs_are_not_mixed_up(self):
        self.make(variants_like(count=40), variants_like(count=60))
        self.assertIn("variants               old 40   new 60   in both 40   only old 0   only new 20", self.summary()[0])


class OutputTests(ComparisonTestCase):
    def test_every_variant_of_every_sample_can_be_written_to_a_table(self):
        new = variants_like(count=3)
        new["c.99A>T"] = 7
        self.make(variants_like(count=3), new)
        out = os.path.join(self.root, "variants.tsv")
        code, shown, _ = self.run_tool("--old", self.old, "--new", self.new, "--samples", "97", "--tsv", out)
        self.assertEqual(code, 0)
        self.assertIn(f"wrote {out}", shown)
        rows = [line.split("\t") for line in open(out).read().splitlines()]
        self.assertEqual(rows[0], list(TOOL.TSV_COLUMNS))
        self.assertEqual(len(rows), 1 + 4)
        only_new = next(row for row in rows if row[1] == "c.99A>T")
        self.assertEqual((only_new[0], only_new[2], only_new[3], only_new[6]), ("97", "0", "7", ""))      # no ratio

    def test_an_existing_table_is_not_overwritten(self):
        self.make(variants_like(), variants_like())
        out = os.path.join(self.root, "variants.tsv")
        open(out, "w").write("keep me")
        code, _, errors = self.run_tool("--old", self.old, "--new", self.new, "--samples", "97", "--tsv", out)
        self.assertEqual(code, 1)
        self.assertIn("already exists", errors)
        self.assertEqual(open(out).read(), "keep me")

    def test_a_missing_sample_is_an_error_and_not_a_traceback_and_writes_no_table(self):
        self.make(variants_like(), variants_like())
        out = os.path.join(self.root, "variants.tsv")
        code, _, errors = self.run_tool("--old", self.old, "--new", self.new, "--samples", "97", "193", "--tsv", out)
        self.assertEqual(code, 1)
        self.assertIn("there is no counts_sample_193.csv", errors)
        self.assertFalse(os.path.exists(out))

    def test_the_command_prints_the_summary_and_exits_0(self):
        self.make(variants_like(), variants_like())
        code, shown, errors = self.run_tool("--old", self.old, "--new", self.new, "--samples", "97")
        self.assertEqual((code, errors), (0, ""))
        self.assertIn("sample 97 (tile 1):", shown)

    def test_nothing_is_written_to_the_run_folders(self):
        self.make(variants_like(), variants_like())
        listing = lambda folder: sorted((root, sorted(names)) for root, _, names in os.walk(folder))
        before = (listing(self.old), listing(self.new))
        self.summary()
        self.assertEqual((listing(self.old), listing(self.new)), before)


if __name__ == "__main__":
    unittest.main()