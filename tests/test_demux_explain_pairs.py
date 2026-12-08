# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for explain_pairs.py (ticket 1.8), the tool in prototypes/demux/ that runs given read pairs, with the alignments of a
tileseq_mut run, through the classifier of tileseq_demux and says why a pair is not assigned to the tile of its sample.

The alignments mirror the reads that the plate's first demultiplexer assigned to tile 12 of sample 193 and tileseq_demux did
not: R1 starts at reference position 1204 and is `70M81S`, so the read (151 bases) reaches far into the tile, which is
tileseq_mut's test, but only 47 positions of the tile are aligned, fewer than the 64 that tileseq_demux asks of a mate.
The fixture sheet has the plate's geometry: the CDS starts at 111, and tile 12 covers CDS 1117 to 1188.

Run with:  python -m pytest tests/test_demux_explain_pairs.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import io
import os
import shutil
import tempfile
import unittest

from prototype_tools import load_tool
from test_demux_sheet import make_sheet

TOOL = load_tool("explain_pairs")
CDS_START = 111


def sam_line(name, position, cigar, length, flag=0):
    """One SAM line, as bowtie2 writes it with --no-head, for a read of `length` bases."""
    return f"{name}\t{flag}\tAAT\t{position}\t42\t{cigar}\t*\t0\t0\t{'A' * length}\t{'I' * length}\tAS:i:100\n".encode()


def unaligned(name, length=151):
    return f"{name}\t4\t*\t0\t0\t*\t*\t0\t0\t{'A' * length}\t{'I' * length}\n".encode()



class ExplainTestCase(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="explain_")
        self.addCleanup(shutil.rmtree, self.root, True)
        self.sheet_path = os.path.join(self.root, "sheet.csv")
        with open(self.sheet_path, "w") as handle:
            handle.write(make_sheet())
        self.first, self.second, self.names = [], [], []

    def add(self, name, first, second):
        """A pair; each mate is (position, CIGAR, length), or None for a mate that did not align."""
        self.names.append(name)
        for lines, mate in ((self.first, first), (self.second, second)):
            lines.append(unaligned(name) if mate is None else sam_line(name, *mate))

    def write(self, name, content):
        path = os.path.join(self.root, name)
        with open(path, "wb" if isinstance(content, bytes) else "w") as handle:
            handle.write(content)
        return path

    def run_tool(self, sample="193", names=None):
        first, second = self.write("r1.sam", b"".join(self.first)), self.write("r2.sam", b"".join(self.second))
        listed = self.write("names.txt", "\n".join(self.names if names is None else names) + "\n")
        arguments = ["--sheet", self.sheet_path, "--sample", sample, "--sam1", first, "--sam2", second, "--names", listed]
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            code = TOOL.main(arguments)
        return code, shown.getvalue(), errors.getvalue()


class ClassificationTests(ExplainTestCase):
    def test_a_pair_that_covers_the_tile_is_assigned_to_it(self):
        self.add("good", (1227, "72M79S", 151), (1227, "72M", 72))
        code, shown, _ = self.run_tool()
        self.assertEqual(code, 0)
        self.assertIn("assigned:12: 1", shown)
        self.assertNotIn("lack", shown)

    def test_a_read_that_reaches_into_the_tile_but_aligns_only_47_positions_of_it_is_off_tile(self):
        self.add("clipped", (1204, "70M81S", 151), (1227, "72M", 72))
        _, shown, _ = self.run_tool()
        self.assertIn("off_tile: 1", shown)
        self.assertIn("R1 covers 47 positions of tile 12, fewer than the 64 needed: 1", shown)

    def test_the_soft_clipped_read_does_reach_far_enough_by_tileseq_muts_test(self):
        self.add("clipped", (1204, "70M81S", 151), (1227, "72M", 72))
        _, shown, _ = self.run_tool()
        self.assertNotIn("does not reach far enough", shown)           # the whole read of 151 bases ends at CDS 1244

    def test_a_mate_that_is_nowhere_near_the_tile_lacks_both_things(self):
        self.add("far", (1227, "72M79S", 151), (1000, "72M", 72))
        _, shown, _ = self.run_tool()
        self.assertIn("R2 does not reach far enough into tile 12: 1", shown)
        self.assertIn("R2 covers 0 positions of tile 12, fewer than the 64 needed: 1", shown)
        self.assertNotIn("R1 does not", shown)

    def test_a_mate_that_did_not_align_is_unmapped_and_is_not_explained(self):
        self.add("lost", (1227, "72M79S", 151), None)
        _, shown, _ = self.run_tool()
        self.assertIn("r2_unmapped: 1", shown)
        self.assertNotIn("lack", shown)

    def test_pairs_with_the_same_shape_are_counted_together(self):
        for number in range(3):
            self.add(f"clipped{number}", (1204, "70M81S", 151), (1227, "72M", 72))
        _, shown, _ = self.run_tool()
        self.assertIn("3 x off_tile: R1 1204/70/151, R2 1227/72/72", shown)
        self.assertIn("R1 covers 47 positions of tile 12, fewer than the 64 needed: 3", shown)

    def test_a_mate_that_runs_past_the_end_of_the_tile_counts_only_the_part_inside_it(self):
        self.add("late", (1270, "100M51S", 151), (1227, "72M", 72))           # CDS 1160 to 1259; the tile ends at 1188
        _, shown, _ = self.run_tool()
        self.assertIn("R1 covers 29 positions of tile 12, fewer than the 64 needed: 1", shown)

    def test_a_pair_of_the_other_tile_of_the_group_is_assigned_to_it_and_not_called_off_tile(self):
        self.add("other", (114, "36M115S", 151), (114, "36M", 36))            # CDS 4 to 39: all of tile 1
        _, shown, _ = self.run_tool()
        self.assertIn("assigned:1: 1", shown)
        self.assertNotIn("off_tile", shown)

    def test_the_shapes_list_only_the_pairs_that_were_explained(self):
        self.add("good", (1227, "72M79S", 151), (1227, "72M", 72))
        self.add("clipped", (1204, "70M81S", 151), (1227, "72M", 72))
        _, shown, _ = self.run_tool()
        shapes = shown.split("the most common shapes")[1]
        self.assertIn("1 x off_tile: R1 1204/70/151", shapes)
        self.assertNotIn("assigned:12", shapes)

    def test_names_that_are_not_asked_for_are_ignored(self):
        self.add("asked", (1227, "72M79S", 151), (1227, "72M", 72))
        self.add("not_asked", (1204, "70M81S", 151), (1227, "72M", 72))
        _, shown, _ = self.run_tool(names=["asked"])
        self.assertIn("1 names; 1 found in both SAM files, 0 not found", shown)
        self.assertNotIn("off_tile: 1", shown)

    def test_a_name_that_is_in_only_one_file_is_counted_as_not_found(self):
        self.add("both", (1227, "72M79S", 151), (1227, "72M", 72))
        self.second.pop()
        self.second.append(sam_line("other", 1227, "72M", 72))
        _, shown, _ = self.run_tool(names=["both"])
        self.assertIn("1 names; 0 found in both SAM files, 1 not found in one of them", shown)

    def test_the_names_may_have_a_leading_at_sign(self):
        self.add("good", (1227, "72M79S", 151), (1227, "72M", 72))
        _, shown, _ = self.run_tool(names=["@good"])
        self.assertIn("assigned:12: 1", shown)

    def test_the_tile_and_its_minimum_are_stated(self):
        self.add("good", (1227, "72M79S", 151), (1227, "72M", 72))
        _, shown, _ = self.run_tool()
        self.assertIn("its tile 12 covers CDS 1117 to 1188, with a minimum of 64 positions", shown)
        self.assertIn("in the group of samples 97, 193", shown)


class MatesTogetherTests(ExplainTestCase):
    """Which mate fails, and whether the two mates together would cover the minimum (tile 12: CDS 1117-1188, minimum 64)."""

    def test_two_short_fragments_fail_in_both_mates_and_do_not_cover_the_tile_together(self):
        self.add("short", (1204, "70M81S", 151), (1204, "70M81S", 151))
        _, shown, _ = self.run_tool()
        self.assertIn("which mate fails, of the 1 pairs explained: both mates 1", shown)
        self.assertIn("together cover at least 64 positions of tile 12: 0 of 1", shown)

    def test_a_complete_r1_with_a_clipped_r2_is_a_failure_of_r2_only_that_the_pair_would_survive(self):
        self.add("clipped_r2", (1204, "120M31S", 151), (1242, "81M70S", 151))
        _, shown, _ = self.run_tool()
        self.assertIn("R2 covers 57 positions of tile 12, fewer than the 64 needed: 1", shown)
        self.assertIn("which mate fails, of the 1 pairs explained: R2 only 1", shown)
        self.assertIn("together cover at least 64 positions of tile 12: 1 of 1", shown)

    def test_a_complete_r2_with_a_clipped_r1_is_a_failure_of_r1_only(self):
        self.add("clipped_r1", (1204, "70M81S", 151), (1204, "120M31S", 151))
        _, shown, _ = self.run_tool()
        self.assertIn("which mate fails, of the 1 pairs explained: R1 only 1", shown)

    def test_two_partial_mates_that_do_not_overlap_cover_the_tile_together(self):
        self.add("halves", (1227, "34M117S", 151), (1261, "38M113S", 151))            # CDS 1117-1150 and 1151-1188
        _, shown, _ = self.run_tool()
        self.assertIn("which mate fails, of the 1 pairs explained: both mates 1", shown)
        self.assertIn("together cover at least 64 positions of tile 12: 1 of 1", shown)

    def test_a_mate_that_ends_early_in_the_tile_does_not_reach_far_enough(self):
        self.add("early", (1227, "72M79S", 151), (1177, "72M", 72))            # CDS 1067 to 1138: 22 of the tile
        _, shown, _ = self.run_tool()
        self.assertIn("R2 does not reach far enough into tile 12: 1", shown)
        self.assertIn("R2 covers 22 positions of tile 12, fewer than the 64 needed: 1", shown)

    def test_positions_beyond_the_end_of_the_tile_do_not_count_towards_the_pair(self):
        self.add("past", (1270, "100M51S", 151), (1270, "100M51S", 151))             # CDS 1160 to 1259: 29 inside the tile
        _, shown, _ = self.run_tool()
        self.assertIn("together cover at least 64 positions of tile 12: 0 of 1", shown)

    def test_two_mates_over_the_same_positions_are_not_counted_twice(self):
        self.add("same", (1227, "34M117S", 151), (1227, "34M117S", 151))              # 34 positions, not 68
        _, shown, _ = self.run_tool()
        self.assertIn("together cover at least 64 positions of tile 12: 0 of 1", shown)

    def test_exactly_the_minimum_together_is_enough(self):
        self.add("edge", (1227, "64M87S", 151), (1227, "10M141S", 151))               # R1 alone has 64; R2 fails
        _, shown, _ = self.run_tool()
        self.assertIn("which mate fails, of the 1 pairs explained: R2 only 1", shown)
        self.assertIn("together cover at least 64 positions of tile 12: 1 of 1", shown)

    def test_the_kinds_of_failure_are_counted_over_all_the_pairs_explained(self):
        self.add("a", (1204, "70M81S", 151), (1204, "70M81S", 151))
        self.add("b", (1204, "70M81S", 151), (1204, "70M81S", 151))
        self.add("c", (1204, "120M31S", 151), (1242, "81M70S", 151))
        self.add("good", (1227, "72M79S", 151), (1227, "72M", 72))
        _, shown, _ = self.run_tool()
        self.assertIn("which mate fails, of the 3 pairs explained: both mates 2, R2 only 1", shown)
        self.assertIn("together cover at least 64 positions of tile 12: 1 of 3", shown)

    def test_pairs_with_a_mate_that_did_not_align_are_not_in_these_counts(self):
        self.add("lost", (1227, "72M79S", 151), None)
        self.add("short", (1204, "70M81S", 151), (1204, "70M81S", 151))
        _, shown, _ = self.run_tool()
        self.assertIn("of the 1 pairs explained", shown)


class CoveredTogetherTests(unittest.TestCase):
    def test_separate_intervals_are_added(self):
        self.assertEqual(TOOL.covered_together([(1, 10), (21, 30)]), 20)

    def test_overlapping_intervals_are_counted_once(self):
        self.assertEqual(TOOL.covered_together([(1, 10), (6, 15)]), 15)

    def test_an_interval_inside_another_adds_nothing(self):
        self.assertEqual(TOOL.covered_together([(1, 20), (5, 10)]), 20)

    def test_the_order_of_the_intervals_does_not_matter(self):
        self.assertEqual(TOOL.covered_together([(21, 30), (1, 10), (6, 15)]), 25)

    def test_an_empty_interval_covers_nothing(self):
        self.assertEqual(TOOL.covered_together([(10, 5), (1, 3)]), 3)
        self.assertEqual(TOOL.covered_together([]), 0)


class InputTests(ExplainTestCase):
    def test_a_sample_that_is_in_no_group_is_an_error(self):
        self.add("good", (1227, "72M79S", 151), (1227, "72M", 72))
        code, _, errors = self.run_tool(sample="555")
        self.assertEqual(code, 1)
        self.assertTrue(errors)

    def test_a_file_that_cannot_be_read_is_an_error_and_not_a_traceback(self):
        self.add("good", (1227, "72M79S", 151), (1227, "72M", 72))
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            code = TOOL.main(["--sheet", self.sheet_path, "--sample", "193", "--sam1", os.path.join(self.root, "none.sam"),
                              "--sam2", os.path.join(self.root, "none.sam"), "--names", self.write("n.txt", "good\n")])
        self.assertEqual(code, 1)
        self.assertIn("none.sam", errors.getvalue())

    def test_a_line_that_is_not_sam_is_an_error(self):
        self.add("good", (1227, "72M79S", 151), (1227, "72M", 72))
        self.first[0] = b"good\t0\tAAT\tnot_a_number\t42\t72M\t*\t0\t0\tAAAA\tIIII\n"
        code, _, errors = self.run_tool()
        self.assertEqual(code, 1)
        self.assertIn("cannot read the alignments", errors)

    def test_nothing_is_written_to_the_folder_beyond_the_inputs(self):
        self.add("good", (1227, "72M79S", 151), (1227, "72M", 72))
        self.run_tool()
        before = sorted(os.listdir(self.root))
        self.run_tool()
        self.assertEqual(sorted(os.listdir(self.root)), before)


if __name__ == "__main__":
    unittest.main()