# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for whatif_routing.py (ticket 1.8), the tool in prototypes/demux/ that shows where a rule that only routes read
pairs would send given pairs, next to what tileseq_mut's own test would count. The fixture sheet has the plate's geometry:
the CDS starts at 111; the group of samples 97 and 193 has tile 1 (CDS 4 to 39, minimum 32) and tile 12 (CDS 1117 to 1188,
minimum 64). A mate is (position in the reference, CIGAR, read length); the reference position of a CDS position is that
position plus 110.

Run with:  python -m pytest tests/test_demux_whatif_routing.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import io
import os
import re
import shutil
import tempfile
import unittest
from types import SimpleNamespace

from TileSeqDemux.align import Alignment
from prototype_tools import load_tool
from test_demux_explain_pairs import sam_line, unaligned
from test_demux_sheet import make_sheet

TOOL = load_tool("whatif_routing")
FLOORS = ["0", "10", "25", "50", "75", "100"]
SHORT = (1204, "70M81S", 151)          # CDS 1094 to 1163: 47 positions of tile 12
FULL = (1227, "72M79S", 151)           # all of tile 12
LONG = (1204, "120M31S", 151)          # CDS 1094 to 1213: all of tile 12
CLIPPED = (1242, "81M70S", 151)        # CDS 1132 to 1212: 57 positions of tile 12
NEIGHBOUR = (1200, "41M110S", 151)     # CDS 1090 to 1130: 14 positions of tile 12, 27 of tile 11
FAR = (1360, "72M", 72)                # CDS 1250 to 1321: past the tile
EARLY = (111, "20M", 20)               # CDS 1 to 20: too short to reach tile 1 or tile 12


class WhatIfTestCase(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="whatif_")
        self.addCleanup(shutil.rmtree, self.root, True)
        self.sheet_path = os.path.join(self.root, "sheet.csv")
        with open(self.sheet_path, "w") as handle:
            handle.write(make_sheet())
        self.first, self.second, self.names = [], [], []

    def add(self, name, first, second):
        self.names.append(name)
        for lines, mate in ((self.first, first), (self.second, second)):
            lines.append(unaligned(name) if mate is None else sam_line(name, *mate))

    def write(self, name, content):
        path = os.path.join(self.root, name)
        with open(path, "wb" if isinstance(content, bytes) else "w") as handle:
            handle.write(content)
        return path

    def run_tool(self, floors=None, names=None, sample="193", extra=()):
        first, second = self.write("r1.sam", b"".join(self.first)), self.write("r2.sam", b"".join(self.second))
        listed = self.write("names.txt", "\n".join(self.names if names is None else names) + "\n")
        arguments = ["--sheet", self.sheet_path, "--sample", sample, "--sam1", first, "--sam2", second, "--names", listed]
        if floors:
            arguments += ["--floors"] + floors
        arguments += list(extra)
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            code = TOOL.main(arguments)
        return code, shown.getvalue(), errors.getvalue()

    @staticmethod
    def table(shown):
        """{floor: [to tile 1, to tile 12, tie, short, far, no test, elsewhere]} from the rows of the table."""
        rows = {}
        for line in shown.splitlines():
            parts = line.split()
            if len(parts) == 8 and parts[0].endswith("%") and parts[0][:-1].replace(".", "").isdigit():
                rows[parts[0][:-1]] = [int(part.replace(",", "")) for part in parts[1:]]
        return rows

    def rows_for(self, mates, floors=None, extra=()):
        self.add("p", *mates)
        code, shown, errors = self.run_tool(floors, extra=extra)
        self.assertEqual((code, errors), (0, ""), errors)
        return self.table(shown)


class OutcomeTests(WhatIfTestCase):
    def test_a_pair_that_covers_the_tile_goes_to_it_at_every_floor(self):
        rows = self.rows_for((FULL, (1227, "72M", 72)))
        for floor in FLOORS:
            self.assertEqual(rows[floor], [0, 1, 0, 0, 0, 0, 0], floor)

    def test_the_short_product_goes_to_its_tile_until_the_floor_passes_what_it_covers(self):
        rows = self.rows_for((SHORT, SHORT))                         # 47 of the 64 positions that are the minimum
        self.assertEqual({floor: row[1] for floor, row in rows.items()},
                         {"0": 1, "10": 1, "25": 1, "50": 1, "75": 0, "100": 0})
        self.assertEqual(rows["75"][3], 1)                           # then it is short: tileseq_mut would count it
        self.assertEqual(rows["100"][3], 1)

    def test_the_floor_is_a_percentage_of_the_minimum_and_a_pair_that_just_reaches_it_goes_through(self):
        rows = self.rows_for((SHORT, SHORT), floors=["73", "74"])    # 73% of 64 is 46.72, 74% is 47.36; the pair covers 47
        self.assertEqual((rows["73"][1], rows["74"][1], rows["74"][3]), (1, 0, 1))

    def test_a_complete_mate_with_a_clipped_one_goes_to_the_tile_at_every_floor(self):
        rows = self.rows_for((LONG, CLIPPED))
        for floor in FLOORS:
            self.assertEqual(rows[floor][1], 1, floor)

    def test_a_read_past_the_tile_is_far_at_every_floor(self):
        rows = self.rows_for((FAR, FAR))
        for floor in FLOORS:
            self.assertEqual(rows[floor], [0, 0, 0, 0, 1, 0, 0], floor)

    def test_a_pair_that_tileseq_mut_would_not_count_for_either_tile_is_no_test(self):
        rows = self.rows_for((EARLY, EARLY))
        for floor in FLOORS:
            self.assertEqual(rows[floor], [0, 0, 0, 0, 0, 1, 0], floor)

    def test_a_pair_where_only_one_mate_reaches_the_tile_is_not_counted_by_tileseq_mut(self):
        for mates in ((FULL, EARLY), (EARLY, FULL)):
            self.names, self.first, self.second = [], [], []
            rows = self.rows_for(mates)
            for floor in FLOORS:
                self.assertEqual(rows[floor], [0, 0, 0, 0, 0, 1, 0], (mates, floor))

    def test_the_two_mates_cover_the_tile_together_and_not_one_alone(self):
        second_half = (1260, "64M87S", 151)                  # CDS 1150 to 1213: positions 1150 to 1188 of the tile, 39
        rows = self.rows_for((SHORT, second_half))           # 47 and 39 positions that together make all 72
        self.assertEqual((rows["100"][1], rows["100"][3]), (1, 0))

    def test_a_pair_that_covers_exactly_the_floor_goes_through(self):
        half = (1267, "32M119S", 151)                        # CDS 1157 to 1188: 32 positions, which is 50% of 64
        rows = self.rows_for((half, half), floors=["50", "51"])
        self.assertEqual((rows["50"][1], rows["51"][3]), (1, 1))

    def test_the_columns_are_labelled_in_the_order_of_the_tiles_of_the_group(self):
        self.add("a", FULL, FULL)
        _, shown, _ = self.run_tool()
        self.assertTrue(re.search(r"floor\s+to tile 1\s+to tile 12\s+tie\s+short\s+far\s+no test\s+elsewhere", shown), shown)

    def test_a_pair_of_the_other_tile_of_the_group_goes_to_it(self):
        rows = self.rows_for(((114, "36M115S", 151), (114, "36M", 36)))             # CDS 4 to 39: all of tile 1
        for floor in FLOORS:
            self.assertEqual(rows[floor][0], 1, floor)

    def test_a_read_of_a_neighbour_tile_goes_to_the_tile_at_a_low_floor_and_is_flagged(self):
        rows = self.rows_for((NEIGHBOUR, NEIGHBOUR))     # 14 positions of tile 12, 27 of tile 11, which is not in the group
        self.assertEqual((rows["0"][1], rows["0"][6]), (1, 1))
        self.assertEqual((rows["10"][1], rows["10"][6]), (1, 1))       # 10% of 64 is 6.4
        self.assertEqual((rows["25"][1], rows["25"][3], rows["25"][6]), (0, 1, 0))          # 25% is 16: 14 is short

    def test_a_pair_that_goes_to_its_own_region_is_not_flagged(self):
        rows = self.rows_for((SHORT, SHORT))
        self.assertEqual(rows["0"][6], 0)

    def test_every_pair_with_both_mates_aligned_is_in_exactly_one_column_of_every_row(self):
        for number, mates in enumerate([(FULL, FULL), (SHORT, SHORT), (LONG, CLIPPED), (FAR, FAR), (EARLY, EARLY),
                                        (NEIGHBOUR, NEIGHBOUR)]):
            self.add(f"p{number}", *mates)
        _, shown, _ = self.run_tool()
        for floor, row in self.table(shown).items():
            self.assertEqual(sum(row[:6]), 6, floor)


class RegionTests(WhatIfTestCase):
    """With --region a pair that lies mostly in a tile outside the group is left out, however much of the tile it covers."""

    def test_a_read_of_a_neighbour_tile_is_left_out_at_every_floor(self):
        rows = self.rows_for((NEIGHBOUR, NEIGHBOUR), floors=["0", "10"], extra=["--region"])
        self.assertEqual(rows["0"], [0, 0, 0, 0, 0, 0, 1])
        self.assertEqual(rows["10"], [0, 0, 0, 0, 0, 0, 1])

    def test_the_short_product_that_lies_in_its_own_tile_is_still_routed(self):
        rows = self.rows_for((SHORT, SHORT), floors=["0", "50"], extra=["--region"])
        self.assertEqual(rows["0"], [0, 1, 0, 0, 0, 0, 0])
        self.assertEqual(rows["50"], [0, 1, 0, 0, 0, 0, 0])

    def test_the_floor_is_still_asked_first(self):
        rows = self.rows_for((NEIGHBOUR, NEIGHBOUR), floors=["25"], extra=["--region"])      # 14 of 64 is below 25%
        self.assertEqual((rows["25"][3], rows["25"][6]), (1, 0))

    def test_the_last_column_is_called_neighbour_and_the_other_mode_calls_it_elsewhere(self):
        self.add("a", NEIGHBOUR, NEIGHBOUR)
        header = lambda shown: next(line for line in shown.splitlines() if line.strip().startswith("floor"))
        self.assertTrue(header(self.run_tool(extra=["--region"])[1]).endswith("neighbour"))
        self.assertTrue(header(self.run_tool()[1]).endswith("elsewhere"))

    def test_every_pair_is_in_exactly_one_column_in_this_mode_too(self):
        for number, mates in enumerate([(FULL, FULL), (SHORT, SHORT), (NEIGHBOUR, NEIGHBOUR), (FAR, FAR), (EARLY, EARLY)]):
            self.add(f"p{number}", *mates)
        _, shown, _ = self.run_tool(extra=["--region"])
        for floor, row in self.table(shown).items():
            self.assertEqual(sum(row), 5, floor)

    def test_the_tiles_that_the_flagged_pairs_lie_in_are_listed_in_both_modes(self):
        self.add("a", NEIGHBOUR, NEIGHBOUR)
        self.assertIn("left out because they lie mostly in a tile outside the group: tile 11 1",
                      self.run_tool(extra=["--region"])[1])
        self.assertIn("routed although they lie mostly in a tile outside the group: tile 11 1", self.run_tool()[1])

    def test_nothing_is_listed_when_no_pair_is_flagged(self):
        self.add("a", FULL, FULL)
        self.assertNotIn("outside the group", self.run_tool()[1])


class PlacedTests(WhatIfTestCase):
    """Where the pairs that are sent to a tile lie, which says whether they are in one place or spread over two."""
    CHIMERA = ((1227, "72M79S", 151), (114, "36M", 36))      # R1 in tile 12, R2 in tile 1: they lie in different places

    def test_pairs_that_lie_in_their_tile_are_listed_by_tile(self):
        self.add("a", FULL, FULL)
        self.add("b", SHORT, SHORT)
        self.assertIn("the pairs sent to a tile lie mostly in: tile 12 2", self.run_tool()[1])

    def test_a_pair_whose_mates_lie_in_different_places_is_listed_as_mixed_and_is_still_routed(self):
        self.add("chimera", *self.CHIMERA)
        code, shown, _ = self.run_tool(floors=["0"], extra=["--region"])
        self.assertEqual(code, 0)
        self.assertIn("the pairs sent to a tile lie mostly in: mixed 1", shown)
        self.assertEqual(sum(self.table(shown)["0"][:2]), 1)

    def test_the_line_is_for_the_first_floor_given(self):
        self.add("a", SHORT, SHORT)                                       # 47 of 64: routed at 0% and not at 75%
        self.assertNotIn("sent to a tile lie mostly in", self.run_tool(floors=["75", "0"])[1])
        self.assertIn("at floor 0%, the pairs sent to a tile lie mostly in: tile 12 1", self.run_tool(floors=["0", "75"])[1])

    def test_nothing_is_listed_when_no_pair_is_sent_to_a_tile(self):
        self.add("a", FAR, FAR)
        self.assertNotIn("sent to a tile", self.run_tool()[1])

    def test_neighbour_pairs_are_not_listed_among_the_pairs_sent_to_a_tile_with_the_region_test(self):
        self.add("a", NEIGHBOUR, NEIGHBOUR)
        self.assertNotIn("sent to a tile", self.run_tool(extra=["--region"])[1])


class DecidedRuleTests(WhatIfTestCase):
    """The rule decided for tileseq_demux 2.0: where the pair lies, the same place for both mates, tileseq_mut's own test."""
    LATE_START = (1227, "20M", 20)          # lies in tile 12, but its read ends at CDS 1136; the test needs 1181
    CHIMERA = ((1227, "72M79S", 151), (114, "36M", 36))

    def decided(self, mates):
        self.add("p", *mates)
        code, shown, errors = self.run_tool()
        self.assertEqual((code, errors), (0, ""), errors)
        header = next(i for i, line in enumerate(shown.splitlines()) if "other tile" in line and "mixed" in line)
        values = [int(part.replace(",", "")) for part in shown.splitlines()[header + 1].split()]
        return dict(zip(["to tile 1", "to tile 12", "other tile", "mixed", "unplaced", "no reach"], values)), shown

    def test_a_pair_that_lies_in_the_tile_goes_to_it(self):
        self.assertEqual(self.decided((FULL, FULL))[0]["to tile 12"], 1)

    def test_the_short_product_goes_to_its_tile_whatever_it_covers(self):
        counts, _ = self.decided((SHORT, SHORT))
        self.assertEqual((counts["to tile 12"], counts["no reach"]), (1, 0))

    def test_a_pair_with_one_clipped_mate_goes_to_its_tile(self):
        self.assertEqual(self.decided((LONG, CLIPPED))[0]["to tile 12"], 1)

    def test_a_pair_of_the_other_tile_of_the_group_goes_to_it(self):
        self.assertEqual(self.decided(((114, "36M115S", 151), (114, "36M", 36)))[0]["to tile 1"], 1)

    def test_a_pair_that_lies_in_a_tile_outside_the_group_goes_to_none_and_the_tile_is_named(self):
        counts, shown = self.decided((NEIGHBOUR, NEIGHBOUR))
        self.assertEqual((counts["other tile"], counts["to tile 12"]), (1, 0))
        self.assertIn("lying in a tile outside the group: tile 11 1", shown)

    def test_a_pair_whose_mates_lie_in_two_places_goes_to_none(self):
        counts, _ = self.decided(self.CHIMERA)
        self.assertEqual((counts["mixed"], counts["to tile 1"], counts["to tile 12"]), (1, 0, 0))

    def test_a_pair_that_lies_in_no_tile_is_unplaced(self):
        self.assertEqual(self.decided((FAR, FAR))[0]["unplaced"], 1)

    def test_a_pair_in_its_tile_that_fails_tileseq_muts_own_test_is_no_reach(self):
        counts, _ = self.decided((self.LATE_START, self.LATE_START))
        self.assertEqual((counts["no reach"], counts["to tile 12"]), (1, 0))

    def test_a_pair_where_only_one_mate_reaches_is_no_reach(self):
        counts, _ = self.decided((FULL, self.LATE_START))
        self.assertEqual((counts["no reach"], counts["to tile 12"]), (1, 0))

    def test_the_extra_pairs_are_those_that_the_current_rule_does_not_assign(self):
        self.add("a", SHORT, SHORT)                       # off-tile today
        self.add("b", FULL, (1227, "72M", 72))            # assigned today
        _, shown, _ = self.run_tool()
        self.assertIn("routed by this rule: 2; the current rule of tileseq_demux does not assign 1 of them", shown)
        self.assertIn("and assigns 0 to another tile (expected 0)", shown)

    def test_the_routed_total_counts_only_the_pairs_that_go_to_a_tile(self):
        self.add("a", SHORT, SHORT)                       # routed
        self.add("b", NEIGHBOUR, NEIGHBOUR)               # lies in tile 11
        self.add("c", FAR, FAR)                           # unplaced
        _, shown, _ = self.run_tool()
        self.assertIn("routed by this rule: 1; the current rule of tileseq_demux does not assign 1 of them", shown)

    def test_every_pair_with_both_mates_aligned_is_in_exactly_one_column(self):
        for number, mates in enumerate([(FULL, FULL), (SHORT, SHORT), (NEIGHBOUR, NEIGHBOUR), self.CHIMERA, (FAR, FAR),
                                        (self.LATE_START, self.LATE_START)]):
            self.add(f"p{number}", *mates)
        _, shown, _ = self.run_tool()
        lines = shown.splitlines()
        header = next(i for i, line in enumerate(lines) if "other tile" in line and "mixed" in line)
        self.assertEqual(sum(int(part.replace(",", "")) for part in lines[header + 1].split()), 6)


class RegionUnitTests(unittest.TestCase):
    class Regions:
        def __init__(self, label):
            self.label = label

        def of_pair(self, first, second):
            return self.label

    def test_a_pair_that_lies_outside_the_group_names_its_tile(self):
        self.assertEqual(TOOL.lies_elsewhere(self.Regions("11"), None, None, {"1", "12"}), "11")

    def test_a_pair_in_a_tile_of_the_group_a_mixed_pair_and_an_unplaced_pair_are_not_flagged(self):
        for label in ("1", "12", "mixed", "outside_tiles"):
            self.assertIsNone(TOOL.lies_elsewhere(self.Regions(label), None, None, {"1", "12"}), label)


class ReadingTests(WhatIfTestCase):
    def test_what_tileseq_muts_own_test_says_is_listed(self):
        self.add("a", SHORT, SHORT)
        self.add("b", EARLY, EARLY)
        _, shown, _ = self.run_tool()
        self.assertIn("counted for tile 1 and tile 12: 1", shown)
        self.assertIn("counted for neither tile: 1", shown)

    def test_how_the_classifier_sorts_them_now_is_listed(self):
        self.add("a", SHORT, SHORT)
        self.add("b", FULL, (1227, "72M", 72))
        _, shown, _ = self.run_tool()
        self.assertIn("how the classifier of tileseq_demux sorts them now: off_tile 1, assigned:12 1", shown)

    def test_the_tiles_of_the_group_and_their_minimums_are_stated(self):
        self.add("a", FULL, FULL)
        _, shown, _ = self.run_tool()
        self.assertIn("tile 1 (CDS 4 to 39, minimum 32) and tile 12 (CDS 1117 to 1188, minimum 64)", shown)

    def test_a_pair_with_a_mate_that_did_not_align_is_counted_apart_and_not_in_the_table(self):
        self.add("lost", FULL, None)
        self.add("kept", FULL, FULL)
        _, shown, _ = self.run_tool()
        self.assertIn("1 have a mate that did not align", shown)
        self.assertEqual(sum(self.table(shown)["0"][:6]), 1)

    def test_a_name_that_is_in_only_one_file_is_counted_as_not_found(self):
        self.add("both", FULL, FULL)
        self.second.pop()
        self.second.append(sam_line("other", *FULL))
        _, shown, _ = self.run_tool(names=["both"])
        self.assertIn("1 names; 0 found in both SAM files, 1 not found in one of them", shown)

    def test_the_floors_asked_for_are_the_rows_and_come_in_the_order_given(self):
        self.add("a", FULL, FULL)
        _, shown, _ = self.run_tool(floors=["90", "5"])
        self.assertEqual(list(self.table(shown)), ["90", "5"])

    def test_the_default_floors_are_those_of_the_documentation(self):
        self.add("a", FULL, FULL)
        _, shown, _ = self.run_tool()
        self.assertEqual(list(self.table(shown)), FLOORS)


class RouteTests(unittest.TestCase):
    """The decision on its own, with two tiles that overlap, which the plate's sheet does not have."""
    TILES = [SimpleNamespace(number="A", begins=100, ends=200, min_map=lambda cover: 90),
             SimpleNamespace(number="B", begins=150, ends=250, min_map=lambda cover: 90)]

    def route(self, first, second, floor=0):
        return TOOL.route(first, second, self.TILES, 1, 0.9, floor)

    def test_a_pair_that_covers_two_tiles_equally_is_a_tie(self):
        mate = Alignment(position=150, length=151, span=51)                    # CDS 150 to 200: 51 positions of each tile
        self.assertEqual(self.route(mate, mate), (TOOL.TIE, None))

    def test_a_tie_that_is_also_below_the_floor_is_short(self):
        mate = Alignment(position=150, length=151, span=51)
        self.assertEqual(self.route(mate, mate, floor=100), (TOOL.SHORT, None))

    def test_the_tile_that_is_covered_more_wins(self):
        mate = Alignment(position=150, length=151, span=80)                    # CDS 150 to 229: 51 of A, 80 of B
        self.assertEqual(self.route(mate, mate), (TOOL.ROUTED, "B"))

    def test_two_mates_that_cover_different_parts_are_added_up(self):
        first, second = Alignment(100, 151, 30), Alignment(131, 151, 20)        # CDS 100-129 and 131-150: 50 of A, 1 of B
        self.assertEqual(self.route(first, second), (TOOL.ROUTED, "A"))


class InputTests(WhatIfTestCase):
    def test_a_negative_floor_is_refused(self):
        self.add("a", FULL, FULL)
        code, _, errors = self.run_tool(floors=["-5"])
        self.assertEqual(code, 1)
        self.assertIn("cannot be negative", errors)

    def test_a_sample_that_is_in_no_group_is_an_error(self):
        self.add("a", FULL, FULL)
        code, _, errors = self.run_tool(sample="555")
        self.assertEqual(code, 1)
        self.assertTrue(errors)

    def test_a_file_that_cannot_be_read_is_an_error_and_not_a_traceback(self):
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            code = TOOL.main(["--sheet", self.sheet_path, "--sample", "193", "--sam1", os.path.join(self.root, "none.sam"),
                              "--sam2", os.path.join(self.root, "none.sam"), "--names", self.write("n.txt", "a\n")])
        self.assertEqual(code, 1)
        self.assertIn("none.sam", errors.getvalue())

    def test_nothing_is_written_beyond_the_inputs(self):
        self.add("a", FULL, FULL)
        self.run_tool()
        before = sorted(os.listdir(self.root))
        self.run_tool()
        self.assertEqual(sorted(os.listdir(self.root)), before)


if __name__ == "__main__":
    unittest.main()