# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for the tile rules of tileseq_demux 2.0 (ticket 2.2): the `strict` rule of 1.x and the `lies-in` rule, which sends a
pair to the tile it lies in if that is a tile of the job and tileseq_mut's own test passes for it. The pairs are the ones of
the what-if tests of ticket 2.1 (a short product, a pair with one clipped mate, a read of a neighbouring tile, a pair whose
mates lie in two places, a read past every tile, and a read that is too short to reach). The sheet has the plate's
geometry: the CDS starts at 111, the job has tile 1 (CDS 4 to 39, minimum 32) and tile 12 (CDS 1117 to 1188, minimum 64),
and a reference position is a CDS position plus 110.

Run with:  python -m pytest tests/test_demux_tile_rule.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import gzip
import os
import random
import unittest
from dataclasses import replace
from unittest import mock

from TileSeqDemux import classify as C
from TileSeqDemux.align import Alignment
from TileSeqDemux.sheet import SheetReader
from test_demux_jobs import RunTestCase
from test_demux_sheet import make_sheet

SHEET = SheetReader().parse(make_sheet(), "sheet.csv")
CDS_START = SHEET.cds_start                                  # 111
JOB_TILES = [SHEET.tile_of("97"), SHEET.tile_of("193")]      # tiles 1 and 12
ALL_TILES = list(SHEET.tiles.values())

FULL = Alignment(1227, 151, 72)              # all of tile 12
SHORT = Alignment(1204, 151, 70)             # CDS 1094 to 1163: 47 positions of tile 12, 70M81S
LONG = Alignment(1204, 151, 120)             # 120M31S: all of tile 12
CLIPPED = Alignment(1242, 151, 81)           # CDS 1132 to 1212: 57 positions of tile 12
NEIGHBOUR = Alignment(1200, 151, 41)         # CDS 1090 to 1130: 14 positions of tile 12, 27 of tile 11
FAR = Alignment(1360, 72, 72)                # CDS 1250 to 1321, past every tile
TOO_SHORT = Alignment(1227, 20, 20)          # lies in tile 12, but its read ends at CDS 1136; the test needs 1181
TILE_1_PAIR = Alignment(114, 151, 36)        # CDS 4 to 39: all of tile 1


def classifier(tile_rule, ambiguous="drop", regions=True):
    return C.PairClassifier(JOB_TILES, CDS_START, 0.9, ambiguous, regions=ALL_TILES if regions else None,
                            tile_rule=tile_rule)


class SettingTests(unittest.TestCase):
    def test_the_rules_are_strict_lies_in_and_overlap(self):
        self.assertEqual(C.RULES, ("strict", "lies-in", "overlap"))

    def test_the_strict_rule_is_the_default_and_needs_no_regions(self):
        pair = C.PairClassifier(JOB_TILES, CDS_START, 0.9).classify(FULL, FULL)
        self.assertEqual(pair.category, "assigned:12")

    def test_an_unknown_rule_is_refused_and_the_choices_are_named(self):
        with self.assertRaisesRegex(ValueError, r"tile_rule must be one of \['strict', 'lies-in', 'overlap'\], not 'loose'"):
            C.PairClassifier(JOB_TILES, CDS_START, 0.9, tile_rule="loose")

    def test_the_lies_in_rule_needs_the_regions(self):
        with self.assertRaisesRegex(ValueError, "needs the regions"):
            C.PairClassifier(JOB_TILES, CDS_START, 0.9, tile_rule="lies-in")


class ReachTests(unittest.TestCase):
    def rule(self, tile):
        return C.TileRule(tile, CDS_START, 0.9)

    def test_the_short_product_reaches_the_tile_but_does_not_overlap_it_enough(self):
        rule = self.rule(SHEET.tile_of("193"))
        self.assertTrue(rule.reaches(SHORT))
        self.assertFalse(rule.accepts(SHORT))

    def test_a_read_that_ends_before_the_tile_is_far_enough_in_does_not_reach(self):
        self.assertFalse(self.rule(SHEET.tile_of("193")).reaches(TOO_SHORT))

    def test_the_whole_read_counts_and_not_only_the_aligned_part(self):
        rule = self.rule(SHEET.tile_of("193"))
        self.assertTrue(rule.reaches(Alignment(1204, 151, 20)))            # 20 aligned bases, but the read is 151 long
        self.assertFalse(rule.reaches(Alignment(1204, 20, 20)))

    def test_the_end_of_the_read_must_reach_the_minimum_exactly(self):
        rule = self.rule(SHEET.tile_of("193"))                              # begins 1117 + minimum 64 = 1181
        self.assertTrue(rule.reaches(Alignment(1181 + CDS_START - 1 - 71, 72, 72)))     # ends exactly at 1181
        self.assertFalse(rule.reaches(Alignment(1181 + CDS_START - 1 - 72, 72, 72)))    # one base short

    def test_a_mate_the_strict_rule_accepts_always_reaches(self):
        rng = random.Random(7)
        for tile in JOB_TILES:
            rule = self.rule(tile)
            for _ in range(2000):
                mate = Alignment(rng.randint(1, 1500), rng.randint(20, 200), rng.randint(20, 200))
                if rule.accepts(mate):
                    self.assertTrue(rule.reaches(mate), mate)


class RegionCacheTests(unittest.TestCase):
    def test_a_region_is_the_same_whether_it_is_remembered_or_worked_out(self):
        regions = C.RegionMap(ALL_TILES, CDS_START)
        rng = random.Random(11)
        for _ in range(3000):
            mate = Alignment(rng.randint(1, 1500), rng.randint(20, 200), rng.randint(1, 200))
            self.assertEqual(regions.of_mate(mate), regions._place(mate))
            self.assertEqual(regions.of_mate(mate), regions._place(mate))          # the second time, from memory

    def test_the_length_of_the_read_does_not_change_the_region(self):
        regions = C.RegionMap(ALL_TILES, CDS_START)
        self.assertEqual(regions.of_mate(Alignment(1204, 70, 70)), regions.of_mate(Alignment(1204, 151, 70)))

    def test_what_is_remembered_is_limited_and_the_answers_stay_right(self):
        regions = C.RegionMap(ALL_TILES, CDS_START)
        with mock.patch.object(C, "CACHE_LIMIT", 3):
            for position in range(1000, 1030):
                mate = Alignment(position, 151, 70)
                self.assertEqual(regions.of_mate(mate), regions._place(mate))
                self.assertLessEqual(len(regions._seen), 3)

    def test_the_regions_of_the_pairs_of_the_plate(self):
        regions = C.RegionMap(ALL_TILES, CDS_START)
        self.assertEqual([regions.of_mate(each) for each in (FULL, SHORT, NEIGHBOUR, FAR, TILE_1_PAIR)],
                         ["12", "12", "11", C.OUTSIDE_TILES, "1"])


class LiesInTests(unittest.TestCase):
    def setUp(self):
        self.rule = classifier("lies-in")

    def test_a_pair_that_fills_its_tile_goes_to_it(self):
        self.assertEqual(self.rule.classify(FULL, FULL), C.Assignment("assigned:12", ("12",)))

    def test_the_other_tile_of_the_job_takes_its_pair(self):
        self.assertEqual(self.rule.classify(TILE_1_PAIR, TILE_1_PAIR).category, "assigned:1")

    def test_the_short_product_goes_to_its_tile_which_the_strict_rule_does_not_do(self):
        self.assertEqual(self.rule.classify(SHORT, SHORT).category, "assigned:12")
        self.assertEqual(classifier("strict").classify(SHORT, SHORT), C.Assignment(C.OFF_TILE, (), "12"))

    def test_a_pair_with_one_clipped_mate_goes_to_its_tile_which_the_strict_rule_does_not_do(self):
        self.assertEqual(self.rule.classify(LONG, CLIPPED).category, "assigned:12")
        self.assertEqual(classifier("strict").classify(LONG, CLIPPED).category, C.OFF_TILE)

    def test_a_pair_that_lies_in_a_tile_outside_the_job_is_set_aside_and_the_tile_is_the_region(self):
        self.assertEqual(self.rule.classify(NEIGHBOUR, NEIGHBOUR), C.Assignment(C.OFF_TILE, (), "11"))

    def test_a_pair_whose_mates_lie_in_two_places_is_set_aside_as_mixed(self):
        self.assertEqual(self.rule.classify(FULL, TILE_1_PAIR), C.Assignment(C.OFF_TILE, (), C.MIXED))

    def test_a_pair_that_lies_in_no_tile_is_set_aside_as_outside_the_tiles(self):
        self.assertEqual(self.rule.classify(FAR, FAR), C.Assignment(C.OFF_TILE, (), C.OUTSIDE_TILES))

    def test_a_pair_in_its_tile_that_fails_tileseq_muts_test_is_set_aside_with_the_tile_as_its_region(self):
        self.assertEqual(self.rule.classify(TOO_SHORT, TOO_SHORT), C.Assignment(C.OFF_TILE, (), "12"))

    def test_both_mates_must_reach(self):
        for mates in ((FULL, TOO_SHORT), (TOO_SHORT, FULL)):
            self.assertEqual(self.rule.classify(*mates), C.Assignment(C.OFF_TILE, (), "12"), mates)

    def test_a_pair_with_a_mate_that_did_not_align_has_the_same_category_as_under_the_strict_rule(self):
        unmapped = (((None, FULL), C.R1_UNMAPPED), ((FULL, None), C.R2_UNMAPPED), ((None, None), C.BOTH_UNMAPPED))
        for mates, category in unmapped:
            self.assertEqual(self.rule.classify(*mates).category, category)
            self.assertEqual(classifier("strict").classify(*mates).category, category)

    def test_an_assigned_pair_is_written_to_one_tile_and_has_no_region(self):
        assignment = self.rule.classify(FULL, FULL)
        self.assertEqual((assignment.tiles, assignment.region, assignment.is_assigned), (("12",), "", True))

    def test_the_answer_for_a_region_is_made_once_and_shared(self):
        other = Alignment(1195, 151, 41)                                    # CDS 1085 to 1125: mostly in tile 11, as well
        self.assertEqual(self.rule.classify(other, other).region, "11")
        self.assertIs(self.rule.classify(NEIGHBOUR, NEIGHBOUR), self.rule.classify(other, other))

    def test_no_pair_is_ever_ambiguous_and_the_policy_makes_no_difference(self):
        rng = random.Random(3)
        drop, both = classifier("lies-in", "drop"), classifier("lies-in", "both")
        for _ in range(4000):
            mates = [Alignment(rng.randint(1, 1500), rng.randint(20, 200), rng.randint(1, 200)) for _ in range(2)]
            answer = drop.classify(*mates)
            self.assertNotEqual(answer.category, C.AMBIGUOUS)
            self.assertEqual(answer, both.classify(*mates))

    def test_the_regions_count_the_reasons_for_a_job(self):
        tally = C.Tally(["1", "12"])
        for mates in ((FULL, FULL), (SHORT, SHORT), (NEIGHBOUR, NEIGHBOUR), (NEIGHBOUR, NEIGHBOUR), (FULL, TILE_1_PAIR),
                      (FAR, FAR), (TOO_SHORT, TOO_SHORT)):
            tally.add(self.rule.classify(*mates))
        self.assertEqual(tally.categories, {"assigned:12": 2, C.OFF_TILE: 5})
        self.assertEqual(tally.off_tile_regions, {"11": 2, C.MIXED: 1, C.OUTSIDE_TILES: 1, "12": 1})
        self.assertEqual((tally.assigned, tally.unassigned, tally.written), (2, 5, {"1": 0, "12": 2}))


class RelationTests(unittest.TestCase):
    def test_pairs_that_fill_their_tile_go_to_it_under_both_rules(self):
        """The usual pair: both mates start near the tile and cover all of it, so the strict rule takes it and it lies in
        the tile. This is the assumption behind the claim that the new rule adds pairs and does not move any."""
        rng = random.Random(5)
        strict, lies_in = classifier("strict"), classifier("lies-in")
        for tile in JOB_TILES:
            for _ in range(2000):
                start = tile.begins + rng.randint(-20, 4)
                end = tile.ends + rng.randint(-4, 20)
                mates = [Alignment(start + CDS_START - 1 + rng.randint(0, 3), 151, end - start + 1) for _ in range(2)]
                if strict.classify(*mates).is_assigned:
                    self.assertEqual(lies_in.classify(*mates), strict.classify(*mates), mates)

    def test_the_strict_rule_is_what_it_was_in_1_x(self):
        strict = classifier("strict")
        self.assertEqual(strict.classify(FULL, FULL), C.Assignment("assigned:12", ("12",)))
        self.assertEqual(strict.classify(NEIGHBOUR, NEIGHBOUR), C.Assignment(C.OFF_TILE, (), "11"))
        self.assertEqual(strict.classify(FULL, TILE_1_PAIR), C.Assignment(C.OFF_TILE, (), C.MIXED))
        self.assertEqual(strict.classify(FAR, FAR), C.Assignment(C.OFF_TILE, (), C.OUTSIDE_TILES))

    def test_the_strict_rule_does_not_need_the_regions_and_then_has_none(self):
        self.assertEqual(classifier("strict", regions=False).classify(SHORT, SHORT), C.Assignment(C.OFF_TILE))


class JobTests(RunTestCase):
    """The rule reaches the classifier of a job: the same raw reads, run with the two rules, go to different files. The
    stand-in aligner takes where each mate aligned from the read's name, <label>__m1-<position>-<CIGAR>__m2-<position>-<CIGAR>."""
    CASES = [("full", (1227, "72M", 72), (1227, "72M", 72)),
             ("short", (1204, "70M81S", 151), (1204, "70M81S", 151)),            # a short product, 47 positions of tile 12
             ("neighbour", (1200, "41M110S", 151), (1200, "41M110S", 151)),      # lies mostly in tile 11
             ("mixed", (1227, "72M", 72), (114, "36M", 36))]                     # R1 in tile 12, R2 in tile 1

    def run_with(self, tile_rule):
        for mate in (1, 2):
            with gzip.open(os.path.join(self.raw, f"97_S97_R{mate}_001.fastq.gz"), "wt") as handle:
                for label, first, second in self.CASES:
                    position, cigar, length = (first, second)[mate - 1]
                    name = f"{label}__m1-{first[0]}-{first[1]}__m2-{second[0]}-{second[1]}"
                    handle.write(f"@{name} {mate}:N:0:AAAA\n{('ACGT' * 100)[:length]}\n+\n{'I' * length}\n")
        _, result = self.run_new(settings=replace(self.settings, tile_rule=tile_rule))
        return result.results[0].tally

    def test_the_strict_rule_sets_the_short_product_aside(self):
        tally = self.run_with("strict")
        self.assertEqual(tally["categories"], {"assigned:12": 1, "off_tile": 3})
        self.assertEqual(tally["off_tile_regions"], {"11": 1, "12": 1, "mixed": 1})
        self.assertEqual(self.read_names(self.path("193_S193_R1_001.fastq.gz")), ["full"])

    def test_the_lies_in_rule_gives_the_short_product_to_its_tile(self):
        tally = self.run_with("lies-in")
        self.assertEqual(tally["categories"], {"assigned:12": 2, "off_tile": 2})
        self.assertEqual(tally["off_tile_regions"], {"11": 1, "mixed": 1})
        self.assertEqual(self.read_names(self.path("193_S193_R1_001.fastq.gz")), ["full", "short"])
        self.assertEqual(self.read_names(self.path("193_S193_R2_001.fastq.gz")), ["full", "short"])


if __name__ == "__main__":
    unittest.main()