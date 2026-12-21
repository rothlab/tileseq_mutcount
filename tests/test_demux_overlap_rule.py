# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for the `overlap` tile rule of tileseq_demux 3.0 (ticket 3.1): a tile takes a pair if at least one mate overlaps it
by at least one aligned base, and nothing else is asked (no reach test, no region logic, no minimum coverage).

The pairs are the seven of the ticket, drawn on the geometry of the AAT sheet: the CDS starts at 130, the job has tile 3
(CDS 214 to 327, minimum 102) and tile 9 (CDS 859 to 969), and tiles 2 (106 to 213), 4 (328 to 435) and 6 (547 to 651) are
neighbours that are not in the job. The reads are 151 bases, and a position below is a CDS position, as in the ticket.

Run with:  python -m pytest tests/test_demux_overlap_rule.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import gzip
import os
import random
import unittest
from dataclasses import replace

from TileSeqDemux import classify as C
from TileSeqDemux import cli as CLI
from TileSeqDemux import jobs as J
from TileSeqDemux import report as R
from TileSeqDemux.align import Alignment
from TileSeqDemux.sheet import Tile
from test_demux_cli import CliTestCase
from test_demux_jobs import RunTestCase

CDS_START = 130
TILE_2 = Tile("2", 36, 71)        # CDS 106 to 213
TILE_3 = Tile("3", 72, 109)       # CDS 214 to 327, minimum mapped length 102 at coverage 0.9
TILE_4 = Tile("4", 110, 145)      # CDS 328 to 435
TILE_6 = Tile("6", 183, 217)      # CDS 547 to 651
TILE_9 = Tile("9", 287, 323)      # CDS 859 to 969
JOB = [TILE_3, TILE_9]
ALL_TILES = [TILE_2, TILE_3, TILE_4, TILE_6, TILE_9]


def mate(first_cds, span=151, length=151):
    """A mate whose first aligned base is at the CDS position `first_cds`."""
    return Alignment(first_cds + CDS_START - 1, length, span)


def classifier(tile_rule, ambiguous="both", regions=True, min_cover=0.9, tiles=None):
    return C.PairClassifier(tiles or JOB, CDS_START, min_cover, ambiguous, regions=ALL_TILES if regions else None,
                            tile_rule=tile_rule)


# The seven pairs of the ticket: (name, R1, R2, tiles under strict, under lies-in, under overlap)
PAIRS = [
    ("1 inside tile A", mate(194), mate(197), ("3",), ("3",), ("3",)),
    ("2 R1 in A, R2 beyond", mate(194), mate(400), (), (), ("3",)),
    ("3 a pair of the next tile, overlapping A's end", mate(308), mate(311), (), (), ("3",)),
    ("4 a pair of tile B, in A's raw file", mate(839), mate(842), ("9",), ("9",), ("9",)),
    ("5 a pair in tile 6", mate(527), mate(530), (), (), ()),
    ("6 a long fragment, R1 over A and R2 over B", mate(194), mate(840), (), (), ("3", "9")),
    ("7 upstream of A, R2 overlapping A by 6 bases", mate(60), mate(69), (), (), ("3",)),
]


def category_of(tiles):
    return {0: C.OFF_TILE, 1: C.ASSIGNED + (tiles[0] if tiles else ""), 2: C.AMBIGUOUS}[len(tiles)]


class SettingTests(unittest.TestCase):
    def test_the_rules_are_strict_lies_in_and_overlap(self):
        self.assertEqual(C.RULES, ("strict", "lies-in", "overlap"))
        self.assertEqual(C.OVERLAP, "overlap")

    def test_an_unknown_rule_names_the_three_choices(self):
        with self.assertRaisesRegex(ValueError, r"must be one of \['strict', 'lies-in', 'overlap'\], not 'loose'"):
            C.PairClassifier(JOB, CDS_START, 0.9, tile_rule="loose")

    def test_the_overlap_rule_needs_no_regions(self):
        self.assertEqual(classifier("overlap", regions=False).classify(mate(194), mate(197)).tiles, ("3",))

    def test_the_run_settings_accept_the_rule(self):
        J.check_settings(J.RunSettings(tile_rule="overlap"))

    def test_the_default_rule_is_still_lies_in(self):
        self.assertEqual(J.RunSettings().tile_rule, "lies-in")
        parser = CLI.DemuxLauncher().build_parser()
        self.assertEqual(parser.parse_args(["-p", "a", "-f", "b", "-o", "c"]).tile_rule, "lies-in")

    def test_the_command_line_takes_the_rule_and_the_help_describes_it(self):
        parser = CLI.DemuxLauncher().build_parser()
        argv = ["-p", "a", "-f", "b", "-o", "c", "--tile-rule", "overlap"]
        self.assertEqual(parser.parse_args(argv).tile_rule, "overlap")
        help_text = " ".join(parser.format_help().split())
        self.assertIn("overlap (the pair goes to every tile of its index group that at least one mate overlaps", help_text)
        self.assertIn("only the strict and overlap tile rules have such pairs", help_text)

    def test_the_report_has_a_sentence_for_every_rule(self):
        for rule in C.RULES:
            with self.subTest(rule):
                self.assertIn(rule, R.TILE_RULE_TEXT)
        self.assertTrue(R.TILE_RULE_TEXT[C.OVERLAP].startswith("overlap:"))


class OverlapsTests(unittest.TestCase):
    """TileRule.overlaps: at least one aligned base of the mate lies in the tile (CDS 214 to 327)."""

    def rule(self, cds_start=CDS_START, min_cover=0.9):
        return C.TileRule(TILE_3, cds_start, min_cover)

    def test_the_last_base_of_the_tile_overlaps_and_the_next_one_does_not(self):
        self.assertTrue(self.rule().overlaps(mate(327, span=1)))
        self.assertFalse(self.rule().overlaps(mate(328, span=1)))

    def test_the_first_base_of_the_tile_overlaps_and_the_one_before_it_does_not(self):
        self.assertTrue(self.rule().overlaps(mate(200, span=15)))        # CDS 200 to 214: one base in
        self.assertFalse(self.rule().overlaps(mate(200, span=14)))       # CDS 200 to 213: none
        self.assertTrue(self.rule().overlaps(mate(214, span=1)))
        self.assertFalse(self.rule().overlaps(mate(213, span=1)))

    def test_a_mate_over_the_whole_tile_and_a_mate_inside_it_overlap(self):
        self.assertTrue(self.rule().overlaps(mate(100, span=400)))
        self.assertTrue(self.rule().overlaps(mate(250, span=10)))

    def test_the_span_decides_and_not_the_length_of_the_read(self):
        """A read of 151 bases that starts at 204 would run into the tile, but only 10 of its bases are aligned."""
        self.assertFalse(self.rule().overlaps(mate(204, span=10, length=151)))
        self.assertTrue(self.rule().overlaps(mate(204, span=11, length=151)))

    def test_a_mate_with_no_aligned_base_overlaps_nothing(self):
        self.assertFalse(self.rule().overlaps(mate(250, span=0)))

    def test_the_minimum_coverage_makes_no_difference(self):
        mates = [mate(first, span) for first in range(150, 400, 7) for span in (1, 20, 90, 151)]
        expected = [self.rule(min_cover=0.9).overlaps(item) for item in mates]
        self.assertTrue(any(expected) and not all(expected))
        for cover in (0.1, 0.5, 1.0):
            with self.subTest(cover=cover):
                self.assertEqual([self.rule(min_cover=cover).overlaps(item) for item in mates], expected)

    def test_positions_are_relative_to_where_the_cds_starts(self):
        for cds_start in (1, 130, 500):
            with self.subTest(cds_start=cds_start):
                shifted = Alignment(327 + cds_start - 1, 151, 1)
                self.assertTrue(self.rule(cds_start=cds_start).overlaps(shifted))
                self.assertFalse(self.rule(cds_start=cds_start).overlaps(Alignment(328 + cds_start - 1, 151, 1)))

    def test_it_agrees_with_the_bases_of_the_tile_on_random_mates(self):
        rng = random.Random(11)
        tile_bases = set(range(TILE_3.begins, TILE_3.ends + 1))
        for _ in range(3000):
            first, span = rng.randint(1, 700), rng.choice([0, 1, 2, 10, 60, 151, 300])
            expected = bool(set(range(first, first + span)) & tile_bases)
            self.assertEqual(self.rule().overlaps(mate(first, span=span)), expected, (first, span))


class SevenPairsTests(unittest.TestCase):
    """The table of the ticket, for the three rules, with `--ambiguous both`."""

    def test_every_pair_goes_where_the_table_says_under_every_rule(self):
        for rule, column in ((C.STRICT, 3), (C.LIES_IN, 4), (C.OVERLAP, 5)):
            for pair in PAIRS:
                name, first, second, expected = pair[0], pair[1], pair[2], pair[column]
                with self.subTest(rule=rule, pair=name):
                    got = classifier(rule).classify(first, second)
                    self.assertEqual(got.tiles, expected)
                    self.assertEqual(got.category, category_of(expected))

    def test_the_pairs_whose_variants_the_older_rules_lose_are_pairs_2_3_and_6(self):
        """tileseq_mut counts a pair, with variants, in the file of a tile if both mates reach it and a mate overlaps it."""
        lost = []
        for pair in PAIRS:
            for tile in JOB:
                rule = C.TileRule(tile, CDS_START, 0.9)
                reaches = rule.reaches(pair[1]) and rule.reaches(pair[2])
                counted = reaches and (rule.overlaps(pair[1]) or rule.overlaps(pair[2]))
                if counted and tile.number not in pair[3] and tile.number not in pair[4]:
                    lost.append((pair[0][0], tile.number))
        self.assertEqual(lost, [("2", "3"), ("3", "3"), ("6", "3")])
        for number, tile_number in lost:
            pair = PAIRS[int(number) - 1]
            self.assertIn(tile_number, classifier(C.OVERLAP).classify(pair[1], pair[2]).tiles)

    def test_pair_7_is_written_though_tileseq_mut_sets_it_aside(self):
        """Its mates end 3 and 4 bases before the tile is reached far enough, so tileseq_mut counts it nowhere."""
        rule = C.TileRule(TILE_3, CDS_START, 0.9)
        self.assertFalse(rule.reaches(PAIRS[6][1]) or rule.reaches(PAIRS[6][2]))
        self.assertEqual(classifier(C.OVERLAP).classify(PAIRS[6][1], PAIRS[6][2]).tiles, ("3",))

    def test_no_rule_keeps_pair_5(self):
        for rule in C.RULES:
            with self.subTest(rule=rule):
                self.assertEqual(classifier(rule).classify(PAIRS[4][1], PAIRS[4][2]).tiles, ())

    def test_the_pair_over_both_tiles_is_dropped_by_the_default_policy(self):
        got = classifier(C.OVERLAP, ambiguous="drop").classify(PAIRS[5][1], PAIRS[5][2])
        self.assertEqual((got.category, got.tiles), (C.AMBIGUOUS, ()))
        self.assertFalse(got.is_assigned)

    def test_the_pair_over_both_tiles_is_written_in_the_order_of_the_jobs_tiles(self):
        first, second = PAIRS[5][1], PAIRS[5][2]
        self.assertEqual(classifier(C.OVERLAP).classify(first, second).tiles, ("3", "9"))
        self.assertEqual(classifier(C.OVERLAP, tiles=[TILE_9, TILE_3]).classify(first, second).tiles, ("9", "3"))

    def test_the_mates_can_be_swapped(self):
        for pair in PAIRS:
            with self.subTest(pair=pair[0]):
                one = classifier(C.OVERLAP)
                self.assertEqual(one.classify(pair[2], pair[1]), one.classify(pair[1], pair[2]))

    def test_the_off_tile_pair_is_labelled_with_where_it_lies(self):
        self.assertEqual(classifier(C.OVERLAP).classify(PAIRS[4][1], PAIRS[4][2]), C.Assignment(C.OFF_TILE, (), "6"))
        self.assertEqual(classifier(C.OVERLAP, regions=False).classify(PAIRS[4][1], PAIRS[4][2]), C.Assignment(C.OFF_TILE))

    def test_a_pair_far_beyond_every_tile_is_outside_the_tiles(self):
        got = classifier(C.OVERLAP).classify(mate(1200), mate(1203))
        self.assertEqual(got, C.Assignment(C.OFF_TILE, (), C.OUTSIDE_TILES))

    def test_a_pair_with_mates_in_two_tiles_that_are_not_the_jobs_is_off_tile_and_mixed(self):
        got = classifier(C.OVERLAP).classify(mate(400), mate(530))        # tile 4 and tile 6
        self.assertEqual(got, C.Assignment(C.OFF_TILE, (), C.MIXED))


class WhatTheRuleDoesNotAskTests(unittest.TestCase):
    def test_the_reach_test_is_not_applied(self):
        """Pair 7: neither mate reaches far enough into tile A for tileseq_mut's test, and the pair still goes to A."""
        rule = C.TileRule(TILE_3, CDS_START, 0.9)
        first, second = PAIRS[6][1], PAIRS[6][2]
        self.assertFalse(rule.reaches(first) or rule.reaches(second))
        self.assertEqual(classifier(C.OVERLAP).classify(first, second).tiles, ("3",))
        self.assertEqual(classifier(C.LIES_IN).classify(first, second).tiles, ())

    def test_the_minimum_coverage_makes_no_difference_to_any_pair(self):
        expected = [classifier(C.OVERLAP, min_cover=0.9).classify(pair[1], pair[2]) for pair in PAIRS]
        for cover in (0.1, 0.5, 1.0):
            with self.subTest(cover=cover):
                got = [classifier(C.OVERLAP, min_cover=cover).classify(pair[1], pair[2]) for pair in PAIRS]
                self.assertEqual(got, expected)

    def test_the_other_mate_is_not_asked_where_it_lies(self):
        for second in (mate(400), mate(530), mate(1200), mate(839)):
            with self.subTest(second=second):
                self.assertIn("3", classifier(C.OVERLAP).classify(mate(194), second).tiles)

    def test_a_pair_with_an_unaligned_mate_has_the_category_it_has_under_the_other_rules(self):
        for rule in C.RULES:
            with self.subTest(rule=rule):
                one = classifier(rule)
                self.assertEqual(one.classify(None, mate(194)), C.Assignment(C.R1_UNMAPPED))
                self.assertEqual(one.classify(mate(194), None), C.Assignment(C.R2_UNMAPPED))
                self.assertEqual(one.classify(None, None), C.Assignment(C.BOTH_UNMAPPED))


class RelationTests(unittest.TestCase):
    def pairs(self, count, seed):
        """Half of them anywhere on the gene, half like the amplicon of a tile of the job (so that many are assigned)."""
        rng = random.Random(seed)
        result = []
        for number in range(count):
            if number % 2:
                tile = rng.choice(JOB)
                result.append(tuple(mate(tile.begins + rng.randint(-25, 6), rng.choice([151, 140, 120, 60]))
                                    for _ in range(2)))
            else:
                spans = [151, 120, 70, 36, 10]
                result.append((mate(rng.randint(1, 1100), rng.choice(spans)), mate(rng.randint(1, 1100), rng.choice(spans))))
        return result

    def test_a_pair_that_either_older_rule_assigns_is_written_to_that_tile_by_the_overlap_rule_too(self):
        overlap = classifier(C.OVERLAP)
        assigned = 0
        for older in (C.STRICT, C.LIES_IN):
            rule = classifier(older)
            for first, second in self.pairs(4000, seed=3):
                got = rule.classify(first, second)
                if got.is_assigned:
                    assigned += 1
                    self.assertIn(got.tiles[0], overlap.classify(first, second).tiles, (older, first, second))
        self.assertGreater(assigned, 1000)

    def test_the_tiles_are_exactly_those_that_a_mate_overlaps(self):
        overlap = classifier(C.OVERLAP)
        seen = set()
        for first, second in self.pairs(4000, seed=4):
            bases = [set(range(item.position - CDS_START + 1, item.position - CDS_START + 1 + item.span))
                     for item in (first, second)]
            expected = tuple(tile.number for tile in JOB
                             if any(base & set(range(tile.begins, tile.ends + 1)) for base in bases))
            self.assertEqual(overlap.classify(first, second).tiles, expected)
            seen.add(expected)
        self.assertEqual(seen, {(), ("3",), ("9",), ("3", "9")})

    def test_the_other_rules_are_what_they_were(self):
        for pair in PAIRS:
            self.assertEqual(classifier(C.STRICT).classify(pair[1], pair[2]).tiles, pair[3], pair[0])
            self.assertEqual(classifier(C.LIES_IN).classify(pair[1], pair[2]).tiles, pair[4], pair[0])


class TallyTests(unittest.TestCase):
    def test_a_pair_over_two_tiles_counts_once_as_a_pair_and_once_for_each_tile(self):
        tally = C.Tally(["3", "9"])
        one = classifier(C.OVERLAP)
        for pair in PAIRS:
            tally.add(one.classify(pair[1], pair[2]))
        summary = tally.summary()
        self.assertEqual(summary["pairs_in"], 7)
        self.assertEqual(summary["categories"], {"assigned:3": 4, "assigned:9": 1, "ambiguous": 1, "off_tile": 1})
        self.assertEqual(summary["written"], {"3": 5, "9": 2})
        self.assertEqual(summary["no_tile"], 1)
        self.assertEqual(summary["off_tile_regions"], {"6": 1})


class JobTests(RunTestCase):
    """The rule reaches the classifier of a job. The raw reads are those of the 2.2 job tests (the plate's geometry: tile 1
    is CDS 4 to 39 and tile 12 is CDS 1117 to 1188), and the stand-in aligner takes where each mate aligned from the name."""
    CASES = [("full", (1227, "72M", 72), (1227, "72M", 72)),
             ("short", (1204, "70M81S", 151), (1204, "70M81S", 151)),      # a short product: 47 positions in tile 12
             ("neighbour", (1200, "41M110S", 151), (1200, "41M110S", 151)),        # CDS 1090 to 1130: 14 in tile 12
             ("mixed", (1227, "72M", 72), (114, "36M", 36)),                        # R1 in tile 12, R2 in tile 1
             ("far", (1360, "72M", 72), (1360, "72M", 72))]                         # past every tile

    def run_with(self, ambiguous="drop"):
        for mate_number in (1, 2):
            with gzip.open(os.path.join(self.raw, f"97_S97_R{mate_number}_001.fastq.gz"), "wt") as handle:
                for label, first, second in self.CASES:
                    position, cigar, length = (first, second)[mate_number - 1]
                    name = f"{label}__m1-{first[0]}-{first[1]}__m2-{second[0]}-{second[1]}"
                    handle.write(f"@{name} {mate_number}:N:0:AAAA\n{('ACGT' * 100)[:length]}\n+\n{'I' * length}\n")
        settings = replace(self.settings, tile_rule="overlap", ambiguous=ambiguous)
        _, result = self.run_new(settings=settings)
        return result.results[0].tally

    def test_the_neighbour_goes_to_the_tile_it_overlaps_and_the_mixed_pair_is_ambiguous(self):
        tally = self.run_with()
        self.assertEqual(tally["categories"], {"assigned:12": 3, "ambiguous": 1, "off_tile": 1})
        self.assertEqual(tally["off_tile_regions"], {"outside_tiles": 1})
        self.assertEqual(self.read_names(self.path("193_S193_R1_001.fastq.gz")), ["full", "short", "neighbour"])
        self.assertEqual(self.read_names(self.path("97_S97_R1_001.fastq.gz")), [])

    def test_with_both_the_mixed_pair_is_in_the_files_of_both_tiles_in_order(self):
        tally = self.run_with(ambiguous="both")
        self.assertEqual(tally["written"], {"1": 1, "12": 4})
        for mate_number in (1, 2):
            self.assertEqual(self.read_names(self.path(f"193_S193_R{mate_number}_001.fastq.gz")),
                             ["full", "short", "neighbour", "mixed"])
            self.assertEqual(self.read_names(self.path(f"97_S97_R{mate_number}_001.fastq.gz")), ["mixed"])



class RunTests(CliTestCase):
    def test_the_rule_reaches_the_run_record_and_the_manifest(self):
        code, _, err = self.run_command("--tile-rule", "overlap")
        self.assertEqual((code, err), (0, ""))
        self.assertEqual(self.run_record()["settings"]["tile_rule"], "overlap")
        self.assertIn("# tile rule: overlap: the pair goes to every tile of its job that at least one mate overlaps",
                      self.manifest_text())

    def log_file_text(self):
        with open(os.path.join(self.out, "demux_logs", "demux.log")) as handle:
            return handle.read()

    def test_the_log_says_that_the_minimum_coverage_and_the_reach_test_are_not_used(self):
        self.run_command("--tile-rule", "overlap")
        text = self.log_file_text()
        self.assertIn("tile rule overlap: a pair goes to every tile of its job that a mate overlaps", text)
        self.assertIn("the minimum coverage and tileseq_mut's reach test are not used", text)

    def test_the_other_rules_do_not_write_that_log_line(self):
        for rule in ("strict", "lies-in"):
            with self.subTest(rule=rule):
                self.run_command("--tile-rule", rule)
                self.assertNotIn("tile rule overlap", self.log_file_text())
                self.reset_output()


if __name__ == "__main__":
    unittest.main()