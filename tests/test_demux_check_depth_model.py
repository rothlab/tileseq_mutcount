"""Tests of prototypes/demux/check_depth_model.py (ticket 2.8, the diagnostic: does a model of tileseq_mut's judgement
predict its read depth, and where do the rules of tileseq_demux part from it?).

The pairs are planted on the tiles of the sheet of the round trip tests, and what each must do was worked out by hand from
count_mut.py (the reach test) before the tool was run. For sample 97 (tile 3: CDS 148 to 261, minimum map 102; the partner of
its group is tile 9: CDS 793 to 903; tile 6 is a tile that neither has; the CDS starts at 111):

  inside          both mates over tile 3                        counted; lies-in: tile 3; proposed: tile 3
  other_tile      both mates over tile 6, downstream            counted (a mate ends past 250); lies-in: none; proposed: none
  partner         both mates over tile 9, downstream            counted; lies-in: tile 9; proposed: tile 9
  mixed           R1 over tile 3, R2 over tile 9                counted; lies-in: no tile (mixed); proposed: tiles 3 and 9
  own_and_later   R1 over tile 3, R2 over tile 6                counted; lies-in: no tile (mixed); proposed: tile 3
  upstream        both mates over tile 1, upstream              not counted (ends before 250); proposed: none
  short           two 40-base mates inside tile 3               not counted (ends before 250); proposed: tile 3
"""
import contextlib
import csv
import io
import os
import random
import shutil
import sys
import tempfile
import unittest
from unittest import mock

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "prototypes", "demux"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import check_depth_model as D  # noqa: E402
import check_roundtrip as R  # noqa: E402
import test_demux_bowtie2 as T  # noqa: E402
import test_demux_check_roundtrip as RT  # noqa: E402
from test_demux_compare_counts import write_counts  # noqa: E402
from TileSeqDemux.align import Alignment  # noqa: E402
from TileSeqDemux.sheet import SheetReader  # noqa: E402

SHEET = SheetReader().parse(RT.POOL_SHEET_TEXT)
LENGTH = 150


def mate(start0, length=LENGTH, span=None):
    """An Alignment that starts at the 0-based gene position start0."""
    return Alignment(start0 + 1, length, length if span is None else span)


def over(tile):
    """The two mates of a pair that covers a tile, as the round trip tests make them (R1 before it, R2 after it)."""
    start, end = T.tile_span(tile)
    return mate(start - 20), mate(end + 20 - LENGTH)


def pair(first_tile, second_tile=None):
    """R1 over `first_tile`, R2 over `second_tile` (the same tile when it is not given)."""
    return over(first_tile)[0], over(second_tile or first_tile)[1]


def short():
    start, _ = T.tile_span("3")
    return mate(start + 5, 40), mate(start + 50, 40)


class ModelTests(unittest.TestCase):
    def setUp(self):
        self.model = D.Model(SHEET, "97")

    def test_the_numbers_are_those_of_tileseq_mut(self):
        # begins = Start AA * 3 - 2 and ends = End AA * 3 (count_mut.py 54 to 57); minimum = ceil(0.9 * 113) = 102
        self.assertEqual((self.model.begins, self.model.ends, self.model.minimum), (148, 261, 102))
        self.assertEqual(self.model.cds_start, 111)

    def test_the_numbers_are_the_same_as_those_of_the_sheet_for_every_sample(self):
        for sample in SHEET.samples:
            model = D.Model(SHEET, sample)
            tile = SHEET.tile_of(sample)
            self.assertEqual((model.begins, model.ends, model.minimum),
                             (tile.begins, tile.ends, tile.min_map(SHEET.min_cover)), sample)

    def test_the_job_is_the_tiles_of_the_group_and_the_partner_is_the_other_one(self):
        self.assertEqual([tile.number for tile in self.model.job], ["3", "9"])
        self.assertEqual(self.model.partner_numbers, {"9"})
        self.assertEqual({tile.number for tile in D.Model(SHEET, "193").partners}, {"3"})

    def test_a_sample_without_a_group_is_a_job_of_its_own_tile(self):
        lines = RT.POOL_SHEET_TEXT.splitlines()
        first = next(number for number, line in enumerate(lines) if line.startswith("Index Samples"))
        last = next(number for number, line in enumerate(lines) if line.startswith("Variant calling parameters"))
        alone = SheetReader().parse("\n".join(lines[:first] + lines[last:]) + "\n")
        self.assertEqual(alone.groups, [])
        model = D.Model(alone, "97")
        self.assertEqual([tile.number for tile in model.job], ["3"])
        self.assertEqual(model.partners, [])

    def test_a_sample_that_is_not_in_the_sheet_is_refused(self):
        with self.assertRaises(D.DiagnosisError):
            D.Model(SHEET, "999")

    def test_the_relation_of_a_region_to_the_sample(self):
        relation = self.model.relation
        self.assertEqual([relation(label) for label in ("3", "9", "6", "1", "mixed", "outside_tiles")],
                         ["own", "partner", "later", "earlier", "mixed", "none"])


class ReachTests(unittest.TestCase):
    """The independent copy of the test of count_mut.py 392 to 398, and the copy of tileseq_demux."""

    def setUp(self):
        self.model = D.Model(SHEET, "97")

    def reaches(self, alignment):
        return D.mut_reaches(alignment, self.model.cds_start, self.model.begins, self.model.minimum)

    def test_a_mate_must_end_begins_plus_minimum_into_the_gene(self):
        # the end is position + length - cds_start and must be at least 148 + 102 = 250: position + length >= 361
        self.assertTrue(self.reaches(Alignment(211, 150, 150)))     # 361
        self.assertFalse(self.reaches(Alignment(210, 150, 150)))    # 360

    def test_the_length_of_the_read_is_used_and_not_the_span_of_the_alignment(self):
        self.assertTrue(self.reaches(Alignment(211, 150, 100)))     # soft-clipped bases still count
        self.assertFalse(self.reaches(Alignment(211, 100, 150)))

    def test_where_the_read_starts_is_not_asked(self):
        self.assertTrue(self.reaches(Alignment(900, 150, 150)))     # far downstream of the tile
        self.assertTrue(self.reaches(Alignment(1, 400, 400)))       # a long read that starts before it

    def test_the_copy_in_tileseq_demux_says_the_same_on_many_alignments(self):
        rng = random.Random(5)
        for _ in range(3000):
            alignment = Alignment(rng.randint(1, 1300), rng.randint(20, 300), rng.randint(20, 300))
            self.assertEqual(self.reaches(alignment), self.model.copy.reaches(alignment), alignment)


class OverlapTests(unittest.TestCase):
    def test_one_base_in_the_tile_is_an_overlap_and_none_is_not(self):
        begins, ends, start = 148, 261, 111
        cases = [(Alignment(start + ends - 1, 50, 50), True),        # the first aligned base is the last base of the tile
                 (Alignment(start + ends, 50, 50), False),           # one base after it
                 (Alignment(start + begins - 50 - 1 + 1, 50, 50), True),    # the last aligned base is the first of the tile
                 (Alignment(start + begins - 50 - 1, 50, 50), False)]        # one base before
        for alignment, expected in cases:
            self.assertEqual(D.overlaps(alignment, start, begins, ends), expected, alignment)

    def test_the_span_is_used_and_not_the_length_of_the_read(self):
        start, begins, ends = 111, 148, 261
        # 100 bases of a 150-base read are aligned, ending one base before the tile; the clipped bases do not count
        self.assertFalse(D.overlaps(Alignment(start + begins - 100 - 1, 150, 100), start, begins, ends))
        self.assertTrue(D.overlaps(Alignment(start + begins - 100, 150, 100), start, begins, ends))


class JudgeTests(unittest.TestCase):
    """The planted pairs, as the module docstring says."""

    def setUp(self):
        self.model = D.Model(SHEET, "97")

    def judge(self, mates):
        return D.judge(self.model, *mates)

    def test_a_pair_inside_the_tile(self):
        verdict = self.judge(pair("3"))
        self.assertEqual((verdict.counted, verdict.current, verdict.kept, verdict.copy_agrees), (True, ("3",), ("3",), True))

    def test_a_pair_over_a_tile_that_neither_sample_has_counts_in_the_depth_only(self):
        verdict = self.judge(pair("6"))
        self.assertEqual((verdict.counted, verdict.current, verdict.kept, verdict.region), (True, (), (), "6"))

    def test_a_pair_over_the_partners_tile(self):
        verdict = self.judge(pair("9"))
        self.assertEqual((verdict.counted, verdict.current, verdict.kept), (True, ("9",), ("9",)))

    def test_a_pair_with_one_mate_over_each_tile_of_the_job_goes_to_both(self):
        verdict = self.judge(pair("3", "9"))
        self.assertEqual((verdict.counted, verdict.current, verdict.kept, verdict.region), (True, (), ("3", "9"), "mixed"))

    def test_a_pair_with_one_mate_over_the_tile_and_one_downstream_is_kept_for_the_tile(self):
        verdict = self.judge(pair("3", "6"))
        self.assertEqual((verdict.counted, verdict.current, verdict.kept, verdict.region), (True, (), ("3",), "mixed"))

    def test_a_pair_upstream_of_the_tile_is_not_counted(self):
        verdict = self.judge(pair("1"))
        self.assertEqual((verdict.counted, verdict.current, verdict.kept), (False, (), ()))

    def test_a_pair_that_overlaps_the_tile_and_does_not_reach_far_enough_is_kept_and_not_counted(self):
        verdict = self.judge(short())
        self.assertEqual((verdict.counted, verdict.current, verdict.kept, verdict.copy_agrees), (False, (), ("3",), True))

    def test_the_unique_sample_sees_the_same_pairs_from_the_other_side(self):
        model = D.Model(SHEET, "193")                          # tile 9, partner tile 3
        counted = {name: D.judge(model, *mates).counted for name, mates in
                   (("inside", pair("9")), ("tile3", pair("3")), ("mixed", pair("9", "3")), ("tile6", pair("6")))}
        # upstream pairs end before tile 9 and are not counted: the test only passes what lies downstream
        self.assertEqual(counted, {"inside": True, "tile3": False, "mixed": False, "tile6": False})


class TallyTests(unittest.TestCase):
    def setUp(self):
        self.model = D.Model(SHEET, "97")
        self.tally = D.Tally(self.model)

    def add(self, mates, different=False):
        self.tally.add(D.judge(self.model, *mates), different)

    def test_the_planted_pairs_are_counted_as_worked_out_by_hand(self):
        for _ in range(4):
            self.add(pair("3"))
        self.add(pair("6"))                       # depth-only, somewhere else
        self.add(pair("9"))                       # depth-only, in the partner's tile
        self.add(pair("3", "9"), different=True)  # recovered, and to both tiles
        self.add(pair("3", "6"))                  # recovered
        self.add(pair("1"))                       # not counted, not kept
        self.add(short())                         # kept, not counted
        self.tally.unmapped()
        counts = self.tally.counts
        expected = {"pairs": 11, "unmapped": 1, "mapped": 10, "predicted_depth": 8, "lies_in_own": 4, "lies_in_partner": 1,
                    "lies_in_off_tile": 5, "in_gap": 4, "recovered": 2, "recovered_with_difference": 1, "depth_only": 2,
                    "depth_only_partner": 1, "depth_only_other": 1, "proposed_counted": 6, "proposed_not_counted": 1,
                    "to_both_tiles": 1, "kept_for_partner_only": 1, "copy_disagrees": 0, "assigned_not_counted": 0}
        for name, value in expected.items():
            self.assertEqual(counts[name], value, name)

    def test_the_proposed_rule_is_short_of_tileseq_mut_by_exactly_the_depth_only_pairs(self):
        for mates in (pair("3"), pair("6"), pair("9"), pair("3", "9"), pair("3", "6")):
            self.add(mates)
        counts = self.tally.counts
        self.assertEqual(counts["predicted_depth"] - counts["proposed_counted"], counts["depth_only"])

    def test_the_shapes_of_the_gap_say_how_the_pair_and_its_mates_lie(self):
        self.add(pair("3", "6"))
        self.add(pair("6"))
        self.assertEqual(self.tally.shapes[("recovered", "mixed", "own/later")], 1)
        self.assertEqual(self.tally.shapes[("depth_only", "later", "later/later")], 1)

    def test_the_regions_say_which_tile_each_kind_of_pair_lies_in(self):
        for _ in range(3):
            self.add(pair("3"))                   # own
        self.add(pair("6"))                       # depth-only, in a tile that is not in the group
        self.add(pair("6"))
        self.add(pair("9"))                       # depth-only, in the partner's tile
        self.add(pair("3", "9"))                  # recovered: the mates lie in different places
        self.add(pair("1"))                       # not counted: it lies before the tile
        regions = self.tally.regions
        self.assertEqual(regions[("own", "3", "own")], 3)
        self.assertEqual(regions[("depth_only", "6", "later")], 2)
        self.assertEqual(regions[("depth_only", "9", "partner")], 1)
        self.assertEqual(regions[("recovered", str(D.MIXED), "mixed")], 1)
        not_counted = sum(number for key, number in regions.items() if key[0] == "not_counted")
        self.assertEqual(not_counted, 1)          # the pair over tile 1, whatever label its region gets

    def test_the_regions_add_up_to_the_mapped_pairs_and_to_the_kinds_of_the_gap(self):
        for mates in (pair("3"), pair("6"), pair("9"), pair("3", "9"), pair("3", "6"), pair("1"), short()):
            self.add(mates)
        regions, counts = self.tally.regions, self.tally.counts
        self.assertEqual(sum(regions.values()), counts["mapped"])
        for kind in ("recovered", "depth_only"):
            self.assertEqual(sum(number for key, number in regions.items() if key[0] == kind), counts[kind])

    def test_a_pair_that_lies_in_writes_to_the_tile_but_the_model_does_not_count_is_flagged(self):
        verdict = D.Judgement(False, True, ("3",), ("3",), "3", ("3", "3"))
        self.tally.add(verdict, False)
        self.assertEqual(self.tally.counts["assigned_not_counted"], 1)

    def test_a_disagreement_between_the_two_copies_of_the_test_is_counted(self):
        verdict = D.Judgement(True, False, ("3",), ("3",), "3", ("3", "3"))
        self.tally.add(verdict, False)
        self.assertEqual(self.tally.counts["copy_disagrees"], 1)


class SamLineTests(unittest.TestCase):
    def line(self, cigar="150M", position=300, tags=("NM:i:0", "MD:Z:150"), name="r1", reference="gene", sequence=None):
        sequence = sequence or "A" * 150
        return "\t".join([name, "0", reference, str(position), "42", cigar, "*", "0", "0", sequence, "I" * len(sequence)]
                         + list(tags)).encode() + b"\n"

    def test_an_unaligned_read_has_no_alignment(self):
        line = b"r1\t4\t*\t0\t0\t*\t*\t0\t0\t" + b"A" * 150 + b"\t" + b"I" * 150 + b"\tYT:Z:UU\n"
        self.assertEqual(D.read_alignment(line), (None, False))

    def test_a_read_that_matches_everywhere_shows_no_difference(self):
        self.assertEqual(D.read_alignment(self.line()), (Alignment(300, 150, 150), False))

    def test_a_letter_in_the_md_tag_is_a_difference(self):
        self.assertEqual(D.read_alignment(self.line(tags=("NM:i:1", "MD:Z:70A79")))[1], True)

    def test_an_insertion_or_a_deletion_in_the_cigar_is_a_difference(self):
        self.assertTrue(D.read_alignment(self.line(cigar="70M2I78M", tags=("MD:Z:148",)))[1])
        self.assertTrue(D.read_alignment(self.line(cigar="70M2D80M", tags=("MD:Z:70^AC80",)))[1])
        # with no MD tag at all, the CIGAR alone says it
        self.assertTrue(D.read_alignment(self.line(cigar="70M2D80M", tags=()))[1])
        self.assertTrue(D.read_alignment(self.line(cigar="70M2I78M", tags=()))[1])
        self.assertFalse(D.read_alignment(self.line(cigar="150M", tags=()))[1])

    def test_soft_clips_are_not_in_the_span_but_are_in_the_length(self):
        alignment, _ = D.read_alignment(self.line(cigar="10S120M20S", tags=("MD:Z:120",)))
        self.assertEqual((alignment.length, alignment.span), (150, 120))

    def test_deleted_bases_are_in_the_span(self):
        alignment, _ = D.read_alignment(self.line(cigar="70M2D78M", tags=("MD:Z:70^AC78",), sequence="A" * 148))
        self.assertEqual((alignment.length, alignment.span), (148, 150))

    def test_a_line_with_too_few_fields_is_refused(self):
        with self.assertRaises(D.DiagnosisError):
            D.read_alignment(b"r1\t0\tgene\n")


class SamFilesTests(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.mkdtemp(prefix="depth_model_")
        self.addCleanup(shutil.rmtree, self.folder, True)
        self.model = D.Model(SHEET, "97")

    def sam(self, name, lines):
        path = os.path.join(self.folder, name)
        with open(path, "wb") as handle:
            handle.writelines(lines)
        return path

    def aligned(self, name, start0):
        fields = [name, "0", "gene", str(start0 + 1), "42", "150M", "*", "0", "0", "A" * 150, "I" * 150,
                  "NM:i:0", "MD:Z:150"]
        return ("\t".join(fields) + "\n").encode()

    def unaligned(self, name):
        return ("%s\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\tYT:Z:UU\n" % (name, "A" * 150, "I" * 150)).encode()

    def test_the_two_files_are_read_side_by_side_and_an_unaligned_mate_makes_the_pair_unmapped(self):
        first, second = over("3")
        sam1 = self.sam("a.sam", [self.aligned("p1", first.position - 1), self.unaligned("p2")])
        sam2 = self.sam("b.sam", [self.aligned("p1", second.position - 1), self.aligned("p2", second.position - 1)])
        tally = D.tally_sample(self.model, sam1, sam2)
        self.assertEqual((tally.counts["pairs"], tally.counts["unmapped"], tally.counts["predicted_depth"]), (2, 1, 1))

    def test_names_that_differ_are_refused(self):
        first, second = over("3")
        sam1 = self.sam("a.sam", [self.aligned("p1", first.position - 1)])
        sam2 = self.sam("b.sam", [self.aligned("other", second.position - 1)])
        with self.assertRaises(D.DiagnosisError):
            D.tally_sample(self.model, sam1, sam2)

    def test_files_of_different_length_are_refused_whichever_is_longer_and_by_however_little(self):
        first, second = over("3")
        one = [self.aligned("p1", first.position - 1)]
        two = [self.aligned("p1", first.position - 1), self.aligned("p2", first.position - 1)]
        for lines1, lines2 in ((two, one), (one, two), (two + two, two)):
            sam1, sam2 = self.sam("a.sam", lines1), self.sam("b.sam", lines2)
            with self.assertRaises(D.DiagnosisError, msg=(len(lines1), len(lines2))):
                D.tally_sample(self.model, sam1, sam2)


class ReportTests(unittest.TestCase):
    def tally(self):
        model = D.Model(SHEET, "97")
        tally = D.Tally(model)
        for mates in (pair("3"), pair("3"), pair("6"), pair("3", "9")):
            tally.add(D.judge(model, *mates), False)
        return tally

    def test_a_row_has_every_column(self):
        row = D.row_of(self.tally(), january=4)
        self.assertEqual(set(D.COLUMNS) - set(row), set())
        self.assertEqual((row["predicted_depth"], row["january_depth"], row["depth_difference"]), (4, 4, 0))

    def test_without_a_january_depth_the_difference_is_empty(self):
        row = D.row_of(self.tally())
        self.assertEqual((row["january_depth"], row["depth_difference"]), ("", ""))

    def test_the_layer_one_row_must_match_the_three_decisions_with_the_unmapped_pairs_among_the_off_tile_ones(self):
        tally = self.tally()
        tally.unmapped()
        good = {"in_own": "2", "in_other": "0", "in_off_tile": "3"}       # 1 other tile + 1 mixed + 1 unmapped
        self.assertEqual(D.row_of(tally, layer1=good)["layer1_matches"], "yes")
        self.assertEqual(D.row_of(tally, layer1=dict(good, in_off_tile="2"))["layer1_matches"], "no")
        self.assertEqual(D.row_of(tally, layer1=dict(good, in_own="3"))["layer1_matches"], "no")

    def test_the_summary_says_when_the_model_does_not_hold(self):
        rows = [D.row_of(self.tally(), january=5)]
        text = "\n".join(D.summary_lines(rows, Counter_of(self.tally()), 5))
        self.assertIn("different in 97 (-1)", text)

    def test_the_summary_says_how_much_the_proposed_rule_is_short_of_tileseq_mut(self):
        rows = [D.row_of(self.tally(), january=4)]
        text = "\n".join(D.summary_lines(rows, Counter_of(self.tally()), 5))
        self.assertIn("equal in 1 of 1 samples.", text)
        self.assertIn("depth-only (no mate overlaps the tile): 1,", text)
        self.assertIn("which is 1 short of what tileseq_mut counts", text)

    def test_the_tables_are_written_with_their_columns(self):
        folder = tempfile.mkdtemp(prefix="depth_model_")
        self.addCleanup(shutil.rmtree, folder, True)
        path = os.path.join(folder, "table.tsv")
        D.write_tsv(path, D.COLUMNS, [D.row_of(self.tally(), january=4)])
        with open(path, newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        self.assertEqual(rows[0], D.COLUMNS)
        self.assertEqual(len(rows), 2)


def Counter_of(tally):
    return tally.shapes


# ---- the whole tool, on small unpooled samples ---------------------------------------------------------------------------

@unittest.skipUnless(T.BOWTIE2 and T.BOWTIE2_BUILD, "bowtie2 and bowtie2-build are not on the PATH")
class RunTests(unittest.TestCase):
    """The unpooled samples of the round trip tests, with the stray pair. What each sample must give was worked out by hand:
      97 (tile 3): 4 inside, 1 over tile 6 and 1 with one mate over each tile of its group and 1 stray over the partner's
                   tile all pass the reach test, and the junk pair does not align: depth 7
      193 (tile 9): 4 inside; the pair over tile 6 and the one with a mate over tile 3 lie upstream, no reach: depth 4
      98 (tile 4), 194 (tile 10): 4 + the pair over tile 7 and the pair with mates over tiles 4 and 10: 6; and 4"""

    @classmethod
    def setUpClass(cls):
        cls.folder = tempfile.mkdtemp(prefix="depth_model_run_")
        cls.raw = os.path.join(cls.folder, "raw")
        RT.write_originals(cls.raw, RT.build_samples(stray=True))
        cls.sheet = os.path.join(cls.folder, "sheet.csv")
        with open(cls.sheet, "w") as handle:
            handle.write(RT.POOL_SHEET_TEXT)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.folder, True)

    def run_tool(self, *extra, work=None):
        work = work or os.path.join(self.folder, "work_%d" % len(os.listdir(self.folder)))
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            code = D.main(["--sheet", self.sheet, "--raw", self.raw, "--work", work, "--bowtie2", T.BOWTIE2,
                           "--bowtie2-build", T.BOWTIE2_BUILD] + list(extra))
        return code, shown.getvalue(), errors.getvalue(), work

    def january(self, depths):
        run = os.path.join(self.folder, "january_%d" % len(os.listdir(self.folder)))
        for sample, depth in depths.items():
            write_counts(run, sample, {"c.100A>G": 3}, depth=depth, tile=RT.TILES[sample])
        return run

    def table(self, *extra):
        path = os.path.join(self.folder, "table_%d.tsv" % len(os.listdir(self.folder)))
        code, shown, errors, _ = self.run_tool("--table", path, *extra)
        with open(path, newline="") as handle:
            rows = {row["sample"]: row for row in csv.DictReader(handle, delimiter="\t")}
        return code, shown, errors, rows

    def test_the_regions_table_has_the_pairs_of_each_sample_by_kind_and_tile(self):
        path = os.path.join(self.folder, "regions_%d.tsv" % len(os.listdir(self.folder)))
        code, shown, errors, _ = self.run_tool("--regions", path)
        self.assertEqual(code, 0, shown + errors)
        with open(path, newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(list(rows[0]), D.REGION_COLUMNS)
        mapped = {}
        for row in rows:
            mapped[row["sample"]] = mapped.get(row["sample"], 0) + int(row["pairs"])
        self.assertEqual(mapped, {"97": 7, "193": 6, "98": 6, "194": 6})      # the pairs less the one that does not align
        depth_only = {row["the_pair_lies"]: int(row["pairs"])
                      for row in rows if row["sample"] == "97" and row["category"] == "depth_only"}
        self.assertEqual(depth_only, {"6": 1, "9": 1})

    def test_the_predicted_depth_and_the_gap_are_those_worked_out_by_hand(self):
        code, shown, errors, rows = self.table()
        self.assertEqual(code, 0, shown + errors)
        self.assertEqual({sample: int(rows[sample]["predicted_depth"]) for sample in rows},
                         {"97": 7, "193": 4, "98": 6, "194": 4})
        self.assertEqual({sample: int(rows[sample]["pairs"]) for sample in rows}, {"97": 8, "193": 7, "98": 7, "194": 7})
        self.assertEqual({sample: int(rows[sample]["unmapped"]) for sample in rows}, {"97": 1, "193": 1, "98": 1, "194": 1})
        self.assertEqual({sample: int(rows[sample]["lies_in_own"]) for sample in rows},
                         {"97": 4, "193": 4, "98": 4, "194": 4})
        # sample 97: the pair over tile 6 and the stray pair are depth-only; the mixed pair is recovered, goes to both tiles
        row = rows["97"]
        names = ("in_gap", "recovered", "depth_only", "depth_only_partner", "depth_only_other", "to_both_tiles",
                 "kept_for_partner_only")
        self.assertEqual([int(row[name]) for name in names], [3, 1, 2, 1, 1, 1, 1])
        self.assertEqual([int(rows["98"][name]) for name in ("in_gap", "recovered", "depth_only")], [2, 1, 1])
        self.assertEqual([int(rows["193"][name]) for name in ("in_gap", "recovered", "depth_only")], [0, 0, 0])
        self.assertEqual(sum(int(row["copy_disagrees"]) for row in rows.values()), 0)

    def test_the_model_holds_when_january_has_the_predicted_depth(self):
        run = self.january({"97": 7, "193": 4, "98": 6, "194": 4})
        code, shown, errors, rows = self.table("--january", run)
        self.assertEqual(code, 0, shown + errors)
        self.assertIn("equal in 4 of 4 samples.", shown)
        self.assertEqual([rows[sample]["depth_difference"] for sample in ("97", "193", "98", "194")], ["0"] * 4)

    def test_the_model_fails_and_names_the_sample_when_january_has_another_depth(self):
        run = self.january({"97": 8, "193": 4, "98": 6, "194": 4})
        code, shown, errors, rows = self.table("--january", run)
        self.assertEqual(code, 1, shown + errors)
        self.assertIn("different in 97 (-1)", shown)

    def test_a_missing_january_counts_file_is_a_problem_of_the_inputs(self):
        run = self.january({"97": 7})
        code, shown, errors, _ = self.run_tool("--january", run)
        self.assertEqual(code, 2)
        self.assertIn("counts_sample_193.csv", errors)

    def test_the_decisions_agree_with_a_real_run_of_the_demultiplexer(self):
        pool = os.path.join(self.folder, "pool_for_layer1")
        RT.pool(self.raw, pool)
        out = os.path.join(self.folder, "demux_lies_in")
        code, text = RT.demultiplex(self.sheet, pool, out, "lies-in")
        self.assertEqual(code, 0, text)
        layer1 = os.path.join(self.folder, "layer1_lies_in.tsv")
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            R.main(["--sheet", self.sheet, "--raw", self.raw, "--demux", out, "--table", layer1])
        code, shown, errors, rows = self.table("--layer1", layer1)
        self.assertEqual({sample: rows[sample]["layer1_matches"] for sample in rows},
                         {"97": "yes", "193": "yes", "98": "yes", "194": "yes"}, shown + errors)
        self.assertEqual(code, 0)

    def test_a_layer_one_table_that_disagrees_is_found(self):
        layer1 = os.path.join(self.folder, "wrong_layer1.tsv")
        with open(layer1, "w") as handle:
            handle.write("sample\trole\tgroup\tpairs\tin_own\tin_other\tin_off_tile\tnowhere\tforeign\ttwice\tin_order\tok\n"
                         "97\tshared\t97\t8\t5\t0\t3\t0\t0\t0\ttrue\ttrue\n")
        code, shown, errors, rows = self.table("--layer1", layer1, "--samples", "97")
        self.assertEqual((code, rows["97"]["layer1_matches"]), (1, "no"))

    def test_the_samples_can_be_chosen_and_the_work_folder_is_removed(self):
        code, shown, errors, work = self.run_tool("--samples", "98")
        self.assertEqual(code, 0, shown + errors)
        self.assertIn("sample 98:", shown)
        self.assertNotIn("sample 97:", shown)
        self.assertFalse(os.path.exists(work))

    def test_the_work_folder_is_kept_when_asked(self):
        code, shown, errors, work = self.run_tool("--samples", "98", "--keep")
        self.assertEqual(code, 0, shown + errors)
        self.assertTrue(os.path.isdir(work))

    def test_the_shapes_of_the_gap_are_written(self):
        path = os.path.join(self.folder, "shapes.tsv")
        code, shown, errors, _ = self.run_tool("--shapes", path)
        with open(path, newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        kinds = {(row["kind"], row["the_pair_lies"], row["r1_r2"]): int(row["pairs"]) for row in rows}
        # the mixed pair of sample 97 and the one of sample 98 (193 and 194 do not count theirs: it lies upstream of them)
        self.assertEqual(kinds[("recovered", "mixed", "own/partner")], 2)
        self.assertEqual(kinds[("depth_only", "partner", "partner/partner")], 1)

    def test_a_disagreement_between_the_two_copies_of_the_test_is_a_failure(self):
        with mock.patch.object(D, "mut_reaches", lambda *arguments: True):
            code, shown, errors, rows = self.table()
        self.assertEqual(code, 1, shown + errors)
        self.assertGreater(sum(int(row["copy_disagrees"]) for row in rows.values()), 0)
        self.assertNotIn("disagree on 0 pairs", shown)

    def test_the_sam_files_of_a_sample_are_removed_before_the_next_one_is_made(self):
        work = os.path.join(self.folder, "work_cleanup")
        seen = []
        original = D.tally_sample

        def watching(model, sam1, sam2):
            seen.append(sorted(name for name in os.listdir(work) if name.endswith(".sam")))
            return original(model, sam1, sam2)

        with mock.patch.object(D, "tally_sample", watching):
            code, shown, errors, _ = self.run_tool("--samples", "97", "98", "193", work=work)
        self.assertEqual(code, 0, shown + errors)
        self.assertEqual(seen, [["97_R1.sam", "97_R2.sam"], ["98_R1.sam", "98_R2.sam"], ["193_R1.sam", "193_R2.sam"]])

    def test_the_raw_files_are_not_touched(self):
        names = sorted(os.listdir(self.raw))
        sizes = [os.path.getsize(os.path.join(self.raw, name)) for name in names]
        self.run_tool()
        self.assertEqual(names, sorted(os.listdir(self.raw)))
        self.assertEqual(sizes, [os.path.getsize(os.path.join(self.raw, name)) for name in names])


class CannotDiagnoseTests(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.mkdtemp(prefix="depth_model_")
        self.addCleanup(shutil.rmtree, self.folder, True)
        self.sheet = os.path.join(self.folder, "sheet.csv")
        with open(self.sheet, "w") as handle:
            handle.write(RT.POOL_SHEET_TEXT)
        self.raw = os.path.join(self.folder, "raw")
        os.makedirs(self.raw)

    def run_tool(self, *arguments):
        errors = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(errors):
            code = D.main(list(arguments))
        return code, errors.getvalue()

    def assertCannot(self, text, *arguments):
        code, errors = self.run_tool(*arguments)
        self.assertEqual(code, 2, errors)
        self.assertIn(text, errors)

    def arguments(self, raw=None, *more):
        """The arguments of a run on the sheet, with a work folder that does not exist yet."""
        return ("--sheet", self.sheet, "--raw", raw or self.raw, "--work", os.path.join(self.folder, "w")) + more

    def one_sample_folder(self):
        RT.write_originals(os.path.join(self.folder, "raw2"), {"97": [("n", "A" * 150, "A" * 150)]})
        return os.path.join(self.folder, "raw2")

    def test_a_work_folder_that_exists(self):
        self.assertCannot("exists", "--sheet", self.sheet, "--raw", self.raw, "--work", self.raw)

    def test_a_raw_folder_that_does_not_exist(self):
        self.assertCannot("the raw folder", *self.arguments(os.path.join(self.folder, "none")))

    def test_a_sheet_that_cannot_be_used(self):
        with open(self.sheet, "w") as handle:
            handle.write("nothing useful\n")
        self.assertCannot("the sheet cannot be used", *self.arguments())

    def test_a_missing_sheet(self):
        os.remove(self.sheet)
        self.assertCannot("the sheet cannot be used", *self.arguments())

    def test_a_sample_that_is_not_in_the_sheet(self):
        self.assertCannot("not in the sheet: 5", *self.arguments(None, "--samples", "5"))

    def test_a_sample_without_its_files(self):
        self.assertCannot("sample 97: 0 R1 files", *self.arguments(None, "--samples", "97"))

    def test_a_layer_one_table_that_is_not_one(self):
        table = os.path.join(self.folder, "t.tsv")
        with open(table, "w") as handle:
            handle.write("a\tb\n1\t2\n")
        self.assertCannot("not a table of check_roundtrip.py",
                          *self.arguments(self.one_sample_folder(), "--samples", "97", "--layer1", table))

    def test_a_missing_bowtie2_is_a_problem_of_the_inputs(self):
        missing = os.path.join(self.folder, "no_such_tool")
        self.assertCannot("cannot run",
                          *self.arguments(self.one_sample_folder(), "--samples", "97", "--bowtie2-build", missing))
        self.assertFalse(os.path.exists(os.path.join(self.folder, "w")))


if __name__ == "__main__":
    unittest.main()