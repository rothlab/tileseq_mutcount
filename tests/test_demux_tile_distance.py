# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for the warning about a job whose two tiles lie so close that one pair can be counted by tileseq_mut for both of them
(ticket 3.3). The check only warns. It compares the tiles by where they lie on the gene and not by their numbers, takes the
read length from the first reads of the files unless --read-length gives it, and runs only when a pair can be written to both
tiles (the overlap or strict rule with the policy both).

The limit is  read length - minimum mapped length of the later tile - 2  bases between the tiles: with 150-base reads and a
minimum mapped length of 99 the limit is 49. One test compares it with TileRule.reaches for many gaps and read lengths.

Run with:  python -m pytest tests/test_demux_tile_distance.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import gzip
import io
import math
import os
import tempfile
import unittest
from dataclasses import replace

from TileSeqDemux import classify as C
from TileSeqDemux import cli as CLI
from TileSeqDemux import validation as V
from TileSeqDemux.align import Alignment
from TileSeqDemux.fastq import longest_read
from TileSeqDemux.sheet import (TILE_DISTANCE_RULES, IndexGroup, SheetReader, Tile, TileDistance, bases_between)
from test_demux_cli import CliTestCase
from test_demux_sheet import make_sheet

CLOSE = make_sheet().replace("12,373,396,,", "12,14,30,,")      # tile 12 is CDS 40 to 90, right after tile 1 (CDS 4 to 39)
OVERLAPPING = make_sheet().replace("12,373,396,,", "12,10,20,,")    # tile 12 is CDS 28 to 60, over the end of tile 1


class Stand:
    """A tile that can lie anywhere: the attributes of Tile, with begins and ends given directly."""

    def __init__(self, number, begins, ends):
        self.number, self.begins, self.ends = number, begins, ends

    def min_map(self, min_cover):
        return math.ceil((self.ends - self.begins) * min_cover)


class BasesBetweenTests(unittest.TestCase):
    def test_tiles_that_touch_have_nothing_between_them(self):
        self.assertEqual(bases_between(Stand("1", 4, 39), Stand("2", 40, 75)), 0)

    def test_the_bases_between_two_tiles_are_counted(self):
        self.assertEqual(bases_between(Stand("1", 4, 39), Stand("2", 41, 75)), 1)
        self.assertEqual(bases_between(Stand("1", 4, 39), Stand("2", 140, 175)), 100)

    def test_overlapping_tiles_give_a_negative_number(self):
        self.assertEqual(bases_between(Stand("1", 4, 39), Stand("2", 28, 60)), -12)

    def test_the_order_of_the_arguments_makes_no_difference(self):
        first, second = Stand("1", 4, 39), Stand("2", 100, 150)
        self.assertEqual(bases_between(first, second), bases_between(second, first))

    def test_the_tiles_are_compared_by_where_they_lie_and_not_by_their_numbers(self):
        upstream_with_the_higher_number, downstream_with_the_lower_number = Stand("9", 4, 39), Stand("2", 100, 150)
        self.assertEqual(bases_between(upstream_with_the_higher_number, downstream_with_the_lower_number), 60)

    def test_real_tiles_of_the_test_sheet(self):
        self.assertEqual(bases_between(Tile("1", 2, 13), Tile("12", 373, 396)), 1077)         # CDS 4 to 39 and 1117 to 1188


class TileDistanceTests(unittest.TestCase):
    EARLIER = Stand("1", 4, 120)

    def distance(self, gap, read_length=150, cover=1.0, length=98, first=None):
        later = Stand("2", self.EARLIER.ends + gap + 1, self.EARLIER.ends + gap + 1 + length)
        return TileDistance("97", first or self.EARLIER, later, read_length, cover)

    def test_the_limit_is_the_read_length_less_the_minimum_mapped_length_of_the_later_tile_less_two(self):
        distance = self.distance(gap=10)
        self.assertEqual((distance.minimum, distance.limit), (98, 150 - 98 - 2))

    def test_a_gap_of_the_limit_is_too_close_and_one_more_is_not(self):
        limit = self.distance(gap=0).limit
        self.assertEqual(limit, 50)
        self.assertTrue(self.distance(gap=limit).too_close)
        self.assertFalse(self.distance(gap=limit + 1).too_close)

    def test_with_reads_of_150_bases_and_a_minimum_of_99_the_limit_is_49(self):
        distance = TileDistance("97", self.EARLIER, Stand("2", 200, 309), 150, 0.9)         # 109 * 0.9 = 98.1, so 99
        self.assertEqual((distance.minimum, distance.limit), (99, 49))

    def test_longer_reads_give_a_larger_limit(self):
        self.assertEqual(self.distance(gap=10, read_length=250).limit, 150)

    def test_the_minimum_mapped_length_of_the_later_tile_is_used_and_not_that_of_the_earlier(self):
        big_first = Stand("1", 4, 4 + 300)
        small_later = Stand("2", big_first.ends + 11, big_first.ends + 11 + 50)
        distance = TileDistance("97", big_first, small_later, 150, 1.0)
        self.assertEqual((distance.minimum, distance.limit), (50, 98))

    def test_swapping_the_two_tiles_gives_the_same_distance(self):
        later = Stand("2", 300, 400)
        one, other = TileDistance("97", self.EARLIER, later, 150, 0.9), TileDistance("97", later, self.EARLIER, 150, 0.9)
        for name in ("gap", "minimum", "limit", "too_close"):
            self.assertEqual(getattr(one, name), getattr(other, name), name)

    def test_a_read_too_short_to_reach_the_later_tile_never_makes_touching_tiles_too_close(self):
        self.assertEqual(self.distance(gap=0, read_length=100).limit, 0)             # 100 - 98 - 2
        self.assertTrue(self.distance(gap=0, read_length=100).too_close)
        self.assertFalse(self.distance(gap=1, read_length=100).too_close)
        self.assertEqual(self.distance(gap=0, read_length=99).limit, -1)
        self.assertFalse(self.distance(gap=0, read_length=99).too_close)

    def test_the_details_name_the_tiles_by_where_they_lie(self):
        details = TileDistance("97", Stand("9", 4, 39), Stand("2", 100, 150), 151, 0.9).details()
        self.assertEqual((details["earlier"], details["later"], details["gap"]), ("9", "2", 60))


class AgreementWithTheReachTests(unittest.TestCase):
    """The limit is the largest gap at which one pair can pass the test of both tiles, as TileRule says."""
    CDS_START = 130

    def counted_by_both(self, first, second, read_length, cover):
        rule_first, rule_second = C.TileRule(first, self.CDS_START, cover), C.TileRule(second, self.CDS_START, cover)
        one = Alignment(first.ends + self.CDS_START - 1, read_length, 1)         # one base over the end of the earlier tile
        other = Alignment(second.begins + self.CDS_START - 1, read_length, read_length)     # starts at the later tile
        return all([rule_first.overlaps(one), rule_second.overlaps(other), rule_first.reaches(one),
                    rule_first.reaches(other), rule_second.reaches(one), rule_second.reaches(other)])

    def test_the_limit_is_where_a_pair_stops_being_counted_by_both_tiles(self):
        first = Stand("A", 214, 327)
        for read_length in (100, 150, 151, 250, 300):
            counted = not_counted = 0
            for gap in range(-30, 260):
                second = Stand("B", first.ends + gap + 1, first.ends + gap + 1 + 109)
                expected = self.counted_by_both(first, second, read_length, 0.9)
                with self.subTest(read_length=read_length, gap=gap):
                    self.assertEqual(TileDistance("j", first, second, read_length, 0.9).too_close, expected)
                counted += expected
                not_counted += not expected
            self.assertTrue(counted > 0 and not_counted > 0, "the scan must cross the limit")

    def test_the_limit_of_the_ticket_text_was_one_too_many(self):
        """At read length minus minimum minus 1 no pair can be counted by both tiles; at minus 2 one can."""
        first = Stand("A", 214, 327)
        second_at = lambda gap: Stand("B", first.ends + gap + 1, first.ends + gap + 1 + 109)
        minimum = second_at(0).min_map(0.9)
        self.assertTrue(self.counted_by_both(first, second_at(150 - minimum - 2), 150, 0.9))
        self.assertFalse(self.counted_by_both(first, second_at(150 - minimum - 1), 150, 0.9))


class RuleTests(unittest.TestCase):
    def check(self, gap, read_length=151, number="12"):
        earlier = Tile("1", 2, 13)                                   # CDS 4 to 39
        later = Stand(number, earlier.ends + gap + 1, earlier.ends + gap + 1 + 50)
        return TILE_DISTANCE_RULES.check(TileDistance("97", earlier, later, read_length, 0.9))

    def test_tiles_far_apart_give_nothing(self):
        verdict = self.check(gap=1077)
        self.assertEqual((verdict.names, verdict.warnings, verdict.problems, verdict.blocked), ([], [], [], False))

    def test_tiles_that_touch_give_one_warning_that_names_the_tiles_and_the_numbers(self):
        verdict = self.check(gap=0)
        self.assertEqual(verdict.names, ["tiles_close"])
        self.assertEqual(len(verdict.warnings), 1)
        message = verdict.warnings[0]
        for text in ("job 97", "only 0 bases of the gene lie between tile 1 and tile 12", "104 or fewer",
                     "151-base reads", "minimum mapped length 45 for tile 12", "adds to the depth of both samples",
                     "where they lie on the gene"):
            self.assertIn(text, message)

    def test_it_is_a_warning_and_never_stops_anything(self):
        verdict = self.check(gap=0)
        self.assertEqual((verdict.problems, verdict.blocked), ([], False))

    def test_overlapping_tiles_have_a_message_of_their_own(self):
        verdict = self.check(gap=-12)
        self.assertEqual(verdict.names, ["tiles_overlap"])
        self.assertIn("tile 1 and tile 12 overlap by 12 bases", verdict.warnings[0])

    def test_a_gap_of_the_limit_warns_and_one_more_does_not(self):
        limit = 151 - 45 - 2
        self.assertEqual(self.check(gap=limit).names, ["tiles_close"])
        self.assertEqual(self.check(gap=limit + 1).names, [])

    def test_the_tiles_are_named_in_the_order_they_lie_and_not_by_number(self):
        earlier, later = Stand("9", 4, 39), Stand("2", 40, 90)
        message = TILE_DISTANCE_RULES.check(TileDistance("97", earlier, later, 151, 0.9)).warnings[0]
        self.assertIn("between tile 9 and tile 2", message)
        self.assertIn("minimum mapped length 45 for tile 2", message)


class LongestReadTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)

    def write(self, lengths, name="a.fastq.gz"):
        path = os.path.join(self.directory.name, name)
        with gzip.open(path, "wt") as handle:
            for number, length in enumerate(lengths):
                handle.write(f"@r{number}\n{'A' * length}\n+\n{'I' * length}\n")
        return path

    def test_the_longest_of_the_reads_is_given(self):
        self.assertEqual(longest_read(self.write([50, 151, 80])), 151)

    def test_reads_of_one_length_give_that_length(self):
        self.assertEqual(longest_read(self.write([151] * 20)), 151)

    def test_only_the_first_reads_are_looked_at(self):
        path = self.write([50, 60, 70, 300])
        self.assertEqual(longest_read(path, records=3), 70)
        self.assertEqual(longest_read(path, records=4), 300)

    def test_by_default_the_first_thousand_reads_are_looked_at(self):
        self.assertEqual(longest_read(self.write([100] * 999 + [200] + [300])), 200)
        self.assertEqual(longest_read(self.write([100] * 1000 + [300], name="b.fastq.gz")), 100)

    def test_a_file_with_no_reads_gives_none(self):
        self.assertIsNone(longest_read(self.write([])))

    def test_a_file_that_is_not_there_gives_none(self):
        self.assertIsNone(longest_read(os.path.join(self.directory.name, "missing.fastq.gz")))

    def test_a_file_that_is_not_gzip_gives_none(self):
        path = os.path.join(self.directory.name, "plain.fastq.gz")
        with open(path, "w") as handle:
            handle.write("@r\nACGT\n+\nIIII\n")
        self.assertIsNone(longest_read(path))

    def test_a_file_that_breaks_gives_the_longest_of_what_was_read(self):
        path = self.write([50] * 2000)
        with open(path, "rb") as handle:
            data = handle.read()
        with open(path, "wb") as handle:
            handle.write(data[:len(data) // 2])
        self.assertEqual(longest_read(path), 50)


class CheckerTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.folder = self.directory.name
        self.sheet = SheetReader().parse(CLOSE, "sheet.csv")

    def write(self, shared, r1, r2=None):
        for mate, lengths in ((1, r1), (2, r1 if r2 is None else r2)):
            with gzip.open(os.path.join(self.folder, f"{shared}_S{shared}_R{mate}_001.fastq.gz"), "wt") as handle:
                for number, length in enumerate(lengths):
                    handle.write(f"@r{number}\n{'A' * length}\n+\n{'I' * length}\n")

    def warnings(self, sheet=None, **keywords):
        return V.TileGeometryChecker(**keywords).check(sheet or self.sheet, self.folder)

    def test_a_job_with_tiles_that_touch_is_warned_about_and_a_job_far_apart_is_not(self):
        self.write("97", [151] * 5)
        self.write("98", [151] * 5)
        warnings = self.warnings()
        self.assertEqual(len(warnings), 1)
        self.assertIn("job 97: only 0 bases of the gene lie between tile 1 and tile 12", warnings[0])

    def test_the_read_length_is_the_longest_of_the_first_reads_of_both_files(self):
        self.write("97", [40, 60], [72, 50])
        self.write("98", [100])
        self.assertIn("(72-base reads", self.warnings()[0])

    def test_the_read_length_is_taken_from_each_job_and_not_from_the_first_job(self):
        sheet = SheetReader().parse(OVERLAPPING.replace("2,2,2", "2,2,2"), "sheet.csv")
        self.write("97", [30] * 3)
        self.write("98", [151] * 3)
        warnings = self.warnings(sheet)
        self.assertEqual(len(warnings), 1)
        self.assertIn("(30-base reads", warnings[0])

    def test_a_short_read_length_means_no_warning_for_tiles_that_touch(self):
        self.write("97", [40] * 3)
        self.write("98", [40] * 3)
        self.assertEqual(self.warnings(), [])

    def test_a_given_read_length_is_used_and_the_files_are_not_read(self):
        def fail(path, records):
            raise AssertionError("the files must not be read when the read length is given")
        warnings = V.TileGeometryChecker(read_length=151, measure=fail).check(self.sheet, self.folder)
        self.assertEqual(len(warnings), 1)
        self.assertIn("(151-base reads", warnings[0])

    def test_a_given_read_length_that_is_short_gives_no_warning(self):
        self.assertEqual(self.warnings(read_length=30), [])

    def test_files_that_cannot_be_read_give_a_warning_that_says_so_and_the_other_jobs_are_still_checked(self):
        self.write("98", [151] * 3)
        for mate in (1, 2):
            with open(os.path.join(self.folder, f"97_S97_R{mate}_001.fastq.gz"), "w") as handle:
                handle.write("not gzip")
        warnings = self.warnings()
        self.assertEqual(len(warnings), 1)
        self.assertIn("job 97: the read length could not be taken from the first reads of its files", warnings[0])
        self.assertIn("--read-length", warnings[0])

    def test_overlapping_tiles_are_warned_about_as_overlapping(self):
        sheet = SheetReader().parse(OVERLAPPING, "sheet.csv")
        warnings = self.warnings(sheet, read_length=151)
        self.assertEqual(len(warnings), 1)
        self.assertIn("overlap by 12 bases", warnings[0])

    def test_the_minimum_coverage_of_the_sheet_is_used(self):
        loose = replace(self.sheet, min_cover=0.2)       # tile 12 (50 bases): a minimum of 10
        self.assertIn("minimum mapped length 10 for tile 12", self.warnings(loose, read_length=151)[0])
        self.assertIn("minimum mapped length 45 for tile 12", self.warnings(read_length=151)[0])

    def test_every_pair_of_tiles_of_a_job_with_more_than_two_is_looked_at(self):
        sheet = replace(self.sheet, groups=[IndexGroup("97", ("193", "98"))])           # tiles 1, 12 and 2
        warnings = self.warnings(sheet, read_length=151)
        self.assertEqual(len(warnings), 3)

    def test_a_sheet_with_no_group_gives_nothing(self):
        self.assertEqual(self.warnings(replace(self.sheet, groups=[]), read_length=151), [])


class RunTests(CliTestCase):
    def close_sheet(self, text=CLOSE):
        path = os.path.join(self.root, "close_sheet.csv")
        self.touch(path, text)
        return path

    def test_a_job_with_tiles_that_touch_is_warned_about_and_the_run_goes_on(self):
        code, out, err = self.run_command("--tile-rule", "strict", "--ambiguous", "both", sheet=self.close_sheet())
        self.assertEqual((code, err), (0, ""))
        self.assertIn("warning: job 97: only 0 bases of the gene lie between tile 1 and tile 12", out)
        self.assertIn("(72-base reads, minimum mapped length 45 for tile 12)", out)
        self.assertIn("run complete: 2 job(s) run now", out)
        self.assertNotIn("warning: job 98", out)

    def test_the_warning_comes_in_a_dry_run_and_nothing_is_written(self):
        code, out, _ = self.run_command("--tile-rule", "strict", "--ambiguous", "both", "--dry-run",
                                        sheet=self.close_sheet())
        self.assertEqual(code, 0)
        self.assertIn("warning: job 97", out)
        self.assertFalse(os.path.exists(self.out))

    def test_tiles_far_apart_give_no_warning(self):
        _, out, _ = self.run_command("--tile-rule", "overlap")
        self.assertNotIn("only", out.split("run complete")[0].split("minimum")[-1])
        self.assertNotIn("warning: job", out)

    def test_the_default_rule_gives_no_warning_because_it_never_writes_a_pair_twice(self):
        _, out, _ = self.run_command(sheet=self.close_sheet())
        self.assertNotIn("warning: job", out)

    def test_the_policy_drop_gives_no_warning(self):
        _, out, _ = self.run_command("--tile-rule", "strict", "--ambiguous", "drop", sheet=self.close_sheet())
        self.assertNotIn("warning: job", out)

    def test_the_lies_in_rule_gives_no_warning_even_when_both_is_asked_for(self):
        _, out, _ = self.run_command("--tile-rule", "lies-in", "--ambiguous", "both", sheet=self.close_sheet())
        self.assertNotIn("warning: job", out)

    def test_the_strict_rule_warns_only_when_it_is_asked_to_write_a_pair_to_both(self):
        _, out, _ = self.run_command("--tile-rule", "strict", sheet=self.close_sheet())
        self.assertNotIn("warning: job", out)
        self.reset_output()
        _, out, _ = self.run_command("--tile-rule", "strict", "--ambiguous", "both", sheet=self.close_sheet())
        self.assertIn("warning: job 97", out)

    def test_the_read_length_can_be_given(self):
        _, out, _ = self.run_command("--tile-rule", "strict", "--ambiguous", "both", "--read-length", "151", "--dry-run",
                                     sheet=self.close_sheet())
        self.assertIn("(151-base reads", out)

    def test_a_short_read_length_gives_no_warning(self):
        _, out, _ = self.run_command("--tile-rule", "overlap", "--read-length", "30", "--dry-run", sheet=self.close_sheet())
        self.assertNotIn("warning: job", out)

    def test_a_read_length_that_is_not_a_whole_number_of_at_least_1_is_refused(self):
        for value in ("0", "-5", "abc", "1.5"):
            with self.subTest(value=value):
                with contextlib.redirect_stderr(io.StringIO()) as err:
                    with self.assertRaises(SystemExit) as caught:
                        CLI.DemuxLauncher().build_parser().parse_args(self.command("--read-length=" + value))
                self.assertEqual(caught.exception.code, 2)
                self.assertIn("is not a whole number of at least 1", err.getvalue())

    def test_the_parser_gives_the_read_length_as_a_number_and_none_when_it_is_not_given(self):
        parser = CLI.DemuxLauncher().build_parser()
        self.assertIsNone(parser.parse_args(self.command()).read_length)
        self.assertEqual(parser.parse_args(self.command("--read-length", "151")).read_length, 151)

    def test_the_help_describes_the_option(self):
        text = " ".join(CLI.DemuxLauncher().build_parser().format_help().split())
        self.assertIn("--read-length READ_LENGTH", text)
        self.assertIn("the longest of the first 1,000 reads of the files of each group", text)


if __name__ == "__main__":
    unittest.main()