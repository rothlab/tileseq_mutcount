"""Tests that tileseq_demux does not depend on the conditions of the samples of an index group (ticket 2.8).

The pairs are the ones the parameter sheet defines (decided in 1.0): the Index Samples section lists each shared sample with
its unique sample, and the sample table gives each of them its tile, condition, time point and replicate. It was always the
assumption that the conditions do not matter. The plate has both kinds of groups: of its 96 index groups, 42 have two samples
of one condition and 54 have two different conditions (Trypsin with Elastase, NonSelect with NegControl, WT with NonSelect,
...). The sheet reader carries each sample's condition, time point and replicate, and nothing else uses them: a group is made
by the index section alone, and the one rule about its samples is that their tiles differ. These tests confirm it. The pool
of test_demux_bowtie2 is read and demultiplexed with the shared and the unique sample of every group given different
conditions, time points and replicates, and it must come out exactly as with one condition for all.
"""
import os
import re
import sys
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import test_demux_bowtie2 as T  # noqa: E402
from TileSeqDemux.sheet import SheetError, SheetReader  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SHARED_FIELDS, UNIQUE_FIELDS = ("WT", "1", "1"), ("Trypsin", "3", "2")


def with_different_conditions(text):
    """The sheet with the shared samples given one condition, time point and replicate and the unique samples another."""
    matches = (re.match(r"^(\d+),(\d+),,,\s*$", line) for line in text.splitlines())
    index_rows = [match.groups() for match in matches if match]
    shared = {row[0] for row in index_rows}
    unique = {row[1] for row in index_rows}
    lines = []
    for line in text.splitlines(keepends=True):
        match = re.match(r"^(\d+),(\d+),QC,1,1(\s*)$", line)
        if match and match.group(1) in shared | unique:
            fields = SHARED_FIELDS if match.group(1) in shared else UNIQUE_FIELDS
            line = "%s,%s,%s,%s,%s%s" % (match.group(1), match.group(2), fields[0], fields[1], fields[2], match.group(3))
        lines.append(line)
    return "".join(lines)


MIXED_TEXT = with_different_conditions(T.SHEET_TEXT)


class SheetReaderTests(unittest.TestCase):
    def setUp(self):
        self.plain = SheetReader().parse(T.SHEET_TEXT, "one condition")
        self.mixed = SheetReader().parse(MIXED_TEXT, "different conditions")

    def test_the_two_sheets_differ_in_the_conditions_of_every_group(self):
        self.assertNotEqual(MIXED_TEXT, T.SHEET_TEXT)
        for group in self.mixed.groups:
            fields = [(self.mixed.samples[member].condition, self.mixed.samples[member].timepoint,
                       self.mixed.samples[member].replicate) for member in group.members]
            self.assertEqual(len(set(fields)), len(group.members), group)
        for group in self.plain.groups:
            self.assertEqual(len({self.plain.samples[member].condition for member in group.members}), 1)

    def test_every_sample_keeps_its_own_condition_time_point_and_replicate(self):
        for sample_id in self.mixed.shared_ids:
            sample = self.mixed.samples[sample_id]
            self.assertEqual((sample.condition, sample.timepoint, sample.replicate), SHARED_FIELDS)
        for sample_id in self.mixed.unique_ids:
            sample = self.mixed.samples[sample_id]
            self.assertEqual((sample.condition, sample.timepoint, sample.replicate), UNIQUE_FIELDS)

    def test_the_groups_and_the_tiles_are_the_same_whatever_the_conditions(self):
        self.assertEqual([(group.shared, group.unique) for group in self.mixed.groups],
                         [(group.shared, group.unique) for group in self.plain.groups])
        self.assertEqual((self.mixed.shared_ids, self.mixed.unique_ids), (self.plain.shared_ids, self.plain.unique_ids))
        self.assertEqual({member: self.mixed.tile_of(member).number for member in self.mixed.samples},
                         {member: self.plain.tile_of(member).number for member in self.plain.samples})
        self.assertEqual(self.mixed.needs_demultiplexing, self.plain.needs_demultiplexing)

    def test_groups_that_cross_conditions_in_every_direction_are_accepted(self):
        text = T.SHEET_TEXT
        for first, second in (("WT", "NonSelect"), ("Trypsin", "Elastase"), ("Elastase", "Trypsin"),
                              ("NegControl", "NonSelect"), ("NonSelect", "NegControl"), ("Trypsin", "Trypsin")):
            changed = text.replace("97,1,QC,1,1", "97,1,%s,1,1" % first).replace("193,12,QC,1,1", "193,12,%s,2,1" % second)
            sheet = SheetReader().parse(changed, "%s + %s" % (first, second))
            self.assertEqual([(group.shared, group.unique) for group in sheet.groups][0], ("97", ("193",)))

    def test_which_sample_carries_which_condition_makes_no_difference(self):
        other = {"WT,1,1": "Trypsin,3,2", "Trypsin,3,2": "WT,1,1"}
        swapped = re.sub(r"^(\d+),(\d+),(WT,1,1|Trypsin,3,2)(\s*)$",
                         lambda m: "%s,%s,%s%s" % (m.group(1), m.group(2), other[m.group(3)], m.group(4)),
                         MIXED_TEXT, flags=re.M)
        self.assertNotEqual(swapped, MIXED_TEXT)
        sheet = SheetReader().parse(swapped, "conditions swapped")
        self.assertEqual([(group.shared, group.unique) for group in sheet.groups],
                         [(group.shared, group.unique) for group in self.mixed.groups])
        self.assertEqual({member: sheet.tile_of(member).number for member in sheet.samples},
                         {member: self.mixed.tile_of(member).number for member in self.mixed.samples})
        for sample_id in sheet.shared_ids:
            self.assertEqual(sheet.samples[sample_id].condition, "Trypsin")

    def test_a_group_on_one_tile_is_still_refused_whatever_the_conditions(self):
        changed = MIXED_TEXT.replace("193,12,Trypsin,3,2", "193,1,Trypsin,3,2")
        self.assertNotEqual(changed, MIXED_TEXT)
        with self.assertRaises(SheetError) as caught:
            SheetReader().parse(changed, "same tile")
        self.assertIn("tiles in one index must differ", str(caught.exception))

    def test_only_the_sheet_reader_uses_the_conditions(self):
        """A group is made by the index section and routed by tile; nothing else may use a sample's condition, time point
        or replicate. If a module has to, this test is where to decide it, in the open."""
        package = os.path.join(ROOT, "TileSeqDemux")
        users = []
        for name in sorted(os.listdir(package)):
            if name.endswith(".py") and name != "sheet.py":
                with open(os.path.join(package, name)) as handle:
                    if re.search(r"\.(condition|timepoint|replicate)\b", handle.read()):
                        users.append(name)
        self.assertEqual(users, [])


@unittest.skipUnless(T.BOWTIE2 and T.BOWTIE2_BUILD, "bowtie2 and bowtie2-build are not on the PATH")
class RealRunWithDifferentConditionsStrictTests(T.RealBowtie2Tests):
    """Every check of the strict run of test_demux_bowtie2, on a sheet whose groups mix conditions."""

    @classmethod
    def setUpClass(cls):
        with mock.patch.object(T, "SHEET_TEXT", MIXED_TEXT):
            super().setUpClass()


@unittest.skipUnless(T.BOWTIE2 and T.BOWTIE2_BUILD, "bowtie2 and bowtie2-build are not on the PATH")
class RealRunWithDifferentConditionsLiesInTests(T.RealBowtie2LiesInTests):
    """Every check of the default run (lies-in) of test_demux_bowtie2, on a sheet whose groups mix conditions."""

    @classmethod
    def setUpClass(cls):
        with mock.patch.object(T, "SHEET_TEXT", MIXED_TEXT):
            super().setUpClass()


if __name__ == "__main__":
    unittest.main()