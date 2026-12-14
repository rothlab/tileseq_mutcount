# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for ticket 1.8: what tileseq_demux does with the FASTQ files of the raw folder that its jobs do not read.

The rule, as the code has it: every file that ends in .fastq.gz and is not the R1 or R2 file of a shared sample gets a
link in the output folder. The sheet is not asked. So the files of samples that the sheet does not list, files with no
sample ID in their name, and the other reads of a shared sample (I1, R3) are linked, and the validator says nothing about
them. tileseq_mut, which reads the samples of its own sheet, then has no use for the links it has no sample for. The tests of
test_demux_output cover files of samples that are in the sheet, Undetermined_*, and names that are not FASTQ at all; these
cover the rest.

Run with:  python -m pytest tests/test_demux_unlisted_fastq.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import os
import shutil
import tempfile
import unittest

from TileSeqDemux import output as O
from TileSeqDemux.sheet import SheetReader
from TileSeqDemux.validation import FastqFolderChecker
from test_demux_sheet import make_sheet

POOLED = ["97_S97_R1_001.fastq.gz", "97_S97_R2_001.fastq.gz", "98_S98_R1_001.fastq.gz", "98_S98_R2_001.fastq.gz"]
UNLISTED = ["150_S150_R1_001.fastq.gz", "150_S150_R2_001.fastq.gz"]            # a sample that the sheet does not list


class PlanTests(unittest.TestCase):
    def setUp(self):
        self.sheet = SheetReader().parse(make_sheet())

    def plan(self, extra):
        return O.OutputPlan.build(self.sheet, "/data/raw", POOLED + extra)

    def link_names(self, extra):
        return [entry.name for entry in self.plan(extra).links]

    def test_the_sheet_does_not_list_sample_150_but_the_plan_links_its_files_all_the_same(self):
        self.assertNotIn("150", self.sheet.samples)
        self.assertEqual(self.link_names(UNLISTED), UNLISTED)

    def test_the_files_of_an_unlisted_sample_do_not_change_what_the_jobs_read_or_write(self):
        with_extra, without = self.plan(UNLISTED), self.plan([])
        self.assertEqual((with_extra.jobs, with_extra.raw_pairs), (without.jobs, without.raw_pairs))
        self.assertEqual([entry.name for entry in with_extra.tile_entries],
                         [entry.name for entry in without.tile_entries])

    def test_a_fastq_file_with_no_sample_id_in_its_name_is_linked(self):
        self.assertEqual(self.link_names(["reads.fastq.gz"]), ["reads.fastq.gz"])

    def test_the_index_and_other_read_files_of_a_shared_sample_are_linked_and_not_pooled(self):
        extra = ["97_S97_I1_001.fastq.gz", "97_S97_R3_001.fastq.gz"]
        plan = self.plan(extra)
        self.assertEqual([entry.name for entry in plan.links], extra)
        self.assertEqual(plan.raw_pairs["97"], ("97_S97_R1_001.fastq.gz", "97_S97_R2_001.fastq.gz"))

    def test_links_are_listed_in_the_order_of_their_names_whatever_the_order_of_the_folder(self):
        names = ["Undetermined_S0_R1_001.fastq.gz", "150_S150_R2_001.fastq.gz", "150_S150_R1_001.fastq.gz"]
        self.assertEqual(self.link_names(names), sorted(names))

    def test_a_raw_file_with_the_name_of_an_output_is_an_error_and_not_a_silent_overwrite(self):
        with self.assertRaises(O.PlanError) as caught:
            self.plan(["193_S193_R1_001.fastq.gz"])
        self.assertIn("written twice", str(caught.exception))
        self.assertIn("193_S193_R1_001.fastq.gz", str(caught.exception))

    def test_the_dry_run_counts_the_links_of_unlisted_files_with_the_others(self):
        extra = UNLISTED + ["reads.fastq.gz", "Undetermined_S0_R1_001.fastq.gz"]
        shown = "links to raw files (unshared samples and other FASTQ files): "
        self.assertIn(shown + "4", self.plan(extra).describe())
        self.assertIn(shown + "0", self.plan([]).describe())

    def test_a_name_that_only_looks_like_a_fastq_file_is_not_linked(self):
        lookalikes = ["150_S150_R1_001.fastq", "150_S150_R1_001.fastq.gz.tmp", "150_S150_R1_001.fq.gz"]
        self.assertEqual(self.link_names(lookalikes), [])


class FolderCheckTests(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="unlisted_")
        self.addCleanup(shutil.rmtree, self.root, True)
        self.sheet = SheetReader().parse(make_sheet())

    def touch(self, *names):
        for name in names:
            open(os.path.join(self.root, name), "w").close()

    def test_the_validator_says_nothing_about_files_of_samples_that_the_sheet_does_not_list(self):
        self.touch(*POOLED, *UNLISTED, "reads.fastq.gz", "Undetermined_S0_R1_001.fastq.gz")
        self.assertEqual(FastqFolderChecker().check(self.sheet, self.root), [])

    def test_a_second_r1_file_of_a_shared_sample_is_still_refused(self):
        self.touch(*POOLED, "97_S97_R1_002.fastq.gz")
        problems = FastqFolderChecker().check(self.sheet, self.root)
        self.assertEqual(len(problems), 1)
        self.assertIn("shared sample 97: expected one R1 file", problems[0])

    def test_a_fastq_file_of_a_unique_sample_is_refused_because_the_output_would_collide(self):
        self.touch(*POOLED, "193_S193_R1_001.fastq.gz")
        problems = FastqFolderChecker().check(self.sheet, self.root)
        self.assertEqual(len(problems), 1)
        self.assertIn("unique sample 193 already has files", problems[0])


if __name__ == "__main__":
    unittest.main()
