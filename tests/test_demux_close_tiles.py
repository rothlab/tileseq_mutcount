# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for what happens to a job whose two tiles lie so close that one pair can be counted by tileseq_mut for both of them
(ticket 3.3b): with the overlap rule the job uses lies-in instead, whatever the policy, and the change is recorded. The
overlap rule would write nearly every pair of such a job to both tiles (98% in job 102 of the plate, whose tiles 6 and 7
touch). The other rules are not changed; with strict and the policy both the jobs only get a warning.

The change is printed as a notice, written to the log, recorded in the job's record and in the run record and the header of
the manifest, and it is part of the fingerprint of the job, so that a resume does not mix the two. The tiles are compared
by where they lie on the gene and not by their numbers.

Run with:  python -m pytest tests/test_demux_close_tiles.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import gzip
import json
import os
import tempfile
import unittest
from dataclasses import replace
from unittest import mock

from TileSeqDemux import jobs as J
from TileSeqDemux import output as O
from TileSeqDemux import validation as V
from TileSeqDemux.sheet import SheetReader, Tile, TileDistance, switch_notice
from test_demux_cli import CliTestCase
from test_demux_jobs import RunTestCase, failing_for
from test_demux_tile_distance import CLOSE, OVERLAPPING, Stand


class SwitchNoticeTests(unittest.TestCase):
    def notice(self, gap, read_length=72, earlier=None, later=None):
        earlier = earlier or Tile("1", 2, 13)                       # CDS 4 to 39
        later = later or Stand("12", earlier.ends + gap + 1, earlier.ends + gap + 1 + 50)
        return switch_notice(TileDistance("97", earlier, later, read_length, 0.9))

    def test_it_names_the_job_the_tiles_the_gap_and_the_numbers(self):
        text = self.notice(0)
        for part in ("job 97: only 0 bases of the gene lie between tile 1 and tile 12",
                     "so this job uses lies-in and not overlap", "when the gap is 25 bases or less", "72-base reads",
                     "minimum mapped length 45 for tile 12"):
            self.assertIn(part, text)

    def test_overlapping_tiles_have_their_own_wording(self):
        text = self.notice(-12)
        self.assertIn("tile 1 and tile 12 overlap by 12 bases, so this job uses lies-in and not overlap", text)
        self.assertNotIn("only", text)

    def test_the_tiles_are_named_in_the_order_they_lie_and_not_by_number(self):
        text = switch_notice(TileDistance("97", Stand("9", 4, 39), Stand("2", 40, 90), 151, 0.9))
        self.assertIn("between tile 9 and tile 2", text)

    def test_it_says_that_the_tiles_are_compared_by_where_they_lie(self):
        self.assertIn("compared by where they lie on the gene", self.notice(0))


class CloseJobsTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.folder = self.directory.name
        self.sheet = SheetReader().parse(CLOSE, "sheet.csv")

    def write(self, shared, lengths):
        for mate in (1, 2):
            with gzip.open(os.path.join(self.folder, f"{shared}_S{shared}_R{mate}_001.fastq.gz"), "wt") as handle:
                for number, length in enumerate(lengths):
                    handle.write(f"@r{number}\n{'A' * length}\n+\n{'I' * length}\n")

    def close_jobs(self, sheet=None, **keywords):
        return V.TileGeometryChecker(**keywords).close_jobs(sheet or self.sheet, self.folder)

    def test_the_job_with_tiles_that_touch_is_found_and_the_far_job_is_not(self):
        self.write("97", [151] * 3)
        self.write("98", [151] * 3)
        close, warnings = self.close_jobs()
        self.assertEqual((list(close), warnings), (["97"], []))
        self.assertTrue(close["97"][0].too_close)

    def test_the_distance_carries_the_numbers_that_the_notice_needs(self):
        self.write("97", [72] * 3)
        self.write("98", [72] * 3)
        distance = self.close_jobs()[0]["97"][0]
        self.assertEqual((distance.gap, distance.read_length, distance.minimum, distance.limit), (0, 72, 45, 25))

    def test_a_job_whose_read_length_cannot_be_taken_is_left_as_asked_with_a_warning(self):
        self.write("98", [151] * 3)
        for mate in (1, 2):
            with open(os.path.join(self.folder, f"97_S97_R{mate}_001.fastq.gz"), "w") as handle:
                handle.write("not gzip")
        close, warnings = self.close_jobs()
        self.assertEqual(list(close), [])
        self.assertEqual(len(warnings), 1)
        self.assertIn("job 97: the read length could not be taken", warnings[0])

    def test_a_given_read_length_is_used_and_the_files_are_not_read(self):
        def fail(path, records):
            raise AssertionError("the files must not be read when the read length is given")
        close, _ = self.close_jobs(read_length=151, measure=fail)
        self.assertEqual(list(close), ["97"])

    def test_a_short_read_length_means_no_job_is_too_close(self):
        self.assertEqual(self.close_jobs(read_length=30)[0], {})

    def test_every_close_pair_of_a_job_with_more_than_two_tiles_is_listed(self):
        from TileSeqDemux.sheet import IndexGroup
        sheet = replace(self.sheet, groups=[IndexGroup("97", ("193", "98"))])             # tiles 1, 12 and 2
        close, _ = self.close_jobs(sheet, read_length=151)
        self.assertEqual(len(close["97"]), 3)

    def test_overlapping_tiles_are_found_too(self):
        sheet = SheetReader().parse(OVERLAPPING, "sheet.csv")
        close, _ = self.close_jobs(sheet, read_length=151)
        self.assertEqual(list(close), ["97"])
        self.assertLess(close["97"][0].gap, 0)

    def test_the_distances_give_none_for_a_job_that_cannot_be_read(self):
        self.write("98", [151] * 3)
        pairs = list(V.TileGeometryChecker().distances(self.sheet, self.folder))
        self.assertEqual(pairs[0][0], "97")
        self.assertIsNone(pairs[0][1])


class FingerprintTests(RunTestCase):
    INPUTS = {"R1": ["a_R1.fastq.gz", 100], "R2": ["a_R2.fastq.gz", 200]}

    def fingerprint(self, settings, **keywords):
        return J.job_fingerprint(self.sheet, self.sheet.groups[0], self.INPUTS, settings, "bowtie2 2.5.1", **keywords)

    def test_the_rule_of_the_job_is_in_the_fingerprint_and_not_the_one_asked_for(self):
        overlap = J.RunSettings(tile_rule="overlap")
        self.assertEqual(self.fingerprint(overlap)["components"]["tile_rule"], "overlap")
        self.assertEqual(self.fingerprint(overlap, tile_rule="lies-in")["components"]["tile_rule"], "lies-in")

    def test_a_job_that_changed_rule_has_another_digest(self):
        overlap = J.RunSettings(tile_rule="overlap")
        self.assertNotEqual(self.fingerprint(overlap)["digest"], self.fingerprint(overlap, tile_rule="lies-in")["digest"])

    def test_a_job_that_uses_lies_in_has_the_digest_of_a_run_that_asked_for_lies_in(self):
        again = J.RunSettings(tile_rule="overlap", ambiguous="both")
        self.assertEqual(self.fingerprint(again, tile_rule="lies-in")["components"]["tile_rule"],
                         self.fingerprint(J.RunSettings(tile_rule="lies-in", ambiguous="both"))["components"]["tile_rule"])

    def test_no_rule_given_means_the_one_of_the_settings(self):
        self.assertEqual(self.fingerprint(J.RunSettings(tile_rule="strict"))["components"]["tile_rule"], "strict")


class Helpers(RunTestCase):
    """A manager on the sheet of the job tests, or on the same sheet with the tiles of job 97 right next to each other."""

    def close_sheet(self):
        return SheetReader().parse(CLOSE, "close_sheet.csv")

    def manager_with(self, sheet=None, **keywords):
        sheet = sheet or self.sheet
        plan = O.OutputPlan.build(sheet, self.raw, sorted(os.listdir(self.raw)))
        settings = keywords.pop("settings", None) or replace(self.settings, tile_rule="overlap")
        return J.DemuxJobManager(sheet, plan, O.OutputFolder(self.out, plan), self.raw, settings, **keywords)


class ManagerTests(Helpers):

    def test_with_the_overlap_rule_a_job_with_far_tiles_keeps_it(self):
        manager = self.manager_with()
        self.assertEqual(manager.close_jobs, {})
        self.assertEqual([manager.tile_rule_of(job) for job in ("97", "98")], ["overlap", "overlap"])

    def test_with_the_overlap_rule_a_job_with_close_tiles_uses_lies_in(self):
        manager = self.manager_with(self.close_sheet())
        self.assertEqual(list(manager.close_jobs), ["97"])
        self.assertEqual([manager.tile_rule_of(job) for job in ("97", "98")], ["lies-in", "overlap"])

    def test_the_policy_makes_no_difference(self):
        for ambiguous in ("both", "drop"):
            with self.subTest(ambiguous=ambiguous):
                settings = replace(self.settings, tile_rule="overlap", ambiguous=ambiguous)
                manager = self.manager_with(self.close_sheet(), settings=settings)
                self.assertEqual(manager.tile_rule_of("97"), "lies-in")

    def test_the_other_rules_are_left_as_asked_even_for_close_tiles(self):
        for rule in ("lies-in", "strict"):
            with self.subTest(rule=rule):
                manager = self.manager_with(self.close_sheet(), settings=replace(self.settings, tile_rule=rule))
                self.assertEqual((manager.close_jobs, manager.tile_rule_of("97")), ({}, rule))

    def test_the_read_length_of_the_settings_decides(self):
        short = self.manager_with(self.close_sheet(), settings=replace(self.settings, tile_rule="overlap", read_length=30))
        self.assertEqual(short.close_jobs, {})
        long = self.manager_with(self.close_sheet(), settings=replace(self.settings, tile_rule="overlap", read_length=151))
        self.assertEqual(list(long.close_jobs), ["97"])

    def test_jobs_that_are_given_are_used_and_the_files_are_not_looked_at(self):
        distance = TileDistance("98", Stand("2", 40, 147), Stand("11", 148, 250), 151, 0.9)
        manager = self.manager_with(close_jobs={"98": [distance]})
        self.assertEqual([manager.tile_rule_of(job) for job in ("97", "98")], ["overlap", "lies-in"])


class RunJobTests(Helpers):
    def run_close(self, rule="overlap", **settings):
        manager = self.manager_with(self.close_sheet(), settings=replace(self.settings, tile_rule=rule, **settings))
        with self.assertLogs(J.LOGGER_NAME, level="INFO") as logs:
            manager.run(O.RunMode.NEW)
        return manager, "\n".join(logs.output)

    def test_the_record_of_each_job_says_which_rule_it_used(self):
        manager, _ = self.run_close()
        self.assertEqual(manager.folder.read_job_record("97")["tile_rule"], "lies-in")
        self.assertEqual(manager.folder.read_job_record("98")["tile_rule"], "overlap")

    def test_only_the_job_that_changed_has_a_note_and_it_is_the_notice(self):
        manager, _ = self.run_close()
        self.assertIn("job 97: only 0 bases of the gene lie between tile 1 and tile 12, so this job uses lies-in and "
                      "not overlap", manager.folder.read_job_record("97")["tile_rule_note"])
        self.assertNotIn("tile_rule_note", manager.folder.read_job_record("98"))

    def test_the_fingerprint_in_the_record_has_the_rule_that_was_used(self):
        manager, _ = self.run_close()
        self.assertEqual(manager.folder.read_job_record("97")["fingerprint"]["components"]["tile_rule"], "lies-in")
        self.assertEqual(manager.folder.read_job_record("98")["fingerprint"]["components"]["tile_rule"], "overlap")

    def test_the_run_record_keeps_the_rule_that_was_asked_for_and_lists_the_jobs_that_changed(self):
        manager, _ = self.run_close()
        record = manager.folder.read_run_record()
        self.assertEqual(record["settings"]["tile_rule"], "overlap")
        self.assertEqual(record["jobs_using_lies_in"], ["97"])

    def test_the_log_has_a_warning_for_the_job_that_changed_and_not_for_the_other(self):
        _, text = self.run_close()
        self.assertIn("WARNING:tileseq_demux:job 97: only 0 bases of the gene lie between tile 1 and tile 12", text)
        self.assertNotIn("job 98: only", text)

    def test_nothing_is_recorded_when_no_job_changed(self):
        manager = self.manager_with(settings=replace(self.settings, tile_rule="overlap"))
        manager.run(O.RunMode.NEW)
        self.assertNotIn("jobs_using_lies_in", manager.folder.read_run_record())
        self.assertNotIn("tile_rule_note", manager.folder.read_job_record("97"))
        self.assertEqual(manager.folder.read_job_record("97")["tile_rule"], "overlap")

    def test_the_default_rule_is_recorded_as_it_is(self):
        manager, _ = self.run_close(rule="lies-in")
        self.assertEqual(manager.folder.read_job_record("97")["tile_rule"], "lies-in")
        self.assertNotIn("tile_rule_note", manager.folder.read_job_record("97"))
        self.assertNotIn("jobs_using_lies_in", manager.folder.read_run_record())

    def test_the_classifier_of_each_job_gets_the_rule_of_that_job(self):
        with mock.patch.object(J, "PairClassifier", wraps=J.PairClassifier) as spy:
            self.run_close()
        calls = spy.call_args_list                 # call[0] is the arguments and call[1] the keywords (.args: 3.8 or later)
        rules = {tuple(tile.number for tile in call[0][0]): call[1]["tile_rule"] for call in calls}
        self.assertEqual(rules, {("1", "12"): "lies-in", ("2", "11"): "overlap"})

    def test_the_job_that_changed_writes_no_pair_to_two_tiles(self):
        manager, _ = self.run_close()
        tally = manager.folder.read_job_record("97")["tally"]
        self.assertEqual(tally["shared"], {"1": 0, "12": 0})
        self.assertNotIn("ambiguous", tally["categories"])


class ResumeTests(Helpers):
    def failed_close_run(self, **settings):
        manager = self.manager_with(self.close_sheet(), settings=replace(self.settings, tile_rule="overlap", **settings),
                                    integrity_check=failing_for("98"))
        with self.assertRaises(J.JobFailed):
            manager.run(O.RunMode.NEW)

    def resume(self, **settings):
        manager = self.manager_with(self.close_sheet(), settings=replace(self.settings, tile_rule="overlap", **settings))
        return manager.run(O.RunMode.RESUME)

    def test_a_resume_with_the_same_settings_is_accepted(self):
        self.failed_close_run()
        self.assertEqual([item.job for item in self.resume().results], ["98"])

    def test_asking_for_the_read_length_that_the_files_have_changes_nothing(self):
        self.failed_close_run()
        self.assertEqual([item.job for item in self.resume(read_length=72).results], ["98"])

    def test_a_resume_that_would_change_the_rule_of_a_finished_job_is_refused(self):
        self.failed_close_run()
        with self.assertRaisesRegex(J.ResumeRefused, "tile_rule was .lies-in., now .overlap."):
            self.resume(read_length=30)


class RunTests(CliTestCase):
    def close_sheet(self, text=CLOSE):
        path = os.path.join(self.root, "close_sheet.csv")
        self.touch(path, text)
        return path

    def job_record(self, job):
        with open(os.path.join(self.out, "demux_logs", "jobs", job, "job.json")) as handle:
            return json.load(handle)

    def test_the_overlap_rule_gives_a_notice_for_the_job_with_close_tiles_and_the_run_goes_on(self):
        code, out, err = self.run_command("--tile-rule", "overlap", sheet=self.close_sheet())
        self.assertEqual((code, err), (0, ""))
        self.assertIn("notice: job 97: only 0 bases of the gene lie between tile 1 and tile 12, so this job uses lies-in "
                      "and not overlap", out)
        self.assertIn("72-base reads, minimum mapped length 45 for tile 12", out)
        self.assertIn("run complete: 2 job(s) run now", out)
        self.assertNotIn("warning: job", out)
        self.assertNotIn("job 98: only", out)

    def test_the_record_the_run_record_and_the_manifest_header_say_so(self):
        self.run_command("--tile-rule", "overlap", sheet=self.close_sheet())
        self.assertEqual((self.job_record("97")["tile_rule"], self.job_record("98")["tile_rule"]), ("lies-in", "overlap"))
        self.assertEqual(self.run_record()["jobs_using_lies_in"], ["97"])
        self.assertEqual(self.run_record()["settings"]["tile_rule"], "overlap")
        self.assertIn("the jobs 97 use lies-in instead, because their tiles lie too close", self.manifest_text())

    def test_the_log_file_has_the_warning(self):
        self.run_command("--tile-rule", "overlap", sheet=self.close_sheet())
        with open(os.path.join(self.out, "demux_logs", "demux.log")) as handle:
            self.assertIn("job 97: only 0 bases of the gene lie between tile 1 and tile 12", handle.read())

    def test_a_dry_run_gives_the_notice_and_writes_nothing(self):
        code, out, _ = self.run_command("--tile-rule", "overlap", "--dry-run", sheet=self.close_sheet())
        self.assertEqual(code, 0)
        self.assertIn("notice: job 97", out)
        self.assertFalse(os.path.exists(self.out))

    def test_the_policy_drop_does_not_stop_the_change(self):
        _, out, _ = self.run_command("--tile-rule", "overlap", "--ambiguous", "drop", "--dry-run",
                                     sheet=self.close_sheet())
        self.assertIn("notice: job 97", out)

    def test_tiles_far_apart_give_no_notice_and_the_header_is_as_it_was(self):
        _, out, _ = self.run_command("--tile-rule", "overlap")
        self.assertNotIn("notice:", out)
        self.assertNotIn("use lies-in instead", self.manifest_text())
        self.assertNotIn("jobs_using_lies_in", self.run_record())

    def test_the_other_rules_give_no_notice(self):
        for rule in ("lies-in", "strict"):
            with self.subTest(rule=rule):
                _, out, _ = self.run_command("--tile-rule", rule, "--dry-run", sheet=self.close_sheet())
                self.assertNotIn("notice:", out)

    def test_strict_with_both_still_only_warns(self):
        _, out, _ = self.run_command("--tile-rule", "strict", "--ambiguous", "both", "--dry-run", sheet=self.close_sheet())
        self.assertIn("warning: job 97: only 0 bases of the gene lie between tile 1 and tile 12", out)
        self.assertNotIn("notice:", out)

    def test_a_short_read_length_means_no_change(self):
        _, out, _ = self.run_command("--tile-rule", "overlap", "--read-length", "30", "--dry-run", sheet=self.close_sheet())
        self.assertNotIn("notice:", out)

    def test_a_given_read_length_is_the_one_in_the_notice(self):
        _, out, _ = self.run_command("--tile-rule", "overlap", "--read-length", "151", "--dry-run", sheet=self.close_sheet())
        self.assertIn("151-base reads", out)

    def test_files_that_cannot_be_read_give_a_warning_and_the_job_keeps_the_rule_asked_for(self):
        for mate in (1, 2):
            with open(os.path.join(self.raw, f"97_S97_R{mate}_001.fastq.gz"), "w") as handle:
                handle.write("not gzip")
        _, out, _ = self.run_command("--tile-rule", "overlap", "--dry-run", sheet=self.close_sheet())
        self.assertIn("warning: job 97: the read length could not be taken", out)
        self.assertNotIn("notice:", out)

    def test_overlapping_tiles_change_the_rule_too(self):
        _, out, _ = self.run_command("--tile-rule", "overlap", "--dry-run", sheet=self.close_sheet(OVERLAPPING))
        self.assertIn("notice: job 97: tile 1 and tile 12 overlap by 12 bases, so this job uses lies-in and not overlap",
                      out)


if __name__ == "__main__":
    unittest.main()