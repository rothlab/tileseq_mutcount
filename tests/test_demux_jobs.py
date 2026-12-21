# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for running the jobs of a run (slice D of ticket 1.4): a normal run, every way a job can fail and what is left behind,
resuming after a failure or a kill, the refusals when something changed since a job finished, and cancellation by a signal.
They use a stand-in for bowtie2 (standin_aligner.py), so nothing here needs the real tool.

Run with:  python -m pytest tests/test_demux_jobs.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import gzip
import hashlib
import logging
import os
import shutil
import signal
import tempfile
import threading
import time
import unittest
from dataclasses import replace
from unittest import mock

from TileSeqDemux import jobs as J
from TileSeqDemux import output as O
from TileSeqDemux import report as R
from TileSeqDemux.align import AlignerError, AlignmentFormatError
from TileSeqDemux.fastq import FastqFormatError
from TileSeqDemux.sheet import SheetReader
from standin_aligner import JOB_97_CASES, JOB_98_CASES, StandIn, write_fastq_pair
from test_demux_sheet import make_sheet

FILES_97 = ["97_S97_R1_001.fastq.gz", "97_S97_R2_001.fastq.gz", "193_S193_R1_001.fastq.gz", "193_S193_R2_001.fastq.gz"]
FILES_98 = ["98_S98_R1_001.fastq.gz", "98_S98_R2_001.fastq.gz", "194_S194_R1_001.fastq.gz", "194_S194_R2_001.fastq.gz"]


def failing_for(job_to_fail, error=None):
    """An integrity check that fails for one job."""
    def check(job, files, result):
        if job == job_to_fail:
            raise error or J.JobCheckError("the files are not right")
    return check


class RunTestCase(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.root = os.path.realpath(self.directory.name)
        self.tools = os.path.join(self.root, "tools")
        os.mkdir(self.tools)
        self.standin = StandIn(self.tools)
        self.raw = os.path.join(self.root, "raw")
        os.mkdir(self.raw)
        write_fastq_pair(self.raw, "97", JOB_97_CASES)
        write_fastq_pair(self.raw, "98", JOB_98_CASES)
        for name in ("99_S99_R1_001.fastq.gz", "99_S99_R2_001.fastq.gz", "Undetermined_S0_R1_001.fastq.gz",
                     "Undetermined_S0_R2_001.fastq.gz"):
            self.touch(os.path.join(self.raw, name))
        self.out = os.path.join(self.root, "demux")
        self.sheet = SheetReader().parse(make_sheet())
        self.settings = J.RunSettings(bowtie2=self.standin.bowtie2, bowtie2_build=self.standin.build)

    def tearDown(self):
        self.directory.cleanup()

    @staticmethod
    def touch(path, text=""):
        with open(path, "w") as handle:
            handle.write(text)

    def manager(self, sheet=None, settings=None, check=None, code_state=None):
        sheet = sheet or self.sheet
        plan = O.OutputPlan.build(sheet, self.raw, sorted(os.listdir(self.raw)))
        return J.DemuxJobManager(sheet, plan, O.OutputFolder(self.out, plan), self.raw, settings or self.settings, check,
                                 code_state=code_state)

    def run_new(self, **keywords):
        manager = self.manager(**keywords)
        return manager, manager.run(O.RunMode.NEW)

    def resume(self, **keywords):
        manager = self.manager(**keywords)
        return manager, manager.run(O.RunMode.RESUME)

    def finish(self, manager):
        manager.folder.write_report(O.MANIFEST_NAME, "manifest\n")
        manager.folder.finish()

    def path(self, name):
        return os.path.join(self.out, name)

    def reset_output(self):
        shutil.rmtree(self.out)

    @staticmethod
    def read_names(path):
        """The labels of the reads in a gzipped FASTQ, in order."""
        with gzip.open(path, "rt") as handle:
            return [line[1:].split("__")[0] for number, line in enumerate(handle) if number % 4 == 0]

    def names_in_out(self):
        return sorted(os.listdir(self.out))

    def tmp_files(self):
        return [name for name in self.names_in_out() if name.endswith(".tmp")]

    def failed_run(self, job="98", error=None):
        """A run in which `job` fails its integrity check, so the other job is complete and the folder is unfinished."""
        manager = self.manager(check=failing_for(job, error))
        with self.assertRaises(J.JobFailed):
            manager.run(O.RunMode.NEW)
        return manager


class NormalRunTests(RunTestCase):
    def test_every_job_completes_and_the_folder_is_ready_to_finish(self):
        manager, result = self.run_new()
        self.assertEqual([item.job for item in result.results], ["97", "98"])
        self.assertEqual(result.skipped, [])
        self.assertEqual(manager.folder.completed_jobs(), {"97", "98"})
        for name in FILES_97 + FILES_98:
            self.assertTrue(os.path.isfile(self.path(name)), name)
        self.assertEqual(self.tmp_files(), [])
        self.assertTrue(os.path.isfile(self.path(O.MARKER_NAME)))               # the marker goes when the run is finished

    def test_each_pair_goes_to_the_files_of_its_tile(self):
        self.run_new()
        self.assertEqual(self.read_names(self.path("97_S97_R1_001.fastq.gz")), ["t1a", "t1b", "t1c"])
        self.assertEqual(self.read_names(self.path("193_S193_R1_001.fastq.gz")), ["t12a", "t12b"])
        self.assertEqual(self.read_names(self.path("98_S98_R1_001.fastq.gz")), ["t2a", "t2b"])
        self.assertEqual(self.read_names(self.path("194_S194_R1_001.fastq.gz")), ["t11a", "t11b"])

    def test_both_mates_of_a_tile_hold_the_same_reads_in_the_same_order(self):
        self.run_new()
        for first, second in zip(FILES_97[::2] + FILES_98[::2], FILES_97[1::2] + FILES_98[1::2]):
            self.assertEqual(self.read_names(self.path(first)), self.read_names(self.path(second)))

    def test_pairs_that_fit_no_tile_are_written_nowhere(self):
        self.run_new()
        written = [name for file in FILES_97 for name in self.read_names(self.path(file))]
        for label in ("off", "u1", "u2", "u3"):
            self.assertNotIn(label, written)

    def test_the_counts_of_a_job(self):
        _, result = self.run_new()
        first = result.results[0]
        self.assertEqual(first.tally, {
            "pairs_in": 9, "assigned": 5, "unassigned": 4,
            "categories": {"assigned:1": 3, "assigned:12": 2, "both_unmapped": 1, "off_tile": 1, "r1_unmapped": 1, "r2_unmapped": 1},
            "written": {"1": 3, "12": 2}, "shared": {"1": 0, "12": 0}, "no_tile": 4, "off_tile_regions": {"6": 1}})
        self.assertEqual(first.aligned, (7, 7))
        self.assertEqual(result.results[1].tally["pairs_in"], 4)
        self.assertEqual(result.results[1].tally["unassigned"], 0)

    def test_the_record_of_a_job_has_its_counts_its_files_and_its_fingerprint(self):
        manager, _ = self.run_new()
        record = manager.folder.read_job_record("97")
        self.assertEqual((record["job"], record["status"], record["pairs_in"]), ("97", "complete", 9))
        self.assertEqual(record["aligned"], {"r1": 7, "r2": 7})
        self.assertEqual(sorted(record["files"]), sorted(FILES_97))
        self.assertEqual(record["files"]["97_S97_R1_001.fastq.gz"]["pairs"], 3)
        self.assertEqual(record["files"]["193_S193_R1_001.fastq.gz"]["pairs"], 2)
        self.assertEqual(len(record["fingerprint"]["digest"]), 64)
        self.assertEqual(record["bowtie2_logs"], ["bowtie2_R1.log", "bowtie2_R2.log"])
        for key in ("started", "finished", "wall_seconds", "cpu_seconds", "peak_rss_mb", "tally"):
            self.assertIn(key, record)

    def test_the_sizes_in_the_record_are_the_sizes_of_the_files(self):
        manager, _ = self.run_new()
        for job, names in (("97", FILES_97), ("98", FILES_98)):
            for name in names:
                self.assertEqual(manager.folder.read_job_record(job)["files"][name]["size"], os.path.getsize(self.path(name)))

    def test_the_files_hold_as_many_pairs_as_the_record_says(self):
        manager, _ = self.run_new()
        for name, info in manager.folder.read_job_record("97")["files"].items():
            self.assertEqual(len(self.read_names(self.path(name))), info["pairs"])

    def test_the_bowtie2_logs_are_kept_in_the_job_folder(self):
        manager, _ = self.run_new()
        for mate in (1, 2):
            with open(os.path.join(manager.folder.job_folder("97"), f"bowtie2_R{mate}.log")) as handle:
                self.assertIn("9 reads; of these:", handle.read())

    def test_the_index_is_built_once_for_all_the_jobs(self):
        manager, _ = self.run_new()
        self.assertEqual(len(self.standin.build_calls()), 1)
        self.assertTrue(os.path.isfile(os.path.join(manager.folder.logs, "ref", "gene.fasta")))

    def test_the_index_is_built_from_the_sheets_sequence(self):
        manager, _ = self.run_new()
        with open(os.path.join(manager.folder.logs, "ref", "gene.fasta")) as handle:
            self.assertEqual(handle.read(), f">gene\n{self.sheet.sequence}\n")

    def test_the_raw_files_are_never_changed(self):
        def digests():
            return {name: hashlib.sha256(open(os.path.join(self.raw, name), "rb").read()).hexdigest()
                    for name in sorted(os.listdir(self.raw))}
        before = digests()
        self.run_new()
        self.assertEqual(digests(), before)

    def test_the_log_file_tells_what_happened(self):
        manager, _ = self.run_new()
        with open(os.path.join(manager.folder.logs, "demux.log")) as handle:
            text = handle.read()
        self.assertIn("run new: 2 jobs, 2 to run, 0 already complete", text)
        self.assertIn("job 97: complete, 9 pairs, 5 assigned, 4 unassigned", text)
        self.assertIn("job 98: complete, 4 pairs, 4 assigned, 0 unassigned", text)

    def test_the_run_record_says_which_bowtie2_and_which_settings(self):
        manager, _ = self.run_new()
        record = manager.folder._read_json(manager.folder.run_record)
        self.assertEqual(record["bowtie2"], "bowtie2-align-s version 2.5.1-standin")
        self.assertEqual(record["settings"], {"threads": 1, "min_cover": 0.9, "ambiguous": "drop", "tile_rule": "lies-in",
                                              "both_strands": False, "off_tile": False})

    def test_a_progress_line_is_logged_at_the_check_interval(self):
        with mock.patch.object(J.DemuxJob, "CHECK_EVERY", 3):
            manager, _ = self.run_new()
        with open(os.path.join(manager.folder.logs, "demux.log")) as handle:
            text = handle.read()
        self.assertIn("job 97: 3 pairs so far", text)
        self.assertIn("job 97: 9 pairs so far", text)

    def test_finishing_the_run_gives_a_complete_folder_with_links(self):
        manager, _ = self.run_new()
        self.finish(manager)
        self.assertEqual(manager.folder.state, O.FolderState.COMPLETE)
        self.assertTrue(os.path.islink(self.path("99_S99_R1_001.fastq.gz")))
        self.assertFalse(os.path.exists(self.path(O.MARKER_NAME)))

    def test_the_settings_reach_bowtie2(self):
        self.run_new(settings=replace(self.settings, threads=3))
        self.assertTrue(all("-p 3" in call for call in self.standin.calls()))
        self.assertEqual(len(self.standin.calls()), 4)                       # two mates for each of two jobs

    def test_both_strands_reaches_bowtie2(self):
        self.run_new(settings=replace(self.settings, both_strands=True))
        self.assertFalse(any("--norc" in call or "--nofw" in call for call in self.standin.calls()))

    def test_a_lower_minimum_coverage_assigns_pairs_that_a_higher_one_does_not(self):
        write_fastq_pair(self.raw, "97", JOB_97_CASES + [("short", (4, 25), (4, 25))])
        _, strict = self.run_new()
        self.assertEqual(strict.results[0].tally["categories"].get("off_tile"), 2)
        self.reset_output()
        _, loose = self.run_new(settings=replace(self.settings, min_cover=0.5))
        self.assertEqual(loose.results[0].tally["categories"].get("assigned:1"), 4)
        self.assertEqual(loose.results[0].tally["categories"].get("off_tile"), 1)

    def test_the_signal_handler_is_put_back(self):
        before = signal.getsignal(signal.SIGTERM)
        self.run_new()
        self.assertEqual(signal.getsignal(signal.SIGTERM), before)

    def test_a_missing_bowtie2_is_reported_before_anything_is_written(self):
        with self.assertRaisesRegex(AlignerError, "cannot run"):
            self.manager(settings=replace(self.settings, bowtie2=os.path.join(self.root, "nope"))).run(O.RunMode.NEW)
        self.assertFalse(os.path.exists(self.out))

    def test_a_folder_that_holds_a_complete_run_says_there_is_nothing_to_do(self):
        manager, _ = self.run_new()
        self.finish(manager)
        with self.assertRaises(O.AlreadyComplete):
            self.manager().run(O.RunMode.RESUME)


class FailureTests(RunTestCase):
    def assert_cleaned_up_after(self, job, reason_fragment):
        """What every failed job leaves: no .tmp file, no final file of the job, no record, and a marker that says why."""
        self.assertEqual(self.tmp_files(), [])
        self.assertFalse(any(os.path.exists(self.path(name)) for name in (FILES_97 if job == "97" else FILES_98)))
        self.assertFalse(os.path.exists(os.path.join(self.out, "demux_logs", "jobs", job, "job.json")))
        with open(self.path(O.MARKER_NAME)) as handle:
            marker = handle.read()
        self.assertIn(f"Job {job} failed", marker)
        self.assertIn(reason_fragment, marker)

    def test_bowtie2_exiting_with_an_error_fails_the_job_and_cleans_up(self):
        self.standin.set_mode(exit_code_R2=3)
        with self.assertRaisesRegex(J.JobFailed, "job 97 failed: bowtie2 for R2 exited with code 3") as caught:
            self.manager().run(O.RunMode.NEW)
        self.assertEqual(caught.exception.job, "97")
        self.assert_cleaned_up_after("97", "exited with code 3")

    def test_the_failure_is_recorded_in_the_run_record(self):
        self.standin.set_mode(exit_code=3)
        manager = self.manager()
        with self.assertRaises(J.JobFailed):
            manager.run(O.RunMode.NEW)
        record = manager.folder._read_json(manager.folder.run_record)
        self.assertEqual((record["status"], record["failed_job"]), ("failed", "97"))

    def test_a_failed_first_job_stops_the_run(self):
        self.standin.set_mode(exit_code=3)
        with self.assertRaises(J.JobFailed):
            self.manager().run(O.RunMode.NEW)
        self.assertEqual(len(self.standin.calls()), 2)                       # only job 97's two mates were started

    def test_a_job_that_fails_after_another_finished_leaves_the_finished_one_alone(self):
        self.standin.set_mode(exit_code=3, only_for=98)
        with self.assertRaisesRegex(J.JobFailed, "1 of 2 jobs are complete") as caught:
            self.manager().run(O.RunMode.NEW)
        self.assertEqual(caught.exception.job, "98")
        for name in FILES_97:
            self.assertTrue(os.path.isfile(self.path(name)), name)
        self.assert_cleaned_up_after("98", "exited with code 3")

    def test_output_that_is_out_of_input_order_fails_the_job(self):
        self.standin.set_mode(disorder=1)
        with self.assertRaisesRegex(J.JobFailed, "bowtie2 output is not in input order"):
            self.manager().run(O.RunMode.NEW)
        self.assert_cleaned_up_after("97", "not in input order")

    def test_a_summary_that_disagrees_fails_the_job(self):
        self.standin.set_mode(lie_aligned_R1=1)
        with self.assertRaisesRegex(J.JobFailed, "R1: bowtie2 reports 9 reads and 8 aligned"):
            self.manager().run(O.RunMode.NEW)

    def test_a_bowtie2_that_dies_part_way_fails_the_job_and_is_found_at_the_next_check(self):
        self.standin.set_mode(crash_after=2)
        with mock.patch.object(J.DemuxJob, "CHECK_EVERY", 2):
            with self.assertRaisesRegex(J.JobFailed, "bowtie2 for R. exited with code 1"):
                self.manager().run(O.RunMode.NEW)
        self.assert_cleaned_up_after("97", "exited with code 1")

    def test_an_index_that_cannot_be_built_fails_the_first_job_with_the_builders_message(self):
        self.standin.set_mode(fail_build=1)
        with self.assertRaisesRegex(J.JobFailed, "exited with code 1: Error: the stand-in index build failed"):
            self.manager().run(O.RunMode.NEW)
        self.assertEqual(self.standin.calls(), [])                           # bowtie2 itself was never started

    def test_a_truncated_fastq_fails_the_job_and_names_the_file(self):
        write_fastq_pair(self.raw, "97", JOB_97_CASES)
        with gzip.open(os.path.join(self.raw, "97_S97_R2_001.fastq.gz"), "wt") as handle:
            with gzip.open(os.path.join(self.raw, "97_S97_R1_001.fastq.gz"), "rt") as source:
                handle.writelines(list(source)[:-8])                         # R2 ends two records early
        with self.assertRaisesRegex(J.JobFailed, "97_S97_R2_001.fastq.gz has fewer records than its mate"):
            self.manager().run(O.RunMode.NEW)
        self.assert_cleaned_up_after("97", "fewer records")

    def test_r1_and_r2_that_are_out_of_step_fail_the_job(self):
        with gzip.open(os.path.join(self.raw, "97_S97_R2_001.fastq.gz"), "wt") as handle:
            with gzip.open(os.path.join(self.raw, "97_S97_R1_001.fastq.gz"), "rt") as source:
                lines = list(source)
            lines[4] = lines[4].replace("t1b", "other")                       # the second read has another name in R2
            handle.writelines(lines)
        with self.assertRaisesRegex(J.JobFailed, "out of step at pair 2"):
            self.manager().run(O.RunMode.NEW)

    def test_a_failed_integrity_check_fails_the_job_before_its_files_get_their_names(self):
        manager = self.manager(check=failing_for("97"))
        with self.assertRaisesRegex(J.JobFailed, "job 97 failed: the files are not right"):
            manager.run(O.RunMode.NEW)
        self.assert_cleaned_up_after("97", "the files are not right")

    def test_the_integrity_check_is_given_the_job_its_files_and_its_result_while_the_files_still_have_tmp_names(self):
        calls = []

        def check(job, files, result):
            calls.append((job, files, result, [os.path.isfile(path) for path in files.tiles[next(iter(files.tiles))].tmp_paths]))
        self.run_new(check=check)
        self.assertEqual([call[0] for call in calls], ["97", "98"])
        job, files, result, tmp_files_exist = calls[0]
        self.assertEqual(sorted(files.tiles), ["1", "12"])
        self.assertEqual(files.tiles["1"].final_names, ("97_S97_R1_001.fastq.gz", "97_S97_R2_001.fastq.gz"))
        self.assertTrue(all(path.endswith(".tmp") for path in files.tiles["1"].tmp_paths))
        self.assertEqual(tmp_files_exist, [True, True])
        self.assertEqual(result.tally["pairs_in"], 9)

    def test_an_unexpected_error_is_reported_with_its_type(self):
        manager = self.manager(check=failing_for("97", ZeroDivisionError("division by zero")))
        with self.assertRaisesRegex(J.JobFailed, "ZeroDivisionError: division by zero"):
            manager.run(O.RunMode.NEW)

    def test_keep_tmp_leaves_the_files_of_the_failed_job_for_looking_at(self):
        manager = self.manager(settings=replace(self.settings, keep_tmp=True), check=failing_for("97"))
        with self.assertRaises(J.JobFailed):
            manager.run(O.RunMode.NEW)
        self.assertEqual(sorted(self.tmp_files()), sorted(name + ".tmp" for name in FILES_97))
        self.assertFalse(any(os.path.exists(self.path(name)) for name in FILES_97))

    def test_a_record_that_cannot_be_written_fails_the_job_and_takes_its_files_with_it(self):
        manager = self.manager()
        with mock.patch.object(O.OutputFolder, "write_job_record", side_effect=OSError("disk full")):
            with self.assertRaisesRegex(J.JobFailed, "OSError: disk full"):
                manager.run(O.RunMode.NEW)
        self.assertFalse(any(os.path.exists(self.path(name)) for name in FILES_97))     # they had been renamed already
        self.assertEqual(manager.folder.completed_jobs(), set())

    def test_a_commit_that_fails_leaves_no_record_because_the_record_is_written_after_the_commit(self):
        manager = self.manager()
        with mock.patch.object(O.OutputFolder, "commit_job", side_effect=OSError("cannot rename")):
            with self.assertRaisesRegex(J.JobFailed, "OSError: cannot rename"):
                manager.run(O.RunMode.NEW)
        self.assertEqual(manager.folder.completed_jobs(), set())
        self.assertEqual(manager.folder.recorded_jobs(), set())

    def test_counts_that_disagree_fail_the_job(self):
        original = J.TileOutputs.write

        def writes_twice_over(self, key, pair):
            original(self, key, pair)
            self.counts[key] += 1                                              # as if a pair had been counted that was not written
        with mock.patch.object(J.TileOutputs, "write", writes_twice_over):
            with self.assertRaisesRegex(J.JobFailed, "pairs written .* do not agree with pairs counted"):
                self.manager().run(O.RunMode.NEW)
        self.assert_cleaned_up_after("97", "do not agree")

    def test_an_interrupt_marks_the_run_unfinished_and_goes_on_up(self):
        manager = self.manager(check=failing_for("97", KeyboardInterrupt()))
        with self.assertRaises(KeyboardInterrupt):
            manager.run(O.RunMode.NEW)
        self.assert_cleaned_up_after("97", "interrupted")

    def test_a_failed_run_cannot_be_started_again_without_saying_how(self):
        self.failed_run()
        with self.assertRaisesRegex(O.OutputFolderError, "--resume"):
            self.manager().run(O.RunMode.NEW)

class MarkerDuringTheRunTests(RunTestCase):
    @staticmethod
    def marker_text(manager):
        with open(manager.folder.marker) as handle:
            return handle.read()

    def test_while_a_job_runs_the_marker_names_it_and_counts_the_complete_jobs(self):
        seen = {}
        manager = self.manager(check=lambda job, files, result: seen.update({job: self.marker_text(manager)}))
        manager.run(O.RunMode.NEW)
        self.assertIn("It stopped while job 97 was running; 0 of 2 jobs are complete.", seen["97"])
        self.assertIn("It stopped while job 98 was running; 1 of 2 jobs are complete.", seen["98"])

    def test_after_the_last_job_the_marker_says_only_the_finishing_is_left(self):
        manager, _ = self.run_new()
        self.assertIn("All 2 jobs are complete, but the run stopped before it was finished", self.marker_text(manager))

    def test_a_hard_kill_during_a_job_leaves_a_marker_that_names_the_job(self):
        manager = self.manager(check=failing_for("98"))
        # with nothing cleaning up, as after a SIGKILL
        with mock.patch.object(J.DemuxJobManager, "_fail", return_value="killed"):
            with self.assertRaises(J.JobFailed):
                manager.run(O.RunMode.NEW)
        text = self.marker_text(manager)
        self.assertIn("It stopped while job 98 was running; 1 of 2 jobs are complete.", text)
        self.assertIn("--resume", text)

    def test_a_job_that_failed_in_the_usual_way_replaces_the_note_with_the_failure(self):
        text = self.marker_text(self.failed_run("98"))
        self.assertIn("Job 98 failed: the files are not right", text)
        self.assertNotIn("It stopped", text)

    def test_a_resumed_run_names_its_job_again(self):
        self.failed_run("98")
        seen = {}
        manager = self.manager(check=lambda job, files, result: seen.update({job: self.marker_text(manager)}))
        manager.run(O.RunMode.RESUME)
        self.assertEqual(list(seen), ["98"])
        self.assertIn("It stopped while job 98 was running; 1 of 2 jobs are complete.", seen["98"])

    def test_finishing_the_run_removes_the_marker(self):
        manager, _ = self.run_new()
        self.finish(manager)
        self.assertFalse(os.path.exists(manager.folder.marker))

def code(commit, dirty=False):
    """A code_state that reports one version of the code."""
    return lambda: {"commit": commit, "dirty": dirty}


class CodeHistoryTests(RunTestCase):
    A, B = "a" * 40, "b" * 40

    def first_run(self, state):
        """A run made with the code `state` that stops after job 97."""
        manager = self.manager(check=failing_for("98"), code_state=state)
        with self.assertRaises(J.JobFailed):
            manager.run(O.RunMode.NEW)
        return manager

    def resume_with(self, state):
        """Resume with the code `state`. Returns the manager, the result and the warnings that were logged."""
        manager = self.manager(code_state=state)
        with mock.patch.object(logging.getLogger(J.LOGGER_NAME), "warning") as warning:
            result = manager.run(O.RunMode.RESUME)
        return manager, result, [call[0][0] % call[0][1:] for call in warning.call_args_list]

    @staticmethod
    def history(manager):
        return manager.folder.read_run_record()["code_history"]

    def test_a_new_run_records_the_code_that_started_it(self):
        entries = self.history(self.first_run(code(self.A)))
        shown = [(entry["event"], entry["git_commit"], entry["git_dirty"]) for entry in entries]
        self.assertEqual(shown, [("new", self.A, False)])
        self.assertIn("time", entries[0])

    def test_resuming_with_the_same_code_adds_an_entry_and_does_not_warn(self):
        self.first_run(code(self.A))
        manager, result, warnings = self.resume_with(code(self.A))
        self.assertEqual(warnings, [])
        self.assertEqual([entry["event"] for entry in self.history(manager)], ["new", "resume"])
        self.assertEqual([item.job for item in result.results], ["98"])

    def test_resuming_with_other_code_warns_with_both_commits_and_still_runs(self):
        self.first_run(code(self.A))
        manager, result, warnings = self.resume_with(code(self.B))
        self.assertEqual(len(warnings), 1)
        for expected in ("a" * 10, "b" * 10, "--force"):
            self.assertIn(expected, warnings[0])
        self.assertEqual([item.job for item in result.results], ["98"])                      # a warning, not a refusal
        self.assertEqual([entry["git_commit"] for entry in self.history(manager)], [self.A, self.B])

    def test_uncommitted_changes_on_one_side_count_as_other_code(self):
        self.first_run(code(self.A, dirty=False))
        _, _, warnings = self.resume_with(code(self.A, dirty=True))
        self.assertEqual(len(warnings), 1)
        self.assertIn("plus uncommitted changes", warnings[0])

    def test_uncommitted_changes_on_both_sides_are_taken_to_be_the_same(self):
        self.first_run(code(self.A, dirty=True))
        _, _, warnings = self.resume_with(code(self.A, dirty=True))
        self.assertEqual(warnings, [])

    def test_an_unknown_commit_cannot_be_compared(self):
        for before, after in ((J.NO_COMMIT, self.B), (self.A, J.NO_COMMIT), (J.NO_COMMIT, J.NO_COMMIT)):
            with self.subTest(f"{before[:7]} then {after[:7]}"):
                shutil.rmtree(self.out, ignore_errors=True)               # each pair starts from an empty place
                self.first_run(code(before))
                _, _, warnings = self.resume_with(code(after))
                self.assertEqual(warnings, [])

    def test_without_a_code_state_nothing_is_recorded(self):
        manager = self.failed_run("98")
        self.assertNotIn("code_history", manager.folder.read_run_record())

    def test_force_starts_the_history_again(self):
        self.first_run(code(self.A))
        manager = self.manager(code_state=code(self.B))
        manager.run(O.RunMode.FORCE)
        self.assertEqual([(entry["event"], entry["git_commit"]) for entry in self.history(manager)], [("force", self.B)])

    def test_the_warning_is_in_the_log_file(self):
        self.first_run(code(self.A))
        self.manager(code_state=code(self.B)).run(O.RunMode.RESUME)
        with open(os.path.join(self.out, "demux_logs", "demux.log")) as handle:
            self.assertIn("is being resumed with commit " + "b" * 10, handle.read())

    def test_a_commit_that_cannot_be_found_has_the_same_name_here_and_in_the_report(self):
        self.assertEqual(J.NO_COMMIT, R.UNKNOWN)

    def test_which_pairs_of_records_count_as_a_change(self):
        record = lambda commit, dirty: {"git_commit": commit, "git_dirty": dirty}
        cases = [(("a", False), ("a", False), False), (("a", False), ("b", False), True), (("a", False), ("a", True), True),
                 (("a", True), ("a", True), False), ((J.NO_COMMIT, None), ("a", False), False)]
        for before, after, expected in cases:
            with self.subTest(f"{before} then {after}"):
                self.assertEqual(J.code_changed(record(*before), record(*after)), expected)

class CancellationTests(RunTestCase):
    def send_sigterm_once_both_aligners_are_running(self):
        def wait_and_send():
            deadline = time.time() + 20
            while time.time() < deadline and not (self.standin.pid(1) and self.standin.pid(2)):
                time.sleep(0.05)
            time.sleep(0.3)
            os.kill(os.getpid(), signal.SIGTERM)
        threading.Thread(target=wait_and_send, daemon=True).start()

    def test_a_signal_stops_both_aligners_cleans_up_and_leaves_a_run_that_can_be_resumed(self):
        self.standin.set_mode(stall_after=1)
        before = signal.getsignal(signal.SIGTERM)
        manager = self.manager()
        self.send_sigterm_once_both_aligners_are_running()
        with self.assertRaises(J.RunCancelled):
            manager.run(O.RunMode.NEW)
        for mate in (1, 2):
            self.assertTrue(self.standin.is_gone(self.standin.pid(mate)))     # neither bowtie2 is left running
        self.assertEqual(self.tmp_files(), [])
        with open(self.path(O.MARKER_NAME)) as handle:
            self.assertIn("cancelled by signal SIGTERM", handle.read())
        self.assertEqual(signal.getsignal(signal.SIGTERM), before)
        self.assertEqual(manager.folder.state, O.FolderState.INCOMPLETE)
        self.standin.set_mode()
        self.assertEqual([item.job for item in self.resume()[1].results], ["97", "98"])


class ResumeTests(RunTestCase):
    def test_resuming_runs_only_the_jobs_that_are_not_complete(self):
        first = self.failed_run("98")
        kept = {name: (os.stat(self.path(name)).st_mtime_ns, os.path.getsize(self.path(name))) for name in FILES_97}
        record_before = first.folder.read_job_record("97")
        manager, result = self.resume()
        self.assertEqual([item.job for item in result.results], ["98"])
        self.assertEqual(result.skipped, ["97"])
        self.assertEqual({name: (os.stat(self.path(name)).st_mtime_ns, os.path.getsize(self.path(name))) for name in FILES_97}, kept)
        self.assertEqual(manager.folder.read_job_record("97"), record_before)
        self.finish(manager)
        self.assertEqual(manager.folder.state, O.FolderState.COMPLETE)

    def test_a_resumed_run_produces_what_an_uninterrupted_one_would(self):
        self.failed_run("98")
        self.resume()
        resumed = {name: self.read_names(self.path(name)) for name in FILES_97 + FILES_98}
        self.reset_output()
        self.run_new()
        self.assertEqual({name: self.read_names(self.path(name)) for name in FILES_97 + FILES_98}, resumed)

    def test_only_bowtie2_for_the_unfinished_job_is_started_again(self):
        self.failed_run("98")
        started = len(self.standin.calls())
        self.resume()
        self.assertEqual(len(self.standin.calls()) - started, 2)

    def test_the_index_is_built_again_for_a_resumed_run(self):
        self.failed_run("98")
        self.resume()
        self.assertEqual(len(self.standin.build_calls()), 2)

    def test_a_run_that_was_killed_after_its_last_job_just_needs_finishing(self):
        manager, _ = self.run_new()                                           # all jobs done, finish() never called
        manager_again, result = self.resume()
        self.assertEqual((result.results, result.skipped), ([], ["97", "98"]))
        self.finish(manager_again)
        self.assertEqual(manager_again.folder.state, O.FolderState.COMPLETE)

    def test_a_job_whose_files_were_left_half_renamed_is_run_again(self):
        manager, _ = self.run_new()
        os.remove(manager.folder.job_record_path("98"))                       # killed between the renames and the record
        _, result = self.resume()
        self.assertEqual([item.job for item in result.results], ["98"])

    def test_resuming_a_new_folder_runs_everything(self):
        _, result = self.resume()
        self.assertEqual([item.job for item in result.results], ["97", "98"])

    def test_force_starts_over_and_runs_every_job(self):
        self.failed_run("98")
        manager = self.manager()
        result = manager.run(O.RunMode.FORCE)
        self.assertEqual([item.job for item in result.results], ["97", "98"])
        self.assertEqual(len(self.standin.build_calls()), 2)

    def test_a_changed_minimum_coverage_is_refused_and_says_what_changed(self):
        self.failed_run("98")
        with self.assertRaisesRegex(O.OutputFolderError, r"job 97: min_cover was 0\.9, now 0\.7") as caught:
            self.resume(settings=replace(self.settings, min_cover=0.7))
        self.assertIsInstance(caught.exception, J.ResumeRefused)
        self.assertIn("--force", str(caught.exception))

    def test_a_refused_resume_changes_nothing(self):
        self.failed_run("98")
        before = (self.names_in_out(), os.path.getmtime(self.path(O.MARKER_NAME)))
        with self.assertRaises(J.ResumeRefused):
            self.resume(settings=replace(self.settings, min_cover=0.7))
        self.assertEqual((self.names_in_out(), os.path.getmtime(self.path(O.MARKER_NAME))), before)

    def test_a_changed_ambiguity_policy_is_refused(self):
        self.failed_run("98")
        with self.assertRaisesRegex(J.ResumeRefused, "ambiguous was .drop., now .both."):
            self.resume(settings=replace(self.settings, ambiguous="both"))

    def test_the_same_bowtie2_installed_in_another_place_is_accepted(self):
        self.failed_run("98")
        self.standin.set_mode(version_text="/another/place/bin/bowtie2-align-s version 2.5.1-standin")
        _, result = self.resume()
        self.assertEqual([item.job for item in result.results], ["98"])

    def test_a_different_bowtie2_is_refused(self):
        self.failed_run("98")
        self.standin.set_mode(version_text="bowtie2-align-s version 9.9.9")
        with self.assertRaisesRegex(J.ResumeRefused, "bowtie2 was .*2.5.1-standin.*now .*9.9.9"):
            self.resume()

    def test_a_different_tool_version_is_refused(self):
        self.failed_run("98")
        with self.assertRaisesRegex(J.ResumeRefused, "tool_version was .*, now .0.2"):
            self.resume(settings=replace(self.settings, tool_version="0.2"))

    def test_a_different_template_is_refused(self):
        self.failed_run("98")
        other = SheetReader().parse(make_sheet(sequence="acgt" * 350))
        with self.assertRaisesRegex(J.ResumeRefused, "sequence_sha256 was"):
            self.resume(sheet=other)

    def test_a_changed_tile_table_is_refused(self):
        self.failed_run("98")
        other = SheetReader().parse(make_sheet().replace("12,373,396,,", "12,373,390,,"))
        with self.assertRaisesRegex(J.ResumeRefused, "tiles was"):
            self.resume(sheet=other)

    def test_raw_input_that_changed_is_refused(self):
        self.failed_run("98")
        write_fastq_pair(self.raw, "97", JOB_97_CASES + [("extra", (4, 41), (4, 41))])
        with self.assertRaisesRegex(J.ResumeRefused, "job 97: inputs was"):
            self.resume()

    def test_an_output_file_that_changed_size_is_refused(self):
        self.failed_run("98")
        with open(self.path("193_S193_R1_001.fastq.gz"), "ab") as handle:
            handle.write(b"x")
        with self.assertRaisesRegex(J.ResumeRefused, r"job 97: 193_S193_R1_001.fastq.gz has \d+ bytes, not the \d+ recorded"):
            self.resume()

    def test_an_output_file_that_is_missing_is_refused(self):
        self.failed_run("98")
        os.remove(self.path("97_S97_R2_001.fastq.gz"))
        with self.assertRaisesRegex(J.ResumeRefused, "job 97: 97_S97_R2_001.fastq.gz is missing"):
            self.resume()

    def test_a_finished_job_that_is_no_longer_in_the_sheet_is_refused(self):
        self.run_new()
        smaller = SheetReader().parse(make_sheet().replace("98,194,,,\n", ""))
        with self.assertRaisesRegex(J.ResumeRefused, "job 98 is complete in the folder but is no longer in the sheet"):
            self.resume(sheet=smaller)

    def test_every_problem_is_listed_at_once(self):
        self.failed_run("98")
        os.remove(self.path("97_S97_R2_001.fastq.gz"))
        with self.assertRaises(J.ResumeRefused) as caught:
            self.resume(settings=replace(self.settings, min_cover=0.7))
        self.assertIn("min_cover", str(caught.exception))
        self.assertIn("is missing", str(caught.exception))

    def test_a_group_added_to_the_sheet_since_is_allowed(self):
        smaller = SheetReader().parse(make_sheet().replace("98,194,,,\n", ""))
        self.run_new(sheet=smaller)                                            # only job 97 was in the sheet
        manager, result = self.resume()                                        # now with both
        self.assertEqual(([item.job for item in result.results], result.skipped), (["98"], ["97"]))
        self.finish(manager)
        self.assertEqual(manager.folder.state, O.FolderState.COMPLETE)


class DescribeFailureTests(unittest.TestCase):
    def test_the_errors_this_package_raises_use_their_own_words(self):
        for error in (AlignerError("bowtie2 failed"), AlignmentFormatError("bad SAM line"), FastqFormatError("bad record"),
                      J.JobCheckError("counts differ"), O.OutputFolderError("folder problem")):
            with self.subTest(type(error).__name__):
                self.assertEqual(J.describe_failure(error), str(error))

    def test_a_cancellation_keeps_its_message_although_it_is_an_interrupt(self):
        self.assertEqual(J.describe_failure(J.RunCancelled("cancelled by signal SIGTERM")), "cancelled by signal SIGTERM")

    def test_a_plain_interrupt_is_just_interrupted(self):
        self.assertEqual(J.describe_failure(KeyboardInterrupt()), "interrupted")

    def test_an_error_that_is_not_in_the_table_is_reported_with_its_type(self):
        self.assertEqual(J.describe_failure(ZeroDivisionError("division by zero")), "ZeroDivisionError: division by zero")
        self.assertEqual(J.describe_failure(OSError("disk full")), "OSError: disk full")

    def test_a_subclass_uses_the_entry_of_its_closest_parent(self):
        class SpecialAlignerError(AlignerError):
            pass

        class SpecialInterrupt(KeyboardInterrupt):
            pass
        self.assertEqual(J.describe_failure(SpecialAlignerError("special")), "special")
        self.assertEqual(J.describe_failure(SpecialInterrupt()), "interrupted")
        self.assertEqual(J.describe_failure(J.ResumeRefused("refused")), "refused")        # an OutputFolderError

    def test_a_new_entry_needs_nothing_but_a_line_in_the_table(self):
        class NewKindOfError(Exception):
            pass
        self.assertEqual(J.describe_failure(NewKindOfError("x")), "NewKindOfError: x")
        with mock.patch.dict(J.FAILURE_REASONS, {NewKindOfError: lambda error: "a new kind of problem"}):
            self.assertEqual(J.describe_failure(NewKindOfError("x")), "a new kind of problem")


class SettingsTests(RunTestCase):
    @staticmethod
    def problems(**changes):
        try:
            J.check_settings(replace(J.RunSettings(), **changes))
        except J.SettingsError as error:
            return error.problems
        return []

    def test_the_default_settings_are_fine(self):
        self.assertEqual(self.problems(), [])

    def test_settings_a_user_might_really_choose_are_fine(self):
        self.assertEqual(self.problems(threads=16, min_cover=0.9, ambiguous="both", both_strands=True, keep_tmp=True), [])

    def test_threads_must_be_at_least_one(self):
        self.assertEqual(self.problems(threads=0), ["threads must be at least 1, not 0"])
        self.assertEqual(self.problems(threads=-2), ["threads must be at least 1, not -2"])

    def test_the_minimum_coverage_must_be_above_zero_and_at_most_one(self):
        for fine in (None, 0.01, 0.6, 1, 1.0):
            with self.subTest(fine=fine):
                self.assertEqual(self.problems(min_cover=fine), [])
        for bad in (0, 0.0, -0.2, 1.01, 1.5, 90):
            with self.subTest(bad=bad):
                self.assertEqual(self.problems(min_cover=bad), [f"min_cover must be above 0 and at most 1, not {bad}"])

    def test_an_unknown_ambiguity_policy_names_the_choices(self):
        self.assertEqual(self.problems(ambiguous="sometimes"), ["ambiguous must be one of both, drop, not 'sometimes'"])

    def test_an_unknown_tile_rule_names_the_choices(self):
        self.assertEqual(self.problems(tile_rule="loose"),
                         ["tile_rule must be one of strict, lies-in, overlap, not 'loose'"])
        for fine in ("strict", "lies-in", "overlap"):
            self.assertEqual(self.problems(tile_rule=fine), [])

    def test_the_tile_rule_is_lies_in_unless_the_settings_say_otherwise(self):
        self.assertEqual(J.RunSettings().tile_rule, "lies-in")

    def test_every_problem_is_listed_together_in_the_order_of_the_rules(self):
        self.assertEqual(self.problems(threads=0, min_cover=2, ambiguous="x", tile_rule="y"),
                         ["threads must be at least 1, not 0", "min_cover must be above 0 and at most 1, not 2",
                          "ambiguous must be one of both, drop, not 'x'",
                          "tile_rule must be one of strict, lies-in, overlap, not 'y'"])

    def test_the_message_counts_the_problems(self):
        with self.assertRaises(J.SettingsError) as one:
            J.check_settings(J.RunSettings(threads=0))
        self.assertEqual(str(one.exception), "1 problem in the settings:\n  - threads must be at least 1, not 0")
        with self.assertRaisesRegex(J.SettingsError, "2 problems in the settings"):
            J.check_settings(J.RunSettings(threads=0, min_cover=0))

    def test_bad_settings_stop_the_run_before_anything_is_touched(self):
        for changes in (dict(ambiguous="sometimes"), dict(min_cover=1.5), dict(threads=0)):
            with self.subTest(changes):
                with self.assertRaises(J.SettingsError):
                    self.manager(settings=replace(self.settings, **changes)).run(O.RunMode.NEW)
                self.assertFalse(os.path.exists(self.out))                    # no folder, no marker
                self.assertEqual((self.standin.calls(), self.standin.build_calls()), ([], []))

    def test_bad_settings_are_not_blamed_on_a_job(self):
        with self.assertRaises(J.SettingsError) as caught:
            self.manager(settings=replace(self.settings, ambiguous="sometimes")).run(O.RunMode.NEW)
        self.assertNotIsInstance(caught.exception, J.JobFailed)

    def test_bad_settings_are_refused_even_when_resuming(self):
        self.failed_run("98")
        before = self.names_in_out()
        with self.assertRaises(J.SettingsError):
            self.resume(settings=replace(self.settings, min_cover=1.5))
        self.assertEqual(self.names_in_out(), before)


class ResumeRuleTests(RunTestCase):
    def test_a_job_record_that_cannot_be_read_is_refused_and_says_where_it_is(self):
        manager = self.failed_run("98")
        with open(manager.folder.job_record_path("97"), "w") as handle:
            handle.write("this is not json")
        with self.assertRaisesRegex(J.ResumeRefused, r"job 97: its record .*job\.json is empty or cannot be read"):
            self.resume()

    def test_an_empty_record_is_refused_in_the_same_way(self):
        manager = self.failed_run("98")
        with open(manager.folder.job_record_path("97"), "w") as handle:
            handle.write("{}")
        with self.assertRaisesRegex(J.ResumeRefused, "job 97: its record .* is empty or cannot be read"):
            self.resume()

    def test_a_job_that_is_not_in_the_sheet_is_not_also_reported_as_unreadable(self):
        finished = J.FinishedJob("97", "/x/job.json", {}, in_sheet=False)
        self.assertEqual(J.FINISHED_JOB_RULES.check(finished).problems,
                         ["job 97 is complete in the folder but is no longer in the sheet"])

    def test_a_job_in_the_sheet_with_a_record_has_no_problem_of_this_kind(self):
        self.assertEqual(J.FINISHED_JOB_RULES.check(J.FinishedJob("97", "/x/job.json", {"job": "97"}, in_sheet=True)).problems, [])

    def recorded(self, name="a.fastq.gz", content=b"12345", recorded_size=5):
        path = os.path.join(self.root, name)
        if content is not None:
            with open(path, "wb") as handle:
                handle.write(content)
        return J.RecordedFile("97", name, path, recorded_size)

    def test_a_file_with_the_recorded_size_has_no_problem(self):
        self.assertEqual(J.RECORDED_FILE_RULES.check(self.recorded()).problems, [])

    def test_a_file_with_another_size_says_both_sizes(self):
        self.assertEqual(J.RECORDED_FILE_RULES.check(self.recorded(content=b"123456789")).problems,
                         ["job 97: a.fastq.gz has 9 bytes, not the 5 recorded"])

    def test_a_missing_file_is_reported_once_and_its_size_is_never_asked(self):
        self.assertEqual(J.RECORDED_FILE_RULES.check(self.recorded(content=None)).problems, ["job 97: a.fastq.gz is missing"])

    def test_a_record_with_no_size_for_a_file_is_a_problem_not_a_crash(self):
        self.assertEqual(J.RECORDED_FILE_RULES.check(self.recorded(recorded_size=None)).problems,
                         ["job 97: a.fastq.gz has 5 bytes, not the None recorded"])


class FingerprintTests(RunTestCase):
    INPUTS = {"R1": ["a_R1.fastq.gz", 100], "R2": ["a_R2.fastq.gz", 200]}

    def fingerprint(self, sheet=None, group=0, inputs=None, settings=None, version="bowtie2 2.5.1"):
        sheet = sheet or self.sheet
        return J.job_fingerprint(sheet, sheet.groups[group], inputs or self.INPUTS, settings or J.RunSettings(), version)

    def test_the_same_inputs_give_the_same_digest(self):
        self.assertEqual(self.fingerprint()["digest"], self.fingerprint()["digest"])

    def test_the_digest_is_a_sha256(self):
        self.assertRegex(self.fingerprint()["digest"], r"^[0-9a-f]{64}$")

    def test_everything_a_result_depends_on_changes_the_digest(self):
        base = self.fingerprint()["digest"]
        changes = {
            "the template": dict(sheet=SheetReader().parse(make_sheet(sequence="acgt" * 350))),
            "the CDS start": dict(sheet=SheetReader().parse(make_sheet().replace("CDS start:,111,,,", "CDS start:,112,,,"))),
            "the tile table": dict(sheet=SheetReader().parse(make_sheet().replace("12,373,396,,", "12,373,390,,"))),
            "the minimum coverage": dict(settings=J.RunSettings(min_cover=0.5)),
            "the ambiguity policy": dict(settings=J.RunSettings(ambiguous="both")),
            "the tile rule": dict(settings=J.RunSettings(tile_rule="strict")),
            "the strands": dict(settings=J.RunSettings(both_strands=True)),
            "the tool version": dict(settings=J.RunSettings(tool_version="0.2")),
            "the bowtie2 version": dict(version="bowtie2 2.5.2"),
            "the group": dict(group=1),
            "the input sizes": dict(inputs={"R1": ["a_R1.fastq.gz", 101], "R2": ["a_R2.fastq.gz", 200]}),
            "the input names": dict(inputs={"R1": ["b_R1.fastq.gz", 100], "R2": ["a_R2.fastq.gz", 200]}),
        }
        for what, change in changes.items():
            with self.subTest(what):
                self.assertNotEqual(self.fingerprint(**change)["digest"], base)

    def test_things_that_do_not_change_the_result_do_not_change_the_digest(self):
        base = self.fingerprint()["digest"]
        self.assertEqual(self.fingerprint(settings=J.RunSettings(threads=16, keep_tmp=True))["digest"], base)

    def test_the_minimum_coverage_of_the_sheet_is_used_unless_the_settings_say_otherwise(self):
        self.assertEqual(self.fingerprint()["components"]["min_cover"], 0.9)
        self.assertEqual(self.fingerprint(settings=J.RunSettings(min_cover=0.7))["components"]["min_cover"], 0.7)
        self.assertEqual(J.effective_min_cover(self.sheet, J.RunSettings()), 0.9)

    def test_the_components_name_the_group_and_its_tiles(self):
        self.assertEqual(self.fingerprint()["components"]["group"], {"shared": "97", "unique": ["193"], "tiles": {"97": "1", "193": "12"}})

    def test_differences_name_each_component_that_changed(self):
        old = self.fingerprint()["components"]
        new = self.fingerprint(settings=J.RunSettings(min_cover=0.5, ambiguous="both"))["components"]
        self.assertEqual(J.describe_differences(old, new), ['ambiguous was "drop", now "both"', "min_cover was 0.9, now 0.5"])

    def test_no_differences_when_nothing_changed(self):
        old = self.fingerprint()["components"]
        self.assertEqual(J.describe_differences(old, dict(old)), [])

    def test_a_component_missing_from_one_side_is_a_difference(self):
        self.assertEqual(J.describe_differences({}, {"cds_start": 111}), ["cds_start was null, now 111"])

    def test_a_long_value_is_shortened(self):
        line = J.describe_differences({"tiles": {str(n): [n, n + 1] for n in range(30)}}, {"tiles": {}})[0]
        self.assertIn("...", line)
        self.assertLess(len(line), 120)


if __name__ == "__main__":
    unittest.main()