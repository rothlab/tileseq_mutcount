# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for checking and reporting what a run made (slice E of ticket 1.4): the integrity checker on damaged files, the
manifest and what it refuses to describe, the order in which a run is finished, and --verify-all. They use a stand-in for
bowtie2 (standin_aligner.py), so nothing here needs the real tool.

Run with:  python -m pytest tests/test_demux_report.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import gzip
import hashlib
import os
import shutil
import subprocess
import tempfile
import unittest
from dataclasses import replace
from types import SimpleNamespace
from unittest import mock

from TileSeqDemux import jobs as J
from TileSeqDemux import output as O
from TileSeqDemux import report as R
from TileSeqDemux.sheet import SheetReader
from standin_aligner import JOB_97_CASES, write_fastq_pair
from test_demux_jobs import FILES_97, RunTestCase, failing_for
from test_demux_sheet import make_sheet


def sections(text):
    """A manifest as {title: rows}, each row a list of cells and the first row the column names. The header is under "header"."""
    parsed = {}
    for block in text.strip().split("\n\n"):
        lines = block.splitlines()
        if lines[0].startswith("## "):
            parsed[lines[0][3:]] = [line.split("\t") for line in lines[1:]]
        else:
            parsed["header"] = lines
    return parsed


def damage_in_the_middle(path):
    """Flip a byte in the middle of a file, so that it keeps its size but is no longer a valid gzip stream."""
    with open(path, "rb") as handle:
        data = bytearray(handle.read())
    data[len(data) // 2] ^= 0xFF
    with open(path, "wb") as handle:
        handle.write(bytes(data))


class ReportTestCase(RunTestCase):
    def setUp(self):
        super().setUp()
        self.sheet_path = os.path.join(self.root, "sheet.csv")
        self.touch(self.sheet_path, make_sheet())
        self.sheet = SheetReader().read(self.sheet_path)
        self.checker = R.IntegrityChecker(self.out)
        self.repository = {"commit": "0123456789abcdef0123456789abcdef01234567", "dirty": False}

    def finisher(self, manager, **keywords):
        keywords.setdefault("checker", self.checker)
        return R.RunFinisher(manager.sheet, manager.plan, manager.folder, self.raw, manager.settings,
                             repository=self.repository, **keywords)

    def complete_run(self, **finisher_keywords):
        manager, result = self.run_new(check=self.checker.check_job)
        self.finisher(manager, **finisher_keywords).finish(result)
        return manager, result

    def manifest_text(self):
        with open(self.path(O.MANIFEST_NAME)) as handle:
            return handle.read()

    def run_record(self, manager):
        return manager.folder._read_json(manager.folder.run_record)

    def checked_manager(self, verify_all=False, check=None, sheet=None):
        sheet = sheet or self.sheet
        plan = O.OutputPlan.build(sheet, self.raw, sorted(os.listdir(self.raw)))
        folder = O.OutputFolder(self.out, plan)
        settings = replace(self.settings, verify_all=verify_all)
        return J.DemuxJobManager(sheet, plan, folder, self.raw, settings, check or self.checker.check_job,
                                 self.checker.problems_in_finished_job)


class SmallHelperTests(unittest.TestCase):
    def test_a_percentage_has_two_decimals(self):
        self.assertEqual((R.percent(1, 3), R.percent(2, 3), R.percent(5, 9), R.percent(3, 3)), ("33.33", "66.67", "55.56", "100.00"))

    def test_a_percentage_of_nothing_is_zero(self):
        self.assertEqual(R.percent(0, 0), "0.00")

    def test_a_checksum_is_the_sha256_of_the_whole_file(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "big.bin")
            with open(path, "wb") as handle:
                handle.write(b"abc" * 1_000_000)                       # larger than one chunk
            self.assertEqual(R.file_sha256(path, chunk_size=4096), hashlib.sha256(b"abc" * 1_000_000).hexdigest())
            self.assertEqual(R.file_sha256(path), hashlib.sha256(b"abc" * 1_000_000).hexdigest())

    def test_outside_a_git_checkout_the_commit_is_unknown_and_nothing_fails(self):
        with tempfile.TemporaryDirectory() as directory:
            self.assertEqual(R.repository_state(directory), {"commit": "unknown", "dirty": None})

    def test_without_git_the_commit_is_unknown_and_nothing_fails(self):
        with mock.patch.object(R.subprocess, "run", side_effect=FileNotFoundError("git")):
            self.assertEqual(R.repository_state("/anywhere"), {"commit": "unknown", "dirty": None})

    @unittest.skipUnless(shutil.which("git"), "git is not installed")
    def test_in_a_git_checkout_the_commit_and_the_uncommitted_changes_are_found(self):
        with tempfile.TemporaryDirectory() as directory:
            def git(*arguments):
                subprocess.run(["git", "-C", directory, "-c", "user.name=t", "-c", "user.email=t@example.org", *arguments],
                               check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            git("init")
            with open(os.path.join(directory, "file.txt"), "w") as handle:
                handle.write("one")
            git("add", "file.txt")
            git("commit", "-m", "first")
            clean = R.repository_state(directory)
            with open(os.path.join(directory, "file.txt"), "w") as handle:
                handle.write("two")
            changed = R.repository_state(directory)
        self.assertRegex(clean["commit"], r"^[0-9a-f]{40}$")
        self.assertEqual((clean["dirty"], changed["dirty"], changed["commit"]), (False, True, clean["commit"]))


class CountPairsTests(RunTestCase):
    def setUp(self):
        super().setUp()
        self.r1, self.r2 = self.raw_pair()

    def raw_pair(self):
        return (os.path.join(self.raw, "97_S97_R1_001.fastq.gz"), os.path.join(self.raw, "97_S97_R2_001.fastq.gz"))

    def test_good_files_have_every_pair_and_no_error(self):
        self.assertEqual(R.count_pairs(self.r1, self.r2), (9, None))

    def cut(self, path, keep):
        with open(path, "rb") as handle:
            data = handle.read()
        with open(path, "wb") as handle:
            handle.write(data[:keep(len(data))])

    def test_a_file_that_is_cut_off_says_where_it_stopped_and_names_the_file(self):
        self.cut(self.r1, lambda size: size // 2)
        found, error = R.count_pairs(self.r1, self.r2)
        self.assertLess(found, 9)
        self.assertIn("97_S97_R1_001.fastq.gz", error)

    def test_a_file_that_only_lost_its_last_bytes_has_all_its_pairs_and_is_still_refused(self):
        """The records are all there, but the gzip stream has no end: the file was cut off while it was being written."""
        self.cut(self.r1, lambda size: size - 12)
        found, error = R.count_pairs(self.r1, self.r2)
        self.assertEqual(found, 9)
        self.assertIn("97_S97_R1_001.fastq.gz", error)

    def test_a_file_with_fewer_records_than_its_mate(self):
        with gzip.open(self.r2, "rt") as handle:
            lines = handle.readlines()
        with gzip.open(self.r2, "wt") as handle:
            handle.writelines(lines[:-8])
        found, error = R.count_pairs(self.r1, self.r2)
        self.assertEqual(found, 7)
        self.assertIn("has fewer records than its mate", error)

    def test_a_file_that_is_missing(self):
        found, error = R.count_pairs(self.r1, os.path.join(self.raw, "nope.fastq.gz"))
        self.assertEqual(found, 0)
        self.assertIn("nope.fastq.gz", error)

    def test_a_flipped_byte_is_found_although_the_size_is_the_same(self):
        size = os.path.getsize(self.r1)
        damage_in_the_middle(self.r1)
        found, error = R.count_pairs(self.r1, self.r2)
        self.assertEqual(os.path.getsize(self.r1), size)
        self.assertIsNotNone(error, "the damaged file was read without a problem")


class FilePairRuleTests(unittest.TestCase):
    @staticmethod
    def problems(expected=9, found=9, error=None):
        return R.FILE_PAIR_RULES.check(R.FilePair("97", ("a_R1.fastq.gz", "a_R2.fastq.gz"), expected, found, error)).problems

    def test_files_that_hold_what_the_job_wrote_have_no_problem(self):
        self.assertEqual(self.problems(), [])

    def test_a_different_number_of_pairs(self):
        self.assertEqual(self.problems(found=8), ["job 97: a_R1.fastq.gz and a_R2.fastq.gz hold 8 pairs, but the job wrote 9"])

    def test_files_that_cannot_be_read(self):
        self.assertEqual(self.problems(found=4, error="x.gz is cut off"),
                         ["job 97: a_R1.fastq.gz and a_R2.fastq.gz cannot be read as a pair of FASTQ files, after 4 pairs: "
                          "x.gz is cut off"])

    def test_an_unreadable_pair_is_not_also_reported_for_its_count(self):
        self.assertEqual(len(self.problems(found=4, error="x.gz is cut off")), 1)


class IntegrityCheckerTests(ReportTestCase):
    def tile_files(self, r1, r2, tile="1"):
        names = ("final_R1.fastq.gz", "final_R2.fastq.gz")
        return SimpleNamespace(tiles={tile: SimpleNamespace(final_names=names, tmp_paths=(r1, r2))}, off_tile=None)

    def result(self, written=9, tile="1"):
        return SimpleNamespace(tally={"written": {tile: written}})

    def raw_paths(self):
        return (os.path.join(self.raw, "97_S97_R1_001.fastq.gz"), os.path.join(self.raw, "97_S97_R2_001.fastq.gz"))

    def test_good_new_files_pass(self):
        self.checker.check_job("97", self.tile_files(*self.raw_paths()), self.result())

    def test_a_count_that_disagrees_with_the_job_is_refused_and_names_the_files(self):
        with self.assertRaisesRegex(R.IntegrityError, "final_R1.fastq.gz and final_R2.fastq.gz hold 9 pairs, but the job wrote 10"):
            self.checker.check_job("97", self.tile_files(*self.raw_paths()), self.result(written=10))

    def test_damaged_new_files_are_refused(self):
        r1, r2 = self.raw_paths()
        damage_in_the_middle(r1)
        with self.assertRaisesRegex(R.IntegrityError, "cannot be read as a pair of FASTQ files"):
            self.checker.check_job("97", self.tile_files(r1, r2), self.result())

    def test_every_tile_is_checked_and_every_problem_listed(self):
        r1, r2 = self.raw_paths()
        files = SimpleNamespace(tiles={"1": SimpleNamespace(final_names=("a_R1.fastq.gz", "a_R2.fastq.gz"), tmp_paths=(r1, r2)),
                                       "12": SimpleNamespace(final_names=("b_R1.fastq.gz", "b_R2.fastq.gz"),
                                                             tmp_paths=(r1, r2))},
                               off_tile=None)
        with self.assertRaises(R.IntegrityError) as caught:
            self.checker.check_job("97", files, SimpleNamespace(tally={"written": {"1": 5, "12": 6}}))
        self.assertEqual(len(caught.exception.problems), 2)
        self.assertIn("2 problems in the output files", str(caught.exception))

    def test_a_single_problem_is_worded_in_the_singular(self):
        with self.assertRaisesRegex(R.IntegrityError, "^1 problem in the output files"):
            self.checker.check_job("97", self.tile_files(*self.raw_paths()), self.result(written=10))

    def test_finished_files_that_are_right_have_no_problem(self):
        manager, _ = self.run_new()
        self.assertEqual(self.checker.problems_in_finished_job("97", manager.folder.read_job_record("97")), [])
        self.assertEqual(self.checker.problems_in_finished_job("98", manager.folder.read_job_record("98")), [])

    def test_finished_files_that_were_damaged_are_found_although_their_size_is_unchanged(self):
        manager, _ = self.run_new()
        damage_in_the_middle(self.path("193_S193_R1_001.fastq.gz"))
        problems = self.checker.problems_in_finished_job("97", manager.folder.read_job_record("97"))
        self.assertEqual(len(problems), 1)
        self.assertIn("193_S193_R1_001.fastq.gz and 193_S193_R2_001.fastq.gz cannot be read", problems[0])

    def test_finished_files_with_a_wrong_count_in_the_record_are_found(self):
        manager, _ = self.run_new()
        record = manager.folder.read_job_record("97")
        record["files"]["97_S97_R1_001.fastq.gz"]["pairs"] = 4
        self.assertEqual(self.checker.problems_in_finished_job("97", record),
                         ["job 97: 97_S97_R1_001.fastq.gz and 97_S97_R2_001.fastq.gz hold 3 pairs, but the job wrote 4"])

    def test_a_record_that_lists_only_one_of_the_two_files_is_a_problem_not_a_crash(self):
        manager, _ = self.run_new()
        record = manager.folder.read_job_record("97")
        del record["files"]["97_S97_R2_001.fastq.gz"]
        self.assertIn("the record does not list both files", self.checker.problems_in_finished_job("97", record)[0])

    def test_the_check_costs_little_next_to_the_job(self):
        """Not a timing test: the pairs of a job are read once more, so the cost is the reader's, which was measured in slice B."""
        write_fastq_pair(self.raw, "97", JOB_97_CASES * 200)
        r1, r2 = self.raw_paths()
        self.assertEqual(R.count_pairs(r1, r2), (len(JOB_97_CASES) * 200, None))


class ManifestTests(ReportTestCase):
    def finished_manifest(self, **finisher_keywords):
        self.complete_run(**finisher_keywords)
        return sections(self.manifest_text())

    def test_the_manifest_has_every_section(self):
        self.assertEqual(list(self.finished_manifest()),
                         ["header", "samples", "jobs", "categories", "off_tile_regions", "off_tile_files", "links"])

    def test_the_header_says_how_the_run_was_made(self):
        header = "\n".join(self.finished_manifest()["header"])
        for expected in ("# tileseq_demux manifest", "# tool version: unknown", f"# git commit: {self.repository['commit']}",
                         "# bowtie2: bowtie2-align-s version 2.5.1-standin", f"# parameter sheet: {self.sheet_path}",
                         f"# raw FASTQ folder: {self.raw}", "# minimum coverage: 0.9",
                         "# tile rule: strict: each mate must overlap the tile by the minimum coverage",
                         "# strands: R1 forward strand only, R2 reverse strand only (as tileseq_mut without -rc)",
                         "# ambiguous pairs: dropped, written to no tile"):
            self.assertIn(expected, header)

    def test_the_header_names_the_tile_rule_that_was_used(self):
        self.settings = replace(self.settings, tile_rule="lies-in")
        manager, result = self.run_new(check=self.checker.check_job)
        self.finisher(manager).finish(result)
        header = "\n".join(sections(self.manifest_text())["header"])
        self.assertIn("# tile rule: lies-in: the pair goes to the tile it lies in, if tileseq_mut's own test passes", header)

    def test_the_header_says_so_when_both_strands_are_used(self):
        self.settings = replace(self.settings, both_strands=True, ambiguous="both", tool_version="0.1.0")
        manager, result = self.run_new(check=self.checker.check_job)
        self.finisher(manager).finish(result)
        header = "\n".join(sections(self.manifest_text())["header"])
        for expected in ("# strands: both strands for both mates (--rc, as tileseq_mut -rc)", "# tool version: 0.1.0",
                         "# ambiguous pairs: written to every tile that takes them"):
            self.assertIn(expected, header)

    def test_a_sample_row_for_every_sample_with_its_tile_and_pairs(self):
        rows = self.finished_manifest()["samples"]
        self.assertEqual(rows[0], ["sample", "job", "role", "tile", "r1_file", "r2_file", "pairs", "percent_of_job", "r1_bytes", "r2_bytes"])
        self.assertEqual([row[:8] for row in rows[1:]], [
            ["97", "97", "shared", "1", "97_S97_R1_001.fastq.gz", "97_S97_R2_001.fastq.gz", "3", "33.33"],
            ["193", "97", "unique", "12", "193_S193_R1_001.fastq.gz", "193_S193_R2_001.fastq.gz", "2", "22.22"],
            ["98", "98", "shared", "2", "98_S98_R1_001.fastq.gz", "98_S98_R2_001.fastq.gz", "2", "50.00"],
            ["194", "98", "unique", "11", "194_S194_R1_001.fastq.gz", "194_S194_R2_001.fastq.gz", "2", "50.00"]])

    def test_the_sizes_are_the_sizes_of_the_files(self):
        for row in self.finished_manifest()["samples"][1:]:
            self.assertEqual((int(row[8]), int(row[9])), (os.path.getsize(self.path(row[4])), os.path.getsize(self.path(row[5]))))

    def test_a_row_for_every_job_with_what_became_of_its_pairs(self):
        rows = self.finished_manifest()["jobs"]
        self.assertEqual(rows[0], ["job", "pairs_in", "assigned", "unassigned", "assigned_percent", "r1_aligned", "r2_aligned", "wall_seconds"])
        self.assertEqual([row[:7] for row in rows[1:]], [["97", "9", "5", "4", "55.56", "7", "7"], ["98", "4", "4", "0", "100.00", "4", "4"]])

    def test_the_categories_include_the_ones_that_are_empty(self):
        rows = self.finished_manifest()["categories"]
        self.assertEqual(rows[0], ["job", "category", "pairs", "percent_of_job"])
        self.assertEqual(rows[1:8], [["97", "assigned:1", "3", "33.33"], ["97", "assigned:12", "2", "22.22"],
                                     ["97", "r1_unmapped", "1", "11.11"], ["97", "r2_unmapped", "1", "11.11"],
                                     ["97", "both_unmapped", "1", "11.11"], ["97", "off_tile", "1", "11.11"],
                                     ["97", "ambiguous", "0", "0.00"]])
        self.assertIn(["98", "off_tile", "0", "0.00"], rows)

    def test_the_pairs_of_each_job_add_up_in_the_categories_table(self):
        rows = self.finished_manifest()["categories"][1:]
        for job, expected in (("97", 9), ("98", 4)):
            self.assertEqual(sum(int(row[2]) for row in rows if row[0] == job), expected)

    def test_the_off_tile_pairs_are_described_by_where_they_lie(self):
        rows = self.finished_manifest()["off_tile_regions"]
        self.assertEqual(rows, [["job", "region", "pairs", "percent_of_off_tile", "meaning"],
                                ["97", "6", "1", "100.00", "another tile of the sheet"]])

    def test_the_links_are_the_raw_files_that_are_not_pooled(self):
        rows = self.finished_manifest()["links"]
        self.assertEqual([row[0] for row in rows[1:]], ["99_S99_R1_001.fastq.gz", "99_S99_R2_001.fastq.gz",
                                                       "Undetermined_S0_R1_001.fastq.gz", "Undetermined_S0_R2_001.fastq.gz"])
        self.assertEqual(rows[1][1], os.path.join(self.raw, "99_S99_R1_001.fastq.gz"))

    def test_there_are_no_checksums_unless_they_were_asked_for(self):
        self.assertNotIn("r1_sha256", self.finished_manifest()["samples"][0])

    def test_checksums_are_the_same_when_the_same_input_is_run_again(self):
        def checksums_of_a_run(clock):
            with mock.patch("time.time", return_value=clock):                      # a different time for each run
                self.complete_run(checksums=True)
            return [row[-2:] for row in sections(self.manifest_text())["samples"][1:]]
        first = checksums_of_a_run(1_000_000_000.0)
        self.reset_output()
        self.assertEqual(checksums_of_a_run(1_000_000_100.0), first)

    def test_checksums_are_the_sha256_of_each_file(self):
        rows = self.finished_manifest(checksums=True)["samples"]
        self.assertEqual(rows[0][-2:], ["r1_sha256", "r2_sha256"])
        for row in rows[1:]:
            for name, checksum in ((row[4], row[10]), (row[5], row[11])):
                with open(self.path(name), "rb") as handle:
                    self.assertEqual(checksum, hashlib.sha256(handle.read()).hexdigest())

    def test_a_region_is_explained_and_the_tiles_are_in_numeric_order_before_the_other_labels(self):
        manifest = self.manifest_for_records(lambda records: records["97"]["tally"].update(
            off_tile_regions={"12": 1, "1": 2, "mixed": 1, "2": 1, "outside_tiles": 1, "6": 3}))
        self.assertEqual([row[1:] for row in manifest["off_tile_regions"][1:] if row[0] == "97"], [
            ["1", "2", "22.22", "this job's own tile, but the pair did not pass the tile test"],
            ["2", "1", "11.11", "another tile of the sheet"], ["6", "3", "33.33", "another tile of the sheet"],
            ["12", "1", "11.11", "this job's own tile, but the pair did not pass the tile test"],
            ["mixed", "1", "11.11", "the two mates lie in different places"],
            ["outside_tiles", "1", "11.11", "outside every tile of the sheet"]])

    def manifest_for_records(self, change):
        manager, _ = self.run_new()
        records = {job: manager.folder.read_job_record(job) for job in manager.plan.jobs}
        change(records)
        return sections(R.Manifest(manager.sheet, manager.plan, records, [("a", "b")]).render())

    def test_a_category_this_version_does_not_know_is_still_shown(self):
        manifest = self.manifest_for_records(lambda records: records["98"]["tally"]["categories"].update(
            {"something_new": 0}))
        self.assertIn(["98", "something_new", "0", "0.00"], manifest["categories"])

    def test_a_missing_job_record_is_refused_and_named(self):
        manager, _ = self.run_new()
        records = {job: manager.folder.read_job_record(job) for job in manager.plan.jobs}
        records["98"] = {}
        with self.assertRaisesRegex(R.ReportError, "no record for job.s. 98"):
            R.Manifest(manager.sheet, manager.plan, records, []).render()

    def test_a_record_whose_categories_do_not_add_up_is_refused(self):
        with self.assertRaisesRegex(R.ReportError, "job 97: its categories add up to 8, but 9 pairs came in"):
            self.manifest_for_records(lambda records: records["97"]["tally"]["categories"].update({"off_tile": 0}))

    def test_a_record_whose_assigned_and_unassigned_do_not_add_up_is_refused(self):
        with self.assertRaisesRegex(R.ReportError, "job 97: 6 assigned and 4 unassigned do not make 9 pairs"):
            self.manifest_for_records(lambda records: records["97"]["tally"].update(assigned=6))

    def test_every_record_that_does_not_add_up_is_listed(self):
        def break_both(records):
            records["97"]["tally"]["assigned"] = 6
            records["98"]["tally"]["categories"]["assigned:2"] = 9
        with self.assertRaises(R.ReportError) as caught:
            self.manifest_for_records(break_both)
        self.assertIn("job 97", str(caught.exception))
        self.assertIn("job 98", str(caught.exception))

    def test_a_record_that_lacks_a_file_is_refused_and_names_it(self):
        with self.assertRaisesRegex(R.ReportError, "job 97: its record has no entry for 97_S97_R1_001.fastq.gz or 97_S97_R2_001.fastq.gz"):
            self.manifest_for_records(lambda records: records["97"]["files"].pop("97_S97_R1_001.fastq.gz"))

    def test_the_manifest_is_the_same_every_time_it_is_made_from_the_same_records(self):
        manager, _ = self.run_new()
        records = {job: manager.folder.read_job_record(job) for job in manager.plan.jobs}
        first = R.Manifest(manager.sheet, manager.plan, records, [("a", "b")]).render()
        self.assertEqual(R.Manifest(manager.sheet, manager.plan, records, [("a", "b")]).render(), first)


class RunFinisherTests(ReportTestCase):
    def test_finishing_gives_a_complete_folder(self):
        manager, _ = self.complete_run()
        self.assertEqual(manager.folder.state, O.FolderState.COMPLETE)
        self.assertTrue(os.path.isfile(self.path(O.MANIFEST_NAME)))
        self.assertFalse(os.path.exists(self.path(O.MARKER_NAME)))
        self.assertTrue(os.path.islink(self.path("99_S99_R1_001.fastq.gz")))

    def test_the_run_record_says_what_tool_made_the_run(self):
        record = self.run_record(self.complete_run()[0])
        self.assertEqual((record["tool_version"], record["git_commit"], record["git_dirty"]), ("unknown", self.repository["commit"], False))
        self.assertRegex(record["python"], r"^\d+\.\d+\.\d+")
        self.assertEqual(record["manifest"], O.MANIFEST_NAME)

    def test_the_run_record_has_the_tool_version_when_there_is_one(self):
        self.settings = replace(self.settings, tool_version="0.1.0")
        self.assertEqual(self.run_record(self.complete_run()[0])["tool_version"], "0.1.0")

    def test_the_run_record_has_the_sheet_and_its_checksum(self):
        record = self.run_record(self.complete_run()[0])
        self.assertEqual(record["parameter_sheet"], {"path": self.sheet_path, "sha256": R.file_sha256(self.sheet_path)})

    def test_the_run_record_has_the_input_files_with_their_sizes_and_times(self):
        inputs = self.run_record(self.complete_run()[0])["inputs"]
        name = "97_S97_R1_001.fastq.gz"
        self.assertEqual(inputs["97"]["R1"]["name"], name)
        self.assertEqual(inputs["97"]["R1"]["size"], os.path.getsize(os.path.join(self.raw, name)))
        self.assertRegex(inputs["97"]["R1"]["modified"], r"^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d$")

    def test_the_run_record_has_the_totals_and_the_resources_of_each_job(self):
        record = self.run_record(self.complete_run()[0])
        self.assertEqual(record["totals"], {"pairs_in": 13, "assigned": 9, "unassigned": 4})
        self.assertEqual(sorted(record["jobs"]["97"]), ["assigned", "cpu_seconds", "pairs_in", "peak_rss_mb", "unassigned", "wall_seconds"])
        self.assertEqual(record["jobs"]["97"]["pairs_in"], 9)

    def test_the_run_record_keeps_what_the_manager_wrote_and_ends_complete(self):
        record = self.run_record(self.complete_run()[0])
        self.assertEqual(record["status"], "complete")
        self.assertEqual(record["settings"]["min_cover"], 0.9)
        self.assertEqual((record["jobs_complete"], record["jobs_total"]), (2, 2))

    def test_the_run_record_says_which_jobs_ran_now_and_which_were_skipped(self):
        self.failed_run("98")
        manager, result = self.resume(check=self.checker.check_job)
        self.finisher(manager).finish(result)
        record = self.run_record(manager)
        self.assertEqual((record["jobs_run"], record["jobs_skipped"]), (["98"], ["97"]))
        self.assertEqual(record["resumes"], 1)

    def test_the_run_record_says_whether_the_files_were_checked(self):
        record = self.run_record(self.complete_run()[0])
        self.assertEqual(record["verification"], {"new_files": "re-read before they got their final names", "finished_files": "size only"})

    def test_the_run_record_says_when_checking_was_switched_off(self):
        manager, result = self.run_new()
        self.finisher(manager, checker=None).finish(result)
        self.assertEqual(self.run_record(manager)["verification"]["new_files"], "not re-read (checking was switched off)")

    def test_the_run_record_says_when_every_file_was_re_read(self):
        self.settings = replace(self.settings, verify_all=True)
        self.assertEqual(self.run_record(self.complete_run()[0])["verification"]["finished_files"], "re-read (--verify-all)")

    def test_the_run_record_says_whether_there_are_checksums(self):
        self.assertFalse(self.run_record(self.complete_run()[0])["checksums"])
        self.reset_output()
        self.assertTrue(self.run_record(self.complete_run(checksums=True)[0])["checksums"])

    def test_the_command_is_recorded_when_given(self):
        self.assertEqual(self.run_record(self.complete_run(command=["tileseq_demux", "-p", "x.csv"])[0])["command"],
                         ["tileseq_demux", "-p", "x.csv"])

    def test_a_sheet_with_no_path_does_not_break_the_report(self):
        self.sheet = replace(self.sheet, path=None)
        record = self.run_record(self.complete_run()[0])
        self.assertEqual(record["parameter_sheet"], {"path": None, "sha256": None})
        self.assertIn("# parameter sheet: unknown", self.manifest_text())

    def test_a_sheet_whose_path_is_not_a_file_has_a_path_and_no_checksum(self):
        self.sheet = replace(self.sheet, path=os.path.join(self.root, "gone.csv"))
        record = self.run_record(self.complete_run()[0])
        self.assertEqual(record["parameter_sheet"], {"path": os.path.join(self.root, "gone.csv"), "sha256": None})

    def test_the_manifest_is_written_before_the_run_is_marked_complete(self):
        manager, result = self.run_new(check=self.checker.check_job)
        with mock.patch.object(O.OutputFolder, "write_report", side_effect=OSError("disk full")):
            with self.assertRaises(OSError):
                self.finisher(manager).finish(result)
        self.assertEqual(manager.folder.state, O.FolderState.INCOMPLETE)
        self.assertTrue(os.path.exists(self.path(O.MARKER_NAME)))
        self.assertEqual(self.run_record(manager)["status"], "running")
        self.assertFalse(os.path.lexists(self.path("99_S99_R1_001.fastq.gz")))             # nothing was linked

    def test_a_run_that_could_not_be_finished_can_be_resumed_and_finished(self):
        manager, result = self.run_new(check=self.checker.check_job)
        with mock.patch.object(O.OutputFolder, "write_report", side_effect=OSError("disk full")):
            with self.assertRaises(OSError):
                self.finisher(manager).finish(result)
        again, resumed = self.resume(check=self.checker.check_job)
        self.assertEqual((resumed.results, resumed.skipped), ([], ["97", "98"]))
        self.finisher(again).finish(resumed)
        self.assertEqual(again.folder.state, O.FolderState.COMPLETE)

    def test_a_job_with_no_record_stops_the_finishing_before_anything_is_written(self):
        manager, result = self.run_new(check=self.checker.check_job)
        os.remove(manager.folder.job_record_path("98"))
        with self.assertRaisesRegex(R.ReportError, "no record for job.s. 98"):
            self.finisher(manager).finish(result)
        self.assertFalse(os.path.exists(self.path(O.MANIFEST_NAME)))
        self.assertTrue(os.path.exists(self.path(O.MARKER_NAME)))

    def test_a_resumed_run_has_the_report_of_a_run_that_was_not_interrupted(self):
        self.failed_run("98")
        manager, result = self.resume(check=self.checker.check_job)
        self.finisher(manager).finish(result)
        resumed = sections(self.manifest_text())
        self.reset_output()
        self.complete_run()
        straight = sections(self.manifest_text())
        for title in ("categories", "off_tile_regions", "links"):
            self.assertEqual(resumed[title], straight[title], title)
        self.assertEqual([row[:8] for row in resumed["samples"]], [row[:8] for row in straight["samples"]])
        self.assertEqual([row[:7] for row in resumed["jobs"]], [row[:7] for row in straight["jobs"]])


class IntegrityInTheRunTests(ReportTestCase):
    def test_damaged_new_files_fail_the_job_before_they_get_their_names(self):
        def damage_then_check(job, files, result):
            damage_in_the_middle(files.tiles["1"].tmp_paths[0])
            self.checker.check_job(job, files, result)
        manager = self.manager(check=damage_then_check)
        with self.assertRaisesRegex(J.JobFailed, "job 97 failed: 1 problem in the output files") as caught:
            manager.run(O.RunMode.NEW)
        self.assertIsInstance(caught.exception.__cause__, R.IntegrityError)
        self.assertFalse(any(os.path.exists(self.path(name)) for name in FILES_97))
        self.assertEqual([name for name in os.listdir(self.out) if name.endswith(".tmp")], [])

    def test_an_integrity_error_is_described_in_its_own_words(self):
        self.assertEqual(J.describe_failure(R.IntegrityError(["a problem"])), "1 problem in the output files:\n  - a problem")

    def test_without_the_check_damaged_files_are_not_noticed_by_the_run(self):
        """The reason the check exists: the job's own checks only count, and the files still have the right size."""
        def damage(job, files, result):
            if job == "97":
                damage_in_the_middle(files.tiles["1"].tmp_paths[0])
        manager, result = self.run_new(check=damage)
        self.assertEqual(manager.folder.completed_jobs(), {"97", "98"})

    def test_verify_all_is_not_part_of_what_a_result_depends_on(self):
        inputs = {"R1": ["a_R1.fastq.gz", 1], "R2": ["a_R2.fastq.gz", 2]}
        first = J.job_fingerprint(self.sheet, self.sheet.groups[0], inputs, J.RunSettings(), "bowtie2")
        second = J.job_fingerprint(self.sheet, self.sheet.groups[0], inputs, J.RunSettings(verify_all=True), "bowtie2")
        self.assertEqual(first["digest"], second["digest"])


class VerifyAllTests(ReportTestCase):
    def interrupted_run(self):
        """Job 97 finished and job 98 failed, so there is something to resume."""
        with self.assertRaises(J.JobFailed):
            self.checked_manager(check=failing_for("98")).run(O.RunMode.NEW)

    def test_by_default_resume_trusts_the_size_of_a_finished_file(self):
        self.interrupted_run()
        damage_in_the_middle(self.path("193_S193_R1_001.fastq.gz"))
        result = self.checked_manager(verify_all=False).run(O.RunMode.RESUME)
        self.assertEqual(result.skipped, ["97"])                              # the damage went unnoticed

    def test_verify_all_re_reads_a_finished_file_and_refuses_when_it_is_damaged(self):
        self.interrupted_run()
        damage_in_the_middle(self.path("193_S193_R1_001.fastq.gz"))
        with self.assertRaisesRegex(J.ResumeRefused, "job 97: 193_S193_R1_001.fastq.gz and 193_S193_R2_001.fastq.gz cannot be read"):
            self.checked_manager(verify_all=True).run(O.RunMode.RESUME)

    def test_verify_all_accepts_finished_files_that_are_right(self):
        self.interrupted_run()
        result = self.checked_manager(verify_all=True).run(O.RunMode.RESUME)
        self.assertEqual(([item.job for item in result.results], result.skipped), (["98"], ["97"]))

    def test_a_refused_verify_all_changes_nothing(self):
        self.interrupted_run()
        damage_in_the_middle(self.path("193_S193_R1_001.fastq.gz"))
        before = self.names_in_out()
        with self.assertRaises(J.ResumeRefused):
            self.checked_manager(verify_all=True).run(O.RunMode.RESUME)
        self.assertEqual(self.names_in_out(), before)

    def test_the_cheap_checks_come_first_and_the_re_reading_is_skipped_when_a_file_is_missing(self):
        self.interrupted_run()
        os.remove(self.path("97_S97_R1_001.fastq.gz"))
        with self.assertRaises(J.ResumeRefused) as caught:
            self.checked_manager(verify_all=True).run(O.RunMode.RESUME)
        self.assertIn("is missing", str(caught.exception))
        self.assertNotIn("cannot be read", str(caught.exception))

    def test_without_a_finished_check_verify_all_does_nothing_more_than_the_size_check(self):
        self.interrupted_run()
        damage_in_the_middle(self.path("193_S193_R1_001.fastq.gz"))
        manager = self.manager(settings=replace(self.settings, verify_all=True))
        self.assertEqual(manager.run(O.RunMode.RESUME).skipped, ["97"])


if __name__ == "__main__":
    unittest.main()