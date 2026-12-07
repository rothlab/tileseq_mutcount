# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for the off-tile output (ticket 1.8): the pairs for which both mates aligned to the gene but that pass no tile's test
are written, when --off-tile is given, to an R1 and an R2 file for each index group, in the folder off_tile/ of the
output.

They cover the plan (names, kinds, the dry run), a run through the job manager (what is written, that the tile files are not
changed by it, what a failed job leaves and what --resume and --force do with the files) and the whole command (the manifest
table, the checksums, the header line). They use the stand-in for bowtie2 (standin_aligner.py): in its cases, job 97 has one
off-tile pair, called "off", and job 98 has none.

Run with:  python -m pytest tests/test_demux_off_tile.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import gzip
import hashlib
import os
import shutil
import unittest
from dataclasses import replace
from types import SimpleNamespace
from unittest import mock

from TileSeqDemux import jobs as J
from TileSeqDemux import naming
from TileSeqDemux import output as O
from TileSeqDemux import report as R
from TileSeqDemux.classify import Assignment, OFF_TILE, Tally
from TileSeqDemux.fastq import FastqPairReader, ReadPair, TileOutputs
from TileSeqDemux.sheet import SheetReader
from test_demux_cli import CliTestCase
from test_demux_jobs import FILES_97, FILES_98, RunTestCase, failing_for
from test_demux_report import damage_in_the_middle
from test_demux_sheet import make_sheet

def basenames(names):
    """The sorted file names without their folder."""
    return sorted(os.path.basename(name) for name in names)


OFF_97 = [os.path.join("off_tile", f"97_S97_off_tile_R{mate}_001.fastq.gz") for mate in (1, 2)]
OFF_98 = [os.path.join("off_tile", f"98_S98_off_tile_R{mate}_001.fastq.gz") for mate in (1, 2)]
RAW_NAMES = ["97_S97_R1_001.fastq.gz", "97_S97_R2_001.fastq.gz", "98_S98_R1_001.fastq.gz", "98_S98_R2_001.fastq.gz"]


def records(path):
    """The records of a gzipped FASTQ file, each as its four lines in one string."""
    with gzip.open(path, "rt") as handle:
        lines = handle.read().splitlines(keepends=True)
    return ["".join(lines[start:start + 4]) for start in range(0, len(lines), 4)]


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def table_of(manifest_text, title):
    """The rows of a manifest table as dicts."""
    block = manifest_text.split(f"## {title}\n", 1)[1].split("\n\n", 1)[0].splitlines()
    return [dict(zip(block[0].split("\t"), line.split("\t"))) for line in block[1:]]


class PlanTests(unittest.TestCase):
    def setUp(self):
        self.sheet = SheetReader().parse(make_sheet())

    def plan(self, **keywords):
        return O.OutputPlan.build(self.sheet, "/data/raw", RAW_NAMES, **keywords)

    def test_a_plan_has_no_off_tile_files_unless_they_are_asked_for(self):
        plan = self.plan()
        self.assertEqual((plan.has_off_tile, plan.off_tile_entries, plan.off_tile_files("97")), (False, (), ()))

    def test_every_job_gets_an_r1_and_an_r2_off_tile_file_named_after_its_shared_sample(self):
        plan = self.plan(off_tile=True)
        self.assertTrue(plan.has_off_tile)
        self.assertEqual([entry.name for entry in plan.off_tile_files("97")], OFF_97)
        self.assertEqual([entry.name for entry in plan.off_tile_files("98")], OFF_98)
        self.assertEqual({entry.kind for entry in plan.off_tile_entries}, {O.OFF_TILE_FILE})
        self.assertEqual({entry.job for entry in plan.off_tile_files("97")}, {"97"})

    def test_the_files_are_in_a_folder_of_their_own_so_that_tileseq_mut_does_not_see_them(self):
        for entry in self.plan(off_tile=True).off_tile_entries:
            self.assertEqual(os.path.dirname(entry.name), naming.OFF_TILE_FOLDER)
        self.assertEqual(naming.off_tile_file_name("97", 1), OFF_97[0])

    def test_the_tile_files_and_the_links_are_the_same_with_or_without_them(self):
        with_files, without = self.plan(off_tile=True), self.plan()
        self.assertEqual(with_files.tile_entries, without.tile_entries)
        self.assertEqual(with_files.links, without.links)
        self.assertEqual((with_files.jobs, with_files.raw_pairs), (without.jobs, without.raw_pairs))

    def test_the_files_of_a_job_are_its_tile_files_and_then_its_off_tile_files(self):
        plan = self.plan(off_tile=True)
        self.assertEqual([entry.name for entry in plan.job_files("97")],
                         [entry.name for entry in plan.tile_files("97")] + OFF_97)
        self.assertEqual(plan.written_entries, plan.tile_entries + plan.off_tile_entries)

    def test_an_off_tile_file_has_a_tmp_name_while_it_is_written(self):
        entry = self.plan(off_tile=True).off_tile_files("97")[0]
        self.assertEqual(entry.tmp_name, OFF_97[0] + ".tmp")

    def test_the_dry_run_says_where_the_off_tile_pairs_go(self):
        shown = self.plan(off_tile=True).describe()
        self.assertIn(f"  and the pairs that fit none of its tiles to {OFF_97[0]}, {OFF_97[1]}", shown)
        self.assertFalse([line for line in self.plan().describe() if "fit none" in line])

    def test_the_plan_survives_being_written_and_read_back(self):
        plan = self.plan(off_tile=True)
        again = O.OutputPlan.from_dict(plan.to_dict())
        self.assertEqual(again.entries, plan.entries)
        self.assertTrue(again.has_off_tile)


class OffTileRunTestCase(RunTestCase):
    """Runs of the job manager whose plan has the off-tile files, unless it is told not to."""

    def manager(self, sheet=None, settings=None, check=None, code_state=None, off_tile=True):
        sheet = sheet or self.sheet
        plan = O.OutputPlan.build(sheet, self.raw, sorted(os.listdir(self.raw)), off_tile=off_tile)
        return J.DemuxJobManager(sheet, plan, O.OutputFolder(self.out, plan), self.raw, settings or self.settings, check,
                                 code_state=code_state)

    def off_tile_folder(self):
        return sorted(os.listdir(self.path("off_tile")))

    def final_bytes(self, names):
        return {name: open(self.path(name), "rb").read() for name in names}


class JobTests(OffTileRunTestCase):
    def test_the_pair_that_fits_no_tile_is_in_the_off_tile_files_of_its_job(self):
        self.run_new()
        self.assertEqual(self.read_names(self.path(OFF_97[0])), ["off"])
        self.assertEqual(self.read_names(self.path(OFF_97[1])), ["off"])

    def test_a_job_with_no_such_pair_still_has_its_two_files_and_they_are_empty(self):
        self.run_new()
        for name in OFF_98:
            self.assertEqual(records(self.path(name)), [])

    def test_the_records_are_those_of_the_raw_files_byte_for_byte(self):
        self.run_new()
        for mate, name in enumerate(OFF_97, 1):
            raw = records(os.path.join(self.raw, f"97_S97_R{mate}_001.fastq.gz"))
            self.assertEqual(records(self.path(name)), [record for record in raw if record.startswith("@off__")])

    def test_only_the_off_tile_category_is_written_to_them(self):
        self.run_new()
        # job 97 has unmapped pairs as well, and they are not in it
        self.assertEqual(len(records(self.path(OFF_97[0]))), 1)

    def test_the_tile_files_are_the_same_bytes_with_and_without_the_off_tile_files(self):
        self.run_new()
        with_files = self.final_bytes(FILES_97 + FILES_98)
        shutil.rmtree(self.out)
        self.run_new(off_tile=False)
        self.assertEqual(self.final_bytes(FILES_97 + FILES_98), with_files)
        self.assertFalse(os.path.exists(self.path("off_tile")))

    def test_the_folder_has_no_tmp_file_left_and_the_off_tile_folder_holds_exactly_the_four_files(self):
        self.run_new()
        self.assertEqual(self.off_tile_folder(), basenames(OFF_97 + OFF_98))

    def test_the_job_record_lists_them_apart_from_the_tile_files(self):
        manager, _ = self.run_new()
        record = manager.folder.read_job_record("97")
        self.assertEqual(sorted(record["off_tile_files"]), OFF_97)
        self.assertEqual({info["pairs"] for info in record["off_tile_files"].values()}, {1})
        self.assertEqual(record["off_tile_files"][OFF_97[0]]["size"], os.path.getsize(self.path(OFF_97[0])))
        self.assertEqual(sorted(record["files"]), sorted(FILES_97))
        self.assertEqual(manager.folder.read_job_record("98")["off_tile_files"][OFF_98[0]]["pairs"], 0)

    def test_a_job_without_the_files_records_none(self):
        manager, _ = self.run_new(off_tile=False)
        self.assertEqual(manager.folder.read_job_record("97")["off_tile_files"], {})

    def test_the_run_record_and_the_fingerprint_say_whether_they_were_written(self):
        manager, _ = self.run_new()
        self.assertTrue(manager.folder.read_run_record()["settings"]["off_tile"])
        self.assertTrue(manager.folder.read_job_record("97")["fingerprint"]["components"]["off_tile"])
        shutil.rmtree(self.out)
        manager, _ = self.run_new(off_tile=False)
        self.assertFalse(manager.folder.read_job_record("97")["fingerprint"]["components"]["off_tile"])

    def test_the_fingerprint_depends_on_it(self):
        group = self.sheet.groups[0]
        inputs = {"R1": ["a", 1], "R2": ["b", 1]}
        on = J.job_fingerprint(self.sheet, group, inputs, self.settings, "bowtie2 2.5.5", off_tile=True)
        off = J.job_fingerprint(self.sheet, group, inputs, self.settings, "bowtie2 2.5.5")
        self.assertNotEqual(on["digest"], off["digest"])
        self.assertEqual(J.describe_differences(off["components"], on["components"]), ["off_tile was false, now true"])

    def test_a_count_that_disagrees_with_the_tally_is_a_failed_job(self):
        tally = Tally(["1", "12"])
        tally.add(Assignment(OFF_TILE))
        tally.add(Assignment(OFF_TILE))
        J.DemuxJob._check_counts(tally, SimpleNamespace(counts={"1": 0, "12": 0, OFF_TILE: 2}))
        with self.assertRaisesRegex(J.JobCheckError, "do not agree"):
            J.DemuxJob._check_counts(tally, SimpleNamespace(counts={"1": 0, "12": 0, OFF_TILE: 1}))

    def test_without_the_files_the_tally_alone_is_checked_as_before(self):
        tally = Tally(["1", "12"])
        tally.add(Assignment(OFF_TILE))
        J.DemuxJob._check_counts(tally, SimpleNamespace(counts={"1": 0, "12": 0}))


class FailureAndResumeTests(OffTileRunTestCase):
    def test_a_failed_job_leaves_no_tmp_file_and_no_final_off_tile_file_of_its_own(self):
        self.failed_run("98")
        self.assertEqual(self.off_tile_folder(), basenames(OFF_97))

    def test_the_finished_job_keeps_its_off_tile_files(self):
        self.failed_run("98")
        self.assertEqual(self.read_names(self.path(OFF_97[0])), ["off"])

    def test_keep_tmp_keeps_the_tmp_files_of_the_failed_job_including_its_off_tile_files(self):
        manager = self.manager(settings=replace(self.settings, keep_tmp=True), check=failing_for("98"))
        with self.assertRaises(J.JobFailed):
            manager.run(O.RunMode.NEW)
        self.assertEqual(self.off_tile_folder(), basenames(OFF_97) + basenames(name + ".tmp" for name in OFF_98))

    def test_resume_writes_the_off_tile_files_of_the_job_that_was_left_and_not_those_of_the_finished_one(self):
        self.failed_run("98")
        before = self.final_bytes(OFF_97)
        manager, result = self.resume()
        self.assertEqual([item.job for item in result.results], ["98"])
        self.assertEqual(self.final_bytes(OFF_97), before)
        self.assertEqual(self.off_tile_folder(), basenames(OFF_97 + OFF_98))

    def test_resume_removes_the_stray_off_tile_files_that_a_killed_run_leaves_for_an_unfinished_job(self):
        self.failed_run("98")
        stray_tmp, stray_final = self.path(OFF_98[0] + ".tmp"), self.path(OFF_98[1])
        for path in (stray_tmp, stray_final):
            with open(path, "wb") as handle:
                handle.write(b"half a file")
        self.resume()
        self.assertEqual(self.off_tile_folder(), basenames(OFF_97 + OFF_98))
        self.assertEqual([records(self.path(name)) for name in OFF_98], [[], []])

    def test_resume_without_the_files_removes_the_leftovers_of_an_unfinished_job(self):
        self.failed_run("97")                                         # the first job fails, so no job is finished
        stray = self.path(OFF_97[0] + ".tmp")
        with open(stray, "wb") as handle:
            handle.write(b"half a file")
        self.resume(off_tile=False)
        self.assertFalse(os.path.exists(stray))
        self.assertEqual(self.off_tile_folder(), [])

    def test_a_failure_part_way_through_the_renames_leaves_no_final_file_of_that_job(self):
        real_replace = os.replace

        def replace(source, target):
            if str(target).endswith(os.path.basename(OFF_97[1])):      # the last file of job 97 to get its name
                raise OSError("no space left on device")
            return real_replace(source, target)

        manager = self.manager()
        with mock.patch.object(O.os, "replace", side_effect=replace), self.assertRaises(J.JobFailed):
            manager.run(O.RunMode.NEW)
        leftovers = [name for name in FILES_97 + OFF_97 if os.path.exists(self.path(name))]
        self.assertEqual(leftovers, [])              # not even the file that was renamed before the failure
        self.assertEqual(self.off_tile_folder(), [])

    def test_resume_is_refused_if_the_run_would_no_longer_write_them(self):
        self.failed_run("98")
        with self.assertRaises(J.ResumeRefused) as caught:
            self.resume(off_tile=False)
        self.assertIn("job 97: off_tile was true, now false", str(caught.exception))

    def test_resume_is_refused_if_a_finished_job_has_lost_an_off_tile_file(self):
        self.failed_run("98")
        os.remove(self.path(OFF_97[0]))
        with self.assertRaises(J.ResumeRefused) as caught:
            self.resume()
        self.assertIn(f"job 97: {OFF_97[0]} is missing", str(caught.exception))

    def test_resume_is_refused_if_an_off_tile_file_of_a_finished_job_has_changed_size(self):
        self.failed_run("98")
        with open(self.path(OFF_97[1]), "ab") as handle:
            handle.write(b"x")
        with self.assertRaisesRegex(J.ResumeRefused, "has .* bytes, not the .* recorded"):
            self.resume()

    def test_force_without_the_off_tile_files_removes_those_of_the_earlier_run(self):
        self.run_new()
        manager = self.manager(off_tile=False)
        manager.run(O.RunMode.FORCE)
        self.assertEqual(self.off_tile_folder(), [])

    def test_force_with_them_writes_them_again(self):
        self.run_new(off_tile=False)
        self.manager().run(O.RunMode.FORCE)
        self.assertEqual(self.read_names(self.path(OFF_97[0])), ["off"])


class IntegrityTests(OffTileRunTestCase):
    def write_pairs(self, directory, name, count):
        r1, r2 = (os.path.join(directory, f"{name}_R{mate}.fastq.gz") for mate in (1, 2))
        with TileOutputs({"x": (r1, r2)}) as outputs:
            for number in range(count):
                record = f"@read{number} 1\nACGT\n+\nIIII\n".encode()
                outputs.write("x", ReadPair(f"read{number}".encode(), record, record))
        return r1, r2

    def job_files(self, tmp_paths):
        names = ("off_tile/x_R1.fastq.gz", "off_tile/x_R2.fastq.gz")
        return SimpleNamespace(tiles={}, off_tile=SimpleNamespace(final_names=names, tmp_paths=tmp_paths))

    def result(self, off_tile_pairs):
        return SimpleNamespace(tally={"written": {}, "categories": {"off_tile": off_tile_pairs}})

    def test_new_off_tile_files_with_the_right_count_pass(self):
        paths = self.write_pairs(self.root, "good", 3)
        R.IntegrityChecker(self.root).check_job("97", self.job_files(paths), self.result(3))

    def test_a_count_that_disagrees_with_the_job_is_refused_and_names_the_files(self):
        paths = self.write_pairs(self.root, "short", 2)
        with self.assertRaises(R.IntegrityError) as caught:
            R.IntegrityChecker(self.root).check_job("97", self.job_files(paths), self.result(3))
        self.assertIn("off_tile/x_R1.fastq.gz and off_tile/x_R2.fastq.gz hold 2 pairs, but the job wrote 3",
                      str(caught.exception))

    def test_a_damaged_new_off_tile_file_is_refused(self):
        paths = self.write_pairs(self.root, "damaged", 5)
        damage_in_the_middle(paths[0])
        with self.assertRaisesRegex(R.IntegrityError, "cannot be read as a pair of FASTQ files"):
            R.IntegrityChecker(self.root).check_job("97", self.job_files(paths), self.result(5))

    def test_finished_off_tile_files_that_are_right_have_no_problem(self):
        manager, _ = self.run_new()
        checker = R.IntegrityChecker(self.out)
        self.assertEqual(checker.problems_in_finished_job("97", manager.folder.read_job_record("97")), [])

    def test_a_damaged_finished_off_tile_file_is_found_by_the_verification_of_a_resume(self):
        manager, _ = self.run_new()
        damage_in_the_middle(self.path(OFF_97[0]))
        problems = R.IntegrityChecker(self.out).problems_in_finished_job("97", manager.folder.read_job_record("97"))
        self.assertEqual(len(problems), 1)
        self.assertIn(f"{OFF_97[0]} and {OFF_97[1]} cannot be read", problems[0])

    def test_the_off_tile_files_do_not_confuse_the_check_of_the_tile_files(self):
        manager, _ = self.run_new()
        record = manager.folder.read_job_record("98")
        self.assertEqual(R.IntegrityChecker(self.out).problems_in_finished_job("98", record), [])

    def test_the_manifest_refuses_a_job_whose_off_tile_files_disagree_with_its_category(self):
        manager, _ = self.run_new()
        records = {job: manager.folder.read_job_record(job) for job in manager.plan.jobs}
        records["97"]["off_tile_files"][OFF_97[0]]["pairs"] = 5
        with self.assertRaisesRegex(R.ReportError, "job 97: its off-tile files hold 5 and 1 pairs, but the job counted 1"):
            R.Manifest(self.sheet, manager.plan, records, []).render()


class CommandTests(CliTestCase):
    """The whole command. The off-tile files are written only when --off-tile is given."""

    def interrupted_off_tile_run(self):
        """A run with --off-tile in which job 98 failed, so the folder is unfinished and job 97 is complete."""
        with mock.patch.object(J.DemuxJobManager, "_run_and_commit", autospec=True, side_effect=self.fail_second_job()):
            code, _, _ = self.run_command("--off-tile")
        self.assertEqual(code, 1)

    def test_by_default_the_off_tile_pairs_are_only_counted(self):
        code, _, err = self.run_command()
        self.assertEqual((code, err), (0, ""))
        self.assertFalse(os.path.exists(self.path("off_tile")))
        categories = {(row["job"], row["category"]): row["pairs"] for row in table_of(self.manifest_text(), "categories")}
        self.assertEqual(categories[("97", "off_tile")], "1")

    def test_with_the_option_the_command_writes_the_off_tile_files(self):
        code, _, err = self.run_command("--off-tile")
        self.assertEqual((code, err), (0, ""))
        self.assertEqual(len(records(self.path(OFF_97[0]))), 1)
        self.assertEqual(records(self.path(OFF_98[0])), [])

    def test_the_off_tile_files_are_not_directly_in_the_folder_that_tileseq_mut_reads(self):
        self.run_command("--off-tile")
        top_level = [name for name in os.listdir(self.out) if name.endswith(naming.SUFFIX)]
        self.assertFalse([name for name in top_level if "off_tile" in name])

    def test_the_dry_run_shows_the_files_only_with_the_option(self):
        _, shown, _ = self.run_command("--dry-run")
        self.assertNotIn("fit none of its tiles", shown)
        _, shown, _ = self.run_command("--dry-run", "--off-tile")
        self.assertIn(f"and the pairs that fit none of its tiles to {OFF_97[0]}, {OFF_97[1]}", shown)
        self.assertFalse(os.path.exists(self.out))

    def test_the_manifest_has_a_row_for_each_job_that_wrote_them(self):
        self.run_command("--off-tile")
        rows = table_of(self.manifest_text(), "off_tile_files")
        self.assertEqual([(row["job"], row["r1_file"], row["r2_file"], row["pairs"]) for row in rows],
                         [("97", OFF_97[0], OFF_97[1], "1"), ("98", OFF_98[0], OFF_98[1], "0")])
        self.assertEqual(rows[0]["percent_of_job"], "11.11")                       # 1 of the 9 pairs of job 97
        self.assertEqual(int(rows[0]["r1_bytes"]), os.path.getsize(self.path(OFF_97[0])))
        self.assertEqual(int(rows[0]["r2_bytes"]), os.path.getsize(self.path(OFF_97[1])))

    def test_the_off_tile_pairs_of_the_table_are_the_off_tile_category_of_the_job(self):
        self.run_command("--off-tile")
        text = self.manifest_text()
        categories = {(row["job"], row["category"]): row["pairs"] for row in table_of(text, "categories")}
        for row in table_of(text, "off_tile_files"):
            self.assertEqual(row["pairs"], categories[(row["job"], "off_tile")])

    def test_the_manifest_table_is_there_but_empty_without_the_option(self):
        self.run_command()
        self.assertEqual(table_of(self.manifest_text(), "off_tile_files"), [])
        self.assertIn("## off_tile_files\njob\tr1_file\tr2_file", self.manifest_text())

    def test_the_header_says_whether_the_off_tile_pairs_were_written(self):
        self.run_command("--off-tile")
        self.assertIn("# off-tile pairs: written to off_tile/\n", self.manifest_text())
        shutil.rmtree(self.out)
        self.run_command()
        self.assertIn("# off-tile pairs: counted, not written\n", self.manifest_text())

    def test_checksums_cover_the_off_tile_files(self):
        self.run_command("--off-tile", "--checksums")
        rows = table_of(self.manifest_text(), "off_tile_files")
        self.assertEqual(rows[0]["r1_sha256"], sha256(self.path(OFF_97[0])))
        self.assertEqual(rows[0]["r2_sha256"], sha256(self.path(OFF_97[1])))
        self.assertEqual(rows[1]["r1_sha256"], sha256(self.path(OFF_98[0])))

    def test_without_checksums_the_table_has_no_checksum_columns(self):
        self.run_command("--off-tile")
        self.assertNotIn("r1_sha256", self.manifest_text().split("## off_tile_files\n", 1)[1].split("\n", 1)[0])

    def test_the_run_is_otherwise_the_same_with_and_without_the_option(self):
        self.run_command("--off-tile")
        first = {name: sha256(self.path(name)) for name in FILES_97 + FILES_98}
        shutil.rmtree(self.out)
        self.run_command()
        self.assertEqual({name: sha256(self.path(name)) for name in FILES_97 + FILES_98}, first)

    def test_resume_with_the_other_choice_is_refused_in_both_directions_and_says_what_changed(self):
        self.interrupted_run()
        code, _, err = self.run_command("--resume", "--off-tile")
        self.assertEqual(code, 1)
        self.assertIn("off_tile was false, now true", err)
        shutil.rmtree(self.out)
        self.interrupted_off_tile_run()
        code, _, err = self.run_command("--resume")
        self.assertEqual(code, 1)
        self.assertIn("off_tile was true, now false", err)

    def test_resume_finishes_the_off_tile_files_of_the_rest(self):
        self.interrupted_off_tile_run()
        code, out, _ = self.run_command("--resume", "--off-tile")
        self.assertEqual(code, 0)
        self.assertIn("run complete: 1 job(s) run now, 1 already complete", out)
        self.assertEqual(sorted(os.listdir(self.path("off_tile"))), basenames(OFF_97 + OFF_98))

    def test_verify_all_refuses_a_damaged_finished_off_tile_file_that_has_its_size(self):
        self.interrupted_off_tile_run()
        damage_in_the_middle(self.path(OFF_97[0]))
        code, _, err = self.run_command("--resume", "--off-tile", "--verify-all")
        self.assertEqual(code, 1)
        self.assertIn(f"{OFF_97[0]} and {OFF_97[1]} cannot be read", err)

    def test_force_without_the_option_removes_the_off_tile_files_of_the_earlier_run(self):
        self.run_command("--off-tile")
        self.assertEqual(self.run_command("--force")[0], 0)
        self.assertEqual(sorted(os.listdir(self.path("off_tile"))), [])

    def test_the_help_names_the_option_and_says_it_is_off_unless_given(self):
        parser = __import__("TileSeqDemux.cli", fromlist=["DemuxLauncher"]).DemuxLauncher().build_parser()
        self.assertIn("--off-tile", parser.format_help())
        self.assertFalse(parser.parse_args(self.command()).off_tile)
        self.assertTrue(parser.parse_args(self.command("--off-tile")).off_tile)


if __name__ == "__main__":
    unittest.main()
