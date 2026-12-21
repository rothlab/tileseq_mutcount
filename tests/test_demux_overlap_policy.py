# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for what is done with a pair that more than one tile takes (ticket 3.2): `both`, which writes the pair to the files
of every tile that takes it, is the default of the `overlap` rule, `drop` stays as an option and is still the default of
the `strict` rule. The tally counts, for each tile, the pairs that were written to it and to another tile as well, the run
record and the fingerprint of a job say which policy was used, and a resume with the other policy is refused.

The pairs are those of tests/test_demux_overlap_rule.py (the AAT geometry: tile 3 and tile 9 are the job); the job tests use
the plate's geometry of the older job tests (tile 1 and tile 12) with the stand-in aligner.

Run with:  python -m pytest tests/test_demux_overlap_policy.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import gzip
import io
import os
import unittest
from dataclasses import replace

from TileSeqDemux import classify as C
from TileSeqDemux import cli as CLI
from TileSeqDemux import jobs as J
from TileSeqDemux import naming
from TileSeqDemux import output as O
from TileSeqDemux.sheet import Tile
from test_demux_cli import CliTestCase
from test_demux_jobs import RunTestCase, failing_for
from test_demux_overlap_rule import ALL_TILES, CDS_START, JOB, PAIRS, mate

PAIR_OVER_BOTH = PAIRS[5]            # R1 over tile 3 and R2 over tile 9: the pair that overlap gives to both tiles


def classifier(tile_rule, tiles=None, regions=True, **keywords):
    return C.PairClassifier(tiles or JOB, CDS_START, 0.9, regions=ALL_TILES if regions else None, tile_rule=tile_rule,
                            **keywords)


class DefaultPolicyTests(unittest.TestCase):
    def test_the_default_policy_of_each_rule(self):
        self.assertEqual(C.DEFAULT_POLICY, {"strict": "drop", "lies-in": "drop", "overlap": "both"})

    def test_every_rule_has_a_default_policy_that_exists(self):
        self.assertEqual(sorted(C.DEFAULT_POLICY), sorted(C.RULES))
        for rule, policy in C.DEFAULT_POLICY.items():
            with self.subTest(rule):
                self.assertIn(policy, C.POLICIES)

    def test_a_pair_over_two_tiles_goes_to_both_under_overlap_when_no_policy_is_asked_for(self):
        got = classifier(C.OVERLAP).classify(PAIR_OVER_BOTH[1], PAIR_OVER_BOTH[2])
        self.assertEqual((got.category, got.tiles), (C.AMBIGUOUS, ("3", "9")))

    def test_drop_stays_an_option_of_the_overlap_rule(self):
        got = classifier(C.OVERLAP, ambiguous="drop").classify(PAIR_OVER_BOTH[1], PAIR_OVER_BOTH[2])
        self.assertEqual((got.category, got.tiles), (C.AMBIGUOUS, ()))

    def test_both_asked_for_is_what_no_policy_gives_under_overlap(self):
        pairs = [(pair[1], pair[2]) for pair in PAIRS]
        asked, default = classifier(C.OVERLAP, ambiguous="both"), classifier(C.OVERLAP)
        self.assertEqual([default.classify(*pair) for pair in pairs], [asked.classify(*pair) for pair in pairs])

    def test_the_strict_rule_still_drops_a_pair_that_two_tiles_take_when_no_policy_is_asked_for(self):
        twins = [Tile("3", 72, 109), Tile("30", 72, 109)]           # the same numbers twice: both take a pair inside
        got = classifier(C.STRICT, tiles=twins, regions=False).classify(mate(194), mate(197))
        self.assertEqual((got.category, got.tiles), (C.AMBIGUOUS, ()))

    def test_the_strict_rule_can_be_asked_for_both(self):
        twins = [Tile("3", 72, 109), Tile("30", 72, 109)]
        got = classifier(C.STRICT, tiles=twins, regions=False, ambiguous="both").classify(mate(194), mate(197))
        self.assertEqual((got.category, got.tiles), (C.AMBIGUOUS, ("3", "30")))

    def test_a_policy_that_does_not_exist_is_refused_and_a_missing_one_is_not(self):
        with self.assertRaisesRegex(ValueError, r"ambiguous must be one of \['both', 'drop'\], not 'sometimes'"):
            classifier(C.OVERLAP, ambiguous="sometimes")
        for rule in C.RULES:
            classifier(rule, ambiguous=None)

    def test_a_pair_that_one_tile_takes_is_not_changed_by_the_policy(self):
        for ambiguous in (None, "drop", "both"):
            with self.subTest(ambiguous=ambiguous):
                got = classifier(C.OVERLAP, ambiguous=ambiguous).classify(PAIRS[0][1], PAIRS[0][2])
                self.assertEqual((got.category, got.tiles), ("assigned:3", ("3",)))


class SettingsTests(unittest.TestCase):
    def test_no_policy_is_stored_when_none_is_given(self):
        self.assertIsNone(J.RunSettings().ambiguous)

    def test_the_policy_follows_the_tile_rule(self):
        for rule, policy in (("lies-in", "drop"), ("strict", "drop"), ("overlap", "both")):
            with self.subTest(rule):
                self.assertEqual(J.RunSettings(tile_rule=rule).policy, policy)

    def test_the_default_settings_still_drop(self):
        self.assertEqual(J.RunSettings().policy, "drop")

    def test_a_policy_that_is_asked_for_wins_over_the_default(self):
        self.assertEqual(J.RunSettings(tile_rule="overlap", ambiguous="drop").policy, "drop")
        self.assertEqual(J.RunSettings(tile_rule="strict", ambiguous="both").policy, "both")

    def test_changing_the_rule_of_settings_changes_the_default_policy(self):
        self.assertEqual(replace(J.RunSettings(), tile_rule="overlap").policy, "both")
        self.assertEqual(replace(J.RunSettings(tile_rule="overlap"), tile_rule="strict").policy, "drop")

    def test_no_policy_is_not_a_problem(self):
        J.check_settings(J.RunSettings())
        J.check_settings(J.RunSettings(tile_rule="overlap"))

    def test_a_policy_that_does_not_exist_is_a_problem_and_names_the_choices(self):
        with self.assertRaisesRegex(J.SettingsError, "ambiguous must be one of both, drop, not 'sometimes'"):
            J.check_settings(J.RunSettings(ambiguous="sometimes"))

    def test_an_unknown_rule_is_the_only_problem_when_no_policy_is_given(self):
        message = "tile_rule must be one of strict, lies-in, overlap, not 'loose'"
        with self.assertRaisesRegex(J.SettingsError, message) as caught:
            J.check_settings(J.RunSettings(tile_rule="loose"))
        self.assertNotIn("ambiguous", str(caught.exception))


class ParserTests(unittest.TestCase):
    def parse(self, *extra):
        return CLI.DemuxLauncher().build_parser().parse_args(["-p", "a", "-f", "b", "-o", "c", *extra])

    def test_no_policy_is_the_default_so_that_the_rule_decides(self):
        self.assertIsNone(self.parse().ambiguous)
        self.assertIsNone(self.parse("--tile-rule", "overlap").ambiguous)

    def test_a_policy_can_be_asked_for(self):
        self.assertEqual(self.parse("--ambiguous", "drop").ambiguous, "drop")
        self.assertEqual(self.parse("--ambiguous", "both").ambiguous, "both")

    def test_a_policy_that_does_not_exist_is_refused(self):
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as caught:
                self.parse("--ambiguous", "sometimes")
        self.assertEqual(caught.exception.code, 2)

    def test_the_help_says_which_policy_each_rule_has(self):
        text = " ".join(CLI.DemuxLauncher().build_parser().format_help().split())
        self.assertIn("default: both with overlap, drop with strict", text)


class FingerprintTests(RunTestCase):
    INPUTS = {"R1": ["a_R1.fastq.gz", 100], "R2": ["a_R2.fastq.gz", 200]}

    def fingerprint(self, settings):
        return J.job_fingerprint(self.sheet, self.sheet.groups[0], self.INPUTS, settings, "bowtie2 2.5.1")

    def test_the_default_policy_of_overlap_has_the_digest_of_both(self):
        self.assertEqual(self.fingerprint(J.RunSettings(tile_rule="overlap"))["digest"],
                         self.fingerprint(J.RunSettings(tile_rule="overlap", ambiguous="both"))["digest"])

    def test_the_other_policy_changes_the_digest(self):
        self.assertNotEqual(self.fingerprint(J.RunSettings(tile_rule="overlap"))["digest"],
                            self.fingerprint(J.RunSettings(tile_rule="overlap", ambiguous="drop"))["digest"])

    def test_the_fingerprint_names_the_policy_that_was_used_and_not_the_missing_one(self):
        self.assertEqual(self.fingerprint(J.RunSettings(tile_rule="overlap"))["components"]["ambiguous"], "both")
        self.assertEqual(self.fingerprint(J.RunSettings())["components"]["ambiguous"], "drop")
        self.assertEqual(self.fingerprint(J.RunSettings(tile_rule="strict"))["components"]["ambiguous"], "drop")


class TallyTests(unittest.TestCase):
    @staticmethod
    def fill(tiles, *assignments):
        tally = C.Tally(tiles)
        for assignment in assignments:
            tally.add(assignment)
        return tally

    def test_a_pair_written_to_one_tile_is_not_shared(self):
        tally = self.fill(["1", "12"], C.Assignment("assigned:1", ("1",)))
        self.assertEqual((tally.written, tally.shared), ({"1": 1, "12": 0}, {"1": 0, "12": 0}))

    def test_a_pair_written_to_two_tiles_is_shared_for_each_of_them(self):
        tally = self.fill(["1", "12"], C.Assignment("ambiguous", ("1", "12")))
        self.assertEqual((tally.written, tally.shared), ({"1": 1, "12": 1}, {"1": 1, "12": 1}))

    def test_a_dropped_pair_is_written_nowhere_and_is_not_shared(self):
        tally = self.fill(["1", "12"], C.Assignment("ambiguous"))
        self.assertEqual((tally.written, tally.shared, tally.no_tile), ({"1": 0, "12": 0}, {"1": 0, "12": 0}, 1))

    def test_the_tiles_of_a_job_of_three_are_counted_each_by_itself(self):
        tally = self.fill(["1", "2", "3"], C.Assignment("ambiguous", ("1", "2")), C.Assignment("ambiguous", ("2", "3")),
                          C.Assignment("ambiguous", ("1", "2", "3")), C.Assignment("assigned:1", ("1",)))
        self.assertEqual(tally.written, {"1": 3, "2": 3, "3": 2})
        self.assertEqual(tally.shared, {"1": 2, "2": 3, "3": 2})

    def test_the_pairs_shared_are_part_of_the_pairs_written(self):
        tally = self.fill(["1", "12"], C.Assignment("assigned:1", ("1",)), C.Assignment("ambiguous", ("1", "12")))
        for tile in ("1", "12"):
            self.assertLessEqual(tally.shared[tile], tally.written[tile])

    def test_the_summary_has_a_number_for_every_tile_of_the_job_and_stays_plain(self):
        summary = self.fill(["1", "12"]).summary()
        self.assertEqual(summary["shared"], {"1": 0, "12": 0})
        self.assertEqual(list(summary), ["pairs_in", "assigned", "unassigned", "categories", "written", "shared", "no_tile",
                                         "off_tile_regions"])

    def test_the_seven_pairs_give_one_shared_pair_for_each_tile_with_the_default_policy(self):
        tally = C.Tally(["3", "9"])
        one = classifier(C.OVERLAP)
        for pair in PAIRS:
            tally.add(one.classify(pair[1], pair[2]))
        self.assertEqual(tally.summary()["shared"], {"3": 1, "9": 1})
        self.assertEqual(tally.summary()["written"], {"3": 5, "9": 2})

    def test_with_drop_the_seven_pairs_share_nothing(self):
        tally = C.Tally(["3", "9"])
        one = classifier(C.OVERLAP, ambiguous="drop")
        for pair in PAIRS:
            tally.add(one.classify(pair[1], pair[2]))
        self.assertEqual(tally.summary()["shared"], {"3": 0, "9": 0})
        self.assertEqual(tally.summary()["written"], {"3": 4, "9": 1})


class JobTests(RunTestCase):
    """The raw reads of the job tests of ticket 3.1 (tile 1 is CDS 4 to 39 and tile 12 is CDS 1117 to 1188); the pair
    'mixed' has R1 in tile 12 and R2 in tile 1, so the overlap rule gives it to both tiles."""
    CASES = [("full", (1227, "72M", 72), (1227, "72M", 72)),
             ("short", (1204, "70M81S", 151), (1204, "70M81S", 151)),
             ("neighbour", (1200, "41M110S", 151), (1200, "41M110S", 151)),
             ("mixed", (1227, "72M", 72), (114, "36M", 36)),
             ("far", (1360, "72M", 72), (1360, "72M", 72))]

    def manager(self, sheet=None, settings=None, check=None, code_state=None):
        """As the helper of the older job tests, with the off-tile files switched on."""
        sheet = sheet or self.sheet
        plan = O.OutputPlan.build(sheet, self.raw, sorted(os.listdir(self.raw)), off_tile=True)
        return J.DemuxJobManager(sheet, plan, O.OutputFolder(self.out, plan), self.raw, settings or self.settings, check,
                                 code_state=code_state)

    def run_with(self, **settings):
        for mate_number in (1, 2):
            with gzip.open(os.path.join(self.raw, f"97_S97_R{mate_number}_001.fastq.gz"), "wt") as handle:
                for label, first, second in self.CASES:
                    position, cigar, length = (first, second)[mate_number - 1]
                    name = f"{label}__m1-{first[0]}-{first[1]}__m2-{second[0]}-{second[1]}"
                    handle.write(f"@{name} {mate_number}:N:0:AAAA\n{('ACGT' * 100)[:length]}\n+\n{'I' * length}\n")
        _, result = self.run_new(settings=replace(self.settings, tile_rule="overlap", **settings))
        return result.results[0].tally

    def names(self, mate_number, sample):
        return self.read_names(self.path(f"{sample}_S{sample}_R{mate_number}_001.fastq.gz"))

    def off_tile_names(self, mate_number):
        return self.read_names(self.path(naming.off_tile_file_name("97", mate_number)))

    def test_the_default_writes_the_pair_over_two_tiles_to_both_files_in_the_order_of_the_raw_file(self):
        tally = self.run_with()
        for mate_number in (1, 2):
            self.assertEqual(self.names(mate_number, "193"), ["full", "short", "neighbour", "mixed"])
            self.assertEqual(self.names(mate_number, "97"), ["mixed"])
        self.assertEqual(tally["written"], {"1": 1, "12": 4})
        self.assertEqual(tally["shared"], {"1": 1, "12": 1})

    def test_the_same_record_is_written_to_each_file(self):
        self.run_with()
        records = []
        for sample in ("97", "193"):
            with gzip.open(self.path(f"{sample}_S{sample}_R1_001.fastq.gz"), "rt") as handle:
                records.append([block for block in handle.read().split("@")[1:] if block.startswith("mixed__")])
        self.assertEqual(len(records[0]), 1)
        self.assertEqual(records[0], records[1])

    def test_the_off_tile_files_hold_only_the_pairs_that_go_to_no_tile(self):
        tally = self.run_with()
        for mate_number in (1, 2):
            self.assertEqual(self.off_tile_names(mate_number), ["far"])
        self.assertEqual(tally["no_tile"], 1)

    def test_with_drop_the_pair_is_in_no_tile_file_and_in_the_off_tile_files(self):
        tally = self.run_with(ambiguous="drop")
        for mate_number in (1, 2):
            self.assertEqual(self.names(mate_number, "97"), [])
            self.assertEqual(self.names(mate_number, "193"), ["full", "short", "neighbour"])
            self.assertEqual(self.off_tile_names(mate_number), ["mixed", "far"])
        self.assertEqual((tally["written"], tally["shared"], tally["no_tile"]), ({"1": 0, "12": 3}, {"1": 0, "12": 0}, 2))

    def test_every_pair_is_in_a_tile_file_or_in_an_off_tile_file(self):
        tally = self.run_with()
        in_tile_files = tally["written"]["1"] + tally["written"]["12"] - tally["shared"]["1"]
        self.assertEqual(in_tile_files + tally["no_tile"], tally["pairs_in"])

    def test_the_integrity_check_of_the_job_accepts_pairs_written_twice(self):
        self.run_with()
        self.assertEqual(self.tmp_files(), [])


class ResumeTests(RunTestCase):
    def overlap(self, **keywords):
        return replace(self.settings, tile_rule="overlap", **keywords)

    def failed_overlap_run(self, **keywords):
        manager = self.manager(settings=self.overlap(**keywords), check=failing_for("98"))
        with self.assertRaises(J.JobFailed):
            manager.run(O.RunMode.NEW)

    def test_a_run_with_the_default_policy_is_not_resumed_with_the_other_policy(self):
        self.failed_overlap_run()
        with self.assertRaisesRegex(J.ResumeRefused, "ambiguous was .both., now .drop."):
            self.resume(settings=self.overlap(ambiguous="drop"))

    def test_a_run_with_drop_is_not_resumed_with_the_default_policy(self):
        self.failed_overlap_run(ambiguous="drop")
        with self.assertRaisesRegex(J.ResumeRefused, "ambiguous was .drop., now .both."):
            self.resume(settings=self.overlap())

    def test_asking_for_the_default_policy_by_name_is_the_same_as_not_asking(self):
        self.failed_overlap_run()
        _, result = self.resume(settings=self.overlap(ambiguous="both"))
        self.assertEqual([item.job for item in result.results], ["98"])

    def test_a_resume_with_the_same_settings_is_accepted(self):
        self.failed_overlap_run()
        _, result = self.resume(settings=self.overlap())
        self.assertEqual([item.job for item in result.results], ["98"])

    def test_a_run_started_with_one_rule_is_not_resumed_with_the_default_policy_of_another(self):
        manager = self.manager(check=failing_for("98"))                 # lies-in, which drops
        with self.assertRaises(J.JobFailed):
            manager.run(O.RunMode.NEW)
        with self.assertRaises(J.ResumeRefused):
            self.resume(settings=self.overlap())


class RunTests(CliTestCase):
    def policy_in_the_record(self):
        return self.run_record()["settings"]["ambiguous"]

    def test_the_default_rule_still_drops_and_says_so(self):
        self.run_command()
        self.assertEqual(self.policy_in_the_record(), "drop")
        self.assertIn("# ambiguous pairs: dropped, written to no tile", self.manifest_text())

    def test_the_overlap_rule_writes_to_both_by_default_and_says_so(self):
        code, _, err = self.run_command("--tile-rule", "overlap")
        self.assertEqual((code, err), (0, ""))
        self.assertEqual(self.policy_in_the_record(), "both")
        self.assertIn("# ambiguous pairs: written to every tile that takes them", self.manifest_text())

    def test_the_overlap_rule_can_be_asked_to_drop(self):
        self.run_command("--tile-rule", "overlap", "--ambiguous", "drop")
        self.assertEqual(self.policy_in_the_record(), "drop")
        self.assertIn("# ambiguous pairs: dropped, written to no tile", self.manifest_text())

    def test_the_strict_rule_drops_by_default_and_can_be_asked_for_both(self):
        self.run_command("--tile-rule", "strict")
        self.assertEqual(self.policy_in_the_record(), "drop")
        self.reset_output()
        self.run_command("--tile-rule", "strict", "--ambiguous", "both")
        self.assertEqual(self.policy_in_the_record(), "both")

    def test_the_job_record_has_the_shared_pairs_of_each_tile(self):
        self.run_command("--tile-rule", "overlap")
        folder = O.OutputFolder(self.out, O.OutputPlan.build(self.parsed_sheet(), self.raw, sorted(os.listdir(self.raw))))
        tally = folder.read_job_record("97")["tally"]
        self.assertEqual(sorted(tally["shared"]), sorted(tally["written"]))


if __name__ == "__main__":
    unittest.main()