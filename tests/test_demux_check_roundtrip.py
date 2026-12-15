"""Tests of prototypes/demux/check_roundtrip.py (ticket 2.8, layer 1 of the round trip: where did every pair go?).

Two kinds of tests. The first make the folders by hand, so that every way a pool can go wrong is tested without an aligner.
The second pool small unpooled samples by joining their files, run tileseq_demux on the pool with both rules, and check it.
"""
import contextlib
import gzip
import hashlib
import io
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "prototypes", "demux"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import prototypes.demux.check_roundtrip as R  # noqa: E402
import test_demux_bowtie2 as T  # noqa: E402
from TileSeqDemux import cli as C  # noqa: E402
from test_demux_validation import good_tool_checker  # noqa: E402

GROUPS = [("97", "193"), ("98", "194")]       # the groups of the sheet of test_demux_bowtie2
SAMPLES = [sample for group in GROUPS for sample in group]


def write_names(path, names, suffix=""):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, "wt") as handle:
        for name in names:
            handle.write("@%s%s 1:N:0:ACGT\nACGT\n+\nIIII\n" % (name, suffix))


def names_of(sample, count=5):
    return ["R:%s:%d" % (sample, number) for number in range(count)]


def digest(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


class FakeRunCase(unittest.TestCase):
    """Five pairs per sample: the first three go to its tile, the last two (an off-tile pair and an unmapped one) are set
    aside, in the off-tile file of the group, the shared sample's first."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.raw, self.demux = os.path.join(self.tmp.name, "raw"), os.path.join(self.tmp.name, "demux")
        self.sheet = os.path.join(self.tmp.name, "pool_sheet.csv")
        with open(self.sheet, "w") as handle:
            handle.write(T.SHEET_TEXT)
        for sample in SAMPLES:
            write_names(os.path.join(self.raw, "%s_S%s_L001_R1_001.fastq.gz" % (sample, sample)), names_of(sample))
            write_names(os.path.join(self.demux, "%s_S%s_R1_001.fastq.gz" % (sample, sample)), names_of(sample)[:3])
        for shared, unique in GROUPS:
            self.set_off(shared, names_of(shared)[3:] + names_of(unique)[3:])

    def set_tile(self, sample, names, suffix=""):
        write_names(os.path.join(self.demux, "%s_S%s_R1_001.fastq.gz" % (sample, sample)), names, suffix)

    def set_off(self, shared, names):
        write_names(os.path.join(self.demux, "off_tile", "%s_S%s_off_tile_R1_001.fastq.gz" % (shared, shared)), names)

    def run_main(self, *extra):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = R.main(["--sheet", self.sheet, "--raw", self.raw, "--demux", self.demux] + list(extra))
        return code, out.getvalue(), err.getvalue()

    def rows(self):
        rows, _ = R.check(self.sheet, self.raw, self.demux)
        return {row["sample"]: row for row in rows}


class CleanRunTests(FakeRunCase):
    def test_a_clean_pool_passes(self):
        code, out, err = self.run_main()
        self.assertEqual((code, err), (0, ""), out)
        self.assertIn("PASS: every pair of all 4 samples", out)
        self.assertIn("4 samples, 20 pairs: 12 in their own tile's file, 8 in an off-tile file", out)

    def test_every_sample_is_counted_as_it_is(self):
        for sample, row in self.rows().items():
            counts = (row["pairs"], row["in_own"], row["in_off_tile"], row["in_other"], row["nowhere"])
            self.assertEqual(counts, (5, 3, 2, 0, 0), sample)
            self.assertEqual((row["foreign"], row["twice"], row["in_order"], row["ok"]), (0, 0, True, True), sample)

    def test_the_roles_and_groups_are_the_sheets(self):
        rows = self.rows()
        self.assertEqual([(rows[sample]["role"], rows[sample]["group"]) for sample in SAMPLES],
                         [("shared", "97"), ("unique", "97"), ("shared", "98"), ("unique", "98")])

    def test_names_with_a_final_slash_one_are_the_same_pair(self):
        for sample in SAMPLES:
            self.set_tile(sample, names_of(sample)[:3], suffix="/1")
        self.assertEqual(self.run_main()[0], 0)

    def test_the_table_is_written_to_a_new_file_only(self):
        table = os.path.join(self.tmp.name, "table.tsv")
        self.assertEqual(self.run_main("--table", table)[0], 0)
        with open(table) as handle:
            lines = handle.read().splitlines()
        self.assertEqual(lines[0].split("\t"), R.COLUMNS)
        self.assertEqual(lines[1].split("\t")[:6], ["97", "shared", "97", "5", "3", "0"])
        self.assertEqual(len(lines), 5)
        code, out, err = self.run_main("--table", table)
        self.assertEqual(code, 2)
        self.assertIn("exists", err)

    def test_the_inputs_are_not_touched(self):
        paths = [self.sheet] + [os.path.join(folder, name) for folder, _, names in os.walk(self.tmp.name) for name in names]
        before = [digest(path) for path in paths]
        self.run_main()
        self.assertEqual([digest(path) for path in paths], before)

    def test_a_group_without_an_off_tile_file_is_noted_and_its_set_aside_pairs_are_nowhere(self):
        os.remove(os.path.join(self.demux, "off_tile", "97_S97_off_tile_R1_001.fastq.gz"))
        code, out, err = self.run_main()
        self.assertEqual(code, 1)
        self.assertIn("note: group 97 has no off-tile file", out)
        rows = self.rows()
        self.assertEqual((rows["97"]["nowhere"], rows["193"]["nowhere"], rows["98"]["nowhere"]), (2, 2, 0))


class WrongRunTests(FakeRunCase):
    def assertFails(self, *samples):
        code, out, err = self.run_main()
        self.assertEqual(code, 1, out)
        self.assertIn("FAIL: %d of 4 samples are not ok: %s" % (len(samples), ", ".join(samples)), out)

    def test_a_pair_in_the_other_samples_tile_file(self):
        self.set_tile("193", names_of("193")[:3] + [names_of("97")[0]])
        self.set_tile("97", names_of("97")[1:3])
        rows = self.rows()
        self.assertEqual((rows["97"]["in_own"], rows["97"]["in_other"], rows["97"]["nowhere"]), (2, 1, 0))
        self.assertEqual(rows["193"]["foreign"], 1)
        self.assertFails("97", "193")

    def test_a_pair_that_is_nowhere(self):
        self.set_off("97", names_of("97")[4:] + names_of("193")[3:])
        rows = self.rows()
        self.assertEqual((rows["97"]["nowhere"], rows["97"]["in_off_tile"]), (1, 1))
        self.assertFails("97")

    def test_a_name_that_no_sample_had_in_a_tile_file(self):
        self.set_tile("98", names_of("98")[:3] + ["SIM:stranger"])
        self.assertEqual(self.rows()["98"]["foreign"], 1)
        self.assertFails("98")

    def test_a_name_that_no_sample_had_in_the_off_tile_file_is_the_shared_samples_to_answer_for(self):
        self.set_off("98", names_of("98")[3:] + names_of("194")[3:] + ["SIM:stranger"])
        rows = self.rows()
        self.assertEqual((rows["98"]["foreign"], rows["194"]["foreign"]), (1, 0))
        self.assertFails("98")

    def test_a_pair_written_twice_in_one_tile_file(self):
        self.set_tile("97", names_of("97")[:3] + [names_of("97")[0]])
        self.assertEqual(self.rows()["97"]["twice"], 1)
        self.assertFails("97")

    def test_a_pair_in_a_tile_file_and_in_the_off_tile_file(self):
        self.set_off("97", names_of("97")[3:] + names_of("193")[3:] + [names_of("97")[1]])
        rows = self.rows()
        self.assertEqual(rows["97"]["twice"], 1)
        self.assertFails("97")

    def test_pairs_out_of_their_original_order(self):
        self.set_tile("193", [names_of("193")[1], names_of("193")[0], names_of("193")[2]])
        self.assertFalse(self.rows()["193"]["in_order"])
        self.assertFails("193")

    def test_a_pair_in_the_other_groups_tile_file_is_found_as_foreign(self):
        self.set_tile("98", names_of("98")[:3] + [names_of("97")[0]])
        self.assertEqual(self.rows()["98"]["foreign"], 1)
        self.assertFails("98")

    def test_a_name_twice_in_the_original_file_cannot_be_told_apart_and_fails_on_its_own(self):
        write_names(os.path.join(self.raw, "97_S97_L001_R1_001.fastq.gz"), names_of("97") + [names_of("97")[4]])
        row = self.rows()["97"]
        self.assertEqual((row["pairs"], row["in_order"], row["twice"], row["nowhere"]), (6, True, 0, 0))
        self.assertFalse(row["ok"])
        self.assertFails("97")


class CannotCheckTests(FakeRunCase):
    def assertCannot(self, text):
        code, out, err = self.run_main()
        self.assertEqual((code, out), (2, ""), err)
        self.assertIn("cannot check the round trip", err)
        self.assertIn(text, err)

    def test_a_missing_tile_file(self):
        os.remove(os.path.join(self.demux, "193_S193_R1_001.fastq.gz"))
        self.assertCannot("the tile file of sample 193")

    def test_a_missing_original_file(self):
        os.remove(os.path.join(self.raw, "98_S98_L001_R1_001.fastq.gz"))
        self.assertCannot("sample 98: 0 R1 files")

    def test_two_original_files_for_one_sample(self):
        write_names(os.path.join(self.raw, "98_S98_L002_R1_001.fastq.gz"), names_of("98"))
        self.assertCannot("sample 98: 2 R1 files")

    def test_a_file_that_is_not_gzip(self):
        with open(os.path.join(self.demux, "97_S97_R1_001.fastq.gz"), "w") as handle:
            handle.write("@a\nACGT\n+\nIIII\n")
        self.assertCannot("cannot be read as a gzip file")

    def test_a_file_that_ends_in_the_middle_of_a_record(self):
        with gzip.open(os.path.join(self.demux, "97_S97_R1_001.fastq.gz"), "wt") as handle:
            handle.write("@a 1:N:0:X\nACGT\n+\nIIII\n@b 1:N:0:X\nACGT\n")
        self.assertCannot("ends in the middle of a record")

    def test_a_header_without_an_at_sign(self):
        with gzip.open(os.path.join(self.demux, "97_S97_R1_001.fastq.gz"), "wt") as handle:
            handle.write("a 1:N:0:X\nACGT\n+\nIIII\n")
        self.assertCannot("should be the header of a record")

    def test_a_sheet_that_the_demultiplexers_reader_refuses(self):
        with open(self.sheet, "w") as handle:
            handle.write(T.SHEET_TEXT.replace("193,12,QC,1,1", "193,1,QC,1,1"))
        self.assertCannot("refused by tileseq_demux's reader")

    def test_a_sheet_without_an_index_group(self):
        with open(self.sheet, "w") as handle:
            handle.write(T.SHEET_TEXT.replace("97,193,,,", "").replace("98,194,,,", ""))
        code, out, err = self.run_main()
        self.assertEqual(code, 2)

    def test_a_missing_folder_or_sheet(self):
        shutil.rmtree(self.demux)
        self.assertCannot("the demux folder")
        os.remove(self.sheet)
        self.assertCannot("the sheet")


# ---- real runs of tileseq_demux on pools made of small unpooled samples -------------------------------------------------

# The real runs use interior tiles. Tile 1 is 36 bases wide and starts at the CDS, so a 150-base read with no adapter
# runs out of it on both sides, and under lies-in no such pair is assigned to it (the plan of test_demux_bowtie2 says
# the same).
TILES = {"97": "3", "193": "9", "98": "4", "194": "10"}      # sample -> tile
OTHER_TILE = {"97": "6", "98": "7"}                           # a tile that the group does not have, by shared sample
POOL_SHEET_TEXT = T.SHEET_TEXT
for _sample, _tile in TILES.items():
    _old = {"97": "97,1,QC,1,1", "193": "193,12,QC,1,1", "98": "98,2,QC,1,1", "194": "194,11,QC,1,1"}[_sample]
    assert POOL_SHEET_TEXT.count(_old) == 1
    POOL_SHEET_TEXT = POOL_SHEET_TEXT.replace(_old, "%s,%s,QC,1,1" % (_sample, _tile))


def build_samples(stray=False):
    """The unpooled samples of the two groups: {sample: [(name, r1, r2)]}. Each has four pairs that cover its tile, one that
    covers a tile that neither of the group has, one with the mates over the two tiles of its group, and one of junk. With
    `stray`, sample 97 has one more pair that covers the tile of its partner, 193."""
    rng, junk_rng, count = random.Random(77), random.Random(78), [0]
    samples = {}

    def junk():
        while True:
            candidate = "".join(junk_rng.choice(T.BASES) for _ in range(T.READ_LENGTH))
            if T.GENE_KMERS.isdisjoint(T.kmers(candidate)):
                return candidate

    def mates_over(tile):
        start, end = T.tile_span(tile)
        return start - rng.randint(10, 30), end + rng.randint(10, 30) - T.READ_LENGTH

    def add(sample, r1, r2):
        count[0] += 1
        samples[sample].append(("SIM:1:FC:1:1101:%05d:%s" % (count[0], sample), r1, r2))

    for shared, unique in GROUPS:
        first, second, other = TILES[shared], TILES[unique], OTHER_TILE[shared]
        for sample, tile, partner in ((shared, first, second), (unique, second, first)):
            samples[sample] = []
            for _ in range(4):
                r1_at, r2_at = mates_over(tile)
                add(sample, T.forward_read(r1_at), T.reverse_read(r2_at))
            r1_at, r2_at = mates_over(other)
            add(sample, T.forward_read(r1_at), T.reverse_read(r2_at))
            r1_at, _ = mates_over(tile)
            _, r2_at = mates_over(partner)
            add(sample, T.forward_read(r1_at), T.reverse_read(r2_at))
            add(sample, junk(), junk())
            if stray and sample == "97":
                r1_at, r2_at = mates_over(partner)
                add(sample, T.forward_read(r1_at), T.reverse_read(r2_at))
            rng.shuffle(samples[sample])
    return samples


def write_originals(folder, samples):
    os.makedirs(folder)
    for sample, pairs in samples.items():
        for mate in (1, 2):
            with gzip.open(os.path.join(folder, "%s_S%s_L001_R%d_001.fastq.gz" % (sample, sample, mate)), "wt") as handle:
                for name, r1, r2 in pairs:
                    sequence = r1 if mate == 1 else r2
                    handle.write("@%s %d:N:0:ACGT\n%s\n+\n%s\n" % (name, mate, sequence, "I" * len(sequence)))


def pool(raw_folder, pool_folder):
    """The pooled raw folder: for each group, the shared sample's file names with the unique sample's file joined on."""
    os.makedirs(pool_folder)
    for shared, unique in GROUPS:
        for mate in (1, 2):
            name = "%s_S%s_L001_R%d_001.fastq.gz" % (shared, shared, mate)
            with open(os.path.join(pool_folder, name), "wb") as target:
                for sample in (shared, unique):
                    original = "%s_S%s_L001_R%d_001.fastq.gz" % (sample, sample, mate)
                    with open(os.path.join(raw_folder, original), "rb") as source:
                        shutil.copyfileobj(source, target)


def demultiplex(sheet, pool_folder, out, rule):
    argv = ["-p", sheet, "-f", pool_folder, "-o", out, "--bowtie2", T.BOWTIE2, "--bowtie2-build", T.BOWTIE2_BUILD,
            "--log-level", "ERROR", "--tile-rule", rule]
    shown, errors = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
        code = C.DemuxLauncher(tool_checker=good_tool_checker()).main(argv)
    return code, shown.getvalue() + errors.getvalue()


@unittest.skipUnless(T.BOWTIE2 and T.BOWTIE2_BUILD, "bowtie2 and bowtie2-build are not on the PATH")
class RealRoundTripTests(unittest.TestCase):
    """Unpooled samples, joined into pools, demultiplexed with each rule, and checked against the originals."""

    STRAY = False

    @classmethod
    def setUpClass(cls):
        cls.root = tempfile.mkdtemp(prefix="roundtrip_")
        cls.raw, cls.pool = os.path.join(cls.root, "raw"), os.path.join(cls.root, "pool")
        cls.samples = build_samples(cls.STRAY)
        write_originals(cls.raw, cls.samples)
        pool(cls.raw, cls.pool)
        cls.sheet = os.path.join(cls.root, "pool_sheet.csv")
        with open(cls.sheet, "w") as handle:
            handle.write(POOL_SHEET_TEXT)
        cls.codes, cls.rows = {}, {}
        for rule in ("strict", "lies-in"):
            out = os.path.join(cls.root, rule)
            cls.codes[rule] = demultiplex(cls.sheet, cls.pool, out, rule)
            if cls.codes[rule][0] == 0:
                rows, _ = R.check(cls.sheet, cls.raw, out)
                cls.rows[rule] = {row["sample"]: row for row in rows}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.root, ignore_errors=True)

    def test_both_runs_complete(self):
        for rule, (code, text) in self.codes.items():
            self.assertEqual(code, 0, "%s: %s" % (rule, text))

    def test_every_pair_of_every_sample_is_accounted_for_under_both_rules(self):
        for rule, rows in self.rows.items():
            for sample, row in rows.items():
                self.assertEqual(row["pairs"], len(self.samples[sample]))
                placed = row["in_own"] + row["in_other"] + row["in_off_tile"] + row["nowhere"]
                self.assertEqual(placed, row["pairs"], (rule, sample))
                self.assertEqual((row["nowhere"], row["twice"], row["in_order"]), (0, 0, True), (rule, sample))


class RealCleanRoundTripTests(RealRoundTripTests):
    def test_a_clean_pool_passes_under_both_rules_and_each_sample_keeps_its_four_pairs(self):
        for rule, rows in self.rows.items():
            for sample, row in rows.items():
                self.assertTrue(row["ok"], (rule, row))
                self.assertEqual((row["in_own"], row["in_other"], row["in_off_tile"]), (4, 0, 3), (rule, sample))

    def test_the_command_line_says_pass(self):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = R.main(["--sheet", self.sheet, "--raw", self.raw, "--demux", os.path.join(self.root, "lies-in")])
        self.assertEqual((code, err.getvalue()), (0, ""), out.getvalue())
        self.assertIn("PASS", out.getvalue())


class RealStrayRoundTripTests(RealRoundTripTests):
    """Sample 97 has a pair that covers the tile of 193. Under either rule it can only go to 193's tile file."""
    STRAY = True

    def test_the_stray_pair_is_found_in_the_other_samples_file_under_both_rules(self):
        for rule, rows in self.rows.items():
            self.assertEqual((rows["97"]["in_own"], rows["97"]["in_other"]), (4, 1), rule)
            self.assertEqual(rows["193"]["foreign"], 1, rule)
            self.assertEqual([sample for sample, row in rows.items() if not row["ok"]], ["97", "193"], rule)

    def test_the_command_line_says_fail(self):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = R.main(["--sheet", self.sheet, "--raw", self.raw, "--demux", os.path.join(self.root, "strict")])
        self.assertEqual(code, 1)
        self.assertIn("FAIL: 2 of 4 samples are not ok: 97, 193", out.getvalue())


SCRIPT = os.path.join(ROOT, "prototypes", "demux", "run_2_8_pairs.sh")


def run_script(*arguments):
    environment = dict(os.environ, PYTHON=sys.executable)
    done = subprocess.run(["bash", SCRIPT] + list(arguments), capture_output=True, text=True, env=environment, cwd=ROOT)
    return done.returncode, done.stdout, done.stderr


@unittest.skipUnless(T.BOWTIE2 and T.BOWTIE2_BUILD, "bowtie2 and bowtie2-build are not on the PATH")
class ScriptTests(unittest.TestCase):
    """run_2_8_pairs.sh: pools as the sheet says, demultiplexes with both rules, and checks."""

    @classmethod
    def setUpClass(cls):
        cls.root = tempfile.mkdtemp(prefix="roundtrip_script_")
        cls.sheet = os.path.join(cls.root, "pool_sheet.csv")
        with open(cls.sheet, "w") as handle:
            handle.write(POOL_SHEET_TEXT)
        cls.runs = {}
        for name, stray in (("clean", False), ("stray", True)):
            raw = os.path.join(cls.root, "raw_" + name)
            write_originals(raw, build_samples(stray))
            for mate in (1, 2):                                   # the Undetermined files that a real run folder has
                undetermined = os.path.join(raw, "Undetermined_S0_L001_R%d_001.fastq.gz" % mate)
                write_names(undetermined, ["U:%d" % n for n in range(3)])
            work = os.path.join(cls.root, "work_" + name)
            before = {path: digest(path) for path in (os.path.join(raw, n) for n in os.listdir(raw))}
            cls.runs[name] = (raw, work, run_script(cls.sheet, raw, work), before)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.root, ignore_errors=True)

    def test_a_clean_pool_passes_with_both_rules(self):
        raw, work, (code, out, err), _ = self.runs["clean"]
        self.assertEqual(code, 0, out + err)
        for line in ("pooled: 97 + 193", "pooled: 98 + 194", "=== tileseq_demux, rule strict",
                     "=== tileseq_demux, rule lies-in", "PASS (both rules)"):
            self.assertIn(line, out)
        self.assertEqual(out.count("PASS: every pair of all 4 samples"), 2)

    def test_the_pool_is_the_originals_joined_byte_for_byte_under_the_shared_samples_names(self):
        raw, work, _, _ = self.runs["clean"]
        pooled = [name for name in os.listdir(os.path.join(work, "pool")) if not name.startswith("Undetermined")]
        self.assertEqual(sorted(pooled), ["97_S97_L001_R1_001.fastq.gz", "97_S97_L001_R2_001.fastq.gz",
                                          "98_S98_L001_R1_001.fastq.gz", "98_S98_L001_R2_001.fastq.gz"])
        for shared, unique in GROUPS:
            for mate in (1, 2):
                name = "%s_S%s_L001_R%d_001.fastq.gz" % (shared, shared, mate)
                with open(os.path.join(work, "pool", name), "rb") as pooled:
                    joined = pooled.read()
                with open(os.path.join(raw, name), "rb") as first, \
                        open(os.path.join(raw, "%s_S%s_L001_R%d_001.fastq.gz" % (unique, unique, mate)), "rb") as second:
                    self.assertEqual(joined, first.read() + second.read())

    def test_the_undetermined_files_are_linked_into_the_pool(self):
        raw, work, _, _ = self.runs["clean"]
        for mate in (1, 2):
            link = os.path.join(work, "pool", "Undetermined_S0_L001_R%d_001.fastq.gz" % mate)
            self.assertTrue(os.path.islink(link))
            self.assertEqual(os.path.realpath(link), os.path.realpath(os.path.join(raw, os.path.basename(link))))

    def test_each_run_used_its_rule_and_both_outputs_and_tables_are_there(self):
        _, work, _, _ = self.runs["clean"]
        for folder, rule in (("strict", "# tile rule: strict"), ("lies_in", "# tile rule: lies-in")):
            manifest = os.path.join(work, folder, "demux_manifest.tsv")
            self.assertTrue(os.path.isfile(manifest), folder)
            with open(manifest) as handle:
                self.assertIn(rule, handle.read(), folder)
            with open(os.path.join(work, "layer1_%s.tsv" % folder)) as handle:
                self.assertEqual(len(handle.read().splitlines()), 5)

    def test_the_originals_are_not_touched(self):
        raw, _, _, before = self.runs["clean"]
        self.assertEqual({path: digest(path) for path in before}, before)

    def test_the_table_of_the_two_rules_is_printed(self):
        _, _, (code, out, err), _ = self.runs["clean"]
        self.assertIn("=== pairs in their own tile's file, by rule", out)
        self.assertIn("97       pairs 7         strict 4         lies-in 4         lies-in minus strict +0", out)

    def test_a_pair_in_the_wrong_samples_file_makes_it_fail(self):
        _, _, (code, out, err), _ = self.runs["stray"]
        self.assertEqual(code, 1, out + err)
        self.assertEqual(out.count("FAIL: 2 of 4 samples are not ok: 97, 193"), 2)
        self.assertIn("FAIL: see", out)

    def test_an_existing_work_folder_is_refused_and_left_alone(self):
        raw, work, _, _ = self.runs["clean"]

        def snapshot():
            found = [os.path.join(folder, name) for folder, _, names in os.walk(work) for name in names]
            return sorted((path, os.stat(path, follow_symlinks=False).st_mtime_ns) for path in found)

        before = snapshot()
        code, out, err = run_script(self.sheet, raw, work)
        self.assertEqual((code, out), (2, ""))
        self.assertEqual(err.strip(), "run_2_8_pairs: %s exists: give a new folder" % work)
        self.assertEqual(snapshot(), before)

    def test_a_missing_sheet_or_folder_stops_it_and_writes_nothing(self):
        raw = self.runs["clean"][0]
        work = os.path.join(self.root, "work_never")
        for arguments in ((os.path.join(self.root, "nothing.csv"), raw, work),
                          (self.sheet, os.path.join(self.root, "nowhere"), work)):
            code, out, err = run_script(*arguments)
            self.assertEqual(code, 2, arguments)
            self.assertIn("cannot find", err)
            self.assertFalse(os.path.exists(work))

    def test_a_sheet_without_an_index_group_stops_it_and_writes_nothing(self):
        sheet = os.path.join(self.root, "no_groups.csv")
        with open(sheet, "w") as handle:
            handle.write(POOL_SHEET_TEXT.replace("97,193,,,", "").replace("98,194,,,", ""))
        work = os.path.join(self.root, "work_no_groups")
        code, out, err = run_script(sheet, self.runs["clean"][0], work)
        self.assertEqual(code, 2)
        self.assertFalse(os.path.exists(work))

    def test_a_sample_without_exactly_one_file_for_a_mate_stops_it(self):
        raw = os.path.join(self.root, "raw_short")
        shutil.copytree(self.runs["clean"][0], raw)
        os.remove(os.path.join(raw, "194_S194_L001_R2_001.fastq.gz"))
        code, out, err = run_script(self.sheet, raw, os.path.join(self.root, "work_short"))
        self.assertEqual(code, 2)
        self.assertIn("sample 194: need exactly one R2 file", err)
        shutil.copy(os.path.join(self.runs["clean"][0], "194_S194_L001_R2_001.fastq.gz"), raw)
        shutil.copy(os.path.join(raw, "194_S194_L001_R2_001.fastq.gz"), os.path.join(raw, "194_S194_L002_R2_001.fastq.gz"))
        code, out, err = run_script(self.sheet, raw, os.path.join(self.root, "work_twice"))
        self.assertEqual(code, 2)
        self.assertIn("sample 194: need exactly one R2 file", err)

    def test_the_arguments_are_required(self):
        code, out, err = run_script(self.sheet)
        self.assertNotEqual(code, 0)
        self.assertIn("usage", err)


if __name__ == "__main__":
    unittest.main()