# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
A test of tileseq_demux with the real bowtie2 (ticket 1.6). The other tests of the command use a stand-in for bowtie2, which
takes where a read aligned from the read's name. Here bowtie2 gets real sequences: a random gene, and read pairs cut from it
at places whose tile is known, so a change in bowtie2's behaviour, or in how its output is read, shows up in one place.

The run needs bowtie2 and bowtie2-build on the PATH and is skipped without them, so it runs on the cluster (in the py37
environment) and not on a computer that has no bowtie2. The other classes need no bowtie2 and run everywhere:

    PlanTests      the reads lie where the plan says, and the classifier agrees with what the plan expects for each pair, so
                   a wrong expectation can never be blamed on bowtie2
    HelperTests    the functions that read the output folder
    RealBowtie2Tests   the command is run once on the plan, and what it wrote is compared with the plan

Run with:  python -m pytest tests/test_demux_bowtie2.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import gzip
import io
import os
import random
import shutil
import tempfile
import unittest
from collections import Counter
from typing import NamedTuple, Optional

from TileSeqDemux import classify as K
from TileSeqDemux import cli as C
from TileSeqDemux.align import Alignment
from TileSeqDemux.sheet import SheetReader
from test_demux_sheet import make_sheet
from test_demux_validation import good_tool_checker

SEED = 20261203
GENE_LENGTH = 1400
READ_LENGTH = 150
BASES = "ACGT"
JOBS = [("97", ("1", "12"), "5"), ("98", ("2", "11"), "8")]       # the shared sample, its two tiles, a tile of no job
GENE_RNG = random.Random(SEED)          # made once: a new Random(SEED) for every base would give the same base each time
GENE = "".join(GENE_RNG.choice(BASES) for _ in range(GENE_LENGTH))
SHEET_TEXT = make_sheet(sequence=GENE)
SHEET = SheetReader().parse(SHEET_TEXT)
TILE_SAMPLE = {sample.tile: sample_id for sample_id, sample in SHEET.samples.items()}      # tile number -> sample ID
K_MER = 12


def reverse_complement(sequence):
    return sequence.translate(str.maketrans(BASES, "TGCA"))[::-1]


def kmers(sequence):
    return {sequence[start:start + K_MER] for start in range(len(sequence) - K_MER + 1)}


GENE_KMERS = kmers(GENE) | kmers(reverse_complement(GENE))        # what bowtie2 could seed on, on either strand


def tile_span(number):
    """Where a tile lies on the gene: the 0-based start, and the end that is not part of it."""
    tile = SHEET.tiles[number]
    return SHEET.cds_start + tile.begins - 2, SHEET.cds_start + tile.ends - 1


def substitute(sequence, index):
    """`sequence` with the base at `index` changed to another one; unchanged when `index` is None."""
    if index is None:
        return sequence
    return sequence[:index] + BASES[(BASES.index(sequence[index]) + 1) % 4] + sequence[index + 1:]


def forward_read(start, length=READ_LENGTH, mismatch_at=None):
    """R1: bases of the gene, as they are."""
    return substitute(GENE[start:start + length], mismatch_at)


def reverse_read(start, length=READ_LENGTH, mismatch_at=None):
    """R2: the reverse complement of bases of the gene, which is how the second read of a pair comes off the sequencer."""
    return reverse_complement(substitute(GENE[start:start + length], mismatch_at))


class Pair(NamedTuple):
    name: str
    job: str                    # the shared sample, whose raw files hold the pair
    r1: str
    r2: str
    r1_at: Optional[int]        # the 0-based start of the mate on the gene; None for a mate that must not align
    r2_at: Optional[int]
    category: str               # what the pair must become
    region: str                 # where an off-tile pair lies; empty for the others


def build_plan():
    """The read pairs of both jobs, written down with what each must become. Nothing here asks the classifier."""
    rng = random.Random(SEED + 1)
    junk_rng = random.Random(SEED + 2)
    pairs = []

    def junk():
        while True:
            candidate = "".join(junk_rng.choice(BASES) for _ in range(READ_LENGTH))
            if GENE_KMERS.isdisjoint(kmers(candidate)):
                return candidate

    def mates_over(tile):
        """Where a pair that covers the whole tile starts: R1 begins 10 to 30 bases before it, R2 ends 10 to 30 after it."""
        start, end = tile_span(tile)
        return start - rng.randint(10, 30), end + rng.randint(10, 30) - READ_LENGTH

    def add(job, r1, r2, r1_at, r2_at, category, region=""):
        pairs.append(Pair(f"SIM:1:FC:1:1101:{len(pairs) + 1:05d}:{job}", job, r1, r2, r1_at, r2_at, category, region))

    for job, (first, second), other in JOBS:
        for tile in (first, second):
            for variant in range(3):                    # the second pair has a base changed in R1, the third in R2
                r1_at, r2_at = mates_over(tile)
                add(job, forward_read(r1_at, mismatch_at=70 if variant == 1 else None),
                    reverse_read(r2_at, mismatch_at=60 if variant == 2 else None), r1_at, r2_at, K.ASSIGNED + tile)
        r1_at, r2_at = mates_over(other)                # both mates cover a tile that this job does not have
        add(job, forward_read(r1_at), reverse_read(r2_at), r1_at, r2_at, K.OFF_TILE, other)
        r1_at, _ = mates_over(first)                    # the mates cover the two tiles of the job, one each
        _, r2_at = mates_over(second)
        add(job, forward_read(r1_at), reverse_read(r2_at), r1_at, r2_at, K.OFF_TILE, K.MIXED)
        add(job, forward_read(5, 80), reverse_read(20, 80), 5, 20, K.OFF_TILE, K.OUTSIDE_TILES)      # before the CDS
        r1_at, r2_at = mates_over(first)
        add(job, junk(), reverse_read(r2_at), None, r2_at, K.R1_UNMAPPED)
        add(job, forward_read(r1_at), junk(), r1_at, None, K.R2_UNMAPPED)
        add(job, junk(), junk(), None, None, K.BOTH_UNMAPPED)
    for job, _, _ in JOBS:                              # the raw files do not list the tiles in order
        mine = [pair for pair in pairs if pair.job == job]
        rng.shuffle(mine)
        pairs = [pair for pair in pairs if pair.job != job] + mine
    return pairs


PLAN = build_plan()


def fastq_record(pair, mate):
    sequence = pair.r1 if mate == 1 else pair.r2
    return f"@{pair.name} {mate}:N:0:ACGT\n{sequence}\n+\n{'I' * len(sequence)}\n"


def file_name(sample_id, mate):
    return f"{sample_id}_S{sample_id}_R{mate}_001.fastq.gz"


def write_raw_files(folder):
    for job, _, _ in JOBS:
        for mate in (1, 2):
            with gzip.open(os.path.join(folder, file_name(job, mate)), "wt") as handle:
                handle.writelines(fastq_record(pair, mate) for pair in PLAN if pair.job == job)


def planned(rule):
    """[(pair, category, region)] as the command must make them with the tile rule `rule`. The plan was written for the
    strict rule. Its pairs for tile 1 are 150 bases long, far more than the 36 positions of the tile, so their R1 lies mostly
    in tile 2 and the lies-in rule sets them aside as mixed. A real tile 1 amplicon is shorter than the read and does not."""
    result = []
    for pair in PLAN:
        category, region = pair.category, pair.region
        if rule == K.LIES_IN and category == K.ASSIGNED + "1":
            category, region = K.OFF_TILE, K.MIXED
        result.append((pair, category, region))
    return result


def expected_tile_files(rule=K.STRICT):
    """{file name: its records} as the command must write them with the tile rule `rule`, in the order of the raw files."""
    expected = {}
    for pair, category, _ in planned(rule):
        if category.startswith(K.ASSIGNED):
            sample_id = TILE_SAMPLE[category[len(K.ASSIGNED):]]
            for mate in (1, 2):
                expected.setdefault(file_name(sample_id, mate), []).append(fastq_record(pair, mate))
    return expected


def read_records(path):
    """The records of a gzipped FASTQ file, each as its four lines in one string."""
    with gzip.open(path, "rt") as handle:
        lines = handle.read().splitlines()
    return ["\n".join(lines[start:start + 4]) + "\n" for start in range(0, len(lines), 4)]


def table_rows(manifest_text, title):
    """The rows of the `## title` table of the manifest as lists of cells, without the row of column names."""
    rows, collecting = [], False
    for line in manifest_text.splitlines():
        if line.startswith("## "):
            if collecting:
                break
            collecting = line == f"## {title}"
            rows = []
        elif collecting and line.strip():
            rows.append(line.split("\t"))
    return rows[1:]


def exact_alignment(start, sequence):
    """What an aligner that placed a mate without a mismatch or a clipped base would report."""
    return Alignment(position=start + 1, length=len(sequence), span=len(sequence))


def job_tiles(job):
    group = next(group for group in SHEET.groups if group.shared == job)
    return [SHEET.tiles[SHEET.samples[sample_id].tile] for sample_id in (group.shared,) + tuple(group.unique)]


class PlanTests(unittest.TestCase):
    def test_the_plan_has_every_kind_of_pair_for_each_job(self):
        for job, (first, second), other in JOBS:
            with self.subTest(job):
                kinds = Counter((pair.category, pair.region) for pair in PLAN if pair.job == job)
                self.assertEqual(kinds, Counter({(K.ASSIGNED + first, ""): 3, (K.ASSIGNED + second, ""): 3,
                                                 (K.OFF_TILE, other): 1, (K.OFF_TILE, K.MIXED): 1,
                                                 (K.OFF_TILE, K.OUTSIDE_TILES): 1, (K.R1_UNMAPPED, ""): 1,
                                                 (K.R2_UNMAPPED, ""): 1, (K.BOTH_UNMAPPED, ""): 1}))

    def test_the_gene_has_no_stretch_that_occurs_twice(self):
        """Otherwise a read could align in two places, and a plan that says where it lies would mean nothing."""
        stretches = [GENE[start:start + 20] for start in range(len(GENE) - 19)]
        self.assertEqual(len(set(stretches)), len(stretches))
        self.assertTrue(set(stretches).isdisjoint(reverse_complement(stretch) for stretch in stretches))
        self.assertGreater(min(Counter(GENE).values()), GENE_LENGTH // 8)         # all four bases, none rare

    def test_each_mate_lies_on_the_gene_where_the_plan_says_and_nowhere_else(self):
        for pair in PLAN:
            with self.subTest(pair.name):
                for read, start, strand in ((pair.r1, pair.r1_at, 1), (pair.r2, pair.r2_at, -1)):
                    if start is None:
                        continue
                    on_gene = read if strand == 1 else reverse_complement(read)
                    probe = on_gene[:40]                                   # before the changed base, which is at 60 or later
                    found = [at for at in range(len(GENE) - len(probe) + 1) if GENE.startswith(probe, at)]
                    self.assertEqual(found, [start])
                    self.assertLessEqual(sum(a != b for a, b in zip(on_gene, GENE[start:start + len(read)])), 1)                  # none, or the one changed base

    def test_a_mate_that_must_not_align_shares_no_short_stretch_with_the_gene(self):
        unmapped = [(pair, read) for pair in PLAN for read, start in ((pair.r1, pair.r1_at), (pair.r2, pair.r2_at))
                    if start is None]
        self.assertEqual(len(unmapped), 4 * len(JOBS))              # per job: one mate, one mate, and both mates of a pair
        for pair, read in unmapped:
            with self.subTest(pair.name):
                self.assertTrue(GENE_KMERS.isdisjoint(kmers(read)))

    def test_the_classifier_puts_every_pair_where_the_plan_expects_if_the_mates_align_exactly(self):
        for pair in PLAN:
            with self.subTest(pair.name):
                classifier = K.PairClassifier(job_tiles(pair.job), SHEET.cds_start, SHEET.min_cover,
                                              regions=list(SHEET.tiles.values()))
                first = None if pair.r1_at is None else exact_alignment(pair.r1_at, pair.r1)
                second = None if pair.r2_at is None else exact_alignment(pair.r2_at, pair.r2)
                assignment = classifier.classify(first, second)
                self.assertEqual((assignment.category, assignment.region), (pair.category, pair.region))

    def test_the_lies_in_rule_agrees_with_the_plan_except_for_the_pairs_of_tile_1(self):
        for pair, category, region in planned(K.LIES_IN):
            with self.subTest(pair.name):
                classifier = K.PairClassifier(job_tiles(pair.job), SHEET.cds_start, SHEET.min_cover,
                                              regions=list(SHEET.tiles.values()), tile_rule=K.LIES_IN)
                first = None if pair.r1_at is None else exact_alignment(pair.r1_at, pair.r1)
                second = None if pair.r2_at is None else exact_alignment(pair.r2_at, pair.r2)
                assignment = classifier.classify(first, second)
                self.assertEqual((assignment.category, assignment.region), (category, region))

    def test_only_the_pairs_of_tile_1_differ_between_the_two_rules(self):
        differing = {pair.name for (pair, strict, _), (_, lies_in, _) in zip(planned(K.STRICT), planned(K.LIES_IN))
                     if strict != lies_in}
        self.assertEqual(differing, {pair.name for pair in PLAN if pair.category == K.ASSIGNED + "1"})
        self.assertEqual(len(differing), 3)

    def test_pair_names_are_unique_and_the_two_mates_are_named_alike(self):
        self.assertEqual(len({pair.name for pair in PLAN}), len(PLAN))
        for pair in PLAN[:3]:
            first, second = fastq_record(pair, 1).split("\n")[0], fastq_record(pair, 2).split("\n")[0]
            self.assertEqual(first.split()[0], second.split()[0])


class HelperTests(unittest.TestCase):
    MANIFEST = ("# tool version: 1.0.0\n## samples\nsample\tjob\n97\t97\n\n"
                "## categories\njob\tcategory\tpairs\tpercent_of_job\n97\tassigned:1\t3\t25.00\n97\toff_tile\t1\t8.33\n\n"
                "## links\nname\ttarget\nx\ty\n")

    def test_the_rows_of_a_table_come_without_its_column_names(self):
        self.assertEqual(table_rows(self.MANIFEST, "categories"),
                         [["97", "assigned:1", "3", "25.00"], ["97", "off_tile", "1", "8.33"]])

    def test_the_last_table_is_read_to_the_end(self):
        self.assertEqual(table_rows(self.MANIFEST, "links"), [["x", "y"]])

    def test_a_table_that_is_not_there_has_no_rows(self):
        self.assertEqual(table_rows(self.MANIFEST, "jobs"), [])

    def test_the_records_of_a_gzipped_file_are_read_whole(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "x.fastq.gz")
            with gzip.open(path, "wt") as handle:
                handle.write(fastq_record(PLAN[0], 1) + fastq_record(PLAN[1], 1))
            self.assertEqual(read_records(path), [fastq_record(PLAN[0], 1), fastq_record(PLAN[1], 1)])


BOWTIE2 = shutil.which("bowtie2")
BOWTIE2_BUILD = shutil.which("bowtie2-build")


@unittest.skipUnless(BOWTIE2 and BOWTIE2_BUILD, "bowtie2 and bowtie2-build are not on the PATH")
class RealBowtie2Tests(unittest.TestCase):
    """The command is run once, with the real bowtie2, and each test looks at a different part of what it wrote. This is
    the strict rule of 1.x, which the plan was written for; RealBowtie2LiesInTests runs it with the default rule."""

    RULE = K.STRICT

    @classmethod
    def setUpClass(cls):
        cls.root = tempfile.mkdtemp(prefix="demux_bowtie2_")
        cls.raw, cls.out = os.path.join(cls.root, "raw"), os.path.join(cls.root, "demux")
        os.mkdir(cls.raw)
        sheet_path = os.path.join(cls.root, "sheet.csv")
        with open(sheet_path, "w") as handle:
            handle.write(SHEET_TEXT)
        write_raw_files(cls.raw)
        argv = ["-p", sheet_path, "-f", cls.raw, "-o", cls.out, "--bowtie2", BOWTIE2, "--bowtie2-build", BOWTIE2_BUILD,
                "--log-level", "ERROR", "--tile-rule", cls.RULE]
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            cls.code = C.DemuxLauncher(tool_checker=good_tool_checker()).main(argv)
        cls.shown, cls.errors = shown.getvalue(), errors.getvalue()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.root, ignore_errors=True)

    def manifest(self, title):
        with open(os.path.join(self.out, "demux_manifest.tsv")) as handle:
            return table_rows(handle.read(), title)

    def test_the_run_completes_without_an_error(self):
        self.assertEqual((self.code, self.errors), (0, ""), self.shown)
        self.assertIn("run complete: 2 job(s) run now", self.shown)

    def test_every_assigned_pair_is_in_the_files_of_its_tile_unchanged_and_in_order(self):
        for name, records in expected_tile_files(self.RULE).items():
            with self.subTest(name):
                self.assertEqual(read_records(os.path.join(self.out, name)), records)

    def test_no_tile_file_holds_a_pair_that_was_not_assigned(self):
        paths = [os.path.join(self.out, file_name(sample_id, 1)) for sample_id in TILE_SAMPLE.values()]
        written = sum(len(read_records(path)) for path in paths)
        self.assertEqual(written, sum(category.startswith(K.ASSIGNED) for _, category, _ in planned(self.RULE)))

    def test_the_manifest_counts_every_category_as_the_plan_says(self):
        counted = {(job, category): int(pairs) for job, category, pairs, _ in self.manifest("categories") if int(pairs)}
        self.assertEqual(counted, dict(Counter((pair.job, category) for pair, category, _ in planned(self.RULE))))

    def test_off_tile_pairs_are_described_by_where_they_lie(self):
        counted = {(job, region): int(pairs) for job, region, pairs, _, _ in self.manifest("off_tile_regions") if int(pairs)}
        expected = Counter((pair.job, region) for pair, category, region in planned(self.RULE) if category == K.OFF_TILE)
        self.assertEqual(counted, dict(expected))


@unittest.skipUnless(BOWTIE2 and BOWTIE2_BUILD, "bowtie2 and bowtie2-build are not on the PATH")
class RealBowtie2LiesInTests(RealBowtie2Tests):
    """The same run with the default rule, lies-in. The tests are those above, with what the plan expects of that rule."""

    RULE = K.LIES_IN


if __name__ == "__main__":
    unittest.main()