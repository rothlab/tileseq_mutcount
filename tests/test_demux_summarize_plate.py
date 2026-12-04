# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for summarize_plate.py (ticket 1.8), the tool in prototypes/demux/ that summarises the manifest of a whole-plate
run: the totals, a table by the tiles that share an index, and the groups that differ from the others of their kind.
The fixture REAL_MANIFEST has the two groups of the F4 acceptance run (samples 97 and 102, with the columns and numbers of
its manifest); the plates built in code have 12 kinds of 8 groups, like the real plate.

Run with:  python -m pytest tests/test_demux_plate_summary.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import io
import os
import random
import shutil
import tempfile
import unittest

from prototype_tools import load_tool

TOOL = load_tool("summarize_plate")

REAL_MANIFEST = "\n".join([
    "# tileseq_demux manifest", "## samples",
    "sample\tjob\trole\ttile\tr1_file\tr2_file\tpairs\tpercent_of_job\tr1_bytes\tr2_bytes\tr1_sha256\tr2_sha256",
    "97\t97\tshared\t1\t97_S97_R1_001.fastq.gz\t97_S97_R2_001.fastq.gz\t4657621\t44.99\t67106727\t86189611\ta\tb",
    "193\t97\tunique\t12\t193_S193_R1_001.fastq.gz\t193_S193_R2_001.fastq.gz\t5493189\t53.06\t70713240\t95890036\tc\td",
    "102\t102\tshared\t6\t102_S102_R1_001.fastq.gz\t102_S102_R2_001.fastq.gz\t4812411\t52.48\t63544610\t74039975\te\tf",
    "198\t102\tunique\t7\t198_S198_R1_001.fastq.gz\t198_S198_R2_001.fastq.gz\t4156003\t45.32\t56843514\t67921549\tg\th",
    "", "## jobs", "job\tpairs_in\tassigned\tunassigned\tassigned_percent\tr1_aligned\tr2_aligned\twall_seconds",
    "97\t10351886\t10150810\t201076\t98.06\t10313369\t10313766\t1893.08",
    "102\t9170493\t8968414\t202079\t97.80\t9142093\t9147019\t829.79",
    "", "## categories", "job\tcategory\tpairs\tpercent_of_job",
    "97\tassigned:1\t4657621\t44.99", "97\tassigned:12\t5493189\t53.06", "97\tr1_unmapped\t27129\t0.26",
    "97\tr2_unmapped\t26732\t0.26", "97\tboth_unmapped\t11388\t0.11", "97\toff_tile\t135827\t1.31", "97\tambiguous\t0\t0.00",
    "102\tassigned:6\t4812411\t52.48", "102\tassigned:7\t4156003\t45.32", "102\tr1_unmapped\t23829\t0.26",
    "102\tr2_unmapped\t18903\t0.21", "102\tboth_unmapped\t4571\t0.05", "102\toff_tile\t154776\t1.69",
    "102\tambiguous\t0\t0.00", "", "## links", "name\ttarget", ""])

# the twelve kinds of the real plate: eight physical samples for each
KINDS = [("1", "12"), ("2", "11"), ("3", "10"), ("4", "9"), ("5", "8"), ("6", "7"),
         ("7", "1"), ("8", "2"), ("9", "3"), ("10", "4"), ("11", "5"), ("12", "6")]


def group(job, tiles, assigned=98.0, off_tile=1.3, r1=0.26, r2=0.26, both=0.1, minutes=25.0, pairs=10_000_000):
    return {"job": str(job), "tiles": tiles, "assigned": assigned, "off_tile": off_tile, "r1": r1, "r2": r2,
            "both": both, "minutes": minutes, "pairs": pairs}


def manifest_text(groups):
    """A manifest in the layout of the real one, for the groups given as dicts (see `group`)."""
    samples, jobs, categories = [], [], []
    for each in groups:
        first, second = each["tiles"]
        for sample, role, tile in ((each["job"], "shared", first), (str(int(each["job"]) + 96), "unique", second)):
            samples.append(f"{sample}\t{each['job']}\t{role}\t{tile}\t{sample}_R1\t{sample}_R2\t1\t50.00\t1\t1")
        pairs = each["pairs"]
        unmapped_r1 = round(pairs * (each["r1"] + each["both"]) / 100)
        unmapped_r2 = round(pairs * (each["r2"] + each["both"]) / 100)
        assigned = round(pairs * each["assigned"] / 100)
        jobs.append(f"{each['job']}\t{pairs}\t{assigned}\t{pairs - assigned}\t{each['assigned']:.2f}\t{pairs - unmapped_r1}"
                    f"\t{pairs - unmapped_r2}\t{each['minutes'] * 60:.2f}")
        for category, share in (("r1_unmapped", "r1"), ("r2_unmapped", "r2"), ("both_unmapped", "both"),
                                ("off_tile", "off_tile"), ("ambiguous", None)):
            value = each[share] if share else 0.0
            categories.append(f"{each['job']}\t{category}\t{round(pairs * value / 100)}\t{value:.2f}")
    return "\n".join(["## samples", "sample\tjob\trole\ttile\tr1_file\tr2_file\tpairs\tpercent_of_job\tr1_bytes\tr2_bytes"]
                     + samples + ["", "## jobs", "job\tpairs_in\tassigned\tunassigned\tassigned_percent\tr1_aligned\t"
                                  "r2_aligned\twall_seconds"] + jobs + ["", "## categories",
                                                                         "job\tcategory\tpairs\tpercent_of_job"]
                     + categories + ["", "## links", "name\ttarget", ""])


def plate(outlier=None, noise_seed=1, size=8):
    """12 kinds of `size` groups, like the real plate. The shares vary less between groups than the tool can tell apart."""
    rng = random.Random(noise_seed)
    groups, job = [], 97
    for kind in KINDS:
        for _ in range(size):
            groups.append(group(job, kind, assigned=98.0 + rng.uniform(-0.04, 0.04), off_tile=1.3 + rng.uniform(-0.04, 0.04),
                                r1=0.26 + rng.uniform(-0.02, 0.02), minutes=25 + rng.uniform(-3, 3)))
            job += 1
    if outlier:
        outlier(groups)
    return groups


class SummaryTestCase(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="plate_summary_")
        self.addCleanup(shutil.rmtree, self.root, True)
        self.path = os.path.join(self.root, "demux_manifest.tsv")

    def write(self, text):
        with open(self.path, "w") as handle:
            handle.write(text)

    def run_tool(self, text, *extra):
        self.write(text)
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            try:
                code = TOOL.main([self.path, *extra])
            except SystemExit as stop:
                code = stop.code
        return code, shown.getvalue(), errors.getvalue()


class ParsingTests(SummaryTestCase):
    def test_the_two_real_groups_are_read_with_the_numbers_of_their_manifest(self):
        records = TOOL.group_records(REAL_MANIFEST)
        self.assertEqual([record["job"] for record in records], ["97", "102"])
        first, second = records
        self.assertEqual((first["tiles"], first["pairs_in"], first["assigned"]), ("1+12", 10351886, 98.06))
        self.assertEqual((first["off_tile"], first["r1_unmapped"], first["r2_unmapped"], first["both_unmapped"]),
                         (1.31, 0.26, 0.26, 0.11))
        self.assertAlmostEqual(first["minutes"], 1893.08 / 60)
        self.assertEqual((second["tiles"], second["assigned"], second["off_tile"]), ("6+7", 97.80, 1.69))

    def test_the_tiles_of_a_group_are_in_numeric_order(self):
        text = manifest_text([group(97, ("12", "1")), group(98, ("11", "2"))])
        self.assertEqual([record["tiles"] for record in TOOL.group_records(text)], ["1+12", "2+11"])

    def test_the_groups_come_in_the_order_of_their_job_numbers(self):
        text = manifest_text([group(100, ("1", "12")), group(97, ("1", "12")), group(98, ("1", "12"))])
        self.assertEqual([record["job"] for record in TOOL.group_records(text)], ["97", "98", "100"])

    def test_a_missing_table_is_named(self):
        text = REAL_MANIFEST.replace("## categories", "## category")
        code, _, errors = self.run_tool(text)
        self.assertEqual(code, 1)
        self.assertIn("no '## categories' table", errors)

    def test_a_missing_category_row_is_named_with_its_job(self):
        text = REAL_MANIFEST.replace("102\toff_tile\t154776\t1.69\n", "")
        code, _, errors = self.run_tool(text)
        self.assertEqual(code, 1)
        self.assertIn("no row for job 102, category 'off_tile'", errors)

    def test_a_missing_column_is_named(self):
        text = REAL_MANIFEST.replace("assigned_percent", "assigned_pct")
        code, _, errors = self.run_tool(text)
        self.assertEqual(code, 1)
        self.assertIn("'jobs' table has no column 'assigned_percent'", errors)

    def test_a_manifest_that_cannot_be_read_is_an_error_and_not_a_traceback(self):
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            code = TOOL.main([os.path.join(self.root, "nothing.tsv")])
        self.assertEqual(code, 1)
        self.assertIn("nothing.tsv", errors.getvalue())


class SummaryTests(SummaryTestCase):
    def test_the_totals_of_the_real_groups(self):
        code, shown, errors = self.run_tool(REAL_MANIFEST)
        self.assertEqual((code, errors), (0, ""))
        self.assertIn("2 index groups, 19,522,379 pairs", shown)
        self.assertRegex(shown, r"assigned 97\.9\d%")
        self.assertIn("job time: 0.8 hours", shown)

    def test_a_kind_with_too_few_groups_is_not_judged_and_says_so(self):
        _, shown, _ = self.run_tool(REAL_MANIFEST)
        self.assertIn("not judged: tiles 1+12 have only 1 group(s), fewer than 5", shown)
        self.assertIn("not judged: tiles 6+7 have only 1 group(s), fewer than 5", shown)

    def test_a_plate_whose_groups_are_alike_has_nothing_to_flag(self):
        _, shown, _ = self.run_tool(manifest_text(plate()))
        self.assertIn("96 index groups, 960,000,000 pairs", shown)
        self.assertTrue(shown.rstrip().endswith("none"), shown[-300:])

    def test_the_table_has_one_line_for_every_kind_with_its_group_count(self):
        _, shown, _ = self.run_tool(manifest_text(plate()))
        table = [line for line in shown.splitlines() if line.startswith("  ") and " 8 " in line[:16]]
        self.assertEqual(len(table), 12)

    def test_a_group_with_a_high_r1_unmapped_share_is_listed_with_its_job_and_kind(self):
        def spoil(groups):
            groups[3]["r1"] = 4.0                            # job 100, one of the eight groups of tiles 1+12
        _, shown, _ = self.run_tool(manifest_text(plate(outlier=spoil)))
        self.assertIn("job 100 (tiles 1+12): R1 unmapped 4.00% against a median of", shown)
        self.assertEqual(shown.count("job 100"), 1)
        self.assertNotIn("none", shown.split("robust deviations):")[1])

    def test_only_the_group_that_differs_is_listed(self):
        def spoil(groups):
            groups[30]["off_tile"] = 9.0
        _, shown, _ = self.run_tool(manifest_text(plate(outlier=spoil)))
        listed = [line for line in shown.splitlines() if line.startswith("  job ")]
        self.assertEqual(len(listed), 1)
        self.assertIn("job 127", listed[0])
        self.assertIn("off tile 9.00%", listed[0])

    def test_a_group_among_identical_ones_is_still_listed(self):
        groups = [group(97 + number, ("1", "12")) for number in range(8)]
        groups[3]["assigned"] = 96.0
        _, shown, _ = self.run_tool(manifest_text(groups))
        self.assertIn("job 100 (tiles 1+12): assigned 96.00% against a median of 98.00%", shown)

    def test_a_difference_below_the_precision_of_the_manifest_is_not_listed(self):
        groups = [group(97 + number, ("1", "12")) for number in range(8)]
        groups[3]["assigned"] = 97.9
        _, shown, _ = self.run_tool(manifest_text(groups))
        self.assertTrue(shown.rstrip().endswith("none"))

    def test_the_threshold_decides_what_is_listed(self):
        groups = [group(97 + number, ("1", "12"), r1=0.26 + 0.01 * (number % 3)) for number in range(8)]
        groups[3]["r1"] = 0.7
        self.assertIn("job 100", self.run_tool(manifest_text(groups))[1])
        self.assertNotIn("job 100", self.run_tool(manifest_text(groups), "--flag", "50")[1])

    def test_the_shares_of_all_pairs_are_weighted_by_the_pairs_of_each_group(self):
        groups = [group(97, ("1", "12"), assigned=90.0, pairs=1_000_000),
                  group(98, ("2", "11"), assigned=100.0, pairs=3_000_000)]
        _, shown, _ = self.run_tool(manifest_text(groups))
        self.assertIn("assigned 97.50%", shown)


class CsvTests(SummaryTestCase):
    def test_one_row_for_every_group_is_written_for_a_spreadsheet(self):
        out = os.path.join(self.root, "groups.csv")
        code, shown, _ = self.run_tool(REAL_MANIFEST, "--csv", out)
        self.assertEqual(code, 0)
        self.assertIn(f"wrote {out}", shown)
        with open(out) as handle:
            lines = handle.read().splitlines()
        self.assertEqual(lines[0], "job,tiles,pairs_in,assigned_percent,off_tile_percent,r1_unmapped_percent,"
                                   "r2_unmapped_percent,both_unmapped_percent,minutes")
        self.assertEqual(lines[1], "97,1+12,10351886,98.06,1.31,0.26,0.26,0.11,31.55")
        self.assertEqual(len(lines), 3)

    def test_an_existing_csv_is_not_overwritten(self):
        out = os.path.join(self.root, "groups.csv")
        open(out, "w").write("keep me")
        code, _, errors = self.run_tool(REAL_MANIFEST, "--csv", out)
        self.assertEqual(code, 1)
        self.assertIn("already exists", errors)
        self.assertEqual(open(out).read(), "keep me")


if __name__ == "__main__":
    unittest.main()