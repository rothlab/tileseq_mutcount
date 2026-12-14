# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for prototypes/demux/plate_lost_pairs.py (ticket 2.6, watch item W1): the accounting of one index group between a strict
run and a lies-in run (kept, lost, moved, vanished, added), the checks of the two manifests against each other, and the whole
tool on two runs made with the stand-in for bowtie2 (standin_aligner.py), in which one pair of each kind is planted.

Run with:  python -m pytest tests/test_demux_plate_lost_pairs.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_plate_lost_pairs.py"
"""
import contextlib
import gzip
import io
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "prototypes", "demux"))

import plate_lost_pairs as P
from test_demux_cli import CliTestCase


# -- the counting of one group, as a pure function -----------------------------------------------------------------------
class AccountTests(unittest.TestCase):
    def rows(self, strict, new, off, **options):
        return P.account(strict, new, off, **options)

    def test_a_pair_in_the_new_file_of_the_same_sample_is_kept(self):
        rows = self.rows({"A": [b"p1", b"p2"], "B": [b"q1"]}, {"A": [b"p1", b"p2"], "B": [b"q1"]}, [])
        self.assertEqual((rows["A"]["kept"], rows["A"]["lost"], rows["A"]["added"]), (2, 0, 0))
        self.assertEqual((rows["B"]["kept"], rows["B"]["strict"], rows["B"]["new"]), (1, 1, 1))

    def test_a_pair_in_the_off_tile_file_is_lost_and_its_name_is_kept(self):
        rows = self.rows({"A": [b"p1", b"p2"]}, {"A": [b"p1"]}, [b"p2", b"x"])
        self.assertEqual((rows["A"]["kept"], rows["A"]["lost"], rows["A"]["vanished"]), (1, 1, 0))
        self.assertEqual(rows["A"]["lost_names"], [b"p2"])

    def test_a_pair_in_the_new_file_of_another_sample_is_moved_there(self):
        rows = self.rows({"A": [b"p1"], "B": [b"q1"]}, {"A": [], "B": [b"q1", b"p1"]}, [])
        self.assertEqual((rows["A"]["moved_out"], rows["A"]["kept"], rows["A"]["lost"]), (1, 0, 0))
        self.assertEqual((rows["B"]["moved_in"], rows["B"]["kept"], rows["B"]["added"]), (1, 1, 0))

    def test_a_pair_in_no_file_of_the_new_run_has_vanished(self):
        rows = self.rows({"A": [b"p1", b"p2"]}, {"A": [b"p1"]}, [])
        self.assertEqual((rows["A"]["vanished"], rows["A"]["lost"], rows["A"]["kept"]), (1, 0, 1))

    def test_the_added_pairs_are_those_of_the_new_file_that_the_strict_file_did_not_have(self):
        rows = self.rows({"A": [b"p1"]}, {"A": [b"p1", b"n1", b"n2"]}, [])
        self.assertEqual((rows["A"]["strict"], rows["A"]["new"], rows["A"]["kept"], rows["A"]["added"]), (1, 3, 1, 2))

    def test_the_pairs_of_the_two_files_add_up(self):
        rows = self.rows({"A": [b"a1", b"a2", b"a3", b"a4"], "B": [b"b1"]}, {"A": [b"a1", b"n"], "B": [b"b1", b"a2"]}, [b"a3"])
        a = rows["A"]
        self.assertEqual(a["strict"], a["kept"] + a["lost"] + a["moved_out"] + a["vanished"])
        self.assertEqual(a["new"], a["kept"] + a["moved_in"] + a["added"])
        self.assertEqual((a["kept"], a["lost"], a["moved_out"], a["vanished"], a["added"]), (1, 1, 1, 1, 1))

    def test_only_the_first_lost_names_are_kept_but_all_are_counted(self):
        names = [f"p{i}".encode() for i in range(30)]
        rows = self.rows({"A": names}, {"A": []}, names, keep=5)
        self.assertEqual((rows["A"]["lost"], rows["A"]["lost_names"]), (30, names[:5]))

    def test_a_key_function_gives_the_same_counts(self):
        strict, new, off = {"A": [b"p1", b"p2", b"p3"]}, {"A": [b"p1"]}, [b"p2"]
        plain, hashed = self.rows(strict, new, off), self.rows(strict, new, off, key=hash)
        for column in ("strict", "new", "kept", "lost", "vanished", "added"):
            self.assertEqual(plain["A"][column], hashed["A"][column], column)

    def test_the_names_of_a_file_are_the_first_word_of_every_fourth_line(self):
        import tempfile
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "x.fastq.gz")
            with gzip.open(path, "wt") as handle:
                handle.write("@a 1:N:0:AA\nACGT\n+\nIIII\n@b 1:N:0:AA\n@@@@\n+\nIIII\n")
            self.assertEqual(list(P.read_names(path)), [b"a", b"b"])

    def test_a_file_that_cannot_be_read_is_an_input_error(self):
        with self.assertRaises(P.InputError):
            list(P.read_names("/no/such/file.fastq.gz"))


# -- the manifests ---------------------------------------------------------------------------------------------------------
def run_of(samples, off=True, categories=()):
    return {"samples": [dict(sample=s, job=j, tile=t, pairs=str(n)) for s, j, t, n in samples],
            "off_tile_files": [dict(job="97", r1_file="off_tile/97_S97_off_tile_R1_001.fastq.gz")] if off else [],
            "categories": [dict(job=j, category=c, pairs=str(n)) for j, c, n in categories]}


class ManifestTests(unittest.TestCase):
    SAMPLES = [("97", "97", "1", 10), ("193", "97", "12", 20)]

    def test_two_runs_of_the_same_samples_fit(self):
        self.assertEqual(P.check_manifests(run_of(self.SAMPLES, off=False), run_of(self.SAMPLES)), [])

    def test_samples_that_are_in_only_one_run_are_reported(self):
        problems = P.check_manifests(run_of(self.SAMPLES), run_of(self.SAMPLES[:1]))
        self.assertEqual(len(problems), 1)
        self.assertIn("193", problems[0])

    def test_a_sample_in_another_tile_is_reported(self):
        other = [("97", "97", "1", 10), ("193", "97", "11", 20)]
        problems = P.check_manifests(run_of(self.SAMPLES), run_of(other))
        self.assertTrue(any("193" in problem and "tile" in problem for problem in problems), problems)

    def test_a_new_run_without_off_tile_files_is_reported(self):
        problems = P.check_manifests(run_of(self.SAMPLES), run_of(self.SAMPLES, off=False))
        self.assertTrue(any("off-tile" in problem for problem in problems), problems)

    def category_run(self, assigned, off, unmapped=5):
        return run_of(self.SAMPLES, categories=[("97", "assigned:1", assigned[0]), ("97", "assigned:12", assigned[1]),
                                                ("97", "off_tile", off), ("97", "r1_unmapped", unmapped)])

    def test_what_leaves_off_tile_is_what_enters_the_tiles(self):
        accounting = P.job_accounting(self.category_run((10, 20), 8), self.category_run((10, 23), 5))
        self.assertEqual(accounting["97"], (30, 33, 8, 5, True, True))

    def test_a_job_that_does_not_balance_is_seen(self):
        accounting = P.job_accounting(self.category_run((10, 20), 8), self.category_run((10, 23), 6))
        self.assertFalse(accounting["97"][5])

    def test_a_change_in_the_unmapped_pairs_is_seen(self):
        accounting = P.job_accounting(self.category_run((10, 20), 8), self.category_run((10, 23), 5, unmapped=4))
        self.assertFalse(accounting["97"][4])


# -- the whole tool, on two runs made with the stand-in ---------------------------------------------------------------------
# The pairs of the group of samples 97 (tile 1) and 193 (tile 12). Each mate carries its own alignment in its name, as the stand-in
# aligner needs: name, (position, CIGAR, length of the read) of each mate. Tile 12 is CDS 1117 to 1188 (reference 1227 to 1298).
PAIRS_97 = [
    ("full", (1227, "72M", 72), (1227, "72M", 72)),                    # both rules: tile 12
    ("short", (1204, "70M81S", 151), (1204, "70M81S", 151)),           # strict sets it aside, lies-in takes it: ADDED
    ("boundary", (1149, "150M", 150), (1187, "112M", 112)),            # strict takes it; the mates lie in tiles 11 and 12: LOST
    ("neighbour", (1200, "41M110S", 151), (1200, "41M110S", 151)),     # a read of the next tile: set aside by both
    ("mixed", (1227, "72M", 72), (114, "36M", 36)),                    # the mates in two places: set aside by both
]


class PlateRunsTests(CliTestCase):
    def setUp(self):
        super().setUp()
        for mate in (1, 2):                                            # the raw files of job 97 hold these pairs
            with gzip.open(os.path.join(self.raw, f"97_S97_R{mate}_001.fastq.gz"), "wt") as handle:
                for label, first, second in PAIRS_97:
                    position, cigar, length = (first, second)[mate - 1]
                    name = f"{label}__m1-{first[0]}-{first[1]}__m2-{second[0]}-{second[1]}"
                    handle.write(f"@{name} {mate}:N:0:AAAA\n{('ACGT' * 100)[:length]}\n+\n{'I' * length}\n")
        self.strict_out, self.new_out = os.path.join(self.root, "strict"), os.path.join(self.root, "new")
        self.out = self.strict_out
        self.assertEqual(self.run_command("--tile-rule", "strict", "--no-off-tile")[0], 0)
        self.out = self.new_out
        self.assertEqual(self.run_command()[0], 0)
        self.table_path, self.lost_dir = os.path.join(self.root, "table.tsv"), os.path.join(self.root, "lost")

    def tool(self, *extra, strict=None, new=None):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stderr(err):
            code = P.main([strict or self.strict_out, new or self.new_out, "--out", self.table_path, "--lost-dir", self.lost_dir, *extra], out=out)
        return code, out.getvalue(), err.getvalue()

    def rows(self):
        with open(self.table_path) as handle:
            lines = [line.rstrip("\n").split("\t") for line in handle]
        return {fields[0]: dict(zip(lines[0], fields)) for fields in lines[1:]}

    def test_a_pair_of_each_kind_is_counted_where_it_belongs(self):
        code, _, _ = self.tool()
        self.assertEqual(code, 0)
        row = self.rows()["193"]
        self.assertEqual((row["strict"], row["new"], row["kept"], row["lost"], row["added"]), ("2", "2", "1", "1", "1"))
        self.assertEqual((row["moved_out"], row["moved_in"], row["vanished"]), ("0", "0", "0"))

    def test_a_sample_with_nothing_planted_is_all_kept(self):
        self.tool()
        for sample in ("98", "194"):
            row = self.rows()[sample]
            self.assertEqual((row["strict"], row["kept"], row["lost"], row["added"]), ("2", "2", "0", "0"), sample)

    def test_there_is_a_row_for_each_sample_with_its_job_and_tile(self):
        self.tool()
        rows = self.rows()
        self.assertEqual(sorted(rows), ["193", "194", "97", "98"])
        self.assertEqual((rows["193"]["job"], rows["193"]["tile"], rows["97"]["tile"]), ("97", "12", "1"))

    def test_the_lost_pair_is_named_in_a_file_for_its_sample(self):
        self.tool()
        self.assertEqual(sorted(os.listdir(self.lost_dir)), ["193.txt"])
        with open(os.path.join(self.lost_dir, "193.txt")) as handle:
            self.assertEqual(handle.read().split(), ["boundary__m1-1149-150M__m2-1187-112M"])

    def test_the_report_says_that_the_lost_pair_is_above_the_line_and_it_is_not_an_error(self):
        code, shown, _ = self.tool()
        self.assertEqual(code, 0)
        self.assertIn("ABOVE THE LINE: 1 sample(s): 193", shown)
        self.assertIn("pairs moved from one sample to another: 0", shown)

    def test_a_line_above_the_rate_of_the_sample_puts_it_below(self):
        code, shown, _ = self.tool("--line", "0.5")                     # 1 lost of 2 is exactly 0.5: not more than the line
        self.assertEqual(code, 0)
        self.assertIn("below the line in every sample", shown)

    def test_the_report_has_a_row_for_every_tile(self):
        _, shown, _ = self.tool()
        for tile in ("1", "2", "11", "12"):
            self.assertRegex(shown, rf"(?m)^\s+{tile}\s+1\s")

    def test_only_the_jobs_asked_for_are_read(self):
        self.tool("--only", "98")
        self.assertEqual(sorted(self.rows()), ["194", "98"])

    def test_a_pair_that_the_new_run_lost_altogether_is_an_error(self):
        path = os.path.join(self.new_out, "193_S193_R1_001.fastq.gz")
        with gzip.open(path, "rt") as handle:
            lines = handle.read().splitlines()
        with gzip.open(path, "wt") as handle:                          # drop the first record: it is in no file now
            handle.write("\n".join(lines[4:]) + "\n")
        code, shown, _ = self.tool()
        self.assertEqual(code, 1)
        self.assertIn("FAIL", shown)
        self.assertEqual(self.rows()["193"]["vanished"], "1")

    def test_counts_that_differ_from_the_manifest_are_an_error(self):
        path = os.path.join(self.new_out, "demux_manifest.tsv")
        with open(path) as handle:
            text = handle.read()
        assert "193_S193_R1_001.fastq.gz\t193_S193_R2_001.fastq.gz\t2\t" in text
        with open(path, "w") as handle:
            handle.write(text.replace("193_S193_R1_001.fastq.gz\t193_S193_R2_001.fastq.gz\t2\t", "193_S193_R1_001.fastq.gz\t193_S193_R2_001.fastq.gz\t3\t"))
        code, shown, _ = self.tool()
        self.assertEqual(code, 1)
        self.assertIn("in its manifest", shown)

    def test_a_strict_count_that_differs_from_its_manifest_is_an_error(self):
        path = os.path.join(self.strict_out, "demux_manifest.tsv")
        with open(path) as handle:
            text = handle.read()
        marker = "193_S193_R1_001.fastq.gz\t193_S193_R2_001.fastq.gz\t2\t"
        assert marker in text
        with open(path, "w") as handle:
            handle.write(text.replace(marker, marker.replace("\t2\t", "\t3\t")))
        code, shown, _ = self.tool()
        self.assertEqual(code, 1)
        self.assertIn("strict file", shown)

    def test_a_pair_of_the_strict_file_that_is_in_no_file_of_the_new_run_is_an_error_by_itself(self):
        path = os.path.join(self.strict_out, "193_S193_R1_001.fastq.gz")
        with gzip.open(path, "rt") as handle:
            lines = handle.read().splitlines()
        lines[0] = "@ghost 1:N:0:AAAA"                                # the same number of pairs, one of them unknown to the new run
        with gzip.open(path, "wt") as handle:
            handle.write("\n".join(lines) + "\n")
        code, shown, _ = self.tool()
        self.assertEqual(code, 1)
        self.assertIn("are in no file of the new run", shown)
        self.assertNotIn("in its manifest", shown)

    def test_a_new_run_without_off_tile_files_is_an_error(self):
        other = os.path.join(self.root, "no_off_tile")
        self.out = other
        self.assertEqual(self.run_command("--no-off-tile")[0], 0)
        code, shown, _ = self.tool(new=other)
        self.assertEqual(code, 1)
        self.assertIn("no off-tile files", shown)

    def test_a_manifest_without_a_column_that_the_tool_needs_says_which(self):
        path = os.path.join(self.strict_out, "demux_manifest.tsv")
        with open(path) as handle:
            text = handle.read()
        with open(path, "w") as handle:
            handle.write(text.replace("\tpairs\tpercent_of_job\tr1_bytes", "\tcount\tpercent_of_job\tr1_bytes", 1))
        code, _, error = self.tool()
        self.assertEqual(code, 2)
        self.assertIn("samples table has no column pairs", error)

    def test_a_folder_without_a_manifest_cannot_be_used(self):
        code, _, error = self.tool(new=os.path.join(self.root, "nowhere"))
        self.assertEqual(code, 2)
        self.assertIn("cannot continue", error)

    def test_two_workers_give_the_same_table_as_one(self):
        def table_text():
            with open(self.table_path) as handle:
                return handle.read()
        self.tool()
        one = table_text()
        self.tool("--workers", "2")
        self.assertEqual(table_text(), one)


if __name__ == "__main__":
    unittest.main()
