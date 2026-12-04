# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for make_plate_sheet.py (ticket 1.8), the tool in prototypes/demux/ that builds the parameter sheet of a whole
plate from the plate's template sheet (AAT.csv, with an empty Sequencing samples table) and its assignment file
(AAT_WT.csv). The template here has the structure of the real AAT.csv, line by line, with a random sequence; the
assignments are made up.

Run with:  python -m pytest tests/test_demux_plate_sheet.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import io
import os
import random
import shutil
import tempfile
import unittest
from unittest import mock

from TileSeqDemux.sheet import SheetLabels, SheetReader
from prototype_tools import load_tool

TOOL = load_tool("make_plate_sheet")
HEADER = "Sample ID,Tile ID,Condition,Background,Replicate,,Tile ID,Condition,Background,Replicate,sampleID2"
TILES = [(1, 2, 13), (2, 14, 49), (3, 50, 87), (4, 88, 123), (5, 124, 160), (6, 161, 195), (7, 196, 229), (8, 230, 264),
         (9, 265, 301), (10, 302, 337), (11, 338, 372), (12, 373, 396)]


def template_text(newline="\n", samples=None, index=False, cds_end=1328, tiles=True, time_points=True, trailing=""):
    """The text of a plate template with the structure of the real AAT.csv."""
    sequence = "".join(random.Random(7).choice("acgt") for _ in range(1400))
    lines = ["Project name:,SERPNA1 Z Library pDEST pool,,,", ",,,,", "Template construct,,,,", "Gene name:,SERPINA1wt,,,",
             f"Sequence:,{sequence},,,", "CDS start:,111,,,", f"CDS end:,{cds_end},,,",
             "Uniprot Accession:,P01009,,,", ",,,,", "Assay Type:,,,,", "Assay Name:,Assay,,,",
             "Assay Description:,Assay,,,", "Negative selection?,No,,,", ",,,,",
             "Conditions and replicates,,,,", "Condition IDs:,WT,NonSelect,Trypsin,", "Descriptions:,,,,",
             "Number of Replicates:,2,2,2,", "Number of time points:,1,1,1,", ",,,,", "Mutagenesis Regions,,,,",
             "Region Number,Start AA,End AA,,", "1,2,123,,", "2,124,264,,", "3,265,396,,", ",,,,"]
    if tiles:
        tile_rows = [f"{number},{start},{end},," for number, start, end in TILES]
        lines += ["Sequencing Tiles,,,,", "Tile Number,Start AA,End AA,,"] + tile_rows + [",,,,"]
    lines += ["Condition definitions,,,,", "Condition 1,Relationship,Condition 2,,", "Trypsin,is_selection_for,NonSelect,,",
              "WT,is_wt_control_for,Trypsin,,", "WT,is_wt_control_for,NonSelect,,", ",,,,"]
    if time_points:
        lines += ["Time point definitions,,,,", "Time point name,Time,Unit,,", "1,0,h,,", ",,,,"]
    lines += ["Sequencing samples,,,,", "Sample ID,Tile ID,Condition,Time point,Replicate"]
    lines += list(samples or [])
    lines += [",,,,", "Variant calling parameters,,,,", "Posterior threshold:,0.9,,,", "Minimum coverage:,0.9,,,",
              "Per-base mutation rate:,0.0025,,,", "Maximum depth drop:,0.2,,,", ",,,,", "Scoring function parameters,,,,",
              "Minimum read count:,10,,,", "WT filter quantile:,0.9,,,", "Pseudo-replicates:,8,,,", "SD threshold:,0.3,,,",
              "Replicate disagreement factor:,10,,,", "Maximum logPhi SD:,1,,,", ",,,,", "Score scaling pivots,,,,",
              "Condition,Time point,Region,Type,Value"]
    if index:
        lines += [",,,,", "Index Samples,,,,", "Shared Sample ID,Unique Sample ID,,,", "97,193,,,"]
    return newline.join(lines) + trailing + (newline if not trailing else "")


def assignment_line(shared, tile, tile2, unique, condition="NonSelect", condition2="NegControl",
                    replicate="4", replicate2="3"):
    return f"{shared},{tile},{condition},Z,{replicate},,{tile2},{condition2},Z,{replicate2},{unique}"


def plate_rows(count=96):
    """Rows like those of the real plate: tile t with tile 13 - t, and the second sample is the first plus 96."""
    rows = []
    for index in range(count):
        tile = index % 12 + 1
        rows.append(assignment_line(f"sample{97 + index}", tile, 13 - tile, 193 + index))
    return rows


class PlateSheetTestCase(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="plate_sheet_")
        self.addCleanup(shutil.rmtree, self.root, True)
        self.template_path = os.path.join(self.root, "AAT.csv")
        self.assignments_path = os.path.join(self.root, "AAT_WT.csv")
        self.out_path = os.path.join(self.root, "plate.csv")
        self.write_template(template_text())

    def write_template(self, text):
        with open(self.template_path, "w", newline="") as handle:
            handle.write(text)

    def write_assignments(self, rows, header=HEADER, newline="\n", final_newline=True):
        with open(self.assignments_path, "w", newline="") as handle:
            handle.write(newline.join([header] + list(rows)) + (newline if final_newline else ""))

    def run_tool(self, rows=None, *extra, header=HEADER):
        self.write_assignments(plate_rows(6) if rows is None else rows, header=header)
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            try:
                code = TOOL.main([self.template_path, self.assignments_path, self.out_path, *extra])
            except SystemExit as stop:
                code = stop.code
        return code, shown.getvalue(), errors.getvalue()

    def sheet_lines(self):
        with open(self.out_path, newline="") as handle:
            return handle.read().split("\n")

    def assert_refused(self, rows=None, *extra, expected=(), template=None, header=HEADER):
        if template is not None:
            self.write_template(template)
        code, _, errors = self.run_tool(rows, *extra, header=header)
        self.assertEqual(code, 1, errors)
        self.assertFalse(os.path.exists(self.out_path), "a file was written")
        for text in expected:
            self.assertIn(text, errors)
        return errors


class GoodPlateTests(PlateSheetTestCase):
    def test_a_whole_plate_gives_a_sheet_that_the_reader_accepts(self):
        code, shown, errors = self.run_tool(plate_rows(96))
        self.assertEqual((code, errors), (0, ""))
        sheet = SheetReader().read(self.out_path)
        self.assertEqual((len(sheet.groups), len(sheet.samples)), (96, 192))
        self.assertEqual([group.shared for group in sheet.groups], [str(number) for number in range(97, 193)])
        self.assertEqual(sheet.groups[0].unique, ("193",))
        self.assertEqual((sheet.samples["97"].tile, sheet.samples["193"].tile), ("1", "12"))
        self.assertEqual((sheet.samples["97"].condition, sheet.samples["193"].condition), ("NonSelect", "NegControl"))
        self.assertEqual((sheet.samples["97"].replicate, sheet.samples["193"].replicate), ("4", "3"))
        self.assertIn("96 physical samples, 192 samples in all", shown)
        self.assertIn("96 index groups, 192 samples", shown)

    def test_the_tile_pairs_are_counted(self):
        _, shown, _ = self.run_tool(plate_rows(96))
        self.assertIn("1+12 x16, 2+11 x16, 3+10 x16, 4+9 x16, 5+8 x16, 6+7 x16", shown)

    def test_the_samples_are_listed_in_the_order_of_their_ids(self):
        self.run_tool(plate_rows(96))
        lines = self.sheet_lines()
        start = lines.index("Sample ID,Tile ID,Condition,Time point,Replicate") + 1
        ids = [int(line.split(",")[0]) for line in lines[start:start + 192]]
        self.assertEqual(ids, list(range(97, 289)))
        self.assertEqual(lines[start + 192], ",,,,")

    def test_a_sample_row_has_the_template_columns_with_the_time_point_of_the_template(self):
        self.run_tool(plate_rows(2))
        lines = self.sheet_lines()
        self.assertIn("97,1,NonSelect,1,4", lines)
        self.assertIn("193,12,NegControl,1,3", lines)

    def test_a_time_point_can_be_given(self):
        self.run_tool(plate_rows(2), "--time-point", "2")
        self.assertIn("97,1,NonSelect,2,4", self.sheet_lines())

    def test_the_rest_of_the_template_is_copied_as_it_is(self):
        template = template_text().split("\n")[:-1]
        self.run_tool(plate_rows(6))
        lines = self.sheet_lines()
        header = template.index("Sample ID,Tile ID,Condition,Time point,Replicate")
        self.assertEqual(lines[:header + 1], template[:header + 1])
        rest = template[header + 1:]
        start = header + 1 + 12                                           # six physical samples, two rows each
        self.assertEqual(lines[start:start + len(rest)], rest)

    def test_the_index_samples_section_follows_an_empty_row_at_the_end(self):
        self.run_tool(plate_rows(3))
        self.assertEqual(self.sheet_lines()[-7:], [",,,,", "Index Samples,,,,", "Shared Sample ID,Unique Sample ID,,,",
                                                   "97,193,,,", "98,194,,,", "99,195,,,", ""])

    def test_the_prefix_sample_is_optional_and_its_case_does_not_matter(self):
        code, _, errors = self.run_tool([assignment_line("97", 1, 12, 193), assignment_line("Sample98", 2, 11, 194),
                                         assignment_line("SAMPLE99", 3, 10, 195)])
        self.assertEqual((code, errors), (0, ""))
        self.assertEqual(sorted(SheetReader().read(self.out_path).samples)[:3], ["193", "194", "195"])

    def test_a_template_with_windows_line_endings_keeps_them(self):
        self.write_template(template_text(newline="\r\n"))
        code, _, errors = self.run_tool(plate_rows(4))
        self.assertEqual((code, errors), (0, ""))
        with open(self.out_path, "rb") as handle:
            data = handle.read()
        self.assertEqual(data.count(b"\n"), data.count(b"\r\n"))
        self.assertEqual(len(SheetReader().read(self.out_path).groups), 4)

    def test_blank_lines_at_the_end_of_the_template_do_not_double_the_empty_row(self):
        self.write_template(template_text(trailing="\n\n"))
        self.run_tool(plate_rows(2))
        lines = self.sheet_lines()
        self.assertEqual(lines[lines.index("Index Samples,,,,") - 1], ",,,,")
        self.assertNotEqual(lines[lines.index("Index Samples,,,,") - 2], "")

    def test_a_file_that_does_not_end_with_a_newline_is_read(self):
        self.write_assignments(plate_rows(3), final_newline=False)
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            code = TOOL.main([self.template_path, self.assignments_path, self.out_path])
        self.assertEqual((code, errors.getvalue()), (0, ""))
        self.assertEqual(len(SheetReader().read(self.out_path).groups), 3)

    def test_the_labels_of_the_index_section_are_the_ones_of_the_sheet_reader(self):
        with mock.patch.object(SheetLabels, "INDEX", "Pooled Samples"), \
                mock.patch.object(SheetLabels, "INDEX_HEADER", ("Pool", "Member")):
            code, _, errors = self.run_tool(plate_rows(2))
            self.assertEqual((code, errors), (0, ""))
            self.assertIn("Pooled Samples,,,,", self.sheet_lines())
            self.assertIn("Pool,Member,,,", self.sheet_lines())
            self.assertEqual(len(SheetReader().read(self.out_path).groups), 2)

    def test_without_the_reader_check_a_sheet_is_written_as_it_is(self):
        self.write_template(template_text().replace("12,373,396,,", "12,396,373,,"))           # the reader refuses this tile
        code, _, errors = self.run_tool(plate_rows(2), "--no-check")
        self.assertEqual((code, errors), (0, ""))
        self.assertTrue(os.path.exists(self.out_path))

    def test_a_warning_of_the_sheet_reader_is_shown_as_a_note_and_does_not_stop_it(self):
        self.write_template(template_text(cds_end=1329))                      # a CDS length that is not a multiple of 3
        code, shown, errors = self.run_tool(plate_rows(2))
        self.assertEqual((code, errors), (0, ""))
        self.assertIn("the sheet reader notes: the CDS (111 to 1329)", shown)
        self.assertTrue(os.path.exists(self.out_path))


class RefusalTests(PlateSheetTestCase):
    def test_it_never_overwrites(self):
        self.run_tool(plate_rows(2))
        before = open(self.out_path).read()
        code, _, errors = self.run_tool(plate_rows(3))
        self.assertEqual(code, 1)
        self.assertIn("already exists", errors)
        self.assertEqual(open(self.out_path).read(), before)

    def test_a_template_that_already_lists_samples_is_refused(self):
        self.assert_refused(expected=("already lists samples",), template=template_text(samples=["1,1,NonSelect,1,1"]))

    def test_a_template_that_already_has_an_index_section_is_refused(self):
        self.assert_refused(expected=("already has a 'Index Samples' section",), template=template_text(index=True))

    def test_a_template_without_a_tile_table_is_refused(self):
        self.assert_refused(expected=("no tile table",), template=template_text(tiles=False))

    def test_a_template_without_a_time_point_needs_one_on_the_command_line(self):
        self.write_template(template_text(time_points=False))
        self.assert_refused(expected=("no time point",))
        code, _, errors = self.run_tool(plate_rows(2), "--time-point", "1")
        self.assertEqual((code, errors), (0, ""))

    def test_a_wrong_header_is_refused(self):
        self.assert_refused(expected=("the header should be",), header=HEADER.replace("sampleID2", "partner"))

    def test_every_problem_of_the_assignment_file_is_reported_at_once(self):
        rows = [assignment_line("sample97", 1, 12, 193),
                assignment_line("sample97", 2, 11, 194),                 # 97 listed twice
                assignment_line("sampleX", 3, 10, 195),                  # not a number
                assignment_line("sample99", 4, 9, 193),                  # 193 is already the second sample of 97
                assignment_line("sample100", 5, 8, 97),                  # the second sample is a shared one
                assignment_line("sample101", 5, 40, 197),                # tile 40 is not in the template
                assignment_line("sample102", 6, 6, 198),                 # both on tile 6
                assignment_line("sample103", 7, 6, 103),                 # the second sample is the sample itself
                "sample104,1,NonSelect,Z"]                               # too short
        errors = self.assert_refused(rows)
        for text in ("line 3: sample 97 is listed twice (first on line 2)",
                     "the sample ID should be a number, found 'sampleX'",
                     "line 5: second sample 193 is already the second sample of 97 (line 2)",
                     "line 6: second sample 97 is also a shared sample (line 2)",
                     "the second tile '40' is not in the template's tile table",
                     "are both on tile 6", "the shared and the second sample are both 103",
                     "line 10: 4 cells, expected 11"):
            self.assertIn(text, errors)

    def test_an_assignment_file_with_a_header_and_no_rows_is_refused(self):
        self.assert_refused([], expected=("has a header but no sample rows",))

    def test_an_empty_assignment_file_is_refused(self):
        open(self.assignments_path, "w").close()
        shown, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(shown), contextlib.redirect_stderr(errors):
            code = TOOL.main([self.template_path, self.assignments_path, self.out_path])
        self.assertEqual(code, 1)
        self.assertIn("is empty", errors.getvalue())
        self.assertFalse(os.path.exists(self.out_path))

    def test_a_problem_that_only_the_sheet_reader_sees_is_reported_and_nothing_is_written(self):
        reversed_tile = template_text().replace("12,373,396,,", "12,396,373,,")
        self.assert_refused(expected=("the sheet reader of tileseq_demux does not accept the result",
                                      "tile 12 has start 396 and end 373"), template=reversed_tile)

    def test_a_missing_file_is_an_error_and_not_a_traceback(self):
        os.remove(self.template_path)
        code, _, errors = self.run_tool(plate_rows(2))
        self.assertEqual(code, 1)
        self.assertIn("cannot read or write a file", errors)


class FastqTests(PlateSheetTestCase):
    def setUp(self):
        super().setUp()
        self.fastq = os.path.join(self.root, "raw")
        os.mkdir(self.fastq)
        for number in (97, 98, 99):
            for mate in (1, 2):
                self.touch(f"{number}_S{number}_R{mate}_001.fastq.gz")

    def touch(self, name):
        open(os.path.join(self.fastq, name), "w").close()

    def rows(self):
        return plate_rows(3)

    def test_a_folder_with_every_file_is_accepted(self):
        code, _, errors = self.run_tool(self.rows(), "--fastq", self.fastq)
        self.assertEqual((code, errors), (0, ""))

    def test_a_missing_r2_file_is_reported(self):
        os.remove(os.path.join(self.fastq, "98_S98_R2_001.fastq.gz"))
        self.assert_refused(self.rows(), "--fastq", self.fastq, expected=("sample 98 should have one R2 file", "found 0"))

    def test_two_r1_files_for_one_sample_are_reported(self):
        self.touch("97_S97_R1_002.fastq.gz")
        self.assert_refused(self.rows(), "--fastq", self.fastq, expected=("sample 97 should have one R1 file", "found 2"))

    def test_a_second_sample_with_files_of_its_own_is_reported(self):
        self.touch("194_S194_R1_001.fastq.gz")
        self.assert_refused(self.rows(), "--fastq", self.fastq, expected=("second sample 194 has FASTQ files of its own",))

    def test_files_of_samples_that_are_not_listed_are_noted_but_do_not_stop_it(self):
        self.touch("150_S150_R1_001.fastq.gz")
        code, shown, errors = self.run_tool(self.rows(), "--fastq", self.fastq)
        self.assertEqual((code, errors), (0, ""))
        self.assertIn("FASTQ files of 1 sample(s) that the assignment file does not list: 150", shown)


if __name__ == "__main__":
    unittest.main()