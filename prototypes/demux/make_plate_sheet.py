"""Makes the parameter sheet of a whole plate for tileseq_demux (ticket 1.8) from the plate's template sheet and its
assignment file, so that the 96 index groups are not typed by hand.

    python make_plate_sheet.py TEMPLATE.csv ASSIGNMENTS.csv OUT.csv [--fastq FASTQ_DIR] [--time-point NAME] [--no-check]

TEMPLATE.csv is the plate's parameter sheet with an empty Sequencing samples table (AAT.csv). ASSIGNMENTS.csv has one row
per physical sample (AAT_WT.csv): the sample, its tile, condition, background and replicate, then the same for the second
sample that shares its index, whose ID is in the last column:

    Sample ID,Tile ID,Condition,Background,Replicate,,Tile ID,Condition,Background,Replicate,sampleID2
    sample97,1,NonSelect,Z,4,,12,NegControl,Z,3,193

OUT.csv is the template with every sample listed in its Sequencing samples table, in the order of the sample IDs, and an
Index Samples section at the end that pairs each physical sample with its second one. The Background column has no place
in the sheet and is dropped, and every sample gets the time point of the template (the first of its time point
definitions, or --time-point). The template is otherwise copied as it is.

It collects every problem it finds and writes nothing if there is one: a header that is not the one above, an ID that is
not a number, an ID used twice, a second sample that is also a shared one, a tile that the template does not have, and,
with --fastq, a shared sample without exactly one R1 and one R2 file or a second sample that has files of its own. It
then reads OUT.csv back with the sheet reader of tileseq_demux (when TileSeqDemux can be imported) and writes the file
only if the reader accepts it. It never overwrites a file. Python standard library only, apart from that last check.

Exit codes: 0 done, 1 a problem, with every reason printed.
"""
import argparse
import collections
import csv
import glob
import io
import os
import re
import sys

ASSIGNMENT_HEADER = ["Sample ID", "Tile ID", "Condition", "Background", "Replicate", "",
                     "Tile ID", "Condition", "Background", "Replicate", "sampleID2"]
DEFAULT_LABELS = {"index_title": "Index Samples", "index_header": ("Shared Sample ID", "Unique Sample ID"),
                  "tiles": "Tile Number", "samples": "Sample ID", "samples_second": "Tile ID"}
TIME_POINT_LABEL = "Time point name"
WIDTH_MINIMUM = 5
Assignment = collections.namedtuple("Assignment",
                                    "line shared tile condition replicate unique tile2 condition2 replicate2")


class PlateSheetError(Exception):
    """The sheet cannot be made. `problems` holds every reason."""

    def __init__(self, problems):
        self.problems = list(problems)
        super().__init__("; ".join(self.problems))


def load_reader():
    """(SheetError, SheetReader, SheetLabels) of tileseq_demux, or None when the package cannot be imported."""
    for attempt in (0, 1):
        try:
            from TileSeqDemux.sheet import SheetError, SheetLabels, SheetReader
            return SheetError, SheetReader, SheetLabels
        except ImportError:
            if attempt == 0:                    # run from prototypes/demux: the repository root is two folders up
                root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
                sys.path.insert(0, root)
    return None


def labels(reader):
    """The labels the sheet reader expects, so that a change there reaches this tool."""
    if reader is None:
        return DEFAULT_LABELS
    found = reader[2]
    return {"index_title": found.INDEX, "index_header": tuple(found.INDEX_HEADER), "tiles": found.TILES,
            "samples": found.SAMPLES, "samples_second": found.SAMPLES_SECOND_COLUMN}


def csv_row(line):
    return next(csv.reader([line])) if line.strip() else []


def csv_line(cells):
    buffer = io.StringIO()
    csv.writer(buffer, lineterminator="").writerow(cells)
    return buffer.getvalue()


def sample_name(text):
    """The ID of a sample: its name without the prefix `sample`, whatever the case."""
    return re.sub(r"^sample", "", text, flags=re.IGNORECASE)


def read_assignments(path, tiles, problems):
    """The Assignment rows of the assignment file; every problem goes into `problems`."""
    with open(path, newline="", encoding="utf-8-sig") as handle:
        rows = [(number, row) for number, row in enumerate(csv.reader(handle), 1) if any(cell.strip() for cell in row)]
    if not rows:
        problems.append(f"{path} is empty")
        return []
    header_number, header = rows[0]
    if [cell.strip() for cell in header] != ASSIGNMENT_HEADER:
        problems.append(f"line {header_number} of {path}: the header should be {','.join(ASSIGNMENT_HEADER)}, "
                        f"found {','.join(header)}")
        return []
    found, shared_seen, unique_seen = [], {}, {}
    known_tiles = ", ".join(sorted(tiles, key=int))
    for number, row in rows[1:]:
        if len(row) != len(ASSIGNMENT_HEADER):
            problems.append(f"line {number}: {len(row)} cells, expected {len(ASSIGNMENT_HEADER)}")
            continue
        cells = [cell.strip() for cell in row]
        shared, unique = sample_name(cells[0]), cells[10]
        ok = True
        for name, value, written in (("sample", shared, cells[0]), ("second sample", unique, unique)):
            if not value.isdigit():
                problems.append(f"line {number}: the {name} ID should be a number, found {written!r}")
                ok = False
        for name, tile in (("tile", cells[1]), ("second tile", cells[6])):
            if tile not in tiles:
                problems.append(f"line {number}: the {name} {tile!r} is not in the template's tile table ({known_tiles})")
                ok = False
        if not ok:
            continue
        if cells[1] == cells[6]:
            problems.append(f"line {number}: sample {shared} and its second sample {unique} are both on tile {cells[1]}")
        if shared == unique:
            problems.append(f"line {number}: the shared and the second sample are both {shared}")
        if shared in shared_seen:
            problems.append(f"line {number}: sample {shared} is listed twice (first on line {shared_seen[shared]})")
        if unique in unique_seen:
            first_shared, first_line = unique_seen[unique]
            problems.append(f"line {number}: second sample {unique} is already the second sample of {first_shared} "
                            f"(line {first_line})")
        shared_seen.setdefault(shared, number)
        unique_seen.setdefault(unique, (shared, number))
        found.append(Assignment(number, shared, cells[1], cells[2], cells[4], unique, cells[6], cells[7], cells[9]))
    for each in found:
        if each.unique in shared_seen and each.unique != each.shared:
            problems.append(f"line {each.line}: second sample {each.unique} is also a shared sample "
                            f"(line {shared_seen[each.unique]})")
    return found


def look_at_template(text, label_set, problems):
    """(tile numbers, index of the sample table's header row, the first time point, the width, the newline, the lines)."""
    newline = "\r\n" if "\r\n" in text else "\n"
    lines = text.split(newline)
    rows = [csv_row(line) for line in lines]
    width = max([len(row) for row in rows] + [WIDTH_MINIMUM])
    tiles = []
    for index, row in enumerate(rows):
        if row and row[0] == label_set["tiles"]:
            for tile_row in rows[index + 1:]:
                if not tile_row or not tile_row[0].strip():
                    break
                tiles.append(tile_row[0].strip())
            break
    if not tiles:
        problems.append(f"the template has no tile table (a row starting {label_set['tiles']!r})")
    start = [label_set["samples"], label_set["samples_second"]]
    headers = [index for index, row in enumerate(rows) if row[:2] == start]
    header_index = None
    if len(headers) != 1:
        problems.append(f"the template should have one sample table (a header row starting {','.join(start)}), "
                        f"found {len(headers)}")
    else:
        header_index = headers[0]
        following = rows[header_index + 1] if header_index + 1 < len(rows) else []
        if following and following[0].strip():
            problems.append(f"line {header_index + 2}: the template's sample table already lists samples; "
                            f"it must be empty")
    if any(row and row[0] == label_set["index_title"] for row in rows):
        problems.append(f"the template already has a {label_set['index_title']!r} section")
    time_point = None
    for index, row in enumerate(rows):
        following = rows[index + 1] if index + 1 < len(rows) else []
        if row and row[0] == TIME_POINT_LABEL and following and following[0].strip():
            time_point = following[0].strip()
            break
    return tiles, header_index, time_point, width, newline, lines


def check_fastq(folder, assignments, problems):
    """Every shared sample needs one R1 and one R2 file and no second sample may have any. Returns the notes."""
    def files(sample, mate):
        return glob.glob(os.path.join(folder, f"{sample}_*_R{mate}_*.fastq.gz"))
    for each in assignments:
        for mate in (1, 2):
            count = len(files(each.shared, mate))
            if count != 1:
                problems.append(f"line {each.line}: sample {each.shared} should have one R{mate} file in {folder}, "
                                f"found {count}")
        if files(each.unique, 1) or files(each.unique, 2):
            problems.append(f"line {each.line}: second sample {each.unique} has FASTQ files of its own in {folder}")
    listed = {each.shared for each in assignments}
    first_mates = glob.glob(os.path.join(folder, "*_R1_*.fastq.gz"))
    extra = sorted({os.path.basename(path).split("_")[0] for path in first_mates} - listed, key=str)
    if not extra:
        return []
    more = " ..." if len(extra) > 8 else ""
    return [f"FASTQ files of {len(extra)} sample(s) that the assignment file does not list: {', '.join(extra[:8])}{more}"]


def assemble(lines, header_index, assignments, time_point, label_set, width, newline):
    """The text of the finished sheet."""
    samples = []
    for each in assignments:
        samples.append((int(each.shared), each.shared, each.tile, each.condition, each.replicate))
        samples.append((int(each.unique), each.unique, each.tile2, each.condition2, each.replicate2))
    table = [csv_line([sample_id, tile, condition, time_point, replicate])
             for _, sample_id, tile, condition, replicate in sorted(samples)]
    body = lines[:header_index + 1] + table + lines[header_index + 1:]
    while body and body[-1] == "":
        body.pop()
    if any(cell.strip() for cell in csv_row(body[-1])):
        body.append("," * (width - 1))
    body.append(csv_line([label_set["index_title"]] + [""] * (width - 1)))
    body.append(csv_line(list(label_set["index_header"]) + [""] * (width - 2)))
    for each in sorted(assignments, key=lambda assignment: int(assignment.shared)):
        body.append(csv_line([each.shared, each.unique] + [""] * (width - 2)))
    return newline.join(body) + newline


def tile_pairs(assignments):
    """How many physical samples there are for each pair of tiles, as text."""
    counts = collections.Counter("+".join(sorted((each.tile, each.tile2), key=int)) for each in assignments)
    ordered = sorted(counts.items(), key=lambda item: [int(part) for part in item[0].split("+")])
    return ", ".join(f"{pair} x{count}" for pair, count in ordered)


def make_plate_sheet(template_path, assignments_path, out_path, fastq_dir=None, time_point=None, check=True):
    """Make the sheet. Returns the report lines; raises PlateSheetError, and writes nothing, if there is a problem."""
    problems, notes = [], []
    if os.path.exists(out_path):
        raise PlateSheetError([f"{out_path} already exists; remove it or choose another name"])
    reader = load_reader() if check else None
    label_set = labels(reader)
    with open(template_path, newline="", encoding="utf-8-sig") as handle:
        template = handle.read()
    tiles, header_index, template_time_point, width, newline, lines = look_at_template(template, label_set, problems)
    time_point = time_point or template_time_point
    if not time_point:
        problems.append("no time point: the template has no time point definition, and --time-point was not given")
    assignments = read_assignments(assignments_path, tiles, problems)
    if not assignments and not problems:
        problems.append(f"{assignments_path} has a header but no sample rows")
    if fastq_dir and assignments:
        notes += check_fastq(fastq_dir, assignments, problems)
    if problems:
        raise PlateSheetError(problems)
    text = assemble(lines, header_index, assignments, time_point, label_set, width, newline)
    report = []
    if reader is not None:
        sheet_error, sheet_reader, _ = reader
        try:
            sheet = sheet_reader().parse(text, out_path)
        except sheet_error as error:
            raise PlateSheetError(["the sheet reader of tileseq_demux does not accept the result:"]
                                  + [str(each) for each in error.problems])
        report.append(f"read back with the sheet reader of tileseq_demux: {len(sheet.groups)} index groups, "
                      f"{len(sheet.samples)} samples")
        notes += [f"the sheet reader notes: {warning}" for warning in sheet.warnings]
    elif check:
        notes.append("not read back: TileSeqDemux cannot be imported here (put the repository on PYTHONPATH)")
    with open(out_path, "w", newline="", encoding="utf-8") as handle:
        handle.write(text)
    summary = [f"{len(assignments)} physical samples, {2 * len(assignments)} samples in all, time point {time_point!r}",
               f"tile pairs: {tile_pairs(assignments)}"]
    return summary + report + notes + [f"wrote {out_path}"]


def build_parser():
    parser = argparse.ArgumentParser(description="Make the parameter sheet of a whole plate for tileseq_demux.")
    parser.add_argument("template", help="the plate's sheet with an empty Sequencing samples table (AAT.csv)")
    parser.add_argument("assignments", help="one row per physical sample (AAT_WT.csv)")
    parser.add_argument("out", help="the sheet to write; it must not exist")
    parser.add_argument("--fastq", help="check the FASTQ files of every sample in this folder")
    parser.add_argument("--time-point", help="the time point of every sample (default: the first of the template)")
    parser.add_argument("--no-check", action="store_true", help="do not read the result back with the sheet reader")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        lines = make_plate_sheet(args.template, args.assignments, args.out, args.fastq, args.time_point,
                                 not args.no_check)
    except PlateSheetError as error:
        print(f"{len(error.problems)} problem(s), nothing written:", file=sys.stderr)
        print("\n".join(f"  - {problem}" for problem in error.problems), file=sys.stderr)
        return 1
    except OSError as error:
        print(f"cannot read or write a file: {error}", file=sys.stderr)
        return 1
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())