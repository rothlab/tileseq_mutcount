"""Make a sheet with a second index group from the check-B sheet (ticket 1.4, slice F).

    python make_two_group_sheet.py checkB_index.csv checkB_two_groups.csv

The check-B sheet has one index group, 97 with 193. Sample 102 has none, so it cannot be run. This adds 102 (tile 6) with 198
(tile 7): two sample rows, and one row for the Index Samples section. Physical sample 102 holds the pooled FASTQ files, and
198 is its logical second tile, 102 + 96, as 193 is for 97. Nothing else in the sheet changes, and line endings are kept.
Standard library only.
"""
import sys

SAMPLE_AFTER = "193,12,QC,1,1"
SAMPLE_ROWS = ["102,6,QC,1,1", "198,7,QC,1,1"]
INDEX_AFTER = "97,193,,,"
INDEX_ROWS = ["102,198,,,"]


def insert_after(lines, after, rows):
    """Put `rows` on the lines below the one line that is `after`, with the line ending that line has."""
    found = [number for number, line in enumerate(lines) if line.rstrip("\r\n") == after]
    if len(found) != 1:
        raise ValueError(f"expected one line {after!r} in the sheet, found {len(found)}")
    number = found[0]
    ending = lines[number][len(after):] or "\n"
    lines[number:number + 1] = [after + ending] + [row + ending for row in rows]


def with_second_group(text):
    """The sheet text with the group 102 and 198 added. Raises ValueError if the sheet is not the one this expects."""
    lines = text.splitlines(keepends=True)
    if any(line.startswith(("102,", "198,")) for line in lines):
        raise ValueError("the sheet already has a sample 102 or 198")
    insert_after(lines, SAMPLE_AFTER, SAMPLE_ROWS)
    insert_after(lines, INDEX_AFTER, INDEX_ROWS)
    return "".join(lines)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        print(__doc__)
        return 2
    source, target = argv
    with open(source, newline="") as handle:
        text = handle.read()
    try:
        made = with_second_group(text)
    except ValueError as error:
        print(f"{source}: {error}", file=sys.stderr)
        return 1
    with open(target, "w", newline="") as handle:
        handle.write(made)
    added = ", ".join(row.split(",")[0] for row in SAMPLE_ROWS)
    print(f"wrote {target}: added samples {added} and the index group 102 with 198")
    return 0


if __name__ == "__main__":
    sys.exit(main())