#!/usr/bin/env python
"""Layer 1 of the round trip (ticket 2.8): where did every pair of the original samples go?

    python check_roundtrip.py --sheet POOL_SHEET --raw RAW_DIR --demux DEMUX_DIR [--table TABLE.tsv]

POOL_SHEET is the parameter sheet that was given to tileseq_demux, with its Index Samples section: the pairs are the ones it
defines, and nothing here makes or changes them. RAW_DIR holds the original FASTQ files of every sample of the groups (each
sample on its own, before it was pooled). DEMUX_DIR is the output folder of tileseq_demux for the pool made from them. Both
are only read.

For every sample of every group, each pair of its original R1 file (the names of R2 are the same) is looked for in
  its own tile file                                  in_own
  the tile file of another sample of its group       in_other      (wrong: a pair in the other tile's file)
  the off-tile file of its group                     in_off_tile
  none of them                                       nowhere
and the files are read the other way round: what the sample's tile file holds that the sample did not have (foreign; for the
shared sample also what the group's off-tile file holds that no sample of the group had), how many of its pairs are in more
than one place (twice: in two files, or two times in one), and whether the pairs of its tile file are in the order of the
original file. A sample is ok when in_other, nowhere, foreign and twice are 0 and the order is kept. The check does not
decide which pairs belong in a tile: that is what the rule under test says. It checks that nothing is lost, nothing is in
the wrong sample's file, nothing is written twice, and nothing is changed in order.

A pair that tileseq_demux drops as ambiguous (a pair that more than one tile of its group takes, under the strict rule with
--ambiguous drop, the default) is written to no file, so it shows as nowhere and the sample is not ok; the manifest counts
such pairs as 'ambiguous'. Tiles as far apart as those of a real pool never take the same pair.

Exit status 0 when every sample is ok, 1 when one is not, 2 when the check cannot be made (a file is missing, the sheet is
refused). Python 3.7. Memory: the names of one group are held in memory (about 100 bytes a pair).
"""
import argparse
import gzip
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from TileSeqDemux import naming  # noqa: E402
from TileSeqDemux.sheet import SheetError, SheetReader  # noqa: E402

COLUMNS = ["sample", "role", "group", "pairs", "in_own", "in_other", "in_off_tile", "nowhere", "foreign", "twice",
           "in_order", "ok"]


class CheckError(Exception):
    """The check cannot be made; the message says what to change."""


def read_names(path):
    """The read names of a gzip FASTQ file, in order (the first word of each header, without a final /1 or /2)."""
    names, number = [], -1
    try:
        with gzip.open(path, "rt") as handle:
            for number, line in enumerate(handle):
                if number % 4 == 0:
                    if not line.startswith("@") or not line[1:].split():
                        raise CheckError("%s: line %d should be the header of a record ('@name ...')" % (path, number + 1))
                    name = line[1:].split()[0]
                    names.append(name[:-2] if name[-2:] in ("/1", "/2") else name)
    except (OSError, EOFError) as problem:
        raise CheckError("%s cannot be read as a gzip file: %s" % (path, problem))
    if (number + 1) % 4 != 0:
        raise CheckError("%s ends in the middle of a record (%d lines)" % (path, number + 1))
    return names


def raw_file(raw_dir, sample, mate=1):
    hits = sorted(name for name in os.listdir(raw_dir)
                  if name.endswith(naming.SUFFIX) and naming.is_mate_file(name, sample, mate))
    if len(hits) != 1:
        raise CheckError("sample %s: %d R%d files in %s (exactly one is needed): %s"
                         % (sample, len(hits), mate, raw_dir, ", ".join(hits) or "none"))
    return os.path.join(raw_dir, hits[0])


def existing(path, what):
    if not os.path.isfile(path):
        raise CheckError("cannot find %s: %s" % (what, path))
    return path


def check_group(group, raw_dir, demux_dir):
    """The rows for the samples of one index group."""
    members = list(group.members)
    originals = {sample: read_names(raw_file(raw_dir, sample)) for sample in members}
    tile = {sample: read_names(existing(os.path.join(demux_dir, naming.tile_file_name(sample, 1)),
                                        "the tile file of sample %s" % sample)) for sample in members}
    off_path = os.path.join(demux_dir, naming.off_tile_file_name(group.shared, 1))
    off = read_names(off_path) if os.path.isfile(off_path) else []
    placed = Counter(name for names in list(tile.values()) + [off] for name in names)
    anyone = set().union(*[set(names) for names in originals.values()])
    rows = []
    for sample in members:
        mine, own = originals[sample], tile[sample]
        in_mine = set(mine)
        others = set().union(*[set(tile[other]) for other in members if other != sample])
        position = {name: number for number, name in enumerate(mine)}
        kept = [position[name] for name in own if name in position]
        row = {"sample": sample, "role": "shared" if sample == group.shared else "unique", "group": group.shared,
               "pairs": len(mine), "in_own": len(in_mine & set(own)), "in_other": len(in_mine & others),
               "in_off_tile": len(in_mine & set(off)),
               "nowhere": len(in_mine - set(own) - others - set(off)), "foreign": len(set(own) - in_mine),
               "twice": sum(1 for name in in_mine if placed[name] > 1), "in_order": kept == sorted(kept)}
        if sample == group.shared:
            row["foreign"] += len(set(off) - anyone)
        row["ok"] = (row["in_other"] == 0 and row["nowhere"] == 0 and row["foreign"] == 0 and row["twice"] == 0
                     and row["in_order"] and len(mine) == len(in_mine))
        rows.append(row)
    return rows, os.path.isfile(off_path)


def check(sheet_path, raw_dir, demux_dir):
    """(rows, notes) for every group of the sheet. Raises CheckError when the check cannot be made."""
    for path, what in ((sheet_path, "the sheet"), (raw_dir, "the folder of the original files"),
                       (demux_dir, "the demux folder")):
        if not os.path.exists(path):
            raise CheckError("cannot find %s: %s" % (what, path))
    try:
        with open(sheet_path, newline="") as handle:
            sheet = SheetReader().parse(handle.read(), sheet_path)
    except SheetError as problem:
        raise CheckError("the sheet is refused by tileseq_demux's reader: %s" % problem)
    if not sheet.groups:
        raise CheckError("the sheet has no index group: there is nothing to check")
    rows, notes = [], []
    for group in sheet.groups:
        group_rows, has_off_tile = check_group(group, raw_dir, demux_dir)
        rows += group_rows
        if not has_off_tile:
            notes.append("group %s has no off-tile file (a run with --no-off-tile?): pairs set aside count as nowhere"
                         % group.shared)
    return rows, notes


def format_table(rows):
    def text(value):
        return str(value).lower() if isinstance(value, bool) else str(value)

    cells = [COLUMNS] + [[text(row[column]) for column in COLUMNS] for row in rows]
    widths = [max(len(line[number]) for line in cells) for number in range(len(COLUMNS))]
    return ["  ".join(cell.rjust(width) for cell, width in zip(line, widths)) for line in cells]


def main(argv=None):
    parser = argparse.ArgumentParser(description="Where did every pair of the original samples go? (ticket 2.8, layer 1)")
    parser.add_argument("--sheet", required=True, help="the pool's parameter sheet, with its Index Samples section")
    parser.add_argument("--raw", required=True, help="the folder with the original FASTQ files of the samples")
    parser.add_argument("--demux", required=True, help="the output folder of tileseq_demux")
    parser.add_argument("--table", help="also write the table to this new file (tab-separated)")
    args = parser.parse_args(argv)
    try:
        if args.table and os.path.exists(args.table):
            raise CheckError("%s exists: remove it or choose another name" % args.table)
        rows, notes = check(args.sheet, args.raw, args.demux)
    except CheckError as problem:
        print("cannot check the round trip: %s" % problem, file=sys.stderr)
        return 2
    print("\n".join(format_table(rows)))
    for note in notes:
        print("note: " + note)
    bad = [row for row in rows if not row["ok"]]
    total = sum(row["pairs"] for row in rows)
    own = sum(row["in_own"] for row in rows)
    off = sum(row["in_off_tile"] for row in rows)
    print("%d samples, %d pairs: %d in their own tile's file, %d in an off-tile file" % (len(rows), total, own, off))
    if args.table:
        with open(args.table, "w") as handle:
            handle.write("\t".join(COLUMNS) + "\n")
            for row in rows:
                handle.write("\t".join(str(row[column]).lower() if isinstance(row[column], bool) else str(row[column])
                                       for column in COLUMNS) + "\n")
    if bad:
        print("FAIL: %d of %d samples are not ok: %s" % (len(bad), len(rows), ", ".join(row["sample"] for row in bad)))
        return 1
    print("PASS: every pair of all %d samples is in its own tile's file or the off-tile file; none is in another sample's "
          "tile file, none is lost or written twice, and the order is kept" % len(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())