"""Compares the output of a whole-plate tileseq_demux run with the per-tile files of the first demultiplexer (ticket 1.8).

    python compare_with_intern.py --sheet SHEET.csv --old OLD_DIR --new NEW_DIR --out RESULT.tsv
                                  [--groups 97 98 ...] [--workers 8] [--no-pairing]

SHEET.csv is the parameter sheet of the run (it has the sample table and the Index Samples section), OLD_DIR the folder with
the first demultiplexer's files (Plate2/tile_fastqs), NEW_DIR the output folder of the run. Both hold files named
ID_SID_R1_001.fastq.gz and ID_SID_R2_001.fastq.gz. Nothing in either folder is written or changed.

For every sample it reads the read IDs of the R1 file of each side and reports how many pairs the new output has in common
with the old one, how many of the old pairs it does not have, and how many it adds; and for every group (the samples that
share an index) how many pairs are in more than one sample of it, the same pair in two tiles. Unless --no-pairing is given
it also checks that the R2 file of each side lists the same IDs in the same order as its R1 file, the fault that the first
demultiplexer had. A file that is missing, damaged, or plain text under a .gz name is noted for its sample and does not stop
the others. The old pairs are counted by their IDs, so a repeated ID counts once; the repeats are counted separately.

--groups limits the comparison to the groups of these shared sample IDs, which is how to try the tool on the groups that a
running plate job has finished. --workers is the number of groups compared at the same time; each needs a few GB of memory.
The workers are started by fork where the system has it, and a worker that dies ends the run with an error and not a hang.
The result is a tab-separated file with one row per sample, and a summary is printed. Python standard library only.

Exit codes: 0 done, 1 an input problem, with the reason printed.
"""
import argparse
import concurrent.futures
import csv
import gzip
import itertools
import multiprocessing
import os
import statistics
import sys
import zlib
from concurrent.futures.process import BrokenProcessPool

GZIP_MAGIC = b"\x1f\x8b"
SAMPLE_TABLE_START = ["Sample ID", "Tile ID"]
INDEX_TITLE = "Index Samples"
COLUMNS = ("sample", "group", "role", "tile", "status", "old_records", "new_records", "old_duplicate_ids", "in_both",
           "only_old", "only_new", "recovered_percent", "added_percent", "group_pairs_in_two_tiles_old",
           "group_pairs_in_two_tiles_new", "r2_agrees_old", "r2_agrees_new", "note")


class CompareError(Exception):
    """The comparison cannot be made. The message says why."""


def read_plan(sheet_path, only_groups=None):
    """([(shared, [unique, ...])], {sample: tile}) from the sample table and the Index Samples section of the sheet."""
    with open(sheet_path, newline="", encoding="utf-8-sig") as handle:
        rows = [[cell.strip() for cell in row] for row in csv.reader(handle)]
    tiles, groups = {}, {}
    for index, row in enumerate(rows):
        if row[:2] == SAMPLE_TABLE_START:
            for sample_row in itertools.takewhile(lambda each: each and each[0], rows[index + 1:]):
                tiles[sample_row[0]] = sample_row[1] if len(sample_row) > 1 else ""
        if row and row[0] == INDEX_TITLE:
            for pair_row in itertools.takewhile(lambda each: each and each[0], rows[index + 2:]):
                groups.setdefault(pair_row[0], []).append(pair_row[1] if len(pair_row) > 1 else "")
    if not tiles:
        raise CompareError(f"{sheet_path} has no sample table (a row starting {','.join(SAMPLE_TABLE_START)})")
    if not groups:
        raise CompareError(f"{sheet_path} has no '{INDEX_TITLE}' section")
    if only_groups:
        unknown = [shared for shared in only_groups if shared not in groups]
        if unknown:
            raise CompareError(f"no such shared sample in the sheet: {', '.join(unknown)}")
        groups = {shared: groups[shared] for shared in only_groups}
    return sorted(groups.items(), key=lambda item: int(item[0]) if item[0].isdigit() else item[0]), tiles


def open_fastq(path):
    """The file opened for reading bytes, as gzip when it starts with the gzip signature and as plain text otherwise."""
    with open(path, "rb") as probe:
        signature = probe.read(2)
    return gzip.open(path, "rb") if signature == GZIP_MAGIC else open(path, "rb")


def read_name(header):
    """The name of a read as both mates share it: the header without @, up to the first space, without /1 or /2."""
    name = header[1:].split(None, 1)[0] if len(header) > 1 else b""
    return name[:-2] if name.endswith((b"/1", b"/2")) else name


def read_ids(path):
    """(set of read IDs, number of records, number of repeated IDs, error text or None) of a FASTQ file."""
    ids, records, repeats, error = set(), 0, 0, None
    try:
        with open_fastq(path) as handle:
            for header in itertools.islice(handle, 0, None, 4):
                name = read_name(header)
                records += 1
                if name in ids:
                    repeats += 1
                else:
                    ids.add(name)
    except (EOFError, OSError, zlib.error) as problem:
        error = f"{type(problem).__name__} after {records:,} records"
    return ids, records, repeats, error


def r2_agrees(first_path, second_path):
    """'yes' if the two files list the same read IDs in the same order, 'no' if not, 'unreadable' if one cannot be read."""
    try:
        with open_fastq(first_path) as first, open_fastq(second_path) as second:
            for one, two in itertools.zip_longest(itertools.islice(first, 0, None, 4), itertools.islice(second, 0, None, 4)):
                if one is None or two is None or read_name(one) != read_name(two):
                    return "no"
    except (EOFError, OSError, zlib.error):
        return "unreadable"
    return "yes"


def find_file(folder, sample, mate):
    """(path, note): the .fastq.gz file of the sample, or the plain .fastq beside it if only that exists, or (None, '')."""
    name = f"{sample}_S{sample}_R{mate}_001.fastq"
    for candidate, note in ((name + ".gz", ""), (name, "plain .fastq used")):
        path = os.path.join(folder, candidate)
        if os.path.isfile(path):
            return path, note
    return None, ""


def read_side(folder, sample):
    """What one side has for one sample: ids, records, repeats, status, note. status is ok, missing or damaged."""
    path, note = find_file(folder, sample, 1)
    if path is None:
        return set(), 0, 0, "missing", note
    ids, records, repeats, error = read_ids(path)
    if error:
        return ids, records, repeats, "damaged", f"R1: {error}"
    return ids, records, repeats, "ok", note


def percent(part, whole):
    return round(100 * part / whole, 4) if whole else ""


def compare_group(task):
    """The rows of one group: one dict for each of its samples. `task` is (shared, uniques, tiles, old, new, pairing)."""
    shared, uniques, tiles, old_dir, new_dir, pairing = task
    samples = [shared] + uniques
    rows, old_sets, new_sets = [], [], []
    for sample in samples:
        old_ids, old_records, old_repeats, old_status, old_note = read_side(old_dir, sample)
        new_ids, new_records, new_repeats, new_status, new_note = read_side(new_dir, sample)
        status = "ok" if old_status == new_status == "ok" else \
            "; ".join(f"{side} {state}" for side, state in (("old", old_status), ("new", new_status)) if state != "ok")
        row = {"sample": sample, "group": shared, "role": "shared" if sample == shared else "unique",
               "tile": tiles.get(sample, ""), "status": status, "old_records": old_records, "new_records": new_records,
               "old_duplicate_ids": old_repeats, "note": "; ".join(note for note in (old_note, new_note) if note),
               "r2_agrees_old": "not checked", "r2_agrees_new": "not checked"}
        if status == "ok":
            in_both = len(old_ids & new_ids)
            row.update({"in_both": in_both, "only_old": len(old_ids) - in_both, "only_new": len(new_ids) - in_both,
                        "recovered_percent": percent(in_both, len(old_ids)),
                        "added_percent": percent(len(new_ids) - in_both, len(old_ids))})
            old_sets.append(old_ids)
            new_sets.append(new_ids)
        if pairing:
            for side, folder in (("old", old_dir), ("new", new_dir)):
                first, _ = find_file(folder, sample, 1)
                second, _ = find_file(folder, sample, 2)
                row[f"r2_agrees_{side}"] = r2_agrees(first, second) if first and second else "unreadable"
        rows.append(row)
    for side, sets in (("old", old_sets), ("new", new_sets)):
        twice, seen = set(), set()
        for each in sets:
            twice |= seen & each
            seen |= each
        for row in rows:
            row[f"group_pairs_in_two_tiles_{side}"] = len(twice) if len(sets) == len(samples) else ""
    return rows


def summary_lines(rows):
    """The text of the summary of all the sample rows."""
    good = [row for row in rows if row["status"] == "ok"]
    groups = len({row["group"] for row in rows})
    lines = [f"{len(rows)} samples in {groups} groups compared; {len(good)} readable on both sides"]
    for row in rows:
        if row["status"] != "ok":
            lines.append(f"  not compared: sample {row['sample']} ({row['status']}) {row['note']}".rstrip())
    if good:
        old_total = sum(row["in_both"] + row["only_old"] for row in good)
        both = sum(row["in_both"] for row in good)
        added = sum(row["only_new"] for row in good)
        recovered = [row["recovered_percent"] for row in good]
        lines += [f"old pairs (distinct IDs): {old_total:,}; in the new output as well: {both:,} "
                  f"({100 * both / old_total:.4f}%); not in the new output: {old_total - both:,}; added by the new output: "
                  f"{added:,} ({100 * added / old_total:.2f}% of the old)",
                  f"recovered per sample: lowest {min(recovered):.4f}%, median {statistics.median(recovered):.4f}%, "
                  f"highest {max(recovered):.4f}%", "the five samples with the lowest recovery:"]
        for row in sorted(good, key=lambda each: each["recovered_percent"])[:5]:
            lines.append(f"  sample {row['sample']} (tile {row['tile']}): {row['recovered_percent']:.4f}%, "
                         f"{row['only_old']:,} old pairs not in the new output")
        lines += ["", "by tile (median over the samples of the tile):",
                  f"  {'tile':>4} {'samples':>7} {'recovered %':>12} {'added % of old':>15}"]
        by_tile = {}
        for row in good:
            by_tile.setdefault(row["tile"], []).append(row)
        for tile, members in sorted(by_tile.items(), key=lambda item: int(item[0]) if item[0].isdigit() else item[0]):
            lines.append(f"  {tile:>4} {len(members):7d} "
                         f"{statistics.median(m['recovered_percent'] for m in members):12.4f} "
                         f"{statistics.median(m['added_percent'] for m in members):15.2f}")
        in_two = {side: {row["group"]: row[f"group_pairs_in_two_tiles_{side}"] for row in good
                         if row[f"group_pairs_in_two_tiles_{side}"] != ""} for side in ("old", "new")}
        groups_old, groups_new = in_two["old"], in_two["new"]
        description = []
        for side, counts in (("old", groups_old), ("new", groups_new)):
            affected = sum(1 for value in counts.values() if value)
            description.append(f"{side} output {sum(counts.values()):,} pairs in {affected} groups")
        lines += ["", "pairs in more than one tile of their group: " + "; ".join(description)]
    checked = [row for row in rows if row["r2_agrees_old"] != "not checked"]
    if checked:
        lines.append("R2 listing the same IDs as R1, in the same order: " + "; ".join(
            f"{side} output {sum(1 for row in checked if row[f'r2_agrees_{side}'] == 'yes')} of {len(checked)} samples"
            for side in ("old", "new")))
        for row in checked:
            for side in ("old", "new"):
                if row[f"r2_agrees_{side}"] != "yes":
                    lines.append(f"  sample {row['sample']}: R2 does not agree with R1 in the {side} output "
                                 f"({row[f'r2_agrees_{side}']})")
    return lines


def write_result(rows, path):
    if os.path.exists(path):
        raise CompareError(f"{path} already exists; remove it or choose another name")
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", restval="")
        writer.writeheader()
        writer.writerows(rows)

def worker_pool(workers):
    """A pool of `workers` processes. They start by fork where the system has it, so that they have the tool's functions
    whatever the default of the Python in use (3.14 does not fork by default on Linux), and a worker that cannot run its
    task ends the pool in an error, which a multiprocessing.Pool does not: it starts new workers for ever."""
    fork = "fork" in multiprocessing.get_all_start_methods()
    return concurrent.futures.ProcessPoolExecutor(max_workers=workers,
                                                  mp_context=multiprocessing.get_context("fork") if fork else None)

def compare(sheet, old_dir, new_dir, out, groups=None, workers=1, pairing=True):
    """Run the comparison and write the result file. Returns the rows."""
    for folder, name in ((old_dir, "old"), (new_dir, "new")):
        if not os.path.isdir(folder):
            raise CompareError(f"the {name} folder {folder} does not exist")
    if os.path.exists(out):
        raise CompareError(f"{out} already exists; remove it or choose another name")
    plan, tiles = read_plan(sheet, groups)
    tasks = [(shared, uniques, tiles, old_dir, new_dir, pairing) for shared, uniques in plan]
    if workers > 1:
        try:
            with worker_pool(workers) as pool:
                results = list(pool.map(compare_group, tasks))
        except BrokenProcessPool as error:
            raise CompareError(f"a worker process stopped unexpectedly ({error}); try --workers 1") from error
    else:
        results = [compare_group(task) for task in tasks]
    rows = sorted((row for group in results for row in group),
                  key=lambda each: int(each["sample"]) if each["sample"].isdigit() else each["sample"])
    write_result(rows, out)
    return rows


def build_parser():
    parser = argparse.ArgumentParser(
        description="Compare a whole-plate tileseq_demux run with the first demultiplexer's files.")
    parser.add_argument("--sheet", required=True, help="the parameter sheet of the run, with its Index Samples section")
    parser.add_argument("--old", required=True, help="the folder with the first demultiplexer's per-tile files")
    parser.add_argument("--new", required=True, help="the output folder of the tileseq_demux run")
    parser.add_argument("--out", required=True, help="the tab-separated result file to write; it must not exist")
    parser.add_argument("--groups", nargs="+", help="only these groups, given by their shared sample IDs")
    parser.add_argument("--workers", type=int, default=1, help="groups compared at the same time (default 1)")
    parser.add_argument("--no-pairing", action="store_true", help="do not check that R2 agrees with R1")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.workers < 1:
        print("--workers must be at least 1", file=sys.stderr)
        return 1
    try:
        rows = compare(args.sheet, args.old, args.new, args.out, args.groups, args.workers, not args.no_pairing)
    except (CompareError, OSError) as error:
        print(str(error), file=sys.stderr)
        return 1
    print("\n".join(summary_lines(rows)))
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())