"""Checks the off-tile files of a finished tileseq_demux run against the raw FASTQ files and the tile files (ticket 1.8).

    python check_off_tile.py --output OUTPUT_FOLDER --raw RAW_FOLDER

It trusts nothing but the files and the manifest. For every job that wrote off-tile files it checks that:

  1. the R1 and the R2 file list the same read IDs in the same order, and as many pairs as the manifest says (the `pairs` of
     `## off_tile_files`, which must also be the pairs of the job that go to no tile in `## categories`: `off_tile`,
     `r1_unmapped`, `r2_unmapped`, `both_unmapped`, and `ambiguous` when the run dropped them);
  2. no pair of them is in a tile file of the same job: a pair is in the tile files or in the off-tile files, never in both;
  3. every record is byte for byte the record of the raw files, and the pairs follow each other in the order of the raw
     files.

A job with no off-tile pair has two empty files, and is checked for that. The raw files are read once for each job that has
off-tile pairs, so a whole sample takes about as long as it takes to read it. A run made with --no-off-tile has nothing to
check.

Exit codes: 0 every job passed, 1 a problem was found, or the folders cannot be read, with the reasons printed.
Python standard library only.
"""
import argparse
import gzip
import json
import os
import sys


SHOWN = 5       # how many differing pairs are named; the rest are counted
NO_TILE_CATEGORIES = ("off_tile", "r1_unmapped", "r2_unmapped", "both_unmapped")      # always go to the off-tile files


class CheckError(Exception):
    """The folders cannot be checked. The message says why."""


def manifest_table(text, title):
    """The rows of the `## title` table of a manifest, each a dict from column name to cell; none if it is not there."""
    lines = text.splitlines()
    if f"## {title}" not in lines:
        return []
    rows, header = [], None
    for line in lines[lines.index(f"## {title}") + 1:]:
        if line.startswith("## "):
            break
        if not line.strip():
            continue
        if header is None:
            header = line.split("\t")
        else:
            rows.append(dict(zip(header, line.split("\t"))))
    return rows


def read_records(path):
    """Yield (read ID, the four lines as bytes) for every record of a gzipped FASTQ file."""
    try:
        with gzip.open(path, "rb") as handle:
            while True:
                lines = [handle.readline() for _ in range(4)]
                if not lines[0]:
                    return
                if not lines[3]:
                    raise CheckError(f"{path}: a record is cut off")
                yield lines[0][1:].split(None, 1)[0], b"".join(lines)
    except (EOFError, OSError) as error:
        raise CheckError(f"{path}: cannot be read ({error})") from error


def load(output):
    """(manifest tables, raw pairs of the plan) of the output folder."""
    manifest = os.path.join(output, "demux_manifest.tsv")
    plan = os.path.join(output, "demux_logs", "output_plan.json")
    try:
        with open(manifest, encoding="utf-8") as handle:
            text = handle.read()
        with open(plan, encoding="utf-8") as handle:
            raw_pairs = json.load(handle)["raw_pairs"]
    except (OSError, ValueError, KeyError) as error:
        raise CheckError(f"{output} is not a finished tileseq_demux run ({error})") from error
    tables = {title: manifest_table(text, title) for title in ("samples", "categories", "off_tile_files")}
    tables["ambiguous_dropped"] = any(line.startswith("# ambiguous pairs: dropped") for line in text.splitlines()[:40])
    return tables, raw_pairs


def check_job(job, row, tables, raw_pair, output, raw):
    """(number of off-tile pairs, problems) for one job."""
    problems = []
    names = (row["r1_file"], row["r2_file"])
    first = list(read_records(os.path.join(output, names[0])))
    second = list(read_records(os.path.join(output, names[1])))
    expected = int(row["pairs"])
    counts = {each["category"]: int(each["pairs"]) for each in tables["categories"] if each["job"] == job}
    category = None
    if counts:
        category = sum(counts.get(name, 0) for name in NO_TILE_CATEGORIES)
        if tables["ambiguous_dropped"]:
            category += counts.get("ambiguous", 0)
    if category is not None and category != expected:
        problems.append(f"job {job}: the manifest lists {expected} pairs in `off_tile_files`, "
                        f"but {category} pairs that go to no tile in `categories`")
    for name, records in zip(names, (first, second)):
        if len(records) != expected:
            problems.append(f"job {job}: {name} holds {len(records)} pairs, the manifest says {expected}")
    if [read_id for read_id, _ in first] != [read_id for read_id, _ in second]:
        problems.append(f"job {job}: {names[0]} and {names[1]} do not list the same read IDs in the same order")
        return len(first), problems
    problems += _in_a_tile_file(job, {read_id for read_id, _ in first}, tables, output)
    if first:
        problems += _against_raw(job, first, second, [os.path.join(raw, name) for name in raw_pair])
    return len(first), problems


def _in_a_tile_file(job, off_tile_ids, tables, output):
    """Problems for off-tile pairs that are also in an R1 tile file of the job."""
    problems = []
    for row in tables["samples"]:
        if row["job"] != job:
            continue
        shared = sum(1 for read_id, _ in read_records(os.path.join(output, row["r1_file"])) if read_id in off_tile_ids)
        if shared:
            problems.append(f"job {job}: {shared} off-tile pairs are also in {row['r1_file']}")
    return problems


def _against_raw(job, first, second, raw_paths):
    """Problems for off-tile pairs that are listed twice, that are not in the raw files, that differ from the raw record
    or that are not in the order of the raw files. Each pair is looked up on its own, so a bad pair does not hide the others."""
    wanted = {read_id for read_id, _ in first}
    found = {}                      # read ID -> (position in the raw files, raw R1 record, raw R2 record)
    for position, ((read_id, raw_first), (_, raw_second)) in enumerate(zip(read_records(raw_paths[0]),
                                                                          read_records(raw_paths[1]))):
        if read_id in wanted and read_id not in found:
            found[read_id] = (position, raw_first, raw_second)
            if len(found) == len(wanted):
                break
    problems = []
    if len(wanted) != len(first):
        problems.append(f"job {job}: {len(first) - len(wanted)} off-tile pairs are listed more than once")
    if len(found) != len(wanted):
        problems.append(f"job {job}: {len(wanted) - len(found)} off-tile pairs are not in the raw files")
    differing = [read_id for (read_id, record_first), (_, record_second) in zip(first, second)
                 if read_id in found and (found[read_id][1], found[read_id][2]) != (record_first, record_second)]
    for read_id in differing[:SHOWN]:
        problems.append(f"job {job}: the off-tile pair {read_id.decode(errors='replace')} differs from the raw record")
    if len(differing) > SHOWN:
        problems.append(f"job {job}: and {len(differing) - SHOWN} more off-tile pairs differ from the raw records")
    positions = [found[read_id][0] for read_id, _ in first if read_id in found]
    if positions != sorted(positions):
        problems.append(f"job {job}: the off-tile pairs are not in the order of the raw files")
    return problems


def run(output, raw):
    """(lines to print, number of problems, number of jobs checked)."""
    tables, raw_pairs = load(output)
    if not tables["off_tile_files"]:
        return ["this run wrote no off-tile files (it was made with --no-off-tile), so there is nothing to check"], 0, 0
    lines, total_problems = [], 0
    for row in tables["off_tile_files"]:
        job = row["job"]
        pairs, problems = check_job(job, row, tables, raw_pairs[job], output, raw)
        total_problems += len(problems)
        verdict = "PASS" if not problems else f"{len(problems)} problem(s)"
        lines.append(f"job {job}: {pairs:,} off-tile pairs: {verdict}")
        lines += [f"  - {problem}" for problem in problems]
    return lines, total_problems, len(tables["off_tile_files"])


def main(argv=None):
    parser = argparse.ArgumentParser(description="Check the off-tile files of a finished tileseq_demux run.")
    parser.add_argument("--output", required=True, help="the output folder of the run")
    parser.add_argument("--raw", required=True, help="the raw FASTQ folder the run read")
    args = parser.parse_args(argv)
    try:
        lines, problems, checked = run(args.output, args.raw)
    except (CheckError, OSError) as error:
        print(str(error), file=sys.stderr)
        return 1
    print("\n".join(lines))
    if problems:
        print(f"\nFAIL: {problems} problem(s) in {checked} job(s)")
        return 1
    if checked:
        print(f"\nPASS: {checked} job(s) checked")
    return 0


if __name__ == "__main__":
    sys.exit(main())
