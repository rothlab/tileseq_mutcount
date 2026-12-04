"""Summarises the manifest of a whole-plate run of tileseq_demux (ticket 1.8): the totals, a table by tile pair, and the
index groups that differ from the others of their kind.

    python summarize_plate.py DEMUX_MANIFEST.tsv [--flag 3.5] [--csv GROUPS.csv]

It reads the jobs, categories and samples tables of demux_manifest.tsv. For each index group (a job) it takes the share of
pairs that were assigned to a tile, that were off tile, and that had R1, R2 or both mates unmapped, and the time the job
took. The groups are sorted into kinds by the two tiles that share their index (1+12, 2+11, ...), because a group of one
kind is expected to look like the others of its kind and not like a group on other tiles.

A group is listed as different when one of its shares lies more than --flag robust standard deviations from the median of
its kind: (value - median) / (1.4826 * median absolute deviation), the usual rule for a few values. The deviation is taken
as at least 0.05 percentage points, the precision of the manifest, so that a group still stands out from a kind whose
members are all alike. A kind with fewer than 5 groups is not judged. The list is for a person to look at; it is not a
test. --csv writes one row for every group, for a spreadsheet, and refuses to overwrite a file.

Exit codes: 0 done, 1 the manifest cannot be used (a table or a category is missing), with the reason printed.
Python standard library only.
"""
import argparse
import csv
import os
import statistics
import sys

MINIMUM_KIND_SIZE = 5
SPREAD_FACTOR = 1.4826                     # makes the median absolute deviation comparable with a standard deviation
MINIMUM_SPREAD = 0.05                      # in percentage points: the manifest gives shares to two decimals
SHARES = (("assigned", "assigned"), ("off_tile", "off tile"), ("r1_unmapped", "R1 unmapped"),
          ("r2_unmapped", "R2 unmapped"), ("both_unmapped", "both unmapped"))
CATEGORY_OF_SHARE = {"off_tile": "off_tile", "r1_unmapped": "r1_unmapped", "r2_unmapped": "r2_unmapped",
                     "both_unmapped": "both_unmapped"}
CSV_COLUMNS = ("job", "tiles", "pairs_in", "assigned_percent", "off_tile_percent", "r1_unmapped_percent",
               "r2_unmapped_percent", "both_unmapped_percent", "minutes")


class ManifestError(Exception):
    """The manifest cannot be summarised. The message says why."""


def manifest_table(text, title):
    """The rows of the `## title` table, each a dict from column name to cell."""
    lines = text.splitlines()
    if f"## {title}" not in lines:
        raise ManifestError(f"the manifest has no '## {title}' table")
    rows, header = [], None
    for line in lines[lines.index(f"## {title}") + 1:]:
        if line.startswith("## "):
            break
        if not line.strip():
            continue
        cells = line.split("\t")
        if header is None:
            header = cells
        else:
            rows.append(dict(zip(header, cells)))
    return rows


def needed(row, column, table):
    if column not in row:
        raise ManifestError(f"the '{table}' table has no column '{column}'")
    return row[column]


def tile_label(tiles):
    """The tiles that share an index as one label, in numeric order: '2+11'."""
    return "+".join(sorted(set(tiles), key=int))


def group_records(text):
    """One dict for every index group of the manifest, in the order of their job IDs."""
    jobs = manifest_table(text, "jobs")
    categories = manifest_table(text, "categories")
    samples = manifest_table(text, "samples")
    tiles = {}
    for row in samples:
        tiles.setdefault(needed(row, "job", "samples"), []).append(needed(row, "tile", "samples"))
    percent = {(needed(row, "job", "categories"), needed(row, "category", "categories")):
               float(needed(row, "percent_of_job", "categories")) for row in categories}
    records = []
    for row in jobs:
        job = needed(row, "job", "jobs")
        record = {"job": job, "tiles": tile_label(tiles.get(job, [])), "pairs_in": int(needed(row, "pairs_in", "jobs")),
                  "assigned": float(needed(row, "assigned_percent", "jobs")),
                  "minutes": float(needed(row, "wall_seconds", "jobs")) / 60}
        for share, category in CATEGORY_OF_SHARE.items():
            if (job, category) not in percent:
                raise ManifestError(f"the 'categories' table has no row for job {job}, category '{category}'")
            record[share] = percent[(job, category)]
        records.append(record)
    return sorted(records, key=lambda each: int(each["job"]) if each["job"].isdigit() else each["job"])


def kinds(records):
    """The groups sorted into kinds by their tiles: {'1+12': [records]}."""
    by_kind = {}
    for record in records:
        by_kind.setdefault(record["tiles"], []).append(record)
    return dict(sorted(by_kind.items(), key=lambda item: [int(part) for part in item[0].split("+") if part.isdigit()]))


def robust_outliers(records, share, threshold):
    """[(record, z)] for the groups whose `share` is more than `threshold` robust deviations from the median."""
    values = [record[share] for record in records]
    center = statistics.median(values)
    spread = max(SPREAD_FACTOR * statistics.median(abs(value - center) for value in values), MINIMUM_SPREAD)
    return [(record, (record[share] - center) / spread) for record in records
            if abs(record[share] - center) / spread > threshold]


def summary_lines(records, threshold):
    """The text of the summary, as a list of lines."""
    total_pairs = sum(record["pairs_in"] for record in records)
    weighted = {share: sum(record[share] * record["pairs_in"] for record in records) / total_pairs
                for share, _ in SHARES}
    minutes = [record["minutes"] for record in records]
    lines = [f"{len(records)} index groups, {total_pairs:,} pairs",
             "share of all pairs: " + ", ".join(f"{label} {weighted[share]:.2f}%" for share, label in SHARES),
             f"job time: {sum(minutes) / 60:.1f} hours in all; a group took {min(minutes):.1f} to {max(minutes):.1f} "
             f"minutes, median {statistics.median(minutes):.1f}", "",
             "by the tiles that share an index (median share of the pairs, in percent):",
             f"  {'tiles':>6} {'groups':>6} " + " ".join(f"{label:>13}" for _, label in SHARES) + "   range of R1 unmapped"]
    for kind, members in kinds(records).items():
        medians = " ".join(f"{statistics.median(member[share] for member in members):13.2f}" for share, _ in SHARES)
        low, high = min(m["r1_unmapped"] for m in members), max(m["r1_unmapped"] for m in members)
        lines.append(f"  {kind:>6} {len(members):6d} {medians}   {low:.2f} to {high:.2f}")
    lines += ["", f"groups that differ from the others of their kind (more than {threshold:g} robust deviations):"]
    flagged = 0
    for kind, members in kinds(records).items():
        if len(members) < MINIMUM_KIND_SIZE:
            lines.append(f"  not judged: tiles {kind} have only {len(members)} group(s), fewer than {MINIMUM_KIND_SIZE}")
            continue
        for share, label in SHARES:
            median = statistics.median(member[share] for member in members)
            for record, z in robust_outliers(members, share, threshold):
                flagged += 1
                lines.append(f"  job {record['job']} (tiles {kind}): {label} {record[share]:.2f}% against a median of "
                             f"{median:.2f}% (z = {z:+.1f})")
    if not flagged:
        lines.append("  none")
    return lines


def write_csv(records, path):
    if os.path.exists(path):
        raise ManifestError(f"{path} already exists; remove it or choose another name")
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(CSV_COLUMNS)
        for record in records:
            writer.writerow([record["job"], record["tiles"], record["pairs_in"], record["assigned"], record["off_tile"],
                             record["r1_unmapped"], record["r2_unmapped"], record["both_unmapped"],
                             round(record["minutes"], 2)])


def build_parser():
    parser = argparse.ArgumentParser(description="Summarise the manifest of a whole-plate tileseq_demux run.")
    parser.add_argument("manifest", help="demux_manifest.tsv of the run")
    parser.add_argument("--flag", type=float, default=3.5,
                        help="how many robust deviations make a group differ (default 3.5)")
    parser.add_argument("--csv", help="also write one row per group to this file, for a spreadsheet")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        with open(args.manifest, encoding="utf-8") as handle:
            records = group_records(handle.read())
        if not records:
            raise ManifestError("the manifest has no jobs")
        if args.csv:
            write_csv(records, args.csv)
    except (ManifestError, OSError) as error:
        print(str(error), file=sys.stderr)
        return 1
    print("\n".join(summary_lines(records, args.flag)))
    if args.csv:
        print(f"\nwrote {args.csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())