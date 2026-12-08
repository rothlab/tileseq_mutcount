"""Compares the mutation counts that tileseq_mut made from two sets of FASTQ files of the same samples (ticket 1.8).

    python compare_counts.py --old OLD_RUN_FOLDER --new NEW_RUN_FOLDER --samples 97 193 [--min-count 20] [--tsv VARIANTS.tsv]

The two folders are the output folders of two tileseq_mut runs, for example one on the files of tileseq_demux and one on
those of the first demultiplexer, with the same sheet. In each the file counts_sample_<ID>.csv is looked for, however deep
it lies. Such a file starts with lines like "#Raw read depth:116063" and then lists every variant with its count.

For each sample the output says how the read depth changed, how large the share of read pairs with mutations is in each, and
how the frequency of each variant (its count divided by the final read depth) compares. Two sets of files do not have the
same number of reads, so frequencies are compared, not counts. A variant is judged only if it has at least --min-count
reads (default 20) in one of the two runs. The difference of its two frequencies is divided by the noise that counts of
this size have (the difference of two Poisson rates), and the variant is listed when that is above 4. The two sets of reads
overlap, since nearly all the pairs of one are in the other, so this noise is an upper limit: a listed variant differs by
more than counting noise explains, which says nothing yet about why. The table of all the variants can be written with
--tsv. The tool reads the counts files only.

Exit codes: 0 done, 1 a counts file cannot be found or read, with the reason printed. Python standard library only.
"""
import argparse
import csv
import math
import os
import re
import statistics
import sys

FLAG_ABOVE = 4.0         # |z| above this: the two frequencies differ by more than the noise of the counts explains
SHOWN = 8                # how many of the largest differences are listed for a sample
NEEDED = ("Raw read depth", "Final read-depth", "Total read pairs with mutations", "Tile")
TSV_COLUMNS = ("sample", "variant", "old_count", "new_count", "old_frequency", "new_frequency", "ratio", "z")


class CountsError(Exception):
    """A counts file cannot be found or read. The message says why."""


class SampleCounts:
    """What one counts file holds: its # header lines as text, and the count of every variant."""

    def __init__(self, path, header, variants):
        self.path, self.header, self.variants = path, header, variants

    def number(self, key):
        found = re.search(r"-?\d+", self.header.get(key, ""))
        if not found:
            raise CountsError(f"{self.path}: the header has no number for '{key}'")
        return int(found.group())

    @property
    def tile(self):
        return self.header["Tile"].strip()

    @property
    def depth(self):
        return self.number("Final read-depth")

    @property
    def mutated_share(self):
        return 100 * self.number("Total read pairs with mutations") / self.depth if self.depth else 0.0


def find_counts_file(folder, sample):
    """The path of counts_sample_<sample>.csv somewhere under the folder; exactly one must be there."""
    name = f"counts_sample_{sample}.csv"
    found = [os.path.join(root, name) for root, _, files in os.walk(folder) if name in files]
    if not found:
        raise CountsError(f"there is no {name} under {folder}")
    if len(found) > 1:
        raise CountsError(f"there is more than one {name} under {folder}: {', '.join(sorted(found))}")
    return found[0]


def read_counts(path):
    """A SampleCounts from a counts file: the lines that start with # are the header, and the first other line is the
    column names of the table of variants."""
    header, variants, columns_seen = {}, {}, False
    try:
        with open(path, newline="", encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    key, _, value = line[1:].rstrip("\n").partition(":")
                    header.setdefault(key.strip(), value)
                elif not columns_seen:
                    columns_seen = True
                elif line.strip():
                    variant, count = next(csv.reader([line]))[:2]
                    variants[variant] = variants.get(variant, 0) + int(float(count))
    except (OSError, ValueError, StopIteration) as error:
        raise CountsError(f"{path}: cannot be read ({error})") from error
    counts = SampleCounts(path, header, variants)
    for key in NEEDED:
        if key not in header:
            raise CountsError(f"{path}: the header has no '{key}'")
    counts.number("Raw read depth")
    counts.number("Final read-depth")
    counts.number("Total read pairs with mutations")
    return counts


def ranks(values):
    """The ranks of the values, from 0, with the mean rank for equal values."""
    order = sorted(range(len(values)), key=lambda index: values[index])
    result, start = [0.0] * len(values), 0
    while start < len(order):
        end = start
        while end + 1 < len(order) and values[order[end + 1]] == values[order[start]]:
            end += 1
        for position in range(start, end + 1):
            result[order[position]] = (start + end) / 2
        start = end + 1
    return result


def spearman(first, second):
    """The rank correlation of two lists, or None when it is not defined (fewer than 3 values, or no variation)."""
    if len(first) < 3:
        return None
    ranked_first, ranked_second = ranks(first), ranks(second)
    mean_first, mean_second = statistics.mean(ranked_first), statistics.mean(ranked_second)
    spread = math.sqrt(sum((x - mean_first) ** 2 for x in ranked_first) * sum((y - mean_second) ** 2 for y in ranked_second))
    if spread == 0:
        return None
    return sum((x - mean_first) * (y - mean_second) for x, y in zip(ranked_first, ranked_second)) / spread


def variant_rows(old, new):
    """One dict for every variant of either run, with the counts, the frequencies, their ratio and the noise score z."""
    rows = []
    for variant in sorted(set(old.variants) | set(new.variants)):
        old_count, new_count = old.variants.get(variant, 0), new.variants.get(variant, 0)
        old_frequency, new_frequency = old_count / old.depth, new_count / new.depth
        noise = math.sqrt(old_count / old.depth ** 2 + new_count / new.depth ** 2)
        rows.append({"variant": variant, "old_count": old_count, "new_count": new_count, "old_frequency": old_frequency,
                     "new_frequency": new_frequency, "ratio": new_frequency / old_frequency if old_count else None,
                     "z": (new_frequency - old_frequency) / noise if noise else 0.0})
    return rows


def compare_sample(sample, old, new, min_count):
    """(summary lines, variant rows) for one sample."""
    rows = variant_rows(old, new)
    judged = [row for row in rows if max(row["old_count"], row["new_count"]) >= min_count]
    both = [row for row in judged if row["old_count"] and row["new_count"]]
    flagged = sorted((row for row in judged if abs(row["z"]) > FLAG_ABOVE), key=lambda row: -abs(row["z"]))
    shift = statistics.median(row["ratio"] for row in both) if both else None
    correlation = spearman([row["old_frequency"] for row in both], [row["new_frequency"] for row in both])
    depth_change = 100 * (new.depth / old.depth - 1) if old.depth else 0.0
    in_both = sum(1 for row in rows if row["old_count"] and row["new_count"])
    only_old, only_new = sum(1 for row in rows if not row["new_count"]), sum(1 for row in rows if not row["old_count"])
    lines = [f"sample {sample} (tile {new.tile}):"]
    if old.tile != new.tile:
        lines.append(f"  WARNING: the tile is {old.tile} in the old counts and {new.tile} in the new")
    lines += [f"  final read depth       old {old.depth:,}   new {new.depth:,}   ({depth_change:+.2f}%)",
              f"  reads with mutations   old {old.mutated_share:.2f}%   new {new.mutated_share:.2f}%   "
              f"({new.mutated_share - old.mutated_share:+.2f} percentage points)",
              f"  variants               old {len(old.variants):,}   new {len(new.variants):,}   in both {in_both:,}   "
              f"only old {only_old:,}   only new {only_new:,}",
              f"  judged (at least {min_count} reads in one run): {len(judged):,} variants, {len(both):,} of them in both"]
    if both:
        correlation_text = f"{correlation:.4f}" if correlation is not None else "not defined"
        lines.append(f"  frequencies of those in both: median new/old {shift:.3f}, rank correlation {correlation_text}")
    lines.append(f"  judged variants that differ by more than the noise (|z| > {FLAG_ABOVE:g}): {len(flagged):,}")
    for row in flagged[:SHOWN]:
        ratio = f"{row['ratio']:.2f}" if row["ratio"] is not None else "new only"
        lines.append(f"    {row['variant']}: old {row['old_count']} reads, new {row['new_count']} reads, "
                     f"new/old frequency {ratio}, z = {row['z']:+.1f}")
    if len(flagged) > SHOWN:
        lines.append(f"    and {len(flagged) - SHOWN} more")
    return lines, rows


def write_tsv(path, tables):
    if os.path.exists(path):
        raise CountsError(f"{path} already exists; remove it or choose another name")
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(TSV_COLUMNS)
        for sample, rows in tables:
            for row in rows:
                writer.writerow([sample, row["variant"], row["old_count"], row["new_count"], f"{row['old_frequency']:.3e}",
                                 f"{row['new_frequency']:.3e}", "" if row["ratio"] is None else f"{row['ratio']:.4f}",
                                 f"{row['z']:.2f}"])


def compare(old_folder, new_folder, samples, min_count, tsv=None):
    """(all the lines to print, the tables of variants by sample)."""
    if tsv and os.path.exists(tsv):
        raise CountsError(f"{tsv} already exists; remove it or choose another name")
    lines, tables = [], []
    for sample in samples:
        old = read_counts(find_counts_file(old_folder, sample))
        new = read_counts(find_counts_file(new_folder, sample))
        sample_lines, rows = compare_sample(sample, old, new, min_count)
        lines += sample_lines + [""]
        tables.append((sample, rows))
    if tsv:
        write_tsv(tsv, tables)
    return lines, tables


def main(argv=None):
    parser = argparse.ArgumentParser(description="Compare the tileseq_mut counts of two runs of the same samples.")
    parser.add_argument("--old", required=True, help="the output folder of the run on the old files")
    parser.add_argument("--new", required=True, help="the output folder of the run on the new files")
    parser.add_argument("--samples", nargs="+", required=True, help="the sample IDs to compare")
    parser.add_argument("--min-count", type=int, default=20,
                        help="reads a variant needs in one run to be judged (default 20)")
    parser.add_argument("--tsv", help="also write every variant of every sample to this file; it must not exist")
    args = parser.parse_args(argv)
    try:
        lines, _ = compare(args.old, args.new, args.samples, args.min_count, args.tsv)
    except (CountsError, OSError) as error:
        print(str(error), file=sys.stderr)
        return 1
    print("\n".join(lines).rstrip())
    if args.tsv:
        print(f"\nwrote {args.tsv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
