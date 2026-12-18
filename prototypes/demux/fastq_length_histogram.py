#!/usr/bin/env python
"""Do the reads of every sample have the same length? A quick quality check, with a figure.

    python fastq_length_histogram.py FILE [FILE ...] --out PREFIX [--max-reads N]

Every FASTQ file (gzipped or not) is read once and the length of each read is counted. The mate (R1 or R2) is taken from the
file name (_R1_ or _R2_, or _R1. and _R2.). Three things are written:

  PREFIX.tsv   file, sample, mate, length, reads: one row for each length found in each file
  PREFIX.png   the figure: reads of each length (log scale), one line for each sample, R1 on the left and R2 on the right;
               the title of each panel gives the share of all reads that have the commonest length
  (printed)    for each file: the reads, the shortest, the longest and the commonest length with its share; then the totals

When matplotlib is not installed the figure is skipped and a text histogram of the totals is printed, so that the check can
be made anywhere. The sample is the part of the file name before the first underscore, as tileseq_mut takes it.

--max-reads N reads only the first N reads of each file (a quick look); the default is every read. Python 3.7.
"""
import argparse
import csv
import gzip
import os
import re
import sys
from collections import Counter, OrderedDict

MATE = re.compile(r"_R([12])[_.]")


class LengthError(Exception):
    """The check cannot be made; the message says what to change."""


def mate_of(path):
    """1 or 2 from the file name, or None."""
    match = MATE.search(os.path.basename(path))
    return int(match.group(1)) if match else None


def sample_of(path):
    return os.path.basename(path).split("_")[0]


def lengths_of(path, max_reads=None):
    """Counter {length: reads} of a FASTQ file."""
    counts = Counter()
    opener = gzip.open if path.endswith(".gz") else open
    try:
        with opener(path, "rt") as handle:
            reads = 0
            while True:
                header = handle.readline()
                if not header:
                    break
                sequence, plus, quality = handle.readline(), handle.readline(), handle.readline()
                if not header.startswith("@") or not plus.startswith("+") or not quality:
                    raise LengthError("%s: read %d is not FASTQ" % (path, reads + 1))
                counts[len(sequence.rstrip("\n"))] += 1
                reads += 1
                if max_reads and reads >= max_reads:
                    break
    except (OSError, EOFError) as problem:
        raise LengthError("%s cannot be read: %s" % (path, problem))
    return counts


def survey(paths, max_reads=None):
    """OrderedDict {path: Counter of lengths}."""
    return OrderedDict((path, lengths_of(path, max_reads)) for path in paths)


def describe(counts):
    """(reads, shortest, longest, commonest length, share of the reads that have it) of a Counter."""
    reads = sum(counts.values())
    if not reads:
        return 0, 0, 0, 0, 0.0
    commonest, most = counts.most_common(1)[0]
    return reads, min(counts), max(counts), commonest, most / float(reads)


def totals(result):
    """{mate: Counter of lengths} over every file; a file with no mate in its name is counted under 0."""
    by_mate = {1: Counter(), 2: Counter(), 0: Counter()}
    for path, counts in result.items():
        by_mate[mate_of(path) or 0].update(counts)
    return by_mate


def rows_of(result):
    for path, counts in result.items():
        for length in sorted(counts):
            yield [os.path.basename(path), sample_of(path), mate_of(path) or "", length, counts[length]]


def write_table(path, result):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["file", "sample", "mate", "length", "reads"])
        writer.writerows(rows_of(result))


def summary_lines(result):
    lines = ["%-44s %10s %6s %6s %9s %8s" % ("file", "reads", "min", "max", "commonest", "share")]
    for path, counts in result.items():
        reads, low, high, commonest, share = describe(counts)
        lines.append("%-44s %10s %6d %6d %9d %7.2f%%"
                     % (os.path.basename(path)[:44], format(reads, ","), low, high, commonest, 100 * share))
    for mate, counts in sorted(totals(result).items()):
        if counts:
            reads, low, high, commonest, share = describe(counts)
            name = "all R%d" % mate if mate else "all (no mate in the name)"
            lines.append("%-44s %10s %6d %6d %9d %7.2f%%"
                         % (name, format(reads, ","), low, high, commonest, 100 * share))
    distinct = sorted(set(length for counts in result.values() for length in counts))
    lines.append("")
    listed = ", ".join(str(length) for length in distinct[:12]) + (" ..." if len(distinct) > 12 else "")
    lines.append("%d length%s found: %s" % (len(distinct), "" if len(distinct) == 1 else "s", listed))
    lines.append("Every read has the same length." if len(distinct) == 1 else "The reads do NOT all have the same length.")
    return lines


def text_histogram(counts, width=50):
    """Lines of a text histogram of a Counter, on a log scale, for use when matplotlib is missing."""
    import math
    if not counts:
        return []
    top = math.log10(max(counts.values()) + 1)
    return ["%6d %s %s" % (length, "#" * max(1, int(width * math.log10(counts[length] + 1) / top)),
                           format(counts[length], ","))
            for length in sorted(counts)]


def draw(result, png):
    """Writes the figure; returns False when matplotlib is not installed."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return False
    by_mate = totals(result)
    mates = [mate for mate in (1, 2) if by_mate[mate]] or [0]
    figure, axes = plt.subplots(1, len(mates), figsize=(6.2 * len(mates), 4.4), squeeze=False, sharey=True)
    low = min(length for counts in result.values() for length in counts)
    high = max(length for counts in result.values() for length in counts)
    for axis, mate in zip(axes[0], mates):
        for path, counts in result.items():
            if (mate_of(path) or 0) == mate and counts:
                lengths = sorted(counts)
                axis.plot(lengths, [counts[length] for length in lengths], marker="o", markersize=3, linewidth=0.8,
                          alpha=0.6)
        reads, _, _, commonest, share = describe(by_mate[mate])
        axis.set_yscale("log")
        axis.set_xlim(low - 1, high + 1)
        axis.set_xlabel("read length (bases)")
        name = "R%d" % mate if mate else "reads"
        axis.set_title("%s: %s reads, %.2f%% of length %d" % (name, format(reads, ","), 100 * share, commonest), fontsize=10)
        axis.grid(alpha=0.25)
    axes[0][0].set_ylabel("reads (log scale), one line for each sample")
    figure.tight_layout()
    figure.savefig(png, dpi=150)
    plt.close(figure)
    return True


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("files", nargs="+", help="FASTQ files, gzipped or not")
    parser.add_argument("--out", required=True, help="the prefix of the files to write (PREFIX.tsv and PREFIX.png)")
    parser.add_argument("--max-reads", type=int, default=None, help="read only the first N reads of each file")
    args = parser.parse_args(argv)
    try:
        for path in args.files:
            if not os.path.isfile(path):
                raise LengthError("%s is not a file" % path)
        result = survey(args.files, args.max_reads)
        write_table(args.out + ".tsv", result)
        for line in summary_lines(result):
            print(line)
        if draw(result, args.out + ".png"):
            print("\nwritten: %s.tsv and %s.png" % (args.out, args.out))
        else:
            print("\nmatplotlib is not installed: the figure was skipped; written: %s.tsv." % args.out)
            print("Text histogram of all reads:")
            for mate, counts in sorted(totals(result).items()):
                if counts:
                    print("R%d" % mate if mate else "reads")
                    for line in text_histogram(counts):
                        print("  " + line)
    except LengthError as problem:
        print("fastq_length_histogram: %s" % problem, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())