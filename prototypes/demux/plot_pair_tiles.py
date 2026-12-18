#!/usr/bin/env python
"""In which tile do the pairs that are not of a sample's own tile lie? (ticket 2.8)

The input is the --regions table of check_depth_model.py.

    python plot_pair_tiles.py REGIONS.tsv --out PREFIX

REGIONS.tsv has a row for each sample, kind of pair and tile (sample, tile, category, the_pair_lies, relation, pairs).
The kinds:

  own          the pair lies in the sample's own tile
  recovered    a mate overlaps the tile and the pair lies mostly elsewhere (the neighbouring tile, or mates in two places)
  depth_only   tileseq_mut counts it in the depth and nothing else (it lies downstream of the tile): pairs 4 and 5
  not_counted  tileseq_mut sets it aside (it lies upstream of the tile, or too short to reach it)

Written: PREFIX.png (top: the pairs of depth_only and of not_counted by the tile they lie in, split into the partner's
tile and any other; bottom: the share of the pairs of each sample tile that are depth_only, by the tile they lie in) and
PREFIX.tsv (the same
numbers). The shares are of the mapped pairs of the samples of that tile. Without matplotlib only the table is written and
printed. Python 3.7.
"""
import argparse
import csv
import sys
from collections import Counter, defaultdict

REQUIRED = ["sample", "tile", "category", "the_pair_lies", "relation", "pairs"]
PANELS = ("depth_only", "not_counted")


class PlotError(Exception):
    """The figure cannot be made; the message says what to change."""


def tile_key(label):
    """Sort key for a tile label: numbers first in order, then the other labels (mixed, none) by name."""
    try:
        return (0, int(label), "")
    except ValueError:
        return (1, 0, label)


def read_regions(path):
    try:
        with open(path, newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            missing = [name for name in REQUIRED if name not in (reader.fieldnames or [])]
            if missing:
                raise PlotError("%s lacks the column%s %s (is it the --regions table of check_depth_model.py?)"
                                % (path, "" if len(missing) == 1 else "s", ", ".join(missing)))
            rows = []
            for number, row in enumerate(reader, 2):
                try:
                    rows.append(dict(row, pairs=int(row["pairs"])))
                except ValueError:
                    raise PlotError("%s, line %d: pairs is not a number: %r" % (path, number, row["pairs"]))
    except OSError as problem:
        raise PlotError("%s cannot be read: %s" % (path, problem))
    if not rows:
        raise PlotError("%s has no rows" % path)
    return rows


def by_tile(rows, category):
    """{tile the pairs lie in: {'partner': pairs, 'other': pairs}} for one kind of pair."""
    table = defaultdict(lambda: {"partner": 0, "other": 0})
    for row in rows:
        if row["category"] == category:
            table[row["the_pair_lies"]]["partner" if row["relation"] == "partner" else "other"] += row["pairs"]
    return dict(table)


def mapped_by_sample_tile(rows):
    """{tile of the samples: the mapped pairs of those samples} (every kind of pair)."""
    mapped = Counter()
    for row in rows:
        mapped[row["tile"]] += row["pairs"]
    return mapped


def shares(rows, category="depth_only"):
    """{(tile of the samples, tile the pairs lie in): percent of the mapped pairs of those samples}."""
    mapped = mapped_by_sample_tile(rows)
    cells = Counter()
    for row in rows:
        if row["category"] == category:
            cells[(row["tile"], row["the_pair_lies"])] += row["pairs"]
    return {key: 100.0 * pairs / mapped[key[0]] for key, pairs in cells.items()}


def table_rows(rows):
    """Rows of [kind, tile the pairs lie in, partner's tile, other tiles, all, percent of the mapped pairs]."""
    total = float(sum(mapped_by_sample_tile(rows).values()))
    result = []
    for category in PANELS:
        table = by_tile(rows, category)
        for tile in sorted(table, key=tile_key):
            partner, other = table[tile]["partner"], table[tile]["other"]
            result.append([category, tile, partner, other, partner + other, "%.4f" % (100.0 * (partner + other) / total)])
    return result


def write_table(path, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["category", "the_pair_lies", "partner_tile", "other_tiles", "pairs", "percent_of_mapped_pairs"])
        writer.writerows(table_rows(rows))


def text_lines(rows):
    lines = ["%-12s %-8s %10s %10s %10s %9s" % ("kind", "tile", "partner", "other", "all", "% mapped")]
    for kind, tile, partner, other, both, percent in table_rows(rows):
        lines.append("%-12s %-8s %10s %10s %10s %9s"
                     % (kind, tile, format(partner, ","), format(other, ","), format(both, ","), percent))
    return lines


def draw(rows, png):
    """Writes the figure; returns False when matplotlib is not installed."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return False
    total = float(sum(mapped_by_sample_tile(rows).values()))
    figure, axes = plt.subplots(2, 2, figsize=(12.5, 8.6), gridspec_kw={"height_ratios": [1, 1.1]})
    for axis, category in zip(axes[0], PANELS):
        table = by_tile(rows, category)
        tiles = sorted(table, key=tile_key)
        other = [table[tile]["other"] for tile in tiles]
        partner = [table[tile]["partner"] for tile in tiles]
        axis.bar(range(len(tiles)), other, color="#7f77dd", label="a tile that is not the partner's")
        axis.bar(range(len(tiles)), partner, bottom=other, color="#0f6e56", label="the partner's tile")
        axis.set_xticks(range(len(tiles)))
        axis.set_xticklabels(tiles)
        everything = sum(sum(value.values()) for value in table.values())
        axis.set_title("%s: %s pairs (%.3f%% of the mapped pairs)" % (category.replace("_", " "), format(everything, ","),
                                                                      100.0 * everything / total), fontsize=10)
        axis.set_xlabel("tile in which the pair lies")
        axis.set_ylabel("pairs")
        axis.legend(fontsize=8)
    cells = shares(rows)
    sample_tiles = sorted(set(key[0] for key in cells), key=tile_key) or sorted(mapped_by_sample_tile(rows), key=tile_key)
    lie_tiles = sorted(set(key[1] for key in cells), key=tile_key)
    grid = [[cells.get((sample_tile, lie), 0.0) for lie in lie_tiles] for sample_tile in sample_tiles]
    heat = axes[1][0]
    if lie_tiles:
        image = heat.imshow(grid, aspect="auto", cmap="Purples")
        heat.set_xticks(range(len(lie_tiles)))
        heat.set_xticklabels(lie_tiles)
        heat.set_yticks(range(len(sample_tiles)))
        heat.set_yticklabels(sample_tiles)
        peak = max(max(line) for line in grid) or 1.0
        for y, line in enumerate(grid):
            for x, value in enumerate(line):
                if value:
                    heat.text(x, y, "%.3f" % value, ha="center", va="center", fontsize=7,
                              color="white" if value > 0.6 * peak else "black")
        figure.colorbar(image, ax=heat, label="% of the mapped pairs of the sample tile")
    heat.set_title("depth_only pairs: tile of the sample (rows) against the tile in which they lie", fontsize=10)
    heat.set_xlabel("tile in which the pair lies")
    heat.set_ylabel("tile of the sample")
    note = axes[1][1]
    note.axis("off")
    reading = ("Reading the figure\n\n"
               "depth_only: tileseq_mut counts these pairs in the depth\n"
               "of the sample and nowhere else; they lie downstream.\n"
               "not_counted: tileseq_mut sets these pairs aside; they\nlie upstream of its tile, or reach it too little.\n\n"
               "Purple: a tile that is not the partner's in the job.\nGreen: the partner's tile.")
    note.text(0, 1, reading,
              va="top", fontsize=9)
    figure.tight_layout()
    figure.savefig(png, dpi=150)
    plt.close(figure)
    return True


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("regions", help="the --regions table of check_depth_model.py")
    parser.add_argument("--out", required=True, help="the prefix of the files to write (PREFIX.png and PREFIX.tsv)")
    args = parser.parse_args(argv)
    try:
        rows = read_regions(args.regions)
        write_table(args.out + ".tsv", rows)
        for line in text_lines(rows):
            print(line)
        if draw(rows, args.out + ".png"):
            print("\nwritten: %s.png and %s.tsv" % (args.out, args.out))
        else:
            print("\nmatplotlib is not installed: only %s.tsv was written" % args.out)
    except PlotError as problem:
        print("plot_pair_tiles: %s" % problem, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())