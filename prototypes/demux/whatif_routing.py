"""Shows what a rule that only routes read pairs would do with given pairs, and what tileseq_mut would count (ticket 1.8).

    PYTHONPATH=<the clone> python whatif_routing.py --sheet SHEET --sample 196 --sam1 R1.sam --sam2 R2.sam \
                                                    --names NAMES.txt [--floors 0 10 25 50 75 100] [--region]

The aim is that tileseq_demux does not change what tileseq_mut counts: which reads pass is tileseq_mut's decision, and the
demultiplexer only has to say which of the tiles that share an index a pair belongs to. A rule for that has two parts.

  1. tileseq_mut's own test. A pair is a candidate for a tile if each of its reads reaches far enough into the tile, where
     a read means its whole sequence, soft-clipped bases included (count_mut.py). A pair that no tile of the group accepts by
     this test would not be counted by tileseq_mut for any of them, so leaving it out changes no count.
  2. A choice between the candidates. A read from a tile further downstream also passes the test of an upstream tile, so
     the pair goes to the candidate tile whose positions the two mates cover together the most. It must cover at least FLOOR
     percent of that tile's minimum mapped length (the 90% of its length that tileseq_demux asks of each mate today). With a
     floor of 0 any pair that covers a single position of a tile goes to it.

The tool also measures the rule decided for tileseq_demux 2.0, in a last section, which has no floor: a pair goes to the
tile of its index group that it lies in (the tile of the sheet that the pair overlaps most), if both mates lie in the same
place and tileseq_mut's own test passes for that tile. A pair that lies in a tile outside the group (another tile), in two
places (mixed), in no tile (unplaced), or that fails tileseq_mut's test for its tile (no reach) goes to the off-tile files.
The section says how many of the pairs that this rule routes the current rule of tileseq_demux does not assign: that is
the number of extra pairs that a run of 2.0 must show against a run of 1.x, when the pairs given are those that the current
rule leaves out.

For every floor the tool counts, over the pairs given, where the rule sends them. SAMPLE is a sample of the index group; SAM1
and SAM2 are SAM files of the R1 and R2 reads of the pairs (bowtie2 in local mode, like tileseq_mut, with --norc for R1
and --nofw for R2); NAMES.txt has one read name on each line. For the pairs that a run of tileseq_demux with --off-tile
wrote, align the two off-tile FASTQ files and list their read names. The columns of the table:

  to tile N   the pair goes to tile N
  tie         it covers two tiles equally, so the rule cannot choose
  short       tileseq_mut would count it for a tile, but it covers less of that tile than the floor asks
  far         tileseq_mut would count it, but it covers no position of any tile of the group (a read of another place)
  no test     tileseq_mut's own test fails for both tiles, so tileseq_mut would not count it either way
  elsewhere   of the pairs sent to a tile: those that lie mostly in another tile of the sheet (a read of a neighbour)

With --region the rule adds a test of where the pair lies: a pair that lies mostly in a tile of the sheet that is not one
of the group's goes to no tile, however much of the group's tile it covers, and the column "elsewhere" is called "neighbour"
and counts those pairs, which are then not in the "to tile" columns. This separates the reads of a neighbouring tile from
the short products of the tile itself, which a floor cannot do: both cover part of the tile, but the products lie in it.
Below the table, for the first floor, the tiles that the flagged pairs lie in are listed, and where the pairs that are
sent to a tile lie: in which tile, or "mixed" when the two mates lie in different places, which only a pooled library has.

The table says what changes, not what is right: "short" and "far" are the pairs for which a rule would still change
tileseq_mut's answer; "elsewhere" is the price of a low floor. It writes no file.

Exit codes: 0 done, 1 an input cannot be read, with the reason printed. The tileseq_demux package must be importable.
"""
import argparse
import importlib.util
import os
import sys
from collections import Counter

from TileSeqDemux.classify import MIXED, OUTSIDE_TILES, PairClassifier, RegionMap
from TileSeqDemux.sheet import SheetError, SheetReader

DEFAULT_FLOORS = (0, 10, 25, 50, 75, 100)
ROUTED, TIE, SHORT, FAR, NO_TEST, NEIGHBOUR = "routed", "tie", "short", "far", "no test", "neighbour"
# the outcomes of the rule of tileseq_demux 2.0
OTHER_TILE, MIXED_PAIR, UNPLACED, NO_REACH = "other tile", "mixed", "unplaced", "no reach"


def _sibling(name):
    """A script that lies beside this one, loaded as a module."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), name + ".py")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


explain = _sibling("explain_pairs")
WhatIfError = explain.ExplainError


def counted_by_tileseq_mut(first, second, tile, cds_start, min_cover):
    """True if tileseq_mut's own test accepts the pair for the tile: both reads reach far enough into it."""
    return all(explain.mate_facts(mate, tile, cds_start, min_cover)[0] for mate in (first, second))


def covered(first, second, tile, cds_start):
    """How many positions of the tile the aligned parts of the two mates cover together."""
    intervals = []
    for mate in (first, second):
        begin = mate.position - cds_start + 1
        intervals.append((max(begin, tile.begins), min(begin + mate.span - 1, tile.ends)))
    return explain.covered_together(intervals)


def lies_elsewhere(regions, first, second, group_numbers):
    """The tile outside the group that the pair lies mostly in; None if it lies in the group, is mixed or is unplaced."""
    label = regions.of_pair(first, second)
    return label if label not in group_numbers and label not in (MIXED, OUTSIDE_TILES) else None


def route(first, second, tiles, cds_start, min_cover, floor, regions=None, group_numbers=()):
    """(outcome, tile number or None) for a pair with both mates aligned: ROUTED, TIE, SHORT, FAR, NO_TEST or, when
    `regions` is given, NEIGHBOUR (the pair lies mostly in a tile outside the group)."""
    candidates = [tile for tile in tiles if counted_by_tileseq_mut(first, second, tile, cds_start, min_cover)]
    if not candidates:
        return NO_TEST, None
    scores = {tile.number: covered(first, second, tile, cds_start) for tile in candidates}
    best = max(scores.values())
    if best == 0:
        return FAR, None
    winners = [tile for tile in candidates if scores[tile.number] == best]
    if best < floor / 100 * min(tile.min_map(min_cover) for tile in winners):
        return SHORT, None
    if len(winners) > 1:
        return TIE, None
    if regions is not None and lies_elsewhere(regions, first, second, group_numbers):
        return NEIGHBOUR, None
    return ROUTED, winners[0].number


def decide(first, second, tiles, regions, cds_start, min_cover, group_numbers):
    """(outcome, tile number) under the rule decided for tileseq_demux 2.0, for a pair with both mates aligned: ROUTED with
    the tile it goes to, or OTHER_TILE (with the tile it lies in), MIXED_PAIR, UNPLACED or NO_REACH, with None."""
    label = regions.of_pair(first, second)
    if label == MIXED:
        return MIXED_PAIR, None
    if label == OUTSIDE_TILES:
        return UNPLACED, None
    if label not in group_numbers:
        return OTHER_TILE, label
    tile = next(each for each in tiles if each.number == label)
    if not counted_by_tileseq_mut(first, second, tile, cds_start, min_cover):
        return NO_REACH, None
    return ROUTED, label


def decided_section(sheet, tiles, pairs, classifier):
    """The lines about the rule decided for tileseq_demux 2.0."""
    regions = RegionMap(list(sheet.tiles.values()), sheet.cds_start)
    group_numbers = {tile.number for tile in tiles}
    counts, elsewhere, extra, elsewhere_today = Counter(), Counter(), 0, 0
    for first, second in pairs:
        outcome, tile = decide(first, second, tiles, regions, sheet.cds_start, sheet.min_cover, group_numbers)
        counts[tile if outcome == ROUTED else outcome] += 1
        if outcome == OTHER_TILE:
            elsewhere[tile] += 1
        if outcome == ROUTED:
            today = classifier.classify(first, second)
            if not today.is_assigned:
                extra += 1
            elif today.category != "assigned:" + tile:
                elsewhere_today += 1
    width = max(len(f"to tile {tile.number}") for tile in tiles) + 2
    heads = [f"to tile {tile.number}" for tile in tiles] + [OTHER_TILE, MIXED_PAIR, UNPLACED, NO_REACH]
    cells = [counts[tile.number] for tile in tiles] + [counts[each] for each in (OTHER_TILE, MIXED_PAIR, UNPLACED, NO_REACH)]
    routed = sum(counts[tile.number] for tile in tiles)
    lines = ["", "the rule decided for tileseq_demux 2.0: a pair goes to the tile of its group that it lies in, if both "
             "mates lie in the same place and tileseq_mut's own test passes for that tile:",
             "  " + "".join(f"{head:>{width}}" for head in heads), "  " + "".join(f"{cell:>{width},}" for cell in cells),
             f"routed by this rule: {routed:,}; the current rule of tileseq_demux does not assign {extra:,} of them (the "
             f"extra pairs of a run of 2.0), and assigns {elsewhere_today:,} to another tile (expected 0)"]
    if elsewhere:
        lines.append("lying in a tile outside the group: " + ", ".join(
            f"tile {label} {count:,}" for label, count in sorted(elsewhere.items(), key=lambda item: -item[1])))
    return lines


def sweep(sheet, group_tiles, pairs, floors, region_test=False):
    """{floor: (outcomes and tile numbers, the tiles that the flagged pairs lie in, where the routed pairs lie)}, each a
    Counter. A flagged pair would go to a tile of the group but lies mostly in another tile of the sheet: with the region
    test it is left out (NEIGHBOUR), without it it is counted as routed and only flagged."""
    regions = RegionMap(list(sheet.tiles.values()), sheet.cds_start)
    group_numbers = {tile.number for tile in group_tiles}
    results = {}
    for floor in floors:
        counts, flagged, placed = Counter(), Counter(), Counter()
        for first, second in pairs:
            outcome, tile = route(first, second, group_tiles, sheet.cds_start, sheet.min_cover, floor,
                                  regions if region_test else None, group_numbers)
            counts[tile if outcome == ROUTED else outcome] += 1
            if outcome == ROUTED:
                placed[regions.of_pair(first, second)] += 1
            if outcome == NEIGHBOUR or (outcome == ROUTED and not region_test):
                label = lies_elsewhere(regions, first, second, group_numbers)
                if label:
                    flagged[label] += 1
        results[floor] = (counts, flagged, placed)
    return results


def report(sheet, sample, names, first_alignments, second_alignments, floors, region_test=False):
    """(lines to print)."""
    group = next((each for each in sheet.groups if sample in each.members), None)
    if group is None:
        raise WhatIfError(f"sample {sample} is in no index group of the sheet")
    tiles = [sheet.tile_of(member) for member in group.members]
    classifier = PairClassifier(tiles, sheet.cds_start, sheet.min_cover, "drop", regions=list(sheet.tiles.values()))
    pairs, now, missing, unmapped = [], Counter(), 0, 0
    for name in sorted(names):
        if name not in first_alignments or name not in second_alignments:
            missing += 1
            continue
        first, second = first_alignments[name], second_alignments[name]
        now[classifier.classify(first, second).category] += 1
        if first is None or second is None:
            unmapped += 1
        else:
            pairs.append((first, second))
    described = " and ".join(
        f"tile {tile.number} (CDS {tile.begins} to {tile.ends}, minimum {tile.min_map(sheet.min_cover)})" for tile in tiles)
    sorted_now = ", ".join(f"{category} {count:,}" for category, count in now.most_common())
    lines = [f"{len(names):,} names; {len(names) - missing:,} found in both SAM files, "
             f"{missing:,} not found in one of them; {unmapped:,} have a mate that did not align (left out by every rule)",
             f"sample {sample} is in the group of samples {', '.join(group.members)}: {described}",
             f"how the classifier of tileseq_demux sorts them now: {sorted_now}", ""]
    tests = Counter(tuple(counted_by_tileseq_mut(first, second, tile, sheet.cds_start, sheet.min_cover) for tile in tiles)
                    for first, second in pairs)
    lines.append("what tileseq_mut's own test says of the pairs with both mates aligned:")
    for passes, count in sorted(tests.items(), key=lambda item: -item[1]):
        accepted = [f"tile {tile.number}" for tile, ok in zip(tiles, passes) if ok]
        lines.append(f"  counted for {' and '.join(accepted) if accepted else 'neither tile'}: {count:,}")
    labels = [f"to tile {tile.number}" for tile in tiles]
    width = max(len(label) for label in labels + ["tie"]) + 2
    lines += ["", "where a routing rule would send them, for each floor (percent of the tile's minimum mapped length that "
              "the two mates must cover together):"]
    heads = labels + ["tie", "short", "far", "no test"]
    last = "neighbour" if region_test else "elsewhere"
    lines.append(f"  {'floor':>6} " + "".join(f"{head:>{width}}" for head in heads) + f"{last:>{width + 2}}")
    results = sweep(sheet, tiles, pairs, floors, region_test)
    for floor, (counts, flagged, _) in results.items():
        cells = [counts[tile.number] for tile in tiles] + [counts[TIE], counts[SHORT], counts[FAR], counts[NO_TEST]]
        shown = "".join(f"{cell:>{width},}" for cell in cells)
        lines.append(f"  {str(floor) + '%':>6} {shown}{sum(flagged.values()):>{width + 2},}")
    first_floor, (_, flagged, placed) = next(iter(results.items()))
    if flagged:
        where = ", ".join(f"tile {label} {count:,}" for label, count in sorted(flagged.items(), key=lambda item: -item[1]))
        what = "left out because they lie mostly in" if region_test else "routed although they lie mostly in"
        lines += ["", f"at floor {first_floor}%, the pairs {what} a tile outside the group: {where}"]
    if placed:
        named = lambda label: f"tile {label}" if label.isdigit() else label
        lines += ["", f"at floor {first_floor}%, the pairs sent to a tile lie mostly in: " + ", ".join(
            f"{named(label)} {count:,}" for label, count in sorted(placed.items(), key=lambda item: -item[1]))]
    return lines + decided_section(sheet, tiles, pairs, classifier)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Show what a rule that only routes read pairs would do with given pairs.")
    parser.add_argument("--sheet", required=True, help="the parameter sheet of the run")
    parser.add_argument("--sample", required=True, help="a sample of the index group that the pairs belong to")
    parser.add_argument("--sam1", required=True, help="the SAM file of the R1 reads")
    parser.add_argument("--sam2", required=True, help="the SAM file of the R2 reads")
    parser.add_argument("--names", required=True, help="a file with one read name on each line")
    parser.add_argument("--floors", nargs="+", type=float, default=list(DEFAULT_FLOORS),
                        help="the floors to try, in percent of the tile's minimum mapped length")
    parser.add_argument("--region", action="store_true",
                        help="leave out the pairs that lie mostly in a tile outside the group, whatever they cover")
    args = parser.parse_args(argv)
    try:
        if any(floor < 0 for floor in args.floors):
            raise WhatIfError("a floor cannot be negative")
        with open(args.sheet, encoding="utf-8-sig") as handle:
            sheet = SheetReader().parse(handle.read(), args.sheet)
        names = explain.read_names(args.names)
        floors = [int(floor) if floor == int(floor) else floor for floor in args.floors]
        lines = report(sheet, args.sample, names, explain.read_alignments(args.sam1, names),
                       explain.read_alignments(args.sam2, names), floors, args.region)
    except (WhatIfError, SheetError, OSError) as error:
        print(str(error), file=sys.stderr)
        return 1
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())