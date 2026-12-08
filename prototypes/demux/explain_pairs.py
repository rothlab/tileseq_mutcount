"""Says how tileseq_demux would classify given read pairs, and why, from the SAM files of a tileseq_mut run (ticket 1.8).

    PYTHONPATH=<the clone> python explain_pairs.py --sheet SHEET --sample 193 --sam1 R1.sam --sam2 R2.sam --names NAMES.txt

tileseq_mut aligns the reads of its input with bowtie2 in local mode, one mate at a time, the way tileseq_demux does. So
the alignments in its SAM files are the ones tileseq_demux would have used for the same reads, and its classifier can be run
on them without running bowtie2. NAMES.txt has one read name on each line (no @), for example the pairs that the files of the
first demultiplexer have and those of tileseq_demux do not. SHEET is the parameter sheet of the run, and SAMPLE a sample of
the index group that the pairs belong to.

It prints how the classifier sorts the pairs. For the pairs that are not assigned to the tile of the sample, it prints
what each mate lacks of the two tests of TileRule: that the read reaches far enough into the tile (tileseq_mut's test, which
counts the whole read, soft-clipped bases included), and that the aligned part of the mate overlaps the tile by the minimum
mapped length (the check that tileseq_demux adds, so that the tiles of one index can be told apart). It writes no file.

Exit codes: 0 done, 1 an input cannot be read, with the reason printed. The tileseq_demux package must be importable.
"""
import argparse
import sys
from collections import Counter

from TileSeqDemux.align import AlignmentFormatError, parse_sam_line
from TileSeqDemux.classify import PairClassifier
from TileSeqDemux.sheet import SheetError, SheetReader

UNMAPPED_FLAG = 4
SHOWN = 8


class ExplainError(Exception):
    """An input cannot be read. The message says why."""


def read_names(path):
    try:
        with open(path, encoding="utf-8") as handle:
            return {line.strip().lstrip("@").encode() for line in handle if line.strip()}
    except OSError as error:
        raise ExplainError(f"cannot read the names in {path}: {error}") from error


def read_alignments(path, wanted):
    """{read name: Alignment, or None for a read that did not align} for the wanted names, from one SAM file."""
    found = {}
    try:
        with open(path, "rb") as handle:
            for line in handle:
                name = line.split(b"\t", 1)[0]
                if name in wanted and name not in found:
                    flag = int(line.split(b"\t", 2)[1])
                    found[name] = None if flag & UNMAPPED_FLAG else parse_sam_line(line.rstrip(b"\n"))
    except (OSError, ValueError, AlignmentFormatError) as error:
        raise ExplainError(f"cannot read the alignments in {path}: {error}") from error
    return found


def mate_facts(alignment, tile, cds_start, min_cover):
    """(does the read reach far enough into the tile, how many positions of the tile the aligned mate covers, the
    minimum): the two parts of TileRule.accepts, in its own arithmetic."""
    minimum = tile.min_map(min_cover)
    first = alignment.position - cds_start + 1
    overlap = min(first + alignment.span - 1, tile.ends) - max(first, tile.begins) + 1
    reaches = alignment.position + alignment.length - cds_start >= tile.begins + minimum
    return reaches, max(overlap, 0), minimum


def explain(sheet, sample, names, first_alignments, second_alignments):
    """(lines to print): how the classifier sorts the pairs, and what the pairs of the sample's tile lack."""
    group = next((each for each in sheet.groups if sample in each.members), None)
    if group is None:
        raise ExplainError(f"sample {sample} is in no index group of the sheet")
    tiles = [sheet.tile_of(member) for member in group.members]
    own = sheet.tile_of(sample)
    classifier = PairClassifier(tiles, sheet.cds_start, sheet.min_cover, "drop", regions=list(sheet.tiles.values()))
    categories, regions, shapes, lacks = Counter(), Counter(), Counter(), Counter()
    missing = 0
    for name in sorted(names):
        if name not in first_alignments or name not in second_alignments:
            missing += 1
            continue
        first, second = first_alignments[name], second_alignments[name]
        assignment = classifier.classify(first, second)
        categories[assignment.category] += 1
        if assignment.region:
            regions[assignment.region] += 1
        if assignment.category == f"assigned:{own.number}" or first is None or second is None:
            continue
        reasons = []
        for label, mate in (("R1", first), ("R2", second)):
            reaches, overlap, minimum = mate_facts(mate, own, sheet.cds_start, sheet.min_cover)
            if not reaches:
                reasons.append(f"{label} does not reach far enough into tile {own.number}")
            if overlap < minimum:
                reasons.append(f"{label} covers {overlap} positions of tile {own.number}, fewer than the {minimum} needed")
        lacks.update(reasons)
        shapes[(assignment.category, first.position, first.span, first.length, second.position, second.span,
                second.length)] += 1
    lines = [f"{len(names):,} names; {len(names) - missing:,} found in both SAM files, {missing:,} not found in one of them",
             f"sample {sample} is in the group of samples {', '.join(group.members)}; its tile {own.number} covers CDS "
             f"{own.begins} to {own.ends}, with a minimum of {own.min_map(sheet.min_cover)} positions",
             "", "how the classifier of tileseq_demux sorts them:"]
    lines += [f"  {category}: {count:,}" for category, count in categories.most_common()]
    if regions:
        places = ", ".join(f"{region} {count:,}" for region, count in regions.most_common())
        lines.append(f"where the off-tile pairs lie: {places}")
    if lacks:
        lines += ["", f"what the pairs that are not assigned to tile {own.number} lack (a pair can lack several things):"]
        lines += [f"  {reason}: {count:,}" for reason, count in sorted(lacks.items(), key=lambda item: (-item[1], item[0]))]
        lines += ["", "the most common shapes (category, then R1 start, aligned span, read length, and the same for R2):"]
        lines += [f"  {count:,} x {shape[0]}: R1 {shape[1]}/{shape[2]}/{shape[3]}, R2 {shape[4]}/{shape[5]}/{shape[6]}"
                  for shape, count in shapes.most_common(SHOWN)]
    return lines


def main(argv=None):
    parser = argparse.ArgumentParser(description="Say how tileseq_demux's classifier treats given read pairs, and why.")
    parser.add_argument("--sheet", required=True, help="the parameter sheet of the run")
    parser.add_argument("--sample", required=True, help="a sample of the index group that the pairs belong to")
    parser.add_argument("--sam1", required=True, help="the SAM file of the R1 reads of the sample")
    parser.add_argument("--sam2", required=True, help="the SAM file of the R2 reads of the sample")
    parser.add_argument("--names", required=True, help="a file with one read name for each line")
    args = parser.parse_args(argv)
    try:
        with open(args.sheet, encoding="utf-8-sig") as handle:
            sheet = SheetReader().parse(handle.read(), args.sheet)
        names = read_names(args.names)
        lines = explain(sheet, args.sample, names, read_alignments(args.sam1, names), read_alignments(args.sam2, names))
    except (ExplainError, SheetError, OSError) as error:
        print(str(error), file=sys.stderr)
        return 1
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())