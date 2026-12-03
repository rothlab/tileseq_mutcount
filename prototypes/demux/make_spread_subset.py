"""Takes every Nth read pair of whole samples, so that the subset spans the whole file, every lane and flowcell tile, and not
only its first reads (ticket 1.6). The first 250,000 pairs of a sample come from the first few flowcell tiles; this subset
shows the command and the prototype the rest of the data. Use its folder as FASTQ_DIR of f2_subsets.sbatch.

    python make_spread_subset.py FASTQ_DIR OUT_DIR --samples 97 102 [--every 40] [--offset 20] [--first 250000]

For each sample it reads the R1 and R2 files side by side, keeps pair EVERY*k+OFFSET for k = 0, 1, 2, ... (counting from 0)
and writes them under the same file names into OUT_DIR, which must be another folder than FASTQ_DIR. It stops, naming the
pair, if the two files disagree about a read name or one of them ends early, and it never leaves a file with a final name
that is not complete. It reports how many lane and flowcell tile combinations (fields 4 and 5 of an Illumina read name) the
whole sample has, the first --first pairs have (the usual subset), and the kept pairs have. Python standard library only.

Exit codes: 0 done, 1 an input problem, with the reason printed.
"""
import argparse
import collections
import contextlib
import glob
import gzip
import itertools
import os
import sys

MISSING = object()


class SpreadError(Exception):
    """The input cannot be used, or the output cannot be written. The message says why."""


def find_files(folder, sample):
    """(R1 path, R2 path) of a sample: the one file of the folder that starts with SAMPLE_ and has _R1_ or _R2_ in it."""
    paths = []
    for mate in (1, 2):
        found = sorted(glob.glob(os.path.join(folder, f"{sample}_*_R{mate}_*.fastq.gz")))
        if len(found) != 1:
            raise SpreadError(f"sample {sample}: expected one R{mate} file in {folder}, found {len(found)}")
        paths.append(found[0])
    return paths


def records(path):
    """The records of a gzipped FASTQ file as (header line, the other three lines), all bytes."""
    with gzip.open(path, "rb") as handle:
        number = 0
        while True:
            header = handle.readline()
            if not header:
                return
            rest = [handle.readline() for _ in range(3)]
            number += 1
            if not all(rest) or not header.startswith(b"@"):
                raise SpreadError(f"{os.path.basename(path)} is cut off or is not FASTQ at record {number}")
            yield header, rest


def read_name(header):
    """The read's name as both mates share it: the header without @, up to the first space, without /1 or /2."""
    name = header[1:].split(None, 1)[0] if len(header) > 1 else b""
    return name[:-2] if name.endswith((b"/1", b"/2")) else name


def tile_of(name):
    """(lane, tile) from an Illumina name such as INSTRUMENT:RUN:FLOWCELL:LANE:TILE:X:Y, or None for any other name."""
    fields = name.split(b":")
    return (fields[3], fields[4]) if len(fields) >= 7 else None


@contextlib.contextmanager
def gz_writer(path):
    """A gzip file with no time and no name in it, so the same input always gives the same bytes."""
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
            yield handle


class Counts:
    """What one sample's pass found: the pairs, and the lane and tile combinations of three sets of them."""

    def __init__(self):
        self.pairs = 0
        self.kept = 0
        self.all_tiles, self.first_tiles, self.kept_tiles = set(), set(), set()


def spread(first_path, second_path, out_first, out_second, every, offset, first):
    """Write every `every`-th pair from `offset` to the two output paths. Returns the Counts of the pass."""
    counts = Counts()
    pairs = itertools.zip_longest(records(first_path), records(second_path), fillvalue=MISSING)
    with gz_writer(out_first) as writer_first, gz_writer(out_second) as writer_second:
        for number, (one, two) in enumerate(pairs):
            if one is MISSING or two is MISSING:
                raise SpreadError(f"the R1 and R2 files do not have the same number of pairs: one ends after pair {number}")
            name = read_name(one[0])
            if name != read_name(two[0]):
                raise SpreadError(f"R1 and R2 disagree at pair {number + 1}: {name.decode(errors='replace')} and "
                                  f"{read_name(two[0]).decode(errors='replace')}")
            tile = tile_of(name)
            counts.pairs += 1
            counts.all_tiles.add(tile)
            if number < first:
                counts.first_tiles.add(tile)
            if number >= offset and (number - offset) % every == 0:
                counts.kept += 1
                counts.kept_tiles.add(tile)
                writer_first.write(one[0] + b"".join(one[1]))
                writer_second.write(two[0] + b"".join(two[1]))
    return counts


def describe(sample, counts, every, offset, first):
    """The lines that report one sample."""
    lines = [f"sample {sample}: {counts.pairs:,} pairs, kept {counts.kept:,} (every {every}th, from pair {offset})"]
    if None in counts.all_tiles:
        lines.append("  the read names are not in Illumina format, so lane and tile are not reported")
    else:
        lines.append(f"  lane and tile combinations: whole sample {len(counts.all_tiles)}, "
                     f"first {first:,} pairs {len(counts.first_tiles)}, kept pairs {len(counts.kept_tiles)}")
    return lines


def make_subsets(fastq_dir, out_dir, samples, every, offset, first):
    """Make the subset of each sample. Returns the report lines. Files get their final names only when they are complete."""
    if os.path.realpath(fastq_dir) == os.path.realpath(out_dir):
        raise SpreadError("the output folder is the FASTQ folder; the subset must go in another one")
    jobs = []
    for sample in samples:
        inputs = find_files(fastq_dir, sample)
        outputs = [os.path.join(out_dir, os.path.basename(path)) for path in inputs]
        for path in outputs:
            if os.path.exists(path):
                raise SpreadError(f"{path} already exists; remove it or choose another output folder")
        jobs.append((sample, inputs, outputs))
    os.makedirs(out_dir, exist_ok=True)
    report = []
    for sample, inputs, outputs in jobs:
        temporary = [path + ".tmp" for path in outputs]
        try:
            counts = spread(inputs[0], inputs[1], temporary[0], temporary[1], every, offset, first)
            for source, target in zip(temporary, outputs):
                os.replace(source, target)
        except BaseException:
            for path in temporary:
                if os.path.exists(path):
                    os.remove(path)
            raise
        report += describe(sample, counts, every, offset, first)
    report.append(f"wrote {sum(len(outputs) for _, _, outputs in jobs)} files to {out_dir}")
    return report


def build_parser():
    parser = argparse.ArgumentParser(description="Take every Nth read pair of whole samples, so the subset spans the file.")
    parser.add_argument("fastq_dir", help="the folder with the whole samples' R1 and R2 files")
    parser.add_argument("out_dir", help="the folder for the subset; it must not be the FASTQ folder")
    parser.add_argument("--samples", nargs="+", required=True, help="the sample IDs to take, such as 97 102")
    parser.add_argument("--every", type=int, default=40, help="keep one pair in this many (default 40)")
    parser.add_argument("--offset", type=int, default=20, help="the number of the first pair to keep, from 0 (default 20)")
    parser.add_argument("--first", type=int, default=250000, help="the size of the usual subset, to compare the tiles with")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.every < 1 or not 0 <= args.offset < args.every:
        print(f"--every must be at least 1 and --offset from 0 to --every minus 1 (got {args.every} and {args.offset})",
              file=sys.stderr)
        return 1
    try:
        lines = make_subsets(args.fastq_dir, args.out_dir, args.samples, args.every, args.offset, args.first)
    except SpreadError as error:
        print(str(error), file=sys.stderr)
        return 1
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())