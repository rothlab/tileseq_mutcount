"""
repair_fastq_pairs.py

Fixes "Read pair IDs did not map, please check fastq files" errors coming out
of a completed demultiplex.py run, WITHOUT re-running bowtie2.

Cause: demultiplex.py's old write_tile_fastq() filtered R1 and R2 in two fully
independent passes. If a read id was duplicated within one mate file (or
missing from one mate file for any reason), the two output fastqs could end
up with different read counts / orders, which breaks positional R1/R2 pairing
for downstream tools like TileSeqMut.

This script re-syncs already-written R1/R2 tile_fastqs pairs in place: it
loads both mates, keeps only ids present in BOTH, and rewrites both files
(after backing up the originals with a .orig suffix) so they are guaranteed
to contain the same ids, in the same order.

Usage:
    # Fix every R1/R2 pair in a directory of demultiplexed tile fastqs
    python repair_fastq_pairs.py --dir tile_fastqs

    # Fix just one sample
    python repair_fastq_pairs.py --r1 tile_fastqs/211_S211_R1_001.fastq.gz \
                                  --r2 tile_fastqs/211_S211_R2_001.fastq.gz

    # Preview what would change without writing anything
    python repair_fastq_pairs.py --dir tile_fastqs --dry-run
"""
import argparse
import gzip
import os
import re
import shutil
import sys

# No Biopython dependency -- plain FASTQ records are just 4 lines each, so we
# parse them by hand with the standard library. Keeps this script runnable
# in any environment, even ones where Bio isn't installed.

FASTQ_EXTS = (".fastq", ".fastq.gz", ".fq", ".fq.gz")


def open_fastq(path, mode="rt"):
    """Open a fastq file for reading or writing, auto-detecting gzip by
    content (magic bytes) rather than trusting the filename. demultiplex.py's
    original write_tile_fastq() always used plain open() regardless of the
    output filename's extension, so some *.fastq.gz files in the wild are
    actually plain text -- sniffing avoids crashing on those."""
    if "r" in mode:
        with open(path, "rb") as f:
            magic = f.read(2)
        if magic == b"\x1f\x8b":
            return gzip.open(path, mode)
        return open(path, mode)
    else:
        # writing: honor the extension so the output file's format actually
        # matches its name (fixes the mismatch described above going forward)
        if path.endswith(".gz"):
            return gzip.open(path, mode)
        return open(path, mode)


def verify_gzip_output(path):
    """Safety net: confirm a file we just wrote as '<name>.gz' is actually
    gzip-compressed (checks the real magic bytes, not just the name). Raises
    if not, so a mislabeled/plain-text output can never slip through
    silently."""
    if not path.endswith(".gz"):
        return
    with open(path, "rb") as f:
        magic = f.read(2)
    if magic != b"\x1f\x8b":
        raise RuntimeError(
            f"INTERNAL ERROR: wrote '{path}' but it is not actually gzip-compressed "
            f"(got magic bytes {magic!r}). Refusing to continue with a mislabeled output."
        )


def parse_fastq(handle):
    """Yields (read_id, record_text) tuples. record_text is the raw 4-line
    block (already newline-terminated) so it can be written back out as-is."""
    while True:
        header = handle.readline()
        if not header:
            return
        seq = handle.readline()
        plus = handle.readline()
        qual = handle.readline()
        if not (seq and plus and qual):
            raise ValueError("Truncated FASTQ record encountered")
        if not header.startswith("@"):
            raise ValueError(f"Expected '@' header line, got: {header!r}")
        # read id is the first whitespace-delimited token after '@'
        read_id = header[1:].split()[0].rstrip("\n")
        record_text = header + seq + plus + qual
        yield read_id, record_text


def load(path):
    recs = {}
    order = []
    n_dups = 0
    with open_fastq(path) as handle:
        for read_id, record_text in parse_fastq(handle):
            if read_id in recs:
                n_dups += 1
            else:
                order.append(read_id)
            recs[read_id] = record_text  # last occurrence wins
    return recs, order, n_dups


def repair_pair(r1_path, r2_path, dry_run=False):
    print(f"\n{r1_path}\n{r2_path}")

    r1_recs, r1_order, r1_dups = load(r1_path)
    r2_recs, r2_order, r2_dups = load(r2_path)

    print(f"  R1: {len(r1_order)} unique reads ({r1_dups} duplicate id(s) found)")
    print(f"  R2: {len(r2_order)} unique reads ({r2_dups} duplicate id(s) found)")

    common = [rid for rid in r1_order if rid in r2_recs]
    r1_only = len(r1_order) - len(common)
    r2_only = len(r2_order) - len(common)

    print(f"  Shared read pairs: {len(common)}")
    if r1_only:
        print(f"  [DROP] {r1_only} read(s) only in R1 (no mate in R2)")
    if r2_only:
        print(f"  [DROP] {r2_only} read(s) only in R2 (no mate in R1)")

    if len(common) == len(r1_order) == len(r2_order) and r1_dups == 0 and r2_dups == 0:
        print("  Already in sync -- nothing to do.")
        return

    if dry_run:
        print("  (dry run - not writing changes)")
        return

    for path in (r1_path, r2_path):
        backup = path + ".orig"
        if not os.path.exists(backup):
            shutil.copy2(path, backup)
            print(f"  backed up original to {backup}")

    with open_fastq(r1_path, "wt") as out1, open_fastq(r2_path, "wt") as out2:
        for rid in common:
            out1.write(r1_recs[rid])
            out2.write(r2_recs[rid])

    verify_gzip_output(r1_path)
    verify_gzip_output(r2_path)

    print(f"  Rewrote both files with {len(common)} synced read pairs.")


def find_pairs(directory):
    files = [f for f in os.listdir(directory) if f.endswith(FASTQ_EXTS)]
    r1_files = [f for f in files if "_R1" in f]
    pairs = []
    for r1_file in r1_files:
        r2_file = r1_file.replace("_R1", "_R2")
        if r2_file in files:
            pairs.append((os.path.join(directory, r1_file), os.path.join(directory, r2_file)))
        else:
            print(f"  [SKIP] no R2 match found for {r1_file}")
    return pairs


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dir", help="Directory of demultiplexed tile fastqs to repair (all R1/R2 pairs)")
    ap.add_argument("--r1", help="Single R1 fastq(.gz) path")
    ap.add_argument("--r2", help="Single R2 fastq(.gz) path (its mate)")
    ap.add_argument("--dry-run", action="store_true", help="Report what would change without writing")
    args = ap.parse_args()

    if args.dir:
        pairs = find_pairs(args.dir)
        if not pairs:
            print(f"No R1/R2 pairs found in {args.dir}")
            sys.exit(1)
        for r1_path, r2_path in pairs:
            repair_pair(r1_path, r2_path, dry_run=args.dry_run)
    elif args.r1 and args.r2:
        repair_pair(args.r1, args.r2, dry_run=args.dry_run)
    else:
        ap.error("Provide either --dir, or both --r1 and --r2")


if __name__ == "__main__":
    main()
