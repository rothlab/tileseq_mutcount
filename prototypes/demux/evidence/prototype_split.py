#!/usr/bin/env python3
"""Prototype for ticket 1.2: stream bowtie2 -> read-ID sets -> lockstep split, then compare
with the baseline. Not production code."""
import argparse
import csv
import glob
import gzip
import os
import re
import resource
import subprocess
import sys
import time
from collections import Counter
from contextlib import ExitStack
from itertools import takewhile, zip_longest

MATE_FLAG = {1: "--norc", 2: "--nofw"}     # R1 forward strand only, R2 reverse only (as the prototype)
BOWTIE = ["bowtie2", "--no-head", "--no-sq", "--no-unal", "--local", "--rdg", "12,1", "--rfg", "12,1"]
CIGAR = re.compile(rb"(\d+)([MIDNSHP=X])")
TOTAL = re.compile(r"(\d+) reads; of these:")


def read_sheet(path):
    """Template sequence, CDS start and {tile: (start_aa, end_aa)} from the parameter sheet CSV."""
    with open(path, newline="") as fh:
        rows = [[c.strip().strip('"') for c in r] for r in csv.reader(fh)]

    def one(label):
        hits = [r for r in rows if r and r[0] == label]
        if len(hits) != 1:
            sys.exit("expected exactly one %r row in %s, found %d" % (label, path, len(hits)))
        return hits[0]

    table = takewhile(lambda r: r and r[0], rows[rows.index(one("Tile Number")) + 1:])
    tiles = {r[0]: (int(r[1]), int(r[2])) for r in table}
    return one("Sequence:")[1].upper(), int(one("CDS start:")[1]), tiles


def tile_seq(seq, cds_start, start_aa, end_aa):
    """Template from the CDS start, cut by amino-acid coordinates (the prototype's tile reference)."""
    return seq[cds_start - 1:][(start_aa - 1) * 3: end_aa * 3]


def build_index(name, seq, ref_dir):
    fasta = os.path.join(ref_dir, name + ".fasta")
    with open(fasta, "w") as fh:
        fh.write(">%s\n%s\n" % (name, seq))
    prefix = os.path.join(ref_dir, name)
    subprocess.run(["bowtie2-build", "--quiet", "-f", fasta, prefix], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return prefix


def parse_alignment(line):
    """One SAM line -> (read_id, identity, reference_span).
    Identity is over the aligned (M) bases, as in the prototype: (M - mismatches) / M,
    with mismatches = NM - I - D. Relies on --no-unal (every line has a CIGAR and an NM tag)."""
    f = line.split(b"\t")
    ops = Counter()
    for n, op in CIGAR.findall(f[5]):
        ops[op] += int(n)
    nm = int({t[:2]: t[5:] for t in f[11:]}[b"NM"])
    mismatches = nm - ops[b"I"] - ops[b"D"]
    return f[0], (ops[b"M"] - mismatches) / max(ops[b"M"], 1), ops[b"M"] + ops[b"D"]


def passing_ids(lines, min_identity, min_span):
    """IDs of reads whose alignment meets the identity and reference-span thresholds."""
    return {rid for rid, identity, span in map(parse_alignment, lines)
            if identity >= min_identity and span >= min_span}


def align(index, fastq, mate, threads, thresholds, log_path):
    """Stream bowtie2 for one mate. Returns (passing read IDs, read total bowtie2 reports).
    stderr goes to a log file and is never mixed into the SAM stream."""
    cmd = BOWTIE + [MATE_FLAG[mate], "-p", str(threads), "-x", index, "-U", os.path.abspath(fastq)]
    with open(log_path, "w") as log, subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log) as proc:
        ids = passing_ids(proc.stdout, *thresholds)
    if proc.returncode:
        raise RuntimeError("bowtie2 exited %d, see %s" % (proc.returncode, log_path))
    with open(log_path) as fh:
        return ids, int(TOTAL.search(fh.read()).group(1))


def records(path):
    """Yield raw FASTQ records as [header, sequence, plus, quality] byte lines."""
    with gzip.open(path, "rb") as fh:
        while True:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                return
            if not rec[3]:
                raise ValueError("truncated FASTQ record in %s" % path)
            yield rec


def read_id(rec):
    return rec[0][1:].split(None, 1)[0]


def split_pairs(r1, r2, assign, outs):
    """One lockstep pass over R1/R2. Each pair goes to every tile whose ID set contains it.
    Returns (pairs written per tile, Counter of how many tiles each pair matched)."""
    written, tiles_hit = Counter(), Counter()
    for a, b in zip_longest(records(r1), records(r2)):
        if a is None or b is None:
            raise ValueError("R1 and R2 contain different numbers of reads")
        rid = read_id(a)
        if rid != read_id(b):
            raise ValueError("R1/R2 read IDs differ at read %d: %r vs %r"
                             % (sum(tiles_hit.values()) + 1, rid, read_id(b)))
        hits = [tile for tile, ids in assign.items() if rid in ids]
        tiles_hit[len(hits)] += 1
        for tile in hits:
            outs[tile][0].write(b"".join(a))
            outs[tile][1].write(b"".join(b))
            written[tile] += 1
    short = {t: (written[t], len(ids)) for t, ids in assign.items() if written[t] != len(ids)}
    if short:
        raise ValueError("written vs assigned pairs differ %s (duplicate IDs, or IDs missing from the FASTQ)" % short)
    return written, tiles_hit


def open_outputs(stack, out_dir, plan):
    """{tile: [R1 handle, R2 handle]}, closed when the ExitStack exits."""
    def path(logical, mate):
        return os.path.join(out_dir, "%s_S%s_R%d_001.fastq.gz" % (logical, logical, mate))
    return {tile: [stack.enter_context(gzip.open(path(logical, m), "wb", compresslevel=6)) for m in (1, 2)]
            for tile, logical in plan.items()}


def find_fastq(folder, physical, mate):
    hits = glob.glob(os.path.join(folder, "%s_*_R%d_*.fastq.gz" % (physical, mate)))
    if len(hits) != 1:
        sys.exit("expected one R%d file for %s in %s, found %s" % (mate, physical, folder, hits))
    return hits[0]


def compare_with_baseline(baseline_dir, assign, plan):
    for tile, logical in plan.items():
        with open(os.path.join(baseline_dir, "%s.ids" % logical), "rb") as fh:
            base = {line.rstrip(b"\r\n")[1:] for line in fh}      # baseline lines carry the leading "@"
        new = assign[tile]
        print("tile %s -> %s: new %d, baseline %d, only-new %d, only-baseline %d  %s"
              % (tile, logical, len(new), len(base), len(new - base), len(base - new),
                 "IDENTICAL" if new == base else "DIFFERS"))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--fastq-dir", required=True)
    ap.add_argument("--physical", required=True)
    ap.add_argument("--tile", action="append", required=True, metavar="TILE:LOGICAL")
    ap.add_argument("--baseline-dir")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--min-identity", type=float, default=0.8)
    ap.add_argument("--min-aligned-frac", type=float, default=0.0)
    a = ap.parse_args()
    start = time.time()

    plan = dict(t.split(":") for t in a.tile)                     # {tile: logical sample ID}
    seq, cds_start, sheet_tiles = read_sheet(a.sheet)
    unknown = sorted(set(plan) - set(sheet_tiles))
    if unknown:
        sys.exit("tiles not in sheet: %s (sheet has %s)" % (unknown, sorted(sheet_tiles, key=int)))
    fastq = {m: find_fastq(a.fastq_dir, a.physical, m) for m in (1, 2)}

    ref_dir, log_dir, out_dir = (os.path.join(a.out, d) for d in ("ref", "logs", "tile_fastqs"))
    for d in (ref_dir, log_dir, out_dir):
        os.makedirs(d, exist_ok=True)

    assign, totals = {}, []
    for tile in plan:
        tseq = tile_seq(seq, cds_start, *sheet_tiles[tile])
        index = build_index("tile_%s" % tile, tseq, ref_dir)
        thresholds = (a.min_identity, a.min_aligned_frac * len(tseq))
        t0 = time.time()
        res = {m: align(index, fastq[m], m, a.threads, thresholds,
                        os.path.join(log_dir, "tile%s_R%d.log" % (tile, m))) for m in (1, 2)}
        assign[tile] = res[1][0] & res[2][0]          # pair passes only if both mates pass
        totals += [res[m][1] for m in (1, 2)]
        print("tile %s (%d nt): R1 pass %d, R2 pass %d, pairs %d, %.0fs"
              % (tile, len(tseq), len(res[1][0]), len(res[2][0]), len(assign[tile]), time.time() - t0))

    t0 = time.time()
    with ExitStack() as stack:
        written, tiles_hit = split_pairs(fastq[1], fastq[2], assign, open_outputs(stack, out_dir, plan))
    n = sum(tiles_hit.values())
    print("split pass: %.0fs; reads in %d; pairs by number of tiles matched %s; written %s"
          % (time.time() - t0, n, dict(sorted(tiles_hit.items())), dict(written)))
    if any(t != n for t in totals):
        print("WARNING: bowtie2 read totals %s differ from the lockstep count %d" % (totals, n))

    if a.baseline_dir:
        compare_with_baseline(a.baseline_dir, assign, plan)
    
    own, kids = (resource.getrusage(w) for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN))
    print("peak RSS: python %.0f MB, largest child (bowtie2) %.0f MB"
          % (own.ru_maxrss / 1024.0, kids.ru_maxrss / 1024.0))
    print("CPU seconds: python %.0f, bowtie2 %.0f; wall %.0f"
          % (own.ru_utime + own.ru_stime, kids.ru_utime + kids.ru_stime, time.time() - start))

if __name__ == "__main__":
    main()
