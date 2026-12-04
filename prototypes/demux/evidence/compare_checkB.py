#!/usr/bin/env python3
"""Check B: compare tileseq_mut's counts for the tile-based and the whole-gene version of sample 97 (tile 1).
usage: python compare_checkB.py checkB_out_tile checkB_out_gene [sample tile_start tile_end]
       defaults to sample 97, tile 1 (CDS 4 to 39); tile 12 is: 193 1117 1188
A read pair is counted at every tile position touched by a variant in its HGVS string: substitutions (c.32A>G),
deletions (c.9del), delins (c.34_36delinsGAA), insertions (flanking positions) and multi-variant strings (c.[4_6delinsTCA;9del])."""
import csv
import glob
import os
import re
import sys
from collections import Counter

KEYS = ["Raw read depth", "Final read-depth", "Number of read pairs did not map to gene", "Number of reads outside of the tile",
        "Number of read pairs without mutations", "Total read pairs with mutations"]
POS = re.compile(r"(\d+)(?:_(\d+))?(.*)$")


def touched(hgvs):
    """CDS positions touched by one HGVS string."""
    s = hgvs.strip()
    s = s[2:] if s.startswith("c.") else s
    out = set()
    for part in s.strip("[]").split(";"):
        m = POS.match(part.strip())
        if not m:
            continue
        start = int(m.group(1)); end = int(m.group(2) or start); rest = m.group(3)
        out |= {start, end} if rest.startswith("ins") else set(range(start, end + 1))
    return out


def load(outdir, sample):
    hits = glob.glob(os.path.join(outdir, "*", "*_mut_count", "counts_sample_%s.csv" % sample))
    if len(hits) != 1:
        sys.exit("expected one counts_sample_%s.csv under %s, found %s" % (sample, outdir, hits))
    header, rows = {}, []
    with open(hits[0]) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("#"):
                k, _, v = line[1:].partition(":")
                header[k.strip()] = v.strip()
            elif line.strip():
                rows.append(next(csv.reader([line])))
    if rows and rows[0][0].strip().lower() == "hgvs":
        rows = rows[1:]
    by_pos, total = Counter(), 0
    for r in rows:
        cnt = int(float(r[1]))
        total += cnt
        for pos in touched(r[0]):
            by_pos[pos] += cnt
    return hits[0], header, by_pos, total, rows


if __name__ == "__main__":
    sample = sys.argv[3] if len(sys.argv) > 3 else "97"
    lo, hi = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (4, 39)
    n = hi - lo + 1
    p_t, h_t, pos_t, tot_t, rows_t = load(sys.argv[1], sample)
    p_g, h_g, pos_g, tot_g, rows_g = load(sys.argv[2], sample)
    print("tile-based :", p_t, "(%d variant rows)" % len(rows_t))
    print("whole-gene :", p_g, "(%d variant rows)" % len(rows_g))
    print("\nheader lines of counts_sample_%s.csv" % sample)
    for k in KEYS:
        print("  %-45s %12s %12s" % (k, h_t.get(k, "-"), h_g.get(k, "-")))
    print("  %-45s %12d %12d" % ("sum of the counts in the table", tot_t, tot_g))
    ratio = lambda a, b: ("%.2f" % (float(b) / a)) if a else ("inf" if b else "-")
    print("\nread pairs with a variant touching each tile position (CDS %d to %d, %d positions)" % (lo, hi, n))
    width = 1 if n <= 40 else 6                                  # one row per position for a short tile, blocks of 6 otherwise
    print("  tile pos      CDS pos  tile-based  whole-gene   ratio")
    for a0 in range(1, n + 1, width):
        a1 = min(a0 + width - 1, n)
        t = sum(pos_t[lo + p - 1] for p in range(a0, a1 + 1)); g = sum(pos_g[lo + p - 1] for p in range(a0, a1 + 1))
        print("  %4d-%-4d %6d-%-6d %11d %11d %7s" % (a0, a1, lo + a0 - 1, lo + a1 - 1, t, g, ratio(t, g)))
    spans = {"1-8": (1, 8), "9-28": (9, 28), "29-36": (29, 36)} if n == 36 else {"first third": (1, n // 3), "middle third": (n // 3 + 1, 2 * (n // 3)), "last third": (2 * (n // 3) + 1, n)}
    print("\ntotals by span of the tile")
    for k, (a0, a1) in spans.items():
        t = sum(pos_t[lo + p - 1] for p in range(a0, a1 + 1)); g = sum(pos_g[lo + p - 1] for p in range(a0, a1 + 1))
        print("  positions %-12s tile-based %8d  whole-gene %8d  ratio %s" % (k, t, g, ratio(t, g)))
