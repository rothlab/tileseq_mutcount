#!/usr/bin/env python3
"""Check B: make a one-condition QC-style parameter sheet from AAT.csv (samples 97 = tile 1, 193 = tile 12).
usage: python make_checkB_sheet.py AAT.csv checkB_tile.csv checkB_gene.csv
Two identical copies are written because tileseq_mut writes its JSON beside the sheet, so two runs can't share one."""
import csv
import sys

if len(sys.argv) < 3:
    sys.exit(__doc__)
src, outs = sys.argv[1], sys.argv[2:]
with open(src, newline="") as fh:
    rows = [r + [""] * (5 - len(r)) if r else [""] * 5 for r in csv.reader(fh)]   # an empty line becomes a row of empty cells


def find(label):
    hits = [i for i, r in enumerate(rows) if r[0].strip() == label]
    if len(hits) != 1:
        sys.exit("expected exactly one %r row in %s, found %d" % (label, src, len(hits)))
    return hits[0]


def block_end(i):
    """Index of the first row after row i whose first cell is empty (where csv2json ends a table)."""
    j = i + 1
    while j < len(rows) and rows[j][0].strip() != "":
        j += 1
    return j


rows[find("Condition IDs:")] = ["Condition IDs:", "QC", "", "", ""]
rows[find("Number of Replicates:")] = ["Number of Replicates:", "1", "", "", ""]
rows[find("Number of time points:")] = ["Number of time points:", "1", "", "", ""]
i = find("Condition 1")
del rows[i + 1:block_end(i)]                                    # no relationships: a QC run
i = find("Sample ID")
rows[i + 1:block_end(i)] = [["97", "1", "QC", "1", "1"], ["193", "12", "QC", "1", "1"]]

t = find("Tile Number")
tiles = {r[0].strip() for r in rows[t + 1:block_end(t)]}
if not {"1", "12"} <= tiles:
    sys.exit("tiles 1 and 12 must be in the tile table, found %s" % sorted(tiles))
for out in outs:
    with open(out, "w", newline="") as fh:
        csv.writer(fh, lineterminator="\n").writerows(rows)
    print("wrote", out)
for label in ("Condition IDs:", "Number of Replicates:", "Number of time points:", "Condition 1", "Sample ID"):
    i = find(label)
    print("  " + ",".join(rows[i]))
    for r in rows[i + 1:block_end(i)] if label in ("Condition 1", "Sample ID") else []:
        print("  " + ",".join(r))
