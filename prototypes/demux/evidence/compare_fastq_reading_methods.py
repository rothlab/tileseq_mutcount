#!/usr/bin/env python3
"""Compare plain 4-line FASTQ reading with Biopython on the first N records of one gzipped FASTQ file.

Usage: python compare_fastq_reading_methods.py FILE.fastq.gz 200000 [REPEATS]

It times each way of reading REPEATS times (default 3), taking turns so a busy node affects every method alike, and
reports the best wall time, the best CPU time and the worst wall time. CPU time is much less affected by other jobs
on a shared node. It then writes the records back out through Biopython and reports whether the text is identical to
the original. Nothing is written to disk.
"""
import gzip
import io
import sys
import time

from Bio import SeqIO
from Bio.SeqIO.QualityIO import FastqGeneralIterator

path, n = sys.argv[1], int(sys.argv[2])
repeats = int(sys.argv[3]) if len(sys.argv) > 3 else 3


def plain_lines():
    """Four readline calls per record, in bytes. The text is kept exactly as it was."""
    records = []
    with gzip.open(path, "rb") as fh:
        for _ in range(n):
            lines = [fh.readline() for _ in range(4)]
            if not lines[0]:
                break
            records.append(b"".join(lines))
    return b"".join(records)


def seqio_parse_only():
    with gzip.open(path, "rt") as fh:
        return sum(1 for _ in zip(range(n), SeqIO.parse(fh, "fastq")))


def general_iterator_parse_only():
    with gzip.open(path, "rt") as fh:
        return sum(1 for _ in zip(range(n), FastqGeneralIterator(fh)))


def seqio_round_trip():
    out = io.StringIO()
    with gzip.open(path, "rt") as fh:
        SeqIO.write((record for _, record in zip(range(n), SeqIO.parse(fh, "fastq"))), out, "fastq")
    return out.getvalue().encode()


def general_iterator_round_trip():
    out = []
    with gzip.open(path, "rt") as fh:
        for _, (title, seq, qual) in zip(range(n), FastqGeneralIterator(fh)):
            out.append(f"@{title}\n{seq}\n+\n{qual}\n")
    return "".join(out).encode()


def report(label, original, rewritten):
    if rewritten == original:
        print(f"{label:38s} identical to the original")
        return
    a, b = original.split(b"\n"), rewritten.split(b"\n")
    where = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
    print(f"{label:38s} DIFFERENT, first at line {where + 1} (record {where // 4 + 1})")
    print("     original :", a[where][:100] if where < len(a) else b"(ended)")
    print("     rewritten:", b[where][:100] if where < len(b) else b"(ended)")


methods = [("plain 4-line reading, bytes", plain_lines),
           ("SeqIO.parse, parsing only", seqio_parse_only),
           ("FastqGeneralIterator, parsing only", general_iterator_parse_only),
           ("SeqIO round trip", seqio_round_trip),
           ("FastqGeneralIterator round trip", general_iterator_round_trip)]
wall = {label: [] for label, _ in methods}
cpu = {label: [] for label, _ in methods}
results = {}
for _ in range(repeats):
    for label, function in methods:
        wall_start, cpu_start = time.time(), time.process_time()
        results[label] = function()
        wall[label].append(time.time() - wall_start)
        cpu[label].append(time.process_time() - cpu_start)

print(f"first {n} records of {path}, {repeats} repeats\n")
print(f"{'':38s} {'best wall':>10s} {'best CPU':>10s} {'worst wall':>11s}")
for label, _ in methods:
    print(f"{label:38s} {min(wall[label]):9.1f}s {min(cpu[label]):9.1f}s {max(wall[label]):10.1f}s")
print()
original = results["plain 4-line reading, bytes"]
report("SeqIO.parse then SeqIO.write", original, results["SeqIO round trip"])
report("FastqGeneralIterator, text rebuilt", original, results["FastqGeneralIterator round trip"])
