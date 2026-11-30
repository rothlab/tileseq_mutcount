"""Compare the manifest of a tileseq_demux run with the counts it must give (ticket 1.4, slice F).

    python check_acceptance.py MANIFEST --job 97=EXPECTED.tsv [--job 102=EXPECTED.tsv ...] [--folder]

EXPECTED.tsv has one line for each category: the category, a tab and the number of pairs, like the summary.tsv that
prototype_gene.py writes. A category left out counts as 0, and lines that start with # are ignored. Every count has to agree
exactly: the classifier and the bowtie2 flags are the prototype's, so a difference of even one pair is a bug to explain.

With --folder it also checks the folder the manifest is in: the run is marked complete, INCOMPLETE_RUN.txt is gone, no .tmp
file is left, and every file the manifest lists is there.

The exit code is 0 when everything agrees and 1 when anything does not. Standard library only, and it does not import
tileseq_demux, so that it is a check from outside.
"""
import argparse
import json
import os
import sys


def read_sections(path):
    """The sections of a manifest as {title: [rows]}, each row a list of cells; the first row holds the column names."""
    with open(path) as handle:
        blocks = handle.read().strip().split("\n\n")
    sections = {}
    for block in blocks:
        lines = block.splitlines()
        if lines[0].startswith("## "):
            sections[lines[0][3:]] = [line.split("\t") for line in lines[1:]]
    return sections


def manifest_counts(path):
    """({job: {category: pairs}}, {job: pairs in}) from a manifest."""
    sections = read_sections(path)
    counts = {}
    for job, category, pairs, _percent in sections["categories"][1:]:
        counts.setdefault(job, {})[category] = int(pairs)
    pairs_in = {row[0]: int(row[1]) for row in sections["jobs"][1:]}
    return counts, pairs_in


def read_expected(path):
    """{category: pairs} from a tab-separated file."""
    expected = {}
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line and not line.startswith("#"):
                category, pairs = line.split("\t")
                expected[category] = int(pairs)
    return expected


def compare(job, got, expected, pairs_in):
    """The report lines for one job and whether it agrees."""
    categories = sorted(set(got) | set(expected), key=lambda name: (not name.startswith("assigned:"), name))
    lines = [f"  {'category':<16} {'expected':>12} {'got':>12}"]
    agrees = pairs_in == sum(expected.values())
    for category in categories:
        want, have = expected.get(category, 0), got.get(category, 0)
        agrees = agrees and want == have
        note = "" if want == have else f"   <-- differs by {have - want:+,}"
        lines.append(f"  {category:<16} {want:>12,} {have:>12,}{note}")
    total = sum(expected.values())
    note = "" if pairs_in == total else f"   <-- differs by {pairs_in - total:+,}"
    lines.append(f"  {'pairs in':<16} {total:>12,} {pairs_in:>12,}{note}")
    return lines, agrees


def folder_problems(manifest_path):
    """What is wrong with the folder the manifest is in, as a list of lines."""
    folder = os.path.dirname(os.path.abspath(manifest_path))
    problems = []
    if os.path.exists(os.path.join(folder, "INCOMPLETE_RUN.txt")):
        problems.append("INCOMPLETE_RUN.txt is still there")
    problems += [f"{name} is a leftover temporary file" for name in sorted(os.listdir(folder)) if name.endswith(".tmp")]
    record_path = os.path.join(folder, "demux_logs", "demux_run.json")
    try:
        with open(record_path) as handle:
            status = json.load(handle).get("status")
    except (OSError, ValueError):
        status = None
    if status != "complete":
        problems.append(f"the run record says {status!r}, not 'complete'")
    for row in read_sections(manifest_path)["samples"][1:]:
        problems += [f"{name} is listed in the manifest but is not in the folder" for name in row[4:6]
                     if not os.path.isfile(os.path.join(folder, name))]
    return problems


def main(argv=None):
    parser = argparse.ArgumentParser(description="Compare a tileseq_demux manifest with expected counts.")
    parser.add_argument("manifest")
    parser.add_argument("--job", action="append", default=[], metavar="JOB=EXPECTED.tsv",
                        help="a job and the file of counts it must give; repeat for more jobs")
    parser.add_argument("--folder", action="store_true", help="also check the folder the manifest is in")
    args = parser.parse_args(argv)
    counts, pairs_in = manifest_counts(args.manifest)
    ok = True
    for assignment in args.job:
        job, _, path = assignment.partition("=")
        if job not in counts:
            print(f"job {job}: FAIL, it is not in the manifest (it has {sorted(counts)})")
            ok = False
            continue
        lines, agrees = compare(job, counts[job], read_expected(path), pairs_in[job])
        print(f"job {job}: {'PASS' if agrees else 'FAIL'}")
        print("\n".join(lines))
        ok = ok and agrees
    not_compared = sorted(set(counts) - {assignment.partition('=')[0] for assignment in args.job})
    if not_compared:
        print(f"not compared: {', '.join(not_compared)}")
    if args.folder:
        problems = folder_problems(args.manifest)
        print("folder: " + ("PASS" if not problems else "FAIL"))
        print("\n".join(f"  - {problem}" for problem in problems))
        ok = ok and not problems
    print("ACCEPTED" if ok else "NOT ACCEPTED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())