r"""Checks the off-tile files of a finished tileseq_demux run against the raw FASTQ files and the tile files (ticket 1.8).

    python check_off_tile.py --output OUTPUT_FOLDER --raw RAW_FOLDER [--jobs ID [ID ...]]

It trusts nothing but the files and the manifest. For every job that wrote off-tile files it checks that:

  1. the R1 and the R2 file list the same read IDs in the same order, and as many pairs as the manifest says (the `pairs` of
     `## off_tile_files`, which must also be the pairs of the job that go to no tile in `## categories`: `off_tile`,
     `r1_unmapped`, `r2_unmapped`, `both_unmapped`, and `ambiguous` when the run dropped them);
  2. no pair of them is in a tile file of the same job: a pair is in the tile files or in the off-tile files, never in both;
  3. every record is byte for byte the record of the raw files, and the pairs follow each other in the order of the raw
     files.

A job with no off-tile pair has two empty files, and is checked for that. The raw files are read once for each job that has
off-tile pairs, so a whole sample takes about as long as it takes to read it. A run made with --no-off-tile has nothing to
check.

--jobs
------

A job is what tileseq_demux calls one index group: the samples that share an index, and the two raw files that hold
their reads. Its ID is the ID of the sample that holds the raw files (job 97 reads 97_S97_R1_001.fastq.gz), the `job`
column of the manifest. It is not a Slurm job: one Slurm job can check many of these.

  --jobs 97 98 102   checks only these jobs. Without --jobs, every job that wrote off-tile files is checked.

The IDs are looked up in the manifest before anything is read: an ID that is not there stops the command at once and
names the jobs that are. The jobs are checked in the order of the manifest, and an ID given twice is checked once. The
checks of a job are the same whether it is selected or not.

Each job is reported as soon as it has been checked ("job 97: 133,611 off-tile pairs: PASS", with its problems below
it), so a run that is cut off, by a time limit for example, keeps what it has already reported. The last line says
PASS or FAIL for the jobs that were checked; with --jobs it also says how many jobs the run has, because a PASS for
some jobs says nothing about the others.

Running in pieces. Nothing is written, so several copies can run at the same time. The IDs are in the manifest:

  awk -F'\t' '/^## off_tile_files/ {f = 1; h = 0; next} /^## / {f = 0}
      f && NF {if (!h) {for (i = 1; i <= NF; i++) if ($i == "job") c = i; h = 1}
               else print $c}' OUTPUT/demux_manifest.tsv > jobs.txt
  xargs -n 12 < jobs.txt > pieces.txt          # one line of 12 job IDs for each piece
  sbatch --array=1-$(wc -l < pieces.txt)%4 -c 2 --mem=4G -t 02:00:00 -o check_%A_%a.out \
    --wrap='python check_off_tile.py --output OUTPUT --raw RAW --jobs $(sed -n "${SLURM_ARRAY_TASK_ID}p" pieces.txt)'

To be sure that every job was checked once, count the passing lines: grep -h "^job .*PASS" check_*.out | wc -l must
equal the number of lines of jobs.txt. A job takes a few minutes, mostly to read its raw files (a rough estimate: time
two or three jobs with --jobs before choosing the size of the pieces). It needs under 1 GB.

Exit codes: 0 every selected job passed, 1 a problem was found, or the folders or a job ID cannot be used, with the
reasons printed. Python standard library only.
"""
import argparse
import gzip
import json
import os
import sys


SHOWN = 5       # how many differing pairs are named; the rest are counted
LISTED = 12     # how many job IDs an error about an unknown job names
NO_TILE_CATEGORIES = ("off_tile", "r1_unmapped", "r2_unmapped", "both_unmapped")      # always go to the off-tile files


class CheckError(Exception):
    """The folders cannot be checked. The message says why."""


def manifest_table(text, title):
    """The rows of the `## title` table of a manifest, each a dict from column name to cell; none if it is not there."""
    lines = text.splitlines()
    if f"## {title}" not in lines:
        return []
    rows, header = [], None
    for line in lines[lines.index(f"## {title}") + 1:]:
        if line.startswith("## "):
            break
        if not line.strip():
            continue
        if header is None:
            header = line.split("\t")
        else:
            rows.append(dict(zip(header, line.split("\t"))))
    return rows


def read_records(path):
    """Yield (read ID, the four lines as bytes) for every record of a gzipped FASTQ file."""
    try:
        with gzip.open(path, "rb") as handle:
            while True:
                lines = [handle.readline() for _ in range(4)]
                if not lines[0]:
                    return
                if not lines[3]:
                    raise CheckError(f"{path}: a record is cut off")
                yield lines[0][1:].split(None, 1)[0], b"".join(lines)
    except (EOFError, OSError) as error:
        raise CheckError(f"{path}: cannot be read ({error})") from error


def load(output):
    """(manifest tables, raw pairs of the plan) of the output folder."""
    manifest = os.path.join(output, "demux_manifest.tsv")
    plan = os.path.join(output, "demux_logs", "output_plan.json")
    try:
        with open(manifest, encoding="utf-8") as handle:
            text = handle.read()
        with open(plan, encoding="utf-8") as handle:
            raw_pairs = json.load(handle)["raw_pairs"]
    except (OSError, ValueError, KeyError) as error:
        raise CheckError(f"{output} is not a finished tileseq_demux run ({error})") from error
    tables = {title: manifest_table(text, title) for title in ("samples", "categories", "off_tile_files")}
    tables["ambiguous_dropped"] = any(line.startswith("# ambiguous pairs: dropped") for line in text.splitlines()[:40])
    return tables, raw_pairs


def check_job(job, row, tables, raw_pair, output, raw):
    """(number of off-tile pairs, problems) for one job."""
    problems = []
    names = (row["r1_file"], row["r2_file"])
    first = list(read_records(os.path.join(output, names[0])))
    second = list(read_records(os.path.join(output, names[1])))
    expected = int(row["pairs"])
    counts = {each["category"]: int(each["pairs"]) for each in tables["categories"] if each["job"] == job}
    category = None
    if counts:
        category = sum(counts.get(name, 0) for name in NO_TILE_CATEGORIES)
        if tables["ambiguous_dropped"]:
            category += counts.get("ambiguous", 0)
    if category is not None and category != expected:
        problems.append(f"job {job}: the manifest lists {expected} pairs in `off_tile_files`, "
                        f"but {category} pairs that go to no tile in `categories`")
    for name, records in zip(names, (first, second)):
        if len(records) != expected:
            problems.append(f"job {job}: {name} holds {len(records)} pairs, the manifest says {expected}")
    if [read_id for read_id, _ in first] != [read_id for read_id, _ in second]:
        problems.append(f"job {job}: {names[0]} and {names[1]} do not list the same read IDs in the same order")
        return len(first), problems
    problems += _in_a_tile_file(job, {read_id for read_id, _ in first}, tables, output)
    if first:
        problems += _against_raw(job, first, second, [os.path.join(raw, name) for name in raw_pair])
    return len(first), problems


def _in_a_tile_file(job, off_tile_ids, tables, output):
    """Problems for off-tile pairs that are also in an R1 tile file of the job."""
    problems = []
    for row in tables["samples"]:
        if row["job"] != job:
            continue
        shared = sum(1 for read_id, _ in read_records(os.path.join(output, row["r1_file"])) if read_id in off_tile_ids)
        if shared:
            problems.append(f"job {job}: {shared} off-tile pairs are also in {row['r1_file']}")
    return problems


def _against_raw(job, first, second, raw_paths):
    """Problems for off-tile pairs that are listed twice, that are not in the raw files, that differ from the raw record
    or that are not in the order of the raw files. Each pair is looked up on its own, so a bad pair does not hide the others."""
    wanted = {read_id for read_id, _ in first}
    found = {}                      # read ID -> (position in the raw files, raw R1 record, raw R2 record)
    for position, ((read_id, raw_first), (_, raw_second)) in enumerate(zip(read_records(raw_paths[0]),
                                                                          read_records(raw_paths[1]))):
        if read_id in wanted and read_id not in found:
            found[read_id] = (position, raw_first, raw_second)
            if len(found) == len(wanted):
                break
    problems = []
    if len(wanted) != len(first):
        problems.append(f"job {job}: {len(first) - len(wanted)} off-tile pairs are listed more than once")
    if len(found) != len(wanted):
        problems.append(f"job {job}: {len(wanted) - len(found)} off-tile pairs are not in the raw files")
    differing = [read_id for (read_id, record_first), (_, record_second) in zip(first, second)
                 if read_id in found and (found[read_id][1], found[read_id][2]) != (record_first, record_second)]
    for read_id in differing[:SHOWN]:
        problems.append(f"job {job}: the off-tile pair {read_id.decode(errors='replace')} differs from the raw record")
    if len(differing) > SHOWN:
        problems.append(f"job {job}: and {len(differing) - SHOWN} more off-tile pairs differ from the raw records")
    positions = [found[read_id][0] for read_id, _ in first if read_id in found]
    if positions != sorted(positions):
        problems.append(f"job {job}: the off-tile pairs are not in the order of the raw files")
    return problems


def select_jobs(rows, wanted, output):
    """The rows of `## off_tile_files` to check: all of them, or those of the jobs in `wanted`, in the order of the manifest.
    A job that is not in the table is an error, said before anything is read."""
    if wanted is None:
        return rows
    known = [row["job"] for row in rows]
    unknown = [job for job in dict.fromkeys(wanted) if job not in known]
    if unknown:
        listed = ", ".join(known[:LISTED]) + (f" and {len(known) - LISTED} more" if len(known) > LISTED else "")
        raise CheckError(f"job {', '.join(unknown)} is not in the manifest of {output}; "
                         f"the jobs with off-tile files are {listed}")
    chosen = set(wanted)
    return [row for row in rows if row["job"] in chosen]


def run(output, raw, jobs=None, report=None):
    """(lines to print, number of problems, number of jobs checked). `jobs` limits the check to those jobs, and `report` is
    called with each line as soon as it is known."""
    lines = []

    def say(text):
        lines.append(text)
        if report:
            report(text)
    tables, raw_pairs = load(output)
    if not tables["off_tile_files"]:
        if jobs:
            raise CheckError(f"this run wrote no off-tile files, so there is no job {', '.join(jobs)} to check")
        say("this run wrote no off-tile files (it was made with --no-off-tile), so there is nothing to check")
        return lines, 0, 0
    rows = select_jobs(tables["off_tile_files"], jobs, output)
    total_problems = 0
    for row in rows:
        job = row["job"]
        pairs, problems = check_job(job, row, tables, raw_pairs[job], output, raw)
        total_problems += len(problems)
        say(f"job {job}: {pairs:,} off-tile pairs: " + ("PASS" if not problems else f"{len(problems)} problem(s)"))
        for problem in problems:
            say(f"  - {problem}")
    return lines, total_problems, len(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Check the off-tile files of a finished tileseq_demux run.")
    parser.add_argument("--output", required=True, help="the output folder of the run")
    parser.add_argument("--raw", required=True, help="the raw FASTQ folder the run read")
    parser.add_argument("--jobs", nargs="+", metavar="ID",
                        help="check only these jobs, given by the ID of the sample that holds the raw files (default: all)")
    args = parser.parse_args(argv)
    try:
        _, problems, checked = run(args.output, args.raw, args.jobs, report=lambda text: print(text, flush=True))
        of = f" (of {len(load(args.output)[0]['off_tile_files'])} with off-tile files)" if args.jobs else ""
    except (CheckError, OSError) as error:
        print(str(error), file=sys.stderr)
        return 1
    if problems:
        print(f"\nFAIL: {problems} problem(s) in {checked} job(s){of}")
        return 1
    if checked:
        print(f"\nPASS: {checked} job(s) checked{of}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
