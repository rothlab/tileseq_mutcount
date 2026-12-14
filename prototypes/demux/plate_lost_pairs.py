#!/usr/bin/env python
"""For every sample of a plate: what does the new rule (lies-in) do to the pairs of the strict plate run? (ticket 2.6, watch item W1)

    python plate_lost_pairs.py STRICT_DIR NEW_DIR [--out TABLE.tsv] [--lost-dir DIR] [--workers N] [--line 1e-5] [--names 20]

STRICT_DIR is the output folder of the run with the strict rule (tileseq_demux 1.x, or 2.x with --tile-rule strict), NEW_DIR the one
of the run with the lies-in rule and the off-tile files (tileseq_demux 2.0, the defaults). Both are only read.

For each index group it loads the names of the new run's tile files and of its off-tile file, and reads the names of the strict
run's tile files past them (R1 files only: the names of R2 are the same). Every pair of a strict tile file is then exactly one of:
  kept      in the new tile file of the same sample
  lost      in the new off-tile file: the strict rule assigned it to the tile and the new rule sets it aside (W1)
  moved     in the new tile file of another sample of the group
  vanished  in no file of the new run (it must never happen; it is an error)
and the pairs added to a sample are the pairs of its new tile file that were not in its strict tile file.

It also checks the counts against the manifests of the two runs, and the manifests against each other for every group (what leaves
the off_tile category is what enters the tiles; the unmapped and ambiguous categories do not change).

W1 is reported and not judged: the line below which the effect is accepted was drawn before the data (1 lost pair in 100,000 of a
sample's strict pairs, --line), and the lost pairs of each sample are written to a file, to look at with find_lost_pairs.sh.
Exit code: 0 when every check passes (whatever W1 shows), 1 when a check fails, 2 when the input cannot be read.
"""
import argparse
import gzip
import itertools
import multiprocessing
import os
import sys

MANIFEST = "demux_manifest.tsv"
DEFAULT_LINE = 1e-5
REQUIRED_COLUMNS = {"samples": {"sample", "job", "tile", "pairs"}, "categories": {"job", "category", "pairs"},
                    "off_tile_files": {"job", "r1_file"}}


class InputError(Exception):
    """A folder or a file that cannot be used."""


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


def read_names(path):
    """Yield the read ID of every record of a gzipped FASTQ file, as bytes."""
    try:
        with gzip.open(path, "rb") as handle:
            for line in itertools.islice(handle, 0, None, 4):
                yield line[1:].split(None, 1)[0]
    except (EOFError, OSError) as error:
        raise InputError(f"{path}: cannot be read ({error})") from error


def load_run(folder):
    """{"samples": rows, "categories": rows, "off_tile_files": rows} of the manifest of an output folder."""
    path = os.path.join(folder, MANIFEST)
    try:
        with open(path) as handle:
            text = handle.read()
    except OSError as error:
        raise InputError(f"{path}: cannot be read ({error})") from error
    run = {title: manifest_table(text, title) for title in ("samples", "categories", "off_tile_files")}
    if not run["samples"]:
        raise InputError(f"{path} has no samples table")
    for title, needed in REQUIRED_COLUMNS.items():
        if run[title] and not needed <= set(run[title][0]):
            raise InputError(f"{path}: the {title} table has no column {', '.join(sorted(needed - set(run[title][0])))}")
    return run


def account(strict_names, new_names, off_names, key=lambda name: name, keep=20):
    """The accounting of one index group.

    strict_names: {sample: iterable of the read IDs of its strict tile file}; new_names: {sample: iterable of the read IDs of its
    new tile file}; off_names: iterable of the read IDs of the new off-tile file. `key` turns a read ID into what is kept in memory
    (the plate run hashes it). Returns {sample: row}: strict, new, kept, lost, moved_out, moved_in, vanished, added and
    lost_names (the first `keep` lost read IDs)."""
    new_sets = {sample: {key(name) for name in names} for sample, names in new_names.items()}
    off_set = {key(name) for name in off_names}
    rows = {sample: dict(strict=0, new=len(new_sets[sample]), kept=0, lost=0, moved_out=0, moved_in=0, vanished=0,
                         lost_names=[]) for sample in strict_names}
    for sample, names in strict_names.items():
        row = rows[sample]
        for name in names:
            hashed = key(name)
            row["strict"] += 1
            if hashed in new_sets.get(sample, ()):
                row["kept"] += 1
            elif hashed in off_set:
                row["lost"] += 1
                if len(row["lost_names"]) < keep:
                    row["lost_names"].append(name)
            else:
                elsewhere = [other for other, found in new_sets.items() if other != sample and hashed in found]
                if elsewhere:
                    row["moved_out"] += 1
                    rows[elsewhere[0]]["moved_in"] += 1
                else:
                    row["vanished"] += 1
    for sample, row in rows.items():
        row["added"] = row["new"] - row["kept"] - row["moved_in"]
    return rows


def _work(task):
    """One index group: the accounting of its samples, from the files of the two runs."""
    job, samples, strict_dir, new_dir, off_file, keep = task
    strict = {s: read_names(os.path.join(strict_dir, f"{s}_S{s}_R1_001.fastq.gz")) for s in samples}
    new = {s: read_names(os.path.join(new_dir, f"{s}_S{s}_R1_001.fastq.gz")) for s in samples}
    rows = account(strict, new, read_names(os.path.join(new_dir, off_file)), key=hash, keep=keep)
    return job, rows


def check_manifests(strict, new):
    """The problems of the two manifests against each other, as lines of text; empty when they fit."""
    problems = []
    a = {row["sample"]: row for row in strict["samples"]}
    b = {row["sample"]: row for row in new["samples"]}
    if set(a) != set(b):
        problems.append(f"the two runs do not have the same samples: only in the strict run {sorted(set(a) - set(b))[:5]}, "
                        f"only in the new run {sorted(set(b) - set(a))[:5]}")
    for sample in sorted(set(a) & set(b)):
        if (a[sample]["job"], a[sample]["tile"]) != (b[sample]["job"], b[sample]["tile"]):
            problems.append(f"sample {sample} is in job {a[sample]['job']} tile {a[sample]['tile']} in the strict run and in job "
                            f"{b[sample]['job']} tile {b[sample]['tile']} in the new run")
    if not new["off_tile_files"]:
        problems.append("the new run has no off-tile files: it was not run with the defaults of 2.0 (or with --no-off-tile)")
    return problems


def job_accounting(strict, new):
    """For every job: (assigned of the strict run, assigned of the new run, off_tile of the strict run, off_tile of the new run,
    whether the rest is unchanged, whether what left off_tile is what entered the tiles)."""
    def by_job(run):
        result = {}
        for row in run["categories"]:
            result.setdefault(row["job"], {})[row["category"]] = int(row["pairs"])
        return result
    a, b = by_job(strict), by_job(new)
    out = {}
    for job in sorted(set(a) & set(b), key=int):
        assigned = lambda c: sum(v for k, v in c.items() if k.startswith("assigned:"))
        other = lambda c: {k: v for k, v in c.items() if k != "off_tile" and not k.startswith("assigned:")}
        moved = assigned(b[job]) - assigned(a[job])
        balanced = moved == a[job].get("off_tile", 0) - b[job].get("off_tile", 0)
        out[job] = (assigned(a[job]), assigned(b[job]), a[job].get("off_tile", 0), b[job].get("off_tile", 0),
                    other(a[job]) == other(b[job]), balanced)
    return out


def measure(strict_dir, new_dir, workers=1, keep=20, only=None, progress=None):
    """Every sample's row (plus its job, tile and the manifests' counts), the problems found, and the job accounting."""
    strict, new = load_run(strict_dir), load_run(new_dir)
    problems = check_manifests(strict, new)
    new_rows = {row["sample"]: row for row in new["samples"]}
    strict_rows = {row["sample"]: row for row in strict["samples"]}
    off_files = {row["job"]: row["r1_file"] for row in new["off_tile_files"]}
    jobs = {}
    for row in new["samples"]:
        if row["sample"] in strict_rows:
            jobs.setdefault(row["job"], []).append(row["sample"])
    tasks = []
    for job in sorted(jobs, key=int):
        if only and job not in only:
            continue
        if job not in off_files:
            problems.append(f"job {job}: the new run has no off-tile file for it")
            continue
        tasks.append((job, jobs[job], strict_dir, new_dir, off_files[job], keep))
    results = {}
    if workers > 1 and len(tasks) > 1:
        with multiprocessing.Pool(workers) as pool:
            for done, (job, rows) in enumerate(pool.imap_unordered(_work, tasks), 1):
                results[job] = rows
                if progress:
                    progress(done, len(tasks), job)
    else:
        for done, task in enumerate(tasks, 1):
            job, rows = _work(task)
            results[job] = rows
            if progress:
                progress(done, len(tasks), job)
    table = []
    for job in sorted(results, key=int):
        for sample, row in results[job].items():
            row = dict(row, sample=sample, job=job, tile=new_rows[sample]["tile"], manifest_strict=int(strict_rows[sample]["pairs"]),
                       manifest_new=int(new_rows[sample]["pairs"]))
            table.append(row)
            if row["strict"] != row["manifest_strict"]:
                problems.append(f"sample {sample}: {row['strict']:,} pairs in the strict file, {row['manifest_strict']:,} in its manifest")
            if row["new"] != row["manifest_new"]:
                problems.append(f"sample {sample}: {row['new']:,} pairs in the new file, {row['manifest_new']:,} in its manifest")
            if row["vanished"]:
                problems.append(f"sample {sample}: {row['vanished']:,} pair(s) of the strict file are in no file of the new run")
    accounting = job_accounting(strict, new)
    for job, (_, _, _, _, unchanged, balanced) in accounting.items():
        if only and job not in only:
            continue
        if not unchanged:
            problems.append(f"job {job}: the unmapped or ambiguous categories differ between the two runs")
        if not balanced:
            problems.append(f"job {job}: the pairs that left off_tile are not the pairs that entered the tiles")
    return table, problems, accounting


COLUMNS = ["sample", "job", "tile", "strict", "new", "kept", "lost", "moved_out", "moved_in", "vanished", "added", "lost_rate", "added_rate"]


def write_table(table, path):
    with open(path, "w") as handle:
        handle.write("\t".join(COLUMNS) + "\n")
        for row in sorted(table, key=lambda r: (int(r["job"]), r["sample"])):
            full = dict(row, lost_rate=row["lost"] / row["strict"] if row["strict"] else 0.0,
                        added_rate=row["added"] / row["strict"] if row["strict"] else 0.0)
            handle.write("\t".join(f"{full[c]:.3e}" if isinstance(full[c], float) else str(full[c]) for c in COLUMNS) + "\n")


def write_lost_names(table, folder):
    os.makedirs(folder, exist_ok=True)
    written = 0
    for row in table:
        if row["lost_names"]:
            with open(os.path.join(folder, f"{row['sample']}.txt"), "w") as handle:
                handle.write("\n".join(name.decode() for name in row["lost_names"]) + "\n")
            written += 1
    return written


def summary(table, problems, line, out=sys.stdout):
    """Print the report; return the samples above the line."""
    def put(text=""):
        print(text, file=out)
    by_tile = {}
    for row in table:
        total = by_tile.setdefault(int(row["tile"]), dict(samples=0, strict=0, lost=0, added=0, worst=0.0, worst_sample=""))
        total["samples"] += 1
        total["strict"] += row["strict"]
        total["lost"] += row["lost"]
        total["added"] += row["added"]
        rate = row["lost"] / row["strict"] if row["strict"] else 0.0
        if rate >= total["worst"]:
            total["worst"], total["worst_sample"] = rate, row["sample"]
    put("== integrity")
    if problems:
        for problem in problems[:25]:
            put(f"   FAIL: {problem}")
        if len(problems) > 25:
            put(f"   ... and {len(problems) - 25} more")
    else:
        put(f"   {len(table)} samples in {len({r['job'] for r in table})} jobs: the counts agree with the manifests, no pair vanished, "
            f"and the manifests account for each other")
    put(f"   pairs moved from one sample to another: {sum(r['moved_out'] for r in table):,}")
    put()
    put("== the pairs of the strict run that the new run has set aside (lost), and the pairs it added, by tile")
    put(f"   {'tile':>4} {'samples':>8} {'strict pairs':>14} {'added':>10} {'lost':>6} {'lost per sample':>16} {'worst rate':>11}  worst sample")
    for tile in sorted(by_tile):
        t = by_tile[tile]
        put(f"   {tile:>4} {t['samples']:>8} {t['strict']:>14,} {t['added']:>10,} {t['lost']:>6,} {t['lost'] / t['samples']:>16.2f} "
            f"{t['worst']:>11.2e}  {t['worst_sample'] if t['lost'] else '-'}")
    all_strict, all_lost, all_added = (sum(r[k] for r in table) for k in ("strict", "lost", "added"))
    put(f"   {'all':>4} {len(table):>8} {all_strict:>14,} {all_added:>10,} {all_lost:>6,}  ({all_lost / all_strict:.2e} of the strict pairs)" if all_strict else "")
    put()
    above = [r for r in table if r["strict"] and r["lost"] / r["strict"] > line]
    with_lost = sorted((r for r in table if r["lost"]), key=lambda r: -r["lost"] / max(r["strict"], 1))
    put(f"== W1: the line is {line:.0e} lost pairs per strict pair of a sample (1 in {1 / line:,.0f})")
    put(f"   samples with at least one lost pair: {len(with_lost)} of {len(table)}")
    for r in with_lost[:12]:
        put(f"      sample {r['sample']:>5} tile {r['tile']:>2}: {r['lost']:>4} lost of {r['strict']:,}  ({r['lost'] / r['strict']:.2e})")
    if len(with_lost) > 12:
        put(f"      ... and {len(with_lost) - 12} more (all in the table)")
    if above:
        put(f"   ABOVE THE LINE: {len(above)} sample(s): {', '.join(r['sample'] for r in above[:10])}. The rule is reconsidered, with these pairs.")
    else:
        put("   below the line in every sample. What is still to be seen is whether a lost pair lies in its tile (the other condition of the line):")
        put("   find_lost_pairs.sh on the samples above shows both mates' alignment and region for each.")
    return above


def main(argv=None, out=sys.stdout):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("strict_dir")
    parser.add_argument("new_dir")
    parser.add_argument("--out", default="plate_lost_pairs.tsv", help="the table, one row per sample")
    parser.add_argument("--lost-dir", default="lost_names", help="a file of lost read IDs for each sample that has some")
    parser.add_argument("--workers", type=int, default=1, help="index groups to read at the same time (about 0.7 GB each)")
    parser.add_argument("--line", type=float, default=DEFAULT_LINE, help="lost pairs per strict pair of a sample (default %(default).0e)")
    parser.add_argument("--names", type=int, default=20, help="lost read IDs to keep for each sample")
    parser.add_argument("--only", default="", help="only these jobs, separated by commas (to try it on a few groups)")
    args = parser.parse_args(argv)
    only = {job for job in args.only.split(",") if job}

    def progress(done, total, job):
        if done % 8 == 0 or done == total:
            print(f"   {done}/{total} index groups read (job {job})", file=sys.stderr, flush=True)
    try:
        table, problems, _ = measure(args.strict_dir, args.new_dir, workers=args.workers, keep=args.names, only=only or None,
                                     progress=progress)
    except InputError as error:
        print(f"cannot continue: {error}", file=sys.stderr)
        return 2
    write_table(table, args.out)
    written = write_lost_names(table, args.lost_dir)
    summary(table, problems, args.line, out)
    print(f"\nthe table is {args.out}; the lost read IDs of {written} sample(s) are in {args.lost_dir}/", file=out)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
