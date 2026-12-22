"""Checking and reporting what a run made (slice E of ticket 1.4).

    IntegrityChecker   re-reads output files to make sure they are complete and that R1 and R2 are in step
    Manifest           the table of what the output folder holds and what became of every pair, as text
    RunFinisher        writes the manifest, completes the run record and finishes the folder, in the order that keeps it
                       honest

Everything here works from the job records that the jobs left in the output folder, never from what happened to be in
memory, so a run that was interrupted and resumed gives exactly the report of a run that was not.

The manifest is for people and for scripts that want to know what is in the folder. tileseq_mut does not read it. It is a
tab-separated text file made of sections: lines that start with "# " say how the run was made, and each "## name" line
starts a table with its header row. Counts are plain integers.

    ## samples            one row for each sample the folder now holds files for, with its tile and its pairs
    ## jobs               one row for each index group: pairs in, assigned and unassigned
    ## categories         what became of the pairs of each group, including the categories with none
    ## off_tile_regions   where the off-tile pairs lie. This only describes them: what they mean is for the reader to decide
    ## links              the raw files that the folder links to

Standard library only, and it imports only other modules of this package that do not run anything.
"""
import datetime
import hashlib
import itertools
import os
import platform
import subprocess
from dataclasses import dataclass
from typing import Optional, Tuple

from TileSeqDemux import classify, naming
from TileSeqDemux.fastq import FastqFormatError, FastqPairReader
from TileSeqDemux.output import MANIFEST_NAME
from TileSeqDemux.rules import REPORTS, Rule, RuleSet

STRANDS = {False: "R1 forward strand only, R2 reverse strand only (as tileseq_mut without -rc)",
           True: "both strands for both mates (--rc, as tileseq_mut -rc)"}
AMBIGUOUS_TEXT = {"drop": "dropped, written to no tile", "both": "written to every tile that takes them"}
OFF_TILE_TEXT = {True: f"every pair that goes to no tile is written to {naming.OFF_TILE_FOLDER}/",
                 False: "not written (--no-off-tile), only counted"}
TILE_RULE_TEXT = {classify.STRICT: "strict: each mate must overlap the tile by the minimum coverage",
                  classify.LIES_IN: "lies-in: the pair goes to the tile it lies in, if tileseq_mut's own test passes",
                  classify.OVERLAP: "overlap: the pair goes to every tile of its job that at least one mate overlaps"}
UNASSIGNED_CATEGORIES = (classify.R1_UNMAPPED, classify.R2_UNMAPPED, classify.BOTH_UNMAPPED, classify.OFF_TILE,
                         classify.AMBIGUOUS)
REGION_MEANING = {classify.MIXED: "the two mates lie in different places",
                  classify.OUTSIDE_TILES: "outside every tile of the sheet"}
UNKNOWN = "unknown"


class IntegrityError(Exception):
    """Output files are not what they should be. `problems` holds every problem found."""

    def __init__(self, problems):
        self.problems = list(problems)
        noun = "problem" if len(self.problems) == 1 else "problems"
        super().__init__(f"{len(self.problems)} {noun} in the output files:\n"
                         + "\n".join(f"  - {problem}" for problem in self.problems))


class ReportError(Exception):
    """A report cannot be made, because a job record is missing or does not add up."""


# -- checking the files --------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class FilePair:
    """The R1 and R2 files of one tile of one job, and what reading them showed."""
    job: str
    names: Tuple[str, str]
    expected: int               # the pairs the job says it wrote
    found: int                  # the pairs that could be read
    error: Optional[str]        # why reading stopped, if it did

    def details(self, context=None):
        return {"job": self.job, "r1": self.names[0], "r2": self.names[1], "expected": self.expected,
                "found": self.found, "error": self.error}


# What can be wrong with the two files of a tile. An unreadable pair blocks, because its count means nothing.
FILE_PAIR_RULES = RuleSet(
    details=("job", "r1", "r2", "expected", "found", "error"),
    rules=[
        Rule("unreadable", "job {job}: {r1} and {r2} cannot be read as a pair of FASTQ files, after {found} pairs: {error}",
             lambda pair, context: pair.error is not None),
        Rule("wrong_count", "job {job}: {r1} and {r2} hold {found} pairs, but the job wrote {expected}",
             lambda pair, context: pair.found != pair.expected),
    ])


def count_pairs(r1_path, r2_path):
    """Read two FASTQ files as pairs to the end. Returns the pairs read and why reading stopped, or None if it did not."""
    found = 0
    try:
        with FastqPairReader(r1_path, r2_path) as reader:
            for pair in reader.pairs():
                found += 1
    except (FastqFormatError, OSError) as error:
        return found, str(error)
    return found, None


class IntegrityChecker:
    """Re-reads output files. A file that is a complete gzip stream of well-formed records, with the same pairs in R1 and in
    R2 in the same order and as many as the job says it wrote, cannot have been cut off or mixed up on its way to disk.

    check_job is the hook of DemuxJobManager and looks at a job's new files before they get their final names.
    problems_in_finished_job is for --verify-all, which looks at the files of jobs that --resume would skip."""

    def __init__(self, output_folder):
        self._output_folder = output_folder

    def check_job(self, job, files, result):
        """Raise IntegrityError if the new files of a job, still under their .tmp names, are not as the job says."""
        pairs = [FilePair(job, tile_files.final_names, result.tally["written"][tile], *count_pairs(*tile_files.tmp_paths))
                 for tile, tile_files in files.tiles.items()]
        if files.off_tile is not None:
            expected = result.tally["no_tile"]
            pairs.append(FilePair(job, files.off_tile.final_names, expected, *count_pairs(*files.off_tile.tmp_paths)))
        problems = self._problems(pairs)
        if problems:
            raise IntegrityError(problems)

    def problems_in_finished_job(self, job, record):
        """The problems, as lines of text, in the files of a finished job. Empty when they are all right."""
        return self._problems(self._pairs_of_record(job, record))

    def _pairs_of_record(self, job, record):
        files = record.get("files", {})
        pairs = []
        for sample, names in naming.group_by_sample_id(sorted(files)).items():
            r1, r2 = (next((name for name in names if naming.is_mate_file(name, sample, mate)), None) for mate in (1, 2))
            if r1 is None or r2 is None:
                pairs.append(FilePair(job, (r1 or "(none)", r2 or "(none)"), 0, 0, "the record does not list both files"))
            else:
                paths = [os.path.join(self._output_folder, name) for name in (r1, r2)]
                pairs.append(FilePair(job, (r1, r2), files[r1]["pairs"], *count_pairs(*paths)))
        pairs += self._off_tile_pairs_of_record(job, record)
        return pairs

    def _off_tile_pairs_of_record(self, job, record):
        """The FilePair of the job's off-tile files, listed in the record under a key of their own, or none."""
        files = record.get("off_tile_files", {})
        if not files:
            return []
        names = sorted(files)                       # the R1 file sorts before the R2 file
        if len(names) != 2:
            return [FilePair(job, tuple(names), 0, 0, "the record does not list exactly the R1 and the R2 file")]
        paths = [os.path.join(self._output_folder, name) for name in names]
        return [FilePair(job, tuple(names), files[names[0]]["pairs"], *count_pairs(*paths))]

    @staticmethod
    def _problems(pairs):
        return list(itertools.chain.from_iterable(FILE_PAIR_RULES.check(pair).problems for pair in pairs))


# -- checking that a job record adds up ----------------------------------------------------------------------------
@dataclass(frozen=True)
class JobTotals:
    """The numbers of a job record that must agree with each other."""
    job: str
    pairs_in: int
    category_total: int
    assigned: int
    unassigned: int

    def details(self, context=None):
        return {"job": self.job, "pairs_in": self.pairs_in, "category_total": self.category_total,
                "assigned": self.assigned, "unassigned": self.unassigned}


JOB_TOTALS_RULES = RuleSet(
    details=("job", "pairs_in", "category_total", "assigned", "unassigned"),
    rules=[
        Rule("categories_do_not_add_up",
             "job {job}: its categories add up to {category_total}, but {pairs_in} pairs came in",
             lambda totals, context: totals.category_total != totals.pairs_in, REPORTS),
        Rule("assigned_and_unassigned_do_not_add_up",
             "job {job}: {assigned} assigned and {unassigned} unassigned do not make {pairs_in} pairs",
             lambda totals, context: totals.assigned + totals.unassigned != totals.pairs_in, REPORTS),
    ])


def percent(part, whole):
    """A percentage with two decimals, and 0.00 when there is nothing to take a percentage of."""
    return f"{100.0 * part / whole:.2f}" if whole else "0.00"


# -- the manifest ----------------------------------------------------------------------------------------------------
class Manifest:
    """The manifest of a finished run, as text. It is made from the sheet, the plan and the job records, and touches no
    disk. `header` is a list of (name, value) for the lines that start with "# ". `checksums` maps a file name to its
    SHA-256, or is None for a manifest without checksums."""

    def __init__(self, sheet, plan, records, header, checksums=None):
        self._sheet = sheet
        self._plan = plan
        self._records = records
        self._header = header
        self._checksums = checksums
        self._groups = {group.shared: group for group in sheet.groups}

    def render(self):
        """The manifest text. Raises ReportError if a job record is missing or does not add up."""
        self._check_records()
        sections = ["\n".join(["# tileseq_demux manifest"] + [f"# {name}: {value}" for name, value in self._header]),
                    self._table("samples", self._sample_columns(), self._sample_rows()),
                    self._table("jobs", ["job", "pairs_in", "assigned", "unassigned", "assigned_percent", "r1_aligned",
                                         "r2_aligned", "wall_seconds"], self._job_rows()),
                    self._table("categories", ["job", "category", "pairs", "percent_of_job"], self._category_rows()),
                    self._table("off_tile_regions", ["job", "region", "pairs", "percent_of_off_tile", "meaning"],
                                self._region_rows()),
                    self._table("off_tile_files", self._off_tile_file_columns(), self._off_tile_file_rows()),
                    self._table("links", ["name", "target"], [[entry.name, entry.target] for entry in self._plan.links])]
        return "\n\n".join(sections) + "\n"

    @staticmethod
    def _table(title, columns, rows):
        lines = [f"## {title}", "\t".join(columns)]
        return "\n".join(lines + ["\t".join(str(value) for value in row) for row in rows])

    def _check_records(self):
        missing = [job for job in self._plan.jobs if not self._records.get(job)]
        if missing:
            raise ReportError(f"cannot write the manifest: no record for job(s) {', '.join(missing)}")
        problems = []
        for job in self._plan.jobs:
            tally = self._records[job]["tally"]
            category_total = sum(tally["categories"].values())
            totals = JobTotals(job, tally["pairs_in"], category_total, tally["assigned"], tally["unassigned"])
            problems += JOB_TOTALS_RULES.check(totals).problems
        if problems:
            raise ReportError("cannot write the manifest, because the job records do not add up:\n"
                              + "\n".join(f"  - {problem}" for problem in problems))

    def _sample_columns(self):
        columns = ["sample", "job", "role", "tile", "r1_file", "r2_file", "pairs", "percent_of_job", "r1_bytes", "r2_bytes"]
        return columns + (["r1_sha256", "r2_sha256"] if self._checksums is not None else [])

    def _sample_rows(self):
        rows = []
        for job in self._plan.jobs:
            record = self._records[job]
            for member in self._groups[job].members:
                names = [naming.tile_file_name(member, mate) for mate in (1, 2)]
                try:
                    r1, r2 = (record["files"][name] for name in names)
                except KeyError:
                    raise ReportError(f"job {job}: its record has no entry for {' or '.join(names)}") from None
                row = [member, job, "shared" if member == job else "unique", self._sheet.samples[member].tile, names[0],
                       names[1], r1["pairs"], percent(r1["pairs"], record["pairs_in"]), r1["size"], r2["size"]]
                rows.append(row + ([self._checksums[name] for name in names] if self._checksums is not None else []))
        return rows

    def _off_tile_file_columns(self):
        columns = ["job", "r1_file", "r2_file", "pairs", "percent_of_job", "r1_bytes", "r2_bytes"]
        return columns + (["r1_sha256", "r2_sha256"] if self._checksums is not None else [])

    def _off_tile_file_rows(self):
        """One row for each job that wrote its off-tile pairs: none when the run did not write them."""
        rows = []
        for job in self._plan.jobs:
            record = self._records[job]
            files = record.get("off_tile_files", {})
            if not files:
                continue
            r1, r2 = sorted(files)
            expected = record["tally"]["no_tile"]
            if files[r1]["pairs"] != expected or files[r2]["pairs"] != expected:
                raise ReportError(f"job {job}: its off-tile files hold {files[r1]['pairs']} and {files[r2]['pairs']} pairs, "
                                  f"but {expected} pairs of the job went to no tile")
            row = [job, r1, r2, expected, percent(expected, record["pairs_in"]), files[r1]["size"], files[r2]["size"]]
            rows.append(row + ([self._checksums[r1], self._checksums[r2]] if self._checksums is not None else []))
        return rows

    def _job_rows(self):
        rows = []
        for job in self._plan.jobs:
            record = self._records[job]
            tally = record["tally"]
            rows.append([job, tally["pairs_in"], tally["assigned"], tally["unassigned"],
                         percent(tally["assigned"], tally["pairs_in"]), record["aligned"]["r1"], record["aligned"]["r2"],
                         record["wall_seconds"]])
        return rows

    def _category_rows(self):
        rows = []
        for job in self._plan.jobs:
            tally = self._records[job]["tally"]
            counts = tally["categories"]
            assigned = [classify.ASSIGNED + self._sheet.samples[member].tile for member in self._groups[job].members]
            known = assigned + list(UNASSIGNED_CATEGORIES)
            categories = known + sorted(set(counts) - set(known))            # one this version does not know is still shown
            rows += [[job, category, counts.get(category, 0), percent(counts.get(category, 0), tally["pairs_in"])]
                     for category in categories]
        return rows

    def _region_rows(self):
        rows = []
        for job in self._plan.jobs:
            regions = self._records[job]["tally"].get("off_tile_regions", {})
            own_tiles = {self._sheet.samples[member].tile for member in self._groups[job].members}
            total = sum(regions.values())
            for region in sorted(regions, key=classify.region_order):
                rows.append([job, region, regions[region], percent(regions[region], total),
                             self._meaning(region, own_tiles)])
        return rows

    @staticmethod
    def _meaning(region, own_tiles):
        if region in REGION_MEANING:
            return REGION_MEANING[region]
        if region in own_tiles:
            return "this job's own tile, but the pair did not pass the tile test"
        return "another tile of the sheet"


# -- the run's own record ----------------------------------------------------------------------------------------------
def file_sha256(path, chunk_size=1 << 20):
    """The SHA-256 of a file, read in pieces so that it never has to fit in memory."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for piece in iter(lambda: handle.read(chunk_size), b""):
            digest.update(piece)
    return digest.hexdigest()


def repository_state(directory=None):
    """The git commit of the checkout of tileseq_demux that is running, and whether it has uncommitted changes. Nothing
    here can fail a run: without git, or outside a git checkout, the commit is "unknown"."""
    directory = directory or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

    def git(*arguments):
        return subprocess.run(["git", "-C", directory, *arguments], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                              universal_newlines=True, timeout=30)
    try:
        head = git("rev-parse", "HEAD")
        if head.returncode:
            return {"commit": UNKNOWN, "dirty": None}
        return {"commit": head.stdout.strip(), "dirty": bool(git("status", "--porcelain").stdout.strip())}
    except (OSError, subprocess.TimeoutExpired):
        return {"commit": UNKNOWN, "dirty": None}


def _timestamp():
    return datetime.datetime.now().isoformat(timespec="seconds")


class RunFinisher:
    """Ends a run whose jobs are all complete. The order matters, because the folder must never claim more than is true:
    the manifest is written, then the run record is completed, then the folder is finished, which links the raw files, marks
    the run complete and removes INCOMPLETE_RUN.txt as its very last act. If anything fails before that, the folder is
    still an unfinished run, and --resume does these steps again.

    `checker` is the IntegrityChecker the run used, or None if checking was switched off; the run record says which."""

    def __init__(self, sheet, plan, folder, raw_folder, settings, checker=None, checksums=False, command=None,
                 repository=None):
        self.sheet = sheet
        self.plan = plan
        self.folder = folder
        self.raw_folder = os.path.abspath(raw_folder)
        self.settings = settings
        self.checker = checker
        self.checksums = checksums
        self.command = command
        self.repository = repository

    def finish(self, result=None):
        """Write the manifest, complete the run record and finish the folder. `result` is the RunResult of the manager,
        if there is one; it says which jobs ran now and which an earlier run had finished."""
        records = {job: self.folder.read_job_record(job) for job in self.plan.jobs}
        repository = self.repository or repository_state()
        manifest = Manifest(self.sheet, self.plan, records, self._header(records, repository), self._checksums(records))
        self.folder.write_report(MANIFEST_NAME, manifest.render())
        self.folder.update_run_record(**self._run_record(records, repository, result))
        self.folder.finish()

    def _checksums(self, records):
        """The SHA-256 of every file the records list, by name, or None when checksums were not asked for."""
        if not self.checksums:
            return None
        names = itertools.chain.from_iterable(itertools.chain(record.get("files", {}), record.get("off_tile_files", {}))
                                              for record in records.values())
        return {name: file_sha256(self.folder.path_of(name)) for name in names}

    def _header(self, records, repository):
        cover = self.settings.min_cover if self.settings.min_cover is not None else self.sheet.min_cover
        first = next(iter(records.values()), {})
        commit = repository["commit"] + (" (with uncommitted changes)" if repository["dirty"] else "")
        return [("tool version", self.settings.tool_version or UNKNOWN), ("git commit", commit),
                ("bowtie2", first.get("fingerprint", {}).get("components", {}).get("bowtie2", UNKNOWN)),
                ("generated", _timestamp()), ("parameter sheet", self._sheet_path() or UNKNOWN),
                ("raw FASTQ folder", self.raw_folder), ("strands", STRANDS[self.settings.both_strands]),
                ("minimum coverage", cover), ("tile rule", self._tile_rule_text(records)),
                ("ambiguous pairs", AMBIGUOUS_TEXT[self.settings.policy]),
                ("off-tile pairs", OFF_TILE_TEXT[self.plan.has_off_tile])]

    def _tile_rule_text(self, records):
        """The tile rule, and the jobs that use lies-in instead of it because their tiles lie too close."""
        text = TILE_RULE_TEXT[self.settings.tile_rule]
        switched = sorted(job for job, record in records.items()
                          if record.get("tile_rule", self.settings.tile_rule) != self.settings.tile_rule)
        if switched:
            text += "; the jobs " + ", ".join(switched) + " use lies-in instead, because their tiles lie too close"
        return text

    def _run_record(self, records, repository, result):
        totals = {name: sum(record["tally"][name] for record in records.values())
                  for name in ("pairs_in", "assigned", "unassigned")}
        fields = {
            "tool_version": self.settings.tool_version or UNKNOWN, "git_commit": repository["commit"],
            "git_dirty": repository["dirty"], "python": platform.python_version(), "command": self.command,
            "parameter_sheet": {"path": self._sheet_path(), "sha256": self._sheet_checksum()},
            "raw_folder": self.raw_folder, "inputs": {job: self._inputs(job) for job in self.plan.jobs},
            "jobs": {job: self._job_summary(record) for job, record in records.items()}, "totals": totals,
            "verification": self._verification(), "checksums": self.checksums, "manifest": MANIFEST_NAME}
        if result is not None:
            fields.update(jobs_run=[item.job for item in result.results], jobs_skipped=list(result.skipped))
        return fields

    def _sheet_path(self):
        return os.path.abspath(self.sheet.path) if self.sheet.path else None

    def _sheet_checksum(self):
        path = self._sheet_path()
        return file_sha256(path) if path and os.path.isfile(path) else None

    def _inputs(self, job):
        inputs = {}
        for mate, name in enumerate(self.plan.raw_pairs[job], 1):
            path = os.path.join(self.raw_folder, name)
            modified = datetime.datetime.fromtimestamp(os.path.getmtime(path)).isoformat(timespec="seconds")
            inputs[f"R{mate}"] = {"name": name, "size": os.path.getsize(path), "modified": modified}
        return inputs

    @staticmethod
    def _job_summary(record):
        tally = record["tally"]
        return {"pairs_in": tally["pairs_in"], "assigned": tally["assigned"], "unassigned": tally["unassigned"],
                "wall_seconds": record["wall_seconds"], "cpu_seconds": record["cpu_seconds"],
                "peak_rss_mb": record["peak_rss_mb"]}

    def _verification(self):
        if self.checker is None:
            return {"new_files": "not re-read (checking was switched off)", "finished_files": "not checked"}
        return {"new_files": "re-read before they got their final names",
                "finished_files": "re-read (--verify-all)" if self.settings.verify_all else "size only"}