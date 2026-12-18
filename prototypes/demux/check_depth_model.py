#!/usr/bin/env python
"""Does a model of tileseq_mut's judgement predict its read depth, and where do the rules of tileseq_demux part from it?
(ticket 2.8, the diagnostic that comes before changing the rule)

    python check_depth_model.py --sheet SHEET --raw RAW_DIR --work NEW_DIR [--january RUN_DIR] [--layer1 TABLE ...]
                                [--samples ID ...] [--threads N] [--table TABLE.tsv] [--shapes SHAPES.tsv]
                                [--regions REGIONS.tsv] [--keep]

SHEET is the parameter sheet (with the Index Samples section, so that the tiles of a sample's group are known; without it a
sample's job is its own tile). RAW_DIR holds the original FASTQ files of the samples, each on its own, before any pooling.
NEW_DIR must not exist: the bowtie2 index and the SAM files are made there, and removed at the end unless --keep is given.
RAW_DIR, the sheet and the other files are only read.

Every mate is aligned as tileseq_mut aligns it (TileSeqMut/alignment.py: local, gap penalties 12,1, R1 on the forward strand
only and R2 on the reverse strand only, to the whole template), and for each pair of a sample the tool asks:

  1. Would tileseq_mut count it in the read depth of the sample's tile? Both mates aligned (count_mut.py 366), and both end
     far enough into the tile (392 to 398). This is an independent copy of the arithmetic, written from count_mut.py, and
     the copy in tileseq_demux (TileRule.reaches) is run on the same pairs: the two must never differ.
  2. What does the lies-in rule of tileseq_demux do with it: write it to the sample's tile, to another tile of the job
     (the partner's), or to no tile?
  3. What would the proposed rule do: write the pair to every tile of the job that at least one of its mates overlaps (by
     at least one aligned base), leaving the reach test to tileseq_mut, which applies it to every tile file anyway?

With --january RUN_DIR (a tileseq_mut run folder holding counts_sample_<id>.csv) the predicted depth is compared with the
'Final read-depth' of January's counts: the model is right only if they are equal for every sample. With --layer1 (the
table that check_roundtrip.py writes for a rule, once or more) the decisions of question 2 are compared with the ones that
the real run made, which says whether this tool sees the pairs as the real run did.

The pairs that tileseq_mut counts but the lies-in rule does not write to the sample's tile are the gap. They are split into
  recovered    the proposed rule writes them to the sample's tile too: a mate overlaps it, so they can carry variants. The
               tool counts how many have a difference from the reference in either mate (MD or CIGAR, tileseq_mut's own
               first test): an upper bound on those that carry variants, since the posterior may still reject them
  depth-only   no mate overlaps the tile: tileseq_mut counts them in the depth and nothing else, because their mutations
               lie outside the tile. Keeping them in a pool means writing every later tile's pairs to every earlier tile
which is the part of the gap that no rule that assigns pairs to tiles can close.

Exit status 0 when the model holds (every sample whose January depth is given matches, the two copies of the test never
differ, every --layer1 row matches), 1 when it does not, 2 when the diagnostic cannot be made. Python 3.7.
"""
import argparse
import csv
import itertools
import math
import os
import re
import shutil
import subprocess
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from TileSeqDemux.align import Alignment, AlignerError, CIGAR, REF_OPS, ReferenceIndex  # noqa: E402
from TileSeqDemux.classify import LIES_IN, MIXED, OUTSIDE_TILES, PairClassifier, RegionMap, TileRule  # noqa: E402
from TileSeqDemux.sheet import SheetError, SheetReader  # noqa: E402
from check_roundtrip import CheckError, raw_file  # noqa: E402
from compare_counts import CountsError, find_counts_file, read_counts  # noqa: E402

# the flags of TileSeqMut/alignment.py, and --reorder so that more than one thread keeps the reads in the order of the file
BOWTIE2_FLAGS = ("--no-head", "--no-sq", "--local", "--rdg", "12,1", "--rfg", "12,1", "--reorder")
STRAND_FLAGS = {1: "--norc", 2: "--nofw"}
MD_LETTER = re.compile(rb"[A-Za-z]")

COLUMNS = ["sample", "tile", "pairs", "unmapped", "january_depth", "predicted_depth", "depth_difference", "copy_disagrees",
           "lies_in_own", "lies_in_partner", "lies_in_off_tile", "layer1_matches", "assigned_not_counted",
           "in_gap", "recovered", "recovered_with_difference", "depth_only", "depth_only_partner", "depth_only_other",
           "proposed_counted", "proposed_not_counted", "to_both_tiles", "kept_for_partner_only"]


class DiagnosisError(Exception):
    """The diagnostic cannot be made; the message says what to change."""


# ---- the model: what tileseq_mut asks of a pair, written from count_mut.py and locate_mut.py ---------------------------

def mut_reaches(alignment, cds_start, begins, minimum):
    """count_mut.py 392 to 398, for one mate: the end of the read is POS + len(SEQ), the soft clips and indels are not taken
    off, and it must be at least `minimum` bases into the tile. Where the read starts is not asked."""
    return alignment.position + alignment.length - cds_start >= begins + minimum


def overlaps(alignment, cds_start, begins, ends):
    """True if at least one aligned base of the mate lies in the tile (CDS positions begins to ends)."""
    first = alignment.position - cds_start + 1
    last = first + alignment.span - 1
    return min(last, ends) - max(first, begins) + 1 >= 1


class Model:
    """What is asked of the pairs of one sample: its tile, the other tiles of its job, and the rules to compare."""

    def __init__(self, sheet, sample):
        if sample not in sheet.samples:
            raise DiagnosisError("sample %s is not in the sheet" % sample)
        self.sample = sample
        self.cds_start, self.cover = sheet.cds_start, sheet.min_cover
        self.own = sheet.tile_of(sample)
        group = next((group for group in sheet.groups if sample in group.members), None)
        members = group.members if group else (sample,)
        self.job = [sheet.tile_of(member) for member in members]
        self.partners = [tile for tile in self.job if tile.number != self.own.number]
        self.partner_numbers = {tile.number for tile in self.partners}
        # the numbers of tileseq_mut: begins = Start AA * 3 - 2, ends = End AA * 3, minimum = ceil(cover * (ends - begins))
        self.begins = self.own.start_aa * 3 - 2
        self.ends = self.own.end_aa * 3
        self.minimum = math.ceil((self.ends - self.begins) * float(self.cover))
        every_tile = list(sheet.tiles.values())
        self.classifier = PairClassifier(self.job, self.cds_start, self.cover, regions=every_tile, tile_rule=LIES_IN)
        self.regions = RegionMap(every_tile, self.cds_start)
        self.copy = TileRule(self.own, self.cds_start, self.cover)

    def relation(self, label):
        """A region label as it is to this sample: own, partner, none (no tile), mixed, or a tile before or after its own."""
        if label in (MIXED, OUTSIDE_TILES):
            return "mixed" if label == MIXED else "none"
        if label == self.own.number:
            return "own"
        if label in self.partner_numbers:
            return "partner"
        try:
            return "later" if int(label) > int(self.own.number) else "earlier"
        except ValueError:
            return "other"


class Judgement:
    """What the three questions say about one pair whose two mates aligned."""
    __slots__ = ("counted", "copy_agrees", "current", "kept", "region", "mates")

    def __init__(self, counted, copy_agrees, current, kept, region, mates):
        self.counted, self.copy_agrees, self.current = counted, copy_agrees, current
        self.kept, self.region, self.mates = kept, region, mates


def judge(model, first, second):
    """The Judgement of a pair, given the Alignment of each mate."""
    counted = (mut_reaches(first, model.cds_start, model.begins, model.minimum)
               and mut_reaches(second, model.cds_start, model.begins, model.minimum))
    copy = model.copy.reaches(first) and model.copy.reaches(second)
    current = model.classifier.classify(first, second).tiles
    kept = tuple(tile.number for tile in model.job
                 if overlaps(first, model.cds_start, tile.begins, tile.ends)
                 or overlaps(second, model.cds_start, tile.begins, tile.ends))
    return Judgement(counted, counted == copy, current, kept, model.regions.of_pair(first, second),
                     (model.regions.of_mate(first), model.regions.of_mate(second)))


class Tally:
    """The pairs of one sample, counted by what the three questions say."""

    def __init__(self, model):
        self.model = model
        self.counts = Counter()
        self.shapes = Counter()       # (kind, how the pair lies, how the mates lie) -> pairs
        self.regions = Counter()      # (category, the tile the pair lies in, that tile as it is to the sample) -> pairs

    def unmapped(self):
        self.counts["pairs"] += 1
        self.counts["unmapped"] += 1

    def add(self, verdict, different):
        """`verdict` is a Judgement; `different` says whether either mate shows a difference from the reference."""
        model, counts, own = self.model, self.counts, self.model.own.number
        counts["pairs"] += 1
        counts["mapped"] += 1
        counts["copy_disagrees"] += 0 if verdict.copy_agrees else 1
        in_own = own in verdict.current
        in_partner = any(number in model.partner_numbers for number in verdict.current)
        counts["lies_in_own"] += in_own
        counts["lies_in_partner"] += in_partner
        counts["lies_in_off_tile"] += not verdict.current
        keeps_own = own in verdict.kept
        if verdict.counted:
            category = "own" if in_own else ("recovered" if keeps_own else "depth_only")
        else:
            category = "not_counted"
        self.regions[(category, str(verdict.region), model.relation(verdict.region))] += 1
        if verdict.counted:
            counts["predicted_depth"] += 1
            counts["proposed_counted"] += keeps_own
            if not in_own:
                counts["in_gap"] += 1
                how = "%s/%s" % (model.relation(verdict.mates[0]), model.relation(verdict.mates[1]))
                if keeps_own:
                    counts["recovered"] += 1
                    counts["recovered_with_difference"] += different
                    self.shapes[("recovered", model.relation(verdict.region), how)] += 1
                else:
                    counts["depth_only"] += 1
                    side = "partner" if model.relation(verdict.region) == "partner" else "other"
                    counts["depth_only_" + side] += 1
                    self.shapes[("depth_only", model.relation(verdict.region), how)] += 1
        else:
            counts["assigned_not_counted"] += in_own
            counts["proposed_not_counted"] += keeps_own
        if len(verdict.kept) > 1:
            counts["to_both_tiles"] += 1
        if verdict.kept and own not in verdict.kept:
            counts["kept_for_partner_only"] += 1


# ---- reading the alignments --------------------------------------------------------------------------------------------

def read_alignment(line):
    """(Alignment, whether the mate shows a difference from the reference) from a SAM line (bytes); (None, False) for a mate
    that did not align. The difference is tileseq_mut's own first test: a letter in the MD tag or an I or D in the CIGAR."""
    fields = line.rstrip(b"\r\n").split(b"\t")
    if len(fields) < 11:
        raise DiagnosisError("a SAM line has fewer than 11 fields: %r" % line[:80])
    if fields[2] == b"*":
        return None, False
    cigar = fields[5]
    span = sum(int(count) for count, operation in CIGAR.findall(cigar) if operation in REF_OPS)
    different = b"I" in cigar or b"D" in cigar
    if not different:
        for tag in fields[11:]:
            if tag.startswith(b"MD:Z:") and MD_LETTER.search(tag[5:]):
                different = True
    return Alignment(int(fields[3]), len(fields[9]), span), different


def align(index_prefix, fastq, mate, sam_path, threads, executable="bowtie2"):
    command = [executable] + list(BOWTIE2_FLAGS) + [STRAND_FLAGS[mate], "-p", str(threads), "-x", index_prefix,
                                                      "-U", fastq, "-S", sam_path]
    try:
        done = subprocess.run(command, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, universal_newlines=True)
    except OSError as error:
        raise DiagnosisError("cannot run %s: %s" % (executable, error.strerror or error))
    if done.returncode:
        raise DiagnosisError("bowtie2 for R%d of %s exited with code %d: %s"
                             % (mate, fastq, done.returncode, done.stderr.strip()[:300]))


def tally_sample(model, sam1, sam2):
    """The Tally of one sample from the SAM files of its two mates, read side by side as tileseq_mut reads them."""
    tally = Tally(model)
    with open(sam1, "rb") as first_file, open(sam2, "rb") as second_file:
        for line1, line2 in itertools.zip_longest(first_file, second_file):
            if line1 is None or line2 is None:           # zip would take a line of the longer file before it saw the end
                raise DiagnosisError("%s and %s do not hold the same number of reads" % (sam1, sam2))
            first, different1 = read_alignment(line1)
            second, different2 = read_alignment(line2)
            if line1.split(b"\t", 1)[0] != line2.split(b"\t", 1)[0]:
                raise DiagnosisError("the read names of R1 and R2 differ: %r and %r (the files are not in the same order)"
                                     % (line1.split(b"\t", 1)[0][:60], line2.split(b"\t", 1)[0][:60]))
            if first is None or second is None:
                tally.unmapped()
            else:
                tally.add(judge(model, first, second), different1 or different2)
    return tally


# ---- the report --------------------------------------------------------------------------------------------------------

def january_depths(folder, samples):
    depths = {}
    for sample in samples:
        try:
            depths[sample] = read_counts(find_counts_file(folder, sample)).depth
        except CountsError as problem:
            raise DiagnosisError(str(problem))
    return depths


def read_layer1(paths):
    """{sample: row} of the tables that check_roundtrip.py writes (tab-separated, with its column names)."""
    rows = {}
    for path in paths:
        try:
            with open(path, newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                for row in reader:
                    if row.get("sample"):
                        rows[row["sample"]] = row
                if not reader.fieldnames or "in_own" not in reader.fieldnames:
                    raise DiagnosisError("%s is not a table of check_roundtrip.py (no in_own column)" % path)
        except OSError as problem:
            raise DiagnosisError("cannot read %s: %s" % (path, problem.strerror or problem))
    return rows


def row_of(tally, january=None, layer1=None):
    counts, model = tally.counts, tally.model
    row = {name: counts[name] for name in COLUMNS if name in counts}
    row.update(sample=model.sample, tile=model.own.number)
    for name in COLUMNS:
        row.setdefault(name, 0)
    row["january_depth"] = "" if january is None else january
    row["depth_difference"] = "" if january is None else row["predicted_depth"] - january
    row["layer1_matches"] = ""
    if layer1 is not None:
        # in the real run the pairs that no tile takes, the unmapped ones too, are in the off-tile files
        seen = (int(layer1["in_own"]), int(layer1["in_other"]), int(layer1["in_off_tile"]))
        here = (row["lies_in_own"], row["lies_in_partner"], row["lies_in_off_tile"] + row["unmapped"])
        row["layer1_matches"] = "yes" if seen == here else "no"
    return row


def format_table(rows, columns):
    cells = [columns] + [[str(row[name]) for name in columns] for row in rows]
    widths = [max(len(line[number]) for line in cells) for number in range(len(columns))]
    return "\n".join("  ".join(cell.rjust(width) for cell, width in zip(line, widths)) for line in cells)


def percent(part, whole):
    return "%.2f%%" % (100.0 * part / whole) if whole else "0.00%"


def number(value):
    return format(value, ",")


def summary_lines(rows, shapes, top):
    total = Counter()
    for row in rows:
        for name in COLUMNS:
            if isinstance(row[name], int):
                total[name] += row[name]
    pairs, predicted = total["pairs"], total["predicted_depth"]
    lines = ["", "%d samples, %s pairs, %s with an unaligned mate; tileseq_mut would count %s of them (predicted depth)."
             % (len(rows), number(pairs), number(total["unmapped"]), number(predicted))]
    given = [row for row in rows if row["january_depth"] != ""]
    if given:
        differing = [row for row in given if row["depth_difference"] != 0]
        which = "; different in " + ", ".join("%s (%+d)" % (row["sample"], row["depth_difference"]) for row in differing)
        lines.append("Predicted depth against January's final read-depth: equal in %d of %d samples%s"
                     % (len(given) - len(differing), len(given), which if differing else "."))
    lines.append("The copy of the test in tileseq_demux and the independent one disagree on %d pairs."
                 % total["copy_disagrees"])
    compared = [row for row in rows if row["layer1_matches"] != ""]
    if compared:
        wrong = [row["sample"] for row in compared if row["layer1_matches"] == "no"]
        lines.append("The lies-in decisions of this tool against the real run (--layer1): equal in %d of %d samples%s"
                     % (len(compared) - len(wrong), len(compared), "; different in " + ", ".join(wrong) if wrong else "."))
    lines += [
        "",
        "The lies-in rule writes %s pairs to the sample's own tile (%s of the pairs), %s to the partner's tile, "
        "%s to no tile."
        % (number(total["lies_in_own"]), percent(total["lies_in_own"], pairs), number(total["lies_in_partner"]),
           number(total["lies_in_off_tile"])),
        "Pairs that tileseq_mut counts and the lies-in rule does not write to the sample's tile (the gap): %s, %s of the "
        "predicted depth." % (number(total["in_gap"]), percent(total["in_gap"], predicted)),
        "  recovered by the proposed rule (a mate overlaps the tile): %s; %s of them show a difference from the reference "
        "(an upper bound on variants)." % (number(total["recovered"]), number(total["recovered_with_difference"])),
        "  depth-only (no mate overlaps the tile): %s, of which %s lie in the partner's tile and %s elsewhere."
        % (number(total["depth_only"]), number(total["depth_only_partner"]), number(total["depth_only_other"])),
        "Depth that the proposed rule would give the own tile files: %s of %s, which is %s short of what tileseq_mut counts."
        % (number(total["proposed_counted"]), number(predicted), number(predicted - total["proposed_counted"])),
        "The proposed rule would also write %s pairs that tileseq_mut would not count, and %s pairs to two tiles of "
        "their job."
        % (number(total["proposed_not_counted"]), number(total["to_both_tiles"]))]
    if total["assigned_not_counted"]:
        lines.append("WARNING: %d pairs are written to the own tile by lies-in and are not counted by the model."
                     % total["assigned_not_counted"])
    if shapes:
        lines += ["", "How the pairs of the gap lie (region of the pair; the regions of R1 / R2):"]
        for (kind, region, how), pairs_like_this in shapes.most_common(top):
            lines.append("  %-10s the pair lies %-8s  R1/R2 %-16s %s" % (kind, region, how, number(pairs_like_this)))
    return lines


REGION_COLUMNS = ["sample", "tile", "category", "the_pair_lies", "relation", "pairs"]


def write_regions(path, regions):
    """Where the pairs lie: a row for each sample, kind of pair (own, recovered, depth_only, not_counted) and tile."""
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(REGION_COLUMNS)
        for key, number in sorted(regions.items(), key=lambda item: tuple(str(part) for part in item[0])):
            writer.writerow(list(key) + [number])


def write_tsv(path, columns, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([row[name] for name in columns])


def diagnose(sheet_path, raw_dir, work, samples=None, january=None, layer1=(), threads=1, keep=False, bowtie2="bowtie2",
             bowtie2_build="bowtie2-build", table=None, shapes_table=None, top=12, show=print, regions_table=None):
    """Runs the diagnostic and returns the exit status."""
    try:
        sheet = SheetReader().read(sheet_path)
    except (OSError, SheetError) as problem:
        raise DiagnosisError("the sheet cannot be used: %s" % problem)
    if os.path.exists(work):
        raise DiagnosisError("%s exists: give a new folder" % work)
    if not os.path.isdir(raw_dir):
        raise DiagnosisError("the raw folder does not exist: %s" % raw_dir)
    samples = list(samples) if samples else list(sheet.samples)
    unknown = [sample for sample in samples if sample not in sheet.samples]
    if unknown:
        raise DiagnosisError("not in the sheet: %s" % ", ".join(unknown))
    try:
        files = {sample: (raw_file(raw_dir, sample, 1), raw_file(raw_dir, sample, 2)) for sample in samples}
    except CheckError as problem:
        raise DiagnosisError(str(problem))
    depths = january_depths(january, samples) if january else {}
    layer1_rows = read_layer1(layer1) if layer1 else {}
    os.makedirs(work)
    rows, shapes, regions = [], Counter(), Counter()
    try:
        try:
            prefix = ReferenceIndex(sheet.sequence, os.path.join(work, "index"), builder=bowtie2_build).build()
        except AlignerError as problem:
            raise DiagnosisError(str(problem))
        for sample in samples:
            sams = [os.path.join(work, "%s_R%d.sam" % (sample, mate)) for mate in (1, 2)]
            for mate in (1, 2):
                align(prefix, files[sample][mate - 1], mate, sams[mate - 1], threads, bowtie2)
            tally = tally_sample(Model(sheet, sample), sams[0], sams[1])
            if not keep:
                for sam in sams:
                    os.remove(sam)
            rows.append(row_of(tally, depths.get(sample), layer1_rows.get(sample)))
            shapes.update(tally.shapes)
            for (category, region, relation), number in tally.regions.items():
                regions[(sample, rows[-1]["tile"], category, region, relation)] += number
            show("sample %s: %s pairs done" % (sample, format(rows[-1]["pairs"], ",")))
    finally:
        if not keep:
            shutil.rmtree(work, ignore_errors=True)
    show("")
    show(format_table(rows, ["sample", "tile", "pairs", "unmapped", "january_depth", "predicted_depth", "depth_difference",
                             "lies_in_own", "in_gap", "recovered", "depth_only", "to_both_tiles"]))
    for line in summary_lines(rows, shapes, top):
        show(line)
    if table:
        write_tsv(table, COLUMNS, rows)
    if shapes_table:
        with open(shapes_table, "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["kind", "the_pair_lies", "r1_r2", "pairs"])
            for (kind, region, how), number in shapes.most_common():
                writer.writerow([kind, region, how, number])
    if regions_table:
        write_regions(regions_table, regions)
    broken = (any(row["copy_disagrees"] for row in rows) or any(row["depth_difference"] not in ("", 0) for row in rows)
              or any(row["layer1_matches"] == "no" for row in rows) or any(row["assigned_not_counted"] for row in rows))
    return 1 if broken else 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sheet", required=True, help="the parameter sheet, with its Index Samples section")
    parser.add_argument("--raw", required=True, help="the folder of the original FASTQ files, one sample each")
    parser.add_argument("--work", required=True, help="a new folder for the index and the SAM files")
    parser.add_argument("--january", help="a tileseq_mut run folder with counts_sample_<id>.csv, for the final read-depth")
    parser.add_argument("--layer1", nargs="*", default=[], help="tables of check_roundtrip.py for the lies-in rule")
    parser.add_argument("--samples", nargs="*", help="the samples to look at (default: all of the sheet)")
    parser.add_argument("--threads", type=int, default=1, help="threads for each bowtie2")
    parser.add_argument("--table", help="write the numbers of every sample to this tab-separated file")
    parser.add_argument("--shapes", help="write how the pairs of the gap lie to this tab-separated file")
    parser.add_argument("--regions", help="write the tile that the pairs lie in, by sample and kind of pair, to this file")
    parser.add_argument("--top", type=int, default=12, help="how many shapes to print")
    parser.add_argument("--keep", action="store_true", help="keep the work folder")
    parser.add_argument("--bowtie2", default="bowtie2")
    parser.add_argument("--bowtie2-build", default="bowtie2-build")
    args = parser.parse_args(argv)
    try:
        return diagnose(args.sheet, args.raw, args.work, args.samples, args.january, args.layer1, args.threads, args.keep,
                        args.bowtie2, args.bowtie2_build, args.table, args.shapes, args.top, regions_table=args.regions)
    except DiagnosisError as problem:
        print("check_depth_model: %s" % problem, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())