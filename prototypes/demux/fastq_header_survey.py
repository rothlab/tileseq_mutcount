#!/usr/bin/env python
"""Can anything in the FASTQ files tell the samples of a pool apart? (ticket 3.8, an exploration)

    python fastq_header_survey.py anatomy FILE [FILE ...] [--records N]
    python fastq_header_survey.py classes --raw R1_FILE --class NAME=FILE [--class NAME=FILE ...] [--min-class N]
    python fastq_header_survey.py roundtrip --sheet POOL_SHEET --raw RAW_DIR --demux DEMUX_DIR --sample ID [--min-class N]

anatomy    what the header of each file holds (run, flowcell, lane, flowcell tile, x, y, read, filter, control, index), how
           many values each field takes, and which fields differ from file to file. Use it on the original files of
           several samples to see what, besides the index, tells one sample's file from another's.

classes    the experiment. RAW is an R1 file whose pairs all belong to one sample (a sample that was never pooled), and the
           --class files are R1 files that say where tileseq_demux put those pairs (own tile, the other tile, off-tile; give
           a name more than once to join files). Each pair of RAW is labelled by the first class that holds its name. The
           first --class is the reference: the pairs that belong where they were put. Each other class (the strays) is
           compared with it, field by field. Nothing here changes a file.

roundtrip  the same experiment for a sample of a round trip (ticket 2.8): the classes are found as check_roundtrip.py finds
           them. own is the sample's tile file, partner the tile files of the other samples of its group, off the group's
           off-tile file. SHEET, RAW and DEMUX are the --sheet, --raw and --demux of check_roundtrip.py.

A field separates a stray class from the reference when the two differ by an effect that matters and by more than chance:
for a field with values, Cramer's V of at least 0.10 and a p-value below 0.001 (values seen fewer than 10 times in the two
classes together, or expected fewer than 5 times in the smaller class, are pooled first, because V is inflated by many sparse
values: 100 pairs over 14 flowcell tiles give V near 0.18 with nothing going on; and when the expected counts stay below
5 the p-value is found by permutation, because the chi-square one is far too small: see the tests); for x, y and
the mean quality, a Kolmogorov-Smirnov distance of at least 0.15 and above its 0.1% critical value. The survey is a screen
and not a proof.
The index is also compared as a distance (mismatches) to the reference's commonest index, because a pair that landed in a
file through a read error in the index would show it. A class of fewer than --min-class pairs (30) is reported and not
judged. A difference that is more than chance but under the limit is reported as 'weak'.

If no field separates the classes, nothing in the files can be used to tell a stray from a pair that belongs: the stray
looks, for every field here, like a genuine pair. That is the answer to the question; it does not need to be a 'no'.

Memory: the read names of the class files are held in memory (about 100 bytes a pair). The tool is meant for one raw sample
of a test (100,000 to a few million pairs), not for a whole plate. Python 3.7, standard library only.
"""
import argparse
import bisect
import gzip
import math
import os
import random
import sys
from collections import Counter, OrderedDict

HEADER_KEYS = ("instrument", "run", "flowcell", "lane", "tile", "x", "y")
CATEGORICAL = ("instrument", "run", "flowcell", "lane", "tile", "read", "filtered", "control", "index")
V_LIMIT = 0.10
D_LIMIT = 0.15
ALPHA = 0.001
MIN_CLASS = 30
TOP_VALUES = 3
RARE = 10
EXPECTED_MIN = 5.0
PERMUTATIONS = 2000


class SurveyError(Exception):
    """The survey cannot be made; the message says what to change."""


# ---- reading ---------------------------------------------------------------------------------------------------------

def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def records(path):
    """(header, sequence, quality) of each record of a FASTQ file, without the line ends."""
    number = 0
    try:
        with open_text(path) as handle:
            while True:
                header = handle.readline()
                if not header:
                    return
                sequence, plus, quality = handle.readline(), handle.readline(), handle.readline()
                number += 1
                if not header.startswith("@") or not plus.startswith("+") or not quality:
                    raise SurveyError("%s: record %d is not FASTQ" % (path, number))
                yield header.rstrip("\n"), sequence.rstrip("\n"), quality.rstrip("\n")
    except (OSError, EOFError) as problem:
        raise SurveyError("%s cannot be read: %s" % (path, problem))


def read_id(header):
    """The name of the pair: the first word of the header, without the '@' and a final /1 or /2."""
    name = header[1:].split()[0] if header[1:].split() else ""
    return name[:-2] if name[-2:] in ("/1", "/2") else name


def parse_header(header):
    """The fields of a Casava 1.8 header (name:run:flowcell:lane:tile:x:y read:filtered:control:index); {} for any other."""
    text = header[1:] if header.startswith("@") else header
    name, _, comment = text.partition(" ")
    fields = {}
    parts = name.split(":")
    if len(parts) == 7 and all(part.isdigit() for part in parts[4:]):
        fields.update(zip(HEADER_KEYS, parts))
    pieces = comment.split(":", 3)
    if len(pieces) == 4 and pieces[0].isdigit():
        fields.update(read=pieces[0], filtered=pieces[1], control=pieces[2], index=pieces[3])
    return fields


def mean_quality(quality):
    return (sum(ord(character) for character in quality) / len(quality) - 33) if quality else 0.0


def index_distance(index, reference):
    """Mismatches between two index strings of the same layout; None when they cannot be compared."""
    if reference is None or len(index) != len(reference):
        return None
    return sum(1 for a, b in zip(index, reference) if a != b)


# ---- statistics ------------------------------------------------------------------------------------------------------

def gamma_q(a, x):
    """The regularised upper incomplete gamma function Q(a, x), by the series or the continued fraction."""
    if x <= 0:
        return 1.0
    prefix = math.exp(-x + a * math.log(x) - math.lgamma(a))
    if x < a + 1:
        term = total = 1.0 / a
        n = a
        for _ in range(2000):
            n += 1
            term *= x / n
            total += term
            if abs(term) < abs(total) * 1e-14:
                break
        return max(0.0, 1.0 - total * prefix)
    tiny = 1e-300
    b = x + 1.0 - a
    c, d = 1.0 / tiny, 1.0 / b
    h = d
    for i in range(1, 2000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        d = tiny if abs(d) < tiny else d
        c = b + an / c
        c = tiny if abs(c) < tiny else c
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-14:
            break
    return prefix * h


def pool_rare(rows, minimum=RARE):
    """The rows with every value seen fewer than `minimum` times in all rows together replaced by one '(rare)' value."""
    total = Counter()
    for row in rows:
        total.update(row)
    pooled = []
    for row in rows:
        new = Counter()
        for value, count in row.items():
            new["(rare)" if total[value] < minimum else value] += count
        pooled.append(new)
    return pooled


def pool_sparse(rows, minimum=EXPECTED_MIN):
    """The rows with each value that is expected fewer than `minimum` times in the smallest row pooled into '(sparse)'."""
    totals = [sum(row.values()) for row in rows]
    sizes = [size for size in totals if size > 0]
    if len(rows) < 2 or not sizes:
        return rows
    grand = float(sum(totals))
    column = Counter()
    for row in rows:
        column.update(row)
    keep = set(value for value, count in column.items() if min(sizes) * count / grand >= minimum)
    pooled = []
    for row in rows:
        new = Counter()
        for value, count in row.items():
            new[value if value in keep else "(sparse)"] += count
        pooled.append(new)
    return pooled


def permutation_p(rows, values, observed, seed=20260101):
    """P-value of a chi-square of two rows by drawing the smaller row again and again from the pooled counts."""
    small, big = sorted(rows, key=lambda row: sum(row.values()))
    n_small, n_big = sum(small.values()), sum(big.values())
    total = n_small + n_big
    column = [small.get(value, 0) + big.get(value, 0) for value in values]
    cumulative, running = [], 0
    for count in column:
        running += count
        cumulative.append(running)
    generator = random.Random(seed)
    at_least = 0
    for _ in range(PERMUTATIONS):
        drawn = [0] * len(values)
        for index in generator.sample(range(total), n_small):
            drawn[bisect.bisect_right(cumulative, index)] += 1
        chi2 = 0.0
        for count, drawn_count in zip(column, drawn):
            if count:
                expected_small = n_small * count / float(total)
                expected_big = n_big * count / float(total)
                chi2 += ((drawn_count - expected_small) ** 2 / expected_small
                         + (count - drawn_count - expected_big) ** 2 / expected_big)
        if chi2 >= observed - 1e-9:
            at_least += 1
    return (at_least + 1.0) / (PERMUTATIONS + 1)


def association(rows):
    """Cramer's V and a p-value of the table whose rows are Counters of the same kind of value. V is 0 when the rows are
    alike and 1 when they never share a value. Rare values are pooled; the p-value is the chi-square one when every
    expected count is 5 or more, and a permutation one when it is not (two rows), because the chi-square one is far too
    small then."""
    rows = [row for row in pool_sparse(pool_rare([Counter(row) for row in rows])) if sum(row.values()) > 0]
    values = sorted(set().union(*[set(row) for row in rows])) if rows else []
    if len(rows) < 2 or len(values) < 2:
        return dict(v=0.0, chi2=0.0, df=0, p=1.0)
    total = float(sum(sum(row.values()) for row in rows))
    column = {value: sum(row.get(value, 0) for row in rows) for value in values}
    chi2, smallest = 0.0, None
    for row in rows:
        size = sum(row.values())
        for value in values:
            expected = size * column[value] / total
            smallest = expected if smallest is None else min(smallest, expected)
            chi2 += (row.get(value, 0) - expected) ** 2 / expected
    df = (len(rows) - 1) * (len(values) - 1)
    v = math.sqrt(chi2 / (total * (min(len(rows), len(values)) - 1)))
    if len(rows) == 2 and smallest < EXPECTED_MIN:
        p = permutation_p(rows, values, chi2)
    else:
        p = gamma_q(df / 2.0, chi2 / 2.0)
    return dict(v=v, chi2=chi2, df=df, p=p)


def cramers_v(rows):
    return association(rows)["v"]


def ks_distance(first, second):
    """The largest gap between the two cumulative distributions."""
    if not first or not second:
        return 0.0
    first, second = sorted(first), sorted(second)
    gap = 0.0
    for value in sorted(set(first) | set(second)):
        gap = max(gap, abs(bisect.bisect_right(first, value) / float(len(first))
                           - bisect.bisect_right(second, value) / float(len(second))))
    return gap


def ks_critical(n_first, n_second, alpha=ALPHA):
    return math.sqrt(-0.5 * math.log(alpha / 2.0)) * math.sqrt((n_first + n_second) / float(n_first * n_second))


# ---- what a class holds ----------------------------------------------------------------------------------------------

class ClassData:
    """The header fields, lengths and qualities of the pairs of one class."""

    def __init__(self):
        self.n = 0
        self.cat = {field: Counter() for field in CATEGORICAL}
        self.length = Counter()
        self.num = {"x": [], "y": [], "quality": []}

    def add(self, header, sequence, quality):
        self.n += 1
        fields = parse_header(header)
        for field in CATEGORICAL:
            if field in fields:
                self.cat[field][fields[field]] += 1
        for field in ("x", "y"):
            if field in fields:
                self.num[field].append(int(fields[field]))
        self.length[str(len(sequence))] += 1
        self.num["quality"].append(mean_quality(quality))

    def distances(self, reference_index):
        """Counter of the index mismatches to the reference's commonest index ('?' when they cannot be compared)."""
        result = Counter()
        for index, count in self.cat["index"].items():
            distance = index_distance(index, reference_index)
            result["?" if distance is None else str(min(distance, 3)) + ("+" if distance >= 3 else "")] += count
        return result


def modal(counter):
    return counter.most_common(1)[0][0] if counter else None


def label_names(classes):
    """({read name: class name}, how many names were in two classes) for an ordered mapping class name -> R1 files."""
    labels, twice = {}, 0
    for name, paths in classes.items():
        for path in paths:
            for header, _, _ in records(path):
                key = read_id(header)
                if key in labels and labels[key] != name:
                    twice += 1
                else:
                    labels.setdefault(key, name)
    return labels, twice


def survey(raw_path, classes, min_class=MIN_CLASS):
    """The comparison of every class with the first one. Returns a dict with the sizes, the table rows and the verdict."""
    labels, twice = label_names(classes)
    data = OrderedDict((name, ClassData()) for name in classes)
    unlabelled = 0
    for header, sequence, quality in records(raw_path):
        name = labels.get(read_id(header))
        if name is None:
            unlabelled += 1
        else:
            data[name].add(header, sequence, quality)
    reference_name = next(iter(classes))
    reference = data[reference_name]
    if reference.n == 0:
        raise SurveyError("no pair of %s is in the reference class %r: check the files and the names"
                          % (raw_path, reference_name))
    reference_index = modal(reference.cat["index"])
    rows = []
    for name, other in data.items():
        if name == reference_name:
            continue
        judged = other.n >= min_class
        for field in CATEGORICAL + ("length", "index_distance"):
            if field == "length":
                left, right = reference.length, other.length
            elif field == "index_distance":
                left, right = reference.distances(reference_index), other.distances(reference_index)
            else:
                left, right = reference.cat[field], other.cat[field]
            if not left and not right:
                continue
            test = association([left, right])
            rows.append(dict(field=field, kind="values", cls=name, n=other.n, measure="V", value=test["v"], limit=V_LIMIT,
                             p=test["p"], judged=judged, separates=judged and test["v"] >= V_LIMIT and test["p"] < ALPHA,
                             weak=judged and test["v"] < V_LIMIT and test["p"] < ALPHA,
                             top=(left.most_common(TOP_VALUES), right.most_common(TOP_VALUES)), whole=(left, right)))
        for field in ("x", "y", "quality"):
            left, right = reference.num[field], other.num[field]
            if not left or not right:
                continue
            value = ks_distance(left, right)
            limit = max(D_LIMIT, ks_critical(len(left), len(right)))
            crit = ks_critical(len(left), len(right))
            rows.append(dict(field=field, kind="number", cls=name, n=other.n, measure="D", value=value, limit=limit,
                             p=None, judged=judged, separates=judged and value >= limit,
                             weak=judged and crit <= value < limit, top=None, whole=None))
    separating = [(row["field"], row["cls"]) for row in rows if row["separates"]]
    weak = [(row["field"], row["cls"]) for row in rows if row["weak"]]
    sizes = OrderedDict((name, item.n) for name, item in data.items())
    return dict(reference=reference_name, sizes=sizes, unlabelled=unlabelled,
                twice=twice, rows=rows, separating=separating, weak=weak, reference_index=reference_index,
                too_small=[name for name, item in data.items() if name != reference_name and item.n < min_class])


def shares(counter):
    """'0: 96.6%, 1: 3.2%' for a Counter of values, in order of the value."""
    total = float(sum(counter.values())) or 1.0
    return ", ".join("%s: %.1f%%" % (value, 100.0 * counter[value] / total) for value in sorted(counter))


def format_survey(result, raw_path):
    lines = ["raw file: %s" % raw_path,
             "classes (where tileseq_demux put each pair of the raw file; the first is the reference):"]
    for name, size in result["sizes"].items():
        lines.append("  %-12s %10s%s" % (name, format(size, ","), "   <- reference" if name == result["reference"] else ""))
    lines.append("  pairs of the raw file in no class: %s; names in two classes: %s" % (format(result["unlabelled"], ","),
                                                                                    format(result["twice"], ",")))
    lines.append("  the reference's commonest index: %s" % result["reference_index"])
    lines += ["", "%-15s %-8s %8s  %-3s %7s %7s %9s  %s" % ("field", "class", "n", "", "value", "limit", "p", "separates")]
    for row in result["rows"]:
        verdict = "YES" if row["separates"] else ("weak" if row["weak"] else ("no" if row["judged"] else "too few pairs"))
        p_text = "-" if row["p"] is None else "%.1e" % row["p"]
        lines.append("%-15s %-8s %8s  %-3s %7.3f %7.3f %9s  %s"
                     % (row["field"], row["cls"][:8], format(row["n"], ","), row["measure"], row["value"], row["limit"],
                        p_text, verdict))
    for row in result["rows"]:
        if row["field"] in ("index", "tile") and row["top"]:
            lines.append("  %s, %s: reference %s | %s %s"
                         % (row["field"], row["cls"], row["top"][0], row["cls"], row["top"][1]))
        if row["field"] == "index_distance" and row["whole"]:
            lines.append("  index mismatches, %s: reference %s | %s %s" % (row["cls"], shares(row["whole"][0]), row["cls"],
                                                                         shares(row["whole"][1])))
    lines.append("")
    if result["separating"]:
        lines.append("FIELDS THAT SEPARATE a class from the reference: %s" %
                     ", ".join("%s (%s)" % pair for pair in result["separating"]))
    else:
        lines.append("No field separates any judged class from the reference: for everything compared here a stray "
                     "looks like a genuine pair.")
    if result["weak"]:
        lines.append("Weak differences (more than chance, below the limit): %s."
                     % ", ".join("%s (%s)" % pair for pair in result["weak"]))
    if result["too_small"]:
        lines.append("Classes with too few pairs to judge: %s." % ", ".join(result["too_small"]))
    return "\n".join(lines)


# ---- anatomy ---------------------------------------------------------------------------------------------------------

def anatomy(paths, limit):
    """{path: {'first': [headers], 'fields': {field: Counter}, 'n': pairs read}} for the first `limit` records."""
    result = OrderedDict()
    for path in paths:
        info = {"first": [], "fields": {field: Counter() for field in CATEGORICAL}, "n": 0}
        for header, _, _ in records(path):
            if len(info["first"]) < 2:
                info["first"].append(header)
            for field, value in parse_header(header).items():
                if field in info["fields"]:
                    info["fields"][field][value] += 1
            info["n"] += 1
            if info["n"] >= limit:
                break
        result[path] = info
    return result


def format_anatomy(result):
    lines = []
    for path, info in result.items():
        lines.append("%s (%s records read)" % (path, format(info["n"], ",")))
        lines += ["  " + header for header in info["first"]]
        for field in CATEGORICAL:
            counter = info["fields"][field]
            if counter:
                top = ", ".join("%s %.1f%%" % (value, 100.0 * count / info["n"])
                                for value, count in counter.most_common(TOP_VALUES))
                lines.append("  %-10s %6d distinct   %s" % (field, len(counter), top))
        lines.append("")
    varying = []
    for field in CATEGORICAL:
        tops = set(modal(info["fields"][field]) for info in result.values() if info["fields"][field])
        if len(tops) > 1:
            varying.append(field)
    lines.append("fields whose commonest value differs between the files: %s" % (", ".join(varying) if varying else "none"))
    return "\n".join(lines)


# ---- the classes of a round trip -------------------------------------------------------------------------------------

def roundtrip_classes(group, sample, raw_dir, demux_dir, naming):
    """(raw R1 path, ordered mapping class -> paths) for one sample of a group, with the file names of tileseq_demux."""
    hits = sorted(name for name in os.listdir(raw_dir)
                  if name.endswith(naming.SUFFIX) and naming.is_mate_file(name, sample, 1))
    if len(hits) != 1:
        raise SurveyError("sample %s: %d R1 files in %s (exactly one is needed)" % (sample, len(hits), raw_dir))
    members = list(group.members)
    if sample not in members:
        raise SurveyError("sample %s is not in the group of %s" % (sample, group.shared))
    classes = OrderedDict()
    classes["own"] = [os.path.join(demux_dir, naming.tile_file_name(sample, 1))]
    others = [os.path.join(demux_dir, naming.tile_file_name(other, 1)) for other in members if other != sample]
    if others:
        classes["partner"] = others
    if hasattr(naming, "off_tile_file_name"):
        off = os.path.join(demux_dir, naming.off_tile_file_name(group.shared, 1))
        found = [off] if os.path.isfile(off) else []
    else:
        found = sorted(os.path.join(demux_dir, name) for name in os.listdir(demux_dir)
                       if name.startswith(group.shared + "_") and "off_tile" in name and "_R1_" in name
                       and name.endswith(naming.SUFFIX))
    if found:
        classes["off"] = found
    for paths in classes.values():
        for path in paths:
            if not os.path.isfile(path):
                raise SurveyError("cannot find %s" % path)
    return os.path.join(raw_dir, hits[0]), classes


def parse_class_options(options):
    classes = OrderedDict()
    for option in options:
        name, separator, path = option.partition("=")
        if not separator or not name or not path:
            raise SurveyError("--class wants NAME=FILE, not %r" % option)
        classes.setdefault(name, []).append(path)
    return classes


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="mode")
    one = sub.add_parser("anatomy")
    one.add_argument("files", nargs="+")
    one.add_argument("--records", type=int, default=20000)
    two = sub.add_parser("classes")
    two.add_argument("--raw", required=True)
    two.add_argument("--class", dest="classes", action="append", required=True)
    two.add_argument("--min-class", type=int, default=MIN_CLASS)
    three = sub.add_parser("roundtrip")
    for flag in ("--sheet", "--raw", "--demux", "--sample"):
        three.add_argument(flag, required=True)
    three.add_argument("--min-class", type=int, default=MIN_CLASS)
    args = parser.parse_args(argv)
    try:
        if args.mode == "anatomy":
            print(format_anatomy(anatomy(args.files, args.records)))
        elif args.mode == "classes":
            print(format_survey(survey(args.raw, parse_class_options(args.classes), args.min_class), args.raw))
        elif args.mode == "roundtrip":
            sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
            from TileSeqDemux import naming  # noqa: E402
            from TileSeqDemux.sheet import SheetError, SheetReader  # noqa: E402
            try:
                with open(args.sheet, newline="") as handle:
                    sheet = SheetReader().parse(handle.read(), args.sheet)
            except SheetError as problem:
                raise SurveyError("the sheet is refused by tileseq_demux's reader: %s" % problem)
            group = next((g for g in sheet.groups if args.sample in g.members), None)
            if group is None:
                raise SurveyError("sample %s is in no index group of the sheet" % args.sample)
            raw_path, classes = roundtrip_classes(group, args.sample, args.raw, args.demux, naming)
            print(format_survey(survey(raw_path, classes, args.min_class), raw_path))
        else:
            parser.print_usage()
            return 2
    except SurveyError as problem:
        print("fastq_header_survey: %s" % problem, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())