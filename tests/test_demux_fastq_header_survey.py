"""Tests of prototypes/demux/fastq_header_survey.py (ticket 3.8: can anything in the FASTQ files tell the samples of a pool
apart?).

The statistics are checked against values worked out by hand; the survey is checked on FASTQ files made here, in which one
thing is planted to differ between the genuine pairs and the strays (the flowcell tile, the index, x, the quality, the length)
and must be found, and on strays drawn from the same distributions, which must not be flagged. No file of the real runs is
used, and the package of tileseq_demux is not needed: the file names of a round trip are given by a fake naming module.
"""
import ast
import contextlib
import gzip
import io
import os
import random
import shutil
import sys
import tempfile
import unittest
from collections import Counter, OrderedDict
from types import SimpleNamespace

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "prototypes", "demux"))

import fastq_header_survey as S  # noqa: E402

GENUINE_INDEX = "ATCACGAT+TCGCCTTA"


def header(tile=1101, x=5000, y=7000, index=GENUINE_INDEX, read=1, run=12, flowcell="000000000-ABCDE", lane=1):
    return "@M01234:%d:%s:%d:%d:%d:%d %d:N:0:%s" % (run, flowcell, lane, tile, x, y, read, index)


def record(name_header, length=100, quality="I"):
    return "%s\n%s\n+\n%s\n" % (name_header, "A" * length, quality * length)


def write_fastq(path, headers, length=100, quality="I"):
    with gzip.open(path, "wt") as handle:
        for item in headers:
            handle.write(record(item, length, quality))


def pairs(rng, count, tile=None, x=None, y=None, index=GENUINE_INDEX):
    """`count` headers: x, y and the flowcell tile are drawn unless they are given (x and y as functions of the generator)."""
    return [header(tile=tile if tile is not None else rng.randrange(1101, 1115), x=x(rng) if x else rng.randrange(1000, 20000),
                   y=y(rng) if y else rng.randrange(1000, 20000), index=index) for _ in range(count)]


def unique(headers, start=0):
    """The headers themselves, after checking that no read name repeats (random x and y make a repeat very unlikely)."""
    names = [S.read_id(text) for text in headers]
    assert len(set(names)) == len(names), "the planted headers repeat a read name: change the seed"
    return headers


class Workspace(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.folder, True)

    def path(self, name):
        return os.path.join(self.folder, name)

    def fastq(self, name, headers, **kwargs):
        write_fastq(self.path(name), headers, **kwargs)
        return self.path(name)

    def experiment(self, strays, genuine=600, stray_length=100, stray_quality="I", seed=3):
        """A raw file of `genuine` pairs of the reference class 'own' and the given stray headers (class 'partner')."""
        rng = random.Random(seed)
        own = pairs(rng, genuine)
        stray = list(strays)
        unique(own + stray)
        raw = self.path("raw.fastq.gz")
        with gzip.open(raw, "wt") as handle:
            for item in own:
                handle.write(record(item))
            for item in stray:
                handle.write(record(item, stray_length, stray_quality))
        write_fastq(self.path("own.fastq.gz"), own)
        write_fastq(self.path("partner.fastq.gz"), stray, length=stray_length, quality=stray_quality)
        return raw, OrderedDict([("own", [self.path("own.fastq.gz")]), ("partner", [self.path("partner.fastq.gz")])])


class TestHeaderParser(unittest.TestCase):
    def test_a_casava_18_header_with_two_indexes_gives_every_field(self):
        fields = S.parse_header(header(tile=1102, x=15589, y=1332, index="ATCACGAT+TCGCCTTA"))
        self.assertEqual(fields, dict(instrument="M01234", run="12", flowcell="000000000-ABCDE", lane="1", tile="1102",
                                      x="15589", y="1332", read="1", filtered="N", control="0", index="ATCACGAT+TCGCCTTA"))

    def test_the_index_may_be_a_single_sequence_or_a_sample_number(self):
        self.assertEqual(S.parse_header(header(index="ACGT"))["index"], "ACGT")
        self.assertEqual(S.parse_header(header(index="1"))["index"], "1")

    def test_a_read_two_header_is_read_two(self):
        self.assertEqual(S.parse_header(header(read=2))["read"], "2")

    def test_the_filter_flag_and_the_control_number_are_kept(self):
        fields = S.parse_header("@M1:1:FC:1:1101:10:20 1:Y:6:ACGT")
        self.assertEqual((fields["filtered"], fields["control"]), ("Y", "6"))

    def test_an_old_style_header_gives_no_fields_and_does_not_fail(self):
        self.assertEqual(S.parse_header("@HWUSI-EAS100R:6:73:941:1973#0/1"), {})

    def test_a_header_with_no_comment_gives_only_the_name_fields(self):
        fields = S.parse_header("@M1:1:FC:1:1101:10:20")
        self.assertEqual(fields["tile"], "1101")
        self.assertNotIn("index", fields)

    def test_a_name_with_text_where_a_number_should_be_is_not_taken_for_a_casava_header(self):
        self.assertEqual(S.parse_header("@M1:1:FC:1:tile:10:20 1:N:0:ACGT").get("tile"), None)

    def test_the_read_name_is_the_first_word_without_the_at_sign(self):
        self.assertEqual(S.read_id(header()), "M01234:12:000000000-ABCDE:1:1101:5000:7000")

    def test_a_final_slash_one_or_two_is_dropped_from_the_read_name(self):
        self.assertEqual(S.read_id("@name/1"), "name")
        self.assertEqual(S.read_id("@name/2 extra"), "name")
        self.assertEqual(S.read_id("@name/3"), "name/3")

    def test_the_mean_quality_is_the_phred_value(self):
        self.assertAlmostEqual(S.mean_quality("IIII"), 40.0)
        self.assertAlmostEqual(S.mean_quality("5I"), 30.0)
        self.assertEqual(S.mean_quality(""), 0.0)

    def test_the_index_distance_counts_mismatches_and_refuses_other_layouts(self):
        self.assertEqual(S.index_distance("ATCACGAT+TCGCCTTA", "ATCACGAT+TCGCCTTA"), 0)
        self.assertEqual(S.index_distance("ATCACGAT+TCGCCTTA", "ATCACGAA+TCGCCTTA"), 1)
        self.assertEqual(S.index_distance("TTCACGAT+TCGCCTTT", "ATCACGAT+TCGCCTTA"), 2)
        self.assertIsNone(S.index_distance("ATCACGAT", "ATCACGAT+TCGCCTTA"))
        self.assertIsNone(S.index_distance("ATCACGAT", None))


class TestStatistics(unittest.TestCase):
    def test_alike_rows_have_v_zero(self):
        self.assertAlmostEqual(S.cramers_v([Counter(a=50, b=50), Counter(a=50, b=50)]), 0.0)

    def test_rows_that_never_share_a_value_have_v_one(self):
        self.assertAlmostEqual(S.cramers_v([Counter(a=50), Counter(b=50)]), 1.0)

    def test_v_of_a_two_by_two_table_is_its_phi(self):
        # phi = (90 * 90 - 10 * 10) / sqrt(100 * 100 * 100 * 100) = 0.8
        self.assertAlmostEqual(S.cramers_v([Counter(a=90, b=10), Counter(a=10, b=90)]), 0.8)

    def test_one_value_only_or_one_row_only_is_not_a_difference(self):
        self.assertEqual(S.cramers_v([Counter(a=10), Counter(a=20)]), 0.0)
        self.assertEqual(S.cramers_v([Counter(a=10, b=5)]), 0.0)
        self.assertEqual(S.cramers_v([Counter(), Counter()]), 0.0)

    def test_the_gamma_function_gives_known_tail_probabilities(self):
        self.assertAlmostEqual(S.gamma_q(1.0, 1.0), 0.36787944, places=6)       # exp(-1): chi-square of 2 on 2 degrees
        self.assertAlmostEqual(S.gamma_q(0.5, 0.5 * 3.841459), 0.05, places=4)  # chi-square 3.841 on 1 degree of freedom
        self.assertAlmostEqual(S.gamma_q(5.0, 0.5 * 18.307), 0.05, places=3)    # 18.307 on 10 degrees
        self.assertEqual(S.gamma_q(2.0, 0.0), 1.0)

    def test_the_chi_square_of_a_known_table_has_its_known_p_value(self):
        # [[30, 20], [20, 30]]: chi-square = 100 * (30 * 30 - 20 * 20) ** 2 / (50 * 50 * 50 * 50) = 4.0 on 1 degree of freedom
        result = S.association([Counter(a=30, b=20), Counter(a=20, b=30)])
        self.assertAlmostEqual(result["chi2"], 4.0)
        self.assertEqual(result["df"], 1)
        self.assertAlmostEqual(result["p"], 0.0455, places=3)
        self.assertAlmostEqual(result["v"], 0.2)

    def test_the_p_value_of_alike_rows_is_one_and_of_different_rows_is_tiny(self):
        self.assertAlmostEqual(S.association([Counter(a=50, b=50), Counter(a=50, b=50)])["p"], 1.0, places=6)
        self.assertLess(S.association([Counter(a=90, b=10), Counter(a=10, b=90)])["p"], 1e-10)

    def test_values_seen_rarely_are_pooled_so_that_sparse_values_do_not_inflate_v(self):
        rows = [Counter({"common": 500, "e1": 1, "e2": 1, "e3": 1}), Counter({"common": 100, "e4": 1, "e5": 1, "e6": 1})]
        self.assertLess(S.association(rows)["v"], 0.1)
        pooled = S.pool_rare(rows, 10)
        self.assertEqual(sorted(pooled[0]), ["(rare)", "common"])

    def test_v_is_inflated_with_many_sparse_values_but_the_p_value_is_not(self):
        rng = random.Random(1)
        first = Counter(rng.randrange(14) for _ in range(300))
        second = Counter(rng.randrange(14) for _ in range(100))
        result = S.association([first, second])
        self.assertGreater(result["v"], 0.1)
        self.assertGreater(result["p"], 0.05)

    def sparse_reference(self, seed=4):
        """A big class with three common index values and 54 rare error variants, as the index field of a raw file."""
        rng = random.Random(seed)
        counts = {"exact": 151748, "e1": 1207, "e2": 877}
        counts.update({"r%d" % number: rng.randrange(10, 60) for number in range(54)})
        reference = Counter(counts)
        return reference, [value for value, count in reference.items() for _ in range(count)]

    def test_values_expected_fewer_than_five_times_in_the_smaller_row_are_pooled(self):
        reference, _ = self.sparse_reference()
        small = Counter({"exact": 40, "e1": 1, "r3": 1, "r4": 1})
        pooled = S.pool_sparse([reference, small])
        self.assertEqual(sorted(pooled[1]), ["(sparse)", "exact"])
        self.assertEqual(sum(pooled[0].values()), sum(reference.values()))
        self.assertEqual(pooled[1]["(sparse)"], 3)

    def test_pooling_by_expected_count_leaves_a_table_of_common_values_alone(self):
        rows = [Counter(a=500, b=300), Counter(a=250, b=150)]
        self.assertEqual(S.pool_sparse(rows), rows)

    def test_a_small_class_drawn_from_the_same_sparse_distribution_is_almost_never_called_different(self):
        reference, population = self.sparse_reference()
        rng = random.Random(9)
        flagged, largest = 0, 0.0
        for _ in range(60):
            result = S.association([reference, Counter(rng.sample(population, 43))])
            flagged += result["p"] < S.ALPHA
            largest = max(largest, result["v"])
        self.assertLessEqual(flagged, 1)       # the chi-square p-value of the old tool said 'different' in about a fifth
        self.assertLess(largest, 0.05)         # and V of the old tool reached 0.066

    def test_a_real_difference_in_a_small_class_is_still_found_when_the_values_are_sparse(self):
        reference, _ = self.sparse_reference()
        different = Counter({"exact": 3, "novel": 40})        # a value that the big class has not got
        result = S.association([reference, different])
        self.assertLess(result["p"], S.ALPHA)
        self.assertGreater(result["v"], 0.05)                  # V is small for 43 pairs against 157,000, whatever they hold
        never_shared = S.association([reference, Counter({"novel": 43})])      # pooled with the sparse values: 43 of 43 against 3%
        self.assertGreater(never_shared["v"], 0.05)
        self.assertLess(never_shared["p"], S.ALPHA)

    def test_the_permutation_p_value_is_never_zero(self):
        reference, _ = self.sparse_reference()
        self.assertGreaterEqual(S.association([reference, Counter({"exact": 3, "novel": 40})])["p"], 1.0 / (S.PERMUTATIONS + 1))

    def test_the_permutation_p_value_is_the_same_every_time_it_is_asked(self):
        reference, _ = self.sparse_reference()
        small = Counter({"exact": 41, "e1": 2})                  # a middling p-value, which a changing seed would change
        first, second = S.association([reference, small])["p"], S.association([reference, small])["p"]
        self.assertEqual(first, second)
        self.assertTrue(0.01 < first < 0.99, first)

    def test_the_table_that_association_tests_is_the_pooled_one(self):
        reference, _ = self.sparse_reference()
        result = S.association([reference, Counter({"exact": 40, "e1": 1, "r3": 1, "r4": 1})])
        self.assertEqual(result["df"], 1)                        # 'exact' and '(sparse)': two values, two rows

    def test_a_table_with_large_expected_counts_still_uses_the_chi_square_p_value(self):
        result = S.association([Counter(a=30, b=20), Counter(a=20, b=30)])
        self.assertAlmostEqual(result["p"], S.gamma_q(0.5, 2.0))

    def test_the_shares_of_a_counter_are_listed_in_order_of_the_value(self):
        self.assertEqual(S.shares(Counter({"1": 1, "0": 3})), "0: 75.0%, 1: 25.0%")

    def test_the_ks_distance_of_identical_samples_is_zero_and_of_disjoint_ones_is_one(self):
        self.assertEqual(S.ks_distance([1, 2, 3], [1, 2, 3]), 0.0)
        self.assertEqual(S.ks_distance([1, 2, 3], [7, 8, 9]), 1.0)

    def test_the_ks_distance_of_shifted_samples_is_worked_out_by_hand(self):
        self.assertAlmostEqual(S.ks_distance([1, 2, 3], [2, 3, 4]), 1.0 / 3.0)

    def test_the_ks_distance_with_an_empty_sample_is_zero(self):
        self.assertEqual(S.ks_distance([], [1]), 0.0)

    def test_the_ks_critical_value_of_two_samples_of_100_at_alpha_001(self):
        self.assertAlmostEqual(S.ks_critical(100, 100, 0.001), 1.9495 * 0.141421, places=3)

    def test_the_ks_critical_value_falls_with_the_size_of_the_samples(self):
        self.assertGreater(S.ks_critical(50, 50), S.ks_critical(500, 500))


class TestReading(Workspace):
    def test_records_gives_header_sequence_and_quality(self):
        path = self.fastq("a.fastq.gz", [header(), header(tile=1102)], length=8)
        items = list(S.records(path))
        self.assertEqual(len(items), 2)
        self.assertEqual(items[0], (header(), "A" * 8, "I" * 8))

    def test_a_plain_text_file_is_read_too(self):
        path = self.path("a.fastq")
        with open(path, "w") as handle:
            handle.write(record(header()))
        self.assertEqual(len(list(S.records(path))), 1)

    def test_a_file_that_is_not_fastq_is_refused(self):
        path = self.path("bad.fastq")
        with open(path, "w") as handle:
            handle.write(">fasta\nACGT\n")
        with self.assertRaises(S.SurveyError):
            list(S.records(path))

    def test_a_record_cut_short_is_refused(self):
        path = self.path("cut.fastq")
        with open(path, "w") as handle:
            handle.write(header() + "\nACGT\n+\n")
        with self.assertRaises(S.SurveyError):
            list(S.records(path))

    def test_a_record_whose_third_line_is_not_a_plus_is_refused(self):
        path = self.path("noplus.fastq")
        with open(path, "w") as handle:
            handle.write(header() + "\nACGT\nACGT\nIIII\n")
        with self.assertRaises(S.SurveyError):
            list(S.records(path))

    def test_a_damaged_gzip_file_is_refused_with_a_message_and_not_a_traceback(self):
        path = self.fastq("a.fastq.gz", [header()] * 50)
        with open(path, "rb") as handle:
            data = handle.read()
        with open(path, "wb") as handle:
            handle.write(data[:len(data) // 2])
        with self.assertRaises(S.SurveyError):
            list(S.records(path))

    def test_a_missing_file_is_refused_with_a_message(self):
        with self.assertRaises(S.SurveyError):
            list(S.records(self.path("nothing.fastq.gz")))

    def test_the_first_class_that_holds_a_name_labels_it_and_a_name_in_two_classes_is_counted(self):
        one = self.fastq("one.fastq.gz", [header(x=1), header(x=2)])
        two = self.fastq("two.fastq.gz", [header(x=2), header(x=3)])
        labels, twice = S.label_names(OrderedDict([("a", [one]), ("b", [two])]))
        self.assertEqual(len(labels), 3)
        self.assertEqual(labels[S.read_id(header(x=2))], "a")
        self.assertEqual(twice, 1)

    def test_several_files_of_one_class_are_joined(self):
        one = self.fastq("one.fastq.gz", [header(x=1)])
        two = self.fastq("two.fastq.gz", [header(x=2)])
        labels, twice = S.label_names(OrderedDict([("off", [one, two])]))
        self.assertEqual((len(labels), twice), (2, 0))

    def test_class_options_join_the_files_of_one_name_and_keep_the_order(self):
        classes = S.parse_class_options(["own=a.gz", "off=b.gz", "off=c.gz"])
        self.assertEqual(list(classes), ["own", "off"])
        self.assertEqual(classes["off"], ["b.gz", "c.gz"])

    def test_a_class_option_without_a_name_or_a_file_is_refused(self):
        for option in ("nothing", "=file", "name="):
            with self.assertRaises(S.SurveyError):
                S.parse_class_options([option])


class TestSurvey(Workspace):
    def run_survey(self, strays, **kwargs):
        raw, classes = self.experiment(strays, **{k: v for k, v in kwargs.items() if k != "min_class"})
        return S.survey(raw, classes, kwargs.get("min_class", S.MIN_CLASS))

    def test_strays_drawn_from_the_same_distributions_are_not_flagged(self):
        result = self.run_survey(pairs(random.Random(11), 150))
        self.assertEqual(result["separating"], [])

    def test_a_survey_with_nothing_planted_has_no_weak_difference_either(self):
        self.assertEqual(self.run_survey(pairs(random.Random(11), 150))["weak"], [])

    def test_sparse_index_errors_in_a_small_class_are_not_called_a_difference(self):
        rng = random.Random(8)

        def errors(count):
            result = []
            for _ in range(count):
                index = GENUINE_INDEX
                if rng.random() < 0.04:                   # a read error in one base of the index, anywhere
                    position = rng.choice([i for i, base in enumerate(index) if base != "+"])
                    index = index[:position] + rng.choice("ACGT".replace(index[position], "")) + index[position + 1:]
                result.append(header(tile=rng.randrange(1101, 1115), x=rng.randrange(1000, 20000), y=rng.randrange(1000, 20000),
                                     index=index))
            return result
        raw, classes = self.experiment(errors(40), genuine=600)
        rewritten = errors(3000)
        own = self.path("own3000.fastq.gz")
        write_fastq(own, rewritten)
        stray = errors(43)
        both = self.path("both.fastq.gz")
        write_fastq(both, rewritten + stray)
        write_fastq(self.path("stray43.fastq.gz"), stray)
        result = S.survey(both, OrderedDict([("own", [own]), ("partner", [self.path("stray43.fastq.gz")])]))
        self.assertNotIn(("index", "partner"), result["separating"])
        row = [row for row in result["rows"] if row["field"] == "index"][0]
        self.assertGreater(row["p"], S.ALPHA)

    def test_the_class_sizes_and_the_reference_are_reported(self):
        result = self.run_survey(pairs(random.Random(11), 150))
        self.assertEqual(result["reference"], "own")
        self.assertEqual(dict(result["sizes"]), {"own": 600, "partner": 150})
        self.assertEqual((result["unlabelled"], result["twice"]), (0, 0))
        self.assertEqual(result["reference_index"], GENUINE_INDEX)

    def test_strays_on_one_flowcell_tile_are_flagged_on_the_tile_only(self):
        result = self.run_survey(pairs(random.Random(11), 150, tile=1101))
        self.assertEqual(result["separating"], [("tile", "partner")])

    def test_strays_with_another_index_are_flagged_on_the_index_and_its_distance(self):
        result = self.run_survey(pairs(random.Random(11), 150, index="ATCACGAT+TCGCCAAA"))
        self.assertEqual(sorted(field for field, _ in result["separating"]), ["index", "index_distance"])

    def test_strays_with_one_mismatch_in_the_index_are_flagged_by_the_distance(self):
        result = self.run_survey(pairs(random.Random(11), 150, index="ATCACGAT+TCGCCTTT"))
        self.assertIn(("index_distance", "partner"), result["separating"])

    def test_strays_in_another_part_of_the_flowcell_are_flagged_on_x_and_not_on_y(self):
        result = self.run_survey(pairs(random.Random(11), 150, x=lambda rng: rng.randrange(1000, 3000)))
        self.assertEqual(result["separating"], [("x", "partner")])

    def test_strays_of_lower_quality_are_flagged_on_the_quality_only(self):
        result = self.run_survey(pairs(random.Random(11), 150), stray_quality="5")
        self.assertEqual(result["separating"], [("quality", "partner")])

    def test_strays_of_another_length_are_flagged_on_the_length_only(self):
        result = self.run_survey(pairs(random.Random(11), 150), stray_length=60)
        self.assertEqual(result["separating"], [("length", "partner")])

    def test_a_class_of_fewer_pairs_than_the_minimum_is_reported_and_not_judged(self):
        result = self.run_survey(pairs(random.Random(11), 10, tile=1101))
        self.assertEqual(result["separating"], [])
        self.assertEqual(result["too_small"], ["partner"])
        self.assertTrue(all(not row["judged"] for row in result["rows"]))

    def test_a_class_of_exactly_the_minimum_is_judged_and_one_pair_fewer_is_not(self):
        exact = self.run_survey(pairs(random.Random(11), S.MIN_CLASS, tile=1101))
        self.assertTrue(all(row["judged"] for row in exact["rows"]))
        fewer = self.run_survey(pairs(random.Random(11), S.MIN_CLASS - 1, tile=1101))
        self.assertTrue(all(not row["judged"] for row in fewer["rows"]))

    def test_a_small_difference_in_a_large_class_is_significant_but_is_not_flagged(self):
        genuine = [header(tile=1101 + (number % 2), x=1000 + number, y=1000 + number) for number in range(3600)]
        weighted = [header(tile=1101 if number % 20 < 11 else 1102, x=9000 + number, y=9000 + number) for number in range(3600)]
        raw = self.path("big.fastq.gz")
        write_fastq(raw, genuine + weighted)
        write_fastq(self.path("g.fastq.gz"), genuine)
        write_fastq(self.path("w.fastq.gz"), weighted)
        result = S.survey(raw, OrderedDict([("own", [self.path("g.fastq.gz")]), ("partner", [self.path("w.fastq.gz")])]))
        row = [row for row in result["rows"] if row["field"] == "tile"][0]
        self.assertLess(row["p"], S.ALPHA)
        self.assertLess(row["value"], S.V_LIMIT)
        self.assertNotIn(("tile", "partner"), result["separating"])
        self.assertIn(("tile", "partner"), result["weak"])
        self.assertIn("weak", S.format_survey(result, raw))

    def test_a_significant_shift_in_a_large_class_below_the_distance_limit_is_not_flagged(self):
        result = self.run_survey(pairs(random.Random(11), 3000, x=lambda rng: rng.randrange(2500, 21500)), genuine=3000)
        row = [row for row in result["rows"] if row["field"] == "x"][0]
        self.assertGreater(row["value"], S.ks_critical(3000, 3000))
        self.assertLess(row["value"], S.D_LIMIT)
        self.assertNotIn(("x", "partner"), result["separating"])
        self.assertIn(("x", "partner"), result["weak"])

    def test_a_distance_above_the_limit_that_a_small_class_could_show_by_chance_is_not_flagged(self):
        result = self.run_survey(pairs(random.Random(11), 40, x=lambda rng: rng.randrange(4500, 23500)))
        row = [row for row in result["rows"] if row["field"] == "x"][0]
        self.assertGreater(row["value"], S.D_LIMIT)
        self.assertLess(row["value"], S.ks_critical(600, 40))
        self.assertNotIn(("x", "partner"), result["separating"])

    def test_the_minimum_can_be_lowered(self):
        result = self.run_survey(pairs(random.Random(11), 40, tile=1101), min_class=10)
        self.assertIn(("tile", "partner"), result["separating"])

    def test_pairs_of_the_raw_file_in_no_class_are_counted(self):
        raw, classes = self.experiment(pairs(random.Random(11), 100))
        extra = pairs(random.Random(5), 7)
        with gzip.open(raw, "at") as handle:
            for item in extra:
                handle.write(record(item))
        self.assertEqual(S.survey(raw, classes)["unlabelled"], 7)

    def test_an_empty_reference_class_is_refused(self):
        raw, classes = self.experiment(pairs(random.Random(11), 50))
        other = self.fastq("elsewhere.fastq.gz", [header(x=77)])
        with self.assertRaises(S.SurveyError):
            S.survey(raw, OrderedDict([("own", [other]), ("partner", classes["partner"])]))

    def test_two_other_classes_are_each_compared_with_the_reference(self):
        raw, classes = self.experiment(pairs(random.Random(11), 150, tile=1101))
        with gzip.open(raw, "at") as handle:
            extra = pairs(random.Random(5), 120)
            for item in extra:
                handle.write(record(item))
        classes["off"] = [self.fastq("off.fastq.gz", extra)]
        result = S.survey(raw, classes)
        self.assertEqual(result["separating"], [("tile", "partner")])

    def test_a_header_that_is_not_casava_18_gives_a_survey_of_the_length_and_quality_only(self):
        own = ["@read%d/1 comment" % number for number in range(200)]
        stray = ["@read%d/1 comment" % number for number in range(200, 260)]
        raw = self.path("old.fastq.gz")
        write_fastq(raw, own + stray)
        write_fastq(self.path("o.fastq.gz"), own)
        write_fastq(self.path("p.fastq.gz"), stray)
        result = S.survey(raw, OrderedDict([("own", [self.path("o.fastq.gz")]), ("partner", [self.path("p.fastq.gz")])]))
        self.assertEqual(sorted(set(row["field"] for row in result["rows"])), ["length", "quality"])
        self.assertEqual(result["separating"], [])


class TestReports(Workspace):
    def test_the_report_names_the_fields_that_separate_and_the_verdict(self):
        raw, classes = self.experiment(pairs(random.Random(11), 150, tile=1101))
        text = S.format_survey(S.survey(raw, classes), raw)
        self.assertIn("FIELDS THAT SEPARATE a class from the reference: tile (partner)", text)
        self.assertIn("YES", text)
        self.assertIn("<- reference", text)

    def test_the_report_says_when_nothing_separates(self):
        raw, classes = self.experiment(pairs(random.Random(11), 150))
        text = S.format_survey(S.survey(raw, classes), raw)
        self.assertIn("No field separates any judged class", text)
        self.assertNotIn("YES", text)

    def test_the_report_shows_the_index_mismatches_as_shares(self):
        raw, classes = self.experiment(pairs(random.Random(11), 150, index="ATCACGAT+TCGCCTTT"))
        text = S.format_survey(S.survey(raw, classes), raw)
        self.assertIn("index mismatches, partner: reference 0: 100.0% | partner 1: 100.0%", text)

    def test_the_report_lists_the_classes_that_were_too_small(self):
        raw, classes = self.experiment(pairs(random.Random(11), 5))
        text = S.format_survey(S.survey(raw, classes), raw)
        self.assertIn("too few pairs", text)
        self.assertIn("Classes with too few pairs to judge: partner", text)

    def test_the_anatomy_counts_the_values_and_names_the_fields_that_vary_between_files(self):
        one = self.fastq("one.fastq.gz", [header(index="AAAA+CCCC", x=number) for number in range(1, 41)])
        two = self.fastq("two.fastq.gz", [header(index="GGGG+TTTT", x=number) for number in range(1, 41)])
        result = S.anatomy([one, two], 20000)
        self.assertEqual(result[one]["n"], 40)
        self.assertEqual(result[one]["fields"]["index"], Counter({"AAAA+CCCC": 40}))
        self.assertEqual(len(result[one]["first"]), 2)
        text = S.format_anatomy(result)
        self.assertIn("fields whose commonest value differs between the files: index", text)

    def test_the_anatomy_says_none_when_the_files_differ_in_nothing(self):
        one = self.fastq("one.fastq.gz", [header(x=number) for number in range(1, 21)])
        two = self.fastq("two.fastq.gz", [header(x=number) for number in range(30, 50)])
        self.assertIn("differs between the files: none", S.format_anatomy(S.anatomy([one, two], 20000)))

    def test_the_anatomy_stops_after_the_number_of_records_asked_for(self):
        path = self.fastq("one.fastq.gz", [header(x=number) for number in range(1, 101)])
        self.assertEqual(S.anatomy([path], 25)[path]["n"], 25)


class FakeNaming:
    SUFFIX = ".fastq.gz"

    @staticmethod
    def is_mate_file(name, sample, mate):
        return name.startswith(sample + "_") and ("_R%d_" % mate) in name[len(sample) + 1:]

    @staticmethod
    def tile_file_name(sample, mate):
        return "%s_S%s_R%d_001.fastq.gz" % (sample, sample, mate)

    @staticmethod
    def off_tile_file_name(sample, mate):
        return "%s_off_tile_R%d_001.fastq.gz" % (sample, mate)


class FakeNamingWithoutOffTile:
    """The naming module of an older tileseq_demux: it has no name for the off-tile file."""
    SUFFIX = FakeNaming.SUFFIX
    is_mate_file = staticmethod(FakeNaming.is_mate_file)
    tile_file_name = staticmethod(FakeNaming.tile_file_name)


class TestRoundTripClasses(Workspace):
    GROUP = SimpleNamespace(shared="97", members=["97", "145"], unique=["145"])

    def setUp(self):
        super().setUp()
        self.raw, self.demux = self.path("raw"), self.path("demux")
        os.mkdir(self.raw)
        os.mkdir(self.demux)
        write_fastq(os.path.join(self.raw, "97_S1_R1_001.fastq.gz"), [header()])
        for name in ("97_S97_R1_001", "145_S145_R1_001", "97_off_tile_R1_001"):
            write_fastq(os.path.join(self.demux, name + ".fastq.gz"), [header()])

    def test_the_classes_are_own_partner_and_off_in_that_order(self):
        raw_path, classes = S.roundtrip_classes(self.GROUP, "97", self.raw, self.demux, FakeNaming)
        self.assertEqual(os.path.basename(raw_path), "97_S1_R1_001.fastq.gz")
        self.assertEqual(list(classes), ["own", "partner", "off"])
        self.assertEqual([os.path.basename(p) for p in classes["own"]], ["97_S97_R1_001.fastq.gz"])
        self.assertEqual([os.path.basename(p) for p in classes["partner"]], ["145_S145_R1_001.fastq.gz"])

    def test_without_an_off_tile_file_the_class_is_left_out(self):
        os.remove(os.path.join(self.demux, "97_off_tile_R1_001.fastq.gz"))
        _, classes = S.roundtrip_classes(self.GROUP, "97", self.raw, self.demux, FakeNaming)
        self.assertEqual(list(classes), ["own", "partner"])

    def test_an_older_naming_module_without_an_off_tile_name_finds_the_file_by_its_name(self):
        _, classes = S.roundtrip_classes(self.GROUP, "97", self.raw, self.demux, FakeNamingWithoutOffTile)
        self.assertEqual([os.path.basename(p) for p in classes["off"]], ["97_off_tile_R1_001.fastq.gz"])

    def test_a_sample_that_is_not_in_the_group_is_refused(self):
        write_fastq(os.path.join(self.raw, "55_S5_R1_001.fastq.gz"), [header()])
        with self.assertRaises(S.SurveyError):
            S.roundtrip_classes(self.GROUP, "55", self.raw, self.demux, FakeNaming)

    def test_two_r1_files_for_a_sample_are_refused(self):
        write_fastq(os.path.join(self.raw, "97_S2_R1_002.fastq.gz"), [header()])
        with self.assertRaises(S.SurveyError):
            S.roundtrip_classes(self.GROUP, "97", self.raw, self.demux, FakeNaming)

    def test_a_missing_tile_file_is_refused_by_name(self):
        os.remove(os.path.join(self.demux, "145_S145_R1_001.fastq.gz"))
        with self.assertRaises(S.SurveyError) as caught:
            S.roundtrip_classes(self.GROUP, "97", self.raw, self.demux, FakeNaming)
        self.assertIn("145_S145_R1_001.fastq.gz", str(caught.exception))


class TestCommandLine(Workspace):
    def call(self, args):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                code = S.main(args)
            except SystemExit as stop:
                code = stop.code
        return code, out.getvalue(), err.getvalue()

    def test_the_classes_mode_prints_the_survey_and_returns_zero(self):
        raw, classes = self.experiment(pairs(random.Random(11), 150, tile=1101))
        code, out, _ = self.call(["classes", "--raw", raw, "--class", "own=" + classes["own"][0],
                                  "--class", "partner=" + classes["partner"][0]])
        self.assertEqual(code, 0)
        self.assertIn("tile (partner)", out)

    def test_the_anatomy_mode_prints_the_headers(self):
        path = self.fastq("one.fastq.gz", [header(x=number) for number in range(1, 11)])
        code, out, _ = self.call(["anatomy", path, "--records", "5"])
        self.assertEqual(code, 0)
        self.assertIn("(5 records read)", out)

    def test_a_missing_file_prints_a_message_and_returns_two(self):
        code, out, err = self.call(["anatomy", self.path("missing.fastq.gz")])
        self.assertEqual((code, out), (2, ""))
        self.assertIn("fastq_header_survey:", err)

    def test_a_bad_class_option_returns_two(self):
        raw, _ = self.experiment(pairs(random.Random(11), 50))
        code, _, err = self.call(["classes", "--raw", raw, "--class", "oops"])
        self.assertEqual(code, 2)
        self.assertIn("NAME=FILE", err)

    def test_no_mode_returns_two(self):
        self.assertEqual(self.call([])[0], 2)

    def test_the_roundtrip_mode_needs_all_its_options(self):
        self.assertNotEqual(self.call(["roundtrip", "--sheet", "x"])[0], 0)


class TestHygiene(unittest.TestCase):
    SOURCE = os.path.join(ROOT, "prototypes", "demux", "fastq_header_survey.py")

    def test_the_source_has_no_line_wider_than_125_columns(self):
        with open(self.SOURCE, encoding="utf-8") as handle:
            wide = [number for number, line in enumerate(handle, 1) if len(line.rstrip("\n")) > 125]
        self.assertEqual(wide, [])

    @unittest.skipIf(sys.version_info < (3, 8), "feature_version needs Python 3.8 or later")
    def test_the_source_parses_as_python_37(self):
        with open(self.SOURCE, encoding="utf-8") as handle:
            ast.parse(handle.read(), feature_version=(3, 7))

    def test_the_source_imports_only_the_standard_library_at_the_top(self):
        with open(self.SOURCE, encoding="utf-8") as handle:
            tree = ast.parse(handle.read())
        allowed = {"argparse", "bisect", "gzip", "math", "os", "random", "sys", "collections"}
        modules = set()
        for node in tree.body:
            if isinstance(node, ast.Import):
                modules.update(alias.name.split(".")[0] for alias in node.names)
            elif isinstance(node, ast.ImportFrom):
                modules.add(node.module.split(".")[0])
        self.assertTrue(modules <= allowed, modules - allowed)


if __name__ == "__main__":
    unittest.main()