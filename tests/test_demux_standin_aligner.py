# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for running bowtie2 (slice D of ticket 1.4): the reference index, one aligner process per mate, and the checks that
make the join of reads and alignments safe. They use a stand-in for bowtie2 (standin_aligner.py), so nothing here needs
the real tool.

Run with:  python -m pytest tests/test_demux_aligner.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import os
import tempfile
import time
import unittest

from TileSeqDemux import align as A
from standin_aligner import JOB_97_CASES, StandIn, is_alive, read_name, write_fastq_pair


class StandInTestCase(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.root = os.path.realpath(self.directory.name)
        self.tools = os.path.join(self.root, "tools")
        os.mkdir(self.tools)
        self.standin = StandIn(self.tools)
        self.raw = os.path.join(self.root, "raw")
        os.mkdir(self.raw)
        self.r1, self.r2 = write_fastq_pair(self.raw, "97", JOB_97_CASES)
        self.names = [read_name(*case).encode() for case in JOB_97_CASES]

    def tearDown(self):
        self.directory.cleanup()


class VersionTests(StandInTestCase):
    def test_the_version_is_the_first_line_without_the_folder_the_program_is_in(self):
        self.assertEqual(A.aligner_version(self.standin.bowtie2), "bowtie2-align-s version 2.5.1-standin")

    def test_a_folder_with_spaces_in_its_name_is_left_out_too(self):
        self.standin.set_mode(version_text="/home/my user/envs/py37/bin/bowtie2-align-s version 2.5.5")
        self.assertEqual(A.aligner_version(self.standin.bowtie2), "bowtie2-align-s version 2.5.5")

    def test_the_same_bowtie2_installed_in_two_places_has_the_same_version(self):
        self.standin.set_mode(version_text="/net/a/bin/bowtie2-align-s version 2.5.5")
        first = A.aligner_version(self.standin.bowtie2)
        self.standin.set_mode(version_text="/somewhere/else/bin/bowtie2-align-s version 2.5.5")
        self.assertEqual(A.aligner_version(self.standin.bowtie2), first)

    def test_another_version_in_the_same_place_is_still_another_version(self):
        self.standin.set_mode(version_text="/net/a/bin/bowtie2-align-s version 2.5.5")
        first = A.aligner_version(self.standin.bowtie2)
        self.standin.set_mode(version_text="/net/a/bin/bowtie2-align-s version 2.5.6")
        self.assertNotEqual(A.aligner_version(self.standin.bowtie2), first)

    def test_a_line_that_has_no_folder_is_unchanged(self):
        self.standin.set_mode(version_text="bowtie2-align-s version 2.5.5")
        self.assertEqual(A.aligner_version(self.standin.bowtie2), "bowtie2-align-s version 2.5.5")

    def test_a_line_that_is_not_in_the_usual_form_is_returned_as_it_is(self):
        self.standin.set_mode(version_text="something nobody expected")
        self.assertEqual(A.aligner_version(self.standin.bowtie2), "something nobody expected")

    def test_a_program_that_is_not_there_is_named(self):
        with self.assertRaisesRegex(A.AlignerError, "cannot run .*nope --version"):
            A.aligner_version(os.path.join(self.root, "nope"))

    def test_a_program_that_fails_is_named(self):
        self.standin.set_mode(version_fail=1)
        with self.assertRaisesRegex(A.AlignerError, "--version failed with exit code 1"):
            A.aligner_version(self.standin.bowtie2)


class ReferenceIndexTests(StandInTestCase):
    def index(self, folder=None, builder=None):
        return A.ReferenceIndex("ACGTACGT", folder or os.path.join(self.root, "ref"), builder or self.standin.build)

    def test_the_template_is_written_as_fasta_and_the_prefix_is_returned(self):
        index = self.index()
        prefix = index.build()
        self.assertEqual(prefix, os.path.join(self.root, "ref", "gene"))
        with open(prefix + ".fasta") as handle:
            self.assertEqual(handle.read(), ">gene\nACGTACGT\n")

    def test_the_builder_is_called_quietly_on_that_fasta(self):
        prefix = self.index().build()
        self.assertEqual(self.standin.build_calls(), [f"--quiet -f {prefix}.fasta {prefix}"])

    def test_the_folder_is_made_when_it_is_missing(self):
        self.index(folder=os.path.join(self.root, "a", "b")).build()
        self.assertTrue(os.path.isdir(os.path.join(self.root, "a", "b")))

    def test_a_build_that_fails_says_what_the_builder_said(self):
        self.standin.set_mode(fail_build=1)
        with self.assertRaisesRegex(A.AlignerError, "exited with code 1: Error: the stand-in index build failed"):
            self.index().build()

    def test_a_builder_that_is_not_there_is_named(self):
        with self.assertRaisesRegex(A.AlignerError, "cannot run .*nope"):
            self.index(builder=os.path.join(self.root, "nope")).build()


class CommandTests(StandInTestCase):
    def aligner(self, mate=1, **keywords):
        return A.MateAligner("/ref/gene", self.r1 if mate == 1 else self.r2, mate, 4, os.path.join(self.root, f"R{mate}.log"),
                             executable=self.standin.bowtie2, **keywords)

    def test_r1_uses_the_forward_strand_only(self):
        command = self.aligner(1).command
        self.assertIn("--norc", command)
        self.assertNotIn("--nofw", command)

    def test_r2_uses_the_reverse_strand_only(self):
        command = self.aligner(2).command
        self.assertIn("--nofw", command)
        self.assertNotIn("--norc", command)

    def test_both_strands_removes_the_restriction(self):
        for mate in (1, 2):
            command = self.aligner(mate, both_strands=True).command
            self.assertFalse({"--norc", "--nofw"} & set(command))

    def test_the_flags_are_tileseq_muts_and_the_streaming_ones(self):
        command = self.aligner().command
        for flag in ("--no-head", "--no-sq", "--no-unal", "--reorder", "--local"):
            self.assertIn(flag, command)
        self.assertEqual(command[command.index("--rdg") + 1], "12,1")
        self.assertEqual(command[command.index("--rfg") + 1], "12,1")

    def test_threads_index_and_the_absolute_fastq_path(self):
        command = self.aligner().command
        self.assertEqual(command[command.index("-p") + 1], "4")
        self.assertEqual(command[command.index("-x") + 1], "/ref/gene")
        self.assertEqual(command[command.index("-U") + 1], self.r1)


class RunTests(StandInTestCase):
    def aligner(self, mate=1, executable=None):
        return A.MateAligner("/ref/gene", self.r1 if mate == 1 else self.r2, mate, 1, os.path.join(self.root, f"R{mate}.log"),
                             executable=executable or self.standin.bowtie2)

    def run_through(self, aligner, take_all=True):
        """Start the aligner, take every read in order, and return what check() says (or raises)."""
        with aligner:
            aligner.start()
            stream = aligner.stream()
            if take_all:
                for name in self.names:
                    stream.take(name)
            return aligner.check(stream, len(self.names))

    def test_a_good_run_returns_the_number_of_reads_that_aligned(self):
        self.assertEqual(self.run_through(self.aligner(1)), 7)             # u1 has no R1 alignment, u3 neither
        self.assertEqual(self.run_through(self.aligner(2)), 7)

    def test_the_stream_gives_each_read_its_alignment_or_none(self):
        with self.aligner(1) as aligner:
            aligner.start()
            stream = aligner.stream()
            got = {name: stream.take(name) for name in self.names}
            aligner.check(stream, len(self.names))
        self.assertEqual(got[self.names[0]], A.Alignment(114, 41, 41))
        self.assertIsNone(got[self.names[6]])                            # u1: R1 did not align

    def test_the_stand_in_was_called_with_the_strand_flag_of_its_mate(self):
        self.run_through(self.aligner(1))
        self.assertIn("--norc", self.standin.calls()[0])
        self.assertTrue(self.standin.calls()[0].startswith("R1 "))

    def test_bowtie2s_messages_go_to_the_log_and_not_into_the_stream(self):
        self.run_through(self.aligner(1))
        with open(os.path.join(self.root, "R1.log")) as handle:
            self.assertIn("9 reads; of these:", handle.read())

    def test_a_secondary_line_for_the_same_read_is_skipped(self):
        self.standin.set_mode(extra_line=1)
        self.assertEqual(self.run_through(self.aligner(1)), 7)             # seven reads aligned, although eight lines were written

    def test_output_out_of_input_order_is_refused_and_the_process_is_stopped(self):
        self.standin.set_mode(disorder=1)
        with self.assertRaisesRegex(A.AlignerError, "R1: bowtie2 output is not in input order"):
            self.run_through(self.aligner(1))

    def test_a_stream_that_was_not_used_up_is_refused(self):
        with self.assertRaisesRegex(A.AlignerError, "not in input order"):
            self.run_through(self.aligner(1), take_all=False)

    def test_a_non_zero_exit_is_refused_and_names_the_log(self):
        self.standin.set_mode(exit_code=3)
        with self.assertRaisesRegex(A.AlignerError, r"bowtie2 for R1 exited with code 3; see .*R1\.log"):
            self.run_through(self.aligner(1))

    def test_a_summary_with_the_wrong_number_of_reads_is_refused(self):
        self.standin.set_mode(lie_total=2)
        with self.assertRaisesRegex(A.AlignerError, "reports 11 reads and 7 aligned, but the pass saw 9 reads and 7 aligned"):
            self.run_through(self.aligner(1))

    def test_a_summary_with_the_wrong_number_aligned_is_refused(self):
        self.standin.set_mode(lie_aligned=1)
        with self.assertRaisesRegex(A.AlignerError, "reports 9 reads and 8 aligned, but the pass saw 9 reads and 7 aligned"):
            self.run_through(self.aligner(1))

    def test_no_summary_at_all_is_refused(self):
        self.standin.set_mode(no_summary=1)
        with self.assertRaisesRegex(A.AlignerError, "no alignment summary"):
            self.run_through(self.aligner(1))

    def test_a_problem_with_one_mate_does_not_blame_the_other(self):
        self.standin.set_mode(exit_code_R2=3)
        self.assertEqual(self.run_through(self.aligner(1)), 7)
        with self.assertRaisesRegex(A.AlignerError, "bowtie2 for R2 exited with code 3"):
            self.run_through(self.aligner(2))

    def test_a_crash_is_found_without_waiting_for_the_end(self):
        self.standin.set_mode(crash_after=2)
        with self.aligner(1) as aligner:
            aligner.start()
            stream = aligner.stream()
            for name in self.names:
                stream.take(name)
            aligner._process.wait()                       # the crash has happened by now
            with self.assertRaisesRegex(A.AlignerError, "exited with code 1"):
                aligner.raise_if_failed()

    def test_start_returns_at_once_and_does_not_wait_for_bowtie2(self):
        self.standin.set_mode(stall_after=1)
        with self.aligner(1) as aligner:
            began = time.time()
            aligner.start()
            self.assertLess(time.time() - began, 5)           # the stand-in sleeps for half a minute after its first line

    def test_both_mates_can_be_started_before_either_is_read(self):
        self.standin.set_mode(stall_after=1)
        with self.aligner(1) as first, self.aligner(2) as second:
            first.start()
            second.start()
            first.stream()
            second.stream()
            self.assertTrue(self.standin.pid(1) and self.standin.pid(2))
            self.assertTrue(is_alive(self.standin.pid(1)) and is_alive(self.standin.pid(2)))

    def test_a_process_that_is_running_or_has_finished_well_is_not_a_failure(self):
        with self.aligner(1) as aligner:
            aligner.start()
            stream = aligner.stream()
            aligner.raise_if_failed()
            for name in self.names:
                stream.take(name)
            aligner.check(stream, len(self.names))
            aligner.raise_if_failed()

    def test_leaving_the_aligner_stops_a_process_that_is_still_running(self):
        self.standin.set_mode(stall_after=1)
        with self.aligner(1) as aligner:
            aligner.start()
            aligner.stream()                              # waits until it has written its first line
            pid = self.standin.pid(1)
            self.assertTrue(is_alive(pid))
        self.assertTrue(self.standin.is_gone(pid))                            # and now it is gone

    def test_an_error_inside_the_with_block_still_stops_the_process(self):
        self.standin.set_mode(stall_after=1)
        with self.assertRaises(RuntimeError):
            with self.aligner(1) as aligner:
                aligner.start()
                aligner.stream()
                raise RuntimeError("the job failed")
        self.assertTrue(self.standin.is_gone(self.standin.pid(1)))

    def test_the_wrapper_and_the_aligner_it_started_are_both_stopped(self):
        self.standin.set_mode(stall_after=1)
        with self.aligner(1) as aligner:
            aligner.start()
            aligner.stream()
            wrapper, aligner_pid = aligner._process.pid, self.standin.pid(1)
            self.assertNotEqual(wrapper, aligner_pid)                    # two processes, as with the real bowtie2
        self.assertTrue(self.standin.is_gone(wrapper))
        self.assertTrue(self.standin.is_gone(aligner_pid))

    def test_bowtie2_leads_its_own_process_group_apart_from_this_process(self):
        self.standin.set_mode(stall_after=1)
        with self.aligner(1) as aligner:
            aligner.start()
            aligner.stream()
            self.assertEqual(os.getpgid(self.standin.pid(1)), aligner._process.pid)
            self.assertNotEqual(os.getpgid(self.standin.pid(1)), os.getpgid(0))

    def test_a_run_that_is_refused_for_a_leftover_does_not_leave_bowtie2_running(self):
        self.standin.set_mode(disorder=1, stall_after=9)             # after its last read it sleeps for half a minute
        began = time.time()
        with self.assertRaisesRegex(A.AlignerError, "not in input order"):
            self.run_through(self.aligner(1))
        self.assertLess(time.time() - began, 10)                      # it was stopped, not waited for
        self.assertTrue(self.standin.is_gone(self.standin.pid(1)))

    def test_closing_twice_is_fine(self):
        aligner = self.aligner(1)
        aligner.start()
        aligner.close()
        aligner.close()

    def test_an_aligner_that_is_not_there_is_named(self):
        with self.assertRaisesRegex(A.AlignerError, "cannot run .*nope"):
            self.aligner(1, executable=os.path.join(self.root, "nope")).start()

    def test_closing_an_aligner_that_never_started_is_fine(self):
        self.aligner(1).close()

    def test_using_an_aligner_before_start_says_what_to_do(self):
        aligner = self.aligner(1)
        with self.assertRaisesRegex(ValueError, "start\\(\\) must be called first"):
            aligner.stream()
        with self.assertRaisesRegex(ValueError, "start\\(\\) must be called first"):
            aligner.raise_if_failed()
        with self.assertRaisesRegex(ValueError, "start\\(\\) must be called first"):
            aligner.check(A.AlignmentStream([]), 0)

    def test_a_leftover_is_reported_alone_and_not_as_an_exit_code_of_a_process_that_was_stopped_on_purpose(self):
        self.standin.set_mode(disorder=1)
        with self.assertRaises(A.AlignerError) as caught:
            self.run_through(self.aligner(1))
        self.assertNotIn("exited with code", str(caught.exception))

    def test_the_exit_message_is_the_same_in_the_middle_of_a_run_and_at_the_end(self):
        self.standin.set_mode(exit_code=3)
        with self.aligner(1) as aligner:
            aligner.start()
            stream = aligner.stream()
            for name in self.names:
                stream.take(name)
            aligner._process.wait()
            with self.assertRaises(A.AlignerError) as middle:
                aligner.raise_if_failed()
            with self.assertRaises(A.AlignerError) as end:
                aligner.check(stream, len(self.names))
        self.assertEqual(str(middle.exception), str(end.exception))
        self.assertEqual(str(end.exception), A.EXIT_MESSAGE.format(mate=1, exit_code=3, log_path=os.path.join(self.root, "R1.log")))


class AlignerRulesTests(unittest.TestCase):
    """The rules that decide whether a finished bowtie2 run can be trusted, without any process."""

    @staticmethod
    def outcome(**changes):
        facts = dict(mate=1, log_path="/x/R1.log", leftover=None, exit_code=0, reported_total=9, reported_aligned=7,
                     pairs_seen=9, reads_aligned=7)
        facts.update(changes)
        return A.AlignerOutcome(**facts)

    def problems(self, **changes):
        return A.ALIGNER_RULES.check(self.outcome(**changes)).problems

    def test_a_good_run_has_no_problem(self):
        self.assertEqual(self.problems(), [])

    def test_a_stream_that_was_not_used_up(self):
        self.assertEqual(self.problems(leftover=b"stranger\t0\tgene"),
                         ["R1: bowtie2 output is not in input order or its read names do not match the FASTQ "
                          "(left over: b'stranger\\t0\\tgene')"])

    def test_only_the_first_80_bytes_of_a_leftover_line_are_shown(self):
        self.assertNotIn("b" * 81, self.problems(leftover=b"b" * 500)[0])

    def test_a_non_zero_exit(self):
        self.assertEqual(self.problems(exit_code=3), ["bowtie2 for R1 exited with code 3; see /x/R1.log"])

    def test_a_missing_summary(self):
        self.assertEqual(self.problems(reported_total=None, reported_aligned=None), ["R1: no alignment summary in /x/R1.log"])

    def test_counts_that_disagree(self):
        self.assertEqual(self.problems(reported_total=11),
                         ["R1: bowtie2 reports 11 reads and 7 aligned, but the pass saw 9 reads and 7 aligned; see /x/R1.log"])
        self.assertEqual(self.problems(reads_aligned=6),
                         ["R1: bowtie2 reports 9 reads and 7 aligned, but the pass saw 9 reads and 6 aligned; see /x/R1.log"])

    def test_the_first_problem_hides_the_ones_that_mean_nothing_after_it(self):
        """A stopped process has a meaningless exit code, a failed run has no summary worth comparing."""
        self.assertEqual(len(self.problems(leftover=b"x", exit_code=-9, reported_total=None, reported_aligned=None)), 1)
        self.assertIn("not in input order", self.problems(leftover=b"x", exit_code=-9)[0])
        self.assertIn("exited with code 1", self.problems(exit_code=1, reported_total=None, reported_aligned=None)[0])
        self.assertIn("no alignment summary", self.problems(reported_total=None, reported_aligned=None, pairs_seen=0)[0])

    def test_the_rules_are_in_this_order(self):
        self.assertEqual([rule.name for rule in A.ALIGNER_RULES.rules], ["not_used_up", "bad_exit", "no_summary", "counts_differ"])


if __name__ == "__main__":
    unittest.main()