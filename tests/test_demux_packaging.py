# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for how tileseq_demux is delivered (ticket 1.5): that bin/tileseq_demux starts the command line and nothing else, that
setup.py installs it, and that setup.py takes its version from the package, so that the two cannot disagree.

Run with:  python -m pytest tests/test_demux_packaging.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import importlib.util
import os
import re
import subprocess
import sys
import tempfile
import unittest

from TileSeqDemux import __version__

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "bin", "tileseq_demux")
SETUP = os.path.join(ROOT, "setup.py")


def read(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


class BinScriptTests(unittest.TestCase):
    def run_script(self, *arguments):
        """Run the script from another folder, with the package on the path as an installation would put it."""
        environment = dict(os.environ, PYTHONPATH=ROOT)
        with tempfile.TemporaryDirectory() as elsewhere:
            return subprocess.run([sys.executable, SCRIPT, *arguments], cwd=elsewhere, env=environment,
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)

    def test_help_works_from_another_folder(self):
        completed = self.run_script("--help")
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertIn("usage: tileseq_demux", completed.stdout)

    def test_version_prints_the_release(self):
        completed = self.run_script("--version")
        self.assertEqual((completed.returncode, completed.stdout), (0, f"TileSeqDemux release {__version__}\n"))

    def test_no_arguments_print_the_usage_and_not_a_traceback(self):
        completed = self.run_script()
        self.assertEqual(completed.returncode, 2)
        self.assertIn("usage: tileseq_demux", completed.stderr)
        self.assertNotIn("Traceback", completed.stderr)

    def test_a_missing_sheet_exits_1_and_says_which_file(self):
        with tempfile.TemporaryDirectory() as folder:
            sheet, output = os.path.join(folder, "nope.csv"), os.path.join(folder, "out")
            completed = self.run_script("-p", sheet, "-f", folder, "-o", output)
        self.assertEqual(completed.returncode, 1)
        self.assertIn("nope.csv", completed.stderr)
        self.assertIn("When that is fixed, run the same command again:", completed.stderr)

    @unittest.skipIf(os.name == "nt", "files have no execute bit on Windows")
    def test_the_script_is_executable(self):
        self.assertTrue(os.access(SCRIPT, os.X_OK), "run: chmod +x bin/tileseq_demux, and commit the mode")

    def test_the_script_starts_with_a_shebang_and_only_calls_the_command_line(self):
        text = read(SCRIPT)
        self.assertTrue(text.startswith("#!/usr/bin/env python3"))
        self.assertIn("from TileSeqDemux.cli import DemuxLauncher", text)
        self.assertNotIn("TileSeqMut", text)
        self.assertNotIn("sys.argv[1]", text)        # bin/tileseq_mut reads this before parsing, and fails without arguments


class SetupTests(unittest.TestCase):
    def test_the_script_is_installed_by_setup_py(self):
        self.assertRegex(read(SETUP), r"scripts=\[[^\]]*'bin/tileseq_demux'")

    def test_the_version_is_not_written_in_setup_py(self):
        self.assertNotRegex(read(SETUP), r"""version=["']\d""")
        self.assertIn("read_version()", read(SETUP))

    @unittest.skipUnless(importlib.util.find_spec("setuptools"), "setuptools is not installed")
    def test_setup_py_reports_the_version_of_the_package(self):
        completed = subprocess.run([sys.executable, SETUP, "--version"], cwd=ROOT,
                                   stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertEqual(completed.stdout.strip().splitlines()[-1], __version__)

    def test_the_version_in_the_package_is_written_once_in_a_form_setup_py_can_read(self):
        text = read(os.path.join(ROOT, "TileSeqDemux", "__init__.py"))
        self.assertEqual(len(re.findall(r'^__version__ = "[^"]+"', text, flags=re.M)), 1)


if __name__ == "__main__":
    unittest.main()