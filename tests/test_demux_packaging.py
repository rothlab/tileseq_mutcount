# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
Tests for how tileseq_demux is delivered (ticket 1.5): that bin/tileseq_demux and python -m TileSeqDemux start the command
line and nothing else, that setup.py installs every script in bin/ so that one install gives both tileseq_demux and
tileseq_mut, and that the two version numbers stay apart: the release number in setup.py, which changes with every upload,
and tileseq_demux's own number, which changes when its behavior does.

Run with:  python -m pytest tests/test_demux_packaging.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import contextlib
import importlib.util
import io
import os
import re
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

from TileSeqDemux import __version__
from TileSeqDemux import cli

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.path.join(ROOT, "bin")
SCRIPT = os.path.join(BIN, "tileseq_demux")
SETUP = os.path.join(ROOT, "setup.py")
PACKAGE = os.path.join(ROOT, "TileSeqDemux")


def read(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def run_python(*arguments):
    """Run python with `arguments` from another folder, with the package on the path as an installation would put it."""
    environment = dict(os.environ, PYTHONPATH=ROOT)
    with tempfile.TemporaryDirectory() as elsewhere:
        return subprocess.run([sys.executable, *arguments], cwd=elsewhere, env=environment, stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE, universal_newlines=True)


class CommandStartTests(unittest.TestCase):
    """bin/tileseq_demux and python -m TileSeqDemux are two ways to start the same command."""

    STARTS = {"the script": [SCRIPT], "python -m": ["-m", "TileSeqDemux"]}

    def test_help_works_from_another_folder(self):
        for name, start in self.STARTS.items():
            with self.subTest(name):
                completed = run_python(*start, "--help")
                self.assertEqual(completed.returncode, 0, completed.stderr)
                self.assertIn("usage: tileseq_demux", completed.stdout)

    def test_version_prints_the_demux_number(self):
        for name, start in self.STARTS.items():
            with self.subTest(name):
                completed = run_python(*start, "--version")
                self.assertEqual((completed.returncode, completed.stdout), (0, f"TileSeqDemux release {__version__}\n"))

    def test_no_arguments_print_the_usage_and_not_a_traceback(self):
        for name, start in self.STARTS.items():
            with self.subTest(name):
                completed = run_python(*start)
                self.assertEqual(completed.returncode, 2)
                self.assertIn("usage: tileseq_demux", completed.stderr)
                self.assertNotIn("Traceback", completed.stderr)

    def test_a_missing_sheet_exits_1_and_says_which_file(self):
        with tempfile.TemporaryDirectory() as folder:
            sheet, output = os.path.join(folder, "nope.csv"), os.path.join(folder, "out")
            for name, start in self.STARTS.items():
                with self.subTest(name):
                    completed = run_python(*start, "-p", sheet, "-f", folder, "-o", output)
                    self.assertEqual(completed.returncode, 1)
                    self.assertIn("nope.csv", completed.stderr)
                    self.assertIn("When that is fixed, run the same command again:", completed.stderr)


class BinScriptTests(unittest.TestCase):
    @unittest.skipIf(os.name == "nt", "files have no execute bit on Windows")
    def test_the_script_is_executable(self):
        self.assertTrue(os.access(SCRIPT, os.X_OK), "run: chmod +x bin/tileseq_demux, and commit the mode")

    def test_the_script_starts_with_a_shebang_and_only_calls_the_command_line(self):
        text = read(SCRIPT)
        self.assertTrue(text.startswith("#!/usr/bin/env python3"))
        self.assertIn("from TileSeqDemux.cli import main", text)
        self.assertNotIn("TileSeqMut", text)
        self.assertNotIn("sys.argv", text)           # bin/tileseq_mut reads sys.argv[1] before parsing and fails without any


class MainFunctionTests(unittest.TestCase):
    """main() is what the script and python -m call: it takes the arguments from sys.argv and returns the exit code."""

    def call(self, *argv):
        out, err = io.StringIO(), io.StringIO()
        with mock.patch.object(sys, "argv", ["tileseq_demux", *argv]), contextlib.redirect_stdout(out), \
                contextlib.redirect_stderr(err):
            try:
                code = cli.main()
            except SystemExit as stop:
                code = stop.code
        return code, out.getvalue(), err.getvalue()

    def test_it_returns_the_exit_code_of_the_run(self):
        with tempfile.TemporaryDirectory() as folder:
            code, _, err = self.call("-p", os.path.join(folder, "nope.csv"), "-f", folder, "-o", os.path.join(folder, "out"))
        self.assertEqual(code, 1)
        self.assertIn("nope.csv", err)

    def test_it_reads_the_arguments_from_sys_argv(self):
        code, out, _ = self.call("--version")
        self.assertEqual((code, out), (0, f"TileSeqDemux release {__version__}\n"))

    def test_without_arguments_it_ends_with_the_usage(self):
        code, _, err = self.call()
        self.assertEqual(code, 2)
        self.assertIn("usage: tileseq_demux", err)


class SetupTests(unittest.TestCase):
    @staticmethod
    def listed_scripts():
        """The paths in the scripts=[...] list of setup.py."""
        listed = re.search(r"scripts=\[([^\]]*)\]", read(SETUP)).group(1)
        return sorted(re.findall(r"""['"]([^'"]+)['"]""", listed))

    def test_one_install_gives_every_command_in_bin(self):
        in_bin = sorted("bin/" + name for name in os.listdir(BIN) if not name.startswith("."))
        self.assertEqual(self.listed_scripts(), in_bin)            # no command left out, no listed file missing

    def test_tileseq_demux_is_installed_with_the_others(self):
        self.assertIn("bin/tileseq_demux", self.listed_scripts())
        self.assertIn("bin/tileseq_mut", self.listed_scripts())

    @unittest.skipUnless(importlib.util.find_spec("setuptools"), "setuptools is not installed")
    def test_only_the_two_packages_are_installed(self):
        """What find_packages() of setup.py takes into the build. The prototypes and the archived scripts are not in it."""
        from setuptools import find_packages
        self.assertEqual(sorted(find_packages(ROOT)), ["TileSeqDemux", "TileSeqMut"])

    def test_the_prototypes_and_the_archived_scripts_are_not_packages(self):
        """A folder with an __init__.py is found by find_packages(). These two must stay folders of files."""
        for folder in ("prototypes", "legacy"):
            for directory, _, names in os.walk(os.path.join(ROOT, folder)):
                with self.subTest(os.path.relpath(directory, ROOT)):
                    self.assertNotIn("__init__.py", names)

    def test_setup_py_does_not_name_a_file_of_them(self):
        paths = re.findall(r"""['"]([^'"]+)['"]""", read(SETUP))
        for folder in ("prototypes", "legacy"):
            with self.subTest(folder):
                self.assertEqual([path for path in paths if path.startswith(folder)], [])

    def test_the_release_number_is_a_plain_string_in_setup_py(self):
        text = read(SETUP)
        self.assertRegex(text, r"""version=["']\d+\.\d+\.\d+["']""")
        self.assertNotIn("read_version", text)
        self.assertNotIn("TileSeqDemux/__init__", text)            # the release number does not come from the demux package

    @unittest.skipUnless(importlib.util.find_spec("setuptools"), "setuptools is not installed")
    def test_setup_py_reports_a_release_number(self):
        completed = subprocess.run([sys.executable, SETUP, "--version"], cwd=ROOT,
                                   stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertRegex(completed.stdout.strip().splitlines()[-1], r"^\d+\.\d+\.\d+$")


class DemuxVersionTests(unittest.TestCase):
    def test_the_demux_number_is_written_once_as_a_plain_string(self):
        text = read(os.path.join(PACKAGE, "__init__.py"))
        self.assertEqual(len(re.findall(r'^__version__ = "\d+\.\d+\.\d+"', text, flags=re.M)), 1)

    def test_the_package_never_looks_up_the_installed_distribution(self):
        """The demux number is its own. If it came from the package metadata it would change with every upload, and so
        would the resume check; pkg_resources is also gone from the newest setuptools."""
        for name in sorted(os.listdir(PACKAGE)):
            if name.endswith(".py"):
                text = read(os.path.join(PACKAGE, name))
                for forbidden in ("pkg_resources", "get_distribution", "importlib.metadata", "importlib_metadata"):
                    with self.subTest(f"{name}: {forbidden}"):
                        self.assertNotIn(forbidden, text)


if __name__ == "__main__":
    unittest.main()