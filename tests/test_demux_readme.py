# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
A guard against the README drifting away from the command (ticket 1.5). The `## tileseq_demux` section of README.md has to
document every option the command has, list no option it does not have, and name the exit codes, the manifest tables, the
categories and the files that the code uses. It cannot say whether the words are right, but it fails when a name in the
code and a name in the README stop agreeing.

TODO: Check for existing linters that can do this, and if there is one, use it instead of this test.

Run with:  python -m pytest tests/test_demux_readme.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import inspect
import os
import re
import unittest

from TileSeqDemux import classify, cli, output, report

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HEADING = "## tileseq_demux"
OPTION = re.compile(r"(?<![\w-])--[a-z0-9][a-z0-9-]*")


def section_of(text, heading, level):
    """The lines under `heading`, up to the next heading of the same or a higher level; lines inside a code block never
    count as headings. None when there is no such heading."""
    lines, found, in_code = [], False, False
    for line in text.splitlines():
        if line.startswith("```"):
            in_code = not in_code
        is_heading = not in_code and re.match(r"#{1,%d} " % level, line) is not None
        if found and is_heading:
            break
        if line.strip() == heading and not in_code:
            found = True
        if found:
            lines.append(line)
    return "\n".join(lines) if found else None


def readme_section():
    with open(os.path.join(ROOT, "README.md"), encoding="utf-8") as handle:
        return section_of(handle.read(), HEADING, 2)


def options_in_the_table(section):
    """The options named in the first column of the `### Options` table of the section."""
    table = section_of(section, "### Options", 3) or ""
    return [token for line in table.splitlines() if line.startswith("| `") for token in OPTION.findall(line.split("|")[1])]


def mentions(text, name):
    """Whether `name` stands in `text` as a word of its own, not as part of a longer name."""
    return re.search(r"(?<![\w-])" + re.escape(name) + r"(?![\w-])", text) is not None


class FinderTests(unittest.TestCase):
    """The section finder itself, on small examples."""

    TEXT = "# Title\n\n## other\nx\n\n## tileseq_demux\nintro\n### part\n```\n## not a heading\n```\nmore\n\n## after\ny\n"

    def test_the_section_runs_to_the_next_heading_of_its_level(self):
        found = section_of(self.TEXT, HEADING, 2)
        self.assertIn("intro", found)
        self.assertIn("### part", found)
        self.assertNotIn("after", found)
        self.assertNotIn("other", found)

    def test_a_line_that_looks_like_a_heading_inside_a_code_block_does_not_end_it(self):
        self.assertIn("more", section_of(self.TEXT, HEADING, 2))

    def test_no_such_heading_gives_none(self):
        self.assertIsNone(section_of("# Title\n\n## other\n", HEADING, 2))

    def test_a_name_is_found_only_as_a_whole_word(self):
        self.assertTrue(mentions("use `--rc` here", "--rc"))
        self.assertFalse(mentions("use --rcx here", "--rc"))
        self.assertFalse(mentions("use --min-cover here", "--min"))


class ReadmeMatchesTheCommandTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.section = readme_section()
        cls.help_text = cli.DemuxLauncher().build_parser().format_help()
        cls.options = sorted(set(OPTION.findall(cls.help_text)) - {"--help"})

    def setUp(self):
        if self.section is None:
            self.fail(f"README.md has no '{HEADING}' section: paste README_tileseq_demux.md into it")

    def test_every_option_of_the_command_is_in_the_options_table(self):
        self.assertGreater(len(self.options), 10, "the options were not read from the command")
        listed = options_in_the_table(self.section)
        for option in self.options:
            with self.subTest(option):
                message = f"{option} is an option of the command and is not in the README's options table"
                self.assertTrue(option in listed, message)

    def test_every_option_in_the_options_table_exists(self):
        listed = options_in_the_table(self.section)
        self.assertGreater(len(listed), 10, "the options table was not found")
        for option in listed:
            with self.subTest(option):
                message = f"{option} is in the README, not an option of the command"
                self.assertTrue(option in self.options + ["--help"], message)

    def test_the_exit_codes_are_named(self):
        for code in sorted(set(cli.EXIT_CODES.values()) | {2}):               # 2 is what argparse gives a mistake
            with self.subTest(code):
                message = f"exit code {code} has no row in the README's exit-code table"
                self.assertTrue(f"| `{code}` |" in self.section, message)

    def test_the_manifest_tables_are_named(self):
        titles = re.findall(r'self\._table\("(\w+)"', inspect.getsource(report.Manifest.render))
        self.assertGreaterEqual(len(titles), 5)
        for title in titles:
            with self.subTest(title):
                message = f"the manifest table '{title}' is not described in the README"
                self.assertTrue(f"## {title}" in self.section, message)

    def test_the_categories_are_named(self):
        for category in report.UNASSIGNED_CATEGORIES:                   # besides assigned:<tile>, which is checked below
            with self.subTest(category):
                message = f"the category '{category}' is not named in the README"
                self.assertTrue(mentions(self.section, category), message)
        message = f"the category '{classify.ASSIGNED}<tile>' is not named in the README"
        self.assertTrue(classify.ASSIGNED in self.section, message)

    def test_the_files_the_command_writes_are_named(self):
        names = [value for name, value in vars(output).items() if name.endswith("_NAME")]     # every file or folder name
        self.assertGreaterEqual(len(names), 6, "the file names were not read from the output module")
        for name in names:
            with self.subTest(name):
                self.assertTrue(name in self.section, f"the README does not name the file {name}")

    def test_the_version_option_and_the_two_version_numbers_are_explained(self):
        for needed in ("tileseq_demux --version", "__version__", "setup.py"):
            with self.subTest(needed):
                message = f"the README does not mention '{needed}' in its explanation of versions"
                self.assertTrue(needed in self.section, message)


if __name__ == "__main__":
    unittest.main()