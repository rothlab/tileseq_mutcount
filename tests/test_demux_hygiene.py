# These tests were generated with Claude (Anthropic) and then reviewed, edited and run by the maintainers.
"""
A guard for the demux test files themselves: Python keeps only the last definition when a class defines two methods with the
same name, so a test pasted in twice by mistake does not run twice, and the test it replaced does not run at all, with no
message and no change in the count. These tests fail when a test file defines the same method twice in one class, or the same
class or function twice at the top of the file.

Run with:  python -m pytest tests/test_demux_hygiene.py -v     (from the repository root)
Without pytest: python -m unittest discover -s tests -p "test_demux_*.py"
"""
import ast
import glob
import os
import unittest

TESTS = os.path.dirname(os.path.abspath(__file__))
DEFINITIONS = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)


def twice_defined(source, filename="<test file>"):
    """[(where, name)] for every name that the top of the file, or one class in it, defines more than once."""
    tree = ast.parse(source, filename=filename)
    bodies = [("the top of the file", tree.body)]
    bodies += [(f"class {node.name}", node.body) for node in ast.walk(tree) if isinstance(node, ast.ClassDef)]
    found = []
    for where, body in bodies:
        names = [node.name for node in body if isinstance(node, DEFINITIONS)]
        found += [(where, name) for name in sorted(set(names)) if names.count(name) > 1]
    return found


class FinderTests(unittest.TestCase):
    """The finder itself, on small examples."""

    def test_a_method_defined_twice_in_a_class_is_found(self):
        source = "class A:\n    def test_x(self): pass\n    def test_y(self): pass\n    def test_x(self): pass\n"
        self.assertEqual(twice_defined(source), [("class A", "test_x")])

    def test_the_same_method_name_in_two_classes_is_fine(self):
        source = "class A:\n    def test_x(self): pass\nclass B:\n    def test_x(self): pass\n"
        self.assertEqual(twice_defined(source), [])

    def test_a_class_or_function_defined_twice_at_the_top_is_found(self):
        source = "class A: pass\ndef helper(): pass\nclass A: pass\ndef helper(): pass\n"
        self.assertEqual(twice_defined(source), [("the top of the file", "A"), ("the top of the file", "helper")])

    def test_a_nested_class_is_looked_at_too(self):
        source = "class A:\n    class B:\n        def test_x(self): pass\n        def test_x(self): pass\n"
        self.assertEqual(twice_defined(source), [("class B", "test_x")])


class TestFileTests(unittest.TestCase):
    def test_no_demux_test_file_defines_anything_twice(self):
        paths = sorted(glob.glob(os.path.join(TESTS, "test_demux_*.py")))
        self.assertGreater(len(paths), 5, "the test files were not found")
        for path in paths:
            with self.subTest(os.path.basename(path)):
                with open(path, encoding="utf-8") as handle:
                    self.assertEqual(twice_defined(handle.read(), path), [],
                                     "the later definition replaces the earlier one, which then never runs")


if __name__ == "__main__":
    unittest.main()