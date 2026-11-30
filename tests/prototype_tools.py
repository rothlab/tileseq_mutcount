"""Load a script of prototypes/demux/ as a module, so that a test can call it. This is a helper, not a test file."""
import importlib.util
import os

TOOLS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "prototypes", "demux")


def load_tool(name):
    """The script prototypes/demux/<name>.py, loaded as a module."""
    spec = importlib.util.spec_from_file_location(name, os.path.join(TOOLS, name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module