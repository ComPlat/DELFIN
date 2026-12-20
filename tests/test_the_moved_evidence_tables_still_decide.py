"""The two decision tables the evidence scanners moved with still decide.

``_PATH_INPUT_KEYS`` names every tool-input key that carries a file target;
``_FAILED_READ_MARKERS`` names every recorded output that says a read
returned nothing. Both are plain tuples of literals, so deleting one member
breaks nothing visibly: the code keeps running and simply stops recognising
that key, or starts counting a refused read as an observation.

The mutation record kept for this bundle measured exactly that. Of the 25
mutants it generated for the extracted module, two were
``drop_constant_element`` -- one deleting ``"dir"`` from the key table, one
deleting ``"permission denied"`` from the marker table -- and both survived
every suite that was run against them. Deleting either changes behaviour: a
delegate that listed a directory stops being credited with the look, and a
refused read starts grounding the citation it was refused for.

Each test below pairs the table with the production consequence, so a
deleted member fails twice over:

* the table as the moved module holds it must still name this member, and
* a delegate call carrying exactly this member must be scored the way the
  table promises, driven through ``collect_report_evidence`` -- the entry
  point a finished delegate's payload passes through -- never through the
  tuple itself.

On the base this split was made from, 19 of the 21 cases fail with
``ImportError: cannot import name 'subagent_evidence'`` -- the module does
not exist there, which is the stated reason this file can only pass after
the split. The two that pass on both trees are the pair that never imports
it: the boundary case and the read-that-returned-content case, which exist
so the marker tests cannot pass by grounding nothing. Measured:
``19 failed, 2 passed`` on the base, ``21 passed`` here.
"""
from __future__ import annotations

import pytest

from delfin.agent import subagents as sa

#: The file-target keys, spelled out. Deliberately NOT read from the module
#: under test: a table that supplies its own test cases proves nothing when a
#: member is deleted -- the case disappears and the suite stays green.
PATH_INPUT_KEYS = (
    "path", "file_path", "filepath", "file", "paths", "files",
    "notebook_path", "target", "directory", "dir",
)

#: The outputs that mean "the read returned nothing".
FAILED_READ_MARKERS = (
    "(file not found)", "(empty file)", "(no matches)", "(binary file)",
    "file not found", "no such file", "permission denied",
)

_READ = {"name": "read_file", "output": "the file's contents"}


def _files_read(args: dict) -> list[str]:
    """Paths ``collect_report_evidence`` credits after one read call."""
    return sa.collect_report_evidence(
        {"final_text": "x", "tool_calls": [dict(_READ, input=args)]}
    )["files_read"]


def _files_read_after(output: str) -> list[str]:
    """Paths credited after a read whose recorded output is ``output``."""
    return sa.collect_report_evidence(
        {"final_text": "x",
         "tool_calls": [{"name": "read_file", "input": {"path": "target.py"},
                         "output": output}]}
    )["files_read"]


# ---------------------------------------------------------------------------
# The tables themselves
# ---------------------------------------------------------------------------

def test_the_file_target_key_table_is_unchanged():
    """A member removed here is a tool silently no longer understood."""
    from delfin.agent import subagent_evidence as ev

    assert tuple(ev._PATH_INPUT_KEYS) == PATH_INPUT_KEYS, (
        "the set of tool-input keys treated as a file target changed; every "
        "tool whose input uses the missing key now grounds nothing")


def test_the_failed_read_marker_table_is_unchanged():
    """A member removed here is a failed read silently counted as a read."""
    from delfin.agent import subagent_evidence as ev

    assert tuple(ev._FAILED_READ_MARKERS) == FAILED_READ_MARKERS, (
        "the set of outputs read as 'nothing came back' changed; a refused "
        "read whose marker is missing now grounds the claim it refused")


# ---------------------------------------------------------------------------
# What each member does on the production path
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("key", PATH_INPUT_KEYS)
def test_a_path_named_in_this_key_grounds_the_read(key):
    """The key table's promise, measured where it is used.

    The behavioural assert comes FIRST on purpose: if a member is deleted, the
    failure must be the production path dropping the read, not merely a tuple
    comparison against a copy of the table in this file. A table-only pin would
    still be red, but it would prove the table moved, not that a read stopped
    being credited.
    """
    from delfin.agent import subagent_evidence as ev

    assert _files_read({key: "target.py"}) == ["target.py"], (
        f"a read declaring its target as {key!r} was not credited; a tool "
        f"naming its target in that key no longer grounds the claim it read")
    assert key in ev._PATH_INPUT_KEYS, (
        f"{key!r} left the key table")


@pytest.mark.parametrize("marker", FAILED_READ_MARKERS)
def test_this_output_says_the_read_returned_nothing(marker):
    """The marker table's promise, measured where it is used.

    Behaviour first, for the same reason as the key table above.
    """
    from delfin.agent import subagent_evidence as ev

    assert _files_read_after(marker) == [], (
        f"an output of {marker!r} was counted as a file that was read; the "
        f"refused read it records now grounds the citation it refused")
    assert marker in ev._FAILED_READ_MARKERS, (
        f"{marker!r} left the marker table")


def test_a_key_outside_the_table_does_not_credit_a_file():
    """Boundary: the table is a list, not a heuristic over argument names."""
    assert _files_read({"prompt": "read target.py"}) == []


def test_a_read_that_returned_content_still_grounds_the_citation():
    """Falsifiability partner: if nothing grounded, the marker tests above
    would pass without measuring anything."""
    assert _files_read_after("seven lines of python") == ["target.py"]
