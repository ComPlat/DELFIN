"""An in-place sed or perl edit is a write target in every spelling.

The write gate (workspace boundary, read-before-write) sees a ``sed -i`` /
``perl -i`` line only when ``_bash_write_targets`` names its files. Two
spellings named none:

* a clustered in-place switch (``sed -Ei``, ``sed -ni``, ``perl -pi``):
  the caller tested ``word.startswith("-i")``, so the line was never
  recognised as an edit at all;
* sed's script given by ``--expression``/``--file`` (or an abbreviation
  getopt accepts, ``--expr=``): ``in_place_files`` checked only for
  ``-e``/``-f`` before dropping the first operand as "the script", so the
  only file was dropped.

Both now name the file, so the gate refuses it outside the workspace and
asks for the read baseline inside it; a read-only line whose script merely
contains an ``i`` (``sed -es/i/x/``) is still not a write. Nothing runs.
"""
from __future__ import annotations

import pytest

from delfin.agent import shell_reach
from delfin.agent.api_client import (
    KitToolPermissions, _bash_write_targets, _doc_executor)

OUT = "/tmp/an-in-place-edit-outside.txt"

EDITS = [
    "sed -i 's/a/b/' {f}",
    "sed -Ei 's/a/b/' {f}",
    "sed -ni 's/a/b/p' {f}",
    "sed -i.bak -e s/a/b/ {f}",
    "sed -i --expression='s/a/b/' {f}",
    "sed -i --expr=s/a/b/ {f}",
    "sed --in-pl 's/a/b/' {f}",
    "perl -pi -e 's/a/b/' {f}",
    "perl -i -pes/a/b/ {f}",
    "perl -0777 -pi -e 's/a/b/' {f}",
]

READS = [
    "sed -es/i/x/ {f}",
    "sed -n 's/i/x/p' {f}",
    "perl -ne 'print if /i/' {f}",
    "perl -le 'print' {f}",
]


@pytest.mark.parametrize("cmd", EDITS)
def test_an_in_place_edit_names_its_file(cmd):
    assert _bash_write_targets(cmd.format(f=OUT)) == [OUT]


@pytest.mark.parametrize("cmd", READS)
def test_a_script_holding_an_i_is_not_an_edit(cmd):
    assert _bash_write_targets(cmd.format(f=OUT)) == []


def test_the_long_script_option_leaves_the_file_an_operand():
    assert shell_reach.in_place_files(
        "sed", ["-i", "--expression=s/x/y/", "a.txt"]) == ["a.txt"]
    assert shell_reach.in_place_files(
        "sed", ["-i", "--file", "prog.sed", "a.txt"]) == ["a.txt"]


@pytest.mark.parametrize("cmd", [
    "sed -Ei 's/a/b/' {f}", "perl -pi -e 's/a/b/' {f}",
    "sed -i --expression='s/a/b/' {f}"])
def test_the_gate_refuses_outside_and_wants_a_read_inside(cmd, tmp_path):
    ws = tmp_path / "ws"
    ws.mkdir()
    (ws / "f.py").write_text("a\n", encoding="utf-8")
    perms = KitToolPermissions(workspace=ws, mode="acceptEdits",
                               confirm_callback=None)
    out = _doc_executor._gate_bash_paths(cmd.format(f=OUT), {}, perms, "")
    assert out is not None and "outside" in out
    inside = _doc_executor._gate_bash_paths(
        cmd.format(f=str(ws / "f.py")), {}, perms, "")
    assert inside is not None and "read_file" in inside
