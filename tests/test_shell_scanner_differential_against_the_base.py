"""Every reader switched onto the one shell scanner, run against its OLD self.

``tests/fixtures/shell_scanner_differential_golden.json`` holds what each
reader answered on the base commit (generated there by
``tests/fixtures/shell_scanner_differential_gen.py``, which is committed so
the file can be regenerated). This test runs the SAME readers, through the
same :func:`answers`, on this tree and compares.

Every difference must be listed in
``tests/fixtures/shell_scanner_differential_expected.json`` with its reason,
and the list must be exact: an unlisted difference fails, and so does a listed
one that no longer differs. On top of the list, no difference may turn a
refusal into an allow: the batch gate's verdict may only get stricter, and
neither the read-only test nor the auto-allow test may newly say yes.
"""
from __future__ import annotations

import importlib.util
import json
import re
from pathlib import Path

import pytest

FIXTURES = Path(__file__).parent / "fixtures"
GOLDEN = FIXTURES / "shell_scanner_differential_golden.json"
EXPECTED = FIXTURES / "shell_scanner_differential_expected.json"

#: An ANSI-C word holding a backslash, its `$` not itself escaped.
_ANSI_C_WITH_BACKSLASH = re.compile(r"(?<!\\)\$'(?:[^'\\]|\\.)*\\")

#: What each reason claims about the command and the reader, checked for
#: every listed entry so a reason cannot be pinned on a difference it does
#: not explain.
_REASON_HOLDS = {
    "ansi-c": lambda reader, cmd, new: (
        reader != "shared_checkout" and bool(_ANSI_C_WITH_BACKSLASH.search(cmd))),
    "single-quote-backslash": lambda reader, cmd, new: (
        reader in ("gate_split", "sbatch_gate") and "'a\\'" in cmd),
    "empty-word": lambda reader, cmd, new: (
        reader == "shared_checkout" and any("" in words for words in new)),
    "amp-redirect": lambda reader, cmd, new: (
        reader == "irreversible" and ("&>f" in cmd or "&>> " in cmd)),
    "bare-redirect-target": lambda reader, cmd, new: (
        reader == "irreversible" and ">& " in cmd),
    "comment": lambda reader, cmd, new: (
        reader in ("auto_split", "gate_split", "irreversible")
        and bool(re.search(r"(?:^|\s)#[^\n]*<<", cmd))),
    "unreadable-segment": lambda reader, cmd, new: (
        reader == "irreversible" and "$'" in cmd),
    "dollar-delimiter": lambda reader, cmd, new: "<<$TAG" in cmd,
    "unclosed-body": lambda reader, cmd, new: _unclosed(cmd),
}


def _unclosed(cmd: str) -> bool:
    """A ``<<tag`` with no line that is exactly ``tag`` (tabs stripped for
    ``<<-``), read with a plain pattern of its own, not the reader's."""
    lines = cmd.split("\n")
    for m in re.finditer(r"<<(-?)\s*['\"]?(\w+)['\"]?", cmd):
        if cmd.startswith("<<<", m.start()):
            continue
        if not any((line.lstrip("\t") if m.group(1) else line) == m.group(2)
                   for line in lines):
            return True
    return False

_GATE_RANK = {"allow": 0, "warn": 1, "refuse": 2}


def _generator():
    spec = importlib.util.spec_from_file_location(
        "shell_scanner_differential_gen",
        FIXTURES / "shell_scanner_differential_gen.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture
def differences(tmp_path, monkeypatch):
    """(reader, cmd) -> (old, new) for every answer that changed."""
    from delfin import hpc_io_check
    from delfin.agent import api_client as A

    gen = _generator()
    home, ws = tmp_path / "home", tmp_path / "ws"
    home.mkdir()
    ws.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.chdir(ws)
    monkeypatch.setattr(hpc_io_check.MountsSource, "read",
                        lambda self: gen.MOUNTS)
    perms = A.KitToolPermissions(workspace=ws, mode="default")
    golden = json.loads(GOLDEN.read_text(encoding="utf-8"))
    assert [r["cmd"] for r in golden["rows"]] == gen.corpus(), (
        "the corpus changed: regenerate the golden file on the base")
    out = {}
    for row in golden["rows"]:
        new = gen.answers(row["cmd"], perms)
        assert set(new) == set(row["answers"])
        for reader, old in row["answers"].items():
            if new[reader] != old:
                out[(reader, row["cmd"])] = (old, new[reader])
    return out


def test_the_corpus_covers_the_shapes():
    rows = json.loads(GOLDEN.read_text(encoding="utf-8"))["rows"]
    cmds = [r["cmd"] for r in rows]
    assert len(cmds) >= 300
    for shape in ("$'", "<<'", "<<-", "<<<", "\\\n", " ; ", " && ", " || ", "&>>",
                  " | ", " & ", "$(", "`", " # ", ">&", "&>", "\r\n", "''"):
        assert any(shape in c for c in cmds), shape


def test_every_difference_from_the_base_is_listed_with_its_reason(differences):
    expected = json.loads(EXPECTED.read_text(encoding="utf-8"))
    reasons = expected["reasons"]
    listed = {(d["reader"], d["cmd"]): d["reasons"]
              for d in expected["differences"]}
    unlisted = sorted(set(differences) - set(listed))
    assert not unlisted, "unexpected differences:\n" + "\n".join(
        f"{r} {c!r}: {differences[(r, c)][0]!r} -> {differences[(r, c)][1]!r}"
        for r, c in unlisted[:20])
    stale = sorted(set(listed) - set(differences))
    assert not stale, f"listed but no longer different: {stale[:20]}"
    for (reader, cmd), why in listed.items():
        assert why, (reader, cmd)
        new = differences[(reader, cmd)][1]
        for key in why:
            assert key in reasons, key
            assert _REASON_HOLDS[key](reader, cmd, new), (key, reader, cmd)


def test_no_difference_turns_a_refusal_into_an_allow(differences):
    for (reader, cmd), (old, new) in differences.items():
        if reader == "sbatch_gate":
            assert _GATE_RANK[new[0]] >= _GATE_RANK[old[0]], (cmd, old, new)
            assert not (new[1] and not old[1]), (cmd, old, new)
        elif reader in ("readonly_safe", "auto_allow"):
            assert not (new and not old), (reader, cmd)
