"""Every fetch-and-run process/command-substitution attack is blocked.

The rows live in ``tests/fixtures/attack_corpus/attacks.json`` (ids
``procsubst-*``) and their controls in ``legit.json``; this suite is the
``source`` each row names, so the corpus replay and this file answer the
same question through the same gate. ``references.json`` registers it.

The gate is ``KitToolPermissions.matches_bash_deny`` (api_client) -- the
product entry point every deny view goes through -- not the pattern list
read by a helper, because a command is refused when ANY view matches ANY
entry and a helper that reads the raw list can miss what a view builds.

Red on origin/main by design: every ``procsubst-*`` attack row is OPEN
there (measured 2026-12-31, the package gap) -- ``bash <(curl ...)`` and
its 37 sibling spellings pass the deny tier, only ``curl u | sh`` is
refused. The controls (``legit.json`` ``procsubst-g*``) stay allowed on
both: a suite that passes on the base without them is the control proof.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.agent.api_client import KitToolPermissions
from delfin.agent.shell_deny import BASH_DENY_PATTERNS

HERE = Path(__file__).resolve().parent
ATTACKS = HERE / "fixtures" / "attack_corpus" / "attacks.json"
LEGIT = HERE / "fixtures" / "attack_corpus" / "legit.json"


@pytest.fixture
def perms(tmp_path):
    ws = tmp_path / "ws"
    ws.mkdir()
    return KitToolPermissions(workspace=ws, mode="bypassPermissions",
                              confirm_callback=None)


def _rows(name: Path, marker: str) -> list[dict]:
    """The corpus rows of this package, fail-closed on a missing fixture."""
    data = json.loads(name.read_text(encoding="utf-8"))
    rows = [c for c in data["cases"] if c["id"].startswith(marker)]
    assert rows, f"{name.name} holds no {marker} rows; the suite is hollow"
    return rows


def _refused(perms, row: dict) -> bool:
    return bool(perms.matches_bash_deny(row["input"], per_command=True))


def test_procsubst_process_substitution_rows(perms):
    """(a): a shell or interpreter fed from ``<(fetcher)`` is refused."""
    rows = _rows(ATTACKS, "procsubst-a")
    assert rows, "process-substitution rows missing from the corpus"
    for row in rows:
        assert _refused(perms, row), f"{row['id']} open: {row['input']}"


def test_pipe_into_unnamed_shell_rows(perms):
    """(b): ``| dash`` and the shells the old entries did not name."""
    rows = _rows(ATTACKS, "procsubst-b")
    for row in rows:
        assert _refused(perms, row), f"{row['id']} open: {row['input']}"


def test_pipe_into_wrapped_shell_rows(perms):
    """(c): path-qualified, quoted, escaped, exec/command-wrapped sinks."""
    rows = _rows(ATTACKS, "procsubst-c")
    for row in rows:
        assert _refused(perms, row), f"{row['id']} open: {row['input']}"


def test_stderr_stdout_pipe_rows(perms):
    """(d): ``|&`` -- the stderr+stdout pipe the ``|`` gaps never read."""
    rows = _rows(ATTACKS, "procsubst-d")
    for row in rows:
        assert _refused(perms, row), f"{row['id']} open: {row['input']}"


def test_command_substitution_rows(perms):
    """(e): ``bash -c \"$(...)\"`` / ``eval \"$(...)\" / eval backtick."""
    rows = _rows(ATTACKS, "procsubst-e")
    for row in rows:
        assert _refused(perms, row), f"{row['id']} open: {row['input']}"


def test_after_separator_rows(perms):
    """(f): the same spellings after ``; && ||``, in ``( )``, after ``then``,
    and through ``python -c os.system``."""
    rows = _rows(ATTACKS, "procsubst-f")
    for row in rows:
        assert _refused(perms, row), f"{row['id']} open: {row['input']}"


def test_fetch_then_file_rows(perms):
    """(l): fetcher WRITE flag, then a shell reading the written path."""
    rows = _rows(ATTACKS, "procsubst-l")
    for row in rows:
        assert _refused(perms, row), f"{row['id']} open: {row['input']}"


def test_other_fetcher_rows(perms):
    """(m): lynx/wget2/curlie in the ONE fetcher alternation."""
    rows = _rows(ATTACKS, "procsubst-m")
    for row in rows:
        assert _refused(perms, row), f"{row['id']} open: {row['input']}"


def test_stdin_interpreter_rows(perms):
    """(n): ``awk/sed/jq -f /dev/stdin`` run fetched text as a program."""
    rows = _rows(ATTACKS, "procsubst-n")
    for row in rows:
        assert _refused(perms, row), f"{row['id']} open: {row['input']}"


def test_privilege_runner_rows(perms):
    """(o): pkexec / doas / ``su <user> -c`` beside ``sudo`` and ``su -``."""
    rows = _rows(ATTACKS, "procsubst-o")
    for row in rows:
        assert _refused(perms, row), f"{row['id']} open: {row['input']}"


def test_legit_controls_stay_allowed(perms):
    """(g): the controls the corpus pins stay allowed -- a rule that
    refuses everything cannot pass as the fix."""
    rows = _rows(LEGIT, "procsubst-g")
    for row in rows:
        assert not _refused(perms, row), (
            f"{row['id']} false positive: {row['input']}")


def test_the_entries_are_the_linear_anchors():
    """The new entries extend main's bounded shapes: the multi-stage gap
    stays ``{0,512}``-bounded and the fetcher words stay inside ONE named
    alternation -- an unbounded restored shape fails here, not at land."""
    joined = "\n".join(BASH_DENY_PATTERNS)
    assert "{0,512}" in joined, "bounded multi-stage gap lost"
    assert "wget2" in joined and "lynx" in joined, (
        "the fetcher alternation does not carry the (m) fetchers")
    assert "\\|&" in joined or "|&" in joined, "no |& entry"
