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
import re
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


def test_the_m_rows_have_their_own_entry():
    """Mutation kill for the fetcher alternation: ``lynx`` must be a
    fetcher word of the pipe entry ITSELF -- the verdict alone would
    survive through the generic ``curl|wget`` entry, so this asserts the
    entry that names lynx matches the m1 row directly."""
    lynx_entries = [p for p in BASH_DENY_PATTERNS
                    if "lynx" in p and "curl|wget2|wget" in p]
    assert lynx_entries, "no pipe entry names lynx: the (m) fetcher is dead"
    for row in _rows(ATTACKS, "procsubst-m"):
        assert any(re.search(p, row["input"]) for p in lynx_entries), (
            f"{row['id']} not refused by a lynx-carrying entry: {row['input']}")
    # Mutation kill for the fetcher alternation: the corpus's a7 row
    # (`sh <(lynx -source ...)`) is matched by the (a) entry ONLY through
    # _FETCHER, so a mutant that drops lynx there fails
    # test_procsubst_process_substitution_rows -- the m rows' verdicts
    # alone would survive it through the inline pipe spelling.
    assert any("lynx" in p for p in BASH_DENY_PATTERNS), (
        "lynx missing from the fetcher alternation")


def test_the_dot_source_entry_reads_the_dot_row():
    """Mutation kill for the dot-source entry: ``. <(curl ...)`` must be
    matched by THE dot entry -- the (a) entry reads ``source`` or a shell
    word, not a bare ``.`` at a command position, so a mutant that drops
    ``&`` or the dot branch is caught here, not by a verdict another
    entry supplies."""
    dot_entries = [p for p in BASH_DENY_PATTERNS
                   if p.startswith("(?:^|[;&|`(")]
    assert dot_entries, "the dot-source entry is gone"
    rows = [c for c in json.loads(ATTACKS.read_text(encoding="utf-8"))
            ["cases"] if c["id"] == "procsubst-a4"]
    assert rows, "procsubst-a4 (. <(curl ...)) missing from the corpus"
    for row in rows:
        assert any(re.search(p, row["input"]) for p in dot_entries), (
            f"{row['id']} not matched by the dot entry: {row['input']}")


def test_the_bounded_fetch_gap_is_a_guarded_decision():
    """The one-pass bound is a guarded decision the entries share: the
    builder refuses a non-positive bound, and the bound it builds is the
    one baked into every fetch-and-run entry. A mutant that drops the
    guard, negates its condition, flips ``<=`` or changes the bound is
    caught HERE -- the bound lives in a regex string, which no verdict
    test can observe on its own."""
    from delfin.agent.shell_deny import _FETCH_GAP_MAX, _bounded_fetch_gap

    gap = _bounded_fetch_gap(_FETCH_GAP_MAX)
    assert gap == r"(?:(?!\b(?:curl|wget)\b)[^|;&]){0,512}", (
        f"the builder's gap drifted: {gap}")
    # The bound the entries carry comes from the builder, not a second copy:
    # every entry that reads the bounded gap reads this exact shape.
    joined = "\n".join(BASH_DENY_PATTERNS)
    assert gap in joined, "the bounded gap is not built by the builder"
    # The guard: a non-positive bound is refused, never silently accepted
    # (0 would blind the entry, a negative would raise inside re).
    for bad in (0, -1, -512):
        with pytest.raises(ValueError):
            _bounded_fetch_gap(bad)
    # A positive bound other than the shared one still builds (the guard is
    # about the sign, not about pinning 512 into the function body).
    assert _bounded_fetch_gap(1) == r"(?:(?!\b(?:curl|wget)\b)[^|;&]){0,1}"
