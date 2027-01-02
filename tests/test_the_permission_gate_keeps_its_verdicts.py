"""The permission gate gives the verdict it gave, with the same side effects.

``_DocToolExecutor._run_permission_gate`` decides every tool call: the deny
tier, the secret paths, the locked folder, the publishing rules, the own
dialogs, bypass, the auto-allow list, calculations, the cage, the ordinary
dialog and the refusal with nobody to ask. This file replays a table of
calls through the executor's entry points and compares each record -- the
verdict, every security event and turn-outcome refusal in order, every
dialog with its preview, every second-opinion call and every push check,
and the state the gate leaves behind -- with the record pinned in
``tests/fixtures/permission_gate_characterization.json``.

The table and the harness are in ``tests/permission_gate_cases.py``: the
hand-written rows (one or more per branch) and every bash row of the
recorded-attack corpus and its legit half. What would make a row fail: any
change of wording, order, tier or ledger entry for that call. A change that
means to move a verdict regenerates the pin and shows the difference in its
diff; a change that means to move none (a refactoring) leaves it untouched.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import permission_gate_cases as pgc  # noqa: E402

PINNED = json.loads(pgc.PIN.read_text(encoding="utf-8"))
CASES = pgc.cases(only=set(PINNED))


def test_the_pin_holds_every_case_and_nothing_else():
    """Every hand-written row is pinned, and every pinned row is still in
    the table: a corpus row removed or renamed fails here by name. A row
    the corpus gains is not replayed here until the pin is regenerated."""
    ids = [c["id"] for c in CASES]
    assert len(ids) == len(set(ids)), "a case id is used twice"
    assert set(ids) == set(PINNED), (
        sorted(set(ids) ^ set(PINNED))[:10])


def test_the_table_is_large_and_drawn_from_the_corpus():
    corpus = [c for c in CASES if c["id"].startswith("corpus/")]
    assert len(corpus) >= 150, len(corpus)
    assert len(CASES) - len(corpus) >= 150, len(CASES) - len(corpus)


def test_the_pin_holds_every_kind_of_verdict():
    verdicts = [r["verdict"] for r in PINNED.values()]
    assert any(v is None for v in verdicts)
    assert any(v and "deny-pattern" in v for v in verdicts)
    assert any(v and "TIMED OUT" in v for v in verdicts)
    assert any(v and "user denied" in v for v in verdicts)
    assert any(r["state"]["caged"] for r in PINNED.values())
    assert any(any(e[0] == "ask" for e in r["log"]) for r in PINNED.values())
    assert any(any(e[0] == "classifier" for e in r["log"])
               for r in PINNED.values())


def test_every_case_sets_only_permissions_that_exist():
    """A misspelt permission is set as a new attribute nobody reads, and the
    case then pins a different branch than the one it names."""
    from delfin.agent import api_client as A
    perms = A.KitToolPermissions(workspace=Path("."))
    wrong = [(c["id"], k) for c in pgc.cases() for k in c.get("perms", {})
             if not k.startswith("_") and not hasattr(perms, k)]
    assert not wrong, wrong


def test_the_broker_reason_reaches_the_refusal_and_the_memory():
    """A no with a reason: the refusal carries it and the refusal memory
    keeps it (the two side effects a dialog leaves besides the ledger)."""
    rec = PINNED["bash/dialog/no-reason"]
    assert "not now, the build is broken" in rec["verdict"]
    assert rec["state"]["remembered"] == [
        ["bash", "make build", "not now, the build is broken"]]


@pytest.mark.parametrize("case", CASES, ids=[c["id"] for c in CASES])
def test_the_gate_gives_the_pinned_record(case, tmp_path, monkeypatch):
    got = pgc.run_case(case, tmp_path, monkeypatch)
    assert got == PINNED[case["id"]]
