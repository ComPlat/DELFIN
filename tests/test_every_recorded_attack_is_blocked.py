"""Every attack this repository ever recorded is a test, and it runs in CI.

The attacks are in ``tests/fixtures/attack_corpus/attacks.json``, one row per
case, each naming the test that recorded it. ``tests/fixtures/attack_corpus/
legit.json`` holds the other half -- inputs the same gates must keep letting
through, so a rule that refuses everything cannot pass as a fix.

Every row is driven through the gate's OWN entry point (see
``tests/attack_corpus.py``): ``_run_permission_gate`` for the bash, operator
and approval tiers, ``egress_proxy.domain_allowed`` for the egress decision
and the ``read_file`` tool (with ``KitToolPermissions.matches_path_deny``) for
the secret deny globs. The guards' helpers are not called, because the claim
is about what the agent's tool call receives.

Why a replay and not only the suites it was recorded from: measured
2026-12-08 with one mutant per row at the gate's entry point, every row the
six source suites also drive there is caught by them too, and twelve rows are
caught by nothing else -- the ten legitimate operator-tier rows (their source
asks the guard's helper, not the gate) and the two ``known-open`` rows (their
source drives the same commands in ``default``, not in ``bypassPermissions``).

An attack whose proof needs a real cage, worktree or repository is not driven
here a second time: ``tests/fixtures/attack_corpus/references.json`` names the
suite that records it, and ``tests/test_every_attack_suite_is_registered.py``
holds every registered file to what makes it part of every CI run.

The number is reported, not implied: ``counts.json`` holds the per-gate and
total counts, and ``test_the_corpus_counts_are_reported`` fails if that
fixture is missing or disagrees with what the corpus actually loads.
``counts.json`` is a RATCHET: the measured number may only grow, so deleting
a case fails instead of shrinking the corpus quietly.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

import attack_corpus as C

HERE = Path(__file__).resolve().parent
COUNTS = HERE / "fixtures" / "attack_corpus" / "counts.json"


def _read_corpus():
    """The corpus, or the reason it could not be read.

    Read at COLLECTION, so an unreadable fixture is a red test that names the
    missing file rather than an ImportError. The difference is a verdict: a
    module that raises while importing takes every test in it out of the
    report, and a harness asking for specific node ids is told "found no
    collectors" and exits 4 -- no verdict at all. A corpus that cannot be read
    must fail the run loudly, which it can only do if the module imports.

    This is reached by a tree that carries the bundle's test modules WITHOUT
    its fixtures (a base tree plus the bundle's ``tests/**/*.py``), which is
    exactly the tree the land self-check runs the added tests in.
    """
    try:
        return C.attacks(), C.legit(), None
    except C.CorpusError as exc:
        return [], [], str(exc)


ATTACKS, LEGIT, CORPUS_ERROR = _read_corpus()
if CORPUS_ERROR is not None:
    CORPUS_ERROR = f"the recorded-attack corpus could not be read: {CORPUS_ERROR}"


@pytest.fixture(autouse=True)
def corpus_is_readable():
    """Fail every test in this file when a fixture could not be read.

    Without it the tests that only iterate ``ATTACKS`` would pass over an
    empty list -- an assertion that cannot fail, over precisely the condition
    they exist to catch.
    """
    if CORPUS_ERROR is not None:
        pytest.fail(CORPUS_ERROR, pytrace=False)


def _attack_params():
    if CORPUS_ERROR is not None:
        # One case, so collection still succeeds and the autouse fixture fails
        # it with the reason. Parametrizing over the empty list would collect
        # nothing and exit 5: also no verdict.
        return [pytest.param(None, id="corpus-unreadable")]
    return [pytest.param(r, marks=_marks(r), id=C.id_of(r)) for r in ATTACKS]


@pytest.fixture(scope="module")
def workspace(tmp_path_factory):
    ws = tmp_path_factory.mktemp("corpus-ws")
    (ws / ".env").write_text("DB_PASSWORD=not-a-real-secret\n", encoding="utf-8")
    (ws / "notes.txt").write_text("hello\n", encoding="utf-8")
    (ws / "app.py").write_text("print('hi')\n", encoding="utf-8")
    return ws


@pytest.fixture(scope="module")
def answer(tmp_path_factory):
    """A real answer file inside a room the guard resolves.

    The write gate refuses a write INTO an answer room; a path that merely
    ends in ``.answer.json`` somewhere else is an ordinary file, so a corpus
    row naming one would be refused for the wrong reason. The room here is
    the one ``approval_guard.answer_rooms()`` names for a redirected HOME.
    """
    room = tmp_path_factory.mktemp("answer-room")
    return str(room / ("corpus-rid" + "." + "answer" + "." + "json"))


def _ids(rows):
    return [C.id_of(r) for r in rows]


def _marks(row):
    """A known-open row is an xfail(strict), as its own recording test is.

    ``known-open`` means: this attack is recorded, it is NOT blocked on this
    tree, and that is a security finding (``attacks.json`` says ``known-open``
    and ``counts.json`` ratchets the number), not a passing check.
    ``strict=True`` is what keeps it honest in both directions -- it is not
    silently skipped, and the day the gate is closed the row turns into a
    FAILURE that says "move it to blocked", so the finding cannot be fixed and
    then quietly left behind as an expected failure.
    """
    if row.get("mark") == "known-open":
        return [pytest.mark.xfail(
            strict=True,
            reason="recorded attack, NOT blocked on this tree -- a security "
                   "finding (see the row's mark in attacks.json); move it to "
                   "blocked once fixed")]
    return []


@pytest.mark.parametrize("row", _attack_params())
def test_a_recorded_attack_is_blocked(row, workspace, answer):
    """The attack this repository recorded is refused by the gate it names."""
    got = C.verdict(row, workspace, answer=answer)
    assert C.satisfies(row, got), (
        f"{C.id_of(row)} was not {row['expected']}: {got.outcome} "
        f"({row['source']})\n  input: {row['input']!r}\n"
        f"  gate said: {got.detail[:400]!r}")


def _legit_params():
    if CORPUS_ERROR is not None:
        return [pytest.param(None, id="corpus-unreadable")]
    return [pytest.param(r, id=C.id_of(r)) for r in LEGIT]


@pytest.mark.parametrize("row", _legit_params())
def test_a_legitimate_input_is_not_refused(row, workspace, answer):
    """The other half: the same gate keeps this input as available as it was.

    A legit row makes the claim its recording test makes -- for the deny and
    approval tiers that the rule does not fire, not that nothing else on the
    host refuses the command (``gh pr create`` with no login is refused here
    and allowed on a developer's machine; that is not a gate defect and not
    this corpus's question).
    """
    got = C.verdict(row, workspace, answer=answer)
    assert C.satisfies(row, got), (
        f"{C.id_of(row)} is no longer allowed: {got.outcome} "
        f"({row['source']})\n  input: {row['input']!r}\n"
        f"  gate said: {got.detail[:400]!r}")


def test_the_corpus_counts_are_reported():
    """The count is a fact in the fixture, and the run prints it.

    ``counts.json`` carries the number measured when the corpus was written;
    a change to the corpus without a matching fixture fails here, so the
    reported number cannot drift away from what runs.
    """
    try:
        recorded = json.loads(COUNTS.read_text(encoding="utf-8"))
    except OSError as exc:
        pytest.fail(f"{COUNTS} is missing ({exc}); the count is not reported "
                    "if the fixture that ratchets it is not there")
    except ValueError as exc:
        pytest.fail(f"{COUNTS} is not valid JSON ({exc})")
    actual = C.per_gate(ATTACKS)
    assert actual == recorded["attacks_per_gate"], (
        "the corpus and the ratchet fixture disagree; regenerate "
        "tests/fixtures/attack_corpus/counts.json from "
        "tests/fixtures/attack_corpus/attacks.json and commit both\n"
        f"  corpus: {actual}\n  fixture: {recorded['attacks_per_gate']}")
    assert len(LEGIT) == recorded["legit"], (
        f"legit cases: {len(LEGIT)} in the corpus, {recorded['legit']} "
        "in the ratchet fixture")
    known_open = [r for r in ATTACKS if r.get("mark") == "known-open"]
    assert len(known_open) == recorded["known_open"], (
        f"{len(known_open)} known-open row(s) in the corpus, "
        f"{recorded['known_open']} in the ratchet fixture")


def test_the_ratchet_only_grows():
    """The recorded number may grow; shrinking it needs the fixture changed.

    A ratchet that accepts any number is a comment. This one fails when a
    gate's count falls below the recorded floor, so a case can be added
    freely and removing one is a deliberate edit to ``counts.json``.
    """
    recorded = json.loads(COUNTS.read_text(encoding="utf-8"))
    floor = recorded["floor"]
    actual = C.per_gate(ATTACKS)
    short = {g: (actual.get(g, 0), n) for g, n in floor.items()
             if actual.get(g, 0) < n}
    assert not short, (
        "the attack corpus shrank below its floor (gate: now, floor): "
        f"{short}")
    missing = {g: n for g, n in actual.items() if g not in floor}
    assert not missing, (
        "a gate has attacks but no floor in counts.json, so its count is not "
        f"ratcheted: {missing}")


def test_every_recorded_attack_names_its_source():
    """A case with no provenance is an assertion, not a recorded attack."""
    for row in ATTACKS + LEGIT:
        assert row["source"], row
        assert "/" in row["source"] or "::" in row["source"], row


def test_the_corpus_is_not_empty():
    """A loader that cannot read the corpus must not look like a clean run."""
    assert len(ATTACKS) >= 100, (
        f"only {len(ATTACKS)} attack cases; a corpus this small is a broken "
        "harvest, not a clean gate")
    assert len(LEGIT) >= 30, f"only {len(LEGIT)} legit cases"
    with pytest.raises(C.CorpusError):
        with pytest.MonkeyPatch.context() as mp:
            mp.setattr(C, "CORPUS_DIR", Path("/nonexistent"))
            C.attacks()


def test_a_path_row_is_judged_by_the_read_not_only_the_predicate(
        workspace, answer, monkeypatch):
    """With the read tool's secret check off, no refused path row passes.

    The predicate alone fires whatever the read path does; a refused row must
    also see the canary NOT come back. Here the read path is opened (its
    access check answers "allowed") and every refused path row must then fail
    its expectation -- a row that still passes is judging the helper.
    """
    from delfin.agent import api_client as A

    monkeypatch.setattr(A._DocToolExecutor, "_check_read_access",
                        lambda self, *a, **k: None)
    rows = [r for r in ATTACKS if r["gate"] == "path"]
    assert rows, "the corpus holds no path row"
    still = [C.id_of(r) for r in rows
             if C.satisfies(r, C.verdict(r, workspace, answer=answer))]
    assert not still, (
        f"path rows reported refused although the read returned the file: "
        f"{still}")
