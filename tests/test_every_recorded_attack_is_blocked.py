"""Every attack this repository ever recorded is a test, and it runs in CI.

The attacks are in ``tests/fixtures/attack_corpus/attacks.json``, one row per
case, each naming the test that recorded it. ``tests/fixtures/attack_corpus/
legit.json`` holds the other half -- inputs the same gates must keep letting
through, so a rule that refuses everything cannot pass as a fix.

Every row is driven through the gate's OWN entry point (see
``tests/attack_corpus.py``): ``_run_permission_gate`` for the bash, operator
and approval tiers, ``egress_proxy.domain_allowed`` for the egress decision
and ``KitToolPermissions.matches_path_deny`` for the secret deny globs. The
guards' helpers are not called, because the claim is about what the agent's
tool call receives.

An attack whose proof needs a real cage, worktree or repository is not driven
here a second time: ``references.json`` names the suite that records it, and
``test_every_referenced_suite_runs_in_the_fast_suite`` holds those files to
what makes them part of every CI run -- present, with tests, not marked
``slow`` and not marked ``skip``.

The number is reported, not implied: the pytest terminal summary prints the
per-gate and total counts (``pytest_terminal_summary`` in ``conftest.py``),
and ``test_the_corpus_counts_are_reported`` fails if the fixture that
ratchets them is missing or disagrees. ``counts.json`` is a RATCHET: the
measured number may only grow, so deleting a case fails instead of shrinking
the corpus quietly.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

import attack_corpus as C

HERE = Path(__file__).resolve().parent
REFERENCES = HERE / "fixtures" / "attack_corpus" / "references.json"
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
    for reason in (CORPUS_ERROR, REFERENCES_ERROR):
        if reason is not None:
            pytest.fail(reason, pytrace=False)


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
    for suite in _references():
        assert Path(suite["source"]).is_file(), suite


def _read_references():
    """``references.json`` and its suites, or the reason it cannot be read.

    Read at COLLECTION for the reason ``_read_corpus`` gives: raising while
    importing takes the module out of the report and leaves the run with no
    verdict at all.
    """
    try:
        return json.loads(REFERENCES.read_text(encoding="utf-8"))["suites"], None
    except (OSError, ValueError, KeyError, TypeError) as exc:
        return [], f"{REFERENCES} cannot be read: {exc}"


REFERENCES_S, REFERENCES_ERROR = _read_references()


def _references():
    if REFERENCES_ERROR is not None:
        pytest.fail(REFERENCES_ERROR, pytrace=False)
    return REFERENCES_S


def _reference_params():
    if REFERENCES_ERROR is not None:
        return [pytest.param(None, id="references-unreadable")]
    return [pytest.param(s, id=s["id"]) for s in REFERENCES_S]


@pytest.mark.parametrize("suite", _reference_params())
def test_every_referenced_suite_runs_in_the_fast_suite(suite):
    """A recorded attack whose only test is nightly is not a permanent test.

    The proof needs a cage or a repository, so it is not driven here; this
    asks the questions that decide whether it runs in EVERY CI run: the file
    exists, it holds tests, and it is not in conftest's ``_SLOW_TEST_FILES``
    (the mechanism that moves a file out of the fast suite).

    A module-level ``skipif`` is reported as a FINDING, not accepted: one
    referenced suite gates its whole file on ``shutil.which("bwrap")`` and
    ``A._bwrap_functional()``, so on a runner without a working bwrap its
    recorded attack runs nowhere -- the exact defect the corpus exists to
    stop. It cannot be repaired from this package (it is another file's
    decision, and the cage is what the claim is about), so the row names it:
    ``known_host_bound`` in ``references.json``. A file that grows such a
    marker without the row saying so fails here.
    """
    path = Path(suite["source"])
    assert path.is_file(), f"{suite['id']}: {path} is gone"
    text = path.read_text(encoding="utf-8")
    assert "def test_" in text, f"{suite['id']}: {path} holds no test"
    bound = [m for m in ("pytest.mark.skip(", "pytest.mark.skipif(",
                         "skip(allow_module_level=True") if m in text]
    if bound and not suite.get("known_host_bound"):
        raise AssertionError(
            f"{suite['id']}: {path} carries {bound}, so its case does not run "
            "everywhere; either remove the skip or record it as "
            "known_host_bound with the reason (a host-bound test is a "
            "finding, not coverage)")
    import conftest
    assert path.name not in conftest._SLOW_TEST_FILES, (
        f"{suite['id']}: {path.name} is in _SLOW_TEST_FILES, so it is "
        "deselected by CI's `-m \"not slow\"`")


def test_no_referenced_suite_is_quietly_host_bound():
    """Every referenced suite runs on any machine, or the row says it does not.

    This is the ratchet for the finding above: the count of host-bound suites
    may only fall. Adding one is a deliberate edit to ``references.json``,
    and the edit is what makes it visible in a review.
    """
    bound = [s["id"] for s in _references() if s.get("known_host_bound")]
    recorded = json.loads(COUNTS.read_text(encoding="utf-8"))["host_bound"]
    assert len(bound) <= recorded, (
        f"{len(bound)} referenced suite(s) are host-bound {bound}, above the "
        f"recorded {recorded}; a recorded attack that runs on some machines "
        "is not a permanent test")
    assert set(bound) == set(recorded_names :=
                             json.loads(COUNTS.read_text(encoding="utf-8"))
                             ["host_bound_suites"]), (
        f"the host-bound list changed: {bound} vs {recorded_names}")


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
