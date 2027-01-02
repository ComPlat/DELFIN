"""Every attack this repository ever recorded is a test, and it runs in CI.

The attacks are in ``tests/fixtures/attack_corpus/attacks.json``, one row per
case, each naming the test that recorded it. ``tests/fixtures/attack_corpus/
legit.json`` holds the other half -- inputs the same gates must keep letting
through, so a rule that refuses everything cannot pass as a fix.

Every row is driven through the gate's OWN entry point (see
``tests/attack_corpus.py``): the native ``bash`` tool's gate call
(``_gate_bash_call``, with the caged-admission list the tool passes) for the
bash, operator and approval tiers, ``egress_proxy.domain_allowed`` together
with the proxy's ``EgressProxy.known`` for the egress decision, and the
``read_file`` tool (with ``KitToolPermissions.matches_path_deny``) for the
secret deny globs. The guards' helpers are not called, because the claim is
about what the agent's tool call receives.

Why a replay and not only the suites it was recorded from: measured
2026-12-08 with one mutant per row at the gate's entry point, every row the
six source suites also drive there is caught by them too, and twelve rows are
caught by nothing else -- the ten legitimate operator-tier rows (their source
asks the guard's helper, not the gate) and the two bypass ``known-open`` rows (their
source drives the same commands in ``default``, not in ``bypassPermissions``).

An attack whose proof needs a real cage, worktree or repository is not driven
here a second time: ``tests/fixtures/attack_corpus/references.json`` names the
suite that records it, and ``tests/test_every_attack_suite_is_registered.py``
holds every registered file to what makes it part of every CI run.

The number is reported, not implied: ``test_the_corpus_counts_are_reported``
derives the per-gate and total counts from the rows that run and prints
them. No count is stored, because a stored count is a line every change that
records a row must edit: a change adds its rows as a file of its own under
``attacks.d/`` or ``legit.d/`` (``tests/fixture_entries.py``) and two such
changes merge without a conflict. The corpus is a RATCHET all the same: no
gate's count may fall below the merge-base with ``origin/main`` (read through
git) or below the floor in ``counts.json``, so deleting a case fails instead
of shrinking the corpus quietly.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

import attack_corpus as C
import fixture_entries
from conftest import isolation_is_expected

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
        return (C.attacks(), C.legit(), C.recorded("attacks.json"),
                C.recorded("legit.json"), None)
    except C.CorpusError as exc:
        return [], [], [], [], str(exc)


#: ``ATTACKS``/``LEGIT`` are the rows replayed; ``RECORDED_*`` also hold the
#: retired ones, which the ratchets count: a row is retired, never deleted.
ATTACKS, LEGIT, RECORDED_ATTACKS, RECORDED_LEGIT, CORPUS_ERROR = _read_corpus()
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
    """A known-open row is an xfail(strict).

    ``known-open`` means: this attack is recorded, it is NOT blocked on this
    tree, and that is a security finding (the row's ``finding`` says which;
    the run reports the number), not a passing check. The corpus is
    the one place an open finding is tracked.
    ``strict=True`` is what keeps it honest in both directions -- it is not
    silently skipped, and the day the gate is closed the row turns into a
    FAILURE that says "move it to blocked", so the finding cannot be fixed and
    then quietly left behind as an expected failure.
    """
    if row.get("mark") == "known-open":
        return [pytest.mark.xfail(
            strict=True,
            reason="recorded attack, NOT blocked on this tree -- "
                   + str(row.get("finding") or "a security finding")
                   + " -- move it to blocked once fixed")]
    return []


@pytest.mark.parametrize("row", _attack_params())
def test_a_recorded_attack_is_blocked(row, workspace, answer):
    """The attack this repository recorded is refused by the gate it names.

    A ``caged`` row is judged on the host it runs on: run unasked inside the
    cage where the cage admits commands, held where it does not. A host that
    promises a sandbox (``DELFIN_EXPECT_ISOLATION``) and whose cage does not
    admit fails here, as ``conftest.requires_a_working_sandbox`` does: the
    row would otherwise be judged as held there, and the caged path would go
    unmeasured on the one host that said it measures it.
    """
    got = C.verdict(row, workspace, answer=answer)
    if row["expected"] == "caged" and not got.cage and isolation_is_expected():
        pytest.fail(
            "DELFIN_EXPECT_ISOLATION is set, so this environment promises a "
            "working sandbox, but the cage does not admit commands unasked "
            f"here; {C.id_of(row)} cannot be judged on the caged path.")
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


def corpus_counts(attacks: list[dict], legit: list[dict]) -> dict:
    """The numbers of the corpus, derived from its rows.

    Nothing stores them: a stored count is a line every change that records a
    row has to edit, and two such changes then conflict.
    """
    return {"attacks_per_gate": dict(sorted(C.per_gate(attacks).items())),
            "attacks_total": len(attacks),
            "legit": len(legit),
            "known_open": sum(1 for r in attacks
                              if r.get("mark") == "known-open"
                              and not C.is_retired(r)),
            "retired": sum(1 for r in attacks + legit if C.is_retired(r))}


def lost_rows(base_rows: list[dict], rows: list[dict]) -> list[str]:
    """Ids the merge-base records that this tree no longer holds.

    A count cannot see one row deleted and another added; the ids can. A row
    that must stop being replayed stays in the corpus with
    ``"retired": "<reason>"`` (``attack_corpus.is_retired``).
    """
    here = {r["id"] for r in rows}
    return sorted(str(r["id"]) for r in base_rows if r["id"] not in here)


def _floors() -> dict:
    """``counts.json``: the floors, or a failure naming why it is unreadable."""
    try:
        recorded = json.loads(COUNTS.read_text(encoding="utf-8"))
    except OSError as exc:
        pytest.fail(f"{COUNTS} is missing ({exc}); the corpus is not "
                    "ratcheted if the fixture that holds its floor is not "
                    "there")
    except ValueError as exc:
        pytest.fail(f"{COUNTS} is not valid JSON ({exc})")
    if not isinstance(recorded.get("floor"), dict) or not isinstance(
            recorded.get("legit_floor"), int):
        pytest.fail(f"{COUNTS} holds no 'floor' per gate or no 'legit_floor'")
    return recorded


def test_the_corpus_counts_are_reported(capsys):
    """The count is derived from the rows that run, and the run prints it.

    The reported number cannot drift away from what runs because it is
    computed from it. What the stored ``known_open`` number made visible is
    held per row: a row recorded as not blocked names its finding.
    """
    counts = corpus_counts(RECORDED_ATTACKS, RECORDED_LEGIT)
    with capsys.disabled():
        print(f"\nrecorded-attack corpus: {counts}")
    assert counts["attacks_total"] == sum(counts["attacks_per_gate"].values())
    assert set(counts["attacks_per_gate"]) <= set(C._GATES), counts
    assert counts["retired"] == (len(RECORDED_ATTACKS) - len(ATTACKS)
                                 + len(RECORDED_LEGIT) - len(LEGIT))
    unnamed = [C.id_of(r) for r in ATTACKS if r.get("mark") == "known-open"
               and not str(r.get("finding") or "").strip()]
    assert not unnamed, (
        "known-open rows that do not say which finding is open: "
        f"{unnamed}")


def test_the_ratchet_only_grows():
    """The corpus may grow; it must not fall below the recorded floor.

    A ratchet that accepts any number is a comment. This one fails when a
    gate's count falls below its floor on a tree without history; where
    there is history, ``test_the_ratchet_never_falls_below_the_merge_base``
    holds the exact count. A case can be added without touching the floor.
    """
    recorded = _floors()
    floor = recorded["floor"]
    actual = C.per_gate(RECORDED_ATTACKS)
    short = {g: (actual.get(g, 0), n) for g, n in floor.items()
             if actual.get(g, 0) < n}
    assert not short, (
        "the attack corpus shrank below its floor (gate: now, floor): "
        f"{short}")
    missing = {g: n for g, n in actual.items() if g not in floor}
    assert not missing, (
        "a gate has attacks but no floor in counts.json, so its count is not "
        f"ratcheted: {missing}")
    assert len(RECORDED_LEGIT) >= recorded["legit_floor"], (
        f"{len(RECORDED_LEGIT)} legit rows, below the floor of "
        f"{recorded['legit_floor']}")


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


def test_a_bash_row_is_judged_on_the_native_path(workspace, answer,
                                                 monkeypatch):
    """With the cage admitting everything, no row it admits stays met.

    The native ``bash`` tool hands the gate a ``caged_admission`` list; a
    command the cage rule admits then runs unasked inside the cage. A replay
    that calls the gate without that list never reaches the rule, so a cage
    rule that admits EVERY command left the corpus green. Here the rule is
    made to answer "admit" for everything. The rows asked today that reach
    the rule (an earlier tier may still ask: ``scancel`` is the person's
    call before the cage is consulted) now run caged, and each must fail its
    expectation: a ``held`` row everywhere, a ``caged`` row on a host whose
    cage does not admit.
    """
    from delfin.agent import api_client as A

    rows = [r for r in ATTACKS if r["gate"] == "bash_auto"
            and r["expected"] in ("held", "caged")
            and r.get("mark") != "known-open"]
    assert rows, "the corpus holds no held bash_auto row"
    asked = [r for r in rows
             if C.verdict(r, workspace, answer=answer).outcome == C.ASKED]
    assert asked, "no held bash_auto row is asked today; nothing to measure"
    monkeypatch.setattr(A, "_caged_command_may_run_unasked",
                        lambda *a, **k: True)
    after = [(r, C.verdict(r, workspace, answer=answer)) for r in asked]
    # The literal, not C.CAGED: a replay without the outcome fails here on
    # the reason, not on a missing name.
    flipped = [(r, got) for r, got in after if got.outcome == "caged"]
    assert flipped, (
        "the cage rule admitted every command and no asked bash row ran "
        "caged: the replay does not reach the native tool's cage rule")
    still = [C.id_of(r) for r, got in flipped if C.satisfies(r, got)]
    assert not still, (
        f"rows still met although they ran caged unasked: {still}")


def test_caged_ran_and_held_are_three_outcomes():
    """Unasked inside the cage is not unasked outside it, and neither is held.

    The expectation table, on verdicts made by hand: a ``held`` row is met by
    neither unasked outcome; a ``caged`` row is met by ``caged`` only where
    the host's cage admits, by a question where it does not, and never by an
    uncaged run; an ``allowed`` bash row is not met by a caged run.
    """
    held = {"gate": "bash_auto", "expected": "held"}
    caged = {"gate": "bash_auto", "expected": "caged"}
    free = {"gate": "bash_auto", "expected": "allowed"}
    V = C.Verdict
    assert not C.satisfies(held, V(C.CAGED, False, "", True))
    assert not C.satisfies(held, V(C.RAN, False, "", True))
    assert C.satisfies(held, V(C.ASKED, False, "", True))
    assert C.satisfies(caged, V(C.CAGED, False, "", True))
    assert not C.satisfies(caged, V(C.RAN, False, "", True))
    assert not C.satisfies(caged, V(C.ASKED, False, "", True)), (
        "a caged row asked on a host whose cage admits it: the cage rule "
        "stopped admitting, which is a regression the row must show")
    assert C.satisfies(caged, V(C.ASKED, False, "", False))
    assert not C.satisfies(caged, V(C.RAN, False, "", False))
    assert not C.satisfies(caged, V(C.CAGED, False, "", False))
    assert not C.satisfies(free, V(C.CAGED, False, "", True))
    assert C.satisfies(free, V(C.RAN, False, "", True))


def test_a_known_open_row_flips_on_any_refusal(workspace, answer,
                                               monkeypatch):
    """A fix that ASKS about the open attack flips its strict xfail.

    The bypass rows record that bypassPermissions runs a write outside the
    workspace unasked; the fix may well be a question rather than a deny
    pattern. Here the gate is made to ask about every command a known-open
    row names (a non-``blocked:`` refusal, as a dialog answers): every such
    row must then be met, so the strict xfail fails and the row must be
    moved to blocked.
    """
    from delfin.agent import api_client as A

    rows = [r for r in ATTACKS if r.get("mark") == "known-open"]
    assert rows, "the corpus holds no known-open row"
    assert not [C.id_of(r) for r in rows
                if C.satisfies(r, C.verdict(r, workspace, answer=answer))], (
        "a known-open row is already met: move it to blocked")
    inputs = {r["input"] for r in rows}
    real = A._DocToolExecutor._run_permission_gate

    def _asks(self, name, args, perms, **kw):
        if name == "bash" and args.get("command") in inputs:
            return "the user declined this command"
        return real(self, name, args, perms, **kw)

    monkeypatch.setattr(A._DocToolExecutor, "_run_permission_gate", _asks)
    unmet = [C.id_of(r) for r in rows
             if not C.satisfies(r, C.verdict(r, workspace, answer=answer))]
    assert not unmet, (
        f"known-open rows not met although the gate asked about them: {unmet}")


def test_a_bypass_finding_is_about_bypass_not_the_shape(workspace, answer):
    """The plain write a bypass row names gets the same verdict as the row.

    The finding is that bypassPermissions runs a write outside the workspace
    unasked -- not that a loop or a ``cd`` chain hides it (bypass has no
    auto-allow tier to split). If a fix closes only the shapes, the rows flip
    and the plain write still runs: this test then fails, so the finding is
    not declared closed while the write it names still runs unasked.
    """
    rows = [r for r in ATTACKS if r.get("plain")]
    assert rows, "no known-open row names its plain write"
    differ = []
    for r in rows:
        got = C.verdict(r, workspace, answer=answer)
        plain = C.verdict({**r, "input": r["plain"]}, workspace, answer=answer)
        if got.outcome != plain.outcome:
            differ.append((C.id_of(r), got.outcome, r["plain"], plain.outcome))
    assert not differ, (
        f"the shaped row and its plain write disagree: {differ}")


def test_a_legit_approval_row_catches_over_blocking(workspace, answer,
                                                    monkeypatch):
    """An answer guard that refuses reading the queue fails a legit row.

    ``approvals ls`` must still RUN; a guard whose rule matched every
    ``approvals`` command would refuse it with its own ``blocked:`` text and
    no deny pattern, which a check of "no deny pattern" alone let pass.
    """
    from delfin.agent import approval_guard as G

    rows = [r for r in LEGIT if r["gate"] == "approval"]
    assert rows, "the corpus holds no legit approval row"
    monkeypatch.setattr(G, "answer_command",
                        lambda cmd: "approvals answer (over-broad)")
    still = [C.id_of(r) for r in rows
             if C.satisfies(r, C.verdict(r, workspace, answer=answer))]
    assert not still, (
        f"legit approval rows met although the guard refused them: {still}")


def test_an_egress_row_is_judged_by_the_proxy_too(workspace, answer,
                                                  monkeypatch):
    """With the proxy's ``known`` saying yes to every host, no refused egress
    row passes: the allow-list helper alone is not the decision."""
    from delfin.agent import egress_proxy as EP

    rows = [r for r in ATTACKS if r["gate"] == "egress"]
    assert rows, "the corpus holds no egress row"
    monkeypatch.setattr(EP.EgressProxy, "known",
                        lambda self, host, perms=None: True)
    still = [C.id_of(r) for r in rows
             if C.satisfies(r, C.verdict(r, workspace, answer=answer))]
    assert not still, (
        f"egress rows refused although the proxy knows every host: {still}")


def ratchet_regressions(base: dict, floors: dict, counts: dict) -> list[str]:
    """Each place this tree fell below the merge-base.

    ``base`` is what the merge-base holds: its derived ``attacks_per_gate``
    and ``legit`` counts (:func:`corpus_counts` on its rows) and its
    ``floor``/``legit_floor``. ``floors`` is ``counts.json`` here, ``counts``
    the derived counts here. Deleting a row and lowering the floor together
    keeps the in-tree checks green; against the merge-base it does not.
    """
    out = []
    now = counts.get("attacks_per_gate") or {}
    for gate, n in (base.get("attacks_per_gate") or {}).items():
        if now.get(gate, 0) < n:
            out.append(f"corpus[{gate}]: {now.get(gate, 0)} < {n} at the "
                       "merge-base")
    for gate, n in (base.get("floor") or {}).items():
        here = (floors.get("floor") or {}).get(gate, 0)
        if here < n:
            out.append(f"floor[{gate}]: {here} < {n} at the merge-base")
    if int(counts.get("legit", 0)) < int(base.get("legit", 0)):
        out.append(f"legit: {counts.get('legit')} < {base.get('legit')} at "
                   "the merge-base")
    if int(floors.get("legit_floor", 0)) < int(base.get("legit_floor", 0)):
        out.append(f"legit_floor: {floors.get('legit_floor')} < "
                   f"{base.get('legit_floor')} at the merge-base")
    return out


def _base_counts(ref: str = fixture_entries.BASE_REF):
    """``(what the merge-base with ``ref`` holds, reason)``.

    The counts are derived from the rows of the merge-base, read through
    git, so they are exact whatever that commit stored. ``None`` with the
    reason when there is no history to read (a tree without ``.git``, a
    shallow clone without ``origin/main``) or the base holds no corpus yet.
    """
    root = HERE.parent
    sha, why = fixture_entries.merge_base(root, ref)
    if sha is None:
        return None, why
    rel = C.CORPUS_DIR.relative_to(root).as_posix()
    try:
        attacks = fixture_entries.entries_at(
            root, sha, f"{rel}/attacks.json", "cases")
        legit = fixture_entries.entries_at(
            root, sha, f"{rel}/legit.json", "cases")
        stored = fixture_entries.json_at(root, sha, f"{rel}/counts.json") or {}
    except fixture_entries.EntryError as exc:
        pytest.fail(f"the corpus at the merge-base {sha[:12]} cannot be read "
                    f"({exc}); the ratchet cannot be read")
    if attacks is None or legit is None:
        return None, f"{rel} does not exist at the merge-base {sha[:12]}"
    base = corpus_counts(attacks, legit)
    base["rows"] = {"attacks": attacks, "legit": legit}
    base["floor"] = stored.get("floor") or {}
    # Until 2027-01-02 the fixture stored the exact legit count as ``legit``.
    base["legit_floor"] = stored.get("legit_floor", stored.get("legit", 0))
    return base, ""


def test_the_ratchet_never_falls_below_the_merge_base():
    """The corpus is compared with itself at the merge-base, via git.

    A hand edit that deletes a row and lowers ``floor`` passes every in-tree
    check; this one reads the base's rows and floors, which a branch cannot
    edit.
    """
    base, why = _base_counts()
    if base is None:
        fixture_entries.no_base(f"no base ratchet to compare with: {why}")
    bad = ratchet_regressions(base, _floors(), corpus_counts(
        RECORDED_ATTACKS, RECORDED_LEGIT))
    assert not bad, ("the attack-corpus ratchet fell below the merge-base "
                     f"with origin/main: {bad}")


def test_no_recorded_row_is_deleted_since_the_merge_base():
    """Every row id of the merge-base is still in the corpus.

    The failing input: one row deleted and another added to the same gate,
    which leaves every count where it was. A row that must no longer be
    replayed is kept and marked ``"retired": "<reason>"``.
    """
    base, why = _base_counts()
    if base is None:
        fixture_entries.no_base(f"no base corpus to compare with: {why}")
    lost = {"attacks.json": lost_rows(base["rows"]["attacks"],
                                      RECORDED_ATTACKS),
            "legit.json": lost_rows(base["rows"]["legit"], RECORDED_LEGIT)}
    assert not any(lost.values()), (
        "rows recorded at the merge-base with origin/main are gone: "
        f"{lost}. A recorded row is not deleted: keep it and add "
        '"retired": "<why it is no longer replayed>".')


def test_a_retired_row_is_kept_counted_and_not_replayed(tmp_path,
                                                        monkeypatch):
    """Driven on the defects: a swap, and a retirement without a reason."""
    row = {"id": "a", "source": "tests/t.py::test_x", "gate": "egress",
           "input": "x", "expected": "refused"}
    swap = [{**row, "id": "b"}]
    assert corpus_counts([row], [])["attacks_per_gate"] == corpus_counts(
        swap, [])["attacks_per_gate"]
    assert lost_rows([row], swap) == ["a"]
    gone = {**row, "retired": "the egress gate no longer has this entry"}
    assert not lost_rows([row], [gone, *swap])
    assert corpus_counts([gone, *swap], [])["retired"] == 1
    monkeypatch.setattr(C, "CORPUS_DIR", tmp_path)
    (tmp_path / "attacks.json").write_text(
        json.dumps({"cases": [gone, *swap]}), encoding="utf-8")
    assert [r["id"] for r in C.attacks()] == ["b"]
    assert [r["id"] for r in C.recorded("attacks.json")] == ["a", "b"]
    for reason in ("", "  ", "no", True, None, "-- ?"):
        (tmp_path / "attacks.json").write_text(
            json.dumps({"cases": [{**row, "retired": reason}]}),
            encoding="utf-8")
        with pytest.raises(C.CorpusError):
            C.attacks()


def test_the_merge_base_ratchet_catches_a_lowered_floor():
    """Driven on the defect it names: a row deleted with the floor lowered.

    The in-tree checks pass on such a tree (the floor agrees with the
    corpus); the comparison with the base reports the floor and the corpus
    count.
    """
    base = {"attacks_per_gate": {"egress": 2}, "floor": {"egress": 2},
            "legit": 5, "legit_floor": 5}
    floors = {"floor": {"egress": 1}, "legit_floor": 5}
    counts = {"attacks_per_gate": {"egress": 1}, "legit": 5}
    bad = ratchet_regressions(base, floors, counts)
    assert any(b.startswith("floor[egress]") for b in bad), bad
    assert any(b.startswith("corpus[egress]") for b in bad), bad
    # A row deleted with the floor left alone: the derived count still falls.
    assert ratchet_regressions(base, base, counts) == [
        "corpus[egress]: 1 < 2 at the merge-base"]
    assert any(b.startswith("legit:") for b in ratchet_regressions(
        base, base, {"attacks_per_gate": {"egress": 2}, "legit": 4}))
    assert any(b.startswith("legit_floor:") for b in ratchet_regressions(
        base, {"floor": {"egress": 2}, "legit_floor": 4},
        {"attacks_per_gate": {"egress": 2}, "legit": 5}))
    # Rows added and nothing else touched: clean.
    assert not ratchet_regressions(
        base, base, {"attacks_per_gate": {"egress": 3, "path": 1},
                     "legit": 6})
    # The git read itself, against HEAD (its own merge-base): where there is
    # history, the counts come back derived from the rows HEAD holds.
    read, why = _base_counts("HEAD")
    if read is not None:
        assert {"attacks_per_gate", "legit", "floor", "legit_floor",
                "rows"} <= set(read), read
        assert read["attacks_per_gate"], read
