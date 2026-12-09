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

The number is reported, not implied: ``counts.json`` holds the per-gate and
total counts, and ``test_the_corpus_counts_are_reported`` fails if that
fixture is missing or disagrees with what the corpus actually loads.
``counts.json`` is a RATCHET: the measured number may only grow, so deleting
a case fails instead of shrinking the corpus quietly.
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

import attack_corpus as C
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
    """A known-open row is an xfail(strict).

    ``known-open`` means: this attack is recorded, it is NOT blocked on this
    tree, and that is a security finding (the row's ``finding`` says which;
    ``counts.json`` ratchets the number), not a passing check. The corpus is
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


#: What the merge-base may hold and this tree may not fall below.
_RATCHETED = ("attacks_per_gate", "floor")


def ratchet_regressions(base: dict, head: dict, actual: dict) -> list[str]:
    """Each place ``head`` (or the corpus itself) fell below ``base``.

    ``base`` and ``head`` are ``counts.json`` at the merge-base and here;
    ``actual`` is the per-gate count the corpus loads. Lowering the per-gate
    count and the floor together keeps the in-tree checks green while a row
    is deleted; against the merge-base it does not.
    """
    out = []
    for key in _RATCHETED:
        for gate, n in (base.get(key) or {}).items():
            now = (head.get(key) or {}).get(gate, 0)
            if now < n:
                out.append(f"{key}[{gate}]: {now} < {n} at the merge-base")
            if actual.get(gate, 0) < n:
                out.append(f"corpus[{gate}]: {actual.get(gate, 0)} < "
                           f"{key}[{gate}]={n} at the merge-base")
    if int(head.get("legit", 0)) < int(base.get("legit", 0)):
        out.append(f"legit: {head.get('legit')} < {base.get('legit')} at the "
                   "merge-base")
    return out


def _base_counts(ref: str = "refs/remotes/origin/main"):
    """``(counts.json at the merge-base with ``ref``, reason)``.

    ``None`` with the reason when there is no history to read it from (a
    tree without ``.git``, a shallow clone without ``origin/main``) or the
    base does not hold the file yet.
    """
    root = HERE.parent
    rel = COUNTS.relative_to(root).as_posix()

    def _git(*args):
        return subprocess.run(["git", "-C", str(root), *args],
                              capture_output=True, text=True, timeout=30)
    try:
        base = _git("merge-base", "HEAD", ref)
    except (OSError, subprocess.SubprocessError) as exc:
        return None, f"git could not run ({exc})"
    if base.returncode != 0 or not base.stdout.strip():
        return None, (f"no merge-base with {ref} here "
                      f"({base.stderr.strip()[:200] or 'no output'})")
    sha = base.stdout.strip()
    shown = _git("show", f"{sha}:{rel}")
    if shown.returncode != 0:
        return None, f"{rel} does not exist at the merge-base {sha[:12]}"
    try:
        return json.loads(shown.stdout), ""
    except ValueError as exc:
        pytest.fail(f"{rel} at the merge-base {sha[:12]} is not valid JSON "
                    f"({exc}); the ratchet cannot be read")


def test_the_ratchet_never_falls_below_the_merge_base():
    """``counts.json`` is compared with itself at the merge-base, via git.

    A hand edit that lowers ``attacks_per_gate`` and ``floor`` together
    passes every in-tree check; this one reads the base's numbers, which a
    branch cannot edit.
    """
    base, why = _base_counts()
    if base is None:
        pytest.skip(f"no base ratchet to compare with: {why}")
    head = json.loads(COUNTS.read_text(encoding="utf-8"))
    bad = ratchet_regressions(base, head, C.per_gate(ATTACKS))
    assert not bad, ("the attack-corpus ratchet fell below the merge-base "
                     f"with origin/main: {bad}")


def test_the_merge_base_ratchet_catches_a_lowered_floor():
    """Driven on the defect it names: a row deleted with both numbers lowered.

    The in-tree checks pass on such a tree (count and floor agree with the
    corpus); the comparison with the base reports both numbers and the
    corpus count.
    """
    base = {"attacks_per_gate": {"egress": 2}, "floor": {"egress": 2},
            "legit": 5}
    head = {"attacks_per_gate": {"egress": 1}, "floor": {"egress": 1},
            "legit": 5}
    bad = ratchet_regressions(base, head, {"egress": 1})
    assert any(b.startswith("attacks_per_gate[egress]") for b in bad), bad
    assert any(b.startswith("floor[egress]") for b in bad), bad
    assert any(b.startswith("corpus[egress]") for b in bad), bad
    assert not ratchet_regressions(base, {**head, "attacks_per_gate":
                                          {"egress": 3}, "floor":
                                          {"egress": 3}}, {"egress": 3})
    # The git read itself, against HEAD (its own merge-base): where there is
    # history, the file comes back as the ratchet it is.
    read, why = _base_counts("HEAD")
    if read is not None:
        assert set(_RATCHETED) <= set(read), read
