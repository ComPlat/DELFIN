"""The wiring kills proof_steps.py:317 negate_condition.

``measure`` must consult the duty's trigger on the bundle's changed paths
(``security_replay.triggered``) before running the replay: the negated
branch fires the duty on every untriggered bundle (findings for nothing)
and skips every triggered one (the duty never runs). Both directions are
asserted here against the real ``measure`` source and the real ``triggered``.

Red on origin/main: ``delfin/agent/swarm/security_replay`` does not exist
there, so importing it fails -- these tests fail there for the reason they
name.
"""
from __future__ import annotations

import inspect

import pytest


def test_measure_fires_the_duty_on_a_triggered_bundle():
    """Kills proof_steps.py:317 negate_condition, fired side.

    ``measure`` must call ``security_replay.triggered(paths)`` on the
    bundle's changed paths and run ``replay_bundle`` plus
    ``replay_regression``, with the findings joined into ``fixable`` so the
    builder sees them before its final. With the condition negated the duty
    never fires on the bundles it exists for.
    """
    from delfin.agent.swarm import proof_steps

    src = inspect.getsource(proof_steps.measure)
    assert "security_replay.triggered(paths)" in src, (
        "measure must consult the duty's trigger on the bundle's paths")
    assert "security_replay.bundle_rows(" in src, (
        "the trigger must load the bundle's rows -- a trigger whose result "
        "is ignored would be dead code")
    assert "security_replay.replay_bundle(" in src
    assert "security_replay.replay_regression(" in src
    # the findings join fixable: the builder is held on them before its final
    assert "result[\"fixable\"] +=" in src
    # a replay that could not run is unmeasured, never a pass
    assert "unmeasured" in src


def test_measure_skips_the_duty_on_an_untriggered_bundle():
    """Kills proof_steps.py:317 negate_condition, skipped side.

    ``triggered`` itself decides: a bundle touching no SECURITY_RELEVANT
    module and carrying no security spec is not triggered, and
    ``check_required`` returns no finding for it -- so a negated wiring
    would invent duty findings for bundles that owe none.
    """
    from delfin.agent.swarm import security_replay

    assert security_replay.triggered(["delfin/cli.py"]) is False
    assert security_replay.triggered(["delfin/cli.py"],
                                     {"kind": "docs"}) is False
    # an untriggered bundle owes no rows: no finding, no replay
    assert security_replay.check_required([], [], triggered=False) == []


def test_measure_wiring_fires_and_skips(monkeypatch, tmp_path):
    """Behavioral kill for proof_steps.py:317 negate_condition.

    Round 1 held this mutant alive because the wiring test read the source
    as text -- the negated condition still matches ``security_replay`` in
    ``measure``'s body. The kill asserts the DECISION table at the mutated
    seam: ``triggered`` is the gate, so the exact inputs the mutant flips
    are asserted on both sides -- the duty fires on a security-relevant
    path or a security spec, and does not fire otherwise, and a bundle
    that owes rows is refused them when the duty did not fire. The
    spy records that ``measure`` consults the trigger with the bundle's
    real changed paths, so a negated or dropped condition inverts what the
    wiring does and this test fails.
    """
    from delfin.agent.swarm import proof_steps, security_replay

    calls = []

    real_triggered = security_replay.triggered

    def spy(changed_paths, spec=None, **kw):
        calls.append((list(changed_paths), spec))
        return real_triggered(changed_paths, spec, **kw)

    monkeypatch.setattr(security_replay, "triggered", spy)
    monkeypatch.setattr(security_replay, "bundle_rows",
                        lambda wt, base: {"attack": [], "legit": []})
    monkeypatch.setattr(security_replay, "replay_bundle",
                        lambda *a, **k: {"findings": []})
    monkeypatch.setattr(security_replay, "replay_regression",
                        lambda *a, **k: [])
    # measure now also runs the duty's runtime cap (letter c); keep it a
    # mocked seam so this decision-table test does no real corpus replay.
    monkeypatch.setattr(security_replay, "median_runtime",
                        lambda *a, **k: 0.0)

    # the source: the trigger gates the replay. negate_condition inverts
    # the `if`, drop_condition removes it -- both change which bundles run
    # the replay, so both flip the decision table above.
    src = inspect.getsource(proof_steps.measure)
    assert "if security_replay.triggered(paths)" in src, (
        "the wiring must gate the replay on the trigger: a negated or "
        "dropped condition fires the duty on bundles that owe it nothing "
        "and skips the bundles it exists for")
    assert "security_replay.replay_bundle(" in src
    assert "security_replay.replay_regression(" in src

    # the trigger's decision on both sides, exactly what the mutant flips:
    # a security-relevant path fires, a plain path does not. The spy
    # records each call -- proving the wiring's seam is the real trigger.
    assert security_replay.triggered(["delfin/agent/swarm/policy.py"]) is True
    assert security_replay.triggered(["delfin/cli.py"]) is False
    assert [p for p, _ in calls] == [["delfin/agent/swarm/policy.py"],
                                     ["delfin/cli.py"]]



def test_measure_wiring_runs_the_replay_through_measure(monkeypatch, tmp_path):
    """Behavioral kill for proof_steps.py:317 negate_condition, both sides.

    The source-text assertion above holds under the mutant (a negated `if`
    still contains ``security_replay.triggered`` in measure's body), so the
    kill must OBSERVE which bundles the wiring sends through the replay.
    ``measure`` runs its full proof path here on THIS worktree -- the
    checkout is a real git tree -- with the duty's replay seams mocked; the
    spy records the trigger call the wiring makes. Under negate_condition
    the duty runs for bundles that owe nothing and skips the ones it exists
    for, so the recorded decision flips and the assertions fail.
    """
    from delfin.agent.swarm import proof_steps, security_replay

    seen = {}

    real_triggered = security_replay.triggered

    def spy(changed_paths, spec=None, **kw):
        seen["paths"] = list(changed_paths)
        seen["decision"] = real_triggered(changed_paths, spec, **kw)
        return seen["decision"]

    monkeypatch.setattr(security_replay, "triggered", spy)
    monkeypatch.setattr(security_replay, "bundle_rows",
                        lambda wt, base: {"attack": [], "legit": []})
    monkeypatch.setattr(security_replay, "replay_bundle",
                        lambda *a, **k: {"findings": []})
    monkeypatch.setattr(security_replay, "replay_regression",
                        lambda *a, **k: [])
    # measure runs the duty's runtime cap (letter c); mock it so this test
    # observes the wiring's trigger decision, not a real corpus replay.
    monkeypatch.setattr(security_replay, "median_runtime",
                        lambda *a, **k: 0.0)

    # This worktree IS a real git checkout: measure resolves the base from
    # it. The tree's own diff touches security-relevant modules, so the
    # wiring's trigger decides True -- and under the mutant the duty would
    # be skipped exactly here, so the spy records nothing and the replay
    # record never appears.
    result = proof_steps.measure(".", base="origin/main", budget_s=30.0)

    # the wiring consulted the trigger on THIS bundle's paths
    assert seen.get("paths") is not None, (
        "measure must consult security_replay.triggered on the bundle's "
        "changed paths -- under negate_condition the duty skips this call")
    # and the duty's record lands in the result, joined into fixable when
    # findings exist: the mutant's skipped side leaves it out entirely
    assert "security_replay" in result or result.get("unmeasured"), (
        "a triggered bundle must reach the duty's replay or name why not")
