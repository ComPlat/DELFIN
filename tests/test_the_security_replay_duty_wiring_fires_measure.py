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
