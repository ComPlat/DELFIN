"""The split arm refuses an engine that carries no client.

The split arm's one difference from the shipped agent is HOW a task is
answered: a planner turn plans it, one executor turn per planned task
does the work, an aggregator turn writes the final answer. Every turn is
a delegate run (:func:`subagents.run_subagent`), and every delegate
shares the PARENT client — so an engine whose client is missing cannot
host the sequence at all. Running it anyway would produce an arm that
silently IS the full agent (the delegates fail, the arm reports the
single turn's result), and the pair would measure nothing while reading
as a measurement.

So ``split_engine_factory`` raises :class:`ArmRefused` when the engine it
built has no client. This test is the input that guard is for: a factory
whose engine carries no client.

Product path: ``bench run --arm split`` through
``agent_cli.main`` -> ``cli_bench.cmd_bench`` ->
``bench_arms.resolve_run_arm`` -> ``engine_factory_for`` ->
``split_engine_factory``. The engine is a stand-in with no client, the
shape the guard is for; a real client is built by the real factory.

RED on origin/main for the reason it names: the split arm does not exist
there — ``engine_factory_for("split", ...)`` raises ``ArmRefused`` with
"unknown benchmark arm" BEFORE reaching any client check, so the refusal
this test names ("no client") is never reached; on the branch the same
call raises the client refusal. The control (an engine WITH a client is
returned, not refused) passes on the branch; on origin/main it also
fails, because there is no split arm to return.
"""
from __future__ import annotations

import pytest

from delfin.agent import bench_arms as ba


class _Engine:
    """A stand-in engine: carries whatever client it is built with."""

    cost_usd = 0.0

    def __init__(self, client):
        self.client = client


class _Client:
    """A stand-in client: the delegates would share this one."""


def _factory_for(client):
    def make(model, backend, provider, mode, task_class="", **kw):
        return _Engine(client)
    return make


def test_the_split_arm_refuses_an_engine_with_no_client():
    """INPUT THAT FAILS IT: a factory whose engine has no client. The
    guard must refuse with the client refusal, not return an engine the
    split sequence could not run on."""
    f = ba.engine_factory_for("split", _factory_for(None))
    with pytest.raises(ba.ArmRefused) as e:
        f("m", "api", "kit", "dashboard")
    assert "no client" in str(e.value), (
        f"the refusal should name the missing client, got: {e.value}")


def test_the_split_arm_returns_an_engine_that_has_a_client():
    """The control: with a client present the factory returns the engine
    tagged with the arm — the refusal is about the missing client, not a
    blanket refusal of the split arm."""
    f = ba.engine_factory_for("split", _factory_for(_Client()))
    engine = f("m", "api", "kit", "dashboard")
    assert engine is not None
    assert getattr(engine, "bench_arm", "") == "split", (
        "the returned engine should carry the split arm")