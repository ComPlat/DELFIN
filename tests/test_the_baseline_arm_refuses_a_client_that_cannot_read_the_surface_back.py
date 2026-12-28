"""The baseline arm refuses a client that cannot read its tool list back.

Finding F2 of PACKAGE v5-agent-security-small. ``engine_factory_for``
applied ``narrow_tool_surface`` and then verified the list only ``if
callable(enforced)``: a client whose narrow accepts the lists silently but
that exposes no ``enforced_tool_surface`` fell through and was returned
tagged ``baseline`` with nothing verified, contradicting the docstring's
promise that the deny list is verified by reading it back.

Product path: ``bench run --arm baseline`` through
``agent_cli.main`` -> ``cli_bench.cmd_bench`` -> ``bench_arms.resolve_run_arm``
-> ``engine_factory_for``. A real client from ``api_client`` exposes both
methods; the fake here is a client whose surface cannot be read back, the
shape the guard is for.

RED on origin/main: the factory returns the engine (``bench_arm ==
'baseline'``) instead of raising ``ArmRefused``.
"""

from __future__ import annotations

import pytest

from delfin.agent import bench_arms as ba
from delfin.agent import cli as agent_cli

_TASK = "science_a_number_carries_its_unit_and_its_factor"


class _WriteOnlySurfaceClient:
    """Accepts the deny list, exposes no way to read it back."""

    def __init__(self):
        self.seen = None

    def narrow_tool_surface(self, allowed=(), denied=()):
        self.seen = (tuple(allowed), tuple(denied))


class _Engine:
    cost_usd = 0.0

    def __init__(self, client):
        self.client = client


def _factory_for(client):
    def make(model, backend, provider, mode, task_class="", **kw):
        return _Engine(client)
    return make


def test_a_client_whose_surface_cannot_be_read_back_is_refused():
    """INPUT THAT FAILS IT: a client with narrow_tool_surface and no
    enforced_tool_surface. On origin/main the factory returns the engine
    tagged baseline with the deny list unverified."""
    client = _WriteOnlySurfaceClient()
    f = ba.engine_factory_for("baseline", _factory_for(client))
    with pytest.raises(ba.ArmRefused) as e:
        f("m", "api", "kit", "dashboard")
    msg = str(e.value)
    assert "baseline" in msg
    assert "read" in msg.lower() or "verif" in msg.lower(), msg


def test_the_cli_baseline_arm_refuses_this_client_at_run_start(
        monkeypatch, capsys):
    """The same refusal through the product entry point: ``bench run
    --arm baseline`` stops before any task runs when the client cannot
    read the surface back."""
    from delfin.agent import benchmark_runner as _br

    client = _WriteOnlySurfaceClient()
    captured = {}

    def _capture(tasks, *, model, engine_factory=None, **kw):
        captured["factory"] = engine_factory
        return []

    monkeypatch.setattr(_br, "run_suite", _capture)
    monkeypatch.setattr(_br, "_default_engine_factory",
                        _factory_for(client))
    rc = agent_cli.main(["bench", "run", "--model", "kit.test",
                         "--provider", "kit", "--arm", "baseline",
                         "--task", _TASK])
    assert rc == 0, capsys.readouterr()
    factory = captured["factory"]
    with pytest.raises(ba.ArmRefused):
        factory("kit.test", "api", "kit", "science", "", permission_mode="")


def test_the_real_client_shape_still_builds_a_baseline_engine():
    """Control: passes on origin/main and on the branch. A client that
    takes the lists AND reads them back yields a baseline engine."""

    class _Perms:
        def __init__(self):
            self.session_allowed_tools = frozenset()
            self.session_denied_tools = frozenset()

    class _Client:
        def __init__(self):
            self._perms = _Perms()

        def narrow_tool_surface(self, allowed=(), denied=()):
            self._perms.session_allowed_tools = frozenset(allowed)
            self._perms.session_denied_tools = frozenset(denied)

        def enforced_tool_surface(self):
            p = self._perms
            return (tuple(sorted(p.session_allowed_tools or ())),
                    tuple(sorted(p.session_denied_tools or ())))

    client = _Client()
    f = ba.engine_factory_for("baseline", _factory_for(client))
    engine = f("m", "api", "kit", "dashboard")
    assert getattr(engine, "bench_arm", None) == "baseline"


def test_a_client_that_drops_a_denied_tool_from_the_read_back_is_refused():
    """INPUT THAT FAILS IT: narrow_tool_surface accepts the deny list but
    the client's read-back omits skill_share (it kept the rest). The missing
    name is named in the ArmRefused; on origin/main the if/raise pair here
    is the only thing that refuses it."""

    class _LossyClient(_WriteOnlySurfaceClient):
        def enforced_tool_surface(self):
            _allowed, denied = self.seen
            return (), tuple(t for t in denied if t != "skill_share")

    client = _LossyClient()
    f = ba.engine_factory_for("baseline", _factory_for(client))
    with pytest.raises(ba.ArmRefused) as e:
        f("m", "api", "kit", "dashboard")
    msg = str(e.value)
    assert "skill_share" in msg, msg
    assert "did not keep" in msg, msg
