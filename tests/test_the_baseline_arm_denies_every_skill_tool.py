"""The baseline arm denies every shipped skill tool, not only ``skill``.

Finding F1 of PACKAGE v5-agent-security-small. ``BASELINE_DENIED_TOOLS``
named ``skill`` and the sub-agent tools but not the sibling skill tools
``skill_propose_patch`` and ``skill_share``: a baseline arm could still
call them, and the guard test filtered the catalogue by
``startswith("subagent")`` or an exact ``skill`` so it could not see the gap.

Product path: ``agent_cli.main(["bench", "run", ..., "--arm", "baseline"])``
builds the wrapped factory and hands it to ``run_suite``; that factory
applies the deny list to the engine's client. Each test takes the factory
the real CLI built and asks the real executor gate
(``_session_tool_refusal``) about every specialist / procedure tool the
shipped catalogue lists.

RED on origin/main: ``skill_share`` and ``skill_propose_patch`` are not on
the applied deny list, so the executor gate answers ``None`` (reachable).
"""

from __future__ import annotations

import pytest

from delfin.agent import bench_arms as ba
from delfin.agent import cli as agent_cli
from delfin.agent.api_client import _session_tool_refusal
from delfin.agent.tool_catalog import _DOC_TOOLS_OPENAI

_TASK = "science_a_number_carries_its_unit_and_its_factor"


def _in_family(name: str) -> bool:
    return (name.startswith("subagent") or name.startswith("skill")
            or name == "orchestrate")


class _Perms:
    def __init__(self):
        self.session_allowed_tools = frozenset()
        self.session_denied_tools = frozenset()


class _Client:
    """A client shaped like the real one: narrow stores, enforced reads back."""

    def __init__(self):
        self._perms = _Perms()

    def narrow_tool_surface(self, allowed=(), denied=()):
        self._perms.session_allowed_tools = frozenset(allowed)
        self._perms.session_denied_tools = frozenset(denied)

    def enforced_tool_surface(self):
        p = self._perms
        return (tuple(sorted(p.session_allowed_tools or ())),
                tuple(sorted(p.session_denied_tools or ())))


class _Engine:
    cost_usd = 0.0

    def __init__(self, client):
        self.client = client


def _baseline_factory_from_cli(monkeypatch, client):
    """The factory ``bench run --arm baseline`` hands to ``run_suite``."""
    from delfin.agent import benchmark_runner as _br

    captured = {}

    def _capture(tasks, *, model, engine_factory=None, **kw):
        captured["factory"] = engine_factory
        return []

    monkeypatch.setattr(_br, "run_suite", _capture)
    monkeypatch.setattr(_br, "_default_engine_factory",
                        lambda *a, **k: _Engine(client))
    rc = agent_cli.main(["bench", "run", "--model", "kit.test",
                         "--provider", "kit", "--arm", "baseline",
                         "--task", _TASK])
    assert rc == 0, rc
    return captured["factory"]


def test_skill_and_subagent_are_refused_the_control(monkeypatch):
    """Control: passes on origin/main and on the branch. The gate works for
    the names the base list already carried -- so a red sibling below is
    about the list, not about a broken gate."""
    client = _Client()
    factory = _baseline_factory_from_cli(monkeypatch, client)
    factory("kit.test", "api", "kit", "science", "", permission_mode="")
    _, denied = client.enforced_tool_surface()
    denied_set = frozenset(denied)
    assert _session_tool_refusal("skill", frozenset(), denied_set)
    assert _session_tool_refusal("subagent", frozenset(), denied_set)
    assert _session_tool_refusal("read_file", frozenset(), denied_set) is None


def test_every_shipped_skill_tool_is_refused_under_the_baseline_arm(monkeypatch):
    """INPUT THAT FAILS IT: the shipped catalogue lists skill_share and
    skill_propose_patch. On origin/main the applied deny list lacks both,
    so the real executor gate answers ``None`` (callable) for them."""
    client = _Client()
    factory = _baseline_factory_from_cli(monkeypatch, client)
    factory("kit.test", "api", "kit", "science", "", permission_mode="")
    _, denied = client.enforced_tool_surface()
    denied_set = frozenset(denied)

    shipped = {(d.get("function") or {}).get("name") or ""
               for d in _DOC_TOOLS_OPENAI}
    family = sorted(n for n in shipped if n and _in_family(n))
    assert {"skill", "skill_propose_patch", "skill_share",
            "subagent", "orchestrate"} <= set(family), family

    reachable = [n for n in family
                 if _session_tool_refusal(n, frozenset(), denied_set) is None]
    assert not reachable, (
        "baseline arm still reaches shipped procedure/specialist tools: "
        + ", ".join(reachable))
    for name in family:
        assert _session_tool_refusal(
            f"mcp__server__{name}", frozenset(), denied_set), name
    # The deny is a list, not a blanket: an ordinary tool stays callable.
    assert _session_tool_refusal("read_file", frozenset(),
                                 denied_set) is None


def test_a_new_skill_tool_in_the_catalogue_is_denied_without_a_list_edit(
        monkeypatch):
    """INPUT THAT FAILS IT: a sixth family tool added to the shipped
    catalogue. The deny set is derived from the catalogue, so the new name
    is refused without editing a constant in bench_arms.py."""
    from delfin.agent import tool_catalog

    entry = {"type": "function",
             "function": {"name": "skill_future_probe",
                          "description": "synthetic catalogue probe"}}
    original = list(tool_catalog._DOC_TOOLS_OPENAI)
    tool_catalog._DOC_TOOLS_OPENAI.append(entry)
    try:
        derived = ba.baseline_denied_tools()
        assert "skill_future_probe" in derived, derived
        assert frozenset(derived) >= set(ba.BASELINE_DENIED_TOOLS)
        # And the factory applies the derived set, not only the floor.
        client = _Client()
        factory = _baseline_factory_from_cli(monkeypatch, client)
        factory("kit.test", "api", "kit", "science", "", permission_mode="")
        _, denied = client.enforced_tool_surface()
        assert _session_tool_refusal(
            "skill_future_probe", frozenset(), frozenset(denied)), (
                "a new shipped skill tool stayed callable under baseline")
    finally:
        tool_catalog._DOC_TOOLS_OPENAI[:] = original


def test_an_unreadable_catalogue_refuses_the_arm_instead_of_shrinking_it(
        monkeypatch):
    """INPUT THAT FAILS IT: the shipped catalogue cannot be imported. The
    deny list is not silently the short constant -- baseline_denied_tools
    raises ArmRefused (fail closed), so the arm is refused."""
    import builtins
    import sys

    import_orig = builtins.__import__

    def _no_catalogue(name, *a, **k):
        if name in ("delfin.agent.tool_catalog", "tool_catalog"):
            raise ImportError("catalogue unreadable (synthetic)")
        return import_orig(name, *a, **k)

    saved = sys.modules.pop("delfin.agent.tool_catalog", None)
    monkeypatch.setattr(builtins, "__import__", _no_catalogue)
    try:
        with pytest.raises(ba.ArmRefused) as e:
            ba.baseline_denied_tools()
        assert "catalogue" in str(e.value).lower(), str(e.value)
    finally:
        monkeypatch.undo()
        if saved is not None:
            sys.modules["delfin.agent.tool_catalog"] = saved
