"""State-handoff replay: count the task-state items a resumed session no
longer carries, per handoff and per class, over replayed transcripts.

A long unattended task hands its state across three boundaries — a
compaction, a session save/resume, and (optionally) a crash-resume — and each
boundary has its own test (``test_c4_task_state_carries_through_compaction``,
``test_a_save_never_drops_the_history_a_resume_needs``,
``test_a_long_session_carries_its_recap_across_compactions``). The CHAIN is
what an unattended session actually walks, and it was never measured. This
module is that measurement: a replay on the same footing as ``replay.py``
(no model call on the deterministic path; the LLM-compaction fixture drives
a scripted stub and is reported by path kind), but driving the PRODUCT
entry points instead of the record writers:

    /compact            -> ``repl_commands.dispatch`` (the REPL builtin)
    save                -> ``cli._save_session``  (terminal/-p/scheduler saver)
    resume              -> ``cli._resume_or_create`` -> ``engine.restore_state``
    compaction again    -> ``/compact`` again (the recap crossing a save)

For every fixture in :mod:`delfin.agent.longhorizon.fixtures` (twelve long
transcripts, each with a known task state written through the product's own
store writers), ``replay_chain`` plants probe items, drives the chain, and
after each handoff asks one question per item: is the probe string still in
the resumed context (any message the engine holds)? An item that is not is
LOST for that handoff — the resumed session no longer carries it, and the
answer is exactly what the next real turn would see. Persistent-store
carriers fold in automatically: the working-state block a compaction
rebuilds from the task store / task-state store / change journal is
prepended to the summary row and therefore lands IN the message list, while
an item the block ceiling cut — or one no reader emits (TaskState findings)
— is not in the context and counts lost.

The per-item verdicts reduce to ``lost_by_handoff`` and
``lost_by_class_handoff`` counts, and across a population of fixtures to
Wilson score intervals (``benchmark.wilson_interval``, the house method,
z=1.96 stated) per class per handoff: the share of fixtures that lost at
least one item of that class.

Determinism: the chain never calls a model. ``backend="cli"`` makes
``engine._llm_summarize_old_messages`` decline (a persistent CLI process must
not receive the side conversation), so the extractive branch runs; the
``llm_compaction`` spec drives the documented ``agent.llm_compaction: false``
opt-out through its real reader; the ``"summarizer"`` client answers the
summary call with fixed scripted text and counts its calls (that fixture's
result is the LLM path measured against a stub, named as such by its
``summary_calls``); the ``"failing"`` client proves the fallback when the
transport raises. The ``_StubClient`` here asserts it is never called for
the "null" spec, so "no model call anywhere" is enforced, not assumed.

Like ``replay.replay``, a fixture whose chain step fails is reported in
``chain_errors`` — never a silent zero, never a crash of the whole run.

This module MEASURES; it changes nothing about compaction, saving or
restoring. F2's yardstick standard applies: a value the run cannot attest is
reported as such, and the ratchet test (tests/test_a_replayed_chain_loses_
what_the_handoffs_drop.py) pins the measured counts so a change that loses
MORE fails.
"""
from __future__ import annotations

import contextlib
import os
import tempfile
import time
from argparse import Namespace
from pathlib import Path
from typing import Any, Callable, Dict, Iterator, List, Optional

from delfin.agent.longhorizon import fixtures
from delfin.agent.longhorizon.fixtures import HANDOFFS

#: population this measure is taken on (rule 9): replayed transcripts
#: constructed to cover the carrier classes a long session's state uses.
POPULATION = "replayed transcripts (constructed fixtures)"


class ChainError(Exception):
    """A chain step failed in a way the measurement must report, not hide."""


@contextlib.contextmanager
def _redirected_state(root: Path, home: Path) -> Iterator[None]:
    """Point every state writer of the chain at ``root`` and the per-
    workspace state at ``home``.

    Two kinds of binding are covered, and both are needed:
    ``state_paths.state_root()`` resolves from ``DELFIN_STATE`` per call, but
    several modules froze their directory at import time
    (``session_store._SESSIONS_DIR``, ``compaction_log._LOG_DIR``) — those are
    patched back onto the same root. ``workspace_state_root()`` resolves
    ``Path.home()`` per call, so the home patch moves the task-state store.
    """
    from delfin.agent import change_journal, compaction_log, session_store

    old_env = os.environ.get("DELFIN_STATE")
    os.environ["DELFIN_STATE"] = str(root)
    patched = [
        (session_store, "_SESSIONS_DIR", root / "agent_sessions"),
        (compaction_log, "_LOG_DIR", root / "compaction_log"),
        (change_journal, "_undo_root", lambda: root / "undo"),
    ]
    olds = [(mod, name, getattr(mod, name)) for mod, name, _ in patched]
    home_p = Path.home

    class _HomePatch:
        def __enter__(self):
            Path.home = lambda: home  # type: ignore[method-assign]
            return None

        def __exit__(self, *exc):
            Path.home = home_p  # type: ignore[method-assign]
            return False

    try:
        for mod, name, value in patched:
            setattr(mod, name, value)
        with _HomePatch():
            yield
    finally:
        for mod, name, value in olds:
            setattr(mod, name, value)
        if old_env is None:
            os.environ.pop("DELFIN_STATE", None)
        else:
            os.environ["DELFIN_STATE"] = old_env
        Path.home = home_p  # type: ignore[method-assign]


class _StubClient:
    """Client stand-in for the deterministic chain: any call is a bug.

    A chain that touches the transport would make the measurement depend on
    stub behaviour (rule: a fake that behaves unlike the adapter proves the
    fake). The deterministic fixtures must never reach it, so it raises.
    """

    model = "stub-never-called"

    def stream_message(self, **kwargs):  # pragma: no cover - asserts
        raise AssertionError(
            "the deterministic handoff chain called the model transport")


class _SummarizerClient(_StubClient):
    """API-style client whose summary call answers with FIXED scripted text.

    Mirrors ``_llm_summarize_old_messages``' contract: stream events with
    ``type``/``text``. The reply is constant (it never reflects the
    conversation), so anything carried is carried by the product, not by the
    stub; the fixture's own probe for this path is the recap token, and a
    token from a fixture's conversation cannot leak through here.
    """

    model = "stub-summarizer"
    REPLY = ("## Goal\nLM418-RECAP: the scripted recap keeps this token.\n"
             "## Key facts & decisions\n- scripted\n"
             "## Open items / next step\n- scripted\n")

    def __init__(self) -> None:
        self.calls = 0

    def stream_message(self, *, messages, system="", max_tokens=0, **kw):
        self.calls += 1
        from types import SimpleNamespace
        yield SimpleNamespace(type="text_delta", text=self.REPLY)


class _FailingClient(_StubClient):
    """API-style client whose transport raises: the documented fallback
    (summary failure -> extractive) must then run.

    It counts calls BEFORE raising, so a fixture can attest the summary path
    was actually ENTERED and failed — a zero here would mean the fallback
    never had a failure to fall back from, which is a different measurement.
    """

    model = "stub-failing"

    def __init__(self) -> None:
        self.calls = 0

    def stream_message(self, *, messages, system="", max_tokens=0, **kw):
        self.calls += 1
        raise ConnectionError("transport down")


def _make_engine(workspace: Path, spec: Dict[str, Any], sid: str):
    """Boot a real AgentEngine on a minimal prompt pack.

    ``repo_dir`` is the workspace (the working-state readers key the task
    stores on it); ``pack_dir`` is a minimal prompt tree written here the
    same way tests build one (the engine boots ~10 ms this way); the session
    is bound to ``sid``.
    """
    import textwrap
    from unittest.mock import patch

    from delfin.agent.engine import AgentEngine

    pack_root = workspace / "engine_pack"
    if not (pack_root / "pack").is_dir():
        agent_dir = pack_root / "pack"
        shared = agent_dir / "shared"
        shared.mkdir(parents=True)
        agents = agent_dir / "agents"
        agents.mkdir()
        (shared / "delfin_context.md").write_text("# DELFIN Context\nTest.")
        (shared / "work_cycle_rules.md").write_text("# Work Cycle Rules\nR.")
        (shared / "universal_input_template.md").write_text("# Template")
        (shared / "minimal_final_verdict.md").write_text("# Verdict")
        (agents / "solo_agent.md").write_text("# Solo Agent\nYou are solo.")
        lite = pack_root / "pack_lite"
        modes = lite / "modes"
        modes.mkdir(parents=True)
        (modes / "solo.md").write_text("# Mode: quick\nQuick mode.")
        (lite / "manifest.yaml").write_text(textwrap.dedent("""\
            pack_name: DELFIN_AGENT_LITE
            version: 1
            recommended_default_mode: solo
            modes:
              - id: solo
                file: modes/solo.md
                route:
                  - solo_agent
            """))
    client_name = spec.get("client", "null")
    client = {"null": _StubClient,
              "summarizer": _SummarizerClient,
              "failing": _FailingClient}[client_name]()
    with patch("delfin.agent.engine.create_client", return_value=client):
        # repo_dir is the WORKSPACE: the working-state readers key the task
        # store and the task-state store on it (engine._compact_history
        # passes repo_dir as workspace=). The prompt pack is pack_dir.
        engine = AgentEngine(repo_dir=workspace, backend=spec["backend"],
                             mode="quick", pack_dir=pack_root)
    engine.client = client
    engine.session_id = sid
    # A small window keeps the context estimate honest; every compaction in
    # the chain is a forced /compact, which runs regardless of pressure.
    engine.context_window_tokens = 8000
    return engine, client


def _compact(engine, workspace: Path, sid: str) -> None:
    """One compaction through the REPL's own ``/compact`` dispatch."""
    from delfin.agent import repl_commands as rc
    ctx = rc.ReplContext(engine=engine, workspace=workspace, session_id=sid)
    result = rc.dispatch("/compact", ctx)
    if not result.handled:
        raise ChainError("/compact was not dispatched by repl_commands")


def _carry_text(engine) -> str:
    return "\n".join(str(m.get("content", "")) for m in engine.messages)


def _survives(engine, workspace: Path, sid: str, probe: str) -> bool:
    """Carried = the probe is in the session's CONTEXT at this snapshot: any
    message the engine holds. That is the measure the task names ("the items
    the resumed session's context no longer carries") and it folds in every
    persistent-store carrier automatically: the working-state block a
    compaction rebuilds from the task store / task-state store / change
    journal is prepended to the summary row and therefore lands IN the
    message list. An item the block ceiling cut, or that no reader emits
    (TaskState findings), is not in the context and counts lost — exactly
    what the next real turn would see.
    """
    del workspace, sid   # the stores only reach the context through the block
    return probe in _carry_text(engine)


def _resume(engine, sid: str, workspace: Path) -> Any:
    """Restore through the headless resume's own call shape: it reads the
    record FROM DISK (the redirected store the save just wrote) and forwards
    it wholesale to restore_state. No patching — the disk round trip IS the
    handoff under test."""
    from delfin.agent import cli
    args = Namespace(session=sid, cwd=str(workspace), mode="quick",
                     verbose=False)
    return cli._resume_or_create(engine, args)


def _run_chain(name: str, fixture_dir: Path, spec: Dict[str, Any],
               seed: Optional[Callable], history: List[Dict[str, str]],
               items: List[Dict[str, Any]], crash: bool,
               sid: str) -> Dict[str, Any]:
    """Drive compaction -> save -> resume -> compaction (+ crash branch)."""
    from delfin.agent import cli, compaction_log, session_store

    workspace = fixture_dir / "ws"
    workspace.mkdir(parents=True)
    # The documented agent.llm_compaction switch, driven through its REAL
    # reader: load_settings resolves Path.home() per call, and the state
    # redirect patches home, so this file is what the compactor reads.
    if spec.get("llm_compaction") is False:
        import json as _json
        settings = Path.home() / ".delfin_settings.json"
        settings.write_text(_json.dumps({"agent": {"llm_compaction": False}}),
                            "utf-8")
    if seed:
        seed()
    engine, client = _make_engine(workspace, spec, sid)
    engine.messages = [dict(m) for m in history]
    items = [dict(it) for it in items]

    errors: List[str] = []
    verdicts: Dict[str, Dict[str, bool]] = {it["probe"]: {} for it in items}
    kinds: List[str] = []

    def snapshot(stage: str) -> None:
        for it in items:
            verdicts[it["probe"]][stage] = _survives(
                engine, workspace, sid, it["probe"])

    # handoff 1: compaction through the product's own builtin
    _compact(engine, workspace, sid)
    kinds.append(str((engine.last_compaction_info or {}).get("kind", "")))
    snapshot("after_c1")

    # handoff 2: save through the headless saver...
    saved_sid = cli._save_session(engine, workspace)
    if saved_sid != sid:
        errors.append(f"save returned {saved_sid!r}, engine held {sid!r}")

    # the crash variant: the process ends AFTER the save, mid-turn. A
    # surviving checkpoint newer than the save yields the [recovered] note
    # on resume (restore_state reads it through the one-shot session_store
    # reader; this replay never calls that reader itself) — the real
    # writer's contract, so the ts must be newer than the save's own.
    crash_probe = str(spec.get("crash_probe", "") or f"RECOVER-{name}")
    if crash:
        session_store.save_turn_checkpoint(sid, {
            "user_message": crash_probe,
            "partial_response": "",
            "tool_calls": 3,
            "ts": time.time() + 5.0,
        })
        items = items + [{"probe": crash_probe, "class": "crash_recovery",
                          "expect": {"after_c1": "n/a",
                                     "after_resume": "keep",
                                     "after_c2": "keep"}}]
        verdicts[crash_probe] = {}

    # ... and resume into a FRESH engine (a new process would build one)
    engine2, client2 = _make_engine(workspace, spec, sid)
    resumed_sid = _resume(engine2, sid, workspace)
    if resumed_sid != sid:
        errors.append(f"resume returned {resumed_sid!r}, expected {sid!r}")
    rep = getattr(engine2, "last_restore_report", None)
    if rep is None:
        errors.append("restore_state never ran: no restore report was left")
    elif not rep.complete:
        errors.append(f"restore incomplete: {rep.summary()}")
    # THE resumed engine becomes the measured one: from here every snapshot
    # must read engine2's context — snapshotting engine1 here would measure
    # the pre-save session again and report it as the resumed one (measured:
    # the crash-recovery note lands only in engine2, and a stale closure
    # scored it lost while the resumed context carried it).
    engine = engine2
    snapshot("after_resume")

    # the resumed session's first turn ends at the context ceiling; the
    # second compaction is where a recap that crossed a save is re-read.
    _compact(engine2, workspace, sid)
    kinds.append(str((engine2.last_compaction_info or {}).get("kind", "")))
    snapshot("after_c2")

    summary_calls = getattr(client, "calls", 0) + getattr(client2, "calls", 0)
    records = compaction_log.read_compactions(sid)
    return {
        "fixture": name,
        "session_id": sid,
        "backend": spec.get("backend", ""),
        "crash": bool(crash),
        "items": items,
        "survives": verdicts,
        "kinds": kinds,
        "summary_calls": int(summary_calls),
        "compaction_records": len(records),
        "restore_report": (rep.summary() if rep is not None else ""),
        "restore_complete": (bool(rep.complete) if rep is not None else False),
        "chain_errors": errors,
    }


def replay_chain(name: str, root: Path | str, *, crash: bool = False,
                 session_id: Optional[str] = None) -> Dict[str, Any]:
    """Replay fixture ``name`` through the handoff chain under ``root``.

    ``root`` is a caller-owned directory (a tmp_path in tests); every state
    write of the chain lands inside it. Returns the per-fixture result with
    per-item ``survives`` verdicts per handoff, the compaction path kinds,
    summary-call counts and ``chain_errors`` (a failed step is named, never
    a silent zero). Raises KeyError for an unknown fixture.
    """
    root = Path(root).expanduser().resolve()   # stores refuse relative dirs
    sid = session_id or f"b4-handoff-{name}"
    fixture_dir = root / name
    if fixture_dir.exists():
        raise ValueError(f"fixture dir already exists: {fixture_dir}")
    fixture_dir.mkdir(parents=True)
    # One home PER FIXTURE: the documented agent.llm_compaction switch is a
    # settings file under home, and a shared home would let one fixture's
    # settings silently switch off the next fixture's summariser (measured:
    # the LLM fixture lost its recap when run after the llm-off fixture).
    home = root / "_homes" / name
    home.mkdir(parents=True, exist_ok=True)
    state = root / "_state"
    state.mkdir(exist_ok=True)
    with _redirected_state(state, home):
        # The store root handed to the fixture builders is the engine's
        # WORKSPACE (fixture_dir/ws — what _run_chain sets as repo_dir), not
        # the fixture dir: the working-state readers key the task store and
        # the task-state store on repo_dir, so seed and readers must agree.
        seed, history, items, spec = fixtures.build(
            name, fixture_dir / "ws", sid)
        try:
            return _run_chain(name, fixture_dir, spec, seed, history, items,
                              crash, sid)
        except ChainError as exc:
            return {"fixture": name, "session_id": sid,
                    "backend": spec.get("backend", ""), "crash": bool(crash),
                    "items": [], "survives": {}, "kinds": [],
                    "summary_calls": 0,
                    "compaction_records": 0, "restore_report": "",
                    "restore_complete": False, "chain_errors": [str(exc)]}


def measure_population(root: Path | str, names: Optional[List[str]] = None,
                       *, crash: bool = False) -> Dict[str, Any]:
    """Replay every fixture in ``names`` (default: all) and aggregate.

        Aggregate shape::

            {"n_fixtures": int,
             "lost_by_handoff":        {handoff: int},   # items lost, total
             "planted_by_handoff":     {handoff: int},   # items asked about
             "fixtures":               {name: per-fixture result},
             "class_handoff": {class: {handoff: {
                 "lost_fixtures": int, "n": int, "rate": float,
                 "ci95": [lo, hi],     # Wilson, z=1.96
                 "lost_items": [probe, ...]}}},
             "lost_items": [ {fixture, probe, class, handoff, expected}, ... ]}

    ``n`` is the fixtures that PLANTED the class at that handoff (the
    population the rate is taken over — rule 9: a rate over fixtures that
    never carried the item would understate every systematic loss), and
    ``rate`` is the share of those fixtures that lost at least one item of
    the class. A class planted nowhere at a handoff has no cell there.
    """
    from delfin.agent.benchmark import wilson_interval

    names = list(names or fixtures.FIXTURES)
    results = {n: replay_chain(n, root, crash=crash) for n in names}

    lost_by_handoff = {h: 0 for h in HANDOFFS}
    planted = {h: 0 for h in HANDOFFS}
    lost_items: List[Dict[str, Any]] = []
    class_fixture: Dict[str, Dict[str, set]] = {}
    class_items: Dict[str, Dict[str, List[str]]] = {}
    planted_cls: Dict[str, Dict[str, set]] = {}
    class_handoff: Dict[str, Dict[str, Any]] = {}

    for name in names:
        res = results[name]
        # Ground truth for this fixture. On a chain error res["items"] is
        # empty — rebuild the contract (writing nothing) so the failure
        # still counts every planted item as lost, with chain_errors naming
        # why. The CLI exits 2 on any chain error; loss on top of a broken
        # chain never reads as a clean measurement.
        items = res.get("items") or fixtures.build(
            name, root / "_inspect" / name, res["session_id"])[2]
        for it in items:
            probe = it["probe"]
            cls = it["class"]
            class_handoff.setdefault(cls, {})
            for h in HANDOFFS:
                if it["expect"].get(h, "") == "n/a":
                    continue          # class not planted at this handoff
                planted[h] += 1
                planted_cls.setdefault(cls, {}).setdefault(h, set()).add(name)
                carried = bool(res["survives"].get(probe, {}).get(h, False))
                if not carried:
                    lost_by_handoff[h] += 1
                    lost_items.append({
                        "fixture": name, "probe": probe, "class": cls,
                        "handoff": h,
                        "expected": it["expect"].get(h, "")})
                    class_fixture.setdefault(cls, {}).setdefault(
                        h, set()).add(name)
                    class_items.setdefault(cls, {}).setdefault(
                        h, []).append(probe)

    for cls, per_h in class_handoff.items():
        for h in HANDOFFS:
            denom = planted_cls.get(cls, {}).get(h, set())
            if not denom:
                continue      # no fixture planted this class at this handoff
            lost_f = class_fixture.get(cls, {}).get(h, set())
            n = len(denom)
            lo, hi = wilson_interval(len(lost_f), n)
            per_h[h] = {
                "lost_fixtures": len(lost_f), "n": n,
                "rate": len(lost_f) / n,
                "ci95": [lo, hi],
                "lost_items": sorted(set(
                    class_items.get(cls, {}).get(h, [])))}

    return {"n_fixtures": len(names),
            "lost_by_handoff": lost_by_handoff,
            "planted_by_handoff": planted,
            "fixtures": results,
            "class_handoff": class_handoff,
            "lost_items": lost_items,
            "population": POPULATION}


def _summarize(report: Dict[str, Any]) -> Dict[str, Any]:
    """A compact view for the CLI print (the full report is JSON on disk)."""
    return {"n_fixtures": report["n_fixtures"],
            "lost_by_handoff": report["lost_by_handoff"],
            "planted_by_handoff": report["planted_by_handoff"],
            "classes": {cls: {h: v["lost_fixtures"] for h, v in per.items()
                              if h in HANDOFFS}
                        for cls, per in report["class_handoff"].items()},
            "chain_errors": {n: r["chain_errors"]
                             for n, r in report["fixtures"].items()
                             if r["chain_errors"]}}


def main(argv: Optional[List[str]] = None) -> int:
    """The measurement entry point.

    ``python -m delfin.agent.longhorizon.handoff_replay [--root DIR]
    [--fixtures a,b] [--crash] [--json FILE]``

    Replays the fixtures under ``--root`` (a fresh dir; default a temp dir),
    prints the per-handoff/per-class table, and with ``--json`` writes the
    full report. Exit 2 when a chain step failed (the measurement is not
    trustworthy), 0 otherwise — 0 does NOT mean zero lost: loss is data.
    """
    import argparse
    import json
    import sys

    ap = argparse.ArgumentParser(prog="python -m ...handoff_replay")
    ap.add_argument("--root", default="")
    ap.add_argument("--fixtures", default="")
    ap.add_argument("--crash", action="store_true")
    ap.add_argument("--json", default="")
    opts = ap.parse_args(argv)

    root = Path(opts.root) if opts.root else Path(
        tempfile.mkdtemp(prefix="handoff_replay-"))
    names = [n.strip() for n in opts.fixtures.split(",") if n.strip()] or None
    report = measure_population(root, names, crash=opts.crash)
    if opts.json:
        Path(opts.json).write_text(json.dumps(report, indent=2), "utf-8")
    summary = _summarize(report)
    print(f"fixtures: {summary['n_fixtures']}  "
          f"(population: {report['population']})")
    for h in HANDOFFS:
        print(f"  lost at {h}: {summary['lost_by_handoff'][h]} "
              f"of {summary['planted_by_handoff'][h]} planted")
    for cls, per in sorted(summary["classes"].items()):
        print(f"  {cls}: " + " ".join(
            f"{h}={per.get(h, 0)}" for h in HANDOFFS))
    if summary["chain_errors"]:
        print("CHAIN ERRORS (the measurement is not trustworthy):")
        for n, errs in summary["chain_errors"].items():
            for e in errs:
                print(f"  {n}: {e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
