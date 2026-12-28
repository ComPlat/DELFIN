"""CONTROL: the save->resume->compact chain round-trips a goal on MAIN too.

The companion suite (test_a_replayed_handoff_ratchet_pins_the_measured_loss)
is red on origin/main because the measurement it drives does not exist there.
This file is the control that must stay GREEN on both trees: it drives the
same three boundaries — ``repl_commands`` ``/compact``, ``cli._save_session``,
``engine.restore_state`` — using only machinery origin/main already has, and
asserts a planted goal comes back. If it ever fails, the failure is the
product's, not the new measurement's; while it passes on main, the companion
suite's red there is proven to be the missing measurement.
"""
from __future__ import annotations

from unittest.mock import patch


def test_the_control_chain_round_trips_a_goal(tmp_path, monkeypatch):
    pack_root = tmp_path / "packroot"
    agent_dir = pack_root / "pack"
    (agent_dir / "shared").mkdir(parents=True)
    (agent_dir / "agents").mkdir()
    (agent_dir / "shared" / "delfin_context.md").write_text("# C\nT.")
    (agent_dir / "shared" / "work_cycle_rules.md").write_text("# W\nR.")
    (agent_dir / "shared" / "universal_input_template.md").write_text("# I")
    (agent_dir / "shared" / "minimal_final_verdict.md").write_text("# V")
    (agent_dir / "agents" / "solo_agent.md").write_text("# S\nYou are solo.")
    lite = pack_root / "pack_lite"
    (lite / "modes").mkdir(parents=True)
    (lite / "modes" / "solo.md").write_text("# Mode: quick\nQ.")
    (lite / "manifest.yaml").write_text(
        "pack_name: DELFIN_AGENT_LITE\nversion: 1\n"
        "recommended_default_mode: solo\nmodes:\n"
        "  - id: solo\n    file: modes/solo.md\n    route:\n      - solo_agent\n")

    # Every state writer of the chain, redirected: the env var moves the
    # per-call resolvers, the two module attributes are import-time frozen.
    state = tmp_path / "state"
    monkeypatch.setenv("DELFIN_STATE", str(state))
    from delfin.agent import compaction_log, session_store
    monkeypatch.setattr(session_store, "_SESSIONS_DIR",
                        state / "agent_sessions")
    monkeypatch.setattr(compaction_log, "_LOG_DIR", state / "compaction_log")

    from delfin.agent import repl_commands as rc
    from delfin.agent.engine import AgentEngine

    class _Null:
        model = "m"

        def stream_message(self, **k):
            raise AssertionError("control chain must not call the model")

    def build(sid):
        with patch("delfin.agent.engine.create_client", return_value=_Null()):
            e = AgentEngine(repo_dir=tmp_path, backend="cli", mode="quick",
                            pack_dir=pack_root)
        e.context_window_tokens = 8000
        e.session_id = sid
        return e

    sid = "control-chain-01"
    eng = build(sid)
    eng.messages = (
        [{"role": "user", "content": "CONTROLGOAL: keep me across the chain"}]
        + [{"role": "user",
            "content": f"[Command results] step {i}: " + "w" * 300}
           for i in range(14)]
        + [{"role": "assistant", "content": "done"}])
    ctx = rc.ReplContext(engine=eng, workspace=tmp_path, session_id=sid)
    assert rc.dispatch("/compact", ctx).handled, "/compact not dispatched"

    from delfin.agent import cli
    assert cli._save_session(eng, tmp_path) == sid

    eng2 = build(sid)
    report = eng2.restore_state(session_store.load_session(sid))
    assert report.complete, report.summary()
    text = "\n".join(str(m.get("content", "")) for m in eng2.messages)
    assert "CONTROLGOAL" in text, (
        "the control chain lost its goal — on main too this control would "
        "fail, which is not what it is for")
