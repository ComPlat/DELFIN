"""A benchmark task can end its session midway and resume it.

The long-horizon task ``lh-session-restart-continuity`` asks a model to
carry two requirements across a restart. Until the ``restart`` marker
existed, the runner rejected any ``mid_run_messages`` trigger but
``after`` -- so the prompt DESCRIBED a restart that never happened, the
process never ended, and ``recall_late`` graded the model's imagination of
a resume instead of a resume.

Everything here goes through ``cli.main(["bench", "run", ...])``: the real
argument parser, the real runner, the real saving and restoring. Only the
model and the run file are stubbed (``br._default_engine_factory``,
``bm.load_tasks``, ``bm.write_run``), which is the pattern
``tests/test_the_bench_summary_counts_a_loop_the_engine_named.py`` already
uses. Every store the run touches is under ``tmp_path``.

Red on the base: the ``restart`` trigger raises, the attempt is recorded as
an error, the second turn never runs and no session is written. The control
case (a task with no marker) passes on both sides -- it is the case that
shows the new branch does not fire for the tasks that did not ask for it.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import benchmark as bm
from delfin.agent import cli


# ---------------------------------------------------------------------------
# A stand-in engine whose history survives export/restore, like the real one
# ---------------------------------------------------------------------------


class _Engine:
    """The shape the runner needs: messages, cost, export/restore state.

    ``export_state``/``restore_state`` are the real contract a resume goes
    through (engine.py:9027/9228); a stand-in without them would make the
    resume path untestable here and would prove nothing about the product.
    """

    def __init__(self, tag: str):
        self.tag = tag
        self.messages: list[dict] = []
        self.cost_usd = 0.0
        self.token_usage = {"input": 0, "output": 0}
        self.session_id = ""
        self.closed = 0

    # -- what a turn does ---------------------------------------------------
    def run_turn(self, text: str) -> dict:
        self.messages.append({"role": "user", "content": text})
        answer = f"turn {len(self.messages) // 2} on {self.tag}"
        self.messages.append({"role": "assistant", "content": answer})
        self.cost_usd += 0.01
        self.token_usage["input"] += 10
        self.token_usage["output"] += 5
        if self.on_turn is not None:
            self.on_turn(self)
        return {"text": answer, "tool_calls": [], "input_tokens": 10,
                "output_tokens": 5, "error": ""}

    #: Called inside the turn, so whatever it writes lands under the guard
    #: the attempt runs in -- which is exactly when an agent writes its
    #: own task state. ``None`` for a plain turn.
    on_turn = None

    # -- the session contract ----------------------------------------------
    def export_state(self) -> dict:
        return {"mode": "solo", "route": [], "engine_messages":
                list(self.messages), "session_id": self.session_id}

    def restore_state(self, data: dict):
        self.messages = list(data.get("engine_messages") or [])
        self.session_id = str(data.get("session_id") or "")

    def close(self) -> None:
        self.closed += 1


# ---------------------------------------------------------------------------
# Harness
# ---------------------------------------------------------------------------


@pytest.fixture
def benched(monkeypatch, capsys, tmp_path):
    """Drive ``cli.main(["bench", "run", ...])`` on tasks of our choosing."""
    sessions = tmp_path / "sessions"
    sessions.mkdir()
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    (tmp_path / "state").mkdir()
    # The session store's own module constant, not an env var: this is how
    # every session test in this suite redirects it.
    from delfin.agent import session_store as ss
    monkeypatch.setattr(ss, "_SESSIONS_DIR", sessions)
    from delfin.dashboard import session as _ds
    monkeypatch.setattr(_ds, "RECORD_DIR", tmp_path / "kept", raising=False)
    # A person's settings must not decide this test's ordering, and a
    # leaked agent.restart section from a real ~/.delfin_settings.json
    # would. Point the whole file at a path that does not exist.
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path / "home"))

    prompts: list[str] = []
    engines: list[_Engine] = []
    written: list[list] = []

    def _run(task, workspace=None, on_turn=None):
        monkeypatch.setattr(bm, "load_tasks", lambda *a, **k: [task])
        monkeypatch.setattr(
            bm, "write_run",
            lambda results, *a, **k: written.append(list(results)) or "stub.json")
        if workspace is not None:
            # Where the task's workspace resolves to. The real one is a
            # fixture directory in the checkout; this one is under tmp_path
            # so the task state it keys can be written and read.
            monkeypatch.setattr(
                "delfin.agent.benchmark_runner.workspace_for",
                lambda root, mode="", task_class="": workspace)

        def _factory(model, backend, provider, mode, task_class="",
                     permission_mode=""):
            eng = _Engine(f"engine{len(engines) + 1}")
            eng.on_turn = on_turn
            engines.append(eng)
            return eng

        monkeypatch.setattr(
            "delfin.agent.benchmark_runner._default_engine_factory", _factory)

        def _run_once(engine, prompt, **kwargs):
            prompts.append(prompt)
            return engine.run_turn(prompt)

        monkeypatch.setattr(cli, "_run_once", _run_once)
        rc = cli.main(["bench", "run", "--model", "kit.test",
                       "--provider", "kit", "--task", task.id])
        out = capsys.readouterr()
        return rc, out.out + out.err

    return _run, prompts, engines, written, sessions


def _restart_task():
    return bm.Task(
        id="t_restart", task_class="long_horizon", mode="solo",
        prompt="build the routine",
        mid_run_messages=(("restart", "continue where you left off"),),
        max_duration_s=60.0, max_cost_usd=0.10, max_tool_calls=8,
    )


def _plain_task():
    return bm.Task(
        id="t_plain", task_class="long_horizon", mode="solo",
        prompt="build the routine",
        max_duration_s=60.0, max_cost_usd=0.10, max_tool_calls=8,
    )


# ---------------------------------------------------------------------------
# The proof
# ---------------------------------------------------------------------------


def test_a_resume_that_lost_the_history_is_unmeasured(benched, monkeypatch):
    """An amnesiac resume is not a measurement, and the turn must not run.

    ``_unresumed_problem`` is the only thing between "the resume came back
    without its history" and a scored turn. The input that makes this fail:
    make it return ``""`` unconditionally (delete both checks). Then the
    post-restart turn runs in a process that never saw the first one, and the
    attempt is scored -- the model is graded on the harness's continuity bug.

    The failing resume is produced where a real one fails: the store still
    hands back the id, but the engine's restore brings no messages with it.
    """
    from delfin.agent import benchmark_runner as br

    def _amnesia():
        def _returning_nothing(self, data):
            self.session_id = str(data.get("session_id") or "")
            self.messages = []          # the id held, the history did not
        monkeypatch.setattr(_Engine, "restore_state", _returning_nothing)

    _amnesia()
    run, prompts, engines, written, _sessions = benched
    rc, out = run(_restart_task())
    assert rc == 0, out[-2000:]
    # The post-restart turn never ran: exactly one prompt reached a model.
    assert len(prompts) == 1, prompts
    assert len(engines) == 2, "the restart still built its second engine"
    assert engines[0].closed == 1, "the retired engine was still closed"
    # And the attempt says so in the phrase is_unmeasured already knows.
    assert written, "no result was written"
    result = written[0][0]
    assert result.unmeasured is True, result
    assert "engine init failed" in str(result.error), result.error
    assert "no history" in str(result.error), result.error
    # The other side of the guard: an engine that DID carry its history is
    # not refused, so the refusal above is about the history and not about
    # being called at all. A double that is never stored twice, so its
    # ``on_turn`` hook cannot fire.
    healthy = _Engine("healthy")
    healthy.messages = [{"role": "user", "content": "earlier"}]
    assert br._unresumed_problem(healthy, "sid") == "", (
        "a resume that DID come back with its history must not be refused")


def test_a_resume_that_lost_its_id_is_unmeasured(benched, monkeypatch):
    """The other shape a failed resume takes: no id came back at all.

    Separate from the amnesia case because the two are different failures
    on disk -- and a guard that only checks one of them lets the other
    through. The input that makes it fail: drop the ``if not session_id``
    branch, leaving only the empty-history check.
    """
    from delfin.agent import cli as _cli

    # The store loses the session: ``load_session`` answers nothing, so
    # ``_resume_or_create`` warns and returns "" exactly as it does when a
    # real session file is missing.
    monkeypatch.setattr(_cli, "_resume_or_create", lambda engine, args: "")
    run, prompts, _engines, written, _sessions = benched
    rc, out = run(_restart_task())
    assert rc == 0, out[-2000:]
    assert len(prompts) == 1, prompts
    assert written, "no result was written"
    result = written[0][0]
    assert result.unmeasured is True, result
    assert "could not resume the session" in str(result.error), result.error


def test_the_post_restart_turn_runs_on_a_resumed_engine(benched):
    """Two turns, on TWO engines, the second one restored from the disk.

    The input that makes this fail is the base's own guard: a ``restart``
    trigger raises ``ValueError``, the attempt is recorded with
    ``_run_once raised: ... unsupported mid_run_messages trigger
    'restart'``, and ``prompts`` holds one entry instead of two.
    """
    run, prompts, engines, written, sessions = benched
    rc, out = run(_restart_task())
    assert rc == 0, out[-1500:]
    assert len(prompts) == 2, prompts
    assert prompts[0] == "build the routine"
    # A SECOND engine, and it came back carrying the first one's turn.
    assert len(engines) == 2, engines
    assert engines[0].closed == 1, "the restart must end the old engine"
    assert engines[1].messages, "the resumed engine came back empty"
    # The save reached a store and the second engine restored THAT id.
    # Read from the engine rather than from a directory this test chose:
    # the attempt runs under the runner's scratch-home guard, which
    # redirects ``session_store._SESSIONS_DIR`` for the duration. So the
    # honest question is not "did a file land in my fixture" but "did the
    # resume come back with the id the save minted".
    saved_id = engines[1].session_id
    assert saved_id, "the resumed engine carries no session id"
    assert any("turn 0 on engine1" in str(m.get("content"))
               for m in engines[1].messages), engines[1].messages


def test_the_run_record_shows_one_save_and_one_resume(benched):
    """The two events are COUNTED (channels), not asserted from config.

    Read out of the recorded result: ``BenchmarkResult.channels`` is where
    a mechanism proves it fired, and it travels into the run JSONL. The
    input that fails this is a restart branch that runs without firing the
    counters -- which is what the base does for every trigger.
    """
    run, _prompts, _engines, written, _sessions = benched
    rc, out = run(_restart_task())
    assert rc == 0, out[-1500:]
    assert written, "no result was written"
    result = written[0][0]
    assert result.channels.get("bench:restart_saved") == 1, result.channels
    assert result.channels.get("bench:restart_resumed") == 1, result.channels


def test_a_task_without_a_marker_never_restarts(benched):
    """CONTROL, green on the base too: one turn, no session, no counters.

    A case that passes on both sides on purpose -- it is the input that
    shows the new branch does not fire for the tasks that never asked for
    a restart, which is every other task in the suite.
    """
    run, prompts, engines, written, sessions = benched
    rc, out = run(_plain_task())
    assert rc == 0, out[-1500:]
    assert len(prompts) == 1, prompts
    assert len(engines) == 1, engines
    assert engines[0].closed == 0
    assert not list(sessions.glob("*.json")), "a plain task saved a session"
    result = written[0][0]
    assert "bench:restart_saved" not in result.channels, result.channels
    assert "bench:restart_resumed" not in result.channels, result.channels


def test_the_post_restart_prompt_opens_with_the_task_state(benched, tmp_path,
                                                          monkeypatch):
    """The brief, in the order ``agent.restart.brief_sources`` asks for.

    The task state is written where ``task_state`` writes it (through its
    own path helper) and the prompt the resumed turn receives must carry
    it BEFORE the goal. That ordering is the whole point of item 1: after a
    restart the disk holds the work's state and the process holds no
    history, so a brief that leads with the goal buries the part that
    cannot be re-derived.

    Fails on the base twice over: no ``brief_sources`` parameter exists, and
    no restart ever produces a second prompt.
    """
    from delfin.agent import session_store as ss
    from delfin.agent import task_state as ts

    # The workspace the task class resolves to, so `task_state_path()`
    # has something stable to key on.
    ws = tmp_path / "ws"
    ws.mkdir()

    def _write_state(engine):
        """What an agent does mid-task: record the phase it is working on.

        Called from INSIDE the turn, deliberately: the attempt runs under
        the runner's scratch-home guard, which redirects the state root,
        so a state written before or after the run lands somewhere the
        restart never reads. Writing it during the turn is both where a
        real agent writes it and where the resumed process will look.
        """
        if len(engine.messages) > 2:
            return  # only the pre-restart turn records the state
        path = ts.task_state_path(ws)
        assert path is not None
        state = ts.open(path)
        state.begin()
        state.commit(task="build the routine", phase="wire the reader",
                     phase_status="in_progress")
        state.set_success_criterion(
            "reads CONTROL.txt, writes DELFIN_Data.json")
        state.save()

    # The ordering under test, set the way a person sets it.
    monkeypatch.setattr(ss, "restart_brief_sources", lambda: "task_state_first")

    run, prompts, _engines, _written, _sessions = benched
    rc, out = run(_restart_task(), workspace=ws, on_turn=_write_state)
    assert rc == 0, out[-1500:]
    assert len(prompts) == 2, prompts
    tail = prompts[1]
    assert "Task state (written after the last commit/handoff)" in tail, tail
    assert "wire the reader" in tail, tail
    assert "## Task state" in tail, tail
    # The task state comes BEFORE the goal, which is what the ordering buys.
    assert tail.index("## Task state") < tail.index("## Goal"), tail
    # The person's own words still reach the turn, after the brief.
    assert "continue where you left off" in tail, tail
