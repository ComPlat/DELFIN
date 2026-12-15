"""A session rewinds to a step, with the files that step left behind.

WHAT IS DRIVEN. The product's own door, ``delfin.agent.cli.main``: three real
turns of ONE session, with the real tools (``write_file``, ``edit_file``) and
the real journals. Only the HTTP transport is scripted -- the same technique
``tests/_core_parity_support.py`` uses, and its HOME/state/profile setup is
reused rather than copied, so a turn behaves here as it does in the suite
that already measures the round loop.

The one thing this file does NOT reuse is ``_core_parity_support.drive()``:
it builds a fresh root (HOME, state, workspace) per call, and the whole
subject here is what three turns of the SAME session leave in one store.
``_turns()`` below is drive()'s setup with the root hoisted out.

WHAT IS ASSERTED, and why each assertion could fail:

* the index lists ``T1.S1``, ``T1.S2``, ``T2.S1`` ... ``T3.end`` -- a wrong
  join would list the wrong steps, and a missing id makes the rewind
  impossible to ask for;
* rewinding to ``T2.S1`` restores the bytes of both files to what they were
  after turn 2's first step (compared against copies taken at that moment,
  not against literals: the point is that the FILE came back);
* the messages kept are exactly the ones up to that step -- compared with the
  engine rows the session held at that moment;
* the rewind left a ``rewind`` record in the change journal;
* rewinding on to ``T3.end`` -- which is a second rewind, and the one that
  undoes the first -- gives back every file as turn 3 left it;
* a file the person edited by hand after the agent wrote it is reported as a
  conflict and its bytes are left exactly as the person left them.
"""

from __future__ import annotations

import io
import os
import shutil
import sys
from pathlib import Path

import pytest

from tests import _core_parity_support as H


def _call(name: str, args: dict) -> "H.Call":
    return H.Call(0, "c1", name, args)


class Session:
    """One session's root, and the real turns driven into it."""

    def __init__(self, monkeypatch, tmp_path):
        self.root = tmp_path / "root"
        self.home = self.root / "home"
        self.workspace = self.root / "ws"
        self.state = self.root / "state"
        for d in (self.home, self.workspace, self.state):
            d.mkdir(parents=True)

        monkeypatch.setenv("HOME", str(self.home))
        monkeypatch.setenv("DELFIN_STATE", str(self.state))
        monkeypatch.setattr(Path, "home", classmethod(lambda cls: self.home))

        from delfin.agent import provider_profile as PP
        pinned = self.home / "learned_profiles.json"
        shutil.copyfile(H._SHIPPED_PROFILES, pinned)
        monkeypatch.setattr(PP, "_DEFAULT_PATH", pinned)
        monkeypatch.setattr(
            PP, "_LOCAL_STATE_PATH", self.home / "learned_profiles.local.json")

        from delfin.agent import mcp_client as MCP
        from delfin.agent import model_capabilities as MC
        monkeypatch.setattr(
            MC, "resolve",
            lambda *a, **k: MC.ModelCapabilities(
                model="m", provider="ollama", context_window=200_000,
                supports_tools=True))
        monkeypatch.setattr(MCP, "get_registry", lambda *a, **k: H._EmptyRegistry())

        from delfin.agent import api_client as AC
        monkeypatch.setattr(AC.time, "sleep", lambda *a, **k: None)
        from tests.core_parity_record import neutralise_host_trust_store
        neutralise_host_trust_store(monkeypatch)
        monkeypatch.setattr(AC, "_STREAM_RETRY_MAX", 3)

        self._monkeypatch = monkeypatch
        self.session_id = ""

    # -- driving -------------------------------------------------------
    def turn(self, brain, prompt: str, *, session_flag: str = "") -> int:
        """Run one real turn through ``cli.main`` and return its exit code."""
        from delfin.agent import cli as agent_cli

        real_build = H._pristine(agent_cli, "_build_engine")
        replies = list(brain)

        def _build(args):
            engine = real_build(args)

            def _create(**kwargs):
                step = replies.pop(0) if len(replies) > 1 else replies[0]
                if isinstance(step, BaseException):
                    raise step
                return step
            engine.client.client.chat.completions.create = _create
            return engine

        _build._parity_original = real_build
        self._monkeypatch.setattr(agent_cli, "_build_engine", _build)

        stdin = io.StringIO("")
        stdin.isatty = lambda: False        # type: ignore[method-assign]
        self._monkeypatch.setattr(sys, "stdin", stdin)
        out, err = io.StringIO(), io.StringIO()
        self._monkeypatch.setattr(sys, "stdout", out)
        self._monkeypatch.setattr(sys, "stderr", err)

        argv = ["-p", prompt, "--cwd", str(self.workspace),
                "--provider", "ollama", "--model", "m"]
        # Every turn after the first CONTINUES the session: a bare -p starts a
        # new one, so three calls would leave three sessions with one turn
        # each and nothing to rewind across.
        if self.session_id:
            argv += ["--session", self.session_id]
        elif session_flag:
            argv += ["--session", session_flag]
        cwd_before = os.getcwd()
        try:
            rc = agent_cli.main(argv)
        finally:
            self._monkeypatch.setattr(agent_cli, "_build_engine", real_build)
            if os.getcwd() != cwd_before:
                os.chdir(cwd_before)
        self.stdout, self.stderr = out.getvalue(), err.getvalue()
        if not self.session_id:
            rows = self._saved_rows()
            if rows:
                self.session_id = rows[0]["session_id"]
        return rc

    def _saved_rows(self) -> list[dict]:
        from delfin.agent import session_store as ss
        return ss.list_sessions(limit=50)

    # -- reading what the turns left -----------------------------------
    def cli(self, argv: list[str]) -> tuple[int, str, str]:
        """Run a ``delfin-agent`` subcommand through the real parser."""
        from delfin.agent import cli as agent_cli
        out, err = io.StringIO(), io.StringIO()
        self._monkeypatch.setattr(sys, "stdout", out)
        self._monkeypatch.setattr(sys, "stderr", err)
        cwd_before = os.getcwd()
        try:
            rc = agent_cli.main(argv)
        finally:
            if os.getcwd() != cwd_before:
                os.chdir(cwd_before)
        return rc, out.getvalue(), err.getvalue()

    def saved(self) -> dict:
        from delfin.agent import session_store as ss
        rows = ss.list_sessions(limit=50)
        assert rows, "no saved session: the turns did not land"
        data = ss.load_session(rows[0]["session_id"])
        assert data is not None
        return data

    def engine(self) -> list[dict]:
        return list(self.saved().get("engine_messages") or [])

    def full_engine(self) -> list[dict]:
        """The live rows plus what an earlier rewind preserved, in order."""
        data = self.saved()
        return (list(data.get("engine_messages") or [])
                + list(data.get("rewind_dropped_engine") or []))

    def change_records(self) -> list[dict]:
        from delfin.agent import change_journal as cj
        return cj.list_changes(self.saved()["session_id"])


@pytest.fixture
def session(monkeypatch, tmp_path):
    return Session(monkeypatch, tmp_path)


def _three_turns(s, monkeypatch):
    """Turn 1 writes a.txt; turn 2 writes then edits b.txt; turn 3 edits a.txt.

    The scripted rounds are the model's side only: every tool call below runs
    for real, through the real dispatch and the real permission gates.
    """
    rc = s.turn([
        H.tool_round([_call("write_file", {"path": "a.txt", "content": "a1\n"})]),
        H.answer("wrote a"),
    ], "write a")
    assert rc == 0, f"turn 1: rc={rc} err={s.stderr!r}"

    rc = s.turn([
        H.tool_round([_call("write_file", {"path": "b.txt", "content": "b1\n"})]),
        H.tool_round([_call("read_file", {"path": "b.txt"})]),
        H.tool_round([_call("edit_file", {"path": "b.txt",
                                          "old_string": "b1", "new_string": "b2"})]),
        H.answer("wrote and edited b"),
    ], "write and edit b")
    assert rc == 0, f"turn 2: rc={rc} err={s.stderr!r}"

    rc = s.turn([
        H.tool_round([_call("read_file", {"path": "a.txt"})]),
        H.tool_round([_call("edit_file", {"path": "a.txt",
                                          "old_string": "a1", "new_string": "a2"})]),
        H.answer("edited a"),
    ], "edit a")
    assert rc == 0, f"turn 3: rc={rc} err={s.stderr!r}"


def _two_turns(s, monkeypatch):
    """Turn 1 writes a.txt; turn 2 writes b.txt.

    Short on purpose: ``T1.end`` is an INTERIOR turn-end here, which is the
    input that distinguishes a correct turn-end index from one scanning
    ``t >= turn``. Returns what the two files hold when the turns end.
    """
    rc = s.turn([
        H.tool_round([_call("write_file", {"path": "a.txt", "content": "a1\n"})]),
        H.answer("wrote a"),
    ], "write a")
    assert rc == 0, f"turn 1: rc={rc} err={s.stderr!r}"

    rc = s.turn([
        H.tool_round([_call("write_file", {"path": "b.txt", "content": "b1\n"})]),
        H.answer("wrote b"),
    ], "write b")
    assert rc == 0, f"turn 2: rc={rc} err={s.stderr!r}"

    return [(s.workspace / "a.txt").read_text(), (s.workspace / "b.txt").read_text()]


def test_the_index_numbers_every_step_and_turn(session, monkeypatch):
    """Every real step the journal recorded appears, as T<turn>.S<step>."""
    _three_turns(session, monkeypatch)
    from delfin.agent import checkpoints as cp

    sid = session.saved()["session_id"]
    ids = [c.id for c in cp.checkpoints(sid)]

    # The turns and their real step counts, read from the journal that
    # counts them; the index must not invent or drop one.
    from delfin.agent import step_journal as sj
    steps, _ = sj.read_steps(sid)
    starts = [r for r in steps if r.get("kind") == "start"]
    expected = []
    for turn in sorted({int(r["turn"]) for r in starts}):
        for r in sorted((r for r in starts if int(r["turn"]) == turn),
                        key=lambda r: int(r["step"])):
            expected.append(f"T{turn}.S{int(r['step'])}")
        expected.append(f"T{turn}.end")

    assert ids == expected
    assert "T2.S1" in ids and "T3.end" in ids


def test_a_rewind_restores_the_files_and_the_messages_of_a_step(session, monkeypatch):
    """``T2.S1``: both files as that step left them, and nothing after it."""
    _three_turns(session, monkeypatch)
    from delfin.agent import checkpoints as cp

    sid = session.saved()["session_id"]

    # What T2.S1 looked like the moment the session stood there. Taken from
    # the index itself, which is what the person would have asked for.
    target = cp.find(sid, "T2.S1")
    engine_then = session.engine()[: target.keep_upto]
    assert target.keep_upto < len(session.engine()), (
        "T2.S1 keeps the whole conversation, so this test could not tell a "
        "truncation from a no-op")

    # What the files held the moment the session stood at T2.S1. Read from
    # the change journal: T2.S1 is the write of b.txt with "b1", and the later
    # edit to "b2" is exactly what this rewind has to undo. a.txt was "a1"
    # then and is "a2" in turn 3, so it too must come back.
    from delfin.agent import change_journal as cj
    posts = {Path(str(r["path"])).name: r["post_hash"]
             for r in cj.list_changes(sid)
             if int(r.get("seq") or 0) in target.keeps}
    assert set(posts) == {"a.txt", "b.txt"}, (
        f"T2.S1 should keep exactly the two writes, keeps={posts}")

    rc, out, err = session.cli(["sessions", "rewind", sid, "--to", "T2.S1"])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"

    # The messages kept are exactly the ones up to that step.
    assert session.engine() == engine_then

    # Each file now holds the bytes its last KEPT record left behind.
    for name, want in posts.items():
        got = cj.sha256_bytes((session.workspace / name).read_bytes())
        assert got == want, f"{name} was not restored to the step's bytes"
    assert (session.workspace / "a.txt").read_bytes() == b"a1\n"
    assert (session.workspace / "b.txt").read_bytes() == b"b1\n"

    # The rewind is itself journalled, so it can be read back and undone.
    tools = [r.get("tool") for r in session.change_records()]
    assert "rewind" in tools


def test_a_second_rewind_to_the_end_undoes_the_first(session, monkeypatch):
    """``T3.end`` after ``T2.S1`` puts every file back as turn 3 left it."""
    _three_turns(session, monkeypatch)
    from delfin.agent import checkpoints as cp

    sid = session.saved()["session_id"]
    a_end = (session.workspace / "a.txt").read_bytes()
    b_end = (session.workspace / "b.txt").read_bytes()
    engine_end = session.engine()
    assert a_end == b"a2\n", "turn 3's edit did not land as expected"

    rc, out, err = session.cli(["sessions", "rewind", sid, "--to", "T2.S1"])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"
    assert (session.workspace / "a.txt").read_bytes() == b"a1\n"

    rc, out, err = session.cli(["sessions", "rewind", sid, "--to", "T3.end"])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"

    assert (session.workspace / "a.txt").read_bytes() == a_end
    assert (session.workspace / "b.txt").read_bytes() == b_end
    # The conversation comes back too -- exactly, not "at least": T3.end keeps
    # the whole of turn 3, so the second rewind must restore the very rows the
    # first one cut. Counting only the live rows would pass on a truncation
    # that never restored anything.
    assert session.full_engine() == engine_end


def test_a_hand_edited_file_is_a_reported_conflict_and_is_left_alone(session, monkeypatch):
    """The person's own edit outranks a rewind: reported, never overwritten."""
    _three_turns(session, monkeypatch)

    sid = session.saved()["session_id"]
    hand = "edited by hand\n"
    (session.workspace / "a.txt").write_text(hand)

    rc, out, err = session.cli(["sessions", "rewind", sid, "--to", "T1.end"])
    text = out + err
    assert "a.txt" in text, f"the conflict was not reported: {text!r}"
    assert "conflict" in text.lower()
    assert rc != 0, "a refused rewind must not exit 0"

    # Left exactly as the person left it.
    assert (session.workspace / "a.txt").read_text() == hand


def test_a_dry_run_changes_nothing(session, monkeypatch):
    """``--dry-run`` measures the same rewind and touches neither store."""
    _three_turns(session, monkeypatch)
    sid = session.saved()["session_id"]
    a_now = (session.workspace / "a.txt").read_bytes()
    engine_now = session.engine()

    rc, out, err = session.cli(
        ["sessions", "rewind", sid, "--to", "T1.end", "--dry-run"])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"
    assert (session.workspace / "a.txt").read_bytes() == a_now
    assert session.engine() == engine_now
    assert "T1.end" in out


def test_a_rewind_lands_on_the_step_and_cuts_everything_after_it(session, monkeypatch):
    """What the conversation looks like afterwards, counted from the rows.

    The other rewind tests compare the kept rows against
    ``Checkpoint.keep_upto`` -- the value under test -- so they cannot tell a
    wrong index from a right one. These assertions name the rows instead: a
    step's rewind ends on that step's own tool result, and a turn's ``.end``
    ends on that turn's closing answer with the next turn gone.

    Each assertion below is the input that would make it fail: keeping the
    asking row instead of its result leaves an ``assistant`` last; stopping at
    the next call keeps the closing answer of the turn; and a turn-end index
    that walks one turn too far keeps turn 3's prompt.
    """
    _three_turns(session, monkeypatch)
    sid = session.saved()["session_id"]

    rc, out, err = session.cli(["sessions", "rewind", sid, "--to", "T2.S1"])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"

    kept = session.engine()
    assert kept[-1].get("role") == "tool", f"last kept row: {kept[-1]!r}"
    assert "b.txt" in str(kept[-1].get("content")), f"last kept row: {kept[-1]!r}"
    assert sum(1 for m in kept if m.get("role") == "user") == 2, (
        "turn 3 was not cut: the conversation still holds its prompt")

    rc, out, err = session.cli(["sessions", "rewind", sid, "--to", "T2.end"])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"

    kept = session.engine()
    assert kept[-1].get("content") == "wrote and edited b", f"last kept row: {kept[-1]!r}"
    assert sum(1 for m in kept if m.get("role") == "user") == 2, (
        "the turn-end checkpoint kept the next turn")


@pytest.mark.parametrize("target, message", [
    ("X2.S1", "not a checkpoint id"),      # does not start with T
    ("T2", "not a checkpoint id"),         # no step part at all
    ("T2.X", "not a checkpoint id"),       # the step is not introduced by S
    ("T2.S0", "step numbers start at 1"),  # steps are 1-based
])
def test_a_target_that_names_no_checkpoint_is_refused_by_name(
        session, monkeypatch, target, message):
    """A mistyped target is refused, in words, and nothing is rewound.

    ``parse_target``'s own docstring: "a mistyped target that silently rewound
    somewhere else is the failure that loses work". Each accepted form has its
    own refusal, so the person is told which one it is. The file is asserted
    unchanged because a refusal that still moved the session back would be the
    same lost work with a message in front of it -- and a rewind to turn 1
    would put ``a.txt`` back to ``a1``.
    """
    _three_turns(session, monkeypatch)
    sid = session.saved()["session_id"]
    a_now = (session.workspace / "a.txt").read_bytes()
    assert a_now == b"a2\n", "turn 3's edit did not land as expected"

    rc, out, err = session.cli(["sessions", "rewind", sid, "--to", target])

    text = out + err
    assert rc != 0, f"{target!r} was accepted: stdout={out!r}"
    assert message in text, f"{target!r}: {text!r}"
    assert (session.workspace / "a.txt").read_bytes() == a_now, (
        f"{target!r} was refused but the session moved anyway")


def test_a_turn_end_keeps_that_turn_and_cuts_the_ones_after_it(session, monkeypatch):
    """``T1.end`` in a two-turn session keeps turn 1's rows and cuts turn 2.

    The existing turn-end test asks for ``T3.end`` -- the LAST turn, where a
    turn-end index that scans ``t >= turn`` instead of ``t <= turn`` agrees with
    the right one and the mistake reads as a pass. Asking for an EARLIER turn's
    end is the input that tells them apart: the right index stops after turn 1's
    closing answer, the wrong one walks to the end of the session and keeps
    turn 2 as well, so the rewind silently refuses to rewind.

    Measured on the real function with the mutation applied to its own source:
    of twelve (session, asked-turn) pairs, the eight that ask for a turn other
    than the last distinguish, and this is the plainest of them.
    """
    two = _two_turns(session, monkeypatch)
    sid = session.saved()["session_id"]
    assert two == ["a1\n", "b1\n"], "the fixture did not leave both files written"

    rc, out, err = session.cli(["sessions", "rewind", sid, "--to", "T1.end"])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"

    # A rewind *to* a point leaves that point in place: turn 1's own write
    # stands, and nothing of turn 2 survives.
    assert (session.workspace / "a.txt").read_bytes() == b"a1\n", (
        "T1.end did not keep turn 1's own write")
    assert (session.workspace / "b.txt").exists() is False, (
        "T1.end kept a file turn 2 wrote")

    kept = session.engine()
    assert sum(1 for m in kept if m.get("role") == "user") == 1, (
        f"turn 2's prompt survived a rewind to turn 1's end: {kept!r}")
    assert kept[-1].get("role") == "assistant", f"last kept row: {kept[-1]!r}"
    assert "wrote a" in str(kept[-1].get("content")), (
        f"the last kept row is not turn 1's closing answer: {kept[-1]!r}")


# -- containment: a checkpoint record is data on disk, and can be tampered ----

def _tamper_path(session, new_path_for):
    """Rewrite every journal record's path through ``new_path_for(old)``."""
    import json
    from delfin.agent import change_journal as cj
    jp = cj._journal_path(session.saved()["session_id"])
    rows = [json.loads(x) for x in jp.read_text().splitlines() if x.strip()]
    for r in rows:
        if r.get("tool") != "rewind":
            r["path"] = new_path_for(str(r["path"]))
    jp.write_text("".join(json.dumps(r) + "\n" for r in rows))


@pytest.mark.parametrize("kind", ["absolute", "dotdot", "symlink"])
def test_a_tampered_record_never_writes_outside_the_workspace(session, monkeypatch, kind):
    _three_turns(session, monkeypatch)
    sid = session.saved()["session_id"]
    victim_dir = session.root / "outside"
    victim_dir.mkdir()
    victim = victim_dir / "a.txt"
    before = b"precious\n"
    victim.write_bytes(before)
    from delfin.agent import change_journal as cj
    # Make the journal believe the agent last wrote the victim, so only the
    # containment check can stop the restore.
    ws = session.workspace
    if kind == "absolute":
        fn = lambda old: str(victim)
    elif kind == "dotdot":
        fn = lambda old: str(ws / ".." / "outside" / Path(old).name)
    else:
        (ws / "link").symlink_to(victim_dir)
        fn = lambda old: str(ws / "link" / Path(old).name)
    _tamper_path(session, fn)
    # post_hash of the tampered records must match the victim for a naive
    # restore to proceed: make it so.
    import json
    jp = cj._journal_path(sid)
    rows = [json.loads(x) for x in jp.read_text().splitlines() if x.strip()]
    for r in rows:
        if r.get("tool") != "rewind":
            r["post_hash"] = cj.sha256_bytes(before)
    jp.write_text("".join(json.dumps(r) + "\n" for r in rows))

    rc, out, err = session.cli(["sessions", "rewind", sid, "--to", "T1.end"])
    assert rc == 1, (out, err)
    assert "outside the session workspace" in out
    assert victim.read_bytes() == before
    assert session.engine() == session.full_engine(), "conversation was cut"


def test_the_json_index_prints(session, monkeypatch):
    _two_turns(session, monkeypatch)
    sid = session.saved()["session_id"]
    rc, out, err = session.cli(["sessions", "checkpoints", sid, "--json"])
    assert rc == 0, (out, err)
    import json
    assert json.loads(out)[0]["id"] == "T1.S1"


def test_a_refused_rewind_prints_only_the_refusal(session, monkeypatch):
    _three_turns(session, monkeypatch)
    sid = session.saved()["session_id"]
    _tamper_path(session, lambda old: str(session.root / "elsewhere" / Path(old).name))
    rc, out, err = session.cli(["sessions", "rewind", sid, "--to", "T1.end"])
    assert rc == 1, (out, err)
    assert "outside the session workspace" in out
    assert "rewound to" not in out and "messages" not in out
    assert "nothing was changed" in out.lower()


def test_a_dry_run_lists_the_files_the_real_call_restores(session, monkeypatch):
    _three_turns(session, monkeypatch)
    sid = session.saved()["session_id"]
    rc, dry, err = session.cli(
        ["sessions", "rewind", sid, "--to", "T1.end", "--dry-run"])
    assert rc == 0, (dry, err)
    assert "would restore" in dry and "a.txt" in dry, dry
    from delfin.agent import checkpoints as cp
    planned = cp.rewind(sid, "T1.end", dry_run=True)["files"]["restored"]
    rc, real, err = session.cli(["sessions", "rewind", sid, "--to", "T1.end"])
    assert rc == 0, (real, err)
    assert all(Path(p).name in real for p in planned)
