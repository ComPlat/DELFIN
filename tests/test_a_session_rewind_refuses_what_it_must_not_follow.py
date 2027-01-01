"""A rewind refuses a target or a record it must not follow, and reports.

Split out of ``test_a_session_rewinds_to_a_step_with_its_files`` (one file
took 269 s of one CI shard; the shard plan places whole files). The session,
its three real turns and the fixture are that file's; here are the cases
where the rewind must refuse or only report:

* a mistyped target is refused by name and nothing is rewound;
* a tampered journal record (absolute path, ``..``, a symlink, a link
  loop) never makes
  the restore write outside the session workspace;
* the JSON index prints, a refused rewind prints only the refusal, and a dry
  run lists exactly the files the real call restores.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from tests.test_a_session_rewinds_to_a_step_with_its_files import (
    Session,
    _three_turns,
    _two_turns,
)


@pytest.fixture
def session(monkeypatch, tmp_path):
    return Session(monkeypatch, tmp_path)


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


@pytest.mark.parametrize("kind", ["absolute", "dotdot", "symlink", "loop"])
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
    elif kind == "loop":
        # a place that cannot be told is outside, refused by the check
        (ws / "loop").symlink_to(ws / "loop")
        fn = lambda old: str(ws / "loop" / Path(old).name)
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
