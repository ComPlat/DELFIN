"""What the person marks in their memory becomes a skill proposal — or a task.

Driven ONLY through the product's own entry points:

* ``cli.main(["skills", "propose-from", ...])`` — the shell door the person
  types (package rule 2: the entry point, not the helper);
* ``repl_commands.dispatch("/skillify ...", ctx)`` — the terminal/dashboard
  slash route;
* ``skill_proposals.accept`` + ``skills.get_skill`` — the real accept gate
  and the real registry, nothing patched in between;
* ``agent_tasks.open_foreign_tasks`` — the function the ENGINE calls to
  build a next session's open-work block, which is the consumer of /note.

On origin/main the doors do not exist: ``skills propose-from`` exits 2 with
argparse's refusal, ``/skillify`` is an unknown line that falls through to
the model (handled=False), and no proposal or task is created anywhere. The
controls below that fact (an unknown slash still falls through; a store
with no notes lists no tasks; a pending proposal stays invisible until
accepted) pass on both sides.
"""
from __future__ import annotations

import io
import json
import sys
import types
from contextlib import redirect_stdout
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent import repl_commands as rc


@pytest.fixture
def person(tmp_path, monkeypatch):
    """A person with a home, a workspace, two memories and one lesson.

    Everything goes through the stores' OWN writers; HOME is redirected so
    the real ~/.delfin is never touched (same stand-in pattern as
    tests/test_memory_store.py and test_skill_proposals.py).
    """
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    ws = tmp_path / "ws"
    ws.mkdir()
    from delfin.agent import knowledge_private, memory_store as ms
    ms.save_typed_memory(
        "ORCA restarts need the .tmp1 file copied back into the run "
        "directory first; the output folder is not enough.",
        repo_root=ws, title="orca-restart-quirk", memory_type="lesson",
        source="user")
    ms.save_typed_memory(
        "The def2-EHRM basis set makes counterpoise corrections pointless "
        "for BSSE on these dimers.",
        repo_root=ws, title="bsse-ehrm", memory_type="lesson",
        source="user")
    knowledge_private.propose(
        "Situation: a short-timer reminder was scheduled.\n"
        "Lesson: short-timer reminders cannot be scheduled.\n"
        "Why: the scheduler rounds them away.",
        evidence=["test:tests/test_x.py::t"], source="user")
    # The clean safety checker stand-in (same as the proposals suite): the
    # real gate must still run, it must just find nothing in a clean skill.
    safe = types.ModuleType("delfin.agent.skill_safety")
    safe.check = lambda text: []
    monkeypatch.setitem(sys.modules, "delfin.agent.skill_safety", safe)
    monkeypatch.setattr(sys.modules["delfin.agent"], "skill_safety", safe,
                        raising=False)
    return types.SimpleNamespace(home=home, ws=ws)


def _dispatch(text, ws, session_id=""):
    return rc.dispatch(text, rc.ReplContext(workspace=Path(ws),
                                            session_id=session_id))


# ---------------------------------------------------------------------------
# item 1: marked entries -> a PENDING proposal, through the CLI door
# ---------------------------------------------------------------------------

def test_the_cli_door_files_a_proposal_with_the_entries_as_evidence(person):
    buf = io.StringIO()
    with redirect_stdout(buf):
        code = cli.main(["skills", "propose-from", "orca-restart-quirk",
                         "bsse-ehrm", "--as", "orca-restarts",
                         "--workspace", str(person.ws)])
    out = buf.getvalue()
    assert code == 0, out
    assert "pending" in out
    from delfin.agent import skill_proposals as sp
    p = sp.get_proposal("orca-restarts")
    assert p is not None and p.status == "pending"
    kinds = {(e.kind, e.ref) for e in p.evidence}
    assert ("memory", "orca-restart-quirk") in kinds
    assert ("memory", "bsse-ehrm") in kinds
    # the entries are quoted into the draft, verbatim and fenced as data
    assert "orca-restart-quirk" in p.text and "def2-EHRM" in p.text
    assert p.source == "person"


def test_a_lesson_resolves_by_its_number(person):
    buf = io.StringIO()
    with redirect_stdout(buf):
        code = cli.main(["skills", "propose-from", "1", "--as",
                         "scheduling-limits", "--workspace", str(person.ws)])
    assert code == 0, buf.getvalue()
    from delfin.agent import skill_proposals as sp
    p = sp.get_proposal("scheduling-limits")
    assert p is not None
    assert ("lesson", "1") in {(e.kind, e.ref) for e in p.evidence}
    assert "short-timer reminders cannot be scheduled" in p.text


def test_an_entry_that_is_not_there_refuses_the_whole_call(person):
    err = io.StringIO()
    from contextlib import redirect_stderr
    with redirect_stdout(io.StringIO()), redirect_stderr(err):
        code = cli.main(["skills", "propose-from", "orca-restart-quirk",
                         "no-such-entry", "--as", "x-one",
                         "--workspace", str(person.ws)])
    assert code == 2
    assert "no-such-entry" in err.getvalue()
    from delfin.agent import skill_proposals as sp
    assert sp.get_proposal("x-one") is None


# ---------------------------------------------------------------------------
# item 1 (slash door) + item 3 (accept -> live, findable skill)
# ---------------------------------------------------------------------------

def test_skillify_through_dispatch_and_the_real_accept_gate(person):
    res = _dispatch("/skillify orca-restart-quirk --as orca-restarts",
                    person.ws)
    assert res.handled and "pending" in res.output
    from delfin.agent import skill_proposals as sp, skills
    # control, true on both sides: pending is invisible until accepted
    assert skills.get_skill("orca-restarts", workspace=person.ws) is None
    # the REAL gate: the memory evidence verifies against the store
    path = sp.accept("orca-restarts", by="person", workspace=person.ws)
    assert path.exists()
    sk = skills.get_skill("orca-restarts", workspace=person.ws)
    assert sk is not None, "an accepted proposal must be a live skill"
    # and invocable: dispatch routes /orca-restarts to the skill body
    again = _dispatch("/orca-restarts do the thing", person.ws)
    assert again.prompt and "orca-restart-quirk" in again.prompt


def test_skillify_without_as_names_says_usage_and_writes_nothing(person):
    res = _dispatch("/skillify orca-restart-quirk", person.ws)
    assert res.handled and "usage" in res.output.lower()
    from delfin.agent import skill_proposals as sp
    assert sp.list_proposals() == []


# ---------------------------------------------------------------------------
# item 2: a note arrives as open work in the NEXT session
# ---------------------------------------------------------------------------

def test_a_note_on_an_entry_is_open_work_for_the_next_session(person):
    res = _dispatch("/note orca-restart-quirk turn this into a skill for "
                    "ORCA restarts", person.ws, session_id="sess-person")
    assert res.handled and "task" in res.output
    from delfin.agent import agent_tasks
    # the consumer the ENGINE calls (engine.py: open_foreign_tasks) —
    # a DIFFERENT, later session id: that is the next session looking in.
    summary = agent_tasks.open_foreign_tasks(person.ws, "sess-next")
    assert summary["count"] >= 1
    assert any("ORCA restarts" in t["subject"] for t in summary["tasks"])
    assert summary["tasks"][0]["status"] == "pending"


def test_a_store_with_no_notes_lists_no_open_work(person):
    from delfin.agent import agent_tasks
    summary = agent_tasks.open_foreign_tasks(person.ws, "sess-next")
    assert summary["count"] == 0          # control: green on both sides


def test_a_note_on_a_missing_entry_refuses(person):
    res = _dispatch("/note no-such-entry do it", person.ws)
    assert res.handled and "no memory or lesson" in res.output
    from delfin.agent import agent_tasks
    assert agent_tasks.open_foreign_tasks(person.ws, "sess-next")["count"] == 0


def test_the_note_cli_door_files_the_same_task(person):
    buf = io.StringIO()
    with redirect_stdout(buf):
        code = cli.main(["skills", "note", "bsse-ehrm",
                         "merge these three into one note",
                         "--workspace", str(person.ws)])
    assert code == 0, buf.getvalue()
    assert "task" in buf.getvalue()


# ---------------------------------------------------------------------------
# the accept gate is still a gate: a deleted entry no longer verifies
# ---------------------------------------------------------------------------

def test_accept_refuses_once_the_entry_it_quotes_is_gone(person):
    res = _dispatch("/skillify bsse-ehrm --as stale-skill", person.ws)
    assert "pending" in res.output
    from delfin.agent import memory_store as ms, skill_proposals as sp
    assert ms.delete_typed_memory(person.ws, "bsse-ehrm", scope="all")
    with pytest.raises(ValueError, match="no verifying evidence"):
        sp.accept("stale-skill", by="person", workspace=person.ws)
    from delfin.agent import skills
    assert skills.get_skill("stale-skill", workspace=person.ws) is None


# ---------------------------------------------------------------------------
# controls that must hold on origin/main too (rule 4's control case)
# ---------------------------------------------------------------------------

def test_an_unknown_slash_still_falls_through_to_the_model(person):
    res = _dispatch("/zzz-not-a-command hello", person.ws)
    assert res.handled is False


def test_the_proposal_lands_where_the_review_panel_reads_it(person):
    # The existing panel reads skill_proposals.list_proposals(); a
    # memory-derived proposal must show up there unmodified in shape.
    _dispatch("/skillify bsse-ehrm --as panel-visible", person.ws)
    from delfin.agent import skill_proposals as sp
    rows = sp.list_proposals(status="pending")
    assert [p.name for p in rows] == ["panel-visible"]
    # every row stays JSON-serialisable in the shape the panel renders
    json.dumps([{"name": p.name, "status": p.status,
                 "evidence": [vars(e) for e in p.evidence]}
                for p in rows])
