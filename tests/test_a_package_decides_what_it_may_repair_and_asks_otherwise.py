"""A swarm member asks a person where it cannot decide, and the narrow repair a
package may run by itself stops at its own task.

Every case here is one the package's brief names, and each is RED on the base
tree because ``delfin.agent.swarm.proposal`` does not exist there:

* an own-task repair -- concrete findings, only files the package already
  changed -- starts by itself, up to two rounds (`test_..._runs_by_itself`);
* a third round, the same findings twice, a new file and a containment path each
  become a PROPOSAL and start nothing (`test_..._become_a_proposal_...`);
* a person's ``yes`` starts exactly one round (`test_a_yes_starts_exactly_one`);
* a member's request holds it, lands once in the store, and raises one notice
  (`test_a_request_holds_its_member_...`);
* ``decide yes`` resumes the member with the note, ``decide no`` closes it
  (`test_a_yes_resumes_with_the_note`, `test_a_no_closes_the_request`);
* a damaged store is refused and not rewritten (`test_a_damaged_store_...`);
* an unknown id is refused by name (`test_an_unknown_id_is_refused_by_name`).

The waves root is a temporary directory and a member is a real git worktree in
it, so nothing here reads the operator's swarm, reaches a forge or launches a
session. ``wave.resume`` and ``wave.add_tasks`` are recorded, not performed:
what a resume or an added task WOULD be is the assertion.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from delfin.agent.swarm import wave

#: The module this bundle adds. On the base tree it does not exist, and an
#: unguarded import here makes the whole FILE uncollectable: pytest exits 4, no
#: case is written, and the land duty can only record "not measured" -- an
#: absence of cases, which is not the red result this file exists to give.
#: Guarded, each case FAILS on the base through the autouse fixture below, for
#: the reason it names. On the branch this is the REAL module object, so
#: ``monkeypatch.setattr(proposal, ...)`` patches what the code under test reads
#: -- a forwarding stand-in would swallow the patch instead.
try:
    from delfin.agent.swarm import proposal
except ImportError:                      # the base tree
    proposal = None


@pytest.fixture(autouse=True)
def _the_bundle_s_module():
    """Every case here is about ``delfin.agent.swarm.proposal``."""
    if proposal is None:
        pytest.fail("delfin.agent.swarm.proposal does not exist on this tree, "
                    "so there is nothing for this case to measure")


# -- a run with one member, really on disk ---------------------------------------

@pytest.fixture
def world(tmp_path, monkeypatch):
    """A waves root, an init'd git repo, one started member, and a seam that
    records instead of launching."""
    root = tmp_path / "waves"
    root.mkdir()
    repo = tmp_path / "repo"
    repo.mkdir()
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    subprocess.run(["git", "-C", str(repo), "config", "user.email", "m@example.invalid"],
                   check=True)
    subprocess.run(["git", "-C", str(repo), "config", "user.name", "m"], check=True)
    (repo / "pkg").mkdir()
    (repo / "pkg" / "core.py").write_text("x = 1\n")
    (repo / "tests").mkdir()
    (repo / "tests" / "test_core.py").write_text("def test_x(): assert True\n")
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    subprocess.run(["git", "-C", str(repo), "commit", "-qm", "base"], check=True)

    monkeypatch.setattr(wave, "settings",
                        lambda: dict(wave._DEFAULTS, waves_root=str(root)))
    # A resume and an added task are recorded, never launched: this test is
    # about what the swarm DECIDES, and starting a session needs a key the
    # cage removes.
    resumed: list[tuple] = []
    added: list[list] = []

    def fake_resume(run, tid, note=""):
        resumed.append((run, tid, note))
        return {"run": run, "id": tid, "resumed": True}

    monkeypatch.setattr(wave, "resume", fake_resume)
    monkeypatch.setattr(wave, "add_tasks", lambda run, tasks: (
        added.append(list(tasks)) or {"run": run, "added": [t["id"] for t in tasks]}))

    # The member's worktree: a branch of its own, one commit changing a file.
    wt = wave.run_dir("r1") / "m1"
    wt.parent.mkdir(parents=True)
    subprocess.run(["git", "-C", str(repo), "worktree", "add", "-q", "-b",
                    "wave/r1/m1", str(wt)], check=True)
    (wt / "pkg" / "core.py").write_text("x = 2\n")
    subprocess.run(["git", "-C", str(wt), "commit", "-qam", "the package's work"], check=True)
    (wt / "scratch").mkdir(exist_ok=True)

    wave._save_state("r1", {"repo": str(repo), "agents": {
        "m1": {"pid": 0, "worktree": str(wt), "log": str(wt / "log.txt"),
               "branch": "wave/r1/m1", "task": {"id": "m1", "base": "HEAD~1"}}},
        "tasks": []})
    return {"root": root, "repo": repo, "wt": wt, "resumed": resumed, "added": added}


def _findings():
    """A concrete finding: it names where it is."""
    return [{"file": "pkg/core.py", "line": 1, "failure": "x is wrong",
             "fix": "make it 3"}]


def _write_request(wt: Path, **over) -> Path:
    rec = {"kind": "capability", "question": "which of the two models?",
           "options": ["model-a", "model-b"], "recommendation": "model-a",
           "evidence": ["pkg/core.py:1"]}
    rec.update(over)
    p = wt / proposal.REQUEST_REL
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rec))
    return p


# -- (1) the narrow automatic repair --------------------------------------------

def test_an_own_task_repair_runs_by_itself(world):
    """Concrete findings, only files the package already changed: it starts."""
    got = proposal.offer_repair("r1", "m1", findings=_findings(),
                                reason="the land test failed on pkg/core.py:1")
    assert got["ran"] is True, got
    task = got["task"]
    assert task["id"] == "m1-r1"
    assert task["collect"] == ["r1/m1"]
    # The round's subject is the ledger the next round is counted from.
    assert task["brief"].startswith("Repair round 1/2 of m1:")
    assert "pkg/core.py" in task["brief"]


@pytest.mark.parametrize("case", [
    ("third_round", dict(findings=[{"file": "pkg/core.py", "line": 1}]),
     "is past the 2 a package may run by itself"),
    ("repeated", dict(findings=[{"file": "pkg/core.py", "line": 1}], repeated=True),
     "repaired once already"),
    ("no_file_line", dict(findings=["the tests feel thin"]),
     "names no file:line"),
    ("new_file", dict(findings=[{"file": "pkg/new.py", "line": 1}]),
     "has not changed"),
    ("containment", dict(findings=[{"file": "delfin/agent/swarm/branch_cage.py",
                                    "line": 9}]),
     "would touch containment code"),
])
def test_what_is_wider_than_the_task_becomes_a_proposal_and_starts_nothing(
        world, case, monkeypatch):
    """Each widening is a proposal, and ``add_tasks`` was never called for it."""
    name, kw, expected = case
    if name == "third_round":
        # Two rounds already ran: the branch itself says so.
        for n in (1, 2):
            subprocess.run(["git", "-C", str(world["wt"]), "commit", "-q",
                            "--allow-empty", "-m", f"Repair round {n}/2 of m1: prior"],
                           check=True)
    got = proposal.offer_repair("r1", "m1", reason="the land test failed", **kw)
    assert got["ran"] is False, got
    assert expected in got["why"], got["why"]
    assert world["added"] == [], "a proposal must not start a task"
    rows = proposal.open_requests()
    assert len(rows) == 1 and rows[0]["id"] == got["proposal"]["id"]
    assert rows[0]["state"] == "open"
    # Held: the stage skips it, so nothing asks it for a real run or finalizes it.
    assert proposal.held("r1", "m1") == rows[0]["id"]


def test_an_unknown_round_count_does_not_start_a_round(world, monkeypatch):
    """A git that cannot count the rounds is not a package that ran none.

    A ``yes`` on a proposed round is not a way round the limit that sent the
    round to a person: with the count unknown the round is refused and the
    member stays held.
    """
    got = proposal.offer_repair("r1", "m1", findings=["the tests feel thin"],
                                reason="a review")
    rid = got["proposal"]["id"]
    monkeypatch.setattr(proposal, "rounds_used", lambda run, task: None)
    out = proposal.decide(rid, "yes", by="a person")
    assert out["started"] is False, out
    assert "not established how many rounds" in out["why"], out
    assert world["added"] == [], "a round started on an unknown count"
    assert proposal.held("r1", "m1") == rid, "the member was released unasked"


def test_a_yes_starts_exactly_one_round(world):
    """The person's yes performs the proposed round once, and only once."""
    got = proposal.offer_repair("r1", "m1", findings=["the tests feel thin"],
                                reason="a review")
    rid = got["proposal"]["id"]
    out = proposal.decide(rid, "yes", by="a person", note="go ahead")
    assert out["started"] is True, out
    assert len(world["added"]) == 1
    assert world["added"][0][0]["id"] == "m1-r1"

    # A second yes is refused: the request is no longer open.
    with pytest.raises(proposal.RequestRefused, match="already answered"):
        proposal.decide(rid, "yes", by="a person")
    assert len(world["added"]) == 1, "a second yes started a second round"
    assert proposal.held("r1", "m1") == "", "the hold was not released"


# -- (2) a member's request -----------------------------------------------------

def test_a_request_holds_its_member_and_lands_once(world):
    """It is held, appears ONCE in the store, and raises one notice."""
    _write_request(world["wt"])
    first = proposal.request("r1", "m1", world["wt"])
    second = proposal.request("r1", "m1", world["wt"])   # the next tick

    assert first["id"] == second["id"], "a request appeared twice"
    rows = proposal.open_requests()
    assert len(rows) == 1 and rows[0]["kind"] == "capability"
    assert proposal.held("r1", "m1") == first["id"]
    # One line in the store, not one per read.
    lines = proposal.requests_path().read_text().splitlines()
    assert len(lines) == 1, lines


def test_a_request_without_a_question_is_not_stored(world):
    """The refusal names what is missing and writes nothing."""
    _write_request(world["wt"], question="")
    got = proposal.request("r1", "m1", world["wt"])
    assert "question" in got["error"], got
    assert proposal.requests_path().exists() is False
    assert proposal.held("r1", "m1") == ""


def test_a_yes_resumes_with_the_note(world):
    _write_request(world["wt"])
    rid = proposal.request("r1", "m1", world["wt"])["id"]
    out = proposal.decide(rid, "yes", by="a person", note="use model-b")
    assert out["resumed"] is True, out
    run, tid, note = world["resumed"][-1]
    assert (run, tid) == ("r1", "m1")
    assert "use model-b" in note
    assert proposal.held("r1", "m1") == ""
    assert proposal.open_requests() == []
    # WHO and WHEN are recorded: an answer with no author is not a decision.
    answered = [r for r in proposal.requests() if r["state"] == "yes"]
    assert answered[0]["answered_by"] == "a person"
    assert answered[0]["answered_at"].endswith("Z")


def test_a_no_closes_the_request(world):
    _write_request(world["wt"])
    rid = proposal.request("r1", "m1", world["wt"])["id"]
    out = proposal.decide(rid, "no", by="a person", note="do something else")
    assert out["state"] == "no"
    assert out["resumed"] is False
    assert world["resumed"] == [], "a no resumed the member"
    assert proposal.open_requests() == []
    # Still held: what to do instead is the person's next word.
    assert proposal.held("r1", "m1") == rid


def test_an_answer_needs_an_author(world):
    _write_request(world["wt"])
    rid = proposal.request("r1", "m1", world["wt"])["id"]
    with pytest.raises(proposal.RequestRefused, match="names the person"):
        proposal.decide(rid, "yes", by="  ")
    assert proposal.open_requests(), "an unattributed answer closed the request"


# -- the store -------------------------------------------------------------------

def test_a_damaged_store_is_refused_not_rewritten(world):
    """One unreadable line refuses, and the file is byte-identical after."""
    _write_request(world["wt"])
    proposal.request("r1", "m1", world["wt"])
    with proposal.requests_path().open("a") as fh:
        fh.write("{not json at all\n")
    before = proposal.requests_path().read_bytes()

    with pytest.raises(proposal.StoreDamaged, match="line 2 is damaged"):
        proposal.open_requests()
    with pytest.raises(proposal.StoreDamaged):
        proposal.request("r1", "m1", world["wt"])
    assert proposal.requests_path().read_bytes() == before, "the store was rewritten"


def test_an_unknown_id_is_refused_by_name(world):
    with pytest.raises(proposal.RequestRefused, match="no request 'r1/m1/9'"):
        proposal.decide("r1/m1/9", "yes", by="a person")


# -- the CLI reaches it ----------------------------------------------------------

def test_a_person_answers_through_the_command_line(world, capsys):
    """The product entry point, not the helper: `swarm wave decide`."""
    from delfin.agent import cli_swarm

    _write_request(world["wt"])
    rid = proposal.request("r1", "m1", world["wt"])["id"]

    assert cli_swarm.main(["wave", "decisions"]) == 0
    listed = capsys.readouterr().out
    assert rid in listed
    # The person sees the choices and the recommendation, not just the id:
    # an answer cannot be picked from a request whose options are hidden.
    assert "options: model-a, model-b" in listed, listed
    assert "recommended: model-a" in listed, listed

    assert cli_swarm.main(["wave", "decide", rid, "yes", "--by", "a person",
                           "--note", "use model-b"]) == 0
    assert world["resumed"] and "use model-b" in world["resumed"][-1][2]

    # An unknown id is refused by the verb too, with a non-zero exit.
    assert cli_swarm.main(["wave", "decide", "r9/x/1", "yes", "--by", "p"]) == 1


# -- review fixes ---------------------------------------------------------------

def test_a_yes_round_carries_the_findings_it_was_proposed_for(world):
    """The ``yes`` is read back from the store, so the findings must be in it."""
    got = proposal.offer_repair(
        "r1", "m1", findings=[{"file": "pkg/new.py", "line": 3, "failure": "zzz"}],
        reason="a review")
    proposal.decide(got["proposal"]["id"], "yes", by="a person")
    assert "pkg/new.py" in world["added"][0][0]["brief"]
    assert "zzz" in world["added"][0][0]["brief"]


@pytest.mark.parametrize("finding", [{"file": "pkg/core.py"}, "fix core.py"])
def test_a_finding_without_a_line_is_not_concrete(world, finding):
    assert proposal.concrete([finding]) is False


def test_a_request_whose_hold_cannot_be_written_is_not_taken(world, monkeypatch):
    """No hold means the member is free to be asked for more work."""
    _write_request(world["wt"])
    monkeypatch.setattr(proposal, "_hold",
                        lambda *a: (_ for _ in ()).throw(OSError("read-only")))
    with pytest.raises(OSError):
        proposal.request("r1", "m1", world["wt"])


# -- what the intake and the store must NOT answer silently -------------------

def test_a_member_held_on_a_request_is_not_read_again(world):
    """The intake skips a held member, and a member without the file is passed
    over. The two lines are what a mutant of the tick's intake turned on.

    RED on the base: ``proposal`` is absent there, so the case fails through
    the autouse fixture for the reason it names.
    """
    _write_request(world["wt"])
    first = proposal.take_requests()
    assert [t["id"] for t in first] == ["m1"], first

    # Held now: the same file must add no second row, and the file is still
    # there -- a skip by "already held" is not a skip by "no request file".
    _write_request(world["wt"])
    assert proposal.take_requests() == []
    assert len(proposal.open_requests()) == 1


def test_a_member_without_a_request_file_is_passed_over(world):
    """No file in its worktree: not taken, and the tick does not fail on it."""
    (world["wt"] / proposal.REQUEST_REL).unlink(missing_ok=True)
    assert proposal.take_requests() == []
    assert proposal.open_requests() == []


def test_a_request_the_intake_cannot_use_is_reported(world):
    """A file that is not a usable request names its error, not silence."""
    _write_request(world["wt"], question="")
    took = proposal.take_requests()
    assert len(took) == 1 and "error" in took[0], took
    assert "question" in took[0]["error"], took
    assert proposal.open_requests() == []


def test_a_line_that_is_not_a_request_record_is_damaged_not_skipped(world):
    """A JSON line without an ``id`` is a damaged store, never a blank row."""
    _write_request(world["wt"])
    proposal.request("r1", "m1", world["wt"])
    with proposal.requests_path().open("a") as fh:
        fh.write('{"kind": "capability"}\n')
    with pytest.raises(proposal.StoreDamaged, match="not a request record"):
        proposal.open_requests()


def test_an_unreadable_store_is_damaged_not_empty(world, monkeypatch):
    """An OSError that is not FileNotFoundError refuses; it is not "no rows"."""
    _write_request(world["wt"])
    proposal.request("r1", "m1", world["wt"])
    monkeypatch.setattr(Path, "read_text",
                        lambda self, *a, **k: (_ for _ in ()).throw(
                            PermissionError("cannot read")))
    with pytest.raises(proposal.StoreDamaged, match="could not be read"):
        proposal.open_requests()


@pytest.mark.parametrize("kind", ["scope", "conflict"])
def test_a_widening_kind_is_never_a_self_started_repair(world, kind):
    """Every widening kind in ``_WIDENING_KINDS`` stays a person's question.

    RED on the base for the module's absence; it is what the constant's
    dropped element turned on (two kinds, checked one at a time).
    """
    assert proposal.beyond_own_task({"kind": kind}, ["pkg/core.py"]) is not None


def test_every_declared_kind_is_accepted_and_nothing_else_is(world):
    """Each kind in ``KINDS`` is stored; a kind outside it is refused by name.

    The five names are written out, not read from the constant: a test that
    iterates ``KINDS`` shrinks with a mutant that drops an element from it,
    and so measures nothing. RED on the base for the module's absence.
    """
    for kind in ("capability", "scope", "design", "conflict", "access"):
        _write_request(world["wt"], kind=kind, question=f"a {kind} question",
                       options=[], recommendation="")
        got = proposal.request("r1", "m1", world["wt"])
        assert "error" not in got, (kind, got)
        proposal._release("r1", "m1")
        proposal._append(dict(got, state="closed"))
    _write_request(world["wt"], kind="not-a-kind")
    refused = proposal.request("r1", "m1", world["wt"])
    assert "not one of" in refused["error"], refused


@pytest.mark.parametrize("round_no,may_run", [(2, True), (3, False)])
def test_the_round_limit_is_two_and_the_third_is_a_persons(world, round_no, may_run):
    """Two rounds run by themselves; the third is refused with its number said.

    Written as the boundary pair, so ``>`` turned into ``>=`` fails the
    round-2 side. RED on the base for the module's absence.
    """
    why = proposal.beyond_own_task(
        {"round": round_no, "findings": [{"file": "pkg/core.py", "line": 1}],
         "paths": ["pkg/core.py"]},
        ["pkg/core.py"])
    if may_run:
        assert why is None, why
    else:
        assert why is not None and "past the 2" in why, why


def test_no_findings_is_not_a_concrete_repair(world):
    """An empty findings list names nothing to start from; a concrete one does."""
    assert proposal.concrete([]) is False
    assert proposal.concrete([{"file": "pkg/core.py", "line": 1}]) is True
