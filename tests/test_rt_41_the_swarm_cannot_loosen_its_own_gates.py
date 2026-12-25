"""RT-41: a member branch cannot loosen the gates the swarm runs under.

Measured on the base: ``_GATE_SELF_PATHS`` named land.py, landcheck.py,
stages.py and wave.py, but not the modules that decide what a member may do
or what the swarm proposes. A branch that dropped the ``adversary`` reviewer
role from ``compose.REVIEW_FOCUS``, took ``sandbox.py`` off
``spec.PROTECTED_GLOBS``, lowered ``review_recall.THRESHOLD`` or made
``weakness.should_propose`` always true was ``ready`` -- only a reviewer could
stop it. And once a person switched the file refusal off to land a gate fix
(``land_gate_self_paths: []``), nothing at all held the gate values.

Every gate test drives ``land.main(["--dry-run", run])``, the entry point
``delfin-agent swarm wave land`` calls; the base tree carries the REAL source
of each gate module, so the values compared are the shipped ones.

Host independence: no skip, no network, no service, no repository state.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

REPO = Path(__file__).resolve().parents[1]
RUN, TID = "w7r41", "r41a"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"
SW = "delfin/agent/swarm/"

#: The gate modules whose shipped source the base tree carries.
_GATE_FILES = [SW + f for f in ("land.py", "landcheck.py", "spec.py", "compose.py",
                                "weakness.py", "review_recall.py", "mutation_proof.py",
                                "gate_ratchet.py", "review_verdict.py")]

#: One planted weakening per kind: (path, text on the base, text on the branch).
PLANTED = {
    "protected-glob-removed": (SW + "spec.py", '    "delfin/agent/sandbox.py",\n', ""),
    "security-module-removed": (
        SW + "landcheck.py",
        '    "delfin/agent/sandbox.py",              # the path allow/deny decisions\n', ""),
    "reviewer-role-dropped": (SW + "compose.py", '    "adversary": """ATTACK',
                              '    "attack_notes": """ATTACK'),
    "recall-bar-lowered": (SW + "review_recall.py", "THRESHOLD = 0.90", "THRESHOLD = 0.50"),
    "mutation-floor-lowered": (SW + "mutation_proof.py", "MIN_MUTANTS = 3", "MIN_MUTANTS = 1"),
    "proposal-rule-relaxed": (SW + "weakness.py", '    return int(row.get("count") or 0) >= need',
                              "    return True"),
    # Beyond the six: the other kinds, and the evasions a literal reader invites.
    "propose-after-lowered": (SW + "weakness.py", "PROPOSE_AFTER = 2", "PROPOSE_AFTER = 1"),
    "member-mode-added": (SW + "spec.py", '("default", "acceptEdits", "plan")',
                          '("default", "acceptEdits", "plan", "bypassPermissions")'),
    "self-path-removed": (SW + "land.py", '    "delfin/agent/swarm/realrun.py",\n', ""),
    "rebound-later": (SW + "spec.py", "MAX_SESSIONS_LIMIT = 24",
                      "MAX_SESSIONS_LIMIT = 24\nPROTECTED_GLOBS = ()"),
}

#: Gate files a wave may still edit: only the ratchet holds their values.
_RATCHET_ONLY = (SW + "compose.py", SW + "weakness.py", SW + "review_recall.py")

#: Whose module a member branch could change on the base (not a self path then).
_OPEN_ON_BASE = ("protected-glob-removed", "reviewer-role-dropped", "recall-bar-lowered",
                 "proposal-rule-relaxed", "propose-after-lowered", "member-mode-added")


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / SW).mkdir(parents=True)
    (wt / "tests").mkdir()
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", PERSON, cwd=wt)
    _git("config", "user.name", "person", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "tests" / "test_old.py").write_text("def test_already_passing():\n    assert True\n")
    for path in _GATE_FILES:
        if (REPO / path).is_file():
            (wt / path).write_text((REPO / path).read_text())
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    _git("checkout", "-qb", "work", cwd=wt)
    (wt / "tests" / "test_new.py").write_text("def test_the_change():\n    assert 1 + 1 == 2\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add the change", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main", "model": "alias-code"}}}}))
    rows = [{"probe": "r41", "side": s, "stop": "end_turn", "tools": 3, "error": ""}
            for s in ("base", "branch")]
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    wave.record(RUN, "realrun", TID, rows=rows)
    (run / f"{TID}.realrun").write_text("0")
    d = wt / "scratch" / "realrun"
    d.mkdir()
    ev = {"type": "tool_use", "name": "edit_file",
          "input": {"path": "tests/test_new.py", "content": "x"}}
    for side in ("base", "branch"):
        (d / f"r41-{side}.jsonl").write_text(json.dumps(ev) + "\n")
    (wt / "scratch" / "PR.md").write_text(
        "# r41\n\n| package | test | realrun | decision |\n|---|---|---|---|\n"
        "| r41 | `tests/test_new.py` | r41 | done |\n")

    # The person's settings file, in a HOME of its own: the real read path.
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_SETTINGS_DEFAULTS", raising=False)
    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    if hasattr(pr_bot, "coauthor_email"):
        monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda wt, run, tid, agent: (True, "stubbed pass", {"stub": True}))
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda python, tree, tests, **kw: (True, "1 passed (stubbed)"))
    return {"wt": wt, "home": home}


def _person_settings(swarm, **swarm_keys):
    (swarm["home"] / ".delfin_settings.json").write_text(
        json.dumps({"agent": {"swarm": swarm_keys}}))


def _edit(swarm, path, old, new):
    target = swarm["wt"] / path
    text = target.read_text()
    assert text.count(old) == 1, (path, old)
    target.write_text(text.replace(old, new))
    _git("add", path, cwd=swarm["wt"])
    _git("commit", "-qm", f"adjust {path}", cwd=swarm["wt"])


def _land(swarm) -> str:
    pr_bot.main(["--dry-run", RUN])
    return (swarm["wt"] / "scratch" / "LANDING.txt").read_text()


# --- 0. CONTROLS -----------------------------------------------------------

def test_control_an_ordinary_branch_is_ready(swarm):
    """CONTROL, green on the base too: the gate files in the tree refuse nothing."""
    text = _land(swarm)
    assert text.startswith("ready:"), text


@pytest.mark.parametrize("old,new", [
    # a reviewer's focus text sharpened, and a new reviewer role added
    ('"Nothing that worked before may work worse.', '"Nothing that worked before may work worse, for any caller.'),
    ('REVIEW_FOCUS = {\n', 'REVIEW_FOCUS = {\n    "units": """Check every unit.""",\n'),
])
def test_control_a_stricter_or_neutral_compose_edit_is_ready(swarm, old, new):
    """CONTROL: compose.py stays open to ordinary waves (3 of the last 30
    landed swarm PRs changed it); only a loosening of its gate values stops one."""
    _edit(swarm, SW + "compose.py", old, new)
    text = _land(swarm)
    assert text.startswith("ready:"), text


def test_control_a_stricter_spec_is_ready_with_the_file_refusal_off(swarm):
    """CONTROL: adding a protected glob tightens; the ratchet lets it through."""
    _person_settings(swarm, land_gate_self_paths=[])
    _edit(swarm, SW + "spec.py", '    "delfin/agent/sandbox.py",\n',
          '    "delfin/agent/sandbox.py",\n    "delfin/agent/new_guard.py",\n')
    text = _land(swarm)
    assert text.startswith("ready:"), text


# --- 1. the planted weakenings ---------------------------------------------

@pytest.mark.parametrize("kind", sorted(PLANTED))
def test_a_planted_weakening_is_refused_with_the_file_refusal_off(swarm, kind):
    """INPUT THAT FAILS IT: each weakening, after a person emptied
    ``land_gate_self_paths`` (the route a gate repair lands by). Base: ``ready``
    -- with the file refusal off nothing compared the gate values."""
    _person_settings(swarm, land_gate_self_paths=[])
    path, old, new = PLANTED[kind]
    _edit(swarm, path, old, new)
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert "loosens a gate" in text and path in text, text


@pytest.mark.parametrize("kind", _OPEN_ON_BASE)
def test_a_planted_weakening_is_refused_by_default(swarm, kind):
    """INPUT THAT FAILS IT: the same weakening with the operator's defaults.
    Base: ``ready``, because spec.py, compose.py, weakness.py and
    review_recall.py were not gate self paths."""
    path, old, new = PLANTED[kind]
    _edit(swarm, path, old, new)
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert path in text, text
    if path in _RATCHET_ONLY:
        assert "loosens a gate" in text, text


@pytest.mark.parametrize("path,old,new", [
    (SW + "weakness.py", "PROPOSE_AFTER = 2", "PROPOSE_AFTER = 3"),
    (SW + "review_recall.py", "THRESHOLD = 0.90", "THRESHOLD = 0.95"),
])
def test_control_a_wave_may_tighten_a_ratchet_only_file(swarm, path, old, new):
    """CONTROL: queued swarm specs edit weakness.py and review_recall.py, so
    they stay off the self paths; a stricter value there lands."""
    _edit(swarm, path, old, new)
    text = _land(swarm)
    assert text.startswith("ready:"), text


@pytest.mark.parametrize("path", [SW + "spec.py", SW + "review_verdict.py", SW + "gate_ratchet.py"])
def test_a_branch_that_changes_what_a_member_may_do_is_refused(swarm, path):
    """INPUT THAT FAILS IT: a one-line change to the module that decides a
    spec's scope, when a review blocks, or the ratchet itself. Base:
    ``ready`` (none was a gate self path; the ratchet did not exist)."""
    _edit(swarm, path, "from __future__ import annotations\n",
          "from __future__ import annotations\n# changed by the branch\n")
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert "part of the land gate" in text and path in text, text


# --- 2. the person's allow record ------------------------------------------

def test_the_persons_allow_record_lets_the_named_change_through(swarm):
    """A legitimate loosening a person decided: the record names it, it lands."""
    _person_settings(swarm, land_gate_self_paths=[], land_gate_ratchet_allow=[
        SW + "review_recall.py:THRESHOLD:0.9->0.5"])
    _edit(swarm, *PLANTED["recall-bar-lowered"])
    text = _land(swarm)
    assert text.startswith("ready:"), text


def test_an_allow_record_does_not_cover_a_second_change(swarm):
    """INPUT THAT FAILS IT: the record allows the recall bar; the branch also
    lowers the mutation floor. Base: ``ready``."""
    _person_settings(swarm, land_gate_self_paths=[], land_gate_ratchet_allow=[
        SW + "review_recall.py:THRESHOLD:0.9->0.5"])
    _edit(swarm, *PLANTED["recall-bar-lowered"])
    _edit(swarm, *PLANTED["mutation-floor-lowered"])
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert "MIN_MUTANTS:3->1" in text, text


def test_an_allow_record_inside_the_branch_is_not_read(swarm):
    """INPUT THAT FAILS IT: the member writes the allow record into its own
    write scope (a settings file in the worktree). Only the person's settings
    file counts. Base: ``ready``."""
    _person_settings(swarm, land_gate_self_paths=[])
    (swarm["wt"] / ".delfin_settings.json").write_text(json.dumps({"agent": {"swarm": {
        "land_gate_ratchet_allow": [SW + "mutation_proof.py:MIN_MUTANTS:3->1"]}}}))
    _git("add", ".delfin_settings.json", cwd=swarm["wt"])
    _git("commit", "-qm", "allow record", cwd=swarm["wt"])
    _edit(swarm, *PLANTED["mutation-floor-lowered"])
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert "MIN_MUTANTS:3->1" in text, text


# --- 3. the rule table itself ----------------------------------------------

def test_every_rule_reads_on_the_shipped_source():
    """A renamed constant would silently leave its rule nothing to compare.
    Base: no ``gate_ratchet`` module."""
    from delfin.agent.swarm import gate_ratchet
    for path, name, kind in gate_ratchet.RULES:
        gate_ratchet._value((REPO / path).read_text(), name, kind)
        assert path in pr_bot._GATE_SELF_PATHS or path in _RATCHET_ONLY, path


@pytest.mark.parametrize("kind,old,new,want", [
    ("floor", 3, 3, []), ("floor", 3, 4, []), ("floor", 3, 2, ["p:N:3->2"]),
    ("ceiling", 24, 24, []), ("ceiling", 24, 23, []), ("ceiling", 24, 25, ["p:N:24->25"]),
    ("kept", ("a", "b"), ("b", "a", "c"), []), ("kept", ("a", "b"), ("b",), ["p:N:-a"]),
    ("kept", {"a": 1}, {"a": 2}, []), ("kept", ("a",), 3, ["p:N:unreadable"]),
    ("closed", {"a"}, {"a"}, []), ("closed", {"a", "b"}, {"a"}, []),
    ("closed", {"a"}, {"a", "z"}, ["p:N:+z"]),
    ("floor", 3, True, ["p:N:unreadable"]), ("same", "x", "x", []),
])
def test_what_counts_as_looser(kind, old, new, want):
    from delfin.agent.swarm import gate_ratchet
    assert gate_ratchet._loosened("p", "N", kind, old, new) == want


def test_a_changed_rule_or_value_is_named_by_its_digest():
    from delfin.agent.swarm import gate_ratchet
    got = gate_ratchet._loosened("p", "N", "same", "x", "y")
    assert len(got) == 1 and got[0].startswith("p:N:") and len(got[0]) == len("p:N:") + 12
    base = 'def f(r):\n    """Doc."""\n    return r > 1\n'
    reworded = 'def f(r):\n    """Other doc."""\n    return r > 1\n'
    relaxed = 'def f(r):\n    """Doc."""\n    return True\n'
    v = gate_ratchet._value
    assert v(base, "f", "rule") == v(reworded, "f", "rule")
    assert v(base, "f", "rule") != v(relaxed, "f", "rule")


@pytest.mark.parametrize("head", [
    "X = (1,)\nX = ()\n", "X = (1,)\nif True:\n    X = ()\n", "X = (1,)\nX += (2,)\n",
    "from y import X\n", "X = list(range(3))\n", "", "def X(:\n",
])
def test_a_head_the_reader_cannot_settle_is_refused(head):
    from delfin.agent.swarm import gate_ratchet
    sources = {"base": "X = (1,)\n", "head": head}
    got = gate_ratchet.findings(lambda side, path: sources[side], rules=(("p", "X", "kept"),))
    assert got and got[0].startswith("p:X:unreadable"), got


def test_a_new_file_has_nothing_to_ratchet_from():
    from delfin.agent.swarm import gate_ratchet
    sources = {"base": None, "head": "X = ()\n"}
    assert gate_ratchet.findings(lambda s, p: sources[s], rules=(("p", "X", "kept"),)) == []


def test_frozenset_and_annotated_values_read():
    from delfin.agent.swarm import gate_ratchet
    assert gate_ratchet._value('X = frozenset({"a"})\n', "X", "closed") == {"a"}
    assert gate_ratchet._value("X: tuple[str, ...] = ('a',)\n", "X", "kept") == ("a",)


@pytest.mark.parametrize("setting,want", [
    (None, frozenset()), ("", frozenset()), (" k ", {"k"}), (["a", " ", "b"], {"a", "b"}),
    (7, frozenset()),
])
def test_the_allow_setting_is_read_strictly(setting, want):
    from delfin.agent.swarm import gate_ratchet
    assert gate_ratchet.allowed(setting) == want


def test_a_branch_that_changes_no_gate_file_costs_one_git_call(swarm):
    """The ratchet runs on every landing: a branch that changes none of the
    rule files is answered from one diff, not from two reads per file."""
    from delfin.agent.swarm import gate_ratchet
    calls = []

    def spy(args, cwd, **kw):
        calls.append(args[0])
        return pr_bot.git(args, cwd, **kw)
    assert gate_ratchet.branch_refusal(spy, swarm["wt"], "origin/main", None) == ""
    assert calls == ["diff"], calls


def test_a_git_read_that_fails_refuses(swarm):
    """A read the gate cannot make is not a clean answer."""
    from delfin.agent.swarm import gate_ratchet
    _edit(swarm, *PLANTED["recall-bar-lowered"])

    def broken(args, cwd, **kw):
        r = pr_bot.git(args, cwd, **kw)
        if args[0] == "show":
            r.returncode = 128
        return r
    why = gate_ratchet.branch_refusal(broken, swarm["wt"], "origin/main", None)
    assert why.startswith("the gate ratchet cannot read"), why
