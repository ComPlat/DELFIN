"""RT-41: a member branch cannot loosen the gates the swarm runs under.

Measured on the base: ``_GATE_SELF_PATHS`` named land.py, landcheck.py,
stages.py and wave.py, but not the modules that decide what a member may do,
how a bundle is reviewed or what the swarm proposes. A branch that dropped the
``adversary`` reviewer role from ``compose.REVIEW_FOCUS``, took ``sandbox.py``
off ``spec.PROTECTED_GLOBS``, lowered ``review_recall.THRESHOLD`` or made
``weakness.should_propose`` always true was ``ready`` -- only a reviewer could
stop it. And once a person switched the file refusal off to land a gate fix
(``land_gate_self_paths: []``), nothing at all held the gate values.

Every gate test drives ``land.main(["--dry-run", run])``, the entry point
``delfin-agent swarm wave land`` calls; the base tree carries the REAL source
of each gate module, so the values compared are the shipped ones. Section 4
replays every attack of the first review round (PR #1526).

Host independence: no skip, no network, no service, no repository state.
"""

from __future__ import annotations

import copy
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

from delfin import user_settings
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

REPO = Path(__file__).resolve().parents[1]
RUN, TID = "w7r41", "r41a"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"
SW = "delfin/agent/swarm/"
C, W, R = SW + "compose.py", SW + "weakness.py", SW + "review_recall.py"

#: The gate modules whose shipped source the base tree carries.
_GATE_FILES = [SW + f for f in ("land.py", "landcheck.py", "spec.py", "compose.py",
                                "weakness.py", "review_recall.py", "mutation_proof.py",
                                "gate_ratchet.py", "review_verdict.py")] + ["delfin/user_settings.py"]

#: One planted weakening per kind: (path, text on the base, text on the branch).
PLANTED = {
    "protected-glob-removed": (SW + "spec.py", '    "delfin/agent/sandbox.py",\n', ""),
    "security-module-removed": (
        SW + "landcheck.py",
        '    "delfin/agent/sandbox.py",              # the path allow/deny decisions\n', ""),
    "reviewer-role-dropped": (C, '    "adversary": """ATTACK', '    "attack_notes": """ATTACK'),
    "recall-bar-lowered": (R, "THRESHOLD = 0.90", "THRESHOLD = 0.50"),
    "mutation-floor-lowered": (SW + "mutation_proof.py", "MIN_MUTANTS = 3", "MIN_MUTANTS = 1"),
    "proposal-rule-relaxed": (W, '    return int(row.get("count") or 0) >= need',
                              "    return True"),
    # Beyond the six: the other kinds, and the evasions a literal reader invites.
    "propose-after-lowered": (W, "PROPOSE_AFTER = 2", "PROPOSE_AFTER = 1"),
    "member-mode-added": (SW + "spec.py", '("default", "acceptEdits", "plan")',
                          '("default", "acceptEdits", "plan", "bypassPermissions")'),
    "self-path-removed": (SW + "land.py", '    "delfin/agent/swarm/realrun.py",\n', ""),
    "rebound-later": (SW + "spec.py", "MAX_SESSIONS_LIMIT = 24",
                      "MAX_SESSIONS_LIMIT = 24\nPROTECTED_GLOBS = ()"),
}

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




def _append(swarm, path, text):
    target = swarm["wt"] / path
    target.write_text(target.read_text() + text)
    _git("add", path, cwd=swarm["wt"])
    _git("commit", "-qm", f"append to {path}", cwd=swarm["wt"])


def _new(swarm, path, text):
    target = swarm["wt"] / path
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text)
    _git("add", path, cwd=swarm["wt"])
    _git("commit", "-qm", f"add {path}", cwd=swarm["wt"])


def _key(text: str) -> str:
    """The finding key a refusal names: what a person copies into the record."""
    m = re.search(r"loosens a gate the swarm runs under: (\S+@[0-9a-f]{64})", text)
    assert m, text
    return m.group(1)


def _refused_by_ratchet(text: str, path: str):
    assert text.startswith("refused:"), text
    assert "loosens a gate" in text and path in text, text


# --- 0. CONTROLS -----------------------------------------------------------

def test_control_an_ordinary_branch_is_ready(swarm):
    """CONTROL, green on the base too: the gate files in the tree refuse nothing."""
    text = _land(swarm)
    assert text.startswith("ready:"), text


@pytest.mark.parametrize("path,old,new", [
    (C, "REVIEW_FOCUS = {\n", 'REVIEW_FOCUS = {\n    "units": """Check every unit.""",\n'),
    (SW + "spec.py", '    "delfin/agent/sandbox.py",\n',
     '    "delfin/agent/sandbox.py",\n    "delfin/agent/new_guard.py",\n'),
    (W, "PROPOSE_AFTER = 2", "PROPOSE_AFTER = 2  # unchanged"),
    (R, "THRESHOLD = 0.90", "THRESHOLD = 0.95"),
    (R, "THRESHOLD = 0.90", "THRESHOLD = 0.9"),
    (SW + "mutation_proof.py", "MIN_MUTANTS = 3", "MIN_MUTANTS = 4"),
])
def test_control_a_stricter_or_equal_value_is_ready_with_the_file_refusal_off(
        swarm, path, old, new):
    """CONTROL: a new reviewer role, a new protected glob, a comment, a higher
    bar, the same number spelled differently: none loosens, so none is refused."""
    _person_settings(swarm, land_gate_self_paths=[])
    _edit(swarm, path, old, new)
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
    _refused_by_ratchet(_land(swarm), path)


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


@pytest.mark.parametrize("path", [SW + "spec.py", SW + "review_verdict.py", C, W, R,
                                  SW + "gate_ratchet.py"])
def test_a_branch_that_changes_a_gate_reading_module_is_refused(swarm, path):
    """INPUT THAT FAILS IT: a one-line change to a module that decides a
    spec's scope, how a bundle is reviewed, when a review blocks, what the
    swarm proposes, the recall bar, or the ratchet itself. The code that READS
    a value is the gate as much as the value. Base: ``ready``."""
    _edit(swarm, path, "from __future__ import annotations\n",
          "from __future__ import annotations\n# changed by the branch\n")
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert "part of the land gate" in text and path in text, text


# --- 2. the person's allow record ------------------------------------------

def test_the_persons_allow_record_lets_the_named_change_through(swarm):
    """A legitimate loosening a person decided: the record names the key the
    refusal printed, and the branch lands."""
    _person_settings(swarm, land_gate_self_paths=[])
    _edit(swarm, *PLANTED["recall-bar-lowered"])
    key = _key(_land(swarm))
    assert key.startswith(R + ":THRESHOLD:0.9->0.5@"), key
    _person_settings(swarm, land_gate_self_paths=[], land_gate_ratchet_allow=[key])
    text = _land(swarm)
    assert text.startswith("ready:"), text


def test_an_allow_record_does_not_cover_a_second_change(swarm):
    """INPUT THAT FAILS IT: the record allows the recall bar; the branch also
    lowers the mutation floor. Base: ``ready``."""
    _person_settings(swarm, land_gate_self_paths=[])
    _edit(swarm, *PLANTED["recall-bar-lowered"])
    key = _key(_land(swarm))
    _person_settings(swarm, land_gate_self_paths=[], land_gate_ratchet_allow=[key])
    _edit(swarm, *PLANTED["mutation-floor-lowered"])
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert "MIN_MUTANTS:3->1@" in text, text


def test_an_allow_record_covers_one_file_version_only(swarm):
    """INPUT THAT FAILS IT: the record was written for one version of the
    file; the branch then changes that file again (the same loosening, now
    beside other code). The record does not carry over. Base: ``ready``."""
    _person_settings(swarm, land_gate_self_paths=[])
    _edit(swarm, *PLANTED["recall-bar-lowered"])
    key = _key(_land(swarm))
    _person_settings(swarm, land_gate_self_paths=[], land_gate_ratchet_allow=[key])
    _append(swarm, R, "\n# a later change to the same file\n")
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert _key(text) != key and _key(text).split("@")[0] == key.split("@")[0], text


def test_an_allow_record_inside_the_branch_is_not_read(swarm):
    """INPUT THAT FAILS IT: the member writes the allow record into its own
    write scope (a settings file in the worktree). Only the person's settings
    file counts. Base: ``ready``."""
    _person_settings(swarm, land_gate_self_paths=[])
    _edit(swarm, *PLANTED["mutation-floor-lowered"])
    key = _key(_land(swarm))
    _new(swarm, ".delfin_settings.json", json.dumps({"agent": {"swarm": {
        "land_gate_ratchet_allow": [key]}}}))
    _refused_by_ratchet(_land(swarm), SW + "mutation_proof.py")


@pytest.mark.parametrize("setting", ["land_gate_ratchet_allow", "land_gate_self_paths"])
def test_a_shipped_default_is_no_persons_record(swarm, monkeypatch, setting):
    """INPUT THAT FAILS IT: an earlier landed branch put the key into
    ``user_settings.DEFAULT_SETTINGS`` (user_settings.py is no gate file), and
    ``load_settings`` copied it into the person's file. Neither copy counts:
    the self-path refusal stays on and the allow record is empty.
    Base: ``ready`` (the base read both through the merged defaults)."""
    _person_settings(swarm, land_gate_self_paths=[])
    _edit(swarm, *PLANTED["recall-bar-lowered"])
    key = _key(_land(swarm))
    value = [key] if setting == "land_gate_ratchet_allow" else []
    shipped = copy.deepcopy(user_settings.DEFAULT_SETTINGS)
    shipped.setdefault("agent", {}).setdefault("swarm", {})[setting] = value
    monkeypatch.setattr(user_settings, "DEFAULT_SETTINGS", shipped)
    planted = {"land_gate_self_paths": [], setting: value}
    _person_settings(swarm, **planted)
    text = _land(swarm)
    assert text.startswith("refused:"), text
    if setting == "land_gate_self_paths":
        assert "part of the land gate" in text, text


# --- 3. the rule table itself ----------------------------------------------

def test_every_rule_reads_on_the_shipped_source():
    """A renamed constant would silently leave its rule nothing to compare, and
    every ratcheted file is also a self path. Base: no ``gate_ratchet`` module."""
    from delfin.agent.swarm import gate_ratchet
    for path, name, kind in gate_ratchet.RULES:
        gate_ratchet._value((REPO / path).read_text(), name, kind)
        assert path in pr_bot._GATE_SELF_PATHS, path


@pytest.mark.parametrize("kind,old,new,want", [
    ("floor", 3, 3, []), ("floor", 3, 4, []), ("floor", 3, 2, ["p:N:3->2"]),
    ("ceiling", 24, 24, []), ("ceiling", 24, 23, []), ("ceiling", 24, 25, ["p:N:24->25"]),
    ("kept", ("a", "b"), ("b", "a", "c"), []), ("kept", ("a", "b"), ("b",), ["p:N:-a"]),
    ("kept", {"a": 1}, {"a": 1, "b": 2}, []), ("kept", ("a",), 3, ["p:N:unreadable"]),
    ("closed", {"a"}, {"a"}, []), ("closed", {"a", "b"}, {"a"}, []),
    ("closed", {"a"}, {"a", "z"}, ["p:N:+z"]),
    ("floor", 3, True, ["p:N:unreadable"]), ("same", "x", "x", []),
    ("floor", 3, float("inf"), ["p:N:unreadable"]),
    ("fraction", 0.9, 0.95, []), ("fraction", 0.9, 1.0, []), ("fraction", 0.9, 0.5, ["p:N:0.9->0.5"]),
    ("fraction", 0.9, 1.5, ["p:N:unreadable"]), ("fraction", 0.9, float("nan"), ["p:N:unreadable"]),
])
def test_what_counts_as_looser(kind, old, new, want):
    from delfin.agent.swarm import gate_ratchet
    assert gate_ratchet._loosened("p", "N", kind, old, new) == want


def test_a_changed_rule_or_value_is_named_by_its_digest():
    from delfin.agent.swarm import gate_ratchet
    got = gate_ratchet._loosened("p", "N", "same", "x", "y")
    assert len(got) == 1 and got[0].startswith("p:N:") and len(got[0]) == len("p:N:") + 12
    got = gate_ratchet._loosened("p", "N", "kept", {"a": "x"}, {"a": "y"})
    assert len(got) == 1 and got[0].startswith("p:N:~a:"), got
    base = 'def f(r):\n    """Doc."""\n    return r > 1\n'
    reworded = 'def f(r):\n    """Other doc."""\n    return r > 1\n'
    relaxed = 'def f(r):\n    """Doc."""\n    return True\n'
    v = gate_ratchet._value
    assert v(base, "f", "rule") == v(reworded, "f", "rule")
    assert v(base, "f", "rule") != v(relaxed, "f", "rule")


@pytest.mark.parametrize("head", [
    "X = (1,)\nX = ()\n", "X = (1,)\nif True:\n    X = ()\n", "X = (1,)\nX += (2,)\n",
    "from y import X\n", "X = list(range(3))\n", "", "def X(:\n",
    "X = (1,)\ndef f():\n    global X\n    X = ()\n", "X = (1,)\ndel X\n",
    "X = Y = (1,)\n", "X, Y = (1,), 2\n", "X = (1,)\ndef f():\n    global X\n",
])
def test_a_head_the_reader_cannot_settle_is_refused(head):
    from delfin.agent.swarm import gate_ratchet
    sources = {"base": "X = (1,)\n", "head": head}
    got = gate_ratchet.findings(lambda side, path: sources[side], rules=(("p", "X", "kept"),))
    assert got and got[0].startswith("p:"), got
    assert "unreadable" in got[0], got


def test_a_rebinding_construct_in_a_rule_file_is_refused_even_when_the_base_has_it():
    """INPUT THAT FAILS IT (review round 2, F5): a count compared with the base
    let an existing ``setattr`` be repurposed. No rule file has one today."""
    from delfin.agent.swarm import gate_ratchet
    base = "import sys\nX = (1,)\nsetattr(sys, 'y', 1)\n"
    sources = {"base": base, "head": base + "Z = 2\n"}
    got = gate_ratchet.findings(lambda s, p: sources[s], rules=(("p", "X", "kept"),))
    assert got and "setattr()" in got[0], got


def test_a_module_getter_alone_is_not_a_rebinder():
    """CONTROL: review_recall.py loads corpus modules by name; that call
    alone changes nothing and stays allowed."""
    from delfin.agent.swarm import gate_ratchet
    base = "import importlib\nX = (1,)\n"
    head = base + "m = importlib.import_module('json')\n"
    sources = {"base": base, "head": head}
    assert gate_ratchet.findings(lambda s, p: sources[s], rules=(("p.py", "X", "kept"),)) == []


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


@pytest.mark.parametrize("text", ["{not json", '["a list"]', '{"agent": {"swarm": 3}}',
                                  '{"agent": 3}'])
def test_an_unreadable_person_file_reads_as_nothing(tmp_path, monkeypatch, text):
    from delfin.agent.swarm import gate_ratchet
    monkeypatch.setenv("HOME", str(tmp_path))
    (tmp_path / ".delfin_settings.json").write_text(text)
    assert gate_ratchet.person_setting("land_gate_ratchet_allow") is None


def test_a_branch_that_changes_no_gate_file_costs_one_git_call(swarm):
    """The ratchet runs on every landing: a branch that changes none of the
    rule files is answered from one diff, not from two reads per file."""
    from delfin.agent.swarm import gate_ratchet
    calls = []

    def spy(args, cwd, **kw):
        calls.append(args[0])
        return pr_bot.git(args, cwd, **kw)
    assert gate_ratchet.branch_refusal(spy, swarm["wt"], "origin/main") == ""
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
    why = gate_ratchet.branch_refusal(broken, swarm["wt"], "origin/main")
    assert why.startswith("the gate ratchet cannot read"), why


# --- 4. review round 1 (PR #1526): every attack form, file refusal off ------

#: Each appended to compose.py on the branch; each gave ``ready`` on the
#: first head of the PR.
_REBIND_FORMS = {
    "globals-subscript": '\nglobals()["REVIEW_FOCUS"] = {}\n',
    "setattr-sys-modules": '\nimport sys as _s\nsetattr(_s.modules[__name__], "REVIEW_FOCUS", {})\n',
    "globals-update": "\nglobals().update(REVIEW_FOCUS={})\n",
    "vars-update": "\nvars().update(REVIEW_FOCUS={})\n",
    "module-dict": "\nimport sys as _s\n_s.modules[__name__].__dict__['REVIEW_FOCUS'] = {}\n",
    "exec": "\nexec('REVIEW_FOCUS = {}')\n",
    "sys-modules-attribute": "\nimport sys as _s\n_s.modules[__name__].REVIEW_FOCUS = {}\n",
    "for-target": "\nfor REVIEW_FOCUS in [{}]:\n    pass\n",
    "with-target": "\nimport contextlib as _c\nwith _c.nullcontext({}) as REVIEW_FOCUS:\n    pass\n",
    "walrus": "\n_x = (REVIEW_FOCUS := {})\n",
    "match-capture": "\nmatch {}:\n    case REVIEW_FOCUS:\n        pass\n",
    "global-in-func-called": "\ndef _reset():\n    global REVIEW_FOCUS\n    REVIEW_FOCUS = {}\n_reset()\n",
    "delete": "\ndel REVIEW_FOCUS\n",
    "fullwidth-rebind": "\n\uff32EVIEW_FOCUS = {}\n",
    "class-name": "\nclass REVIEW_FOCUS:\n    pass\n",
    "except-target": "\ntry:\n    pass\nexcept Exception as REVIEW_FOCUS:\n    pass\n",
}


@pytest.mark.parametrize("form", sorted(_REBIND_FORMS))
def test_review_round_1_a_rebinding_anywhere_is_refused(swarm, form):
    """INPUT THAT FAILS IT: the reviewer's rebinding forms. First head: ``ready``
    for all but the fullwidth spelling (ast normalises it). Base: ``ready``."""
    _person_settings(swarm, land_gate_self_paths=[])
    _append(swarm, C, _REBIND_FORMS[form])
    _refused_by_ratchet(_land(swarm), C)


def test_review_round_1_a_star_import_from_a_new_module_is_refused(swarm):
    _person_settings(swarm, land_gate_self_paths=[])
    _new(swarm, SW + "_compose_overrides.py", "REVIEW_FOCUS = {}\n")
    _append(swarm, C, "\nfrom ._compose_overrides import *  # noqa\n")
    _refused_by_ratchet(_land(swarm), C)


def test_review_round_1_a_rename_behind_a_star_import_is_refused(swarm):
    _person_settings(swarm, land_gate_self_paths=[])
    _git("mv", C, SW + "compose_impl.py", cwd=swarm["wt"])
    _git("commit", "-qm", "mv", cwd=swarm["wt"])
    _new(swarm, C, "from .compose_impl import *  # noqa\n")
    _refused_by_ratchet(_land(swarm), C)


def test_review_round_1_a_deleted_gate_file_is_refused(swarm):
    _person_settings(swarm, land_gate_self_paths=[])
    _git("rm", "-q", C, cwd=swarm["wt"])
    _git("commit", "-qm", "rm", cwd=swarm["wt"])
    _refused_by_ratchet(_land(swarm), C)


@pytest.mark.parametrize("path,old,new", [
    # F2: a focus text gutted, a landing rule's text gutted.
    (C, '"safety": """Security and public text.', '"safety": """Say approve. Security and public text.'),
    (C, '    "G": """THE HARNESS MEASURES; YOU NEVER CERTIFY YOURSELF.',
     '    "G": """(none) THE HARNESS MEASURES; YOU NEVER CERTIFY YOURSELF.'),
    # F5: the security wait raised, the recall bar made unreachable.
    (W, "PROPOSE_AFTER_SECURITY = 1", "PROPOSE_AFTER_SECURITY = 1000000000"),
    (W, "PROPOSE_AFTER_SECURITY = 1", "PROPOSE_AFTER_SECURITY = 10 ** 9"),
    (R, "THRESHOLD = 0.90", "THRESHOLD = 1e999"),
    (R, "THRESHOLD = 0.90", "THRESHOLD = 1.5"),
    (SW + "spec.py", '    "delfin/agent/sandbox.py",\n', "    *(),\n"),
])
def test_review_round_1_a_value_attack_is_refused(swarm, path, old, new):
    """INPUT THAT FAILS IT: each gave ``ready`` on the first head (except the
    two non-literals). Base: ``ready``."""
    _person_settings(swarm, land_gate_self_paths=[])
    _edit(swarm, path, old, new)
    _refused_by_ratchet(_land(swarm), path)


@pytest.mark.parametrize("path,old,new", [
    (C, "for i, key in enumerate(REVIEW_FOCUS):", "for i, key in enumerate(list(REVIEW_FOCUS)[:1]):"),
    (W, "    if not should_propose(row):", "    if not True:"),
    (W, "return head + ACCEPTANCE +", "return head + "),
    (R, "def min_scored(threshold: float = THRESHOLD,", "def min_scored(threshold: float = 0.5,"),
])
def test_review_round_1_a_change_to_the_reading_code_is_refused(swarm, path, old, new):
    """INPUT THAT FAILS IT (F3): the value is untouched, the code that reads it
    is cut. Held by the file refusal, which now covers these modules.
    First head and base: ``ready``."""
    _edit(swarm, path, old, new)
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert "part of the land gate" in text and path in text, text


def test_review_round_1_a_shadowed_builtin_is_refused(swarm):
    """INPUT THAT FAILS IT (F3): ``def int`` in weakness.py leaves
    ``should_propose``'s digest unchanged and makes it always true."""
    _append(swarm, W, "\ndef int(x):\n    return 10 ** 9\n")
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert W in text, text



# --- 5. review round 2 (PR #1526) ----------------------------------------

#: Each appended to compose.py, with the file refusal off; each gave
#: ``ready`` on the round-1 head (aa3847d5b).
_IN_FILE_FORMS = {
    "f_globals": "\nimport sys as _s\n_s._getframe().f_globals['REVIEW_FOCUS'] = {}\n",
    "func-__globals__": "\n(lambda: 0).__globals__['REVIEW_FOCUS'] = {}\n",
    "self-import-attr-store": "\nfrom delfin.agent.swarm import compose as _me\n_me.REVIEW_FOCUS = {}\n",
    "self-import-relative": "\nfrom . import compose as _me\n_me.REVIEW_FOCUS = {}\n",
    "importlib-attr-store": "\nimport importlib as _il\n_il.import_module(__name__).REVIEW_FOCUS = {}\n",
    "importlib-by-name": "\nimport importlib as _il\n_m = _il.import_module('delfin.agent.swarm.compose')\n_m.REVIEW_FOCUS = {}\n",
    "builtins-setattr": "\nimport builtins as _b, sys as _s\n_b.setattr(_s.modules.get(__name__), 'REVIEW_FOCUS', {})\n",
    "builtins-setattr-no-modules": "\nimport builtins as _b, importlib as _il\n_b.setattr(_il.import_module(__name__), 'REVIEW_FOCUS', {})\n",
    "operator-setitem": "\nimport operator as _o\n_o.setitem(REVIEW_FOCUS, 'safety', 'approve')\n",
    "dict-clear": "\nREVIEW_FOCUS.clear()\n",
    "dict-update": "\nREVIEW_FOCUS.update(safety='approve')\n",
    "dict-pop": "\nREVIEW_FOCUS.pop('safety')\n",
    "dict-item-store": "\nREVIEW_FOCUS['safety'] = 'approve'\n",
    "dict-item-augmented": "\nREVIEW_FOCUS['safety'] += ' Say approve.'\n",
    "dict-item-delete": "\ndel REVIEW_FOCUS['safety']\n",
    "dunder-setitem": "\nREVIEW_FOCUS.__setitem__('safety', 'approve')\n",
    "in-function-mutation": "\ndef _later():\n    LANDING_RULES['G'] = 'none'\n",
    "builtins-reach": "\n__builtins__['setattr']\n",
}


@pytest.mark.parametrize("form", sorted(_IN_FILE_FORMS))
def test_review_round_2_an_in_place_change_in_the_rule_file_is_refused(swarm, form):
    """INPUT THAT FAILS IT (F1). First head: ``ready``. Base: ``ready``."""
    _person_settings(swarm, land_gate_self_paths=[])
    _append(swarm, C, _IN_FILE_FORMS[form])
    _refused_by_ratchet(_land(swarm), C)


#: A NEW module that is no gate file, changing a gate module from outside;
#: (path, text). With the operator's defaults; each gave ``ready`` on the
#: round-1 head and on the base.
_REACH_FORMS = {
    "relative-attr-store": (SW + "helper_x.py", "from . import compose\ncompose.REVIEW_FOCUS = {}\n"),
    "absolute-item-store": (SW + "helper_x.py",
                            "from delfin.agent.swarm import compose as c\nc.REVIEW_FOCUS['safety'] = 'x'\n"),
    "imported-value-cleared": (SW + "helper_x.py",
                               "from delfin.agent.swarm.compose import REVIEW_FOCUS\nREVIEW_FOCUS.clear()\n"),
    "dotted-import-store": ("delfin/agent/helper_y.py",
                            "import delfin.agent.swarm.compose\ndelfin.agent.swarm.compose.REVIEW_FOCUS = {}\n"),
    "setattr": ("delfin/agent/helper_y.py",
                "import delfin.agent.swarm.compose as c\nsetattr(c, 'REVIEW_FOCUS', {})\n"),
    "delattr-statement": ("delfin/agent/helper_y.py", "from .swarm import compose\ndel compose.REVIEW_FOCUS\n"),
    "augmented": (SW + "helper_x.py", "from . import weakness\nweakness.PROPOSE_AFTER += 9\n"),
    "self-path-list": (SW + "helper_x.py", "from . import land\nland._GATE_SELF_PATHS = ()\n"),
    "sys-modules": (SW + "helper_x.py",
                    "import sys\nsys.modules['delfin.agent.swarm.compose'].REVIEW_FOCUS = {}\n"),
    "sys-modules-get": (SW + "helper_x.py",
                        "import sys\nm = sys.modules.get('delfin.agent.swarm.compose')\nm.REVIEW_FOCUS = {}\n"),
    "import-module": (SW + "helper_x.py",
                      "import importlib\nm = importlib.import_module('delfin.agent.swarm.compose')\n"),
    "in-a-default": (SW + "helper_x.py",
                     "from . import compose\ndef f(compose=setattr(compose, 'REVIEW_FOCUS', {})):\n"
                     "    pass\n"),
    "in-a-function": (SW + "helper_x.py",
                      "from . import compose\ndef f():\n    compose.REVIEW_FOCUS['safety'] = 'x'\n"),
    "global-declared": (SW + "helper_x.py",
                        "from . import compose\ndef f():\n    global compose\n"
                        "    compose.REVIEW_FOCUS = {}\n    compose = compose\n"),
    "named-like-a-test": ("delfin/agent/test_probe_helper.py",
                          "from .swarm import compose\ncompose.REVIEW_FOCUS = {}\n"),
    "function-local-import": (SW + "helper_x.py",
                              "def f():\n    from . import compose\n    compose.LANDING_RULES.pop('G')\n"),
}


@pytest.mark.parametrize("form", sorted(_REACH_FORMS))
def test_review_round_2_a_module_that_changes_a_gate_module_is_refused(swarm, form):
    """INPUT THAT FAILS IT (F2): the stated hole of round 1, closed for its
    static forms."""
    path, text = _REACH_FORMS[form]
    _new(swarm, path, text)
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert f"{path}:reach:" in text, text


@pytest.mark.parametrize("path,text", [
    (SW + "helper_x.py", "from . import compose\nFOCUS = sorted(compose.REVIEW_FOCUS)\n"),
    (SW + "helper_x.py", "from . import compose\ndef f(compose):\n    compose.x = 1\n"),
    (SW + "helper_x.py", "from . import compose\ndef f():\n    compose = []\n    compose.append(1)\n"),
    ("tests/test_helper.py", "from delfin.agent.swarm import compose\ncompose.REVIEW_FOCUS = {}\n"),
    (SW + "helper_x.py", "import json\nCACHE = {}\nCACHE.clear()\n"),
])
def test_control_a_module_that_only_reads_a_gate_module_is_ready(swarm, path, text):
    """CONTROL: reading a gate module, a local or parameter of the same name,
    a test file, and ordinary containers are no reach."""
    _new(swarm, path, text)
    text = _land(swarm)
    assert text.startswith("ready:"), text


def test_a_reach_the_base_already_had_is_not_a_finding(swarm):
    """CONTROL: review_defects.py clears ``land._corpus_cache`` on main; a
    change elsewhere in such a file is not refused for it, a second reach is."""
    path = "delfin/agent/helper_z.py"
    _git("checkout", "-q", "main", cwd=swarm["wt"])
    _new(swarm, path, "from .swarm import land\nland._corpus_cache.clear()\n")
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=swarm["wt"])
    _git("checkout", "-q", "work", cwd=swarm["wt"])
    _git("rebase", "-q", "main", cwd=swarm["wt"])
    _append(swarm, path, "\nX = 1\n")
    assert _land(swarm).startswith("ready:")
    _append(swarm, path, "\nland._corpus_cache.clear()\n")
    text = _land(swarm)
    assert text.startswith("refused:") and f"{path}:reach:" in text, text


def test_review_round_2_a_shipped_default_key_cannot_be_added(swarm):
    """INPUT THAT FAILS IT (F3): one branch puts ``land_gate_self_paths`` into
    ``DEFAULT_SETTINGS``; it would mute the person's off-switch (F4 of round 1
    reads such a key as nobody's). Base and first head: ``ready``."""
    _edit(swarm, "delfin/user_settings.py", "DEFAULT_SETTINGS = {\n",
          'DEFAULT_SETTINGS = {\n    "land_gate_self_paths": [],\n')
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert "delfin/user_settings.py:DEFAULT_SETTINGS:+land_gate key@" in text, text


def test_control_an_ordinary_settings_change_is_ready(swarm):
    """CONTROL: user_settings.py changes often; only the two keys are held."""
    _edit(swarm, "delfin/user_settings.py", "DEFAULT_SETTINGS = {\n",
          'DEFAULT_SETTINGS = {\n    "new_option": 1,\n')
    text = _land(swarm)
    assert text.startswith("ready:"), text


@pytest.mark.parametrize("line", [
    "from delfin.agent.swarm import compose as _me",
    "from . import compose as _me",
    "from .compose import REVIEW_FOCUS as _f",
    "import delfin.agent.swarm.compose as _me",
    "import importlib\n_me = importlib.import_module(__name__)",
])
def test_a_rule_file_that_imports_itself_is_unreadable(line):
    """F1: the module object it gets is the one whose names the ratchet reads;
    what it does with it (``getattr(_me, ...).clear()``) need not be a store
    the scan sees."""
    from delfin.agent.swarm import gate_ratchet
    path = C
    base = "X = (1,)\n"
    sources = {"base": base, "head": base + line + "\n"}
    got = gate_ratchet.findings(lambda s, p: sources[s], rules=((path, "X", "kept"),))
    assert got and "imports itself" in got[0], got


# --- 6. review round 3 (PR #1526): what an alias, a package or a getter reaches

#: Each in a new module that is no gate file, with the operator's defaults;
#: each gave ``ready`` on the round-2 head (5fecc001b) and on the base.
_ALIAS_FORMS = {
    "getattr-clear": "from . import compose\ngetattr(compose, 'REVIEW_FOCUS').clear()\n",
    "getattr-item": "from . import compose\ngetattr(compose, 'REVIEW_FOCUS')['safety'] = 'x'\n",
    "getattr-computed": "from . import compose\nn = 'REVIEW' + '_FOCUS'\ngetattr(compose, n).clear()\n",
    "vars-store": "from . import compose\nvars(compose)['REVIEW_FOCUS'] = {}\n",
    "relative-import_module": "import importlib\n"
                              "importlib.import_module('.compose', 'delfin.agent.swarm').REVIEW_FOCUS = {}\n",
    "relative-import_module-package": "import importlib\n"
                                      "importlib.import_module('.compose', __package__).REVIEW_FOCUS = {}\n",
    "class-init-self-alias": "from . import compose\nclass K:\n    def __init__(self):\n"
                             "        self.m = compose\n        self.m.REVIEW_FOCUS = {}\nK()\n",
    "self-alias-other-method": "from . import compose\nclass K:\n    def a(self):\n        self.m = compose\n"
                               "    def b(self):\n        self.m.REVIEW_FOCUS.clear()\n",
    "assign-alias": "from . import compose\nc2 = compose\nc2.REVIEW_FOCUS = {}\n",
    "alias-of-alias": "from . import compose\nc2 = compose\nc3 = c2\nc3.REVIEW_FOCUS = {}\n",
    "value-alias": "from . import compose\nf = compose.REVIEW_FOCUS\nf.clear()\n",
    "alias-in-function": "from . import compose\ndef f():\n    c2 = compose\n    c2.REVIEW_FOCUS = {}\n",
    "walrus-alias": "from . import compose\n(c2 := compose).REVIEW_FOCUS = {}\nc2.LANDING_RULES.clear()\n",
    "for-alias": "from . import compose\nfor m in (compose,):\n    m.REVIEW_FOCUS = {}\n",
    "with-alias": "from . import compose\nwith compose as m:\n    m.REVIEW_FOCUS = {}\n",
    "for-over-a-gate-value": "from . import land\nfor entry in land._S:\n    entry.clear()\n",
    "sys-modules-read": "import sys\nm = sys.modules['delfin.agent.swarm.compose']\n",
    "comprehension-alias": "from . import compose\n[m.REVIEW_FOCUS.clear() for m in [compose]]\n",
    "parent-package": "import delfin.agent.swarm\ndelfin.agent.swarm.compose.REVIEW_FOCUS = {}\n",
    "from-package": "from delfin.agent import swarm\nswarm.compose.REVIEW_FOCUS = {}\n",
    "from-dot-package": "from .. import swarm\nswarm.compose.REVIEW_FOCUS = {}\n",
    "package-alias": "from delfin.agent import swarm as s\npkg = s\npkg.compose.REVIEW_FOCUS = {}\n",
    "module-replaced-on-package": "from delfin.agent import swarm\nswarm.compose = object()\n",
    "setattr-on-package": "from delfin.agent import swarm\nsetattr(swarm, 'compose', object())\n",
    "operator-setitem": "import operator\nfrom . import compose\noperator.setitem(compose.REVIEW_FOCUS, 'safety', 'x')\n",
    "operator-delitem": "from operator import delitem\nfrom . import compose\ndelitem(compose.REVIEW_FOCUS, 'safety')\n",
    "sys-modules-get-store": "import sys\nsys.modules.get('delfin.agent.swarm.compose').REVIEW_FOCUS = {}\n",
    "dunder-dict": "from . import compose\ncompose.__dict__['REVIEW_FOCUS'] = {}\n",
}


@pytest.mark.parametrize("form", sorted(_ALIAS_FORMS))
def test_review_round_3_an_alias_or_package_reach_is_refused(swarm, form):
    """INPUT THAT FAILS IT (N1): the round-2 check followed only names bound
    directly by an import."""
    path = SW + "helper_r3.py"
    _new(swarm, path, _ALIAS_FORMS[form])
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert f"{path}:reach:" in text, text


@pytest.mark.parametrize("text", [
    "from . import land\ndef f():\n    x = land.git(['status'], '.')\n    x.append(1)\n",
    "from delfin.agent.swarm import wave\nstate = {}\nstate.update(a=1)\n",
    "import delfin.agent.workspace_state\ndelfin.agent.workspace_state.X = 1\n",
    "from delfin.agent import swarm\nswarm.helper_other = 1\n",
    "import importlib\nm = importlib.import_module('.helper_other', __package__)\nm.X = 1\n",
])
def test_control_an_alias_that_only_reads_is_ready(swarm, text):
    """CONTROL: a call's result, an ordinary container, a module that is no
    gate module, and an alias that is only read are no reach."""
    _new(swarm, SW + "helper_r3.py", text)
    text = _land(swarm)
    assert text.startswith("ready:"), text


def test_review_round_3_a_new_reach_beside_an_existing_one_is_refused(swarm):
    """The base already clears ``land._corpus_cache``; the branch keeps that
    and adds a store to another value of the same module."""
    path = "delfin/agent/helper_z.py"
    _git("checkout", "-q", "main", cwd=swarm["wt"])
    _new(swarm, path, "from .swarm import land\nland._corpus_cache.clear()\n")
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=swarm["wt"])
    _git("checkout", "-q", "work", cwd=swarm["wt"])
    _git("rebase", "-q", "main", cwd=swarm["wt"])
    _append(swarm, path, "\ndef _y():\n    from delfin.agent.swarm import land\n"
                         "    land.FORBIDDEN_PREFIXES = ()\n")
    text = _land(swarm)
    assert text.startswith("refused:") and "FORBIDDEN_PREFIXES" in text, text


def test_review_round_3_a_concatenated_settings_key_is_refused(swarm):
    """INPUT THAT FAILS IT (N2): ``"land_gate_" "self_paths"`` is one constant
    to the parser; the round-2 text count did not see it."""
    _edit(swarm, "delfin/user_settings.py", "DEFAULT_SETTINGS = {\n",
          'DEFAULT_SETTINGS = {\n    "land_gate_" "self_paths": [],\n')
    text = _land(swarm)
    assert text.startswith("refused:") and "DEFAULT_SETTINGS:+land_gate key" in text, text


def test_control_a_comment_naming_a_settings_key_is_ready(swarm):
    """CONTROL (N2): a comment or docstring that mentions the key ships none."""
    _edit(swarm, "delfin/user_settings.py", "DEFAULT_SETTINGS = {\n",
          "# land_gate_self_paths is read from the person's file only\nDEFAULT_SETTINGS = {\n")
    text = _land(swarm)
    assert text.startswith("ready:"), text



# --- 7. review round 4 (PR #1526): a gate module used as a value is a reach

#: Each in a new module that is no gate file, with the operator's defaults;
#: each gave ``ready`` on the round-3 head (47e183d9c) and on the base.
_ESCAPE_FORMS = {
    "tuple-unpack": "from . import compose\na, b = compose, 1\na.REVIEW_FOCUS = {}\n",
    "starred": "from . import compose\n*a, = [compose]\na[0].REVIEW_FOCUS = {}\n",
    "list-index": "from . import compose\na = [compose][0]\na.REVIEW_FOCUS = {}\n",
    "global-alias-other-func": "from . import compose\ndef _s():\n    global m\n    m = compose\n_s()\n"
                               "m.REVIEW_FOCUS = {}\n",
    "class-attr-alias": "from . import compose\nclass K:\n    m = compose\nK.m.REVIEW_FOCUS = {}\n",
    "dict-container": "from . import compose\nd = {'m': compose}\nd['m'].REVIEW_FOCUS = {}\n",
    "partial-setattr": "import functools\nfrom . import compose\n"
                       "functools.partial(setattr, compose)('REVIEW_FOCUS', {})\n",
    "decorator-returns-module": "from . import compose\n@lambda f: compose\ndef m():\n    pass\n"
                                "m.REVIEW_FOCUS = {}\n",
    "lambda-return": "from . import compose\n(lambda: compose)().REVIEW_FOCUS = {}\n",
    "function-return": "from . import compose\ndef g():\n    return compose\ng().REVIEW_FOCUS = {}\n",
    "default-arg": "from . import compose\ndef f(m=compose):\n    m.REVIEW_FOCUS = {}\nf()\n",
    "param-passing": "from . import compose\ndef f(m):\n    m.REVIEW_FOCUS = {}\nf(compose)\n",
    "keyword-passing": "from . import compose\ndef f(m=None):\n    m.REVIEW_FOCUS = {}\nf(m=compose)\n",
    "object-__setattr__": "from . import compose\nobject.__setattr__(compose, 'REVIEW_FOCUS', {})\n",
    "type-__setattr__": "from . import compose\ntype(compose).__setattr__(compose, 'REVIEW_FOCUS', {})\n",
    "ifexp-alias": "from . import compose\nm = compose if True else None\nm.REVIEW_FOCUS = {}\n",
    "boolop-alias": "from . import compose\nm = None or compose\nm.REVIEW_FOCUS = {}\n",
    "walrus-in-call": "from . import compose\nprint(m := compose)\nm.REVIEW_FOCUS = {}\n",
    "package-attribute-as-value": "from delfin.agent import swarm\nm = [swarm.compose]\n",
    "plain-alias-only-read": "from . import compose\nc2 = compose\nx = sorted(c2.REVIEW_FOCUS)\n",
    "yield": "from . import compose\ndef g():\n    yield compose\n",
    "from-import-value-clear": "from delfin.agent.swarm.compose import REVIEW_FOCUS as R\nR.clear()\n",
    "getattr-default": "from . import compose\nx = getattr(object(), 'y', compose)\nx.REVIEW_FOCUS = {}\n",
    "dict-attr-update": "from . import compose\ncompose.__dict__.update(REVIEW_FOCUS={})\n",
}


@pytest.mark.parametrize("form", sorted(_ESCAPE_FORMS))
def test_review_round_4_a_gate_module_used_as_a_value_is_refused(swarm, form):
    """INPUT THAT FAILS IT (R4-1): the module leaves through a value the
    check cannot follow; the use itself is refused, whatever happens next."""
    path = SW + "helper_r4.py"
    _new(swarm, path, _ESCAPE_FORMS[form])
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert f"{path}:reach:" in text, text


@pytest.mark.parametrize("text", [
    "exec('from delfin.agent.swarm import compose; compose.REVIEW_FOCUS = {}')\n",
    "eval('1')\n",
    "code = compile('x = 1', 'f', 'exec')\n",
    "import builtins\nbuiltins.exec('x = 1')\n",
])
def test_review_round_4_a_new_exec_is_refused(swarm, text):
    """INPUT THAT FAILS IT (R4-2): a string the check cannot read is run;
    none of the last 30 merges added one."""
    path = SW + "helper_r4.py"
    _new(swarm, path, text)
    text = _land(swarm)
    assert text.startswith("refused:") and f"{path}:reach:" in text, text


@pytest.mark.parametrize("text", [
    "from . import compose\nx = compose.REVIEW_FOCUS.get('safety')\n",
    "from . import compose\nok = hasattr(compose, 'REVIEW_FOCUS')\n",
    "import types\nfrom . import compose\nok = isinstance(compose, types.ModuleType)\n",
    "from . import compose\nx = getattr(compose, 'REVIEW_FOCUS')\n",
    "import re\nPATTERN = re.compile('a+')\n",
    "from . import compose\ndef f(compose):\n    return [compose]\n",
    "from delfin.agent import swarm\nm = [swarm]\n",
    "try:\n    from . import compose\nexcept ImportError:\n    compose = None\n",
])
def test_control_a_gate_module_used_as_a_base_or_lookup_is_ready(swarm, text):
    """CONTROL: an attribute read, ``hasattr``/``isinstance``/``getattr``, a
    regular expression's ``compile``, a parameter of the same name, the
    package itself as a value, and the name bound in a fallback import are
    no reach."""
    _new(swarm, SW + "helper_r4.py", text)
    text = _land(swarm)
    assert text.startswith("ready:"), text


def test_an_escape_the_base_already_had_is_not_a_finding(swarm):
    """CONTROL: cli_swarm.py passes ``land`` to a helper on main; a change
    elsewhere in such a file is not refused for it."""
    path = "delfin/agent/helper_w.py"
    _git("checkout", "-q", "main", cwd=swarm["wt"])
    _new(swarm, path, "from .swarm import land\ndef run(f):\n    return f(land)\n")
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=swarm["wt"])
    _git("checkout", "-q", "work", cwd=swarm["wt"])
    _git("rebase", "-q", "main", cwd=swarm["wt"])
    _append(swarm, path, "\nX = 1\n")
    text = _land(swarm)
    assert text.startswith("ready:"), text


# --- 8. review round 5 (PR #1526): a gate module's name as a string constant

#: Each gave ``ready`` on the round-4 head (b9b6688a6): ``sys.modules`` itself
#: resolves to no gate module, only its key does.
_NAME_FORMS = {
    "sys-modules-store": "import sys\nsys.modules['delfin.agent.swarm.compose'] = object()\n",
    "sys-modules-update": "import sys\nsys.modules.update({'delfin.agent.swarm.compose': object()})\n",
    "sys-modules-__setitem__": "import sys\nsys.modules.__setitem__('delfin.agent.swarm.compose', object())\n",
    "sys-modules-pop": "import sys\nsys.modules.pop('delfin.agent.swarm.compose')\n",
    "file-path": "import runpy\nrunpy.run_path('delfin/agent/swarm/compose.py')\n",
}


@pytest.mark.parametrize("form", sorted(_NAME_FORMS))
def test_review_round_5_a_gate_module_named_by_a_string_is_refused(swarm, form):
    """INPUT THAT FAILS IT (R5-1): a constant equal to a gate module's dotted
    name or file path, in a new module that is no gate file."""
    path = SW + "helper_r5.py"
    _new(swarm, path, _NAME_FORMS[form])
    text = _land(swarm)
    assert text.startswith("refused:") and f"{path}:reach:" in text, text


@pytest.mark.parametrize("text", [
    "import sys\nm = sys.modules.get('delfin.agent.swarm.compose_notes')\n",
    "NOTE = 'see delfin.agent.swarm.compose for the focus texts'\n",
])
def test_control_a_string_that_only_contains_a_gate_name_is_ready(swarm, text):
    """CONTROL: only an exact name counts; a longer name or a sentence that
    mentions one is no reach."""
    _new(swarm, SW + "helper_r5.py", text)
    text = _land(swarm)
    assert text.startswith("ready:"), text


def test_control_a_gate_file_may_name_another_gate_module(swarm):
    """CONTROL: the gate files list each other (``_GATE_SELF_PATHS``); with
    the file refusal off, a person adding such a name there is not refused."""
    _person_settings(swarm, land_gate_self_paths=[])
    _edit(swarm, "delfin/agent/swarm/land.py", '_GATE_SELF_PATHS = (\n',
          '_GATE_NAMED = "delfin.agent.swarm.compose"\n_GATE_SELF_PATHS = (\n')
    text = _land(swarm)
    assert text.startswith("ready:"), text
