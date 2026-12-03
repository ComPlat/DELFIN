"""A person's automation becomes a PR-ready repo package — or is refused.

The tool is ``skill_share`` with the action ``publish``; these tests go
through the document executor's ``execute`` with real permissions, the
same border the model's call arrives at (the module behind it is not
called directly). Publish differs from export in what it is FOR: export
sends a bundle to another person's proposal store, publish builds the
files a human places in the DELFIN repo — the skill, a generated test
that drives the real loader, and a manifest carrying the SPDX licence
and a declaration of what the automation writes.

What must hold at this border between one machine and the public repo:

* a clean automation publishes: three named files, the licence line,
  the writes declaration, nothing else;
* everything export refuses (a home path, user@host) publish refuses
  too, and it additionally refuses what only the REPO rules refuse --
  a site node name, an institutional mail, a colleague's name -- the
  rules ``tests/test_no_personal_data_is_committed.py`` enforces over
  the tracked tree. On the base these rules existed only there, so a
  skill naming a node exported cleanly and died days later in review;
* nothing half-written: a refusal leaves the target folder as found;
* an undeclared or unknown writes: value is refused -- silence about
  what an automation writes is not auditable.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.agent import skills
from delfin.agent.api_client import (KitToolPermissions, _doc_executor)

CLEAN = ("---\nname: pick-functional\ndescription: Pick a functional "
         "for closed-shell organics\nwrites: none\n---\n"
         "# Pick a functional\n\nUse B3LYP/def2-TZVP and report in "
         "kcal/mol.\n")


@pytest.fixture
def box(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr(Path, "home", lambda: home)
    ws = tmp_path / "ws"
    ws.mkdir()

    def perms(mode="acceptEdits"):
        p = KitToolPermissions(workspace=str(ws), mode=mode,
                               task_session_id="sid-a2")
        p.confirm_callback = lambda *a, **k: False
        return p

    def skill(name, text):
        d = home / ".delfin" / "skills" / name
        d.mkdir(parents=True)
        (d / "SKILL.md").write_text(text, encoding="utf-8")

    def call(args, mode="acceptEdits"):
        return str(_doc_executor.execute("skill_share", args, perms(mode)))

    return home, ws, skill, call


def _json(result: str) -> dict:
    return json.loads(result[result.index("{"):result.rindex("}") + 1])


def _publish(call, name="pick-functional", target="."):
    return call({"action": "publish", "name": name, "target_dir": target})


# -- the route exists and produces the package -----------------------------

def test_publish_builds_the_three_package_files(box):
    _, ws, skill, call = box
    skill("pick-functional", CLEAN)
    out = _json(_publish(call))
    assert out.get("status") == "ok", out
    assert (ws / "skills" / "pick-functional" / "SKILL.md").is_file()
    assert (ws / "tests" /
            "test_shared_skill_pick_functional_loads.py").is_file()
    manifest = json.loads(
        (ws / "PACKAGE.json").read_text(encoding="utf-8"))
    assert manifest["spdx_license"] == "LGPL-3.0-or-later"
    assert manifest["writes"] == "none"
    assert manifest["sha256"], "the package must be hash-anchored"
    # Nothing else landed: no second registry, no stray install.
    written = {p.relative_to(ws).as_posix() for p in ws.rglob("*")
               if p.is_file()}
    assert written == {"skills/pick-functional/SKILL.md",
                       "tests/test_shared_skill_pick_functional_loads.py",
                       "PACKAGE.json"}


def test_the_published_skill_file_loads_through_the_real_loader(box):
    _, ws, skill, call = box
    skill("pick-functional", CLEAN)
    assert _json(_publish(call)).get("status") == "ok"
    sk = skills._load_one(ws / "skills" / "pick-functional" / "SKILL.md")
    assert sk is not None, "the loader rejected its own package"
    assert sk.name == "pick-functional"
    assert sk.description.startswith("Pick a functional")


def test_publish_in_plan_mode_is_rejected_and_writes_nothing(box):
    _, ws, skill, call = box
    skill("pick-functional", CLEAN)
    out = call({"action": "publish", "name": "pick-functional",
                "target_dir": "staging"}, mode="plan")
    assert "plan mode" in out
    assert not (ws / "staging").exists()
    assert not (ws / "skills").exists()


# -- the repo rules refuse what export lets through ------------------------

def test_a_home_path_is_refused_by_publish_as_by_export(box):
    """Control on both sides: export already refused this."""
    _, ws, skill, call = box
    # Spelled like the scanner's own fixture (its line 105): the runtime
    # string is a real absolute home path -- which both actions must
    # refuse -- while no single line of this file spells a named home
    # path, the rule this package ships applies to its own tests too.
    body = CLEAN + "\nResults are under /home/" + "alice/calcs.\n"
    skill("pick-functional", body)
    assert "blocked" in call({"action": "export", "name": "pick-functional",
                              "target_dir": "shared"})
    assert "blocked" in _publish(call)
    assert not (ws / "skills").exists()


@pytest.mark.parametrize("fragment, why", [
    ("uc3" + "n024", "node"),
    ("141.52" + ".0.1", "site_ip"),
])
def test_the_repo_public_data_rules_refuse_a_publish_export_allows(
        box, fragment, why):
    """The new catch. These texts carry no path, no user@host, no command:

    on the base they exported cleanly and only died in the repo's CI
    scan. Publish runs that scan at the border, so the person hears it
    now. The export half of each assertion holds on the base too. (An
    institutional mail is NOT one of these cases: its user@host shape
    the export scrub already refused, so it would measure nothing.)
    """
    _, ws, skill, call = box
    body = CLEAN + f"\nThe runs were checked on cluster host {fragment}.\n"
    skill("pick-functional", body)
    export = call({"action": "export", "name": "pick-functional",
                   "target_dir": "shared"})
    assert '"status": "ok"' in export, (
        f"export was already refusing {why}; this case measures nothing")
    out = _json(_publish(call))
    assert "error" in out, out
    assert "personal or site data" in out["error"]
    assert why in out["error"]
    assert not (ws / "skills").exists(), "refused, yet something was written"


# -- the writes declaration ------------------------------------------------

def test_an_eln_write_declaration_is_carried_not_granted(box):
    _, ws, skill, call = box
    body = CLEAN.replace("writes: none", "writes: eln-write")
    skill("pick-functional", body)
    out = _json(_publish(call))
    assert out.get("status") == "ok", out
    assert out["writes"] == "eln-write"
    manifest = json.loads(
        (ws / "PACKAGE.json").read_text(encoding="utf-8"))
    assert manifest["writes"] == "eln-write"
    assert "exact-request approval" in manifest["note"], (
        "the package must state that ELN writes keep their approval gate")


def test_an_unknown_writes_declaration_is_refused(box):
    _, ws, skill, call = box
    body = CLEAN.replace("writes: none", "writes: everything")
    skill("pick-functional", body)
    out = _publish(call)
    assert "writes" in out and "error" in out
    assert not (ws / "skills").exists()


def test_a_skill_that_is_not_accepted_cannot_publish(box):
    _, ws, _, call = box
    assert "not an accepted skill" in _publish(call)
    assert not (ws / "skills").exists()
