"""The ELN procedures ship as skills, the specialist reaches them, and
following one answers against the fake server.

Measured defect: DELFIN shipped 67 packaged skills and none for the ELN,
so the chemotion-eln specialist improvised every procedure from its
prompt alone. A procedure that is improvised differs run to run -- which
collection to resolve first, whether the approval command is quoted
verbatim, whether a structure from a scheme picture is checked before it
is drafted. Procedures that repeat belong in the skill catalogue, where
the agent loads them by name.

Three seams, each driven through the path a real session takes (wave rule
2 -- never the helper):

* the SKILL TOOL: ``_DocToolExecutor().execute("skill", {"name": ...})``,
  the same dispatch the model's tool call reaches (api_client
  ``_execute_skill``). Red on the base for its reason: the executor
  answers ``skill '...' not found`` there because the files do not exist;
  a shipped control skill (``cite-sources``) resolves on both sides, so a
  failure of the machinery itself cannot masquerade as this test.
* the SPECIALIST PRESET: the registry the framework builds (``SUBAGENT_
  PRESETS``) must give the chemotion-eln role ``skill`` in the tool list
  that ``_narrow_allowed_tools`` intersects into its child permissions --
  not a sentence in its prompt, the list the executor gate reads. The
  pointer into the prompt is asserted too, because a grant the specialist
  is never told to use is a key without a door.
* the PROCEDURE IS FOLLOWED: the find-elements steps executed in order
  through ``eln_tools.execute`` against ``tests/_eln_fake`` (the fake
  server rides the documented ``_transport`` hook of the real entry
  point, so this is the product's dispatch, not a re-implementation);
  and the create-sample procedure ends where the product ends: a
  ``needs_approval`` refusal carrying the person's approve command.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from _eln_fake import FAKE_URL, FakeELN

REPO = Path(__file__).resolve().parents[1]
SKILLS = REPO / "delfin" / "agent" / "pack" / "skills"
PRESET = (REPO / "delfin" / "agent" / "pack" / "agents"
          / "chemotion-eln_subagent.md")

#: The five procedures, spelled once. The pack must carry exactly these;
#: a sixth is another package's business, a missing one is this test red.
ELN_SKILLS = (
    "eln-create-sample",
    "eln-attach-analysis",
    "eln-take-over-scheme",
    "eln-move-elements",
    "eln-find-elements",
    "eln-everyday-work",
    "eln-linked-entries",
    "eln-other-elements",
)

#: Every name the specialist may call (delfin.lab.eln_tools.TOOL_NAMES).
ELN_TOOLS = frozenset({"eln_find", "eln_read", "eln_pending", "eln_draft",
                       "eln_approve", "eln_attach", "eln_change",
                       "eln_send", "eln_search", "eln_files",
                       "eln_download"})


# ---------------------------------------------------------------------------
# Seam 1: the skills ship and the skill tool resolves them
# ---------------------------------------------------------------------------

def test_each_eln_skill_ships_with_the_pack_front_matter():
    for name in ELN_SKILLS:
        path = SKILLS / f"{name}.md"
        assert path.is_file(), f"{name}.md is not in the pack"
        text = path.read_text(encoding="utf-8")
        assert text.startswith("---"), f"{name}.md opens without front matter"
        head = text.split("---", 2)[1]
        assert f"name: {name}" in head, f"{name}.md names itself differently"
        assert "description:" in head
        # 'domains' is what every packaged skill must declare
        # (test_skills_match_the_workspace) and what pre_pr_check blocks
        # without. A declared domain must be one a session can BE: the
        # domain router (skill_pointers) added chemistry as a refinement
        # of code, and a skill declared chemistry is offered in both the
        # chemistry and the plain code session -- so the label hides
        # nothing. What must hold is reachability in the code session,
        # not the old single-half label.
        assert "domains: chemistry" in head, (
            f"{name}.md must declare a domain a session can be in; the "
            "ELN playbooks are chemistry work (a Chemotion ELN drive) and "
            "stay offered in the plain code session via skill_pointers.")


def test_each_eln_skill_names_its_tools_and_its_approval():
    """A procedure is only reproducible if it names the exact calls."""
    for name in ELN_SKILLS:
        body = (SKILLS / f"{name}.md").read_text(encoding="utf-8")
        named = {t for t in ELN_TOOLS if t in body}
        assert named, f"{name}.md names no eln_* tool call"
        if name in ("eln-create-sample", "eln-attach-analysis",
                    "eln-take-over-scheme", "eln-move-elements",
                    "eln-everyday-work", "eln-other-elements"):
            # A writing procedure must carry the person's command
            # verbatim -- it is the refusal's own text, not prose.
            assert "delfin-agent eln approve" in body, (
                f"{name}.md performs a write but never names the approval")
    # The find procedure's distinguishing facts, from delfin/lab/eln_tools:
    find = (SKILLS / "eln-find-elements.md").read_text(encoding="utf-8")
    for fact in ("eln_find", "collection", "population", "has_analysis"):
        assert fact in find, f"eln-find-elements.md never mentions {fact}"
    # Moving has a tool; sharing has no route, and the skill must say so
    # instead of improvising one.
    move = (SKILLS / "eln-move-elements.md").read_text(encoding="utf-8")
    assert "move_to_collection" in move
    assert "no route" in move.lower(), (
        "eln-move-elements.md must state that sharing has no route")


def test_the_skill_tool_loads_an_eln_skill_by_name():
    """The model's route: the skill tool dispatch, not the loader helper.

    On origin/main this is red for its reason -- the executor's own
    answer there is "skill 'eln-find-elements' not found" (the file does
    not exist yet), NOT a missing import. The control case below passes
    on both sides, so the difference measured is the skill, not the tool.
    """
    from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

    perms = KitToolPermissions(workspace=REPO, mode="default")
    out = json.loads(_DocToolExecutor().execute(
        "skill", {"name": "eln-find-elements"}, permissions=perms))
    assert out.get("status") == "ok", (
        f"the skill tool refused the packaged ELN skill: {out}")
    assert "eln_find" in out["content"]
    # The slash spelling a person actually types ('/name' per the tool's
    # own description) reaches the same body.
    out2 = json.loads(_DocToolExecutor().execute(
        "skill", {"name": "/eln-create-sample"}, permissions=perms))
    assert out2.get("status") == "ok", out2
    assert "delfin-agent eln approve" in out2["content"]


def test_the_skill_tool_control_shipped_skill_resolves_on_both_sides():
    """A case that passes on main and on the branch: the machinery."""
    from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

    perms = KitToolPermissions(workspace=REPO, mode="default")
    out = json.loads(_DocToolExecutor().execute(
        "skill", {"name": "cite-sources"}, permissions=perms))
    assert out.get("status") == "ok", (
        f"a shipped control skill fails -- the test would then measure "
        f"the machinery, not the ELN skills: {out}")


def test_a_person_types_the_slash_and_the_skill_resolves():
    """/name is the person's entry: the same discovery the REPL expands."""
    from delfin.agent.skills import get_skill

    for name in ELN_SKILLS:
        sk = get_skill(name, REPO)
        assert sk is not None, f"/{name} finds no skill"
        assert sk.source.parent == SKILLS, (
            f"{name} resolves outside the shipped pack")
        assert sk.applies_to("code"), (
            f"{name} would not be offered in a coding session")


# ---------------------------------------------------------------------------
# Seam 2: the specialist has the door and is told to use it
# ---------------------------------------------------------------------------

def test_the_specialist_preset_grants_the_skill_tool():
    """The registry the framework builds, not the file re-parsed."""
    from delfin.agent.subagents import SUBAGENT_PRESETS

    preset = SUBAGENT_PRESETS["chemotion-eln"]
    assert "skill" in preset.tools, (
        "the ELN specialist cannot load a procedure: 'skill' is not in "
        f"its granted tool list ({sorted(preset.tools)})")
    # Control that passes on both sides: its real working tools are there
    # (a preset with an empty list would make this assertion vacuous).
    assert ELN_TOOLS <= set(preset.tools)
    # The pointer, in the prompt the child actually receives.
    assert re.search(r"eln-[a-z-]+", preset.system_prompt), (
        "the specialist's prompt never points at an eln-* skill -- the "
        "grant would sit unused")


def test_the_grant_survives_the_permission_derivation():
    """_narrow_allowed_tools is the list the executor gate reads.

    If 'skill' were refused by the derivation (not a known catalogue
    name, or narrower than the parent), the preset line would be a
    declared field with no product caller -- refused by wave rule 7.
    """
    from types import SimpleNamespace

    from delfin.agent.subagents import (
        SUBAGENT_PRESETS, _narrow_allowed_tools)

    preset = SUBAGENT_PRESETS["chemotion-eln"]
    parent = SimpleNamespace(
        session_allowed_tools=frozenset(preset.tools) | {"skill"},
        session_denied_tools=frozenset())
    kept = _narrow_allowed_tools(parent, preset.tools)
    assert kept is not None and "skill" in kept, (
        "the executor would refuse the child's skill call even though "
        "the preset lists it")


# ---------------------------------------------------------------------------
# Seam 3: following the procedure answers against the fake server
# ---------------------------------------------------------------------------

@pytest.fixture
def eln(tmp_path, monkeypatch):
    """A scratch HOME, lab dir, person and credential store (mirrors
    tests/test_eln_client_reads_and_approved_writes.py)."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.setenv("DELFIN_ELN_URL", FAKE_URL)
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    from delfin.agent import credentials
    assert credentials._DEFAULT_PATH.parent == tmp_path
    credentials.set_credential("CHEMOTION_API_TOKEN", "chemtoken_secret_XYZ",
                               store="file")
    # A create is SENT only once a capture of its shape exists
    # (delfin.lab.eln_probe), so the precondition is established the way an
    # operator establishes it: by probing the instance once.
    from _eln_fake import seed_captures
    monkeypatch.setenv("DELFIN_ELN_CAPTURE",
                       seed_captures(tmp_path / "captures"))
    return tmp_path


def test_following_find_elements_answers_through_the_product(eln):
    """The eln-find-elements procedure, step by step, executed."""
    from delfin.lab import eln_tools

    fake = FakeELN()
    # Step 1 of the skill: resolve the collection through the search, do
    # not guess its id. Step 2: report the population the tool states.
    out = json.loads(eln_tools.execute(
        "eln_find",
        {"element": "samples", "collection": "Synthesis 2026",
         "in_full": True, "_transport": fake.send}))
    assert "error" not in out, out
    assert out["collection"]["label"] == "Synthesis 2026"
    # FakeELN: five samples, one of them in the other collection.
    assert out["count"] == 4, out["rows"]
    assert "population" in out and "Synthesis 2026" in out["population"]
    # Step 3: the rows the chemist asked about carry has_analysis false.
    without = [r for r in out["rows"] if r.get("has_analysis") is False]
    assert len(without) == 2, [
        (r.get("name"), r.get("has_analysis")) for r in out["rows"]]
    # Step 4: read one of them by an id that came from THIS search.
    one = json.loads(eln_tools.execute(
        "eln_read", {"element": "samples", "id": without[0]["id"],
                     "_transport": fake.send}))
    assert "error" not in one, one


def test_following_create_sample_ends_at_the_persons_approval(eln):
    """The eln-create-sample procedure: draft, refusal, the exact command.

    The skill's last step is quoting the product's own approve command;
    this asserts the product actually returns it in that form -- so the
    skill cannot promise a command that does not exist.
    """
    from types import SimpleNamespace

    from delfin.lab import eln_tools

    fake = FakeELN()
    perms = SimpleNamespace(mode="default", task_session_id="s-test")
    out = json.loads(eln_tools.execute(
        "eln_draft",
        {"element": "sample",
         "fields": {"name": "S-900", "collection_id": 3},
         "_transport": fake.send},
        perms))
    assert out["code"] == "needs_approval", out
    rid = out["request_id"]
    assert out["approve_with"] == f"delfin-agent eln approve {rid}"
    # Nothing was written until a person approves: the fake recorded the
    # filing, not a created sample.
    assert not [s for s in fake.samples if s["name"] == "S-900"]
