"""Control for the domain router: what must hold on base AND on the branch.

The proof file ``test_a_skill_is_offered_in_the_domain_it_serves.py`` is
red on the base commit and green on this branch. A test that changes state
between the two commits could pass on the branch for the wrong reason, so
this file pins the things the change must NOT alter:

  * every skill is still reachable by its exact name -- the user's own
    entry point (``/<name>`` in the REPL, ``get_skill`` without a domain)
    never learned about domains and must keep working;
  * a skill with no ``domains:`` key is offered everywhere, so a user's
    own playbook does not need to know the vocabulary;
  * the engine's executive reach for the office half is unchanged: the
    partition is about ADVERTISING, and a session that could run a skill
    before can still run it.

This file passes on both commits. It is here so that a green proof file
next to a broken user path cannot be read as done.
"""
from __future__ import annotations

import pathlib

from delfin.agent import skills as S


def _pack() -> pathlib.Path:
    return pathlib.Path(S.__file__).resolve().parent / "pack" / "skills"


# ---------------------------------------------------------------------------
# The person's own entry point: a name is a name
# ---------------------------------------------------------------------------

def test_every_skill_still_resolves_by_its_exact_name():
    """``/<name>`` and ``get_skill(name)`` never learned about domains."""
    for sk in S.discover_skills(None):
        got = S.get_skill(sk.name, None)
        assert got is not None, f"{sk.name} stopped resolving by name"
        assert got.name == sk.name


def test_a_name_from_the_pack_is_reachable_without_a_domain():
    """The office playbooks especially: a name is still a name."""
    for name in ("casscf-setup", "reconcile-tables", "fill-form", "code-mode"):
        assert S.get_skill(name, None) is not None, name


# ---------------------------------------------------------------------------
# An undeclared skill is universal -- a user's own playbook keeps working
# ---------------------------------------------------------------------------

def test_a_skill_with_no_domain_is_offered_everywhere(
        tmp_path, workspace_skills_trusted):
    """A user's playbook must not have to know the vocabulary.

    Uses the repository's own trust fixture: a workspace skill is read only
    after the user trusted that directory (``test_a_repository_skill_needs_
    trust`` pins that gate, and this control is not the place to re-test it).
    """
    ws = tmp_path / "ws"
    (ws / ".delfin" / "skills").mkdir(parents=True)
    (ws / ".delfin" / "skills" / "my-own.md").write_text(
        "---\nname: my-own\ndescription: A playbook of my own\n---\n"
        "# My own\n> Do the thing.\n", encoding="utf-8")
    got = S.get_skill("my-own", ws)
    assert got is not None
    assert got.domains == ()
    # Undeclared means universal. The four names are spelled out rather than
    # read from S.SESSION_DOMAINS on purpose: this control must pass on the
    # BASE commit too, where that constant does not exist yet.
    for d in ("code", "office", "chemistry", "general"):
        assert got.applies_to(d), d


# ---------------------------------------------------------------------------
# The listing still names every skill it advertises
# ---------------------------------------------------------------------------

def test_the_advertised_listing_names_the_skills_it_is_given():
    """Whatever the halves are, a listed skill is named in the listing."""
    from delfin.agent import api_client as A

    # "office" spelled out, not S.DOMAIN_OFFICE: this control must pass on
    # the BASE commit too, where that constant does not exist yet.
    office = [s for s in S.discover_skills(None) if s.applies_to("office")]
    assert office, "no office skills at all -- the control proves nothing"
    listing = A._skill_listing(office)
    for sk in office:
        assert sk.name in listing, f"{sk.name} is offered but not named"


def test_the_skill_tool_still_executes_an_office_skill_in_an_office_session(
        tmp_path):
    """Advertising narrowed; EXECUTION did not."""
    import json

    from delfin.agent import api_client as A

    perms = A.KitToolPermissions(workspace=tmp_path, agent_role="office_agent")
    client = A._DocToolExecutor.__new__(A._DocToolExecutor)
    out = json.loads(client._execute_skill({"name": "reconcile-tables"}, perms))
    assert out.get("status") == "ok", out


def test_an_office_session_runs_the_general_playbook_it_is_offered(tmp_path):
    """The office listing carries the ``general`` playbooks, so the ``skill``
    tool has to load them there: ``data-sanity-checks`` is table work, the
    office session's own kind, and was refused as "does not apply"."""
    import json

    from delfin.agent import api_client as A

    perms = A.KitToolPermissions(workspace=tmp_path, agent_role="office_agent")
    client = A._DocToolExecutor.__new__(A._DocToolExecutor)
    out = json.loads(client._execute_skill({"name": "data-sanity-checks"}, perms))
    assert out.get("status") == "ok", out
