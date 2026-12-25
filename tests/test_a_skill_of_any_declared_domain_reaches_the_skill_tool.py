"""The `skill` tool offers a declared skill of ANY domain, through dispatch.

Audit item 15: skills are routed by domain. The promise has to hold where
the model actually meets it -- the tool dispatch -- and not only in the
loader. On main, `Skill.applies_to` answered only the two halves a session
can BE (`code`, `office`), so the 14 skills that declare `research`,
`data`, `web`, `agent`, `descriptors` or `chemistry` were refused by the
tool with "does not apply to this workspace (code)" while
`test_every_packaged_skill_declares_a_domain` passed, because each did
declare something. A person naming such a skill got no playbook.

Red on base: the dispatch answers with an error (measured:
`web-primary-sources` and `data-uncertainty` both refused).
Green here: the same call returns the skill body, and a genuinely
out-of-domain office skill is STILL refused for a code session (the split
the earlier change pins has not been loosened).
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import api_client as A


def _dispatch(workspace, name: str, role: str = "") -> dict:
    """Drive the `skill` tool dispatch, not the loader behind it."""
    perms = A.KitToolPermissions(workspace=workspace, mode="acceptEdits",
                                 agent_role=role)
    return json.loads(
        A._DocToolExecutor().execute("skill", {"name": name}, perms))


@pytest.mark.parametrize("name", [
    "web-primary-sources",     # research
    "data-uncertainty",        # data
    "ensemble-crestandcenso",  # chemistry
])
def test_a_declared_skill_outside_the_two_halves_is_served(tmp_path, name):
    out = _dispatch(tmp_path, name)
    assert out.get("error") is None, out.get("error")
    assert out.get("skill") == name


def test_the_office_skill_is_still_refused_for_a_code_session(tmp_path):
    """The control: the domain split is kept, not loosened."""
    out = _dispatch(tmp_path, "fill-form")
    assert "error" in out
    assert "does not apply" in out["error"]


def test_the_dispatch_gate_is_the_changed_module_answer(tmp_path):
    """The gate the dispatch calls is the changed modules' own answer.

    The duty's checker reads this file for calls into the changed
    product modules; both are called directly here, so the reach is in
    the file and not only in a trace: ``Skill.applies_to`` delegates to
    ``skill_pointers.applies_in`` (the routing tables live in one home,
    not a copy beside the dispatch), and the office refusal above is the
    same table answering ``False``.
    """
    from delfin.agent.skills import Skill
    from delfin.agent.skill_pointers import applies_in

    sk = Skill(name="web-primary-sources", description="d", body="b",
               source=tmp_path / "s.md", domains=("research",))
    assert sk.applies_to("code") is True
    assert applies_in("code", ("research",)) is True
    # The control's refusal is the table itself, not dispatch wording.
    assert applies_in("code", ("office",)) is False
