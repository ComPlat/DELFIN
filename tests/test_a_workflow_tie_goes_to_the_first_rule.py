"""F2: a tie in workflow_candidates must go to the FIRST rule listed.

The module documents (delfin/tools/workflow_candidates.py, comment above
_RULES): "the order of the list is the tie-break order (first list wins
a tie)". The sort keyed the tie-break on ``-order``, so the LAST rule
won every tie: a generic classic opt/freq match outranked the specific
workflow the comment says should win.

Driven through the public tool entry point (the ``workflow_candidates``
tool the agent calls, via _DocToolExecutor and delfin.api), not the
private sort.
"""
from __future__ import annotations

import json
import tempfile


def _names(tool_out):
    return [c["workflow"] for c in tool_out["candidates"]]


def _run_tool(task_text: str) -> dict:
    """Drive the workflow_candidates tool the way the agent calls it.

    The executor refuses every catalogue tool without a permissions
    object (pinned in test_src1_adversarial_registration), so a real
    KitToolPermissions over a temp workspace is needed to reach the
    tool body — same pattern that test uses.
    """
    from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

    with tempfile.TemporaryDirectory() as ws:
        perms = KitToolPermissions(mode="default", workspace=ws)
        return json.loads(_DocToolExecutor().execute(
            "workflow_candidates", {"task_text": task_text}, perms))


def test_equal_hits_rank_the_first_listed_rule_first():
    """RED on origin/main: ['classic', 'redox'] instead of the documented
    ['redox', 'classic'].

    "redox" is _RULES[0] (trigger "redox"), "classic" is _RULES[5]
    (trigger "barrier"); both hit exactly once, so this is a tie and the
    documented rule decides it. The executor is the product path:
    api_client routes the workflow_candidates tool here.
    """
    out = _run_tool("compute the redox barrier of this complex")
    assert out.get("candidates"), out
    assert _names(out)[:2] == ["redox", "classic"], _names(out)


def test_control_more_hits_still_wins_regardless_of_order():
    """CONTROL, green on both trees: MORE HITS beats list order — the
    tie-break only decides ties, it never outranks a better match.

    Two candidates here: redox (rule 0) hits "redox" once, OCCUPIER
    (rule 1) hits "multiplicit" and "ground state" twice. The hit count
    must win, so OCCUPIER leads even though redox is listed first.
    """
    from delfin.tools.workflow_candidates import workflow_candidates

    out = workflow_candidates("the redox pair after checking multiplicities "
                              "and the ground state")
    names = [c["workflow"] for c in out]
    assert names[:2] == ["OCCUPIER", "redox"], names


def test_public_api_entry_shows_the_same_order():
    """The same tie through delfin.api.workflow_candidates (the import
    the tool body calls) must show redox first too."""
    from delfin import api

    out = api.workflow_candidates("compute the redox barrier of this complex")
    assert [c["workflow"] for c in out][:2] == ["redox", "classic"]
