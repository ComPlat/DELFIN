"""``workflow_candidates`` breaks a tie the way its own rule list documents.

The module states the tie-break in so many words: "the order of the list is
the tie-break order (first list wins a tie)" (``delfin/tools/
workflow_candidates.py:19-21``).  On equal trigger-hit counts main ranked the
LAST rule first, because it scored ``-order`` and sorted ascending, so the
generic ``classic`` rule (index 5) outranked the specific ``redox`` rule
(index 0) on a request that hit each once.

Driven through the product caller the agent uses: the ``workflow_candidates``
tool dispatch (``_DocToolExecutor.execute``).  A tie is built explicitly from
the rule list so the test names the rule order rather than a phrase.
"""
from __future__ import annotations

import json
import tempfile

import pytest

from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor
from delfin.tools.workflow_candidates import _RULES, workflow_candidates


def _names(task_text: str) -> list[str]:
    with tempfile.TemporaryDirectory() as ws:
        perms = KitToolPermissions(mode="default", workspace=ws)
        out = _DocToolExecutor().execute(
            "workflow_candidates", {"task_text": task_text}, perms)
    data = json.loads(out)
    assert "candidates" in data, out[:200]
    return [c["workflow"] for c in data["candidates"]]


def test_a_tie_is_won_by_the_first_rule_in_the_list():
    # 'redox' is _RULES[0] and 'classic' is later; a text that hits each once
    # must rank 'redox' first, as the module comment says.
    assert [r[0] for r in _RULES].index("redox") < \
        [r[0] for r in _RULES].index("classic")
    names = _names("compute the redox barrier of this complex")
    assert names[:2] == ["redox", "classic"], names


def test_every_rule_pair_ties_in_list_order():
    # For each earlier/later pair whose triggers can be combined without
    # touching a third rule, one hit each must rank the earlier one first.
    pairs = 0
    for i, (first, first_triggers, _) in enumerate(_RULES):
        for later, later_triggers, _ in _RULES[i + 1:]:
            text = f"{first_triggers[0]} {later_triggers[0]}"
            scored = _hits_per_rule(text)
            if scored.get(first) != 1 or scored.get(later) != 1:
                continue
            if any(v > 0 and k not in (first, later)
                   for k, v in scored.items()):
                continue
            names = [c["workflow"] for c in workflow_candidates(text)]
            assert names[0] == first, (text, names)
            assert names[1] == later, (text, names)
            pairs += 1
    assert pairs >= 3, f"only {pairs} tie pairs built; the test lost its bite"


def _hits_per_rule(text: str) -> dict:
    lowered = f" {text.lower()} "
    return {name: sum(1 for t in triggers if t in lowered)
            for name, triggers, _ in _RULES}


# Control: a rule that hits twice still beats one that hits once, and a
# single-rule request is unchanged -- both green on main and on the branch.
@pytest.mark.parametrize("text,top", [
    ("redox potential of this Fe complex", "redox"),
    ("which spin state is lowest for my iron complex", "OCCUPIER"),
    ("rotational barrier of butane", "classic"),
    ("drive the saddle point down to a minimum", "IMAG"),
])
def test_more_hits_still_outranks_rule_order(text, top):
    assert workflow_candidates(text)[0]["workflow"] == top
