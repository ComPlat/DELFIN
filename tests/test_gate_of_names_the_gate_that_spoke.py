"""gate_of names the gate that spoke, for each product refusal spelling.

RED on the base for the reason it names: ``delfin.agent.debrief`` does not
exist there, so each test's import fails and no gate can be named -- the
import is inside each test, so the file still COLLECTS on the base and every
test fails for its own reason (a module-level import would make pytest exit
before any test runs, and "red on the base" would never be measured).
"""

from __future__ import annotations

import pytest

#: Each gate the GATES table decides by, with the product's own refusal
#: spellings a person can actually meet -- including the ``alias``/``bash
#: -c``/``env`` shapes the land stage's text-only scan named. A gate whose
#: pattern is dropped makes gate_of answer GATE_UNKNOWN for its spellings,
#: so these assert the gate, not merely "some gate".
_GATE_SPELLINGS = [
    ("allow_list", "blocked: 'pip install x' is not on the auto-allow list"),
    ("allow_list", "bash -c 'rm -rf /' is not on the auto-allow list"),
    ("allow_list", "env FOO=1 git status is not on the auto-allow list"),
    ("deny_pattern", "blocked: deny-pattern matched 'rm -rf /'"),
    ("deny_pattern", "the command was denied by pattern: sudo"),
    ("person_refused", "the user refused the call"),
    ("person_refused", "the request was declined by the user"),
]


@pytest.mark.parametrize("gate,text", _GATE_SPELLINGS)
def test_gate_of_names_the_gate_that_spoke(gate, text):
    """gate_of returns the named gate for each product spelling."""
    from delfin.agent import debrief as _deb

    assert _deb.gate_of(text) == gate, (text, _deb.gate_of(text))


def test_gate_of_answers_unknown_rather_than_blank():
    """A refusal no pattern matches is GATE_UNKNOWN, never "" (a blank gate
    reads as "no gate", and a refusal always has one)."""
    from delfin.agent import debrief as _deb

    assert _deb.gate_of("the disk is simply full") == _deb.GATE_UNKNOWN
    assert _deb.gate_of("") == _deb.GATE_UNKNOWN


def test_gate_of_reads_the_cause_after_the_attempt_prefix():
    """The audit log prefixes a reason with what was attempted; gate_of must
    match the CAUSE (the tail after " was not run: "), not the prefix."""
    from delfin.agent import debrief as _deb

    text = "git push was not run: the command is not on the auto-allow list"
    assert _deb.gate_of(text) == "allow_list"