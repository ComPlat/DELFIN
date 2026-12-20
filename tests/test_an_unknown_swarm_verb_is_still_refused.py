"""The swarm CLI still refuses an unknown verb after the weakness verbs landed.

The control for tests/test_the_swarm_finds_its_own_weaknesses_and_drafts_a_wave_for_each.py:
it must pass on origin/main AND on the branch, which is why it lives in a
file of its own that imports nothing the branch adds -- on the base, the
weakness suite dies at collection (``delfin.agent.swarm.weakness`` does not
exist there), and a control kept inside it could not run on either side of
its own change.

What it pins is the part of the surface the weakness verbs must NOT move:
an unknown ``swarm`` verb still dies in argparse with code 2 naming the
valid choices, and ``swarm --help`` still prints and exits 0.
"""
from __future__ import annotations

import pytest

from delfin.agent import cli


def test_an_unknown_swarm_verb_dies_in_argparse_with_code_two(capsys):
    with pytest.raises(SystemExit) as gone:
        cli.main(["swarm", "not-a-verb"])
    assert gone.value.code == 2
    assert "not-a-verb" in capsys.readouterr().err


def test_swarm_help_still_prints_and_exits_zero(capsys):
    with pytest.raises(SystemExit) as shown:
        cli.main(["swarm", "--help"])
    assert shown.value.code == 0
    assert "COMMAND" in capsys.readouterr().out
