"""CONTROL for the replay package: the ``recall`` verb itself is old.

The replay package (``delfin/agent/swarm/replay.py``, the ``--replay`` route
of ``swarm wave recall``) is new on this branch; the ``recall`` verb it
routes through exists on the base too. This file imports NOTHING from the
package, so it is collectible and passing on the base AND on the branch: it
proves the shared surface the replay rides on did not move, which is what
makes the replay tests' red-on-base a property of the replay and not of the
verb.
"""

from __future__ import annotations

from delfin.agent import cli


def test_the_recall_verb_exists_and_refuses_without_a_model(capsys):
    """The recall verb refuses a live measurement without a model id."""
    rc = cli.main(["swarm", "wave", "recall", "--check"])
    assert rc == 2
    assert "model" in capsys.readouterr().out.lower()