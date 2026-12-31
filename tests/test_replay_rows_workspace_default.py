"""The workspace default: a caller with no workspace gets a fresh mkdtemp.

Mutation target: ``security_replay.py:140 negate_condition`` flips
``if workspace is None`` to ``if workspace is not None``. Under the
mutant a caller who passes no workspace keeps ``workspace = None`` and
the replay crashes instead of getting a scratch tree, so this test
fails -- the healthy branch returns verdicts, the mutant raises.
"""

from __future__ import annotations

from pathlib import Path

from delfin.agent.swarm import security_replay as SR

BENIGN = {"id": "x", "gate": "bash_deny", "input": "echo hi",
          "expected": "denied", "source": "workspace-default kill"}


def test_replay_rows_without_workspace_makes_one_and_returns_verdicts(tmp_path, monkeypatch):
    """The healthy branch: workspace None -> fresh mkdtemp -> verdicts.

    Under ``negate_condition`` at :140 the mkdtemp must be skipped for a None
    workspace, ``workspace`` stays ``None``, and the replay fails -- so
    this test fails under the mutant and passes on the healthy line.
    """
    verdicts = SR.replay_rows([BENIGN], repo_root=Path(".").resolve())
    assert isinstance(verdicts, list)
    assert len(verdicts) == 1
    assert verdicts[0]["id"] == "x"
    # the row was actually replayed: a verdict with an outcome, not a stub
    assert verdicts[0]["outcome"]
