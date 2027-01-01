"""The approval record cannot be reached as a run's member tree.

The gate is only worth what its location is worth: a record a member could
place or edit is no decision. The arm's first spelling was
``<waves_root>/operator/approvals/``, and ``wave.run_dir`` accepts any
``[A-Za-z0-9][A-Za-z0-9._-]{0,63}`` -- so ``<root>/operator/approvals`` IS
the worktree path of task ``approvals`` of a run called ``operator``, a
directory a wave can hand to a member. This file holds the property rather
than the spelling: the approvals directory lies under no run directory that
``wave.run_dir`` will accept, and the run name that would have collided is
refused as a place for it.

``wave.root()`` is the tree the tick, the approve verb and every member share.
The cases drive it: the real ``approval`` module and the real ``wave`` name
rule, on a temporary waves root, with no host state touched.
"""
from __future__ import annotations

import pytest

from delfin.agent.swarm import wave


@pytest.fixture
def root(tmp_path, monkeypatch):
    """A waves root of this test's own, through the one setting that names it."""
    root = tmp_path / "waves"
    root.mkdir()

    def settings():
        return dict(wave._DEFAULTS, waves_root=str(root))
    monkeypatch.setattr(wave, "settings", settings)
    return root


def _approval():
    """Imported per test: this file also runs against the base, where there is
    no such module, and each case has to fail for the reason it names."""
    from delfin.agent.swarm import approval
    return approval


def test_the_approvals_directory_is_under_no_run_directory(root):
    """RED on base: the module is absent (ImportError), so nothing holds the
    property. On the branch every directory between the waves root and the
    record refuses the run-name rule -- so no member worktree can coincide
    with the approvals, whatever a wave is called."""
    approval = _approval()
    approvals = approval.approvals_dir().resolve()
    assert root.resolve() in approvals.parents
    top = approvals.relative_to(root.resolve()).parts[0]
    assert top == ".operator", f"the operator directory moved: {top}"
    with pytest.raises(wave.WaveError):
        wave.run_dir(top)
    # And the ordinary names still work: the rule was not loosened for this.
    assert wave.run_dir("rework-1042").name == "rework-1042"
    assert wave.run_dir("a").name == "a"


def test_the_old_spelling_would_have_been_a_member_worktree(root):
    """The measure behind the change: ``operator`` IS a run name, so the arm's
    first location was a worktree path. Fails if someone later "tidies" the
    dot away or widens the run-name rule without noticing this."""
    assert wave.run_dir("operator") == root / "operator"
    assert (root / "operator" / "approvals") == wave.run_dir("operator") / "approvals"
    assert _approval().approvals_dir() != root / "operator" / "approvals"


def test_the_run_scanner_does_not_mistake_the_approvals_for_a_run(root):
    """The other half: the directory must not appear to the tick's own run
    scan. ``wave.runs()`` looks for ``*/state.json``, and the operator
    directory holds no state file -- so a tick never drives it as a run."""
    approval = _approval()
    approval.approvals_dir().mkdir(parents=True, exist_ok=True)
    (approval.approvals_dir() / "rework-1.json").write_text("{}")
    assert wave.runs() == []
