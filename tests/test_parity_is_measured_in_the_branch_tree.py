"""Parity is measured in the branch's tree, not in the gate's own checkout.

THE DEFECT THIS CLOSES, MEASURED. `compare_entries` drives
`benchmark_runner.run_task`, which runs IN-PROCESS: the turn it starts imports
whatever `delfin` the gate process already has loaded. The gate process is
started from the checkout the person is standing in -- so a parity row reported
what the two front doors did on the CWD tree and was printed against the branch
being judged. The row could be `PARITY-WORSE` about code that was not in the
diff, or `PASS` about code that was never run.

WHAT IS ASSERTED, AND WHAT WOULD MAKE IT FAIL

  1. The runner is given the BRANCH worktree as its working directory: a
     scripted runner reports `os.getcwd()`, and it must be the head tree that
     `worktree_factory` made -- not the repository the test runs from. Fails if
     `compare_entries` runs the task without entering the tree.
  2. The branch's tree is still on disk when the runner runs. bench_ab removes
     both worktrees in a `finally`, so a parity measurement made after `run()`
     returned would be handed a path that is gone; this is asserted on the
     directory's existence from INSIDE the runner, which is the only place the
     ordering can be seen.
  3. The tree is left as it was found: the caller's working directory is
     restored after the measurement, including when the runner raises. Fails if
     the `finally` around the chdir is ever dropped -- which would leave every
     later step of the gate in a worktree that bench_ab then deletes.
  4. CONTROL: with no tree given, the old behaviour is unchanged (the runner
     sees the CWD). That is what keeps this from being a rewrite of
     `compare_entries` for callers that legitimately measure their own tree.

The runner and the worktree factory are scripted -- no model is called -- but
the DIRECTORIES ARE REAL, because the property under test is which real
directory the attempt runs in. `gate()` is the product's own entry into the
measurement (the CLI's `bench gate --yes` path calls it), so the wiring from the
gate down to the runner is measured, not just the helper.

RED ON `origin/main`: `bench_gate` does not exist there, so this module cannot
be imported.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from delfin.agent import bench_ab as AB
from delfin.agent import bench_gate as BG

REPO = Path(__file__).resolve().parents[1]


class _Factory:
    """A real directory per side. The cleanup removes only what it made."""

    def __init__(self, root: Path) -> None:
        self.root = root
        self.made: list[Path] = []
        self.root.mkdir(parents=True, exist_ok=True)

    def __call__(self, repo, commit, *, parent=None, **_kw):
        d = self.root / f"wt-{len(self.made)}"
        d.mkdir(parents=True, exist_ok=True)
        self.made.append(d)
        return d

    def cleanup(self) -> None:
        import shutil
        for d in self.made:
            if d.is_dir() and d.parent == self.root:
                shutil.rmtree(d, ignore_errors=True)


class _Zero:
    def estimate(self, task) -> float:
        return 0.0

    def charge(self, est: float) -> None:
        return None


def _parity_task():
    """The task the fixed list puts in the parity area, from the real suite."""
    for task in BG.load_suite():
        if BG.area_of(task) == "parity":
            return task
    raise AssertionError("the foundation list carries no parity task")


def _gate_with_observing_runner(tmp_path: Path, seen: list[dict]):
    """Run the gate over one parity task, recording what the runner saw."""
    from delfin.agent.benchmark import BenchmarkResult

    task = _parity_task()

    def runner(task_, spec):
        # The A/B attempts: scripted, and not this test's subject.
        return AB.SideResult(passes=[True], model=spec.model,
                             task_digest=AB.task_digest(task_))

    def run_task(task_, **kw):
        seen.append({
            "cwd": os.getcwd(),
            "exists": Path(os.getcwd()).is_dir(),
            "entry": bool(kw.get("run_once")),
        })
        return BenchmarkResult(task_id=task_.id, task_class=task_.task_class,
                              model=kw.get("model", ""), success=True,
                              n_samples=1, per_run_success=[True])

    factory = _Factory(tmp_path / "trees")
    try:
        return BG.gate(repo=REPO, base="HEAD", branch="HEAD",
                       repeats=BG.MIN_REPEATS, model="scripted",
                       runner=runner, worktree_factory=factory,
                       accounting=_Zero(), tasks=[task],
                       run_task=run_task, log=lambda *_a, **_k: None,
                       out_path=""), factory
    finally:
        factory.cleanup()


def test_the_parity_turn_runs_in_the_branch_worktree_not_the_callers(tmp_path):
    """The defect itself. Fails if the tree is not entered."""
    seen: list[dict] = []
    rep, factory = _gate_with_observing_runner(tmp_path, seen)
    head = factory.made[1] if len(factory.made) > 1 else factory.made[0]
    assert seen, ("the parity runner was never called; rows: "
                  + str([r.as_dict() for r in rep.rows]))
    cwds = {s["cwd"] for s in seen}
    assert cwds == {str(head)}, (
        "the parity turn did not run in the branch's worktree; it ran in "
        f"{sorted(cwds)}, and the branch tree was {head}")


def test_the_branch_tree_still_exists_when_the_parity_turn_runs(tmp_path):
    """The ordering: parity is measured INSIDE bench_ab's lifetime.

    Fails if the parity measurement is moved after `_ab.run` returns: bench_ab
    removes both worktrees in a `finally`, so the check would then see a path
    that is gone.
    """
    seen: list[dict] = []
    _rep, _factory = _gate_with_observing_runner(tmp_path, seen)
    assert seen and all(s["exists"] for s in seen), (
        "the parity turn ran in a directory that no longer existed: "
        f"{seen}")


def test_the_parity_runner_is_given_a_real_entry_driver(tmp_path):
    """Both front doors, not one: `run_once` is what makes an entry an entry.

    Fails if `compare_entries` stops passing the entry driver, in which case
    both halves of the pair would be the same door measured twice.
    """
    seen: list[dict] = []
    _gate_with_observing_runner(tmp_path, seen)
    assert seen and all(s["entry"] for s in seen), seen
    # Two entries, each measured: chat -p and the REPL.
    assert len(seen) == len(BG.ENTRIES), seen


def test_the_callers_working_directory_is_restored():
    """CONTROL: the chdir is undone, including when the runner raises."""
    before = os.getcwd()
    task = _parity_task()

    def boom(*_a, **_k):
        raise RuntimeError("the turn died")

    with pytest.raises(RuntimeError):
        BG.compare_entries(task, model="m", repeats=BG.MIN_REPEATS,
                           run_task=boom, tree=REPO)
    assert os.getcwd() == before, (
        f"a failed parity measurement left the process in {os.getcwd()}")


def test_no_tree_means_the_callers_own_tree():
    """CONTROL: a caller that measures its own tree is unchanged."""
    task = _parity_task()
    seen: list[str] = []

    from delfin.agent.benchmark import BenchmarkResult

    def run_task(task_, **_kw):
        seen.append(os.getcwd())
        return BenchmarkResult(task_id=task_.id, task_class=task_.task_class,
                              model="m", success=True, n_samples=1,
                              per_run_success=[True])

    BG.compare_entries(task, model="m", repeats=BG.MIN_REPEATS,
                       run_task=run_task)
    assert set(seen) == {os.getcwd()}, seen
