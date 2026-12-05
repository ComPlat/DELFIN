"""Entry parity is measured by the branch's own code, in the branch's tree.

THE DEFECT THIS CLOSES, MEASURED. ``compare_entries`` drove ``run_task``
IN-PROCESS. ``delfin`` is imported once, by the process that runs the gate, so
changing the working directory into the branch's worktree did not rebind it:
the turn drivers that ran were the gate's own checkout's. The row was printed
against the branch, but it measured two front doors of whatever code the person
happened to be standing in. ``bench_ab.subprocess_runner`` documents that same
defect for the A/B sides -- "a CWD change does not rebind an already-imported
``delfin``" -- and this row had none of its protection.

WHAT THIS ASSERTS, AND WHAT WOULD MAKE IT FAIL

  1. The parity turn is executed by code IN THE TREE. The fixture tree carries
     one appended line in its own ``delfin/agent/bench_gate.py`` that writes a
     marker file beside itself at import. The marker appearing after the
     measurement is proof that the tree's module was imported and run: the
     parent process never imports that copy. Fails if the measurement returns
     to an in-process call -- which is exactly what happens on the base, so
     this case is red there for the reason the package names.
  2. A worker that imported ``delfin`` from outside the tree is REFUSED, not
     used: the fixture's tree has the module replaced with one that imports and
     records a foreign path. Fails if the import check is dropped, which would
     let a wrong-tree measurement through with plausible numbers.
  3. CONTROL, passing on the base too: a caller that passes its own ``run_task``
     still gets that runner, in-process, so the scripted seam the other suites
     use is unchanged.

WHY A REAL COPY AND A REAL SUBPROCESS. The property under test is which process
imports which tree, and a stand-in for that would measure the stand-in. The
tree is a real copy of this checkout (``cp -a``), the worker is the product's
own, and nothing about this machine is asked: no provider key is needed (the
worker is expected to fail at the model and that failure is not this test's
subject), and no skip depends on what is installed.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from delfin.agent import bench_gate as BG

REPO = Path(__file__).resolve().parents[1]


def _parity_task():
    """The task the fixed list puts in the parity area, from the real suite."""
    for task in BG.load_suite():
        if BG.area_of(task) == "parity":
            return task
    raise AssertionError("the foundation list carries no parity task")


def _tree_copy(dest: Path) -> Path:
    """This checkout's ``delfin`` package in a new root, so it can be edited.

    Only the package is copied: it is what the worker imports, and copying the
    whole checkout would drag fixtures and a virtualenv into a temporary
    directory for no gain.
    """
    dest.mkdir(parents=True, exist_ok=True)
    shutil.copytree(REPO / "delfin", dest / "delfin")
    return dest


def _append_marker(tree: Path) -> Path:
    """Make the tree's own bench_gate leave a marker when it is imported."""
    marker = tree / "IMPORTED_IN_THE_TREE"
    gate = tree / "delfin" / "agent" / "bench_gate.py"
    gate.write_text(gate.read_text(encoding="utf-8") + (
        "\n\n# the fixture's proof that THIS module ran\n"
        "from pathlib import Path as _P\n"
        f"(_P(__file__).resolve().parents[2] / {marker.name!r})"
        ".write_text('imported', encoding='utf-8')\n"),
        encoding="utf-8")
    return marker


def test_the_parity_turn_is_run_by_the_trees_own_code(tmp_path):
    """Case 1, THE DEFECT. Fails if the measurement is in-process again."""
    task = _parity_task()
    tree = _tree_copy(tmp_path / "tree")
    marker = _append_marker(tree)
    assert not marker.exists(), "the marker exists before anything ran"

    pair = BG.compare_entries_in_tree(task, tree, model="no-such-model",
                                      repeats=BG.MIN_REPEATS)
    assert marker.exists(), (
        "the tree's own bench_gate was never imported, so the parity row was "
        "measured by the gate's checkout and not by the branch")
    # The pair is still a pair, and a side that could not reach a model is
    # reported as unmeasured or as an error -- never as a pass. Fails if the
    # worker's failure is swallowed into a silent success.
    for side, name in ((pair.base, BG.ENTRIES[0]), (pair.head, BG.ENTRIES[1])):
        assert side.unmeasured or side.errors, (
            f"{name} reported neither an error nor an unmeasured attempt, so "
            "a call that never reached a model was scored")


def test_a_worker_that_imported_delfin_from_elsewhere_is_refused(tmp_path):
    """Case 2. Fails if the import check is dropped."""
    task = _parity_task()
    tree = _tree_copy(tmp_path / "tree")
    # The worker records ``delfin.__file__`` the moment the package is
    # imported, so the fixture lies THERE: the tree's own package claims it was
    # loaded from the gate's checkout, which is the state the check exists to
    # catch.
    init = tree / "delfin" / "__init__.py"
    init.write_text(init.read_text(encoding="utf-8") + (
        "\n\n# the fixture's claim: this code is not the tree's\n"
        f"__file__ = {str(REPO / 'delfin' / '__init__.py')!r}\n"),
        encoding="utf-8")
    with pytest.raises(ValueError) as exc:
        BG.compare_entries_in_tree(task, tree, model="no-such-model",
                                   repeats=BG.MIN_REPEATS)
    assert "not in" in str(exc.value), str(exc.value)


def test_control_a_scripted_runner_is_still_used_in_process(tmp_path):
    """Case 3, passing on the base too. Fails if the scripted seam was removed
    in the course of moving the product's path into a subprocess."""
    seen: list[str] = []

    from delfin.agent.benchmark import BenchmarkResult

    def run_task(task_, **_kw):
        seen.append("called")
        return BenchmarkResult(task_id=task_.id, task_class=task_.task_class,
                               model="m", success=True, n_samples=1,
                               per_run_success=[True])

    pair = BG.compare_entries(_parity_task(), model="m",
                              repeats=BG.MIN_REPEATS, run_task=run_task)
    assert seen, "the caller's own runner was not used"
    assert pair.base.measured and pair.head.measured


def test_the_gate_reaches_the_tree_measurement_without_a_runner(tmp_path):
    """The WIRING: the product's own ``gate()``, called the way ``cli_gate``
    calls it (a tree, no runner), measures parity inside the tree.

    Fails if ``_parity_rows`` keeps requiring an in-process runner: with
    ``parity_in_tree=True`` and no runner the row would come back ABSTAIN with
    "no task runner was given" and the tree would never be imported -- which is
    the base's behaviour, and the reason item 3 exists. The A/B sides are scripted here because they are not this test's
    subject; the parity half runs for real, in the copied tree.
    """
    from delfin.agent import bench_ab as AB

    class _Factory:
        def __init__(self, root: Path) -> None:
            self.root, self.made = root, []

        def __call__(self, repo, commit, *, parent=None, **_kw):
            # Both sides get the SAME copied tree: this case is about which
            # code runs the parity turn, not about the A/B comparison.
            d = self.root / f"wt-{len(self.made)}"
            shutil.copytree(self.tree, d)
            self.made.append(d)
            return d

        def cleanup(self) -> None:
            # Read the marker BEFORE removing the trees: this is the only
            # moment the copies that gate() measured in still exist.
            self.seen = [(d / "IMPORTED_IN_THE_TREE").exists()
                         for d in self.made]
            for d in self.made:
                shutil.rmtree(d, ignore_errors=True)

    class _Zero:
        def estimate(self, task) -> float:
            return 0.0

        def charge(self, est: float) -> None:
            return None

    task = _parity_task()
    tree = _tree_copy(tmp_path / "tree")
    _append_marker(tree)
    factory = _Factory(tmp_path / "trees")
    factory.tree = tree

    def runner(task_, spec):
        return AB.SideResult(passes=[True], model=spec.model,
                             task_digest=AB.task_digest(task_))

    try:
        rep = BG.gate(repo=REPO, base="HEAD", branch="HEAD",
                      repeats=BG.MIN_REPEATS, model="no-such-model",
                      runner=runner, worktree_factory=factory,
                      accounting=_Zero(), tasks=[task], log=lambda *_a: None,
                      parity_in_tree=True, out_path="")
    finally:
        factory.cleanup()
    # The marker is written into the COPY the worker imports, and read at
    # cleanup time -- not in the source tree, which nothing imports.
    assert getattr(factory, "seen", None), (
        "gate() built no worktree, so nothing was measured")
    assert any(factory.seen), (
        "gate() did not measure parity in the branch's tree: the trees' own "
        "bench_gate was never imported")
    rows = [r.as_dict() for r in rep.rows]
    # The ENTRY-PARITY row is the one this test is about; the sibling row in
    # the same area is the scripted A/B comparison.
    entry = [r for r in rep.rows if r.task_id.endswith(BG.ENTRY_SUFFIX)]
    assert entry, rows
    # The worker could not reach a model here, so the row must say the question
    # was never put -- an abstention, never a PASS conjured from silence.
    assert all(r.decision != BG.PASS for r in entry), rows


def test_the_cli_turns_the_tree_measurement_on(monkeypatch):
    """THE PRODUCT CALLER: ``cli.main`` reaches ``gate()`` with the tree path
    switched on and no in-process runner.

    Fails if ``cli_gate`` hands a runner back in (the in-process defect) or
    leaves the tree measurement off (the row measures nothing). Both are one
    line in the product, and neither would be visible from a helper.
    """
    from delfin.agent import cli

    seen: dict = {}

    def fake_gate(**kw):
        seen.update(kw)
        return BG.GateReport(base_ref="origin/main", head_ref="HEAD",
                             model=kw.get("model", ""), repeats=3)

    monkeypatch.setattr(BG, "gate", fake_gate)
    import io
    from contextlib import redirect_stderr, redirect_stdout

    with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
        rc = cli.main(["bench", "gate", "--branch", "origin/main",
                       "--yes", "--model", "scripted"])
    assert int(rc) == 0, rc
    assert seen.get("parity_in_tree") is True, (
        "the CLI did not switch the tree measurement on, so the parity row "
        f"would measure nothing: {sorted(seen)}")
    assert not seen.get("run_task"), (
        "the CLI handed an in-process runner to gate(); the parity row would "
        "then be measured by the gate's own checkout")
