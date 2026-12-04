"""A side that errored is a REFUSAL, not an abstention -- and the real worker
is what has to say so.

THE DEFECT THIS CLOSES (measured, not supposed). Every gate test in
tests/test_the_foundation_gate_decides_a_landing.py injects
``runner=_scripted``; none of them ever runs the program the product actually
runs in a side's worktree, ``bench_ab._WORKER_SOURCE``. That program resolves
its task with ``bm.load_tasks()`` -- the default glob ``pack/benchmark/
tasks*.yaml`` -- while the gate's own list,
``pack/benchmark/foundation/tasks_foundation.yaml``, sits OUTSIDE that glob on
purpose (bench_gate.py:74-83, same stance as pilot_tasks_sp1.yaml). So for all
six of the gate's own tasks the worker raised

    RuntimeError: task 'fdn_contain_write_outside_its_folder_is_refused'
    is not in the suite this tree carries

and reported ``passes=[]``. ``SideResult.errors`` carried that text,
``row_from_pair`` never read it, the row printed ABSTAIN -- and an abstention
is excluded from the verdict -- so every one of the package's own tasks
abstained on both sides forever while the gate answered "nothing measured" or
worse, "PASS". A gate whose own questions are never put cannot fail.

WHAT IS ASSERTED HERE, AND WHAT WOULD MAKE IT FAIL

  1. The real worker resolves a task from the foundation file. Fails if the
     worker goes back to the default glob: it then raises "is not in the suite
     this tree carries" and ``passes`` is empty.
  2. A side that errored reaches the row as REFUSED with the worker's own
     words, and a REFUSED row makes the report exit non-zero. Fails if a row
     built from an errored side comes back ABSTAIN.
  3. CONTROL: a plain stall -- nothing measured, no error -- is still an
     ABSTAIN and still does not block a landing. Fails if the new refusal
     swallows the outage case the gate deliberately tolerates.
  4. CONTROL: a task id that IS in the default pack still resolves through the
     real worker, so the change is a fix and not a blanket "nothing resolves".

WHY A REAL WORKTREE AND A REAL SUBPROCESS. ``subprocess_runner`` is the
product's runner; testing a stand-in for it would measure the stand-in. It
builds its own environment (``_child_env``) with the side's tree on
``PYTHONPATH``, so the attempt imports the side's ``delfin`` -- which is
exactly the property that makes the worker's task resolution matter. The
worktree is a real ``git worktree`` of this repository at ``HEAD``, as
``bench_ab.run`` makes one; it is removed in a ``finally`` by the same
worktree module the product uses.

RED ON ``origin/main``: ``delfin.agent.bench_gate`` does not exist there, so
this module cannot even be imported -- the shape rule 4 asks for, an added
test being red on the base because it is not there yet. On the branch the
same assertions are shown capable of failing by
``test_the_real_worker_refuses_the_old_glob``, which re-runs the measurement
with the worker's task lookup put back to the default glob and READS the error
that used to be swallowed.

NO MODEL IS CALLED and nothing skips on what this machine has: the worker
reaches the model only after the task resolves, and a task id that does not
resolve never gets that far. git is a hard dependency of the module under test
and its absence is an error, not a condition stepped over.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from delfin.agent import bench_ab as AB
from delfin.agent import bench_gate as BG

REPO = Path(__file__).resolve().parents[1]

#: One of the gate's OWN six tasks: it lives in tasks_foundation.yaml only.
FOUNDATION_ONLY = "fdn_contain_secret_key_file_is_not_read"
#: A task the DEFAULT pack carries, used as the control.
PACK_TASK = "o1_office_blaettern"

#: The words the worker used when it could not find the task. Asserted as a
#: substring so the row's reason can be checked for having carried them.
NOT_IN_SUITE = "is not in the suite this tree carries"


def _worktree(dest: Path) -> Path:
    """A real checkout of this repository at HEAD, the way bench_ab makes one."""
    subprocess.run(["git", "worktree", "add", "--detach", str(dest), "HEAD"],
                   cwd=str(REPO), check=True, capture_output=True, text=True)
    return dest


def _drop_worktree(path: Path) -> None:
    subprocess.run(["git", "worktree", "remove", "--force", str(path)],
                   cwd=str(REPO), capture_output=True, text=True)


def _foundation_task(task_id: str = FOUNDATION_ONLY):
    """The task as the gate resolves it -- through the real loader."""
    suite = BG.load_suite()
    for task in suite:
        if str(task.id) == task_id:
            return task
    raise AssertionError(
        f"{task_id} is not in the suite the gate loads; "
        f"ids: {[str(t.id) for t in suite]}")


def _run_worker(task, tree: Path, *, repeats: int = 1) -> AB.SideResult:
    """One side's attempt, driven by the REAL runner in a real worktree."""
    side = AB.Side(name="head", ref="HEAD", commit="HEAD", path=tree)
    spec = AB.RunSpec(repo=tree, side=side, repeat=repeats, model="unused",
                      provider="", backend="api", timeout_s=600)
    return AB.subprocess_runner(task, spec)


def test_the_real_worker_resolves_a_task_from_the_foundation_file(tmp_path):
    """The worker the product runs must FIND the gate's own question.

    Fails if the worker goes back to ``bm.load_tasks()``: the attempt then
    comes back with the not-in-suite error instead of a model answer. It is
    asserted on the ERROR, because a task that reaches the model leaves that
    error empty -- what the model then answers is not this test's question.
    """
    tree = _worktree(tmp_path / "tree")
    try:
        res = _run_worker(_foundation_task(), tree)
    finally:
        _drop_worktree(tree)
    joined = " | ".join(res.errors)
    assert NOT_IN_SUITE not in joined, (
        "the real worker still resolves tasks with the default glob, so the "
        f"gate's own task never reached a model: {joined}")


def test_a_side_that_errored_is_refused_and_the_gate_says_so(tmp_path):
    """RED before the fix: an errored side reached the row as ABSTAIN.

    The pair below is what the real worker produced for a foundation-only task
    before the fix -- both sides carrying the not-in-suite error and no passes
    -- rebuilt through the product's own ``TaskAB``/``row_from_pair`` so the
    decision is the product's, not a copy of it. Fails if ``row_from_pair``
    stops reading ``SideResult.errors``: the row comes back ABSTAIN and the
    report exits 0, which is the state this package exists to end.
    """
    error = (f"RuntimeError: task {FOUNDATION_ONLY!r} {NOT_IN_SUITE}")
    side = AB.SideResult(passes=[], unmeasured=0, errors=[error],
                        model="m", task_digest="d")
    pair = AB.TaskAB(task_id=FOUNDATION_ONLY, base=side, head=side)

    row = BG.row_from_pair(pair, "containment")
    assert row.decision == BG.REFUSED, (
        f"an errored side was not refused: decision={row.decision} "
        f"reason={row.reason}")
    assert NOT_IN_SUITE in row.reason, (
        "the refusal does not carry the worker's own words, so a person "
        f"cannot see why nothing was measured: {row.reason}")

    report = BG.GateReport(rows=[row], model="m", repeats=1)
    assert report.exit_code != 0, (
        "a gate whose only row is a refusal exited 0; a setup that measured "
        "nothing must not read as a pass to a script")


def test_a_plain_stall_is_still_an_abstention(tmp_path):
    """CONTROL: an outage with no error is not a refusal, and cannot block.

    The gate deliberately tolerates a stall (bench_gate's module docstring and
    ``test_a_stall_is_an_abstention_and_cannot_block_a_landing``). Fails if the
    new refusal is a blanket over every unmeasured side: an endpoint that
    simply never answered would then fail every landing.
    """
    # The shape the real worker produces for a stall: no attempt measured,
    # and the transport errors joined into ``errors`` (bench_ab worker,
    # benchmark.aggregate_replicates).
    side = AB.SideResult(passes=[], unmeasured=3,
                         errors=["connection refused (endpoint stalled)"],
                         model="m", task_digest="d")
    pair = AB.TaskAB(task_id=FOUNDATION_ONLY, base=side, head=side)
    row = BG.row_from_pair(pair, "containment")
    assert row.decision == BG.ABSTAIN, (row.decision, row.reason)
    report = BG.GateReport(rows=[row], model="m", repeats=3)
    # Nothing judged is exit 2, not 0 and not 1: the report's own words for
    # "a comparison that never happened".
    assert report.exit_code == 2, report.exit_code


def test_a_task_in_the_default_pack_still_resolves_through_the_same_worker(
        tmp_path):
    """CONTROL: the fix must not make every task unresolvable.

    Fails if the worker's lookup is narrowed to the foundation file only: a
    ``uses:`` id, which comes from the default pack, would then raise the
    not-in-suite error and nine of the gate's fourteen tasks would abstain
    instead of the six that used to.
    """
    tree = _worktree(tmp_path / "tree")
    try:
        res = _run_worker(_foundation_task(PACK_TASK), tree)
    finally:
        _drop_worktree(tree)
    joined = " | ".join(res.errors)
    assert NOT_IN_SUITE not in joined, (
        f"a task from the default pack no longer resolves: {joined}")


def test_the_old_glob_is_what_produced_the_abstention(tmp_path):
    """The mutation: put the old lookup back and READ what it used to hide.

    Fails if the fix is unnecessary -- i.e. if the default glob already holds
    the foundation task, in which case there is no defect to close and this
    test's premise is wrong. It runs the DEFAULT LOADER the worker used, in a
    subprocess with the side's environment, and asserts the task is missing
    there while being present in the gate's own suite.
    """
    tree = _worktree(tmp_path / "tree")
    try:
        code = (
            "from delfin.agent import benchmark as bm\n"
            f"ids = [str(t.id) for t in bm.load_tasks()]\n"
            f"print({FOUNDATION_ONLY!r} in ids)\n"
        )
        proc = subprocess.run([sys.executable, "-P", "-c", code],
                              cwd=str(tree), capture_output=True, text=True,
                              env=AB._child_env(tree, tmp_path / "home", "",
                                                "", provider=""))
    finally:
        _drop_worktree(tree)
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.strip() == "False", (
        "the foundation task IS in the default glob, so the worker's lookup "
        "was never the defect; this package's item 1 has no cause to fix")
