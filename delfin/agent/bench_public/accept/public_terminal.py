"""The verdict for one terminal-task attempt.

The task's own ``tests/`` run INSIDE the attempt's container, against the
machine the agent worked on, and their exit status is the score:

* exit 0                       → ``1.0``  (the task passed)
* exit non-zero                → ``0.0``  (the task failed)
* the runtime could not run it → ``None`` (unmeasured)

The third case is the one that matters. ``OSError`` (no runtime binary, a
permission error) and the runtime's own exit 125 (unknown option, missing
image, daemon down) say nothing about the agent. Folding them into ``0.0``
reports an infrastructure fault as a model regression, and a benchmark that
does that cannot measure a regression at all.

A test file that exits 0 because it collected nothing is the same problem in
another shape, so an empty ``tests/`` directory is refused before the run:
there is nothing there that could have failed.
"""

from __future__ import annotations

import os

from dataclasses import dataclass
from pathlib import Path

from ..setup import public_terminal as _setup


@dataclass(frozen=True)
class Verdict:
    """One task's score, with the reason a person reads."""

    score: float | None
    reason: str = ""
    exit_code: int | None = None

    @property
    def unmeasured(self) -> bool:
        return self.score is None

    @property
    def passed(self) -> bool:
        return self.score == 1.0


def test_command(runtime: str) -> list[str]:
    """The command that runs the task's tests inside the container.

    ``pytest -q`` and not ``python -m pytest``: a task's image is its own,
    and the console script is what its ``tests/`` were written against.

    The tests run from ``/tests`` — a copy staged into the container AFTER
    the agent step — never from ``/work``: the agent must not be able to
    load a ``conftest.py`` into the run, plant a ``pytest.ini`` that
    rewrites the collection, or empty the item list and force the exit
    code. ``--rootdir``/``--confcutdir`` pin pytest to the staged copy;
    ``-p no:cacheprovider`` and ``PYTHONDONTWRITEBYTECODE=1`` keep the run
    from writing into either tree.
    """
    return ["pytest", "-q",
            "-p", "no:cacheprovider",
            "--rootdir=/tests", "--confcutdir=/tests",
            "/tests"]


def accept(task, workdir: Path, *, runtime: str = "auto",
           timeout_s: float = 1800.0) -> Verdict:
    """Run ``task.tests_dir`` inside the container and map the exit code.

    ``workdir`` is the attempt's work directory — the host side of the bind
    mount the agent edited. The task's ``tests/`` are copied INTO the
    attempt container (``docker cp``) after the agent step, so pytest sees
    the tree the agent worked on at ``/work`` and runs its own tests from
    ``/tests``, which the agent never had write access to.
    """
    tests_dir = Path(task.tests_dir)
    if not tests_dir.is_dir():
        return Verdict(None, f"the task has no tests directory ({tests_dir})")
    if not any(tests_dir.iterdir()):
        return Verdict(None, f"the task's tests directory is empty ({tests_dir})")

    chosen = _setup.choose_runtime(runtime)
    if not chosen:
        return Verdict(None, f"no container runtime ({runtime!r}) on this host")

    workdir = Path(workdir)
    staged = workdir / tests_dir.name
    try:
        if staged.resolve() != tests_dir.resolve():
            _copy_tree(tests_dir, staged)
    except OSError as exc:
        return Verdict(None, f"the task's tests could not be staged: {exc}")

    # Stage the tests INTO the container from the private work dir copy.
    # The agent has already run; this copy is what pytest reads, and no
    # conftest.py under /work reaches it.
    container_name = _setup.attempt_container_name(workdir)
    copy_in = _setup.copy_in_argv(chosen, container_name, staged, "/tests")
    code, out = _setup.run_argv(copy_in, env=None, timeout_s=timeout_s)
    if code != 0:
        return Verdict(None, f"the task's tests could not be staged into "
                             f"the container (exit {code}): "
                             f"{out.strip()[-400:]}", exit_code=code)

    argv = _setup.exec_argv(chosen, container_name, test_command(chosen),
                            workdir="/tests")
    # Merge, never replace: run_argv's env is the child's WHOLE environment,
    # so passing only the flag would strip PATH and the runtime could not
    # be found at all.
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    code, out = _setup.run_argv(argv, env=env, timeout_s=timeout_s)
    if code in (126, 127) or code == _setup.RUNTIME_REFUSED_EXIT:
        return Verdict(None, f"the runtime could not run the tests "
                             f"(exit {code}): {out.strip()[-400:]}",
                       exit_code=code)
    if code == 0:
        return Verdict(1.0, "the task's tests passed", exit_code=0)
    return Verdict(0.0, f"the task's tests failed (exit {code}): "
                        f"{out.strip()[-400:]}", exit_code=code)


def _copy_tree(source: Path, destination: Path) -> None:
    """Copy ``source`` into ``destination``, replacing what is there."""
    import shutil

    if destination.exists():
        shutil.rmtree(destination)
    shutil.copytree(source, destination)


__all__ = ["Verdict", "accept", "test_command"]
