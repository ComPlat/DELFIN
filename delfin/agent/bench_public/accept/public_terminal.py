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
    and the console script is what its ``tests/`` were written against. The
    directory is the attempt workdir, so the tests see the tree the agent
    edited and nothing of the harness's.
    """
    return ["pytest", "-q", "/work"]


def accept(task, workdir: Path, *, runtime: str = "auto",
           timeout_s: float = 1800.0) -> Verdict:
    """Run ``task.tests_dir`` inside the container and map the exit code.

    ``workdir`` is the attempt's work directory — the host side of the bind
    mount the agent edited. The task's ``tests/`` are copied into it under
    their own name before the run, so the tests command sees them at
    ``/work/tests`` whatever the agent did to the rest of the tree.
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

    argv = _setup.attempt_argv(
        chosen, task.image, test_command(chosen),
        mounts=((str(workdir), _setup.WORKDIR, "rw"),),
    )
    code, out = _setup.run_argv(argv, env=None, timeout_s=timeout_s)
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
