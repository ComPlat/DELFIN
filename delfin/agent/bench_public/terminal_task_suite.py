"""Terminal-task suite adapter.

A task directory in the terminal-task format holds

* an instruction file — ``instruction.md`` or ``instruction.txt``,
* ``environment.json`` — the container image and its environment, and
* ``tests/`` — the task's own tests, run INSIDE the container.

``load_tasks`` reads a root of such directories; ``select_subset`` picks a
deterministic subset for a seed; ``to_tasks`` turns them into the benchmark's
own ``Task`` records with ``task_class="public_terminal"``, so the existing
bench runner, ``bench list`` and the history store see them without a runner
side of their own.

Why ``verify`` stays empty
--------------------------
``Task.verify`` is a script run against the finished WORKSPACE. For a
terminal task the work to check is inside the attempt's container — the
whole point of the format is that the agent changed a machine, not a
checkout. The verdict comes from ``accept.public_terminal`` after the turn,
which runs the task's ``tests/`` in that same container. A workspace-side
verify script here would grade the wrong tree and would pass a task whose
tests never ran.

Why a directory with any piece missing is skipped
-------------------------------------------------
A task without ``environment.json`` cannot get a container, and one without
``tests/`` can never be scored. Both would load as an attempt whose outcome
is "unmeasured" for a reason that has nothing to do with the model, so they
are not tasks at all — ``load_tasks`` leaves them out and says so through
the returned list rather than half-loading them.
"""

from __future__ import annotations

import json
import random
from dataclasses import dataclass, field
from pathlib import Path

#: The bench ``task_class`` these records carry. Re-exported by the package
#: ``__init__``; both spell it once here.
TASK_CLASS = "public_terminal"

#: Instruction filenames, in the order they are tried. A directory holding
#: both is read from the first, which is the documented one.
_INSTRUCTION_NAMES = ("instruction.md", "instruction.txt")
_ENVIRONMENT_NAME = "environment.json"
_TESTS_DIRNAME = "tests"


@dataclass(frozen=True)
class TerminalTask:
    """One terminal-format task directory."""

    id: str
    instruction: str
    environment: dict = field(default_factory=dict)
    tests_dir: Path = Path()
    path: Path = Path()

    @property
    def image(self) -> str:
        """The container image the attempt runs in (``environment.json``)."""
        value = self.environment.get("image") or self.environment.get("dockerfile")
        return str(value or "")

    def environment_fingerprint(self) -> str:
        """Stable text of the environment spec, for a run's record.

        Sorted keys and a plain JSON dump: two runs whose fingerprint differs
        ran different environments, and that must be visible in the record
        without reading the file back.
        """
        return json.dumps(self.environment, sort_keys=True, ensure_ascii=True)


def load_tasks(root: Path | str) -> list[TerminalTask]:
    """Load every task directory directly under ``root``.

    Directories are considered in name order so two runs over the same root
    see the same list; a directory missing the instruction file,
    ``environment.json`` or ``tests/`` is skipped, as is one whose
    ``environment.json`` is not a JSON object.
    """
    root = Path(root)
    if not root.is_dir():
        return []
    out: list[TerminalTask] = []
    for task_dir in sorted(p for p in root.iterdir() if p.is_dir()):
        instruction = next(
            (task_dir / name for name in _INSTRUCTION_NAMES
             if (task_dir / name).is_file()),
            None,
        )
        env_path = task_dir / _ENVIRONMENT_NAME
        tests_dir = task_dir / _TESTS_DIRNAME
        if instruction is None or not env_path.is_file() or not tests_dir.is_dir():
            continue
        try:
            environment = json.loads(env_path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError, UnicodeDecodeError):
            continue
        if not isinstance(environment, dict):
            continue
        try:
            text = instruction.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        out.append(
            TerminalTask(
                id=task_dir.name,
                instruction=text,
                environment=environment,
                tests_dir=tests_dir,
                path=task_dir,
            )
        )
    return out


def select_subset(tasks: list[TerminalTask], seed: int, n: int) -> list[TerminalTask]:
    """``n`` tasks drawn deterministically from ``tasks`` for one ``seed``.

    ``random.Random(seed)`` and not the module-level RNG: a subset that
    depends on what else drew random numbers first is not reproducible from
    the seed a protocol records. Fewer than ``n`` tasks available returns all
    of them; ``n <= 0`` returns none, which is a caller error the bench
    reports as an empty round rather than running everything.
    """
    if n <= 0:
        return []
    if n >= len(tasks):
        return list(tasks)
    rng = random.Random(seed)
    return rng.sample(list(tasks), n)


def to_tasks(tasks: list[TerminalTask], *, mode: str = "solo",
             max_duration_s: float = 1800.0) -> list:
    """Benchmark ``Task`` records for ``tasks``, ``task_class="public_terminal"``.

    ``max_duration_s`` is deliberately large: a terminal task is a whole
    editing session in a container, and the packaged suite's 60 s default
    would score every one of them as a timeout.
    """
    from delfin.agent.benchmark import Task

    return [
        Task(
            id=task.id,
            task_class=TASK_CLASS,
            mode=mode,
            prompt=task.instruction,
            max_duration_s=max_duration_s,
        )
        for task in tasks
    ]


__all__ = [
    "TASK_CLASS",
    "TerminalTask",
    "load_tasks",
    "select_subset",
    "to_tasks",
]
