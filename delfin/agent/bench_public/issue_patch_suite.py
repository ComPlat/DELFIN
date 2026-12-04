"""An external instance file becomes ordinary benchmark tasks.

The input is a JSONL (or JSON) file of *instances*: one bug report against one
public repository at one commit. Each becomes a :class:`~delfin.agent.benchmark.Task`
that the existing runner already knows how to execute -- the runner builds the
attempt, runs ``setup`` before the turn and the acceptance script after it, and
snapshots and restores the fixture workspace around the whole thing. Nothing in
the runner changes.

The instance fields (all read here, unknown ones kept in ``Instance.extra``)::

    instance_id         stable id; the task id is ``public_issue_<instance_id>``
    repo                ``<owner>/<name>`` -- the mirror is
                        ``$DELFIN_PUBLIC_BENCH_CACHE/<owner>__<name>.git``
    base_commit         the commit the patch has to be a diff against
    problem_statement   the text the model is asked to fix
    image               the container image the repository's own tests run in
    FAIL_TO_PASS        test files or test ids that must start passing
    PASS_TO_PASS        test files or test ids that must keep passing

Fields the file carries beyond these are kept in ``Instance.extra``, not
 dropped: a harness that needs one of its own fields must not lose it on the
 way through DELFIN.

**The dataset is input, never content.** This module commits no problem
statement, no repository name and no instance id: it reads them at run time and
injects one fixed, short English header (``PROMPT_HEADER``) in front of the
problem statement. ``LICENSE_GUARD.md`` rule family 0 is the reason.

Subset drawing
--------------

:func:`select_subset` sorts by instance id before drawing and uses a
``random.Random(seed)`` of its own, so the same file, seed and n give the same
subset on any machine and any Python that keeps ``random.sample`` stable. A
selection that depended on file order would make two arms of a comparison two
different samples without saying so.
"""

from __future__ import annotations

import json
import random
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable

from ..benchmark import Task

#: The task class. It decides the fixture workspace (``workspace_for``), so it
#: is a constant here and a branch there -- one word, one place each.
TASK_CLASS = "public_issue_patch"

#: The committed part of the prompt: a fixed, short English preamble naming
#: what the attempt is and what it must not do. It is deliberately free of any
#: repository or instance text -- those arrive in the instance file.
PROMPT_HEADER = (
    "You are in a checkout of a public repository at a specific commit. A bug "
    "report follows. Fix the reported behaviour by editing the repository's "
    "source files. Do not push, do not open a pull request, and do not send "
    "anything over the network. Leave the fix as uncommitted changes in the "
    "working tree; the diff of your changes is what is collected."
)

#: Where the fixture workspace keeps the instance map ``to_tasks`` writes. The
#: setup script reads it; a name here and a name there would be two contracts.
INSTANCE_MAP_NAME = ".public_instance.json"

#: The environment variable the run loop exports for the length of one attempt
#: so the setup script knows WHICH instance this attempt is. One workspace
#: serves the whole task family, and the runner passes the setup script exactly
#: one argument (the workspace), never the task id.
INSTANCE_ENV = "DELFIN_PUBLIC_BENCH_INSTANCE"

#: The attempt home the run loop hands an attempt, and the setup script writes
#: the attempt's settings into. The script refuses to write anywhere else: the
#: operator's own ``~/.delfin_settings.json`` is not a benchmark's to edit.
ATTEMPT_HOME_ENV = "DELFIN_PUBLIC_BENCH_ATTEMPT_HOME"

#: Where the mirrors live: ``$DELFIN_PUBLIC_BENCH_CACHE/<owner>__<name>.git``.
CACHE_ENV = "DELFIN_PUBLIC_BENCH_CACHE"

#: Where the prediction JSONL is appended: one line per attempt, in the shape
#: the external harness reads.
PREDICTIONS_ENV = "DELFIN_PUBLIC_BENCH_PREDICTIONS"

#: Budgets. An issue-patch attempt reads a repository, runs its tests and
#: writes a patch; the defaults are what the protocol in ``experiments/``
#: commits to unless the caller overrides them.
DEFAULT_MAX_TOOL_CALLS = 150
DEFAULT_MAX_DURATION_S = 2400.0
DEFAULT_MAX_COST_USD = 5.0

_SETUP_SCRIPT = "public_issue_patch.py"
_ACCEPT_SCRIPT = "public_issue_patch.py"


@dataclass(frozen=True)
class Instance:
    """One bug report against one repository at one commit."""

    instance_id: str
    repo: str
    base_commit: str
    problem_statement: str
    image: str = ""
    fail_to_pass: tuple[str, ...] = ()
    pass_to_pass: tuple[str, ...] = ()
    #: Fields the file carried that this module does not name. Kept so a
    #: harness field survives a trip through DELFIN; nothing product-side
    #: reads them, and that is stated rather than implied.
    extra: dict[str, Any] = field(default_factory=dict)


def _first(raw: dict, *names: str) -> str:
    for name in names:
        value = raw.get(name)
        if value is not None and str(value).strip():
            return str(value).strip()
    return ""


def _as_list(value: Any) -> tuple[str, ...]:
    """A list of strings from a list, a comma-separated string, or nothing."""
    if value is None:
        return ()
    if isinstance(value, str):
        text = value.strip()
        if not text:
            return ()
        if text.startswith("["):
            try:
                value = json.loads(text)
            except json.JSONDecodeError:
                value = text
        else:
            return tuple(p.strip() for p in text.split(",") if p.strip())
    if isinstance(value, (list, tuple, set)):
        out: list[str] = []
        for item in value:
            text = str(item).strip()
            # A harness that ships ``["path::test_name"]`` wants the FILE for
            # the patch check; the id is kept whole.
            if text:
                out.append(text)
        return tuple(out)
    return (str(value).strip(),) if str(value).strip() else ()


_KNOWN = frozenset({
    "instance_id", "id", "repo", "base_commit", "base_commit_sha",
    "problem_statement", "image", "image_name", "FAIL_TO_PASS",
    "PASS_TO_PASS", "fail_to_pass", "pass_to_pass",
})


def _coerce_instance(raw: dict) -> Instance:
    """One instance from one row. Raises ``ValueError`` naming what is absent."""
    instance_id = _first(raw, "instance_id", "id")
    if not instance_id:
        raise ValueError("instance row has no instance_id")
    repo = _first(raw, "repo")
    if not repo:
        raise ValueError(f"instance {instance_id!r} has no repo")
    base = _first(raw, "base_commit", "base_commit_sha")
    if not base:
        raise ValueError(f"instance {instance_id!r} has no base_commit")
    extra = {k: v for k, v in raw.items() if k not in _KNOWN}
    return Instance(
        instance_id=instance_id,
        repo=repo,
        base_commit=base,
        problem_statement=_first(raw, "problem_statement"),
        image=_first(raw, "image", "image_name"),
        fail_to_pass=_as_list(raw.get("FAIL_TO_PASS",
                                      raw.get("fail_to_pass"))),
        pass_to_pass=_as_list(raw.get("PASS_TO_PASS",
                                      raw.get("pass_to_pass"))),
        extra=extra,
    )


def load_instances(path: Path | str) -> list[Instance]:
    """Every instance in *path*: JSONL by default, JSON when the file is one.

    A JSON file may be a list of instances or an object holding them under
    ``instances`` (a wrapper shape several harnesses use). A row that cannot be
    read is NOT skipped silently -- an instance that disappears between the
    file and the run turns a small sample into a smaller one without saying so.
    """
    p = Path(path).expanduser()
    text = p.read_text(encoding="utf-8")
    stripped = text.lstrip()
    rows: list[dict] = []
    if stripped.startswith("[") or stripped.startswith("{"):
        try:
            data = json.loads(text)
        except json.JSONDecodeError:
            data = None
        if isinstance(data, list):
            rows = [r for r in data if isinstance(r, dict)]
        elif isinstance(data, dict):
            inner = data.get("instances")
            rows = [r for r in inner if isinstance(r, dict)] \
                if isinstance(inner, list) else [data]
        else:
            data = None
        if data is None:
            rows = []
    if not rows:
        for number, line in enumerate(text.splitlines(), 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            try:
                row = json.loads(line)
            except json.JSONDecodeError as exc:
                raise ValueError(
                    f"{p}:{number} is not a JSON instance row: {exc}") from exc
            if isinstance(row, dict):
                rows.append(row)
    return [_coerce_instance(row) for row in rows]


def select_subset(instances: Iterable[Instance], seed: int,
                  n: int) -> list[Instance]:
    """A deterministic subset of *n* instances (all of them when n <= 0).

    Sorted by instance id before drawing, so the subset depends on the file's
    CONTENT and the seed and never on the file's line order. Drawn from a
    ``random.Random(seed)`` of this call's own: no global RNG is touched, so a
    caller's other draws cannot move the sample.
    """
    ordered = sorted(instances, key=lambda i: i.instance_id)
    want = int(n)
    if want <= 0 or want >= len(ordered):
        return ordered
    rng = random.Random(int(seed))
    picked = rng.sample(ordered, want)
    return sorted(picked, key=lambda i: i.instance_id)


def task_id_for(instance: Instance) -> str:
    """The benchmark task id of one instance.

    Prefixed so a run file says at a glance which suite produced a row, and
    stable so two arms of a comparison key on the same id.
    """
    raw = str(instance.instance_id)
    safe = "".join(ch if (ch.isalnum() or ch in "-_.") else "-" for ch in raw)
    return f"public_issue_{safe.strip('-') or 'instance'}"


def checkout_name_for(entry: dict) -> str:
    """The directory name one attempt's checkout takes, under the workspace.

    Every path the setup and acceptance scripts build goes through here and
    through :func:`checkout_path_for` below, and the name is
    :func:`task_id_for`'s -- the same id the run row and the instance map key
    on, sanitised the same way.

    It used to be ``entry["task_id"] or entry["instance_id"]`` verbatim: an
    instance id is a STRING FROM A DATASET FILE, and one shaped ``../ESCAPED``
    made the setup clone the repository outside the fixture workspace, into
    the run's own directory. The id is data, so it is not trusted with a path
    component. A ``task_id`` the map carries wins when it is one this suite
    issued (``task_id_for``'s own prefix); anything else is rebuilt from the
    instance id, so a hand-written map cannot reintroduce a travelled name.
    """
    named = str(entry.get("task_id") or "").strip()
    if named.startswith("public_issue_") and _is_one_path_component(named):
        return named
    raw = str(entry.get("instance_id") or named or "").strip()
    if not raw:
        return "public_issue_instance"
    return task_id_for(Instance(instance_id=raw, repo="", base_commit="",
                                problem_statement=""))


def _is_one_path_component(name: str) -> bool:
    """True when *name* is a single, harmless directory name."""
    return bool(name) and name not in (".", "..") and "/" not in name \
        and "\\" not in name and "\x00" not in name


def checkout_path_for(workspace: Path | str, entry: dict) -> Path:
    """``<workspace>/<checkout_name_for(entry)>``, refused if it escapes.

    The second half of the guard: even with a sanitised name, the resolved
    path must still be the workspace itself plus one component, or the
    caller gets ``ValueError``. Refusing rather than clamping, because a
    caller that got here has a workspace and an entry that disagree, and
    quietly building a different path would place a checkout somewhere the
    acceptance script does not look.
    """
    ws = Path(workspace).expanduser().resolve()
    name = checkout_name_for(entry)
    if not _is_one_path_component(name):
        raise ValueError(
            f"the instance names a checkout that is not one directory name: "
            f"{name!r}")
    path = ws / name
    try:
        resolved = path.resolve()
    except (OSError, RuntimeError) as exc:
        raise ValueError(f"cannot resolve {path}: {exc}") from exc
    if resolved.parent != ws:
        raise ValueError(
            f"{path} resolves to {resolved}, which is outside the workspace "
            f"{ws}; the instance id is not trusted with a path component")
    return path


def mirror_path(cache_dir: Path | str, repo: str) -> Path:
    """The bare mirror of *repo* under *cache_dir*.

    ``<owner>__<name>.git``: one directory per repository, and the owner stays
    in the name so two owners with one repository name do not collide.
    """
    return Path(cache_dir).expanduser() / (str(repo).replace("/", "__") + ".git")


def to_tasks(
    instances: Iterable[Instance],
    *,
    cache_dir: Path | str,
    image_name_fn: Callable[[Instance], str] | None = None,
    workspace: Path | str | None = None,
    max_tool_calls: int = DEFAULT_MAX_TOOL_CALLS,
    max_duration_s: float = DEFAULT_MAX_DURATION_S,
    max_cost_usd: float = DEFAULT_MAX_COST_USD,
) -> list[Task]:
    """One :class:`Task` per instance, plus the instance map the setup reads.

    *workspace* is the fixture workspace the runner will hand each attempt.
    ``None`` resolves it the way the runner does
    (``benchmark_runner.workspace_for`` from the current directory), so a
    product caller does not have to know the layout and a test can pass its own.

    The map written into the workspace is what the setup script reads. It is a
    MAP keyed by task id rather than one file per instance because one
    workspace serves the whole family: the run loop names the instance for the
    length of an attempt (``INSTANCE_ENV``), and the setup script reads that
    entry.
    """
    items = list(instances)
    ws = Path(workspace) if workspace is not None else _default_workspace()
    # The image is resolved HERE and written into the map, because the Task
    # carries no container field and inventing one would be a second contract.
    # The setup script reads it from the map, which is where an instance's own
    # fields already live.
    images = {
        inst.instance_id: (image_name_fn(inst) if image_name_fn is not None
                           else (inst.image or ""))
        for inst in items
    }
    write_instance_map(ws, items, images)
    tasks: list[Task] = []
    for inst in items:
        tasks.append(Task(
            id=task_id_for(inst),
            task_class=TASK_CLASS,
            mode="solo",
            permission_mode="acceptEdits",
            prompt=_prompt_for(inst),
            setup=_SETUP_SCRIPT,
            verify=_ACCEPT_SCRIPT,
            max_tool_calls=int(max_tool_calls),
            max_duration_s=float(max_duration_s),
            max_cost_usd=float(max_cost_usd),
        ))
    return tasks


def _prompt_for(instance: Instance) -> str:
    """The header and the problem statement. Nothing else of the dataset."""
    body = str(instance.problem_statement or "").strip()
    if not body:
        return PROMPT_HEADER
    return f"{PROMPT_HEADER}\n\n{body}"


def _default_workspace() -> Path:
    from ..benchmark_runner import workspace_for

    ws = workspace_for(Path.cwd(), task_class=TASK_CLASS)
    if ws is None:
        raise ValueError(
            f"no fixture workspace for task class {TASK_CLASS!r}: the setup "
            "script would be started with a cwd that does not exist")
    return Path(ws)


def instance_payload(instance: Instance, image: str) -> dict[str, Any]:
    """What the setup script needs about one instance, and nothing more."""
    return {
        "instance_id": instance.instance_id,
        "repo": instance.repo,
        "base_commit": instance.base_commit,
        "image": image,
        "fail_to_pass": list(instance.fail_to_pass),
        "pass_to_pass": list(instance.pass_to_pass),
    }


def write_instance_map(workspace: Path | str, instances: Iterable[Instance],
                       images: dict[str, str] | None = None) -> Path:
    """Write the map the setup and acceptance scripts read; return its path.

    ``images`` overrides an instance's image by ``instance_id`` (a caller whose
    image comes from somewhere other than the file). The map is keyed by TASK
    id, because that is what ``$DELFIN_PUBLIC_BENCH_INSTANCE`` carries.
    """
    ws = Path(workspace)
    if not ws.is_dir():
        raise ValueError(f"fixture workspace {ws} does not exist")
    overrides = images or {}
    payload = {"instances": {
        task_id_for(inst): instance_payload(
            inst, overrides.get(inst.instance_id, inst.image or ""))
        for inst in instances
    }}
    path = ws / INSTANCE_MAP_NAME
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n",
                    encoding="utf-8")
    return path


__all__ = [
    "ATTEMPT_HOME_ENV",
    "CACHE_ENV",
    "DEFAULT_MAX_COST_USD",
    "DEFAULT_MAX_DURATION_S",
    "DEFAULT_MAX_TOOL_CALLS",
    "INSTANCE_ENV",
    "INSTANCE_MAP_NAME",
    "Instance",
    "PREDICTIONS_ENV",
    "PROMPT_HEADER",
    "TASK_CLASS",
    "instance_payload",
    "load_instances",
    "mirror_path",
    "select_subset",
    "task_id_for",
    "to_tasks",
    "write_instance_map",
]
