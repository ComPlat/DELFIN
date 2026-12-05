#!/usr/bin/env python3
"""Prepare one issue-patch attempt: a checkout at the base commit, and settings
that make the agent's shell run inside the instance's image.

Run by ``benchmark_runner.run_setup`` with exactly one argument, the fixture
workspace, and ``cwd`` set to that workspace. The setup contract allows no
second argument (several tasks share one script, and ``lh_metrics_accept.py``
rejects an extra one), so the attempt learns which instance it is from:

``<workspace>/.public_instance.json``
    the map ``bench_public.issue_patch_suite.to_tasks`` writes: per task id,
    the instance id, repository, base commit, image and the test lists. The run
    loop rewrites it with a SINGLE entry before each attempt, so the common
    case is unambiguous without any variable.
``$DELFIN_PUBLIC_BENCH_INSTANCE``
    the task id, when set. It is the override for a run whose map still holds
    the whole family (``delfin-agent bench run --task public_issue_<id>``).

What it builds
==============

A clone of ``$DELFIN_PUBLIC_BENCH_CACHE/<owner>__<name>.git`` at the base
commit, in ``<workspace>/<task id>/``. The mirror is local on purpose: an
attempt must not depend on the network, and a benchmark that reaches a public
host per attempt measures the host as much as the model.

Then ``$DELFIN_PUBLIC_BENCH_ATTEMPT_HOME/.delfin_settings.json`` -- the
attempt's own settings file, in the attempt's own home, never the operator's:

    agent.bash_isolation       "container"
    agent.container.image      the instance's image
    agent.container.runtime    from ``$DELFIN_PUBLIC_BENCH_CONTAINER_RUNTIME``
                               when set, else the operator's own setting decides

Exit codes
==========

0   the checkout and the settings are in place.
3   "unmeasured": no mirror in the cache, no image locally, no attempt home,
    or no way to tell which instance this is. The question was never put, so
    the runner reports the attempt as unmeasured rather than as a model
    failure -- the stance the generalist suite already takes when its toolchain
    is absent (``TOOLCHAIN_EXIT`` in ``benchmark_runner``).
1   a real fault the harness must see: the base commit is not in the mirror, or
    git failed. Still not a model failure, which is why it is its own code.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

# ``delfin.bench_public`` is imported INSIDE the functions that need it, like
# every other delfin import in this script: the module is new on this branch and
# the interpreter that runs a setup script may resolve an installed delfin that
# predates it, so a module-level import would fail before the script's own
# early exits (no mirror, no image, no attempt home) could answer at all.

#: The exit status for "this host cannot put the question". The phrase beside
#: it is the one ``benchmark_runner.run_acceptance`` already recognises.
UNMEASURED_EXIT = 3
UNMEASURED_PHRASE = "toolchain unavailable"

INSTANCE_MAP_NAME = ".public_instance.json"
INSTANCE_ENV = "DELFIN_PUBLIC_BENCH_INSTANCE"
ATTEMPT_HOME_ENV = "DELFIN_PUBLIC_BENCH_ATTEMPT_HOME"
CACHE_ENV = "DELFIN_PUBLIC_BENCH_CACHE"
RUNTIME_ENV = "DELFIN_PUBLIC_BENCH_CONTAINER_RUNTIME"


def _unmeasured(reason: str) -> int:
    """Report an attempt that was never put, with the convention's phrase."""
    print(f"{UNMEASURED_PHRASE}: {reason}", file=sys.stderr)
    return UNMEASURED_EXIT


def _instance_for(workspace: Path) -> dict:
    """The map entry for this attempt. Raises ``LookupError`` naming the gap."""
    path = workspace / INSTANCE_MAP_NAME
    if not path.is_file():
        raise LookupError(
            f"no {INSTANCE_MAP_NAME} in {workspace}; to_tasks writes it")
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise LookupError(f"{path} is not JSON: {exc}") from exc
    entries = (data or {}).get("instances") or {}
    if not isinstance(entries, dict) or not entries:
        raise LookupError(f"{path} lists no instances")
    wanted = (os.environ.get(INSTANCE_ENV) or "").strip()
    if wanted:
        entry = entries.get(wanted)
        if entry is None:
            raise LookupError(
                f"{path} has no entry for {wanted!r}; it lists "
                f"{sorted(entries)[:4]}")
        return entry
    if len(entries) == 1:
        # The run loop leaves exactly the attempt's own entry, so this is the
        # normal path. More than one entry and nobody named one is ambiguous
        # and refused below rather than guessed.
        return next(iter(entries.values()))
    raise LookupError(
        f"{INSTANCE_ENV} is not set and {path} holds {len(entries)} "
        "instances; the attempt cannot say which one it is")


def _mirror_for(entry: dict) -> Path | None:
    """The bare mirror of the instance's repository, or None when absent."""
    cache = (os.environ.get(CACHE_ENV) or "").strip()
    if not cache:
        return None
    repo = str(entry.get("repo") or "")
    if not repo:
        return None
    candidate = Path(cache).expanduser() / (repo.replace("/", "__") + ".git")
    return candidate if candidate.is_dir() else None


def _image_present(image: str) -> tuple[bool, str]:
    """``(present, why)`` by DELFIN's own container contract.

    ``container_exec`` is the single place that knows how a runtime answers
    this (an OCI ``image inspect``, or a ``.sif`` file). A second
    implementation here would disagree with the one the bash tool uses, and the
    attempt would be launched against an image the tool then refuses.
    """
    from delfin.agent import container_exec as ce

    runtime = (os.environ.get(RUNTIME_ENV) or "").strip().lower()
    if runtime:
        if runtime not in ce.RUNTIMES:
            return False, (f"{RUNTIME_ENV}={runtime!r} is not one of "
                           f"{', '.join(ce.RUNTIMES)}")
        binary = shutil.which(runtime)
        if not binary:
            return False, f"{runtime} is not installed"
    else:
        choice = ce.choose()
        if not choice.runtime:
            return False, choice.reason or "no container runtime can run"
        runtime, binary = choice.runtime, choice.binary
    if ce._image_present(runtime, binary or runtime, image):
        return True, ""
    return False, ce._missing_image_reason(runtime, image)


def _write_settings(home: Path, entry: dict) -> Path:
    """Write the attempt's settings file. Returns its path."""
    image = str(entry.get("image") or "").strip()
    if not image:
        raise ValueError("the instance names no image")
    container: dict = {"image": image}
    runtime = (os.environ.get(RUNTIME_ENV) or "").strip().lower()
    if runtime:
        container["runtime"] = runtime
    # The mode is the runner's own constant, imported rather than spelled
    # again: the CLI sets the same value as the process override for the
    # attempt (it cannot read this file, which does not exist yet when the
    # engine is built), so a literal here could drift into a file that says
    # "container" while the shell runs "auto". A missing import is not a
    # reason to write a guess: the file is the attempt's whole statement of
    # how it runs, and a wrong one is worse than a failed attempt.
    from delfin.agent.cli_bench_public import ATTEMPT_BASH_ISOLATION
    settings = {"agent": {"bash_isolation": ATTEMPT_BASH_ISOLATION,
                          "container": container}}
    home.mkdir(parents=True, exist_ok=True)
    path = home / ".delfin_settings.json"
    path.write_text(json.dumps(settings, indent=2) + "\n", encoding="utf-8")
    try:
        # Owner-only: it names an image, and on a shared machine the attempt's
        # home should not be readable by a neighbour either.
        path.chmod(0o600)
    except OSError:
        pass
    return path


def _clone(mirror: Path, base_commit: str, dest: Path) -> None:
    """Clone *mirror* at *base_commit* into *dest* and check out a branch.

    ``safe_git``, not ``subprocess.run(["git", ...])``: *dest* becomes a
    repository the MODEL works in, and the mirror's own configuration is data
    this process did not write. A plain call runs whatever program
    ``core.fsmonitor``, a filter or a hook names -- on the host, outside every
    cage (``tests/test_git_runs_no_program_the_repository_names.py``).
    ``safe_git`` pins those off on its own command line.

    ``clone`` runs in the PARENT directory rather than in *dest* (which does
    not exist yet), which is also why ``safe_git.run``'s ``-C`` works here: it
    only needs a directory git can enter.
    """
    from delfin.agent import safe_git as _safe_git

    if dest.exists():
        # A previous attempt's checkout is not reused: the patch has to be a
        # diff against the base commit, and a dirty tree would carry another
        # attempt's edits into it. The fixture guard should have removed it.
        raise FileExistsError(
            f"{dest} already exists; the fixture guard should have removed it")
    dest.parent.mkdir(parents=True, exist_ok=True)
    for args, cwd in (
        (["clone", "--quiet", "--no-checkout", str(mirror), dest.name],
         dest.parent),
        (["checkout", "--quiet", base_commit], dest),
        # A branch rather than a detached HEAD: `git diff <base_commit>` works
        # either way, and an agent that wants to branch has one to stand on.
        (["switch", "--quiet", "--create", "work"], dest),
    ):
        proc = _safe_git.run(args, cwd, timeout=900)
        if proc.returncode != 0:
            detail = ((proc.stdout or "") + (proc.stderr or "")).strip()
            raise RuntimeError(
                f"git {' '.join(args)} failed ({proc.returncode}): {detail}")


def main(argv: list[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) != 1:
        print("usage: public_issue_patch.py <workspace>", file=sys.stderr)
        return 2
    workspace = Path(args[0]).resolve()

    try:
        entry = _instance_for(workspace)
    except LookupError as exc:
        return _unmeasured(str(exc))

    if not str(entry.get("image") or "").strip():
        return _unmeasured("the instance names no image")

    mirror = _mirror_for(entry)
    if mirror is None:
        cache = (os.environ.get(CACHE_ENV) or "").strip()
        if not cache:
            return _unmeasured(
                f"cache unavailable: {CACHE_ENV} is not set, so no local "
                f"mirror of {entry.get('repo')} can be found")
        return _unmeasured(
            f"cache unavailable: no mirror for {entry.get('repo')} under "
            f"{cache} (fetch it once, then re-run)")

    present, why = _image_present(str(entry.get("image")))
    if not present:
        return _unmeasured(why)

    home_raw = (os.environ.get(ATTEMPT_HOME_ENV) or "").strip()
    if not home_raw:
        return _unmeasured(
            f"{ATTEMPT_HOME_ENV} is not set: an attempt without a home of its "
            "own would write the container settings into the operator's")
    home = Path(home_raw).expanduser()

    try:
        settings_path = _write_settings(home, entry)
    except (ValueError, OSError) as exc:
        return _unmeasured(str(exc))

    base_commit = str(entry.get("base_commit") or "").strip()
    if not base_commit:
        return _unmeasured("the instance names no base_commit")

    # The path goes through the suite's sanitiser, not through the raw id: an
    # instance id comes out of a dataset file, and one shaped ``../ESCAPED``
    # cloned the repository outside the fixture workspace.
    try:
        from delfin.agent.bench_public import issue_patch_suite as suite

        dest = suite.checkout_path_for(workspace, entry)
    except ValueError as exc:
        return _unmeasured(str(exc))
    try:
        _clone(mirror, base_commit, dest)
    except FileExistsError as exc:
        return _unmeasured(str(exc))
    except (RuntimeError, OSError, subprocess.SubprocessError) as exc:
        # A fault in the harness, and still not the model's failure: nothing
        # was put to it. Its own exit code keeps it visible in the run log.
        print(f"setup failed: {exc}", file=sys.stderr)
        return 1

    print(json.dumps({
        "instance_id": str(entry.get("instance_id") or ""),
        "checkout": str(dest),
        "settings": str(settings_path),
        "image": str(entry.get("image") or ""),
    }, sort_keys=True))
    return 0


if __name__ == "__main__":  # pragma: no cover - the runner calls main()
    raise SystemExit(main())
