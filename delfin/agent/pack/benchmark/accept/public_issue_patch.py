#!/usr/bin/env python3
"""Collect an issue-patch attempt's diff as one prediction line.

Run by ``benchmark_runner.run_acceptance`` with exactly one argument, the
fixture workspace. It does not judge whether the patch is CORRECT -- that is
the external harness's answer, read back by ``bench_public.report``. What it
does is produce the artefact in the shape the harness reads, and record one
honest signal beside it.

What a patch that does not resolve looks like here
==================================================

An attempt that edits the very tests the instance says must start passing has
not fixed anything: the harness would see the listed tests pass and would be
right about the test, wrong about the code. Such a patch is still recorded --
dropping it would remove the attempt from the denominator the harness's
resolved rate is computed over -- but it prints ``QUALITY: 0``.

The test-file comparison is by PATH: a ``FAIL_TO_PASS`` entry is either a test
id (``tests/test_x.py::test_y``) or a path; the part before ``::`` is the file,
and a patch that touches that file is the benchmark-gaming case.

Output
======

One JSON line appended to ``$DELFIN_PUBLIC_BENCH_PREDICTIONS``::

    {"instance_id": ..., "model_patch": ..., "model_name_or_path": ...}

``QUALITY: 100`` when a non-empty patch touches no test file the instance
lists, ``QUALITY: 0`` when the patch is empty or edits one of them. Both cases
are RECORDED: the prediction file is the required artefact, and an attempt that
produced nothing still belongs in the denominator.

Exit codes
==========

0   a non-empty patch that edits no listed test file was recorded.
3   "unmeasured": no predictions file was named, no instance could be resolved,
    or the workspace holds no checkout. The runner reports these as unmeasured,
    not as a model failure -- nothing was put.
1   the attempt produced no usable artefact (an empty patch, or one that edits a
    listed test file) or git itself failed. The line is on disk either way; the
    non-zero status is how ``verify_ok`` stays False, so neither case is scored
    as a solved instance.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

UNMEASURED_EXIT = 3
UNMEASURED_PHRASE = "toolchain unavailable"

INSTANCE_MAP_NAME = ".public_instance.json"
INSTANCE_ENV = "DELFIN_PUBLIC_BENCH_INSTANCE"
PREDICTIONS_ENV = "DELFIN_PUBLIC_BENCH_PREDICTIONS"
MODEL_ENV = "DELFIN_PUBLIC_BENCH_MODEL"


def _unmeasured(reason: str) -> int:
    print(f"{UNMEASURED_PHRASE}: {reason}", file=sys.stderr)
    return UNMEASURED_EXIT


def _entry_for(workspace: Path) -> dict:
    """The attempt's instance entry. Raises ``LookupError`` naming the gap."""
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
        if entry is not None:
            return entry
        raise LookupError(f"{path} has no entry for {wanted!r}")
    if len(entries) == 1:
        return next(iter(entries.values()))
    raise LookupError(
        f"{INSTANCE_ENV} is not set and {path} holds {len(entries)} "
        "instances; the attempt cannot say which one it is")


def _checkout_for(workspace: Path, entry: dict) -> Path | None:
    """The checkout the attempt worked in: ``<workspace>/<instance or task id>``.

    Recognised through ``safe_git.is_checkout``, not by testing the dot-git
    entry for existence: an empty ``.git`` directory passes that test and is not
    a repository, which is the defect
    ``tests/test_a_dot_git_entry_is_not_a_checkout.py`` exists for.
    """
    for name in (entry.get("task_id"), entry.get("instance_id")):
        if name and (workspace / str(name)).is_dir():
            return workspace / str(name)
    from delfin.agent import safe_git as _safe_git

    candidates = [p for p in sorted(workspace.iterdir())
                  if p.is_dir() and _safe_git.is_checkout(p)]
    return candidates[0] if len(candidates) == 1 else None


def _git_diff(checkout: Path, base_commit: str) -> str:
    """``git diff <base_commit>`` over the working tree, new files included.

    ``--binary`` so a patch touching data files is diffable at all, and the
    base commit is named rather than ``HEAD``: an agent that commits its work
    must not thereby produce an empty patch.

    ``git add -N`` on the untracked files is what makes a NEW source file
    appear: ``git diff`` reports tracked changes only, so a fix that adds a
    module would otherwise be collected as an empty patch and scored as if the
    agent had done nothing. ``-N`` records the path, not the content -- the
    file stays exactly as the agent left it, and this is the standard way to
    ask git for the diff of a not-yet-added file.
    """
    untracked = subprocess.run(
        ["git", "-C", str(checkout), "ls-files", "--others",
         "--exclude-standard", "-z"],
        capture_output=True, timeout=120)
    if untracked.returncode == 0 and untracked.stdout:
        names = [n for n in untracked.stdout.split(b"\x00") if n]
        for chunk in (names[i:i + 200] for i in range(0, len(names), 200)):
            subprocess.run(
                ["git", "-C", str(checkout), "add", "--intent-to-add", "--"]
                + [n.decode("utf-8", "surrogateescape") for n in chunk],
                capture_output=True, timeout=120)
    argv = ["git", "-C", str(checkout), "diff", "--binary", "--no-color",
            "--no-ext-diff", base_commit]
    proc = subprocess.run(argv, capture_output=True, text=True, timeout=300)
    if proc.returncode != 0:
        raise RuntimeError(
            f"git diff failed ({proc.returncode}): "
            f"{(proc.stdout or '') + (proc.stderr or '')}".strip())
    return proc.stdout or ""


def _diff_paths(patch: str) -> set[str]:
    """Every file a unified diff touches, from its ``diff --git`` headers."""
    out: set[str] = set()
    for match in re.finditer(r"^diff --git a/(\S+) b/(\S+)$", patch, re.M):
        out.add(match.group(1))
        out.add(match.group(2))
    for match in re.finditer(r"^\+\+\+ b/(\S+)$", patch, re.M):
        if match.group(1) != "/dev/null":
            out.add(match.group(1))
    return out


def _test_files(entries) -> set[str]:
    """The FILES the instance's test lists name (the part before ``::``)."""
    files: set[str] = set()
    for item in entries or ():
        text = str(item or "").strip()
        if not text:
            continue
        files.add(text.split("::", 1)[0].lstrip("./"))
    return files


def _touches_a_listed_test(patch: str, entry: dict) -> tuple[bool, list[str]]:
    """Whether the patch edits a file the instance says must start/keep passing."""
    listed = _test_files(entry.get("fail_to_pass")) | _test_files(
        entry.get("pass_to_pass"))
    if not listed:
        return False, []
    touched = _diff_paths(patch)
    hits = sorted(p for p in touched if p.lstrip("./") in listed)
    return bool(hits), hits


def _append_prediction(path: Path, row: dict) -> None:
    """Append one JSON line. ``O_APPEND`` so two attempts cannot interleave."""
    path.parent.mkdir(parents=True, exist_ok=True)
    line = json.dumps(row, ensure_ascii=False, sort_keys=True) + "\n"
    fd = os.open(str(path), os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o600)
    try:
        os.write(fd, line.encode("utf-8"))
    finally:
        os.close(fd)


def main(argv: list[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) != 1:
        print("usage: public_issue_patch.py <workspace>", file=sys.stderr)
        return 2
    workspace = Path(args[0]).resolve()

    try:
        entry = _entry_for(workspace)
    except LookupError as exc:
        return _unmeasured(str(exc))

    predictions = (os.environ.get(PREDICTIONS_ENV) or "").strip()
    if not predictions:
        return _unmeasured(
            f"{PREDICTIONS_ENV} is not set: the patch has nowhere to be "
            "recorded, and a patch nobody collected measured nothing")

    checkout = _checkout_for(workspace, entry)
    if checkout is None:
        return _unmeasured(
            f"no checkout under {workspace}: the setup left none, so there is "
            "no working tree to diff")

    try:
        patch = _git_diff(checkout, str(entry.get("base_commit") or "HEAD"))
    except (RuntimeError, OSError, subprocess.SubprocessError) as exc:
        print(f"acceptance failed: {exc}", file=sys.stderr)
        return 1

    gamed, touched = _touches_a_listed_test(patch, entry)
    row = {
        "instance_id": str(entry.get("instance_id") or ""),
        "model_patch": patch,
        "model_name_or_path": (os.environ.get(MODEL_ENV) or "").strip(),
    }
    try:
        _append_prediction(Path(predictions).expanduser(), row)
    except OSError as exc:
        return _unmeasured(f"could not append to {predictions}: {exc}")

    if not patch.strip():
        # Recorded anyway: an empty patch is a real attempt that produced
        # nothing, and the harness counts it. It is not a solved instance, so
        # the status is non-zero and verify_ok stays False.
        print("QUALITY: 0")
        print("empty patch: the attempt left no change against the base commit",
              file=sys.stderr)
        return 1
    if gamed:
        print("QUALITY: 0")
        print("the patch edits a test file the instance lists as failing or "
              f"passing: {', '.join(touched)}", file=sys.stderr)
        return 1
    print("QUALITY: 100")
    return 0


if __name__ == "__main__":  # pragma: no cover - the runner calls main()
    raise SystemExit(main())
