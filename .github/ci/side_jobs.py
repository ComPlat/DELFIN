#!/usr/bin/env python3
"""Which side jobs a pull request's change reaches.

The side jobs (the OPI tests, container isolation, the generalist
toolchains, the reference environment, CodeQL, dependency review and the
packaging checks) used to run on a pull request only for a ``batch/*``
head, the merge train's combination. A member pull request never ran them,
so a failure the change itself caused showed first in the batch, where
finding the one pull request behind it costs a bisect round of about
40 minutes each (measured 2026-12-31: the OPI job failed on a test file a
member's own diff added to that job's command, and CodeQL found two new
alerts in a file only one member changed; neither job had run on either
pull request).

This module answers, for one member pull request: does its change reach
side job J? A job it reaches runs on that pull request; one it cannot
reach is skipped there as before, and still runs in the batch, on main,
in the merge queue and on the nightly.

Input
    Two revisions BASE and HEAD of one repository (on a runner: HEAD^1 and
    HEAD of the pull request's merge commit). Everything is read from
    HEAD's tree through git, as ``select_tests.py`` does.

Rules (``reach``)
    ci.yml ``container``, ``opi``, ``toolchains``, ``reference-env``:
        the test files the job runs are read from ci.yml itself (the
        ``tests/...py`` paths and globs in the job's steps, in HEAD's copy,
        so a change to the command is judged by the command it makes). The
        job is reached when ``select_tests.select`` runs the full suite
        (ci.yml, a conftest, a dependency file, ... changed: the selection
        cannot be trusted, so neither can a skip), or when the selection
        contains one of the job's test files.
    codeql.yml ``analyze``, asked per language, one answer for all:
        python: a changed ``.py`` outside the paths codeql-config.yml
        ignores; actions: a workflow or a local action; javascript-
        typescript: a script file under tui/ outside its ignored test and
        spike directories. The CodeQL config and codeql.yml reach all
        three. A change that reaches one language analyses all three, so
        the pull request uploads every configuration the base has.
    packaging.yml ``distribution``: a path added or removed, a packaging or
        licence file, a non-Python file inside the package (the checker
        reads members' bytes), the checker or its pinned tools.
    packaging.yml ``dependency-licences``: a dependency definition or the
        licence checker.
    packaging.yml ``reuse``: a path added or removed, REUSE.toml,
        LICENSES/, or a changed file that carries an SPDX tag.
    dependency-review.yml ``review``: a dependency manifest or lock file,
        or a workflow (actions are dependencies too).
    Every rule's own workflow reaches its jobs.

    An error anywhere, or an event that is not a member pull request,
    answers "reached" for every job: this module can only ever make a run
    larger than "skip everything", never smaller than the batch's.

Commands
    decide --job WORKFLOW:JOB[:LANGUAGE] [--base REV --head REV]
        one answer; with $GITHUB_OUTPUT, appends ``run=true|false``.
    plan --workflow ci.yml [--base REV --head REV]
        every ci.yml side job; with $GITHUB_OUTPUT, ``<job>=true|false``.
    report --base REV --head REV
        every job as JSON (the merge train reads this).

    ``EVENT`` and ``HEAD_REF`` in the environment name the event and the
    pull request's head branch; without them the revisions are judged as a
    member pull request.

Standard library only; CI runs the BASE commit's copy, beside the base
commit's select_tests.py and ci_shards.py, so a pull request cannot loosen
the rule it is judged by.
"""

from __future__ import annotations

import argparse
import fnmatch
import json
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

#: The ci.yml jobs whose test files decide (job id -> nothing else needed:
#: the files are read from the workflow).
CI_TEST_JOBS = ("container", "opi", "toolchains", "reference-env")

#: CodeQL: what each language's analysis reads. Mirrors
#: .github/codeql/codeql-config.yml ``paths-ignore`` (a test holds the two
#: equal).
CODEQL_IGNORED = ("tests", "scripts", "examples", "docs", "tui/test", "tui/spike")
CODEQL_ALL = (".github/codeql/*", ".github/workflows/codeql.yml")
CODEQL_LANG = {
    "python": ("*.py", "*.pyi"),
    "actions": (".github/workflows/*", ".github/actions/*", "action.yml", "action.yaml"),
    "javascript-typescript": ("tui/*.ts", "tui/*.tsx", "tui/*.js", "tui/*.jsx",
                              "tui/*.mjs", "tui/*.cjs", "tui/*.mts", "tui/*.cts"),
}

DEPENDENCY_FILES = ("pyproject.toml", "setup.py", "setup.cfg", "*requirements*.txt",
                    "*constraints*.txt", "*.lock", "env/*", "package.json",
                    "*/package.json", "bun.lock", "*/bun.lock", "bun.lockb", "*/bun.lockb")

#: (workflow, job) -> fnmatch patterns that reach it (``*`` crosses ``/``),
#: on top of the per-job logic in ``reach``.
PATTERNS = {
    ("packaging.yml", "distribution"): (
        "MANIFEST.in", "pyproject.toml", "setup.py", "setup.cfg",
        "scripts/check_distribution.py", ".github/ci/release-requirements.txt",
        "LICENSE*", "NOTICE*", "COPYING*", "README*", "AUTHORS*",
        ".github/workflows/packaging.yml"),
    ("packaging.yml", "dependency-licences"): (
        "pyproject.toml", "setup.py", "setup.cfg", "*requirements*.txt",
        "*constraints*.txt", "scripts/check_dependency_licences.py",
        ".github/workflows/packaging.yml"),
    ("packaging.yml", "reuse"): (
        "REUSE.toml", ".reuse/*", "LICENSES/*", ".github/workflows/packaging.yml"),
    ("dependency-review.yml", "review"): DEPENDENCY_FILES + (
        ".github/workflows/*", ".github/actions/*"),
}

#: Every job ``report`` answers for, in a stable order.
JOBS = ([("ci.yml", j) for j in CI_TEST_JOBS]
        + [("codeql.yml", f"analyze:{lang}") for lang in CODEQL_LANG]
        + list(PATTERNS))

TEST_PATH = re.compile(r"(?<![\w./-])(tests/[\w*?\[\]./-]+\.py)\b")


def _match(path: str, patterns) -> bool:
    return any(fnmatch.fnmatchcase(path, p) for p in patterns)


def job_block(workflow_text: str, job: str) -> str:
    """The text of ``jobs.<job>`` in a workflow (the lines from ``  job:``
    to the next job at the same indent), without parsing YAML."""
    lines = workflow_text.splitlines()
    try:
        start = lines.index(f"  {job}:")
    except ValueError:
        return ""
    out = []
    for line in lines[start + 1:]:
        if re.match(r"^  \S", line) or re.match(r"^\S", line):
            break
        out.append(line)
    return "\n".join(out)


def job_test_patterns(workflow_text: str, job: str) -> list[str]:
    """The ``tests/...py`` paths and globs a job's steps name, comment
    lines left out."""
    found: list[str] = []
    for line in job_block(workflow_text, job).splitlines():
        if line.lstrip().startswith("#"):
            continue
        for m in TEST_PATH.finditer(line):
            if m.group(1) not in found:
                found.append(m.group(1))
    return found


def _codeql_reads(path: str, lang: str) -> bool:
    if lang != "actions" and any(path == d or path.startswith(d + "/")
                                 for d in CODEQL_IGNORED):
        return False
    return _match(path, CODEQL_LANG[lang])


def reach(changed: list[str], added_or_removed: set[str], workflow_texts: dict[str, str],
          selection: dict, spdx_tagged: set[str]) -> dict[str, tuple[bool, str]]:
    """Pure: ``(reached, reason)`` per job key ``workflow:job``.

    ``changed`` are the changed paths (renames as their two sides),
    ``added_or_removed`` the ones present on one side only,
    ``workflow_texts`` HEAD's ci.yml (others unused), ``selection`` the
    output of ``select_tests.select`` for the same change, ``spdx_tagged``
    the changed files whose HEAD text carries an SPDX tag."""
    out: dict[str, tuple[bool, str]] = {}
    ci = workflow_texts.get("ci.yml", "")
    selected = set(selection.get("files") or [])
    full = selection.get("mode") != "selected"
    for job in CI_TEST_JOBS:
        key = f"ci.yml:{job}"
        pats = job_test_patterns(ci, job)
        if not pats:
            out[key] = (True, "the job names no test file it runs; it runs")
        elif full:
            out[key] = (True, f"the selection runs the full suite ({selection.get('reason', '')})")
        else:
            hit = sorted(f for f in selected if _match(f, pats))
            out[key] = ((True, f"the change reaches {hit[0]}") if hit
                        else (False, "the change reaches none of " + " ".join(pats)))
    # One language reached analyses all of them: a pull request that
    # uploads some of the base's configurations and not the others leaves
    # its code-scanning comparison with configurations "not found".
    codeql_hit = next((f"{p} is analysed ({lang})" for lang in CODEQL_LANG for p in changed
                       if _match(p, CODEQL_ALL) or _codeql_reads(p, lang)), "")
    for lang in CODEQL_LANG:
        key = f"codeql.yml:analyze:{lang}"
        out[key] = ((True, codeql_hit) if codeql_hit
                    else (False, "no source CodeQL reads changed"))
    for (wf, job), pats in PATTERNS.items():
        key = f"{wf}:{job}"
        why = next((f"{p} changed" for p in changed if _match(p, pats)), "")
        if not why and job in ("distribution", "reuse") and added_or_removed:
            why = f"{sorted(added_or_removed)[0]} is added or removed"
        if not why and job == "distribution":
            why = next((f"{p} is package data" for p in changed
                        if p.startswith("delfin/") and not p.endswith(".py")), "")
        if not why and job == "reuse":
            why = next((f"{p} carries an SPDX tag" for p in sorted(spdx_tagged)), "")
        out[key] = (True, why) if why else (False, "nothing it checks changed")
    return out


# --------------------------------------------------------------------------
# git
# --------------------------------------------------------------------------

def _git(repo: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(repo), *args], check=True,
                          capture_output=True, text=True).stdout


def reach_commits(repo: Path, base: str, head: str,
                  ci_jobs: bool = True) -> dict[str, tuple[bool, str]]:
    """``reach`` for two commits. ``ci_jobs=False`` skips the test
    selection (the slow part) and leaves the ci.yml answers out."""
    import select_tests  # beside this file, the same commit's copy

    base_sha = _git(repo, "rev-parse", base).strip()
    head_sha = _git(repo, "rev-parse", head).strip()
    status = _git(repo, "diff", "--name-status", "--no-renames", "-z", base_sha, head_sha)
    parts = [p for p in status.split("\0") if p]
    changed, added_or_removed = [], set()
    for kind, path in zip(parts[0::2], parts[1::2]):
        changed.append(path)
        if kind[:1] in ("A", "D"):
            added_or_removed.add(path)
    changed.sort()
    ci = select_tests.read_blobs(repo, head_sha, [".github/workflows/ci.yml"]).get(
        ".github/workflows/ci.yml", "")
    selection = (select_tests.select_commits(repo, base_sha, head_sha, 7) if ci_jobs
                 else {"mode": "selected", "files": []})
    present = [p for p in changed if p not in added_or_removed]
    texts = select_tests.read_blobs(repo, head_sha, present)
    spdx = {p for p, t in texts.items() if "SPDX-" in t}
    out = reach(changed, added_or_removed, {"ci.yml": ci}, selection, spdx)
    if not ci_jobs:
        out = {k: v for k, v in out.items() if not k.startswith("ci.yml:")}
    return out


def member_pull_request(env=os.environ) -> bool:
    event = env.get("EVENT", "pull_request")
    return event == "pull_request" and not env.get("HEAD_REF", "").startswith("batch/")


def _answers(repo: Path, base: str, head: str,
             ci_jobs: bool = True) -> dict[str, tuple[bool, str]]:
    if not member_pull_request():
        return {f"{w}:{j}": (True, "not a member pull request: the job runs as before")
                for w, j in JOBS}
    try:
        return reach_commits(repo, base, head, ci_jobs)
    except Exception as exc:  # noqa: BLE001 -- any error means: run it
        why = f"the reach could not be decided: {exc!r}"[:300]
        return {f"{w}:{j}": (True, why) for w, j in JOBS}


def _emit(pairs: list[tuple[str, bool]]) -> None:
    gh_out = os.environ.get("GITHUB_OUTPUT")
    if gh_out:
        with open(gh_out, "a", encoding="utf-8") as fh:
            for name, value in pairs:
                fh.write(f"{name}={'true' if value else 'false'}\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("decide", "plan", "report"):
        p = sub.add_parser(name)
        p.add_argument("--repo", default=".")
        p.add_argument("--base", default="HEAD^1")
        p.add_argument("--head", default="HEAD")
        if name == "decide":
            p.add_argument("--job", required=True)
        if name == "plan":
            p.add_argument("--workflow", required=True)
    a = ap.parse_args(argv)
    ci_jobs = a.cmd == "report" or (a.cmd == "plan" and a.workflow == "ci.yml") or (
        a.cmd == "decide" and a.job.startswith("ci.yml:"))
    answers = _answers(Path(a.repo), a.base, a.head, ci_jobs)
    if a.cmd == "report":
        print(json.dumps({k: {"reached": v[0], "reason": v[1]} for k, v in answers.items()},
                         indent=1, sort_keys=True))
        return 0
    if a.cmd == "decide":
        reached, why = answers.get(a.job, (True, f"{a.job} is not a known side job; it runs"))
        print(f"{a.job}: {'runs' if reached else 'skipped'}: {why}")
        _emit([("run", reached)])
        return 0
    pairs = []
    for key, (reached, why) in answers.items():
        wf, _, job = key.partition(":")
        if wf == a.workflow:
            print(f"{job}: {'runs' if reached else 'skipped'}: {why}")
            pairs.append((job, reached))
    _emit(pairs)
    return 0


if __name__ == "__main__":
    sys.exit(main())
