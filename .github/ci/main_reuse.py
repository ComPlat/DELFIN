#!/usr/bin/env python3
"""Whether a push to main must run the full test matrix again.

The merge train lands work as one ``batch/*`` pull request: its
pull_request run of ci.yml runs the full suite and every side job on the
merge of the batch head into main, and the train merges it only when that
run is green. The push of the resulting merge commit to main then ran the
same matrix again. In 72 hours (2026-12-29 to 2027-01-01) the main commit's
tree was byte-identical to the tree the green batch run had tested in 13 of
14 pushes: about 1,070 job-minutes a day spent on a result already known.

``decide`` says ``full=false`` (the matrix is skipped, the required checks
report success from the batch run's evidence) only when ALL of this holds,
each read from the GitHub API:

1. the event is a push to ``refs/heads/main``;
2. the pushed commit is a two-parent merge commit, and it changes none of
   ``CI_LOGIC_PATHS`` against its first parent (main before the merge).
   The decision runs on a push to main only, never in a pull request's
   run: a batch that changes this script, ci.yml or a file they run would
   be judged on its own landing by logic no run has exercised;
3. exactly one pull request was merged as this commit (``merge_commit_sha``
   equals it), into main, from a ``batch/*`` branch of this repository,
   and its head is the commit's second parent. A ``batch/*`` head is the
   one kind of pull request whose run is the full suite with every side
   job (ci.yml: no selection step, and ``tests (py3.11)`` fails a
   selection there);
4. the newest ci.yml pull_request run on that head, from this
   repository's branch (not a fork's), completed with conclusion
   ``success``;
5. every job of that run's latest attempt concluded ``success`` or
   ``skipped``, and each job in ``REQUIRED_JOBS`` (the seven shards, the
   aggregate, lint and the four side jobs) is present exactly once with
   ``success``: a cancelled, failed or skipped shard means a full run;
6. the log of the run's aggregate ``tests (py3.11)`` names the commit the
   run tested: actions/checkout fetches ``+<sha>:refs/remotes/pull/<N>/merge``
   (GITHUB_SHA, the same for every job and re-run of the run), the verify
   step's environment has ``SHA: <sha>`` (every shard report must carry
   that commit, ci_shards.py verify), and it printed the full-suite line.
   All of them must name one commit;
7. that tested commit is the merge of the pull request's head (its second
   parent), and its tree is byte-identical to the pushed commit's tree.

Anything else, and any error on the way (an API failure, a missing field,
a log that does not parse), gives ``full=true``: doubt runs the matrix.
A schedule, a workflow_dispatch and a direct push always run it.

Standard library only. Usage:

    main_reuse.py decide            on a runner: reads GITHUB_EVENT_NAME,
                                    GITHUB_REF, GITHUB_SHA, GITHUB_REPOSITORY,
                                    GITHUB_API_URL and GH_TOKEN; writes
                                    ``full`` and ``evidence`` to
                                    GITHUB_OUTPUT and the evidence to
                                    GITHUB_STEP_SUMMARY; always exits 0
    main_reuse.py replay SHA...     read-only, through the ``gh`` CLI: the
                                    decision a push of each main commit
                                    would get, one JSON line each
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import urllib.request
from dataclasses import dataclass, field

WORKFLOW = ".github/workflows/ci.yml"
SHARDS = 7
AGGREGATE = "tests (py3.11)"
REQUIRED_JOBS = tuple(f"tests (py3.11, shard {k} of {SHARDS})" for k in range(1, SHARDS + 1)) + (
    AGGREGATE,
    "lint (ruff)",
    "container isolation (docker, podman)",
    "OPI tests (py3.12, delfin[orca])",
    "generalist toolchains (node, cargo, go)",
    "reference environment (py3.12, numpy 2.2)",
)
# The CI logic: this script, the workflow, and every file a ci.yml step runs,
# installs from or checks out by name, or a .github/ci script imports. A
# merge that changes any of them (content, mode, presence) runs the full
# matrix. A directory entry covers everything below it. Kept complete by
# tests/test_a_push_to_main_reuses_only_a_tested_tree.py, which reads ci.yml.
CI_LOGIC_PATHS = (
    WORKFLOW,
    ".github/ci",                       # main_reuse.py, ci_shards, shard_plugin, select_tests, side_jobs, pr_hygiene, ...
    "delfin/agent/ci_prior_art.py",     # imported by .github/ci/prior_art_check.py (lint)
    "delfin/agent/ci_proof_of_effect.py",  # imported by .github/ci/effect_check.py (lint)
    "delfin/agent/commit_metrics.py",   # the scan behind quality.uncalled_report (lint)
    "delfin/agent/quality.py",          # imported by .github/ci/effect_check.py (lint)
    "delfin/agent/output_guard.py",     # read by .github/ci/pr_hygiene.py (tests (py3.11))
    "env/reference-environment.lock",   # reference environment
    "scripts/claims.py",                # lint
    "scripts/license_guard.py",         # lint
)
FULL_SUITE_LINE = "**Full suite**: every collected test ran."
_SHA = re.compile(r"[0-9a-f]{40}")


@dataclass
class Decision:
    full: bool
    reason: str
    evidence: dict = field(default_factory=dict)

    def line(self) -> str:
        keys = ("ci_logic_changed", "pr", "run_id", "run_attempt", "tested_commit", "tested_tree", "main_tree")
        parts = [f"{k}={self.evidence[k]}" for k in keys if k in self.evidence]
        return ("full" if self.full else "reuse") + ": " + self.reason + (
            " (" + ", ".join(parts) + ")" if parts else "")


class Doubt(Exception):
    """A fact that rules the reuse out; the message is the reason."""


def _full(reason: str, ev: dict) -> Decision:
    return Decision(True, reason, dict(ev))


def tested_commit_from_log(log: str, pr_number: int) -> str:
    """The commit the run tested, as the aggregate job's log names it.

    Three places must agree: the checkout's fetch of the pull request's
    merge ref, the verify step's ``SHA`` (which every shard report was
    checked against), and the full-suite line must be there."""
    fetched = set(re.findall(
        r"\+([0-9a-f]{40}):refs/remotes/pull/(\d+)/merge\b", log))
    shas = {s for s, n in fetched if int(n) == pr_number}
    if {n for _, n in fetched} - {str(pr_number)}:
        raise Doubt("the log fetches the merge ref of another pull request")
    if len(shas) != 1:
        raise Doubt(f"the log names {len(shas)} fetched merge commits for #{pr_number}, not one")
    verified = set(re.findall(r"(?m)^\S*\s+SHA: ([0-9a-f]{40})\s*$", log))
    if verified != shas:
        raise Doubt("the verify step's SHA is not the checked-out merge commit")
    if FULL_SUITE_LINE not in log:
        raise Doubt("the aggregate did not report the full suite")
    return shas.pop()


def _check_jobs(jobs: list[dict]) -> None:
    names = [j.get("name") for j in jobs]
    for req in REQUIRED_JOBS:
        hits = [j for j in jobs if j.get("name") == req]
        if len(hits) != 1:
            raise Doubt(f"job {req!r} appears {len(hits)} times in the run")
        j = hits[0]
        if j.get("status") != "completed" or j.get("conclusion") != "success":
            raise Doubt(f"job {req!r} is {j.get('status')}/{j.get('conclusion')}")
    for j in jobs:
        if j.get("status") != "completed" or j.get("conclusion") not in ("success", "skipped"):
            raise Doubt(f"job {j.get('name')!r} is {j.get('status')}/{j.get('conclusion')}")
    if len(set(names)) != len(names):
        raise Doubt("a job name appears twice in the run")


def _entry(api, repo: str, root: str, path: str, cache: dict):
    """``(type, mode, sha)`` of ``path`` in the tree ``root``, or None when
    it is not there. One git/trees call per directory level, cached by tree
    sha (an unchanged subtree is read once). A truncated listing or a
    missing field raises: doubt runs the matrix."""
    sha = root
    parts = path.split("/")
    for depth, name in enumerate(parts):
        if sha not in cache:
            doc = api.json(f"repos/{repo}/git/trees/{sha}")
            if doc.get("truncated") is not False:
                raise Doubt(f"the listing of tree {sha} is truncated or incomplete")
            cache[sha] = {e["path"]: (e["type"], e["mode"], e["sha"]) for e in doc["tree"]}
        hit = cache[sha].get(name)
        if hit is None:
            return None
        if depth == len(parts) - 1:
            return hit
        if hit[0] != "tree":
            return ("not a directory",) + hit
        sha = hit[2]
    return None


def ci_logic_changes(api, repo: str, before_tree: str, after_tree: str) -> list[str]:
    """The entries of ``CI_LOGIC_PATHS`` that differ between two trees."""
    cache: dict = {}
    return [p for p in CI_LOGIC_PATHS
            if _entry(api, repo, before_tree, p, cache) != _entry(api, repo, after_tree, p, cache)]


def decide(event: str, ref: str, sha: str, repo: str, api) -> Decision:
    """The decision for one push; ``api`` has ``json(path)`` and
    ``text(path)`` for paths below the API root."""
    ev: dict = {"event": event, "ref": ref, "sha": sha}
    if event != "push":
        return _full(f"event {event}: always the full run", ev)
    if ref != "refs/heads/main":
        return _full(f"push to {ref}, not main", ev)
    if not _SHA.fullmatch(sha or ""):
        return _full("no commit SHA", ev)
    try:
        return _decide_push(sha, repo, api, ev)
    except Doubt as exc:
        return _full(str(exc), ev)
    except Exception as exc:  # noqa: BLE001 -- any error means the full run
        return _full(f"error while deciding ({type(exc).__name__}: {exc})", ev)


def _decide_push(sha: str, repo: str, api, ev: dict) -> Decision:
    commit = api.json(f"repos/{repo}/git/commits/{sha}")
    ev["main_tree"] = commit["tree"]["sha"]
    parents = [p["sha"] for p in commit["parents"]]
    if len(parents) != 2:
        raise Doubt(f"the commit has {len(parents)} parent(s): a direct push, not a merged pull request")
    before = api.json(f"repos/{repo}/git/commits/{parents[0]}")["tree"]["sha"]
    changed = ci_logic_changes(api, repo, before, ev["main_tree"])
    if changed:
        ev["ci_logic_changed"] = ", ".join(changed)
        raise Doubt(f"the merge changes the CI logic ({', '.join(changed)}): "
                    "its own landing is not decided by it")

    pulls = api.json(f"repos/{repo}/commits/{sha}/pulls?per_page=100")
    merged = [p for p in pulls
              if p.get("merge_commit_sha") == sha and p.get("merged_at")
              and p["base"]["ref"] == "main"
              and (p["head"].get("repo") or {}).get("full_name") == repo]
    if len(merged) != 1:
        raise Doubt(f"{len(merged)} pull requests were merged as this commit, not one")
    pr = merged[0]
    number, head, head_ref = int(pr["number"]), pr["head"]["sha"], pr["head"]["ref"]
    ev.update(pr=number, head=head, head_ref=head_ref)
    if not head_ref.startswith("batch/"):
        raise Doubt(f"#{number} is from {head_ref}, not a batch/* branch: its run was a selection")
    if head != parents[1]:
        raise Doubt(f"the commit's second parent is not the head of #{number}")

    runs = api.json(f"repos/{repo}/actions/workflows/ci.yml/runs"
                    f"?head_sha={head}&event=pull_request&per_page=100")["workflow_runs"]
    runs = [r for r in runs if r.get("head_sha") == head and r.get("event") == "pull_request"
            and r.get("path") == WORKFLOW and r.get("head_branch") == head_ref
            # A fork's pull request can carry the same head and branch name.
            and (r.get("head_repository") or {}).get("full_name") == repo]
    if not runs:
        raise Doubt(f"no ci.yml pull_request run on the head of #{number}")
    run = max(runs, key=lambda r: (r["created_at"], r["id"]))
    ev.update(run_id=run["id"], run_attempt=run.get("run_attempt"))
    if run.get("status") != "completed" or run.get("conclusion") != "success":
        raise Doubt(f"the newest run {run['id']} on the head is {run.get('status')}/{run.get('conclusion')}")

    doc = api.json(f"repos/{repo}/actions/runs/{run['id']}/jobs?filter=latest&per_page=100")
    jobs = doc["jobs"]
    if int(doc.get("total_count", -1)) != len(jobs):
        raise Doubt("the run's job list is incomplete")
    _check_jobs(jobs)

    agg = next(j for j in jobs if j["name"] == AGGREGATE)
    tested = tested_commit_from_log(api.text(f"repos/{repo}/actions/jobs/{agg['id']}/logs"), number)
    ev["tested_commit"] = tested
    tc = api.json(f"repos/{repo}/git/commits/{tested}")
    tparents = [p["sha"] for p in tc["parents"]]
    if len(tparents) != 2 or tparents[1] != head:
        raise Doubt(f"the tested commit {tested} is not a merge of the head of #{number}")
    ev["tested_tree"] = tc["tree"]["sha"]
    if ev["tested_tree"] != ev["main_tree"]:
        raise Doubt("the tree the batch run tested differs from the pushed tree")
    return Decision(False, f"run {run['id']} of #{number} tested this exact tree and passed", ev)


# ---- API back ends ----------------------------------------------------------

class UrllibApi:
    """The REST API with the job's token. The token goes in an unredirected
    header: the log endpoint redirects to blob storage, which must not get it."""

    def __init__(self, base: str, token: str, timeout: float = 30.0):
        self.base, self.token, self.timeout = base.rstrip("/"), token, timeout

    def _get(self, path: str) -> bytes:
        req = urllib.request.Request(f"{self.base}/{path}")
        req.add_header("Accept", "application/vnd.github+json")
        req.add_header("X-GitHub-Api-Version", "2022-11-28")
        if self.token:
            req.add_unredirected_header("Authorization", f"Bearer {self.token}")
        with urllib.request.urlopen(req, timeout=self.timeout) as resp:  # noqa: S310
            return resp.read()

    def json(self, path: str):
        return json.loads(self._get(path))

    def text(self, path: str) -> str:
        return self._get(path).decode("utf-8", "replace")


class GhApi:
    """Read-only calls through the ``gh`` CLI (for ``replay``)."""

    def _get(self, path: str) -> str:
        out = subprocess.run(["gh", "api", "--method", "GET", path], capture_output=True,
                             text=True, timeout=120, check=False)
        if out.returncode != 0:
            raise RuntimeError(f"gh api {path.split('?')[0]} failed")
        return out.stdout

    def json(self, path: str):
        return json.loads(self._get(path))

    def text(self, path: str) -> str:
        return self._get(path)


# ---- entry points -----------------------------------------------------------

def _summary(d: Decision) -> str:
    rows = [("decision", "skip the matrix: reuse the batch run" if not d.full else "run the full matrix"),
            ("reason", d.reason)]
    rows += [(k, str(v)) for k, v in d.evidence.items()]
    return "### Push to main: full matrix or the batch run's result\n\n| | |\n|---|---|\n" + "".join(
        f"| {k} | `{str(v).replace('|', '/')}` |\n" for k, v in rows)


def _append(path: str | None, text: str) -> None:
    if path:
        with open(path, "a", encoding="utf-8") as fh:
            fh.write(text)


def main(argv: list[str]) -> int:
    if argv[:1] == ["decide"]:
        env = os.environ
        try:
            api = UrllibApi(env.get("GITHUB_API_URL", "https://api.github.com"), env.get("GH_TOKEN", ""))
            d = decide(env.get("GITHUB_EVENT_NAME", ""), env.get("GITHUB_REF", ""),
                       env.get("GITHUB_SHA", ""), env.get("GITHUB_REPOSITORY", ""), api)
        except Exception as exc:  # noqa: BLE001
            d = Decision(True, f"error ({type(exc).__name__})")
        print(d.line())
        _append(env.get("GITHUB_STEP_SUMMARY"), _summary(d))
        # Last, in one write: a crash before it leaves no `full=false`.
        evidence = "".join(ch if ch >= " " else " " for ch in d.line())
        _append(env.get("GITHUB_OUTPUT"), f"evidence={evidence}\nfull={'true' if d.full else 'false'}\n")
        return 0
    if argv[:1] == ["replay"] and len(argv) > 1:
        repo = os.environ.get("REPO", "ComPlat/DELFIN")
        api = GhApi()
        for sha in argv[1:]:
            d = decide("push", "refs/heads/main", sha, repo, api)
            print(json.dumps({"full": d.full, "reason": d.reason, **d.evidence}), flush=True)
        return 0
    print(__doc__.split("Usage:", 1)[1], file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
