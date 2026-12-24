"""A draft and a superseded run take no runner from the shared pool.

The organisation shares 20 concurrent jobs. On 2026-12-22 more than a
hundred runs were queued, and a batch pull request's CI was not created for
50 minutes. Two kinds of run did nothing anybody could merge on:

- the side workflows of a DRAFT pull request (CodeQL, dependency review,
  packaging, the window, the audit, the Windows launcher). ci.yml already
  ran only lint on a draft; the others ran in full;
- a run made obsolete by a newer push: CodeQL, dependency review and the
  Windows launcher had no concurrency group, and on main every commit was a
  group of its own, so every superseded main commit still waited its turn.

What this holds, read from .github/workflows/*.yml:

- every workflow started by `pull_request` also starts on
  `ready_for_review`, and each of its jobs is skipped on a draft by ci.yml's
  own expression (or depends on a job that is), except the ones ci.yml keeps
  on a draft on purpose;
- the workflows that run beside ci.yml on pull requests use ci.yml's group
  expression and cancel flag, and that expression groups as intended: one
  group per pull-request branch (cancelling), one group for pushes to main
  (no cancelling of a running run), one per merge-queue commit, the nightly
  apart from pushes;
- every check the ruleset requires still reports on a ready pull request,
  a batch pull request included.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
WORKFLOWS = ROOT / ".github" / "workflows"

DRAFT = "${{ github.event_name != 'pull_request' || !github.event.pull_request.draft }}"
DRAFT_TERM = "(github.event_name != 'pull_request' || !github.event.pull_request.draft)"
TYPES = ["opened", "synchronize", "reopened", "ready_for_review"]

# Jobs that run on a draft on purpose (ci.yml): lint is cheap and the
# aggregate `tests (py3.11)` must FAIL on a draft, so the gate never reads
# passed there; the coverage jobs run only nightly and on dispatch.
ON_A_DRAFT = {("ci.yml", "lint"), ("ci.yml", "test"),
              ("ci.yml", "coverage-shard"), ("ci.yml", "coverage")}

# Workflows that share ci.yml's concurrency expression, by group prefix.
SAME_GROUP = {"ci.yml": "ci-${{ github.workflow }}-", "packaging.yml": "packaging-",
              "codeql.yml": "codeql-", "dependency-review.yml": "dependency-review-",
              "tui.yml": "tui-", "windows-launcher.yml": "windows-launcher-"}


def _load(name: str) -> dict:
    return yaml.safe_load((WORKFLOWS / name).read_text(encoding="utf-8"))


def _on(wf: dict) -> dict:
    on = wf.get(True, wf.get("on")) or {}
    return on if isinstance(on, dict) else {k: None for k in ([on] if isinstance(on, str) else on)}


def _pull_request_workflows() -> list[str]:
    return sorted(p.name for p in WORKFLOWS.glob("*.yml")
                  if "pull_request" in _on(_load(p.name)))


def _module(name: str):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _skipped_on_a_draft(wf: dict, key: str, seen=()) -> bool:
    job = wf["jobs"][key]
    cond = str(job.get("if", ""))
    if cond.strip() == DRAFT or DRAFT_TERM in cond:
        return True
    # A job whose `if:` has no status function runs only when every job it
    # needs succeeded: a skipped dependency skips it.
    needs = job.get("needs") or []
    needs = [needs] if isinstance(needs, str) else needs
    if needs and not any(f in cond for f in ("always()", "cancelled()", "failure()")):
        return any(_skipped_on_a_draft(wf, n, seen + (key,)) for n in needs if n not in seen)
    return False


# --------------------------------------------------------------------------
# drafts
# --------------------------------------------------------------------------

@pytest.mark.parametrize("name", _pull_request_workflows())
def test_marking_a_pull_request_ready_starts_the_run(name):
    trigger = _on(_load(name))["pull_request"] or {}
    assert trigger.get("types") == TYPES, (name, trigger.get("types"))


@pytest.mark.parametrize("name", _pull_request_workflows())
def test_a_draft_starts_no_job_but_the_ones_ci_keeps(name):
    wf = _load(name)
    working = [k for k in wf["jobs"]
               if (name, k) not in ON_A_DRAFT and not _skipped_on_a_draft(wf, k)]
    assert not working, (
        f"{name}: {working} would take a runner on a draft; add\n  if: {DRAFT}")


def test_the_draft_rule_is_the_one_ci_yml_uses():
    shard = _load("ci.yml")["jobs"]["test-shard"]
    assert shard["if"] == DRAFT
    assert _on(_load("ci.yml"))["pull_request"]["types"] == TYPES


def test_a_draft_still_reads_red_on_the_gate():
    """The aggregate runs on a draft and fails on the skipped shards."""
    job = _load("ci.yml")["jobs"]["test"]
    assert "!cancelled()" in job["if"] and DRAFT_TERM not in job["if"]


def test_the_window_tests_do_not_run_because_changes_was_skipped():
    """`window and service` runs when `changes` did not succeed (a failure
    there must not skip a required check). On a draft `changes` is skipped,
    so the draft term must be in the test job's own condition."""
    assert DRAFT_TERM in _load("tui.yml")["jobs"]["test"]["if"]


# --------------------------------------------------------------------------
# superseded runs
# --------------------------------------------------------------------------

def _expr(name: str) -> str:
    group = _load(name)["concurrency"]["group"]
    prefix = SAME_GROUP[name]
    assert group.startswith(prefix), (name, group)
    return group[len(prefix):]


@pytest.mark.parametrize("name", sorted(SAME_GROUP))
def test_every_workflow_beside_ci_groups_as_ci_does(name):
    conc = _load(name)["concurrency"]
    assert _expr(name) == _expr("ci.yml"), name
    assert conc["cancel-in-progress"] == _load("ci.yml")["concurrency"]["cancel-in-progress"]


def test_every_pull_request_workflow_cancels_its_superseded_run():
    for name in _pull_request_workflows():
        conc = _load(name).get("concurrency")
        assert isinstance(conc, dict), f"{name} has no concurrency group"
        assert conc.get("cancel-in-progress") not in (None, False, "false"), name


def _ctx(event: str, ref: str, sha: str = "abc", head_ref: str = "",
         head_repo: str = "ComPlat/DELFIN") -> dict:
    return {
        "github.workflow": "CI", "github.event_name": event, "github.sha": sha,
        "github.ref": ref, "github.ref_name": ref.rsplit("/", 1)[-1] if ref.startswith("refs/heads/") else ref,
        "github.head_ref": head_ref, "github.repository": "ComPlat/DELFIN",
        "github.event.pull_request.head.repo.full_name": head_repo,
    }


def _group(ctx: dict) -> str:
    return _module("test_one_branch_runs_one_ci_at_a_time")._evaluate(
        _load("ci.yml")["concurrency"]["group"], ctx)


def _cancels(ctx: dict) -> bool:
    flag = _load("ci.yml")["concurrency"]["cancel-in-progress"]
    return _module("test_one_branch_runs_one_ci_at_a_time")._evaluate(flag, ctx) == "True"


def test_two_pushes_to_main_share_one_group_that_never_cancels_a_running_run():
    a = _ctx("push", "refs/heads/main", sha="a1")
    b = _ctx("push", "refs/heads/main", sha="b2")
    assert _group(a) == _group(b)
    assert not _cancels(a)


def test_the_nightly_and_a_push_to_main_do_not_replace_each_other():
    assert _group(_ctx("schedule", "refs/heads/main")) != _group(_ctx("push", "refs/heads/main"))


def test_two_pushes_to_a_pull_request_share_a_group_that_cancels():
    a = _ctx("pull_request", "refs/pull/7/merge", sha="a1", head_ref="feature/x")
    b = _ctx("pull_request", "refs/pull/7/merge", sha="b2", head_ref="feature/x")
    assert _group(a) == _group(b)
    assert _cancels(a)


def test_a_branch_called_push_main_does_not_join_mains_group():
    pr = _ctx("pull_request", "refs/pull/9/merge", head_ref="push-main")
    assert _group(pr) != _group(_ctx("push", "refs/heads/main"))


def test_a_queue_run_is_grouped_by_its_commit_and_never_cancelled():
    a = _ctx("merge_group", "refs/heads/gh-readonly-queue/main/pr-1-x", sha="a1")
    b = _ctx("merge_group", "refs/heads/gh-readonly-queue/main/pr-2-y", sha="b2")
    assert _group(a) != _group(b)
    assert not _cancels(a)


# --------------------------------------------------------------------------
# the required checks still report on a ready pull request
# --------------------------------------------------------------------------

def _required() -> dict[str, set[str]]:
    return _module("test_the_gate_can_still_say_it_passed")._REQUIRED_CHECKS


def _job_named(name: str, check: str) -> dict:
    for key, job in _load(name)["jobs"].items():
        names = [job.get("name", key)]
        for var, values in (job.get("strategy", {}).get("matrix", {}) or {}).items():
            token = f"${{{{ matrix.{var} }}}}"
            if isinstance(values, list):
                names = [n.replace(token, str(v)) if token in n else n
                         for n in names for v in values]
        if check in names:
            return job
    raise AssertionError(f"{name} produces no {check!r}")


@pytest.mark.parametrize("name,check", sorted((w, c) for w, cs in _required().items() for c in cs))
def test_a_required_check_reports_on_a_ready_pull_request(name, check):
    """A ready pull request, a batch/* one included: the workflow starts on
    every pull request (no paths filter) and the job's draft term is true."""
    trigger = _on(_load(name))["pull_request"] or {}
    assert "paths" not in trigger and "branches" not in trigger, (name, trigger)
    job = _job_named(name, check)
    cond = str(job.get("if", ""))
    assert "head_ref" not in cond, (name, check, cond)
    assert "draft" not in cond or DRAFT_TERM in cond or cond == DRAFT, (name, check, cond)
