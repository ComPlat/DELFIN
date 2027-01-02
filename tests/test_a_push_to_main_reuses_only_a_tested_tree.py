"""A push to main skips the test matrix only on a tree a green batch run tested.

.github/ci/main_reuse.py decides, for a push to main, whether the full
matrix runs again (``full=True``) or the required checks report the batch
pull request's run (``full=False``). The second answer is given in exactly
one case; every other case, doubt and errors included, runs everything.
The decision table below is that rule, case by case, against a fake API
built from the shape of a real batch landing (#1794, run 53116672674,
2027-01-01). The workflow half checks that ci.yml reads the answer the
fail-safe way round.
"""
from __future__ import annotations

import copy
import importlib.util
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("main_reuse", ROOT / ".github" / "ci" / "main_reuse.py")
mr = importlib.util.module_from_spec(_spec)
sys.modules.setdefault("main_reuse", mr)   # dataclasses look the module up
_spec.loader.exec_module(mr)

REPO = "ComPlat/DELFIN"
MAIN = "0" * 39 + "1"          # the pushed merge commit
BASE = "0" * 39 + "2"          # main before the merge
HEAD = "0" * 39 + "3"          # the batch head
TESTED = "0" * 39 + "4"        # refs/pull/N/merge the run checked out
TREE = "a" * 40
OTHER_TREE = "b" * 40
PR = 1794
RUN = 53116672674
AGG_JOB = 164493692777

LOG = f"""2027-01-01T09:36:49.9Z [command]/usr/bin/git -c protocol.version=2 fetch --no-tags --prune origin +refs/heads/*:refs/remotes/origin/* +{TESTED}:refs/remotes/pull/{PR}/merge
2027-01-01T09:36:55.6Z HEAD is now at {TESTED[:9]} Merge {HEAD} into {BASE}
2027-01-01T09:36:58.1Z env:
2027-01-01T09:36:58.1Z   SHA: {TESTED}
2027-01-01T09:36:58.1Z   EVENT: batch_pull_request
2027-01-01T09:36:58.5Z universe: 79858 tests in 4698 files; union of shards: 79858
2027-01-01T09:36:58.5Z **Full suite**: every collected test ran.
"""


def _jobs():
    jobs = [{"id": 100 + i, "name": n, "status": "completed", "conclusion": "success"}
            for i, n in enumerate(mr.REQUIRED_JOBS)]
    for j in jobs:
        if j["name"] == mr.AGGREGATE:
            j["id"] = AGG_JOB
    jobs += [{"id": 900 + i, "name": n, "status": "completed", "conclusion": "skipped"}
             for i, n in enumerate(("coverage", "side jobs the change reaches"))]
    return jobs


BASE_TREE = "c" * 40

# A file of each guarded path, a product file and a test file, as main had
# them before the merge; the batch below changes only the last two.
BASE_FILES = {
    ".github/workflows/ci.yml": "ci-1",
    ".github/workflows/tui.yml": "tui-1",
    ".github/ci/main_reuse.py": "reuse-1",
    ".github/ci/ci_shards.py": "shards-1",
    ".github/ci/select_tests.py": "select-1",
    ".github/ci/always-run.txt": "always-1",
    ".github/ci_notes/x.py": "notes-1",
    "delfin/agent/ci_prior_art.py": "prior-1",
    "delfin/agent/output_guard.py": "guard-1",
    "delfin/agent/api_client.py": "client-1",
    "env/reference-environment.lock": "lock-1",
    "scripts/claims.py": "claims-1",
    "scripts/license_guard.py": "licence-1",
    "tests/test_x.py": "test-1",
    "README.md": "readme-1",
}
MAIN_FILES = dict(BASE_FILES, **{"delfin/agent/api_client.py": "client-2", "tests/test_x.py": "test-2"})


def _trees(files: dict, root: str) -> dict:
    """git/trees responses (one level each) for ``files`` (path -> content
    tag); the root tree gets the sha ``root``, a subtree the hash of what it
    holds, so equal subtrees have equal shas as in git."""
    import hashlib
    docs: dict = {}

    def build(prefix: str, sha: str | None = None) -> str:
        names = sorted({p[len(prefix):].split("/", 1)[0] for p in files if p.startswith(prefix)})
        entries = []
        for name in names:
            path = prefix + name
            if path in files:
                mode, kind = ("100755", "blob") if files[path].endswith("+x") else ("100644", "blob")
                entries.append({"path": name, "mode": mode, "type": kind,
                                "sha": hashlib.sha1(files[path].encode()).hexdigest()})
            else:
                entries.append({"path": name, "mode": "040000", "type": "tree",
                                "sha": build(path + "/")})
        own = sha or hashlib.sha1(repr(entries).encode()).hexdigest()
        docs[f"repos/{REPO}/git/trees/{own}"] = {"sha": own, "tree": entries, "truncated": False}
        return own

    build("", root)
    return docs


def _world(base_files: dict = BASE_FILES, main_files: dict = MAIN_FILES) -> dict:
    """path -> response of a green batch landing whose trees agree."""
    jobs = _jobs()
    return {
        **_trees(base_files, BASE_TREE), **_trees(main_files, TREE),
        f"repos/{REPO}/git/commits/{BASE}": {
            "sha": BASE, "tree": {"sha": BASE_TREE}, "parents": [{"sha": "0" * 39 + "9"}]},
        f"repos/{REPO}/git/commits/{MAIN}": {
            "sha": MAIN, "tree": {"sha": TREE}, "parents": [{"sha": BASE}, {"sha": HEAD}]},
        f"repos/{REPO}/commits/{MAIN}/pulls?per_page=100": [{
            "number": PR, "merge_commit_sha": MAIN, "merged_at": "2027-01-01T09:38:09Z",
            "base": {"ref": "main"},
            "head": {"sha": HEAD, "ref": "batch/20270101-0859", "repo": {"full_name": REPO}}}],
        f"repos/{REPO}/actions/workflows/ci.yml/runs?head_sha={HEAD}&event=pull_request&per_page=100": {
            "workflow_runs": [{
                "id": RUN, "head_sha": HEAD, "event": "pull_request", "path": mr.WORKFLOW,
                "head_branch": "batch/20270101-0859", "head_repository": {"full_name": REPO},
                "status": "completed",
                "conclusion": "success", "run_attempt": 1, "created_at": "2027-01-01T09:02:49Z"}]},
        f"repos/{REPO}/actions/runs/{RUN}/jobs?filter=latest&per_page=100": {
            "total_count": len(jobs), "jobs": jobs},
        f"repos/{REPO}/actions/jobs/{AGG_JOB}/logs": LOG,
        f"repos/{REPO}/git/commits/{TESTED}": {
            "sha": TESTED, "tree": {"sha": TREE}, "parents": [{"sha": BASE}, {"sha": HEAD}]},
    }


class FakeApi:
    def __init__(self, world: dict, broken: str | None = None):
        self.world, self.broken, self.calls = world, broken, []

    def _get(self, path):
        self.calls.append(path)
        if self.broken and self.broken in path:
            raise OSError("HTTP Error 502: Bad Gateway")
        if path not in self.world:
            raise OSError(f"HTTP Error 404: {path}")
        return copy.deepcopy(self.world[path])

    def json(self, path):
        return self._get(path)

    def text(self, path):
        return self._get(path)


def _decide(world=None, event="push", ref="refs/heads/main", sha=MAIN, broken=None):
    api = FakeApi(_world() if world is None else world, broken)
    return mr.decide(event, ref, sha, REPO, api), api


def _with(edit) -> dict:
    w = _world()
    edit(w)
    return w


def _runs(w):
    return w[f"repos/{REPO}/actions/workflows/ci.yml/runs?head_sha={HEAD}&event=pull_request&per_page=100"]["workflow_runs"]


def _joblist(w):
    return w[f"repos/{REPO}/actions/runs/{RUN}/jobs?filter=latest&per_page=100"]["jobs"]


def _job(w, name):
    return next(j for j in _joblist(w) if j["name"] == name)


def _set(d: dict, **kw):
    d.update(kw)


def _drop(w, name):
    """A job missing from a complete list (total_count agrees)."""
    _joblist(w).remove(_job(w, name))
    doc = w[f"repos/{REPO}/actions/runs/{RUN}/jobs?filter=latest&per_page=100"]
    doc["total_count"] = len(doc["jobs"])


# --------------------------------------------------------------------------
# the decision table
# --------------------------------------------------------------------------

def test_an_identical_tree_with_a_green_run_skips_the_matrix():
    d, _ = _decide()
    assert d.full is False, d
    ev = d.evidence
    assert (ev["pr"], ev["run_id"], ev["main_tree"], ev["tested_tree"], ev["tested_commit"]) == \
        (PR, RUN, TREE, TREE, TESTED)
    # The summary carries the evidence the brief asks for.
    text = mr._summary(d)
    for item in (str(PR), str(RUN), TREE, TESTED):
        assert item in text


CASES = {
    # the tree the run tested is not the pushed tree
    "differing tree": lambda w: _set(w[f"repos/{REPO}/git/commits/{TESTED}"]["tree"], sha=OTHER_TREE),
    # the run, or a job of it, is not green
    "red run": lambda w: _set(_runs(w)[0], conclusion="failure"),
    "run still in progress": lambda w: _set(_runs(w)[0], status="in_progress", conclusion=None),
    "a newer red run after the green one": lambda w: _runs(w).append(
        dict(_runs(w)[0], id=RUN + 1, conclusion="failure", created_at="2027-01-01T09:30:00Z")),
    "cancelled shard": lambda w: _set(_job(w, "tests (py3.11, shard 4 of 7)"), conclusion="cancelled"),
    "skipped shard": lambda w: _set(_job(w, "tests (py3.11, shard 7 of 7)"), conclusion="skipped"),
    "missing shard": lambda w: _drop(w, "tests (py3.11, shard 2 of 7)"),
    "skipped side job": lambda w: _set(_job(w, "OPI tests (py3.12, delfin[orca])"), conclusion="skipped"),
    "any other job failed": lambda w: _set(_job(w, "coverage"), conclusion="failure"),
    "job list truncated": lambda w: _set(w[f"repos/{REPO}/actions/runs/{RUN}/jobs?filter=latest&per_page=100"], total_count=120),
    # no pull request, or the wrong kind
    "no PR": lambda w: w.__setitem__(f"repos/{REPO}/commits/{MAIN}/pulls?per_page=100", []),
    "PR not merged as this commit": lambda w: _set(
        w[f"repos/{REPO}/commits/{MAIN}/pulls?per_page=100"][0], merge_commit_sha=BASE),
    "member PR, not a batch": lambda w: _set(
        w[f"repos/{REPO}/commits/{MAIN}/pulls?per_page=100"][0]["head"], ref="fix/something"),
    "batch branch of a fork": lambda w: _set(
        w[f"repos/{REPO}/commits/{MAIN}/pulls?per_page=100"][0]["head"], repo={"full_name": "someone/DELFIN"}),
    "PR head is not the second parent": lambda w: _set(
        w[f"repos/{REPO}/git/commits/{MAIN}"], parents=[{"sha": BASE}, {"sha": "9" * 40}]),
    "no CI run on the head": lambda w: _runs(w).clear(),
    "run of another workflow": lambda w: _set(_runs(w)[0], path=".github/workflows/tui.yml"),
    "run on another branch": lambda w: _set(_runs(w)[0], head_branch="batch/other"),
    "PR merged into another branch": lambda w: _set(
        w[f"repos/{REPO}/commits/{MAIN}/pulls?per_page=100"][0]["base"], ref="release"),
    "PR not merged": lambda w: _set(w[f"repos/{REPO}/commits/{MAIN}/pulls?per_page=100"][0], merged_at=None),
    # the member's own run, on its own branch: only the batch/* rule refuses it
    "member PR with its own green run": lambda w: (
        _set(w[f"repos/{REPO}/commits/{MAIN}/pulls?per_page=100"][0]["head"], ref="fix/something"),
        _set(_runs(w)[0], head_branch="fix/something")),
    "a required job twice": lambda w: (
        _joblist(w).append(dict(_job(w, "tests (py3.11, shard 3 of 7)"), id=777)),
        _set(w[f"repos/{REPO}/actions/runs/{RUN}/jobs?filter=latest&per_page=100"], total_count=len(_joblist(w)))),
    "another job twice": lambda w: (
        _joblist(w).append(dict(_job(w, "coverage"), id=778)),
        _set(w[f"repos/{REPO}/actions/runs/{RUN}/jobs?filter=latest&per_page=100"], total_count=len(_joblist(w)))),
    # a direct push: one parent
    "direct push": lambda w: _set(w[f"repos/{REPO}/git/commits/{MAIN}"], parents=[{"sha": BASE}]),
    # the log does not prove what was tested
    "log names no merge ref": lambda w: w.__setitem__(
        f"repos/{REPO}/actions/jobs/{AGG_JOB}/logs", LOG.replace(f"refs/remotes/pull/{PR}/merge", "x")),
    "log: verify checked another commit": lambda w: w.__setitem__(
        f"repos/{REPO}/actions/jobs/{AGG_JOB}/logs", LOG.replace(f"  SHA: {TESTED}", f"  SHA: {BASE}")),
    "log: a selection, not the full suite": lambda w: w.__setitem__(
        f"repos/{REPO}/actions/jobs/{AGG_JOB}/logs", LOG.replace(mr.FULL_SUITE_LINE, "**Selection** (pull request): 10 of 79858")),
    "tested commit is not a merge of the head": lambda w: _set(
        w[f"repos/{REPO}/git/commits/{TESTED}"], parents=[{"sha": BASE}, {"sha": "9" * 40}]),
    "malformed answer": lambda w: w.__setitem__(f"repos/{REPO}/git/commits/{MAIN}", {"sha": MAIN}),
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_every_other_case_runs_the_full_matrix(case):
    d, _ = _decide(_with(CASES[case]))
    assert d.full is True, (case, d)
    assert d.reason


# --------------------------------------------------------------------------
# a line printed into the log cannot name the tested commit
# --------------------------------------------------------------------------

FORGED = "0" * 39 + "5"   # a commit with main's tree, made by anyone
_TS = "2027-01-01T09:36:58.2Z "


def _forged_world(log: str) -> dict:
    """The run really tested another tree; a forged merge of the head has
    main's tree. Only the log parse stands between the two."""
    w = _world()
    w[f"repos/{REPO}/git/commits/{TESTED}"]["tree"]["sha"] = OTHER_TREE
    w[f"repos/{REPO}/git/commits/{FORGED}"] = {
        "sha": FORGED, "tree": {"sha": TREE}, "parents": [{"sha": BASE}, {"sha": HEAD}]}
    w[f"repos/{REPO}/actions/jobs/{AGG_JOB}/logs"] = log
    return w


INJECTED = {
    # a step's output (timestamped by the runner like any real line)
    "SHA line": _TS + f"  SHA: {FORGED}\n",
    "fetch line": _TS + f"[command]/usr/bin/git fetch origin +{FORGED}:refs/remotes/pull/{PR}/merge\n",
    "both lines": (_TS + f"[command]/usr/bin/git fetch origin +{FORGED}:refs/remotes/pull/{PR}/merge\n"
                   + _TS + f"  SHA: {FORGED}\n"),
    # a continuation line of a multi-line env value (PR_BODY): no timestamp
    "PR body lines": f"  SHA: {FORGED}\n+{FORGED}:refs/remotes/pull/{PR}/merge\n",
    # the merge ref of another pull request (a fork's run names its own)
    "another PR's fetch": _TS + f"[command]/usr/bin/git fetch origin +{FORGED}:refs/remotes/pull/9999/merge\n",
}


def test_the_forged_world_is_refused_on_its_tree_alone():
    d, _ = _decide(_forged_world(LOG))
    assert d.full is True and "differs" in d.reason, d
    d, _ = _decide(_forged_world(LOG.replace(TESTED, FORGED)))
    assert d.full is False, d   # the forged commit would pass if the log named it alone


@pytest.mark.parametrize("where", ["before", "after"])
@pytest.mark.parametrize("what", sorted(INJECTED))
def test_a_line_printed_into_the_log_never_names_the_tested_commit(what, where):
    lines = LOG.splitlines(keepends=True)
    at = 0 if where == "before" else len(lines)
    log = "".join(lines[:at]) + INJECTED[what] + "".join(lines[at:])
    d, _ = _decide(_forged_world(log))
    assert d.full is True, (what, where, d)
    assert "differs" not in d.reason, (what, where, d)   # refused by the parse, not the tree


def test_a_fork_s_run_on_the_same_head_and_branch_is_not_the_batch_run():
    """Anyone can open a pull request from a fork with the batch head and
    branch name; its run is not the batch run and must not decide."""
    w = _world()
    _runs(w).append(dict(_runs(w)[0], id=RUN + 7, created_at="2027-01-01T09:40:00Z",
                         head_repository={"full_name": "someone/DELFIN"},
                         status="completed", conclusion="failure"))
    d, _ = _decide(w)
    assert d.full is False and d.evidence["run_id"] == RUN, d
    w = _world()
    _set(_runs(w)[0], head_repository={"full_name": "someone/DELFIN"})
    d, _ = _decide(w)
    assert d.full is True, d


@pytest.mark.parametrize("broken", ["git/commits/" + MAIN, "git/commits/" + BASE, "git/trees/" + BASE_TREE,
                                    "git/trees/" + TREE, "/pulls", "/runs?", "/jobs?", "/logs",
                                    "git/commits/" + TESTED])
def test_an_api_failure_at_any_step_runs_the_full_matrix(broken):
    d, api = _decide(broken=broken)
    assert d.full is True and "error" in d.reason, (broken, d)
    assert any(broken in c for c in api.calls)


@pytest.mark.parametrize("event,ref", [("schedule", "refs/heads/main"),
                                       ("workflow_dispatch", "refs/heads/main"),
                                       ("pull_request", "refs/pull/1794/merge"),
                                       ("merge_group", "refs/heads/gh-readonly-queue/main/pr-1-x"),
                                       ("push", "refs/heads/agent/x")])
def test_any_event_but_a_push_to_main_runs_the_full_matrix_without_asking(event, ref):
    d, api = _decide(event=event, ref=ref)
    assert d.full is True, d
    assert api.calls == []


# --------------------------------------------------------------------------
# a merge that changes the CI logic never decides its own landing
# --------------------------------------------------------------------------
# The `reuse` job runs on a push to main only, never in a pull request's
# run: a batch that changes main_reuse.py, ci.yml, or a file either of them
# runs, would otherwise be judged on its own landing by logic no run has
# exercised. Such a merge runs the full matrix.

CHANGED = {
    "ci.yml": {".github/workflows/ci.yml": "ci-2"},
    "main_reuse.py": {".github/ci/main_reuse.py": "reuse-2"},
    "a .github/ci script": {".github/ci/ci_shards.py": "shards-2"},
    "a .github/ci data file": {".github/ci/always-run.txt": "always-2"},
    "a new .github/ci file": {".github/ci/new_helper.py": "new-1"},
    "the prior-art module": {"delfin/agent/ci_prior_art.py": "prior-2"},
    "the output guard pr_hygiene reads": {"delfin/agent/output_guard.py": "guard-2"},
    "the reference lock": {"env/reference-environment.lock": "lock-2"},
    "claims.py": {"scripts/claims.py": "claims-2"},
    "license_guard.py": {"scripts/license_guard.py": "licence-2"},
    "the executable bit of main_reuse.py": {".github/ci/main_reuse.py": "reuse-1+x"},
}


@pytest.mark.parametrize("case", sorted(CHANGED))
def test_a_merge_that_changes_the_ci_logic_runs_the_full_matrix(case):
    d, _ = _decide(_world(main_files=dict(MAIN_FILES, **CHANGED[case])))
    assert d.full is True, (case, d)
    assert "CI logic" in d.reason, (case, d)
    assert d.evidence.get("ci_logic_changed"), d


@pytest.mark.parametrize("gone", [".github/ci/always-run.txt", "scripts/claims.py",
                                  ".github/workflows/ci.yml"])
def test_a_merge_that_deletes_a_ci_logic_file_runs_the_full_matrix(gone):
    main_files = {p: v for p, v in MAIN_FILES.items() if p != gone}
    d, _ = _decide(_world(main_files=main_files))
    guard = next(g for g in mr.CI_LOGIC_PATHS if gone == g or gone.startswith(g + "/"))
    assert d.full is True and d.evidence.get("ci_logic_changed") == guard, d


def test_a_path_becoming_a_directory_runs_the_full_matrix():
    main_files = {p: v for p, v in MAIN_FILES.items() if p != "scripts/claims.py"}
    main_files["scripts/claims.py/inner.py"] = "claims-2"
    d, _ = _decide(_world(main_files=main_files))
    assert d.full is True and "CI logic" in d.reason, d


@pytest.mark.parametrize("edit", [
    {".github/workflows/tui.yml": "tui-2"},          # another workflow
    {".github/ci_notes/x.py": "notes-2"},            # a sibling that only shares the prefix
    {"README.md": "readme-2"},
    {"delfin/agent/new_module.py": "new-1"},
])
def test_a_change_outside_the_ci_logic_still_reuses(edit):
    d, _ = _decide(_world(main_files=dict(MAIN_FILES, **edit)))
    assert d.full is False, (edit, d)


def test_the_ci_logic_is_compared_with_the_first_parent_not_the_head():
    """The batch changed ci.yml on its branch, main had the same change
    already: nothing of the CI logic differs between main before and after."""
    base = dict(BASE_FILES, **{".github/workflows/ci.yml": "ci-2"})
    main = dict(MAIN_FILES, **{".github/workflows/ci.yml": "ci-2"})
    d, _ = _decide(_world(base_files=base, main_files=main))
    assert d.full is False, d


def test_a_truncated_tree_runs_the_full_matrix():
    w = _world()
    w[f"repos/{REPO}/git/trees/{TREE}"]["truncated"] = True
    d, _ = _decide(w)
    assert d.full is True, d


def test_a_tree_entry_without_its_fields_runs_the_full_matrix():
    w = _world()
    for e in w[f"repos/{REPO}/git/trees/{TREE}"]["tree"]:
        e.pop("sha")
    d, _ = _decide(w)
    assert d.full is True, d


def test_the_ci_logic_is_checked_before_any_run_is_read():
    """Cheapest first, and no run, job or log can outweigh it."""
    d, api = _decide(_world(main_files=dict(MAIN_FILES, **{".github/ci/main_reuse.py": "reuse-2"})))
    assert d.full is True
    assert not any("/runs?" in c or "/jobs" in c or "/logs" in c for c in api.calls), api.calls


def test_the_guarded_paths_live_in_one_tuple():
    assert isinstance(mr.CI_LOGIC_PATHS, tuple) and mr.CI_LOGIC_PATHS
    assert ".github/workflows/ci.yml" in mr.CI_LOGIC_PATHS
    assert ".github/ci" in mr.CI_LOGIC_PATHS        # main_reuse.py itself and every script beside it
    assert mr.WORKFLOW in mr.CI_LOGIC_PATHS
    assert len(set(mr.CI_LOGIC_PATHS)) == len(mr.CI_LOGIC_PATHS)
    for p in mr.CI_LOGIC_PATHS:
        assert p == p.strip("/") and (ROOT / p).exists(), p


def _covered(path: str) -> bool:
    return any(path == g or path.startswith(g + "/") for g in mr.CI_LOGIC_PATHS)


def _named_by_ci_yml() -> set[str]:
    """Every repository file a ci.yml step runs, installs from or checks out
    by name. Test files are left out: they are what the batch run tested.
    Only tracked files count: a file a step writes before the tests run
    (test-selection/selection.json) is on disk in CI but in no tree."""
    import re
    import subprocess
    tracked = set(subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, check=True,
                                 capture_output=True, text=True).stdout.split("\0"))
    names: set[str] = set()

    def texts(obj):
        if isinstance(obj, dict):
            for v in obj.values():
                yield from texts(v)
        elif isinstance(obj, list):
            for v in obj:
                yield from texts(v)
        elif isinstance(obj, str):
            yield obj

    for job in JOBS.values():
        for step in job.get("steps", []):
            for text in texts({k: step.get(k) for k in ("run", "with", "env")}):
                for tok in re.findall(r"[A-Za-z0-9_.][A-Za-z0-9_./-]*", text):
                    tok = tok.strip("/")
                    if "/" in tok and tok in tracked and not tok.startswith("tests/"):
                        names.add(tok)
    return names


def _imported_by_ci_scripts() -> set[str]:
    """Repository modules the .github/ci scripts import (one level)."""
    import ast
    found: set[str] = set()
    for script in sorted((ROOT / ".github" / "ci").glob("*.py")):
        for node in ast.walk(ast.parse(script.read_text(encoding="utf-8"))):
            mods = []
            if isinstance(node, ast.ImportFrom) and node.module and not node.level:
                mods = [node.module] + [f"{node.module}.{a.name}" for a in node.names]
            elif isinstance(node, ast.Import):
                mods = [a.name for a in node.names]
            for mod in mods:
                rel = mod.replace(".", "/")
                for cand in (f"{rel}.py", f".github/ci/{rel}.py", f"{rel}/__init__.py"):
                    if (ROOT / cand).is_file() and not cand.endswith("__init__.py"):
                        found.add(cand)
    return found


def test_every_file_ci_yml_runs_or_its_scripts_import_is_guarded():
    named = _named_by_ci_yml()
    assert ".github/ci/main_reuse.py" in named and "scripts/license_guard.py" in named
    imported = _imported_by_ci_scripts()
    assert "delfin/agent/ci_prior_art.py" in imported
    missing = sorted(p for p in named | imported if not _covered(p))
    assert not missing, f"add to main_reuse.CI_LOGIC_PATHS: {missing}"


# --------------------------------------------------------------------------
# the entry point: always an answer, never a red job
# --------------------------------------------------------------------------

def test_decide_writes_the_answer_last_and_exits_zero(tmp_path, monkeypatch):
    out, summ = tmp_path / "out", tmp_path / "summary"
    monkeypatch.setenv("GITHUB_OUTPUT", str(out))
    monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(summ))
    monkeypatch.setenv("GITHUB_EVENT_NAME", "schedule")
    monkeypatch.setenv("GITHUB_REF", "refs/heads/main")
    monkeypatch.setenv("GITHUB_SHA", MAIN)
    monkeypatch.setenv("GITHUB_REPOSITORY", REPO)
    assert mr.main(["decide"]) == 0
    lines = out.read_text().splitlines()
    assert lines[-1] == "full=true" and lines[0].startswith("evidence=full: event schedule")
    assert "run the full matrix" in summ.read_text()


def test_decide_answers_full_when_the_api_cannot_be_reached(tmp_path, monkeypatch):
    out = tmp_path / "out"
    monkeypatch.setenv("GITHUB_OUTPUT", str(out))
    monkeypatch.delenv("GITHUB_STEP_SUMMARY", raising=False)
    monkeypatch.setenv("GITHUB_EVENT_NAME", "push")
    monkeypatch.setenv("GITHUB_REF", "refs/heads/main")
    monkeypatch.setenv("GITHUB_SHA", MAIN)
    monkeypatch.setenv("GITHUB_REPOSITORY", REPO)
    monkeypatch.setenv("GITHUB_API_URL", "http://127.0.0.1:9")   # nothing listens
    assert mr.main(["decide"]) == 0
    assert out.read_text().splitlines()[-1] == "full=true"


def test_an_evidence_line_cannot_carry_a_second_output():
    d = mr.Decision(True, "x\nfull=false")
    line = "".join(ch if ch >= " " else " " for ch in d.line())
    assert "\n" not in line


def test_the_token_never_follows_the_log_redirect():
    api = mr.UrllibApi("https://api.github.com", "tok")
    import urllib.request
    seen = {}

    class Stop(Exception):
        pass

    def fake(req, timeout):
        seen["redirected"] = req.headers
        seen["unredirected"] = req.unredirected_hdrs
        raise Stop

    orig = urllib.request.urlopen
    urllib.request.urlopen = fake
    try:
        with pytest.raises(Stop):
            api.text("repos/x/y/actions/jobs/1/logs")
    finally:
        urllib.request.urlopen = orig
    assert "Authorization" in seen["unredirected"]
    assert "Authorization" not in seen["redirected"]


# --------------------------------------------------------------------------
# ci.yml reads the answer the fail-safe way round
# --------------------------------------------------------------------------

CI = yaml.safe_load((ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8"))
JOBS = CI["jobs"]
RUN_TERM = "needs.reuse.outputs.full != 'false'"


def _rendered(key: str) -> list[str]:
    job = JOBS[key]
    names = [job.get("name", key)]
    for var, values in (job.get("strategy", {}).get("matrix", {}) or {}).items():
        token = f"${{{{ matrix.{var} }}}}"
        names = [n.replace(token, str(v)).replace("${{ strategy.job-total }}", str(len(values)))
                 for n in names for v in values]
    return names


def test_the_required_jobs_are_the_jobs_ci_yml_runs_on_a_batch():
    rendered = []
    for key in ("test-shard", "test", "lint", "container", "opi", "toolchains", "reference-env"):
        rendered += _rendered(key)
    assert sorted(rendered) == sorted(mr.REQUIRED_JOBS)
    assert len(JOBS["test-shard"]["strategy"]["matrix"]["shard"]) == mr.SHARDS
    agg = JOBS["test"]
    verify = next(s for s in agg["steps"] if "ci_shards.py verify" in str(s.get("run", "")))
    assert verify["env"]["SHA"] == "${{ github.sha }}"
    assert '--sha "$SHA"' in verify["run"]


def test_the_decision_job_runs_on_a_push_to_main_only():
    job = JOBS["reuse"]
    assert "github.event_name == 'push' && github.ref == 'refs/heads/main'" in job["if"]
    assert job["outputs"]["full"] == "${{ steps.decide.outputs.full }}"
    step = next(s for s in job["steps"] if s.get("id") == "decide")
    assert step["run"].startswith("python3 .github/ci/main_reuse.py decide")
    assert '|| echo "full=true"' in step["run"]
    assert set(job["permissions"]) == {"contents", "actions", "pull-requests"}
    assert all(v == "read" for v in job["permissions"].values())


def test_the_shards_are_skipped_only_on_an_explicit_no():
    shard = JOBS["test-shard"]
    assert shard["needs"] == "reuse"
    assert shard["if"].startswith("${{ !cancelled() &&")   # a skipped `reuse` skips nothing
    assert RUN_TERM in shard["if"]


@pytest.mark.parametrize("key", ["container", "opi", "toolchains", "reference-env"])
def test_a_side_job_reports_and_runs_nothing_on_a_reused_tree(key):
    job = JOBS[key]
    assert "reuse" in job["needs"] and "side-jobs" in job["needs"]
    assert job["if"].startswith("${{ !cancelled() &&")
    first, *rest = job["steps"]
    assert first["if"] == "${{ needs.reuse.outputs.full == 'false' }}"
    for step in rest:
        assert step["if"] == "${{ " + RUN_TERM + " }}", (key, step.get("name"))


def test_the_aggregate_passes_a_reused_tree_and_checks_every_other():
    job = JOBS["test"]
    assert set(job["needs"]) == {"test-shard", "reuse"}
    first, *rest = job["steps"]
    assert ('[ "$FULL" = false ] && [ "$REUSE_RESULT" = success ] && [ "$SHARDS_RESULT" = skipped ]'
            in first["run"])
    assert first["run"].rstrip().endswith('[ "$SHARDS_RESULT" = success ]')
    for step in rest:
        assert RUN_TERM in step["if"], step.get("name")


def _evaluate(cond: str, ctx: dict) -> bool:
    spec = importlib.util.spec_from_file_location(
        "ev", Path(__file__).with_name("test_one_branch_runs_one_ci_at_a_time.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod._evaluate(cond, ctx) == "True"


@pytest.mark.parametrize("answer,runs", [("false", False), ("true", True), ("", True)])
def test_the_shards_run_unless_the_answer_is_false(answer, runs):
    ctx = {"cancelled()": False, "github.event_name": "push", "github.event.pull_request.draft": False,
           "needs.reuse.outputs.full": answer}
    assert _evaluate(JOBS["test-shard"]["if"], ctx) is runs
    for key in ("container", "toolchains", "reference-env", "opi"):
        steps = JOBS[key]["steps"]
        assert _evaluate(steps[0]["if"], ctx) is (not runs)
        assert all(_evaluate(s["if"], ctx) is runs for s in steps[1:])


@pytest.mark.parametrize("event,ref,runs", [
    ("push", "refs/heads/main", True), ("schedule", "refs/heads/main", False),
    ("workflow_dispatch", "refs/heads/main", False), ("pull_request", "refs/pull/7/merge", False),
    ("merge_group", "refs/heads/gh-readonly-queue/main/pr-1-x", False), ("push", "refs/heads/agent/x", False)])
def test_the_decision_job_is_asked_only_on_a_push_to_main(event, ref, runs):
    ctx = {"github.event_name": event, "github.ref": ref, "github.event.pull_request.draft": False}
    assert _evaluate(JOBS["reuse"]["if"], ctx) is runs


@pytest.mark.parametrize("full,reuse,shards,passes", [
    ("false", "success", "skipped", True),    # the skip path: the check reports success
    ("false", "failure", "skipped", False),   # an answer from a failed decision is no answer
    ("true", "success", "skipped", False),    # full run wanted, shards did not run
    ("", "skipped", "success", True),         # every other event: as before
    ("", "skipped", "failure", False),
    ("true", "success", "success", True),
    ("false", "success", "failure", False),   # shards that ran are judged, whatever the answer
])
def test_the_aggregate_step_on_each_answer(full, reuse, shards, passes, tmp_path):
    import os
    import subprocess
    step = JOBS["test"]["steps"][0]
    proc = subprocess.run(["bash", "-e", "-c", step["run"]], capture_output=True, text=True,
                          env={"PATH": os.environ["PATH"], "SHARDS_RESULT": shards,
                               "REUSE_RESULT": reuse, "FULL": full, "EVIDENCE": "e",
                               "GITHUB_STEP_SUMMARY": str(tmp_path / "s")})
    assert (proc.returncode == 0) is passes, proc.stdout + proc.stderr
