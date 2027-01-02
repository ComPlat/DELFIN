"""At most 25 ready pull requests are open; a new one opens as a draft.

Measured 2027-01-02 over 21 days of one repository: 56 of 540 member pull
requests were closed unmerged after 3,108 PR-hours and 103 CI runs, 35 of them
opened by the lander; the CI queue formed on every day with more than about
120 runs. ``delfin.agent.swarm.ready_limit`` keeps the rule in one place and
the lander's ``gh pr create`` goes through it.

The count cases run the module's command line (what an operator script calls)
against a fake ``gh`` on PATH that answers like the real one: it returns 30
rows unless ``--limit`` asks for more, which is the page size that reported
"30 open" for 57 on the day of the measurement. The lander cases drive
``land.land`` with the push and ``gh`` replaced and read the argv it built.

Red on origin/main: the module does not exist, and ``land.land`` opens a
member with no passed land check as a ready pull request.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_the_harness_runs_the_landers_self_check import (  # noqa: E402
    RUN,
    Repo,
    TID,
)

from conftest import child_env  # noqa: E402

from delfin.agent.swarm import land, landcheck, ready_limit  # noqa: E402

REPO = "owner/name"

_FAKE_GH = '''#!{python}
import json, os, sys
a = sys.argv[1:]
with open(os.environ["FAKE_GH_CALLS"], "a") as fh:
    fh.write(" ".join(a) + "\\n")
if os.environ.get("FAKE_GH_FAIL"):
    sys.stderr.write("gh: could not connect\\n")
    sys.exit(1)
if a[:2] != ["pr", "list"] or "--json" not in a:
    sys.exit(2)
rows = json.load(open(os.environ["FAKE_GH_PRS"]))
limit = int(a[a.index("--limit") + 1]) if "--limit" in a else 30
print(json.dumps(rows[:limit]))
'''


#: The module's command line, started from the repository root.
_CLI = "import sys; from delfin.agent.swarm import ready_limit; sys.exit(ready_limit.main())"


def _prs(ready: int, drafts: int = 0, extra=()) -> list[dict]:
    rows = [{"number": 1000 + i, "isDraft": False, "headRefName": f"feat/r{i}", "labels": []}
            for i in range(ready)]
    rows += [{"number": 2000 + i, "isDraft": True, "headRefName": f"land/d{i}", "labels": []}
             for i in range(drafts)]
    return rows + list(extra)


@pytest.fixture
def gh(tmp_path, monkeypatch):
    """A fake gh on PATH; ``gh(rows)`` sets what is open, ``gh.calls()`` reads
    what it was asked, ``gh.cli(...)`` runs the module's command line."""
    bindir = tmp_path / "bin"
    bindir.mkdir()
    exe = bindir / "gh"
    exe.write_text(_FAKE_GH.format(python=sys.executable))
    exe.chmod(0o755)
    calls, rows, cache = tmp_path / "calls.txt", tmp_path / "prs.json", tmp_path / "cache"
    calls.write_text("")
    cache.mkdir()
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("FAKE_GH_CALLS", str(calls))
    monkeypatch.setenv("FAKE_GH_PRS", str(rows))

    def set_rows(value):
        rows.write_text(json.dumps(value))
        ready_limit.forget(REPO, cache)

    def cli(*words):
        r = subprocess.run([sys.executable, "-c", _CLI, *words, "--repo", REPO,
                            "--cache-dir", str(cache)], capture_output=True, text=True,
                           cwd=Path(__file__).resolve().parent.parent,
                           env=child_env(tmp_path))
        return r.returncode, r.stdout.strip()

    set_rows.calls = lambda: [c for c in calls.read_text().splitlines() if c]
    set_rows.cli = cli
    set_rows.cache = cache
    return set_rows


def test_24_ready_allows_and_25_refuses(gh):
    gh(_prs(24))
    assert gh.cli("admit", "open", "--head", "feat/new") == (
        0, "allowed: 24 ready pull requests (limit 25)")
    assert gh.cli("admit", "ready", "--pr", "1003")[0] == 0
    gh(_prs(25, drafts=1))
    rc, out = gh.cli("admit", "open", "--head", "feat/new")
    assert rc == 3 and "25 ready pull requests" in out and "limit 25" in out, out
    rc, out = gh.cli("admit", "ready", "--pr", "2000")
    assert rc == 3 and out.startswith("refused: 25 ready"), out


def test_drafts_and_the_trains_own_pull_requests_are_not_counted(gh):
    batch = {"number": 3000, "isDraft": False, "headRefName": "batch/20270102-1629", "labels": []}
    gh(_prs(24, drafts=40, extra=[batch]))
    rc, out = gh.cli("count")
    assert (rc, out) == (0, "ready=24 draft=40 vehicles=1 open=65 limit=25")
    assert gh.cli("admit", "open", "--head", "fix/new")[0] == 0
    assert gh.cli("admit", "draft")[0] == 0


def test_a_draft_may_always_be_opened(gh):
    gh(_prs(60))
    assert gh.cli("admit", "draft") == (0, "allowed: a draft is not counted")
    assert gh.calls() == [], "a draft opening needs no count"


def test_a_security_fix_is_exempt_and_the_exemption_is_logged(gh):
    labelled = {"number": 2500, "isDraft": True, "headRefName": "fix/cage",
                "labels": [{"name": "Security"}]}
    gh(_prs(25, drafts=2, extra=[labelled]))
    rc, out = gh.cli("admit", "open", "--head", "sec/cage-fallback")
    assert rc == 0 and "security exemption for sec/cage-fallback" in out, out
    assert gh.cli("admit", "ready", "--pr", "2500")[0] == 0
    assert gh.cli("admit", "ready", "--pr", "2001")[0] == 3
    log = [json.loads(line) for line in
           (gh.cache / "ready_limit.log").read_text().splitlines()]
    assert [(r["kind"], r["action"], r["branch"], r["ready"]) for r in log] == [
        ("security_exempt", "open", "sec/cage-fallback", "25"),
        ("security_exempt", "ready", "fix/cage", "25")], log
    # A name that only contains the prefix is not a security branch.
    assert gh.cli("admit", "open", "--head", "feat/sec/x")[0] == 3


def test_a_count_above_the_default_page_of_30_is_right(gh):
    gh(_prs(40, drafts=17))
    assert gh.cli("count") == (0, "ready=40 draft=17 vehicles=0 open=57 limit=25")
    assert any("--limit 500" in c for c in gh.calls()), gh.calls()
    # The control: the same fake, asked without --limit, answers 30 rows.
    plain = subprocess.run(["gh", "pr", "list", "--json", "isDraft"],
                           capture_output=True, text=True)
    assert len(json.loads(plain.stdout)) == 30


def test_a_builder_wave_is_refused_above_the_limit_only(gh):
    gh(_prs(25, drafts=9))
    assert gh.cli("admit", "wave")[0] == 0
    gh(_prs(26))
    rc, out = gh.cli("admit", "wave", "--head", "sec/not-a-wave-exemption")
    assert rc == 3 and "26 ready pull requests" in out, out
    assert gh.cli("admit", "wave", "--max", "26")[0] == 0


def test_the_count_is_kept_for_a_minute_and_dropped_on_request(gh):
    gh(_prs(3))
    clock = [1000.0]
    ask = lambda: ready_limit.open_prs(REPO, cache_dir=gh.cache, now=lambda: clock[0])  # noqa: E731
    assert len(ask()) == 3 and len(ask()) == 3
    assert len(gh.calls()) == 1, "the second question must come from the kept answer"
    clock[0] += ready_limit.MAX_AGE + 1
    ask()
    assert len(gh.calls()) == 2, "an answer older than MAX_AGE is asked again"
    ready_limit.forget(REPO, gh.cache)
    ask()
    assert len(gh.calls()) == 3
    clock[0] -= 500  # a kept answer from the future is not trusted
    ask()
    assert len(gh.calls()) == 4


def test_an_unreadable_count_refuses(gh, monkeypatch):
    gh(_prs(1))
    monkeypatch.setenv("FAKE_GH_FAIL", "1")
    rc, out = gh.cli("admit", "open", "--head", "feat/new")
    assert rc == 3 and "could not be read" in out, out
    assert gh.cli("admit", "wave")[0] == 3
    assert gh.cli("count") == (3, "ready=unknown (gh gave no usable answer)")


def test_the_land_check_record_decides_passed(monkeypatch):
    for rec, want in (({"ok": True}, True), ({"ok": False}, False), (None, False),
                      ({"ok": "yes"}, False)):
        monkeypatch.setattr(landcheck, "read_record", lambda run, tid, rec=rec: rec)
        assert ready_limit.landtest_passed(RUN, TID) is want, rec


# -- the lander ---------------------------------------------------------------

@pytest.fixture
def lander(tmp_path, monkeypatch):
    """``land.land`` up to its ``gh pr create``: content checks and the review
    pass, the push is recorded, ``gh`` answers from ``state``."""
    r = Repo(tmp_path, monkeypatch)
    r.change("delfin/bundle.py", "BUNDLE = 1\n")
    r.commit("the lander's bundle")
    (r.wt / "scratch").mkdir(exist_ok=True)
    (r.wt / "scratch" / "PR.md").write_text("Bundle the change\n\nThe body.\n")
    state = {"create": [], "push": 0, "prs": _prs(0), "passed": False, "lists": 0}

    def fake_sh(args, cwd=None, timeout=1800):
        if args[:3] == ["gh", "pr", "list"]:
            state["lists"] += 1
            limit = int(args[args.index("--limit") + 1]) if "--limit" in args else 30
            return subprocess.CompletedProcess(args, 0, json.dumps(state["prs"][:limit]), "")
        if args[:3] == ["gh", "pr", "create"]:
            state["create"].append(list(args))
            return subprocess.CompletedProcess(args, 0, "https://example.org/pull/7\n", "")
        return subprocess.CompletedProcess(args, 1, "", "unexpected")

    def fake_push(repo, local, branch):
        state["push"] += 1
        return subprocess.CompletedProcess([], 0, "", "")

    monkeypatch.setattr(land, "ROOT", tmp_path)
    monkeypatch.setattr(land, "check", lambda wt, base, **k: (True, "checked"))
    monkeypatch.setattr(land, "members_section", lambda run: {"text": ""})
    monkeypatch.setattr(land, "squash_message",
                        lambda wt, base, title, msg="", **k: ("squash", ""))
    monkeypatch.setattr(land, "review_gate", lambda wt, run, tid, a: (True, "reviewed", {}))
    monkeypatch.setattr(land, "_push", fake_push)
    monkeypatch.setattr(land, "sh", fake_sh)
    monkeypatch.setattr(land, "_forge_repo", lambda repo: REPO)
    monkeypatch.setattr(ready_limit, "landtest_passed", lambda run, tid: state["passed"])
    state["land"] = lambda: land.land([RUN], dry_run=False, log=lambda *_: None)
    return state


def test_the_lander_opens_nothing_before_its_land_check_passed(lander):
    got = lander["land"]()
    assert [r["outcome"] for r in got] == ["error"], got
    assert "land check of this stage has not passed" in got[0]["why"], got
    assert lander["create"] == [], "gh pr create must not run"


def test_the_lander_opens_ready_below_the_limit(lander):
    lander["passed"], lander["prs"] = True, _prs(24, drafts=30)
    got = lander["land"]()
    assert [r["outcome"] for r in got] == ["opened"], got
    assert len(lander["create"]) == 1 and "--draft" not in lander["create"][0]


def test_the_lander_opens_a_draft_at_the_limit(lander):
    lander["passed"], lander["prs"] = True, _prs(25)
    got = lander["land"]()
    assert [r["outcome"] for r in got] == ["opened"], got
    assert lander["create"][0][-1] == "--draft", lander["create"]


def test_the_lander_opens_a_draft_when_the_count_cannot_be_read(lander, monkeypatch):
    lander["passed"] = True
    lander["prs"] = "not a list"
    lander["land"]()
    assert lander["create"][0][-1] == "--draft", lander["create"]


def test_a_member_without_a_land_check_opens_as_a_draft(lander):
    """A member that is no lander stage and asked for no land check: opened,
    as a draft, and the count is not even asked."""
    out = ready_limit.create(
        ["gh", "pr", "create", "--repo", REPO, "--head", "wave/r-m1"], None,
        run=RUN, tid="m1", branch="wave/r-m1", draft=False, sh=land.sh, log=lambda *_: None)
    assert out.returncode == 0
    assert lander["create"] == [["gh", "pr", "create", "--repo", REPO, "--head",
                                 "wave/r-m1", "--draft"]]
    assert lander["lists"] == 0
