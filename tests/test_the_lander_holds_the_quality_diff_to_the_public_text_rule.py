"""The quality diff the lander attaches is PUBLIC text, so it is checked.

The lander refuses a member's scratch/PR.md when it carries a home path or
the local user's name -- that text goes into the PR body of a public forge.
The quality diff is appended to the same body and comes from somewhere just
as untrusted: callable names, file paths and raw git stderr read out of the
member's worktree. It bypassed the check, so a landing could publish a name
it would have refused in the member's own prose.

These tests drive ``land.main`` -- the product entry point -- with the
external boundaries stubbed exactly the way the existing land tests stub
them (push, forge lookup, ``gh``), and read the ``--body-file`` the lander
handed gh. The diff itself is NOT stubbed: the member's worktree is a real
repository, the diff is the product's own ``diff_revs_text``, and the leak
is a real module-level callable named after the local user. A stub would
have measured the stub.

Red on the base for the named reason: there the diff text reaches the body
unchecked, so the planted name arrives in it.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

PERSON = "person@example.org"
AGENT = "330454853+delfin-agent@users.noreply.github.com"
RUN = "night9"
TID = "n9a"
#: The local user's name, as the lander's own check reads it
#: (``HOME.name``). The planted callable carries it, which is the shape a
#: scanned file name or a traceback takes when it reaches the diff.
SITE_USER = "siteuser"
LEAK_FUNCTION = "siteuser_helper"
#: The scan is defined on a population (``_MIN_DEFINITIONS`` module-level
#: callables), so a worktree that wants a MEASURED diff has to BE one.
FILLER_N = 320


@pytest.fixture(autouse=True)
def _the_proof_of_effect_rule_has_its_own_cases(monkeypatch):
    """These cases measure another refusal of the land stage. The rule that
    a PR.md carries a Proof of effect section is measured in
    tests/test_a_pull_request_proves_its_effect.py and, through the land
    loop, in tests/test_the_pr_cut_waits_for_the_fixer.py; here it answers
    "" so the fixture descriptions stay about their own rule."""
    from delfin.agent import ci_proof_of_effect

    monkeypatch.setattr(ci_proof_of_effect, "refusal", lambda *a, **k: "")


def _filler_source() -> str:
    lines = ['"""filler: reached through one dispatch dict"""', ""]
    for i in range(FILLER_N):
        lines.append(f"def reached_{i}():")
        lines.append(f"    return {i}")
        lines.append("")
    lines.append("DISPATCH = {")
    for i in range(FILLER_N):
        lines.append(f'    "reached_{i}": reached_{i},')
    lines.append("}")
    lines.append("")
    return "\n".join(lines)


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True,
                       text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


def _make_swarm(tmp_path, monkeypatch, *, delfin: bool,
                leak_name: str = "") -> dict:
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "tests").mkdir()
    env = {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": PERSON,
           "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": PERSON,
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"),
           "HOME": str(tmp_path / SITE_USER), "PATH": os.environ["PATH"]}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    (tmp_path / SITE_USER).mkdir()
    _git("init", "-q", "-b", "main", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "tests" / "test_old.py").write_text(
        "def test_already_passing():\n    assert True\n")
    if delfin:
        (wt / "delfin" / "agent").mkdir(parents=True)
        (wt / "tests" / "fixtures").mkdir()
        (wt / "delfin" / "__init__.py").write_text("")
        (wt / "delfin" / "agent" / "__init__.py").write_text("")
        (wt / "delfin" / "agent" / "filler.py").write_text(_filler_source())
        (wt / "tests" / "fixtures" / "unmounted_capabilities.txt").write_text(
            "")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    (wt / "tests" / "test_new.py").write_text(
        "def test_the_change():\n    assert 1 + 1 == 2\n")
    if leak_name:
        (wt / "delfin" / "agent" / "leak.py").write_text(
            f"def {leak_name}():\n    return 1\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add the change", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main", "model": "alias-code"}}}}))

    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    # HOME is read once at import, so the check's own input is what is set:
    # the local user's name this landing would publish.
    monkeypatch.setattr(pr_bot, "HOME", tmp_path / SITE_USER)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda py, tree, tests, **k: (True, "stubbed green"))
    monkeypatch.setattr(pr_bot, "proof_refusal", lambda *a, **k: "")
    monkeypatch.setattr(pr_bot, "test_duty",
                        lambda *a, **k: {"ran": [], "notes": "stubbed"})
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda wt, run, tid, agent:
                        (True, "stubbed pass", {"stub": True}))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    if hasattr(pr_bot, "coauthor_email"):
        monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    return {"root": tmp_path, "wt": wt, "run": RUN, "tid": TID}


class _Proc:
    returncode = 0
    stdout = "https://forge.example/pull/1\n"
    stderr = ""


@pytest.fixture
def fake_gh(monkeypatch):
    """Push and gh stubbed at the module's external boundary; the argv and
    the body-file CONTENT the lander handed gh are captured."""
    seen = {"push": 0, "gh": None, "body": None}

    def fake_push(repo, local, branch):
        seen["push"] += 1
        return _Proc()

    def fake_sh(args, cwd=None, timeout=1800):
        args = list(args)
        if args[:3] == ["gh", "pr", "create"]:
            seen["gh"] = args
            i = args.index("--body-file")
            with open(args[i + 1], encoding="utf-8") as fh:
                seen["body"] = fh.read()
        return _Proc()

    monkeypatch.setattr(pr_bot, "_push", fake_push)
    monkeypatch.setattr(pr_bot, "sh", fake_sh)
    monkeypatch.setattr(pr_bot, "_forge_repo", lambda repo: "owner/name")
    return seen


def _write_ready_pr(swarm):
    body = ("a package row\n\n"
            "| package | test | realrun | decision |\n"
            "|---|---|---|---|\n"
            "| q3 | `tests/test_new.py` | inline-xyz | done |\n")
    (swarm["wt"] / "scratch" / "PR.md").write_text("# a title\n\n" + body)


def test_a_callable_named_after_the_user_is_not_published(
        tmp_path, monkeypatch, fake_gh):
    """INPUT THAT FAILS IT: attaching the diff without the public-text check.

    The branch adds a module-level callable named after the local user; the
    real diff names it in its "new dead names" line. With the check, the
    ATTACHMENT is dropped and the landing still happens -- the member's own
    text and the PR are not the thing being refused.
    """
    swarm = _make_swarm(tmp_path, monkeypatch, delfin=True,
                        leak_name=LEAK_FUNCTION)
    assert pr_bot.HOME.name == SITE_USER, pr_bot.HOME
    _write_ready_pr(swarm)
    pr_bot.main([RUN, "--push"])
    assert fake_gh["push"] == 1, "the fixture never reached the push gate"
    assert fake_gh["gh"] is not None, "gh pr create was never called"
    body = fake_gh["body"]
    assert SITE_USER not in body, body[-600:]
    assert "## quality diff" not in body, body[-600:]
    # The branch's own text still went out.
    assert "a package row" in body
    # The worktree copy is the same text, so it is not written either.
    assert not (swarm["wt"] / "scratch" / "QUALITY_DIFF.md").exists()


def test_a_clean_quality_diff_is_still_attached(tmp_path, monkeypatch,
                                                fake_gh):
    """CONTROL, green on both sides: a diff with nothing to hide lands.

    A checker that refused everything -- or a lander that stopped attaching
    -- would pass the test above and fail this one.
    """
    swarm = _make_swarm(tmp_path, monkeypatch, delfin=True)
    _write_ready_pr(swarm)
    pr_bot.main([RUN, "--push"])
    body = fake_gh["body"]
    assert "## quality diff" in body, body[-600:]
    assert "improved (unreached -> reached):" in body
    assert "regressed (reached -> unreached):" in body
    assert (swarm["wt"] / "scratch" / "QUALITY_DIFF.md").is_file()


def test_the_landing_log_says_what_the_attachment_cost(tmp_path, monkeypatch,
                                                      fake_gh):
    """A landing pays wall time for this section, and the log says how much.

    Measured on this tree the diff takes ~40 s (two ``git archive``
    extractions plus two scans), so a landing that looks slow has an
    address for its minute. Input that fails it: attaching silently.
    """
    swarm = _make_swarm(tmp_path, monkeypatch, delfin=True)
    _write_ready_pr(swarm)
    pr_bot.main([RUN, "--push"])
    assert "quality diff took" in capsys_text(monkeypatch, pr_bot)


def test_an_unmeasured_diff_is_attached_and_says_so_in_the_log(
        tmp_path, monkeypatch, fake_gh, capsys):
    """A worktree with no ``delfin/agent`` gives an unmeasured diff.

    It is still attached -- the text says the side was not measured, which
    is the honest section -- and the landing log says so too, so a reader of
    the run does not mistake it for a measurement.
    """
    swarm = _make_swarm(tmp_path, monkeypatch, delfin=False)
    _write_ready_pr(swarm)
    pr_bot.main([RUN, "--push"])
    body = fake_gh["body"]
    assert "## quality diff" in body
    assert "not measured: no module-level callables under delfin/agent" in body
    assert "a side was not measured" in capsys.readouterr().out


def capsys_text(monkeypatch, module):
    """The captured stdout of ``pr_bot.main`` -- read back through the
    module's own ``print``, since main() logs with the function it was
    given at import time."""
    return _CAPTURED["text"]


_CAPTURED = {"text": ""}


@pytest.fixture(autouse=True)
def _capture_land_log(monkeypatch):
    """Keep what ``pr_bot.main`` logged, for the timing assertion.

    ``land.main`` passes its own ``log`` into ``land()``; wrapping ``print``
    inside the module would miss it, so the module's ``log`` default is what
    is watched -- the same call the operator's terminal receives.
    """
    _CAPTURED["text"] = ""
    real_land = pr_bot.land

    def watching_land(runs=None, *, dry_run=True, only=None, log=print):
        def tee(msg):
            _CAPTURED["text"] += str(msg) + "\n"
            log(msg)
        return real_land(runs, dry_run=dry_run, only=only, log=tee)

    monkeypatch.setattr(pr_bot, "land", watching_land)
    yield
