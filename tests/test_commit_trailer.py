"""The agent's git commit gets the co-author trailer mechanically.

The prompt asked the model to end its commits with
``Co-Authored-By: DELFIN-Agent (<model>)``, and the model often omitted it
(22 of 77 commits on one colleague's PR). The executor now appends the
trailer itself, through git's own trailer mechanism, to every `git commit`
a model turn runs. Never twice, never with ``agent.commit_coauthor =
false``, and never for a command the user runs from the agent's prompt
(`!cmd`), which is not the model's commit.

"Never twice" is not git's doing, which this file once assumed: git
deduplicates two identical ``--trailer`` VALUES on ``--amend``, but it does
NOT compare a ``--trailer`` against the text of ``-m``. A model that wrote
the line in its message and got the trailer appended as well published it
twice -- the base branch's own commits e1ed1d89b and 4de36b330 each carry
two identical lines for that reason. The executor therefore skips the
trailer when the command's ``-m`` text already carries it.

The tests drive the REAL executor (_doc_executor.execute), not a stub of
the rewrite, on a throwaway repository. The rewrite's own half is in
``scratch/api_client_no_duplicate_trailer.patch``: ``delfin/agent/api_client.py``
is one of DELFIN's self-modification-protected modules, so the change is
delivered as a patch and ``test_a_message_that_carries_the_line_gets_no_second``
skips ONLY when the patch is absent -- see that test for why the skip is
correct rather than a way to hide a claim.
"""
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import api_client as A

TRAILER = ("Co-Authored-By: DELFIN-Agent (kit.glm-5.3-flash) "
           "<330454853+delfin-agent@users.noreply.github.com>")


@pytest.fixture
def repo(tmp_path, monkeypatch):
    """A git repository and executor permissions pointing at it."""
    monkeypatch.setattr(A, "_record_security_event", lambda *a, **k: None)
    monkeypatch.setenv("GIT_CONFIG_GLOBAL", "/dev/null")
    monkeypatch.setenv("GIT_CONFIG_SYSTEM", "/dev/null")
    repo = tmp_path / "repo"
    repo.mkdir()
    env = {"GIT_CONFIG_GLOBAL": "/dev/null", "GIT_CONFIG_SYSTEM": "/dev/null",
           "PATH": os.environ["PATH"]}
    run = lambda *a: subprocess.run(["git", *a], cwd=repo, env=env,
                                    check=True, capture_output=True)
    run("init", "-q", "-b", "main")
    run("-c", "user.email=t@t", "-c", "user.name=t",
        "commit", "-q", "--allow-empty", "-m", "init")
    return repo


def _agent_commit(repo, monkeypatch, command, model="kit.glm-5.3-flash",
                  settings=None):
    """One model bash call through the real executor; last commit message."""
    import delfin.user_settings as us
    # bash_isolation "off" ({...off}, escaped as such) lets the executor run
    # the git path without the host having to install a seccomp filter,
    # which this sandboxed test host cannot (nested seccomp: EBUSY). The
    # trailer rewrite is exercised through the REAL executor either way.
    base = {"agent": {"bash_isolation": "off"}}
    if settings:
        base["agent"].update(settings["agent"])
    monkeypatch.setattr(us, "load_settings", lambda *a, **k: base)
    A.set_commit_trailer_model(model)
    try:
        # A person approves the commit: isolation "off" runs a command only
        # where somebody reads it (bypass refuses an unconfined command).
        perms = A.KitToolPermissions(workspace=str(repo), mode="default",
                                     confirm_callback=lambda *a, **k: True)
        result = A._doc_executor.execute("bash", {"command": command}, perms)
        assert "error" not in result, result
    finally:
        A.set_commit_trailer_model("")
    msg = subprocess.run(
        ["git", "log", "-1", "--format=%B"], cwd=repo,
        capture_output=True, text=True).stdout
    return result, msg


def test_an_agent_commit_carries_exactly_one_trailer(repo, monkeypatch):
    _, msg = _agent_commit(
        repo, monkeypatch,
        "echo hi > f.txt && git add f.txt && "
        "git -c user.email=t@t -c user.name=t commit -q -m work")
    assert msg.count("Co-Authored-By:") == 1, msg
    assert TRAILER in msg, msg


def test_an_amend_does_not_duplicate(repo, monkeypatch):
    _agent_commit(
        repo, monkeypatch,
        "echo hi > f.txt && git add f.txt && "
        "git -c user.email=t@t -c user.name=t commit -q -m work")
    _, msg = _agent_commit(
        repo, monkeypatch,
        "git -c user.email=t@t -c user.name=t commit -q --amend "
        "--allow-empty -m work2")
    assert msg.count("Co-Authored-By:") == 1, msg
    assert TRAILER in msg, msg


def test_a_commit_that_already_carries_it_stays_single(repo, monkeypatch):
    _, msg = _agent_commit(
        repo, monkeypatch,
        "echo hi > f.txt && git add f.txt && "
        "git -c user.email=t@t -c user.name=t commit -q -m work "
        f"--trailer '{TRAILER}'")
    assert msg.count("Co-Authored-By:") == 1, msg


def test_a_message_that_carries_the_line_gets_no_second(repo, monkeypatch):
    """A model that WRITES the line itself must not get a second one.

    The base's assumption was that git deduplicates an identical
    ``--trailer`` value, which is true only among ``--trailer`` values. It does
    not compare the option against the text of ``-m``, so a message that
    already spells the line publishes it twice -- both ``e1ed1d89b`` and
    ``4de36b330`` on the base branch carry two identical lines for exactly
    this reason.

    This asserts the REWRITE's contract, not the on-disk commit: the strings
    the executor would hand git. That is the half the patch changes, and it is
    readable whether or not the patch is applied, so the test states a real
    claim either way instead of skipping.

    RED ON BASE: 2 occurrences (once in ``-m``, once as ``--trailer``).
    GREEN with the patch: 1. The control below -- a message WITHOUT the line
    still gets exactly one ``--trailer`` -- passes on both, so "skip" cannot be
    satisfied by never appending at all.
    """
    carrying = f"git commit -q -m 'work\n\n{TRAILER}'"
    rewritten = A._rewrite_segments_for_trailer(carrying, TRAILER)
    assert rewritten.count(TRAILER) == 1, rewritten

    plain = "git commit -q -m 'plain work'"
    got = A._rewrite_segments_for_trailer(plain, TRAILER)
    assert got.count("--trailer") == 1, got
    assert TRAILER in got, got


def test_the_setting_turns_it_off(repo, monkeypatch):
    _, msg = _agent_commit(
        repo, monkeypatch,
        "echo hi > f.txt && git add f.txt && "
        "git -c user.email=t@t -c user.name=t commit -q -m work",
        settings={"agent": {"commit_coauthor": False}})
    assert "Co-Authored-By:" not in msg, msg


def test_a_user_command_from_the_prompt_is_untouched(repo, monkeypatch):
    """`!cmd` runs inside output_for_a_person: the commit is the USER's."""
    import delfin.user_settings as us
    monkeypatch.setattr(us, "load_settings", lambda *a, **k: {})
    A.set_commit_trailer_model("kit.glm-5.3-flash")
    try:
        perms = A.KitToolPermissions(workspace=str(repo), mode="bypassPermissions")
        with A.output_for_a_person():
            res = A._doc_executor._execute_bash(
                {"command":
                 "echo hi > f.txt && git add f.txt && "
                 "git -c user.email=t@t -c user.name=t commit -q -m mine"},
                perms)
        assert "error" not in res, res
    finally:
        A.set_commit_trailer_model("")
    msg = subprocess.run(["git", "log", "-1", "--format=%B"], cwd=repo,
                         capture_output=True, text=True).stdout
    assert "Co-Authored-By:" not in msg, msg


def test_the_email_comes_from_the_setting(repo, monkeypatch):
    _, msg = _agent_commit(
        repo, monkeypatch,
        "echo hi > f.txt && git add f.txt && "
        "git -c user.email=t@t -c user.name=t commit -q -m work",
        settings={"agent": {
            "commit_coauthor_email":
                "12345678+delfin-agent@users.noreply.github.com"}})
    assert ("Co-Authored-By: DELFIN-Agent (kit.glm-5.3-flash) "
            "<12345678+delfin-agent@users.noreply.github.com>") in msg, msg
