"""A `bench ab --switch` pair is ONE commit, and the switch cannot undo the side's isolation.

Two refusals, each measured through ``cli.main`` — the argv a person types,
the subparser, the dispatch and ``bench_ab.run``'s own gate:

1. **A switch pair is one commit.** ``--switch`` compares one behaviour switch
   on ONE commit: the report says "the sides differ in the switch and in
   nothing else", and that sentence is FALSE as soon as the two refs resolve
   two commits, because the sides then differ in the code too and a difference
   could be credited to neither. The verb refuses and names BOTH sides (ref and
   abbreviated commit). Measured 2026-12-04 on the base: the same argv was
   refused only by argparse, because ``--switch`` did not exist there.

2. **A switch cannot undo the side isolation.** ``_child_env`` builds a fresh
   ``HOME``, the side's own tree first on ``PYTHONPATH``, its own PATH and a
   scratch state root, and then applies the switch LAST. So
   ``--switch HOME=...`` / ``PYTHONPATH=...`` / ``PATH=...`` / ``XDG_*`` /
   ``DELFIN_STATE=...`` would put the attempt back into the real user's world:
   it could read the person's state, import another tree than the side's, or
   write into the real home. A credential is refused for the same one-instrument
   reason, and a name no reader answers to for the rule-5 reason (an axis that
   cannot fail).

Red on origin/main: neither refusal exists — ``--switch`` is an unknown option
there, so every argv below dies in argparse before the module is reached, and
the words ``bench ab refused`` never appear. Green here, with a control that is
green on both sides: the same two commits WITHOUT ``--switch`` are an ordinary
commit pair.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest


def _repo_with_two_commits(tmp_path: Path) -> tuple[Path, str, str]:
    """A real repository with two commits; returns ``(path, c1, c2)``."""
    repo = tmp_path / "repo"
    repo.mkdir()

    def git(*args: str) -> str:
        return subprocess.run(["git", *args], cwd=str(repo), check=True,
                              capture_output=True, text=True).stdout.strip()

    git("init", "-q")
    git("config", "user.email", "t@example.invalid")
    git("config", "user.name", "t")
    (repo / "a.txt").write_text("one\n", encoding="utf-8")
    git("add", "-A")
    git("commit", "-qm", "one")
    first = git("rev-parse", "HEAD")
    (repo / "a.txt").write_text("two\n", encoding="utf-8")
    git("add", "-A")
    git("commit", "-qm", "two")
    second = git("rev-parse", "HEAD")
    return repo, first, second


def _bench_ab(argv: list[str], capsys) -> tuple[int, str, str]:
    """``cli.main`` with the argv, from inside a repository, capturing output."""
    from delfin.agent import cli

    rc = cli.main(argv)
    got = capsys.readouterr()
    return rc, got.out, got.err


def _in_repo(repo: Path, monkeypatch) -> None:
    monkeypatch.chdir(repo)


# ---------------------------------------------------------------------------
# Item 1 — a switch pair is one commit
# ---------------------------------------------------------------------------


class TestASwitchPairIsOneCommit:
    """Two different commits + ``--switch`` is refused, naming both sides."""

    def test_two_commits_with_a_switch_are_refused_naming_both(
            self, tmp_path, monkeypatch, capsys):
        repo, first, second = _repo_with_two_commits(tmp_path)
        _in_repo(repo, monkeypatch)
        rc, out, err = _bench_ab(
            ["bench", "ab", "--model", "m", "--base", first, "--head", second,
             "--task", "t-does-not-matter",
             "--switch", "agent.compaction.candidate=1"], capsys)
        assert rc == 2, (
            "a switch pair over two different commits must be refused with 2; "
            f"got {rc}. stdout={out[-400:]!r} stderr={err[-400:]!r}")
        assert "bench ab refused" in err, (
            f"the refusal must come from bench_ab, not from argparse: {err[-400:]!r}")
        assert first[:12] in err and second[:12] in err, (
            "the refusal must name BOTH sides' commits, so a reader can see "
            f"which ref is which: {err[-500:]!r}")
        assert first[:12] != second[:12]

    def test_the_refusal_names_the_refs_the_person_typed(
            self, tmp_path, monkeypatch, capsys):
        repo, first, second = _repo_with_two_commits(tmp_path)
        _in_repo(repo, monkeypatch)
        rc, _out, err = _bench_ab(
            ["bench", "ab", "--model", "m", "--base", "HEAD~1", "--head", "HEAD",
             "--task", "t-does-not-matter",
             "--switch", "agent.compaction.candidate=1"], capsys)
        assert rc == 2, f"expected the refusal, got {rc}: {err[-300:]!r}"
        assert "'HEAD~1'" in err and "'HEAD'" in err, (
            f"the refs a person typed must be quoted back: {err[-500:]!r}")
        assert "bench ab refused" in err

    def test_the_same_commit_with_the_switch_is_not_refused_for_that_reason(
            self, tmp_path, monkeypatch, capsys):
        """The positive control: one commit + a switch is a legal pair.

        It reaches the NEXT refusal (the task id matches nothing) and never
        the one-commit refusal, which would make the gate unusable for the
        pair it exists to allow.
        """
        repo, _first, second = _repo_with_two_commits(tmp_path)
        _in_repo(repo, monkeypatch)
        rc, _out, err = _bench_ab(
            ["bench", "ab", "--model", "m", "--base", second, "--head", second,
             "--task", "t-does-not-matter",
             "--switch", "agent.compaction.candidate=1"], capsys)
        assert rc == 2, f"expected the next refusal, got {rc}: {err[-300:]!r}"
        assert "bench ab refused" in err
        assert "matched no task" in err, (
            "one commit + a switch must get PAST the pair gate and be refused "
            f"later, for the selection: {err[-400:]!r}")
        assert "two commits" not in err

    def test_two_commits_without_a_switch_are_not_refused(
            self, tmp_path, monkeypatch, capsys):
        """The control the base also passes: a commit pair is the default form.

        Without ``--switch`` the two commits are the whole point, so the run
        must get past both gates to the same later refusal (selection).
        """
        repo, first, second = _repo_with_two_commits(tmp_path)
        _in_repo(repo, monkeypatch)
        rc, _out, err = _bench_ab(
            ["bench", "ab", "--model", "m", "--base", first, "--head", second,
             "--task", "t-does-not-matter"], capsys)
        assert rc == 2, f"expected the selection refusal, got {rc}: {err[-300:]!r}"
        assert "matched no task" in err, (
            f"a commit pair must reach the selection: {err[-400:]!r}")
        assert "same-commit pair" not in err
        assert "two commits" not in err


# ---------------------------------------------------------------------------
# Item 2 — the switch cannot undo the side isolation
# ---------------------------------------------------------------------------


#: One key per cause, so a broken branch on any of them is named. The value is
#: never resolved: the refusal happens before a side exists.
FORBIDDEN_ISOLATION = [
    "HOME=/tmp/elsewhere",
    "PYTHONPATH=/tmp/somewhere",
    "PATH=/tmp/bin",
    "XDG_CONFIG_HOME=/tmp/xdg",
    "DELFIN_STATE=/tmp/state",
    "DELFIN_SCRATCH_STATE=/tmp/scratch",
]
FORBIDDEN_CREDENTIAL = ["OPENAI_API_KEY=sk-planted", "ANTHROPIC_API_KEY=sk-planted"]
UNREAD = ["SOMETHING_NOTHING_READS=1", "DELFIN_NO_SUCH_SWITCH=1"]


class TestTheSwitchCannotUndoTheIsolation:

    @pytest.mark.parametrize("pair", FORBIDDEN_ISOLATION)
    def test_a_key_of_the_pairs_own_isolation_is_refused(
            self, pair, tmp_path, monkeypatch, capsys):
        repo, _first, second = _repo_with_two_commits(tmp_path)
        _in_repo(repo, monkeypatch)
        rc, _out, err = _bench_ab(
            ["bench", "ab", "--model", "m", "--base", second, "--head", second,
             "--task", "t-does-not-matter", "--switch", pair], capsys)
        key = pair.split("=", 1)[0]
        assert rc == 2, (
            f"--switch {key}=... must be refused with 2; got {rc}: "
            f"{err[-300:]!r}")
        assert "bench ab refused" in err, (
            f"the refusal must come from bench_ab, not argparse: {err[-400:]!r}")
        assert key in err, f"the refusal must name the key: {err[-400:]!r}"
        assert "isolation" in err, (
            "the refusal must say the key is the pair's own isolation, which "
            f"is why it cannot be an axis: {err[-400:]!r}")

    @pytest.mark.parametrize("pair", FORBIDDEN_CREDENTIAL)
    def test_a_credential_is_refused_as_an_axis(
            self, pair, tmp_path, monkeypatch, capsys):
        repo, _first, second = _repo_with_two_commits(tmp_path)
        _in_repo(repo, monkeypatch)
        rc, _out, err = _bench_ab(
            ["bench", "ab", "--model", "m", "--base", second, "--head", second,
             "--task", "t-does-not-matter", "--switch", pair], capsys)
        key = pair.split("=", 1)[0]
        assert rc == 2, f"--switch {key}=... must be refused: {err[-300:]!r}"
        assert "bench ab refused" in err
        assert key in err
        assert "credential" in err, (
            f"the refusal must say it is a credential: {err[-400:]!r}")

    @pytest.mark.parametrize("pair", UNREAD)
    def test_a_name_no_reader_answers_to_is_refused(
            self, pair, tmp_path, monkeypatch, capsys):
        repo, _first, second = _repo_with_two_commits(tmp_path)
        _in_repo(repo, monkeypatch)
        rc, _out, err = _bench_ab(
            ["bench", "ab", "--model", "m", "--base", second, "--head", second,
             "--task", "t-does-not-matter", "--switch", pair], capsys)
        key = pair.split("=", 1)[0]
        assert rc == 2, f"--switch {key}=... must be refused: {err[-300:]!r}"
        assert "bench ab refused" in err
        assert key in err
        assert "no product reader" in err, (
            "an unread name must be refused for rule 5's reason -- an axis "
            f"nothing reads cannot fail: {err[-400:]!r}")

    @pytest.mark.parametrize("pair", [
        "agent.compaction.candidate=1",
        "DELFIN_AUTO_VERIFY=off",
        "DELFIN_VERIFY_NUDGE=test",
        "DELFIN_CLASSIFIER=off",
        "DELFIN_CONTEXT_WINDOW_CAP=40000",
    ])
    def test_a_registered_switch_is_not_the_gate_that_refuses(
            self, pair, tmp_path, monkeypatch, capsys):
        """The allow-list must be a list, not a wall: each registered name passes.

        Each reaches the NEXT refusal (no task matched), so the key gate let it
        through. Without this control a gate that refused everything would
        satisfy every test above.
        """
        repo, _first, second = _repo_with_two_commits(tmp_path)
        _in_repo(repo, monkeypatch)
        rc, _out, err = _bench_ab(
            ["bench", "ab", "--model", "m", "--base", second, "--head", second,
             "--task", "t-does-not-matter", "--switch", pair], capsys)
        assert rc == 2, f"expected the selection refusal, got {rc}: {err[-300:]!r}"
        assert "matched no task" in err, (
            f"{pair.split('=', 1)[0]} must pass the switch gate and be refused "
            f"only later, for the selection: {err[-400:]!r}")


# ---------------------------------------------------------------------------
# The registry is not a list of wishes: each name has a product reader
# ---------------------------------------------------------------------------


class TestEveryRegisteredSwitchHasAReader:
    """A name in the registry that nothing reads is the defect rule 5 names.

    Each assertion drives the READER and shows the value took effect, so a
    registry entry that stopped matching its reader fails here rather than
    passing a set-membership check.
    """

    def test_the_compaction_candidate_is_read_at_its_dotted_spelling(
            self, monkeypatch):
        from delfin.agent import bench_ab, working_state
        assert working_state.CANDIDATE_SWITCH in bench_ab.SWITCH_NAMES
        monkeypatch.delenv(working_state.CANDIDATE_ENV, raising=False)
        monkeypatch.setenv(working_state.CANDIDATE_SWITCH, "1")
        assert working_state._candidate_on() is True
        monkeypatch.setenv(working_state.CANDIDATE_SWITCH, "0")
        assert working_state._candidate_on() is False

    def test_auto_verify_is_read(self, monkeypatch):
        from delfin.agent import api_client, bench_ab
        assert "DELFIN_AUTO_VERIFY" in bench_ab.SWITCH_NAMES
        monkeypatch.setenv("DELFIN_AUTO_VERIFY", "off")
        mode, _cmd = api_client._resolve_auto_verify()
        assert mode == "off"
        monkeypatch.setenv("DELFIN_AUTO_VERIFY", "syntax")
        assert api_client._resolve_auto_verify()[0] == "syntax"

    def test_verify_nudge_is_read(self, monkeypatch):
        from delfin.agent import api_client, bench_ab
        assert "DELFIN_VERIFY_NUDGE" in bench_ab.SWITCH_NAMES
        monkeypatch.setenv("DELFIN_VERIFY_NUDGE", "test")
        assert api_client._resolve_verify_nudge() == "test"

    def test_the_context_cap_is_read(self, monkeypatch):
        from delfin.agent import bench_ab, context_window
        assert "DELFIN_CONTEXT_WINDOW_CAP" in bench_ab.SWITCH_NAMES
        monkeypatch.setenv("DELFIN_CONTEXT_WINDOW_CAP", "40000")
        assert context_window.capped_window(200000) == 40000
        monkeypatch.delenv("DELFIN_CONTEXT_WINDOW_CAP")
        assert context_window.capped_window(200000) == 200000
