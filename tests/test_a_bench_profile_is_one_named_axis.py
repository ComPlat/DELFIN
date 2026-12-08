"""A `bench ab --profile` pair moves a NAMED set of harness settings as one axis.

The bench already had a one-key axis (``--switch``). A harness PROFILE — the
goal's own example is "two compaction settings" — needs several registered
switches together, and ``run()`` refused more than one key outright. These
tests measure the profile form through the argv a person types
(``cli.main(["bench", "ab", ...])``), not by calling the helper:

* a profile of two registered switches reaches the pair and credits the
  difference to the profile's NAME;
* the profile is NOT a hole in the isolation guard: a setting the pair's own
  environment rests on, an unreadable name and a credential are all still
  refused — per setting, by the same gate ``--switch`` passes;
* a malformed profile is refused and says which part is wrong;
* a profile and a ``--switch`` together are two declared axes, refused.

RED on the base (measured): ``--profile`` does not exist there, so every argv
below dies in argparse with "unrecognized arguments" and the words
``bench ab refused`` never appear. The control below — the same two commits
WITHOUT a profile — is green on both sides.

NO MODEL IS CALLED and no attempt runs: each case is refused, or reaches the
task-selection refusal, before a worktree is created.
"""

from __future__ import annotations

import subprocess
from pathlib import Path


def _repo(tmp_path: Path) -> tuple[Path, str]:
    """A real repository with one commit; returns ``(path, commit)``."""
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
    return repo, git("rev-parse", "HEAD")


def _bench(repo: Path, argv: list[str], monkeypatch, capsys) -> tuple[int, str, str]:
    """``cli.main`` with ``argv`` from inside ``repo``, output captured."""
    from delfin.agent import cli

    monkeypatch.chdir(repo)
    rc = cli.main(argv)
    got = capsys.readouterr()
    return rc, got.out, got.err


class TestAProfileIsOneNamedAxis:
    """Two registered switches under one name reach the pair."""

    def test_a_two_setting_profile_is_not_refused_as_two_axes(
            self, tmp_path, monkeypatch, capsys):
        """The defect this exists for: two keys used to be refused outright."""
        repo, commit = _repo(tmp_path)
        rc, _out, err = _bench(
            repo,
            ["bench", "ab", "--model", "m", "--base", commit, "--head", commit,
             "--task", "t-does-not-matter",
             "--profile", "classifier-off=DELFIN_CLASSIFIER=off,"
                          "DELFIN_VERIFY_NUDGE=off"],
            monkeypatch, capsys)
        assert "declares 2 axes" not in err, (
            "a NAMED profile of two registered switches is one axis and must "
            f"not be refused as two; stderr={err[-500:]!r}")
        assert "bench ab refused" not in err or "profile" not in err.lower() or \
            "is refused" not in err, (
                "the profile itself must not be refused, whatever else the "
                f"pair then refuses: {err[-500:]!r}")
        # It reaches the NEXT refusal -- the task id matches nothing -- which is
        # proof the profile passed the axis gate and the run was attempted.
        assert rc in (1, 2), f"unexpected exit {rc}: {err[-400:]!r}"
        assert "t-does-not-matter" in (err + _out), (
            "the run must get as far as the task selection to show the profile "
            f"was accepted as an axis: {err[-500:]!r} {_out[-500:]!r}")


class TestAProfileIsNotAHoleInTheIsolation:
    """Each setting passes the same per-key gate a single --switch passes."""

    def test_a_profile_setting_from_the_isolation_set_is_refused(
            self, tmp_path, monkeypatch, capsys):
        repo, commit = _repo(tmp_path)
        rc, _out, err = _bench(
            repo,
            ["bench", "ab", "--model", "m", "--base", commit, "--head", commit,
             "--profile", "sneaky=DELFIN_CLASSIFIER=off,HOME=/tmp"],
            monkeypatch, capsys)
        assert rc == 2, f"expected the refusal (2), got {rc}: {err[-400:]!r}"
        assert "bench ab refused" in err, (
            f"the refusal must come from bench_ab, not argparse: {err[-400:]!r}")
        assert "HOME" in err and "isolation" in err, (
            "the refusal must name the offending setting and why it is one: "
            f"{err[-500:]!r}")

    def test_a_profile_setting_no_product_reader_answers_to_is_refused(
            self, tmp_path, monkeypatch, capsys):
        """An axis that cannot fail: the rule-5 defect."""
        repo, commit = _repo(tmp_path)
        rc, _out, err = _bench(
            repo,
            ["bench", "ab", "--model", "m", "--base", commit, "--head", commit,
             "--profile", "dead=NOT_A_REAL_SWITCH=1"],
            monkeypatch, capsys)
        assert rc == 2, f"expected the refusal (2), got {rc}: {err[-400:]!r}"
        assert "NOT_A_REAL_SWITCH" in err, (
            f"the unreadable name must be quoted back: {err[-500:]!r}")
        assert "no product reader" in err, (
            f"the reason must be that nothing reads it: {err[-400:]!r}")

    def test_a_profile_setting_that_is_a_credential_is_refused(
            self, tmp_path, monkeypatch, capsys):
        repo, commit = _repo(tmp_path)
        rc, _out, err = _bench(
            repo,
            ["bench", "ab", "--model", "m", "--base", commit, "--head", commit,
             "--profile", "leak=SOME_API_KEY=secret"],
            monkeypatch, capsys)
        assert rc == 2, f"expected the refusal (2), got {rc}: {err[-400:]!r}"
        assert "credential" in err, (
            f"a credential is not a behaviour axis: {err[-400:]!r}")
        assert "secret" not in err, (
            "the refusal must not echo the value of a credential: "
            f"{err[-300:]!r}")


class TestAMalformedProfileSaysWhatIsWrong:
    """A declaration with no name, no settings or a duplicate key is refused."""

    def test_a_profile_without_a_name_is_refused(self, tmp_path, monkeypatch, capsys):
        repo, commit = _repo(tmp_path)
        rc, _out, err = _bench(
            repo,
            ["bench", "ab", "--model", "m", "--base", commit, "--head", commit,
             "--profile", "DELFIN_CLASSIFIER=off"],
            monkeypatch, capsys)
        assert rc == 2, f"expected the refusal (2), got {rc}: {err[-400:]!r}"
        assert "NAME=KEY=VALUE" in err, (
            f"the refusal must state the shape it wanted: {err[-400:]!r}")

    def test_a_setting_declared_twice_is_refused(self, tmp_path, monkeypatch, capsys):
        repo, commit = _repo(tmp_path)
        rc, _out, err = _bench(
            repo,
            ["bench", "ab", "--model", "m", "--base", commit, "--head", commit,
             "--profile", "twice=DELFIN_CLASSIFIER=off,DELFIN_CLASSIFIER=on"],
            monkeypatch, capsys)
        assert rc == 2, f"expected the refusal (2), got {rc}: {err[-400:]!r}"
        assert "declared twice" in err, (
            "two values for one key would leave the worker holding whichever "
            f"came last while the report claims both: {err[-400:]!r}")


    def test_a_setting_with_an_empty_value_is_refused(
            self, tmp_path, monkeypatch, capsys):
        """``--switch K=`` is refused as "not a declared axis"; the same
        setting inside a profile is the same non-axis and must be too."""
        repo, commit = _repo(tmp_path)
        rc, _out, err = _bench(
            repo,
            ["bench", "ab", "--model", "m", "--base", commit, "--head", commit,
             "--profile", "empty=DELFIN_CLASSIFIER=off,DELFIN_VERIFY_NUDGE="],
            monkeypatch, capsys)
        assert rc == 2, f"expected the refusal (2), got {rc}: {err[-400:]!r}"
        assert "DELFIN_VERIFY_NUDGE" in err, (
            f"the refusal must name the setting with no value: {err[-400:]!r}")

class TestAProfileAndASwitchAreTwoAxes:
    """Two declared axes are two axes however they are spelled."""

    def test_profile_and_switch_together_are_refused(
            self, tmp_path, monkeypatch, capsys):
        repo, commit = _repo(tmp_path)
        rc, _out, err = _bench(
            repo,
            ["bench", "ab", "--model", "m", "--base", commit, "--head", commit,
             "--profile", "p=DELFIN_CLASSIFIER=off",
             "--switch", "DELFIN_VERIFY_NUDGE=off"],
            monkeypatch, capsys)
        assert rc == 2, f"expected the refusal (2), got {rc}: {err[-400:]!r}"
        assert "two declared axes" in err, (
            f"the two must be answered as two axes: {err[-400:]!r}")


class TestTheControlStillWorksWithoutAProfile:
    """Green on BOTH sides: a commit pair with no declared axis is unchanged."""

    def test_a_plain_commit_pair_is_not_refused_for_a_profile_reason(
            self, tmp_path, monkeypatch, capsys):
        repo, commit = _repo(tmp_path)
        rc, _out, err = _bench(
            repo,
            ["bench", "ab", "--model", "m", "--base", commit, "--head", commit,
             "--task", "t-does-not-matter"],
            monkeypatch, capsys)
        assert "profile" not in err.lower(), (
            f"no profile was declared, so none may be mentioned: {err[-400:]!r}")
        assert rc in (1, 2), f"unexpected exit {rc}: {err[-400:]!r}"
