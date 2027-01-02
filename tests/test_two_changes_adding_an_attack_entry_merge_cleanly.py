"""Two changes that each add one fixture entry merge without a conflict.

Input: a scratch git repository holding a fixture, and two branches that each
add one entry to it. Output: what ``git merge`` says.

The defect, replayed first so the claim can fail. A fixture that stores a
total beside a list in one file makes every change edit the total and append
at the list's end. Two such branches conflict, and a conflict in a merge
train costs a hand merge and another CI run. Measured on 2027-01-02: six of
fifteen pull requests of one train were dropped for this and nothing else.

The layout ``tests/fixture_entries.py`` reads: each change adds a file of its
own under ``<name>.d/`` and no total is stored. The same two branches merge
with plain ``git merge``, and the total a reader derives is the number of
entries both added.

The last tests hold the shipped fixtures to it: none stores a retired total
again, and the reader fails on a file with no entries instead of counting
fewer.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

import fixture_entries as F

ROOT = Path(__file__).resolve().parent.parent
FIXTURE = "fixtures/index.json"


@pytest.fixture
def repo(tmp_path):
    """A scratch repository on branch ``main``, reading no host git config."""
    if shutil.which("git") is None:
        pytest.skip("no git on this host: a merge cannot be replayed")
    home = tmp_path / "home"
    home.mkdir()
    env = {"PATH": os.environ.get("PATH", ""), "HOME": str(home),
           "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull,
           "GIT_CONFIG_NOSYSTEM": "1", "GIT_TERMINAL_PROMPT": "0",
           "GIT_AUTHOR_NAME": "replay", "GIT_AUTHOR_EMAIL": "replay@invalid",
           "GIT_COMMITTER_NAME": "replay",
           "GIT_COMMITTER_EMAIL": "replay@invalid", "LC_ALL": "C"}
    work = tmp_path / "repo"
    work.mkdir()

    def git(*args, check=True):
        done = subprocess.run(["git", "-C", str(work), *args], env=env,
                              capture_output=True, text=True, timeout=60)
        if check and done.returncode != 0:
            pytest.fail(f"git {' '.join(args)} failed: "
                        f"{done.stdout}{done.stderr}", pytrace=False)
        return done

    git("init", "-q", "-b", "main")
    git("config", "commit.gpgsign", "false")
    return work, git


def _write(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=1) + "\n", encoding="utf-8")


def _commit(work, git, message):
    git("add", "--", "fixtures")
    git("commit", "-q", "-m", message)


def _entry(name: str) -> dict:
    return {"id": name, "gate": "bash_deny"}


def _two_branches(work, git, change):
    """Branch ``one`` and ``two`` off main, ``change(name)`` committed on each."""
    for name in ("one", "two"):
        git("checkout", "-q", "-b", name, "main")
        change(name)
        _commit(work, git, f"add {name}")
    git("checkout", "-q", "main")
    git("merge", "-q", "--no-edit", "one")
    return git("merge", "--no-edit", "two", check=False)


def test_a_stored_total_beside_one_list_conflicts(repo):
    """The defect: both branches edit the total and the list's last line."""
    work, git = repo
    base = {"entry_count": 2, "entries": [_entry("a"), _entry("b")]}
    _write(work / FIXTURE, base)
    _commit(work, git, "base")

    def change(name):
        payload = json.loads((work / FIXTURE).read_text(encoding="utf-8"))
        payload["entries"].append(_entry(name))
        payload["entry_count"] = len(payload["entries"])
        _write(work / FIXTURE, payload)

    merged = _two_branches(work, git, change)
    assert merged.returncode != 0, (
        "two branches that each append an entry and raise the stored total "
        "merged cleanly; the replay no longer shows the defect it documents")
    assert "CONFLICT" in merged.stdout + merged.stderr, merged
    assert "<<<<<<<" in (work / FIXTURE).read_text(encoding="utf-8")


def test_one_list_without_a_total_still_conflicts(repo):
    """Dropping the total is not enough: both append at the same place."""
    work, git = repo
    _write(work / FIXTURE, {"entries": [_entry("a"), _entry("b")]})
    _commit(work, git, "base")

    def change(name):
        payload = json.loads((work / FIXTURE).read_text(encoding="utf-8"))
        payload["entries"].append(_entry(name))
        _write(work / FIXTURE, payload)

    merged = _two_branches(work, git, change)
    assert merged.returncode != 0 and "CONFLICT" in (
        merged.stdout + merged.stderr), (
        "two appends to one JSON list merged cleanly; if git learned to do "
        "that, the entry directory is no longer what prevents the conflict")


def test_an_entry_file_per_change_merges_cleanly(repo):
    """The layout: each branch adds its own file, and the total is derived."""
    work, git = repo
    _write(work / FIXTURE, {"entries": [_entry("a"), _entry("b")]})
    _commit(work, git, "base")
    added = F.entry_dir(work / FIXTURE)

    def change(name):
        _write(added / f"{name}.json", {"entries": [_entry(name)]})

    merged = _two_branches(work, git, change)
    assert merged.returncode == 0, (
        "two branches that each add their own entry file did not merge: "
        f"{merged.stdout}{merged.stderr}")
    assert git("status", "--porcelain").stdout == ""
    entries = F.read_entries(work / FIXTURE, "entries")
    assert [e["id"] for e in entries] == ["a", "b", "one", "two"]
    assert F.count_by(entries, "gate") == {"bash_deny": 4}
    # The same entries through git, as a ratchet reads a merge-base.
    sha = git("rev-parse", "HEAD").stdout.strip()
    assert F.entries_at(work, sha, FIXTURE, "entries") == entries
    first = git("rev-parse", "HEAD~1").stdout.strip()
    assert len(F.entries_at(work, first, FIXTURE, "entries")) == 3
    assert F.entries_at(work, sha, "fixtures/absent.json", "entries") is None


def test_the_base_reads_an_entry_file_whose_name_is_not_ascii(repo):
    """The failing input: ``\u00fc.json``, which git lists quoted without -z.

    Quoted, the name ends in ``"`` and was left out of the base, so the base
    held fewer entries than the commit and a ratchet compared against less.
    """
    work, git = repo
    _write(work / FIXTURE, {"entries": [_entry("a")]})
    added = F.entry_dir(work / FIXTURE)
    _write(added / "\u00fc.json", {"entries": [_entry("umlaut")]})
    _write(added / "plain.json", {"entries": [_entry("plain")]})
    _commit(work, git, "base")
    sha = git("rev-parse", "HEAD").stdout.strip()
    quoted = git("ls-tree", "--name-only", sha, "fixtures/index.d/").stdout
    assert "\u00fc.json" not in quoted, (
        "git no longer quotes this name; the replay shows nothing")
    ids = [e["id"] for e in F.entries_at(work, sha, FIXTURE, "entries")]
    assert sorted(ids) == ["a", "plain", "umlaut"], ids
    assert sorted(ids) == sorted(
        e["id"] for e in F.read_entries(work / FIXTURE, "entries"))


def test_a_base_listing_that_fails_is_an_error_not_an_empty_directory(
        repo, monkeypatch):
    """A failed ``ls-tree`` must not read as "no entry files at the base"."""
    work, git = repo
    _write(work / FIXTURE, {"entries": [_entry("a")]})
    _commit(work, git, "base")
    sha = git("rev-parse", "HEAD").stdout.strip()
    real = F._git

    def failing(root, *args):
        if args[0] == "ls-tree":
            return subprocess.CompletedProcess(args, 128, "", "fatal: broken")
        return real(root, *args)

    monkeypatch.setattr(F, "_git", failing)
    with pytest.raises(F.EntryError, match="cannot be listed"):
        F.entries_at(work, sha, FIXTURE, "entries")


@pytest.mark.parametrize("environ, promised", [
    ({}, False), ({"CI": ""}, False), ({"CI": "false"}, False),
    ({"CI": "true"}, True), ({"GITHUB_ACTIONS": "true"}, True),
    ({"CI": "1", "GITHUB_ACTIONS": "true"}, True)])
def test_a_missing_merge_base_fails_in_ci_and_skips_elsewhere(
        environ, promised, monkeypatch):
    """In CI a ratchet without a base is a failure, not a green skip."""
    for name in ("CI", "GITHUB_ACTIONS"):
        monkeypatch.delenv(name, raising=False)
    for name, value in environ.items():
        monkeypatch.setenv(name, value)
    assert F.history_is_promised() is promised
    outcome = pytest.fail.Exception if promised else pytest.skip.Exception
    with pytest.raises(outcome, match="no merge-base here"):
        F.no_base("no merge-base here")


def test_no_shipped_fixture_stores_a_retired_total():
    """A total every change must edit does not come back.

    The failing input: ``suite_count``, ``attacks_total`` or the census
    ``total`` (every key of ``fixture_entries.RETIRED_TOTALS``) written into
    its fixture again.
    """
    stored = F.stored_totals(ROOT)
    assert not stored, (
        "these fixtures store a total again, so every change that adds an "
        f"entry edits the same line and two of them conflict: {stored}. "
        "Derive the number from the entries (tests/fixture_entries.py).")


def test_the_check_for_a_stored_total_reads_the_fixture(tmp_path):
    """Driven on the defect: a fixture carrying one retired key is reported."""
    for rel in F.RETIRED_TOTALS:
        _write(tmp_path / rel, {"entries": [1]})
    assert F.stored_totals(tmp_path) == []
    rel = "tests/fixtures/fail_open_census.json"
    _write(tmp_path / rel, {"total": 3, "modules": {"a.py": 3}})
    assert F.stored_totals(tmp_path) == [f"{rel}: total"]
    (tmp_path / rel).unlink()
    with pytest.raises(F.EntryError):
        F.stored_totals(tmp_path)


@pytest.mark.parametrize("text", ["", "[]", "{}", '{"entries": []}',
                                  '{"entries": {"a": 1}}', "{not json"])
def test_a_file_without_entries_is_an_error_not_a_smaller_count(tmp_path,
                                                                text):
    """An added file that is empty or broken must not read as zero entries."""
    base = tmp_path / "index.json"
    _write(base, {"entries": [_entry("a")]})
    assert len(F.read_entries(base, "entries")) == 1
    added = F.entry_dir(base)
    added.mkdir()
    (added / "broken.json").write_text(text, encoding="utf-8")
    with pytest.raises(F.EntryError):
        F.read_entries(base, "entries")
    base.unlink()
    with pytest.raises(F.EntryError):
        F.read_entries(base, "entries")
