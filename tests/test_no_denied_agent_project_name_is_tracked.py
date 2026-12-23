"""A locally-listed agent project may not be named in any tracked file.

The repository once named another agent project in module docstrings and
test docstrings as design ancestry. Prose that leans on a foreign
project's name invites borrowed behaviour nobody reviewed, and it is the
kind of line that spreads by copy-paste. The rule the project settled
on: describe the mechanism and the evidence (the paper, the measured
failure) instead of naming someone else's product.

The list of names is deliberately NOT in the repository. It lives in a
local, untracked file -- the path from the ``DELFIN_NAME_DENYLIST``
environment variable, else ``~/.config/delfin/name-denylist.txt``, one
name per line, ``#`` comments allowed. With no such file the ratchet
scans for a stand-in name assembled at run time, so the names themselves
never enter the repo or CI
(a committed denylist would publish exactly what it guards, the same
reason the account-name guard assembles its samples at run time).

What the guard does and how it fails:
  * input: the text of every file ``git ls-files`` lists, minus binary
    suffixes (same skip list as the account guard; a missing entry costs
    nothing because those files are not text);
  * match: case-insensitive, whole word (``\\b``), so a stand-in word
    that merely contains the name as a fragment is not a hit;
  * red: any hit in a tracked file, reported with file and line;
  * fail closed: the env var naming a missing file, a denylist with no
    names in it, a ``git ls-files`` that does not answer, or a tracked
    file the scan cannot read are errors, never a clean pass -- a guard
    that cannot see must refuse.

This file holds no denied name either: the stand-in the unit tests use
is assembled from parts that do not match on their own, and the last
test pins that.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

try:
    from delfin.agent.name_guard import (
        CONFIG_RELPATH,
        ENV_VAR,
        NameScanError,
        find_denied,
        load_names,
        name_pattern,
        resolve_denylist,
        tracked_files,
    )
    _GUARD_PRESENT = True
except ImportError:  # origin/main: the guard is this branch's work.
    _GUARD_PRESENT = False


def _require_guard() -> None:
    """Turn the absent-guard case into a FAIL verdict, never a collection
    error: on origin/main the guard does not exist, so this file must
    still collect and every test must end red there — the red-on-base
    proof — instead of exiting before any verdict."""
    if not _GUARD_PRESENT:
        pytest.fail(
            "delfin.agent.name_guard does not exist on this tree: the "
            "guard is this branch's work, so this test is red on "
            "origin/main by design and green on the bundle")


@pytest.fixture(autouse=True)
def _red_on_base_without_the_guard():
    """Every test in this file ends red on origin/main with a finished
    verdict -- the collection must not exit before a verdict (exit 4 is
    no run at all), and no test may pass silently on a tree where the
    guard it drives does not exist."""
    _require_guard()

_ROOT = Path(__file__).resolve().parents[1]


def synthetic_name() -> str:
    """A stand-in project name for the unit tests: assembled here so the
    literal never appears in this file's text and the guard's own file
    can never trip the rule it enforces."""
    return "".join(("zzpro", "ject"))


# -- the real repository: red for a tracked hit, never a skipped pass ----


def _names_or_scan_path():
    """Resolution is not optional: an explicitly configured path must
    exist, a fallback path only applies when it exists, and no path at
    all means the ratchet scans for its own assembled stand-in name --
    green on any machine, never a skipped pass."""
    resolved = resolve_denylist()
    if resolved is None:
        return None
    return load_names(resolved)


def test_no_tracked_file_names_a_denied_project():
    """The ratchet is green on any machine: with a denylist configured it
    scans for the listed names; with none configured it scans for the
    stand-in assembled at run time -- a name that must not be in any
    tracked file either -- so the scan really runs here instead of
    reporting a skip."""
    names = _names_or_scan_path()
    if names is None:
        names = (synthetic_name(),)
    hits = find_denied(_ROOT, names)
    shown = "; ".join(f"{h['path']}:{h['line']} ({h['name']})" for h in hits[:8])
    assert not hits, (
        f"{len(hits)} tracked-file line(s) name a denied agent project: "
        + shown + " — describe the mechanism and its evidence instead")


# -- the scanner itself, on throwaway repositories -----------------------


def _make_repo(tmp_path: Path, files: dict[str, str]) -> Path:
    repo = tmp_path / "repo"
    repo.mkdir()

    def git(*args):
        subprocess.run(["git", "-C", str(repo), *args], check=True,
                       capture_output=True, text=True,
                       env={**os.environ, "GIT_OPTIONAL_LOCKS": "0"})

    git("init", "-q", "-b", "main")
    git("config", "user.email", "t@example.invalid")
    git("config", "user.name", "t")
    for rel, content in files.items():
        target = repo / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(content, encoding="utf-8")
    git("add", "-A")
    git("commit", "-qm", "fixture")
    return repo


@pytest.fixture()
def standin(tmp_path) -> str:
    """The synthetic name plus its denied-lowercase form, for the tmp
    repositories; the literal never appears in this file."""
    return synthetic_name()


def test_a_tracked_hit_is_reported_with_file_and_line(tmp_path, standin):
    repo = _make_repo(tmp_path, {
        "pkg/mod.py": f'"""{standin} does this."""\n',
        "pkg/clean.py": '"""Neutral text."""\n',
    })
    hits = find_denied(repo, [standin])
    assert [h["path"] for h in hits] == ["pkg/mod.py"]
    assert hits[0]["line"] == 1
    assert hits[0]["name"] == standin


def test_the_match_ignores_capitalisation(tmp_path, standin):
    repo = _make_repo(tmp_path, {"a.txt": f"plain {standin.upper()} here\n"})
    assert len(find_denied(repo, [standin])) == 1


def test_a_word_containing_the_name_is_not_a_hit(tmp_path, standin):
    """The whole-word rule: an innocent longer word is not a mention.
    Without the \\b boundaries this case is the failing mutant."""
    repo = _make_repo(tmp_path, {"a.txt": f"{standin}ish un{standin}ing\n"})
    assert find_denied(repo, [standin]) == []


def test_an_untracked_file_is_not_scanned(tmp_path, standin):
    repo = _make_repo(tmp_path, {"a.txt": "clean\n"})
    (repo / "scratch_note.txt").write_text(f"{standin} here\n", encoding="utf-8")
    assert find_denied(repo, [standin]) == []


@pytest.mark.parametrize("encoding", ["utf-16", "utf-32"])
def test_a_utf16_or_utf32_file_is_scanned(tmp_path, standin, encoding):
    """A byte-order-marked UTF-16/32 file decodes to NUL-separated text
    under a plain UTF-8 read, so the name would be invisible; the scan
    must decode the file by its BOM and report the hit."""
    repo = _make_repo(tmp_path, {"b.txt": "clean\n"})
    (repo / "a.txt").write_bytes(f"{standin} here\n".encode(encoding))
    subprocess.run(["git", "-C", str(repo), "add", "a.txt"], check=True,
                   capture_output=True)
    subprocess.run(["git", "-C", str(repo), "-c", "user.email=t@e.invalid",
                    "-c", "user.name=t", "commit", "-qm", encoding],
                   check=True, capture_output=True)
    hits = find_denied(repo, [standin])
    assert [h["path"] for h in hits] == ["a.txt"]


def test_a_directory_that_is_no_repository_refuses(tmp_path):
    """Fail closed: no git, no clean answer."""
    with pytest.raises(NameScanError):
        find_denied(tmp_path, ["anything"])


def test_a_broken_repository_refuses(tmp_path):
    """A repository whose git metadata is broken makes git itself fail:
    safe_git answers a non-zero CompletedProcess, and the guard must turn
    that into NameScanError naming the git failure -- deleting the
    returncode check turns this test red, because the refusal then comes
    from the empty-listing branch instead ('listed nothing; blind') and
    the measured message is the wrong one."""
    broken = tmp_path / "broken"
    broken.mkdir()
    (broken / ".git").write_text("gitdir: nowhere that exists\n",
                                encoding="utf-8")
    with pytest.raises(NameScanError) as exc_info:
        find_denied(broken, ["anything"])
    assert "git ls-files in" in str(exc_info.value)
    assert "failed (" in str(exc_info.value)


def test_a_repository_that_tracks_nothing_refuses(tmp_path):
    """A committed-less repository answers git ls-files with success and
    nothing listed -- the answer of a guard that cannot see, so it is
    refused like any other blind scan."""
    repo = tmp_path / "empty-repo"
    repo.mkdir()
    subprocess.run(["git", "-C", str(repo), "init", "-q", "-b", "main"],
                   check=True, capture_output=True)
    with pytest.raises(NameScanError):
        find_denied(repo, ["anything"])


def test_a_tracked_file_the_scan_cannot_read_refuses(tmp_path, standin):
    """A tracked file that cannot be read is a blind spot, not a clean
    file: the scan refuses instead of skipping it. (The on-disk path is a
    directory here so the failure is the same for a root user, whom chmod
    000 does not stop.)"""
    repo = _make_repo(tmp_path, {"a.txt": f"{standin} here\n",
                                 "b.txt": "clean\n"})
    (repo / "a.txt").unlink()
    (repo / "a.txt").mkdir()
    with pytest.raises(NameScanError):
        find_denied(repo, [standin])


def test_an_empty_denylist_refuses(tmp_path):
    blind = tmp_path / "empty.txt"
    blind.write_text("# nothing listed\n\n", encoding="utf-8")
    with pytest.raises(NameScanError):
        load_names(blind)


def test_a_missing_denylist_refuses(tmp_path):
    with pytest.raises(NameScanError):
        load_names(tmp_path / "does-not-exist.txt")


# -- denylist resolution --------------------------------------------------


def test_the_env_var_names_the_file_and_must_exist(monkeypatch, tmp_path):
    listed = tmp_path / "names.txt"
    listed.write_text(f"# comment\n{synthetic_name()}\n", encoding="utf-8")
    monkeypatch.setenv(ENV_VAR, str(listed))
    assert resolve_denylist() == listed
    assert load_names(listed) == (synthetic_name(),)
    # Configured but missing: refuse, never a silent skip.
    monkeypatch.setenv(ENV_VAR, str(tmp_path / "gone.txt"))
    assert resolve_denylist() == tmp_path / "gone.txt"
    with pytest.raises(NameScanError):
        load_names(resolve_denylist())


def test_the_env_var_path_is_stripped(monkeypatch, tmp_path):
    """The configured path is stripped: a value read from an environment
    file or a shell can carry trailing whitespace, and a guard that
    resolves it unstripped refuses a path that exists (fail closed on
    whitespace, never a silent 'not configured')."""
    listed = tmp_path / "names.txt"
    listed.write_text(f"{synthetic_name()}\n", encoding="utf-8")
    monkeypatch.setenv(ENV_VAR, f"  {listed}  \n")
    resolved = resolve_denylist()
    assert resolved == listed
    assert load_names(resolved) == (synthetic_name(),)


def test_the_home_config_file_is_the_fallback(monkeypatch, tmp_path):
    monkeypatch.delenv(ENV_VAR, raising=False)
    home = tmp_path / "home"
    conf = home / ".config" / Path(*CONFIG_RELPATH)
    conf.parent.mkdir(parents=True)
    conf.write_text(f"{synthetic_name()}\n", encoding="utf-8")
    monkeypatch.setenv("HOME", str(home))
    assert resolve_denylist() == conf


def test_no_denylist_anywhere_resolves_to_none(monkeypatch, tmp_path):
    monkeypatch.delenv(ENV_VAR, raising=False)
    monkeypatch.setenv("HOME", str(tmp_path / "nohome"))
    assert resolve_denylist() is None


def test_the_ratchet_scans_the_stand_in_when_no_denylist_is_configured(
        monkeypatch, tmp_path):
    """The unconfigured case is a real scan, not a skip: the ratchet
    runs against its own assembled stand-in name and is green there --
    on any machine, no skip that hides the claim."""
    monkeypatch.delenv(ENV_VAR, raising=False)
    monkeypatch.setenv("HOME", str(tmp_path / "nohome"))
    # The real test function, unmodified: it must run and pass, never
    # raise the skip.
    test_no_tracked_file_names_a_denied_project()


# -- the guard's own text --------------------------------------------------


def test_this_file_is_scanned_too():
    me = Path(__file__).resolve()
    tracked = {_ROOT / rel for rel in tracked_files(_ROOT)}
    assert me in tracked


def test_this_file_carries_no_stand_in_literal():
    """The unit tests above must talk about a denied name without this
    file ever containing one: if someone pastes the assembled literal
    into the source, this pins it back out."""
    name = synthetic_name()
    text = Path(__file__).read_text(encoding="utf-8")
    assert not name_pattern(name).search(text)
