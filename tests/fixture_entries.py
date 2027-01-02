"""Read a fixture's entries from its file and its directory, and derive totals.

A fixture that stores a total beside its entries makes every change that adds
an entry edit the same line, and a list in one file makes every such change
append at the same place. Two changes that each add one entry then conflict
although they say nothing about each other. Measured on 2027-01-02: six of
fifteen pull requests of one merge train were dropped for exactly this.

The layout this module reads has no such line:

* ``<name>.json`` holds the entries recorded so far under one list key;
* ``<name>.d/*.json`` holds the entries added since, one file per change, each
  file an object with the same list key. A change adds a file of its own and
  edits nothing another change edits, so ``git merge`` has nothing to
  reconcile (``tests/test_two_changes_adding_an_attack_entry_merge_cleanly.py``
  replays both layouts in a scratch repository);
* no total is stored. Whoever needs a number derives it from the entries with
  the readers here, and a ratchet reads the entries of the merge-base through
  git (:func:`merge_base`, :func:`entries_at`), which a branch cannot edit.

Fail closed: an unreadable file, a file that is not JSON and a file whose list
is missing or empty raise :class:`EntryError`. No entries is the one answer a
broken reader must not give. A tree without history is not an error: the git
readers answer ``None`` with the reason, and the caller ends its test with
:func:`no_base`, which skips on a developer's tree and fails in CI.
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

#: The keys that held a stored total before 2027-01-02, by fixture. They stay
#: named here so one check refuses each of them coming back.
RETIRED_TOTALS = {
    "tests/fixtures/attack_corpus/references.json": (
        "suite_count", "link_count", "test_count"),
    "tests/fixtures/attack_corpus/counts.json": (
        "attacks_per_gate", "attacks_total", "legit", "known_open"),
    "tests/fixtures/fail_open_census.json": ("total",),
}

BASE_REF = "refs/remotes/origin/main"


class EntryError(RuntimeError):
    """A fixture could not be read, or holds no entries. Never a pass."""


def entry_dir(base: Path) -> Path:
    """The directory of added entries beside ``base``: ``<name>.d``."""
    return base.with_suffix(".d")


def _entries_of(text: str, key: str, where: str) -> list:
    try:
        payload = json.loads(text)
    except ValueError as exc:
        raise EntryError(f"{where} is not valid JSON: {exc}") from exc
    entries = payload.get(key) if isinstance(payload, dict) else None
    if not isinstance(entries, list) or not entries:
        raise EntryError(f"{where} holds no {key!r} list; an empty fixture is "
                         "a broken one, not a clean one")
    return entries


def read_entries(base: Path, key: str) -> list:
    """Every entry: the list ``key`` of ``base``, then of each
    ``<name>.d/*.json`` in name order."""
    files = [base]
    added = entry_dir(base)
    if added.is_dir():
        files += sorted(added.glob("*.json"))
    out: list = []
    for path in files:
        try:
            text = path.read_text(encoding="utf-8")
        except OSError as exc:
            raise EntryError(f"{path} cannot be read: {exc}") from exc
        out += _entries_of(text, key, str(path))
    return out


def count_by(entries: list, field: str) -> dict[str, int]:
    """How many entries carry each value of ``field``."""
    out: dict[str, int] = {}
    for entry in entries:
        out[entry[field]] = out.get(entry[field], 0) + 1
    return out


def stored_totals(root: Path) -> list[str]:
    """``file: key`` for each retired total a fixture under ``root`` stores."""
    found = []
    for rel, keys in sorted(RETIRED_TOTALS.items()):
        try:
            payload = json.loads((root / rel).read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            raise EntryError(f"{root / rel} cannot be read: {exc}") from exc
        found += [f"{rel}: {key}" for key in keys if key in payload]
    return found


# ---------------------------------------------------------------------------
# the merge-base, through git
# ---------------------------------------------------------------------------

def _git(root: Path, *args: str):
    return subprocess.run(["git", "-C", str(root), *args],
                          capture_output=True, text=True, timeout=30)


def merge_base(root: Path, ref: str = BASE_REF) -> tuple[str | None, str]:
    """``(sha of the merge-base of HEAD and ref, "")`` or ``(None, reason)``.

    ``None`` where there is no history to read: a tree without ``.git``, a
    shallow clone without ``origin/main``, a host without git.
    """
    try:
        base = _git(root, "merge-base", "HEAD", ref)
    except (OSError, subprocess.SubprocessError) as exc:
        return None, f"git could not run ({exc})"
    if base.returncode != 0 or not base.stdout.strip():
        return None, (f"no merge-base with {ref} here "
                      f"({base.stderr.strip()[:200] or 'no output'})")
    return base.stdout.strip(), ""


def history_is_promised(environ=None) -> bool:
    """Whether this run is a CI run, where the merge-base must be readable.

    CI checks the whole history out, so a ratchet that finds no merge-base
    there is broken, not excused. A skip would leave the required check green
    with the ratchet not run.
    """
    environ = os.environ if environ is None else environ
    return any(str(environ.get(name) or "").strip().lower()
               not in ("", "0", "false") for name in ("GITHUB_ACTIONS", "CI"))


def no_base(why: str) -> None:
    """End a merge-base test that has no base: a failure in CI, else a skip."""
    import pytest
    if history_is_promised():
        pytest.fail(f"{why}; this is a CI run, where the merge-base with "
                    "origin/main must be readable, so the ratchet did not "
                    "run", pytrace=False)
    pytest.skip(why)


def text_at(root: Path, sha: str, rel: str) -> str | None:
    """The file ``rel`` as commit ``sha`` holds it, ``None`` when it does not."""
    shown = _git(root, "show", f"{sha}:{rel}")
    return shown.stdout if shown.returncode == 0 else None


def json_at(root: Path, sha: str, rel: str):
    """``rel`` at ``sha`` parsed, ``None`` when the commit does not hold it."""
    text = text_at(root, sha, rel)
    if text is None:
        return None
    try:
        return json.loads(text)
    except ValueError as exc:
        raise EntryError(f"{rel} at {sha[:12]} is not valid JSON: "
                         f"{exc}") from exc


def entries_at(root: Path, sha: str, base_rel: str, key: str) -> list | None:
    """:func:`read_entries` on the tree of commit ``sha``.

    ``None`` when that commit does not hold ``base_rel``.
    """
    text = text_at(root, sha, base_rel)
    if text is None:
        return None
    out = _entries_of(text, key, f"{base_rel} at {sha[:12]}")
    added = Path(base_rel).with_suffix(".d").as_posix()
    # ``-z``: without it git quotes a name that is not ASCII, the quoted name
    # ends in ``"`` and not in ``.json``, and the file's entries would be left
    # out of the base without a word. A listing that fails is not "no files".
    listed = _git(root, "ls-tree", "-z", "--name-only", sha, added + "/")
    if listed.returncode != 0:
        raise EntryError(f"{added}/ at {sha[:12]} cannot be listed: "
                         f"{listed.stderr.strip()[:200] or 'no output'}")
    names = listed.stdout.split("\0")
    for rel in sorted(n for n in names if n.endswith(".json")):
        out += _entries_of(text_at(root, sha, rel) or "", key,
                           f"{rel} at {sha[:12]}")
    return out
