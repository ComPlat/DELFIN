"""A locally-listed agent project may not be named in any tracked file.

The repository once named another agent project in module docstrings and
test docstrings as design ancestry.  Prose that leans on a foreign
project's name invites borrowed behaviour nobody reviewed, and it is the
kind of line that spreads by copy-paste.  The rule the project settled
on: describe the mechanism and the evidence (the paper, the measured
failure) instead of naming someone else's product.

The list of names is deliberately NOT in the repository.  It lives in a
local, untracked file -- the path from the ``DELFIN_NAME_DENYLIST``
environment variable, else ``~/.config/delfin/name-denylist.txt``, one
name per line, ``#`` comments allowed.  With no such file
:func:`resolve_denylist` answers None, so the names themselves never
enter the repo or CI (a committed denylist would publish exactly what it
guards, the same reason the account-name guard assembles its samples at
run time).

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

The entry point is the ratchet
``tests/test_no_denied_agent_project_name_is_tracked.py``: with a
denylist configured it scans for the listed names; with none it scans
for a stand-in name assembled at run time, so the scan always runs.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

from delfin.agent import safe_git

#: Environment variable holding the path of the local denylist.
ENV_VAR = "DELFIN_NAME_DENYLIST"

#: Fallback location under the user's config directory, used only when
#: the env var is unset.  Never created by the tests.
CONFIG_RELPATH = ("delfin", "name-denylist.txt")

#: Extensions this guard does not try to read as text.  Deliberately not
#: exhaustive: a text suffix missing from this set is decoded below with
#: errors="ignore", and a tracked file that cannot be read at all is
#: refused there rather than read as clean.
_BINARY = {".png", ".jpg", ".jpeg", ".gif", ".pdf", ".gbw", ".ico", ".woff",
           ".woff2", ".zip", ".gz", ".xlsx", ".docx", ".so"}

#: Byte-order marks of the wide-encoding text files a UTF-8 read would
#: see as NUL-interleaved bytes.  UTF-32's marks are checked first
#: because its little-endian mark starts with UTF-16's.
_UTF32_LE = b"\xff\xfe\x00\x00"
_UTF32_BE = b"\x00\x00\xfe\xff"
_UTF16_LE = b"\xff\xfe"
_UTF16_BE = b"\xfe\xff"


class NameScanError(RuntimeError):
    """The scan could not do its duty; the guard refuses (fail closed)."""


def default_denylist_path() -> Path:
    """The local config-file location, honoured only when ENV_VAR is
    unset.  Reads HOME (not the whole home machinery) so a test can point
    it at a temporary directory."""
    home = os.environ.get("HOME") or str(Path.home())
    return Path(home, ".config", *CONFIG_RELPATH)


def resolve_denylist(env: dict | None = None) -> Path | None:
    """Which denylist file applies, or None when this guard is not
    configured.

    * ENV_VAR set: that path is the denylist -- a guard refuses below if
      the named file does not exist; silently skipping there would be
      fail-open for someone who configured the guard and typo'd a path.
    * ENV_VAR unset, config file present: that file.
    * Neither: None -> the guard reports "not configured".
    """
    env = os.environ if env is None else env
    explicit = env.get(ENV_VAR, "").strip()
    if explicit:
        return Path(explicit)
    fallback = default_denylist_path()
    return fallback if fallback.is_file() else None


def load_names(path: Path) -> tuple[str, ...]:
    """Read the denylist.  Refuses a missing or empty one: a guard with
    nothing to look for is blind, and blind must mean red, not green."""
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        raise NameScanError(f"denylist {path} cannot be read: {exc}") from exc
    names = tuple(line.strip() for line in text.splitlines()
                  if line.strip() and not line.strip().startswith("#"))
    if not names:
        raise NameScanError(f"denylist {path} names nothing; this guard is blind")
    return names


def name_pattern(name: str) -> re.Pattern:
    """Whole word, any capitalisation.  The \\b is what keeps a longer
    innocent word containing the name from being reported as a hit."""
    return re.compile(rf"\b{re.escape(name)}\b", re.IGNORECASE)


def tracked_files(root: Path) -> list[str]:
    """Relative paths of every tracked file.  Any git failure is a
    NameScanError -- an empty answer here would read as 'clean'.

    Through :func:`delfin.agent.safe_git.run` (the invariant suite
    ``test_delfins_own_git_reads_go_through_safe_git`` refuses a raw git
    command line): the repository a scan reads is the session's own
    workspace, whose config can name programs -- ``run`` neutralises them
    at the layer that runs, and never raises; a failure is a non-zero
    ``CompletedProcess`` this function turns into ``NameScanError``.
    """
    done = safe_git.run(["ls-files", "-z"], str(root), timeout=180)
    if done.returncode != 0:
        raise NameScanError(
            f"git ls-files in {root} failed ({done.returncode}): "
            f"{done.stderr.strip()[:200]}")
    files = [p for p in done.stdout.split("\0") if p.strip()]
    if not files:
        raise NameScanError(f"git ls-files in {root} listed nothing; blind")
    return files


def readable_text(path: Path) -> str:
    """Text of one tracked file; "" for a binary suffix.  Any other read
    failure is a NameScanError: an unreadable tracked file is one the
    guard cannot see, and a blind file must not read as 'clean'.  A
    byte-order mark selects UTF-16/UTF-32: a UTF-8 read would see their
    NUL-separated bytes and the name in them would go unmatched."""
    if path.suffix.lower() in _BINARY:
        return ""
    try:
        raw = path.read_bytes()
    except OSError as exc:
        raise NameScanError(f"tracked file {path} cannot be read: {exc}") from exc
    if raw[:4] in (_UTF32_LE, _UTF32_BE):
        return raw.decode("utf-32", errors="ignore")
    if raw[:2] in (_UTF16_LE, _UTF16_BE):
        return raw.decode("utf-16", errors="ignore")
    return raw.decode("utf-8", errors="ignore")


def find_denied(root: Path, names) -> list[dict]:
    """Scan every tracked file under ``root`` for the names.  Returns one
    entry per hit: {path, line, name}.  Raises NameScanError when the
    scan cannot run (see tracked_files / load_names)."""
    hits: list[dict] = []
    if isinstance(names, (str, Path)):
        names = load_names(Path(names))
    patterns = [(n, name_pattern(n)) for n in names]
    for rel in tracked_files(root):
        text = readable_text(root / rel)
        if not text:
            continue
        for lineno, line in enumerate(text.splitlines(), start=1):
            for name, pat in patterns:
                if pat.search(line):
                    hits.append({"path": rel, "line": lineno, "name": name})
    return hits
