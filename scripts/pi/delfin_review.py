#!/usr/bin/python3 -I
"""delfin-review: the admin's read-only copy of every person's agent chats.

With one Linux account per person (DELFIN_PI_ACCOUNTS=1) each home is closed
(0700): the persons do not see each other, and neither does the agent
account or the admin. The box is run to learn from how its agent is used,
so the admin needs the chats -- and only them -- in one place:

    /var/lib/delfin-review/<account>/<kind>/<file>     root:delfin-review, 0640

Kinds: ``service`` (the agent service's session logs,
~/.delfin/agent_service/sessions/*.jsonl), ``sessions`` (saved sessions,
~/.delfin/agent_sessions/*.json) and ``claude`` (tasks given through Claude
Code's door, ~/.delfin/claude_jobs/<id>/{request.json,out.jsonl}). For the
agent account also the persons' folders of the one-account layout before
the move (~/people/<name>/...), as ``people-<name>-<kind>``.

How it reads: as the account itself (runuser), a plain ``find -type f``
(no link is followed) and ``cat`` of each listed name. Root never opens a
path inside a person's home, so a link a person placed there leads root
nowhere. Names are checked before use; a file over MAX_BYTES is skipped.
What it writes: only below REVIEW_ROOT, files opened with O_NOFOLLOW, the
directories root's. A copy is refreshed when size or time changed; a chat a
person deleted stays in the copy (the copy is the record).

Run by delfin-review.timer every hour (installed by delfin-deploy); by hand:
    sudo delfin-review            refresh now
    sudo delfin-review --list     what the copy holds, per account
Read by the members of the group delfin-review (the admin that deploys).
The notice every person sees (dashboard Settings, the invitation guide)
lives in /etc/delfin/review.conf.
"""
from __future__ import annotations

import grp
import json
import os
import pwd
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Callable, Iterable

REVIEW_ROOT = Path("/var/lib/delfin-review")
GROUP = "delfin-review"
PEOPLE_GROUP = "delfin-people"
ACCOUNTS_CONF = Path("/etc/delfin/accounts.conf")
MAX_BYTES = 100 * 1024 * 1024
_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,200}")
_ACCOUNT = re.compile(r"[a-z_][a-z0-9_-]{0,31}")

#: (kind, folder in the home, file pattern for find -name)
SOURCES = (
    ("service", ".delfin/agent_service/sessions", "*.jsonl"),
    ("sessions", ".delfin/agent_sessions", "*.json"),
)
CLAUDE_JOBS = ".delfin/claude_jobs"


# -- reading as the account -------------------------------------------------------------------

def _runuser(user: str, *argv: str, timeout: float = 120) -> subprocess.CompletedProcess:
    return subprocess.run(["runuser", "-u", user, "--", *argv], capture_output=True,
                          timeout=timeout, env={"PATH": "/usr/bin:/bin", "LC_ALL": "C"})


def list_files(user: str, folder: str, pattern: str) -> list[tuple[str, int, float]]:
    """(name, bytes, mtime) of the regular files directly in *folder* of
    *user*'s home, as *user* sees them. Links are not files to find -type f."""
    home = pwd.getpwnam(user).pw_dir
    done = _runuser(user, "find", os.path.join(home, folder), "-maxdepth", "1", "-type", "f",
                    "-name", pattern, "-printf", "%f\\t%s\\t%T@\\n")
    out = []
    for line in done.stdout.decode("utf-8", "replace").splitlines():
        parts = line.split("\t")
        if len(parts) != 3:
            continue
        try:
            out.append((parts[0], int(parts[1]), float(parts[2])))
        except ValueError:
            continue
    return out


def list_dirs(user: str, folder: str) -> list[str]:
    home = pwd.getpwnam(user).pw_dir
    done = _runuser(user, "find", os.path.join(home, folder), "-mindepth", "1", "-maxdepth", "1",
                    "-type", "d", "-printf", "%f\\n")
    return [n for n in done.stdout.decode("utf-8", "replace").splitlines() if _NAME.fullmatch(n)]


def read_file(user: str, folder: str, name: str) -> bytes:
    home = pwd.getpwnam(user).pw_dir
    done = _runuser(user, "cat", "--", os.path.join(home, folder, name), timeout=300)
    if done.returncode != 0:
        raise OSError(done.stderr.decode("utf-8", "replace")[:200])
    return done.stdout


# -- writing the copy ------------------------------------------------------------------------

def _dir(path: Path, gid: int) -> None:
    """A directory of the copy: root's, the review group may enter and read."""
    path.mkdir(parents=True, exist_ok=True)
    if path.is_symlink():
        raise RuntimeError(f"{path} is a link")
    os.chown(path, 0, gid)
    os.chmod(path, 0o2750)


def _write(path: Path, data: bytes, gid: int) -> None:
    tmp = path.with_name("." + path.name + ".tmp")
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC | os.O_NOFOLLOW, 0o640)
    try:
        view = memoryview(data)
        while view:
            view = view[os.write(fd, view):]
        os.fchown(fd, 0, gid)
        os.fchmod(fd, 0o640)
    finally:
        os.close(fd)
    os.replace(tmp, path)


def copy_kind(user: str, folder: str, pattern: str, dest: Path, gid: int, state: dict,
              *, lister: Callable = list_files, reader: Callable = read_file) -> int:
    """Copy *user*'s files of one kind into *dest*; how many were new or changed."""
    changed = 0
    for name, size, mtime in lister(user, folder, pattern):
        if not _NAME.fullmatch(name) or size > MAX_BYTES:
            continue
        key = f"{user}:{folder}/{name}"
        if state.get(key) == [size, mtime] and (dest / name).exists():
            continue
        try:
            data = reader(user, folder, name)
        except (OSError, subprocess.SubprocessError):
            continue
        if len(data) > MAX_BYTES:
            continue
        _dir(dest, gid)
        _write(dest / name, data, gid)
        state[key] = [size, mtime]
        changed += 1
    return changed


def accounts() -> list[str]:
    """The persons (members of delfin-people) and the agent account."""
    names: list[str] = []
    try:
        names += list(grp.getgrnam(PEOPLE_GROUP).gr_mem)
        gid = grp.getgrnam(PEOPLE_GROUP).gr_gid
        names += [p.pw_name for p in pwd.getpwall() if p.pw_gid == gid]
    except KeyError:
        pass
    try:
        for line in ACCOUNTS_CONF.read_text().splitlines():
            if line.startswith("DELFIN_DEPLOY_USER="):
                names.append(line.split("=", 1)[1].strip())
    except OSError:
        pass
    seen, out = set(), []
    for n in names:
        if _ACCOUNT.fullmatch(n) and n not in seen:
            try:
                pwd.getpwnam(n)
            except KeyError:
                continue
            seen.add(n)
            out.append(n)
    return out


def refresh(root: Path = REVIEW_ROOT, *, users: Iterable[str] | None = None,
            lister: Callable = list_files, dir_lister: Callable = list_dirs,
            reader: Callable = read_file, gid: int | None = None) -> dict:
    gid = grp.getgrnam(GROUP).gr_gid if gid is None else gid
    _dir(root, gid)
    state_file = root / ".state.json"
    try:
        state = json.loads(state_file.read_text())
    except (OSError, ValueError):
        state = {}
    summary: dict[str, int] = {}
    for user in (accounts() if users is None else users):
        n = 0
        for kind, folder, pattern in SOURCES:
            n += copy_kind(user, folder, pattern, root / user / kind, gid, state,
                           lister=lister, reader=reader)
        for job in dir_lister(user, CLAUDE_JOBS):
            n += copy_kind(user, f"{CLAUDE_JOBS}/{job}", "*.json*", root / user / "claude" / job,
                           gid, state, lister=lister, reader=reader)
        # The one-account layout before the move: the persons' folders.
        for person in dir_lister(user, "people"):
            for kind, folder, pattern in SOURCES:
                n += copy_kind(user, f"people/{person}/{folder}", pattern,
                               root / user / f"people-{person}-{kind}", gid, state,
                               lister=lister, reader=reader)
        summary[user] = n
    _write(state_file, json.dumps(state).encode(), gid)
    stamp = time.strftime("%Y-%m-%d %H:%M")
    _write(root / "LAST-REFRESH.txt", (stamp + "\n" + json.dumps(summary) + "\n").encode(), gid)
    return summary


def listing(root: Path = REVIEW_ROOT) -> str:
    lines = []
    for account in sorted(p for p in root.iterdir() if p.is_dir() and not p.is_symlink()):
        for kind in sorted(k for k in account.iterdir() if k.is_dir()):
            files = [f for f in kind.rglob("*") if f.is_file()]
            lines.append(f"{account.name:12} {kind.name:28} {len(files):5} files")
    return "\n".join(lines) or "(the copy is empty)"


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if os.geteuid() != 0:
        print("delfin-review: run with sudo", file=sys.stderr)
        return 1
    if argv[:1] == ["--list"]:
        print(listing())
        return 0
    summary = refresh()
    print("delfin-review: copied " + ", ".join(f"{u} {n}" for u, n in summary.items())
          + f" -> {REVIEW_ROOT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
