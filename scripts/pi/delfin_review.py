#!/usr/bin/python3 -I
"""delfin-review: the admin's copy of every person's agent chats, redacted
and read through a logged command.

The box is run to learn from how its agent is used. With one Linux account
per person each home is closed (0700); in the one-account layout the
persons' folders are the agent account's. Either way the admin needs the
chats -- and only them -- in one place:

    /var/lib/delfin-review/<account>/<kind>/<file>     root only (0700 / 0600)

Kinds: ``service`` (the agent service's session logs,
~/.delfin/agent_service/sessions/*.jsonl), ``sessions`` (saved sessions,
~/.delfin/agent_sessions/*.json) and ``claude`` (tasks given through Claude
Code's door, ~/.delfin/claude_jobs/<id>/{request.json,out.jsonl}). For the
agent account also the persons' folders of the one-account layout
(~/people/<name>/...), as ``people-<name>-<kind>``.

Redacted before it is written: each file is read AND redacted as the
account itself (runuser), by DELFIN's certified scrubber
(output_guard.scrub_secrets_certified) with that account's own credential
values -- a KIT key has no shape a pattern finds. A file whose redaction
cannot be certified is not copied; its place holds a note. Root runs no
code of the account and opens no path in a home: the account's process
prints the redacted text, root writes it.

Read through this command only, and every read is logged:
    sudo delfin-review               refresh now (the hourly timer does this)
    sudo delfin-review --list        what the copy holds, per account
    sudo delfin-review --list ACCOUNT/KIND
                                     its files, newest first, as --show takes them
    sudo delfin-review --show PATH   print one file of the copy
Each --list and --show is a line in /var/log/delfin-review.log (time, the
admin's login, what was read). The notice every person sees (dashboard
Settings, the invitation guide) lives in /etc/delfin/review.conf.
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
ACCESS_LOG = Path("/var/log/delfin-review.log")
REVIEW_CONF = Path("/etc/delfin/review.conf")
PEOPLE_GROUP = "delfin-people"
ACCOUNTS_CONF = Path("/etc/delfin/accounts.conf")
MAX_BYTES = 100 * 1024 * 1024
_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,200}")
_ACCOUNT = re.compile(r"[a-z_][a-z0-9_-]{0,31}")
_PY = re.compile(r"/[A-Za-z0-9._/-]+/python3?")

#: (kind, folder in the home, file pattern for find -name)
SOURCES = (
    ("service", ".delfin/agent_service/sessions", "*.jsonl"),
    ("sessions", ".delfin/agent_sessions", "*.json"),
)
CLAUDE_JOBS = ".delfin/claude_jobs"

#: What stands in a file's place when its redaction could not be certified.
WITHHELD_NOTE = b"[delfin-review: this file was not copied: its redaction could not be certified]\n"

#: Run as the account: read one file, print it redacted, or exit 3 when the
#: redaction is not certified. argv: the file, then any further credential
#: stores whose values must be removed too (a person's own store in the
#: one-account layout: the account's HOME names only the shared one).
SCRUB = r"""
import sys
from pathlib import Path
from delfin.agent.output_guard import scrub_secrets_certified
from delfin.agent.web_tools import _known_secret_values
from delfin.agent.credentials import _read_store
# One call answers both questions. Asking a separate lookup whether the
# read completed lets a store that changes between two reads hand back
# the values of one read certified as the completeness of another.
held = _known_secret_values()
if held.problem:
    sys.exit(3)
values = list(held)
for extra in sys.argv[2:]:
    store = Path(extra)
    if not (store.exists() or store.is_symlink()):
        continue
    try:
        values += [v for v in _read_store(store, strict=True).values()
                   if isinstance(v, str) and v]
    except Exception:
        sys.exit(3)
with open(sys.argv[1], "rb") as fh:
    text = fh.read().decode("utf-8", "replace")
out, certified = scrub_secrets_certified(text, exact_values=values)
if not certified:
    sys.exit(3)
sys.stdout.write(out)
"""

def conf_value(key: str, path: Path = REVIEW_CONF) -> str:
    try:
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.startswith(key + "="):
                return line.split("=", 1)[1].strip()
    except OSError:
        pass
    return ""


# -- reading as the account -------------------------------------------------------------------

#: runuser by its full path: the environment handed to the child has no
#: sbin in PATH, and runuser lives in /usr/sbin on Debian (measured on the
#: Pi: "No such file or directory: 'runuser'").
_RUNUSER = next((p for p in ("/usr/sbin/runuser", "/sbin/runuser", "/usr/bin/runuser")
                 if os.path.exists(p)), "/usr/sbin/runuser")


def _runuser(user: str, *argv: str, timeout: float = 120,
             env: dict | None = None) -> subprocess.CompletedProcess:
    """*argv* as *user*. On a timeout the whole process group goes: killing
    runuser alone leaves the account's own child running under root's job."""
    proc = subprocess.Popen([_RUNUSER, "-u", user, "--", *argv], stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, start_new_session=True,
                            env=env or {"PATH": "/usr/bin:/bin", "LC_ALL": "C"})
    try:
        out, err = proc.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(proc.pid, 9)
        except OSError:
            pass
        proc.communicate()
        raise
    return subprocess.CompletedProcess(proc.args, proc.returncode, out, err)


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


class NotCertified(Exception):
    """The account's redaction of a file did not complete."""


def python() -> str:
    """The DELFIN python that redacts (review.conf ``python=``, written at
    setup: the shared installation's, or the agent account's own)."""
    value = conf_value("python")
    return value if _PY.fullmatch(value) else ""


def person_stores(home: str, folder: str) -> list[str]:
    """The credential stores of the person a one-account folder belongs to.

    ``people/<name>/...`` is that person's home inside the agent account:
    their dashboard writes keys to ``people/<name>/.delfin/credentials.json``
    and the per-person store sits beside the shared one. The account's own
    HOME names neither, so without them a person's key would reach the copy
    in clear. Empty for any other folder."""
    parts = folder.split("/")
    if len(parts) < 2 or parts[0] != "people" or not _NAME.fullmatch(parts[1]):
        return []
    person = parts[1]
    return [os.path.join(home, "people", person, ".delfin", "credentials.json"),
            os.path.join(home, ".delfin", f"credentials.{person}.json")]


def read_file(user: str, folder: str, name: str) -> bytes:
    """The file, redacted by *user*'s own process (SCRUB) with *user*'s own
    credentials. NotCertified when that is not certain; never raw text."""
    py = python()
    if not py:
        raise NotCertified("no DELFIN python in review.conf")
    home = pwd.getpwnam(user).pw_dir
    env = {"PATH": "/usr/bin:/bin", "LC_ALL": "C.UTF-8", "HOME": home, "USER": user}
    done = _runuser(user, py, "-I", "-c", SCRUB, os.path.join(home, folder, name),
                    *person_stores(home, folder), timeout=300, env=env)
    if done.returncode == 3:
        raise NotCertified(name)
    if done.returncode != 0:
        raise OSError(done.stderr.decode("utf-8", "replace")[:200])
    return done.stdout


# -- writing the copy ------------------------------------------------------------------------

def _dir(path: Path) -> None:
    """A directory of the copy: root's alone."""
    path.mkdir(parents=True, exist_ok=True)
    if path.is_symlink():
        raise RuntimeError(f"{path} is a link")
    os.chown(path, 0, 0)
    os.chmod(path, 0o700)


def _write(path: Path, data: bytes, mode: int = 0o600) -> None:
    tmp = path.with_name("." + path.name + ".tmp")
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC | os.O_NOFOLLOW, mode)
    try:
        view = memoryview(data)
        while view:
            view = view[os.write(fd, view):]
        os.fchown(fd, 0, 0)
        os.fchmod(fd, mode)
    finally:
        os.close(fd)
    os.replace(tmp, path)


def copy_kind(user: str, folder: str, pattern: str, dest: Path, state: dict,
              *, lister: Callable = list_files, reader: Callable = read_file) -> int:
    """Copy *user*'s files of one kind into *dest*, redacted; how many were
    new or changed."""
    changed = 0
    for name, size, mtime in lister(user, folder, pattern):
        if not _NAME.fullmatch(name) or size > MAX_BYTES:
            continue
        key = f"{user}:{folder}/{name}"
        if state.get(key) == [size, mtime] and (dest / name).exists():
            continue
        try:
            data = reader(user, folder, name)
        except NotCertified:
            data = WITHHELD_NOTE
        except (OSError, subprocess.SubprocessError):
            continue
        if len(data) > MAX_BYTES:
            continue
        _dir(dest)
        _write(dest / name, data)
        state[key] = [size, mtime]
        changed += 1
    return changed


def accounts() -> list[str]:
    """The persons (members of delfin-people) and the agent account: the
    deploy user of the accounts layout, or review.conf's ``agent=`` (both
    layouts write it)."""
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
    names.append(conf_value("agent"))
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
            reader: Callable = read_file) -> dict:
    _dir(root)
    state_file = root / ".state.json"
    try:
        state = json.loads(state_file.read_text())
    except (OSError, ValueError):
        state = {}
    summary: dict[str, int] = {}
    for user in (accounts() if users is None else users):
        n = 0
        for kind, folder, pattern in SOURCES:
            n += copy_kind(user, folder, pattern, root / user / kind, state,
                           lister=lister, reader=reader)
        for job in dir_lister(user, CLAUDE_JOBS):
            n += copy_kind(user, f"{CLAUDE_JOBS}/{job}", "*.json*", root / user / "claude" / job,
                           state, lister=lister, reader=reader)
        # The one-account layout: the persons' folders in the agent account.
        for person in dir_lister(user, "people"):
            for kind, folder, pattern in SOURCES:
                n += copy_kind(user, f"people/{person}/{folder}", pattern,
                               root / user / f"people-{person}-{kind}", state,
                               lister=lister, reader=reader)
        summary[user] = n
    _write(state_file, json.dumps(state).encode())
    stamp = time.strftime("%Y-%m-%d %H:%M")
    _write(root / "LAST-REFRESH.txt", (stamp + "\n" + json.dumps(summary) + "\n").encode())
    return summary


def listing(root: Path = REVIEW_ROOT) -> str:
    lines = []
    for account in sorted(p for p in root.iterdir() if p.is_dir() and not p.is_symlink()):
        for kind in sorted(k for k in account.iterdir() if k.is_dir() and not k.is_symlink()):
            files = [f for f in kind.rglob("*") if f.is_file() and not f.is_symlink()]
            lines.append(f"{account.name:12} {kind.name:28} {len(files):5} files")
    return "\n".join(lines) or "(the copy is empty)"


def files_of(relative: str, root: Path = REVIEW_ROOT) -> str:
    """The files below one folder of the copy (ACCOUNT/KIND, or deeper),
    newest first, each as the path --show takes; nothing outside the copy,
    no link."""
    parts = Path(relative).parts
    if not parts or any(p in ("", ".", "..") or not _NAME.fullmatch(p) for p in parts):
        raise ValueError("a folder inside the copy, as --list names it (ACCOUNT/KIND)")
    folder = root.joinpath(*parts)
    for step in [root.joinpath(*parts[:i + 1]) for i in range(len(parts))]:
        if step.is_symlink():
            raise ValueError("a link in the copy")
    if not folder.is_dir():
        raise ValueError("no such folder in the copy")
    rows = []
    for f in folder.rglob("*"):
        if f.is_symlink() or not f.is_file():
            continue
        if any(q.is_symlink() for q in f.relative_to(folder).parents if str(q) != "."):
            continue
        st = f.stat()
        rows.append((st.st_mtime, st.st_size, f.relative_to(root).as_posix()))
    rows.sort(reverse=True)
    return "\n".join(f"{time.strftime('%Y-%m-%d %H:%M', time.localtime(m))} {s:9} {rel}"
                     for m, s, rel in rows) or "(no files)"


def show(relative: str, root: Path = REVIEW_ROOT) -> bytes:
    """One file of the copy, by its path below *root*; nothing outside it,
    no link."""
    parts = Path(relative).parts
    if not parts or any(p in ("", ".", "..") or not _NAME.fullmatch(p) for p in parts):
        raise ValueError("a path inside the copy, as --list names it")
    path = root.joinpath(*parts)
    for step in [root.joinpath(*parts[:i + 1]) for i in range(len(parts))]:
        if step.is_symlink():
            raise ValueError("a link in the copy")
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
    with os.fdopen(fd, "rb") as fh:
        return fh.read()


def log_access(action: str, target: str, log: Path = ACCESS_LOG) -> None:
    """One line per read of the copy: when, who (the admin's own login, not
    root), what. Appended, root's alone."""
    who = os.environ.get("SUDO_USER") or pwd.getpwuid(os.getuid()).pw_name
    line = f"{time.strftime('%Y-%m-%dT%H:%M:%S%z')} {who} {action} {target}\n"
    fd = os.open(log, os.O_WRONLY | os.O_CREAT | os.O_APPEND | os.O_NOFOLLOW, 0o600)
    try:
        os.write(fd, line.encode("utf-8", "replace"))
    finally:
        os.close(fd)


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if os.geteuid() != 0:
        print("delfin-review: run with sudo", file=sys.stderr)
        return 1
    if argv == ["--list"]:
        log_access("list", "-")
        print(listing())
        return 0
    if argv[:1] == ["--list"] and len(argv) == 2:
        try:
            text = files_of(argv[1])
        except (ValueError, OSError) as exc:
            log_access("list-refused", argv[1])
            print(f"delfin-review: {exc}", file=sys.stderr)
            return 2
        log_access("list", argv[1])
        print(text)
        return 0
    if argv[:1] == ["--show"] and len(argv) == 2:
        try:
            data = show(argv[1])
        except (ValueError, OSError) as exc:
            # A refused read is logged too: an attempt is part of the record.
            log_access("show-refused", argv[1])
            print(f"delfin-review: {exc}", file=sys.stderr)
            return 2
        log_access("show", argv[1])
        sys.stdout.buffer.write(data)
        return 0
    if argv:
        print(__doc__.split("Read through this command only", 1)[1].split("Each --list", 1)[0], file=sys.stderr)
        return 2
    summary = refresh()
    print("delfin-review: copied " + ", ".join(f"{u} {n}" for u, n in summary.items())
          + f" -> {REVIEW_ROOT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
