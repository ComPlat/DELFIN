"""The default-mode write dialog: one per write-tool call, one per shell
command.

Input: a write the gate (``_DocToolExecutor._gate_write_path``) has
already placed inside a writable root and found unprotected, in the
``default`` mode with a person to ask. Output: None to let it run, or the
refusal the model reads.

Semantics:

* A write tool (write_file, edit_file, ...) is asked once, with its diff.
* A shell command is asked once for ALL the files it writes. The path
  gate collects each target into a batch (``ask_default`` with a list);
  ``_gate_bash_write_targets`` then calls ``ask_once`` with the batch.
  When the person has just said yes to the command itself, the batch is
  not asked again: that dialog showed the command and the files it
  writes (``command_preview``).
* Targets outside every root, protected paths, calc files, files refused
  earlier and the read-before-write rule are decided before this module
  is reached, per target, and are not changed by it.
* The shell-write preview starts with ``SHELL_WRITE_MARKER``, then
  ``$ <command>`` (credentials masked, as on the tool line), the list of
  targets, and a diff where one is cheap to compute: ``sed -i`` on a small
  file (run as ``sed --sandbox`` on the current text, which refuses the
  ``e``/``w``/``r`` commands), or the current text of a small file a
  ``>`` redirection overwrites.

Measured before this module (scripted chat, default mode): ``rm x`` was
asked twice, ``mkdir -p d && cd d && xtb ... > xtb.out`` twice, and a
live ``rm f && rmdir d`` three times; the shell-write dialog said only
``bash -> calc.py``.

Rejected: dropping the per-target ask in default mode (the mode then asks
about a write nobody was shown); asking per target with the command
added (still one dialog per file).
"""
from __future__ import annotations

import difflib
import json
import os
import re
import shlex
import subprocess
from pathlib import Path
from typing import Optional

#: The first line of a shell-write preview. The terminal and dashboard
#: dialogs read it (``terminal_confirm.ConfirmRequest.is_shell_write``):
#: such a dialog offers "stop asking about writes", never a command rule,
#: since a saved command rule does not answer a write dialog.
SHELL_WRITE_MARKER = "[SHELL WRITE]"
#: Cut of the command line in a preview.
COMMAND_CHARS = 400
#: Targets listed by name; the rest are counted.
TARGETS_SHOWN = 20
#: A diff is only computed for files at most this large.
DIFF_MAX_BYTES = 64_000
#: Diff lines shown.
DIFF_MAX_LINES = 40
#: Seconds a sandboxed sed may take for a preview.
SED_TIMEOUT_S = 2.0

_SED_FLAGS = {"-E", "-r", "-n", "-z", "-s", "--posix", "--regexp-extended",
              "--quiet", "--silent", "--null-data", "--separate"}


def command_text(cmd: str) -> str:
    """The command as a dialog shows it: credentials masked, cut with a
    marker. Never raises."""
    try:
        from . import scrub as _scrub
        shown = _scrub._redact_tool_result(str(cmd or "").strip())
    except Exception:
        shown = str(cmd or "").strip()
    if len(shown) > COMMAND_CHARS:
        shown = shown[:COMMAND_CHARS] + " …"
    return shown


def named_targets(cmd: str) -> list[str]:
    """The files *cmd* writes, as written in it (``/dev/...`` left out).
    Never raises."""
    try:
        from .api_client import _bash_write_targets
        return [t for t in _bash_write_targets(cmd)
                if not str(t).startswith("/dev/")]
    except Exception:
        return []


def _listed(names: list[str]) -> str:
    shown = ", ".join(names[:TARGETS_SHOWN])
    if len(names) > TARGETS_SHOWN:
        shown += f" (+{len(names) - TARGETS_SHOWN} more)"
    return shown


def command_preview(cmd: str, cwd: object = "") -> str:
    """The body of a shell command's dialog: ``$ <command>``, its cwd, and
    the files it writes. A yes to it answers the write dialog as well
    (``ask_once`` is then not called), so the files are named here."""
    cwd = str(cwd or "").strip()
    out = f"$ {cmd}" + (f"\n(cwd: {cwd})" if cwd else "")
    names = named_targets(cmd)
    if names:
        out += "\nwrites: " + _listed(names)
    return out


def write_preview(cmd: str, batch: list) -> str:
    """The body of one shell-write dialog for *batch*, a list of
    ``(resolved path, display path)``."""
    rels = [rel for _, rel in batch]
    lines = [SHELL_WRITE_MARKER, f"$ {command_text(cmd)}", "",
             "writes: " + _listed(rels)]
    diff = cheap_diff(cmd, batch)
    if diff:
        lines += ["", diff]
    return "\n".join(lines)


def _small_text(path: Path) -> Optional[str]:
    try:
        if not path.is_file() or path.stat().st_size > DIFF_MAX_BYTES:
            return None
        return path.read_text(encoding="utf-8")
    except Exception:
        return None


def _cut(lines: list[str]) -> str:
    if len(lines) > DIFF_MAX_LINES:
        lines = lines[:DIFF_MAX_LINES] + [
            f"... ({len(lines) - DIFF_MAX_LINES} more diff lines)"]
    return "\n".join(lines)


def _sed_edits(cmd: str) -> list[tuple[list[str], str]]:
    """``(sed argv without the files and -i, file)`` for every ``sed -i``
    segment of *cmd* this preview can replay: only known flags, scripts
    given with ``-e`` or as the first operand."""
    try:
        from .api_client import _split_shell_segments
        segments = _split_shell_segments(cmd)
    except Exception:
        return []
    out = []
    for seg in segments:
        try:
            argv = shlex.split(seg)
        except ValueError:
            continue
        if not argv or argv[0] != "sed":
            continue
        inplace, flags, scripts, files = False, [], [], []
        rest = iter(argv[1:])
        ok = True
        for a in rest:
            if a == "-i" or a == "--in-place":
                inplace = True
            elif a == "-e":
                scripts.append(next(rest, ""))
            elif a in _SED_FLAGS:
                flags.append(a)
            elif a.startswith("-"):
                ok = False
                break
            elif not scripts:
                scripts.append(a)
            else:
                files.append(a)
        if ok and inplace and scripts and files:
            base = ["sed", "--sandbox", *flags]
            for s in scripts:
                base += ["-e", s]
            out += [(base, f) for f in files]
    return out


def _matches(resolved: Path, written: str) -> bool:
    written = written.removeprefix("./")
    return str(resolved) == written or str(resolved).endswith("/" + written)


def cheap_diff(cmd: str, batch: list) -> str:
    """A diff for the batch where one is cheap and safe to compute, else
    "". Never raises."""
    try:
        parts: list[str] = []
        for argv, written in _sed_edits(cmd):
            for resolved, rel in batch:
                if not _matches(Path(resolved), written):
                    continue
                old = _small_text(Path(resolved))
                if old is None:
                    continue
                proc = subprocess.run(
                    argv + ["--", str(resolved)], capture_output=True,
                    text=True, timeout=SED_TIMEOUT_S, stdin=subprocess.DEVNULL,
                    env={"PATH": os.environ.get("PATH", ""), "LC_ALL": "C"})
                if proc.returncode != 0:
                    continue
                parts += list(difflib.unified_diff(
                    old.splitlines(), proc.stdout.splitlines(),
                    f"a/{rel}", f"b/{rel}", n=1, lineterm=""))
        for resolved, rel in batch:
            name = re.escape(Path(resolved).name)
            if not re.search(r"(?<![>&])>\|?\s*['\"]?(?:[^\s;&|<>'\"]*/)?"
                             + name + r"['\"]?(?=$|[\s;&|)])", cmd):
                continue
            old = _small_text(Path(resolved))
            if not old:
                continue
            old_lines = old.splitlines()
            parts.append(f"overwrites {rel} ({len(old_lines)} lines now):")
            parts += ["- " + ln for ln in old_lines]
        return _cut(parts)
    except Exception:
        return ""


def _refused(text: str) -> str:
    return json.dumps({"error": text})


def ask_once(executor, perms, cmd: str, batch: list) -> Optional[str]:
    """Ask about every file of *batch* in one dialog. None when approved,
    else the refusal (a JSON error string, as the shell gate returns)."""
    from .api_client import (_ask_confirm, _not_asked_again_note,
                             _record_security_event)
    rels = ", ".join(rel for _, rel in batch)
    try:
        ok = bool(_ask_confirm(perms, "bash", {"command": cmd},
                               write_preview(cmd, batch)))
    except Exception as exc:
        return _refused(f"confirm_callback raised: {exc}")
    if ok:
        return None
    if executor._confirm_timed_out(perms):
        _record_security_event("approval_timeout", "bash", rels[:120])
        return _refused(
            f"approval to write {rels} TIMED OUT — the user is away, this "
            "is NOT a denial." + _not_asked_again_note() + " Do not try it "
            "again this turn; carry on with work that needs no approval, or "
            "end your turn saying what is waiting for them.")
    _record_security_event("denied_by_user", "bash", rels[:120])
    for resolved, _ in batch:
        executor._refuse_write(perms, str(resolved), "bash",
                               {"command": cmd})
    return _refused(
        f"user denied 'bash' writing {rels}. Do NOT retry it or write the "
        "same content by another route — ask the user what they would like "
        "changed instead." + executor._said_why(perms))


def ask_default(executor, perms, name: str, args: dict, resolved: Path,
                rel_str: str, shell_batch: Optional[list] = None
                ) -> Optional[str]:
    """The default-mode question for one write inside a writable root.

    With *shell_batch* (a shell command's targets) the target is added to
    it and nothing is asked here. Otherwise the write tool's call is asked
    with its diff; None when approved, else the refusal text."""
    if shell_batch is not None:
        shell_batch.append((resolved, rel_str))
        return None
    from .api_client import (_ask_confirm, _not_asked_again_note,
                             _record_security_event)
    cannot = executor._edit_cannot_apply(name, args, resolved, perms)
    if cannot:
        return cannot
    preview = (executor._build_change_preview(name, args, resolved)
               or f"{name} -> {rel_str}")
    try:
        ok = bool(_ask_confirm(perms, name, args, preview))
    except Exception as exc:
        return f"confirm_callback raised: {exc}"
    if ok:
        return None
    if executor._confirm_timed_out(perms):
        _record_security_event("approval_timeout", name, rel_str)
        kept = executor._keep_unapproved_change(name, args, resolved, perms)
        return (
            f"approval to write '{rel_str}' TIMED OUT — the user is away, "
            "this is NOT a denial." + kept + _not_asked_again_note() +
            " Do not try it again this turn; carry on with work that needs "
            "no approval, or end your turn saying what is waiting for them.")
    _record_security_event("denied_by_user", name, rel_str)
    executor._refuse_write(perms, str(resolved), name, args)
    return (
        f"user denied '{name}' on '{rel_str}'. Do NOT retry it or write the "
        "same content by another route — ask the user what they would like "
        "changed instead." + executor._said_why(perms))
