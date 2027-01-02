"""Repair — put DELFIN's settings, venv and tools back the way they should be.

The doctor report (`delfin.agent.doctor.run_doctor`) already numbers the
prerequisites DELFIN can fix itself: rows carry a prose ``fix`` plus --- where
a fixable remedy exists --- a machine-actionable ``command`` (a shell line to
run) or ``setting`` (a ``(key, value)`` pair to write into the user settings
file). ``repair`` turns those rows into ordered steps and applies them one at
a time, so a person approves each before anything runs.

Contract:

- ``plan(report)`` returns the ordered, fixable steps derived from a doctor
  report. Prose-only rows (a system package, a credential helper) are left
  out: repair never improvises a remedy out of a sentence.
- ``apply(step, approved=...)`` applies exactly one step and REFUSES unless
  ``approved`` is true. Each step records what it changed and how to undo it.
- Settings are never overwritten or deleted: before a ``setting`` step writes,
  the current settings file is MOVED to a dated backup, and the new file is
  written fresh from the backed-up content plus the change. ``undo`` for that
  step names the backup to restore.
- The settings path defaults to the real ``~/.delfin/settings.json`` but is a
  parameter, so a test can point it at a faked home and the real file is
  never read or written in a test.
"""

from __future__ import annotations

import json
import os
import subprocess
from datetime import datetime
from pathlib import Path
from typing import Any, Callable

from delfin.agent import contained_run as _contained
from delfin.agent.state_file import write_json_atomic

#: Where the user-global DELFIN settings live; overridable per call for tests.
DEFAULT_SETTINGS_PATH = Path("~/.delfin/settings.json").expanduser()

#: How long one repair command may run. Generous on purpose: the common
#: command row is a pip/conda install, which can take minutes on a slow
#: link or a busy host -- installs are slow, and cutting one off at a
#: status-line timeout would break the very rows the doctor offers. But
#: the wait is BOUNDED: the step ran with no timeout at all, so one
#: hanging line (a ``read``, a stalled download) blocked the whole
#: doctor/repair call -- and a line reading stdin was reading the
#: terminal the human types into.
REPAIR_COMMAND_TIMEOUT_S = 900.0


# ---------------------------------------------------------------------------
# plan()
# ---------------------------------------------------------------------------

def _step(row: dict, seq: int) -> dict:
    """One fixable step out of a doctor row, with its undo stated."""
    command = str(row.get("command") or "").strip()
    setting = row.get("setting")
    if command:
        what = (f"{row['check']}: run '{command}'")
        undo = ("the command has no clean inverse; reverse it by hand if it "
                "made a change (e.g. uninstall what it installed)")
        return {
            "id": seq, "check": str(row.get("check", "")),
            "kind": "command", "what": what, "undo": undo,
            "command": command,
        }
    if (isinstance(setting, (list, tuple)) and len(setting) == 2
            and isinstance(setting[0], str) and setting[0].strip()):
        key, value = str(setting[0]), str(setting[1])
        what = (f"{row['check']}: set {key} = {value!r} in the user settings "
                f"file (the whole file is backed up to a dated name first)")
        undo = ("restore the prior settings from the dated backup named in "
                "the apply result")
        return {
            "id": seq, "check": str(row.get("check", "")),
            "kind": "setting", "what": what, "undo": undo,
            "setting_key": key, "setting_value": value,
        }
    return {}  # prose-only: not fixable by repair, caller skips it


def plan(report: list) -> list:
    """Ordered, fixable steps derived from a doctor report.

    Only rows with a ``command`` or ``setting`` remedy become steps. The
    order is the report's own (its stable check order), each step gets a
    stable increasing ``id`` so a caller can present and approve them one
    at a time.
    """
    steps: list[dict] = []
    seq = 0
    for row in report or []:
        if not isinstance(row, dict):
            continue
        step = _step(row, seq)
        if step:
            seq += 1
            steps.append(step)
    return steps


# ---------------------------------------------------------------------------
# apply()
# ---------------------------------------------------------------------------

def _split_nested(key: str) -> list[str]:
    return [part for part in key.split(".") if part]


def _set_nested(root: dict, dotted: str, value: Any) -> None:
    """Set ``dotted`` (e.g. ``agent.mcp_isolation``) into ``root`` in place."""
    parts = _split_nested(dotted)
    node = root
    for part in parts[:-1]:
        child = node.setdefault(part, {})
        if not isinstance(child, dict):
            child = {}
            node[part] = child
        node = child
    node[parts[-1]] = value


def _dated_backup_path(settings: Path) -> Path:
    """A free dated-backup sibling for ``settings``.

    The stamp is second-resolved, so two applies within the same second
    would otherwise share one name and the second would overwrite the
    first's backup -- silently deleting the true original, the very thing
    the repair contract forbids. A counter suffix is appended until a
    non-existent sibling is found, so every apply gets its own distinct
    backup with the exact prior bytes, even at second granularity.
    """
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    base = settings.with_name(f"{settings.name}.{stamp}.bak")
    if not base.exists():
        return base
    for i in range(1, 10000):
        candidate = settings.with_name(f"{settings.name}.{stamp}.{i}.bak")
        if not candidate.exists():
            return candidate
    raise OSError(
        f"too many dated backups for {settings.name} share the same second; "
        "refusing to overwrite an existing backup")


def _apply_setting(step: dict, settings: Path, on_line: Callable) -> dict:
    """Settings step: move the old file to a dated backup, write the new one.

    The old file is never overwritten or deleted in place: it is renamed to
    a dated sibling, and the fresh file is written from the backed-up
    content with the requested change applied. When no file exists there is
    nothing to back up and a fresh file is written directly.
    """
    if not isinstance(settings, Path):
        settings = Path(settings)
    prior = {}
    backup_path = ""
    if settings.exists():
        try:
            prior = json.loads(settings.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            prior = {}
        if not isinstance(prior, dict):
            prior = {}
        backup_path = str(_dated_backup_path(settings))
        _say(on_line, f"moving {settings} to {backup_path}")
        os.replace(settings, Path(backup_path))
    else:
        settings.parent.mkdir(parents=True, exist_ok=True)

    updated = dict(prior)
    _set_nested(updated, step.get("setting_key", ""),
                step.get("setting_value"))
    _atomic_write_json(settings, updated)
    _say(on_line, f"wrote {settings} with {step.get('setting_key')}")
    what = step.get("what", "")
    if backup_path:
        undo = (f"restore the prior settings by moving the dated backup "
                f"{backup_path} back over {settings}")
    else:
        undo = (f"remove {settings} to restore the absence of a settings file")
    return {
        "ok": True, "kind": "setting", "check": step.get("check", ""),
        "what": what, "backup_path": backup_path,
        "settings_path": str(settings),
        "undo": undo,
    }


def _apply_command(step: dict, on_line: Callable) -> dict:
    """Command step: run the declared shell line and report its result.

    The launch goes through ``contained_run.run_shell`` -- the one owner
    of shell execution (2026-12-24): it leads a session of its own, gets
    stdin from /dev/null, and its whole process group is ended when it
    exits or when ``REPAIR_COMMAND_TIMEOUT_S`` passes. Before that this
    was ``subprocess.run(command, shell=True, capture_output=True)``: no
    timeout (one hanging line blocked the doctor call forever), stdin
    inherited (a ``read`` ate the user's terminal keystrokes), and a
    backgrounded child outlived the step. The caller's environment is
    inherited unchanged, as before -- run_shell does not scrub, and this
    step's contract always was the ambient one.
    """
    command = step.get("command", "")
    _say(on_line, f"running: {command}")
    try:
        # One contained shell launcher (contained_run.run_shell): its own
        # session with no controlling terminal, stdin /dev/null, the whole
        # process group ended when it returns or its time is up. The
        # caller's environment is inherited as before (env=None).
        proc = _contained.run_shell(
            command, timeout=REPAIR_COMMAND_TIMEOUT_S)
        status = "ok" if proc.returncode == 0 else f"exit {proc.returncode}"
        return {
            "ok": proc.returncode == 0, "kind": "command",
            "check": step.get("check", ""), "what": step.get("what", ""),
            "status": status,
            "undo": step.get("undo", ""),
            "output": (proc.stdout or "") + (proc.stderr or ""),
        }
    except subprocess.TimeoutExpired as exc:
        # The owner raises with the decoded output so far; report it like
        # any other failed step instead of letting it escape apply().
        out = exc.output or ""
        err = exc.stderr or ""
        return {"ok": False, "kind": "command", "check": step.get("check", ""),
                "what": step.get("what", ""),
                "status": f"timed out after {REPAIR_COMMAND_TIMEOUT_S:g} s",
                "undo": step.get("undo", ""),
                "output": out + err}
    except Exception as exc:  # noqa: BLE001 — report, never raise
        return {"ok": False, "kind": "command", "check": step.get("check", ""),
                "what": step.get("what", ""), "status": f"error: {exc}",
                "undo": step.get("undo", "")}


def _atomic_write_json(path: Path, data: dict) -> None:
    """The settings write, through the one atomic-write implementation.

    ``sort_keys`` and the trailing newline are what this writer produced
    before the mechanism moved to ``state_file``; a doctor backup compared
    against the file it replaced would otherwise see a formatting diff.
    """
    write_json_atomic(path, data, ensure_ascii=True, indent=2, sort_keys=True, newline=True)


def _say(on_line, line: str) -> None:
    if on_line is not None:
        on_line(line)


def apply(step: dict, *, approved: bool = False,
          user_settings_path: str | Path | None = None,
          on_line: Callable | None = None) -> dict:
    """Apply one repair step; refuses unless explicitly approved.

    ``approved`` must be true for anything to run -- the whole point of the
    repair is a person in the loop, one approval per step.

    For a ``setting`` step the settings file is never overwritten or
    deleted: the old file is moved to a dated backup first, then the new
    file is written fresh from that content. ``user_settings_path`` points
    at the settings file (defaults to ``~/.delfin/settings.json``); pass an
    explicit path to repair a faked home in a test.
    """
    if not approved:
        raise ValueError(
            "repair step not approved: "
            f"{step.get('kind')} {step.get('check')} refuses to run "
            "without approved=True")
    settings = Path(user_settings_path) if user_settings_path else \
        DEFAULT_SETTINGS_PATH
    if step.get("kind") == "setting":
        return _apply_setting(step, settings, on_line)
    if step.get("kind") == "command":
        return _apply_command(step, on_line)
    raise ValueError(f"unknown repair step kind: {step.get('kind')!r}")


# ---------------------------------------------------------------------------
# Testable apply seam (shared by the dashboard /doctor repair and its tests)
# ---------------------------------------------------------------------------
# The dashboard's slash handler may not block the UI thread on an interactive
# prompt, and a test must be able to inject the approval decision
# deterministically. These three functions expose the pure, injectable core
# of that workflow: plan the steps, apply one step under an explicit
# approval, and drive an id->step lookup + approval gate in one call. The
# dashboard wires `authorize` to the real confirmation broker on a worker
# thread; tests wire it to a stub that returns whatever answer they pin.


def doctor_repair_plan(results: list) -> list:
    """Ordered fixable steps for a doctor report (thin alias of ``plan``).

    Named so the dashboard and its tests share one obvious entry point.
    """
    return plan(results)


def apply_repair_step(step: dict, *, approved: bool = False,
                      user_settings_path: str | Path | None = None) -> dict:
    """Apply one repair step under an explicit approval.

    Refuses (``ValueError``) unless ``approved`` is true -- nothing runs
    without a person in the loop, one approval per step. ``approved`` step
    results go through ``apply``, which moves the settings file to a dated
    backup before any setting write.
    """
    return apply(step, approved=approved,
                 user_settings_path=user_settings_path)


def doctor_repair_preview(steps: list, step_id) -> str:
    """The what/undo text of the step whose id is ``step_id``, or "".

    ``step_id`` arrives as typed text (``"0"``) while ``plan`` numbers its
    steps with ints, so ids are compared as strings -- the same rule
    ``doctor_repair_apply`` uses to resolve the step it applies.
    """
    return "\n".join(
        f"{s.get('what', '')}\nundo: {s.get('undo', '')}"
        for s in steps or [] if str(s.get("id")) == str(step_id).strip())


def doctor_repair_known_ids(steps: list) -> str:
    """Comma-separated step ids for a "no such step" reply ("none" if empty)."""
    return ", ".join(str(s.get("id")) for s in steps or []) or "none"


def doctor_repair_apply(step_id, *, results: list,
                        authorize: Callable[[str, dict, str], bool],
                        user_settings_path: str | Path | None = None) -> dict:
    """Resolve ``step_id`` against the plan, ask the authorizer, apply.

    ``authorize(tool_name, args, preview)`` is the injectable broker
    callback (the dashboard binds it to the real ``KitConfirmBroker`` on a
    worker thread; a test injects a stub). ``preview`` is the step's what
    and undo.

    Returns:
      - unknown id:    ``{"ok": False, "message": "unknown step ..."}`` and
                       ``authorize`` is never called.
      - not approved:  ``{"ok": True, "applied": False, ...}`` -- nothing
                       written, no backup created.
      - approved:      ``{"ok": True, "applied": True, "result": {...}}``
                       where ``result`` is ``apply``'s dict; a setting step
                       carries ``backup_path`` holding the true prior bytes.
    """
    step = next((s for s in plan(results) if str(s.get("id")) == str(step_id)),
                None)
    if step is None:
        known = ", ".join(str(s.get("id")) for s in plan(results))
        return {
            "ok": False,
            "message": f"unknown step {step_id!r}"
                       + (f"; known steps: {known}" if known else ""),
        }
    preview = f"{step.get('what')}\nundo: {step.get('undo')}"
    approved = bool(authorize("repair", {"step": step_id}, preview)) \
        if authorize else False
    if not approved:
        return {"ok": True, "applied": False, "step": step_id,
                "message": "not approved; nothing changed"}
    result = apply_repair_step(step, approved=True,
                               user_settings_path=user_settings_path)
    return {"ok": True, "applied": True, "step": step_id,
            "result": result,
            **({"backup_path": result["backup_path"]}
               if result.get("backup_path") else {})}
