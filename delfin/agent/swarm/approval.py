"""A staged rework wave starts only with a person's approval.

Measured (m-rework-autostart, 3/3 arms): the minute tick composed a staged
rework wave AND started it (``guard._rework_wave_starts`` ->
``rework.start_from_record`` -> ``wave.start``) with no person involved. The
operator rule is the opposite: a self-requeue or self-rework needs a person's
OK, the way closing a PR already does (``rework.close_pr`` is a person's
command for exactly this reason).

The decision is a record, not a flag:

* **Where.** ``<waves_root>/.operator/approvals/<run>.json`` -- under the
  waves root's operator directory, OUTSIDE every ``<root>/<run>/<tid>``
  member tree, so no member worktree (and no wave a member composes) can
  place or edit it. The leading dot is load-bearing: ``wave.run_dir`` accepts
  any ``[A-Za-z0-9][A-Za-z0-9._-]{0,63}``, so a plain ``operator/`` would be
  the worktree path of a task under a run of that name. This is the only
  writable-by-a-person location that is both member-visible-enough for the
  tick to read and outside the member trees; ``~/.delfin`` is hidden from
  every member by the cage, so a record there would be unreadable to the code
  that enforces it.
* **What it binds.** The sha256 of the staged ``tasks.json`` (byte-exact,
  ``change_journal.sha256_file_bytes`` -- the lossy text variant is
  explicitly not used). A person approves the wave they read; editing the
  task file afterwards makes the digest differ, the approval is stale, and
  the run is held again. The approval is re-checked at every member launch,
  not once at start.
  The staged marker ``staged.json`` is bound the same way
  (``staged_sha256``): it names the repository the wave starts in and its
  priority, so a marker edited after the approval holds the run exactly as
  an edited task file does. A record without that digest (written before
  it was bound) holds too: re-approve.
* **Who writes it.** ``approve`` only, and only where a person runs it:
  it refuses inside an agent session or a process a swarm member or the
  remote door started (``audit_restart.who_refuses``, the check every
  person-only verb asks: the marker, or the marker in this process's or an
  ancestor's START environment, which the kernel keeps and a command cannot
  rewrite), and it refuses without a terminal. A terminal alone is not the
  proof: ``script -qec '...'`` gives an agent's shell a pty, and measured
  on b4221fd62 that wrote the record. The agent's shell gate refuses the
  verb as text too (``approval_guard.operator_command``). A typed code is
  not added: the one-time code of ``approval_code`` works because a
  waiting process shows it on a channel the forger does not see; here the
  forger would be the process showing it. It is NOT served over MCP: an
  orchestrator that can write its own approval has no gate.
* **Not replayed.** Staging removes an approval record left from an
  earlier run of the same name (``discard_stale``), and every staged
  marker carries a fresh ``staged_id``, so an earlier approval never
  digests a later staging even where the composition is byte-identical.

Fail closed: a staged marker or approval record that cannot be read, a
partial or non-object record, or a task file that is missing (its digest is
then the empty string, which no approval matches) all HOLD the run. The one
answer that releases the hold is a complete record whose digest equals the
task file as it stands on disk right now.

Why not the shapes already here: ``realrun.resolve_grants`` authorises
credentials inside a run the person already started -- it gates what a
member may reach, not whether the run starts. ``pending_changes.approve``
approves a code edit for one live session through a dialog; there is no
session here -- the actor that wants to start is the minute tick. PR #1178's
decision inbox is not on main (measured on 3cc09a910: no match in the log,
no such directory under the waves root), so this is the minimal record the
package allows, in the one module that reads it.

Why a strict reader of its own (``_read_json``): three ``_read_json``
helpers exist on main (``file_confirm.py``, ``kit_settings.py``,
``ops_status.py``) and all three answer ``{}``/``None`` for an unreadable
file, which is the opposite of this gate's rule. The two strict readers
``state_file.read_json(strict=True)`` and ``rework.load_record`` fail closed
correctly but raise ``StateFileUnreadable``/``RecordError``; this module's
callers catch ``ApprovalError`` (``hold_reason`` returns it as the hold's
reason, ``approve`` raises it). So the local reader is that two-line policy
over the same ``json.loads``, with ``RecursionError`` handled the way
``state_file.read_json`` handles it, and no second mechanism: the atomic
write, the digest and the run-directory rule are all reused
(``write_json_atomic``, ``change_journal.sha256_file_bytes``, ``wave.run_dir``).
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

from .. import change_journal
from ..state_file import write_json_atomic


class ApprovalError(Exception):
    """A person's approval could not be read, checked, or written."""


def operator_dir() -> Path:
    """The waves root's operator directory: the person's own place under the
    root, outside every run's member trees.

    The name is not a run name on purpose. ``wave.run_dir`` accepts
    ``[A-Za-z0-9][A-Za-z0-9._-]{0,63}``, so ``<root>/operator/approvals``
    would name the worktree of task ``approvals`` of a run called
    ``operator`` -- a directory a wave could hand to a member. The leading
    dot takes the whole path out of that space (``_ID`` forbids it), and
    ``wave.runs()`` only looks for ``*/state.json``, so nothing scans it.
    """
    from . import wave
    return wave.root() / ".operator"


def approvals_dir() -> Path:
    return operator_dir() / "approvals"


def operator_room() -> Path:
    """The operator directory as an answer room (``approval_guard
    .answer_rooms``): every write tool and shell write target refuses a
    path in it, and bubblewrap binds it read-only where a session's
    workspace is the waves root or holds it. Both digests a record carries
    are computable from the run directory, so the record is only the
    person's while no agent can write here.

    Made (0700, with ``approvals/``) when the waves root exists and it does
    not: a room that does not exist is not bound, and a command could
    create it. Not made without a waves root, which only a swarm makes.
    Never raises."""
    d = operator_dir()
    try:
        if d.parent.is_dir() and not os.path.lexists(d):
            (d / "approvals").mkdir(parents=True, mode=0o700, exist_ok=True)
    except OSError:
        pass
    return d


def _run_name(run: str) -> str:
    """Validate a run name through ``wave.run_dir`` (one rule for names)."""
    from . import wave
    return wave.run_dir(run).name


def record_path(run: str) -> Path:
    return approvals_dir() / f"{_run_name(run)}.json"


def marker_path(run: str) -> Path:
    """The staged-wave marker INSIDE the run dir. Not a decision -- staging
    is the product's own inert output; only the record outside can start."""
    from . import wave
    return wave.run_dir(run) / "staged.json"


def tasks_path(run: str) -> Path:
    from . import wave
    return wave.run_dir(run) / "tasks.json"


def tasks_digest(run: str) -> str:
    """sha256 of the staged task file as its bytes stand; ``""`` when there
    is no task file -- a digest no approval can ever match."""
    got = change_journal.sha256_file_bytes(tasks_path(run))
    return got or ""


def staged_digest(run: str) -> str:
    """sha256 of the staged marker as its bytes stand; ``""`` when it cannot
    be read -- a digest no approval can ever match."""
    got = change_journal.sha256_file_bytes(marker_path(run))
    return got or ""


def discard_stale(run: str) -> bool:
    """Remove an approval record left from an earlier run of RUN's name
    before a new staging: an approval is given to the wave a person read,
    never to the next wave that happens to reuse its name. Output: whether
    a record was removed. Raises ApprovalError when it exists and cannot be
    removed -- the caller then stages nothing."""
    p = record_path(run)
    if not os.path.lexists(p):
        return False
    try:
        p.unlink()
    except OSError as exc:
        raise ApprovalError(
            f"an approval record of an earlier {p.stem} cannot be removed "
            f"({type(exc).__name__}); nothing is staged over it") from exc
    return True


def approved_wave(run: str) -> tuple:
    """The staged task list and marker, each read ONCE and checked against
    the approval's digests of them: what ``start_approved`` starts is what
    the person approved, not a file replaced after ``hold_reason`` read it.
    Output: ``(tasks, marker)``. Raises ApprovalError otherwise."""
    rec = _read_json(record_path(run))
    digest, marker = _marker(run)
    try:
        raw = tasks_path(run).read_bytes()
        tasks = json.loads(raw)
    except (OSError, RecursionError, ValueError) as exc:
        raise ApprovalError(f"tasks.json cannot be read ({type(exc).__name__})") from exc
    if (rec.get("staged_sha256") != digest
            or rec.get("tasks_sha256") != change_journal.sha256_bytes(raw)):
        raise ApprovalError("the staged wave changed after the approval: the "
                            "approval is stale, re-approve the wave you re-read")
    return tasks, marker


def _marker(run: str) -> tuple:
    """The staged marker's digest and its object, from ONE read of its
    bytes, so the approval binds exactly what it was read from."""
    p = marker_path(run)
    try:
        raw = p.read_bytes()
    except OSError as exc:
        raise ApprovalError(f"{p.name} cannot be read ({type(exc).__name__})") from exc
    return change_journal.sha256_bytes(raw), _parsed(p.name, raw)


def is_staged(run: str) -> bool:
    return marker_path(run).exists()


def _read_json(p: Path) -> dict:
    """One JSON object or ApprovalError -- never ``{}`` for an unreadable
    file: a guard that reads nothing must not answer 'empty means fine'.

    ``RecursionError`` is caught with the rest: ``json.loads`` raises it (not
    ``ValueError``) for a document nested past the parser's limit, and the
    gate owes a refusal with a reason, not a crash out of every caller.
    ``state_file.read_json(strict=True)`` guards the same case."""
    try:
        raw = p.read_bytes()
    except OSError as exc:
        raise ApprovalError(
            f"{p.name} cannot be read ({type(exc).__name__}: {str(exc)[:160]})") from exc
    return _parsed(p.name, raw)


def _parsed(name: str, raw: bytes) -> dict:
    """The JSON object in RAW, or ApprovalError (see ``_read_json``)."""
    p = Path(name)
    try:
        body = json.loads(raw)
    except RecursionError as exc:
        raise ApprovalError(
            f"{p.name} is nested too deeply to read ({type(exc).__name__})") from exc
    except (OSError, ValueError) as exc:
        raise ApprovalError(
            f"{p.name} cannot be read ({type(exc).__name__}: {str(exc)[:160]})") from exc
    if not isinstance(body, dict):
        raise ApprovalError(f"{p.name} is not a JSON object")
    return body


def _from_findings(marker: dict) -> bool:
    """A marker ``swarm/findings.stage`` wrote: no PR (a finding has none
    yet), so no rework state record either -- it names the signatures it was
    composed from instead. Everything else (the terminal, the digest, the
    re-check at every launch) is the same gate."""
    sigs = marker.get("findings")
    return (marker.get("origin") == "findings" and isinstance(sigs, list)
            and bool(sigs))


def hold_reason(run: str) -> str:
    """Why RUN may not launch a member, or ``""`` when nothing holds it.

    An ordinary (never-staged) run returns ``""`` after one stat: this reads
    on every member launch of every run, so the not-held path must cost
    nothing. A staged run is held unless ALL of it reads clean and matches:
    the staged marker, the rework state record (strict: an unreadable or
    partial state means NOT approved, never approved), and an approval
    record whose ``tasks_sha256`` equals the task file as it stands now.
    """
    from . import rework, wave
    try:
        d = wave.run_dir(run)
    except wave.WaveError:
        return ""                      # not a run name: wave.start refuses it anyway
    marker = d / "staged.json"
    if not marker.exists():
        return ""
    try:
        body = _read_json(marker)
        pr = body.get("pr")
        if pr is None and not _from_findings(body):
            raise ApprovalError("the staged marker names no pr")
    except ApprovalError as exc:
        return f"its staged marker fails closed ({exc})"
    if pr is not None:
        try:
            rework.recorded_state(pr, strict=True)
        except (rework.RecordError, wave.WaveError, TypeError, ValueError) as exc:
            return f"its rework state record fails closed ({exc})"
    p = record_path(run)
    # A link on the way is a directory an agent made before it was a room
    # (no waves root yet); the link itself is not bound and can be turned.
    if any(os.path.islink(q) for q in (operator_dir(), approvals_dir(), p)):
        return ("its approval record fails closed (a symbolic link on its "
                "path; remove it, then re-approve)")
    if not p.exists():
        return ("is staged and awaits a person's approval "
                f"(`delfin-agent swarm wave approve {run if pr is None else pr}`)")
    try:
        rec = _read_json(p)
        want = rec.get("tasks_sha256")
        if not isinstance(want, str) or not want:
            raise ApprovalError("the approval names no task-file digest")
        want_marker = rec.get("staged_sha256")
        if not isinstance(want_marker, str) or not want_marker:
            raise ApprovalError("the approval names no staged-marker digest")
    except ApprovalError as exc:
        return f"its approval record fails closed ({exc})"
    if want_marker != staged_digest(run):
        return ("its staged marker (repository, priority) changed after the "
                "approval: the approval is stale, re-approve the wave you re-read")
    now = tasks_digest(run)
    if not now:
        return "its staged task file cannot be read; nothing may start from a wave nobody can see"
    if want != now:
        return ("its task file changed after the approval (staged "
                f"{now[:12]}... != approved {want[:12]}...): the approval is "
                "stale, re-approve the wave you re-read")
    return ""


def refuse_launch(run: str) -> None:
    """The gate every start spelling passes: raise ``wave.WaveError`` while
    ``hold_reason(run)`` says the run is held. Called by ``wave.start`` and
    ``wave._launch`` -- no other caller can start a held run."""
    held = hold_reason(run)
    if held:
        from . import wave
        raise wave.WaveError(f"run {_run_name(run)} is held: {held}")


def refuse_append(run: str) -> None:
    """Raise ``wave.WaveError`` when RUN is staged AND approved: the approval
    digests the task file's bytes, so an appended task would make it stale and
    hold every later launch. A later stage is a new composition -- re-stage the
    wave and have its approval given again. Called by ``wave.add_tasks``."""
    if is_staged(run) and record_path(run).exists():
        from . import wave
        raise wave.WaveError(
            f"run {run} is approved as composed: appending a task would "
            "make that approval stale and hold every launch of the wave. "
            "A later stage is a new composition -- re-stage the wave and "
            "have its approval given again")


def approve(run: str, *, tty: bool | None = None) -> dict:
    """Write the person's approval for the staged run -- a terminal or nothing.

    Input: the run name (the rework wave of PR 1042 is ``rework-1042``);
    ``tty`` overrides the terminal check for tests only. Refused, with the
    reason: no terminal (no person is present); nothing staged (there is no
    wave to read); the state record unreadable or partial; no task file to
    bind. Written: ``{run, pr, tasks_sha256, approved}``, 0600, atomically
    (a half-written approval would read as a corrupt one and hold a wave a
    person did approve).
    """
    from ..audit_restart import who_refuses
    why = who_refuses()
    if why:
        raise ApprovalError(
            f"{why}: a rework wave starts only on a person's approval, "
            "given by the person at their own terminal -- ask the user to run it")
    if tty is None:
        tty = bool(sys.stdin and sys.stdin.isatty())
    if not tty:
        raise ApprovalError(
            "no terminal to confirm with: a rework wave starts only on a "
            "person's approval, given in person at this terminal")
    name = _run_name(run)
    if not is_staged(name):
        raise ApprovalError(
            f"run {name} is not staged: nothing composed is waiting for an "
            "approval (a rework wave is staged by the tick from a review "
            "record; `swarm wave status` lists runs)")
    marker_digest, rec = _marker(name)
    from . import rework
    if rec.get("pr") is not None or not _from_findings(rec):
        try:
            rework.recorded_state(rec.get("pr"), strict=True)
        except (rework.RecordError, TypeError, ValueError) as exc:
            raise ApprovalError(
                f"the rework state record fails closed: {exc}") from exc
    digest = tasks_digest(name)
    if not digest:
        raise ApprovalError(
            f"run {name} has no readable tasks.json to bind the approval to")
    p = record_path(name)
    p.parent.mkdir(parents=True, exist_ok=True)
    body = {"run": name, "pr": rec.get("pr"), "tasks_sha256": digest,
            "staged_sha256": marker_digest, "approved": time.time()}
    write_json_atomic(p, body, mode=0o600)
    return {"run": name, "pr": rec.get("pr"), "tasks_sha256": digest,
            "record": str(p)}
