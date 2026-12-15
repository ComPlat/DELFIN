"""Numbered checkpoints over a saved session, and the rewind to one.

Input: a session id. Output: ``checkpoints(session_id)`` -- the numbered
points a session can be rewound to -- and ``rewind(session_id, "T2.S1")``,
which puts the files and the conversation back to one of them.

Three stores already exist, and none of them is duplicated here:

* the **saved session** (``session_store.load_session``) holds the turns the
  person read: ``chat_messages`` (user and assistant rows) and
  ``engine_messages``, which additionally holds the tool rounds -- an
  ``assistant`` row carrying ``tool_calls`` and the ``tool`` row answering it.
* the **step journal** (``step_journal.read_steps``) records every tool call
  that really ran as a start/finish pair numbered ``(turn, step)``, with one
  numbering per turn.
* the **change journal** (``change_journal.list_changes``) holds one record
  per file the agent wrote, with the byte-exact pre-image needed to put it
  back, and ``change_journal.revert`` is the restore itself.

What this module adds is the JOIN and the ORDER, and nothing else.

Checkpoint ids
--------------
``T<turn>.S<step>``   one tool step.
``T<turn>.end``       the whole turn.

A step that only read is still a checkpoint: its files are unchanged, so a
rewind there restores the conversation alone.

Which changes a rewind undoes -- the one rule that matters
----------------------------------------------------------
A change journal record is *undone* by restoring its pre-image, which also
throws away its own post-image. So a rewind to checkpoint C undoes exactly
the changes that C **supersedes**, never the ones C made:

* ``T2.S1`` -- the first step of turn 2 wrote ``b.txt``. Rewinding there must
  keep that write (the session stood at it, with the file on disk) and must
  undo the turn-3 edit of ``a.txt`` and any change recorded after it.
* ``T3.end`` -- the end of turn 3 keeps every change of turn 3 and undoes
  whatever came after it (nothing, in a live session), which is what makes a
  rewind to the end of the last turn undoing the rewind that came before.

The set is therefore "steps and changes after C", taken in reverse order so
each file unwinds one record at a time -- the order ``change_journal.revert``
already documents for chained edits.

Conflicts
---------
``change_journal.revert`` only restores a file whose current bytes are the
recorded post-image; anything else is a conflict and is left untouched. A
rewind must not even try to restore a file the person edited by hand, so the
same test is applied here first: compare each affected file against the NEWEST
post-image the journal holds for it, which is what the file is supposed to
hold now. A later AGENT edit is not a conflict (it is what the rewind is
there to undo); a person's edit is.

Not restorable, and reported as such rather than half-restored
--------------------------------------------------------------
A change recorded as ``truncated`` (over the per-file cap), one whose
pre-image was dropped at the session-entry cap, and one that is already
``undone``. ``docs/DURABLE_SESSIONS.md`` carries the full list for the
person.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

from . import change_journal as _cj
from . import session_store as _ss
from . import step_journal as _sj

#: The suffix of a whole-turn checkpoint (``T3.end``).
END = "end"

#: Journal rows that record an ACT rather than a file. A ``rewind`` row names
#: the checkpoint it went back to in ``path``, so placing it on a step or
#: treating it as a file to restore would invent a file that never existed --
#: measured: rewinding to ``T3.end`` after a rewind to ``T2.S1`` reported
#: "CONFLICT: T2.S1 -- deleted", because the marker had been read as a path.
_ACT_TOOLS = frozenset({"rewind"})


def _file_changes(records: list[dict]) -> list[dict]:
    """The journal rows that describe a FILE (not an act that names one)."""
    return [r for r in records
            if str(r.get("tool") or "") not in _ACT_TOOLS]


@dataclass
class Checkpoint:
    """One numbered point a session can be rewound to."""

    id: str
    turn: int
    #: The step number, or ``None`` for ``T<turn>.end``.
    step: Optional[int]
    #: Change-journal seqs this checkpoint UNDOES (everything after it).
    seqs: list[int] = field(default_factory=list)
    #: The paths those records belong to.
    paths: list[str] = field(default_factory=list)
    #: Change-journal seqs this checkpoint KEEPS (what it made, and earlier).
    keeps: list[int] = field(default_factory=list)
    #: Engine-message index one past the last row this checkpoint keeps.
    keep_upto: int = 0

    @property
    def restores_files(self) -> bool:
        return bool(self.seqs)


@dataclass
class Plan:
    """What a rewind would do, measured before anything is touched."""

    checkpoint: Checkpoint
    #: Records to undo, newest first.
    restore: list[dict] = field(default_factory=list)
    #: Records the revert will refuse: over the cap, dropped, or already undone.
    uncaptured: list[dict] = field(default_factory=list)
    #: Files someone else changed after the agent last wrote them.
    conflicts: list[dict] = field(default_factory=list)
    keep_upto: int = 0
    messages_before: int = 0
    messages_after: int = 0

    @property
    def ok(self) -> bool:
        return not self.conflicts


def parse_target(text: str) -> tuple[int, Optional[int]]:
    """``"T2.S1"`` -> ``(2, 1)``; ``"T3.end"`` -> ``(3, None)``.

    Raises ValueError with the accepted forms: a mistyped target that silently
    rewound somewhere else is the failure that loses work.
    """
    raw = str(text or "").strip()
    if not raw or raw[0] not in ("T", "t"):
        raise ValueError(f"not a checkpoint id: {raw!r} (use T2.S1 or T3.end)")
    turn_text, _, rest = raw[1:].partition(".")
    if not turn_text.isdigit() or not rest:
        raise ValueError(f"not a checkpoint id: {raw!r} (use T2.S1 or T3.end)")
    turn = int(turn_text)
    if rest.lower() == END:
        return turn, None
    if rest[0] not in ("S", "s") or not rest[1:].isdigit():
        raise ValueError(f"not a checkpoint id: {raw!r} (use T2.S1 or T3.end)")
    step = int(rest[1:])
    if step < 1:
        raise ValueError(f"step numbers start at 1: {raw!r}")
    return turn, step


def format_target(turn: int, step: Optional[int]) -> str:
    """The id text for a (turn, step) pair."""
    return f"T{int(turn)}.{END if step is None else f'S{int(step)}'}"


# ---------------------------------------------------------------------------
# Reading the stores
# ---------------------------------------------------------------------------


def _starts(session_id: str, *, root: "str | Path | None" = None) -> list[dict]:
    """The step journal's START records, ordered by (turn, step).

    Only a start carries the tool and the turn; a finish closes one. The
    order here IS the call order, which is what places a change on a step.
    """
    records, _notes = _sj.read_steps(session_id, root=root)
    starts = [r for r in records if r.get("kind") == "start"]
    starts.sort(key=lambda r: (int(r.get("turn") or 0),
                               int(r.get("step") or 0)))
    return starts


def _turns_of_index(engine: list[dict]) -> dict[int, int]:
    """Engine-message index -> the turn it belongs to (0 for a stray row).

    A turn begins at a ``user`` row; everything up to the next one is its own.
    """
    out: dict[int, int] = {}
    turn = 0
    for i, msg in enumerate(engine):
        if msg.get("role") == "user":
            turn += 1
        out[i] = turn
    return out


def _call_rows(engine: list[dict], turn: int,
               turns_of: dict[int, int]) -> list[int]:
    """Engine indices of the assistant rows carrying tool_calls, in order.

    The Nth is step N+1 of that turn: ``step_journal._next_step_in`` numbers
    a step as "1 + the highest step already recorded in the turn".
    """
    return [i for i, msg in enumerate(engine)
            if turns_of.get(i) == turn
            and msg.get("role") == "assistant"
            and msg.get("tool_calls")]


def _keep_upto(engine: list[dict], turn: int, step: Optional[int],
               turns_of: dict[int, int]) -> int:
    """One past the last engine row a checkpoint keeps.

    The checkpoint's OWN rows are kept -- a rewind *to* a point leaves that
    point in place. ``step=None`` keeps the whole turn, including the
    assistant row that answers it.
    """
    rows = _call_rows(engine, turn, turns_of)
    if step is None:
        last = 0
        for i, t in turns_of.items():
            if 0 < t <= turn:
                last = max(last, i + 1)
        return last
    if not rows:
        return _keep_upto(engine, turn, None, turns_of)
    idx = min(max(step, 1), len(rows)) - 1
    start = rows[idx]
    # Keep this call and the tool rows answering it; stop at the next call in
    # the turn, or at the turn's closing answer.
    for i in range(start + 1, len(engine)):
        if turns_of.get(i) != turn:
            return i
        msg = engine[i]
        if msg.get("role") == "assistant" and (
                msg.get("tool_calls") or not msg.get("tool_calls")):
            return i
    return len(engine)


# ---------------------------------------------------------------------------
# The join
# ---------------------------------------------------------------------------


def _path_of(rec: dict) -> str:
    return str(rec.get("path") or "")


def _matches(rec: dict, start: dict) -> bool:
    """Whether a change record names the call a journal start describes.

    The start keeps a redacted ``args_digest`` (``path='a.txt' content=...``),
    not the arguments, so the match is the tool plus the file name as it
    appears in that head. Both halves are needed: one turn writing two files
    with the same tool would otherwise match both records to one step.
    """
    if str(rec.get("tool") or "") != str(start.get("tool") or ""):
        return False
    name = Path(_path_of(rec)).name
    return bool(name) and f"path={name!r}" in str(start.get("args_digest") or "")


def _place(changes: list[dict], starts: list[dict]) -> list[tuple[dict, Optional[int]]]:
    """Glue every change to the index of the step that made it.

    Rule 1: the step whose call used the same tool on the same path, searched
    from the last placed step so a second write of a file lands on the second
    step. Rule 2: a change no call names -- ``bash`` journals the files it
    changed under its own name -- goes to the next step that could have made
    it. ``None`` means the join could not place it, which the rewind reports
    rather than guessing.
    """
    placed: list[tuple[dict, Optional[int]]] = []
    used = 0
    for rec in changes:
        match: Optional[int] = None
        for i in range(used, len(starts)):
            if _matches(rec, starts[i]):
                match = i
                break
        if match is None:
            for i in range(used, len(starts)):
                if str(starts[i].get("tool") or "") in ("bash", "apply_patch"):
                    match = i
                    break
        if match is not None:
            used = min(match + 1, len(starts))
        placed.append((rec, match))
    return placed


# ---------------------------------------------------------------------------
# Public: the index
# ---------------------------------------------------------------------------


def checkpoints(session_id: str, *,
                root: "str | Path | None" = None) -> list[Checkpoint]:
    """Every numbered checkpoint of a session, oldest first.

    ``T1.S1, T1.S2, ..., T1.end, T2.S1, ...``. A session with neither a saved
    record nor a journal has none -- an empty list, not an error.
    """
    saved = _ss.load_session(session_id) or {}
    engine, _chat = _full_messages(saved)
    turns_of = _turns_of_index(engine)

    starts = _starts(session_id, root=root)
    changes = _file_changes(_cj.list_changes(session_id))
    placed = _place(changes, starts)

    # What a checkpoint supersedes: every change whose step is AFTER it. A
    # change the join could not place counts as after every step -- a rewind
    # that left it standing would half-restore the tree, so it is undone by
    # the first checkpoint that can undo anything at all.
    ordered = [(rec, idx) for rec, idx in placed]
    seq_at: list[int] = [int(rec.get("seq") or 0) for rec, _ in ordered]

    turns = {int(s.get("turn") or 0) for s in starts if int(s.get("turn") or 0) > 0}
    turns.update(t for t in turns_of.values() if t > 0)

    out: list[Checkpoint] = []
    for turn in sorted(turns):
        for i, start in enumerate(starts):
            if int(start.get("turn") or 0) != turn:
                continue
            step = int(start.get("step") or 0)
            undo = [seq for (rec, idx), seq in zip(ordered, seq_at)
                    if idx is None or idx > i]
            keeps = [seq for (rec, idx), seq in zip(ordered, seq_at)
                     if idx is not None and idx <= i]
            out.append(Checkpoint(
                id=format_target(turn, step), turn=turn, step=step,
                seqs=sorted(set(undo)),
                paths=sorted({_path_of(rec) for (rec, idx) in ordered
                              if idx is None or idx > i}),
                keeps=sorted(set(keeps)),
                keep_upto=_keep_upto(engine, turn, step, turns_of),
            ))
        # The end of a turn supersedes everything after its LAST step.
        last_idx = max((i for i, s in enumerate(starts)
                        if int(s.get("turn") or 0) == turn), default=-1)
        undo = [seq for (rec, idx), seq in zip(ordered, seq_at)
                if idx is None or idx > last_idx]
        keeps = [seq for (rec, idx), seq in zip(ordered, seq_at)
                 if idx is not None and idx <= last_idx]
        out.append(Checkpoint(
            id=format_target(turn, None), turn=turn, step=None,
            seqs=sorted(set(undo)),
            paths=sorted({_path_of(rec) for (rec, idx) in ordered
                          if idx is None or idx > last_idx}),
            keeps=sorted(set(keeps)),
            keep_upto=_keep_upto(engine, turn, None, turns_of),
        ))
    return out


def find(session_id: str, target: str, *,
         root: "str | Path | None" = None) -> Checkpoint:
    """The checkpoint ``target`` names, or ValueError listing the ones there."""
    turn, step = parse_target(target)
    existing = checkpoints(session_id, root=root)
    for cp in existing:
        if cp.turn == turn and cp.step == step:
            return cp
    known = ", ".join(c.id for c in existing) or "(none)"
    raise ValueError(f"no checkpoint {format_target(turn, step)} in this "
                     f"session; it has: {known}")


# ---------------------------------------------------------------------------
# Public: measure, then rewind
# ---------------------------------------------------------------------------


def _current_hash(path: Path) -> Optional[str]:
    """The file's sha256 now, or None when it is gone or unreadable."""
    return _cj.sha256_file_bytes(path)


def _newest_by_path(journal: list[dict]) -> dict[str, dict]:
    """path -> the newest record the journal holds for it.

    "Newest" is what the file is supposed to hold now, and the baseline a
    person's own edit is detected against.
    """
    out: dict[str, dict] = {}
    for rec in journal:
        key = _path_of(rec)
        prev = out.get(key)
        if prev is None or int(rec.get("seq") or 0) > int(prev.get("seq") or 0):
            out[key] = rec
    return out


def _workspace_of(session_id: str,
                  workspace: "str | Path | None") -> Optional[Path]:
    """The directory a restore is confined to: the caller's, else the one the
    saved session record pins. None when neither exists."""
    if workspace:
        return Path(workspace)
    try:
        recorded = (_ss.load_session(session_id) or {}).get("workspace") or ""
    except Exception:
        recorded = ""
    return Path(str(recorded)) if recorded else None


def plan(session_id: str, target: str, *,
         root: "str | Path | None" = None,
         workspace: "str | Path | None" = None,
         files_only: bool = False,
         conversation_only: bool = False) -> Plan:
    """Measure the rewind before performing it, so ``--dry-run`` cannot differ."""
    cp = find(session_id, target, root=root)
    saved = _ss.load_session(session_id) or {}
    engine, _chat = _full_messages(saved)

    out = Plan(checkpoint=cp,
               keep_upto=0 if files_only else cp.keep_upto,
               messages_before=len(engine),
               messages_after=len(engine) if files_only else cp.keep_upto)
    if conversation_only:
        return out

    journal = _file_changes(_cj.list_changes(session_id))
    wanted = set(cp.seqs)
    records = [r for r in journal if int(r.get("seq") or 0) in wanted]
    workspace = _workspace_of(session_id, workspace)

    for rec in records:
        if rec.get("truncated") or rec.get("dropped") or rec.get("undone"):
            out.uncaptured.append(rec)

    newest = _newest_by_path(journal)
    for rec in records:
        if rec in out.uncaptured:
            continue
        key = _path_of(rec)
        path = Path(key)
        # A journal record is data on disk and can be tampered with: its
        # path is only acted on when it resolves (``..`` and symlinks
        # followed) inside the session's workspace. Anything else refuses
        # the whole rewind, so nothing is half-restored.
        if workspace is None:
            out.conflicts.append({
                "path": key,
                "reason": "the session records no workspace to confine "
                          "the restore to",
            })
            continue
        try:
            inside = path.resolve().is_relative_to(Path(workspace).resolve())
        except (OSError, RuntimeError):
            inside = False
        if not inside:
            out.conflicts.append({
                "path": key,
                "reason": "outside the session workspace",
            })
            continue
        # Baseline: the newest post-image the journal holds for the path. A
        # later AGENT edit is what this rewind undoes, so only a difference
        # from the newest record is somebody else's change.
        expected = str(newest.get(key, {}).get("post_hash") or "")
        if not expected:
            expected = str(rec.get("post_hash") or "")
        now = _current_hash(path)
        if now is None:
            out.conflicts.append({
                "path": key,
                "reason": "deleted after the agent last wrote it",
            })
        elif now != expected:
            out.conflicts.append({
                "path": key,
                "reason": "edited after the agent last wrote it",
            })

    out.restore = sorted(records, key=lambda r: -int(r.get("seq") or 0))
    return out


def rewind(session_id: str, target: str, *,
           root: "str | Path | None" = None,
           workspace: "str | Path | None" = None,
           files_only: bool = False,
           conversation_only: bool = False,
           dry_run: bool = False) -> dict:
    """Put the session back to ``target``: its files and its conversation.

    Returns ``{"checkpoint", "dry_run", "files", "conversation", "conflicts",
    "uncaptured", "ok"}`` -- the same shape with and without ``dry_run``, so a
    dry run is the preview of the real call and not a second opinion.

    Refuses (``ok: False``, nothing touched) when a file was changed by
    somebody other than the agent: a partial restore that reports success is
    the failure this exists to prevent.
    """
    measured = plan(session_id, target, root=root, workspace=workspace,
                    files_only=files_only, conversation_only=conversation_only)
    cp = measured.checkpoint
    result: dict[str, Any] = {
        "checkpoint": cp.id,
        "dry_run": bool(dry_run),
        "files": {"restored": [], "skipped": [], "refused": []},
        "conversation": {"before": measured.messages_before,
                         "after": measured.messages_after,
                         "cut": not files_only},
        "conflicts": list(measured.conflicts),
        "uncaptured": [{"path": _path_of(r), "reason": _why(r)}
                       for r in measured.uncaptured],
        "ok": measured.ok,
    }
    if dry_run:
        # The preview is the plan the real call acts on: the files it would
        # restore, newest change first, deduplicated by path.
        result["files"]["restored"] = list(dict.fromkeys(
            _path_of(r) for r in measured.restore))
    if not measured.ok or dry_run:
        return result

    if not conversation_only and cp.seqs:
        reverted = _cj.revert(session_id, scope="turn",
                              turn_seqs=list(cp.seqs),
                              workspace=_workspace_of(session_id, workspace))
        result["files"]["restored"] = reverted.get("reverted") or []
        result["files"]["skipped"] = reverted.get("skipped") or []
        result["files"]["refused"] = reverted.get("conflicts") or []

    if not files_only:
        _truncate(session_id, cp)

    _journal(session_id, cp, result)
    return result


def _why(rec: dict) -> str:
    if rec.get("undone"):
        return "already undone"
    if rec.get("dropped"):
        return "pre-image dropped at the session cap"
    if rec.get("truncated"):
        return str(rec.get("reason") or "pre-image over the size cap")
    return "no pre-image held"


def _full_messages(saved: dict) -> tuple[list[dict], list[dict]]:
    """The session's messages INCLUDING what an earlier rewind cut away.

    A rewind truncates the conversation, and a truncation that threw the rows
    away would make the second rewind -- the one to a later checkpoint, which
    is how a rewind is undone -- unable to bring them back. So the cut rows
    are kept in the session record itself under ``rewind_dropped_*``; the
    "current" view is what the person resumes from, and this is the whole
    history a checkpoint is measured against.
    """
    engine = list(saved.get("engine_messages") or [])
    chat = list(saved.get("chat_messages") or [])
    return (engine + list(saved.get("rewind_dropped_engine") or []),
            chat + list(saved.get("rewind_dropped_chat") or []))


def _truncate(session_id: str, cp: Checkpoint) -> None:
    """Drop the saved messages after ``cp``, keeping every other field.

    A rewind of the conversation is not a fresh start: losing the evidence,
    the memory or the workspace pin would make the resumed session a different
    one. The chat rows are cut by the number of turn-closing answers dropped,
    because ``chat_messages`` holds one of those per completed turn.

    The dropped rows are NOT discarded: they move to ``rewind_dropped_*`` in
    the same record, so a rewind to a later checkpoint can put them back.
    """
    saved = _ss.load_session(session_id)
    if not saved:
        return
    engine_full, chat_full = _full_messages(saved)
    keep = max(0, min(int(cp.keep_upto), len(engine_full)))
    # Rewinding FORWARD to a later checkpoint puts back what an earlier rewind
    # cut away; that is what makes a second rewind undo the first.
    saved["engine_messages"] = engine_full[:keep]
    saved["rewind_dropped_engine"] = engine_full[keep:]

    closed = sum(1 for m in engine_full[keep:]
                 if m.get("role") == "assistant" and not m.get("tool_calls"))
    answers = [i for i, m in enumerate(chat_full) if m.get("role") == "assistant"]
    stay = max(0, len(answers) - closed)
    cut_at = answers[stay] if stay < len(answers) else len(chat_full)
    saved["chat_messages"] = chat_full[:cut_at]
    saved["rewind_dropped_chat"] = chat_full[cut_at:]
    kwargs = {k: v for k, v in saved.items()
              if k not in ("session_id", "schema_version")}
    _ss.save_session(session_id, **kwargs)


def _journal(session_id: str, cp: Checkpoint, result: dict) -> None:
    """Write the rewind into the change journal, so it reads back and undoes.

    ``change_journal.revert`` already journals every file it puts back
    (``tool="undo"``). This row records WHICH checkpoint was asked for, so the
    reason survives the process and a later rewind starts from a known point.
    """
    try:
        _cj._write_record(
            session_id, _cj._session_dir(session_id), Path(cp.id),
            tool="rewind", pre_bytes=b"", post_hash="", created=False,
            extra={"rewind_to": cp.id,
                   "rewind_seq": list(cp.seqs),
                   "rewind_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
                   "rewind_restored": list(result["files"]["restored"]),
                   "rewind_conversation_after": int(result["conversation"]["after"])},
        )
    except Exception:
        # The restore already happened and is reported; a journal that cannot
        # record it must not turn a correct rewind into a failure.
        pass
