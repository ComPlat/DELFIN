"""Schedule and cron-style recurring agent invocations.

Two kinds of entries:

  - ``once`` — fires after ``delay_seconds`` and self-deletes.
    Persistent scheduling primitive — ScheduleWakeup.
  - ``interval`` — fires every ``every_seconds`` until removed.
    The minimal cron substitute (full cron expression parsing is
    overkill for the in-dashboard use cases).

Persistence lives at ``~/.delfin/cron.json`` so entries survive
restart. The Scheduler runs a background thread that polls every
30 s and fires due entries via a user-supplied ``fire_callback``;
the callback is set by the dashboard once it knows how to dispatch
into the agent loop. Without a callback, due entries are still
recorded as overdue but not executed — they fire as soon as a
callback is bound. Headless execution without any dashboard is
provided by :mod:`delfin.agent.scheduler_daemon`, which passes its
own fire callback straight into :meth:`Scheduler.tick`.

Failures are isolated: a buggy callback never crashes the
scheduler thread. Consecutive callback failures are counted per
entry; after ``_MAX_CONSECUTIVE_FAILURES`` the entry is disabled
(persisted, with a reason) instead of retrying forever.

Every route to a disabled entry goes through ``Scheduler._disable``,
which emits an attention event as well as persisting the reason: a
schedule that stops without saying so cannot be told apart from one
that is simply not due yet. ``Scheduler.enable`` is the way back from
such a disable, reachable as ``delfin-agent scheduler enable <id>``; it
refuses an entry the emergency stop disabled, and one whose workspace
is gone.

The save is atomic and merges with what is on disk, so a second
writer's entries are neither torn nor lost; a file that cannot be read
at all is moved aside under a dated name rather than written over, and
is left untouched where this process has nothing to put in its place.
"""

from __future__ import annotations

import datetime as _dt
import json
import os
import threading
import time
import uuid
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path
from typing import Callable, Optional

from delfin.agent.state_file import write_json_atomic


_DEFAULT_PATH = Path.home() / ".delfin" / "cron.json"
_POLL_S = 30.0
_MAX_CONSECUTIVE_FAILURES = 3
# How late a ONE-SHOT wake-up may still be honoured. A one-shot is a
# statement about a moment ("in two hours, check the calculation"); firing
# it days later, on a machine whose state has moved on, is not a late
# version of that request. Observed live: starting the daemon fired an
# entry that had been due for 85 minutes, against a /tmp workspace left
# by a test, and spent a real agent turn on it. Wide enough that a closed
# laptop or a rebooted node still gets its wake-up. Recurring entries are
# deliberately exempt — firing late IS the schedule.
_STALE_ONCE_GRACE_S = 4 * 3600

# How the emergency stop (stop_all._disable_schedules) opens the reason it
# records on every entry it disables. Defined here and imported there, so
# the string that is WRITTEN and the string that is READ cannot drift
# apart: a reworded reason in stop_all would otherwise leave `enable`
# silently undoing an emergency stop. Rejected alternative: matching on a
# separate boolean field on the entry -- a field a build that predates it
# drops on read, and a dropped field reads as "not an emergency stop",
# which is the wrong way for this check to fail.
EMERGENCY_DISABLE_PREFIX = "emergency stop"


def disabled_by_emergency_stop(reason: str) -> bool:
    """Whether ``reason`` is an emergency stop's, not an ordinary disable.

    Input: a ``ScheduleEntry.disabled_reason``. Output: True only for the
    reason ``stop_all`` writes. An empty reason is False -- an entry whose
    reason was lost is repairable, and refusing every unlabelled entry
    would leave exactly the entries a person most needs to repair with no
    route but the file.
    """
    return (reason or "").strip().lower().startswith(
        EMERGENCY_DISABLE_PREFIX)


class DisableEntry(Exception):
    """Raised by a fire callback to disable the entry immediately.

    ``tick`` persists the ``disabled`` flag + reason instead of counting
    the raise as an ordinary (retryable) failure. Used by the headless
    daemon, e.g. when an entry's workspace no longer exists.
    """

    def __init__(self, reason: str = ""):
        super().__init__(reason)
        self.reason = reason


@dataclass
class ScheduleEntry:
    id: str
    kind: str                       # "once" | "interval"
    prompt: str
    reason: str = ""
    delay_seconds: int = 0          # used by "once"
    every_seconds: int = 0          # used by "interval"
    created_at: float = field(default_factory=time.time)
    next_fire_at: float = 0.0
    last_fired_at: float = 0.0
    fire_count: int = 0
    # Headless-execution metadata (scheduler_daemon):
    workspace: str = ""             # directory the prompt runs in headlessly
    budget_usd: float = 0.0         # optional per-run cost cap (0 = default)
    fail_count: int = 0             # consecutive fire failures
    disabled: bool = False          # never fired while set (persisted)
    disabled_reason: str = ""

    def is_due(self, now: float | None = None) -> bool:
        return (now or time.time()) >= self.next_fire_at

    def is_stale(self, now: float | None = None) -> bool:
        """Whether this entry is too late to be worth firing.

        Only one-shots can go stale. A recurring entry firing late is the
        schedule catching up, which is what it is for; a one-shot names a
        moment, and the moment is gone.
        """
        if self.kind != "once":
            return False
        return ((now or time.time()) - self.next_fire_at) > _STALE_ONCE_GRACE_S

    def reschedule(self, fired_at: float | None = None) -> bool:
        """Update next_fire_at after a fire. Return True if still active."""
        fired_at = fired_at or time.time()
        self.last_fired_at = fired_at
        self.fire_count += 1
        if self.kind == "once":
            return False
        if self.kind == "interval" and self.every_seconds > 0:
            self.next_fire_at = fired_at + self.every_seconds
            return True
        return False


# The keys an entry may carry. A file written by a newer build can hold more,
# and a reader that passed them all to ScheduleEntry dropped such an entry --
# and then, taking the missing entry for a deletion, removed it on its next
# save.
_ENTRY_FIELDS = frozenset(f.name for f in fields(ScheduleEntry))


class Scheduler:
    def __init__(self, path: Path | None = None):
        self.path = path or _DEFAULT_PATH
        self._entries: dict[str, ScheduleEntry] = {}
        self._removed: set[str] = set()
        # The ``disabled`` flag of every entry as this process last read it
        # from, or wrote it to, the file. A difference from what is on disk
        # now was written by another process and is adopted; no difference
        # means the in-memory state is the newer one (a disable decided here
        # and not yet saved, or an enable just set before saving it).
        self._disk_disabled: dict[str, bool] = {}
        self._lock = threading.RLock()
        self._fire_callback: Optional[Callable[[ScheduleEntry], None]] = None
        # One per open dashboard session: (key, callback, owns), where
        # owns(session_id) says whether a wake-up belongs to that session.
        self._listeners: list[tuple[object, Callable[[ScheduleEntry], None],
                                    Callable[[str], bool]]] = []
        self._thread: Optional[threading.Thread] = None
        self._stop = threading.Event()
        # What the last _save() had to say about the file itself (a
        # quarantine, or a refused write). Empty in the ordinary case;
        # read with take_store_note() by whoever asked for the write.
        self._store_note: str = ""
        self._load()

    # --- persistence ------------------------------------------------------

    def _read_file_or_none(self) -> dict[str, ScheduleEntry] | None:
        """Parsed entries, or None when the file could not be read at all.

        The difference matters for exactly one caller: dropping entries the
        file no longer lists. An unreadable or missing file is not an empty
        schedule, and treating it as one would delete every entry the user
        has on the first transient read error.
        """
        try:
            data = json.loads(self.path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            return None
        out: dict[str, ScheduleEntry] = {}
        for raw in data.get("entries", []):
            try:
                ent = ScheduleEntry(**{k: v for k, v in raw.items()
                                       if k in _ENTRY_FIELDS})
                out[ent.id] = ent
            except (TypeError, ValueError):
                continue
        return out

    def _read_file(self) -> dict[str, ScheduleEntry]:
        out = self._read_file_or_none()
        return {} if out is None else out

    def _absorb_external_changes(self) -> None:
        """Take in what another process did to this schedule.

        Callers hold ``self._lock``.

        The reload was ``add what I have never seen`` and nothing else,
        which covers a schedule somebody CREATED elsewhere and no other
        edit. Measured on the shipped code with a live scheduler and a
        second one standing in for the CLI:

            disabled elsewhere -> True on disk, still False in the running
                                  one, and it goes on firing
            deleted elsewhere  -> gone from disk, still here, and written
                                  straight BACK by the next _save()

        So both of the things a user reaches for to stop a scheduled agent
        run did not stop it -- and these runs spend money unattended.

        A deletion is honoured and recorded in ``_removed``, or the next
        merge-on-write would resurrect it. A disable made elsewhere is
        adopted -- and so is an enable: ``scheduler enable`` is a user's
        act, and a running scheduler that absorbed the disable used to
        write its stale ``disabled = True`` straight back over the enable
        on its next save, silently undoing the documented repair route.

        Which side changed is known from ``_disk_disabled``: the flag as
        this process last read or wrote it. A local disable not yet saved
        leaves the disk value equal to the recorded one and so is kept;
        only a disk value that MOVED since this process last saw it is
        taken, in whichever direction it moved.

        Locally-owned firing state -- last_fired_at, fire_count,
        next_fire_at -- is never overwritten from the file, which is why
        the record is not simply replaced wholesale: the process that fires
        an entry is the one that knows when it last fired.
        """
        on_disk = self._read_file_or_none()
        if on_disk is None:
            return                      # unreadable: absorb nothing
        for key, ent in on_disk.items():
            if key in self._removed:
                continue
            if key not in self._entries:
                self._entries[key] = ent
                self._disk_disabled[key] = bool(ent.disabled)
        self._adopt_disabled_from_disk(on_disk)
        for key in [k for k in self._entries
                    if k not in on_disk and k not in self._removed]:
            self._entries.pop(key, None)
            self._removed.add(key)
            self._disk_disabled.pop(key, None)

    def _adopt_disabled_from_disk(
            self, on_disk: dict[str, ScheduleEntry]) -> None:
        """Take another process's ``disabled`` change for held entries.

        ``self._disk_disabled`` is the flag as this process last saw it on
        disk, so a different value in ``on_disk`` was written by another
        process and is adopted -- a disable or an explicit enable alike.
        Without the recorded baseline a local disable not yet saved and an
        external enable look identical. Where no baseline exists (an entry
        adopted before the field), the old one-way rule stands: adopt a
        disable, never undo one.
        """
        for key, ent in on_disk.items():
            if key in self._removed:
                continue
            mine = self._entries.get(key)
            if mine is None:
                continue
            known = self._disk_disabled.get(key)
            if known is None:
                if ent.disabled and not mine.disabled:
                    mine.disabled = True
                    mine.disabled_reason = (ent.disabled_reason
                                            or mine.disabled_reason)
            elif ent.disabled != known:
                mine.disabled = bool(ent.disabled)
                if ent.disabled:
                    mine.disabled_reason = (ent.disabled_reason
                                            or mine.disabled_reason)
                else:
                    mine.disabled_reason = ""
                    mine.fail_count = 0
            self._disk_disabled[key] = bool(ent.disabled)

    def _load(self) -> None:
        loaded = self._read_file()
        self._entries.update(loaded)
        self._disk_disabled = {k: bool(e.disabled)
                               for k, e in loaded.items()}

    def _quarantine_unreadable(self) -> Path | None:
        """Move an unreadable ``cron.json`` aside and return where it went.

        Input: nothing (``self.path``). Output: the new path, or None when
        there was nothing to move or the move failed.

        A rename, so the bytes are never rewritten: whatever is still
        legible in the file -- the prompts and workspaces of the entries it
        held -- stays available to a person, and the file's mode travels
        with it.

        The name carries the date because a second corruption must not
        overwrite the evidence of the first, and the name is RESERVED with
        O_EXCL before the rename: ``os.replace`` overwrites its destination
        without a word, so two corruptions inside the same second would
        otherwise leave only the later rescue. Rejected alternative: a
        single ``cron.json.bak`` slot, which is exactly that loss by
        design.
        """
        if not self.path.exists():
            return None
        stamp = _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
        for n in range(100):
            suffix = f".unreadable-{stamp}" + (f"-{n}" if n else "")
            aside = self.path.with_name(self.path.name + suffix)
            try:
                fd = os.open(aside, os.O_WRONLY | os.O_CREAT | os.O_EXCL,
                             0o600)
            except FileExistsError:
                continue
            except OSError:
                return None
            os.close(fd)
            try:
                os.replace(self.path, aside)
            except OSError:
                try:
                    aside.unlink()
                except OSError:
                    pass
                return None
            return aside
        return None

    def store_problem(self) -> str:
        """Why the schedule file cannot be read, "" when it can.

        Input: nothing. Output: a sentence for a person. Exists so a
        reader (the CLI's ``scheduler status``) can say "the file is
        damaged" instead of "there are no entries": the two lead a person
        to opposite actions, so they are not the same answer.
        """
        if not self.path.exists():
            return ""
        if self._read_file_or_none() is not None:
            return ""
        return (f"{self.path} exists but cannot be read as a schedule. "
                "No entry in it is running. It is left untouched; the next "
                "write moves it aside and names where it went.")

    def take_store_note(self) -> str:
        """What the last write had to say about the file, then forget it.

        Input: nothing. Output: a sentence for a person, "" in the
        ordinary case. Reported rather than raised, because every caller
        of ``_save`` is in the middle of an operation that has otherwise
        succeeded and must not be rolled back by news about the file.
        """
        note, self._store_note = self._store_note, ""
        return note

    def _save(self) -> str:
        """Persist atomically, and merge rather than overwrite.

        Returns the note a person should see about the file itself ("" in
        the ordinary case); also kept for ``take_store_note``.

        Two problems, one write. A plain ``write_text`` is not atomic: this
        was the one state file in the agent that a reader could catch
        half-written or empty, which for a schedule means entries simply
        gone. And an in-process Scheduler loads once and never reloads, so
        its save flattened whatever another process (the headless daemon,
        the CLI, a second dashboard) had created in the meantime —
        scheduling into a file that another writer would silently revert.

        Merging on write keeps entries this instance never knew about,
        while entries it deliberately removed stay removed.

        A third problem, same write. The merge read through ``_read_file``,
        which answers ``{}`` for a file that cannot be read at all --
        the very distinction ``_read_file_or_none`` exists to make. One
        ``add()`` from a fresh process therefore REPLACED a corrupt
        cron.json with the single entry just created, and every other
        entry was gone with no copy anywhere. An unreadable file is now
        moved aside first (see ``_quarantine_unreadable``), and where this
        process holds nothing to write in its place the file is not
        touched at all: writing an empty schedule over it, or moving it
        aside and leaving nothing, both end with no schedule.
        """
        self._store_note = ""
        try:
            merged = self._read_file_or_none()
            if merged is None and not self.path.exists():
                # Absent is an empty schedule for a WRITE -- the first
                # save of a new file lands here. (_read_file_or_none
                # answers None for absent as well, because its other
                # caller, _absorb_external_changes, must not read a file
                # that is briefly gone as "every entry was deleted".)
                merged = {}
            if merged is None:
                if not self._entries:
                    self._store_note = (
                        f"{self.path} could not be read and was NOT "
                        "changed: this process holds no entries, so "
                        "writing would leave an empty schedule. Move the "
                        "file aside and schedule again.")
                    return self._store_note
                aside = self._quarantine_unreadable()
                if aside is None:
                    self._store_note = (
                        f"{self.path} could not be read and could not be "
                        "moved aside, so it was NOT changed. The entries "
                        "of this process are not persisted.")
                    return self._store_note
                self._store_note = (
                    f"{self.path} could not be read and was moved to "
                    f"{aside.name}. The {len(self._entries)} "
                    f"{'entry' if len(self._entries) == 1 else 'entries'} "
                    "this process holds were written; any other entry is "
                    "in that file only. Schedule those again, then delete "
                    "it.")
                merged = {}
            # Take any disabled change another process made since this one
            # last read the file, in either direction, before merging --
            # a schedule created here must not write a stale flag back over
            # a disable (or an enable) made elsewhere.
            self._adopt_disabled_from_disk(merged)
            merged.update(self._entries)
            for entry_id in self._removed:
                merged.pop(entry_id, None)
            self._write_json(self.path,
                             {"entries": [asdict(e) for e in merged.values()]})
            self._disk_disabled = {k: bool(e.disabled)
                                   for k, e in merged.items()}
            owners = self._read_owners()
            if any(entry_id not in merged for entry_id in owners):
                self._write_json(self._owners_path(), {
                    k: v for k, v in owners.items() if k in merged})
        except OSError as exc:
            self._store_note = (
                f"{self.path} could not be written ({type(exc).__name__}): "
                f"{exc}")
        return self._store_note

    @staticmethod
    def _write_json(path: Path, payload: dict) -> None:
        """Atomic JSON write: a reader never sees a half-written file."""
        write_json_atomic(path, payload, ensure_ascii=True, indent=2)

    # --- which session a wake-up belongs to ------------------------------
    # Kept beside cron.json, not in it: a build from before this field
    # passes every key of an entry to ScheduleEntry, so an unknown one made
    # it drop the entry and then delete it as removed elsewhere. The home
    # directory is shared by every login node, and not all of them run the
    # same build.

    def _owners_path(self) -> Path:
        return self.path.with_name(f"{self.path.stem}_owners.json")

    def _read_owners(self) -> dict[str, str]:
        try:
            data = json.loads(self._owners_path().read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            return {}
        return ({str(k): str(v) for k, v in data.items()}
                if isinstance(data, dict) else {})

    def owner_of(self, entry_id: str) -> str:
        """The session that scheduled ``entry_id``; "" when none did."""
        return self._read_owners().get(str(entry_id), "")

    def _set_owner(self, entry_id: str, session_id: str) -> None:
        try:
            owners = self._read_owners()
            owners[str(entry_id)] = str(session_id)
            self._write_json(self._owners_path(), owners)
        except OSError:
            pass

    def add_fire_listener(
        self, key: object, callback: Callable[[ScheduleEntry], None],
        owns: Callable[[str], bool],
    ) -> None:
        """Fire this session's wake-ups into ``callback``.

        Several dashboard sessions run in one process; a single callback
        sent every wake-up to whichever session was built last. A wake-up
        goes to the session that ``owns`` its owner; one without an owner is
        no session's. Adding with a key that is already there replaces that
        listener.
        """
        with self._lock:
            self._listeners = [row for row in self._listeners if row[0] != key]
            self._listeners.append((key, callback, owns))

    def remove_fire_listener(self, key: object) -> None:
        with self._lock:
            self._listeners = [row for row in self._listeners if row[0] != key]

    def _callback_for(self, ent: ScheduleEntry
                      ) -> Optional[Callable[[ScheduleEntry], None]]:
        if not self._listeners:
            return self._fire_callback
        owner = self.owner_of(ent.id)
        if not owner:
            # Scheduled before wake-ups had an owner, or from the command
            # line: no session's, so a new conversation is not woken by it.
            return self._fire_callback
        for _key, callback, owns in reversed(self._listeners):
            try:
                if owns(owner):
                    return callback
            except Exception:
                continue
        # Its session is not open here: it stays due until it is.
        return None

    # --- disable notification (the single choke point) --------------------

    def _disable(self, ent: ScheduleEntry, reason: str) -> None:
        """Disable an entry AND say so where a user will see it.

        Every route to a disabled entry goes through here. The workspace
        gate used to raise outside the block that emitted attention, so the
        one case most worth telling about — a moved or deleted workspace
        killing the schedule outright — was also the only silent one, while
        an ordinary run failure did notify. A schedule that stops without
        saying so is indistinguishable from one that is simply not due yet.
        """
        ent.disabled = True
        ent.disabled_reason = reason
        try:
            from .attention import emit_attention
            emit_attention(
                "run_failed",
                title=f"Schedule {ent.id} disabled",
                detail=f"{ent.reason or ent.prompt[:120]} — {reason}"[:400],
                workspace=str(ent.workspace or ""),
            )
        except Exception:
            pass        # notification is best-effort; the disable is not

    # --- API --------------------------------------------------------------

    def schedule_once(
        self, *, delay_seconds: int, prompt: str, reason: str = "",
        workspace: str = "", budget_usd: float = 0.0, session_id: str = "",
    ) -> ScheduleEntry:
        if delay_seconds < 1:
            raise ValueError("delay_seconds must be >= 1")
        ent = ScheduleEntry(
            id=uuid.uuid4().hex[:10],
            kind="once",
            prompt=prompt,
            reason=reason,
            delay_seconds=delay_seconds,
            next_fire_at=time.time() + delay_seconds,
            # Recorded so the headless daemon knows where to run the
            # prompt; the creating process's cwd is the best default.
            workspace=str(workspace or os.getcwd()),
            budget_usd=max(0.0, float(budget_usd or 0.0)),
        )
        with self._lock:
            if session_id:
                self._set_owner(ent.id, session_id)
            self._entries[ent.id] = ent
            self._save()
        return ent

    def schedule_interval(
        self, *, every_seconds: int, prompt: str, reason: str = "",
        fire_immediately: bool = False,
        workspace: str = "", budget_usd: float = 0.0, session_id: str = "",
    ) -> ScheduleEntry:
        if every_seconds < 60:
            raise ValueError("every_seconds must be >= 60 (be sensible)")
        first_fire = time.time() + (0 if fire_immediately else every_seconds)
        ent = ScheduleEntry(
            id=uuid.uuid4().hex[:10],
            kind="interval",
            prompt=prompt,
            reason=reason,
            every_seconds=every_seconds,
            next_fire_at=first_fire,
            workspace=str(workspace or os.getcwd()),
            budget_usd=max(0.0, float(budget_usd or 0.0)),
        )
        with self._lock:
            if session_id:
                self._set_owner(ent.id, session_id)
            self._entries[ent.id] = ent
            self._save()
        return ent

    def list_entries(self) -> list[ScheduleEntry]:
        """Every entry in the schedule, including ones another process
        created since this instance was built."""
        with self._lock:
            self._absorb_external_changes()
            return list(self._entries.values())

    def enable(self, entry_id: str) -> tuple[bool, str]:
        """Undo a disable: the way back from ``_disable``.

        Input: an entry id. Output: ``(changed, message)``, where
        ``changed`` says whether the file was written and ``message`` is
        always a sentence for a person. Clears ``disabled``,
        ``disabled_reason`` and ``fail_count`` -- the failure count too,
        or a single further failure would disable the entry again at once.

        Idempotent: enabling an enabled entry changes nothing and is not
        an error, so a repair can be repeated or scripted.

        Two refusals, both of which leave the entry exactly as it is:

        * An entry the EMERGENCY STOP disabled. A stop is a person saying
          that nothing of theirs runs; a repair command that quietly
          undoes it turns the one switch meant to be absolute into a
          suggestion. There is no "clear the stop" either -- stop_all
          lets work resume only through a person acting on that specific
          work -- so the route named is deleting the entry and scheduling
          it again, which is that act.
        * An entry whose recorded workspace no longer exists. The
          headless daemon disables such an entry on its next tick, so
          enabling it would report a repair that undoes itself.

        A one-shot already past its grace is NOT refused -- it is
        enabled, with the consequence named in the message. Rejected
        alternative: refusing it as well. Firing it is the behaviour the
        person asked for by enabling it, and the entry is theirs to
        delete; a refusal would leave them with no route at all.
        """
        with self._lock:
            self._absorb_external_changes()
            ent = self._entries.get(entry_id)
            if ent is None:
                # A damaged file holds no readable entry, so every id
                # looks absent. Saying "no such entry" would send the
                # person looking for an id that is in the file they
                # cannot read.
                problem = self.store_problem()
                return False, (
                    problem if problem else
                    f"no scheduled entry {entry_id}; `delfin-agent "
                    "scheduler status` lists the ids.")
            if not ent.disabled:
                return False, (
                    f"{entry_id} is not disabled; nothing changed.")
            if disabled_by_emergency_stop(ent.disabled_reason):
                return False, (
                    f"refusing to enable {entry_id}: it was disabled by an "
                    f"emergency stop ({ent.disabled_reason}). An emergency "
                    "stop is not undone by a repair command. Schedule the "
                    "work again yourself if you want it back.")
            workspace = (ent.workspace or "").strip()
            if workspace and not Path(workspace).is_dir():
                return False, (
                    f"refusing to enable {entry_id}: its workspace "
                    f"{workspace} does not exist, so the next tick would "
                    "disable it again. Restore that directory, or delete "
                    "the entry and schedule it in a directory that exists.")
            ent.disabled = False
            ent.disabled_reason = ""
            ent.fail_count = 0
            note = self._save()
        stale = " It is a one-shot whose moment has passed, so it will be " \
                "disabled again as overdue rather than fired." \
                if ent.is_stale() else ""
        return True, (f"{entry_id} enabled ({ent.kind}); "
                      f"{ent.reason or ent.prompt[:60]}.{stale}"
                      + (f" {note}" if note else ""))

    def delete(self, entry_id: str) -> bool:
        with self._lock:
            removed = self._entries.pop(entry_id, None) is not None
            if not removed and entry_id in self._read_file():
                removed = True          # created by another process
            if removed:
                self._removed.add(entry_id)
                self._save()
            return removed

    def set_fire_callback(self, cb: Callable[[ScheduleEntry], None] | None) -> None:
        self._fire_callback = cb

    # --- background thread -----------------------------------------------

    def start(self) -> None:
        if self._thread is not None and self._thread.is_alive():
            return
        self._stop.clear()
        t = threading.Thread(target=self._run, name="delfin-scheduler", daemon=True)
        t.start()
        self._thread = t

    def stop(self) -> None:
        self._stop.set()
        if self._thread is not None:
            self._thread.join(timeout=2)

    def tick(
        self,
        fire_callback: Callable[[ScheduleEntry], None] | None = None,
    ) -> int:
        """Run a single polling pass. Returns number of successful fires.

        ``fire_callback`` overrides the bound callback for this pass — the
        headless daemon passes its executor here without touching the
        dashboard binding. Disabled entries are never fired. A callback
        exception counts as a consecutive failure (entry retried next
        pass; disabled with a reason after ``_MAX_CONSECUTIVE_FAILURES``);
        raising :class:`DisableEntry` disables the entry immediately.

        Exposed separately so tests don't have to wait for the thread.
        """
        fired = 0
        changed = False
        now = time.time()
        with self._lock:
            # Reload first: a long-lived in-process scheduler otherwise
            # never sees an entry the CLI, the daemon or a second front end
            # wrote after it was constructed.
            self._absorb_external_changes()
            for ent in list(self._entries.values()):
                if ent.disabled or not ent.is_due(now):
                    continue
                # A one-shot that went unseen for hours is not fired late;
                # it is disabled with the reason, so the entry can still be
                # found and understood rather than vanishing.
                if ent.is_stale(now):
                    self._disable(ent, (
                        f"not fired: overdue by "
                        f"{int(now - ent.next_fire_at)}s, past the "
                        f"{int(_STALE_ONCE_GRACE_S)}s grace for a one-shot "
                        "wake-up. Schedule it again if it is still wanted."))
                    changed = True
                    continue
                if fire_callback is not None and self.owner_of(ent.id):
                    # A wake-up a SESSION scheduled is that session's. The
                    # override is how the headless daemon fires entries, and
                    # it used to fire these too: with the dashboard closed,
                    # a session's "check again in 30 min" became an agent
                    # turn nobody watched (review 2026-09-16, after a tmux
                    # that ended mid-run). It waits for its session instead.
                    continue
                cb = fire_callback or self._callback_for(ent)
                if cb is None:
                    continue
                try:
                    cb(ent)
                except DisableEntry as exc:
                    self._disable(
                        ent, exc.reason or "disabled by fire callback")
                    changed = True
                    continue
                except Exception as exc:
                    ent.fail_count += 1
                    if ent.fail_count >= _MAX_CONSECUTIVE_FAILURES:
                        self._disable(ent, (
                            f"disabled after {ent.fail_count} consecutive "
                            f"failures (last: {str(exc)[:160]})"))
                    changed = True
                    continue
                ent.fail_count = 0
                fired += 1
                still_active = ent.reschedule(now)
                if not still_active:
                    self._entries.pop(ent.id, None)
                    self._removed.add(ent.id)
            if fired or changed:
                self._save()
        return fired

    def take_due(self, owns: Callable[[str], bool]) -> list[ScheduleEntry]:
        """The due, enabled entries whose owning session ``owns`` accepts,
        handed over as fired: a one-shot is removed, an interval
        rescheduled; a one-shot past its grace is disabled with the reason
        instead (as tick does). For a session that pulls its wake-ups at
        its idle prompt (the terminal, the agent service) rather than
        registering a fire listener (the dashboard)."""
        taken: list[ScheduleEntry] = []
        now = time.time()
        with self._lock:
            self._absorb_external_changes()
            owners = self._read_owners()
            changed = False
            for ent in list(self._entries.values()):
                owner = owners.get(ent.id, "")
                if not owner or ent.disabled or not ent.is_due(now) or not owns(owner):
                    continue
                changed = True
                if ent.is_stale(now):
                    self._disable(ent, (
                        f"not fired: overdue by {int(now - ent.next_fire_at)}s, past the "
                        f"{int(_STALE_ONCE_GRACE_S)}s grace for a one-shot wake-up. "
                        "Schedule it again if it is still wanted."))
                    continue
                taken.append(ent)
                if not ent.reschedule(now):
                    self._entries.pop(ent.id, None)
                    self._removed.add(ent.id)
            if changed:
                self._save()
        return taken

    def _run(self) -> None:
        while not self._stop.is_set():
            try:
                self.tick()
            except Exception:
                pass
            self._stop.wait(_POLL_S)


def parse_interval_seconds(token: str) -> int | None:
    """Parse a ``/loop`` interval token (``5m`` / ``2h`` / ``1d`` / ``90s``)
    into seconds, clamped to the scheduler minimum (60s). None when the token
    is not a valid ``<N><s|m|h|d>`` interval."""
    import re as _re
    m = _re.fullmatch(r"(\d+)\s*([smhd])", (token or "").strip().lower())
    if not m:
        return None
    n = int(m.group(1))
    mult = {"s": 1, "m": 60, "h": 3600, "d": 86400}[m.group(2)]
    return max(60, n * mult)


_GLOBAL_LOCK = threading.Lock()
_GLOBAL: Scheduler | None = None


def get_scheduler(path: Path | None = None) -> Scheduler:
    global _GLOBAL
    with _GLOBAL_LOCK:
        if _GLOBAL is None:
            _GLOBAL = Scheduler(path=path)
            _GLOBAL.start()
    return _GLOBAL


def reset_scheduler() -> None:
    """Stop the global scheduler. Used by tests."""
    global _GLOBAL
    with _GLOBAL_LOCK:
        if _GLOBAL is not None:
            _GLOBAL.stop()
        _GLOBAL = None


__all__ = [
    "DisableEntry",
    "EMERGENCY_DISABLE_PREFIX",
    "disabled_by_emergency_stop",
    "ScheduleEntry",
    "Scheduler",
    "get_scheduler",
    "reset_scheduler",
    "parse_interval_seconds",
]
