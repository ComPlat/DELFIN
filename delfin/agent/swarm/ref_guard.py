"""The harness's check of a run's member refs and worktree locks.

The cage is the control: bubblewrap binds a member's own ``locked`` file and
every sibling ref read-only (``api_client._member_git_binds``), and a run on
the per-member ref layout (``swarm.member_refs``) gives a member's cage no
directory that holds another member's ref. Landlock grants rights per
directory, so on a Landlock-only host it cannot hold one FILE in a directory
the member must write: the member's worktree git directory, where git creates
``index.lock`` and ``HEAD.lock``, also holds ``locked`` (measured 2026-12-30:
``git worktree unlock .`` from the cage lifted the harness lock), and on the
old layout ``refs/heads/wave/<run>/`` holds every sibling's ref.

This is the check AFTER the fact, run outside the cage at every member launch
and on every tick, on both cages (one function, :func:`check_run`):

* LOCK. A live member's (or one live at the last check) ``locked`` must hold
  the harness's reason ``swarm member <run>/<tid>``. Missing or changed, it
  is written back and the member is held -- once this check has verified
  or put that lock (``locked`` in the snapshot, kept once set) or saw the
  member live at its last look. A member whose lock this check never saw
  and whose worktree carries none (launched before the harness locked
  worktrees, or first seen idle and never locked) is locked, recorded
  (``worktree_lock_put``; ``worktree_lock_unreflected`` when the lock
  does not read back), not held; its refs are still compared. A lock
  with another reason is held at first sight too.
* REFS. Every member ref of the run is compared with the harness's snapshot,
  taken when that member last wrote it legitimately. A ref that moved is the
  owner's own move when the owner's HEAD log -- in the owner's worktree git
  directory, which no other member can write -- recorded the new tip after
  the snapshot's; then only that member's snapshot moves. Otherwise, if a
  live member of the run could write the ref (``member_refs.covers``: an old
  layout member, whose ref directory holds its siblings'), the ref is put
  back from the snapshot and every such member is held. A ref nobody in a
  cage could have written moved outside the cage (a person, the operator's
  tools): the snapshot follows it (a deleted ref: the tip it gets again at
  the next check), recorded, and nobody is held.

A hold is the existing one: a ``<tid>.ref_tampered`` marker carrying the
reason (a ``wave.HOLD_MARKERS`` name, so a person's resume lifts it), one
``ref_tampered`` event, and -- on the tick, which holds no state lock -- the
member stopped with ``by`` = :data:`STOPPED_BY`, which ``stages.advance``
neither resumes nor marks final. At a launch (inside the state lock) the
marker and event are written and the stop waits for the next tick.

The snapshot lives in the run directory (``.ref_guard.json``), which no
member's cage can write; the owner's worktree git directory is recorded in it
when the harness first sees the member, so a member that rewrites its own
``gitdir`` pointer cannot make the check read a HEAD log it chose.
"""
from __future__ import annotations

import os
from pathlib import Path

from ..state_file import read_json_for_write, write_json_atomic
from . import member_refs

#: The ``by`` of a stop this guard makes, and the marker it writes.
STOPPED_BY = "the ref guard"
MARKER = "ref_tampered"
_SNAPSHOT = ".ref_guard.json"


def _reason(run: str, tid: str) -> str:
    return f"swarm member {run}/{tid}"          # == wtlock.lock_member_worktree


def _git(repo, *args: str) -> tuple[int, str]:
    """``(returncode, stdout)`` of git through ``wave._git`` (``safe_git``)."""
    import subprocess

    from . import wave
    try:
        return 0, wave._git(Path(repo), *args)
    except (subprocess.CalledProcessError, OSError):
        return 1, ""


def _common(repo) -> Path | None:
    rc, out = _git(repo, "rev-parse", "--path-format=absolute", "--git-common-dir")
    return Path(out) if rc == 0 and out else None


def _tips(repo, run: str) -> dict:
    """``{branch: sha}`` of every ``refs/heads/wave/<run>/`` ref, one git call."""
    rc, out = _git(repo, "for-each-ref", "--format=%(objectname) %(refname)",
                   f"refs/heads/wave/{run}/")
    if rc:
        raise OSError(f"the refs of run {run} cannot be read")
    return {ref[len("refs/heads/"):]: sha for sha, _, ref in
            (ln.partition(" ") for ln in out.splitlines())}


def _registrations(common: Path) -> dict:
    """``{real path a registration's gitdir names: [its worktree git
    directories]}``, one read of ``<common>/worktrees`` (the live repository
    holds ~1,600: one read per member cost 19 s for 250 members, measured)."""
    out: dict = {}
    try:
        for d in sorted((common / "worktrees").iterdir()):
            try:
                out.setdefault(os.path.realpath((d / "gitdir").read_text().strip()),
                               []).append(d)
            except OSError:
                continue
    except OSError:
        pass
    return out


def _admin_of(regs: dict, wt: str) -> str:
    """The worktree git directory registered for ``wt`` in ``regs``
    (:func:`_registrations`): the one whose ``gitdir`` names ``<wt>/.git``
    -- of several, the one named like ``wt``."""
    hits = regs.get(os.path.realpath(os.path.join(wt, ".git")), [])
    if len(hits) > 1:
        hits = [d for d in hits if d.name == Path(wt).name]
    return str(hits[0]) if len(hits) == 1 else ""


def _still_names(admin: str, wt: str) -> bool:
    """Whether the recorded worktree git directory still names ``wt``."""
    try:
        got = (Path(admin) / "gitdir").read_text().strip()
    except OSError:
        return False
    return os.path.realpath(got) == os.path.realpath(os.path.join(wt, ".git"))


def _lock_of(admin: str) -> str:
    """The reason in ``<admin>/locked``; "" when there is none."""
    try:
        return (Path(admin) / "locked").read_text().strip()
    except OSError:
        return ""


def _owner_moved_it(admin: str, prev: str, tip: str) -> bool:
    """Whether the owner's own HEAD log recorded ``tip`` after it last held
    ``prev``: a commit, an amend, a reset of its own branch."""
    try:
        lines = (Path(admin) / "logs" / "HEAD").read_text(errors="replace").splitlines()
    except OSError:
        return False
    news = [ln.split()[1] for ln in lines if len(ln.split()) >= 2]
    start = max((i for i, s in enumerate(news) if s == prev), default=-1)
    return bool(tip) and tip in news[start + 1:]


def _load(path: Path, run: str) -> dict:
    """The snapshot to check against and then rewrite. A damaged one (not
    JSON, not an object) is moved aside by ``state_file`` -- its bytes kept
    for a person -- and the check starts from an empty snapshot, as for a
    run it has never seen: every member is snapshotted again, nobody held.
    The file lies in the run directory, outside every cage, and is written
    atomically, so damage comes from outside; the restart is recorded (one
    ``ref_guard_snapshot_unreadable`` event and an attention item), since
    what moved before it is no longer compared."""
    snap, aside = read_json_for_write(path, default={},
                                      valid=lambda d: isinstance(d, dict))
    if aside is not None:
        from . import wave
        wave.record(run, "ref_guard_snapshot_unreadable", aside=str(aside))
        try:
            from delfin.agent.attention import emit_attention
            emit_attention("session_state",
                           title=f"run {run}: the ref guard's snapshot was damaged",
                           detail=f"moved aside to {aside}; every member ref and "
                                  "lock is snapshotted again from now",
                           workspace=str(wave.root()))
        except Exception:  # noqa: BLE001 -- the event above is the record
            pass
    return dict(snap)


def _save(path: Path, snap: dict) -> None:
    write_json_atomic(path, snap, indent=1, sort_keys=True, ensure_ascii=True)


def check_run(run: str, *, state: dict | None = None, live: set | None = None,
              launching: dict | None = None, stop: bool = True) -> list[dict]:
    """Check run ``run``'s member locks and refs; return the holds made.

    ``live`` is the set of member ids running now (read here when None);
    ``launching`` the record ``wave._launch`` is about to save
    (``{"id", "branch", "worktree"}``), whose snapshot it takes; ``stop``
    stops the held members (False inside the state lock). A run with no
    member running now and none at the last check costs one state read."""
    from . import wave
    state = state if state is not None else wave.load_state(run)
    agents = dict(state.get("agents") or {})
    if launching:
        agents[launching["id"]] = {**agents.get(launching["id"], {}), **launching}
    d = wave.run_dir(run)
    path = d / _SNAPSHOT
    snap = _load(path, run)
    if live is None:
        live = {t for t, a in agents.items() if a.get("pid") and wave.member_alive(a)}
    if launching:
        live = set(live) | {launching["id"]}
    if not live and not any(v.get("live") for v in snap.values() if isinstance(v, dict)):
        return []
    repo = state.get("repo")
    common = _common(repo) if repo else None
    if common is None:
        return []
    tips = _tips(repo, run)
    holds: list[dict] = []
    regs: dict | None = None

    def admin_of(wt: str) -> str:
        nonlocal regs
        if regs is None:
            regs = _registrations(common)
        return _admin_of(regs, wt)
    # Who could have written a ref since the last check: running now, or then.
    recent = set(live) | {t for t, v in snap.items() if isinstance(v, dict) and v.get("live")}

    def hold(tid: str, why: str) -> None:
        mark = d / f"{tid}.{MARKER}"
        holds.append({"id": tid, "why": why})
        try:
            if mark.read_text().strip() == why:
                return                          # the same finding: said once
        except OSError:
            pass
        mark.write_text(why + "\n")
        wave.record(run, MARKER, tid, why=why[:300])

    for tid, a in sorted(agents.items()):
        branch, wt = str(a.get("branch") or ""), str(a.get("worktree") or "")
        if not member_refs.member_of(branch) or not wt:
            continue
        s = snap.get(tid) if isinstance(snap.get(tid), dict) else None
        first = s is None or s.get("ref") != branch
        if first:
            s = {"ref": branch, "sha": tips.get(branch, ""), "admin": admin_of(wt),
                 "live": False}
        was_live, s["live"] = bool(s.get("live")), tid in live
        if launching and tid == launching["id"]:
            s["admin"] = admin_of(wt)  # the harness just (re)made it
        snap[tid] = s
        # LOCK: the member's own, while it runs (and at the first look after).
        if (s["live"] or was_live) and Path(wt).is_dir():
            admin = s.get("admin") or ""
            have = _lock_of(admin) if admin else ""
            if not admin or not _still_names(admin, wt):
                hold(tid, f"{run}/{tid}: its worktree registration is missing or "
                          "no longer names its worktree")
            elif have == _reason(run, tid):
                s["locked"] = True              # verified: a missing one is lifted
            else:
                from .wtlock import lock_member_worktree, unlock_member_worktree
                unlock_member_worktree(Path(repo), Path(wt), wave._git)
                lock_member_worktree(Path(repo), Path(wt), run, tid, wave._git)
                # Verified once stays verified (a relock that does not stick
                # is no licence); live at the last look, it was put then.
                ever = bool(s.get("locked")) or was_live
                s["locked"] = ever or _lock_of(admin) == _reason(run, tid)
                if not ever and not have:
                    # This check never saw or put the lock, and there is
                    # none: a member a harness without the lock launched
                    # (the deploy), or one first seen idle whose worktree
                    # was never locked -- not a lifted lock. Locked now;
                    # held once the lock is verified and then lifted. The
                    # refs below are still compared. A relock that did not
                    # stick is recorded as such, not as a lock put.
                    wave.record(run, "worktree_lock_put" if s["locked"]
                                else "worktree_lock_unreflected", tid)
                else:
                    hold(tid, f"{run}/{tid}: the harness lock on its worktree was "
                              f"{'changed' if have else 'removed'} from inside the "
                              "cage; put back")
        # REFS: moved since the harness's snapshot?
        if first:
            continue
        if not s.get("sha"):
            # The snapshot followed a deletion made outside every cage. A tip
            # there again was made outside too (or the launch below takes it):
            # it becomes the snapshot, so the ref is compared from here on.
            tip = tips.get(branch, "")
            if tip and not (launching and tid == launching["id"]):
                s["sha"] = tip
                wave.record(run, "ref_moved_outside", tid, ref=branch,
                            sha=tip[:12], was="")
            continue
        prev, tip = s["sha"], tips.get(branch, "")
        if tip == prev:
            continue
        if s.get("admin") and _owner_moved_it(s["admin"], prev, tip):
            s["sha"] = tip                      # the owner's own write
            continue
        writers = sorted(o for o in recent if o != tid and member_refs.covers(
            str((agents.get(o) or {}).get("branch") or ""), branch))
        if not writers:
            s["sha"] = tip                      # moved outside every cage
            wave.record(run, "ref_moved_outside", tid, ref=branch,
                        sha=tip[:12], was=prev[:12])
            continue
        _git(repo, "update-ref", f"refs/heads/{branch}", prev)
        for o in writers:
            hold(o, f"{run}/{o}: the branch {branch} of member {tid} moved from "
                    f"{prev[:9]} to {tip[:9] or 'deleted'} while {o} could write it "
                    "from its cage; put back")
    if launching and launching["id"] in snap:
        snap[launching["id"]]["sha"] = _tips(repo, run).get(launching["branch"], "")
    _save(path, snap)
    if stop:
        for tid in sorted(agents):
            if (d / f"{tid}.{MARKER}").exists() and not wave.stopped_by_a_person(run, tid):
                wave.stop(run, tid, by=STOPPED_BY)
    return holds


def _admin_dir(wt: Path) -> Path | None:
    """The worktree git directory ``<wt>/.git`` points at, read outside git."""
    try:
        line = (Path(wt) / ".git").read_text().strip()
    except OSError:                             # none, or a directory
        return None
    if not line.startswith("gitdir:"):
        return None
    p = Path(line[len("gitdir:"):].strip())
    return p if p.is_absolute() else (Path(wt) / p)


def at_launch(repo: Path, wt: Path, run: str, tid: str, branch: str, git) -> None:
    """``wave._launch``'s step: lock the worktree it made, then check the run
    with this member's snapshot taken (no stop: the caller holds the state
    lock). The lock is read back: a linked worktree whose git directory has
    no ``locked`` after the lock and one retry is not launched
    (``worktree_lock_failed``, ``wave.WaveError``) -- the cage hands a
    member its worktree git directory writable only over a lock to hold (an
    empty one, locked without a reason, holds too; the check puts the
    reason). No ``<wt>/.git`` file naming one: no such directory to hold,
    nothing read."""
    from . import wave
    from .wtlock import lock_member_worktree
    admin = _admin_dir(wt)
    for _ in range(2):
        lock_member_worktree(repo, wt, run, tid, git)
        if admin is None or (admin / "locked").is_file():
            break
    else:
        wave.record(run, "worktree_lock_failed", tid, admin=str(admin or ""))
        raise wave.WaveError(f"{run}/{tid}: the harness lock on its worktree "
                             "could not be put (no locked file after a retry); "
                             "not launched")
    try:
        check_run(run, launching={"id": tid, "branch": branch, "worktree": str(wt)},
                  stop=False)
    except Exception as exc:  # noqa: BLE001 -- the tick checks again
        wave.record(run, "ref_guard_failed", tid, error=f"{type(exc).__name__}: {exc}"[:200])
