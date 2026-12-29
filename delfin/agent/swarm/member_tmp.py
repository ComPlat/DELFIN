"""Each member's temporary files in a folder of its own on the local disk.

A member's ``TMPDIR`` (and ``TMP``/``TEMP``) is ``<member_tmp_root>-<uid>/
<run>/<tid>``, made at its start (:func:`prepare`). Not ``/home``: the
2026-12-26 ZFS metadata stall was driven by many small files there, and
test suites write thousands of them. Not ``/dev/shm``: that is RAM. The
command cage needs nothing new for it: the member's caged commands get a
session scratch directory that ``shell_sandbox`` makes INSIDE the member's
``TMPDIR`` and binds read-write into every cage, and pytest's basetemp
(``pytest-of-<user>``) is made under that scratch's ``TMPDIR``. A fixed
``--basetemp`` is deliberately not set: pytest empties its basetemp at
start, so two test runs of one member would delete each other's files, and
a path outside the scratch is not bound into the cage.

The folder lives on the root disk, which also carries the system's logs, so
it is bounded and always cleaned up:

* the tick measures every live member's folder; above
  ``member_tmp_max_gb`` the member is PAUSED (``host_headroom``'s freeze,
  ``by="tmp"``) and an event plus an attention item say so -- nothing is
  deleted under a running member. It is thawed when the folder is back
  under the limit (a person cleaned it);
* the tick removes the folder of every member that has ended, however it
  ended (a clean end, a stop, a crash, a kill while frozen) -- the tick sees
  every end, a scope hook would miss a reboot;
* the tick and each ``wave start`` remove folders that belong to no member
  of any run once nothing in them changed for ``member_tmp_orphan_h`` hours (a run
  deleted by hand, a waves root moved).

Only directories strictly below the swarm's own prefix are ever removed,
never through a symbolic link.
"""
from __future__ import annotations

import os
import shutil
import time
from pathlib import Path

_GB = 1024 ** 3


def root(cfg: dict) -> Path:
    """The swarm's own temp prefix for this account."""
    base = str(cfg.get("member_tmp_root") or "/tmp/delfin-swarm-tmp")
    return Path(f"{base}-{os.getuid()}")


def folder(cfg: dict, run: str, tid: str) -> Path:
    return root(cfg) / str(run) / str(tid)


def prepare(cfg: dict, run: str, tid: str, env: dict) -> Path | None:
    """Make the member's folder (0700) and point its environment at it.
    None, and the environment unchanged, when the folder cannot be made."""
    top = root(cfg)
    try:
        top.mkdir(mode=0o700, parents=True, exist_ok=True)
        if top.is_symlink() or top.stat().st_uid != os.getuid():
            return None                       # not ours: never write there
        path = folder(cfg, run, tid)
        path.mkdir(mode=0o700, parents=True, exist_ok=True)
    except OSError:
        return None
    for name in ("TMPDIR", "TMP", "TEMP"):
        env[name] = str(path)
    # pytest keeps the last three basetemps of every run by default; one
    # member runs the suite many times, so its folder grew to GBs of old
    # test trees. Keep only the latest, unless the member's own options say.
    opts = str(env.get("PYTEST_ADDOPTS") or "")
    if "tmp_path_retention" not in opts:
        env["PYTEST_ADDOPTS"] = (opts + " -o tmp_path_retention_count=1").strip()
    return path


def fill_pct(cfg: dict) -> float | None:
    """How full the file system that holds the members' folders is, in
    percent of what it can hold (a dataset's quota counts as its size), or
    None when it cannot be read."""
    path = root(cfg)
    for p in (path, *path.parents):
        if p.is_dir():
            try:
                st = os.statvfs(p)
            except OSError:
                return None
            if not st.f_blocks:
                return None
            return 100.0 * (st.f_blocks - st.f_bavail) / st.f_blocks
    return None


def check_fill(members: list[dict], cfg: dict, now: float | None = None,
               pct: float | None = None) -> dict:
    """Pause members while the temp file system as a whole is too full.

    At ``member_tmp_fill_stop_pct`` every live member is paused; at
    ``member_tmp_fill_pause_pct`` the members with the largest folders are
    paused, largest first, until the fill without them is under
    ``member_tmp_fill_resume_pct``. Under the resume level every member
    paused for it is thawed. Nothing is deleted under a running member."""
    from . import host_headroom, wave
    pct = fill_pct(cfg) if pct is None else pct
    did = {"pct": None if pct is None else round(pct, 1), "paused": [], "thawed": []}
    stop = float(cfg.get("member_tmp_fill_stop_pct") or 0.0)
    pause = float(cfg.get("member_tmp_fill_pause_pct") or 0.0)
    resume = float(cfg.get("member_tmp_fill_resume_pct") or 0.0)
    if pct is None:
        return did
    if resume and pct < resume:
        for run, tid, _a in host_headroom._frozen("tmp_fill"):
            if host_headroom.thaw_member(run, tid, f"the temp file system is {pct:.0f} % full", now):
                did["thawed"].append(f"{run}/{tid}")
        return did
    if stop and pct >= stop:
        pick = list(members)
    elif pause and pct >= pause:
        try:
            st = os.statvfs(root(cfg))
            total = float(st.f_blocks * st.f_frsize)
        except OSError:
            total = 0.0
        sized = sorted(((size_bytes(folder(cfg, m["run"], m["id"])), m) for m in members),
                       key=lambda x: -x[0])
        pick, cur = [], pct
        for used, m in sized:
            if cur < (resume or pause) or not used or not total:
                break
            pick.append(m)
            cur -= 100.0 * used / total
    else:
        return did
    for m in pick:
        why = f"the members' temp file system is {pct:.0f} % full"
        if host_headroom.freeze_member(m["run"], m["id"], "tmp_fill", why, cfg, now):
            wave.record(m["run"], "tmp_fill", m["id"], pct=round(pct, 1))
            did["paused"].append(f"{m['run']}/{m['id']}")
    return did


def size_bytes(path: Path) -> int:
    """Bytes the tree uses on disk (allocated blocks), links not followed."""
    total = 0
    for dirpath, dirnames, filenames in os.walk(path, onerror=lambda e: None):
        for name in filenames + dirnames:
            try:
                st = os.lstat(os.path.join(dirpath, name))
            except OSError:
                continue
            total += getattr(st, "st_blocks", 0) * 512 or st.st_size
    return total


def _newest_mtime(path: Path) -> float:
    """The newest mtime in the tree (links not followed): a folder a live
    member still writes into is never old, whatever its top's mtime says."""
    try:
        newest = path.lstat().st_mtime
    except OSError:
        return float("inf")          # cannot tell: treat as young
    for dirpath, dirnames, filenames in os.walk(path, onerror=lambda e: None):
        for name in filenames + dirnames:
            try:
                newest = max(newest, os.lstat(os.path.join(dirpath, name)).st_mtime)
            except OSError:
                continue
    return newest


def _remove(top: Path, path: Path) -> bool:
    """Remove ``path`` if it is a real directory strictly below ``top``."""
    try:
        if path.is_symlink() or not path.is_dir():
            return False
        real, base = os.path.realpath(path), os.path.realpath(top)
        if not real.startswith(base + os.sep) or real == base:
            return False
        shutil.rmtree(path, ignore_errors=True)
        return not path.exists()
    except OSError:
        return False


def sweep(cfg: dict, now: float | None = None) -> list[str]:
    """Remove the folders of ended members, and orphans past their age.

    A folder whose member is in a run's state and not alive is removed at
    once; one whose member is alive stays (frozen or not); one that names
    no member of any run is removed only past ``member_tmp_orphan_h`` --
    younger, it may be a start that has not written its state yet."""
    from . import host_headroom, wave
    now = time.time() if now is None else float(now)
    top = root(cfg)
    if host_headroom._under_test() and top == root(host_headroom.DEFAULTS):
        return []            # a test's waves root never judges the live folders
    if not top.is_dir() or top.is_symlink():
        return []
    orphan_s = float(cfg.get("member_tmp_orphan_h") or 24.0) * 3600.0
    removed = []
    for run_dir in sorted(top.iterdir()):
        if run_dir.is_symlink() or not run_dir.is_dir():
            continue
        try:
            agents = wave.load_state(run_dir.name)["agents"]
        except wave.WaveError:
            agents = {}
        for path in sorted(run_dir.iterdir()):
            a = agents.get(path.name)
            if a is not None:
                if wave.member_alive(a):
                    continue
            else:
                if now - _newest_mtime(path) < orphan_s:
                    continue
            if _remove(top, path):
                removed.append(f"{run_dir.name}/{path.name}")
        try:
            run_dir.rmdir()                      # only when empty
        except OSError:
            pass
    return removed


def sweep_quietly(cfg: dict) -> list[str]:
    """:func:`sweep` for the start and the tick (``wave._sweep_real_runs``);
    never raises."""
    try:
        return sweep(cfg)
    except Exception:
        return []


def check_sizes(members: list[dict], cfg: dict, now: float | None = None) -> dict:
    """Pause each live member whose folder is over the limit; thaw one that
    was paused for it and is back under. Events in the member's run."""
    from . import host_headroom, wave
    limit = float(cfg.get("member_tmp_max_gb") or 0.0) * _GB
    did = {"paused": [], "thawed": []}
    if limit <= 0:
        return did
    for m in members:
        path = folder(cfg, m["run"], m["id"])
        if not path.is_dir():
            continue
        used = size_bytes(path)
        if used > limit:
            why = (f"its temp folder holds {used / _GB:.1f} GB, over "
                   f"member_tmp_max_gb {limit / _GB:.0f}")
            if host_headroom.freeze_member(m["run"], m["id"], "tmp", why, cfg, now):
                wave.record(m["run"], "tmp_full", m["id"], gb=round(used / _GB, 1),
                            path=str(path))
                from . import guard
                guard._attention("session_state",
                                 f"Swarm {m['run']}/{m['id']}: paused, temp folder full",
                                 f"{why}; folder {path}. Clean it and the next "
                                 "tick thaws the member.")
                did["paused"].append(f"{m['run']}/{m['id']}")
    for run, tid, _a in host_headroom._frozen("tmp"):
        path = folder(cfg, run, tid)
        if not path.is_dir() or size_bytes(path) <= limit:
            if host_headroom.thaw_member(run, tid, "its temp folder is under the limit", now):
                did["thawed"].append(f"{run}/{tid}")
    return did


def tick(members: list[dict], cfg: dict, now: float | None = None) -> dict:
    """The size check; the sweep runs in ``wave._sweep_real_runs``, which
    every tick and every start call first."""
    return {"sizes": check_sizes(members, cfg, now), "fill": check_fill(members, cfg, now)}


__all__ = ["check_fill", "check_sizes", "fill_pct", "folder", "prepare", "root", "size_bytes", "sweep",
           "sweep_quietly", "tick"]
