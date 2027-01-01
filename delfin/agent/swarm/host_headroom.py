"""The host's headroom as the swarm's ceiling, and the pause it takes on red.

The host's own watch publishes, once a minute, a traffic light and a number
(``LAST_AMPEL.json``): ``ampel`` GRUEN/GELB/ROT and ``headroom`` in 0..1,
the smallest of its per-signal reserves (ZFS dnode and ARC fill, ``/home``
latency, I/O and memory pressure, D-state tasks, ARC evict skips, load, the
root disk), 0 on red. That number exists because the 2026-12-26 ``/home``
ZFS metadata stall was not visible in the load average the start gate reads:
the host hung at a load the gate accepted. This module turns the watch's
number into the swarm's size and its red into a pause; it decides nothing
about what the reserves are -- the watch owns that definition.

Four consumers, one reading (:func:`read`):

* the size -- :func:`allowance` is ``floor(headroom x max)``, ramped up by
  the tick at most ``ramp_step`` members per ``ramp_every_s`` and lowered at
  once; ``autoscale.live_cap`` takes it as one more limit, so the smallest
  of ``max_live``, the autoscale allowance, the per-model and per-provider
  caps and this one wins;
* the start gate -- ``host_room.start_room`` refuses a start on ROT, on a
  headroom of 0 and inside the quiet window (:func:`start_refusal`); on GELB
  it refuses only with ``gelb: "stop"`` -- with the default ``"hold"`` GELB
  freezes the allowance instead (:func:`held_on_gelb`), so a start replaces
  an ended member but never grows the swarm, and only at a headroom of at
  least ``gelb_start_min`` (0.5);
* the pause -- on ROT the tick freezes each running member's scope with
  ``systemctl --user freeze`` (the cgroup freezer: nothing is killed, no
  state is lost) and thaws it on GRUEN/GELB (:func:`enforce`); each freeze
  and thaw is an event in the member's run. A frozen member is neither
  silent nor stalled: the stall readers subtract the frozen intervals
  (:func:`frozen_overlap`), and the member's own wall-clock ceiling reads
  its frozen intervals from ``<run>/<tid>.paused_s`` (``budget_ledger``);
* the slice -- :func:`after_spawn` sets CPUWeight, MemoryHigh and MemoryMax
  on the swarm slice where members are started. IOWeight is not set: the
  host's ``/home`` is ZFS, which does not honour the io controller.

FAIL-SAFE: a reading that is missing, unreadable, not the expected JSON,
without a numeric ``headroom`` or a parseable ``t``, or older than
``stale_s`` is headroom 0 -- nothing new starts. It does NOT freeze: only an
explicit ROT pauses running members, so a watch that died stops growth
without stopping work.

Off by default (``agent.swarm.host_headroom`` unset): then :func:`config`
is None and every consumer behaves as before. ``{}`` turns it on with the
defaults below; ``max`` is the size at full headroom.
"""
from __future__ import annotations

import json
import math
import os
import time
from datetime import datetime, timezone
from pathlib import Path

_DEFAULTS = {
    # "" = the watch's own place under the home directory (default_path).
    "path": "",
    # Members at headroom 1.0.
    "max": 40,
    # A reading older than this is no reading: the watch writes every 60 s.
    "stale_s": 180.0,
    # The ramp: at most +ramp_step members per ramp_every_s; down at once.
    "ramp_step": 10,
    "ramp_every_s": 300.0,
    # No starts and no ramp-up from minute quiet_from to quiet_to of every
    # hour (the host's own heavy window). False switches it off.
    "quiet_window": True,
    "quiet_from_min": 20,
    "quiet_to_min": 35,
    # What GELB does to the size. "hold": the allowance neither rises nor
    # falls while the light is GELB, so a member that ends is replaced up to
    # the held number and the swarm keeps its size without growing (decided
    # 2026-12-28: GELB came every ~15 min on load or the pytest count alone
    # and each one emptied the swarm, which then took 5 min per +10 to come
    # back). "stop": the old rule, GELB starts nothing and a low GELB
    # headroom lowers the allowance at once.
    "gelb": "hold",
    # Under "hold", a replacement start on GELB needs at least this headroom;
    # below it GELB starts nothing but the allowance is still held (agreed
    # with the host watch's owner 2026-12-28).
    "gelb_start_min": 0.5,
    # The watch's field the member count follows. Members mostly wait on a
    # model endpoint, so the CPU load the host's own calculations make is
    # no reason to shrink them: "headroom_ohne_last" is the watch's headroom
    # without its load and pytest terms (every metadata, I/O, memory, disk
    # and temperature term stays, and it is 0 on ROT). A reading without it,
    # or "", falls back to "headroom" (agreed with the watch's owner
    # 2026-12-28).
    "member_key": "headroom_ohne_last",
    # A GELB whose limit_by is one of these is the CPU load alone: under
    # member_key it neither holds the ramp nor refuses a start.
    "load_terms": ["load", "load5", "pytest"],
    # A ROT pause that lasts is said, not only held: once the oldest
    # ROT-frozen member has been frozen this long, one attention item names
    # how many members are frozen, since when, the member-hours lost so far
    # and what the watch reads; again every 4x this while it lasts. 0 = never.
    # (2026-12-30/31: the root disk at 100 % froze 33 members for 8.5 h; the
    # tick line read like any quiet night and nobody was told.)
    "rot_alert_after_s": 1800.0,
}

#: The ``agent.swarm`` settings this module, ``member_tmp`` and ``run_order``
#: add, spread into ``wave._DEFAULTS`` (kept here so the wave module stays
#: within its size budget).
DEFAULTS = {
    # Set on the slice where members are started (:func:`after_spawn`): the
    # swarm yields CPU to everything else on the host (weight 20 against the
    # default 100), is pressed back into reclaim at 700G and capped at 900G
    # as a whole. "" leaves a property alone. IOWeight is not set: the
    # host's /home is ZFS, which ignores it.
    "slice_cpu_weight": 20,
    "slice_memory_high": "700G",
    "slice_memory_max": "900G",
    # The host watch's headroom as the swarm's ceiling and its ROT as a
    # pause: a dict over ``_DEFAULTS`` below. Unset (None) is OFF and the
    # shipped state; {} turns it on with those defaults.
    "host_headroom": None,
    # Each member's TMPDIR, a folder of its own on the local disk
    # (``member_tmp``): ``<root>-<uid>/<run>/<tid>``. A member whose folder
    # grows past ``member_tmp_max_gb`` is paused, the folder of an ended
    # member is removed by the tick, and one that names no member at all
    # after ``member_tmp_orphan_h`` hours.
    "member_tmp_root": "/tmp/delfin-swarm-tmp",
    "member_tmp_max_gb": 20,
    "member_tmp_orphan_h": 24,
    # The temp file system as a whole (its quota when it is a dataset of its
    # own): at start_pct no member starts; at pause_pct the members with the
    # largest folders are paused until the fill would be under resume_pct;
    # at stop_pct every member is paused. Under resume_pct they are thawed.
    # 0 switches a step off.
    "member_tmp_fill_start_pct": 80,
    "member_tmp_fill_pause_pct": 90,
    "member_tmp_fill_resume_pct": 85,
    "member_tmp_fill_stop_pct": 95,
    # Free places for runs that wait (``run_order``, which imports wave, so
    # its settings sit here): one ageing level per step of waiting, one place
    # in N for a run that never started; 0 is off.
    "start_age_step_s": 7200, "start_share_every": 4,
}

_LIGHTS = ("GRUEN", "GELB", "ROT")

#: How many frozen intervals a member record keeps (the total is kept apart).
_KEEP_INTERVALS = 50


def default_path() -> Path:
    """Where the host watch writes its reading, under the home directory."""
    return Path.home() / "sicherung" / "check" / "LAST_AMPEL.json"


def _now() -> float:
    return time.time()


def config(cfg: dict | None = None) -> dict | None:
    """``agent.swarm.host_headroom`` over the defaults, or None when off."""
    if cfg is None:
        from . import wave
        cfg = wave.settings()
    own = cfg.get("host_headroom")
    if not isinstance(own, dict):
        return None
    out = dict(_DEFAULTS)
    out.update({k: v for k, v in own.items() if k in _DEFAULTS and v is not None})
    out["max"] = max(1, int(out["max"]))
    out["stale_s"] = max(1.0, float(out["stale_s"]))
    out["ramp_step"] = max(1, int(out["ramp_step"]))
    out["ramp_every_s"] = max(1.0, float(out["ramp_every_s"]))
    out["quiet_from_min"] = min(59, max(0, int(out["quiet_from_min"])))
    out["quiet_to_min"] = min(60, max(0, int(out["quiet_to_min"])))
    out["path"] = str(out["path"] or "")
    # Anything but "hold" is the stricter rule (fail-safe).
    out["gelb"] = "hold" if str(out["gelb"]).strip().lower() == "hold" else "stop"
    out["gelb_start_min"] = min(1.0, max(0.0, float(out["gelb_start_min"])))
    out["rot_alert_after_s"] = max(0.0, float(out["rot_alert_after_s"]))
    return out


def _parse_t(value) -> float | None:
    try:
        text = str(value).strip()
        if text.endswith("Z"):
            text = text[:-1] + "+00:00"
        got = datetime.fromisoformat(text)
        if got.tzinfo is None:
            got = got.replace(tzinfo=timezone.utc)
        return got.timestamp()
    except (TypeError, ValueError):
        return None


def read(auto: dict, now: float | None = None) -> dict:
    """The watch's reading, judged: ``headroom`` is 0 unless it is fresh,
    parseable and not red. ``why`` names what made it 0 (empty when it is
    the watch's own number); the watch's other fields pass through."""
    now = _now() if now is None else float(now)
    path = Path(auto.get("path") or default_path()).expanduser()
    out = {"headroom": 0.0, "ampel": "", "why": "", "age_s": None,
           "root_disk_pct": None, "limit_by": "", "path": str(path)}
    try:
        got = json.loads(path.read_text(errors="replace"))
    except FileNotFoundError:
        out["why"] = "the host watch's reading is missing"
        return out
    except (OSError, ValueError) as exc:
        out["why"] = f"the host watch's reading cannot be read ({type(exc).__name__})"
        return out
    if not isinstance(got, dict):
        out["why"] = "the host watch's reading is not a JSON object"
        return out
    for key in ("root_disk_pct", "limit_by", "dnodes_pct", "arc_pct", "home_ms",
                "psi_io_full", "psi_mem_some", "dstate", "load1", "cores",
                "calc_pool_pct", "cpu_temp", "nvme_temp"):
        if key in got:
            out[key] = got[key]
    ampel = str(got.get("ampel") or "").strip().upper()
    out["ampel"] = ampel
    t = _parse_t(got.get("t"))
    if t is None:
        out["why"] = "the host watch's reading has no time"
        return out
    out["age_s"] = round(now - t, 1)
    if abs(now - t) > float(auto["stale_s"]):
        out["why"] = (f"the host watch's reading is {now - t:.0f} s old "
                      f"(limit {float(auto['stale_s']):.0f} s)")
        return out
    if ampel not in _LIGHTS:
        out["why"] = f"the host watch's light {ampel or '(none)'} is not one it knows"
        return out
    if ampel == "ROT":
        out["why"] = "the host watch shows ROT"
        return out
    try:
        h = float(got.get("headroom"))
    except (TypeError, ValueError):
        out["why"] = "the host watch's reading has no numeric headroom"
        return out
    if math.isnan(h):
        out["why"] = "the host watch's headroom is not a number"
        return out
    out["headroom"] = out["headroom_cpu"] = min(1.0, max(0.0, h))
    key = str(auto.get("member_key") or "")
    try:
        m = float(got.get(key)) if key and key != "headroom" else None
    except (TypeError, ValueError):
        m = None
    if m is not None and not math.isnan(m):
        out["headroom"] = min(1.0, max(0.0, m))
        out["member_key"] = key
        terms = {str(x).strip().lower() for x in (auto.get("load_terms") or [])}
        out["load_only"] = str(out.get("limit_by") or "").strip().lower() in terms
    return out


def held_on_gelb(auto: dict, reading: dict) -> bool:
    """Whether the reading is a fresh GELB that holds the allowance where it is."""
    return (str(auto.get("gelb") or "hold") == "hold"
            and reading.get("ampel") == "GELB" and not reading.get("why")
            and not reading.get("load_only"))


def desired(auto: dict, reading: dict) -> int:
    """``floor(headroom x max)``: the size the reading asks for right now."""
    return int(math.floor(float(reading.get("headroom") or 0.0) * int(auto["max"]) + 1e-9))


def in_quiet_window(auto: dict, now: float | None = None) -> bool:
    if not auto.get("quiet_window"):
        return False
    minute = time.localtime(_now() if now is None else now).tm_min
    return int(auto["quiet_from_min"]) <= minute < int(auto["quiet_to_min"])


# -- the ramp ---------------------------------------------------------------------

def _state_file() -> Path:
    from . import wave
    return wave.root() / ".headroom.json"


def _load() -> dict:
    """The stored ramp state; a damaged file is moved aside, not rebuilt
    over (``state_file.read_json_for_write``)."""
    from ..state_file import read_json_for_write
    got, _aside = read_json_for_write(_state_file(), default={},
                                      valid=lambda d: isinstance(d, dict))
    return got


def _save(st: dict) -> None:
    from ..state_file import write_json_atomic
    write_json_atomic(_state_file(), st, ensure_ascii=True, indent=None)


def ramp(auto: dict, reading: dict, st: dict, now: float) -> dict:
    """One ramp step from the stored state ``st``: the new state.

    Down at once to what the reading asks; up by at most ``ramp_step`` once
    ``ramp_every_s`` passed since the last rise, never inside the quiet
    window. A state with no rise yet starts from 0, so the first step is at
    most ``ramp_step`` whatever the headroom."""
    want = desired(auto, reading)
    allowed = max(0, int(st.get("allowed") or 0))
    last_up = float(st.get("last_up") or 0.0)
    if held_on_gelb(auto, reading):
        return {"allowed": allowed, "last_up": last_up, "desired": want,
                "at": now, "decision": "GELB: hold"}
    if want <= allowed:
        allowed, why = want, ("down" if want < allowed else "hold")
    elif in_quiet_window(auto, now):
        why = "quiet window: no rise"
    elif now - last_up >= float(auto["ramp_every_s"]):
        allowed, last_up, why = min(want, allowed + int(auto["ramp_step"])), now, "up"
    else:
        why = f"next rise in {float(auto['ramp_every_s']) - (now - last_up):.0f} s"
    return {"allowed": allowed, "last_up": last_up, "desired": want,
            "at": now, "decision": why}


def allowance(cfg: dict | None = None, now: float | None = None,
              reading: dict | None = None) -> int | None:
    """How many members the host's headroom allows now, or None when off.

    The stored ramp value, lowered at once to what the current reading asks
    (a fall never waits for the tick); never raised here -- only the tick's
    :func:`step` raises it."""
    auto = config(cfg)
    if auto is None:
        return None
    reading = read(auto, now) if reading is None else reading
    stored = max(0, int(_load().get("allowed") or 0))
    if held_on_gelb(auto, reading):
        return stored
    return min(desired(auto, reading), stored)


def step(cfg: dict | None = None, now: float | None = None,
         reading: dict | None = None) -> dict:
    """The tick's ramp step: read, ramp, store. ``{"enabled": False}`` off."""
    auto = config(cfg)
    if auto is None:
        return {"enabled": False}
    now = _now() if now is None else float(now)
    reading = read(auto, now) if reading is None else reading
    old = _load()
    new = ramp(auto, reading, old, now)
    # The ROT alarm's memory lives in the same file; the ramp writes a new
    # dict each tick and would forget it (and so repeat the alarm).
    new.update({k: old[k] for k in _ALARM_KEYS if k in old})
    new["reading"] = {k: reading.get(k) for k in
                      ("ampel", "headroom", "why", "age_s", "root_disk_pct", "limit_by")}
    _save(new)
    return dict(new, enabled=True)


def start_refusal(cfg: dict | None = None, now: float | None = None) -> str:
    """Why the host's headroom refuses a new member now, or "" (also when off)."""
    auto = config(cfg)
    if auto is None:
        return ""
    now = _now() if now is None else float(now)
    reading = read(auto, now)
    full = _tmp_full(cfg)
    if full:
        return full
    if reading["ampel"] == "GELB" and not reading["why"] and not reading.get("load_only"):
        if not held_on_gelb(auto, reading):
            return "host ampel GELB: no new member starts"
        if reading["headroom"] < auto["gelb_start_min"]:
            return (f"host ampel GELB at headroom {reading['headroom']:.2f} "
                    f"(below {auto['gelb_start_min']:.2f}): no replacement starts")
    if reading["why"]:
        return f"host headroom 0: {reading['why']}"
    if in_quiet_window(auto, now):
        return (f"host quiet window (minute {int(auto['quiet_from_min'])}"
                f"-{int(auto['quiet_to_min'])}): no member starts")
    if allowance(cfg, now, reading) <= 0:
        return (f"host headroom {reading['headroom']:.2f} allows no member yet "
                "(the ramp starts at the next tick)")
    return ""


def _tmp_full(cfg: dict | None) -> str:
    """The members' temp file system over its start limit, or "" (also
    when its fill cannot be read)."""
    from . import member_tmp, wave
    cfg = cfg if cfg is not None else wave.settings()
    pct = member_tmp.fill_pct(cfg)
    lim = float(cfg.get("member_tmp_fill_start_pct") or 0.0)
    if pct is None or lim <= 0 or pct < lim:
        return ""
    return (f"the members' temp file system is {pct:.0f} % full "
            f"(member_tmp_fill_start_pct {lim:.0f}): no member starts")


def view(cfg: dict | None = None) -> dict:
    """What ``wave status`` shows: the light, headroom, root disk, size."""
    auto = config(cfg)
    if auto is None:
        return {"enabled": False}
    reading = read(auto)
    st = _load()
    return {"enabled": True, "ampel": reading["ampel"],
            "headroom": reading["headroom"], "why": reading["why"],
            "age_s": reading["age_s"], "root_disk_pct": reading.get("root_disk_pct"),
            "limit_by": reading.get("limit_by"), "max": int(auto["max"]),
            "desired": desired(auto, reading),
            "allowance": min(desired(auto, reading), int(st.get("allowed") or 0)),
            "last_decision": st.get("decision"),
            "quiet_window": in_quiet_window(auto)}


def view_safe() -> dict:
    """:func:`view` for ``wave status``; never raises."""
    try:
        return view()
    except Exception as exc:      # never break status
        return {"error": f"{type(exc).__name__}: {str(exc)[:160]}"}


# -- the member's start -------------------------------------------------------------

def member_env(cfg: dict, run: str, tid: str, env: dict) -> None:
    """What a member's start adds to its environment: its temp folder on the
    local disk (TMPDIR; its caged commands' scratch and pytest's basetemp
    follow) and where its frozen intervals are written, which its own
    wall-clock ceiling does not count (``budget_ledger.paused_s``)."""
    from . import member_tmp
    member_tmp.prepare(cfg, run, tid, env)
    env["DELFIN_PAUSED_S_FILE"] = str(paused_file(run, tid))


def after_spawn(cfg: dict, pid: int) -> dict:
    """The slice properties, set once the member's process is in a scope of
    the swarm slice (so the slice exists); nothing for a process that is not
    (no user service manager, or a start that was not scoped)."""
    if not member_scope(int(pid), str(cfg.get("slice") or "")):
        return {"applied": False, "why": "not in the swarm slice"}
    return apply_slice(cfg)


def silent_min(a: dict, log: Path, now: float | None = None) -> float:
    """Minutes the member's log has not grown, without the time it was
    frozen; 0 while it is frozen (a paused member is not silent) and when
    the log cannot be read."""
    if a.get("frozen_since"):
        return 0.0
    now = time.time() if now is None else float(now)
    try:
        last = Path(log).stat().st_mtime
    except OSError:
        return 0.0
    return (now - last - frozen_overlap(a, last, now)) / 60


# -- the slice ----------------------------------------------------------------------

def _under_test() -> bool:
    return bool(os.environ.get("PYTEST_CURRENT_TEST")
                or os.environ.get("DELFIN_UNDER_TEST_SUITE"))


def _systemctl(*args: str):
    """``systemctl --user`` through the guard's one runner. Under the test
    suite a call that would change a unit that is not a test's own
    (``delfin-test-*``) raises instead of running: a test once stopped the
    live swarm slice."""
    if _under_test():
        units = [a for a in args[1:] if not str(a).startswith("-") and "=" not in str(a)]
        live = [u for u in units if not str(u).startswith("delfin-test-")]
        if live:
            raise RuntimeError(f"systemctl --user {' '.join(args)}: refused under the "
                               f"test suite ({', '.join(live)} is not a test unit)")
    from . import guard        # guard._systemctl: the seam the suite stubs
    return guard._systemctl(*args)


def slice_properties(cfg: dict) -> list[str]:
    """``Key=Value`` for the swarm slice from the settings; an empty
    setting leaves that property alone."""
    out = []
    for key, prop in (("slice_cpu_weight", "CPUWeight"),
                      ("slice_memory_high", "MemoryHigh"),
                      ("slice_memory_max", "MemoryMax")):
        value = cfg.get(key)
        if value not in (None, "", 0):
            out.append(f"{prop}={value}")
    return out


def apply_slice(cfg: dict) -> dict:
    """Set the slice properties (``--runtime``: gone at reboot, set again at
    the next start). Called after a member's scope was started in the slice,
    so the slice exists. Never raises; the answer says what happened."""
    props = slice_properties(cfg)
    name = str(cfg.get("slice") or "")
    if not props or not name:
        return {"applied": False, "why": "nothing to set"}
    try:
        r = _systemctl("set-property", "--runtime", name, *props)
    except Exception as exc:
        return {"applied": False, "why": f"{type(exc).__name__}: {str(exc)[:160]}"}
    ok = getattr(r, "returncode", 1) == 0
    return {"applied": ok, "slice": name, "properties": props,
            "why": "" if ok else str(getattr(r, "stderr", "") or "")[:200]}


# -- the pause ----------------------------------------------------------------------

def _proc_cgroup(pid: int) -> str:
    return Path(f"/proc/{int(pid)}/cgroup").read_text()


def member_scope(pid: int, slice_name: str) -> str:
    """The scope unit the member's process runs in, or "" -- and "" for any
    scope that is not inside the swarm's own slice: nothing outside the
    slice is ever frozen."""
    try:
        text = _proc_cgroup(pid)
    except (OSError, ValueError):
        return ""
    for line in text.splitlines():
        if not line.startswith("0::"):
            continue
        parts = [p for p in line[3:].strip().split("/") if p]
        if (len(parts) >= 2 and parts[-1].endswith(".scope")
                and slice_name and parts[-2] == slice_name):
            return parts[-1]
    return ""


def frozen_overlap(a: dict, since: float, until: float) -> float:
    """Seconds of ``[since, until]`` the member spent frozen: its closed
    intervals plus an open one (``frozen_since``). The stall readers
    subtract this, so a pause is never read as a silence."""
    total = 0.0
    spans = list(a.get("frozen_intervals") or [])
    if a.get("frozen_since"):
        spans.append([float(a["frozen_since"]), until])
    for span in spans:
        try:
            lo, hi = float(span[0]), float(span[1])
        except (TypeError, ValueError, IndexError):
            continue
        total += max(0.0, min(hi, until) - max(lo, since))
    return total


def paused_file(run: str, tid: str) -> Path:
    """The file a member's wall-clock ceiling reads its frozen intervals from
    (JSON ``[[start, end], ...]``, ``budget_ledger.paused_s``)."""
    from . import wave
    return wave.run_dir(run) / f"{tid}.paused_s"


def freeze_member(run: str, tid: str, by: str, why: str,
                  cfg: dict | None = None, now: float | None = None) -> bool:
    """Freeze one live member's scope; record it. False when it could not."""
    from . import wave
    cfg = cfg if cfg is not None else wave.settings()
    now = _now() if now is None else float(now)
    with wave._state_lock(run):
        st = wave.load_state(run)
        a = st["agents"].get(tid)
        if not a or a.get("frozen_since") or not wave.member_alive(a):
            return False
        scope = member_scope(int(a["pid"]), str(cfg.get("slice") or ""))
        if not scope:
            return False
        try:
            r = _systemctl("freeze", scope)
        except Exception:
            return False
        if getattr(r, "returncode", 1) != 0:
            return False
        a["frozen_since"], a["frozen_by"], a["frozen_scope"] = now, by, scope
        wave._save_state(run, st)
    wave.record(run, "frozen", tid, by=by, why=why[:200], scope=scope)
    return True


def thaw_member(run: str, tid: str, why: str, now: float | None = None) -> bool:
    """Thaw one frozen member; close its interval, write its paused seconds."""
    from . import wave
    now = _now() if now is None else float(now)
    with wave._state_lock(run):
        st = wave.load_state(run)
        a = st["agents"].get(tid)
        if not a or not a.get("frozen_since"):
            return False
        scope = str(a.get("frozen_scope") or "")
        if scope and wave.member_alive(a):
            try:
                r = _systemctl("thaw", scope)
            except Exception:
                return False
            if getattr(r, "returncode", 1) != 0:
                return False
        since = float(a.pop("frozen_since"))
        by = a.pop("frozen_by", "")
        a.pop("frozen_scope", None)
        spans = list(a.get("frozen_intervals") or []) + [[since, now]]
        a["frozen_intervals"] = spans[-_KEEP_INTERVALS:]
        a["frozen_s"] = round(float(a.get("frozen_s") or 0.0) + (now - since), 1)
        wave._save_state(run, st)
    try:
        from ..state_file import write_json_atomic
        write_json_atomic(paused_file(run, tid), a["frozen_intervals"],
                          ensure_ascii=True, indent=None)
    except (OSError, TypeError):
        pass
    wave.record(run, "thawed", tid, by=by, why=why[:200],
                frozen_s=round(now - since, 1))
    return True


def _frozen(by: str | None = None) -> list[tuple[str, str, dict]]:
    from . import wave
    out = []
    for run in wave.runs():
        for tid, a in wave.load_state(run)["agents"].items():
            if a.get("frozen_since") and (by is None or a.get("frozen_by") == by):
                out.append((run, tid, a))
    return out


def enforce(members: list[dict], cfg: dict | None = None,
            now: float | None = None) -> dict:
    """The tick's pause step: on ROT freeze every live member, on a fresh
    GRUEN/GELB thaw those ROT froze. A reading that is not fresh changes
    nothing either way (it already holds every start). Members frozen for
    another reason (a full temp folder) are not thawed here."""
    from . import wave
    cfg = cfg if cfg is not None else wave.settings()
    auto = config(cfg)
    if auto is None:
        return {"enabled": False}
    now = _now() if now is None else float(now)
    reading = read(auto, now)
    fresh = reading["age_s"] is not None and abs(reading["age_s"]) <= float(auto["stale_s"])
    did = {"ampel": reading["ampel"], "frozen": [], "thawed": []}
    if fresh and reading["ampel"] == "ROT":
        for m in members:
            if freeze_member(m["run"], m["id"], "rot", "the host watch shows ROT", cfg, now):
                did["frozen"].append(f"{m['run']}/{m['id']}")
        did["rot"] = rot_pause(auto, reading, cfg, now)
    elif fresh and reading["ampel"] in ("GRUEN", "GELB"):
        for run, tid, _a in _frozen("rot"):
            if thaw_member(run, tid, f"the host watch shows {reading['ampel']}", now):
                did["thawed"].append(f"{run}/{tid}")
    return did


#: Where :func:`rot_pause` remembers the episode it last alarmed for.
_ALARM_KEYS = ("rot_alert_for", "rot_alert_at")

#: The watch's fields an alarm quotes, when the reading carries them.
_ROT_FIELDS = ("root_disk_pct", "calc_pool_pct", "psi_io_full", "home_ms", "arc_pct",
               "dstate", "cpu_temp", "nvme_temp")


def rot_pause(auto: dict, reading: dict, cfg: dict, now: float) -> dict:
    """The ROT pause as it stands: how many members it holds and for how long.

    The episode starts at the oldest ROT-frozen member's ``frozen_since``.
    Past ``rot_alert_after_s`` it raises one attention item (and one more
    every 4x that while it lasts): the freeze keeps every place taken and
    starts nothing, and it clears nothing the members did not cause (a full
    root disk, a hot CPU), so a person has to hear of it."""
    held = [(run, tid, float(a["frozen_since"])) for run, tid, a in _frozen("rot")]
    if not held:
        return {"members": 0}
    since = min(t for _r, _t, t in held)
    hours = sum(now - t for _r, _t, t in held) / 3600
    out = {"members": len(held), "min": round((now - since) / 60),
           "member_hours": round(hours, 1), "alerted": False}
    after = float(auto.get("rot_alert_after_s") or 0.0)
    if after <= 0 or now - since < after:
        return out
    st = _load()
    if (st.get("rot_alert_for") == since
            and now - float(st.get("rot_alert_at") or 0.0) < 4 * after):
        return out
    fields = ", ".join(f"{k} {reading[k]}" for k in _ROT_FIELDS
                       if reading.get(k) not in (None, ""))
    try:
        from . import member_tmp
        own = f"{member_tmp.size_bytes(member_tmp.root(cfg)) / 1024 ** 3:.1f} GB"
    except Exception:
        own = "an unknown amount"
    from . import guard
    guard._attention(
        "session_state",
        f"Swarm: {len(held)} member(s) frozen by host ROT for {out['min']} min",
        f"The host watch has shown ROT since "
        f"{datetime.fromtimestamp(since, timezone.utc):%Y-%m-%d %H:%M} UTC "
        f"({fields or 'it names no field'}). The pause keeps every place "
        f"taken and starts nothing: {hours:.1f} member-hours so far. Freezing "
        f"does not clear a cause the members did not make; their own temp "
        f"folders hold {own}. Clear the cause: the next tick on GRUEN or "
        f"GELB thaws them.")
    st["rot_alert_for"], st["rot_alert_at"] = since, now
    _save(st)
    out["alerted"] = True
    return out


def tick_note(host: dict | None) -> str:
    """The tick line's word on the host pause, "" when nothing is held."""
    rot = ((host or {}).get("pause") or {}).get("rot") or {}
    if not rot.get("members"):
        return ""
    return (f"ROT: {rot['members']} member(s) frozen for {rot['min']} min "
            f"({rot['member_hours']} member-hours)")


def tick(members: list[dict], now: float | None = None) -> dict:
    """Everything this module does once per guard tick: the ramp, the
    pause, and the members' temp folders (``member_tmp.tick``). Never
    raises: the host step must never cost the tick its real work."""
    out: dict = {}
    try:
        from . import member_tmp, wave
        cfg = wave.settings()
    except Exception as exc:
        return {"error": f"{type(exc).__name__}: {str(exc)[:200]}"}
    try:
        out["ramp"] = step(cfg, now)
        out["pause"] = enforce(members, cfg, now)
    except Exception as exc:     # the host step must never cost the tick
        out["error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
    try:
        out["tmp"] = member_tmp.tick(members, cfg, now)
    except Exception as exc:
        out["tmp_error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
    return out


__all__ = ["DEFAULTS", "after_spawn", "allowance", "apply_slice", "config", "default_path", "desired",
           "enforce", "freeze_member", "frozen_overlap", "in_quiet_window",
           "member_env", "member_scope", "paused_file", "ramp", "read", "rot_pause",
           "silent_min", "slice_properties", "start_refusal", "step",
           "thaw_member", "tick", "tick_note", "view", "view_safe"]
