#!/usr/bin/env python3
"""_traj_tracks.py — shared three-track branch-progression logic for the
trajectory figures (main Fig. 4 + SI per-metric pages).

The DELFIN study is a THREE-TRACK race:

  * UFF        — force-field baseline build mode
  * Ligand-FF  — construction + ligand-internal molecular-mechanics polish
  * FF-free    — pure construction, no metal force field (the default build
                 mode and the recovery / PT3 / iteration line)

Every benchmark pool is produced under exactly one of these three build modes.
The pool's *name* usually, but not always, carries an explicit token. This
module assigns each archive to its track from the name + a small explicit
override table, and produces, per track, the ordered branch progression
(commit-time order) used as the x-axis.

Design choices (all honest, documented for the SI):
  * Track from explicit tokens first (``uff`` / ``ligand`` / ``fffree`` /
    ``fff``), then an override table for the few production pools whose names
    dropped the token, then the *dominant convention*: an unlabelled genuine
    benchmark pool is an FF-free construction-line pool (FF-free is the default
    build mode), so it joins the FF-free progression.
  * Non-branch artifacts (CCDC reference sets, ablations, equal-n comparison
    helpers, duplicates, tiny smoke/test pools, organic side-experiments) are
    EXCLUDED from the branch lines — they are not steps of any track's
    development.
  * x-axis = per-track ordinal position in commit-time order (0,1,2,...), NOT
    calendar date, so the three independent progressions are read as three
    separate development curves instead of piling on shared dates.
  * NaN / missing points are dropped (a metric panel only shows the
    tracks/points where that metric was genuinely measured).
  * HEAD = the current FF-free HEAD commit; it is always the right-most point
    of the FF-free line.
"""
from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import os
import re
import subprocess

DELFIN = _paper_path("ComPlat/DELFIN")

# Current FF-free HEAD commit (right-most tip of the FF-free line). Its 50k
# voll-pool may still be computing; if no calibrated measurement for it exists
# yet, the renderer places HEAD on the most recent FF-free point and annotates
# "HEAD (pending 50k)" rather than fabricating a value.
HEAD_COMMIT = "0121834"

# --- exclusion: archives that are NOT steps of any track's development -------
# CCDC reference sets, ablations, equal-n "eqn-after" comparison helpers,
# duplicates, organic side-experiments, tiny test pools, SI helper exports.
_EXCLUDE_RE = re.compile(
    r"(^CCDC|_reference|^test_|^c3[a-z]_m$|^si_[a-z0-9]+$|_duplicates_|"
    r"ablation|^WIP-organic|jitter|-eqn-after$|repsmoke|^agent2|"
    r"equal-n-vs|mock_backup)",
    re.I,
)

# Branch-milestone file-count threshold. The decisive, comparison-grade
# measurements DELFIN uses for verdicts are the full voll-pools (n in the
# 5k-11k range). Smoke-500 checkpoints are intermediate probes, not branch
# milestones, so the development lines are drawn over the voll-pool milestones
# only — this keeps each track a readable progression rather than a dense
# cloud of every probe. (Set via DELFIN_TRAJ_MIN_N to override.)
_MIN_N = int(os.environ.get("DELFIN_TRAJ_MIN_N", "5000"))

# --- explicit track overrides for production pools whose names dropped the ----
# build-mode token. Matched as substrings (case-insensitive), with the
# equal-n comparison pools already removed by _EXCLUDE_RE above.
_UFF_TOKENS = (
    "chelate_reject_collapsed", "chelate_bite", "chelate-bite",
    "chelate-reject-collapsed", "wip-head-cb-", "wip-head-crc-",
    "2792332-aromatic-symmetry",  # golden-uff production voll-pool
)
_FFFREE_TOKENS = (
    "highcn", "wip-head-cn3", "wip-iter32", "wip-g15", "g15b-vollpool",
    "v2lib-construction", "race-full-stack", "full7-vollpool", "full7-merged",
    "merged-stack", "fullstack-vollpool", "full9-fblock",
)

_HASH_RE = re.compile(r"^([0-9a-f]{7,40})$")
_ct_cache: dict[str, int | None] = {}


def _commit_time(token: str):
    """Unix commit time for a git short-hash via the DELFIN repo, else None."""
    if token in _ct_cache:
        return _ct_cache[token]
    out = None
    if _HASH_RE.match(token):
        try:
            r = subprocess.run(
                ["git", "-C", DELFIN, "show", "-s", "--format=%ct", token],
                capture_output=True, text=True, timeout=10)
            if r.returncode == 0 and r.stdout.strip():
                out = int(r.stdout.strip())
        except Exception:
            out = None
    _ct_cache[token] = out
    return out


def _token(archive: str) -> str:
    s = archive
    for pre in ("pools_", "smokes_"):
        if s.startswith(pre):
            s = s[len(pre):]
    return s.split("-")[0].split("_")[0]


def classify(archive: str) -> str | None:
    """Return 'uff' | 'ligandff' | 'fffree', or None if the archive is not a
    branch-development step (excluded artifact)."""
    if _EXCLUDE_RE.search(archive):
        return None
    s = archive.lower()
    # explicit build-mode tokens
    if "ligand" in s:
        return "ligandff"
    if any(t in s for t in _UFF_TOKENS):
        return "uff"
    if "uff" in s:
        return "uff"
    if "fffree" in s or re.search(r"(^|[_-])fff", s):
        return "fffree"
    if any(t in s for t in _FFFREE_TOKENS):
        return "fffree"
    # dominant convention: an unlabelled genuine benchmark pool is an FF-free
    # construction-line pool (FF-free is the default build mode).
    return "fffree"


_ITER_RE = re.compile(r"iter(\d+)(?:\.(\d+))?", re.I)


def _recovery_rank(archive: str) -> float:
    """Best-effort chronological rank within the recent recovery/iteration
    line (archives whose leading token is not a resolvable git hash, all
    mtime-dated to the same day). Parses iterN.M markers so iter8.10 sorts
    after iter8.4; unparseable recovery pools keep a small base rank so they
    precede the explicit-iter pools but stay deterministic by name."""
    m = _ITER_RE.search(archive)
    if m:
        major = int(m.group(1))
        minor = int(m.group(2)) if m.group(2) else 0
        return float(major) + minor / 1000.0
    return -1.0


def sort_key(archive: str, date_str: str):
    """Commit-time-based ordering key for branch progression.

    Resolvable git-hash archives sort first by commit time. The recent
    recovery/iteration line (unresolvable tokens, all mtime-dated the same day)
    sorts after, ordered by parsed iterN.M then date then name. HEAD always
    sorts last so it is the right-most tip.
    """
    if is_head(archive):
        return (3, 0.0, "", archive)
    ct = _commit_time(_token(archive))
    if ct is not None:
        return (0, float(ct), "", archive)
    # recovery / iteration line: order by parsed iter number, then date, name
    return (1, _recovery_rank(archive), date_str, archive)


def is_head(archive: str) -> bool:
    return archive.startswith(HEAD_COMMIT) or _token(archive) == HEAD_COMMIT


def head_measured(archives) -> bool:
    """True if any archive is the HEAD commit's own measurement."""
    return any(is_head(a) for a in archives)


# Track display table: (colour, label, zorder, marker)
def track_table():
    OI_BLUE = "#0072B2"      # UFF
    OI_BLU_GREEN = "#009E73"  # Ligand-FF
    OI_VERM = "#D55E00"      # FF-free
    from collections import OrderedDict
    return OrderedDict([
        ("uff",      (OI_BLUE,      "UFF (force-field baseline)",        2, "o")),
        ("ligandff", (OI_BLU_GREEN, "Ligand-FF (construction + polish)", 3, "s")),
        ("fffree",   (OI_VERM,      "FF-free (construction only)",       4, "D")),
    ])


def build_progressions(metric_points, min_n: int | None = None):
    """Given the list of trajectory points for ONE metric, return per-track
    ordered branch progressions of *measured* points only.

    metric_points: list of dicts with keys archive, date, value (NaN-able), n.
    Returns: dict track -> list of (x_index, value, archive, is_head_flag),
    where x_index is the per-track ordinal position (0..k-1) in branch order.
    NaN / missing values are dropped, excluded artifacts are dropped, and only
    branch milestones with n >= min_n (voll-pool grade) are kept.
    """
    if min_n is None:
        min_n = _MIN_N
    # group measured points by track, keyed by archive (dedup: keep last seen)
    per_track: dict[str, dict] = {"uff": {}, "ligandff": {}, "fffree": {}}
    for p in metric_points:
        v = p.get("value")
        if v is None:
            continue
        if (p.get("n") or 0) < min_n:
            continue
        tr = classify(p["archive"])
        if tr is None:
            continue
        per_track[tr][p["archive"]] = (p["date"], v)

    out: dict[str, list] = {}
    for tr, amap in per_track.items():
        if not amap:
            out[tr] = []
            continue
        ordered = sorted(amap.items(),
                         key=lambda kv: sort_key(kv[0], kv[1][0]))
        series = []
        for i, (arch, (_d, v)) in enumerate(ordered):
            series.append((i, v, arch, is_head(arch)))
        out[tr] = series
    return out
