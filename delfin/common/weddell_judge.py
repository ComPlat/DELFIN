"""The WEDDELL structure judge for the dashboard and the agent.

One entry, :func:`judge_xyz`, used by the dashboard's WEDDELL check and by
the agent's ``weddell_judge`` tool: xyz text (one frame or a multi-frame
ensemble) and an optional SMILES in, a compact JSON-ready record out.

The judge itself is :mod:`delfin.weddell.eye` -- ``full`` (the whole
calibrated battery on one structure) and ``coverage`` (isomers built vs. the
Polya count over an ensemble) -- and nothing here changes how it judges. It
runs in a child process, the way the dashboard runs MANTA: a slow judge can
be stopped at its time limit, the judge configuration reaches the child only
and never the calling process, and the memory of the detector battery goes
back to the system when the child exits.

Each frame is written to a temporary file of its own whose name carries no
reference id, so a run never picks a SMILES out of a configured pool by file
name: the SMILES is the one given, or none.

A large ensemble (a Molassembler build of one Cd complex gave 2128 frames) is
judged frame by frame in a few worker children side by side, never in one
child with one time limit. Each frame's full reading depends on that frame
alone (the judge reads frame 0 of the file it is given), so the frames are
split into chunks, judged apart and put back in their order: the record is
the serial run's, frame for frame. What needs every frame together -- the
isomer count of ``coverage`` -- stays one child over the whole ensemble. A
geometry that repeats is judged once; with a :class:`JudgeCache` a frame
judged before is not judged again. A child that gives no answer on a frame
within its limit (never under 600 s of CPU time -- a child that only waits,
for a disk or a core, uses none, so the machine's load decides nothing; ten
times that in wall-clock seconds stops a child blocked for good) is stopped,
that frame is reported and the rest of its chunk goes on in a fresh child; a
chunk that fails costs its own frames only. Every frame not judged gets one
more try at the end, alone in a fresh child with twice the limit; a frame a
limit still leaves unjudged makes the record carry ``deadline_cut``.
How many workers: :func:`worker_policy` (at most two, under ``nice``, on a
cluster login node).
"""

from __future__ import annotations

import collections
import hashlib
import json
import math
import os
import queue
import re
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

__all__ = [
    "MODES",
    "CONFIGS",
    "best_config",
    "resolve_config",
    "config_env",
    "xyz_frames",
    "judge_xyz",
    "compact_record",
    "JudgeCache",
    "worker_policy",
    "frame_timeout",
    "coverage_timeout",
    "STOPPED",
]

#: What the judge can be asked: the whole battery on each frame, or the
#: isomer count over the ensemble.
MODES: Tuple[str, ...] = ("full", "coverage")
#: ``default`` is the judge as installed -- the same as ``delfin weddell`` on
#: the command line in this environment. ``paper_2026`` adds the judge
#: switches of the MANTA/WEDDELL paper (delfin/weddell/configs/paper_2026.env).
#: ``best_2026_12`` is ``paper_2026`` plus the checks after the paper measured
#: better than it (delfin/weddell/configs/best_2026_12.env).
#: ``best`` is whichever of them :func:`best_config` names.
CONFIGS: Tuple[str, ...] = ("best", "default", "paper_2026", "best_2026_12")
#: The least time one frame, or the isomer count of an ensemble, is given
#: before its child is stopped: what one child had before the frames were
#: judged in parallel. A fixed limit a caller names (the agent tool names its
#: own) is one child's limit instead.
DEFAULT_TIMEOUT = 600

#: Fewest frames worth a worker of their own: a child spends about five
#: seconds importing the judge before it judges anything.
MIN_CHUNK = 16
#: Most frames one chunk (one child) holds: enough that the seconds a child
#: spends importing the judge are paid rarely, few enough that the chunks
#: share out evenly over the workers.
CHUNK_FRAMES = 64
#: Most workers chosen without being asked (a setting may ask for more).
MAX_DEFAULT_WORKERS = 16
#: Most workers on a cluster login node, whatever is asked: the node is shared
#: and DELFIN's own processes there keep to a few cores (delfin.hpc_guard).
LOGIN_NODE_WORKERS = 2
#: The niceness the workers run with on a login node.
LOGIN_NODE_NICE = 10
#: The setting that names the number of workers.
WORKERS_ENV = "DELFIN_WEDDELL_WORKERS"
#: A child may go this long to start plus this long per frame without an
#: answer (never less than DEFAULT_TIMEOUT) before its frame counts as stuck:
#: the child is stopped, that frame is reported as not judged and the rest of
#: its chunk goes on in a fresh child. The isomer count of ``coverage`` may
#: take this long to start plus this long per frame of the ensemble.
CHUNK_BASE_SECONDS = 120.0
SECONDS_PER_FRAME = 30.0
COVERAGE_SECONDS_PER_FRAME = 2.0
#: What a frame not judged because the run was stopped says.
STOPPED = "stopped on request"
#: Judge children of one run that may hang while starting (before they have
#: imported the judge) before the run gives up: the frames not yet tried are
#: then reported as :data:`NOT_TRIED`, with one note. A frame that hangs
#: costs only itself and never counts here.
MAX_SILENT_CHILDREN = 4
#: What a frame never tried, because the judge stopped answering, says.
NOT_TRIED = "not judged (the judge stopped answering)"
#: Seconds a child may take to end after it said it is done.
DONE_GRACE_SECONDS = 5.0
#: The idle limit of a child (and its limit to start) counts the CPU seconds
#: its process tree used since its last word
#: (:func:`delfin.common.manta_build.process_tree_cpu_seconds`), not seconds
#: of the wall clock: a child that waits -- for a disk that stalls, for a core
#: on a loaded machine -- uses none, so whether a frame is judged no longer
#: depends on the machine's load.  A child that uses no CPU at all for this
#: many times the limit in wall-clock seconds (blocked in I/O, deadlocked) is
#: stopped too, and its error says it was this backstop.  Without ``/proc``
#: the limit is the wall clock, as before.
WALL_BACKSTOP_FACTOR = 10.0
#: Seconds between two readings of a child's CPU time.
CPU_POLL_SECONDS = 1.0
#: A frame not judged gets one more try at the end of the run, alone in a
#: fresh child, with this many times the limit.
RETRY_LIMIT_FACTOR = 2.0
#: Readings a :class:`JudgeCache` keeps in memory, and on disk, by default.
CACHE_ENTRIES = 20000
DISK_CACHE_ENTRIES = 200000
#: Every worker computes on one thread: N workers are N cores, not N x all.
_THREAD_ENV = {"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
               "OPENBLAS_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
               "VECLIB_MAXIMUM_THREADS": "1"}
#: A repeated geometry is judged once (a switch for the test that compares).
_DEDUP = True

_MARKER = "__WEDDELL_RESULT__"
#: One answer, written by the child as soon as a frame is judged.
_ONE = "__WEDDELL_ONE__"
#: The child has judged every file it was given.
_DONE = "__WEDDELL_DONE__"
#: The child has imported the judge and starts on its first frame.
_READY = "__WEDDELL_READY__"
#: The delfin source files the child loaded (asked for by a test of the cache key).
_MODULES = "__WEDDELL_MODULES__"
#: The id under which the given SMILES reaches the judge. The eye reads a
#: token without any of ``=#()[]`` as a reference id, so a plain SMILES such
#: as ``CCO`` handed over literally would be looked up and lost; handed over
#: as this id in a one-line pool of the child's own, every SMILES arrives.
_INPUT_ID = "weddelljudgeinput"
#: Crystal folders are never read here: these readings are reference-free.
_CRYSTAL_ENV = ("WEDDELL_CRYSTAL_DIR", "EYE_CCDC_DIR")
_NO_SMILES_FULL = ("no SMILES given: the checks that need the molecular graph "
                   "(SMILES topology and SMILES-exact geometry, stereo, "
                   "metal-donor bond loss, ...) were skipped")
_NO_SMILES_COVERAGE = ("no SMILES given: without the SMILES there is no "
                       "theoretical (Polya) isomer count, only the built "
                       "isomers are counted")


def _config_env_file(name: str) -> Path:
    """The shipped ``configs/<name>.env`` of a named judge configuration."""
    import delfin.weddell as _weddell
    return Path(_weddell.__file__).resolve().parent / "configs" / f"{name}.env"


def best_config() -> str:
    """The best judge configuration DELFIN ships -- the ONE place that names it.

    Every entry point that promises "the best WEDDELL" reads it here: the
    dashboard's WEDDELL CHECK and SORT FRAMES, and the agent's ``weddell_judge``
    tool by default (``config="best"``). ``delfin weddell`` on the command line
    keeps the judge as installed.

    Today it is ``best_2026_12``: the judge the MANTA/WEDDELL paper validated
    (``paper_2026``) plus the five checks after the paper that were measured
    better than it on crystal structures and built frames -- the polyhedron of a
    four-coordinate d8/d10 centre against its d-electron count
    (``WEDDELL2_DCOUNT_POLY``), methyl groups read from the SMILES graph
    (``WEDDELL_METHYL_BY_GRAPH``), the readings a chemist makes before calling
    a real structure broken (``WEDDELL2_FALSEALARM2``), the pyramidality ceiling of a
    nitrogen from its chemical class (``WEDDELL2_SP2N``) and the detectors' embedded
    statistics read from the shipped COD table (``WEDDELL_COD_RECAL``) -- and three switches that leave every crystal
    finding as it is: one bond graph per frame shared by the checks
    (``WEDDELL2_FAST_PREFILTER``, same verdicts, faster), plane fits that do
    not depend on the frame's orientation (``WEDDELL2_ORIENT_INVARIANT``), and the per-coordinate
    COD crystal likelihood (``WEDDELL2_COD_LIKELIHOOD``, the shipped COD table), a score that orders
    SORT FRAMES and the funnel after the hard verdict and changes no verdict; and
    the stereo check reading a frame through its bond graph instead of its file
    order (``WEDDELL_STEREO_GRAPHMAP``, measured better on crystal structures).
    The terminal-hydride axis (``WEDDELL2_TERMINAL_HYDRIDE``) is on in the package
    itself since 02.01.2027 (the user's decision); ``paper_2026`` opts out of it, so
    the paper judge reads as the paper did, and ``best_2026_12`` turns it back on.
    ``default`` leaves most of its checks off,
    only so that an unconfigured run stays byte-identical to the historical (the
    terminal-hydride axis aside) defaults; on the shipped examples ``paper_2026`` finds defects ``default``
    misses (a thiolate linear at the metal, H atoms 1.97 A from a non-bonded Se).

    RULE: a configuration -- including an optional check added after the paper
    (``WEDDELL2_*``, off by default unless the user decides otherwise, as for the
    terminal-hydride axis) -- enters here only after it has been
    MEASURED better than the one it replaces (no more false alarms on the crystal
    structures, more real defects found), or by the user's decision, and then by
    changing this definition alone: no widget, no tool default and no test of an
    entry point has to follow. tests/test_weddell_judges_any_structure.py pins that.
    """
    return "best_2026_12"


def resolve_config(config: Optional[str] = "default") -> str:
    """The configuration *config* names: ``best`` is :func:`best_config`'s.

    An unknown name raises ``ValueError``.
    """
    name = str(config or "default").strip()
    if name not in CONFIGS:
        raise ValueError(f"unknown judge configuration {config!r}; "
                         f"choose one of {', '.join(CONFIGS)}")
    return best_config() if name == "best" else name


def config_env(config: str = "default") -> Dict[str, str]:
    """The environment a judge configuration adds to the child, as a dict.

    ``default`` adds nothing. Every other name reads the shipped
    ``configs/<name>.env`` (``NAME=VALUE`` lines; comments and empty
    values are skipped). ``best`` is the one :func:`best_config` names. An
    unknown name raises ``ValueError``.
    """
    name = resolve_config(config)
    if name == "default":
        return {}
    out: Dict[str, str] = {}
    for raw in _config_env_file(name).read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        if key.strip() and value.strip():
            out[key.strip()] = value.strip()
    return out


def _is_atom_row(parts: Sequence[str]) -> bool:
    if len(parts) < 4 or not parts[0][:1].isalpha():
        return False
    try:
        float(parts[1]), float(parts[2]), float(parts[3])
    except ValueError:
        return False
    return True


def xyz_frames(text: str) -> List[Tuple[str, List[str]]]:
    """The frames of an xyz text as ``[(comment, atom_rows), ...]``.

    A text that starts with an atom count is read block by block (count,
    comment, that many rows). A text of bare atom rows -- what the dashboard's
    box holds after an edit -- is one frame with an empty comment. Each row is
    ``"<symbol> <x> <y> <z>"``; anything else on a row is dropped.
    """
    lines = str(text or "").strip().splitlines()
    head = lines[0].split() if lines else []
    if not (len(head) == 1 and head[0].isdigit()):
        rows = [" ".join(p[:4]) for p in (ln.split() for ln in lines) if _is_atom_row(p)]
        return [("", rows)] if rows else []
    frames: List[Tuple[str, List[str]]] = []
    i = 0
    while i < len(lines):
        head = lines[i].split()
        if not (len(head) == 1 and head[0].isdigit()):
            i += 1
            continue
        n = int(head[0])
        comment = lines[i + 1].strip() if i + 1 < len(lines) else ""
        block = [ln.split() for ln in lines[i + 2:i + 2 + n]]
        rows = [" ".join(p[:4]) for p in block if _is_atom_row(p)]
        if n and len(rows) == n:
            frames.append((comment, rows))
        i += 2 + n
    return frames


def _xyz_block_text(comment: str, rows: Sequence[str]) -> str:
    return f"{len(rows)}\n{comment}\n" + "\n".join(rows) + "\n"


def _write_frames(folder: Path, frames: Sequence[Tuple[str, List[str]]], *,
                  one_file: bool) -> List[Path]:
    """The frames as xyz files in *folder*: one file per frame, or one ensemble file."""
    if one_file:
        target = folder / "ensemble.xyz"
        target.write_text("".join(_xyz_block_text(c, r) for c, r in frames),
                          encoding="utf-8")
        return [target]
    paths = []
    for k, (comment, rows) in enumerate(frames):
        target = folder / f"frame{k:05d}.xyz"
        target.write_text(_xyz_block_text(comment, rows), encoding="utf-8")
        paths.append(target)
    return paths


def _isomer_axis(gt: Any) -> Dict[str, Any]:
    if not isinstance(gt, dict):
        return {}
    keys = ("verdict", "n_frames", "n_built_distinct", "n_theory", "gap",
            "dedup_method", "metal", "cn", "donor_multiset", "geoms_considered",
            "n_theory_per_geom", "multi_metal", "error")
    return {k: gt[k] for k in keys if k in gt}


def compact_record(raw: Dict[str, Any], mode: str, symbols: Sequence[str] = (),
                   max_findings: Optional[int] = None) -> Dict[str, Any]:
    """The record a person or a model reads, from one raw judge answer.

    ``full``: realism_score, gate_score, n_findings, n_hard and the findings
    (type, where, detail, severity, hard, atoms and the atoms named as
    ``<symbol><zero-based index>``, the convention of ``where``), hard
    findings first, then by severity; ``max_findings`` keeps that many and
    says how many were left out. ``coverage``: the built isomers against the
    Polya count. Both carry the group-theoretic axis as ``isomers``.
    """
    if "error" in raw and len(raw) == 1:
        return {"error": raw["error"]}
    if mode == "coverage":
        return {"n_frames": raw.get("n_frames"),
                "n_distinct_coord_isomers": raw.get("n_distinct_coord_isomers"),
                "isomers": _isomer_axis(raw.get("group_theoretic"))}
    names = list(symbols)
    findings = []
    for f in raw.get("findings") or []:
        atoms = [int(a) for a in (f.get("atoms") or []) if isinstance(a, int)]
        rec = {
            "type": f.get("type"), "where": f.get("where"),
            "detail": f.get("detail"), "severity": f.get("severity"),
            "hard": bool(f.get("hard")), "atoms": atoms,
            "atom_names": [f"{names[a]}{a}" if 0 <= a < len(names) else str(a)
                           for a in atoms],
        }
        # w33 hook: the reader's explain/why, behind WEDDELL2_EXPLAIN (bench/explain).
        from delfin.weddell.bench.explain import explain_enabled, explain_finding
        if explain_enabled():
            rec["explain"] = explain_finding(f, names)
        findings.append(rec)
    findings.sort(key=lambda f: (not f["hard"], -float(f["severity"] or 0.0)))
    out: Dict[str, Any] = {
        "realism_score": raw.get("realism_score"),
        "gate_score": raw.get("gate_score"),
        "n_findings": raw.get("n_findings", len(findings)),
        "n_hard": raw.get("n_hard"),
        "n_atoms": raw.get("n_atoms"),
        "findings": findings,
        "isomers": _isomer_axis(raw.get("group_theoretic")),
    }
    if "cod_coord_score" in raw:             # only with WEDDELL2_COD_LIKELIHOOD=1 (full_verdict)
        out["cod_coord_score"] = raw["cod_coord_score"]
    if "cod_fine" in raw:                    # only with WEDDELL2_FINE_ORDER=1 (full_verdict)
        out["cod_fine"] = raw["cod_fine"]
    if max_findings is not None and len(findings) > max_findings:
        out["findings"] = findings[:max(0, int(max_findings))]
        out["findings_not_shown"] = len(findings) - len(out["findings"])
    return out


#: What the judge child inherits: the system basics by name and the judge's
#: own knobs by prefix. Nothing else -- no API key or token reaches it.
_CHILD_ENV_NAMES = frozenset((
    "PATH", "HOME", "USER", "LOGNAME", "LANG", "LANGUAGE", "TZ", "TMPDIR", "TMP", "TEMP",
    "SYSTEMROOT", "COMSPEC", "LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH", "CONDA_PREFIX",
    "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "XTBPATH", "XTBHOME",
))
_CHILD_ENV_PREFIXES = ("LC_", "DELFIN_", "WEDDELL_", "WEDDELL2_", "EYE_", "XTB_", "CONF_", "COD_")
#: Crystal-reference knobs stay out (these readings are reference-free), and
#: so does any name shaped like a credential, even under a judge prefix.
_CHILD_ENV_DROP_PREFIXES = ("CSD_", "CCDC_", "CRYSTAL_")
_CREDENTIAL_PARTS = ("KEY", "TOKEN", "SECRET", "PASSWORD", "PASSWD", "CREDENTIAL", "AUTH")


def _child_may_inherit(name: str) -> bool:
    upper = name.upper()
    if name in _CRYSTAL_ENV or upper.startswith(_CHILD_ENV_DROP_PREFIXES):
        return False
    if any(part in upper for part in _CREDENTIAL_PARTS):
        return False
    return upper in _CHILD_ENV_NAMES or upper.startswith(_CHILD_ENV_PREFIXES)


def _judge_child_env(config: str) -> Dict[str, str]:
    from delfin.common.manta_build import HASH_SEED
    import delfin
    env = {k: v for k, v in os.environ.items() if _child_may_inherit(k)}
    env.update(config_env(config))
    env["PYTHONHASHSEED"] = HASH_SEED
    # The child judges with the same DELFIN as this process, not whichever
    # one the interpreter would find first.
    root = str(Path(delfin.__file__).resolve().parent.parent)
    env["PYTHONPATH"] = os.pathsep.join(
        [root] + [p for p in env.get("PYTHONPATH", "").split(os.pathsep) if p])
    return env


def _crystal_tables_used(env: Dict[str, str]) -> Dict[str, Any]:
    """The crystal-derived tables the judge child reads (its environment ``env``):
    shipped COD, the crystal-tables folder or a variable (docs/crystal_tables.md)."""
    try:
        from delfin.crystaltables import tables_provenance
        return tables_provenance(dict(env))
    except Exception as exc:  # noqa: BLE001 - the record never stops a reading
        return {"error": f"{type(exc).__name__}: {exc}"}


def _cpu_count() -> int:
    """The cores this process may use (its affinity, e.g. a SLURM allocation)."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return max(1, os.cpu_count() or 1)


def _on_login_node() -> bool:
    """Whether this is a cluster login node. Without an answer: yes -- a shared
    login node judged with a machine's worth of workers is the harm to avoid."""
    try:
        from delfin import hpc_guard
        return bool(hpc_guard.on_login_node())
    except Exception:  # noqa: BLE001 - fail closed: two workers under nice
        return True


def worker_policy(n_frames: int, requested: Optional[int] = None,
                  env: Optional[Dict[str, str]] = None) -> Dict[str, Any]:
    """How many worker children judge *n_frames* frames: ``{workers, nice, login_node}``.

    *requested* (a dashboard or command-line option), else the setting
    ``DELFIN_WEDDELL_WORKERS``, else ``min(16, cores // 4)`` and no more than
    the frames fill with :data:`MIN_CHUNK` each. Never more than the frames.
    On a cluster login node (``delfin.hpc_guard.on_login_node``; when that
    cannot tell, the machine counts as one) at most
    :data:`LOGIN_NODE_WORKERS`, whatever is asked, at niceness
    :data:`LOGIN_NODE_NICE`.
    """
    env = os.environ if env is None else env
    n = max(1, int(n_frames or 0))
    asked = requested
    if asked is None:
        raw = str(env.get(WORKERS_ENV, "") or "").strip()
        try:
            asked = int(raw) if raw else None
        except ValueError:
            asked = None
    if asked is not None and int(asked) >= 1:
        workers = int(asked)
    else:
        workers = min(MAX_DEFAULT_WORKERS, max(1, _cpu_count() // 4))
        workers = min(workers, max(1, math.ceil(n / MIN_CHUNK)))
    login = _on_login_node()
    if login:
        workers = min(workers, LOGIN_NODE_WORKERS)
    return {"workers": max(1, min(workers, n)),
            "nice": LOGIN_NODE_NICE if login else 0, "login_node": login}


def frame_timeout(seconds_per_frame: Optional[float] = None) -> float:
    """CPU seconds a child may use without an answer before its frame counts as stuck."""
    per = SECONDS_PER_FRAME if seconds_per_frame is None else float(seconds_per_frame)
    return max(float(DEFAULT_TIMEOUT), CHUNK_BASE_SECONDS + per)


def coverage_timeout(n_frames: int, seconds_per_frame: Optional[float] = None) -> float:
    """The time limit of the isomer count over *n_frames* frames."""
    per = COVERAGE_SECONDS_PER_FRAME if seconds_per_frame is None else float(seconds_per_frame)
    return max(float(DEFAULT_TIMEOUT), CHUNK_BASE_SECONDS + per * max(1, int(n_frames)))


#: File systems a cache file should not live on: SQLite's locking (and its
#: write-ahead log) is not reliable there, and every write is a metadata
#: operation on a shared server.
_NETWORK_FS = frozenset({"nfs", "nfs4", "lustre", "cifs", "smb3", "smbfs", "gpfs",
                         "beegfs", "ceph", "fuse.ceph", "glusterfs", "fuse.glusterfs",
                         "fuse.sshfs", "afs", "panfs", "wekafs"})


def _network_fs_of(path: Path, mounts: Optional[str] = None) -> Optional[str]:
    """The network file system *path* lies on, or ``None``: from /proc/mounts
    (or the text *mounts* in its format)."""
    try:
        target = str(Path(path).resolve())
        best, kind = "", None
        text = Path("/proc/mounts").read_text() if mounts is None else mounts
        for line in text.splitlines():
            parts = line.split()
            if len(parts) < 3:
                continue
            point = parts[1].replace("\\040", " ")
            inside = target == point or target.startswith(point.rstrip("/") + "/")
            # Mounts stacked on one point (autofs, then nfs4): the last wins.
            if inside and len(point) >= len(best):
                best, kind = point, parts[2]
        return kind if kind in _NETWORK_FS else None
    except OSError:
        return None


class JudgeCache:
    """Readings already made, by frame, SMILES, judge configuration and code.

    In memory, the most recent *max_entries* (the dashboard keeps one per
    editor, so WEDDELL CHECK pressed again, SORT FRAMES after it or a step to
    a frame judged before judges nothing again); with *path* also in an
    SQLite file (the command line's ``--cache-dir``), at most
    *max_disk_entries* readings, the oldest dropped first. Put that file on a
    local disk (``$TMPDIR``, ``~/.cache``), not on Lustre or NFS: a network
    file system is detected from /proc/mounts and said in :attr:`warning`
    (and the write-ahead log is not used there). Only readings are kept, never
    a failure: a time limit hit once may not be hit again. The key holds the
    judge's code, its settings and its libraries, so a reading made by other
    code is never served (:func:`_code_fingerprint`).
    """

    def __init__(self, max_entries: int = CACHE_ENTRIES, path: Optional[Path] = None,
                 max_disk_entries: int = DISK_CACHE_ENTRIES):
        self.max_entries = max(1, int(max_entries))
        self.max_disk_entries = max(1, int(max_disk_entries))
        self._memory: "collections.OrderedDict[str, str]" = collections.OrderedDict()
        self._lock = threading.Lock()
        self._db = None
        self.warning: Optional[str] = None
        if path is not None:
            import sqlite3
            path = Path(path)
            path.parent.mkdir(parents=True, exist_ok=True)
            network = _network_fs_of(path.parent)
            if network:
                self.warning = (f"the WEDDELL cache {path} is on a network file system "
                                f"({network}); keep it on a local disk ($TMPDIR, ~/.cache)")
            self._db = sqlite3.connect(str(path), timeout=30, check_same_thread=False)
            if not network:
                self._db.execute("PRAGMA journal_mode=WAL")
            self._db.execute("CREATE TABLE IF NOT EXISTS readings "
                             "(key TEXT PRIMARY KEY, value TEXT NOT NULL)")
            self._db.commit()

    def __len__(self) -> int:
        return len(self._memory)

    def __enter__(self) -> "JudgeCache":
        return self

    def __exit__(self, *exc) -> None:
        self.close_disk()

    def close_disk(self) -> None:
        """Close the cache file (the memory stays usable)."""
        with self._lock:
            if self._db is not None:
                try:
                    self._db.close()
                finally:
                    self._db = None

    def __del__(self):
        try:
            self.close_disk()
        except Exception:  # noqa: BLE001 - at interpreter exit anything goes
            pass

    def disk_entries(self) -> int:
        with self._lock:
            if self._db is None:
                return 0
            return int(self._db.execute("SELECT COUNT(*) FROM readings").fetchone()[0])

    def _remember(self, key: str, text: str) -> None:
        self._memory[key] = text
        self._memory.move_to_end(key)
        while len(self._memory) > self.max_entries:
            self._memory.popitem(last=False)

    def get(self, key: str) -> Optional[Dict[str, Any]]:
        with self._lock:
            text = self._memory.get(key)
            if text is not None:
                self._memory.move_to_end(key)
            elif self._db is not None:
                row = self._db.execute("SELECT value FROM readings WHERE key = ?",
                                       (key,)).fetchone()
                if row:
                    text = row[0]
                    self._remember(key, text)
        return None if text is None else json.loads(text)

    def put_many(self, items: Sequence[Tuple[str, Dict[str, Any]]]) -> None:
        texts = [(key, json.dumps(value, default=str)) for key, value in items]
        with self._lock:
            for key, text in texts:
                self._remember(key, text)
            if self._db is not None and texts:
                # INSERT OR REPLACE gives the row a new, highest rowid: the
                # lowest rowids are the oldest readings.
                self._db.executemany("INSERT OR REPLACE INTO readings VALUES (?, ?)", texts)
                n = int(self._db.execute("SELECT COUNT(*) FROM readings").fetchone()[0])
                if n > self.max_disk_entries:
                    self._db.execute("DELETE FROM readings WHERE rowid IN (SELECT rowid FROM "
                                     "readings ORDER BY rowid LIMIT ?)",
                                     (n - self.max_disk_entries,))
                self._db.commit()

    def put(self, key: str, value: Dict[str, Any]) -> None:
        self.put_many([(key, value)])


# ----------------------------------------------------------------------
# What a reading depends on besides the frame: the judge's code and data
# (the delfin files the judge child loads or reads), the libraries it
# computes with, the question and the settings. Checked against the files'
# modification times on every use, so code changed under a running dashboard
# (a git pull) is never mixed with readings made by the code before it.
#
# The list is explicit; two tests hold it to the judge
# (tests/test_weddell_judges_large_ensembles_in_parallel.py): every delfin
# module a real judge child loads is in it, and so is every delfin module an
# import in delfin/weddell names (an import inside a function too). A new
# import of the judge outside the list fails them.

#: Folders whose every file counts (code, tables and settings).
_JUDGE_TREES = ("weddell", "manta", "fffree")
#: Single files that count, relative to the delfin package.
_JUDGE_FILES = ("__init__.py", "smiles_converter.py", "common/__init__.py",
                "common/units.py", "common/weddell_judge.py", "common/logging.py",
                "common/banners.py", "common/progress_display.py",
                "crystaltables/__init__.py", "crystaltables/_embedded_slots.py",
                "crystaltables/cod_coord_build.py", "opi_environ.py", "common/paths.py",
                "common/control_chars.py")
#: The libraries whose version counts.
_JUDGE_LIBRARIES = ("rdkit", "numpy", "scipy", "molbar", "networkx")
_IMPORT_RE = re.compile(r"^[ \t]*(?:from[ \t]+(\.*[\w.]*)[ \t]+import[ \t]+(\([^)]*\)|[^\n#;]+)"
                        r"|import[ \t]+([^\n#;]+))", re.M)
_DOTTED_RE = re.compile(r"[\"'](delfin(?:\.\w+)+)[\"']")


def _delfin_root() -> Path:
    return Path(__file__).resolve().parents[1]


def _module_path(root: Path, dotted: str) -> Optional[Path]:
    """The file of the delfin module *dotted*, or ``None``."""
    parts = dotted.split(".")
    if not parts or parts[0] != "delfin":
        return None
    base = root.joinpath(*parts[1:]) if len(parts) > 1 else root
    if (base / "__init__.py").is_file():
        return base / "__init__.py"
    if len(parts) > 1 and base.with_suffix(".py").is_file():
        return base.with_suffix(".py")
    return None


def _dotted_of(root: Path, path: Path) -> str:
    parts = list(path.relative_to(root.parent).with_suffix("").parts)
    if parts[-1] == "__init__":
        parts = parts[:-1]
    return ".".join(parts)


def _imports_of(root: Path, path: Path) -> List[str]:
    """The delfin modules *path* names: import statements (also inside
    functions, also relative) and dotted names in strings."""
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return []
    package = _dotted_of(root, path)
    if path.name != "__init__.py":
        package = package.rpartition(".")[0]
    names: List[str] = []
    for m in _IMPORT_RE.finditer(text):
        source, imported, plain = m.group(1), m.group(2), m.group(3)
        if plain is not None:
            names += [p.split()[0] for p in plain.split(",") if p.split()]
            continue
        level = len(source) - len(source.lstrip("."))
        base = source.lstrip(".")
        if level:
            up = package.split(".")
            up = up[:len(up) - (level - 1)] if level > 1 else up
            base = ".".join([p for p in up if p] + ([base] if base else []))
        names.append(base)
        for item in re.split(r"[,\s()]+", imported or ""):
            if item and item.isidentifier() and item != "as":
                names.append(f"{base}.{item}")
    names += _DOTTED_RE.findall(text)
    return [n for n in names if n == "delfin" or n.startswith("delfin.")]


def _judge_source_files() -> List[Path]:
    """The delfin files the judge child loads or reads (:data:`_JUDGE_TREES`,
    :data:`_JUDGE_FILES`)."""
    root = _delfin_root()
    files = {root / rel for rel in _JUDGE_FILES if (root / rel).is_file()}
    for rel in _JUDGE_TREES:
        files.update(p for p in (root / rel).rglob("*")
                     if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc")
    return sorted(files)


_FINGERPRINT_LOCK = threading.Lock()
_FINGERPRINT: Dict[str, Any] = {"stats": None, "files": None, "digest": None,
                                "libraries": None, "libraries_at": 0.0}


def _stats_of(paths: Sequence[Path]) -> Tuple:
    out = []
    for p in paths:
        try:
            st = p.stat()
            out.append((str(p), st.st_mtime_ns, st.st_size))
        except OSError:
            out.append((str(p), None, None))
    return tuple(out)


def _folders_in(folder: Path) -> List[Path]:
    return [folder] + sorted(p for p in folder.rglob("*")
                             if p.is_dir() and p.name != "__pycache__")


def _library_versions() -> Dict[str, Optional[str]]:
    """The versions of the libraries the judge computes with: the installed
    distribution's, else the module's own ``__version__`` (a conda build of
    RDKit has no distribution metadata), else ``None``."""
    import importlib
    from importlib import metadata
    out: Dict[str, Optional[str]] = {"python": sys.version}
    for name in _JUDGE_LIBRARIES:
        version = None
        try:
            version = metadata.version(name)
        except Exception:  # noqa: BLE001 - not installed as a distribution
            version = None
        if not version:
            try:
                module = sys.modules.get(name) or importlib.import_module(name)
                version = getattr(module, "__version__", None)
            except Exception:  # noqa: BLE001 - not installed is a value too
                version = None
        out[name] = None if version is None else str(version)
    return out


def _code_fingerprint() -> str:
    """The judge's code, data and libraries as one hash, rechecked on every use.

    The files' modification times and sizes are compared with those of the
    last hash; any change (a git pull under a running dashboard) hashes
    again, and so does a folder of the judge that gained or lost a file.
    Library versions are read again after a minute.
    """
    root = _delfin_root()
    folders = [d for rel in _JUDGE_TREES for d in _folders_in(root / rel)]
    with _FINGERPRINT_LOCK:
        state = _FINGERPRINT
        now = time.monotonic()
        if state["libraries"] is None or now - state["libraries_at"] > 60:
            state["libraries"], state["libraries_at"] = _library_versions(), now
        if state["files"] is None or _stats_of(state["files"] + folders) != state["stats"]:
            files = _judge_source_files()
            digest = hashlib.sha256()
            for path in files:
                digest.update(str(path.relative_to(root)).encode())
                try:
                    digest.update(path.read_bytes())
                except OSError:
                    digest.update(b"<missing>")
            state["files"] = files
            state["stats"] = _stats_of(files + folders)
            state["digest"] = digest.hexdigest()
        return hashlib.sha256((state["digest"] + json.dumps(
            state["libraries"], sort_keys=True)).encode()).hexdigest()


def _judge_fingerprint(mode: str, smiles: Optional[str], config: str,
                       env: Dict[str, str], tables: Any) -> str:
    """What else a reading depends on: the question, the judge's settings, its code."""
    knobs = {k: v for k, v in env.items()
             if k.upper().startswith(_CHILD_ENV_PREFIXES) and not k.upper().startswith("LC_")
             and k not in ("EYE_SMILES_POOL", WORKERS_ENV)}
    knobs["PYTHONHASHSEED"] = env.get("PYTHONHASHSEED", "")
    blob = json.dumps([mode, smiles, config, sorted(knobs.items()), tables,
                       _code_fingerprint()], sort_keys=True, default=str)
    return hashlib.sha256(blob.encode()).hexdigest()


def _judged_geometry_key(rows: Sequence[str]) -> str:
    """A frame's geometry as the judge reads it: element and coordinates as numbers."""
    canon = ";".join(f"{p[0]} {float(p[1])!r} {float(p[2])!r} {float(p[3])!r}"
                     for p in (r.split() for r in rows))
    return hashlib.sha256(canon.encode()).hexdigest()


def _reading_cache_key(fingerprint: str, *parts: str) -> str:
    return hashlib.sha256("|".join((fingerprint,) + parts).encode()).hexdigest()


class _Stuck(str):
    """The error of a child stopped because it gave no answer in time.

    ``at_startup``: it had not even imported the judge, so no frame is to blame.
    ``limit``: the clock that stopped it -- ``cpu`` (it used the limit in CPU
    time without a word: a real hang), ``wall_backstop`` (it used no CPU for
    :data:`WALL_BACKSTOP_FACTOR` times the limit: blocked or deadlocked) or
    ``wall`` (no ``/proc`` to read CPU time from).
    """

    at_startup = False
    limit = "cpu"


class _EitherStop:
    """Set when any of its events is set (a stop on request, or a run that gave up)."""

    def __init__(self, *events: threading.Event):
        self.events = events

    def is_set(self) -> bool:
        return any(event.is_set() for event in self.events)


def _stuck_text(limit: str, idle: float, *, started: bool) -> str:
    """The error of a child the idle limit stopped (``_Stuck.limit`` *limit*)."""
    what = "gave no answer on this frame for" if started else "did not start within"
    if limit == "cpu":
        return f"the judge {what} {idle:g} s of CPU time and was stopped"
    if limit == "wall_backstop":
        return (f"the judge {what} {idle * WALL_BACKSTOP_FACTOR:g} s while using less "
                f"than {idle:g} s of CPU time (blocked or deadlocked) and was stopped "
                "by the wall-clock backstop")
    return f"the judge {what} {idle:g} s and was stopped"


def _child_command() -> List[str]:
    return [sys.executable, "-m", "delfin.common.weddell_judge"]


def _run_judge_child(request: Dict[str, Any], env: Dict[str, str],
                     timeout: Optional[float],
                     on_answer: Optional[Callable[[int], None]] = None,
                     cancel: Optional[threading.Event] = None,
                     idle: Optional[float] = None,
                     ) -> Tuple[List[Dict[str, Any]], Optional[str]]:
    """Run :func:`_child_main` in a fresh process group; ``(answers, error)``.

    The child says when it has imported the judge, then writes each answer
    as soon as it has it; *on_answer* hears the count so far. The child and
    everything it started are stopped at the time limit *timeout* (the whole
    run, wall clock), after *idle* seconds of CPU time without an answer --
    or, before it said it started, without that word (the error is then a
    :class:`_Stuck`, marked ``at_startup``) --, after :data:`WALL_BACKSTOP_FACTOR`
    times *idle* wall-clock seconds without a word whatever CPU it used (the
    backstop for a child blocked in I/O or deadlocked), when *cancel* is set
    or when this thread is interrupted; the answers it had already written
    still come back, with the error. A child that said it is done but does
    not end is stopped after :data:`DONE_GRACE_SECONDS`.
    """
    from delfin.common.manta_build import kill_process_group, process_tree_cpu_seconds
    proc = subprocess.Popen(
        _child_command(),
        stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        text=True, env=env, start_new_session=True)
    lines: "queue.Queue[Optional[str]]" = queue.Queue()
    err_tail: "collections.deque[str]" = collections.deque(maxlen=20)

    def _read_out():
        for line in proc.stdout:
            lines.put(line)
        lines.put(None)

    def _read_err():
        for line in proc.stderr:
            err_tail.append(line.rstrip("\n"))

    readers = [threading.Thread(target=_read_out, daemon=True),
               threading.Thread(target=_read_err, daemon=True)]
    for reader in readers:
        reader.start()
    answers: List[Dict[str, Any]] = []
    finished = [False]
    ready = [False]

    def _take(line: str) -> None:
        idx = line.find(_ONE)
        if idx >= 0:
            answers.append(json.loads(line[idx + len(_ONE):]))
            ready[0] = True
            if on_answer is not None:
                on_answer(len(answers))
        elif line.find(_READY) >= 0:
            ready[0] = True
        elif line.find(_DONE) >= 0:
            finished[0] = True
        else:
            idx = line.find(_MARKER)
            if idx >= 0:
                answers[:] = json.loads(line[idx + len(_MARKER):])
                finished[0] = True

    def _stop_and_drain():
        """Stop the child, then keep every answer it had already written."""
        kill_process_group(proc)
        readers[0].join(timeout=5)
        while True:
            try:
                line = lines.get_nowait()
            except queue.Empty:
                break
            if line is not None:
                _take(line)

    try:
        proc.stdin.write(json.dumps(dict(request, stream=True)))
        proc.stdin.close()
    except OSError:
        pass                                   # the child ended early; said below
    start = last = time.monotonic()
    # The idle limit's clock: the CPU time of the child's process tree since
    # its last word (WALL_BACKSTOP_FACTOR); None without /proc -> wall clock.
    cpu_now = cpu_at_last = process_tree_cpu_seconds(proc.pid) if idle is not None else None
    cpu_read_at = start
    done_at: Optional[float] = None

    def _idle_over(now: float) -> str:
        """Which clock ran out of the idle limit (``_Stuck.limit``), or ''."""
        if cpu_now is None or cpu_at_last is None:
            return "wall" if now - last >= float(idle) else ""
        if cpu_now - cpu_at_last >= float(idle):
            return "cpu"
        if now - last >= float(idle) * WALL_BACKSTOP_FACTOR:
            return "wall_backstop"
        return ""

    try:
        while True:
            now = time.monotonic()
            wait = 0.2
            if cpu_now is not None and now - cpu_read_at >= CPU_POLL_SECONDS:
                cpu_read_at = now
                cpu_now = max(cpu_now, process_tree_cpu_seconds(proc.pid) or 0.0)
            over = _idle_over(now) if idle is not None and not finished[0] else ""
            if finished[0]:
                # Every answer is in: end of file is a formality, not worth a limit.
                done_at = now if done_at is None else done_at
                if now - done_at >= DONE_GRACE_SECONDS:
                    kill_process_group(proc)
                    break
            elif cancel is not None and cancel.is_set():
                _stop_and_drain()
                return answers, STOPPED
            elif timeout is not None and now - start >= float(timeout):
                _stop_and_drain()
                return answers, f"the judge was stopped after {timeout:g} s"
            elif over:
                _stop_and_drain()
                stuck = _Stuck(_stuck_text(over, float(idle), started=ready[0]))
                stuck.limit = over
                stuck.at_startup = not ready[0]
                return answers, stuck
            else:
                if timeout is not None:
                    wait = min(wait, float(timeout) - (now - start))
                if idle is not None and cpu_now is None:
                    wait = min(wait, float(idle) - (now - last))
            try:
                line = lines.get(timeout=max(0.01, wait))
            except queue.Empty:
                continue
            if line is None:
                break
            before = (len(answers), ready[0])
            _take(line)
            if (len(answers), ready[0]) != before:
                last = time.monotonic()     # the idle limit counts from the last word
                if cpu_now is not None:
                    cpu_at_last = cpu_now = max(cpu_now, process_tree_cpu_seconds(proc.pid) or 0.0)
                    cpu_read_at = last
    except BaseException:
        # Ctrl-C or anything else: the child is in a session of its own and
        # would judge on, unseen, after this process has gone.
        kill_process_group(proc)
        raise
    try:
        proc.wait(timeout=30)
    except subprocess.TimeoutExpired:
        kill_process_group(proc)
    readers[1].join(timeout=5)
    if finished[0]:
        return answers, None
    tail = " | ".join(list(err_tail)[-5:])
    return answers, f"the judge ended without an answer (exit {proc.returncode}): {tail}"


def _limit_findings(rec: Dict[str, Any], max_findings: Optional[int]) -> Dict[str, Any]:
    """*rec* (a full reading) with at most *max_findings* findings, as compact_record cuts."""
    out = json.loads(json.dumps(rec, default=str))
    findings = out.get("findings")
    if max_findings is not None and isinstance(findings, list) and len(findings) > max_findings:
        out["findings"] = findings[:max(0, int(max_findings))]
        out["findings_not_shown"] = len(findings) - len(out["findings"])
    return out


class _Progress:
    """Frames judged so far, told to *callback* in order, never twice the same count."""

    def __init__(self, callback: Optional[Callable[[int, int], None]], total: int):
        self.callback, self.total, self.done = callback, total, 0
        self.lock = threading.Lock()

    def add(self, n: int) -> None:
        with self.lock:
            if n <= 0:
                return
            self.done = min(self.total, self.done + n)
            if self.callback is not None:
                try:
                    self.callback(self.done, self.total)
                except Exception:              # noqa: BLE001 - a display never stops a reading
                    pass


def _write_pool(folder: Path, smiles: Optional[str], env: Dict[str, str]) -> Optional[str]:
    if smiles is None:
        return None
    pool = folder / "smiles_pool.txt"
    pool.write_text(f"{_INPUT_ID}|{smiles}\n", encoding="utf-8")
    env["EYE_SMILES_POOL"] = str(pool)
    return _INPUT_ID


def judge_xyz(xyz_text: str, smiles: Optional[str] = None, *, mode: str = "full",
              config: str = "default", frames: str = "first",
              timeout: Optional[float] = None,
              max_findings: Optional[int] = None,
              workers: Optional[int] = None,
              progress: Optional[Callable[[int, int], None]] = None,
              cancel: Optional[threading.Event] = None,
              cache: Optional[JudgeCache] = None,
              seconds_per_frame: Optional[float] = None,
              on_workers: Optional[Callable[[int], None]] = None) -> Dict[str, Any]:
    """Judge xyz text with WEDDELL in child processes; a JSON-ready record.

    *mode* ``full`` judges each selected frame with the whole battery
    (*frames* ``first``: the first frame of the text; ``all``: every frame);
    ``coverage`` judges the whole text as one ensemble. *smiles* may be empty:
    then the checks that need the molecular graph are skipped and ``notes``
    says so. Never raises for bad input or a failing judge: the record then
    has ``error``.

    ``full`` over many frames runs in *workers* children side by side
    (:func:`worker_policy` when not given; *on_workers* hears how many were
    started, after repeated and remembered frames are taken out), at most
    :data:`CHUNK_FRAMES` frames per child, and gives the record of one child
    judging them in order. A repeated geometry is judged once; *cache* (a
    :class:`JudgeCache`) keeps readings between calls. A child that gives no
    answer for :func:`frame_timeout` seconds (*seconds_per_frame*; never less
    than :data:`DEFAULT_TIMEOUT`) is stopped, that frame is reported as not
    judged and the rest go on in a fresh child; *timeout*, when given, is
    instead the limit of one child's whole run. A frame not judged carries
    ``error`` and a note says how many; only when no frame is judged at all
    does the record carry ``error`` itself. *progress* hears ``(frames
    judged, frames)`` as answers come in; *cancel* (an event) stops every
    child, keeping what was judged.

    Record: ``{mode, config, smiles_given, n_frames, frames: [{index, label,
    ...compact full record}]}`` for ``full``, ``{mode, config, smiles_given,
    n_frames, coverage: {...}}`` for ``coverage``, plus ``notes``.
    """
    smiles = (smiles or "").strip() or None
    record: Dict[str, Any] = {"mode": mode, "config": config,
                              "smiles_given": smiles is not None, "notes": []}
    if mode not in MODES:
        record["error"] = f"unknown mode {mode!r}; choose one of {', '.join(MODES)}"
        return record
    try:
        # The record names the configuration that ran, not "best".
        record["config"] = config = resolve_config(config)
        env = _judge_child_env(config)
    except (ValueError, OSError) as exc:
        record["error"] = str(exc)
        return record
    record["crystal_tables"] = _crystal_tables_used(env)
    parsed = xyz_frames(xyz_text)
    record["n_frames"] = len(parsed)
    if not parsed:
        record["error"] = "no structure: the text holds no xyz frame"
        return record
    if smiles is None:
        record["notes"].append(_NO_SMILES_COVERAGE if mode == "coverage"
                               else _NO_SMILES_FULL)
    if cancel is not None and cancel.is_set():
        record["error"] = STOPPED
        return record
    env.update(_THREAD_ENV)
    chosen = parsed if (mode == "coverage" or frames == "all") else parsed[:1]
    try:
        fingerprint = (_judge_fingerprint(mode, smiles, config, env, record["crystal_tables"])
                       if cache is not None else "")
    except Exception:                                  # noqa: BLE001 - no cache then
        fingerprint, cache = "", None
    if mode == "coverage":
        return _judge_coverage(record, chosen, smiles, env, timeout=timeout, cache=cache,
                               fingerprint=fingerprint, cancel=cancel, workers=workers,
                               seconds_per_frame=seconds_per_frame)
    return _judge_frames(record, chosen, smiles, env, timeout=timeout, cache=cache,
                         fingerprint=fingerprint, cancel=cancel, workers=workers,
                         seconds_per_frame=seconds_per_frame, progress=progress,
                         max_findings=max_findings, on_workers=on_workers)


def _judge_coverage(record, chosen, smiles, env, *, timeout, cache, fingerprint, cancel,
                    workers, seconds_per_frame) -> Dict[str, Any]:
    """The isomer count needs every frame at once: one child over the whole ensemble."""
    # One key per ensemble: its frames in order, their comments too (one
    # reading per ensemble, so being strict costs nothing).
    key = _reading_cache_key(fingerprint, "coverage", *(
        _judged_geometry_key(rows) + hashlib.sha256(comment.encode()).hexdigest()[:16]
        for comment, rows in chosen))
    hit = cache.get(key) if cache is not None else None
    if hit is not None:
        record["coverage"] = hit
        return record
    nice = worker_policy(1, requested=workers)["nice"]
    limit = timeout if timeout is not None else coverage_timeout(len(chosen), seconds_per_frame)
    with tempfile.TemporaryDirectory(prefix="weddell_judge_") as tmp:
        paths = _write_frames(Path(tmp), chosen, one_file=True)
        token = _write_pool(Path(tmp), smiles, env)
        request = {"mode": "coverage", "smiles": token, "files": [str(p) for p in paths],
                   "nice": nice}
        try:
            answers, error = _run_judge_child(request, env, limit, cancel=cancel)
        except Exception as exc:                       # noqa: BLE001 - reported
            answers, error = [], f"{type(exc).__name__}: {exc}"
    if error or not answers:
        record["error"] = str(error or "the judge gave no answer")
        return record
    record["coverage"] = compact_record(answers[0], "coverage")
    if cache is not None and not answers[0].get("error"):
        cache.put(key, record["coverage"])
    return record


def _judge_frames(record, chosen, smiles, env, *, timeout, cache, fingerprint, cancel,
                  workers, seconds_per_frame, progress, max_findings,
                  on_workers=None) -> Dict[str, Any]:
    """Each frame's full reading, in chunks side by side, put back in order."""
    cancel = cancel if cancel is not None else threading.Event()
    geometry = [_judged_geometry_key(rows) for _c, rows in chosen]
    keys = geometry if _DEDUP else [f"{k}:{g}" for k, g in enumerate(geometry)]
    first_of: Dict[str, int] = {}
    for k, key in enumerate(keys):
        first_of.setdefault(key, k)
    copies = collections.Counter(keys)
    readings: Dict[str, Dict[str, Any]] = {}
    failed: Dict[str, str] = {}
    # Frames a limit, not the frame, left unjudged (deadline_cut): the clock
    # that stopped the child on them (_Stuck.limit), or "not_started".
    at_limit: Dict[str, str] = {}
    # Frames the wall-clock backstop stopped a child on, at either try.
    backstopped: set = set()
    retried: List[str] = []
    if cache is not None:
        for key in first_of:
            hit = cache.get(_reading_cache_key(fingerprint, "full", geometry[first_of[key]]))
            if hit is not None:
                readings[key] = hit
    ticker = _Progress(progress, len(chosen))
    ticker.add(sum(copies[key] for key in readings))
    todo = [key for key in first_of if key not in readings]
    policy = worker_policy(len(todo), requested=workers) if todo else None
    if on_workers is not None:
        try:
            on_workers(policy["workers"] if policy else 0)
        except Exception:                              # noqa: BLE001 - a display only
            pass
    fresh: List[Tuple[str, Dict[str, Any]]] = []
    if todo:
        n_workers = policy["workers"]
        # Whole rounds of the workers, at most CHUNK_FRAMES frames a chunk: no
        # worker waits alone on a last, short round.
        n_chunks = n_workers * math.ceil(len(todo) / (n_workers * CHUNK_FRAMES))
        size = max(1, math.ceil(len(todo) / n_chunks))
        chunks = [todo[i:i + size] for i in range(0, len(todo), size)]
        idle = None if timeout is not None else frame_timeout(seconds_per_frame)
        # Children of this run that hung while starting; at MAX_SILENT_CHILDREN
        # the run gives up (gave_up), which stops every child like a stop does.
        silent, silent_lock = [0], threading.Lock()
        gave_up = threading.Event()
        halt = _EitherStop(cancel, gave_up)
        with tempfile.TemporaryDirectory(prefix="weddell_judge_") as tmp:
            folder = Path(tmp)
            token = _write_pool(folder, smiles, env)
            paths: Dict[str, str] = {}
            for key in todo:
                k = first_of[key]
                comment, rows = chosen[k]
                path = folder / f"frame{k:05d}.xyz"
                path.write_text(_xyz_block_text(comment, rows), encoding="utf-8")
                paths[key] = str(path)

            def _run_chunk(chunk: List[str], got: Dict[str, Dict[str, Any]],
                           lost: Dict[str, str]) -> None:
                """One chunk: a child for its frames, its answers in *got*, its
                failures in *lost*. A frame the child hangs on (after it said it
                started) is reported, and the next children take one frame each
                until one answers; then the rest go on together. A child that
                hangs while starting blames no frame; after MAX_SILENT_CHILDREN
                of those in the run, it gives up: what is left is not judged."""
                ticked = [0]

                def _tick_to(n: int) -> None:
                    n = min(n, len(chunk))
                    if n > ticked[0]:
                        ticker.add(sum(copies[key] for key in chunk[ticked[0]:n]))
                        ticked[0] = n

                pos, one_by_one = 0, False
                while pos < len(chunk):
                    if gave_up.is_set() or cancel.is_set():
                        rest = NOT_TRIED if gave_up.is_set() else STOPPED
                        lost.update({key: rest for key in chunk[pos:]})
                        if rest == NOT_TRIED:
                            at_limit.update({key: "not_started" for key in chunk[pos:]})
                        break
                    part = chunk[pos:pos + 1] if one_by_one else chunk[pos:]
                    base = pos
                    request = {"mode": "full", "smiles": token,
                               "files": [paths[key] for key in part], "nice": policy["nice"]}
                    try:
                        answers, error = _run_judge_child(
                            request, env, timeout, on_answer=lambda n: _tick_to(base + n),
                            cancel=halt, idle=idle)
                    except Exception as exc:           # noqa: BLE001 - reported
                        answers, error = [], f"{type(exc).__name__}: {exc}"
                    answers = list(answers or [])[:len(part)]
                    for j, answer in enumerate(answers):
                        got[part[j]] = answer
                    pos += len(answers)
                    _tick_to(pos)
                    if answers:
                        one_by_one = False
                    if gave_up.is_set() or cancel.is_set():
                        continue                    # said at the top of the loop
                    if error is None and len(answers) == len(part):
                        continue
                    if isinstance(error, _Stuck):
                        one_by_one = True
                        if error.at_startup:
                            # Not even started: no frame to blame. Only these count
                            # toward the run's end -- a slow frame costs itself.
                            with silent_lock:
                                silent[0] += 1
                                if silent[0] >= MAX_SILENT_CHILDREN:
                                    gave_up.set()
                        elif pos < min(len(chunk), base + len(part)):
                            # The frame at pos hung: it is reported, the rest go on.
                            # (An answer that came in late, while the child was
                            # being stopped, already moved pos past it.)
                            lost[chunk[pos]] = str(error)
                            at_limit[chunk[pos]] = error.limit
                            if error.limit == "wall_backstop":
                                backstopped.add(chunk[pos])
                            pos += 1
                            _tick_to(pos)
                        continue
                    lost.update({key: str(error or "the judge gave no answer for this frame")
                                 for key in chunk[pos:]})
                    break
                _tick_to(len(chunk))               # the rest is done too: judged or failed

            def _run_chunk_guarded(chunk: List[str]):
                """_run_chunk, but never raising: an unexpected error becomes
                the error of every frame of the chunk not yet judged."""
                got: Dict[str, Dict[str, Any]] = {}
                lost: Dict[str, str] = {}
                try:
                    _run_chunk(chunk, got, lost)
                except Exception as exc:               # noqa: BLE001 - reported per frame
                    why = f"the judge wrapper failed: {type(exc).__name__}: {exc}"
                    lost.update({key: why for key in chunk
                                 if key not in got and key not in lost})
                return chunk, got, lost

            if len(chunks) == 1:
                outcomes = [_run_chunk_guarded(chunks[0])]
            else:
                pool = ThreadPoolExecutor(max_workers=n_workers)
                try:
                    outcomes = list(pool.map(_run_chunk_guarded, chunks))
                except BaseException:
                    # Ctrl-C reaches this thread only: the workers hear it as a stop.
                    cancel.set()
                    raise
                finally:
                    pool.shutdown(wait=True)

            # One more try for every frame not judged (a stop on request
            # aside): alone, in a fresh child, with RETRY_LIMIT_FACTOR times the
            # limit.  A frame that failed because of the moment it was judged
            # at -- a disk that stalled, a child that broke -- is judged now; one
            # that fails again keeps its error and says it was tried twice.
            # After MAX_SILENT_CHILDREN retry children that do not start, the
            # frames not yet retried keep their first error.
            where = {key: (got, lost) for chunk, got, lost in outcomes for key in chunk}
            again = [key for chunk, got, lost in outcomes for key in chunk
                     if key not in got and lost.get(key) != STOPPED]
            retry_silent = [0]
            retry_gave_up = threading.Event()
            retry_idle = None if idle is None else idle * RETRY_LIMIT_FACTOR
            retry_timeout = None if timeout is None else timeout * RETRY_LIMIT_FACTOR

            def _retry_one(key: str) -> None:
                got, lost = where[key]
                if cancel.is_set() or retry_gave_up.is_set():
                    return
                retried.append(key)
                request = {"mode": "full", "smiles": token, "files": [paths[key]],
                           "nice": policy["nice"]}
                try:
                    answers, error = _run_judge_child(request, env, retry_timeout,
                                                      cancel=cancel, idle=retry_idle)
                    answers = list(answers or [])[:1]
                except Exception:                      # noqa: BLE001 - first error stays
                    return
                if answers:
                    got[key] = answers[0]
                    lost.pop(key, None)
                    at_limit.pop(key, None)
                    return
                if error == STOPPED:
                    lost[key] = STOPPED
                    at_limit.pop(key, None)
                    return
                if isinstance(error, _Stuck) and error.at_startup:
                    # The retry child did not even start: it says nothing about
                    # the frame, which keeps its first error.
                    with silent_lock:
                        retry_silent[0] += 1
                        if retry_silent[0] >= MAX_SILENT_CHILDREN:
                            retry_gave_up.set()
                    return
                lost[key] = (f"{error or 'the judge gave no answer for this frame'}; "
                             f"tried twice, the second time alone with "
                             f"{RETRY_LIMIT_FACTOR:g} times the limit")
                if isinstance(error, _Stuck):
                    at_limit[key] = error.limit
                    if error.limit == "wall_backstop":
                        backstopped.add(key)
                else:
                    at_limit.pop(key, None)

            if again and not cancel.is_set():
                if len(again) == 1:
                    _retry_one(again[0])
                else:
                    pool = ThreadPoolExecutor(max_workers=max(1, min(n_workers, len(again))))
                    try:
                        list(pool.map(_retry_one, again))
                    except BaseException:
                        cancel.set()
                        raise
                    finally:
                        pool.shutdown(wait=True)
        for chunk, got, lost in outcomes:
            for key in chunk:
                if key in got:
                    rows = chosen[first_of[key]][1]
                    reading = compact_record(got[key], "full", [r.split()[0] for r in rows])
                    readings[key] = reading
                    if not reading.get("error"):
                        fresh.append((_reading_cache_key(fingerprint, "full",
                                                         geometry[first_of[key]]), reading))
                else:
                    failed[key] = lost.get(key) or "the judge gave no answer for this frame"
    if cache is not None and fresh:
        cache.put_many(fresh)
    n_failed = sum(copies[key] for key in failed)
    stopped_answering = sum(copies[key] for key, why in failed.items() if why == NOT_TRIED)
    if stopped_answering:
        why = (f"the judge stopped answering ({MAX_SILENT_CHILDREN} judge processes did "
               f"not start), so WEDDELL ended the run; {stopped_answering} of them "
               "were never tried")
    else:
        why = next(iter(failed.values()), "")
    retry_notes: List[str] = []
    if retried:
        n_again = sum(copies[key] for key in retried)
        n_saved = sum(copies[key] for key in retried if key not in failed)
        retry_notes.append(
            f"{n_again} frame(s) not judged at first were tried once more, each alone in a "
            f"fresh child with {RETRY_LIMIT_FACTOR:g} times the limit: {n_saved} judged then")
    if backstopped:
        retry_notes.append(
            f"{sum(copies[key] for key in backstopped)} frame(s): a judge child gave no "
            f"answer for {WALL_BACKSTOP_FACTOR:g} times the limit in wall-clock seconds while "
            "using less CPU time than the limit (blocked in I/O or deadlocked); the "
            "wall-clock backstop stopped it")
    # A limit, not the frame, left these unjudged, after the retry: the ones a
    # child hung on until it was stopped, and the ones never tried because the
    # judge processes did not start.  Only a run with such frames carries the
    # key (deadline_cut, the schema of the builders' time-limit cuts).
    n_cut = sum(copies[key] for key in failed if key in at_limit or failed[key] == NOT_TRIED)
    if n_cut:
        limit_s = frame_timeout(seconds_per_frame)
        record["deadline_cut"] = {
            "unit": "frames", "deadline_s": int(limit_s),
            "frames_judged": len(chosen) - n_failed,
            "frames_not_judged_at_time_limit": n_cut,
            "frames_total": len(chosen),
            # What this limit counts and what the retry was given.
            "clock": ("wall" if any(at_limit.get(key) == "wall" for key in failed)
                      else "cpu_time"),
            "retry_deadline_s": int(limit_s * RETRY_LIMIT_FACTOR),
            "wall_backstop_s": int(limit_s * WALL_BACKSTOP_FACTOR),
            "frames_stopped_by_wall_backstop": sum(
                copies[key] for key in failed if at_limit.get(key) == "wall_backstop"),
        }
    if failed and not readings:
        record["error"] = (f"no frame was judged: {why}" if stopped_answering
                           else next(iter(failed.values())))
        record["notes"].extend(retry_notes)
        return record
    if failed:
        record["notes"].append(f"{n_failed} of {len(chosen)} frames were not judged: {why}")
    record["notes"].extend(retry_notes)
    # w33 hook: the frame's why-summary, behind WEDDELL2_EXPLAIN (bench/explain).
    from delfin.weddell.bench.explain import explain_enabled, why_summary
    explain_on = explain_enabled()
    record["frames"] = []
    for k, (comment, rows) in enumerate(chosen):
        if keys[k] in failed:
            record["frames"].append({"index": k, "label": comment, "error": failed[keys[k]]})
            continue
        compact = _limit_findings(readings[keys[k]], max_findings)
        if explain_on and "error" not in compact:
            # E1: a frame the judge could not carry carries an 'error' key --
            # no why-summary (the clean line would be a falsehood there).
            compact = dict(compact)
            compact["why"] = why_summary(compact.get("findings", []),
                                         [r.split()[0] for r in rows])
        record["frames"].append(dict({"index": k, "label": comment}, **compact))
    return record


def _child_main() -> int:
    """The child side: a JSON request on stdin, marked JSON lines out.

    With ``stream`` each answer is written as soon as it is made, then a
    closing mark; otherwise one line with every answer at the end. ``nice``
    lowers the child's priority first.
    """
    request = json.loads(sys.stdin.read())
    if request.get("nice"):
        try:
            os.nice(int(request["nice"]))
        except (OSError, ValueError, AttributeError):
            pass
    from delfin.weddell import eye
    judge_one = eye.coverage if request["mode"] == "coverage" else eye.full
    stream = bool(request.get("stream"))
    if stream:
        # Started: from here on a silence is a frame that hangs, not a start-up.
        sys.stdout.write("\n" + _READY + "\n")
        sys.stdout.flush()
    answers = []
    for path in request["files"]:
        try:
            answer = judge_one(path, request.get("smiles"))
        except Exception as exc:                       # noqa: BLE001 - reported
            answer = {"error": f"{type(exc).__name__}: {exc}"}
        if stream:
            sys.stdout.write("\n" + _ONE + json.dumps(answer, default=str) + "\n")
            sys.stdout.flush()
        else:
            answers.append(answer)
    if request.get("report_modules"):
        # Which delfin sources this child loaded: a test holds them against
        # the cache key's list (_judge_source_files).
        loaded = sorted({str(Path(m.__file__).resolve()) for name, m in list(sys.modules.items())
                         if name.split(".")[0] == "delfin" and getattr(m, "__file__", None)})
        sys.stdout.write("\n" + _MODULES + json.dumps(loaded) + "\n")
    if stream:
        sys.stdout.write("\n" + _DONE + "\n")
    else:
        sys.stdout.write("\n" + _MARKER + json.dumps(answers, default=str) + "\n")
    sys.stdout.flush()
    return 0


if __name__ == "__main__":
    sys.exit(_child_main())
