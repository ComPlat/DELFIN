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
judged before is not judged again. Each chunk has its own time limit that
grows with its frames, and a chunk that fails costs its own frames only.
How many workers: :func:`worker_policy` (at most two, under ``nice``, on a
cluster login node).
"""

from __future__ import annotations

import collections
import hashlib
import inspect
import json
import math
import os
import queue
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
    "chunk_timeout",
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
#: Seconds one child run may take when a caller names this fixed limit (the
#: agent tool names its own). Without a limit named, each chunk gets
#: :func:`chunk_timeout` of its frames instead.
DEFAULT_TIMEOUT = 600

#: Fewest frames worth a worker of their own: a child spends about five
#: seconds importing the judge before it judges anything.
MIN_CHUNK = 16
#: Frames a chunk is cut to when there are many: each chunk is a child that
#: spends seconds importing the judge, so fewer, larger chunks -- never fewer
#: than the workers, at most three per worker for an even finish.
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
#: A chunk may take this long to start plus this long per frame it holds; the
#: isomer count of ``coverage`` this long per frame of the ensemble.
CHUNK_BASE_SECONDS = 120.0
SECONDS_PER_FRAME = 30.0
COVERAGE_SECONDS_PER_FRAME = 2.0
#: What a frame not judged because the run was stopped says.
STOPPED = "stopped on request"
#: Readings a :class:`JudgeCache` keeps in memory by default.
CACHE_ENTRIES = 20000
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
    (``paper_2026``) plus the two checks after the paper that were measured
    better than it on crystal structures and built frames -- the polyhedron of a
    four-coordinate d8/d10 centre against its d-electron count
    (``WEDDELL2_DCOUNT_POLY``) and methyl groups read from the SMILES graph
    (``WEDDELL_METHYL_BY_GRAPH``) -- and two switches that leave every crystal
    finding as it is: one bond graph per frame shared by the checks
    (``WEDDELL2_FAST_PREFILTER``, same verdicts, faster) and plane fits that do
    not depend on the frame's orientation (``WEDDELL2_ORIENT_INVARIANT``).
    ``default`` leaves most of its checks off,
    only so that an unconfigured run stays byte-identical to the historical
    defaults; on the shipped examples ``paper_2026`` finds defects ``default``
    misses (a thiolate linear at the metal, H atoms 1.97 A from a non-bonded Se).

    RULE: a configuration -- including an optional check added after the paper
    (``WEDDELL2_*``, off by default) -- enters here only after it has been
    MEASURED better than the one it replaces (no more false alarms on the crystal
    structures, more real defects found), and then by changing this definition
    alone: no widget, no tool default and no test of an entry point has to
    follow. tests/test_weddell_judges_any_structure.py pins that.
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
        findings.append({
            "type": f.get("type"), "where": f.get("where"),
            "detail": f.get("detail"), "severity": f.get("severity"),
            "hard": bool(f.get("hard")), "atoms": atoms,
            "atom_names": [f"{names[a]}{a}" if 0 <= a < len(names) else str(a)
                           for a in atoms],
        })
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
    try:
        from delfin import hpc_guard
        return bool(hpc_guard.on_login_node())
    except Exception:  # noqa: BLE001 - no answer is no reason to stop a reading
        return False


def worker_policy(n_frames: int, requested: Optional[int] = None,
                  env: Optional[Dict[str, str]] = None) -> Dict[str, Any]:
    """How many worker children judge *n_frames* frames: ``{workers, nice, login_node}``.

    *requested* (a dashboard or command-line option), else the setting
    ``DELFIN_WEDDELL_WORKERS``, else ``min(16, cores // 4)`` and no more than
    the frames fill with :data:`MIN_CHUNK` each. Never more than the frames.
    On a cluster login node (``delfin.hpc_guard.on_login_node``) at most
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


def chunk_timeout(n_frames: int, seconds_per_frame: Optional[float] = None) -> float:
    """The time limit of one child that judges *n_frames* frames."""
    per = SECONDS_PER_FRAME if seconds_per_frame is None else float(seconds_per_frame)
    return CHUNK_BASE_SECONDS + per * max(1, int(n_frames))


class JudgeCache:
    """Readings already made, by frame, SMILES and judge configuration.

    In memory, the most recent *max_entries* (the dashboard keeps one per
    editor, so WEDDELL CHECK pressed again, SORT FRAMES after it or a step to
    a frame judged before judges nothing again); with *path* also in an
    SQLite file (the command line's ``--cache-dir``). Only readings are kept,
    never a failure: a time limit hit once may not be hit again.
    """

    def __init__(self, max_entries: int = CACHE_ENTRIES, path: Optional[Path] = None):
        self.max_entries = max(1, int(max_entries))
        self._memory: "collections.OrderedDict[str, str]" = collections.OrderedDict()
        self._lock = threading.Lock()
        self._db = None
        if path is not None:
            import sqlite3
            Path(path).parent.mkdir(parents=True, exist_ok=True)
            self._db = sqlite3.connect(str(path), timeout=30, check_same_thread=False)
            self._db.execute("CREATE TABLE IF NOT EXISTS readings "
                             "(key TEXT PRIMARY KEY, value TEXT NOT NULL)")
            self._db.commit()

    def __len__(self) -> int:
        return len(self._memory)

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
                self._db.executemany("INSERT OR REPLACE INTO readings VALUES (?, ?)", texts)
                self._db.commit()

    def put(self, key: str, value: Dict[str, Any]) -> None:
        self.put_many([(key, value)])


_CODE_FINGERPRINT: Optional[str] = None


def _code_fingerprint() -> str:
    """The judge's code and tables, as one hash: a disk cache outlives a DELFIN."""
    global _CODE_FINGERPRINT
    if _CODE_FINGERPRINT is None:
        import delfin.weddell as _weddell
        digest = hashlib.sha256()
        root = Path(_weddell.__file__).resolve().parent
        files = sorted(p for p in root.rglob("*")
                       if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc")
        for path in files + [Path(__file__).resolve()]:
            digest.update(str(path.relative_to(path.parents[1])).encode())
            digest.update(path.read_bytes())
        _CODE_FINGERPRINT = digest.hexdigest()
    return _CODE_FINGERPRINT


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


def _run_judge_child(request: Dict[str, Any], env: Dict[str, str],
                     timeout: Optional[float],
                     on_answer: Optional[Callable[[int], None]] = None,
                     cancel: Optional[threading.Event] = None,
                     ) -> Tuple[List[Dict[str, Any]], Optional[str]]:
    """Run :func:`_child_main` in a fresh process group; ``(answers, error)``.

    The child writes each answer as soon as it has it; *on_answer* hears the
    count so far. At the time limit, or when *cancel* is set, the child and
    everything it started are stopped and the answers so far come back with
    the error.
    """
    from delfin.common.manta_build import kill_process_group
    proc = subprocess.Popen(
        [sys.executable, "-m", "delfin.common.weddell_judge"],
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
    try:
        proc.stdin.write(json.dumps(dict(request, stream=True)))
        proc.stdin.close()
    except OSError:
        pass                                   # the child ended early; said below
    deadline = None if timeout is None else time.monotonic() + float(timeout)
    answers: List[Dict[str, Any]] = []
    final: Optional[List[Dict[str, Any]]] = None
    try:
        while True:
            if cancel is not None and cancel.is_set():
                kill_process_group(proc)
                return answers, STOPPED
            wait = 0.2
            if deadline is not None:
                left = deadline - time.monotonic()
                if left <= 0:
                    kill_process_group(proc)
                    return answers, f"the judge was stopped after {timeout:g} s"
                wait = min(wait, left)
            try:
                line = lines.get(timeout=wait)
            except queue.Empty:
                continue
            if line is None:
                break
            idx = line.find(_ONE)
            if idx >= 0:
                answers.append(json.loads(line[idx + len(_ONE):]))
                if on_answer is not None:
                    on_answer(len(answers))
                continue
            if line.find(_DONE) >= 0:
                final = answers
                continue
            idx = line.find(_MARKER)
            if idx >= 0:
                final = json.loads(line[idx + len(_MARKER):])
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
    if final is not None:
        return final, None
    tail = " | ".join(list(err_tail)[-5:])
    return answers, f"the judge ended without an answer (exit {proc.returncode}): {tail}"


def _call_child(request: Dict[str, Any], env: Dict[str, str], timeout: Optional[float],
                on_answer: Optional[Callable[[int], None]],
                cancel: Optional[threading.Event]) -> Tuple[List[Dict[str, Any]], Optional[str]]:
    """:func:`_run_judge_child` -- with progress and stop when it takes them."""
    run = _run_judge_child
    try:
        params = inspect.signature(run).parameters
        streams = "on_answer" in params or any(
            p.kind is inspect.Parameter.VAR_KEYWORD for p in params.values())
    except (TypeError, ValueError):
        streams = False
    if streams:
        return run(request, env, timeout, on_answer=on_answer, cancel=cancel)
    return run(request, env, timeout)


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
              seconds_per_frame: Optional[float] = None) -> Dict[str, Any]:
    """Judge xyz text with WEDDELL in child processes; a JSON-ready record.

    *mode* ``full`` judges each selected frame with the whole battery
    (*frames* ``first``: the first frame of the text; ``all``: every frame);
    ``coverage`` judges the whole text as one ensemble. *smiles* may be empty:
    then the checks that need the molecular graph are skipped and ``notes``
    says so. Never raises for bad input or a failing judge: the record then
    has ``error``.

    ``full`` over many frames runs in *workers* children side by side
    (:func:`worker_policy` when not given) and gives the record of one child
    judging them in order. A repeated geometry is judged once; *cache* (a
    :class:`JudgeCache`) keeps readings between calls. *timeout* is the
    limit of one child; without it each child gets :func:`chunk_timeout`
    of its frames (*seconds_per_frame* each). A child that fails or runs out
    of time leaves ``error`` on its own frames and a note; only when no frame
    is judged at all does the record carry ``error`` itself. *progress* hears
    ``(frames judged, frames)`` as answers come in; *cancel* (an event) stops
    every child.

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
                         max_findings=max_findings)


def _judge_coverage(record, chosen, smiles, env, *, timeout, cache, fingerprint, cancel,
                    workers, seconds_per_frame) -> Dict[str, Any]:
    """The isomer count needs every frame at once: one child over the whole ensemble."""
    key = _reading_cache_key(fingerprint, "coverage",
                             *(_judged_geometry_key(rows) for _c, rows in chosen))
    hit = cache.get(key) if cache is not None else None
    if hit is not None:
        record["coverage"] = hit
        return record
    nice = worker_policy(1, requested=workers)["nice"]
    limit = timeout if timeout is not None else chunk_timeout(
        len(chosen), COVERAGE_SECONDS_PER_FRAME if seconds_per_frame is None
        else seconds_per_frame)
    with tempfile.TemporaryDirectory(prefix="weddell_judge_") as tmp:
        paths = _write_frames(Path(tmp), chosen, one_file=True)
        token = _write_pool(Path(tmp), smiles, env)
        request = {"mode": "coverage", "smiles": token, "files": [str(p) for p in paths],
                   "nice": nice}
        try:
            answers, error = _call_child(request, env, limit, None, cancel)
        except Exception as exc:                       # noqa: BLE001 - reported
            answers, error = [], f"{type(exc).__name__}: {exc}"
    if error or not answers:
        record["error"] = error or "the judge gave no answer"
        return record
    record["coverage"] = compact_record(answers[0], "coverage")
    if cache is not None and not answers[0].get("error"):
        cache.put(key, record["coverage"])
    return record


def _judge_frames(record, chosen, smiles, env, *, timeout, cache, fingerprint, cancel,
                  workers, seconds_per_frame, progress, max_findings) -> Dict[str, Any]:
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
    if cache is not None:
        for key in first_of:
            hit = cache.get(_reading_cache_key(fingerprint, "full", geometry[first_of[key]]))
            if hit is not None:
                readings[key] = hit
    ticker = _Progress(progress, len(chosen))
    ticker.add(sum(copies[key] for key in readings))
    todo = [key for key in first_of if key not in readings]
    fresh: List[Tuple[str, Dict[str, Any]]] = []
    if todo:
        policy = worker_policy(len(todo), requested=workers)
        n_workers = policy["workers"]
        # One, two or three rounds of chunks, every round filling every worker.
        rounds = min(3, max(1, math.ceil(len(todo) / (CHUNK_FRAMES * n_workers))))
        n_chunks = 1 if n_workers == 1 else min(len(todo), rounds * n_workers)
        size = math.ceil(len(todo) / n_chunks)
        chunks = [todo[i:i + size] for i in range(0, len(todo), size)]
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

            def _run_chunk(chunk: List[str]):
                told = [0]

                def _heard(n: int) -> None:
                    n = min(n, len(chunk))
                    ticker.add(sum(copies[key] for key in chunk[told[0]:n]))
                    told[0] = max(told[0], n)

                if cancel is not None and cancel.is_set():
                    answers, error = [], STOPPED
                else:
                    request = {"mode": "full", "smiles": token,
                               "files": [paths[key] for key in chunk], "nice": policy["nice"]}
                    limit = timeout if timeout is not None else chunk_timeout(
                        len(chunk), seconds_per_frame)
                    try:
                        answers, error = _call_child(request, env, limit, _heard, cancel)
                    except Exception as exc:           # noqa: BLE001 - reported
                        answers, error = [], f"{type(exc).__name__}: {exc}"
                answers = list(answers or [])[:len(chunk)]
                _heard(len(chunk))                     # the rest is done too: judged or failed
                return chunk, answers, error

            if len(chunks) == 1:
                outcomes = [_run_chunk(chunks[0])]
            else:
                pool = ThreadPoolExecutor(max_workers=n_workers)
                try:
                    outcomes = list(pool.map(_run_chunk, chunks))
                except BaseException:
                    # Ctrl-C reaches this thread only: the workers hear it as a stop.
                    cancel.set()
                    raise
                finally:
                    pool.shutdown(wait=True)
        for chunk, answers, error in outcomes:
            for j, key in enumerate(chunk):
                if j < len(answers):
                    rows = chosen[first_of[key]][1]
                    reading = compact_record(answers[j], "full", [r.split()[0] for r in rows])
                    readings[key] = reading
                    if not reading.get("error"):
                        fresh.append((_reading_cache_key(fingerprint, "full",
                                                         geometry[first_of[key]]), reading))
                else:
                    failed[key] = error or "the judge gave no answer for this frame"
    if cache is not None and fresh:
        cache.put_many(fresh)
    if failed and not readings:
        record["error"] = next(iter(failed.values()))
        return record
    if failed:
        n_failed = sum(copies[key] for key in failed)
        record["notes"].append(f"{n_failed} of {len(chosen)} frames were not judged: "
                               f"{next(iter(failed.values()))}")
    record["frames"] = [
        dict({"index": k, "label": comment},
             **({"error": failed[keys[k]]} if keys[k] in failed
                else _limit_findings(readings[keys[k]], max_findings)))
        for k, (comment, _rows) in enumerate(chosen)]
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
    if stream:
        sys.stdout.write("\n" + _DONE + "\n")
    else:
        sys.stdout.write("\n" + _MARKER + json.dumps(answers, default=str) + "\n")
    sys.stdout.flush()
    return 0


if __name__ == "__main__":
    sys.exit(_child_main())
