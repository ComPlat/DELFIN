"""The crystal-frequency table of the ranking (R2): loader and order key.

R2 orders the frames of an ensemble by how often their arrangement occurs in
crystals of the same coordination pattern, then clean frames first, then the
emitted order (see :mod:`delfin.crystaltables.ranking_build` for the keys).
A pattern without a row gives every frame frequency 0, so the order of that
system is exactly the judge-only order R1 (clean first, then emitted order):
the fall-back is automatic and per system.

Which table is read (``delfin crystal-tables status`` shows it):

1. ``DELFIN_RANKING_TABLE`` when set;
2. ``<crystal-tables folder>/ranking/crystal_frequency.tsv`` when present;
3. the shipped COD table ``delfin/crystaltables/data/crystal_frequency_cod.tsv``.

Nothing in MANTA or WEDDELL reads this module. The WEDDELL selection
(``SELECTION_RANKING=CRYSTAL``, :mod:`delfin.workflows.selection`) reads it
through :func:`selection_table`: the frames' keys come from
:func:`frame_keys` (in child processes, under the judge configuration the keys
are defined in), the order from :func:`order_key`.

Measured (dev2k, family-disjoint held-out n = 748, first frame = crystal
isomer; frozen WEDDELL labels): rxembed 44.9 % (R1) -> 55.4 % (COD table)
-> 61.7 % (the project's CSD table); MANTA2 + Molassembler 45.7 -> 56.0 ->
62.6 %. The COD table keeps about 60 % of the CSD gain; 29 % of the held-out
patterns have no COD row (CSD: 13 %).
"""
from __future__ import annotations

import os
import threading
from dataclasses import dataclass, field
from typing import Dict, List, Mapping, MutableMapping, Optional, Tuple

from delfin.crystaltables import SLOTS, resolve_table, table_marker

__all__ = ["RankingTable", "RANKING_SLOT", "ranking_table_path", "load_ranking_table", "order_key",
           "SelectionTable", "selection_table", "frame_keys"]

RANKING_SLOT = next(s for s in SLOTS if s.area == "ranking")
_LOCK = threading.Lock()
_CACHE: Dict[Tuple[str, int, int], "RankingTable"] = {}


@dataclass
class RankingTable:
    """pattern -> {arrangement: number of crystals}, with where it came from."""

    rows: Dict[str, Dict[str, int]] = field(default_factory=dict)
    path: Optional[str] = None
    origin: str = "none"                 # folder | env | shipped | none | explicit
    source: Optional[str] = None         # the table's '# source:' marker
    key_version: Optional[str] = None

    def frequency(self, pattern: str, arrangement: Optional[str]) -> int:
        """Crystals of ``pattern`` with ``arrangement``; 0 when either is unknown."""
        if not arrangement:
            return 0
        return int(self.rows.get(pattern, {}).get(arrangement, 0))

    def support(self, pattern: str) -> int:
        """Crystals of ``pattern`` in the table (0 = no row: the order falls back to R1)."""
        return int(sum(self.rows.get(pattern, {}).values()))

    def arrangements(self, pattern: str) -> Mapping[str, int]:
        return dict(self.rows.get(pattern, {}))

    def __len__(self) -> int:
        return len(self.rows)


def ranking_table_path(environ: Optional[MutableMapping[str, str]] = None) -> Tuple[Optional[str], str]:
    """``(path, origin)`` of the table a run reads now (origin: folder, env, shipped or none)."""
    r = resolve_table(RANKING_SLOT, environ)
    return r["path"], str(r["source"])


def _read_ranking_tsv(path: str) -> Tuple[Dict[str, Dict[str, int]], Optional[str]]:
    rows: Dict[str, Dict[str, int]] = {}
    key_version = None
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#"):
                if ln.lower().startswith("# key_version:"):
                    key_version = ln.split(":", 1)[1].strip()
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            try:
                n = int(p[2])
            except ValueError:
                continue
            d = rows.setdefault(p[0], {})
            d[p[1]] = d.get(p[1], 0) + n
    return rows, key_version


def load_ranking_table(path: Optional[str] = None,
                       environ: Optional[MutableMapping[str, str]] = None) -> RankingTable:
    """The crystal-frequency table (cached per file); an empty table when none is found.

    ``path`` given: that file. Otherwise ``DELFIN_RANKING_TABLE``, then the
    crystal-tables folder, then the shipped COD table.
    """
    origin = "explicit"
    if path is None:
        path, origin = ranking_table_path(environ)
    if not path or not os.path.isfile(path):
        return RankingTable(path=path, origin="none" if not path else origin)
    st = os.stat(path)
    key = (os.path.abspath(path), st.st_mtime_ns, st.st_size)
    with _LOCK:
        hit = _CACHE.get(key)
    if hit is not None:
        return RankingTable(rows=hit.rows, path=path, origin=origin, source=hit.source,
                            key_version=hit.key_version)
    rows, kv = _read_ranking_tsv(path)
    tab = RankingTable(rows=rows, path=path, origin=origin, source=table_marker(path), key_version=kv)
    with _LOCK:
        _CACHE[key] = tab
    return tab


def order_key(table: RankingTable, pattern: str, arrangement: Optional[str], clean: bool,
              index, hard: bool = False) -> Tuple:
    """The R2 sort key of one frame: (hard finding, -crystal frequency, not clean, index...).

    Sorting the frames of one system by this key gives the R2 order of the evaluation
    (frequency first, then clean, then the emitted order); with an empty table (or a
    pattern without a row) it is the R1 order. A frame with a hard WEDDELL finding goes
    behind every frame without one, whatever its frequency (``hard`` defaults to False,
    which is the evaluation's order). ``index`` is one number or a tuple of tie-breaks.
    """
    tail = tuple(int(x) for x in index) if isinstance(index, (tuple, list)) else (int(index),)
    return (1 if hard else 0, -table.frequency(pattern, arrangement), 0 if clean else 1) + tail


# ------------------------------------------------------------------------------- the selection's table
#: Frames per key child; the children run side by side.
KEY_CHUNK = 250
#: CPU seconds one key child may use per frame it holds (see _run_key_child).
KEY_SECONDS_PER_FRAME = 20.0
_KEY_MARKER = "__DELFIN_R2_KEYS__"
#: The judge configuration the keys are defined under (the table's ``key_version``).
KEY_CONFIG = "paper_2026"


def _rows_to_atoms(rows) -> list:
    atoms = []
    for row in rows:
        p = str(row).split()
        if len(p) < 4:
            continue
        try:
            atoms.append((p[0], float(p[1]), float(p[2]), float(p[3])))
        except ValueError:
            continue
    return atoms


def _key_child_command() -> list:
    import sys
    return [sys.executable, "-m", "delfin.crystaltables.ranking"]


def _run_key_child(smiles: str, frames, timeout: float) -> Tuple[Optional[str], list, Optional[str]]:
    """One child: ``(pattern, keys, error)`` for ``frames`` (lists of coordinate rows).

    *timeout* counts the CPU seconds of the child's process tree
    (:func:`delfin.common.manta_build.process_tree_cpu_seconds`), as the judge's
    idle limit does: a child that only waits -- for a disk that stalls, for a
    core on a loaded machine -- uses none, so the machine's load cannot take
    the keys away.  :data:`delfin.common.weddell_judge.WALL_BACKSTOP_FACTOR`
    times *timeout* in wall-clock seconds stops a child blocked for good, and
    says so; without ``/proc`` *timeout* is wall-clock seconds, as before.
    """
    import json
    import subprocess
    import time
    from delfin.common.manta_build import kill_process_group, process_tree_cpu_seconds
    from delfin.common.weddell_judge import CPU_POLL_SECONDS, WALL_BACKSTOP_FACTOR, _judge_child_env
    env = _judge_child_env(KEY_CONFIG)
    proc = subprocess.Popen(_key_child_command(),
                            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True, env=env, start_new_session=True)
    start = time.monotonic()
    cpu0 = process_tree_cpu_seconds(proc.pid)
    payload: Optional[str] = json.dumps({"smiles": smiles, "frames": frames})
    while True:
        try:
            out, err = proc.communicate(input=payload, timeout=CPU_POLL_SECONDS)
            break
        except subprocess.TimeoutExpired:
            payload = None                     # written already; communicate goes on reading
        cpu = process_tree_cpu_seconds(proc.pid) if cpu0 is not None else None
        wall = time.monotonic() - start
        why = ""
        if cpu0 is None:
            if wall >= float(timeout):
                why = f"the key child was stopped after {timeout:g} s"
        elif cpu is not None and cpu - cpu0 >= float(timeout):
            why = f"the key child was stopped after {timeout:g} s of CPU time"
        elif wall >= float(timeout) * WALL_BACKSTOP_FACTOR:
            why = (f"the key child was stopped by the wall-clock backstop after "
                   f"{float(timeout) * WALL_BACKSTOP_FACTOR:g} s, having used less than "
                   f"{timeout:g} s of CPU time (blocked or deadlocked)")
        if why:
            kill_process_group(proc)
            return None, [None] * len(frames), why
    for line in (out or "").splitlines():
        idx = line.find(_KEY_MARKER)
        if idx >= 0:
            ans = json.loads(line[idx + len(_KEY_MARKER):])
            return ans.get("pattern"), list(ans.get("keys") or []), ans.get("error")
    tail = " | ".join((err or "").strip().splitlines()[-3:])
    return None, [None] * len(frames), f"the key child ended without an answer (exit {proc.returncode}): {tail}"


def frame_keys(frames, smiles: str, *, workers: int = 1
               ) -> Tuple[Optional[str], List[Optional[str]], List[str]]:
    """``(pattern, arrangement key per frame, errors)`` of built frames (coordinate rows).

    Read by :func:`delfin.crystaltables.ranking_build.rk_frame_keys` -- the one definition
    the table build and the evaluation share -- in child processes under the judge
    configuration the keys are defined in (this process's environment is not touched).
    A frame without a key, or of a chunk whose child failed, has ``None``.
    """
    from concurrent.futures import ThreadPoolExecutor
    frames = [list(f) for f in frames]
    if not frames or not smiles:
        return None, [None] * len(frames), []
    chunks = [frames[i:i + KEY_CHUNK] for i in range(0, len(frames), KEY_CHUNK)]
    with ThreadPoolExecutor(max_workers=max(1, min(int(workers), len(chunks)))) as pool:
        answers = list(pool.map(lambda c: _run_key_child(smiles, c, KEY_SECONDS_PER_FRAME * len(c) + 60),
                                chunks))
    pattern = next((p for p, _k, _e in answers if p), None)
    keys: List[Optional[str]] = []
    errors: List[str] = []
    for (_p, ks, err), chunk in zip(answers, chunks):
        ks = (list(ks) + [None] * len(chunk))[:len(chunk)]
        keys.extend(ks)
        if err:
            errors.append(err)
    return pattern, keys, errors


@dataclass
class SelectionTable:
    """The crystal-frequency table as the WEDDELL selection reads it (R2)."""

    table: RankingTable
    shipped_content_sha256: Optional[str] = None

    @property
    def name(self) -> str:
        return f"crystal_frequency ({self.table.origin})"

    @property
    def version(self) -> str:
        return f"key version {self.table.key_version or '?'}, content {self.content_sha256[:16]}"

    @property
    def content_sha256(self) -> str:
        from delfin.crystaltables import table_content_sha256
        return table_content_sha256(self.table.path) if self.table.path else ""

    def frequency(self, pattern: Optional[str], arrangement: Optional[str]) -> int:
        return self.table.frequency(pattern or "", arrangement)

    def support(self, pattern: Optional[str]) -> int:
        return self.table.support(pattern or "")

    def n_arrangements(self, pattern: Optional[str]) -> int:
        return len(self.table.rows.get(pattern or "", {}))

    def frame_keys(self, frames, smiles: str, workers: int = 1):
        return frame_keys(frames, smiles, workers=workers)

    def provenance(self) -> Dict[str, object]:
        """Which table ran: origin (folder, env, shipped), path, source marker, key version,
        its content checksum and the shipped table's (``same_as_shipped``)."""
        from delfin.crystaltables import _ct_home_relative
        mine = self.content_sha256
        return {"origin": self.table.origin, "path": _ct_home_relative(self.table.path),
                "source": self.table.source, "key_version": self.table.key_version,
                "key_config": KEY_CONFIG, "patterns": len(self.table.rows),
                "rows": sum(len(v) for v in self.table.rows.values()),
                "content_sha256": mine, "shipped_content_sha256": self.shipped_content_sha256,
                "same_as_shipped": bool(mine) and mine == self.shipped_content_sha256}


def selection_table(environ: Optional[MutableMapping[str, str]] = None) -> Optional[SelectionTable]:
    """The table ``SELECTION_RANKING=CRYSTAL`` reads, or None (the selection then runs CLEAN).

    ``DELFIN_RANKING_TABLE``, else the crystal-tables folder (``ranking/crystal_frequency.tsv``),
    else the shipped COD table; a missing or empty file counts as none.
    """
    tab = load_ranking_table(environ=environ)
    if not tab.rows:
        return None
    shipped = RANKING_SLOT.shipped
    from delfin.crystaltables import table_content_sha256
    ship_sha = table_content_sha256(shipped) if shipped and os.path.isfile(shipped) else None
    return SelectionTable(table=tab, shipped_content_sha256=ship_sha)


def _child_main() -> int:
    """The key child: ``{smiles, frames}`` on stdin, one marked JSON line out."""
    import json
    import sys
    from delfin.crystaltables import ranking_build as RB
    req = json.loads(sys.stdin.read())
    frames = [_rows_to_atoms(rows) for rows in req.get("frames") or []]
    try:
        pattern, keys = RB.rk_frame_keys(frames, str(req.get("smiles") or ""))
    except Exception as exc:  # noqa: BLE001 - reported to the parent
        sys.stdout.write("\n" + _KEY_MARKER + json.dumps({"pattern": None, "keys": [None] * len(frames),
                                                          "error": f"{type(exc).__name__}: {exc}"}) + "\n")
        return 0
    sys.stdout.write("\n" + _KEY_MARKER + json.dumps({"pattern": pattern, "keys": keys}) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(_child_main())
