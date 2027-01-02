"""Gold frames of the WEDDELL2_FINE_ORDER tests, and the md5 of their readings and both orders.

The ensemble: the two CC0 COD frames of ``tests/data/cod_coord_golden`` (COD data only), each with a
planted copy (one metal-ligand bond 8 % longer) and a jittered copy (seeded), labelled
``candidate k`` as the funnel labels its frames.  :func:`gold_readings_and_orders` judges them with
the judge configuration the dashboard runs (``best``, real judge children), once through
``judge_xyz`` for SORT FRAMES and once through ``judge_candidates`` for the funnel, and returns the
readings, the SORT FRAMES order and the funnel order; :func:`gold_md5` is the md5 of each, floats
to 6 decimals so the pin does not hang on the last bit of a platform's arithmetic.

The same module computes the base pin from an export of origin/main (the coordinator's probe
imports it with that tree on the path): one definition for the pin and the test.
"""
from __future__ import annotations

import hashlib
import json
import os
from typing import Any, Dict, List, Tuple

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LOCAL_DATA = os.path.join(HERE, "data", "cod_coord_golden")
LOCAL_FRAMES = ("2023245.xyz", "2225561_sc112.xyz")
#: Variables a gold run never inherits (the run sets what it needs itself).
GOLD_DROP_PREFIXES = ("WEDDELL2_", "DELFIN_TABLE_", "DELFIN_CRYSTAL_TABLES")


def gold_read(name: str) -> Tuple[List[str], np.ndarray]:
    with open(os.path.join(LOCAL_DATA, name), encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    n = int(lines[0].split()[0])
    syms, pts = [], []
    for ln in lines[2:2 + n]:
        t = ln.split()
        syms.append(t[0])
        pts.append([float(x) for x in t[1:4]])
    return syms, np.array(pts, float)


def _gold_metal_bond(syms, pts):
    """(metal, donor) of the first metal-ligand bond by a plain distance rule."""
    metals = {"Fe", "Co", "Ni", "Cu", "Zn", "Mn", "Cr", "Ru", "Rh", "Pd", "Ag", "Pt", "Au", "Ir", "Os",
              "Mo", "W", "V", "Ti", "Cd", "Hg", "Re"}
    m = next(i for i, e in enumerate(syms) if e in metals)
    d = min((i for i in range(len(syms)) if i != m and syms[i] != "H"),
            key=lambda i: float(np.linalg.norm(pts[i] - pts[m])))
    return m, d


def gold_frames() -> List[Tuple[List[str], np.ndarray]]:
    """The six gold frames: per COD frame the crystal, a planted copy, a jittered copy."""
    rng = np.random.RandomState(20261231)
    out = []
    for name in LOCAL_FRAMES:
        syms, pts = gold_read(name)
        m, d = _gold_metal_bond(syms, pts)
        planted = pts.copy()
        planted[d] = pts[m] + (pts[d] - pts[m]) * 1.08
        jittered = pts + rng.normal(0.0, 0.03, pts.shape)
        out += [(syms, pts), (syms, planted), (syms, jittered)]
    return out


def gold_rows(syms, pts) -> List[str]:
    return [f"{s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}" for s, p in zip(syms, pts)]


def gold_text(frames) -> str:
    return "".join(f"{len(s)}\ncandidate {k}\n" + "\n".join(gold_rows(s, p)) + "\n"
                   for k, (s, p) in enumerate(frames))


def _gold_canon(obj: Any) -> Any:
    if isinstance(obj, float):
        return round(obj, 6)
    if isinstance(obj, dict):
        return {str(k): _gold_canon(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_gold_canon(v) for v in obj]
    return obj


def gold_md5(obj: Any) -> str:
    blob = json.dumps(_gold_canon(obj), sort_keys=True, default=str)
    return hashlib.md5(blob.encode()).hexdigest()


def gold_readings_and_orders(config: str = "best") -> Dict[str, Any]:
    """``{readings, sort, funnel, judge}``: the judge records of the gold frames, the SORT FRAMES
    order (order_by_realism), the funnel order (rank_candidates, no crystal table) and the
    funnel's ``cand.judge`` of each frame.  The caller sets the environment."""
    from delfin.common import weddell_judge as wj
    from delfin.dashboard.weddell_check import order_by_realism
    from delfin.workflows import selection

    frames = gold_frames()
    rec = wj.judge_xyz(gold_text(frames), None, mode="full", config=config, frames="all", workers=1)
    readings = list(rec.get("frames") or [])
    cands = [selection.Candidate(index=k, coords=gold_rows(s, p), label=f"g{k}", tool="t", tool_rank=0,
                                 emitted=k) for k, (s, p) in enumerate(frames)]
    selection.judge_candidates(cands, "", config_name=config, workers=1)
    funnel = [c.index for c in selection.rank_candidates(cands, table=None, pattern=None)]
    return {"readings": readings, "sort": order_by_realism(readings), "funnel": funnel,
            "judge": [c.judge for c in cands], "error": rec.get("error")}


#: Fields of a reading that name the environment, not the judgement: the isomer dedup method is
#: "molbar" where molbar is installed and "kabsch_fallback" where it is not (CI py3.11 against the
#: local py3.13), with the same isomer count.  The readings digest leaves them out; test 7 checks
#: them apart (the same on and off).
GOLD_ENV_FIELDS = (("isomers", "dedup_method"),)


def gold_env_free(readings: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """The readings without :data:`GOLD_ENV_FIELDS` (copies; the readings stay as they are)."""
    out = []
    for r in readings:
        r = dict(r)
        for outer, inner in GOLD_ENV_FIELDS:
            if isinstance(r.get(outer), dict):
                r[outer] = {k: v for k, v in r[outer].items() if k != inner}
        out.append(r)
    return out


def gold_digest(result: Dict[str, Any]) -> Dict[str, str]:
    """md5 of the readings (without :data:`GOLD_ENV_FIELDS`), the SORT FRAMES order, the funnel
    order and the funnel's readings."""
    out = {k: gold_md5(result[k]) for k in ("sort", "funnel", "judge")}
    out["readings"] = gold_md5(gold_env_free(result["readings"]))
    return out
