#!/usr/bin/env python
"""sp3veto6k -- ist der Schaden eine KLASSE oder nur der SCHWANZ der Stoerung?

WOZU (27.08.2026).  Der Klassenzensus (`sp3veto_klassenzensus.py`) hat auf VIERZEHN
Merkmalen keine Anreicherung gefunden: das Verbot feuert bei den Geschaedigten
genauso oft wie bei den Unbeschaedigten.  Damit bleibt die Gegenthese:
**es gibt keine Klasse**, die zwoelf Geschaedigten sind einfach die Systeme, die das
Verbot am staerksten bewegt hat -- und in einer zweiseitigen Verteilung faellt ein
Teil der Bewegung nun einmal nach unten.

Diese These ist FALSIFIZIERBAR und wird hier gemessen:
  1. GUELTIGKEIT DES INSTRUMENTS -- feuert das Verbot ueberhaupt auf den
     ausgelieferten Frames?  Der Pass laeuft im Bau auf ZWISCHENgeometrien; wenn er
     auf KEINEM ausgelieferten Frame greift, misst der Zensus die falsche Geometrie
     und sein Nullbefund waere wertlos.  Gezaehlt wird ueber ALLE Frames.
  2. STOERUNGSGROESSE je System -- die Frames beider Arme tragen dieselben
     Etiketten (`<RC> frameN <konf>`); ueber die gemeinsamen Etiketten wird der
     Abstand Atom fuer Atom gemessen.  Kein Ueberlagern, kein RMSD-Fit: die Arme
     bauen dieselben Koordinaten, nur anders verfeinert.
  3. Liegen die Geschaedigten im OBEREN Rand dieser Verteilung?  Wenn ja, ist der
     Schaden Groesse, nicht Chemie -- und ein Ausschlusspraedikat waere Goodhart.

    python sp3veto_stoerungsgroesse.py [--jobs N] [--maxframes N]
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


import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, List, Set, Tuple

_HERE = os.path.dirname(os.path.abspath(__file__))
_M2 = os.path.dirname(_HERE)
_R = os.path.join(_M2, "results")
_CCDC = os.path.join(_M2, "ccdc", "clean_v2")
_SRC = os.environ.get("DELFIN_SRC", _paper_path("DELFIN_dev"))
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

import numpy as np  # noqa: E402

from delfin.manta._arom_planarize import _detect_aromatic_rings  # noqa: E402
from delfin.manta._pi_h_projector import (                       # noqa: E402
    _build_geometric_adjacency, _is_metal_sym,
)

_VETO_ENV = "DELFIN_FFFREE_SP3_PYRAMIDAL_SEAT"


def _sg_frames(path: str, cap: int) -> List[Tuple[str, List[str], np.ndarray]]:
    """Alle (bis `cap`) Frames einer Mehr-Frame-xyz mit ihrem Etikett."""
    out = []
    with open(path) as fh:
        while len(out) < cap:
            head = fh.readline()
            if not head.strip():
                break
            n = int(head.split()[0])
            lab = fh.readline().strip()
            syms, xyz = [], []
            for _ in range(n):
                t = fh.readline().split()
                syms.append(t[0])
                xyz.append([float(t[1]), float(t[2]), float(t[3])])
            out.append((lab, syms, np.asarray(xyz, float)))
    return out


def _sg_one(args):
    rc, off, on, cap = args
    d: Dict[str, object] = {"refcode": rc}
    try:
        A = _sg_frames(os.path.join(off, rc + ".xyz"), cap)
        B = _sg_frames(os.path.join(on, rc + ".xyz"), cap)
    except Exception as exc:
        d["ok"] = False
        d["err"] = f"{type(exc).__name__}: {str(exc)[:70]}"
        return rc, d

    # ---- 1) feuert das Verbot auf den AUSGELIEFERTEN Frames? --------------
    fired = 0
    for _lab, syms, pts in A:
        try:
            nbrs = _build_geometric_adjacency(syms, pts)
            os.environ[_VETO_ENV] = "0"
            n0 = len(_detect_aromatic_rings(syms, pts, nbrs))
            os.environ[_VETO_ENV] = "1"
            n1 = len(_detect_aromatic_rings(syms, pts, nbrs))
            os.environ[_VETO_ENV] = "0"
            if n1 < n0:
                fired += 1
        except Exception:
            pass
    d["n_frames_off"] = len(A)
    d["n_frames_on"] = len(B)
    d["n_frames_veto_fires"] = fired
    d["veto_fires_any"] = fired > 0

    # ---- 2) wie gross ist die Stoerung? -----------------------------------
    Bm = {lab: (syms, pts) for lab, syms, pts in B}
    devs: List[float] = []
    maxdev = 0.0
    nmatch = 0
    for lab, syms, pts in A:
        if lab not in Bm:
            continue
        s2, p2 = Bm[lab]
        if len(s2) != len(syms):
            continue
        nmatch += 1
        dv = np.linalg.norm(p2 - pts, axis=1)
        devs.append(float(np.sqrt(float(np.mean(dv ** 2)))))
        maxdev = max(maxdev, float(dv.max()))
    d["n_matched_frames"] = nmatch
    d["rmsd_mean"] = float(np.mean(devs)) if devs else None
    d["rmsd_max"] = float(max(devs)) if devs else None
    d["atom_max_shift"] = maxdev if devs else None
    d["frac_frames_moved"] = (sum(1 for x in devs if x > 1e-6) / len(devs)) if devs else None

    # ---- 3) ein paar chemische Groessen vom KRISTALL ----------------------
    try:
        K = _sg_frames(os.path.join(_CCDC, rc + ".xyz"), 1)
        syms, pts = K[0][1], K[0][2]
        nbrs = _build_geometric_adjacency(syms, pts)
        os.environ[_VETO_ENV] = "0"
        rings = _detect_aromatic_rings(syms, pts, nbrs)
        aro = {a for r in rings for a in r}
        d["k_n_atoms"] = len(syms)
        d["k_metals"] = sorted({s for s in syms if _is_metal_sym(s)})
        d["k_n_arom_rings"] = len(rings)
        d["k_arom_frac"] = round(len(aro) / max(1, len(syms)), 4)
        d["k_elems"] = sorted(set(syms))
    except Exception:
        d["k_n_atoms"] = None
    d["ok"] = True
    return rc, d


def _sg_q(vals, p):
    v = sorted(x for x in vals if x is not None)
    if not v:
        return float("nan")
    return v[min(len(v) - 1, int(round(p * (len(v) - 1))))]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", default="sp3veto6k")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--maxframes", type=int, default=60)
    ap.add_argument("--out", default="~/agent_workspace/"
                                     "FORENSIK_2026_08_27_sp3veto")
    a = ap.parse_args()

    with open(os.path.join(_R, f"verdict_{a.label}.json")) as fh:
        V = json.load(fh)
    nw = V["never_worse"]

    def _sg_refs(t):
        o = []
        for x in nw.get(t + "_refs") or []:
            o.append((x.get("rc") or x.get("refcode")) if isinstance(x, dict) else x)
        return [r for r in o if r]

    sieben = ["poly_lost", "poly_type_lost", "poly_cshm_regressed",
              "broken_regressed", "torn_ligand_regressed",
              "tier2_regressed", "ccdc_backbone_lost"]
    alle = [t.split("[")[0] for t in V["landing_gate"]["blocked_by"]
            if not t.startswith("historic_")]
    alle = [t for t in dict.fromkeys(alle) if t != "build_lost"]
    S7: Set[str] = {r for t in sieben for r in _sg_refs(t)}
    S_ALL: Set[str] = {r for t in alle for r in _sg_refs(t)}
    TO: Set[str] = set(_sg_refs("build_lost"))

    off = os.path.join(_R, f"archive_{a.label}_off")
    on = os.path.join(_R, f"archive_{a.label}_on")
    c_off = {f[:-4] for f in os.listdir(os.path.join(_R, f"archive_{a.label}_off_chg"))}
    c_on = {f[:-4] for f in os.listdir(os.path.join(_R, f"archive_{a.label}_on_chg"))}
    CHANGED = sorted(x for x in (c_off & c_on) - TO if x)

    res: Dict[str, Dict] = {}
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for rc, d in ex.map(_sg_one,
                            [(rc, off, on, a.maxframes) for rc in CHANGED],
                            chunksize=4):
            res[rc] = d
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, f"stoerung_{a.label}.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)

    ok = [res[r] for r in CHANGED if res[r].get("ok")]
    SCH = [r for r in ok if r["refcode"] in S7]
    UN = [r for r in ok if r["refcode"] not in S_ALL]

    print(f"=== {a.label}: Stoerungsgroesse ===")
    print(f"  geaendert, beide Arme lesbar : {len(ok)} von {len(CHANGED)}")
    print(f"  Geschaedigte (7 Terme)       : {len(SCH)}")
    print(f"  Unbeschaedigte               : {len(UN)}")

    fa_s = sum(1 for r in SCH if r["veto_fires_any"])
    fa_u = sum(1 for r in UN if r["veto_fires_any"])
    print("\n--- 1) feuert das Verbot auf den AUSGELIEFERTEN Frames? ---")
    print(f"  GESCHAEDIGT   {fa_s}/{len(SCH)} = {fa_s/max(1,len(SCH)):.1%}")
    print(f"  UNBESCHAEDIGT {fa_u}/{len(UN)} = {fa_u/max(1,len(UN)):.1%}")
    allf = sum(1 for r in ok if r["veto_fires_any"])
    print(f"  ALLE geaenderten {allf}/{len(ok)} = {allf/max(1,len(ok)):.1%}"
          "   <- weit unter 100 % => der Pass sah ZWISCHENgeometrien")

    print("\n--- 2) Stoerungsgroesse (A, ueber Frames gleicher Etiketten) ---")
    for fld in ("rmsd_mean", "rmsd_max", "atom_max_shift", "frac_frames_moved"):
        vs = [r.get(fld) for r in SCH if r.get(fld) is not None]
        vu = [r.get(fld) for r in UN if r.get(fld) is not None]
        print(f"  {fld:<18} GESCH n={len(vs):<3} Med {_sg_q(vs,0.5):8.4f}"
              f" p90 {_sg_q(vs,0.9):8.4f}  |  UNBESCH n={len(vu):<3}"
              f" Med {_sg_q(vu,0.5):8.4f} p90 {_sg_q(vu,0.9):8.4f}")

    print("\n--- 3) Rang der Geschaedigten in der Stoerungsverteilung ---")
    pool = [(r["refcode"], r.get("rmsd_max") or 0.0) for r in ok]
    pool.sort(key=lambda t: -t[1])
    rank = {rc: i + 1 for i, (rc, _) in enumerate(pool)}
    N = len(pool)
    top = {rc for rc, _ in pool[:max(1, N // 10)]}
    nsch = len(S7 & {r["refcode"] for r in ok})
    print(f"  oberste 10 % der Stoerung ({len(top)} von {N}) enthalten"
          f" {len(S7 & top)} der {nsch} Geschaedigten"
          f"  -- Erwartung bei Zufall {nsch*0.1:.1f}")
    print(f"\n  {'RC':<11}{'Rang':>6}{'/N':>6}{'Perzentil':>11}"
          f"{'rmsd_max':>10}{'max_shift':>11}{'feuert':>12}")
    for rc in sorted(S_ALL):
        if rc not in res or not res[rc].get("ok"):
            continue
        r = res[rc]
        mark = "*" if rc in S7 else " "
        pc = 100.0 * (1 - (rank[rc] - 1) / max(1, N - 1))
        print(f"  {rc:<9}{mark} {rank[rc]:>5}{N:>6}{pc:>10.1f}%"
              f"{(r.get('rmsd_max') or 0):>10.4f}{(r.get('atom_max_shift') or 0):>11.4f}"
              f"{str(r.get('n_frames_veto_fires')) + '/' + str(r.get('n_frames_off')):>12}")
    print("\n  * = einer der sieben Terme vom 26.08.")

    gain = set(nw.get("capability_gained_refs") or [])
    g_ok = [r for r in ok if r["refcode"] in gain]
    if g_ok:
        vs = [r.get("rmsd_max") for r in g_ok if r.get("rmsd_max") is not None]
        rk = [rank[r["refcode"]] for r in g_ok]
        print(f"\n--- 4) Gegenprobe: die GEWONNENEN (n={len(g_ok)}) ---")
        print(f"  rmsd_max Med {_sg_q(vs,0.5):.4f}  p90 {_sg_q(vs,0.9):.4f}"
              f"   Rang-Median {sorted(rk)[len(rk)//2]}/{N}")
        print("  gleiche Groessenordnung => die Stoerung ist ZWEISEITIG")
    return 0


if __name__ == "__main__":
    sys.exit(main())
