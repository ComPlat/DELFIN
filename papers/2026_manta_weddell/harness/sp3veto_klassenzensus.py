#!/usr/bin/env python
"""sp3veto6k -- gibt es eine CHEMISCHE KLASSE hinter den Blockern?

WOZU (27.08.2026).  `DELFIN_FFFREE_SP3_PYRAMIDAL_SEAT` gewinnt 34 Faehigkeiten und
verliert 0, scheitert aber an einer Handvoll Systeme.  Am 26.08. fiel die
As/Sb/Se/Te-These an der GRUNDRATE (41,45 % des Pools tragen so einen Donor).
Dieses Werkzeug fragt jede Kandidatenklasse mit BEIDEN Raten ab:
Anteil unter den Geschaedigten GEGEN Anteil unter den unbeschaedigten Geaenderten.

⚠ KEIN NACHBAU DES MECHANISMUS.  Es werden die ECHTEN Funktionen aus
`delfin.manta._arom_planarize` aufgerufen (`_detect_aromatic_rings` mit Schalter
AUS und AN, `ring_carries_sp3_centre` ueber denselben Grad-Test, `_fuse_components`)
-- eine nachgebaute Ringerkennung waere meine Meinung, nicht der Mechanismus.
Der xyz-Leser wird aus `weddell/detectors/ring_piercing.py` GEHOLT, nicht kopiert.

ZWEI INSTRUMENTE, gegeneinander gehalten:
  K = die KRISTALLGEOMETRIE (ccdc/clean_v2/<RC>.xyz) -- per Definition richtig,
      unabhaengig vom Bau, sagt also etwas ueber die CHEMIE des Systems.
  B = frame 0 aus dem OFF-Arm-Archiv -- die Geometrie, auf der der Pass im Lauf
      wirklich gearbeitet hat.
Ein Merkmal, das nur eines von beiden sieht, gilt nicht.

    python sp3veto_klassenzensus.py [--jobs N] [--label sp3veto6k]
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
from typing import Dict, List, Sequence, Set, Tuple

_HERE = os.path.dirname(os.path.abspath(__file__))
_M2 = os.path.dirname(_HERE)
_R = os.path.join(_M2, "results")
_CCDC = os.path.join(_M2, "ccdc", "clean_v2")
_SRC = os.environ.get("DELFIN_SRC", _paper_path("DELFIN_dev"))
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

import numpy as np  # noqa: E402

from delfin.manta._arom_planarize import (          # noqa: E402
    _detect_aromatic_rings,
    _fuse_components,
    _SP3_SIGMA_DEGREE,
    _COV_RADII,
)
from delfin.manta._pi_h_projector import (          # noqa: E402
    _build_geometric_adjacency,
    _is_metal_sym,
    _snapshot_md_bonds,
)

# EINE QUELLE fuer den Frame-Leser: er steht schon in weddell.  Kopieren waere die
# dritte Fassung derselben acht Zeilen.
sys.path.insert(0, os.path.join(_M2, "weddell", "detectors"))
try:
    from ring_piercing import _read_frame0 as _zv_frame0   # noqa: E402
except Exception:                                          # pragma: no cover
    def _zv_frame0(path):
        L = open(path).read().splitlines()
        n = int(L[0].split()[0])
        s, Q = [], []
        for ln in L[2:2 + n]:
            t = ln.split()
            if len(t) >= 4:
                s.append(t[0])
                Q.append([float(x) for x in t[1:4]])
        return s, np.array(Q, float)

_VETO_ENV = "DELFIN_FFFREE_SP3_PYRAMIDAL_SEAT"
_HEAVY_MG = {"As", "Sb", "Se", "Te"}
# Ein 4. sigma-Partner, dessen Bindung nahe an der Adjazenzschwelle liegt
# (Sigma r_cov + 0.25 A), ist wahrscheinlich gar keine Bindung.  Ein echtes
# sp3-C-C liegt bei d/(ri+rj) ~ 1.01, die Schwelle selbst bei ~1.16.
_SPURIOUS_RATIO = 1.10


def _zv_rings(syms, pts, nbrs, on: bool):
    """Die ECHTE Ringerkennung, einmal mit Schalter AUS, einmal AN."""
    os.environ[_VETO_ENV] = "1" if on else "0"
    try:
        return [tuple(r) for r in _detect_aromatic_rings(syms, pts, nbrs)]
    finally:
        os.environ[_VETO_ENV] = "0"


def _zv_features(syms: List[str], pts: np.ndarray) -> Dict[str, object]:
    nbrs = _build_geometric_adjacency(syms, pts)
    r_off = _zv_rings(syms, pts, nbrs, on=False)
    r_on = _zv_rings(syms, pts, nbrs, on=True)
    set_on = {tuple(sorted(r)) for r in r_on}
    vetoed = [r for r in r_off if tuple(sorted(r)) not in set_on]

    atoms_off: Set[int] = {a for r in r_off for a in r}
    atoms_on: Set[int] = {a for r in r_on for a in r}

    f: Dict[str, object] = {
        "n_atoms": len(syms),
        "metals": sorted({s for s in syms if _is_metal_sym(s)}),
        "heavy_mg": bool(set(syms) & _HEAVY_MG),
        "n_rings_off": len(r_off),
        "n_rings_on": len(r_on),
        "n_vetoed": len(vetoed),
        "veto_fires": bool(vetoed),
    }

    # ---- Fusion / Komponenten -------------------------------------------
    comps_off = [set(c) for c in _fuse_components([tuple(r) for r in r_off])]
    comps_on = [set(c) for c in _fuse_components([tuple(r) for r in r_on])]
    f["n_comps_off"] = len(comps_off)
    f["n_comps_on"] = len(comps_on)
    split = shrunk = lost = 0
    for c in comps_off:
        kids = [d for d in comps_on if d & c]
        if not kids:
            lost += 1
            continue
        if len(kids) >= 2:
            split += 1
        if sum(len(d & c) for d in kids) < len(c):
            shrunk += 1
    f["comp_split"] = split > 0          # ein Ringsystem zerfaellt in zwei Ebenen
    f["comp_lost"] = lost > 0            # ein Ringsystem verschwindet ganz
    f["comp_shrunk"] = shrunk > 0        # ein Ringsystem verliert Atome

    # ---- Nachbarschaft des vetoten Rings zum ueberlebenden Aromaten ------
    fused = bonded = 0
    multi_deg4 = max_deg4 = n_deg4 = n_spur = n_gen = 0
    for r in vetoed:
        rs = set(r)
        if rs & atoms_on:
            fused += 1
        elif any(j in atoms_on for i in r for j in nbrs[i]):
            bonded += 1
        d4 = []
        for i in r:
            part = [j for j in nbrs[i] if not _is_metal_sym(syms[j])]
            if len(part) != _SP3_SIGMA_DEGREE:
                continue
            d4.append(i)
            ratios = []
            for j in part:
                ri = _COV_RADII.get(syms[i], 1.5)
                rj = _COV_RADII.get(syms[j], 1.5)
                ratios.append(float(np.linalg.norm(pts[i] - pts[j])) / (ri + rj))
            if max(ratios) > _SPURIOUS_RATIO:
                n_spur += 1
            else:
                n_gen += 1
        n_deg4 += len(d4)
        max_deg4 = max(max_deg4, len(d4))
        if len(d4) >= 2:
            multi_deg4 += 1
    f["vetoed_fused"] = fused > 0
    f["vetoed_bonded"] = bonded > 0
    f["vetoed_touching"] = (fused + bonded) > 0     # fusioniert ODER gebunden
    f["vetoed_isolated_only"] = bool(vetoed) and (fused + bonded) == 0
    f["n_deg4"] = n_deg4
    f["max_deg4_in_ring"] = max_deg4
    f["multi_deg4_ring"] = multi_deg4 > 0           # These #67: Ring mit >=2 sp3
    f["spurious_deg4"] = n_spur > 0                 # 4. Partner ist keine Bindung
    f["genuine_deg4"] = n_gen > 0
    f["n_spurious_deg4"] = n_spur
    f["n_genuine_deg4"] = n_gen

    # ---- DER MECHANISMUS: neu mitgeschleppte Atome ------------------------
    # `correct_xyz` baut `_all_ring_atoms` aus den ERKANNTEN Ringen.  Faellt ein
    # Ring durch das Verbot, verlieren seine Atome den Schutz
    # `if j in all_ring_atoms: continue` in `_flatten_system` -- und werden vom
    # NACHBARSYSTEM auf DESSEN Ebene gezogen.  Genau das ist eine Bewegung, die
    # es mit Schalter AUS nicht gab.
    try:
        md = {d for (_m, d) in _snapshot_md_bonds(pts, syms).keys()}
    except Exception:
        md = set()

    def _dragged(comps, all_ring):
        out: Set[int] = set()
        for c in comps:
            for i in c:
                for j in nbrs[i]:
                    if j in c or j in all_ring or j in md:
                        continue
                    if _is_metal_sym(syms[j]):
                        continue
                    out.add(j)
        return out

    new_drag = _dragged(comps_on, atoms_on) - _dragged(comps_off, atoms_off)
    f["n_newly_dragged"] = len(new_drag)
    f["newly_dragged"] = bool(new_drag)
    ex_ring = new_drag & (atoms_off - atoms_on)
    f["n_dragged_ex_ring"] = len(ex_ring)
    f["dragged_ex_ring"] = bool(ex_ring)
    return f


def _zv_one(args) -> Tuple[str, Dict[str, object]]:
    rc, arch_off = args
    out: Dict[str, object] = {"refcode": rc}
    for tag, path in (("K", os.path.join(_CCDC, rc + ".xyz")),
                      ("B", os.path.join(arch_off, rc + ".xyz"))):
        try:
            syms, pts = _zv_frame0(path)
            for k, v in _zv_features(syms, pts).items():
                out[f"{tag}_{k}"] = v
            out[f"{tag}_ok"] = True
        except Exception as exc:
            out[f"{tag}_ok"] = False
            out[f"{tag}_err"] = f"{type(exc).__name__}: {str(exc)[:70]}"
    return rc, out


def _zv_rate(rows: Sequence[Dict], key: str) -> Tuple[int, int]:
    """(Treffer, Nenner) -- Nenner nur ueber Systeme, wo das Instrument las."""
    tag = key.split("_", 1)[0]
    n = h = 0
    for r in rows:
        if not r.get(f"{tag}_ok"):
            continue
        n += 1
        if r.get(key):
            h += 1
    return h, n


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", default="sp3veto6k")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--out", default="~/agent_workspace/"
                                     "FORENSIK_2026_08_27_sp3veto")
    a = ap.parse_args()

    with open(os.path.join(_R, f"verdict_{a.label}.json")) as fh:
        V = json.load(fh)
    nw = V["never_worse"]

    def _refs(term):
        out = []
        for x in nw.get(term + "_refs") or []:
            out.append((x.get("rc") or x.get("refcode")) if isinstance(x, dict) else x)
        return [r for r in out if r]

    # Die SIEBEN Terme des 26.08.-Zettels und ALLE nicht-historischen Terme.
    sieben = ["poly_lost", "poly_type_lost", "poly_cshm_regressed",
              "broken_regressed", "torn_ligand_regressed",
              "tier2_regressed", "ccdc_backbone_lost"]
    alle = [t.split("[")[0] for t in V["landing_gate"]["blocked_by"]
            if not t.startswith("historic_")]
    alle = [t for t in dict.fromkeys(alle) if t != "build_lost"]

    S7: Set[str] = {r for t in sieben for r in _refs(t)}
    S15: Set[str] = {r for t in alle for r in _refs(t)}
    TIMEOUT: Set[str] = set(_refs("build_lost"))

    off = os.path.join(_R, f"archive_{a.label}_off")
    c_off = {f[:-4] for f in os.listdir(os.path.join(_R, f"archive_{a.label}_off_chg"))
             if f.endswith(".xyz")}
    c_on = {f[:-4] for f in os.listdir(os.path.join(_R, f"archive_{a.label}_on_chg"))
            if f.endswith(".xyz")}
    CHANGED = sorted((c_off & c_on) - TIMEOUT)

    print(f"=== {a.label}: Klassenzensus ===")
    print(f"  geaendert in BEIDEN Armen  : {len(CHANGED)}")
    print(f"  Blocker 7 Terme (26.08.)   : {len(S7)}  {', '.join(sorted(S7))}")
    print(f"  Blocker alle Terme o. Zeit : {len(S15)}  {', '.join(sorted(S15))}")
    print(f"  davon im geaenderten Satz  : 7er {len(S7 & set(CHANGED))}"
          f"   alle {len(S15 & set(CHANGED))}")

    res: Dict[str, Dict] = {}
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for rc, d in ex.map(_zv_one, [(rc, off) for rc in CHANGED], chunksize=4):
            res[rc] = d

    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, f"zensus_{a.label}.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)

    SCH = [res[r] for r in CHANGED if r in S7]
    UN = [res[r] for r in CHANGED if r not in S15]

    keys = ["veto_fires", "vetoed_fused", "vetoed_bonded", "vetoed_touching",
            "vetoed_isolated_only", "multi_deg4_ring", "spurious_deg4",
            "genuine_deg4", "comp_split", "comp_shrunk", "comp_lost",
            "newly_dragged", "dragged_ex_ring", "heavy_mg"]

    for tag, name in (("K", "KRISTALL (ccdc/clean_v2)"),
                      ("B", "BAU frame0 (OFF-Arm-Archiv)")):
        okS = sum(1 for r in SCH if r.get(f"{tag}_ok"))
        okU = sum(1 for r in UN if r.get(f"{tag}_ok"))
        print(f"\n=== Instrument {tag} -- {name} ===")
        print(f"{'Merkmal':<24} {'GESCHAEDIGT':>19} {'UNBESCHAEDIGT':>19} {'Faktor':>7}")
        print(f"{'':<24} {'n=' + str(okS):>19} {'n=' + str(okU):>19}")
        for k in keys:
            hs, ns = _zv_rate(SCH, f"{tag}_{k}")
            hu, nu = _zv_rate(UN, f"{tag}_{k}")
            ps = hs / ns if ns else float("nan")
            pu = hu / nu if nu else float("nan")
            fac = (ps / pu) if pu else (float("inf") if ps else float("nan"))
            print(f"{k:<24} {hs:>4}/{ns:<4}={ps:7.1%}  {hu:>4}/{nu:<4}={pu:7.1%}"
                  f" {fac:>7.2f}")

    print("\n=== die Blocker einzeln (K = Kristall, B = Bau) ===")
    hdr = ["n_vetoed", "vetoed_fused", "vetoed_bonded", "max_deg4_in_ring",
           "n_newly_dragged", "n_spurious_deg4", "n_genuine_deg4", "comp_split"]
    print(f"{'RC':<11}{'I':<3}" + "".join(f"{h[:11]:>13}" for h in hdr))
    for rc in sorted(S15):
        if rc not in res:
            print(f"{rc:<11}   -- nicht im geaenderten Satz")
            continue
        mark = "*" if rc in S7 else " "
        for tag in ("K", "B"):
            if not res[rc].get(f"{tag}_ok"):
                print(f"{rc:<10}{mark}{tag:<2} -- {res[rc].get(f'{tag}_err', '')}")
                continue
            print(f"{rc:<10}{mark}{tag:<2}"
                  + "".join(f"{str(res[rc].get(f'{tag}_{h}')):>13}" for h in hdr))
    print(f"\n  * = einer der sieben Terme vom 26.08.  Rohdaten: {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
