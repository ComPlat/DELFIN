#!/usr/bin/env python
"""sp3veto6k -- wird das geschuetzte sp3-Zentrum vom NACHBARN doch verflacht?

WOZU (27.08.2026).  `_arom_planarize.correct_xyz` baut

    _all_ring_atoms = {a for r in rings for a in r}       # rings = ERKANNTE Ringe

und `_flatten_system` benutzt diese Menge als SCHUTZ:

    if j in all_ring_atoms: continue   # gehoert zu einem ANDEREN Aromaten

Das Verbot entfernt den vetoten Ring aus `rings` -- und damit seine Atome aus
`_all_ring_atoms`.  Der Ring wird zwar nicht mehr selbst verflacht, verliert aber
gleichzeitig den Schutz davor, als "erstes Substituentenatom" eines BENACHBARTEN
Aromaten auf DESSEN Ebene gezogen zu werden.  Im schlimmsten Fall wird genau das
sp3-Zentrum, um dessen Haendigkeit es geht, trotzdem flach -- nur diesmal ohne
seinen Ring.

Gemessen wird mit Nenner ueber ALLE geaenderten Systeme:
  A) wie oft feuert das Verbot ueberhaupt (Kristallgeometrie)
  B) wie oft verliert dabei mindestens ein Atom des vetoten Rings den Schutz
  C) wie oft ist DAS SP3-ZENTRUM SELBST unter den ungeschuetzten Atomen

    python sp3veto_schutzloch.py [--jobs N]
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
from typing import Dict, List, Set

_HERE = os.path.dirname(os.path.abspath(__file__))
_M2 = os.path.dirname(_HERE)
_R = os.path.join(_M2, "results")
_CCDC = os.path.join(_M2, "ccdc", "clean_v2")
_SRC = os.environ.get("DELFIN_SRC", _paper_path("DELFIN_dev"))
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

import numpy as np  # noqa: E402

from delfin.manta._arom_planarize import (           # noqa: E402
    _detect_aromatic_rings, _fuse_components, _SP3_SIGMA_DEGREE,
)
from delfin.manta._pi_h_projector import (           # noqa: E402
    _build_geometric_adjacency, _is_metal_sym, _snapshot_md_bonds,
)

sys.path.insert(0, os.path.join(_M2, "weddell", "detectors"))
from ring_piercing import _read_frame0 as _sl_frame0   # noqa: E402

_VETO_ENV = "DELFIN_FFFREE_SP3_PYRAMIDAL_SEAT"


def _sl_one(args):
    rc, path = args
    d: Dict[str, object] = {"refcode": rc, "ok": False}
    try:
        syms, pts = _sl_frame0(path)
        nbrs = _build_geometric_adjacency(syms, pts)
        os.environ[_VETO_ENV] = "0"
        r_off = [tuple(r) for r in _detect_aromatic_rings(syms, pts, nbrs)]
        os.environ[_VETO_ENV] = "1"
        r_on = [tuple(r) for r in _detect_aromatic_rings(syms, pts, nbrs)]
        os.environ[_VETO_ENV] = "0"
    except Exception as exc:
        d["err"] = f"{type(exc).__name__}: {str(exc)[:70]}"
        return rc, d

    set_on = {tuple(sorted(r)) for r in r_on}
    vetoed = [r for r in r_off if tuple(sorted(r)) not in set_on]
    atoms_on: Set[int] = {a for r in r_on for a in r}
    try:
        md = {x for (_m, x) in _snapshot_md_bonds(pts, syms).keys()}
    except Exception:
        md = set()

    # Genau die Atome, die `_flatten_system` mit Schalter AN neu mitzieht:
    # Nachbarn eines UEBERLEBENDEN Ringsystems, die nicht mehr in
    # `_all_ring_atoms` stehen, kein Metall und nicht M-D-geschuetzt sind.
    ungeschuetzt: Set[int] = set()
    for comp in (set(c) for c in _fuse_components(list(r_on))):
        for i in comp:
            for j in nbrs[i]:
                if j in comp or j in atoms_on or j in md:
                    continue
                if _is_metal_sym(syms[j]):
                    continue
                ungeschuetzt.add(j)

    veto_atoms: Set[int] = {a for r in vetoed for a in r}
    sp3_zentren: Set[int] = set()
    for r in vetoed:
        for i in r:
            if sum(1 for j in nbrs[i] if not _is_metal_sym(syms[j])) == _SP3_SIGMA_DEGREE:
                sp3_zentren.add(i)

    d["ok"] = True
    d["veto_fires"] = bool(vetoed)
    d["n_vetoed_rings"] = len(vetoed)
    d["n_sp3_zentren"] = len(sp3_zentren)
    d["n_ring_atoms_ungeschuetzt"] = len(veto_atoms & ungeschuetzt)
    d["ring_ungeschuetzt"] = bool(veto_atoms & ungeschuetzt)
    d["n_sp3_ungeschuetzt"] = len(sp3_zentren & ungeschuetzt)
    d["sp3_ungeschuetzt"] = bool(sp3_zentren & ungeschuetzt)
    return rc, d


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", default="sp3veto6k")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--out", default="~/agent_workspace/"
                                     "FORENSIK_2026_08_27_sp3veto")
    a = ap.parse_args()

    c_off = {f[:-4] for f in os.listdir(os.path.join(_R, f"archive_{a.label}_off_chg"))}
    c_on = {f[:-4] for f in os.listdir(os.path.join(_R, f"archive_{a.label}_on_chg"))}
    CHANGED = sorted(x for x in (c_off & c_on) if x)

    todo = [(rc, os.path.join(_CCDC, rc + ".xyz")) for rc in CHANGED]
    res: Dict[str, Dict] = {}
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for rc, d in ex.map(_sl_one, todo, chunksize=4):
            res[rc] = d
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, f"schutzloch_{a.label}.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)

    ok = [d for d in res.values() if d.get("ok")]
    fires = [d for d in ok if d["veto_fires"]]
    ring_u = [d for d in fires if d["ring_ungeschuetzt"]]
    sp3_u = [d for d in fires if d["sp3_ungeschuetzt"]]
    print(f"=== {a.label}: das Schutzloch in `_all_ring_atoms` (Kristallgeometrie) ===")
    print(f"  geaendert in beiden Armen, Kristall lesbar : {len(ok)} von {len(CHANGED)}")
    print(f"  A) Verbot feuert                          : {len(fires)}/{len(ok)}"
          f" = {len(fires)/max(1,len(ok)):.1%}")
    print(f"  B) davon: vetoter Ring verliert den Schutz: {len(ring_u)}/{len(fires)}"
          f" = {len(ring_u)/max(1,len(fires)):.1%}")
    print(f"  C) davon: DAS SP3-ZENTRUM selbst unschuetz: {len(sp3_u)}/{len(fires)}"
          f" = {len(sp3_u)/max(1,len(fires)):.1%}")
    print(f"     (Anteil an allen geaenderten Systemen  : {len(sp3_u)}/{len(ok)}"
          f" = {len(sp3_u)/max(1,len(ok)):.1%})")
    tot_z = sum(d["n_sp3_zentren"] for d in fires)
    tot_u = sum(d["n_sp3_ungeschuetzt"] for d in fires)
    print(f"\n  sp3-Zentren in vetoten Ringen insgesamt   : {tot_z}")
    print(f"  davon ohne Schutz vor dem Nachbar-Drag    : {tot_u}"
          f" = {tot_u/max(1,tot_z):.1%}")
    if sp3_u:
        print("\n  betroffene Systeme (erste 25):")
        for d in sorted(sp3_u, key=lambda x: -x["n_sp3_ungeschuetzt"])[:25]:
            print(f"    {d['refcode']:<11} sp3-Zentren {d['n_sp3_zentren']:>3}"
                  f"  davon ungeschuetzt {d['n_sp3_ungeschuetzt']:>3}"
                  f"  vetote Ringe {d['n_vetoed_rings']:>2}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
