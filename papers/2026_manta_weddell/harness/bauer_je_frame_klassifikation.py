#!/usr/bin/env python3
"""bauer_je_frame_klassifikation.py -- WER hat JEDEN EINZELNEN Frame gebaut?

Die Bauart steht als zwei unabhaengige Proben in jeder Archiv-xyz:

  (1) ETIKETT   der FF-freie Bauer stellt den Polyeder-Code voran
                ("OC-6-1", "trans-OC-6-3", "SP-4-chelate-2"), der Legacy-Rumpf nie.
  (2) ATOMINDEX 0   `_config_template_mol` legt das Metall per Konstruktion auf Index 0;
                der Legacy-Pfad traegt RDKits eigene Reihenfolge.

Beide werden GEGENEINANDER gehalten (Hausregel: ein Instrument ohne zweites sagt nichts).
Die Regex/Markenliste wird aus `faltung_pfadanteil_ffree_gegen_legacy` IMPORTIERT, nicht
abgeschrieben -- eine zweite Abschrift waere eine zweite Wahrheit.

Ausgabe: results/bauer_frames_<ARCHIVNAME>.json
    { refcode: {"n": Frames, "ff_lab": .., "ff_m0": .., "ff_beide": ..,
                "lg_beide": .., "erst": "FFFREI"|"LEGACY"} }

NUR LESEN.  Kein Bau, kein Auge.

    /opt/delfin311/bin/python harness/bauer_je_frame_klassifikation.py ARCHIVPFAD [ARCHIVPFAD..]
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


import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

_HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HIER)
_WS = _paper_path("MANTA2", workspace=True)

from faltung_pfadanteil_ffree_gegen_legacy import _KOPF, _POLY     # noqa: E402

_METALLE = set(
    "Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge Rb Sr Y Zr Nb Mo Tc Ru Rh "
    "Pd Ag Cd In Sn Sb Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os "
    "Ir Pt Au Hg Tl Pb Bi Po Th U Np Pu Am".split())


def _eine_datei(pfad):
    """(n, ff_lab, ff_m0, ff_beide, lg_beide, erst_bauer) fuer EIN System."""
    try:
        with open(pfad, "r", errors="replace") as fh:
            z = fh.read().splitlines()
    except Exception:
        return None
    n = ff_lab = ff_m0 = ff_beide = lg_beide = 0
    erst = None
    i = 0
    while i < len(z):
        s = z[i].strip()
        if not s:
            i += 1
            continue
        try:
            k = int(s)
        except ValueError:
            i += 1
            continue
        kopf = z[i + 1].strip() if i + 1 < len(z) else ""
        m = _KOPF.match(kopf)
        etikett = m.group(3).strip() if m else kopf
        el = ""
        if i + 2 < len(z):
            t = z[i + 2].split()
            if t:
                el = t[0]
        a = bool(_POLY.match(etikett))          # Probe 1: Polyeder-Etikett
        b = el in _METALLE                       # Probe 2: Metall auf Atomindex 0
        n += 1
        ff_lab += a
        ff_m0 += b
        ff_beide += (a and b)
        lg_beide += ((not a) and (not b))
        if erst is None:
            erst = "FFFREI" if a else "LEGACY"
        i += 2 + k
    if not n:
        return None
    return (n, ff_lab, ff_m0, ff_beide, lg_beide, erst)


def _job(args):
    arch, fn = args
    r = _eine_datei(os.path.join(arch, fn))
    return (fn[:-4], r)


def main() -> int:
    ziele = sys.argv[1:]
    if not ziele:
        print(__doc__)
        return 2
    for arch in ziele:
        arch = arch if os.path.isabs(arch) else os.path.join(_WS, "results", arch)
        name = os.path.basename(arch.rstrip("/"))
        dateien = sorted(f for f in os.listdir(arch) if f.endswith(".xyz"))
        out = {}
        with ProcessPoolExecutor(max_workers=16) as ex:
            for rc, r in ex.map(_job, ((arch, f) for f in dateien), chunksize=64):
                if r is None:
                    continue
                n, fl, fm, fb, lb, erst = r
                out[rc] = {"n": n, "ff_lab": fl, "ff_m0": fm,
                           "ff_beide": fb, "lg_beide": lb, "erst": erst}
        ziel = os.path.join(_WS, "results", f"bauer_frames_{name}.json")
        json.dump(out, open(ziel, "w"))
        nf = sum(v["n"] for v in out.values())
        fl = sum(v["ff_lab"] for v in out.values())
        fm = sum(v["ff_m0"] for v in out.values())
        einig = sum(v["ff_beide"] + v["lg_beide"] for v in out.values())
        print(f"{name:<30} Systeme {len(out):>6}  Frames {nf:>8}  "
              f"FF-Etikett {fl:>8} ({100.0*fl/max(1,nf):5.2f} %)  "
              f"Metall0 {fm:>8} ({100.0*fm/max(1,nf):5.2f} %)  "
              f"EINIG {einig:>8} ({100.0*einig/max(1,nf):5.2f} %)  -> {ziel}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
