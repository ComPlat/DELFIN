#!/usr/bin/env python
"""Der KRISTALLMEDIAN der M-C-Bindung, je Metall -- gegen das, was der Bauer ansetzt.

WOZU (24.08.2026).  Definitionsfrei gemessen: die kuerzeste M-C je System liegt im
KRISTALL bei 1,00-1,20 x Idealbindung (120 Systeme), im BAU bei 1,25-1,30 (115).  Der Bau
ist rund 10 % zu lang.  Ursache im Quelltext: `_get_ml_bond_length` findet fuer (Metall, C)
NULL Eintraege in `_METAL_LIGAND_BOND_LENGTHS` und faellt zurueck auf
`Kovalenzsumme + 0,5 A` -- ein Offset, der fuer HARTE DATIVE N/O/P/S-Donoren kalibriert ist
und hier auf eine KOVALENTE Bindung angewendet wird.

WARUM NICHT EINFACH DIE 0,5 STREICHEN.  Der Offset ist zeilenabhaengig
(`_METAL_ROW_OFFSET`), und ein pauschaler Eingriff waere derselbe Fehler wie der, den er
behebt: ein fuer eine Bindungsklasse geeichter Wert, pauschal auf eine andere angewendet.
Der richtige Zielwert steht in den Kristallen.  Dieses Werkzeug holt ihn.

WIE DIE ECHTEN M-C-BINDUNGEN ERKANNT WERDEN -- ohne neue Chemie.
Das Donormodell des Auges (`metric_coord_shape._donors`) besteht auf den KRISTALLEN
muehelos (gemessen: 140 von ~160 unter dem Schnitt).  Seine Donormenge auf einem Kristall
IST daher die Koordinationssphaere.  Genommen werden nur deren C/Si-Donoren -- keine
zweite Bindungserkennung, kein zweiter Nenner.

Kein Bau, kein Schreiben.

    python mc_laenge_kristallmedian.py [--max N] [--min-n K]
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
import sys
from collections import defaultdict

import numpy as np

# ⚠ DELFIN ZUERST.  Mehrere Augendetektoren schieben `~/ComPlat/DELFIN` mit
# `sys.path.insert(0, ...)` an den Anfang; wer das Auge zuerst importiert, bekommt danach
# den OEFFENTLICHEN Stand statt DELFIN_dev.  Am 23.08. hat genau das einen Vergleich
# zeichengleich dieselben Zahlen melden lassen, obwohl der Code sich geaendert hatte.
_DEV = _paper_path("DELFIN_dev")
sys.path.insert(0, _DEV)
from delfin.smiles_converter import _get_ml_bond_length          # noqa: E402

if not os.path.abspath(_get_ml_bond_length.__globals__["__file__"]).startswith(_DEV + os.sep):
    raise SystemExit("ABBRUCH: _get_ml_bond_length kam nicht aus DELFIN_dev.")

_HERE = os.path.dirname(os.path.abspath(__file__))
_M2 = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_M2, "weddell", "detectors"))
sys.path.insert(0, os.path.join(_M2, "weddell"))

import atropisomer_sign as _FR                                   # noqa: E402
import metric_coord_shape as MCS                                 # noqa: E402
bd = MCS.bd                                                      # noqa: E402

CCDC = _paper_path("quality_framework/CCDC_all/clean_v2", workspace=True)


def main() -> int:
    nmax = int(sys.argv[sys.argv.index("--max") + 1]) if "--max" in sys.argv else 4000
    minn = int(sys.argv[sys.argv.index("--min-n") + 1]) if "--min-n" in sys.argv else 8

    dateien = sorted(f for f in os.listdir(CCDC) if f.endswith(".xyz"))[:nmax]
    je_metall = defaultdict(list)          # Metallsymbol -> [d(M-C) in A, ...]
    n_sys = n_mit_mc = 0
    for k, f in enumerate(dateien):
        try:
            fr = _FR._read_frames(os.path.join(CCDC, f))
        except Exception:
            continue
        if not fr:
            continue
        syms, P = fr[0]
        P = np.asarray(P, float)
        n_sys += 1
        hat = False
        for m in range(len(syms)):
            if not bd._is_metal(syms[m]):
                continue
            try:
                don = MCS._donors(list(syms), P, m)
            except Exception:
                continue
            for j in don:
                if not isinstance(j, (int, np.integer)):
                    continue               # Hapto-Schwerpunkt, kein Atomindex
                if syms[j] not in ("C", "Si"):
                    continue
                je_metall[syms[m]].append(float(np.linalg.norm(P[j] - P[m])))
                hat = True
        if hat:
            n_mit_mc += 1
        if (k + 1) % 500 == 0:
            print(f"  ... {k+1}/{len(dateien)}", flush=True)

    print(f"\n=== {n_sys} Kristalle gelesen, {n_mit_mc} mit M-C-Bindung ===")
    print(f"{'Metall':<8}{'n':>6}{'Median':>9}{'p25':>8}{'p75':>8}"
          f"{'Bauer':>9}{'Delta':>8}{'':>3}")
    zeilen = []
    for met, ds in je_metall.items():
        if len(ds) < minn:
            continue
        a = np.array(sorted(ds))
        med = float(np.median(a))
        p25, p75 = float(np.percentile(a, 25)), float(np.percentile(a, 75))
        try:
            bau = float(_get_ml_bond_length(met, "C"))
        except Exception:
            bau = float("nan")
        zeilen.append((met, len(ds), med, p25, p75, bau, bau - med))
    zeilen.sort(key=lambda r: -abs(r[6]))
    for met, n, med, p25, p75, bau, d in zeilen:
        flag = "  <<<" if abs(d) >= 0.15 else ""
        print(f"{met:<8}{n:>6}{med:>9.3f}{p25:>8.3f}{p75:>8.3f}{bau:>9.3f}{d:>+8.3f}{flag}")
    if zeilen:
        ds = [r[6] for r in zeilen]
        print(f"\n  Metalle mit >= {minn} M-C-Bindungen: {len(zeilen)}")
        print(f"  Bauer MINUS Kristallmedian:  Median {np.median(ds):+.3f} A   "
              f"Spanne {min(ds):+.3f} .. {max(ds):+.3f}")
        zu_lang = [r for r in zeilen if r[6] >= 0.15]
        print(f"  Metalle, bei denen der Bauer >= 0,15 A ZU LANG ansetzt: "
              f"{len(zu_lang)} von {len(zeilen)}")
        print("  ⚠ Der Median je Metall ist der ZIELWERT -- nicht die blosse Kovalenzsumme "
              "und nicht ein pauschal gestrichener Offset.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
