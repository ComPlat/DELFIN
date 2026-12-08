#!/usr/bin/env python
"""Wie viele sp2-Zentren BEWACHT das Planaritaetsverbot -- vorher gegen nachher?

WOZU (25.08.2026).  `DELFIN_FFFREE_PLANAR_KEEP` verbietet dem Verfeinerer, ein flach
gelegtes Zentrum wieder aus der Ebene zu schieben.  Er hatte ZWEIMAL Reichweite 0/24,
und die notierte Erklaerung (Schalter zur Importzeit gelesen) ist verbraucht: der
zweite Lauf (`reach_history.jsonl` Zeile 36, delfin_commit be0bf462) lief bereits MIT
der Reparatur und blieb bei null.

Der verbleibende Grund lag in der WACHPOPULATION.  `refine._walsh_sums` verlangte
GENAU DREI SCHWERE Nachbarn und warf H hinaus.  Ein sp2-C-H -- aromatisch, Imin,
Vinyl, Aldehyd -- hat aber ZWEI schwere und EIN H und fiel damit durch.  Beide
Detektoren, die diese Defektklasse zaehlen, rechnen H als vollen sigma-Nachbarn
(`find_pyramidalization.py:457`, `smiles_geometry_check.py:191-193`).  Ein Waechter,
der eine ANDERE Menge bewacht als die gemessene, kann per Konstruktion nichts
verhindern.

DIESES WERKZEUG ZAEHLT BEIDE MENGEN auf echten Frames, mit der ECHTEN Funktion des
Bauers -- kein Nachbau.  Das Verhaeltnis IST die Erklaerung fuer 0/24, in einer Zahl.

⚠ DELFIN ZUERST IMPORTIEREN: mehrere Augendetektoren schieben den oeffentlichen Baum
an den Anfang des Suchpfads.

Kein Bau, kein Schreiben.

    python walsh_wachpopulation.py <archiv> [--max N]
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
from collections import Counter

_DEV = _paper_path("DELFIN_dev")
sys.path.insert(0, _DEV)

import numpy as np                                          # noqa: E402
from delfin.manta import refine as RF                       # noqa: E402
import delfin.manta._bond_decollapse as bd            # noqa: E402

if not os.path.abspath(RF.__file__).startswith(_DEV + os.sep):
    raise SystemExit(f"ABBRUCH: refine kam aus {RF.__file__}, erwartet {_DEV}")


def _ww_frames(pfad, nmax):
    aus = []
    with open(pfad) as fh:
        z = fh.read().splitlines()
    i = 0
    while i < len(z) and len(aus) < nmax:
        k = z[i].strip()
        if not k:
            i += 1
            continue
        try:
            n = int(k)
        except ValueError:
            i += 1
            continue
        at = []
        for j in range(i + 2, min(i + 2 + n, len(z))):
            t = z[j].split()
            if len(t) >= 4:
                try:
                    at.append((t[0], float(t[1]), float(t[2]), float(t[3])))
                except ValueError:
                    pass
        if len(at) == n:
            aus.append(at)
        i += 2 + n
    return aus


def main() -> int:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        print(__doc__)
        return 1
    archiv = args[0]
    nmax = int(sys.argv[sys.argv.index("--max") + 1]) if "--max" in sys.argv else 300

    dateien = sorted(f for f in os.listdir(archiv) if f.endswith(".xyz"))[:nmax]
    c = Counter()
    for f in dateien:
        try:
            frames = _ww_frames(os.path.join(archiv, f), 6)
        except Exception:
            c["unlesbar"] += 1
            continue
        if not frames:
            continue
        c["systeme"] += 1
        for at in frames:
            syms = [a[0] for a in at]
            P = np.array([(a[1], a[2], a[3]) for a in at], float)
            try:
                _b, _bonded, adj = RF._bonds_adj(syms, P)   # die ECHTE Funktion des Bauers
            except Exception:
                c["kein_graph"] += 1
                continue
            c["frames"] += 1
            for i, nb in enumerate(adj):
                if syms[i] == "H" or bd._is_metal(syms[i]):
                    continue
                schwer = [k for k in nb if syms[k] != "H" and not bd._is_metal(syms[k])]
                sigma = [k for k in nb if not bd._is_metal(syms[k])]
                alt = (len(schwer) == 3)
                neu = (len(schwer) == 3) or (len(sigma) == 3 and len(schwer) >= 1)   # Vorrangwahl, wie refine.py
                if alt:
                    c["ALT_drei_schwer"] += 1
                if neu:
                    c["NEU_drei_sigma"] += 1
                if neu and not alt:
                    c["NEU_dazugekommen"] += 1
                    # welches Element traegt das H?
                    c["dazu_" + syms[i]] += 1
                if alt and not neu:
                    c["ALT_verloren"] += 1

    a, n = c["ALT_drei_schwer"], c["NEU_drei_sigma"]
    print(f"\n=== {archiv} ===  {c['systeme']} Systeme, {c['frames']} Frames")
    print(f"  ALT  (genau 3 SCHWERE Nachbarn)          {a:>8}  Zentren")
    print(f"  NEU  (genau 3 sigma, davon >=1 schwer)   {n:>8}  Zentren")
    print(f"  dazugekommen                             {c['NEU_dazugekommen']:>8}"
          f"   ({c['NEU_dazugekommen']*100.0/max(1,n):.1f} % der neuen Menge)")
    if c["ALT_verloren"]:
        print(f"  ⚠ VERLOREN gegenueber alt                {c['ALT_verloren']:>8}"
              f"   -- muss 0 sein, sonst ist die neue Menge keine Obermenge")
    print(f"\n  FAKTOR  neu/alt = {n/max(1,a):.2f}x")
    if a and n > a:
        print(f"  ⇒ Das Verbot bewachte bisher {a*100.0/n:.1f} % der Zentren, die die")
        print(f"    Detektoren zaehlen.  Die uebrigen {100-a*100.0/n:.1f} % waren unsichtbar --")
        print(f"    das ist die Erklaerung fuer zweimal 0/24, ohne jeden weiteren Defekt.")
    print("\n  Neu dazugekommene Zentren nach Element:")
    for k in sorted(x for x in c if x.startswith("dazu_")):
        print(f"    {k[5:]:<3} {c[k]:>7}")
    print("\n  ⚠ NENNER: `frames` ist die Zahl der Frames MIT Bindungsgraph.  Ist")
    print("    `kein_graph` gross, sagt alles darueber wenig.")
    if c["kein_graph"]:
        print(f"    kein_graph = {c['kein_graph']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
