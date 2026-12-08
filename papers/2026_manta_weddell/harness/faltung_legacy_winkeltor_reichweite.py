#!/usr/bin/env python3
"""faltung_legacy_winkeltor_reichweite.py -- kostet das Winkeltor den Legacy-Falter die CN3/CN4-Systeme?

DER CODEBEFUND (26.08.2026), zwei Aufrufstellen derselben Funktion:

    converter_backend.py:464   _rpuck.generate(m, frozen=frozen, budget=..., angle_skip={0})
    smiles_converter.py:29961  _rpuck.generate(m, frozen=frozen, budget=48)      <- KEIN angle_skip

`_ring_pucker._has_bad_angles` (Z.499) urteilt ueber JEDES Schwerzentrum mit 3 oder 4
Nachbarn nach dem HYBRIDISIERUNGS-Ideal.  Sein eigener Docstring nennt die Folge:

    "A CN4 metal has nh == 4, so this function would demand 109.5 deg of it -- and a
     square-planar d8 has two 180 deg trans angles, i.e. a 70.5 deg 'error' that no
     pucker caused and no pucker can fix.  Without the exemption EVERY combination is
     rejected for every SP-4 and T-3 complex."

Zentren mit >= 5 Nachbarn werden uebersprungen -- CN5/CN6-Metalle sind also nicht
betroffen, CN3 und CN4 vollstaendig.  Der FF-freie Aufruf nimmt das Metall per
`angle_skip={0}` aus (Metall liegt dort per Konstruktion auf Index 0); der Legacy-Aufruf
tut es nicht -- und koennte es auch nicht mit `{0}`, weil dort RDKits Atomreihenfolge
gilt.

DIESE MESSUNG haelt die geschaetzte Metall-KOORDINATIONSZAHL (Schweratome innerhalb
`M_D_MAX`) gegen die Frage, ob das System eine Faltung TRAEGT -- getrennt nach Bauer.
Faellt die Quote bei CN3/CN4 auf dem LEGACY-Pfad auf ~0, waehrend sie auf dem FF-freien
lebt, ist das Tor der Grund und nicht die Chemie.

⚠ CN aus GEOMETRIE ist eine SCHAETZUNG, nicht der Molgraph, den `_has_bad_angles` liest.
  Sie wird darum nur als Trennmerkmal benutzt, nie als absolute Zahl.
⚠ Der Frameleser wird IMPORTIERT (`pucker_allpaths_reichweite._erstes_frame`), nicht
  neu geschrieben.

NUR LESEN.  Kein Bau, kein Auge.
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


import math
import os
import sys
from collections import Counter, defaultdict

_HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HIER)
sys.path.insert(0, _paper_path("DELFIN_dev"))

from pucker_allpaths_reichweite import _erstes_frame        # noqa: E402
from delfin.manta import _elements as _EL                   # noqa: E402

_ist_metall = _EL.is_metal

ARCHIV = sys.argv[1] if len(sys.argv) > 1 else (
    _paper_path("MANTA2/results/archive_gkfam6kb_on", workspace=True))
LISTEN = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
    _HIER, "_faltung_pfadanteil_listen.txt")
M_D_MAX = float(os.environ.get("WINKEL_MD_MAX", "2.85"))


def _metall_cn(syms, P):
    """(Symbol, CN) des ERSTEN Metalls; CN = Schweratome unter M_D_MAX."""
    mi = None
    for k, s in enumerate(syms):
        if _ist_metall(s):
            mi = k
            break
    if mi is None:
        return (None, None)
    m = P[mi]
    cn = 0
    for k, s in enumerate(syms):
        if k == mi or s == "H":
            continue
        if math.dist(m, P[k]) <= M_D_MAX:
            cn += 1
    return (syms[mi], cn)


def _listen(pfad):
    g, akt = {}, None
    for ln in open(pfad):
        ln = ln.strip()
        if not ln:
            continue
        if ln.startswith("#"):
            akt = ln[1:].split()[0]
            g[akt] = set()
        elif akt:
            g[akt].add(ln)
    return g


def main() -> int:
    g = _listen(LISTEN)
    lg = g.get("bauer_LEGACY", set())
    ff = g.get("bauer_FFFREI", set())
    B = g.get("B_legacy_pucker_r", set())
    A = g.get("A_ffree_pucker_r", set())
    print(f"ARCHIV {ARCHIV}   M-D-Schwelle {M_D_MAX} A")
    print(f"Legacy gebaut {len(lg)} · davon mit Legacy-Faltung {len(B)}")
    print(f"FF-frei gebaut {len(ff)} · davon mit FF-freier Faltung {len(A)}\n")

    for name, menge, falt in (("LEGACY gebaut (generate OHNE angle_skip)", lg, B),
                              ("FF-FREI gebaut (generate MIT angle_skip={0})", ff, A)):
        proc = defaultdict(lambda: [0, 0])
        ohne = Counter()
        for rc in sorted(menge):
            sy, P = _erstes_frame(os.path.join(ARCHIV, rc + ".xyz"))
            if not sy:
                ohne["kein_frame"] += 1
                continue
            _sym, cn = _metall_cn(sy, P)
            if cn is None:
                ohne["kein_metall"] += 1
                continue
            k = cn if cn <= 8 else 9
            proc[k][0] += 1
            if rc in falt:
                proc[k][1] += 1
        print(f"=== {name}: Faltungsquote nach geschaetzter Metall-CN ===")
        print(f"{'CN':>4}{'Systeme':>10}{'mit Faltung':>13}{'Quote':>9}")
        ges = mitfalt = 0
        for k in sorted(proc):
            n, f = proc[k]
            ges += n
            mitfalt += f
            print(f"{('>=9' if k == 9 else k):>4}{n:>10}{f:>13}{100.0*f/max(1,n):>8.1f}%")
        print(f"{'SUM':>4}{ges:>10}{mitfalt:>13}{100.0*mitfalt/max(1,ges):>8.1f}%")
        if ohne:
            print(f"     nicht auswertbar: {dict(ohne)}")
        n34 = sum(proc[k][0] for k in (3, 4) if k in proc)
        f34 = sum(proc[k][1] for k in (3, 4) if k in proc)
        n5p = sum(proc[k][0] for k in proc if k >= 5)
        f5p = sum(proc[k][1] for k in proc if k >= 5)
        print(f"  CN3+CN4 (Winkeltor urteilt ueber das Metall): {f34}/{n34} = "
              f"{100.0*f34/max(1,n34):.2f} %")
        print(f"  CN>=5   (Zentrum wird uebersprungen):         {f5p}/{n5p} = "
              f"{100.0*f5p/max(1,n5p):.2f} %\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
