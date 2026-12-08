"""WIE VIELE BINDUNGSENTSCHEIDUNGEN KIPPEN ZWISCHEN DEN RADIENTABELLEN?

Das Auge beantwortet "existiert diese Bindung?" mit SECHS verschiedenen
Kovalenzradien fuer Eisen, verteilt auf 58 Dateien:
    1.32 (34x) · 1.42 (9x) · 1.52 (4x) · 1.50 (2x) · 1.3 (2x) · 1.55 (1x)

`weddell/detectors/_bond_criterion.py` wurde am 14.08. genau dagegen
geschrieben und hat NULL Importeure.  Sein eigener Kopf nennt den Grund, warum
das nie aufgefallen ist:

    "⚠ DIESER FEHLER IST IN BEIDEN A/B-ARMEN GLEICH.  Er ist eine KONSTANTE und
     kein Test und verschwindet in jeder Differenz -- kein A/B der Welt findet
     ihn."

Die zwei groessten Familien unterscheiden sich GENAU AM METALL:
    1.32-Familie (find_topology_preservation._COV_RADII):  Mn 1,39 Fe 1,32 Co 1,26
    1.42-Familie (_ccdc_utils.COVRAD):                     Mn 1,50 Fe 1,42 Co 1,38
Der Ligandenteil (P, S, Cl, N, O) ist identisch.  Bei Faktor 1,30 heisst das
fuer Fe-N: Schnitt 2,64 A gegen 2,77 A -- und genau in diesem Fenster liegen
GESTRECKTE Bindungen, ueber die `torn_ligand_regressed` urteilt.

Dieses Werkzeug zaehlt, wie viele Atompaare in echten Frames in dieses Fenster
fallen -- die REICHWEITE der Uneinigkeit, gemessen statt geschaetzt.

⚠️ Beide Tabellen werden IMPORTIERT, nicht abgeschrieben.  Eine dritte Kopie
   waere genau der Fehler, den dieses Werkzeug vermisst.

    python3 harness/bindungsspanne.py <archiv> [n_systeme]
"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import sys
from pathlib import Path

import numpy as np

D = Path(_paper_path("MANTA2/weddell/detectors", workspace=True))
sys.path.insert(0, str(D))
from find_isomer_coverage import parse_multiframe_xyz          # noqa: E402
from find_topology_preservation import _COV_RADII as COV_A     # noqa: E402
from _ccdc_utils import COVRAD as COV_B                        # noqa: E402
from _bond_criterion import BOND_FACTOR                        # noqa: E402


def _spanne(pfad, max_frames=40):
    """(n_paare, n_kippen, beispiele) fuer ein System."""
    n_paare = n_kipp = 0
    bsp = []
    for _i, (_kopf, atome) in enumerate(parse_multiframe_xyz(pfad)):
        if _i >= max_frames:
            break
        syms = [a[0] for a in atome]
        P = np.array([[a[1], a[2], a[3]] for a in atome], float)
        for i in range(len(syms)):
            ra_a, ra_b = COV_A.get(syms[i]), COV_B.get(syms[i])
            if ra_a is None or ra_b is None:
                continue
            for j in range(i + 1, len(syms)):
                rb_a, rb_b = COV_A.get(syms[j]), COV_B.get(syms[j])
                if rb_a is None or rb_b is None:
                    continue
                ca = BOND_FACTOR * (ra_a + rb_a)
                cb = BOND_FACTOR * (ra_b + rb_b)
                if abs(ca - cb) < 1e-9:
                    continue                       # Tabellen einig -> kein Fenster
                n_paare += 1
                d = float(np.linalg.norm(P[i] - P[j]))
                lo, hi = (ca, cb) if ca < cb else (cb, ca)
                if lo <= d < hi:
                    n_kipp += 1
                    if len(bsp) < 3:
                        bsp.append("%s-%s d=%.3f  Fenster %.3f..%.3f"
                                   % (syms[i], syms[j], d, lo, hi))
    return n_paare, n_kipp, bsp


if __name__ == "__main__":
    arch = Path(sys.argv[1])
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    dat = sorted(arch.glob("*.xyz"))[:lim]
    print("Archiv %s -- %d Systeme, Faktor %.2f" % (arch.name, len(dat), BOND_FACTOR))
    print("Tabellen: find_topology_preservation._COV_RADII gegen _ccdc_utils.COVRAD")
    ges_p = ges_k = 0
    betroffen = []
    for p in dat:
        try:
            a, k, b = _spanne(p)
        except Exception:
            continue
        ges_p += a
        ges_k += k
        if k:
            betroffen.append((p.stem, k, b))
    print("\nuneinige Atompaare geprueft: %d" % ges_p)
    print("davon KIPPT die Bindungsentscheidung: %d (%.3f %%)"
          % (ges_k, 100.0 * ges_k / max(1, ges_p)))
    print("betroffene Systeme: %d von %d (%.1f %%)"
          % (len(betroffen), len(dat), 100.0 * len(betroffen) / max(1, len(dat))))
    for rc, k, b in sorted(betroffen, key=lambda x: -x[1])[:8]:
        print("   %-9s %4d gekippte Paare   %s" % (rc, k, b[0] if b else ""))
