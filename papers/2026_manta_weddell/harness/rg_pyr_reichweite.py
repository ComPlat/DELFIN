#!/usr/bin/env python
"""Wie oft wuerde die DRITTE Kennzahl des Ruecknahmetors zuschlagen?

WOZU (25.08.2026).  `picopgate6k` ist heute mit rc=3 gestorben: REACH 0/24, beide
Arme byte-identisch.  Das Ruecknahmetor mit `(n_clash, n_bond_out)` nimmt auf 24
Systemen NICHTS zurueck -- es hat keine gemessene Wirkung.

Die dritte Kennzahl (`n_pyr`, Walsh-Winkel > 12 Grad) zielt auf die zwei GROESSTEN
Defektklassen, die zusammen 6939 Masse tragen:
    smiles_hyb-angle  22,18 % unserer Frames, Kristall 0,00 %
    pyramidal_sp2     20,02 % unserer Frames, Kristall 0,98 %
Bevor daraus eine Warteschlangenzeile wird, muss die Zahl auf dem Tisch liegen --
Pflichtregel seit 24.08.: keine Zeile ohne Reichweite aus einem VORHANDENEN Archiv.

WIE GEMESSEN.  Zwei Archive desselben Laufs (Verfeinerer AUS gegen AN), Frames ueber
das ETIKETT gepaart -- genau wie `keep_better` es tut.  Gezaehlt wird, in wievielen
Frames `n_pyr` STEIGT: das ist per Definition die Menge, die das erweiterte Tor
zurueckholen wuerde.  Zum Vergleich stehen die beiden alten Kennzahlen daneben; ist
deren Zahl null und die neue nicht, ist bewiesen, dass die Erweiterung dem Tor seine
Wirkung gibt und nicht nur eine dritte Stelle.

⚠ MIT DER ECHTEN FUNKTION, KEIN NACHBAU.  `_rg_score` wird importiert, nicht
nachgeschrieben -- sonst misst dieses Werkzeug seine eigene Meinung.

    python rg_pyr_reichweite.py <archiv_off> <archiv_on> [--max N]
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

from delfin.manta import _refine_gate as RG                 # noqa: E402

if not os.path.abspath(RG.__file__).startswith(_DEV + os.sep):
    raise SystemExit(f"ABBRUCH: _refine_gate kam aus {RG.__file__}, erwartet {_DEV}")


def _rp_frames(pfad):
    """(Etikett, xyz-Text) je Frame -- xyz so, wie `_rg_score` es erwartet."""
    aus = []
    with open(pfad) as fh:
        z = fh.read().splitlines()
    i = 0
    while i < len(z):
        k = z[i].strip()
        if not k:
            i += 1
            continue
        try:
            n = int(k)
        except ValueError:
            i += 1
            continue
        lbl = z[i + 1].strip() if i + 1 < len(z) else ""
        block = "\n".join(z[i:i + 2 + n]) + "\n"
        aus.append((lbl, block))
        i += 2 + n
    return aus


def main() -> int:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) < 2:
        print(__doc__)
        return 1
    a_off, a_on = args[0], args[1]
    nmax = int(sys.argv[sys.argv.index("--max") + 1]) if "--max" in sys.argv else 400

    os.environ[RG.FLAG_PYR] = "1"          # damit `_rg_score` das Drei-Tupel liefert
    dateien = sorted(set(f for f in os.listdir(a_off) if f.endswith(".xyz"))
                     & set(f for f in os.listdir(a_on) if f.endswith(".xyz")))[:nmax]
    c = Counter()
    for f in dateien:
        try:
            vor = dict(_rp_frames(os.path.join(a_off, f)))
            nach = _rp_frames(os.path.join(a_on, f))
        except Exception:
            c["unlesbar"] += 1
            continue
        c["systeme"] += 1
        sys_traf = False
        for lbl, x in nach:
            alt = vor.get(lbl)
            if alt is None or alt == x:
                continue                    # neu oder unveraendert -> Tor prueft nicht
            c["frames_veraendert"] += 1
            s_alt, s_neu = RG._rg_score(alt), RG._rg_score(x)
            if -1 in s_alt or -1 in s_neu or len(s_alt) != len(s_neu):
                c["frames_unlesbar"] += 1
                continue
            if s_neu[0] > s_alt[0]:
                c["schlechter_KOLLISION"] += 1
            if s_neu[1] > s_alt[1]:
                c["schlechter_BINDUNG"] += 1
            if len(s_neu) > 2 and s_neu[2] > s_alt[2]:
                c["schlechter_PYRAMIDAL"] += 1
                sys_traf = True
            if len(s_neu) > 2 and s_neu[2] < s_alt[2]:
                c["besser_pyramidal"] += 1
        if sys_traf:
            c["systeme_mit_ruecknahme_PYR"] += 1

    n = max(1, c["systeme"])
    nf = max(1, c["frames_veraendert"])
    print(f"\n=== {a_off}  gegen  {a_on} ===")
    print(f"  Systeme geprueft            {c['systeme']:>6}")
    print(f"  Frames VERAENDERT (Nenner)  {c['frames_veraendert']:>6}"
          f"   <- nur diese sieht das Tor ueberhaupt an")
    for k in ("schlechter_KOLLISION", "schlechter_BINDUNG", "schlechter_PYRAMIDAL",
              "besser_pyramidal", "frames_unlesbar"):
        if k in c:
            print(f"  {k:<26} {c[k]:>6}   ({c[k] * 100.0 / nf:.2f} % der veraenderten)")
    print(f"\n  SYSTEME, in denen das erweiterte Tor zuschlagen wuerde: "
          f"{c['systeme_mit_ruecknahme_PYR']} von {c['systeme']}"
          f"  ({c['systeme_mit_ruecknahme_PYR'] * 100.0 / n:.1f} %)")
    alt2 = c["schlechter_KOLLISION"] + c["schlechter_BINDUNG"]
    print(f"\n  Die ZWEI ALTEN Kennzahlen zusammen: {alt2} Frames.")
    if alt2 == 0 and c["schlechter_PYRAMIDAL"] > 0:
        print("  ⇒ BEWIESEN: das Tor war wirkungslos, WEIL es die falsche Groesse mass.")
        print("     Die dritte Kennzahl gibt ihm seine Wirkung, sie verfeinert sie nicht.")
    elif alt2 > 0:
        print("  ⇒ Die alten Kennzahlen feuern auch -- die Null aus der 24er-Sonde war")
        print("     eine Stichprobenfrage, keine Aussage ueber die Bauart.")
    if c["schlechter_PYRAMIDAL"] == 0:
        print("  ⚠ NULL Treffer auch bei der dritten Kennzahl: dann ist der gepruefte")
        print("    Verfeinerer auf dieser Achse harmlos, und die Reichweite muss an")
        print("    einem ANDEREN Verfeinerer gemessen werden, bevor die Zeile startet.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
