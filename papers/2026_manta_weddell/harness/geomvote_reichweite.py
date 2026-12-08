#!/usr/bin/env python
"""REICHWEITE DES GEOMETRIE-ENTSCHEIDS: wie viele Systeme koennen ueberhaupt kippen?

ANLASS (27.08.2026 abends).  `_pick_geometry` (find_isomer_coverage.py:944) ist die
ZWEITE Stelle, an der ALLE Frames abstimmen -- auch topologisch kaputte -- und ihr
Ergebnis `geom_key` geht in `_isomer_fp_of_frame(atoms, geom_key, cn, ...)` ein,
also in den Fingerabdruck des KRISTALLS.

BELEG, `unioniso10k`, derselbe Kristall in beiden Armen:
    TMC124528  poly_ccdc  "L-2 linear"  ->  null
    TMC212601  poly_ccdc  null          ->  "OC-6 octahedron"
Beide haben eine EINHEITLICHE Donorzahl ueber alle Frames -- ihr Abdruck driftet
also nicht ueber den CN-Entscheid, sondern hier.

DIE REICHWEITE IST NACH OBEN SCHARF BEGRENZT, und zwar durch den Code selbst:

    if len(cands) == 1:
        return cands[0]        # <- verlaesst die Funktion VOR jeder Abstimmung

Ein System kann nur kippen, wenn seine Koordinationszahl MEHR ALS EINEN
Kandidatenpolyeder hat.  Diese Messung zaehlt genau das -- erst welche CN
ueberhaupt mehrere Kandidaten haben, dann wie viele Systeme des Korpus auf
solchen CN sitzen UND kaputte Frames tragen (nur dort kann ein Gueltigkeitstor
etwas aendern).

⚠️ DAS IST EINE OBERGRENZE, KEIN EFFEKT.  Ob die Mehrheit ohne die kaputten
   Frames wirklich anders ausfaellt, entscheidet erst der Revalidierungslauf.
   Bei `TMC020955` etwa lag die Mehrheit schon richtig -- dort aendert ein
   Gueltigkeitstor nichts, obwohl das System formal in Reichweite liegt.

Gebrauch:  python harness/geomvote_reichweite.py [--rows rows_aromrad6k_on.json]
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

import argparse
import collections
import json
import os
import sys

sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/weddell", workspace=True))

os.environ.setdefault("DELFIN_EYE_COVALENT_BONDS", "1")

import find_isomer_coverage as ISO                              # noqa: E402

ERG = _paper_path("MANTA2/results", workspace=True)
AUSGABE = os.path.join(ERG, "geomvote_reichweite.txt")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", default="rows_aromrad6k_on.json")
    args = ap.parse_args()

    L = []
    L.append("=" * 74)
    L.append("REICHWEITE DES GEOMETRIE-ENTSCHEIDS")
    L.append("=" * 74)
    L.append("")
    L.append("  Kandidatenpolyeder je Koordinationszahl:")
    mehrfach = set()
    for cn in sorted(ISO.CN_TO_GEOM_KEYS):
        cands = [gk for gk in ISO.CN_TO_GEOM_KEYS[cn]
                 if gk in ISO._GEOM_REF and len(ISO._GEOM_REF[gk]) == cn]
        marke = ""
        if len(cands) > 1:
            mehrfach.add(cn)
            marke = "   <- kann kippen"
        L.append("     CN %-3d %2d Kandidat(en)  %-46s%s"
                 % (cn, len(cands), ", ".join(cands)[:46], marke))
    L.append("")
    L.append("  ⇒ Nur CN %s koennen ueberhaupt betroffen sein."
             % ", ".join(str(c) for c in sorted(mehrfach)))
    L.append("     Alle anderen verlassen `_pick_geometry` vor der Abstimmung.")
    L.append("")

    pfad = os.path.join(ERG, args.rows)
    if not os.path.isfile(pfad):
        L.append("  ⚠️ %s fehlt -- Korpuszaehlung entfaellt." % args.rows)
    else:
        with open(pfad) as fh:
            zeilen = json.load(fh)
        n_ges = n_cn = n_kaputt = n_beide = 0
        je_cn = collections.Counter()
        for z in zeilen:
            if not isinstance(z, dict):
                continue
            n_ges += 1
            cnl = z.get("modal_metal_CN")
            cn = cnl if isinstance(cnl, int) else None
            nf, nb = z.get("n_frames"), z.get("n_broken_frames")
            hat_kaputt = isinstance(nf, int) and isinstance(nb, int) and nb > 0
            in_reich = cn in mehrfach
            if in_reich:
                n_cn += 1
                je_cn[cn] += 1
            if hat_kaputt:
                n_kaputt += 1
            if in_reich and hat_kaputt:
                n_beide += 1

        def _pz(a, b):
            return "%5.1f %%" % (100.0 * a / b) if b else "  n/a"

        L.append("  Korpus: %s" % args.rows)
        L.append("     Systeme mit Zeile                 %5d" % n_ges)
        L.append("     davon CN mit >1 Kandidat          %5d   %s"
                 % (n_cn, _pz(n_cn, n_ges)))
        L.append("     davon mit KAPUTTEN Frames         %5d   %s"
                 % (n_kaputt, _pz(n_kaputt, n_ges)))
        L.append("     BEIDES (die Obergrenze)           %5d   %s"
                 % (n_beide, _pz(n_beide, n_ges)))
        L.append("     Aufschluesselung nach CN:         %s"
                 % dict(sorted(je_cn.items())))
        L.append("")
        L.append("=" * 74)
        L.append("URTEIL")
        L.append("=" * 74)
        if n_beide >= 100:
            L.append("  ✅ OBERGRENZE %d Systeme -- ueber der 100er-Schwelle," % n_beide)
            L.append("     also grundsaetzlich einreihbar.")
        else:
            L.append("  ⛔ OBERGRENZE nur %d Systeme -- UNTER der 100er-Schwelle." % n_beide)
            L.append("     Nicht als eigene Achse einreihen.")
        L.append("")
        L.append("  ⚠️ Obergrenze heisst NICHT Wirkung: liegt die Mehrheit auch ohne")
        L.append("     die kaputten Frames gleich, aendert das Tor nichts.  TMC020955 ist")
        L.append("     genau so ein Fall (59 von 60 Frames tragen dieselbe CN).")

    text = "\n".join(L)
    print(text)
    try:
        with open(AUSGABE, "w") as fh:
            fh.write(text + "\n")
        print("\n[geschrieben] %s" % AUSGABE)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
