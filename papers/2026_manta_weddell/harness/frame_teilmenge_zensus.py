#!/usr/bin/env python
"""SITZT DER NEUE RISS AUF EINEM ANGEHAENGTEN FRAME ODER AUF EINEM BESTEHENDEN?

ANLASS (28.08.2026).  `LIGAND BOND TORN` sperrt `unioniso10k` auf sechs Systemen
-- der groesste bis dahin nie angesehene Posten des Landepfads.  Die Zeilen zeigen
zwei Gruppen, beide mit GEWACHSENEM Manifold:

    A  Maximum kriecht, Rissanzahl unveraendert
       TMC026683  92->102  sev 5,1->5,4  n 1->1     TMC210050 55->73  7,0->7,3  n 2->2
       TMC126873  43-> 47  sev 4,9->5,3  n 1->1                     (Band 0,20)
    B  von NULL auf einen Riss
       TMC069255  24-> 31  sev 0,0->3,9  n 0->1     TMC086741  5->13  0,0->5,1  n 0->1
       TMC018384  34-> 39  sev 0,0->3,9  n 0->1

DIE REGEL (`loop.py:2724`, Zweig 0) vergleicht `torn_ligand_worst_sev` -- ein
MAXIMUM UEBER ALLE FRAMES.  Ein Maximum ueber eine wachsende Menge kann nur
steigen.  Der Kommentar 20 Zeilen tiefer sagt fuer die Tier-2-Achsen ausdruecklich,
genau solche Spalten wuerden beim Hinzufuegen steigen und seien deshalb
*"deliberately NOT read"* -- der Riss-Term liest trotzdem eine.

⚠️ DAS IST EIN VERDACHT, KEIN BEFUND.  Ein neuer Riss KANN auch heissen, dass ein
   BESTEHENDES Frame beschaedigt wurde -- dann ist die Sperre voellig zu Recht.

DIE EINE FRAGE, DIE BEIDES TRENNT, und sie braucht keine weitere Annahme:
sind die Frames des Grundarms im Kandidatenarm UNVERAENDERT enthalten?

    OFF ⊆ ON   ->  kein bestehendes Frame angefasst.  Dann MUSS jeder Riss, den
                   der Grundarm nicht hat, auf einem ANGEHAENGTEN Frame sitzen --
                   fuer Gruppe B zwingend (Grundarm sev=0,0, also gar kein Riss)
                   und fuer Gruppe A ebenso (der alte schwerste Riss liegt
                   unveraendert weiter bei 5,1; die 5,4 kann nur neu sein).
    OFF ⊄ ON   ->  etwas wurde ersetzt oder veraendert; die Sperre kann echt sein.

⚠️ WAS DIESE MESSUNG NICHT SAGT.  Sie urteilt NICHT darueber, ob ein angehaengtes
   Frame mit Riss im Manifold stehen SOLLTE -- ein gerissener Ligand ist ein
   Defekt, egal auf welchem Frame.  Sie sagt nur, ob der Kandidat etwas
   ZERSTOERT hat oder etwas HINZUGEFUEGT, das schlecht ist.  Das sind zwei
   verschiedene Vorwuerfe mit zwei verschiedenen Reparaturen.

🔁 Der Vergleich laeuft auf GERUNDETEN Koordinaten (3 Nachkommastellen, wie die
   xyz-Ausgabe sie schreibt), nicht auf Bytes: Kopfzeilen duerfen sich
   unterscheiden, die Geometrie nicht.

Gebrauch:  python harness/frame_teilmenge_zensus.py [--systeme A,B,C]
           python harness/frame_teilmenge_zensus.py --stichprobe 60   # Gegenprobe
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
import glob
import os
import sys

ERG = _paper_path("MANTA2/results", workspace=True)
RISS = ["TMC026683", "TMC210050", "TMC126873", "TMC069255", "TMC086741", "TMC018384"]


def _frame_schluessel(pfad):
    """Multiset der Frames einer xyz-Datei: je Frame ein Schluessel aus den
    gerundeten Atomzeilen.  None, wenn die Datei nicht lesbar/wohlgeformt ist."""
    zaehler = collections.Counter()
    try:
        with open(pfad) as fh:
            while True:
                kopf = fh.readline()
                if not kopf:
                    break
                if not kopf.strip():
                    continue
                try:
                    n = int(kopf.split()[0])
                except (ValueError, IndexError):
                    return None
                fh.readline()                     # Kommentarzeile: NICHT vergleichen
                zeilen = []
                for _ in range(n):
                    z = fh.readline()
                    if not z:
                        return None
                    t = z.split()
                    if len(t) < 4:
                        return None
                    try:
                        zeilen.append("%s %.3f %.3f %.3f"
                                      % (t[0], float(t[1]), float(t[2]), float(t[3])))
                    except ValueError:
                        return None
                zaehler["\n".join(zeilen)] += 1
    except Exception:
        return None
    return zaehler


def _pz(a, b):
    return "%5.1f %%" % (100.0 * a / b) if b else "  n/a"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--archiv-off", default="archive_unioniso10k_off")
    ap.add_argument("--archiv-on", default="archive_unioniso10k_on")
    ap.add_argument("--systeme", default=",".join(RISS))
    ap.add_argument("--stichprobe", type=int, default=0,
                    help="zusaetzlich N zufaellig gezogene Systeme als GEGENPROBE")
    args = ap.parse_args()

    ziel = [s for s in args.systeme.split(",") if s]
    gegen = []
    if args.stichprobe > 0:
        alle = sorted(os.path.basename(p)[:-4]
                      for p in glob.glob(os.path.join(ERG, args.archiv_off, "*.xyz")))
        alle = [rc for rc in alle if rc not in ziel]
        if alle:
            schritt = max(1, len(alle) // args.stichprobe)
            gegen = alle[::schritt][:args.stichprobe]

    def _pruefung(namen, titel, L):
        L += ["=" * 78, titel, "=" * 78,
              "  %-9s %8s %8s %9s %9s  %s" % ("SYSTEM", "off", "on", "erhalten", "neu", "URTEIL")]
        teil = nichtteil = unles = 0
        for rc in namen:
            A = _frame_schluessel(os.path.join(ERG, args.archiv_off, rc + ".xyz"))
            B = _frame_schluessel(os.path.join(ERG, args.archiv_on, rc + ".xyz"))
            if A is None or B is None:
                unles += 1
                L.append("  %-9s %8s %8s %9s %9s  nicht lesbar" % (rc, "-", "-", "-", "-"))
                continue
            na, nb = sum(A.values()), sum(B.values())
            fehlend = sum(max(0, c - B[k]) for k, c in A.items())
            erhalten = na - fehlend
            neu = max(0, nb - erhalten)
            if fehlend == 0:
                teil += 1
                urteil = "OFF ⊆ ON  -- nichts angefasst"
            else:
                nichtteil += 1
                urteil = "⛔ %d Frame(s) WEG/veraendert" % fehlend
            L.append("  %-9s %8d %8d %9d %9d  %s" % (rc, na, nb, erhalten, neu, urteil))
        L.append("")
        ok = teil + nichtteil
        L.append("  Teilmenge erfuellt: %d von %d  %s   (nicht lesbar %d)"
                 % (teil, ok, _pz(teil, ok), unles))
        L.append("")
        return teil, nichtteil

    L = ["=" * 78,
         "SITZT DER RISS AUF EINEM ANGEHAENGTEN ODER AUF EINEM BESTEHENDEN FRAME?",
         "   %s  gegen  %s" % (args.archiv_off, args.archiv_on),
         "=" * 78, ""]
    t1, n1 = _pruefung(ziel, "DIE SECHS SPERRENDEN SYSTEME", L)
    t2 = n2 = None
    if gegen:
        t2, n2 = _pruefung(gegen, "GEGENPROBE: %d gleichverteilt gezogene Systeme" % len(gegen), L)

    L += ["=" * 78, "URTEIL", "=" * 78]
    if n1 == 0 and t1:
        L += ["  ✅ AUF ALLEN %d SPERRENDEN SYSTEMEN GILT OFF ⊆ ON." % t1,
              "     Kein bestehendes Frame wurde entfernt oder veraendert.  Damit MUSS",
              "     jeder Riss, den der Grundarm nicht hat, auf einem ANGEHAENGTEN Frame",
              "     sitzen -- der Kandidat hat nichts zerstoert, er hat etwas",
              "     hinzugefuegt, das einen Riss traegt.",
              "",
              "  ⚠️ DAS ENTLASTET DEN BAU NICHT.  Ein angehaengtes Frame mit gerissenem",
              "     Liganden ist ein echter Defekt und gehoert repariert.  Es entlastet",
              "     nur den VORWURF: 'bestehendes Frame beschaedigt' trifft nicht zu,",
              "     und genau den erhebt die Zeile im Tor ('beyond any added frames')."]
    elif n1:
        L += ["  ⛔ AUF %d VON %d SYSTEMEN FEHLEN FRAMES DES GRUNDARMS." % (n1, t1 + n1),
              "     Dort wurde ersetzt, nicht nur ergaenzt -- die Sperre kann echt sein",
              "     und die additive Lesart traegt nicht."]
    if t2 is not None:
        L += ["", "  GEGENPROBE: %s der Stichprobe erfuellt die Teilmenge ebenfalls."
              % _pz(t2, t2 + n2),
              "  ⚠️ Ist das nahe 100 %, ist Teilmengentreue der NORMALFALL von UNION und",
              "     unterscheidet die sechs nicht von den uebrigen -- sie BEWEIST dann",
              "     aber immer noch, dass nichts zerstoert wurde.  Das ist der Punkt."]
    L += ["", "  ⚠️ Verglichen wird die GEOMETRIE (3 Nachkommastellen), nicht die Kopfzeile."]

    text = "\n".join(L)
    print(text)
    ziel_datei = os.path.join(ERG, "frame_teilmenge_zensus.txt")
    try:
        open(ziel_datei, "w").write(text + "\n")
        print("\n[geschrieben] %s" % ziel_datei)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
