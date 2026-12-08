#!/usr/bin/env python
"""IST `UNION` DORT ADDITIV, WO ER GEWINNT -- UND UMSCHALTEND, WO ER SCHADET?

ANLASS (Nutzer, 28.08.2026): *„koennen ja nicht immer scheitern"* -- und die
Frage, ob sich der Schalter auf die Klasse einschraenken laesst, in der er nur
HINZUFUEGT.  `unioniso10k` gewinnt auf 204 Systemen und beschaedigt 21.  Sind
die Gewinne rein additiv und die Schaeden Umschaltung, laesst sich die
Gewinnklasse OHNE jede Regelaenderung am Tor landen.

DIE MESSUNG, ohne Ermessensspielraum:
    Jeder Frame traegt im xyz-Kopf ein ETIKETT (`TMC175808 frame3 cis-OC-6-2`).
    Der Frame-INDEX verschiebt sich beim Anhaengen, das Etikett nicht --
    verglichen wird deshalb das ETIKETT-MULTISET, nicht die Reihenfolge.

    ADDITIV     jedes Etikett des OFF-Arms kommt im ON-Arm MINDESTENS so oft vor
                ⇒ nichts ersetzt oder entfernt, nur angehaengt
    UMSCHALTER  mindestens ein Etikett fehlt oder kommt seltener vor
                ⇒ der Schalter BAUT ANDERS, nicht nur mehr

⚠️ KEIN QUALITAETSURTEIL.  Ein additives System kann schlechte Frames
   dazubekommen, ein Umschalter kann besser bauen.  Gefragt ist allein, ob sich
   GEWINN und SCHADEN entlang dieser Grenze trennen.

⚠️ UND EIN ETIKETT IST NICHT DIE GEOMETRIE.  Zwei Frames mit demselben Etikett
   koennen verschieden gebaut sein; dann liest diese Messung „additiv", obwohl
   ein Frame ausgetauscht wurde.  Sie ist damit eine OBERGRENZE fuer
   Additivitaet -- sie kann Umschaltung UEBERSEHEN, nie erfinden.

🔁 Der Zeilenleser wird aus `broken_regressed_austausch` importiert statt neu
   geschrieben -- zwei Leser waeren zwei Wahrheiten.

Gebrauch:  python harness/union_additiv_zensus.py [--limit N]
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
import os
import sys

sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))

from broken_regressed_austausch import _zeilen_nach_refcode   # noqa: E402

ERG = _paper_path("MANTA2/results", workspace=True)
A_OFF = os.path.join(ERG, "archive_unioniso10k_off")
A_ON = os.path.join(ERG, "archive_unioniso10k_on")
AUSGABE = os.path.join(ERG, "union_additiv_zensus.txt")


def _etikett_multiset(pfad):
    """Etiketten aller Frames einer xyz-Datei als Counter.

    Aufbau: Zeile 1 = Atomzahl, Zeile 2 = Kopf, dann n Atomzeilen.  Gelesen wird
    NUR die Kopfzeile je Frame; die Atomzeilen werden uebersprungen."""
    zaehler = collections.Counter()
    try:
        with open(pfad) as fh:
            while True:
                kopf = fh.readline()
                if not kopf:
                    break
                kopf = kopf.strip()
                if not kopf:
                    continue
                try:
                    n = int(kopf.split()[0])
                except (ValueError, IndexError):
                    return None
                titel = fh.readline()
                if not titel:
                    break
                teile = titel.split()
                zaehler["|".join(teile[2:]) if len(teile) > 2 else "<ohne>"] += 1
                for _ in range(n):
                    if not fh.readline():
                        break
    except Exception:
        return None
    return zaehler


def _uebergaenge():
    """Wer gewinnt, wer verliert ein gueltiges Frame -- aus den revalidierten Zeilen.

    Dieselbe Ableitung wie das Tor (`topo_correct_frame`); sie reproduzierte bei
    `mclen6k` exakt dessen 46 : 6."""
    o = _zeilen_nach_refcode("RVU_unioniso10k_off")
    n = _zeilen_nach_refcode("RVU_unioniso10k_on")
    gew, ver, rest = set(), set(), set()
    for rc in (set(o) & set(n)):
        if not rc:
            continue
        a, b = o[rc].get("topo_correct_frame"), n[rc].get("topo_correct_frame")
        if a is not True and b is True:
            gew.add(rc)
        elif a is True and b is not True:
            ver.add(rc)
        else:
            rest.add(rc)
    return gew, ver, rest


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0, help="0 = alle")
    ap.add_argument("--paar", default="", metavar="LABEL",
                    help="statt unioniso10k ein BELIEBIGES Archivpaar pruefen: "
                         "archive_LABEL_off gegen archive_LABEL_on, ueber die "
                         "SCHNITTMENGE der in beiden Armen vorhandenen Systeme.  "
                         "Braucht KEIN Verdikt -- damit laesst sich die FORM eines "
                         "noch LAUFENDEN Baus messen, Tage vor seinem Urteil.  "
                         "⚠️ Das Ergebnis ist dann ein PRAEFIX des Pools und bleibt "
                         "vorlaeufig, bis der Bau durch ist.")
    ap.add_argument("--liste", action="store_true",
                    help="die UMSCHALTER einzeln ausweisen -- ohne sie ist der "
                         "Befund eine Zahl ohne Adresse, und ein Vertragsbruch "
                         "gehoert benannt")
    ap.add_argument("--hapto", action="store_true",
                    help="WOHIN gehen die Umschalter?  Traegt der ON-Arm "
                         "η-Etiketten, hat `smiles_converter` das System an den "
                         "Hapto-Zweig uebergeben (`return results_hapto` bei "
                         ":33325/:33342) und die Zusammenfuehrung bei :36206 nie "
                         "erreicht.  Das ist die REICHWEITE des Fixes, nicht "
                         "seine Wirkung.")
    args = ap.parse_args()

    global A_OFF, A_ON, AUSGABE
    if args.paar:
        A_OFF = os.path.join(ERG, "archive_%s_off" % args.paar)
        A_ON = os.path.join(ERG, "archive_%s_on" % args.paar)
        AUSGABE = os.path.join(ERG, "additiv_zensus_%s.txt" % args.paar)
        for _p in (A_OFF, A_ON):
            if not os.path.isdir(_p):
                print("kein Archiv: %s" % _p)
                return 2
        # Ohne Verdikt gibt es keine Gewinner/Verlierer-Klassen.  Gemessen wird
        # die SCHNITTMENGE -- bei einem laufenden Bau sind die Arme verschraenkt
        # gebaut und darum fast gleich weit, aber eben nur fast.
        _o = {f[:-4] for f in os.listdir(A_OFF) if f.endswith(".xyz")}
        _n = {f[:-4] for f in os.listdir(A_ON) if f.endswith(".xyz")}
        gew, ver, rest = set(), set(), _o & _n
        print("[paar] %s: off %d, on %d, Schnittmenge %d"
              % (args.paar, len(_o), len(_n), len(rest)), file=sys.stderr)
    else:
        gew, ver, rest = _uebergaenge()
    rcs = sorted(gew | ver | rest)
    if args.limit:
        rcs = rcs[:args.limit]

    additiv, umschalter, unlesbar = set(), set(), set()
    detail = {}
    etiketten = {}
    gewinn_sys, gewinn_frames = set(), [0]
    for i, rc in enumerate(rcs):
        mo = _etikett_multiset(os.path.join(A_OFF, rc + ".xyz"))
        mn = _etikett_multiset(os.path.join(A_ON, rc + ".xyz"))
        if mo is None or mn is None:
            unlesbar.add(rc)
            continue
        fehlt = sum(max(0, c - mn[k]) for k, c in mo.items())
        # ➕ DIE MASSE, NICHT NUR DIE FORM (31.08.).  "Additiv" sagt, dass nichts
        #    verschwindet -- es sagt NICHT, ob etwas dazukommt.  Ein Schalter, der
        #    auf 3000 Systemen nichts wegnimmt und nichts hinzufuegt, ist perfekt
        #    additiv und vollkommen wirkungslos.  Ohne diese Zahl liest sich
        #    "100 % additiv" wie ein Erfolg, obwohl es auch Stillstand sein kann.
        _dazu = sum(max(0, c - mo[k]) for k, c in mn.items())
        if _dazu:
            gewinn_sys.add(rc)
            gewinn_frames[0] += _dazu
        if fehlt == 0:
            additiv.add(rc)
        else:
            umschalter.add(rc)
            detail[rc] = (sum(mo.values()), sum(mn.values()), fehlt)
            etiketten[rc] = (mo, mn)
        if (i + 1) % 2000 == 0:
            print("  ... %d von %d" % (i + 1, len(rcs)), file=sys.stderr)

    ok = len(rcs) - len(unlesbar)

    def _pz(a, b):
        return "%5.1f %%" % (100.0 * a / b) if b else "  n/a"

    L = []
    L.append("=" * 78)
    L.append("IST `UNION` ADDITIV, WO ER GEWINNT?   (Etikett-Multiset je System)")
    L.append("=" * 78)
    L.append("")
    L.append("  gelesen                       %5d" % ok)
    L.append("  nicht lesbar                  %5d" % len(unlesbar))
    L.append("  ADDITIV (nichts ersetzt)      %5d   %s" % (len(additiv), _pz(len(additiv), ok)))
    L.append("  UMSCHALTER (Frames weg)       %5d   %s" % (len(umschalter), _pz(len(umschalter), ok)))
    L.append("")
    L.append("  Systeme mit NEUEN Frames      %5d   %s"
             % (len(gewinn_sys), _pz(len(gewinn_sys), ok)))
    L.append("  Frames insgesamt dazu         %5d   (%.1f je betroffenem System)"
             % (gewinn_frames[0],
                gewinn_frames[0] / len(gewinn_sys) if gewinn_sys else 0.0))
    if not gewinn_sys:
        L.append("  ⚠️ NULL NEUE FRAMES.  'Additiv' heisst hier STILLSTAND, nicht "
                 "Gewinn -- der Schalter greift auf dieser Menge gar nicht.")
    if args.paar:
        # Ohne Verdikt keine Kreuztabelle -- und das muss dastehen, statt eine
        # Tabelle voller Nullen zu drucken, die wie ein Befund aussieht.
        #
        # ⚠️ KORRIGIERT 31.08.: hier stand ein `return 0`.  Damit wurden `--liste`
        #    und `--hapto` im Paarmodus STILL verschluckt -- deklarierte Flags, die
        #    nie gelesen werden, genau der Defekt, den ich heute zweimal bei
        #    anderen gefunden habe.  Jetzt wird nur die verdikt-abhaengige
        #    Kreuztabelle uebersprungen, der Rest laeuft weiter.
        L.append("")
        L.append("  ⚠️ PRAEFIX-MESSUNG auf einem laufenden Bau: %d Systeme von "
                 "beiden Armen gelesen." % ok)
        L.append("     Keine Gewinner/Verlierer-Klassen, weil es noch kein Verdikt "
                 "gibt.  Gemessen ist allein die FORM (addiert der Schalter, oder")
        L.append("     schreibt er um) -- nicht, ob es NUETZT.")
        L.append("     Ein Umschalter-Anteil aus einem Praefix ist vorlaeufig; er "
                 "wird verlaesslich, wenn der Bau durch ist.")
    else:
        L.append("")
        L.append("=" * 78)
        L.append("DIE ENTSCHEIDENDE KREUZTABELLE")
        L.append("=" * 78)
        L.append("  %-26s %8s %14s %14s" % ("", "gesamt", "ADDITIV", "UMSCHALTER"))
        for name, menge in (("GEWINNER (topo F->T)", gew),
                            ("VERLIERER (topo T->F)", ver),
                            ("unveraendert", rest)):
            m = len(menge & (additiv | umschalter))
            a = len(menge & additiv)
            u = len(menge & umschalter)
            L.append("  %-26s %8d %6d %s %6d %s"
                     % (name, m, a, _pz(a, m), u, _pz(u, m)))
        L.append("")
        L.append("=" * 78)
        L.append("URTEIL")
        L.append("=" * 78)
        _gm = len(gew & (additiv | umschalter)); _ga = len(gew & additiv)
        _vm = len(ver & (additiv | umschalter)); _vu = len(ver & umschalter)
        if _gm and _vm:
            L.append("  Gewinner ADDITIV %s        Verlierer UMSCHALTEND %s"
                     % (_pz(_ga, _gm), _pz(_vu, _vm)))
            L.append("")
            if _ga / _gm > 0.90 and _vu / _vm > 0.50:
                L.append("  ✅ DIE GRENZE TRENNT.  Eine Einschraenkung von `UNION` auf die")
                L.append("     additive Klasse behielte fast alle Gewinne und liesse die")
                L.append("     Umschaltschaeden weg -- OHNE Regelaenderung am Tor.")
            else:
                L.append("  ⛔ DIE GRENZE TRENNT NICHT.  Gewinn und Schaden liegen auf")
                L.append("     derselben Seite; eine Scope-Einschraenkung naehme die Gewinne")
                L.append("     mit weg.  Weg 1 ist damit erledigt -- und zwar GEMESSEN.")
    if args.liste and umschalter:
        L.append("")
        L.append("  ── DIE UMSCHALTER EINZELN (Vertragsbruch von 'ADD, never replace') ──")
        L.append("  %-10s %7s %7s %9s  %s" % ("SYSTEM", "OFF", "ON", "fehlend", "Rolle"))
        for rc in sorted(umschalter,
                         key=lambda r: (-detail.get(r, (0, 0, 0))[2], r)):
            a, b, f = detail.get(rc, (0, 0, 0))
            rolle = ("VERLIERER" if rc in ver else
                     ("GEWINNER" if rc in gew else "neutral"))
            L.append("  %-10s %7d %7d %9d  %s" % (rc, a, b, f, rolle))
    if args.hapto and umschalter:
        # Ein η-Etikett im ON-Arm heisst: `smiles_converter` hat den Hapto-Zweig
        # genommen (`_eta_combined`, :33009) und dort zurueckgegeben -- 2700 Zeilen
        # VOR der UNION-Zusammenfuehrung bei :36206.  `_ffree_union` wird auf diesem
        # Weg nie gelesen.
        def _ist_hapto(k):
            return ("η" in k) or k.startswith("hapto") or ("|hapto" in k)

        hap, nichthap = [], []
        for rc in sorted(umschalter):
            _mo, _mn = etiketten.get(rc, (None, None))
            if _mn is None:
                continue
            _n = sum(_mn.values())
            _h = sum(c for k, c in _mn.items() if _ist_hapto(k))
            (hap if _h == _n and _n else nichthap).append((rc, _h, _n))
        L.append("")
        L.append("=" * 78)
        L.append("WOHIN GEHEN DIE UMSCHALTER?  (Reichweite des Hapto-Fixes)")
        L.append("=" * 78)
        L.append("  ON-Arm RESTLOS η-etikettiert   %5d   %s"
                 % (len(hap), _pz(len(hap), len(hap) + len(nichthap))))
        L.append("  ON-Arm nicht (nur) hapto       %5d   %s"
                 % (len(nichthap), _pz(len(nichthap), len(hap) + len(nichthap))))
        L.append("")
        L.append("  %-10s %5s %5s  %-9s  %s" % ("SYSTEM", "η", "ges", "Rolle", "ON-Etiketten"))
        for rc, _h, _n in sorted(hap + nichthap, key=lambda t: (-t[1], t[0])):
            _mo, _mn = etiketten[rc]
            rolle = ("VERLIERER" if rc in ver else
                     ("GEWINNER" if rc in gew else "neutral"))
            _top = ", ".join("%s x%d" % (k.replace("|", " "), c)
                             for k, c in _mn.most_common(3))
            L.append("  %-10s %5d %5d  %-9s  %s" % (rc, _h, _n, rolle, _top[:44]))
        L.append("")
        L.append("  ⚠️ Das misst, WOHIN das System gegangen ist -- NICHT, ob das")
        L.append("     Zurueckgeben der FF-freien Frames es besser macht.  Die Wirkung")
        L.append("     entscheidet ein A/B, diese Tabelle nur die Reichweite.")
    L.append("")
    L.append("  ⚠️ OBERGRENZE, KEIN BEWEIS: gleiches Etikett heisst nicht gleiche")
    L.append("     Geometrie.  Die Messung kann Umschaltung UEBERSEHEN, nie erfinden.")
    L.append("  ⚠️ Und sie sagt nichts ueber die QUALITAET angehaengter Frames --")
    L.append("     nur darueber, ob bestehende verschwunden sind.")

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
