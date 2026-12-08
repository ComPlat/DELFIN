#!/usr/bin/env python
"""WELCHE KENNZAHLEN MESSEN IN WAHRHEIT DIE MANIFOLDGROESSE?

ANLASS (28.08.2026).  An einem Tag FUENFMAL derselbe Fehler gefunden -- eine
Aggregation ueber eine Menge, die ihre GROESSE aendert:

    all() ueber wachsende Ringe      (ccdc_hapto_modes_realized)
    Einzelanker-Ableser              (_caq / die *_bv_sev-Achsen)
    poly_build statt poly_match      (ein Frame statt des Manifolds)
    Maximum ueber Frames             (torn_ligand_worst_sev)
    UND ueber alle Frames            (manifold_clean)  <- eine ZIELkennzahl

Die ersten vier blockieren Landungen.  Die fuenfte ist schlimmer: sie steht im
NORDSTERN und verstellt damit die RICHTUNG.  Sie wurde per Zufall gefunden.
Dieser Zensus sucht die uebrigen SYSTEMATISCH, statt auf den sechsten Zufall zu
warten.

WIE GEMESSEN WIRD.  Systeme werden nach `n_frames` in vier Klassen geteilt; fuer
jedes numerische/boolesche Feld steht der Mittelwert je Klasse nebeneinander.  Ein
Feld, das ueber die Klassen stark und EINSINNIG laeuft, misst moeglicherweise die
Groesse statt der Sache.

⚠️ KORRELATION IST KEIN ARTEFAKT -- die wichtigste Zeile hier.  Grosse Manifolds
   gehoeren zu groesseren, flexibleren Molekuelen, und die sind WIRKLICH schwerer.
   Dieser Zensus TRIAGIERT, er entscheidet nicht.  Entschieden wird je Feld mit
   der Gegenprobe, die bei `manifold_clean` funktioniert hat:
       bleibt die JE-FRAME-Groesse ueber die Klassen flach, waehrend die
       JE-SYSTEM-Groesse kollabiert, dann ist es die Aggregation.
   Wo es kein Je-Frame-Gegenstueck gibt, bleibt der Befund ein VERDACHT.

✅ SELBSTTEST EINGEBAUT UND ER ENTSCHEIDET.  `manifold_clean` und `nohard` sind
   BEWIESENE Artefakte (Frame-Qualitaet 41,8-45,2 % ueber alle Klassen konstant,
   waehrend "ganz sauber" von 28,9 auf 3,1 % faellt).  Erscheinen sie NICHT unter
   den starken Trends, ist die Rangfolge unbrauchbar -- dann wird nichts
   ausgegeben, statt eine Liste zu zeigen, der man nicht trauen kann.

🔁 `_zahl` wird IMPORTIERT (`caq_achsen_zerlegung`, heute geschrieben) statt neu
   gebaut; hier braucht es zusaetzlich Boolesche, deshalb der duenne Aufsatz
   `_zahlb` -- kein zweiter Zahlenleser.

Gebrauch:  python harness/groessenabhaengigkeit_zensus.py [rows_<label>.json]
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

import json
import os
import sys

sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))
from caq_achsen_zerlegung import _zahl                      # noqa: E402

ERG = _paper_path("MANTA2/results", workspace=True)
KLASSEN = [(0, 5), (5, 15), (15, 40), (40, 10 ** 9)]
KLASSENNAME = ["1-5", "6-15", "16-40", ">40"]
POSITIVKONTROLLE = ("manifold_clean", "nohard")
TRIVIAL = {"n_frames", "n_broken_frames", "n_hard_frames", "n_distinct_frames",
           "n_duplicate_frames", "n_valid_frames", "ww_broken_total"}


def _zahlb(v):
    """wie `_zahl`, aber Boolesche zaehlen als 0/1 -- die Artefakte von heute
    sind Boolesche, ohne sie waere der Zensus fuer sie blind."""
    if isinstance(v, bool):
        return 1.0 if v else 0.0
    z = _zahl(v)
    return float(z) if z is not None else None


def main() -> int:
    pfad = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ERG, "rows_RVU_unioniso10k_on.json")
    try:
        rows = json.load(open(pfad))
    except Exception as exc:
        print("nicht lesbar: %s" % exc, file=sys.stderr)
        return 2
    rows = [r for r in rows if isinstance(r, dict) and isinstance(r.get("n_frames"), int)
            and r["n_frames"] > 0]
    if not rows:
        print("keine Zeilen mit n_frames", file=sys.stderr)
        return 2

    eimer = [[r for r in rows if lo < r["n_frames"] <= hi] for lo, hi in KLASSEN]
    felder = set()
    for r in rows[:400]:
        for k, v in r.items():
            if _zahlb(v) is not None:
                felder.add(k)
    felder -= TRIVIAL

    befunde = []
    for f in sorted(felder):
        werte, belegt = [], []
        for E in eimer:
            vs = [x for x in (_zahlb(r.get(f)) for r in E) if x is not None]
            belegt.append(len(vs))
            werte.append((sum(vs) / len(vs)) if vs else None)
        if any(b < 100 for b in belegt) or any(w is None for w in werte):
            continue
        lo, hi = min(werte), max(werte)
        if abs(hi) < 1e-9 and abs(lo) < 1e-9:
            continue
        auf = all(werte[i] <= werte[i + 1] + 1e-12 for i in range(3))
        ab = all(werte[i] >= werte[i + 1] - 1e-12 for i in range(3))
        bezug = max(abs(werte[0]), abs(werte[-1]), 1e-9)
        befunde.append({"feld": f, "werte": werte, "rel": (hi - lo) / bezug,
                        "einsinnig": bool(auf or ab), "n": belegt})

    # ⛔ EINSINNIGKEIT WAR DAS FALSCHE KRITERIUM -- die Positivkontrolle hat es
    #    gefangen.  `manifold_clean` laeuft 22,8 -> 28,9 -> 9,7 -> 3,1: es STEIGT
    #    erst und faellt dann, ist also nicht monoton, und der Zensus war blind
    #    fuer sein eigenes Lehrbeispiel.  Die Artefakt-Signatur ist nicht
    #    Monotonie, sondern ein starker ABSTURZ der groessten Klasse gegenueber
    #    der besten -- Monotonie bleibt als Spalte stehen, nicht als Filter.
    for b in befunde:
        w = b["werte"]
        bezug = max(abs(x) for x in w) or 1e-9
        b["absturz"] = (max(w) - w[3]) / bezug      # wie weit faellt die groesste Klasse
    befunde.sort(key=lambda d: -max(d["rel"], d["absturz"]))
    stark = [b for b in befunde if max(b["rel"], b["absturz"]) >= 0.5]
    gefunden = [b["feld"] for b in stark]

    L = ["=" * 78,
         "WELCHE KENNZAHLEN MESSEN IN WAHRHEIT DIE MANIFOLDGROESSE?",
         "   %s" % os.path.basename(pfad),
         "   Klassen nach n_frames: %s" % " · ".join(KLASSENNAME),
         "=" * 78, "",
         "  Zeilen mit n_frames            %6d" % len(rows),
         "  je Klasse                      %s" % " · ".join(str(len(E)) for E in eimer),
         "  geprueft (numerisch/boolesch)  %6d" % len(felder),
         "  Spanne ODER Absturz >= 50 %%     %5d" % len(stark), "",
         "=" * 78, "SELBSTTEST: findet der Zensus die BEWIESENEN Artefakte?", "=" * 78]
    fehlend = []
    for p in POSITIVKONTROLLE:
        if p not in felder:
            L.append("  ⚠ %-22s nicht in dieser Datei -- Kontrolle entfaellt" % p)
        elif p in gefunden:
            L.append("  ✅ %-22s gefunden (Rang %d von %d)" % (p, gefunden.index(p) + 1, len(stark)))
        else:
            L.append("  ⛔ %-22s NICHT gefunden" % p)
            fehlend.append(p)
    if fehlend:
        L += ["", "  ⛔ POSITIVKONTROLLE FEHLGESCHLAGEN (%s)." % ", ".join(fehlend),
              "     Die Rangfolge ist damit unbrauchbar und wird NICHT ausgegeben.",
              "     Entweder ist die Schwelle zu hoch oder die Klassenteilung falsch."]
        print("\n".join(L))
        return 1
    L += ["", "  ✅ Die bewiesenen Artefakte stehen in der Liste -- der Zensus greift.", ""]

    L += ["=" * 78, "DIE STAERKSTEN GROESSEN-TRENDS  (Spanne oder Absturz der groessten Klasse >= 50 %)", "=" * 78,
          "  %-30s %8s %8s %8s %8s  Spanne" % ("FELD", *KLASSENNAME)]
    for b in stark[:25]:
        w = b["werte"]
        marke = "  ← BEWIESEN" if b["feld"] in POSITIVKONTROLLE else ""
        L.append("  %-30s %8.3f %8.3f %8.3f %8.3f  %5.0f %%%s"
                 % (b["feld"], w[0], w[1], w[2], w[3], b["rel"] * 100, marke))

    L += ["", "=" * 78, "WIE DAMIT UMZUGEHEN IST", "=" * 78,
          "  ⚠️ KORRELATION IST KEIN ARTEFAKT.  Grosse Manifolds gehoeren zu groesseren,",
          "     flexibleren Molekuelen -- die sind WIRKLICH schwerer.  Diese Liste",
          "     TRIAGIERT, sie entscheidet nichts.",
          "  ✅ ENTSCHIEDEN wird je Feld mit der Gegenprobe, die bei `manifold_clean`",
          "     getragen hat: bleibt die JE-FRAME-Groesse ueber die Klassen flach,",
          "     waehrend die JE-SYSTEM-Groesse kollabiert, ist es die Aggregation.",
          "     Ohne Je-Frame-Gegenstueck bleibt der Befund ein VERDACHT.",
          "  📌 Zuerst anzusehen sind Felder, die in einem TOR-Term oder in einer",
          "     NORDSTERN-Schwelle stehen -- dort kostet ein Artefakt am meisten."]

    # ⛔ EINE GEKUERZTE LISTE IST EINE FALSCHE LISTE (28.08.2026, eigener Fehler).
    #    Die Tabelle oben zeigt 25 von %d Kandidaten -- gut zum Lesen, TOEDLICH zum
    #    Weiterrechnen: ich habe die Feldnamen aus der gedruckten Tabelle gezogen und
    #    damit `n_isomers_built` verloren, obwohl es mit 1,08 -> 4,59 klar
    #    groessenabhaengig ist und einen HARTEN Torterm speist.  Die 0 Treffer der
    #    Kreuzung waren deshalb wertlos.  Ab hier steht die VOLLE Liste maschinenlesbar
    #    in einer eigenen Datei -- wer kreuzt, nimmt die, nicht die Tabelle.
    L += ["", "=" * 78,
          "VOLLE KANDIDATENLISTE (%d) -- maschinenlesbar in groessenabhaengigkeit_felder.txt"
          % len(stark),
          "=" * 78]
    voll = os.path.join(ERG, "groessenabhaengigkeit_felder.txt")
    try:
        open(voll, "w").write("\n".join(b["feld"] for b in stark) + "\n")
        L.append("  [geschrieben] %s" % voll)
    except Exception as exc:
        L.append("  [WARNUNG] %s" % exc)

    text = "\n".join(L)
    print(text)
    ziel = os.path.join(ERG, "groessenabhaengigkeit_zensus.txt")
    try:
        open(ziel, "w").write(text + "\n")
        print("\n[geschrieben] %s" % ziel)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
