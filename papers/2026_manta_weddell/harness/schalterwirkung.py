"""WIE VIELE SYSTEME AENDERN UNTER EINEM AUGENSCHALTER UEBERHAUPT EINE ZAHL?

Punkt (4) der Vorregistrierung von `RVCG_mirr`.  Verglichen werden die Zeilen
EINES Arms, einmal ohne und einmal mit den Schaltern:

    rows_mirrleg6k_off.json   ohne  CN_VOTE_VALID_ONLY / GEOM_VOTE_VALID_ONLY
    rows_RVCG_mirr_off.json   mit   beiden

⚠️ DAS IST KEINE REICHWEITE UEBER DEN POOL, und ich nenne es nicht so.
   `rows_mirrleg6k_*` traegt nur die vom Hebel BETROFFENEN Systeme (1626 von
   5743), `rows_RVCG_mirr_*` das ganze Archiv (5710).  Der gemeinsame Nenner
   ist damit die betroffene Teilmenge -- eine verzerrte Auswahl, denn sie
   wurde danach ausgesucht, dass der BAU-Hebel dort etwas tat.  Genau an
   dieser Stelle ist mir am 03.09. schon eine Reichweitenzahl entglitten
   (5780 -> 550): eine Rate gegen A/B-Zeilen zu messen ist strukturell
   unmoeglich, weil der Nenner fehlt.  Was hier herauskommt, ist der
   FUSSABDRUCK auf der betroffenen Teilmenge, nicht die Reichweite.

    python3 harness/schalterwirkung.py mirrleg6k_off RVCG_mirr_off
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bauervergleich_paarweise import _zeilen  # noqa: E402

# Die Felder, auf die die beiden Schalter per Konstruktion wirken: der
# CN-Entscheid, der Geometrie-Entscheid und alles, was am Kristallabdruck haengt.
FELDER = ["cn", "poly_build", "poly_match", "ccdc_isomer_fp",
          "ccdc_isomer_realized", "n_isomers_built", "n_isomers_theory",
          "geom_key"]

# ⚠️ GETRENNT ZAEHLEN, nicht als Wirkung.  `cn_vote_source` sagt, WELCHER ZWEIG
#    des CN-Entscheids lief -- ein Weg, kein Ergebnis.
#    ⛔ Meine erste Begruendung dafuer war FALSCH: ich hielt das Feld im
#       Basislauf fuer nicht vorhanden ("geaendert = neu erschienen").  Die
#       Gegenprobe sagt 0 von 1574 -- es existiert in BEIDEN und unterscheidet
#       sich echt.  Der Ausschluss bleibt richtig, der Grund ist ein anderer:
#       ein anderer Codeweg ist noch kein anderer Wert.  Und genau das ist hier
#       der Befund -- der Zweig wechselt in 96,8 %, das Ergebnis `cn` in 0 %.
MARKER = ["cn_vote_source"]


def _alle_felder(a, b, top=14):
    """ALLE Felder vergleichen -- der Leser fuer die RVP-Sonden.

    Aufgabe #117: die Sonden muessen aus den ZEILEN gelesen werden, `--compare`
    ist fuer sie strukturell blind.  Eine feste Feldliste taugt dafuer nicht,
    weil jede Sonde eine andere Achse anfasst.

    ⚠️ EINSEITIGE FELDER WERDEN GETRENNT GEFUEHRT.  Ein Feld, das es nur in
       einem der beiden Laeufe gibt, ist kein Unterschied, sondern ein neues
       Feld -- genau die Verwechslung, die mir am 03.09. eine Wirkung von 6,1 %
       als 96,8 % ausgewiesen hat.
    """
    A, B = _zeilen(a), _zeilen(b)
    gem = sorted(set(A) & set(B))
    print("%s n=%d   %s n=%d   gemeinsam n=%d" % (a, len(A), b, len(B), len(gem)))
    if not gem:
        return
    felder = sorted({k for rc in gem for k in A[rc]} | {k for rc in gem for k in B[rc]})
    beid, einseitig = [], []
    for f in felder:
        in_a = any(f in A[rc] for rc in gem)
        in_b = any(f in B[rc] for rc in gem)
        (beid if (in_a and in_b) else einseitig).append(f)
    # ⛔ DREI KLASSEN, NICHT EINE.  `null -> 0` heisst "der Detektor lief jetzt",
    #    nicht "der Wert hat sich geaendert".  Gemessen 04.09. an
    #    `RVP_donor-h-clus`: VIERZEHN Felder aenderten sich in exakt 194 von 200
    #    -- alle von null auf eine Zahl, also eine ganze Detektorfamilie, die
    #    ueberhaupt erst angesprungen ist.  Als "Wirkung" gelesen waeren das
    #    97 % gewesen.  Dieselbe Klasse hat mich heute schon zweimal erwischt
    #    (Rundung/set, dann `cn_vote_source`).
    echt, neu_gemessen, entfallen = {}, {}, {}
    treffer = set()
    for rc in gem:
        for f in beid:
            x, y = A[rc].get(f), B[rc].get(f)
            if x == y:
                continue
            if x is None and y is not None:
                neu_gemessen[f] = neu_gemessen.get(f, 0) + 1
            elif x is not None and y is None:
                entfallen[f] = entfallen.get(f, 0) + 1
            else:
                echt[f] = echt.get(f, 0) + 1
                treffer.add(rc)
    zaehler = echt
    print("\nSysteme mit einer ECHTEN Wertaenderung (beide Seiten gemessen): "
          "%d von %d (%.1f %%)"
          % (len(treffer), len(gem), 100.0 * len(treffer) / len(gem)))
    print("\nECHT geaenderte Felder, die %d groessten:" % top)
    for f, n in sorted(zaehler.items(), key=lambda x: -x[1])[:top]:
        print("   %-34s %4d (%.1f %%)" % (f, n, 100.0 * n / len(gem)))
    if not zaehler:
        print("   KEINES -- die Sonde aendert keinen einzigen gemessenen Wert")
    if neu_gemessen:
        print("\nNEU GEMESSEN (null -> Wert), KEINE Wirkung, die %d groessten:" % top)
        for f, n in sorted(neu_gemessen.items(), key=lambda x: -x[1])[:top]:
            print("   %-34s %4d (%.1f %%)" % (f, n, 100.0 * n / len(gem)))
    if entfallen:
        print("\nENTFALLEN (Wert -> null), die %d groessten:" % top)
        for f, n in sorted(entfallen.items(), key=lambda x: -x[1])[:top]:
            print("   %-34s %4d (%.1f %%)" % (f, n, 100.0 * n / len(gem)))
    if einseitig:
        print("\nEINSEITIGE Felder (kein Unterschied, sondern neu/fehlend): %d"
              % len(einseitig))
        print("   " + ", ".join(einseitig[:12]))
    # RICHTUNG, nicht nur Bewegung.  Eine Sonde, die `manifold_gate` bewegt, ist
    # noch kein Kandidat -- sie kann es in die falsche Richtung bewegen.  Beim
    # Torwert ist KLEINER BESSER (es ist eine Strafe).
    for f, kleiner_ist_besser in (("manifold_gate", True),
                                  ("n_isomers_built", False),
                                  ("n_isomers_missing", True)):
        paare = [(A[rc].get(f), B[rc].get(f)) for rc in gem
                 if isinstance(A[rc].get(f), (int, float))
                 and isinstance(B[rc].get(f), (int, float))
                 and A[rc].get(f) != B[rc].get(f)]
        if not paare:
            continue
        besser = sum(1 for x, y in paare if (y < x) == kleiner_ist_besser)
        schlechter = len(paare) - besser
        summe = sum(y - x for x, y in paare) / len(paare)
        print("\nRICHTUNG %s (%s ist besser): bewegt %d, davon BESSER %d, "
              "SCHLECHTER %d, mittlere Aenderung %+.3f"
              % (f, "kleiner" if kleiner_ist_besser else "groesser",
                 len(paare), besser, schlechter, summe))


def main(a, b):
    A, B = _zeilen(a), _zeilen(b)
    gem = sorted(set(A) & set(B))
    print("%s n=%d   %s n=%d   gemeinsam n=%d" % (a, len(A), b, len(B), len(gem)))
    if not gem:
        return
    treffer, je_feld = set(), {f: 0 for f in FELDER}
    for rc in gem:
        for f in FELDER:
            if f in A[rc] or f in B[rc]:
                if A[rc].get(f) != B[rc].get(f):
                    je_feld[f] += 1
                    treffer.add(rc)
    print("\nSysteme mit MINDESTENS EINER geaenderten Zahl: %d von %d (%.1f %%)"
          % (len(treffer), len(gem), 100.0 * len(treffer) / len(gem)))
    print("\nje Feld:")
    for f, n in sorted(je_feld.items(), key=lambda x: -x[1]):
        if n:
            print("   %-24s %5d (%.1f %%)" % (f, n, 100.0 * n / len(gem)))
    leer = [f for f, n in je_feld.items() if not n]
    if leer:
        print("   unveraendert in allen: %s" % ", ".join(sorted(leer)))
    for f in MARKER:
        n = sum(1 for rc in gem if A[rc].get(f) != B[rc].get(f))
        nur_b = sum(1 for rc in gem if f not in A[rc] and f in B[rc])
        print("\nMARKER (NICHT als Wirkung gezaehlt): %s aendert in %d, davon %d "
              "nur weil das Feld im Basislauf gar nicht existiert"
              % (f, n, nur_b))
    print("\n⚠️ Nenner ist die BETROFFENE Teilmenge, nicht der Pool -- siehe Docstring.")


if __name__ == "__main__":
    if "--alle" in sys.argv:
        _alle_felder(sys.argv[1], sys.argv[2])
    else:
        main(sys.argv[1], sys.argv[2])
