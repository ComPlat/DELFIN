#!/usr/bin/env python
"""Selbsttest fuer das 95-%-Band der Reichweitensonde (loop.py, 31.08.2026).

ANLASS.  probeK3F2 meldete "1/24 systems changed (4 %)".  Die Vorregistrierung
von k3funion215 verglich diese 4 % mit ihrer Schwelle von 11,9 %.  Der Vollbau
auf allen 215 ergab 2/215 = 0,93 % -- Faktor 4,5 daneben.  Der Waechter warnte
nur bei NULL Treffern; ein kleiner Treffer wurde als glatte Prozentzahl
gedruckt und sah aus wie eine Messung.

WAS DIESER TEST SICHERT.  (a) die Wilson-Arithmetik, (b) dass das Band den
tatsaechlich gemessenen Wert enthaelt, (c) dass die 100er-Schwelle NUR am
Korpus angewandt wird -- auf einem 215er-Zielpool hiesse sie 46,5 %, und der
Vergleich waere ein Kategorienfehler.  Genau diesen Fehler hat der erste
Durchlauf dieses Tests aufgedeckt.
"""
import os
import sys

# EINE Fassung, nicht zwei.  `wilson` wohnt in reach_band.py; dieser Selbsttest
# pruefte am 31.08. zuerst eine eigene Kopie -- der check_exists_first-Hook hat
# das beim Anlegen des Werkzeugs gefangen.  Jetzt sichert der Test GENAU die
# Funktion, die das Werkzeug benutzt, und nicht eine Zwillingsschwester davon.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from reach_band import wilson, urteil as _urteil_full   # noqa: E402

MIN_LANDING = 5000     # LOOP_MIN_LANDING_SAMPLE
MIN_AFFECTED = 100.0   # LOOP_MIN_LANDING_AFFECTED


def kurzform(lo, hi, pool, k=None, n=None):
    """Kurzform der Urteile des Werkzeugs, damit die Faelle unten lesbar bleiben.

    Ruft die ECHTE Verzweigung aus reach_band.py auf und bildet ihren Satz auf
    ein Schluesselwort ab -- geprueft wird damit das Werkzeug, nicht ein Abbild.
    """
    _, _, satz = _urteil_full(k, n, pool)
    if satz.startswith("ZIELPOOL"):
        return "ZIELPOOL"           # klasseninterne Rate, keine Korpusaussage
    if satz.startswith("NULL"):
        return "IM"                 # die Null hat ihren eigenen, exakten Waechter
    if satz.startswith("REICHWEITE"):
        return "UNTER"              # Schwelle unter dem Band -> gesichert gross genug
    if satz.startswith("GESICHERT ZU KLEIN"):
        return "UEBER"              # Schwelle ueber dem Band -> gesichert zu klein
    return "IM"                     # unaufloesbar


FAELLE = [
    (1, 24, 215, "ZIELPOOL",
     "der reale Fall probeK3F2.  KEIN Korpusurteil -- die 100er-Regel gilt am "
     "Korpus, auf 215 Systemen waere sie 46,5 % und nie erreichbar."),
    (1, 24, 6000, "IM",
     "dieselbe Sonde am Korpus: Band 44..1215 Systeme, die 100 liegen mittendrin "
     "-- die Sonde kann die Frage nicht beantworten."),
    (24, 24, 6000, "UNTER",
     "alle getroffen: Band ab 86 % = 5172 Systeme, weit ueber 100."),
    (1, 6000, 6000, "UEBER",
     "ein Treffer bei 6000 Ziehungen: Bandobergrenze 6 Systeme, gesichert zu klein."),
    (12, 24, 6000, "UNTER",
     "die Haelfte am Korpus: Band 1886..4114 Systeme.  Schon die UNTERgrenze "
     "liegt 19-fach ueber der Schwelle -- gesichert gross genug."),
    (0, 24, 6000, "IM",
     "null Treffer: Wilson-Band 0..13,8 % = 0..828, die 100 liegen drin.  "
     "⚠ loop.py betritt diesen Zweig bei k=0 GAR NICHT (Bedingung _chg+_only>0); "
     "dort ist die exakte einseitige Nullwarnung von 30-08 zustaendig, die mit "
     "1-0,05^(1/n) rechnet.  Der Fall steht hier nur, damit die Zustaendigkeits"
     "grenze zwischen beiden Waechtern festgeschrieben ist."),
]

ok = 0
for k, n, pool, erwartet, txt in FAELLE:
    lo, hi = wilson(k, n)
    got = kurzform(lo, hi, pool, k, n)
    treffer = (got == erwartet)
    ok += 1 if treffer else 0
    print("%s k=%-5d n=%-5d pool=%-5d Band %5.1f%%..%5.1f%% = %6.0f..%6.0f  -> %-8s (erwartet %-8s)"
          % ("OK  " if treffer else "FAIL", k, n, pool, 100 * lo, 100 * hi,
             lo * pool, hi * pool, got, erwartet))
    print("       %s" % txt)

# Die entscheidende Einzelpruefung: enthaelt das Band aus der SONDE den Wert,
# den der VOLLBAU spaeter gemessen hat?  Wenn nicht, ist das Band wertlos.
lo, hi = wilson(1, 24)
wahr = 2.0 / 215.0
enth = lo <= wahr <= hi
print("\n%s Band aus 1/24 (%.1f..%.1f %%) enthaelt den Vollbau-Wert 2/215 = %.2f %%"
      % ("OK  " if enth else "FAIL", 100 * lo, 100 * hi, 100 * wahr))
ok += 1 if enth else 0

# Und die Gegenprobe: der Punktschaetzer allein haette in die Irre gefuehrt.
punkt = 1.0 / 24.0
print("     (der Punktschaetzer allein sagte %.1f %% -- Faktor %.1f daneben)"
      % (100 * punkt, punkt / wahr))

print("\nSelbsttest %d/%d" % (ok, len(FAELLE) + 1))
sys.exit(0 if ok == len(FAELLE) + 1 else 1)
