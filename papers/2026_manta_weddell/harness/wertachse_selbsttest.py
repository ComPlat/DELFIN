#!/usr/bin/env python
"""SELBSTTEST fuer `--on FLAG=WERT` (Wert-Achsen), 28.08.2026.

ANLASS.  Zwei eingereihte Zeilen mit GEMESSENER Reichweite waren nicht lauffaehig,
weil ihre Achse ein WERT ist und kein Boolescher:

    decompose.py:986        int(os.environ.get("DELFIN_FFFREE_MONO_HEAVY_CAP", "18"))
    converter_backend:1532  float(os.environ.get("DELFIN_FFFREE_SHAPE_MAX", "20.0"))

Die Warteschlange schrieb den Wert in die Zusatz-Env -- die geht ueber `env $XENV`
an BEIDE Arme, also gibt es keine Achse und die Sonde meldet zwingend 0/24.
⚠️ Die andere Lesart waere SCHLIMMER: stand der Name in `--on`, setzte `_ONE` ihn
auf "1" -- eine Kappe von EINEM Schweratom statt 19, bzw. eine Formschranke von
1,0 statt 10,0.  Kein Nullbefund, sondern ein zerstoerender Lauf, der wie ein
Befund aussieht.

⚠️ WARUM HIER EINE NACHBILDUNG STEHT UND KEIN IMPORT.  Die Zuweisung lebt im
   String-Literal `_ONE` in `loop.py`; `_one.py` ist ein eigenstaendiges Programm
   und kann aus `loop.py` nichts importieren (steht dort so).  Es gibt also nichts
   zu importieren.  Die Funktionen heissen deshalb `_setze`/`_ev` und NICHT wie
   das Original -- eine Nachbildung soll als solche erkennbar sein.
⚠️ UND EINE NACHBILDUNG BESTAETIGT SICH SONST SELBST.  Pruefung 7 und 8 lesen
   deshalb `loop.py` und verlangen, dass die Umstellung dort WIRKLICH steht und
   die alte Zuweisung weg ist.

GEGENLAEUFIG sind Fall 2 und 5: OHNE `=` muss das alte Verhalten Zeichen fuer
Zeichen stehenbleiben, sonst waere jede bestehende Warteschlangenzeile still
veraendert worden.

Gebrauch:  python harness/wertachse_selbsttest.py
"""
import os

HARNESS = os.path.dirname(os.path.abspath(__file__))
LOOP = os.path.join(HARNESS, "loop.py")

_fehler = 0


def _pruefe(name, ist, soll):
    global _fehler
    ok = ist == soll
    if not ok:
        _fehler += 1
    print("   [%s] %s: %r (erwartet %r)" % ("ok" if ok else "FEHL", name, ist, soll))


# --------------------------------------------------- NACHBILDUNG der Abbildung
def _ev(f):
    return f if f.startswith("DELFIN_") else "DELFIN_FFFREE_" + f


def _setze(f, rueckfall):
    _n, _sep, _v = f.partition("=")
    return {_ev(_n): (_v if _sep else rueckfall)}


print("## Selbsttest WERT-ACHSE")

_pruefe("1 ON mit Wert -> der WERT, nicht die 1",
        _setze("DELFIN_FFFREE_MONO_HEAVY_CAP=19", "1"),
        {"DELFIN_FFFREE_MONO_HEAVY_CAP": "19"})

# GEGENLAEUFIG -- ohne `=` darf sich NICHTS geaendert haben.
_pruefe("2 ON ohne Wert -> 1 (altes Verhalten)",
        _setze("DELFIN_FFFREE_UNION", "1"),
        {"DELFIN_FFFREE_UNION": "1"})

_pruefe("3 Kurzform behaelt ihre Aufloesung AUCH mit Wert",
        _setze("SHAPE_MAX=10.0", "1"),
        {"DELFIN_FFFREE_SHAPE_MAX": "10.0"})

# `partition` statt `split`: ein '=' IM Wert darf den Namen nicht zerreissen.
_pruefe("4 Wert enthaelt '=' -> Name bleibt ganz",
        _setze("DELFIN_FFFREE_X=a=b", "1"),
        {"DELFIN_FFFREE_X": "a=b"})

# GEGENLAEUFIG -- der OFF-Arm ohne `=` gibt weiterhin "0".  Eine Wert-Achse
# gehoert NICHT in --off: dort erzeugte eine Kappe von 0 ein DRITTES Verhalten,
# statt die Vorgabe des Bauers stehen zu lassen.
_pruefe("5 OFF ohne Wert -> 0 (altes Verhalten)",
        _setze("DELFIN_FFFREE_UNION", "0"),
        {"DELFIN_FFFREE_UNION": "0"})

# Der ACHSENWAECHTER muss die Wert-Achse unter ihrem NAMEN wiedererkennen,
# sonst meldet er sie als undeklariert, obwohl sie deklariert wurde.
_wnorm = (lambda f: (lambda n: n if n.startswith("DELFIN_")
                     else "DELFIN_FFFREE_" + n)(f.partition("=")[0]))
_pruefe("6 Waechter erkennt Wert-Achse unter ihrem Namen",
        _wnorm("DELFIN_FFFREE_MONO_HEAVY_CAP=19"),
        "DELFIN_FFFREE_MONO_HEAVY_CAP")

# ------------------------------------------- und steht es auch WIRKLICH in loop.py
try:
    _src = open(LOOP).read()
except Exception as _exc:                                     # pragma: no cover
    print("   [FEHL] loop.py nicht lesbar: %s" % _exc)
    _fehler += 1
    _src = ""

_pruefe("7 _ONE benutzt partition('=')",
        ("def _apply(f, fallback):" in _src
         and '_n, _sep, _v = f.partition("=")' in _src), True)
_pruefe("8 die ALTE Zuweisung ist weg",
        ('for f in ON: os.environ[_envname(f)]="1"' in _src), False)

print("## %s" % ("ALLES GRUEN" if _fehler == 0 else "%d FEHLER" % _fehler))
raise SystemExit(1 if _fehler else 0)
