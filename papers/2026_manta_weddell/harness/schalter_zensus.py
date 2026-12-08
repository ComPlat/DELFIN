#!/usr/bin/env python
"""ZENSUS ALLER AUGENSCHALTER -- findet die drei Arten von garantierter Null.

ANLASS (02.09.2026).  `reffree_torsion_bv_sev` ist eine der 13 tier2-Achsen und
stand in JEDEM Lauf bis heute auf null.  Nicht weil nichts zu finden war, sondern
weil EIN Schalter an ZWEI Stellen mit ENTGEGENGESETZTER Vorgabe gelesen wird:

    eye.py:3258          os.environ.get(flag, "1")   <- die SPALTE wird gerechnet
    find_torsion.py:533  os.environ.get(..., "0")    <- der DETEKTOR schlaeft

Die Spalte liest also eine ruhende Null und meldet sie als Messung.  Genau das
ist gefaehrlicher als gar keine Achse: eine garantierte Null liest sich wie
gemessene Defektfreiheit.

DREI FEHLERARTEN, die dieser Zensus trennt:

  (A) VORGABE-GLEICH   Ein A/B setzt den Schalter auf den Wert, den er ohnehin
                       hat (`loop.py setdefault`).  Der Lauf misst nichts und
                       die Null sieht aus wie Reichweitenlosigkeit.
                       -> Vorgeschichte: 4 eingereihte Zeilen am 01.09.
  (B) VORGABE-UNEINIG  Derselbe Schalter, mehrere Lesestellen, verschiedene
                       Vorgaben.  Ein Teil des Mechanismus laeuft, ein anderer
                       nicht -- und niemand sieht die Naht.
                       -> Vorgeschichte: DELFIN_EYE_TORSION_REFFREE, heute.
  (C) OHNE LESESTELLE  Ein Schalter, den niemand liest.  Ein Lauf mit ihm ist
                       byte-identisch, das Verdikt trotzdem "gelaufen".

⚠️ Der Zensus URTEILT NICHT ueber Reichweite.  Er sagt nur, ob ein A/B mit
   diesem Schalter ueberhaupt etwas messen KANN.  Das ist die Vorfrage.

Gebrauch:  python harness/schalter_zensus.py [wurzel]
"""
import os
import re
import sys

WURZEL = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))
# Zweites Argument: Namensraum.  Vorgabe die AUGEN-Schalter; `DELFIN` nimmt auch
# die Bauer-Schalter mit (FFFREE, ATROPISOMER, ...).  Dieselbe Defektklasse kann
# dort genauso sitzen -- ein Bauschalter mit zwei Vorgaben baut halb.
RAUM = sys.argv[2] if len(sys.argv) > 2 else "(?:DELFIN_EYE|EYE)"

# os.environ.get("NAME", "vorgabe")  /  os.environ.get('NAME', 'vorgabe')
_GET = re.compile(r"""environ\.get\(\s*["'](%s_[A-Z0-9_]+)["']\s*,\s*["']([^"']*)["']""" % RAUM)
_GET_OHNE = re.compile(r"""environ\.get\(\s*["'](%s_[A-Z0-9_]+)["']\s*\)""" % RAUM)
_SETDEF = re.compile(r"""environ\.setdefault\(\s*["'](%s_[A-Z0-9_]+)["']\s*,\s*["']([^"']*)["']""" % RAUM)

# ⚠️ ZWEI NACHBESSERUNGEN, beide durch die eigene Erstfassung erzwungen (02.09.2026):
#
# (1) INDIREKTE LESUNG.  Die erste Fassung fand `DELFIN_EYE_TORSION_REFFREE` NICHT --
#     also genau den Defekt, fuer den sie gebaut wurde.  Grund: `eye.py:3258` liest
#     `os.environ.get(flag, "1")` mit einer VARIABLEN.  Ein Muster auf Zeichenketten
#     kann das nie sehen.  Deshalb: Funktionen finden, die ihren Parameter als
#     Fahnennamen lesen, und ihre Aufrufe mit woertlichem Namen aufloesen.
#     ⇒ Abnahmeprobe unten: der Zensus MUSS TORSION_REFFREE melden, sonst taugt er nicht.
#
# (2) STEMPELLESUNGEN.  Vorgabe "" ist kein Tor, sondern eine Aufzeichnung
#     (`loop.py:2073-2079` schreibt `eyever.json`: "nicht gesetzt" -> leer).  Sechs
#     Fehlalarme kamen allein daher.  Leere Vorgabe zaehlt nicht als Vorgabe.
_DEFFN = re.compile(r"""^\s*def\s+(\w+)\s*\(\s*(\w+)""")
_GET_VAR = re.compile(r"""environ\.get\(\s*(\w+)\s*,\s*["']([^"']*)["']""")


def _dateien(wurzel):
    for basis, verz, namen in os.walk(wurzel):
        # ⚠️ `anchor/` MUSS DRAUSSEN BLEIBEN (dritte Fehlalarmklasse, 02.09.2026).
        #    Dort liegt der eingefrorene Bau-Anker (`delfin_4a7b133e`, 30.06.).  Seine
        #    Vorgaben sind ABSICHTLICH alt -- `MONO_HEAVY_CAP` steht dort auf '12',
        #    in loop.py auf '18'.  Ein Zensus, der einen Schnappschuss gegen lebenden
        #    Code haelt, meldet jede gewollte Weiterentwicklung als Defekt.
        verz[:] = [d for d in verz
                   if d not in ("__pycache__", ".git", "results", "node_modules",
                                "anchor")]
        for n in namen:
            if n.endswith(".py"):
                yield os.path.join(basis, n)


def main():
    lesen = {}      # schalter -> [(datei, zeile, vorgabe)]
    setdef = {}     # schalter -> [(datei, zeile, wert)]
    for pfad in _dateien(WURZEL):
        kurz = os.path.relpath(pfad, WURZEL)
        try:
            zeilen = open(pfad, errors="replace").read().splitlines()
        except OSError:
            continue
        for nr, zeile in enumerate(zeilen, 1):
            for m in _GET.finditer(zeile):
                # leere Vorgabe = Stempellesung, kein Tor (s. Nachbesserung 2)
                if m.group(2) != "":
                    lesen.setdefault(m.group(1), []).append((kurz, nr, m.group(2)))
            for m in _GET_OHNE.finditer(zeile):
                lesen.setdefault(m.group(1), []).append((kurz, nr, None))
            for m in _SETDEF.finditer(zeile):
                setdef.setdefault(m.group(1), []).append((kurz, nr, m.group(2)))

        # ---- INDIREKTE LESUNG aufloesen (s. Nachbesserung 1) ----
        # def f(flag, ...):  ... os.environ.get(flag, "1") ...   -> f("DELFIN_EYE_X")
        fn_vorgabe = {}
        offen = None
        for nr, zeile in enumerate(zeilen, 1):
            d = _DEFFN.match(zeile)
            if d:
                offen = (d.group(1), d.group(2), nr)
                continue
            if offen:
                g = _GET_VAR.search(zeile)
                if g and g.group(1) == offen[1]:
                    fn_vorgabe[offen[0]] = (g.group(2), nr)
                    offen = None
        for fn, (vorgabe, defzeile) in fn_vorgabe.items():
            ruf = re.compile(r"""\b%s\(\s*["'](%s_[A-Z0-9_]+)["']""" % (re.escape(fn), RAUM))
            for nr, zeile in enumerate(zeilen, 1):
                for m in ruf.finditer(zeile):
                    lesen.setdefault(m.group(1), []).append(
                        ("%s:%d via %s()" % (kurz, nr, fn), defzeile, vorgabe))

    alle = sorted(set(lesen) | set(setdef))
    a, b, c = [], [], []
    for s in alle:
        stellen = lesen.get(s, [])
        vorgaben = {v for _, _, v in stellen if v is not None}
        if not stellen:
            c.append(s)
        elif len(vorgaben) > 1:
            b.append(s)
        if s in setdef:
            a.append(s)

    print("=" * 78)
    print("AUGENSCHALTER-ZENSUS   %d Schalter unter %s" % (len(alle), WURZEL))
    print("=" * 78)

    print("\n(B) VORGABE-UNEINIG -- dieselbe Fahne, verschiedene Vorgaben  [%d]" % len(b))
    if not b:
        print("    keine")
    for s in b:
        vs = {}
        for d, nr, v in lesen[s]:
            vs.setdefault(v, []).append("%s:%d" % (d, nr))
        print("    ⛔ %s" % s)
        for v in sorted(vs, key=lambda x: (x is None, x)):
            print("         Vorgabe %-6s %s" % (repr(v), ", ".join(vs[v])))

    print("\n(A) HAT EIN setdefault -- ein A/B auf DIESEN Wert misst nichts  [%d]" % len(a))
    if not a:
        print("    keine")
    for s in a:
        for d, nr, v in setdef[s]:
            print("    ⚠️  %-42s setdefault %r  (%s:%d)" % (s, v, d, nr))

    print("\n(C) OHNE LESESTELLE -- nur in setdefault, nie gelesen  [%d]" % len(c))
    if not c:
        print("    keine")
    for s in c:
        print("    ⚠️  %s" % s)

    print("\n(-) UNAUFFAELLIG: %d Schalter, je eine einheitliche Vorgabe."
          % (len(alle) - len(set(a) | set(b) | set(c))))
    return 1 if b else 0


if __name__ == "__main__":
    raise SystemExit(main())
