#!/usr/bin/env python
"""FALTUNG: was ist gebaut, was gelandet, was eingereiht, was OFFEN?

ANLASS (Nutzer 27.08.2026): *„ist noch etwas offen bezueglich Faltung usw?"*

Die Antwort darf keine Erinnerung sein.  Dieses Skript stellt drei Quellen
gegeneinander und sortiert JEDEN Faltungsschalter in genau ein Fach:

    GELANDET    steht in `cli_manta._CHAMPION_FLAGS`
    EINGEREIHT  kommt in `harness/QUEUE.txt` in einer AKTIVEN Zeile vor
    VERWORFEN   kommt in QUEUE.txt nur in einer AUSKOMMENTIERTEN Zeile oder
                traegt dort ein Streichungszeichen -- also bewusst abgelegt
    OFFEN       nirgends -- gebaut und vergessen

⚠️ „OFFEN" heisst NICHT „lohnt sich".  Es heisst nur: ueber diesen Schalter ist
   nirgends eine Entscheidung aktenkundig.  Die Reichweite muss danach immer
   noch gemessen werden, bevor etwas eingereiht wird -- das ist die Pflichtzeile
   seit dem 24.08.

⚠️ WARUM NICHT NUR GREPPEN.  Ein Schaltername kommt auch in Kommentaren,
   Modulkoepfen und alten Verdikten vor.  Gezaehlt wird deshalb, ob er in einer
   Zeile steht, die MIT EINEM LABEL BEGINNT (aktive Auftragszeile) -- alles
   andere ist Prosa.  Genau die Verwechslung von Prosa und Messung war der
   Feuerzensus-Fehler vom 14.08.

Gebrauch:  python harness/faltung_offen_zensus.py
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

import os
import re
import sys

DEV = _paper_path("DELFIN_dev")
Q = _paper_path("MANTA2/harness/QUEUE.txt", workspace=True)
CLI = os.path.join(DEV, "delfin", "cli_manta.py")
AUS = ("~/agent_workspace/MANTA2/results/"
       "faltung_offen_zensus.txt")

# Vorgabe: die Faltungsfamilie.  Mit einem Argument (z.B. ".") wird derselbe
# Zensus ueber ALLE Schalter gefahren -- die Sortierlogik ist dieselbe, nur der
# Ausschnitt aendert sich.  Ein zweites Skript dafuer waere ein zweites Geruest,
# und zwei Gerueste driften.
_TEIL = sys.argv[1] if len(sys.argv) > 1 else "(?:PUCKER|FOLD)"
MUSTER = re.compile(r"DELFIN_(?:FFFREE|EYE|5L)_[A-Z0-9_]*" + _TEIL + r"[A-Z0-9_]*")


def main() -> int:
    # ---- 1. alle Faltungsschalter im Bauerbaum ----
    schalter = set()
    for wurzel, _d, dateien in os.walk(os.path.join(DEV, "delfin")):
        for fn in dateien:
            if not fn.endswith(".py"):
                continue
            try:
                t = open(os.path.join(wurzel, fn), errors="ignore").read()
            except Exception:
                continue
            schalter |= set(MUSTER.findall(t))
    # Unterschalter (Schwellen, Budgets) sind KEINE eigene Achse -- sie stellen
    # einen Hauptschalter ein.  Sie werden getrennt gezaehlt, nicht als "offen".
    unter = {s for s in schalter
             if re.search(r"_(THR|TOL|MAX|MIN|BUDGET|NAMP|NPHASE|MMAX|KOMBI"
                          r"|CPTOL|CPQTOL|XRDTOL)$", s)}
    haupt = sorted(schalter - unter)

    # ---- 2. Champion ----
    try:
        cli = open(CLI, errors="ignore").read()
        champ = set(re.findall(r'"([A-Z0-9_]+)"', cli.split("_CHAMPION_FLAGS = (")[1]
                               .split("\n)")[0]))
    except Exception:
        champ = set()

    # ---- 3. Warteschlange: aktive Zeilen gegen auskommentierte ----
    aktiv, passiv = "", ""
    try:
        for z in open(Q, errors="ignore"):
            if re.match(r"^[A-Za-z0-9_]+ *\|", z):
                aktiv += z
            else:
                passiv += z
    except Exception:
        pass

    fach = {"GELANDET": [], "EINGEREIHT": [], "ABGELEGT": [], "OFFEN": []}
    for s in haupt:
        kurz = s.replace("DELFIN_FFFREE_", "").replace("DELFIN_EYE_", "")
        if kurz in champ:
            fach["GELANDET"].append(s)
        elif s in aktiv:
            fach["EINGEREIHT"].append(s)
        elif s in passiv:
            fach["ABGELEGT"].append(s)
        else:
            fach["OFFEN"].append(s)

    L = []
    L.append("=" * 74)
    L.append("FALTUNG -- %d Hauptschalter, %d Unterschalter (Schwellen/Budgets)"
             % (len(haupt), len(unter)))
    L.append("=" * 74)
    for k in ("GELANDET", "EINGEREIHT", "ABGELEGT", "OFFEN"):
        L.append("")
        L.append("  %s  (%d)" % (k, len(fach[k])))
        for s in fach[k]:
            L.append("     %s" % s)
    L.append("")
    L.append("=" * 74)
    L.append("URTEIL")
    L.append("=" * 74)
    L.append("  Von %d gebauten Faltungsachsen ist %d gelandet."
             % (len(haupt), len(fach["GELANDET"])))
    L.append("  %d warten in der Schlange, %d sind bewusst abgelegt,"
             % (len(fach["EINGEREIHT"]), len(fach["ABGELEGT"])))
    L.append("  %d sind NIRGENDS aktenkundig." % len(fach["OFFEN"]))
    L.append("")
    L.append("  ⚠️ OFFEN heisst NICHT lohnt sich.  Es heisst: keine Entscheidung")
    L.append("     aktenkundig.  Vor dem Einreihen gilt weiter die Pflichtzeile --")
    L.append("     Reichweite aus einem VORHANDENEN Archiv, sonst keine Maschine.")
    L.append("  ⚠️ Die Unterschalter sind bewusst NICHT als Achse gezaehlt: sie")
    L.append("     stellen einen Hauptschalter ein und haben keine eigene")
    L.append("     Reichweite.  Sie mitzuzaehlen haette die Zahl aufgeblaeht.")

    text = "\n".join(L)
    print(text)
    try:
        with open(AUS, "w") as fh:
            fh.write(text + "\n")
        print("\n[geschrieben] %s" % AUS)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
