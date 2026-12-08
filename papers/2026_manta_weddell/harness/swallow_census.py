#!/usr/bin/env python
"""swallow_census -- WO schluckt der Code einen Fehler, ohne es zu sagen?

DAS PROBLEM, vor dem dieses Projekt immer wieder steht:
**wir koennen nicht unterscheiden, ob etwas NICHT WIRKT oder ob es NICHT GELAUFEN ist.**

Am 06./07.08.2026 war jeder einzelne Fehlschlag genau diese Verwechslung, und einer davon
war ein verschluckter Fehler in meinem EIGENEN Werkzeug:

    scope_census, Polaritaetspruefung   "behoben"   -> ast.parse(mode="eval") warf bei
                                                       fuehrendem Leerzeichen einen
                                                       IndentationError, der except-Zweig
                                                       fiel still auf genau die Regex
                                                       zurueck, die ich ersetzen wollte.
                                                       Die Korrektur stand da und war
                                                       WIRKUNGSLOS.

Ein `except: pass` ist im Bau oft richtig -- ein Frame, der sich nicht beurteilen laesst,
soll den ganzen Lauf nicht reissen.  Aber jeder davon ist auch eine Stelle, an der ein
echter Defekt spurlos verschwindet.  Dieses Werkzeug sagt, WO das sein kann.

    python harness/swallow_census.py                 Rangliste nach Datei
    python harness/swallow_census.py --list DATEI    die Fundstellen dieser Datei
    python harness/swallow_census.py --bare          nur die nackten `except:` (kein Typ)

⚠ 'stumm' heisst NICHT 'falsch'.  Das Werkzeug zaehlt, es urteilt nicht.  Was es liefert,
ist die Liste der Stellen, an denen man NICHT unterscheiden kann -- und das ist der erste
Schritt, nicht der letzte.

Verwandt und ABSICHTLICH nicht doppelt gebaut:
  weddell/tools/code_map.py dead|modules|dup   toter und doppelter Code
  harness/scope_census.py FLAG                 Erreichbarkeit EINES Schalters
  harness/champion_guard.py --ledger           NEVER-MEASURED: nie als Achse gefahren
  harness/gate_selftest.py                     beweist, dass ein Torterm FEUERN KANN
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


import ast
import os
import sys
from pathlib import Path

SRC = Path(os.environ.get("DELFIN_SRC", _paper_path("ComPlat/DELFIN"))) / "delfin"

# Namen, deren Aufruf im except-Zweig bedeutet: der Fehler wird BERICHTET, nicht geschluckt.
_REPORTERS = {
    "print", "debug", "info", "warning", "warn", "error", "exception", "critical", "log",
    "_trace_seating", "_iso_trace", "_scope_no", "_gate_no", "write", "append",
}


def _reports(h: ast.ExceptHandler) -> bool:
    """True, wenn der Zweig irgendwo davon berichtet (Log, Trace, Re-raise, Zaehler)."""
    for node in ast.walk(h):
        if isinstance(node, ast.Raise):
            return True
        if isinstance(node, ast.Call):
            fn = node.func
            nm = fn.id if isinstance(fn, ast.Name) else (
                fn.attr if isinstance(fn, ast.Attribute) else "")
            if nm in _REPORTERS:
                return True
    return False


def _scan(f: Path):
    """[(zeile, ist_nackt, berichtet, quelltext)] fuer jede except-Klausel der Datei."""
    try:
        src = f.read_text(errors="ignore")
        tree = ast.parse(src)
    except Exception:
        return []
    lines = src.splitlines()
    out = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.ExceptHandler):
            continue
        bare = node.type is None
        rep = _reports(node)
        txt = lines[node.lineno - 1].strip() if node.lineno <= len(lines) else ""
        out.append((node.lineno, bare, rep, txt))
    return out


def main() -> int:
    args = sys.argv[1:]
    only_bare = "--bare" in args
    want = None
    if "--list" in args:
        try:
            want = args[args.index("--list") + 1]
        except Exception:
            want = None

    rows = []
    tot_all = tot_sil = tot_bare = 0
    for f in sorted(SRC.rglob("*.py")):
        hs = _scan(f)
        if not hs:
            continue
        rel = str(f.relative_to(SRC.parent))
        sil = [h for h in hs if not h[2]]
        bare = [h for h in hs if h[1] and not h[2]]
        tot_all += len(hs)
        tot_sil += len(sil)
        tot_bare += len(bare)
        if want and want not in rel:
            continue
        if want:
            print(f"{rel}:")
            for ln, b, r, txt in hs:
                if r:
                    continue
                if only_bare and not b:
                    continue
                print(f"  {ln:6d}  {'NACKT ' if b else '      '}{txt[:90]}")
            print()
        rows.append((len(bare) if only_bare else len(sil), len(hs), rel))

    if want:
        return 0

    rows.sort(reverse=True)
    label = "NACKTE + stumme" if only_bare else "stumme"
    print(f"VERSCHLUCKTE FEHLER -- except-Zweige ohne Log, Trace oder Re-raise")
    print(f"  {tot_all} except-Klauseln gesamt | {tot_sil} stumm ({100.0*tot_sil/max(1,tot_all):.0f} %)"
          f" | davon {tot_bare} NACKT (`except:` ohne Typ)\n")
    print(f"  {label:>7}  gesamt  Datei")
    for sil, tot, rel in rows[:25]:
        if sil == 0:
            continue
        print(f"  {sil:7d}  {tot:6d}  {rel}")
    print("\n⚠ 'stumm' heisst NICHT 'falsch'.  Im Bau ist ein geschluckter Fehler oft richtig:")
    print("  ein Frame, der sich nicht beurteilen laesst, soll den Lauf nicht reissen.  Aber")
    print("  jeder davon ist auch eine Stelle, an der ein echter Defekt spurlos verschwindet --")
    print("  so wie meine eigene Polaritaets-Korrektur am 07.08., die dastand und nichts tat.")
    print("  Mit --list DATEI die Fundstellen, mit --bare nur die typlosen.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
