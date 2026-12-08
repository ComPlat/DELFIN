#!/usr/bin/env python
"""constant_audit -- welche Zahl im Bauer entscheidet ueber Verhalten, OHNE eine Messung?

WARUM ES DAS GIBT.  Am 09.08.2026 sind an EINEM Tag fuenf Fehler derselben Art aufgeflogen,
und keiner davon war Chemie:

    _BUILD_CHUNK_GB = 7.0      aus einem Docstring      gemessen 0,24 G  -> Maschine 20x gedrosselt
    LOOP_PER_TIMEOUT = 900     ohne Begruendung         p90 ~3900 s      -> 20-39 % jedes Pools weg
    Arm-Deckel 8               ohne Begruendung         Median noetig 9,5-> groesster Ausstiegsgrund
    LIGAND_SWING_DEG = 8       "bewusst KONSERVATIV"    widerlegt        -> die schlechtere Zahl
    Z4: lineno > horizon       "PROVES"                 unsauber         -> 2 lebende Flags fast weg

Jede sah aus wie eine Messung.  Das ist keine Serie von Einzelfaellen, das ist eine
FEHLERKLASSE -- und die stehende Repo-Regel dagegen heisst "dreimal gemacht wird ein Hook".

    python harness/constant_audit.py                 volle Rangliste
    python harness/constant_audit.py --declines      nur die, die einen ABBRUCH steuern
    python harness/constant_audit.py --file decompose.py

⚠ WAS DIESES WERKZEUG NICHT KANN, und das ist wichtig: es kann nicht pruefen, ob eine Zahl
gemessen WURDE.  Es liest, ob der Code eine Messung BEHAUPTET -- Zahlen wie p50/p90, ein
Datum, das Wort "gemessen".  Eine Behauptung ist kein Beleg (der 7,0-Kommentar sagte
woertlich "nicht geraten").  Das Werkzeug sagt also, WO man nachsehen muss, nicht was stimmt.
Umgekehrt ist es belastbar: wo gar nichts behauptet wird, ist auch nichts gemessen worden.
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
import re
import sys
from pathlib import Path

SRC = Path(os.environ.get("DELFIN_SRC", _paper_path("ComPlat/DELFIN"))) / "delfin"

# Ein Kommentar BEHAUPTET eine Messung, wenn er Zahlen aus einer Verteilung nennt, ein Datum
# traegt oder es ausspricht.  Bewusst weit gefasst: lieber eine Behauptung zu viel pruefen.
_CLAIM = re.compile(r"\b(gemessen|measured|p50|p90|p95|p99|Median|median|Kurve|calibrat"
                    r"|20\d\d-\d\d-\d\d|\d{2}\.\d{2}\.20\d\d)\b")
# ... und er GESTEHT ein Raten, wenn er eines dieser Woerter benutzt.  Diese Faelle sind die
# ehrlichsten und die dankbarsten: jemand hat die Luecke schon benannt.
_ADMIT = re.compile(r"\b(geraten|guess|konservativ|conservative|arbitrary|willkuerlich"
                    r"|heuristic|Heuristik|TODO|vorlaeufig|provisional|Platzhalter)\b",
                    re.IGNORECASE)
_ENV_NUM = re.compile(r'(?:environ\.get|getenv|_delfin_env_int|_env_int)\(\s*["\']'
                      r'([A-Z][A-Z0-9_]+)["\']\s*,\s*["\']?(-?\d+(?:\.\d+)?)')


# NUR DER BAUER.  delfin/agent, dashboard, co2, cli sind Werkzeug drumherum; ihre Zahlen
# entscheiden ueber Bedienung, nicht ueber Geometrie.  Sie mitzuzaehlen hat den ersten Lauf
# mit 722 Treffern zugeschuettet, von denen keiner den Nordstern beruehrt.
_BUILDER = ("manta/", "smiles_converter.py", "build_up_complex.py", "polyhedra.py")


def _decl_files(only: str = "") -> list[Path]:
    out = []
    for p in sorted(SRC.rglob("*.py")):
        if "__pycache__" in p.parts:
            continue
        rel = str(p.relative_to(SRC.parent))
        if not any(b in rel for b in _BUILDER):
            continue
        if only and only not in p.name:
            continue
        out.append(p)
    return out


def _is_arity_check(cmpn: ast.Compare) -> bool:
    """Zaehlt dieser Vergleich eine ANZAHL statt eine Groesse zu kalibrieren?

    `len(parts) < 3`, `x.shape[0] >= 2` -- solche Zahlen folgen aus der Datenstruktur und
    sind nicht kalibrierbar; eine Messung dazu gibt es nicht und kann es nicht geben.  Sie
    mitzumelden macht die Liste unlesbar und verdeckt genau die Zahlen, um die es geht:
    Laengen in Angstroem, Winkel in Grad, Kappen, Zeitlimits.
    """
    for side in [cmpn.left] + list(cmpn.comparators):
        if isinstance(side, ast.Call) and isinstance(side.func, ast.Name) \
                and side.func.id == "len":
            return True
        if isinstance(side, ast.Attribute) and side.attr in ("size", "ndim"):
            return True
        if isinstance(side, ast.Subscript) and isinstance(side.value, ast.Attribute) \
                and side.value.attr == "shape":
            return True
    return False


def _context(rel: str, lines: list[str], lineno: int, span: int = 14) -> str:
    """Kommentarblock UEBER der Zeile plus die Zeile selbst.

    Nur zusammenhaengende Kommentar-/Leerzeilen zaehlen -- ein Kommentar zwanzig Zeilen
    weiter oben gehoert zu etwas anderem, und ihn mitzulesen wuerde jede Zahl in einer gut
    dokumentierten Funktion als 'belegt' durchwinken.
    """
    buf = [lines[lineno - 1]]
    i = lineno - 2
    while i >= 0 and len(buf) < span:
        s = lines[i].strip()
        if s.startswith("#") or not s:
            buf.append(lines[i])
            i -= 1
            continue
        break
    ctx = "\n".join(reversed(buf))
    # ... UND der Docstring der umschliessenden Funktion.  Ohne ihn zaehlt eine Zahl als
    # unbegruendet, deren Begruendung zwanzig Zeilen weiter oben im Kopf der Funktion steht --
    # und genau dort steht in diesem Repo die halbe Kalibrierung (_heavy_cap, _gate_no).
    ds = _enclosing_doc(rel, lineno)
    return ctx + ("\n" + ds if ds else "")


# EINMAL pro DATEI, nicht einmal pro Zahl.  Die erste Fassung parste smiles_converter.py
# (40 000 Zeilen) fuer JEDE gefundene Konstante neu und lief nicht durch -- exakt derselbe
# Fehler, der heute frueh schon in scope_census steckte ("der Cache machte es langsamer").
# Ein Intervall-Index pro Datei, danach ist die Suche eine Schleife ueber Funktionen.
_DOC_RANGES: dict = {}


def _index_docs(rel: str, tree) -> list[tuple[int, int, str]]:
    if rel not in _DOC_RANGES:
        rng = []
        for n in ast.walk(tree):
            if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
                rng.append((n.lineno, n.end_lineno or n.lineno,
                            ast.get_docstring(n) or ""))
        _DOC_RANGES[rel] = rng
    return _DOC_RANGES[rel]


def _enclosing_doc(rel: str, lineno: int) -> str:
    best, doc = -1, ""
    for a, b, d in _DOC_RANGES.get(rel, ()):
        if a <= lineno <= b and a > best:
            best, doc = a, d
    return doc


def _leads_to_decline(node: ast.If) -> bool:
    """Fuehrt dieser Test auf direktem Weg zu einem Abbruch?

    `return None` / `return False` / `continue` / ein `_bail`/`_scope_no`/`_gate_no`-Aufruf.
    Genau diese Zahlen kosten GELTUNGSBEREICH -- und der ist heute der groesste Posten
    (306 Systeme am Arm-Deckel, 188 an CHELATE_EMPTY).
    """
    for n in ast.walk(node):
        if isinstance(n, ast.Continue):
            return True
        if isinstance(n, ast.Return):
            v = n.value
            if v is None or (isinstance(v, ast.Constant) and v.value in (None, False)):
                return True
            if isinstance(v, ast.Call) and isinstance(v.func, ast.Name) \
                    and v.func.id in ("_bail", "_scope_no", "_gate_no"):
                return True
    return False


def scan_constants(only: str = "") -> list[dict]:
    found: list[dict] = []
    for f in _decl_files(only):
        try:
            text = f.read_text(encoding="utf-8", errors="replace")
            tree = ast.parse(text)
        except Exception:
            continue
        lines = text.splitlines()
        rel = str(f.relative_to(SRC.parent))
        _index_docs(rel, tree)

        # (1) numerische Env-Vorgaben -- die Zahl, die gilt, wenn niemand etwas setzt
        for m in _ENV_NUM.finditer(text):
            ln = text[:m.start()].count("\n") + 1
            found.append({"file": rel, "line": ln, "kind": "env-default",
                          "what": m.group(1), "value": m.group(2),
                          "decline": False, "ctx": _context(rel, lines, ln)})

        # (2) Zahlen in Vergleichen -- die eigentlichen Schwellen
        for node in ast.walk(tree):
            if not isinstance(node, ast.If):
                continue
            for cmpn in [c for c in ast.walk(node.test) if isinstance(c, ast.Compare)]:
                if not any(isinstance(o, (ast.Gt, ast.Lt, ast.GtE, ast.LtE))
                           for o in cmpn.ops):
                    continue
                if _is_arity_check(cmpn):
                    continue
                for side in [cmpn.left] + list(cmpn.comparators):
                    if not (isinstance(side, ast.Constant)
                            and isinstance(side.value, (int, float))
                            and not isinstance(side.value, bool)):
                        continue
                    if side.value in (0, 1):
                        continue          # Zaehl-/Wahrheitsgrenzen, keine Kalibrierung
                    if abs(float(side.value)) < 1e-3:
                        continue          # 1e-9 / 1e-12: Divisionsschutz, nicht Chemie.
                        # Sie machten 40 % der ersten Liste aus und verdeckten die echten
                        # Schwellen -- eine Epsilon-Grenze ist nicht kalibrierbar, sie ist
                        # eine Aussage ueber Gleitkomma.
                    ln = cmpn.lineno
                    found.append({"file": rel, "line": ln, "kind": "schwelle",
                                  "what": (lines[ln - 1].strip()[:78]
                                           if ln <= len(lines) else ""),
                                  "value": repr(side.value),
                                  "decline": _leads_to_decline(node),
                                  "ctx": _context(rel, lines, ln)})
    _seen = set(); found = [e for e in found if not ((e["file"], e["line"], e["value"]) in _seen or _seen.add((e["file"], e["line"], e["value"])))]
    for e in found:
        c = e.pop("ctx")
        e["claims"] = bool(_CLAIM.search(c))
        e["admits"] = bool(_ADMIT.search(c))
        e["verdict"] = ("BEHAUPTET-MESSUNG" if e["claims"] and not e["admits"]
                        else "GESTEHT-RATEN" if e["admits"]
                        else "OHNE JEDE BEGRUENDUNG")
    return found


def report_constants(rows: list[dict], declines_only: bool = False) -> int:
    if declines_only:
        rows = [r for r in rows if r["decline"]]
    print("KONSTANTEN-AUDIT  " + str(SRC))
    print(f"  {len(rows)} verhaltensbestimmende Zahlen"
          + ("  (nur die, die einen ABBRUCH steuern)" if declines_only else ""))
    print()
    order = ["OHNE JEDE BEGRUENDUNG", "GESTEHT-RATEN", "BEHAUPTET-MESSUNG"]
    for v in order:
        sel = [r for r in rows if r["verdict"] == v]
        dec = [r for r in sel if r["decline"]]
        print(f"{v}  ({len(sel)}, davon {len(dec)} mit Abbruch)")
        # Abbruch-Steuernde zuerst: sie kosten Geltungsbereich, und der ist der groesste Posten.
        for r in sorted(sel, key=lambda x: (not x["decline"], x["file"], x["line"]))[:24]:
            mark = "⛔" if r["decline"] else "  "
            print(f"  {mark} {r['file']}:{r['line']:<6} = {r['value']:<8} {r['what'][:64]}")
        if len(sel) > 24:
            print(f"       ... und {len(sel) - 24} weitere")
        print()
    print("⚠ 'BEHAUPTET-MESSUNG' heisst NICHT 'gemessen'.  Der 7,0-GB-Kommentar sagte woertlich")
    print("  'die Zahl aus dem Docstring, nicht geraten' -- und der Docstring war eine Schaetzung.")
    print("  Belastbar ist nur die Gegenrichtung: wo nichts behauptet wird, ist nichts gemessen.")
    return 0


def main() -> int:
    a = sys.argv[1:]
    if "-h" in a or "--help" in a:
        print(__doc__)
        return 0
    only = a[a.index("--file") + 1] if "--file" in a else ""
    return report_constants(scan_constants(only), declines_only="--declines" in a)


if __name__ == "__main__":
    raise SystemExit(main())
