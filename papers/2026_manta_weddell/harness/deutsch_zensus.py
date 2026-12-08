#!/usr/bin/env python
"""ZENSUS DEUTSCHER KOMMENTARE UND DOCSTRINGS in einem delfin/-Baum (05.09.2026).

ANLASS (Nutzer): "wenn alles passt dann muessen noch alle kommentare im code auf
englisch uebersetzt werden".  Bevor uebersetzt wird, wird gezaehlt -- Reichweite vor
dem Bauen.  Das Werkzeug liest NUR; es aendert nichts.

WAS ALS "DEUTSCH" GILT.  Eine Kommentar- oder Docstring-Zeile mit mindestens ZWEI
Treffern aus einer Liste deutscher Funktionswoerter (und, nicht, wird, gemessen, ...).
Ein Treffer allein reicht nicht -- "die" und "der" kommen auch in englischen Zeilen vor
(refcodes, Namen).  Das ist eine Untergrenze, keine exakte Sprachbestimmung.

Gebrauch:
    python harness/deutsch_zensus.py /pfad/zum/baum            # Tabelle je Datei
    python harness/deutsch_zensus.py /pfad/zum/baum --zeilen delfin/x.py   # die Zeilen
"""
import ast, io, re, sys, tokenize
from pathlib import Path

_DE = {"und","nicht","wird","werden","wurde","wurden","ist","sind","war","waren","ein","eine",
       "einen","einem","einer","eines","mit","fuer","für","gegen","wenn","dann","hier","nur",
       "auch","dass","daß","weil","sondern","sich","noch","nach","vor","bei","aus","ueber","über",
       "zum","zur","kein","keine","keinen","oder","aber","also","schon","dort","damit","dieser",
       "diese","dieses","hat","haben","sein","ohne","unter","zwischen","gemessen","vorgabe",
       "zeile","zeilen","bauer","auge","genau","heisst","heißt","deshalb","darum","sonst",
       "bleibt","bleiben","steht","stehen","nie","immer","bisher","jetzt","heute","seit",
       "waere","wäre","koennte","könnte","muss","müssen","muessen","darf","duerfen","soll",
       "sollte","nichts","alles","jede","jeder","jedes","dieselbe","derselbe","dasselbe",
       "systeme","system","frames","frame","laeuft","läuft","gebaut","geaendert","geändert",
       "unveraendert","unverändert","byteidentisch","byte-identisch","schalter","der","die","das"}
_WORD = re.compile(r"[A-Za-zÄÖÜäöüß\-]+")


def _is_de(line: str) -> bool:
    words = [w.lower() for w in _WORD.findall(line)]
    hits = sum(1 for w in words if w in _DE)
    return hits >= 2


def zensus(path: Path):
    src = path.read_text(encoding="utf-8", errors="replace")
    de_lines, n_comment = [], 0
    # Kommentare ueber tokenize
    try:
        for tok in tokenize.generate_tokens(io.StringIO(src).readline):
            if tok.type == tokenize.COMMENT:
                n_comment += 1
                if _is_de(tok.string):
                    de_lines.append((tok.start[0], tok.string.strip()[:100]))
    except (tokenize.TokenError, SyntaxError):
        pass
    # Docstrings ueber ast
    try:
        tree = ast.parse(src)
        for node in ast.walk(tree):
            if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                ds = ast.get_docstring(node, clean=False)
                if ds:
                    first = node.body[0]
                    base = getattr(first, "lineno", 0)
                    for i, ln in enumerate(ds.splitlines()):
                        n_comment += 1
                        if _is_de(ln):
                            de_lines.append((base + i, ln.strip()[:100]))
    except SyntaxError:
        pass
    return n_comment, de_lines


def main():
    if len(sys.argv) < 2:
        print(__doc__); return 2
    root = Path(sys.argv[1])
    only = None
    if "--zeilen" in sys.argv:
        only = sys.argv[sys.argv.index("--zeilen") + 1]
    files = sorted(p for p in (root / "delfin").rglob("*.py") if "__pycache__" not in p.parts)
    tot_c = tot_d = 0
    rows = []
    for p in files:
        rel = str(p.relative_to(root))
        n_c, de = zensus(p)
        if only and rel == only:
            for ln, txt in de:
                print(f"{ln:6d}  {txt}")
            return 0
        tot_c += n_c; tot_d += len(de)
        if de:
            rows.append((len(de), n_c, rel))
    rows.sort(reverse=True)
    print(f"{'deutsch':>8} {'kommentar':>10}  datei")
    for d, c, rel in rows:
        print(f"{d:8d} {c:10d}  {rel}")
    print(f"\nDateien mit deutschen Zeilen: {len(rows)} von {len(files)}")
    print(f"deutsche Zeilen gesamt: {tot_d} von {tot_c} Kommentar-/Docstring-Zeilen ({100.0*tot_d/max(1,tot_c):.1f} %)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
