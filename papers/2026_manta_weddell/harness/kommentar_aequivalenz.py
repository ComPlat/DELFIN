#!/usr/bin/env python
"""BEWEIS, DASS EINE UEBERSETZUNG NUR KOMMENTARE UND DOCSTRINGS ANGEFASST HAT (05.09.2026).

Vergleicht zwei Fassungen einer Python-Datei auf CODE-Identitaet:
  1. beide werden geparst (Syntaxfehler -> FEHLER),
  2. jeder Docstring (erste Anweisung eines Moduls/Funktion/Klasse, wenn String-Konstante)
     wird ENTFERNT,
  3. `ast.dump(..., include_attributes=False)` beider Baeume muss byteweise gleich sein.
Kommentare stehen nie im AST; Docstrings werden vor dem Vergleich gestrichen.  Alles
andere -- Code, String-Literale (auch f-Strings und Fehlermeldungen), Zahlen, Namen,
Reihenfolge -- muss identisch sein.  ⚠️ Ein `__doc__`, das zur Laufzeit gelesen wird
(argparse, print), traegt danach den englischen Text; das ist gewollt und hier erlaubt.

Zusaetzlich: die Datei muss unter dem Interpreter, der dieses Skript ausfuehrt,
kompilieren (unter 3.11 aufrufen, um die CI abzubilden).

Gebrauch:
    python harness/kommentar_aequivalenz.py ALT NEU            # eine Datei
    python harness/kommentar_aequivalenz.py --git REV BAUM ... # alle geaenderten .py
      vergleicht fuer jede in BAUM gegen REV geaenderte .py-Datei `git show REV:pfad`
      mit dem Arbeitsbaum; Exit 0 nur, wenn ALLE gleich sind.
"""
import ast, subprocess, sys
from pathlib import Path


def _strip_docstrings(tree: ast.AST) -> ast.AST:
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            body = getattr(node, "body", None)
            if body and isinstance(body[0], ast.Expr) and isinstance(body[0].value, ast.Constant) \
                    and isinstance(body[0].value.value, str):
                node.body = body[1:] or [ast.Pass()]
    return tree


def dump_no_doc(src: str, name: str) -> str:
    tree = ast.parse(src, filename=name)
    return ast.dump(_strip_docstrings(tree), include_attributes=False)


def vergleich(alt: str, neu: str, name: str):
    """(gleich: bool, meldung: str)"""
    try:
        a = dump_no_doc(alt, name + " (alt)")
    except SyntaxError as e:
        return False, f"ALT parst nicht: {e}"
    try:
        b = dump_no_doc(neu, name + " (neu)")
    except SyntaxError as e:
        return False, f"NEU parst nicht: {e}"
    if a == b:
        return True, "CODE IDENTISCH (AST ohne Docstrings)"
    # erste Abweichung grob lokalisieren
    i = next((k for k, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
    return False, f"CODE WEICHT AB bei AST-Position {i}: ...{a[max(0,i-60):i+60]!r} vs ...{b[max(0,i-60):i+60]!r}"


def main():
    if len(sys.argv) >= 4 and sys.argv[1] == "--git":
        rev, baum = sys.argv[2], Path(sys.argv[3])
        out = subprocess.run(["git", "-C", str(baum), "diff", "--name-only", rev, "--", "*.py"],
                             capture_output=True, text=True, check=True).stdout.split()
        schlecht = 0
        for rel in out:
            p = baum / rel
            if not p.exists():
                print(f"GELOESCHT  {rel}"); schlecht += 1; continue
            try:
                alt = subprocess.run(["git", "-C", str(baum), "show", f"{rev}:{rel}"],
                                     capture_output=True, text=True, check=True).stdout
            except subprocess.CalledProcessError:
                print(f"NEU        {rel} (existiert in {rev} nicht)"); schlecht += 1; continue
            ok, msg = vergleich(alt, p.read_text(encoding="utf-8"), rel)
            print(f"{'OK   ' if ok else 'FEHLER'}  {rel}: {msg}")
            schlecht += 0 if ok else 1
        print(f"\n{len(out) - schlecht} von {len(out)} Dateien code-identisch")
        return 0 if schlecht == 0 else 1
    if len(sys.argv) != 3:
        print(__doc__); return 2
    alt, neu = Path(sys.argv[1]), Path(sys.argv[2])
    ok, msg = vergleich(alt.read_text(encoding="utf-8"), neu.read_text(encoding="utf-8"), neu.name)
    print(("OK   " if ok else "FEHLER") + "  " + msg)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
