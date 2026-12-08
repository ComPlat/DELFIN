#!/usr/bin/env python3
"""Konfliktbloecke einer Datei auf EINE Seite aufloesen (Freeze-Resync, Regel aus MIGRATION_NOTES:
Upstream-Code nehmen, Aufraeum-Absicht danach neu anwenden).

    konflikt_seite.py DATEI ours|theirs|both [--block N ...]   (both = erst ours, dann theirs)

Beim Rebase der Aufraeum-Commits ist "ours" (HEAD) der NEUE Sync = Upstream-Code, "theirs" der
Aufraeum-Commit.  Ohne --block werden alle Bloecke aufgeloest, sonst nur die genannten (1-basiert).
Schreibt nur, wenn danach kein Konfliktmarker uebrig ist oder --block gesetzt war; .py-Dateien
muessen danach kompilieren, sonst bleibt die Datei unveraendert (Exit 1).
"""
import argparse
import py_compile
import re
import sys
import tempfile
import os

PAT = re.compile(r"^<<<<<<< [^\n]*\n(.*?)^(?:\|\|\|\|\|\|\| [^\n]*\n.*?)?^=======\n(.*?)^>>>>>>> [^\n]*\n", re.S | re.M)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("datei")
    ap.add_argument("seite", choices=("ours", "theirs", "both"))
    ap.add_argument("--block", type=int, nargs="*")
    a = ap.parse_args()
    with open(a.datei, encoding="utf-8") as fh:
        txt = fh.read()
    zaehler = [0]

    def ersetze(m):
        zaehler[0] += 1
        if a.block and zaehler[0] not in a.block:
            return m.group(0)
        return {"ours": m.group(1), "theirs": m.group(2), "both": m.group(1) + m.group(2)}[a.seite]

    neu = PAT.sub(ersetze, txt)
    if zaehler[0] == 0:
        print("keine Konfliktbloecke")
        return 1
    if a.datei.endswith(".py") and "<<<<<<< " not in neu:
        with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False, encoding="utf-8") as t:
            t.write(neu)
        try:
            py_compile.compile(t.name, doraise=True)
        except py_compile.PyCompileError as e:
            print(f"kompiliert nicht: {e}")
            return 1
        finally:
            os.unlink(t.name)
    with open(a.datei, "w", encoding="utf-8") as fh:
        fh.write(neu)
    print(f"{a.datei}: {zaehler[0]} Block/Bloecke, Seite {a.seite}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
