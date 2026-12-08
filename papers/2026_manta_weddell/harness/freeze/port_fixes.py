#!/usr/bin/env python3
"""Mechanische Port-Nacharbeit nach dem Freeze-Resync (Kopie DELFIN_weddell, Paket delfin/weddell).

    port_fixes.py REPO            # schreibt; Ausgabe = Liste der Aenderungen, Exit 0
    port_fixes.py REPO --check    # schreibt nichts; Exit 1, wenn noch etwas zu tun ist

WARUM (Generalprobe 09.10.2026): das Rezept aus MIGRATION_NOTES erzeugt den Sync-Commit mit dem Sync-Skript
des WERKZEUG-Commits.  Das kennt noch den alten Paketort und schreibt neue Upstream-Importe als
"from weddell.detectors..." statt "from delfin.weddell.detectors...".  Der Umzugs-Commit hat nur den
damaligen Code umgeschrieben; jeder Import aus spaeterem Upstream-Code bliebe tot (meist in try/except ->
STILL andere Verdikte, die identity_check erst auf dem vollen Pool faende).  Zweitens liest das neue
detectors/_pyramid_table.py (DELFIN_EYE_PYRAMID_TABLE_REBUILT=0) die alte CSD-Tabelle per Modulimport;
im Paket ist sie eine Kalibriertabelle (_config.load_calibration_module), wie es der Aufraeum-Commit fuer
die beiden Leser schon gemacht hat.  Beides ist Port (Datenort/Paketlayout), keine Logik.
"""
import os
import re
import sys

PREFIX = [(re.compile(r"^(\s*)from weddell(\.| import )", re.M), r"\1from delfin.weddell\2"),
          (re.compile(r"^(\s*)import weddell\.", re.M), r"\1import delfin.weddell.")]
PYR_OLD = ("    from weddell.detectors._pyramid_env_ceilings import PYRAMID_ENV_CEILING  # noqa: F401\n",
           "    from delfin.weddell.detectors._pyramid_env_ceilings import PYRAMID_ENV_CEILING  # noqa: F401\n")
PYR_NEW = ("    # The first table is a calibration table (delfin.weddell._config): a locally rebuilt\n"
           "    # _pyramid_env_ceilings.py first, the shipped COD-derived one second; absent -> empty, and every\n"
           "    # environment falls back to the coarse per-context ceilings.\n"
           "    from delfin.weddell import _config as _wcfg\n"
           "\n"
           "    PYRAMID_ENV_CEILING = dict(getattr(_wcfg.load_calibration_module(\"_pyramid_env_ceilings\"),\n"
           "                                       \"PYRAMID_ENV_CEILING\", {}) or {})\n")


ALLOW_NEW = ("ORBITS", "VERTEX", "CCHNNN")


def _dict_lines(p):
    with open(p, encoding="utf-8") as fh:
        return [ln for ln in fh if ln.startswith('    "')]


def _edit(p, todo, check, fn):
    if not os.path.exists(p):
        return
    with open(p, encoding="utf-8") as fh:
        txt = fh.read()
    neu = fn(txt)
    if neu != txt:
        todo.append(f"{os.path.relpath(p, os.path.dirname(os.path.dirname(os.path.dirname(p))))}: angepasst")
        if not check:
            with open(p, "w", encoding="utf-8") as fh:
                fh.write(neu)


def main():
    repo = sys.argv[1]
    check = "--check" in sys.argv
    pkg = os.path.join(repo, "delfin", "weddell")
    todo = []
    for root, _dirs, files in os.walk(pkg):
        if "__pycache__" in root:
            continue
        for f in files:
            if not f.endswith(".py"):
                continue
            p = os.path.join(root, f)
            with open(p, encoding="utf-8") as fh:
                txt = fh.read()
            neu = txt
            for pat, rep in PREFIX:
                neu = pat.sub(rep, neu)
            if f == "_pyramid_table.py":
                for old in PYR_OLD:
                    neu = neu.replace(old, PYR_NEW)
            if neu != txt:
                n = sum(1 for a, b in zip(txt.splitlines(), neu.splitlines()) if a != b)
                todo.append(f"{os.path.relpath(p, repo)}: {n} Zeile(n)")
                if not check:
                    with open(p, "w", encoding="utf-8") as fh:
                        fh.write(neu)
    # Drittens: detectors/_pyramid_env_ceilings_cod.py ist im Paket ein DUPLIKAT der ausgelieferten
    # calibration/_pyramid_env_ceilings.py (Woerterbuch identisch, geprueft 09.10.) und traegt einen Kopf
    # mit privatem Korpusnamen (Audit: path + csd_table).  Im Paket: Datei raus, Manifestzeile raus,
    # EXCLUDE-Eintrag im Sync-Skript, und der REBUILT-Vorgabepfad zeigt auf die ausgelieferte COD-Tabelle.
    cod = os.path.join(pkg, "detectors", "_pyramid_env_ceilings_cod.py")
    shipped = os.path.join(pkg, "calibration", "_pyramid_env_ceilings.py")
    if os.path.exists(cod):
        same = os.path.exists(shipped) and _dict_lines(cod) == _dict_lines(shipped)
        if not same:
            todo.append("detectors/_pyramid_env_ceilings_cod.py weicht von calibration/_pyramid_env_ceilings.py ab "
                        "-> COD-Tabelle mit rebuild_tables.py neu bauen, NICHT automatisch")
        else:
            todo.append("delfin/weddell/detectors/_pyramid_env_ceilings_cod.py: Duplikat entfernt")
            if not check:
                os.remove(cod)
    _edit(os.path.join(pkg, "SYNC_MANIFEST.txt"), todo, check,
          lambda t: "".join(ln for ln in t.splitlines(True)
                            if not ln.startswith("detectors/_pyramid_env_ceilings_cod.py\t")))
    _edit(os.path.join(pkg, "tools", "weddell_sync.py"), todo, check,
          lambda t: t if '"detectors/_pyramid_env_ceilings_cod.py"' in t else t.replace(
              '    "detectors/_pyramid_env_ceilings.py": "ceiling table derived from licensed crystal data",\n',
              '    "detectors/_pyramid_env_ceilings.py": "ceiling table derived from licensed crystal data",\n'
              '    "detectors/_pyramid_env_ceilings_cod.py": "duplicate of calibration/_pyramid_env_ceilings.py '
              '(the shipped COD table)",\n'))
    _edit(os.path.join(pkg, "detectors", "_pyramid_table.py"), todo, check,
          lambda t: t.replace(
              '        _path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_pyramid_env_ceilings_cod.py")\n',
              '        # the shipped open-data rebuild (COD, CC0) is the package\'s calibration table\n'
              '        _path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),\n'
              '                             "calibration", "_pyramid_env_ceilings.py")\n').replace(
              "  ``_pyramid_env_ceilings_cod`` (COD, CC0).",
              "  ``calibration/_pyramid_env_ceilings.py`` (COD, CC0)."))
    # Viertens: Grossbuchstaben-Woerter/Kuerzel aus neuem Upstream-Text, die der Refcode-Filter faelschlich
    # trifft (Englisch, Donorsatz-Kuerzel) -> Allowlist (repo-eigene Datei).
    allow = os.path.join(pkg, "tools", "audit_allowlist.txt")
    _edit(allow, todo, check, lambda t: t + "".join(
        w + "\n" for w in ALLOW_NEW if w not in t.split()))
    for t in todo:
        print(("OFFEN  " if check else "PORT   ") + t)
    if not todo:
        print("nichts zu portieren")
    return 1 if (check and todo) else 0


if __name__ == "__main__":
    sys.exit(main())
