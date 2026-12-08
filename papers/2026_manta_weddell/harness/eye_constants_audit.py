#!/usr/bin/env python
"""eye_constants_audit -- welche Zahl im AUGE ist gemessen, und welche ist geraten?

GRUNDSATZ (User, 14.08.2026): "realistischere Geometrien muessen IMMER gewinnen."
Am selben Tag ist genau das zweimal verletzt worden, und zwar von HANDGESCHRIEBENEN
Sollwerten im Auge:

    SP  (Quadratpyramide)  Ideal [90, 180].  Der korrigierte Bauer bekam damit 25.0 Grad
                           Abweichung, der FALSCHE nur 16.1 -- das Auge bestrafte die
                           richtige Geometrie.  Jede Reparatur waere unlandbar gewesen.
    SAP (Antiprisma)       Ideal enthielt 52.4 und 180.0 Grad.  Ein Antiprisma hat kein
                           antipodales Paar; da gegen den NAECHSTEN Sollwert gemessen wird,
                           liess der ueberzaehlige Eintrag eine kollabierte Struktur mit
                           Abweichung 0 durch.

Beides waren keine Chemiebefunde, sondern Zahlen, die jemand einmal hingeschrieben hat.
Es gibt in diesem Repo aber auch das GEGENTEIL, und zwar als Vorbild: der Kollaps-Boden
wurde an 287043 Schweratom-Bindungen aus 8974 Kristallen vermessen (p0.1 = 0.768,
p1 = 0.808, Median 0.919) und steht seitdem an EINER Stelle.  Genau so gehoert es fuer
jede Konstante.

DIESES WERKZEUG macht nur den ersten Schritt und macht ihn vollstaendig: es zaehlt die
Zahlen und fragt bei jeder, ob in ihrer Naehe ein BELEG steht.  Es entscheidet NICHT, ob
eine Zahl richtig ist -- es trennt die belegten von den behaupteten.

    python harness/eye_constants_audit.py              # Rangliste, unbelegte zuerst
    python harness/eye_constants_audit.py --all        # alle Dateien zeigen
    python harness/eye_constants_audit.py --tsv        # maschinenlesbar

⚠ EIN BELEG IST KEIN BEWEIS.  Das Werkzeug sucht Spuren einer Messung im Kommentar
(p-Werte, Stichprobengroessen, Kristallzahlen).  Wer einen Kommentar schreibt, ohne
gemessen zu haben, taeuscht es.  Es findet die LUECKEN, nicht die Luegen.
"""
from __future__ import annotations

import ast
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
WEDDELL = HERE.parent / "weddell"

# Zahlen, die keine Schwellen sind: Indizes, Prozentbasen, offensichtliche Zaehler.
_IGNORE = {0, 1, 2, 3, -1, 100, 180, 360, 1000}

# Spuren einer echten Messung im Umfeld der Zeile.
_EVIDENCE = re.compile(
    r"\bp0?\.\d|\bp\d{1,2}\b|median|mittelwert|"
    r"gemessen|measured|kalibriert|calibrat|"
    r"\bn\s*=\s*\d|von\s+\d{3,}|"
    r"kristall|crystal|ccdc|csd\b|korpus|corpus|"
    r"\d{4,}\s*(bindungen|bonds|frames|systeme|systems|kristalle)",
    re.I)

# Reine Definitionen brauchen keine Messung (109.47 ist Geometrie, nicht Chemie).
_DEFINITIONAL = re.compile(r"definition|per definitionem|exakt|arccos|geometri", re.I)


def _ctx(lines: list[str], ln: int, span: int = 12) -> str:
    a = max(0, ln - 1 - span)
    b = min(len(lines), ln + span)
    return "\n".join(lines[a:b])


def _scan_constants(path: Path):
    """Zahlen einer Datei einsammeln, je mit Beleglage aus dem Umfeld."""
    try:
        src = path.read_text()
        tree = ast.parse(src)
    except Exception:
        return []
    lines = src.splitlines()
    out = []

    def _add(kind, name, val, ln):
        if isinstance(val, bool) or not isinstance(val, (int, float)):
            return
        if val in _IGNORE:
            return
        # ⚠ KLASSIFIZIEREN, NICHT NUR ZAEHLEN.  Der erste Lauf meldete 911 unbelegte
        # Zahlen -- darin steckten 1e-12-Epsilons und Ringgroessen wie 4/5/6.  Das ist
        # dieselbe aufgeblaehte Zahl, gegen die dieses Projekt den ganzen Tag kaempft.
        # Eine Arbeitsliste, die zu 60 % aus Rechengenauigkeit besteht, wird nicht
        # abgearbeitet, sondern ignoriert -- und ist damit schlimmer als keine.
        av = abs(val)
        if av < 1e-3:
            cls = "epsilon"          # Rechengenauigkeit, keine Chemie
        elif isinstance(val, int) and 2 <= av <= 20:
            cls = "anzahl"           # Ringgroesse, Koordinationszahl, Schleifengrenze
        else:
            cls = "chemie"           # Laenge, Winkel, Faktor, Verhaeltnis -> die Arbeitsliste
        c = _ctx(lines, ln)
        out.append({
            "file": str(path.relative_to(WEDDELL.parent)),
            "line": ln, "kind": kind, "name": name, "value": val, "cls": cls,
            "evidence": bool(_EVIDENCE.search(c)),
            "definitional": bool(_DEFINITIONAL.search(c)),
        })

    for node in ast.walk(tree):
        # benannte Konstante:  _FOO = 0.82
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name) \
                and isinstance(node.value, ast.Constant):
            nm = node.targets[0].id
            if nm.isupper() or nm.startswith("_"):
                _add("const", nm, node.value.value, node.lineno)
        # Schwelle im Vergleich:  if d < 1.30 * ...
        elif isinstance(node, ast.Compare):
            for side in [node.left] + list(node.comparators):
                if isinstance(side, ast.Constant):
                    _add("threshold", "<vergleich>", side.value, node.lineno)
    return out


def main() -> int:
    argv = sys.argv[1:]
    show_all = "--all" in argv
    as_tsv = "--tsv" in argv
    if not WEDDELL.exists():
        print(f"[audit] {WEDDELL} nicht gefunden"); return 2

    rows = []
    files = [f for f in sorted(WEDDELL.rglob("*.py")) if "__pycache__" not in f.parts]
    for f in files:
        rows.extend(_scan_constants(f))

    chem = [r for r in rows if r["cls"] == "chemie"]
    unproven = [r for r in chem if not r["evidence"] and not r["definitional"]]
    proven = [r for r in chem if r["evidence"]]
    defs = [r for r in chem if r["definitional"] and not r["evidence"]]
    named = [r for r in unproven if r["kind"] == "const"]

    if as_tsv:
        print("file\tline\tkind\tname\tvalue\tevidence\tdefinitional")
        for r in rows:
            print(f"{r['file']}\t{r['line']}\t{r['kind']}\t{r['name']}\t{r['value']}"
                  f"\t{int(r['evidence'])}\t{int(r['definitional'])}")
        return 0

    print("=" * 78)
    print("KONSTANTEN-AUDIT DES AUGES   -- gemessen oder behauptet?")
    print("=" * 78)
    print(f"  Dateien geprueft        {len(files)}")
    print(f"  Zahlen gefunden         {len(rows)}   "
          f"(davon {sum(1 for r in rows if r['cls'] == 'epsilon')} Epsilon, "
          f"{sum(1 for r in rows if r['cls'] == 'anzahl')} Anzahl -- NICHT Chemie)")
    print()
    print(f"  CHEMIE-KONSTANTEN       {len(chem)}   <- nur die zaehlen")
    print(f"    mit Messbeleg         {len(proven)}")
    print(f"    als Definition        {len(defs)}")
    print(f"    OHNE JEDEN BELEG      {len(unproven)}")
    print(f"    davon BENANNT         {len(named)}   <- die Arbeitsliste, hier anfangen")
    if chem:
        print(f"    Belegquote            {100.0 * len(proven) / len(chem):.1f} %")
    print()
    print("  DIE BENANNTEN UNBELEGTEN (Name sagt, wofuer die Zahl steht):")
    _seen: dict = {}
    for r in named:
        _seen.setdefault((r["name"], r["value"]), []).append(r["file"])
    for (nm, v), fl in sorted(_seen.items(), key=lambda kv: (-len(kv[1]), kv[0][0]))[:28]:
        dup = f"   ⚠ {len(fl)}x DUPLIZIERT" if len(fl) > 1 else ""
        print(f"    {nm:<26} = {v:<8}  {fl[0]}{dup}")

    # Nach Datei buendeln: eine Datei mit 20 unbelegten Zahlen ist EIN Problem, nicht 20.
    per: dict[str, list] = {}
    for r in unproven:
        per.setdefault(r["file"], []).append(r)
    print()
    print("  UNBELEGTE ZAHLEN, nach Datei (die dicksten zuerst):")
    for fn, rs in sorted(per.items(), key=lambda kv: -len(kv[1]))[:(999 if show_all else 20)]:
        vals = ", ".join(f"{r['name']}={r['value']}" if r["kind"] == "const"
                         else f"{r['value']}@{r['line']}" for r in rs[:6])
        print(f"    {len(rs):>4}  {fn}")
        print(f"          {vals}{' ...' if len(rs) > 6 else ''}")

    # ===== DRIFTWACHE: wer definiert die Bindungsfrage NEBEN der einen Quelle? =====
    # "Eine Quelle" ist eine Absichtserklaerung, solange nichts sie durchsetzt.  Heute
    # gab es 41 Namen fuer dieselbe Frage; ohne diese Pruefung sind es in vier Wochen
    # wieder 45.  Der Kollaps-Boden wurde am 11.08. schon einmal zusammengefuehrt -- und
    # _has_collapsed_heavy_bonds mit seiner eigenen 0.70 wurde dabei uebersehen.
    _BONDY = re.compile(r"BOND.*(TOL|FACTOR|CUT|MULT)|BONDED_FACTOR|COV_R|COV_DEFAULT", re.I)
    drift = [r for r in rows if r["kind"] == "const" and _BONDY.search(r["name"])
             and not r["file"].endswith("_bond_criterion.py")]
    per_file: dict[str, list] = {}
    for r in drift:
        per_file.setdefault(r["file"], []).append(r)
    print()
    print("=" * 78)
    if drift:
        print(f"⛔ DRIFTWACHE: {len(drift)} Bindungs-Konstanten stehen NEBEN der einen Quelle")
        print(f"   ({len(per_file)} Dateien).  Kanonisch ist weddell/detectors/_bond_criterion.py:")
        print("   multiplikativ, BOND_FACTOR = 1.30 -- derselbe Wert wie im BAUER.")
        _add_conv = sorted({r["value"] for r in drift if r["value"] < 1.0})
        _mul_conv = sorted({r["value"] for r in drift if r["value"] >= 1.0})
        print(f"   additive Werte daneben:        {_add_conv}")
        print(f"   multiplikative Werte daneben:  {_mul_conv}")
        _conflict = {}
        for r in drift:
            _conflict.setdefault(r["name"], set()).add(r["value"])
        _conflict = {k: sorted(v) for k, v in _conflict.items() if len(v) > 1}
        if _conflict:
            print(f"   ⚠ GLEICHER NAME, VERSCHIEDENER WERT ({len(_conflict)}):")
            for k, v in sorted(_conflict.items()):
                print(f"       {k:<24} {v}")
    else:
        print("✅ DRIFTWACHE: keine Bindungs-Konstante neben der einen Quelle.")
    print("=" * 78)

    print()
    print("  ⚠ EIN BELEG IST KEIN BEWEIS: gesucht werden Spuren einer Messung im Kommentar")
    print("    (p-Werte, Stichprobengroessen, Kristallzahlen).  Das Werkzeug findet die")
    print("    LUECKEN, nicht die Luegen -- ein erfundener Kommentar taeuscht es.")
    print()
    print("  VORBILD im selben Repo: der Kollaps-Boden wurde an 287043 Bindungen aus 8974")
    print("  Kristallen vermessen und steht seitdem an EINER Stelle.  So sieht eine")
    print("  belegte Konstante aus.")
    return 0 if not unproven else 1


if __name__ == "__main__":
    raise SystemExit(main())
