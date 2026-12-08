#!/usr/bin/env python
"""polyhedra_audit -- rechnet die Eckentabellen des BAUERS nach und haelt sie gegen das AUGE.

WARUM ES DAS GIBT.  Baustelle 2.8 sagt seit dem 12.08.: "zwei widersprüchliche
Eckentabellen, ~23 Grad auseinander -- KEIN Konsistenztest".  Es gibt naemlich zwei
voellig getrennte Quellen fuer dieselbe Chemie:

    delfin/manta/polyhedra.py             Eckvektoren -- hiermit werden Atome GESETZT
    smiles_converter._GEOM_IDEAL_ANGLES   Sollwinkel  -- hiermit wird GEURTEILT

Niemand hat sie je gegeneinander gehalten.  Ein Bauer, der auf 82 Grad setzt, waehrend
das Auge 90 Grad erwartet und die Natur 100-105 zeigt, produziert einen systematischen
Fehler, den KEIN A/B findet: beide Arme tragen ihn, er ist eine KONSTANTE, kein Test.
Genau die Fehlerklasse, die am 12.08. schon einmal einen ganzen Messtag gekostet hat.

Der Audit rechnet aus den Eckvektoren die tatsaechlich entstehenden Winkel aus (das ist
Geometrie, keine Meinung) und meldet drei Dinge GETRENNT:

    [A] INTERN   Bauer gegen Auge -- rein objektiv, braucht keine Literatur
    [B] EXTERN   Bauer gegen den Lehrbuchwert, wo einer eindeutig ist (QUELLE genannt)
    [C] LUECKEN  Polyeder, das nur EINE der beiden Tabellen kennt

⚠ [B] ist als einziges eine Behauptung ueber Chemie und darum je Zeile belegt.  [A] und
[C] sind reine Buchhaltung: sie koennen nicht falsch sein, nur unvollstaendig.

    python harness/polyhedra_audit.py            # voller Bericht
    python harness/polyhedra_audit.py --brief    # nur die Abweichungen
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
import itertools
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ANCHOR = Path(_paper_path("ComPlat/DELFIN"))

# ---------------------------------------------------------------------------
# Namensbruecke zwischen den beiden Tabellen.  Von Hand, weil die Namen es sind --
# "SPY-5 square pyramid" hier, "SP" dort.  JEDE Zeile ist eine BEHAUPTUNG, dass
# beide dasselbe Polyeder meinen; sie gehoert mitgeprueft, nicht geglaubt.
# ---------------------------------------------------------------------------
BRIDGE = {
    "L-2 linear": "LIN",
    "SP-3 trigonal planar": "TP",
    "T-3 T-shape": "TS",
    "T-4 tetrahedron": "TH",
    "SP-4 square planar": "SQ",
    "TBP-5 trigonal bipyramid": "TBP",
    "SPY-5 square pyramid": "SP",
    "OC-6 octahedron": "OH",
    "TPR-6 trigonal prism": "TPR",
    "PB-7 pentagonal bipyramid": "PBP",
    "SQAP-8 square antiprism": "SAP",
    "TTP-9 tricapped trigonal prism": None,      # das Auge kennt es nicht
    "TPY-3 trigonal pyramidal": None,            # das Auge kennt es nicht
}

# ---------------------------------------------------------------------------
# [B] LEHRBUCHWERTE.  NUR wo der Wert eindeutig ist -- keine Schaetzungen.
# (winkelname, sollwert, toleranz, quelle)
# ---------------------------------------------------------------------------
REFERENCE = {
    "L-2 linear":            [("X-M-X", 180.0, 1.0, "Definition")],
    "SP-3 trigonal planar":  [("X-M-X", 120.0, 1.0, "Definition")],
    "T-4 tetrahedron":       [("X-M-X", 109.47, 0.5, "Definition, arccos(-1/3)")],
    "SP-4 square planar":    [("cis", 90.0, 1.0, "Definition"),
                              ("trans", 180.0, 1.0, "Definition")],
    "OC-6 octahedron":       [("cis", 90.0, 1.0, "Definition"),
                              ("trans", 180.0, 1.0, "Definition")],
    "TBP-5 trigonal bipyramid": [("ax-eq", 90.0, 1.0, "Definition"),
                                 ("eq-eq", 120.0, 1.0, "Definition"),
                                 ("ax-ax", 180.0, 1.0, "Definition")],
    # Die einzige Zeile, die echte Kristallchemie ist und nicht Definition.
    # Mit AUSDRUECKLICHER Eckenauswahl -- ohne sie greift die Naechster-Nachbar-Suche
    # den falschen Winkel (bei SPY-5 die basal-basal-cis 88.9 statt der Apex-Basal 82.0)
    # und meldet eine ZU KLEINE Abweichung.  Ein Pruefer, der den Fehler kleinredet,
    # ist schlimmer als keiner.
    "SPY-5 square pyramid":  [("apex-basal", 102.5, 2.5,
                               "C4v-Quadratpyramide, apikal-basal 100-105 Grad "
                               "(VO(acac)2, [CuCl5]3-, [Ni(CN)5]3-): die Basalatome "
                               "biegen sich VOM Apex WEG, der Winkel ist >90",
                               ([0], [1, 2, 3, 4]))],
}


def _load_builder_tables():
    """Eckvektoren aus polyhedra.py -- ueber den echten Import, nicht ueber AST.

    Die Tabellen entstehen teils rechnend (Normierung, sqrt, Schleifen); ein
    AST-Leser saehe sie nur halb.  Der Import ist hier die WAHRHEIT.
    """
    sys.path.insert(0, str(ANCHOR))
    from delfin.manta import polyhedra as PLY
    for nm in ("REFS", "_ref_polyhedra", "_REF_VECTORS", "_ref_vectors", "REF", "_REF"):
        obj = getattr(PLY, nm, None)
        if isinstance(obj, dict) and obj:
            return obj
        if callable(obj):
            try:
                out = obj()
                if isinstance(out, dict) and out:
                    return out
            except TypeError:
                pass
    raise SystemExit("[audit] Eckentabelle in polyhedra.py nicht gefunden -- "
                     "Namen geaendert?  Erst nachsehen, nicht raten.")


def _load_eye_table():
    """_GEOM_IDEAL_ANGLES per AST aus smiles_converter.py ziehen.

    Bewusst NICHT importieren: ueber 30k Zeilen mit Nebenwirkungen; fuer ein
    reines dict-Literal ist der AST-Weg der ehrlichere und schnellere.
    """
    src = (ANCHOR / "delfin" / "smiles_converter.py").read_text()
    for node in ast.walk(ast.parse(src)):
        tgt = None
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            tgt = node.target.id
        elif isinstance(node, ast.Assign) and node.targets and isinstance(node.targets[0], ast.Name):
            tgt = node.targets[0].id
        if tgt == "_GEOM_IDEAL_ANGLES" and node.value is not None:
            return ast.literal_eval(node.value)
    raise SystemExit("[audit] _GEOM_IDEAL_ANGLES nicht gefunden")


def _pair_angles(vecs) -> list[float]:
    """Alle paarweisen X-M-X-Winkel in Grad, Metall im Ursprung."""
    out = []
    for a, b in itertools.combinations(range(len(vecs)), 2):
        va, vb = vecs[a], vecs[b]
        na = math.sqrt(sum(x * x for x in va))
        nb = math.sqrt(sum(x * x for x in vb))
        if na < 1e-9 or nb < 1e-9:
            continue
        c = sum(x * y for x, y in zip(va, vb)) / (na * nb)
        out.append(math.degrees(math.acos(max(-1.0, min(1.0, c)))))
    return sorted(out)


def _pair_angles_between(vecs, ia, ib) -> list[float]:
    """Winkel NUR zwischen zwei benannten Eckenmengen -- z.B. Apex gegen Basis.

    Ohne diese Auswahl greift die Naechster-Nachbar-Suche in [B] den falschen
    Winkel: bei SPY-5 liegt die basal-basal-cis (88.9) naeher an 102.5 als die
    gesuchte Apex-Basal (82.0), und der Bericht meldete 13.6 statt 20.5 Grad.
    """
    out = []
    for a in ia:
        for b in ib:
            if a == b or a >= len(vecs) or b >= len(vecs):
                continue
            va, vb = vecs[a], vecs[b]
            na = math.sqrt(sum(x * x for x in va))
            nb = math.sqrt(sum(x * x for x in vb))
            if na < 1e-9 or nb < 1e-9:
                continue
            c = sum(x * y for x, y in zip(va, vb)) / (na * nb)
            out.append(math.degrees(math.acos(max(-1.0, min(1.0, c)))))
    return out


def _bin_angles(vals: list[float], tol: float = 1.5) -> list[tuple[float, int]]:
    """(mittelwert, anzahl) je Winkelklasse -- damit '90 Grad, 12 mal' lesbar wird."""
    out: list[tuple[float, int]] = []
    cur: list[float] = []
    for v in vals:
        if cur and v - cur[-1] > tol:
            out.append((sum(cur) / len(cur), len(cur)))
            cur = []
        cur.append(v)
    if cur:
        out.append((sum(cur) / len(cur), len(cur)))
    return out


def main() -> int:
    brief = "--brief" in sys.argv[1:]
    build = _load_builder_tables()
    eye = _load_eye_table()
    findings: list[str] = []

    print("=" * 78)
    print("POLYEDER-AUDIT   Bauer (polyhedra.py)  gegen  Auge (_GEOM_IDEAL_ANGLES)")
    print("=" * 78)

    for key in sorted(build, key=lambda k: (str(k[0]), str(k[1]))):
        cn, name = key if isinstance(key, tuple) else ("?", str(key))
        vecs = [list(map(float, r)) for r in build[key]]
        cl = _bin_angles(_pair_angles(vecs))
        built = [round(m, 1) for m, _ in cl]
        eye_key = BRIDGE.get(name, "MISSING")
        eye_vals = eye.get(eye_key) if eye_key else None

        if not brief:
            print(f"\n{cn}  {name}   ({len(vecs)} Ecken)")
            print("   gebaut:  " + ", ".join(f"{m:.1f}° x{n}" for m, n in cl))
            print("   Auge:    " + (", ".join(f"{v:.1f}°" for v in eye_vals)
                                    if eye_vals else "-- kein Eintrag --"))

        # ---- [C] Luecken -------------------------------------------------
        if eye_key is None:
            findings.append(f"[C] {name}: das AUGE kennt dieses Polyeder NICHT "
                            f"-> gebaut wird es, geurteilt wird es nie")
        elif eye_key == "MISSING":
            findings.append(f"[C] {name}: in der Namensbruecke nicht eingetragen")
        elif eye_vals is None:
            findings.append(f"[C] {name}: Bruecke zeigt auf '{eye_key}', das es in "
                            f"_GEOM_IDEAL_ANGLES nicht gibt")

        # ---- [A] intern: jeder GEBAUTE Winkel braucht einen Partner im Auge
        if eye_vals:
            for m, n in cl:
                near = min(eye_vals, key=lambda v: abs(v - m))
                if abs(near - m) > 2.0:
                    findings.append(
                        f"[A] {name}: gebauter Winkel {m:.1f}° (x{n}) hat im Auge "
                        f"keinen Partner -- naechster Sollwert {near:.1f}°, "
                        f"Abstand {abs(near - m):.1f}°")

        # ---- [B] extern: gegen den Lehrbuchwert --------------------------
        for ref in REFERENCE.get(name, []):
            aname, want, tol, srcref = ref[0], ref[1], ref[2], ref[3]
            sel = ref[4] if len(ref) > 4 else None
            if sel:
                ia, ib = sel
                sub = _pair_angles_between(vecs, ia, ib)
                hit = sum(sub) / len(sub) if sub else None
                how = f"Ecken {ia} gegen {ib}"
            else:
                hit = min(built, key=lambda v: abs(v - want)) if built else None
                how = "naechster gebauter Winkel"
            if hit is None or abs(hit - want) > tol:
                findings.append(
                    f"[B] {name}: {aname} soll {want:.1f}° (+/-{tol}) sein, gebaut "
                    f"wird {hit:.1f}° -- ABWEICHUNG {abs(hit - want):.1f}°  ({how})\n"
                    f"        QUELLE: {srcref}")

    print("\n" + "=" * 78)
    if not findings:
        print("KEINE ABWEICHUNG.  Beide Tabellen sind konsistent und lehrbuchtreu.")
        return 0
    print(f"{len(findings)} BEFUNDE")
    print("=" * 78)
    for f in findings:
        print("  " + f)
    print()
    print("  [A] intern  = Bauer und Auge widersprechen sich   (reine Buchhaltung)")
    print("  [B] extern  = Bauer widerspricht der Chemie       (Quelle je Zeile)")
    print("  [C] Luecke  = nur eine der beiden Tabellen kennt das Polyeder")
    print()
    print("  ⚠ Ein Fehler in DIESEN Tabellen ist in BEIDEN A/B-Armen gleich -- er ist")
    print("    eine KONSTANTE und kein Test.  Kein A/B der Welt findet ihn.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
