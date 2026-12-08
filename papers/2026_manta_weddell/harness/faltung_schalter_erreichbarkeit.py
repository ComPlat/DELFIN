#!/usr/bin/env python3
"""faltung_schalter_erreichbarkeit.py -- welcher der acht Faltungs-Schalter erreicht WELCHEN Pfad?

FRAGE (26.08.2026).  Die Faltungsframes des FF-freien und des Legacy-Emitters sitzen auf
DISJUNKTEN Systemmengen (gemessen: Schnitt 0).  Der Legacy-Emitter ist der GROESSERE
(168 gegen 76 Systeme im 6000er-Pool).  Erreichen ihn die acht heute gebauten Schalter?

VERFAHREN -- AUFRUFSTELLEN, NICHT ZEILEN (Hausregel seit 10.08.).

  1. Fuer jede LESESTELLE eines Schalters wird die UMSCHLIESSENDE Funktion per AST
     bestimmt.  Eine Lesestelle in einem Selbsttest ist keine Produktionslesestelle.
  2. Vom EINSTIEG (`generate` bzw. der jeweilige Emitter) aus wird die Erreichbarkeit
     ueber den modulinternen Aufrufgraphen berechnet.
  3. Erst dann wird geurteilt.

Zwei Einstiege, weil es zwei Verbraucher von `_ring_pucker.generate` gibt:
     converter_backend._append_ffree_ring_puckers  (FF-frei)
     smiles_converter._emit_ring_puckers_rp        (Legacy-Metallpfad)
Beide rufen dieselbe `generate`.  Was IN `_ring_pucker` sitzt, wirkt darum auf beiden;
was in `assemble_complex` sitzt, nur dort, wo `assemble_complex` ueberhaupt laeuft.

NUR LESEN.  Kein Bau, kein Auge.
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
from collections import defaultdict

BAUM = os.environ.get("DELFIN_SRC", _paper_path("DELFIN_dev"))

SCHALTER = [
    "DELFIN_FFFREE_PUCKER_MC",
    "DELFIN_FFFREE_PUCKER_SPACE",
    "DELFIN_FFFREE_PUCKER_FULL",
    "DELFIN_FFFREE_PUCKER_BUDGET",
    "DELFIN_FFFREE_PUCKER_MMAX",
    "DELFIN_FFFREE_PUCKER_TFD_LOCAL",
    "DELFIN_FFFREE_DEDUP_FOLD_FP",
    "DELFIN_FFFREE_DEDUP_FOLD_FP_MC",
]

DATEIEN = {
    "_ring_pucker": f"{BAUM}/delfin/manta/_ring_pucker.py",
    "assemble_complex": f"{BAUM}/delfin/manta/assemble_complex.py",
    "converter_backend": f"{BAUM}/delfin/manta/converter_backend.py",
    "smiles_converter": f"{BAUM}/delfin/smiles_converter.py",
}


def _funktionsbereiche(baum):
    """[(name, startzeile, endzeile, ist_verschachtelt)] fuer alle def/async def."""
    aus = []

    class _V(ast.NodeVisitor):
        def __init__(self):
            self.stapel = []

        def _besuche(self, node):
            name = ".".join([s for s in self.stapel] + [node.name])
            aus.append((name, node.lineno, getattr(node, "end_lineno", node.lineno),
                        bool(self.stapel)))
            self.stapel.append(node.name)
            self.generic_visit(node)
            self.stapel.pop()

        visit_FunctionDef = _besuche
        visit_AsyncFunctionDef = _besuche

    _V().visit(baum)
    return aus


def _huelle(bereiche, zeile):
    """INNERSTE Funktion, die diese Zeile enthaelt ('' = Modulebene)."""
    treffer = [b for b in bereiche if b[1] <= zeile <= b[2]]
    if not treffer:
        return ""
    return sorted(treffer, key=lambda b: b[2] - b[1])[0][0]


def _aufrufgraph(baum, bereiche):
    """{funktion: {gerufene namen}} -- nur einfache Namen und attr.namen."""
    g = defaultdict(set)
    for node in ast.walk(baum):
        if not isinstance(node, ast.Call):
            continue
        f = node.func
        if isinstance(f, ast.Name):
            ziel = f.id
        elif isinstance(f, ast.Attribute):
            ziel = f.attr
        else:
            continue
        g[_huelle(bereiche, node.lineno)].add(ziel)
    return g


def _erreichbar(graph, start):
    """Alle von `start` aus erreichbaren Funktionsnamen (Kurznamen)."""
    gesehen, rand = set(), [start]
    while rand:
        f = rand.pop()
        if f in gesehen:
            continue
        gesehen.add(f)
        for ziel in graph.get(f, ()):
            if ziel not in gesehen:
                rand.append(ziel)
        # verschachtelte Funktionen: "aussen.innen" -> ueber den Kurznamen anschliessen
        for k in list(graph):
            if k.split(".")[0] == f and k != f and k not in gesehen:
                rand.append(k)
    return gesehen


def main() -> int:
    print(f"BAUM: {BAUM}\n")
    quellen, baeume, bereiche, graphen = {}, {}, {}, {}
    for kurz, pfad in DATEIEN.items():
        quellen[kurz] = open(pfad).read()
        baeume[kurz] = ast.parse(quellen[kurz])
        bereiche[kurz] = _funktionsbereiche(baeume[kurz])
        graphen[kurz] = _aufrufgraph(baeume[kurz], bereiche[kurz])

    rp_erreichbar = _erreichbar(graphen["_ring_pucker"], "generate")
    print(f"_ring_pucker: von generate() aus erreichbare Funktionen: "
          f"{len([f for f in rp_erreichbar if f])}")

    # Der Legacy-Emitter ruft ausschliesslich _rpuck.generate -- belegen, nicht annehmen.
    lz = [b for b in bereiche["smiles_converter"] if b[0] == "_emit_ring_puckers_rp"]
    if lz:
        name, a, e, _ = lz[0]
        rumpf = quellen["smiles_converter"].splitlines()[a - 1:e]
        externe = sorted({ln.split("_rpuck.")[1].split("(")[0]
                          for ln in rumpf if "_rpuck." in ln})
        _txt = "\n".join(rumpf)
        print(f"smiles_converter._emit_ring_puckers_rp (Z.{a}-{e}) ruft aus _ring_pucker: "
              f"{externe or 'NICHTS'}")
        print("   ruft assemble_complex? "
              + ("JA" if "assemble_complex" in _txt else "NEIN"))
    fz = [b for b in bereiche["converter_backend"] if b[0] == "_append_ffree_ring_puckers"]
    if fz:
        name, a, e, _ = fz[0]
        rumpf = quellen["converter_backend"].splitlines()[a - 1:e]
        externe = sorted({ln.split("_rpuck.")[1].split("(")[0]
                          for ln in rumpf if "_rpuck." in ln})
        _txt2 = "\n".join(rumpf)
        print(f"converter_backend._append_ffree_ring_puckers (Z.{a}-{e}) ruft aus "
              f"_ring_pucker: {externe or 'NICHTS'}")
        print("   benutzt assemble_complex? "
              + ("JA" if ("assemble_complex" in _txt2 or "_AC." in _txt2) else "NEIN"))
    print()

    kopf = f"{'SCHALTER':<34}{'Modul':<18}{'Lesestellen':>12}{'produktiv':>11}  Urteil"
    print(kopf)
    print("-" * len(kopf))
    for s in SCHALTER:
        for kurz in ("_ring_pucker", "assemble_complex", "converter_backend",
                     "smiles_converter"):
            zeilen = [i + 1 for i, ln in enumerate(quellen[kurz].splitlines())
                      if s in ln and "os.environ" in ln.replace("_os.", "os.")]
            if not zeilen:
                continue
            huellen = [(z, _huelle(bereiche[kurz], z)) for z in zeilen]
            if kurz == "_ring_pucker":
                prod = [(z, h) for z, h in huellen
                        if h and h.split(".")[0] in rp_erreichbar]
                urteil = ("BEIDE Pfade (in generate-Kette)" if prod
                          else "nur Selbsttest -- generate erreicht es NICHT")
            else:
                prod = [(z, h) for z, h in huellen if h]
                urteil = ("NUR FF-frei (Modul liegt nicht im Legacy-Falter)"
                          if kurz == "assemble_complex" else "pruefen")
            print(f"{s:<34}{kurz:<18}{len(zeilen):>12}{len(prod):>11}  {urteil}")
            for z, h in huellen:
                mark = "*" if (z, h) in prod else " "
                print(f"{'':<34}{'':<18}  {mark} Z.{z:<6} in {h or '<modulebene>'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
