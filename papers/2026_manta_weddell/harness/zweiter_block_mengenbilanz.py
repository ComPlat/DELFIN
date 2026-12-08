#!/usr/bin/env python3
"""zweiter_block_mengenbilanz.py -- die MENGE der 1243 exakt bilden, ohne einen Bau.

FRAGE (27.08.2026).  2890 der 6000 Systeme werden von `decompose` zerlegt, aber nur 1616
bauen FF-frei.  Die Differenz -- "zerlegbar, trotzdem legacy gebaut" -- ist der zweite
Block.  Dieses Werkzeug bildet die Menge aus zwei BEREITS GEMESSENEN Dateien und schreibt
sie als Liste heraus, damit jede weitere Messung denselben Nenner benutzt.

QUELLEN (beide vom 27.08., beide nur gelesen):
  results/kappe_reichweite_roh_n6000.json   base[refcode] = [klasse, grund, detail]
      klasse == "ok"  <=>  decompose(smiles) hat ein Ergebnis geliefert.
  results/bauer_frames_archive_gkfam6kb_on.json   erst == "FFFREI" | "LEGACY"
      Bauart aus dem ERSTEN Frame, zwei unabhaengige Proben (Etikett + Metall auf Index 0).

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


import json
import os
from collections import Counter

_WS = _paper_path("MANTA2", workspace=True)
KAPPE = os.path.join(_WS, "results/kappe_reichweite_roh_n6000.json")
BAUER = os.path.join(_WS, "results/bauer_frames_archive_gkfam6kb_on.json")
POOL = os.path.join(_WS, "results/pool_6000.txt")
AUS = os.path.join(_WS, "harness/_zweiter_block_listen.txt")


def main() -> int:
    kap = json.load(open(KAPPE))
    base, offen = kap["base"], kap["offen"]
    bau = json.load(open(BAUER))

    pool = {}
    for ln in open(POOL):
        ln = ln.strip()
        if ln and "|" in ln:
            rc, _, smi = ln.partition("|")
            pool[rc] = smi

    N = len(pool)
    zerlegbar = {r for r, v in base.items() if v[0] == "ok"}
    mit_datei = {r for r, v in bau.items() if v.get("n", 0) > 0}
    ffrei = {r for r in mit_datei if bau[r]["erst"] == "FFFREI"}
    legacy = {r for r in mit_datei if bau[r]["erst"] == "LEGACY"}

    print(f"POOL                            : {N}")
    print(f"decompose ok (base)             : {len(zerlegbar)}")
    print(f"Archivdateien mit >=1 Frame     : {len(mit_datei)}")
    print(f"  davon FF-frei gebaut          : {len(ffrei)}")
    print(f"  davon Legacy gebaut           : {len(legacy)}")
    print()
    A = zerlegbar & mit_datei
    B = A & ffrei
    C = A & legacy
    print(f"zerlegbar UND Archivdatei       : {len(A)}   <- NENNER")
    print(f"  davon FF-frei gebaut          : {len(B)}   "
          f"({100.0*len(B)/max(1,len(A)):.2f} %)")
    print(f"  davon LEGACY gebaut           : {len(C)}   "
          f"({100.0*len(C)/max(1,len(A)):.2f} %)   <- DER ZWEITE BLOCK")
    print()
    print(f"FF-frei OHNE decompose-ok       : {len(ffrei - zerlegbar)}  "
          f"(muss 0 sein, sonst misst das Kappen-Instrument falsch)")
    print(f"zerlegbar OHNE Archivdatei      : {len(zerlegbar - mit_datei)}")
    print()

    # Gegenprobe: die zweite, etikettfreie Bauart-Probe (Metall auf Index 0)
    print("=== GEGENPROBE: Frame-Anteile je Bauart-Probe im zweiten Block ===")
    ff_lab = sum(bau[r]["ff_lab"] for r in C)
    ff_m0 = sum(bau[r]["ff_m0"] for r in C)
    nfr = sum(bau[r]["n"] for r in C)
    print(f"  Frames im zweiten Block: {nfr}   ff_lab={ff_lab}  ff_m0={ff_m0}")
    gemischt = sum(1 for r in C if bau[r]["ff_lab"] > 0)
    print(f"  Systeme mit >=1 FF-freiem Etikett trotz Legacy-Erstframe: {gemischt}")
    print()

    # Verteilung der OFFEN-Merkmale (Pfad, cn/geom) im zweiten Block -- kostenlos,
    # weil `offen` je System bereits Pfad und Geometrie traegt.
    print("=== ZWEITER BLOCK nach decompose-Pfad (Nenner = %d) ===" % len(C))
    cp = Counter(offen[r]["pfad"] for r in C if r in offen)
    for k, v in cp.most_common():
        print(f"  {k:<12}{v:>7}  ({100.0*v/max(1,len(C)):.2f} %)")
    print()
    print("=== ZWEITER BLOCK nach cn|geometry (Top 20) ===")
    cg = Counter(offen[r]["cn_geom"] for r in C if r in offen)
    for k, v in cg.most_common(20):
        print(f"  {k:<34}{v:>7}  ({100.0*v/max(1,len(C)):.2f} %)")
    print()
    print("=== ZUM VERGLEICH: FF-FREI gebaut, nach cn|geometry (Top 20, Nenner %d) ==="
          % len(B))
    cgb = Counter(offen[r]["cn_geom"] for r in B if r in offen)
    for k, v in cgb.most_common(20):
        print(f"  {k:<34}{v:>7}  ({100.0*v/max(1,len(B)):.2f} %)")

    with open(AUS, "w") as fh:
        for name, menge in (("ZWEITER_BLOCK_zerlegbar_aber_legacy", C),
                            ("FFFREI_gebaut_zerlegbar", B),
                            ("zerlegbar_ohne_archivdatei", zerlegbar - mit_datei)):
            fh.write(f"# {name}  n={len(menge)}\n")
            fh.writelines(f"{x}\t{pool.get(x,'')}\n" for x in sorted(menge))
    print(f"\nListen -> {AUS}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
