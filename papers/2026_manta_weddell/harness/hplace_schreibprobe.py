#!/usr/bin/env python
"""Ist die H-Reparatur auf der SCHREIBSEITE defekt?  (06.09.2026, #358 Folge)
Nimmt das erste bewegte OFF-Frame eines Systems, vergleicht Eingabe und Ausgabe von repair_xyz
als TEXT: Zeilenzahl, Kopfzeilen, Symbole je Zeile, maximale Schweratom-Verschiebung.
Gebrauch: DELFIN_SRC=<baum> python harness/hplace_schreibprobe.py <archiv> RC
"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import os, sys
from pathlib import Path
sys.path.insert(0, os.environ.get("DELFIN_SRC", _paper_path("DELFIN_slowfix")))
os.environ["DELFIN_FFFREE_H_PLACEMENT"] = "1"
from delfin.manta._h_placement import repair_xyz  # noqa: E402
RES = Path(__file__).resolve().parent.parent / "results"


def frames(path):
    lines = path.read_text().splitlines(); i = 0
    while i < len(lines):
        try: n = int(lines[i].strip())
        except ValueError: i += 1; continue
        yield "\n".join(lines[i:i + n + 2]) + "\n"; i += n + 2


def atoms(txt):
    out = []
    for ln in txt.splitlines():
        p = ln.split()
        if len(p) >= 4:
            try: out.append((p[0], float(p[1]), float(p[2]), float(p[3])))
            except ValueError: pass
    return out


arch, rc = sys.argv[1], sys.argv[2]
for k, fr in enumerate(frames(RES / f"archive_{arch}" / f"{rc}.xyz")):
    st = {}; out = repair_xyz(fr, stats=st)
    if out == fr: continue
    a, b = atoms(fr), atoms(out)
    li, lo = fr.splitlines(), out.splitlines()
    print(f"frame {k}: stats={st}")
    print(f"  Zeilen {len(li)} -> {len(lo)} | Kopf vorher: {li[0]!r} / {li[1][:60]!r} | nachher: {lo[0]!r} / {lo[1][:60]!r}")
    print(f"  Atome {len(a)} -> {len(b)} | Symbole gleich: {[x[0] for x in a] == [x[0] for x in b]} | Symbolwechsel: {[(x[0], y[0]) for x, y in zip(a, b) if x[0] != y[0]][:6]}")
    heavy = [max(abs(x[i] - y[i]) for i in (1, 2, 3)) for x, y in zip(a, b) if x[0] != 'H']
    hs = sorted([max(abs(x[i] - y[i]) for i in (1, 2, 3)) for x, y in zip(a, b) if x[0] == 'H'], reverse=True)[:5]
    print(f"  max Schweratom-Verschiebung {max(heavy) if heavy else 0:.6f} A | groesste H-Verschiebungen {[round(v, 3) for v in hs]}")
    print("  erste 3 Atomzeilen nachher:"); print("   " + "\n   ".join(lo[2:5]))
    break
