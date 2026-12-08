#!/usr/bin/env python
"""Wirk-Reichweite des Spiegler-Qualitaetstors -- gemessen auf ECHTEN Frames.

WOZU (01.09.2026).  `DELFIN_MIRROR_QUALITY_GATE` haengt einen Spiegel nur an, wenn
die VORLAGE keine Kollision traegt (`_rg_score()[0] == 0`).  Das Kriterium war im
Selbsttest NICHT kalibrierbar: eine handgebaute Vorlage, die zugleich CHIRAL und
KOLLIDIEREND ist, ist nicht gelungen, und der erste Entwurf (`any(v > 0)`) war
nachweislich falsch -- die "heile" Probe scorte (0,4), die "kaputte" (0,2).

⇒ Ohne diese Messung darf `mirrq6k` NICHT eingereiht werden (Regel seit 24.08.:
keine Zeile ohne gemessene Wirk-Reichweite aus einem VORHANDENEN Archiv).

GEMESSEN, Frame fuer Frame:
    Vorlagen     Frames ohne `_mirror`-Etikett -- nur die werden gespiegelt
    clash        davon `_rg_score()[0] > 0`    -> das Tor STREICHT sie
    unlesbar     `_rg_score` gibt (-1, ...)    -> das Tor LAESST DURCH
    spiegelbar   `mirror_frame` != None (nicht achiral)
    dav.clash    DIE ZAHL, DIE ZAEHLT -- nur hier wirkt das Tor ueberhaupt

⚠ ECHTE FUNKTIONEN, KEIN NACHBAU: `_rg_score` und `mirror_frame` importiert.
⚠ KANONISCHER PARSER: `parse_multiframe_xyz`.  Es gab schon zwei eigene Zerleger
  im Baum (`ring_spin_declash.py`, `declash_postpass.py`) -- ein dritter waere die
  Dopplung, die der Hook am 31.07. verboten hat.

    python mirror_qualitaet_reichweite.py <archiv> [--max N] [--refs A,B,C]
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

import os, sys
from pathlib import Path

_M2 = Path(__file__).resolve().parent.parent
_DEV = _paper_path("DELFIN_dev")
sys.path.insert(0, _DEV)
sys.path.insert(0, str(_M2 / "weddell" / "detectors"))

from delfin.manta import _refine_gate as RG          # noqa: E402
from delfin.manta import _mirror_enum as ME          # noqa: E402
import find_inter_ligand_clash as F                  # noqa: E402

for _m, _n in ((RG, "_refine_gate"), (ME, "_mirror_enum")):
    if not os.path.abspath(_m.__file__).startswith(_DEV + os.sep):
        raise SystemExit(f"ABBRUCH: {_n} kam aus {_m.__file__}, erwartet {_DEV}")


def _als_xyz(hdr, atoms) -> str:
    z = [str(len(atoms)), str(hdr)]
    z += [f"{s} {x:.6f} {y:.6f} {w:.6f}" for (s, x, y, w) in atoms]
    return "\n".join(z) + "\n"


def _zaehle(fp: Path):
    nv = nc = nu = nsp = nspc = 0
    for hdr, atoms in F.parse_multiframe_xyz(fp):
        if str(hdr).rstrip().endswith("_mirror"):
            continue
        nv += 1
        xyz = _als_xyz(hdr, atoms)
        try:
            sc = RG._rg_score(xyz)
        except Exception:
            sc = None
        lesbar = bool(sc is not None and len(sc) >= 1 and sc[0] >= 0)
        kaputt = bool(lesbar and sc[0] > 0)
        if not lesbar:
            nu += 1
        elif kaputt:
            nc += 1
        try:
            sp = ME.mirror_frame(xyz) is not None
        except Exception:
            sp = False
        if sp:
            nsp += 1
            if kaputt:
                nspc += 1
    return nv, nc, nu, nsp, nspc


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__); return 2
    arch = Path(sys.argv[1])
    if not arch.is_dir():
        print(f"ABBRUCH: {arch} ist kein Verzeichnis"); return 2
    mx, refs = 0, None
    for i, a in enumerate(sys.argv):
        if a == "--max" and i + 1 < len(sys.argv):
            mx = int(sys.argv[i + 1])
        if a == "--refs" and i + 1 < len(sys.argv):
            refs = [r.strip() for r in sys.argv[i + 1].split(",") if r.strip()]
    files = sorted(arch.glob("*.xyz"))
    if refs:
        keep = set(refs)
        fehlt = keep - {f.stem for f in files}
        files = [f for f in files if f.stem in keep]
        if fehlt:
            print(f"WARNUNG nicht im Archiv: {sorted(fehlt)}")
    if mx:
        files = files[:mx]
    if not files:
        print("ABBRUCH: keine Dateien"); return 2

    tv = tc = tu = tsp = tspc = 0
    einzeln = bool(refs) or len(files) <= 20
    if einzeln:
        print(f"{'SYSTEM':<12} {'Vorlagen':>9} {'clash':>7} {'unlesbar':>9} {'spiegelbar':>11} {'dav.clash':>10}")
    for f in files:
        nv, nc, nu, nsp, nspc = _zaehle(f)
        tv += nv; tc += nc; tu += nu; tsp += nsp; tspc += nspc
        if einzeln:
            print(f"{f.stem:<12} {nv:>9} {nc:>7} {nu:>9} {nsp:>11} {nspc:>10}")
    if einzeln:
        print("-" * 62)
    print(f"{'SUMME':<12} {tv:>9} {tc:>7} {tu:>9} {tsp:>11} {tspc:>10}")
    if tv:
        print(f"\nVorlagen mit Kollision  : {tc}/{tv} = {100.0*tc/tv:.1f} %")
        print(f"unlesbar (durchgelassen): {tu}/{tv} = {100.0*tu/tv:.1f} %")
    if tsp:
        print(f"WIRK-REICHWEITE: von {tsp} spiegelbaren Vorlagen tragen {tspc} eine "
              f"Kollision = {100.0*tspc/tsp:.1f} %")
    else:
        print("\nWARNUNG KEIN Frame war spiegelbar -- das Tor haette hier nichts zu tun. "
              "Diese Messung sagt dann NICHTS ueber seine Reichweite.")
    print(f"\n(Archiv: {arch.name}, {len(files)} Systeme)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
