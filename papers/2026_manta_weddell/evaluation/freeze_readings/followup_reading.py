#!/usr/bin/env python3
"""followup_reading.py -- addendum 6 (19.11.2026): reads again the systems without a WEDDELL verdict, same rule for every tool.

  liste    SRC ROWS          prints the refcodes that have a non-empty frame set in the archive but no
                             row in rows_ROWS.json (= without a verdict, e.g. eye chunk above the time limit)
  mach     SRC ROWS DST      creates results/archive_DST, with links to exactly these archive files
  vereine  ROWS NACH ZIEL    writes rows_ZIEL.json = rows_ROWS + rows from rows_NACH for refcodes missing in
                             ROWS; every row of the main reading stays unchanged

SRC, DST are archive labels (results/archive_<label>), ROWS, NACH, ZIEL are rows labels (results/rows_<label>.json).
"""
import json
import sys
from pathlib import Path

R = Path.home() / "agent_workspace/MANTA2/results"


def _zeilen_von(label):
    return json.loads((R / f"rows_{label}.json").read_text())


def _ohne_urteil(src, rows):
    da = {r.get("refcode") for r in _zeilen_von(rows)}
    a = R / f"archive_{src}"
    return sorted(p.stem for p in a.glob("*.xyz") if p.stem not in da and p.stat().st_size > 0)


def main(argv):
    if len(argv) < 2:
        print(__doc__); return 2
    cmd = argv[1]
    if cmd == "liste" and len(argv) == 4:
        for rc in _ohne_urteil(argv[2], argv[3]):
            print(rc)
        return 0
    if cmd == "mach" and len(argv) == 5:
        src, rows, dst = argv[2:5]
        d = R / f"archive_{dst}"
        if d.exists():
            print(f"FATAL: {d} already exists"); return 2
        f = _ohne_urteil(src, rows)
        d.mkdir()
        for rc in f:
            (d / f"{rc}.xyz").symlink_to((R / f"archive_{src}" / f"{rc}.xyz").resolve())
        (d.parent / f"nachlese_{dst}.txt").write_text(
            f"Nachtrag 6: {len(f)} Systeme aus archive_{src} ohne Zeile in rows_{rows}.json\n" + "\n".join(f) + "\n")
        print(f"{len(f)} systems without a verdict -> {d}")
        return 0
    if cmd == "vereine" and len(argv) == 5:
        haupt, nach, ziel = argv[2:5]
        h = _zeilen_von(haupt)
        da = {r.get("refcode") for r in h}
        neu = [r for r in _zeilen_von(nach) if r.get("refcode") not in da]
        z = R / f"rows_{ziel}.json"
        if z.exists():
            print(f"FATAL: {z} already exists"); return 2
        z.write_text(json.dumps(h + neu))
        print(f"{len(h)} main reading + {len(neu)} follow-up -> {z.name}")
        return 0
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
