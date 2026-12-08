#!/usr/bin/env python3
"""nachlese.py -- Nachtrag 6 (19.11.2026): Systeme ohne WEDDELL-Urteil nachlesen, gleiche Regel fuer jedes Werkzeug.

  liste    SRC ROWS          druckt die Refcodes, die im Archiv einen nicht-leeren Frame-Satz haben, aber keine
                             Zeile in rows_ROWS.json (= ohne Urteil, z. B. Augen-Chunk ueber dem Zeitlimit)
  mach     SRC ROWS DST      legt results/archive_DST an, mit Verweisen auf genau diese Archivdateien
  vereine  ROWS NACH ZIEL    schreibt rows_ZIEL.json = rows_ROWS + Zeilen aus rows_NACH fuer Refcodes, die in
                             ROWS fehlen; jede Zeile der Hauptlesung bleibt unveraendert

SRC, DST sind Archiv-Labels (results/archive_<label>), ROWS, NACH, ZIEL sind Zeilen-Labels (results/rows_<label>.json).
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
            print(f"FATAL: {d} existiert schon"); return 2
        f = _ohne_urteil(src, rows)
        d.mkdir()
        for rc in f:
            (d / f"{rc}.xyz").symlink_to((R / f"archive_{src}" / f"{rc}.xyz").resolve())
        (d.parent / f"nachlese_{dst}.txt").write_text(
            f"Nachtrag 6: {len(f)} Systeme aus archive_{src} ohne Zeile in rows_{rows}.json\n" + "\n".join(f) + "\n")
        print(f"{len(f)} Systeme ohne Urteil -> {d}")
        return 0
    if cmd == "vereine" and len(argv) == 5:
        haupt, nach, ziel = argv[2:5]
        h = _zeilen_von(haupt)
        da = {r.get("refcode") for r in h}
        neu = [r for r in _zeilen_von(nach) if r.get("refcode") not in da]
        z = R / f"rows_{ziel}.json"
        if z.exists():
            print(f"FATAL: {z} existiert schon"); return 2
        z.write_text(json.dumps(h + neu))
        print(f"{len(h)} Hauptlesung + {len(neu)} Nachlese -> {z.name}")
        return 0
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
