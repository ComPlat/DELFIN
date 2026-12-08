#!/usr/bin/env python3
"""chunk_merge.py -- Nachtrag 6, Abbruch zum Stichtag (23.11.2026): baut rows_<LABEL>.json aus den FERTIGEN
Augen-Chunks eines loop.py --revalidate, genau so, wie harness/loop.py (Abschnitt "merge rows", ~Z. 1993) sie
am Ende selbst zusammenfuehrt.  Gebraucht, wenn ein Lauf vor seinem Ende angehalten wird.

    chunk_merge.py LABEL OUT [--since ISO|EPOCH] [--max-chunk N]

  LABEL      Zeilen-Label, die Chunkdateien heissen results/rows_rows_<LABEL>__chunk<i>.json und (geteilte
             Wiederholung eines toten Chunks) results/rows_rows_<LABEL>__chunk<i>_r<j>.json
  OUT        Zieldatei (wird nicht ueberschrieben, wenn sie existiert)
  --since    nur Dateien mit mtime > since (loop.py zaehlt einen Chunk nur, wenn seine Datei in DIESEM Lauf
             geschrieben wurde: mtime > mtime vor dem Lauf).  Ohne --since zaehlt jede vorhandene Datei.
  --max-chunk  nur Chunk-Indizes < N (loop.py kennt nur seine n Chunks; aeltere Laeufe mit mehr Chunks
             koennen hoehere Indizes hinterlassen haben)

Regeln wie in loop.py:
  * Reihenfolge: Hauptchunks nach Index, danach die Wiederholungsteile nach (Chunk, Teil);
  * eine Datei, die sich nicht lesen laesst, wird uebergangen (loop.py: try/except pass);
  * eine leere Datei "[]" ist ein fertiger Chunk ohne Zeilen und traegt nichts bei (loop.py liest sie genauso);
  * ein toter Chunk hat KEINE frische Datei: seine Systeme fehlen einfach (keine Platzhalterzeile);
  * Doppelte: erste Zeile je (refcode oder rid) gewinnt; danach stabil nach refcode sortiert;
  * json.dump mit Standardtrennern (byte-gleich zu loop.py).
"""
import json
import re
import sys
from datetime import datetime
from pathlib import Path

R = Path.home() / "agent_workspace/MANTA2/results"


def _since(s):
    try:
        return float(s)
    except ValueError:
        return datetime.fromisoformat(s).timestamp()


def main(argv):
    args = argv[1:]
    since, maxc = None, None
    if "--since" in args:
        k = args.index("--since"); since = _since(args[k + 1]); del args[k:k + 2]
    if "--max-chunk" in args:
        k = args.index("--max-chunk"); maxc = int(args[k + 1]); del args[k:k + 2]
    if len(args) != 2:
        print(__doc__); return 2
    label, out = args[0], Path(args[1])
    if out.exists():
        print(f"FATAL: {out} existiert schon"); return 2
    pat = re.compile(r"^rows_rows_" + re.escape(label) + r"__chunk(\d+)(?:_r(\d+))?\.json$")
    main_files, retry_files = [], []
    for p in R.glob(f"rows_rows_{label}__chunk*.json"):
        m = pat.match(p.name)
        if not m:
            continue
        i = int(m.group(1))
        if maxc is not None and i >= maxc:
            continue
        if since is not None and not p.stat().st_mtime > since:
            continue
        if m.group(2) is None:
            main_files.append((i, p))
        else:
            retry_files.append((i, int(m.group(2)), p))
    main_files.sort()
    retry_files.sort()
    merged, n_empty, n_bad = [], 0, 0
    for p in [p for _, p in main_files] + [p for _, _, p in retry_files]:
        try:
            rows = json.load(open(p))
        except Exception:
            n_bad += 1
            continue
        if not rows:
            n_empty += 1
        merged += rows
    seen, uniq = set(), []
    for row in merged:
        rc = row.get("refcode") or row.get("rid")
        if rc in seen:
            continue
        seen.add(rc); uniq.append(row)
    n_dup = len(merged) - len(uniq)
    uniq.sort(key=lambda x: x.get("refcode", ""))
    json.dump(uniq, open(out, "w"))
    print(f"{label}: {len(main_files)} Chunkdateien + {len(retry_files)} Wiederholungsteile "
          f"({n_empty} leer, {n_bad} unlesbar, {n_dup} doppelt verworfen) -> {len(uniq)} Zeilen in {out.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
