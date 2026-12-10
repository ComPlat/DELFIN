#!/usr/bin/env python3
"""chunk_merge.py -- addendum 6, abort at the cut-off date (23.11.2026): builds rows_<LABEL>.json from the FINISHED
eye chunks of a loop.py --revalidate, exactly as harness/loop.py (section "merge rows", ~line 1993) merges them
at the end itself.  Needed when a run is stopped before its end.

    chunk_merge.py LABEL OUT [--since ISO|EPOCH] [--max-chunk N]

  LABEL      rows label; the chunk files are called results/rows_rows_<LABEL>__chunk<i>.json and (repeated run
             of a dead chunk) results/rows_rows_<LABEL>__chunk<i>_r<j>.json
  OUT        target file (is not overwritten if it exists)
  --since    only files with mtime > since (loop.py counts a chunk only when its file was written in THIS run:
             mtime > mtime before the run).  Without --since every existing file counts.
  --max-chunk  only chunk indices < N (loop.py knows only its n chunks; older runs with more chunks
             may have left higher indices)

Rules as in loop.py:
  * order: main chunks by index, afterwards the retry parts by (chunk, part);
  * a file that cannot be read is skipped (loop.py: try/except pass);
  * an empty file "[]" is a finished chunk without rows and contributes nothing (loop.py reads them the same way);
  * a dead chunk has NO fresh file: its systems are simply missing (no placeholder row);
  * duplicates: the first row per (refcode or rid) wins; afterwards sorted stable by refcode;
  * json.dump with default separators (byte-identical to loop.py).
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
        print(f"FATAL: {out} already exists"); return 2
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
    print(f"{label}: {len(main_files)} chunk files + {len(retry_files)} retry parts "
          f"({n_empty} empty, {n_bad} unreadable, {n_dup} duplicates dropped) -> {len(uniq)} rows in {out.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
