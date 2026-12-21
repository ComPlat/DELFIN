"""``delfin weddell judge``: every frame of an ensemble, judged in parallel.

``delfin weddell full`` reads frame 0 of a file. This judges every frame of
it the way the dashboard's SORT FRAMES does -- through the same wrapper,
:func:`delfin.common.weddell_judge.judge_xyz`, with the same record -- in a
few worker children side by side (at most two, under nice, on a cluster
login node), a repeated geometry judged once, and the isomer count of the
ensemble when a SMILES is given. A compact progress line goes to stderr;
the result goes to stdout, as a table or (``--json``) the record.

    delfin weddell judge ensemble.xyz --smiles "SMILES" [--workers N]
        [--first N] [--json] [--cache-dir DIR] [--config best|default|...]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import threading
import time
from pathlib import Path
from typing import List, Optional

from delfin.common import weddell_judge as _wj

#: The setting that names a folder for the cache on disk (as ``--cache-dir``).
CACHE_DIR_ENV = "DELFIN_WEDDELL_CACHE_DIR"


def judge_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="delfin weddell judge",
        description="Judge every frame of an xyz ensemble with WEDDELL, in parallel.")
    p.add_argument("xyz", help="an xyz file of one or more frames")
    p.add_argument("--smiles", default="", help="the SMILES of the structure (recommended)")
    p.add_argument("--config", default="best", choices=list(_wj.CONFIGS),
                   help="the judge configuration (default: the best DELFIN ships)")
    p.add_argument("--workers", type=int, default=None,
                   help=f"worker children (default: {_wj.WORKERS_ENV} or min(16, cores/4); "
                        f"at most {_wj.LOGIN_NODE_WORKERS} on a login node)")
    p.add_argument("--first", type=int, default=None, metavar="N",
                   help="judge only the first N frames")
    p.add_argument("--json", action="store_true", help="print the whole record as JSON")
    p.add_argument("--cache-dir", default=None,
                   help=f"keep readings in this folder and reuse them (or {CACHE_DIR_ENV}); "
                        "a local disk such as $TMPDIR or ~/.cache, not Lustre or NFS")
    return p


def _first_frames(text: str, n: Optional[int]) -> str:
    frames = _wj.xyz_frames(text)
    if n is not None:
        frames = frames[:max(1, int(n))]
    return "".join(f"{len(rows)}\n{comment}\n" + "\n".join(rows) + "\n"
                   for comment, rows in frames)


class _ProgressLine:
    """``WEDDELL judging 2128 frames: 412/2128 (4 workers)`` on stderr, at most twice a second."""

    def __init__(self, workers: int, stream=None):
        self.workers, self.stream = workers, stream or sys.stderr
        self.last = 0.0
        self.tty = bool(getattr(self.stream, "isatty", lambda: False)())

    def __call__(self, done: int, total: int) -> None:
        now = time.monotonic()
        if done < total and now - self.last < 0.5:
            return
        self.last = now
        line = (f"WEDDELL judging {total} frames: {done}/{total} "
                f"({self.workers} worker{'s' if self.workers != 1 else ''})")
        if self.tty:
            self.stream.write("\r" + line + ("\n" if done >= total else ""))
        else:
            self.stream.write(line + "\n")
        self.stream.flush()


def _judged_frames_table(record: dict) -> str:
    full = record.get("full") or {}
    lines = []
    if full.get("error"):
        lines.append(f"judge error: {full['error']}")
    for frame in full.get("frames") or []:
        if frame.get("error"):
            verdict = f"not judged: {frame['error']}"
        else:
            verdict = (f"hard {int(frame.get('n_hard') or 0)}  "
                       f"findings {int(frame.get('n_findings') or 0)}  "
                       f"gate {frame.get('gate_score')}")
        lines.append(f"{int(frame['index']) + 1:6d}  {str(frame.get('label') or '')[:40]:40s}  "
                     f"{verdict}")
    coverage = record.get("coverage") or {}
    iso = ((coverage.get("coverage") or {}).get("isomers") or {})
    if coverage.get("error"):
        lines.append(f"isomer count: {coverage['error']}")
    elif iso and iso.get("dedup_method") in ("kabsch_fallback", "none"):
        lines.append(f"isomers: {iso.get('n_built_distinct')} different structures built, "
                     "counted by geometry without barcodes (an upper bound: conformers of "
                     f"one isomer may count as several); {iso.get('n_theory')} counted by "
                     "the enumeration")
    elif iso:
        lines.append(f"isomers: {iso.get('n_built_distinct')} distinct built, "
                     f"{iso.get('n_theory')} counted by the enumeration (a mirror-image pair "
                     f"once), verdict {iso.get('verdict')}")
    for note in (full.get("notes") or []) + (coverage.get("notes") or []):
        lines.append(f"note: {note}")
    return "\n".join(lines)


class _Terminated(KeyboardInterrupt):
    """SIGTERM, raised where Ctrl-C would be: the same way out, exit 143."""


def _stop_on_sigterm() -> None:
    """``kill`` (SIGTERM, as a batch system sends at its time limit) ends the
    run like Ctrl-C: the judge children run in sessions of their own and are
    stopped on the way out instead of judging on, unseen."""
    import signal

    def _raise(signum, _frame):
        raise _Terminated(f"signal {signum}")

    if threading.current_thread() is threading.main_thread():
        signal.signal(signal.SIGTERM, _raise)


def main(argv: Optional[List[str]] = None) -> int:
    args = judge_parser().parse_args(argv)
    path = Path(args.xyz).expanduser()
    if not path.is_file():
        print(f"no such file: {args.xyz}", file=sys.stderr)
        return 2
    text = _first_frames(path.read_text(encoding="utf-8", errors="replace"), args.first)
    n_frames = len(_wj.xyz_frames(text))
    policy = _wj.worker_policy(n_frames, requested=args.workers)
    if policy["login_node"] and n_frames > 500:
        print(f"This is a shared login node, so WEDDELL judges these {n_frames} frames with "
              f"at most {_wj.LOGIN_NODE_WORKERS} workers under nice and it takes a while: "
              "an ensemble this large is better judged in a job (sbatch), or with --first N.",
              file=sys.stderr)
    cache_dir = args.cache_dir or os.environ.get(CACHE_DIR_ENV)
    cache = (_wj.JudgeCache(path=Path(cache_dir).expanduser() / "weddell_readings.sqlite")
             if cache_dir else None)
    if cache is not None and cache.warning:
        print(f"note: {cache.warning}", file=sys.stderr)
    stop = threading.Event()
    smiles = args.smiles.strip() or None
    progress = _ProgressLine(policy["workers"])

    def _workers_started(n: int) -> None:
        progress.workers = max(1, int(n or 0))

    previous = None
    try:
        import signal
        previous = signal.getsignal(signal.SIGTERM)
        _stop_on_sigterm()
        full = _wj.judge_xyz(text, smiles, mode="full", config=args.config, frames="all",
                             workers=policy["workers"], progress=progress,
                             cancel=stop, cache=cache, on_workers=_workers_started)
        coverage = None
        if smiles and n_frames > 1:
            coverage = _wj.judge_xyz(text, smiles, mode="coverage", config=args.config,
                                     cancel=stop, cache=cache)
    except KeyboardInterrupt as exc:
        stop.set()
        print("\nWEDDELL stopped.", file=sys.stderr)
        return 143 if isinstance(exc, _Terminated) else 130
    finally:
        if previous is not None and threading.current_thread() is threading.main_thread():
            signal.signal(signal.SIGTERM, previous)
        if cache is not None:
            cache.close_disk()
    record = {"file": str(path), "smiles": smiles, "full": full, "coverage": coverage}
    if args.json:
        print(json.dumps(record, indent=1, default=str))
    else:
        print(_judged_frames_table(record))
    return 1 if full.get("error") else 0


if __name__ == "__main__":
    sys.exit(main())
