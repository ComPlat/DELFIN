"""``delfin weddell pick``: the frames of an ensemble that satisfy every condition.

The frame query (delfin/weddell/pick.py) as a product command: read an xyz
ensemble, keep the frames whose record satisfies every condition of
``--where``, in fine order (best first) or input order.

    delfin weddell pick ENSEMBLE.xyz [--smiles S] --where "CN=6; ML(N)<2.10; clean"
        [--where "..."] [--sort fine|input] [--top N] [--config NAME] [--no-judge]
        [--json] [--out PICKED.xyz]

Conditions, fields and rules: the module text of delfin/weddell/pick.py.
Exit codes: 0 at least one frame picked; 1 no frame satisfies the conditions
(the condition that excluded every frame is named on stdout, and no "next
best" frame is printed); 2 a usage error, an unknown field or a malformed
term (the term is named).  ``--out`` writes the picked frames in pick order
with their original comment lines; ``--json`` prints
``{picked, records, rejected, conditions, note}``.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import List, Optional

from delfin.common.control_chars import strip_terminal_controls as strip_control

#: Bytes a single line of an xyz ensemble may hold before it is refused.  The
#: file is read whole first (path.read_text), so this is NOT a memory bound --
#: it is a format guard: a line longer than this is malformed xyz, and the
#: line-based reader of bench/fine_order.frames_of_xyz is refused before it
#: runs rather than fed a runaway line.
MAX_LINE_BYTES = 1 << 20


def pick_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="delfin weddell pick",
        description="Pick the frames of an xyz ensemble that satisfy every condition "
                    "(conditions: CN, M, shape, donors, n(E), ML(E), hapto, clean/hard, "
                    "n_hard, nat, F, F_met, F_lig, Z, max_s; see delfin/weddell/pick.py).")
    p.add_argument("xyz", help="an xyz file of one or more frames")
    p.add_argument("--where", action="append", default=[],
                   help='conditions, all must hold, e.g. "CN=6; ML(N)<2.10; clean" (repeatable)')
    p.add_argument("--smiles", default="", help="the SMILES of the structure (recommended)")
    p.add_argument("--sort", default="fine", choices=("fine", "input"),
                   help="pick order: fine (best first, default) or input")
    p.add_argument("--top", type=int, help="keep only the best N picked frames")
    p.add_argument("--config", default="best", help="judge configuration for clean / hard / n_hard")
    p.add_argument("--no-judge", action="store_true", help="never start the judge")
    p.add_argument("--json", action="store_true",
                   help="print {picked, records, rejected, conditions, note} as JSON")
    p.add_argument("--out", metavar="PICKED.xyz", help="write the picked frames in pick order, "
                                                       "with their original comment lines")
    return p


def _read_frames(path: Path):
    """(symbols, coords, comment) per frame; ValueError with the line named when unreadable."""
    from delfin.weddell.bench import fine_order as _fine

    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        raise ValueError(f"cannot read {path}: {exc}") from None
    for k, line in enumerate(text.splitlines(), start=1):
        if len(line.encode("utf-8", errors="replace")) > MAX_LINE_BYTES:
            raise ValueError(f"{path} line {k} is longer than {MAX_LINE_BYTES} bytes")
    out = []
    for comment, syms, pts in _fine.frames_of_xyz(text):
        out.append((list(syms), pts, comment))
    return out


def _write_frames(path: Path, frames, comments, picked) -> None:
    """The picked frames in pick order, each comment line stripped of control
    characters (an input comment is reader data, and the file is displayed in
    terminals -- a live OSC 52 payload must not survive the round trip)."""
    lines = []
    for k in picked:
        syms, pts = frames[k]
        lines.append(str(len(syms)))
        lines.append(strip_control(comments[k]))
        for s, p in zip(syms, pts):
            lines.append(f"{s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main(argv: Optional[List[str]] = None) -> int:
    from delfin.weddell.pick import format_record, pick

    args = pick_parser().parse_args(argv)
    if args.top is not None and args.top < 1:
        print(f"--top must be at least 1, got {args.top}", file=sys.stderr)
        return 2
    path = Path(args.xyz).expanduser()
    if not path.is_file():
        print(f"no such file: {args.xyz}", file=sys.stderr)
        return 2
    try:
        frames = _read_frames(path)
    except ValueError as exc:                      # a usage error: the reason is named in the text
        print(f"# {exc}", file=sys.stderr)
        return 2
    if not frames:
        print(f"# no frames read from {args.xyz}", file=sys.stderr)
        return 2
    try:
        got = pick([(s, p) for s, p, _c in frames], args.where, args.smiles.strip() or None,
                    config=args.config, sort=args.sort, top=args.top,
                    judge=False if args.no_judge else None)
    except ValueError as exc:                      # a usage error: the term is named in the text
        print(f"# {exc}", file=sys.stderr)
        return 2

    def _write_out(json_quiet: bool = False) -> Optional[int]:
        """The picked frames to ``--out``, or a usage error naming the path.
        ``json_quiet`` sends the confirmation to stderr, so stdout stays one
        JSON document.  With zero picks nothing is written: the text path writes
        no file then, so ``--out`` must not either (an empty write would be a
        1-byte file that is not valid xyz and would overwrite an existing one)."""
        if not args.out or not got["picked"]:
            return None
        try:
            _write_frames(Path(args.out).expanduser(), [(s, p) for s, p, _c in frames],
                          [c for _s, _p, c in frames], got["picked"])
        except OSError as exc:
            print(f"# cannot write {args.out}: {exc}", file=sys.stderr)
            return 2
        msg = f"# wrote {len(got['picked'])} frame(s) to {args.out}"
        print(msg, file=sys.stderr if json_quiet else sys.stdout)
        return 0

    if args.json:
        if _write_out(json_quiet=True) == 2:
            return 2                      # the write failed; no JSON is printed
        print(json.dumps({"picked": got["picked"], "records": got["records"],
                          "rejected": {str(k): v for k, v in got["rejected"].items()},
                          "conditions": got["conditions"], "note": got["note"]},
                         default=str))
        return 1 if got["note"] else 0
    if got["note"]:
        print(f"# 0 of {len(frames)} frames picked: {got['note']}")
        return 1
    print(f"# {len(got['picked'])} of {len(frames)} frames; "
          + "; ".join(f"{strip_control(c['text'])}: {c['n_pass']}" for c in got["conditions"]))
    for k in got["picked"]:
        print(format_record(k, got["records"][k]))
    _rc = _write_out()
    return _rc if _rc is not None else 0


if __name__ == "__main__":
    sys.exit(main())