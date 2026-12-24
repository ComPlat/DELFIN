"""Command line of the result-critic bench.

  python -m delfin.agent.critic_bench generate --split dev --out DIR
  python -m delfin.agent.critic_bench generate --split holdout --out DIR
  python -m delfin.agent.critic_bench score --bench DIR [--critic parser]

``generate --split holdout`` draws a random seed, keeps it in ``DIR/seed``
(owner-readable only) and never prints it; a later call with the same
``DIR`` reuses it. Holdout cases whose content equals a dev case are
skipped. ``--critic`` is ``nothing``, ``everything``, ``parser`` or
``module:attribute`` of any critic callable.
"""

from __future__ import annotations

import argparse
import importlib
import json
import os
import secrets
import sys
from pathlib import Path

from delfin.agent.critic_bench import (
    DEV_SIZE, HOLDOUT_SIZE, PUBLIC_SEED, build_cases, load_cases, load_labels,
    write_cases,
)
from delfin.agent.critic_bench.bases import load_bases
from delfin.agent.critic_bench.reference import CRITICS
from delfin.agent.critic_bench.scoring import format_score, score

_REPO = Path(__file__).resolve().parents[3]


def _holdout_seed(out: Path) -> int:
    path = out / "seed"
    if path.is_file():
        return int(path.read_text().strip())
    out.mkdir(parents=True, exist_ok=True)
    seed = secrets.randbits(62)
    path.write_text(f"{seed}\n")
    os.chmod(path, 0o600)
    return seed


def generate(split: str, out: Path, root: Path = _REPO) -> dict:
    bases = load_bases(root)
    dev = build_cases(bases, PUBLIC_SEED, *DEV_SIZE)
    if split == "dev":
        cases = dev
    else:
        seen = frozenset(c.content_hash() for c in dev)
        cases = build_cases(bases, _holdout_seed(out), *HOLDOUT_SIZE, exclude=seen)
    write_cases(cases, out)
    counts: dict = {}
    for c in cases:
        for cls in c.expected:
            counts[cls] = counts.get(cls, 0) + 1
    return {"split": split, "cases": len(cases), "by_label": counts}


def _critic(name: str):
    if name in CRITICS:
        return CRITICS[name]
    module, _, attr = name.partition(":")
    return getattr(importlib.import_module(module), attr)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m delfin.agent.critic_bench")
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("generate")
    g.add_argument("--split", choices=("dev", "holdout"), required=True)
    g.add_argument("--out", type=Path, required=True)
    s = sub.add_parser("score")
    s.add_argument("--bench", type=Path, required=True)
    s.add_argument("--critic", default="parser")
    s.add_argument("--json", action="store_true")
    args = ap.parse_args(argv)
    if args.cmd == "generate":
        print(json.dumps(generate(args.split, args.out), sort_keys=True))
        return 0
    result = score(_critic(args.critic), load_cases(args.bench), load_labels(args.bench))
    print(json.dumps(result.to_dict(), sort_keys=True) if args.json
          else format_score(args.critic, result))
    return 0


if __name__ == "__main__":
    sys.exit(main())
