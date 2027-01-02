"""``python -m delfin.agent.bench_compare``: mine, verify, run, report.

::

    mine    --repo R --store S [--since D] [--limit N]     candidates.jsonl
    verify  --repo R --store S [--python P] [--want N]     manifest.jsonl
    freeze  --repo R --store S                             manifest-frozen.jsonl
    run     --repo R --store S --arms A --manifest M [--tasks ids | --pick N]
            [--arm delfin --arm ref-a ...] [--repeats K] [--parallel J]
            [--ampel FILE] --out runs.jsonl
    run     ... --oracle        the fix passes, the parent fails, per task
    report  --runs runs.jsonl

The store S is a directory of the operator's outside the repository: it
holds the hidden files, the snapshots, the run directories and the
manifest. Nothing here writes into the repository.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def _mine(a) -> int:
    from . import tasks
    rows = tasks.candidates(a.repo, a.ref, since=a.since, limit=a.limit)
    a.store.mkdir(parents=True, exist_ok=True)
    out = a.store / "candidates.jsonl"
    out.write_text("".join(json.dumps(r) + "\n" for r in rows))
    print(f"{len(rows)} candidates -> {out}")
    return 0


def _verify(a) -> int:
    from . import tasks
    cands = tasks.load_manifest(a.store / "candidates.jsonl")
    out = a.store / "manifest.jsonl"
    done = {r["id"] for r in tasks.load_manifest(out)} if out.is_file() else set()
    tried_file = a.store / "tried.json"
    tried = set(json.loads(tried_file.read_text())) if tried_file.is_file() else set()
    pack = Path(a.repo) / "delfin" / "agent" / "pack"
    # Spread over the difficulties from the start, so a partial set is balanced.
    for c in cands:
        c["difficulty"] = tasks.difficulty(c["source_lines"])
    for c in tasks.select(cands, len(cands)):
        if len(done) >= a.want:
            break
        tid = tasks.task_id(c)
        if tid in done or tid in tried:
            continue
        _wait_for_gate(a)
        row = tasks.verify(a.repo, c, a.store, python=a.python, pack_dir=pack)
        tried.add(tid)
        tried_file.write_text(json.dumps(sorted(tried)))
        if row:
            with open(out, "a") as fh:
                fh.write(json.dumps(row) + "\n")
            done.add(tid)
        print(f"{tid}: {'task' if row else 'no fail-to-pass test'} ({len(done)}/{a.want})",
              flush=True)
    return 0


def _freeze(a) -> int:
    import hashlib
    from . import tasks
    rows = tasks.freeze(tasks.load_manifest(a.store / "manifest.jsonl"), a.store,
                        pack_dir=Path(a.repo) / "delfin" / "agent" / "pack", repo=a.repo)
    out = a.store / "manifest-frozen.jsonl"
    out.write_text("".join(json.dumps(r) + "\n" for r in rows))
    digest = hashlib.sha256(out.read_bytes()).hexdigest()
    print(f"{len(rows)} tasks -> {out}\nsha256 {digest}")
    return 0


def _wait_for_gate(a) -> None:
    import time
    from .harness import start_gate
    while True:
        why = start_gate(ampel=getattr(a, "ampel", ""),
                         max_load_factor=getattr(a, "max_load_factor", 1.1))
        if not why:
            return
        print(f"waiting: {why}", flush=True)
        time.sleep(60)


def _run(a) -> int:
    from . import arms as _arms
    from . import harness, tasks
    rows = tasks.load_manifest(a.manifest)
    if a.tasks:
        want = a.tasks.split(",")
        chosen = [r for r in rows if r["id"] in want]
    else:
        chosen = tasks.select(rows, a.pick)
    refs = _arms.load(a.arms) if a.arms else {}
    arm_list = []
    for label in a.arm or ["delfin", *sorted(refs)]:
        arm_list.append("delfin" if label == "delfin" else refs[label])
    from delfin.agent import safe_git
    sha = safe_git.run(["rev-parse", a.delfin_ref], str(a.repo)).stdout.strip()
    if a.oracle:
        ctx = harness.Context(store=a.store, model=a.model, python=a.python,
                              delfin_repo=Path(a.repo))
        bad = 0
        for t in chosen:
            got = harness.oracle(ctx, t)
            bad += not (got["fix_passes"] and got["parent_fails"])
            print(json.dumps(got), flush=True)
        return 1 if bad else 0
    key = harness.read_key()
    if not key:
        print("no provider key is configured; nothing was run", file=sys.stderr)
        return 2
    ctx = harness.Context(store=a.store, model=a.model, python=a.python,
                          delfin_repo=Path(a.repo), delfin_sha=sha,
                          manifest_sha256=harness.manifest_digest(a.manifest), key=key)
    gate = {"ampel": a.ampel, "max_load_factor": a.max_load_factor}
    harness.run_set(ctx, chosen, arm_list, repeats=a.repeats, out=a.out,
                    parallel=a.parallel, gate=gate,
                    log=lambda s: print(s, flush=True))
    return 0


def _report(a) -> int:
    from . import report
    rows = report.load(a.runs)
    print(json.dumps({"per_arm": report.per_arm(rows), "pairs": report.pairs(rows)},
                     indent=2))
    print(report.table(rows))
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="python -m delfin.agent.bench_compare")
    sub = p.add_subparsers(dest="cmd", required=True)
    for name in ("mine", "verify", "freeze", "run"):
        s = sub.add_parser(name)
        s.add_argument("--repo", type=Path, default=Path("."))
        s.add_argument("--store", type=Path, required=True)
        s.add_argument("--python", default=sys.executable)
        if name == "mine":
            s.add_argument("--ref", default="origin/main")
            s.add_argument("--since", default="")
            s.add_argument("--limit", type=int, default=0)
        if name == "verify":
            s.add_argument("--want", type=int, default=50)
            s.add_argument("--ampel", default="")
            s.add_argument("--max-load-factor", type=float, default=1.1)
        if name == "run":
            s.add_argument("--manifest", type=Path, required=True)
            s.add_argument("--arms", type=Path)
            s.add_argument("--arm", action="append")
            s.add_argument("--tasks", default="")
            s.add_argument("--pick", type=int, default=5)
            s.add_argument("--repeats", type=int, default=1)
            s.add_argument("--parallel", type=int, default=2)
            s.add_argument("--model", default="alias-glm-5.3-flash")
            s.add_argument("--delfin-ref", default="HEAD")
            s.add_argument("--ampel", default="")
            s.add_argument("--max-load-factor", type=float, default=1.1)
            s.add_argument("--out", type=Path)
            s.add_argument("--oracle", action="store_true",
                           help="only check that each task's fix passes its grading and "
                                "its parent fails; runs no agent")
    s = sub.add_parser("report")
    s.add_argument("--runs", type=Path, required=True)
    a = p.parse_args(argv)
    return {"mine": _mine, "verify": _verify, "freeze": _freeze, "run": _run,
            "report": _report}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
