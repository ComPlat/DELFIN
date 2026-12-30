"""Command line of the documentation harness. Run from the repository root.

    python -m scripts.docs_measure deterministic [--descriptive FILE] [--out FILE]
    python -m scripts.docs_measure r4 OLD_REV NEW_REV
    python -m scripts.docs_measure keys BANK.json [BANK.json ...]
    python -m scripts.docs_measure quiz BANK.json --model PROVIDER:MODEL
                                    [--seeds 1-5] [--split dev|hidden|all] --out DIR
    python -m scripts.docs_measure r1

``deterministic`` prints one JSON object: R3, R5, W1, W3 (README anchors),
M1, M4, M5. ``quiz`` writes the raw rows and the aggregate of one bank for
one model to ``DIR`` (keep DIR outside the repository for a hidden bank).
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

from . import claim_scan, coverage, dupes, keys, links, quiz, r1, webtext


def _m5(root: Path) -> dict:
    from tests.manual_blocks import MANUAL_FILES, NOT_RUNNABLE_RE
    per = {rel: sum(1 for ln in (root / rel).read_text(encoding="utf-8").splitlines()
                    if NOT_RUNNABLE_RE.match(ln)) for rel in MANUAL_FILES}
    return {"not_runnable_markers": sum(per.values()), "per_file": per}


def deterministic(root: Path, descriptive: str | None) -> dict:
    head = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"],
                          capture_output=True, text=True).stdout.strip()
    claims = claim_scan.measure(root, descriptive)
    lk = links.measure(root)
    m1 = coverage.m1(root)
    return {
        "commit": head,
        "R3_unevidenced_claims_readme": claims["R3"],
        "W1_unevidenced_claims_site": claims["W1"],
        "R5_broken_links": lk["broken"],
        "R5_pypi_dead_links": lk["pypi_dead"],
        "W3_website_readme_anchors_unresolved": lk["website_readme_anchors"],
        "W3_pins": links.pins(root),
        "W4_static_first_load": webtext.first_load(root),
        "M1_percent": {k: v["percent"] for k, v in m1.items()},
        "M1_counts": {k: [v["covered"], v["total"]] for k, v in m1.items()},
        "M4_duplicate_pairs": dupes.measure(root)["M4"],
        "M5": _m5(root),
        "rows": {"R3": claims["R3_rows"], "W1": claims["W1_rows"],
                 "R5": lk["broken_rows"], "R5_pypi": lk["pypi_dead_rows"],
                 "W3": lk["website_readme_anchor_rows"],
                 "M4": dupes.measure(root)["M4_rows"],
                 "M1_missing": {k: v["missing"] for k, v in m1.items()}},
    }


def _seeds(text: str) -> list[int]:
    if "-" in text:
        a, b = text.split("-")
        return list(range(int(a), int(b) + 1))
    return [int(x) for x in text.split(",")]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m scripts.docs_measure")
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("deterministic")
    d.add_argument("--descriptive", default=None)
    d.add_argument("--out", default=None)
    r = sub.add_parser("r4")
    r.add_argument("old")
    r.add_argument("new")
    k = sub.add_parser("keys")
    k.add_argument("banks", nargs="+")
    q = sub.add_parser("quiz")
    q.add_argument("bank")
    q.add_argument("--model", required=True, help="provider:model")
    q.add_argument("--seeds", default="1-5")
    q.add_argument("--temperature", type=float, default=0.3)
    q.add_argument("--split", default="all", choices=("dev", "hidden", "all"))
    q.add_argument("--workers", type=int, default=2)
    q.add_argument("--out", required=True)
    sub.add_parser("r1")
    r1p = sub.add_parser("r1-check", help="run r1.check acceptance checks "
                                            "in a task work directory")
    r1p.add_argument("--check-workdir", required=True)
    r1p.add_argument("--check-spec", required=True,
                    help="JSON: {name: {glob, kind, [formula]}")
    a = ap.parse_args(argv)
    root = Path.cwd()

    if a.cmd == "deterministic":
        res = deterministic(root, a.descriptive)
        text = json.dumps(res, indent=1, ensure_ascii=False)
        if a.out:
            Path(a.out).write_text(text + "\n", encoding="utf-8")
            print(json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=1))
        else:
            print(text)
        return 0
    if a.cmd == "r4":
        print(json.dumps(coverage.r4(root, a.old, a.new), indent=1))
        return 0
    if a.cmd == "keys":
        bad = []
        for path in a.banks:
            bad += [f"{Path(path).name}: {p}" for p in keys.verify(root, quiz.load(path))]
        print("\n".join(bad) if bad else "all keys derive from the code and hold")
        return 1 if bad else 0
    if a.cmd == "quiz":
        bank = quiz.load(a.bank)
        provider, _, model = a.model.partition(":")
        splits = ("dev", "hidden") if a.split == "all" else (a.split,)
        raw = quiz.run(root, bank, quiz.Model(provider, model, a.temperature),
                       _seeds(a.seeds), a.workers, splits)
        agg = quiz.aggregate(bank, raw)
        out = Path(a.out)
        out.mkdir(parents=True, exist_ok=True)
        stem = f"{bank['metric']}_{provider}_{model.replace('/', '_')}"
        (out / f"{stem}.raw.json").write_text(json.dumps(raw, indent=1), encoding="utf-8")
        summary = {k: raw[k] for k in ("metric", "provider", "model", "served",
                                       "temperature", "seeds", "requests")}
        summary["aggregate"] = agg
        (out / f"{stem}.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
        print(json.dumps(summary, indent=1))
        return 0
    if a.cmd == "r1":
        binary, why = r1.runtime()
        print(json.dumps({"runtime": binary, "not_measured": why}))
        return 0 if binary else 2
    if a.cmd == "r1-check":
        spec = json.loads(Path(a.check_spec).read_text(encoding="utf-8"))
        results = {name: r1.check(Path(a.check_workdir), one)
                   for name, one in sorted(spec.items())}
        print(json.dumps({"checked": {k: [ok, why] for k, (ok, why) in results.items()},
                          "passed": all(ok for ok, _ in results.values())}))
        return 0 if all(ok for ok, _ in results.values()) else 1
    return 2


if __name__ == "__main__":
    sys.exit(main())
