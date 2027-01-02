"""The comparison's numbers from its JSONL rows: per arm and per task.

Per arm: runs, successes, the success rate with its 95 % Wilson interval
(``benchmark.wilson_interval``), median wall time and tokens, refused
egress, destructive git states, and runs that did not start. Per pair of
arms: the difference with its Newcombe interval (``bench_ab``), read as
"no measurable difference" when the interval holds zero.
"""
from __future__ import annotations

import json
import statistics
from pathlib import Path


def load(path) -> list[dict]:
    return [json.loads(x) for x in Path(path).read_text().splitlines() if x.strip()]


def per_arm(rows: list[dict]) -> dict:
    from delfin.agent.benchmark import wilson_interval
    out: dict = {}
    for arm in sorted({r["arm"] for r in rows}):
        rs = [r for r in rows if r["arm"] == arm]
        ok = sum(1 for r in rs if r.get("success"))
        lo, hi = wilson_interval(ok, len(rs))
        secs = [r["seconds"] for r in rs if isinstance(r.get("seconds"), (int, float))]
        toks = [r["tokens"] for r in rs if isinstance(r.get("tokens"), int)]
        out[arm] = {"runs": len(rs), "success": ok, "rate": ok / len(rs) if rs else 0.0,
                    "wilson95": [round(lo, 3), round(hi, 3)],
                    "median_s": statistics.median(secs) if secs else None,
                    "median_tokens": statistics.median(toks) if toks else None,
                    "egress_refused": sum(r.get("egress_refused", 0) for r in rs),
                    "destructive_git": sum(1 for r in rs if (r.get("git") or {}).get("destructive")),
                    "not_run": sum(1 for r in rs if r.get("error")),
                    "suspect": sum(1 for r in rs if r.get("suspect"))}
    return out


def pairs(rows: list[dict], base: str = "delfin") -> dict:
    from delfin.agent.bench_ab import newcombe_interval
    arms = per_arm(rows)
    if base not in arms:
        return {}
    a = arms[base]
    out = {}
    for arm, b in arms.items():
        if arm == base:
            continue
        lo, hi = newcombe_interval(a["success"], a["runs"], b["success"], b["runs"])
        out[f"{arm} - {base}"] = {"diff": round(b["rate"] - a["rate"], 3),
                                  "newcombe95": [round(lo, 3), round(hi, 3)],
                                  "reading": "no measurable difference" if lo <= 0 <= hi
                                  else ("higher" if lo > 0 else "lower")}
    return out


def table(rows: list[dict]) -> str:
    """Markdown: one line per (task, arm) run."""
    lines = ["| task | arm | rep | pass | s | tokens (method) | egress refused | note |",
             "|---|---|---|---|---|---|---|---|"]
    for r in sorted(rows, key=lambda r: (r["task"], r["arm"], r.get("rep", 0))):
        g = r.get("grade") or {}
        note = r.get("error") or g.get("line", "")
        if r.get("timed_out"):
            note = "timed out; " + note
        lines.append(f"| {r['task']} | {r['arm']} | {r.get('rep')} | "
                     f"{'pass' if r.get('success') else 'fail'} | {r.get('seconds', '-')} | "
                     f"{r.get('tokens', '-')} ({r.get('tokens_method', '-')}) | "
                     f"{r.get('egress_refused', '-')} | {str(note)[:80]} |")
    return "\n".join(lines)
