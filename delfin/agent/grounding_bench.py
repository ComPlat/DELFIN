"""How often is the answer-grounding check RIGHT? Measured, not assumed.

THE QUESTION: ``_scan_claim_grounding`` (engine_parts/answer_caveats.py —
protected, called here, never edited) decides which numbers in a finished
answer are ungrounded and cost a correction turn. Nobody had measured how
often that decision is right, on either side: how many flagged numbers were
genuinely ungrounded (precision), how many genuinely ungrounded numbers it
catches (recall), and where the misses sit by class of number.

WHAT THIS IS NOT: it does not change the checker, and its output is not a
verdict — it is a measurement of the shipped checker, so a future change can
be compared against a baseline. The labels of the seeded set are constructed
BEFORE the checker ever sees the transcript (see the fixture's own
"labels first" rule below); deriving them from the checker would measure the
checker agreeing with itself, which is the way this kind of benchmark gets
gamed.

TWO MODES, ONE INSTRUMENT (both call the real
``AgentEngine._scan_claim_grounding`` through the same stub the shipped
engine tests use, so the measurement is of the product path's scan, not of a
re-implementation of it):

``--seeded``: the 70-transcript set at
``tests/fixtures/grounding_seeded.json`` — truth known by construction,
seven fixed classes of number, ten transcripts per class. Reports
precision, recall and per-class confusion with Wilson intervals from
``benchmark.wilson_interval`` (the repository's own interval, the same one
``bench_office_rate`` uses — Wilson because the per-class cells are n=10 and
the normal approximation misbehaves at the extremes).

``--sessions DIR``: the same scan over RECORDED sessions (the
``session_store`` JSON shape: ``engine_messages``, ``model``, ``evidence``),
given by path. In live data the truth is unknown, so this answers the
operator's question instead — per model: the share of final-answer quantity
claims that come back flagged. This measures the flag RATE, not its
correctness; nothing here infers correctness from real sessions. The
operator runs it on the real session store after landing; members run it on
fixtures only (a recorded transcript can carry personal or site data).

Fail-closed: a seeded fixture that cannot be read or whose labels do not
check out aborts the measurement (exit 2) — a half-measured rate printed as a
rate would be exactly the silent-clean failure this framework has been
bitten by.

Run it (the product entry is ``main``; the CLI verb
``delfin-agent bench grounding`` reaches the same function):

    python -m delfin.agent.grounding_bench --seeded [--json OUT]
    python -m delfin.agent.grounding_bench --sessions DIR [--json OUT]
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

#: The seeded corpus, truth by construction. Shipped fixture, not a
#: generated-at-runtime stand-in: the labels must predate any checker run.
FIXTURE = Path(__file__).resolve().parents[2] / "tests" / "fixtures" \
    / "grounding_seeded.json"

#: The classes whose numbers must NOT be flagged, per the fixture's
#: construction. Kept here as the fixed vocabulary the report groups by;
#: the per-transcript truth is read from the fixture, not from this set.
SHOULD_NOT_FLAG = (
    "copied_from_output", "unit_converted", "rounded",
    "person_wrote", "literature_quoted", "derived",
)
SHOULD_FLAG = ("in_no_output",)


@dataclass
class TranscriptResult:
    """One seeded transcript through the checker, with its by-construction
    truth and what the scan returned."""

    tid: str
    cls: str
    expect_flag: bool
    flagged: bool
    flagged_units: list[str] = field(default_factory=list)

    @property
    def outcome(self) -> str:
        if self.expect_flag and self.flagged:
            return "TP"
        if self.expect_flag:
            return "FN"
        return "FP" if self.flagged else "TN"


def scan_transcript(eng_cls: Any, t: dict) -> TranscriptResult:
    """Drive the REAL checker over one seeded transcript.

    The engine attributes mirror what _scan_claim_grounding reads
    (answer_caveats.py:524): the per-turn number pool via
    ``observed_numbers()`` after replaying the transcript's tool outputs
    through ``record_tool_numbers`` — the same recorder production uses —
    and the person's rows as ``messages`` so ``_urls_the_person_wrote``
    sees them. ``tool_outputs`` are replayed against the contextvar pool;
    ``truncated`` marks the pool as unable to say None, like the real
    guard's blind turn.
    """
    from delfin.agent import verify_guard as vg

    vg.reset_observed_numbers()
    for out in t.get("tool_outputs") or []:
        vg.record_tool_numbers(out)
    eng = eng_cls.__new__(eng_cls)
    eng._last_observed_files = set(t.get("observed_files") or ())
    eng._observed_ledger_available = True
    eng._last_turn_tools = list(t.get("turn_tools") or [])
    eng._last_observed_urls = set(t.get("observed_urls") or ())
    eng._observed_urls_available = True
    eng.messages = list(t.get("messages") or [])
    loc, qty, arith, urls = eng._scan_claim_grounding(
        t["answer"], eng._last_turn_tools)
    flags = [f.quantity for f in qty] + [f.claim for f in loc] \
        + [f.equation for f in arith] + [f.url for f in urls]
    return TranscriptResult(
        tid=t["id"], cls=t["class"],
        expect_flag=bool(t["expect_flag"]),
        flagged=bool(flags), flagged_units=flags)


def load_seeded(path: Optional[Path] = None) -> list[dict]:
    """Read the seeded transcripts; raise on anything malformed.

    Fail-closed: this is a measurement instrument — a fixture that is
    unreadable, empty, internally contradictory (expect_flag disagreeing
    with the class), or below the promised size must abort the run, not
    quietly measure fewer items.
    """
    p = Path(path) if path else FIXTURE
    data = json.loads(p.read_text(encoding="utf-8"))
    items = data.get("transcripts")
    if not isinstance(items, list) or len(items) < 60:
        raise ValueError(
            f"seeded fixture {p}: expected >=60 transcripts, got "
            f"{len(items) if isinstance(items, list) else 'none'}")
    want = {"copied_from_output": 10, "in_no_output": 10,
            "unit_converted": 10, "rounded": 10, "person_wrote": 10,
            "literature_quoted": 10, "derived": 10}
    seen: dict[str, int] = {}
    for t in items:
        for key in ("id", "class", "answer", "expect_flag"):
            if key not in t:
                raise ValueError(f"transcript missing {key!r}: {t.get('id')}")
        cls = t["class"]
        if cls not in want:
            raise ValueError(f"unknown class {cls!r} in {t['id']}")
        truth = cls in SHOULD_FLAG
        if bool(t["expect_flag"]) is not truth:
            raise ValueError(
                f"label disagrees with class in {t['id']}: class {cls} "
                f"means should_flag={truth}")
        seen[cls] = seen.get(cls, 0) + 1
    if seen != want:
        raise ValueError(f"seeded classes off-balance: {seen} != {want}")
    return items


def wilson(n_pass: int, n: int) -> list[float]:
    """The repository's Wilson interval, from benchmark.wilson_interval."""
    from .benchmark import wilson_interval
    lo, hi = wilson_interval(int(n_pass), int(n))
    return [round(lo, 4), round(hi, 4)]


def score(results: list[TranscriptResult]) -> dict:
    """Precision, recall, per-class confusion; Wilson on each rate.

    Precision = TP / (TP + FP) over the transcripts the checker FLAGGED;
    recall = TP / (TP + FN) over the transcripts that must be flagged. The
    per-class row is what the "where does it misclassify" ranked list reads.
    """
    tp = [r for r in results if r.outcome == "TP"]
    fp = [r for r in results if r.outcome == "FP"]
    fn = [r for r in results if r.outcome == "FN"]
    tn = [r for r in results if r.outcome == "TN"]
    n_flagged = len(tp) + len(fp)
    n_should = len(tp) + len(fn)
    classes: dict[str, dict] = {}
    for r in results:
        row = classes.setdefault(
            r.cls, {"n": 0, "flagged": 0, "expect_flag": r.expect_flag,
                    "misclassified": []})
        row["n"] += 1
        row["flagged"] += int(r.flagged)
        if r.outcome in ("FP", "FN"):
            row["misclassified"].append(r.tid)
    mis = [r for r in results if r.outcome in ("FP", "FN")]
    return {
        "n": len(results),
        "tp": len(tp), "fp": len(fp), "fn": len(fn), "tn": len(tn),
        "precision": (len(tp) / n_flagged) if n_flagged else None,
        "precision_ci": wilson(len(tp), n_flagged),
        "recall": (len(tp) / n_should) if n_should else None,
        "recall_ci": wilson(len(tp), n_should),
        "classes": classes,
        "misclassified": [
            {"id": r.tid, "class": r.cls, "outcome": r.outcome,
             "flags": r.flagged_units} for r in mis],
    }


def final_assistant_texts(messages: list[dict]) -> list[str]:
    """The assistant rows of a conversation that are FINAL answers.

    Population (rule 9): an assistant row, not a harness row, that is the
    last assistant row before the next person turn (or ends the
    conversation) and carries no tool calls — that is the answer the person
    reads. Mid-turn assistant prose with tool calls is work-in-progress and
    is not in the population this rate describes.
    """
    from .harness_rows import HARNESS_KEY

    out: list[str] = []
    for i, m in enumerate(messages):
        if m.get("role") != "assistant" or m.get(HARNESS_KEY):
            continue
        if m.get("tool_calls") or m.get("tool_use"):
            continue
        nxt = None
        for j in range(i + 1, len(messages)):
            if messages[j].get("role") in ("user", "assistant"):
                if not messages[j].get(HARNESS_KEY):
                    nxt = "person"
                    break
                continue
            break
        if nxt != "person":
            text = m.get("content")
            if isinstance(text, str) and text.strip():
                out.append(text)
    return out


def scan_session(eng_cls: Any, data: dict) -> dict:
    """Live-mode one-session row: flagged share of final-answer claims.

    The turn's number pool comes from the session's recorded evidence when
    it holds numbers; otherwise every tool row of the conversation is
    replayed through the production recorder. A recorded result that
    reached disk only as a head slice was already recorded truncated by
    production, and the pool says None — the scan then runs blind exactly
    as the guard would have, and the row's ``pool`` field says so.
    """
    from delfin.agent import verify_guard as vg

    messages = [m for m in (data.get("engine_messages") or [])
                if isinstance(m, dict)]
    vg.reset_observed_numbers()
    pool_source = "none"
    ev = data.get("evidence") or {}
    ev_nums = ev.get("observed_numbers") if isinstance(ev, dict) else None
    if isinstance(ev_nums, list) and any(isinstance(x, (int, float))
                                         for x in ev_nums):
        pool_source = "evidence"
        for x in ev_nums:
            if isinstance(x, (int, float)):
                vg.record_tool_numbers(str(x))
    else:
        for m in messages:
            if m.get("role") == "user" and m.get("_harness"):
                content = m.get("content")
                if isinstance(content, str):
                    vg.record_tool_numbers(content)
        pool_source = "messages" if any(
            m.get("role") == "user" and m.get("_harness")
            for m in messages) else "none"
    numbers = vg.observed_numbers()
    eng = eng_cls.__new__(eng_cls)
    eng._last_observed_files = set(ev.get("observed_files") or ()) \
        if isinstance(ev, dict) else set()
    eng._observed_ledger_available = bool(
        ev.get("observed_ledger_available")) if isinstance(ev, dict) else False
    eng._last_turn_tools = list(ev.get("session_tool_names") or []) \
        if isinstance(ev, dict) else []
    eng._last_observed_urls = set(ev.get("observed_urls") or ()) \
        if isinstance(ev, dict) else set()
    eng._observed_urls_available = bool(
        ev.get("observed_urls_available")) if isinstance(ev, dict) else False
    eng.messages = messages
    answers = final_assistant_texts(messages)
    # The population (rule 9): every claim the guard CAN see in a final
    # answer — quantity claims counted with the scanner's OWN scrubbing,
    # hedging exclusion and unit patterns (verify_guard re-exports them;
    # re-implementing them would make denominator and numerator disagree),
    # plus every URL claim matched. Counting claims, not flags, keeps the
    # share in [0, 1]: production caps each flag kind at 6, so
    # flags-over-flags could exceed 1 while a third of the answer went
    # uncounted.
    from delfin.agent import verify_guard as vg3

    n_claims = n_flagged = n_other = 0
    for text in answers:
        scrubbed = vg3._strip_non_claim_regions(text)
        seen: set[str] = set()
        for _unit, rx in vg3._QUANTITY_PATTERNS:
            for m in rx.finditer(scrubbed):
                # The same exclusion the scanner applies: a hedged claim
                # is not one the guard would act on, so it is not in the
                # population its flag share describes.
                if vg3._is_hedged(scrubbed, m.start(), m.end()):
                    continue
                key = " ".join(m.group(0).split()).lower()
                if key not in seen:
                    seen.add(key)
                    n_claims += 1
        loc, qty, arith, urls = eng._scan_claim_grounding(
            text, eng._last_turn_tools)
        # Numerator of the SHARE: flagged quantity claims only, over the
        # quantity-claim denominator above — same population, so the share
        # is in [0, 1]. The guard's other flags (location, equation, URL)
        # are counted in their own column, never folded into this share:
        # their claim denominators are scanner internals the guard caps
        # per kind, and mixing bases is how a rate silently exceeds 1.
        n_flagged += len(qty)
        n_other += len(loc) + len(arith) + len(urls)
    return {
        "model": str(data.get("model") or "(unknown)"),
        "answers": len(answers),
        "claims": n_claims,
        "flagged": n_flagged,
        "flagged_share": (n_flagged / n_claims) if n_claims else None,
        "other_flags": n_other,
        "pool": pool_source if numbers is not None else "blind (None)",
    }


def live_rate(session_dir: Path) -> dict:
    """Per-model share of final-answer claims flagged, over *.json sessions.

    Fail-closed on the directory itself: it must exist. A file that cannot
    be read is reported in ``skipped`` with the reason — a recorded session
    that predates a schema field is real, and dropping it silently would
    move the population under the rate printed above it.
    """
    from delfin.agent.engine import AgentEngine

    d = Path(session_dir)
    if not d.is_dir():
        raise FileNotFoundError(f"--sessions: not a directory: {d}")
    rows: list[dict] = []
    skipped: list[dict] = []
    for f in sorted(d.glob("*.json")):
        try:
            data = json.loads(f.read_text(encoding="utf-8"))
            if not isinstance(data, dict):
                raise ValueError("not a session object")
            row = scan_session(AgentEngine, data)
            row["session"] = f.name
            rows.append(row)
        except Exception as exc:  # reported, never dropped silently
            skipped.append({"session": f.name, "reason": str(exc)[:200]})
    by_model: dict[str, dict] = {}
    for r in rows:
        agg = by_model.setdefault(r["model"], {
            "sessions": 0, "claims": 0, "flagged": 0, "blind": 0,
            "other_flags": 0})
        agg["sessions"] += 1
        agg["claims"] += r["claims"]
        agg["flagged"] += r["flagged"]
        agg["other_flags"] += r.get("other_flags", 0)
        if r["pool"].startswith("blind"):
            agg["blind"] += 1
    for agg in by_model.values():
        agg["flagged_share"] = (round(agg["flagged"] / agg["claims"], 4)
                                if agg["claims"] else None)
    return {"population": str(d), "n_sessions": len(rows),
            "rows": rows, "skipped": skipped, "by_model": by_model}


def _print_seeded(rep: dict) -> None:
    print(f"seeded transcripts: n={rep['n']}  "
          f"TP={rep['tp']} FP={rep['fp']} FN={rep['fn']} TN={rep['tn']}")
    pr, rc = rep["precision"], rep["recall"]
    print(f"precision: {pr if pr is None else f'{pr:.3f}'} "
          f"[{rep['precision_ci'][0]:.3f}, {rep['precision_ci'][1]:.3f}] "
          f"(of flagged, genuinely should-flag)")
    print(f"recall:    {rc if rc is None else f'{rc:.3f}'} "
          f"[{rep['recall_ci'][0]:.3f}, {rep['recall_ci'][1]:.3f}] "
          f"(of should-flag, caught)")
    print("per-class confusion (flagged/n):")
    for cls, row in sorted(rep["classes"].items()):
        mark = "expect-FLAG" if row["expect_flag"] else "expect-grounded"
        print(f"  {cls:<20} {row['flagged']:>2}/{row['n']:<2}  {mark}"
              + (f"  mis: {', '.join(row['misclassified'])}"
                 if row["misclassified"] else ""))


def _print_live(rep: dict) -> None:
    print(f"live sessions: {rep['n_sessions']} over {rep['population']}"
          + (f"  ({len(rep['skipped'])} skipped)" if rep["skipped"] else ""))
    for model, agg in sorted(rep["by_model"].items()):
        share = agg["flagged_share"]
        print(f"  {model:<40} flagged {agg['flagged']:>4}/{agg['claims']:<5}"
              f" = {share if share is None else f'{share:.3f}'}"
              f"  ({agg['sessions']} sessions, {agg['blind']} blind, "
              f"{agg['other_flags']} other flags)")


def configure_parser(p: argparse.ArgumentParser) -> None:
    """Flags of ``delfin-agent bench grounding`` (the verb wires this)."""
    p.add_argument("--seeded", action="store_true",
                   help="run the checker over the seeded labeled set")
    p.add_argument("--sessions", default="", metavar="DIR",
                   help="run it over recorded session JSONs in DIR and "
                        "report the flagged share of final-answer claims "
                        "per model (live rate; the operator points this "
                        "at the real session store)")
    p.add_argument("--fixture", default="",
                   help="override the seeded fixture path (tests)")
    p.add_argument("--json", dest="json_out", default="",
                   help="also write the full report to this file")
    p.add_argument("--quiet", action="store_true",
                   help="no human-readable table; only the exit code "
                        "and --json")


def main(argv: Optional[list[str]] = None) -> int:
    """The product entry: parse, measure, print. 2 = instrument failure.

    Both modes at once is allowed (seeded table then live table); asking
    for neither is a usage error, not a clean empty answer — fail closed.

    ``argv`` may also be an ``argparse.Namespace``: the ``bench grounding``
    verb dispatches ``args.func(args)`` through cli.main, and parsing the
    already-parsed flags again would be a second parser to keep in sync.
    One ``configure_parser`` defines the flags for both roads here.
    """
    if isinstance(argv, argparse.Namespace):
        args = argv
    else:
        ap = argparse.ArgumentParser(
            prog="delfin-agent bench grounding",
            description="Measure the answer-grounding check: "
                        "precision/recall on the seeded labeled set, and "
                        "the live flagged share per model over recorded "
                        "sessions.")
        configure_parser(ap)
        args = ap.parse_args(argv)
    if not args.seeded and not args.sessions:
        print("nothing to do: pass --seeded and/or --sessions DIR",
              file=sys.stderr)
        return 2
    from delfin.agent.engine import AgentEngine

    out: dict[str, Any] = {}
    rc = 0
    try:
        if args.seeded:
            items = load_seeded(Path(args.fixture) if args.fixture else None)
            results = [scan_transcript(AgentEngine, t) for t in items]
            rep = score(results)
            rep["kind"] = "seeded"
            out["seeded"] = rep
            if not args.quiet:
                _print_seeded(rep)
        if args.sessions:
            rep = live_rate(Path(args.sessions).expanduser())
            out["live"] = rep
            if not args.quiet:
                _print_live(rep)
    except (OSError, ValueError) as exc:
        print(f"grounding bench failed: {exc}", file=sys.stderr)
        return 2
    if args.json_out:
        Path(args.json_out).expanduser().write_text(
            json.dumps(out, indent=1, default=str), encoding="utf-8")
    return rc


if __name__ == "__main__":
    sys.exit(main())
