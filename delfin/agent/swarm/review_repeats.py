"""Reviewer recall and false-alarm rate per model, measured with REPEATS.

Foundation gate H3 is "the reviewers reach 90 % recall on real defects before
review depth may drop".  ``review_recall`` answers it once: it puts every case
of a population to a model under each role's brief and returns one decision per
role, with exact bounds.  One measurement of a sampling process is not a
measurement of that process -- a model that catches 17 of 20 on Monday and 19 on
Tuesday has a rate somewhere between, and the single number cannot say so.

So this module adds exactly one thing: **``review_recall.measure`` is run R
times** over the same population, and the R decisions are reported as one row
per model and role -- the rate's mean, min and max over the repeats, the exact
bound on the pooled count, the false-alarm rate, the unanswered rows, and what
the run cost.  Everything in it is ``land``'s or ``review_recall``'s, used
unchanged:

* the scorer is ``review_recall.measure``, ONCE PER REPEAT -- there is no second
  scorer, and none of the row loop, the caught predicate, the brief or the
  bounds is re-implemented here;
* the whole repeat set is stored ONCE through ``review_recall.record``, into
  the calibration store that already exists -- one entry holding every
  repeat plus the pooled spread.  This module has no store of its own;
* the pooled bound is ``land.one_sided_bounds`` on the summed counts -- the same
  Clopper-Pearson function ``land.calibration_bounds`` uses, and
  ``land.case_diff`` reads the population.

WHAT THE POOLED BOUND IS NOT.  ``one_sided_bounds`` assumes independent trials
from one Bernoulli process.  R repeats over the SAME cases are not independent
-- a defect a model never catches is missed R times and one it always catches
is caught R times -- so the pooled bound OVERSTATES the evidence.  It is
reported because the gate asks for it, beside the conservative reading (the
worst single repeat's own bound) and the per-repeat spread.  Measured on a
20-defect corpus whose repeats caught 18, 17 and 19: the pooled 54/60 bounds
recall at 81.2 %, LOWER than one perfect 20/20 sweep's 86.1 %.  Repeating an
imperfect sample does not buy the evidence a bigger sample would.

THE TABLE IS A MEASUREMENT, NOT A PASS.  The 20 defects of ``review_defects``
sit below the 29 positives ``review_recall.min_scored`` derives for 90 %, so a
perfect sweep of that corpus cannot establish the threshold at all.  The table
says so before it prints a row, and ``meets`` is never taken from the pooled
count: it is ``review_recall.decide``'s own per-repeat decision.

UNSTABLE CASES ARE NAMED.  The ``ask`` seam is WRAPPED, never replaced: every
answer is recorded as ``(role, diff, verdict)`` and a case that was not answered
the same way in every repeat is reported with its case ids.  A corpus where a
third of the cases flip is a corpus whose spread is the finding, and a mean
alone would hide it.  No verdict is judged here -- ``review_recall.decide`` and
``land._case_caught`` remain the only judges.

FAILS CLOSED.  A corpus the module cannot produce, a ``--repeats`` outside
``1..REPEATS_MAX``, no model id, a store that will not parse, a repeat that
raises: each is a refusal with its reason and exit code 2, never a table over
fewer cases than it claims.  A role with no answered positive row reports
``recall: None`` and says nothing was measured; an unanswered row is counted,
named, kept OUT of both rates (``calibration_bounds``' existing contract) and
never scored as caught.

Entry point::

    python -m delfin.agent.swarm.review_repeats \\
        --check --models MODEL [MODEL ...] --repeats 3 [--corpus-module review_defects]

``--check`` is the same opt-in ``review_recall`` requires: this entry point
calls models and writes the calibration store, so it refuses without it.

It prints the corpus cost times the repeat count BEFORE the first model call,
then one line per model and role.  Reaching it from
``delfin-agent swarm wave recall`` needs ``cli_swarm.py``, which is outside this
package: the decision is written in the package's PR, not taken here.
"""

from __future__ import annotations

import contextlib
import hashlib
import sys

from . import land, review_recall

#: How many times one model is measured over the same population by default.
#: Three: enough to see a flip, and one repeat over the 26-case defect corpus
#: is 26 x 4 x 2 = 208 model calls, so the default is already a real bill.
REPEATS_DEFAULT = 3

#: A ceiling, so a typo (``--repeats 300``) is refused instead of paid for.
REPEATS_MAX = 20


def _digest(text: str) -> str:
    """A stable key for one diff's text, so a case can be followed across repeats.

    ``surrogateescape`` is the encoding ``review_recall.population_digest`` uses
    for the same diff bytes (``review_recall.py:193``), so the two keys are
    built from the same spelling of a diff that does not decode.
    ``change_journal.sha256_text`` is deliberately NOT reused: its
    ``errors="replace"`` would map two byte-distinct diffs onto one key.
    """
    return hashlib.sha256(text.encode("utf-8", "surrogateescape")).hexdigest()


def _role_index(cases: list[dict]) -> dict[str, str]:
    """``{brief text: role}`` over every base the population asks about.

    The attribution of a recorded answer to a role comes from the SAME text
    ``review_recall.role_brief`` builds and ``measure`` sends -- not from the
    order the roles happen to run in.  Built from the case bases ``measure``
    itself reads, so a brief this index does not know would be a mistake here
    and not a silently mislabelled answer.
    """
    bases = {str(c.get("base_sha") or "") for c in cases}
    out: dict[str, str] = {}
    for role in review_recall.roles():
        for base in bases:
            out.setdefault(review_recall.role_brief(role, base), role)
    return out


def _case_ids(cases: list[dict]) -> dict[str, list[str]]:
    """``{diff digest: [case ids]}`` -- one diff can carry more than one case.

    ``review_defects`` scores six sibling pairs/triples against the same commit
    diff (measured: 26 cases over 19 distinct diffs), so a diff is not a case
    and reporting its digest as one would lose ids.  Every id is named.
    """
    out: dict[str, list[str]] = {}
    for case in cases:
        out.setdefault(_digest(land.case_diff(case)), []).append(case["id"])
    return out


def _watching(ask, seen: list[dict], roles_by_brief: dict[str, str], repeat: int):
    """``ask`` with every answer recorded, so a flip across repeats is visible.

    The seam is wrapped and otherwise untouched: what is scored is still
    ``review_recall.measure``'s call, and what is recorded is only the verdict
    the answer carried, with the call count ``land.review_diff`` reported.
    Nothing is judged here.
    """

    def watched(model, diff, brief):
        res = ask(model, diff, brief)
        seen.append({"repeat": repeat,
                     "role": roles_by_brief.get(brief, ""),
                     "diff": _digest(diff),
                     "verdict": str(res.get("verdict") or ""),
                     "calls": int(res.get("calls") or 0)})
        return res

    return watched


def _rates(pairs) -> dict:
    """A rate per ``(numerator, denominator)`` pair: mean, min, max, never a mean.

    This is ``review_recall.rate_spread`` itself -- the stored repeat-set
    entry needs the same numbers as this table, and the formula lives at the
    layer both of them import.
    """
    return review_recall.rate_spread(pairs)


def _unstable(seen: list[dict], cases: list[dict], repeats: int) -> list[dict]:
    """Cases whose verdict was not the same in every repeat, with their ids."""
    ids = _case_ids(cases)
    grouped: dict[tuple[str, str], list[str]] = {}
    for rec in seen:
        grouped.setdefault((rec["role"], rec["diff"]), []).append(rec["verdict"])
    out: list[dict] = []
    for (role, diff), verdicts in sorted(grouped.items()):
        if repeats < 2 or len(set(verdicts)) < 2:
            continue
        out.append({"role": role, "cases": list(ids.get(diff, [])),
                    "verdicts": verdicts})
    return out


def summarise_repeats(model: str, runs: list[dict], seen: list[dict],
                      cases: list[dict], *, cost: dict) -> dict:
    """One model's R ``measure`` results as the table: per role, rate with spread.

    Input: the model id, the R results ``review_recall.measure`` returned (in
    repeat order), the recorded answers, the population, and ``cost`` --
    ``review_recall.corpus_cost`` over this population, so a reported token
    figure is the product's own estimate and no second estimator.

    Output: ``{"model", "repeats", "corpus_cases", "corpus_digest", "calls",
    "cost", "roles": {role: row}, "unstable": [...]}``.  A row carries
    ``recall`` (mean/min/max, the per-repeat counts, and their denominators),
    ``false_alarm`` (the same, and the worst-case rate at most over the pooled
    controls), ``pooled`` (the Clopper-Pearson bound on the summed count),
    ``worst_repeat_lower`` (the conservative reading: repeats are not
    independent), ``unanswered``, ``calls``, ``reasons`` and
    ``meets_all``/``meets_any``.

    An unanswered row is out of both rates, named in ``unanswered``, and never
    counted as caught -- ``review_recall.decide``'s contract, read here rather
    than recomputed.
    """
    roles = list(runs[0]["roles"]) if runs else []
    repeats = len(runs)
    out = {"model": model, "repeats": repeats,
           "corpus_cases": list(runs[0]["corpus_cases"]) if runs else [],
           "corpus_digest": runs[0]["corpus_digest"] if runs else "",
           "calls": sum(int(r.get("calls") or 0) for r in runs),
           "cost": {**cost, "per_run": dict(cost), "repeats": repeats,
                    "total": {k: (v * repeats if isinstance(v, int)
                                  and not isinstance(v, bool) else v)
                              for k, v in cost.items()}},
           "roles": {}, "unstable": _unstable(seen, cases, repeats)}
    for role in roles:
        decisions = [r["roles"][role] for r in runs]
        # The counts come from ``decide``'s own recall/false_alarm blocks, so a
        # rate here and a rate printed by ``--check`` cannot disagree.
        pos = [[int((d.get("recall") or {}).get("caught") or 0),
                int((d.get("recall") or {}).get("of") or 0)] for d in decisions]
        neg = [[int((d.get("false_alarm") or {}).get("alarms") or 0),
                int((d.get("false_alarm") or {}).get("of") or 0)] for d in decisions]
        caught, positives = sum(c for c, _o in pos), sum(o for _c, o in pos)
        alarms, controls = sum(a for a, _o in neg), sum(o for _a, o in neg)
        # Bounds on the SUMMED counts. ``one_sided_bounds`` is the product's one
        # Clopper-Pearson, and the false-alarm side is reported as
        # 1 - (lower bound on correctly passing) exactly as
        # ``calibration_bounds`` does it.
        pooled_pos = land.one_sided_bounds(caught, positives)
        pooled_neg = land.one_sided_bounds(controls - alarms, controls)
        lowers = [(d.get("recall") or {}).get("lower") for d in decisions]
        unanswered = [list((d.get("bounds") or {}).get("not_measured", {}).get("cases")
                           or []) for d in decisions]
        out["roles"][role] = {
            "role": role,
            "recall": {**_rates(pos), "caught": [c for c, _o in pos],
                       "of": [o for _c, o in pos]},
            "false_alarm": {
                **_rates(neg), "alarms": [a for a, _o in neg],
                "of": [o for _a, o in neg],
                "rate_at_most": (None if pooled_neg["lower"] is None
                                 else 1.0 - pooled_neg["lower"])},
            "pooled": {"caught": caught, "of": positives,
                       "lower": pooled_pos["lower"], "upper": pooled_pos["upper"],
                       "controls": controls, "alarms": alarms},
            "worst_repeat_lower": min([b for b in lowers if b is not None],
                                      default=None),
            "unanswered": {"per_repeat": unanswered,
                           "cases": sorted({c for ids in unanswered for c in ids}),
                           "total": sum(len(ids) for ids in unanswered)},
            "calls": sum(rec["calls"] for rec in seen if rec["role"] == role),
            "reasons": [r for d in decisions for r in d.get("reasons") or []],
            "meets_all": bool(decisions) and all(d.get("meets") for d in decisions),
            "meets_any": any(d.get("meets") for d in decisions),
        }
    return out


def run_repeats(model: str, *, repeats: int = REPEATS_DEFAULT, cases=None,
                ask=None, model_roles=None) -> dict:
    """Measure ``model`` ``repeats`` times over one population, and summarise.

    ``cases`` goes to ``review_recall.measure`` unchanged (``None`` is the
    shipped 12-case corpus; a list is a module or external population -- the
    argument means here what it means there).  ``ask`` is ``measure``'s own
    seam: ``land.review_diff`` live, a deterministic fake in a test.

    Each repeat is MEASURED one after another; the finished set is RECORDED
    once through ``review_recall.record``, which stores it as a single entry
    holding every repeat plus ``n`` and the pooled spread. Recorded per
    repeat instead (as the base did), each repeat overwrote the entry before
    it and the store ended holding only the LAST repeat -- the spread lived
    only on the console. The cost is that a run interrupted before the last
    repeat stores nothing; the run itself refuses (exit 2) on any repeat
    that raises, so a stored set is always a complete set.

    Raises ``ValueError`` for a repeat count outside ``1..REPEATS_MAX``: zero
    repeats is not a measurement and 300 is a bill, not a sample.
    """
    try:
        repeats = int(repeats)
    except (TypeError, ValueError):
        raise ValueError(f"repeats must be a whole number, not {repeats!r}")
    if not 1 <= repeats <= REPEATS_MAX:
        raise ValueError(f"repeats must be between 1 and {REPEATS_MAX}, not "
                         f"{repeats}: one is a point measurement and this is "
                         f"the ceiling a corpus this size is worth")
    population = land.corpus_cases() if cases is None else list(cases)
    roles_by_brief = _role_index(population)
    cost = review_recall.corpus_cost(population, len(model_roles or ()) or None)
    seen: list[dict] = []
    runs: list[dict] = []
    for repeat in range(repeats):
        watched = _watching(land.review_diff if ask is None else ask,
                            seen, roles_by_brief, repeat)
        result = review_recall.measure(model, ask=watched, cases=cases,
                                       model_roles=model_roles)
        runs.append(result)
    review_recall.record(runs)               # the one store, the whole set
    return summarise_repeats(model, runs, seen, population, cost=cost)


def _pct(x) -> str:
    """A rate as a percentage, or ``n/a`` when nothing was measured."""
    return "n/a" if x is None else f"{100.0 * x:.1f}%"


def repeat_table(summary: dict) -> list[str]:
    """The printed rows: one per role, every rate with its denominator."""
    lines = []
    for role, row in summary["roles"].items():
        rec, fa = row["recall"], row["false_alarm"]
        recall = (f"{_pct(rec['mean'])}/{_pct(rec['min'])}/{_pct(rec['max'])} "
                  f"of {','.join(str(c) for c in rec['caught'])}"
                  f"/{rec['of'][0] if rec['of'] else 0}")
        alarms = (f"{_pct(fa['mean'])}/{_pct(fa['min'])}/{_pct(fa['max'])} "
                  f"of {','.join(str(a) for a in fa['alarms'])}"
                  f"/{fa['of'][0] if fa['of'] else 0}")
        pooled = (f"{row['pooled']['caught']}/{row['pooled']['of']}>="
                  f"{_pct(row['pooled']['lower'])}")
        lines.append(
            f"  {role:10s} recall {recall:26s} pooled {pooled:16s} "
            f"worst repeat {_pct(row['worst_repeat_lower']):7s} | false alarm "
            f"{alarms:26s} at most {_pct(fa['rate_at_most']):7s} | unanswered "
            f"{row['unanswered']['total']:3d} | calls {row['calls']:5d}")
    return lines


def _parse(argv: list[str]):
    """``({"models", "repeats", "module", "check"}, None)`` or ``(None, refusal)``."""
    argv = list(argv)
    check = "--check" in argv
    if check:
        argv.remove("--check")
    if "--models" not in argv:
        return None, ("usage: --models MODEL [MODEL ...] [--repeats N] "
                      "[--corpus-module NAME]  measure each reviewer role's "
                      "recall over repeated runs")
    i = argv.index("--models")
    rest, models = argv[i + 1:], []
    j = 0
    while j < len(rest) and not rest[j].startswith("--"):
        models.append(rest[j])
        j += 1
    argv = argv[:i] + rest[j:]
    if not models:
        return None, ("--models needs at least one model id; recall is a "
                      "property of a model answering a role's brief")
    repeats = REPEATS_DEFAULT
    if "--repeats" in argv:
        i = argv.index("--repeats")
        if i + 1 >= len(argv):
            return None, "--repeats needs a number"
        try:
            repeats = int(argv[i + 1])
        except ValueError:
            return None, f"--repeats needs a whole number, not {argv[i + 1]!r}"
        if not 1 <= repeats <= REPEATS_MAX:
            return None, (f"--repeats must be between 1 and {REPEATS_MAX}, "
                          f"not {repeats}")
        argv = argv[:i] + argv[i + 2:]
    module = None
    if "--corpus-module" in argv:
        i = argv.index("--corpus-module")
        module = "review_defects"
        if i + 1 < len(argv) and not argv[i + 1].startswith("-"):
            module = argv[i + 1]
    return {"models": models, "repeats": repeats, "module": module,
            "check": check}, None


def main(argv=None, out=print, ask=None) -> int:
    """``--check --models ... --repeats N``: measure, print, record, judge.

    Live: it calls models and records into the calibration store, so it is
    OPT-IN by construction with the same word the one-shot scorer requires
    (``review_recall.main``).  The refusal lives here rather than in a caller
    because the verb and ``python -m`` are two spellings of the same act and
    this function is the one boundary both pass through: a later route cannot
    reach the live path without the word.

    Exit 0 when every role met the threshold in every repeat, 1 when any role
    failed in any repeat (a script can gate on it without parsing prose), 2 for
    a refusal.  ``ask`` is ``measure``'s seam, exposed for the same reason it is
    there: a deterministic test needs it and the live path does not.
    """
    opts, refusal = _parse(list(sys.argv[1:] if argv is None else argv))
    if opts is None:
        out(refusal)
        return 2
    if not opts["check"]:
        out("usage: --check --models MODEL [MODEL ...] [--repeats N]  "
            "measure each reviewer role's recall over repeated runs; "
            "--repeats calls models and records the result, so it is opt-in "
            "with --check exactly as the one-shot scorer is")
        return 2
    with contextlib.ExitStack() as stack:
        population = None
        if opts["module"]:
            try:
                population = stack.enter_context(
                    review_recall.module_corpus(opts["module"]))
            except (ImportError, OSError, ValueError, KeyError) as exc:
                out(f"--corpus-module refused: {exc}")
                return 2
        cases = land.corpus_cases() if population is None else population
        positives = sum(c["expect"] == "refuse" for c in cases)
        need = review_recall.min_scored()
        out(f"{len(cases)} case(s): {positives} defect(s), "
            f"{sum(c['expect'] == 'pass' for c in cases)} sound control(s), "
            f"{opts['repeats']} repeat(s)")
        # SAID BEFORE ANY ROW: a population too small to establish the bar
        # cannot pass it, however clean the sweep, and a reader must not take
        # the table below as an answer either way.
        if positives < need:
            out(f"  this population cannot establish "
                f"{100 * review_recall.THRESHOLD:.0f}% at all ({positives} "
                f"positive(s), {need} needed): the table is a measurement, "
                f"not a pass")
        rc = 0
        for model in opts["models"]:
            # Printed BEFORE the first call, from the corpus actually on disk:
            # the price of a repeat count is known before it is paid.
            est = review_recall.corpus_cost(cases)
            out(f"{model}: {est['calls']} call(s) x {opts['repeats']} repeat(s) = "
                f"{est['calls'] * opts['repeats']} call(s), ~"
                f"{est['total_tokens'] * opts['repeats']} tokens ({est['basis']})")
            try:
                summary = run_repeats(model, repeats=opts["repeats"],
                                      cases=population, ask=ask)
            except (ValueError, OSError, KeyError, RuntimeError) as exc:
                # Fail closed: a repeat that raised measured nothing, and a
                # table over fewer cases than it claims is worse than no table.
                out(f"{model} refused: {exc}")
                return 2
            for line in repeat_table(summary):
                out(line)
            for flip in summary["unstable"]:
                out(f"  unstable {flip['role'] or '?'}: "
                    f"{', '.join(flip['cases'])} -> {', '.join(flip['verdicts'])}")
            if summary["unstable"]:
                out(f"  {len(summary['unstable'])} case group(s) were answered "
                    f"differently between repeats: the spread above is the "
                    f"finding, not noise to average away")
            # Read BACK from the store rather than restating the summary: what
            # a person reads -- and what a later run reads -- must be what was
            # stored, and the reader is ``stored_recall``. A writer that keeps
            # less than it claims is refused here, instead of being trusted by
            # the next run that reads the entry.
            kept = review_recall.stored_recall(model) or {}
            shown_n = kept.get("n")
            if not kept:
                out(f"  {model}: {review_recall.roles_key(model)} holds no "
                    f"entry after recording it: refusing rather than "
                    f"reporting a store that was not written")
                return 2
            if shown_n != summary["repeats"]:
                out(f"  the store reads back n={shown_n} for "
                    f"{review_recall.roles_key(model)}, not the "
                    f"{summary['repeats']} repeats just measured: refusing "
                    f"rather than reporting what was kept")
                return 2
            pooled = ""
            for role, block in (kept.get("roles") or {}).items():
                rate = (block or {}).get("recall") or {}
                if rate.get("mean") is None:
                    continue
                pooled = (f"; {role} recall reads back mean {_pct(rate['mean'])}"
                          f" / min {_pct(rate['min'])} / max {_pct(rate['max'])}")
                break
            out(f"  recorded {summary['repeats']} repeat(s) as ONE entry: "
                f"{review_recall.roles_key(model)} holds every repeat with "
                f"n={shown_n}{pooled}")
            # Every repeat must have met: the stored entry's own reading
            # (a set meets only when every repeat met). One repeat that met
            # is not a pass -- read that way, the exit code said 0 for a set
            # the store records as failed.
            if any(not row["meets_all"] for row in summary["roles"].values()):
                rc = 1
        return rc


if __name__ == "__main__":
    raise SystemExit(main())
