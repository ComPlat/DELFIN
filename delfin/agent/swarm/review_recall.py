"""What each REVIEWER ROLE finds, measured on the corpus the wave already has.

The foundation gate H3 is "the four reviewers reach 90 % recall on real defects
before review depth may drop".  ``land`` answers a neighbouring question and
answers it well: ``--calibrate MODEL`` scores a model on the shipped corpus as
ONE reviewer, with the hand-written brief stored beside each case.  What it
cannot say is the thing H3 is about, because the wave does not run one reviewer
-- it runs four roles with four different instructions, and a role that is
blind while the model is not would be invisible in a single pooled number.

So this module is deliberately thin, and it adds exactly one mechanism:
**the corpus case is put to a model under ``compose.reviewer_brief(role)``
instead of under the case's own brief.**  Everything else is ``land``'s, used
unchanged:

* ``land.review_diff`` asks the question (through ``ask``, which is the one
  seam the deterministic test replaces and the live path does not);
* ``land._score_cases`` IS the row loop -- the same one ``--calibrate`` runs, so
  a case scored here and a case scored there mean the same thing, ``found_by``
  cases are recorded ``counted: False`` rather than dropped, and an unanswered
  row blocks the pass in both;
* ``land._case_caught`` decides "refused, about a file the case is about, and
  said the thing" -- the same predicate ``--calibrate`` scores with;
* ``land.calibration_bounds`` and ``land.one_sided_bounds`` give the exact
  Clopper-Pearson bounds, and ``decide`` reports recall over the positives and
  the false-alarm rate over the negatives SEPARATELY, never pooled;
* ``land.corpus_cases`` is the population, and ``land.REVIEW_CALIBRATION`` is
  where a live measurement is recorded, so the existing freshness and
  corpus-digest rules apply without a second store.

WHAT THIS DOES NOT CLAIM.  A corpus case is a pull-request diff scored as a
whole (``manifest["unit"]``), and it is scored for the role even where the
defect it carries is not in that role's focus.  That is the strict reading --
a reviewer held only to its own column would score well by looking at a third
of the diff -- but it means a role's number here is a LOWER bound on what it
would find when its own focus is what it is asked for.

The role brief is the wave's instruction, filled with a ``recall-<base>`` run
name: it is the same TEXT the wave issues, but the worktree it names does not
exist, so what is measured is "how a reviewer told to look at these columns
answers a real diff", not a reviewer with the bundle's reports in front of it.

THE BOUND IS THE MEASUREMENT, NOT THE PASS.  Even a role that catches every
case bounds its true catch rate at ``one_sided_bounds(n, n)["lower"]``, which
for the shipped 12-case corpus is 77.9 %.  ``min_scored`` derives the smallest
corpus that could establish 90 % at all (29), so a run that cannot reach the
bar says so instead of reporting "PASSED" over a sample that never could.
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import re
import sys
import time

from . import compose, land

#: The gate's threshold: the catch rate the reviewers must reach before review
#: depth may drop (foundation gate H3).
THRESHOLD = 0.90


def roles() -> tuple[str, ...]:
    """The reviewer roles the wave runs, as ``compose`` names them."""
    return tuple(sorted(compose.REVIEW_FOCUS))


def min_scored(threshold: float = THRESHOLD, alpha: float = 0.05) -> int:
    """The smallest all-caught corpus whose 95 % lower bound clears ``threshold``.

    Derived from the product's own bound function rather than written down, so
    it moves if the bound does.  "Every case caught" is the best a corpus can
    show, so this is the minimum sample any run needs -- 29 at 90 %.
    """
    n = 1
    while land.one_sided_bounds(n, n, alpha)["lower"] < threshold:
        n += 1
    return n


def role_brief(role: str, base: str) -> str:
    """The brief ``role``'s reviewer gets in a wave, filled for ``base``.

    One text, from ``compose.reviewer_brief`` -- the function ``compose()``
    itself calls -- so a scored case is asked the question the wave asks.  A
    role the wave does not run raises, rather than being scored as something
    it is not.
    """
    run = f"recall-{base[:12]}"
    return compose.reviewer_brief(role, run=run, land_ref=run, base=base)


def load_corpus(directory) -> list[dict]:
    """A corpus directory's cases, in the same shape as the shipped ones.

    The directory is what ``scratch/extract_corpus.py --write`` produces: a
    ``manifest.json`` whose cases name their diff file beside it.  The cases are
    returned with an absolute ``diff`` path, so ``measure`` can read them
    without a second loader -- the shipped corpus is read by ``land``, and this
    reads an external one into the same shape rather than inventing a third.

    Raises rather than returning ``[]``: an empty corpus would score every
    role at 0/0 and read as "nothing failed", which is the fail-open shape this
    module exists to avoid.
    """
    from pathlib import Path

    root = Path(directory).expanduser().resolve()
    manifest = root / "manifest.json"
    if not manifest.is_file():
        raise FileNotFoundError(f"{manifest} does not exist")
    cases = json.loads(manifest.read_text())['cases']
    if not cases:
        raise ValueError(f"{manifest} lists no cases; a corpus with nothing in "
                         f"it measures nothing")
    for c in cases:
        c["diff"] = str((root / c["diff"]).resolve())
    return cases


def measure(model: str, *, ask=None, model_roles=None, cases=None) -> dict:
    """Every role against every corpus case, with bounds and a decision per role.

    ``cases`` is the population.  It defaults to ``land.corpus_cases()`` (the
    shipped corpus); a caller passes the real-defect corpus, whose manifest is
    the same shape, so the 20 defects and 6 controls are scored through this
    same path and not by a second scorer.  The population is a parameter
    precisely because a number measured on 12 cases must never be read as a
    number about 26.

    The ROW LOOP is ``land._score_cases`` -- the same one ``calibrate`` runs,
    so a case scored here and a case scored there mean the same thing,
    ``found_by`` cases are RUN and RECORDED (``counted: False``) instead of
    dropped, and an unanswered row blocks the pass exactly as it does in a
    pooled calibration.  What this module adds is the brief: ``brief_for``
    returns ``compose.reviewer_brief(role)``, the instruction the wave hands
    that reviewer, instead of the case's own stored brief.

    Output: ``{"model", "corpus_cases", "min_scored", "threshold", "calls",
    "corpus_digest", "roles": {role: decision}}``.  A decision is
    ``{"role", "scored", "ok", "meets", "reasons", "recall", "false_alarm",
    "bounds"}`` and ``meets`` is True only when nothing is named in
    ``reasons`` -- so a perfect run over a 12-case corpus reports
    ``meets: False`` and says why.
    """
    shipped = cases is None
    cases = land.corpus_cases() if shipped else cases
    wanted = list(model_roles or roles())
    ask = land.review_diff if ask is None else ask
    out = {"model": model, "corpus_cases": [c["id"] for c in cases],
           "min_scored": min_scored(), "threshold": THRESHOLD,
           "calls": 0, "roles": {}}
    # THE ROLE IS CHECKED BEFORE ANY CASE IS READ: a role the wave does not run
    # is a refusal, and it must not depend on whether a case happens to load
    # (an empty population would otherwise score a role that does not exist).
    for role in wanted:
        role_brief(role, "")
    for role in wanted:
        run = land._score_cases(
            model, cases,
            lambda c, r=role: role_brief(r, str(c.get("base_sha") or "")),
            ask)
        out["calls"] += run["calls"]
        out["roles"][role] = decide(role, run["rows"])
    # A DIGEST OF THE POPULATION THAT WAS ACTUALLY SCORED. The shipped corpus
    # has one already; an external population gets its own, over its cases'
    # content and the role briefs, so a stored result cannot be re-used for a
    # corpus that was edited underneath it. ``external:20-cases`` was not a
    # digest: two corpora of the same size shared it.
    out["corpus_digest"] = (land.corpus_digest() if shipped
                            else population_digest(cases, wanted))
    return out


def population_digest(cases: list[dict], wanted=None) -> str:
    """A content digest of an external population: the cases and the asking.

    What a recorded result must be keyed on: the cases (id, label, the files
    and mechanisms they are scored against), their diff BYTES, and the role
    briefs that asked the question. An id alone would let an edited diff keep
    the old number; a length would let two corpora of the same size share it.
    """
    h = hashlib.sha256()
    for case in cases:
        h.update(json.dumps(
            [case.get("id"), case.get("expect"),
             sorted(case.get("expect_files") or []),
             list(case.get("expect_claim") or []),
             list(case.get("expect_claim_any") or [])],
            sort_keys=True).encode())
        h.update(land.case_diff(case).encode("utf-8", "surrogateescape"))
    for role in (roles() if wanted is None else wanted):
        h.update(role_brief(role, "0" * 40).encode())
    return h.hexdigest()


def decide(role: str, rows: list[dict]) -> dict:
    """Whether ``rows`` establish that ``role`` meets the threshold, and why.

    A decision, not a filter. RECALL is measured over the POSITIVE rows (the
    cases that carry a defect) and the FALSE-ALARM RATE over the NEGATIVE ones
    (sound changes the maintainer labelled ``pass``), SEPARATELY, because
    pooling them makes a false alarm look like a recall miss: a reviewer that
    correctly refuses a defect and correctly passes a sound branch scored
    ``ok`` on both, so a role that refused every sound branch and missed a
    defect was indistinguishable from one that missed the defect alone -- and
    a role that found every defect while refusing every sound branch could
    clear the bar on a pooled count.

    The two halves are reported as two halves, and a corpus with no negatives
    at all is measured for recall and says in ``false_alarm["measured"]`` that
    its precision is unmeasured -- it does not silently substitute a pooled
    rate. (A population that has no sound control cannot establish the
    false-alarm rate either way; the field says so instead of inventing 0 %.)

    An UNANSWERED row is out of both rates (``calibration_bounds``' existing
    contract: an endpoint that did not answer is the gate's failure, not the
    reviewer's) and still BLOCKS, named: qualifying by not answering the hard
    cases is the laundering this separation must not enable.
    """
    bounds = land.calibration_bounds(rows)
    counted = [r for r in rows if r.get("counted", True)]
    answered = [r for r in counted if r["verdict"] != "unusable"]
    positives = [r for r in answered if r["expect"] == "refuse"]
    negatives = [r for r in answered if r["expect"] == "pass"]
    caught = sum(r["ok"] for r in positives)
    alarms = sum(not r["ok"] for r in negatives)
    unanswered = [r for r in counted if r["verdict"] == "unusable"]
    pb, nb = bounds["positives"], bounds["negatives"]
    need = min_scored()
    reasons: list[str] = []
    # NOTHING ANSWERED IS NOT A RECALL. A dead endpoint, a timeout or a reply
    # without a verdict object leaves every item unusable; there is no lower
    # bound to print and reporting 0.0 would be a measurement that never
    # happened. The run refuses instead: exit 2, the reason printed, nothing
    # recorded as a pass -- fail closed, at the layer that runs.
    if not answered:
        return {"role": role, "scored": 0, "ok": 0, "bounds": bounds,
                "recall": None, "false_alarm": None, "reasons": [
                    f"no answered item(s) for {role}: nothing was measured, so "
                    f"there is no recall to report (0 of {len(rows)} usable)"],
                "meets": False,
                "reason": f"no answered item(s) for {role}: nothing was "
                          f"measured, so there is no recall to report "
                          f"(0 of {len(rows)} usable)"}
    # A MISS is a finding about the reviewer and is named first, whatever the
    # sample size: naming the sample instead would blame the instrument for
    # something the reviewer did.
    if caught < len(positives):
        reasons.append(f"missed {len(positives) - caught} of {len(positives)} "
                       f"scored positive(s); recall bounds the catch rate at "
                       f"{100 * (pb['lower'] or 0.0):.1f} %")
    # A FALSE ALARM is a different finding: it is about precision, and it is
    # counted here over the negatives, never in the recall above.
    if alarms:
        reasons.append(f"false-alarmed on {alarms} of {len(negatives)} sound "
                       f"control(s); the false-alarm rate is at most "
                       f"{100 * (bounds['false_refuse_rate_at_most'] or 1.0):.1f} %")
    if not positives:
        reasons.append(f"no positive case was scored for {role}, so there is "
                       f"no recall to establish")
    # UNANSWERED ROWS BLOCK AND ARE NAMED: out of the rates, in the pass rule.
    if unanswered:
        reasons.append(
            f"{len(unanswered)} of {len(counted)} scored case(s) got no answer "
            f"({sum(r['expect'] == 'refuse' for r in unanswered)} positive, "
            f"{sum(r['expect'] == 'pass' for r in unanswered)} negative) and "
            f"block the pass: " + ", ".join(r["case"] for r in unanswered))
    # THE SAMPLE SIZE AND THE BOUND ARE ONE FACT, on the positives. "Every
    # positive caught" IS the best a corpus can show, so a bound below the
    # threshold can only mean the sample is too small: a separate
    # "caught all but still below" branch is unreachable and would be a dead
    # branch pretending to be a check.
    if positives and len(positives) < need:
        reasons.append(
            f"a perfect sweep of {len(positives)} positive(s) bounds recall at "
            f"{100 * land.one_sided_bounds(len(positives), len(positives))['lower']:.1f} %"
            f", so {need} positive cases are needed to establish "
            f"{100 * THRESHOLD:.0f} %")
    meets = not reasons
    reason = ("; ".join(reasons) if reasons else
              f"recall {caught}/{len(positives)} bounds the catch rate at "
              f"{100 * pb['lower']:.1f} %, false alarms {alarms}/{len(negatives)}, "
              f"clearing {100 * THRESHOLD:.0f} %")
    return {"role": role, "scored": len(answered), "ok": caught + len(negatives) - alarms,
            "bounds": bounds, "meets": meets, "reasons": reasons, "reason": reason,
            "recall": {"caught": caught, "of": len(positives),
                       "lower": pb["lower"]},
            "false_alarm": {"alarms": alarms, "of": len(negatives),
                            "rate_at_most": bounds["false_refuse_rate_at_most"],
                            "measured": bool(negatives)}}


def record(result) -> None:
    """Store one repeat SET in ``land``'s calibration file, under its own key.

    Input: one ``measure`` result (a set of ONE), or the LIST of them the
    repeats of one measurement produced. Output: exactly ONE entry per
    ``roles_key(model)``, holding every repeat's own decision under
    ``roles[role]["repeats"]`` plus ``n`` and the pooled summary -- the mean,
    min and max of the rate over the repeats and the product's own bound on
    the pooled counts. A list is written once, AT THE END of a repeat run:
    recorded per repeat instead, each repeat overwrote the entry before it
    (``record`` keeps one entry per key), and the store ended holding only
    the LAST repeat -- the spread the repeats exist to measure survived only
    on the console.

    The entry's pass is CONSERVATIVE for a set (two or more repeats): it
    meets only when every repeat met AND the pooled decision meets. Repeats
    over the same cases are not independent, so a good repeat must not
    outvote a bad one, and a pooled bound over a few imperfect samples must
    not clear a bar none of its repeats cleared.

    ``land.calibrate`` writes ``cache[model]`` -- the WHOLE record, for the
    pooled pass -- so a per-role result stored there was erased by the next
    pooled calibration of that model. The two live under different keys:
    ``roles:<model>`` here, ``<model>`` there. ``land``'s own ``review_gate``
    reads only ``<model>`` and ``pair:<a>+<b>``, so this adds a key it never
    asks for and takes none it does.

    FAILS CLOSED. An empty list, an item that is not a result, or a set whose
    measurements differ in model or corpus digest is a ``ValueError`` naming
    the mismatch, before anything is read or written: pooling two corpora or
    two models into one entry would print one number for two measurements.
    """
    if isinstance(result, dict):
        runs = [result]
    elif isinstance(result, (list, tuple)):
        runs = list(result)
    else:
        raise ValueError(f"record needs a measure result or a list of them, "
                         f"not {type(result).__name__}")
    if not runs:
        raise ValueError("record needs at least one measurement: an empty "
                         "set would be stored as a measurement that never "
                         "happened")
    if any(not isinstance(r, dict) for r in runs):
        bad = [i for i, r in enumerate(runs) if not isinstance(r, dict)]
        raise ValueError(f"record needs measure results; item(s) {bad} are "
                         f"{type(runs[bad[0]]).__name__}")
    model = runs[0]["model"]
    if any(r["model"] != model for r in runs):
        raise ValueError("a repeat set must measure ONE model, got: "
                         + ", ".join(sorted({str(r["model"]) for r in runs})))
    if any(r["corpus_digest"] != runs[0]["corpus_digest"] for r in runs):
        raise ValueError("a repeat set must measure ONE corpus: digests "
                         + ", ".join(sorted({str(r["corpus_digest"])[:12]
                                             for r in runs})) + " differ")
    cache = land._read_calibration()
    entry = cache.setdefault(roles_key(model), {})
    if not isinstance(entry, dict):
        entry = cache[roles_key(model)] = {}
    n_repeats = len(runs)
    entry["ts"] = time.time()
    entry["corpus_digest"] = runs[0]["corpus_digest"]
    entry["corpus_cases"] = list(runs[0]["corpus_cases"])
    entry["n"] = n_repeats
    stored = entry.setdefault("roles", {})
    # In ``roles()``'s order, not a set's: a set's iteration order varies with
    # the hashes, so two runs storing the same measurement wrote the entry's
    # roles in a different order and a reader taking "the first role" got a
    # different answer each time. Anything not one of the known roles follows
    # in sorted order, so the file is reproducible for any input.
    known = roles()
    first_run = runs[0]["roles"]
    for role in ([r for r in known if r in first_run]
                 + sorted(r for r in first_run if r not in known)):
        decisions = [run["roles"][role] for run in runs]
        stored[role] = (_one_repeat(decisions[0]) if n_repeats == 1 else
                        _pooled_decision(role, decisions))
    land._write_calibration(cache)


def _one_repeat(dec: dict) -> dict:
    """The stored form of a single repeat: the decision, plus ``n=1``, its
    one-value spread (``_shown_decision``) and its own result under
    ``repeats``, so one shape serves readers of sets and of single runs."""
    return {"ts": time.time(), "repeats": [dict(dec)], **_shown_decision(dec)}


def _pooled_decision(role: str, decisions: list[dict]) -> dict:
    """The stored form of a repeat set: every repeat, the spread, the pooled bound.

    The pooled pass is ``decide``'s OWN rule over synthetic rows whose counts
    are the sums of the repeats' counts -- the same predicate a single run is
    judged by (every positive caught, the sample big enough for the bound, no
    false alarm), applied to the pooled counts instead of one run's. The set
    meets only when this pooled decision meets AND every repeat met: repeats
    over the same cases are not independent, so a good repeat must not
    outvote a bad one, and a pooled bound over a few imperfect samples must
    not clear a bar none of its repeats cleared.
    """
    def pool(key: str, field: str, bound: str, ok_of_alarms: bool) -> dict:
        num = [int((d.get(key) or {}).get(field) or 0) for d in decisions]
        den = [int((d.get(key) or {}).get("of") or 0) for d in decisions]
        total_ok, total_n = ((sum(den) - sum(num), sum(den)) if ok_of_alarms
                             else (sum(num), sum(den)))
        b = land.one_sided_bounds(total_ok, total_n)
        edge = b["lower"] if not ok_of_alarms else (
            None if b["lower"] is None else 1.0 - b["lower"])
        return {**rate_spread([[a, o] for a, o in zip(num, den)]),
                "n": len(decisions),
                field: sum(num), "of": sum(den), bound: edge,
                "measured": bool(total_n)}

    recall = pool("recall", "caught", "lower", ok_of_alarms=False)
    false_alarm = pool("false_alarm", "alarms", "rate_at_most",
                       ok_of_alarms=True)
    rows = ([{"case": f"caught-{i}", "expect": "refuse", "ok": True,
              "counted": True, "verdict": "refuse"}
             for i in range(recall["caught"])]
            + [{"case": f"missed-{i}", "expect": "refuse", "ok": False,
                "counted": True, "verdict": "pass"}
               for i in range(recall["of"] - recall["caught"])]
            + [{"case": f"sound-{i}", "expect": "pass", "ok": True,
                "counted": True, "verdict": "pass"}
               for i in range(false_alarm["of"] - false_alarm["alarms"])]
            + [{"case": f"alarm-{i}", "expect": "pass", "ok": False,
                "counted": True, "verdict": "refuse"}
               for i in range(false_alarm["alarms"])])
    pooled = decide(role, rows)
    meets_all = all(d.get("meets") for d in decisions)
    reasons = list(pooled["reasons"])
    if not meets_all:
        reasons.append(f"{sum(1 for d in decisions if not d.get('meets'))} of "
                       f"{len(decisions)} repeat(s) did not meet on their own; "
                       f"a set meets only when every repeat met")
    return {"ts": time.time(), "n": len(decisions),
            "repeats": [dict(d) for d in decisions],
            "meets": pooled["meets"] and meets_all,
            "reason": "; ".join(reasons) if reasons else
                      f"recall {recall['caught']}/{recall['of']} over "
                      f"{len(decisions)} repeat(s), bounds "
                      f"{100 * (recall['lower'] or 0.0):.1f} %, clearing "
                      f"{100 * THRESHOLD:.0f} %",
            "reasons": reasons,
            "scored": sum(int(d.get("scored") or 0) for d in decisions),
            "ok": sum(int(d.get("ok") or 0) for d in decisions),
            "recall": recall, "false_alarm": false_alarm}


def rate_spread(pairs: list) -> dict:
    """One summary for a set of ``(numerator, denominator)`` rate pairs.

    Output: ``{"mean", "min", "max", "measured"}`` -- the rate's spread over
    the pairs, never just its mean, and every zero denominator skipped (an
    empty side of a corpus measures nothing). This is ``review_repeats``'s
    table function, lifted here because the stored entry needs the same
    numbers: one spread formula, not a second.

    The input that would break a careless version: a single pair where mean,
    min and max must all equal that rate -- the one-repeat case a stored
    entry shows.
    """
    values = [num / den for num, den in pairs if den]
    if not values:
        return {"mean": None, "min": None, "max": None, "measured": False}
    return {"mean": sum(values) / len(values), "min": min(values),
            "max": max(values), "measured": True}


def stored_recall(model: str):
    """A model's stored per-role measurement in one readable shape, or None.

    What a display or a report uses instead of indexing the entry by hand:
    every role decision carries ``n`` and the rate's spread, so the pooled
    value and the repeat count show together. An entry stored before repeat
    sets existed -- one decision per role, no ``n`` -- reads back as a set of
    ONE with its rates carried through; a model nobody measured is None, not
    an empty success. Fail closed, as this store's own reader does: an entry
    that is not an object, or one whose role decisions are not, returns None
    rather than a half-read record.
    """
    try:
        entry = land._read_calibration().get(roles_key(model))
    except Exception:  # an unreadable store is "unknown", never a clean read
        return None
    if not isinstance(entry, dict):
        return None
    roles = entry.get("roles")
    if not isinstance(roles, dict):
        return None
    shown = {"model": model, "n": entry.get("n"),
             "corpus_digest": entry.get("corpus_digest"), "roles": {}}
    for role, dec in roles.items():
        if not isinstance(dec, dict):
            return None
        shown["roles"][role] = _shown_decision(dec)
    if shown["n"] is None:
        shown["n"] = 1
    return shown


def _shown_decision(dec: dict) -> dict:
    """One stored role decision with ``n`` and its rate spreads filled in.

    Entries written by ``record`` already carry both; an entry from before
    this change carries neither, and its single rate gets a one-value spread
    (mean = min = max) and ``n = 1``, so readers written against the new
    shape cannot crash on old data.
    """
    out = dict(dec)
    out.setdefault("n", 1)
    for key, field in (("recall", "caught"), ("false_alarm", "alarms")):
        rate = dec.get(key)
        if not isinstance(rate, dict):
            continue
        rate = dict(rate)
        if "mean" not in rate:
            num, den = rate.get(field), rate.get("of")
            sp = rate_spread([[num or 0, den or 0]])
            rate["n"] = 1
            rate["mean"] = sp["mean"]
            rate["min"] = sp["min"]
            rate["max"] = sp["max"]
        out[key] = rate
    return out


def roles_key(model: str) -> str:
    """The calibration store's key for a model's PER-ROLE measurement.

    Not ``model``: that key holds ``land.calibrate``'s pooled record, which
    assigning a whole dict there replaces.
    """
    return "roles:" + model


def cost_estimate(diff_texts, brief_texts, n_roles: int | None = None) -> dict:
    """An ESTIMATE of what a live run costs.  Not a measurement.

    The token count is the product's own house estimator
    (``prompt_loader.estimate_tokens``), so a reported number and an enforced
    budget are the same currency; the completion budget per call is the one
    ``kit_chat`` actually sends (:data:`land.REVIEW_MAX_TOKENS`), and the
    call count includes the retries ``review_diff`` may make
    (:data:`land.REVIEW_ATTEMPTS`). An earlier version divided characters by
    four and assumed a 400-token answer: for a reasoning model that spends the
    whole budget before writing anything, that under-reported the run by more
    than an order of magnitude.
    """
    from delfin.agent import prompt_loader

    diffs = list(diff_texts)
    briefs = list(brief_texts)
    if n_roles is not None:
        briefs = briefs[:n_roles]
    prompt = sum(prompt_loader.estimate_tokens(d) for d in diffs) * len(briefs)
    prompt += sum(prompt_loader.estimate_tokens(b) for b in briefs) * len(diffs)
    calls = len(diffs) * len(briefs) * land.REVIEW_ATTEMPTS
    answer = land.REVIEW_MAX_TOKENS
    return {"calls": calls,
            "prompt_tokens_total": prompt,
            "prompt_tokens_per_call": (prompt // calls) if calls else 0,
            "answer_tokens_per_call": answer,
            "total_tokens": prompt + calls * answer,
            "basis": (f"{len(diffs)} diff(s) x {len(briefs)} brief(s) x "
                      f"{land.REVIEW_ATTEMPTS} attempt(s) = {calls} call(s); the "
                      f"prompt counted with prompt_loader.estimate_tokens and the "
                      f"completion budget is DELFIN_REVIEW_MAX_TOKENS "
                      f"({answer}): an estimate and an upper bound, not a "
                      f"measurement")}


def corpus_cost(cases: list[dict] | None = None, n_roles: int | None = None) -> dict:
    """What one live run over a corpus costs, from the corpus itself.

    An estimate, and it says so: ``cost_estimate`` carries the basis, and the
    texts counted here are the diffs and briefs this module would actually
    send.  ``main`` prints it before the first model call, so the cost of a
    run is known before it is paid.
    """
    cases = land.corpus_cases() if cases is None else cases
    wanted = roles() if n_roles is None else roles()[:n_roles]
    est = cost_estimate([land.case_diff(c) for c in cases],
                        [role_brief(r, "0" * 40) for r in wanted])
    est.update({"cases": len(cases), "roles": len(wanted)})
    return est


def module_repo() -> "object":
    """The checkout the corpus's commits are expected in.

    ``review_defects`` names commits of THIS repository and its items are
    replayed as ``git diff <base> <commit>``. Derived from this package's own
    location rather than from the working directory, so the verb answers the
    same wherever it is invoked, and overridable by a caller that has a
    different checkout.
    """
    from pathlib import Path

    return Path(land.__file__).resolve().parents[3]


@contextlib.contextmanager
def module_corpus(name: str = "delfin.agent.swarm.review_defects", repo=None):
    """A corpus MODULE's items as scored cases, defects and controls together.

    Input: the module NAME (dotted, or a short name under ``delfin.agent.swarm``)
    and optionally the checkout its commits live in. Output: a context manager
    yielding the case list; the temporary directory the defects' diffs are
    written into is removed when the block ends, including on an exception.

    A defect that names a ``diff`` is read from the shipped corpus by that
    name, like a control (``review_defects`` ships every one, so the verb
    works on a clone that never had the commits); a defect that carries only
    commits is materialised with ``git diff <base> <commit>``. The
    ``controls()`` carry a diff already in the shipped corpus, so they are
    read through ``land.case_diff`` like a shipped case and need no git. Both kinds go into the SAME population, because a
    recall over defects with no false-alarm denominator beside it is bought by
    refusing everything.

    A mechanism list is scored with ``expect_claim_any``: ``review_defects``
    says plainly that ANY one of its phrases is a catch, and scoring the list
    with ``expect_claim`` (every phrase) made a correct finding uncaught.

    FAILS CLOSED. A diff the module cannot produce -- a shipped one missing
    or not matching its recorded digest, or a commit this checkout cannot
    show -- is a REFUSAL, not a silently smaller population: ``unresolved()``
    names them, and a recall
    over a denominator nobody can see is not a measurement. A git that fails
    or is missing raises the same way -- never a traceback, never an empty
    corpus.
    """
    import importlib
    import tempfile
    from pathlib import Path

    qualified = name if "." in name else f"delfin.agent.swarm.{name}"
    try:
        mod = importlib.import_module(name)
    except ImportError:
        mod = importlib.import_module(qualified)
    # A CORPUS MODULE MUST CARRY ITS TWO LISTS. Anything importable satisfies
    # ``import_module``, so ``--corpus-module json`` (or a module that renamed
    # ``defects``) reached this line and raised ``AttributeError`` out of the
    # verb -- a traceback where the module owes a refusal a script can read,
    # and it happens before the first model call only by luck of the order.
    # The refusal names the module and both attributes it is missing.
    lacking = [a for a in ("defects", "controls") if not callable(getattr(mod, a, None))]
    if lacking:
        raise ValueError(f"{mod.__name__} is not a corpus module: it has no "
                         f"{' and no '.join(lacking)}()")
    repo = Path(repo) if repo is not None else module_repo()
    # A module is not required to carry ``unresolved`` -- but when it does, its
    # answer is used, because it is the one place that knows which commits it
    # names. Without it the per-defect diff below is the check instead.
    missing = (mod.unresolved(repo=repo)
               if hasattr(mod, "unresolved") else [])
    if missing:
        raise ValueError(f"{qualified} names commit(s) whose diff it cannot "
                         f"produce (a shipped diff missing or altered, or a "
                         f"commit this checkout cannot show): "
                         f"{', '.join(missing)}")
    with tempfile.TemporaryDirectory(prefix="rcal-corpus-") as tmp:
        cases = []
        for d in mod.defects():
            if d.get("diff"):
                # A diff the module SHIPS is read like a control, by name from
                # the corpus ``land`` has open; ``unresolved()`` above has
                # already refused a missing or altered one.
                cases.append({"id": d["id"], "kind": "defect",
                              "diff": d["diff"], "base_sha": d["base"],
                              "expect": "refuse", "role": d.get("role", ""),
                              "expect_files": list(d["files"]),
                              "expect_claim_any": list(d["mechanisms"])})
                continue
            done = land.git(["diff", d["base"], d["commit"]], repo, text=False)
            if done.returncode != 0:
                err = done.stderr
                raise ValueError(f"git diff {d['base']} {d['commit']} for "
                                 f"{d['id']} failed: "
                                 f"{err.decode('utf-8', 'replace')[:200].strip()}")
            path = Path(tmp) / f"{d['id']}.diff"
            path.write_text(done.stdout.decode("utf-8", "surrogateescape")
                            if isinstance(done.stdout, bytes) else done.stdout,
                            encoding="utf-8", errors="surrogateescape")
            cases.append({"id": d["id"], "kind": "defect",
                          "diff": str(path), "base_sha": d["base"],
                          "expect": "refuse", "role": d.get("role", ""),
                          "expect_files": list(d["files"]),
                          "expect_claim_any": list(d["mechanisms"])})
        for c in mod.controls():
            cases.append({"id": c["id"], "kind": "control", "diff": c["diff"],
                          "base_sha": "", "expect": "pass",
                          "expect_files": [], "expect_claim_any": []})
        if not cases:
            raise ValueError(f"{qualified} lists no items; a corpus with "
                             f"nothing in it measures nothing")
        yield cases


# --- recorded tiers: what a review tier SAID, scored on a hidden-answer set --
#
# ``measure`` asks a model now. A review tier that already ran -- the swarm's
# reviewers, the lander's self-check, the final review of a pull request --
# left its verdict and its findings behind, and the question for those is
# "of the defects the case set holds, how many did that tier name", asked of
# the record. The cases come through ``load_corpus`` (a manifest directory
# whose answers live outside the repository), the row loop is
# ``land._score_cases`` and the catch predicate ``land._case_caught``, so a
# recorded answer and a live one are scored by one rule. The only new piece
# is the ``ask``: it returns what the tier recorded instead of calling a model.

#: The verdicts a recorded row may carry. ``unusable`` means the tier's
#: answer for that case was not found; it is out of both rates and named.
RECORDED_VERDICTS = ("refuse", "pass", "unusable")

#: A file a prose report names, as the catch predicate compares it (by its
#: last path component). Extensions are the ones the repository's diffs carry.
_NAMED_FILE = re.compile(
    r"(?<![\w/.-])((?:[\w.-]+/)*[\w.-]+\.(?:py|md|ya?ml|toml|json|txt|"
    r"cfg|ini|sh|out|diff|tsv|csv))(?![\w-])")


def findings_from_text(text: str) -> list[dict]:
    """A prose review report as findings: one per passage that names a file.

    Input: the report text. Output: ``[{"file", "claim", "why_it_matters"}]``.
    A passage is a blank-line-separated block, and a list item, a table row
    or a heading starts a new one, so one finding's mechanism cannot be credited to a file
    another finding named. A passage naming two files gives one finding per
    file with the same claim. A passage that names no file gives none: the
    catch predicate needs the file, and guessing it would score a catch the
    report did not make.
    """
    from .review_verdict import report_passages

    out: list[dict] = []
    for claim in report_passages(text):
        for name in dict.fromkeys(_NAMED_FILE.findall(claim)):
            out.append({"file": name, "claim": claim, "why_it_matters": ""})
    return out


def load_recorded(path) -> list[dict]:
    """The recorded tier answers in ``path``: one JSON object per line.

    A row is ``{"case", "tier", "verdict", "findings" | "text", "model"?,
    "reports"?}``. ``findings`` is a list of ``{"file", "claim",
    "why_it_matters"?}``; a row that carries prose ``text`` instead is read
    with ``findings_from_text``. ``reports`` (``[{"role", "model", "text" |
    "findings"}]``, one per reviewer) is what ``score_recorded`` re-decides
    under a ``review_verdict`` rule; it is kept as recorded. A row may instead
    carry ``reviewer_models`` (``{role: model}``) beside the concatenated
    ``REVIEW <role>: ...`` reports in ``text``: the text is split per role
    (``review_verdict.split_reports``) and each part takes its role's model.

    FAILS CLOSED: a verdict outside ``RECORDED_VERDICTS``, a row without a
    case or tier, or a second row for one (tier, case) is a ``ValueError``
    naming the line -- two answers for one case would make the score depend
    on which one was read last.
    """
    from pathlib import Path

    rows: list[dict] = []
    seen: set = set()
    for n, line in enumerate(Path(path).expanduser().read_text().splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        row = json.loads(line)
        case, tier = str(row.get("case") or ""), str(row.get("tier") or "")
        if not case or not tier:
            raise ValueError(f"{path}:{n}: a recorded row needs a case and a tier")
        if row.get("verdict") not in RECORDED_VERDICTS:
            raise ValueError(f"{path}:{n}: verdict {row.get('verdict')!r} is not "
                             f"one of {', '.join(RECORDED_VERDICTS)}")
        if (tier, case) in seen:
            raise ValueError(f"{path}:{n}: a second answer for {case} in tier {tier}")
        seen.add((tier, case))
        findings = row.get("findings")
        if findings is None:
            findings = findings_from_text(row.get("text") or "")
        rows.append({"case": case, "tier": tier, "verdict": row["verdict"],
                     "model": str(row.get("model") or ""),
                     "findings": [{"file": str(f.get("file") or ""),
                                   "claim": str(f.get("claim") or ""),
                                   "why_it_matters": str(f.get("why_it_matters") or "")}
                                  for f in findings],
                     "reports": _reports_of(row)})
    if not rows:
        raise ValueError(f"{path} records no answer; nothing would be measured")
    return rows


def _reports_of(row: dict) -> list:
    """A recorded row's per-reviewer reports, given or split from its text."""
    if row.get("reports"):
        return list(row["reports"])
    models = row.get("reviewer_models")
    if not isinstance(models, dict):
        return []
    from .review_verdict import split_reports

    return [{"role": role, "model": str(models.get(role) or ""), "text": text}
            for role, text in split_reports(row.get("text") or "")]


#: How a recorded reviewer answer is decided. ``recorded``: the verdict the
#: tier recorded. ``reviewer``: re-decided from its ``reports`` -- blocked when
#: any one reviewer blocks under ``review_verdict.reviewer_verdict``.
#: ``bundle``: re-decided under ``review_verdict.bundle_verdict``, two model
#: families agreeing or one high/security finding.
RULES = ("recorded", "reviewer", "bundle")


def _decided(row: dict, case: dict, rule: str) -> dict:
    """``row`` with its verdict and findings re-decided under ``rule``.

    A row without ``reports`` keeps what it recorded: the rule decides what
    reviewers said, and a tier that recorded no reviewer reports has nothing
    for it to decide.
    """
    if rule == "recorded" or not row.get("reports"):
        return row
    from pathlib import Path

    from .review_verdict import bundle_verdict

    got = bundle_verdict(row["reports"], Path(case["diff"]).read_text(),
                         agreement=rule == "bundle")
    return {**row, "verdict": "refuse" if got["verdict"] == "block" else "pass",
            "findings": [{"file": f["file"], "claim": f.get("claim") or "",
                          "why_it_matters": ""} for f in got["findings"]]}


def score_recorded(cases: list[dict], recorded: list[dict], tiers=None,
                   rule: str = "recorded") -> dict:
    """Recall and false-alarm rate per review tier, from what each tier recorded.

    Input: the case set (``load_corpus``) and the recorded answers
    (``load_recorded``). Output: ``{"cases": n, "tiers": {tier: decision}}``
    where a decision is ``decide``'s, plus ``by_severity`` (caught/of over the
    positives, keyed by the case's ``severity``), ``missed`` (positive ids
    answered but not caught), ``false_alarms`` (control ids refused) and
    ``unrecorded`` (case ids the tier left no answer for).

    A case a tier never saw is scored ``unusable`` for that tier -- out of its
    rates and named -- never dropped and never a miss: a tier is not blamed
    for a diff it was not shown, and its denominator stays visible.

    ``rule`` is one of :data:`RULES`: the recorded verdict, or the verdict
    re-decided from the row's reviewer ``reports`` -- so the old rule and a
    new one are scored on the same answers by the same catch predicate.
    """
    if rule not in RULES:
        raise ValueError(f"rule {rule!r} is not one of {', '.join(RULES)}")
    by_id = {c["id"]: c for c in cases}
    by = {(r["tier"], r["case"]): _decided(r, by_id[r["case"]], rule)
          if r["case"] in by_id else r for r in recorded}
    wanted = list(tiers) if tiers else sorted({r["tier"] for r in recorded})
    out: dict = {"cases": len(cases), "tiers": {}}
    for tier in wanted:
        def ask(model, diff, case_id, tier=tier):
            got = by.get((tier, case_id))
            if got is None:
                return {"verdict": "unusable", "findings": [], "calls": 0,
                        "notes": "no recorded answer"}
            return {"verdict": got["verdict"], "findings": got["findings"],
                    "calls": 0, "notes": got["model"]}
        run = land._score_cases(tier, cases, lambda c: c["id"], ask)
        dec = decide(tier, run["rows"])
        sev: dict = {}
        for case, row in zip(cases, run["rows"]):
            if row["expect"] != "refuse" or row["verdict"] == "unusable":
                continue
            s = sev.setdefault(str(case.get("severity") or "unrated"),
                               {"caught": 0, "of": 0})
            s["of"] += 1
            s["caught"] += bool(row["ok"])
        dec["by_severity"] = sev
        dec["missed"] = [r["case"] for r in run["rows"] if r["expect"] == "refuse"
                         and r["verdict"] != "unusable" and not r["ok"]]
        dec["false_alarms"] = [r["case"] for r in run["rows"] if r["expect"] == "pass"
                               and r["verdict"] != "unusable" and not r["ok"]]
        dec["unrecorded"] = [r["case"] for r in run["rows"] if r["verdict"] == "unusable"]
        out["tiers"][tier] = dec
    return out


def first_pass_yield(rows: list[dict]) -> dict:
    """Per builder model: how many of its runs passed the final review first time.

    Input: ``[{"run", "models": [..], "first": "clean" | "defect"}]`` -- one row
    per run, ``first`` being the final review's verdict on the run's FIRST
    round. A run built by several models counts once for each of them.
    Output: ``{model: {"clean", "of", "rate", "lower"}}`` with the exact
    one-sided 95 % lower bound (``land.one_sided_bounds``).

    FAILS CLOSED on a ``first`` that is neither word and on a run named twice:
    a second row for one run would count its first pass twice.
    """
    seen: set = set()
    tally: dict = {}
    for row in rows:
        run, first = str(row.get("run") or ""), row.get("first")
        if first not in ("clean", "defect"):
            raise ValueError(f"run {run!r}: first-pass verdict {first!r} is not "
                             f"'clean' or 'defect'")
        if run in seen:
            raise ValueError(f"run {run!r} is named twice")
        seen.add(run)
        for model in dict.fromkeys(row.get("models") or ["unknown"]):
            t = tally.setdefault(str(model), {"clean": 0, "of": 0})
            t["of"] += 1
            t["clean"] += first == "clean"
    for t in tally.values():
        t["rate"] = t["clean"] / t["of"]
        t["lower"] = land.one_sided_bounds(t["clean"], t["of"])["lower"]
    return dict(sorted(tally.items()))


def _report_recorded(argv: list[str], out) -> int:
    """``--recorded FILE --corpus DIR [--yield FILE]``: score what tiers said."""
    def value(flag):
        i = argv.index(flag)
        if i + 1 >= len(argv):
            raise ValueError(f"{flag} needs a path")
        return argv[i + 1]
    try:
        if "--corpus" not in argv:
            raise ValueError("--recorded needs --corpus DIR, the case set it scores")
        cases = load_corpus(value("--corpus"))
        recorded = load_recorded(value("--recorded"))
        result = score_recorded(cases, recorded)
        if any(r["reports"] for r in recorded):
            for rule in RULES[1:]:
                again = score_recorded(cases, recorded, rule=rule)["tiers"]
                result["tiers"].update(
                    {f"{t}+{rule}": d for t, d in again.items()
                     if any(r["reports"] for r in recorded if r["tier"] == t)})
        yields = None
        if "--yield" in argv:
            from pathlib import Path
            yields = first_pass_yield(
                [json.loads(x) for x in Path(value("--yield")).read_text().splitlines()
                 if x.strip()])
    except (OSError, ValueError, KeyError) as exc:
        out(f"--recorded refused: {exc}")
        return 2
    out(f"{result['cases']} case(s), "
        f"{sum(c['expect'] == 'refuse' for c in cases)} with a defect, "
        f"{sum(c['expect'] == 'pass' for c in cases)} sound")
    for tier, dec in result["tiers"].items():
        rec, fa = dec["recall"] or {}, dec["false_alarm"] or {}
        out(f"  {tier:24s} recall {rec.get('caught', 0)}/{rec.get('of', 0)}"
            f" (lower {100 * (rec.get('lower') or 0.0):.1f} %)  false alarms "
            f"{fa.get('alarms', 0)}/{fa.get('of', 0)}  unrecorded "
            f"{len(dec['unrecorded'])}  by severity "
            + ", ".join(f"{k} {v['caught']}/{v['of']}"
                        for k, v in sorted(dec["by_severity"].items())))
    for model, t in (yields or {}).items():
        out(f"  first pass {model:32s} {t['clean']}/{t['of']} clean "
            f"(lower {100 * (t['lower'] or 0.0):.1f} %)")
    return 0


def main(argv=None, out=print) -> int:
    """``--check [MODEL ...]``: measure each role for the named models.

    Live: it calls models and records into the calibration store.  It is
    OPT-IN by construction -- nothing in the suite reaches it -- and it exits
    non-zero when any role fails to establish the threshold, so a script can
    gate on it without parsing prose.
    """
    argv = list(sys.argv[1:] if argv is None else argv)
    if "--recorded" in argv:
        return _report_recorded(argv, out)
    if "--check" not in argv:
        out("usage: --check [--corpus DIR] [--corpus-module NAME] [MODEL ...]  "
            "measure each reviewer role's recall\n"
            "       --recorded FILE --corpus DIR [--yield FILE]  score what each "
            "review tier recorded, and each builder model's first-pass yield")
        return 2
    # --corpus MODULE loads a corpus MODULE (review_defects by default): its 20
    # defects' diffs and its 6 sound controls are read from the shipped
    # corpus, all into ONE population sold through the
    # SAME measure() path as a --corpus directory -- one scorer, every corpus.
    module = None
    if "--corpus-module" in argv:
        i = argv.index("--corpus-module")
        module = "review_defects"
        if i + 1 < len(argv) and not argv[i + 1].startswith("-"):
            module = argv[i + 1]
            argv = argv[:i] + argv[i + 2:]
        else:
            argv = argv[:i]
    # --corpus DIR points at an external corpus (scratch/extract_corpus.py
    # --write); its cases go through the SAME measure() path as the shipped
    # ones, because two scorers would be two answers to one question.
    cases = None
    if "--corpus" in argv:
        i = argv.index("--corpus")
        if i + 1 >= len(argv):
            out("--corpus needs a directory")
            return 2
        try:
            cases = load_corpus(argv[i + 1])
        except (OSError, ValueError, KeyError) as exc:
            out(f"--corpus refused: {exc}")
            return 2
        argv = argv[:i] + argv[i + 2:]
    with contextlib.ExitStack() as stack:
        if module is not None:
            try:
                cases = stack.enter_context(module_corpus(module))
            except (ImportError, OSError, ValueError, KeyError) as exc:
                out(f"--corpus-module refused: {exc}")
                return 2
            out(f"{module}: {len(cases)} case(s), "
                f"{sum(c['expect'] == 'refuse' for c in cases)} defect(s), "
                f"{sum(c['expect'] == 'pass' for c in cases)} sound control(s)")
        return _measure_models(argv, cases, out)


def _measure_models(argv: list[str], cases, out) -> int:
    """The model loop ``main`` runs: estimate, measure, record, refuse or pass."""
    check_at = argv.index("--check")
    models = [a for a in argv[check_at + 1:] if not a.startswith("-")]
    if not models:
        out("--check needs at least one model id; a role's recall is a "
            "property of a model answering its brief")
        return 2
    rc = 0
    for model in models:
        # Printed BEFORE the first call, from the corpus actually on disk: a
        # live run's cost is a fact about the diffs and the roles, not a guess.
        est = corpus_cost(cases)
        out(f"{model}: {est['calls']} call(s) over {est['cases']} case(s) x "
            f"{est['roles']} role(s), ~{est['total_tokens']} tokens for one model "
            f"({est['basis']})")
        result = measure(model, cases=cases)
        record(result)
        out(f"{model} on {len(result['corpus_cases'])} case(s) "
            f"({result['min_scored']} needed for {100 * result['threshold']:.0f} %):")
        for role, dec in result["roles"].items():
            out(f"  {role:10s} {'MEETS' if dec['meets'] else 'below'}  {dec['reason']}")
            rc = rc or (0 if dec["meets"] else 1)
    return rc
