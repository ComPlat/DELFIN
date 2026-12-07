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
* ``land._case_caught`` decides "refused, about a file the case is about, and
  said the thing" -- the same predicate ``--calibrate`` scores with, so a case
  scored here and a case scored there mean the same thing;
* ``land.calibration_bounds`` and ``land.one_sided_bounds`` give the exact
  Clopper-Pearson bounds;
* ``land.corpus_cases`` is the population, and ``land.REVIEW_CALIBRATION`` is
  where a live measurement is recorded, so the existing freshness and
  corpus-digest rules apply without a second store.

WHAT THIS DOES NOT CLAIM.  A corpus case is a pull-request diff scored as a
whole (``manifest["unit"]``), and it is scored for the role even where the
defect it carries is not in that role's focus.  That is the strict reading --
a reviewer held only to its own column would score well by looking at a third
of the diff -- but it means a role's number here is a LOWER bound on what it
would find when its own focus is what it is asked for.

THE BOUND IS THE MEASUREMENT, NOT THE PASS.  Even a role that catches every
case bounds its true catch rate at ``one_sided_bounds(n, n)["lower"]``, which
for the shipped 12-case corpus is 77.9 %.  ``min_scored`` derives the smallest
corpus that could establish 90 % at all, so a run that cannot reach the bar
says so instead of reporting "PASSED" over a sample that never could.
"""

from __future__ import annotations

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


def review_for_role(model: str, role: str, diff: str, *, base: str,
                    ask=None) -> dict:
    """Ask ``model`` as ``role`` for a verdict on ``diff``.

    ``ask`` defaults to the product's ``land.review_diff``; a caller passes
    its own only to answer deterministically, and it is called with the same
    three arguments the live path uses, so the fake cannot take a route the
    real ask does not have.
    """
    ask = land.review_diff if ask is None else ask
    return ask(model, diff, role_brief(role, base))


def _read_diff(name: str) -> str:
    """One case's diff: from the shipped corpus, or from an external directory.

    Tested by value: an absolute path (what ``load_corpus`` writes) is read from
    disk; a bare name is read from the corpus ``land`` has open.  One read, so
    an external corpus and the shipped one cannot drift into two behaviours.
    """
    from pathlib import Path

    if Path(name).is_absolute():
        return Path(name).read_text(errors="surrogateescape")
    return land._corpus_read(name).decode()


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
    import json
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
    the same shape, so the 21 defects are scored through this same path and
    not by a second scorer.  The population is a parameter precisely because
    a number measured on 12 cases must never be read as a number about 21.

    Output: ``{"model", "corpus_cases", "min_scored", "threshold", "calls",
    "roles": {role: decision}}``.  A decision is
    ``{"role", "scored", "ok", "bounds", "meets", "reason"}`` where ``meets``
    is True only when the SCORED set is large enough for the bound to clear the
    threshold and every scored case was caught -- so a perfect run over a
    12-case corpus reports ``meets: False`` and says why.
    """
    shipped = cases is None
    cases = land.corpus_cases() if shipped else cases
    wanted = list(model_roles or roles())
    out = {"model": model, "corpus_cases": [c["id"] for c in cases],
           "min_scored": min_scored(), "threshold": THRESHOLD,
           "calls": 0, "roles": {}}
    # Only the shipped corpus has a digest the calibration store keys on; an
    # external corpus is recorded under its own population and says so.
    out["corpus_digest"] = land.corpus_digest() if shipped else \
        f"external:{len(cases)}-cases"
    for role in wanted:
        rows = []
        for case in cases:
            if not land.scores_for(case, model):
                continue
            diff = _read_diff(case["diff"])
            res = review_for_role(model, role, diff, base=case["base_sha"],
                                  ask=ask)
            out["calls"] += res["calls"]
            ok, _why = land._case_caught(case, res)
            rows.append({"case": case["id"], "expect": case["expect"],
                         "verdict": res["verdict"], "ok": ok,
                         "counted": True})
        out["roles"][role] = decide(role, rows)
    return out


def decide(role: str, rows: list[dict]) -> dict:
    """Whether ``rows`` establish that ``role`` meets the threshold, and why.

    A decision, not a filter: an insufficient sample and a missed case are
    different failures and are named differently, because only the second is
    a finding about the reviewer.
    """
    bounds = land.calibration_bounds(rows)
    scored = [r for r in rows if r.get("counted", True)]
    answered = [r for r in scored if r["verdict"] != "unusable"]
    ok = sum(r["ok"] for r in answered)
    lower = bounds["positives"]["lower"]
    need = min_scored()
    # NOTHING ANSWERED IS NOT A RECALL. A dead endpoint, a timeout or a
    # reply without a verdict object leaves every item unusable; there is no
    # "lower" bound to print (the bounds call returns None with nothing
    # scored) and computing one from an empty population would be a crash,
    # and reporting 0.0 would be a measurement that never happened. The run
    # refuses instead: exit 2, the reason printed, nothing recorded as a
    # pass -- fail closed, at the layer that runs.
    if not answered:
        return {"role": role, "scored": 0, "ok": 0, "bounds": bounds,
                "meets": False,
                "reason": f"no answered item(s) for {role}: nothing was "
                          f"measured, so there is no recall to report "
                          f"(0 of {len(rows)} usable)"}
    # A MISS is reported first, and is a finding about the reviewer: it holds
    # whatever the sample size, and naming the sample size instead would blame
    # the instrument for something the reviewer did. Measured by scoring the
    # real-defect corpus with a fake that catches nothing: the reason said
    # "a perfect sweep of 21 bounds the catch rate at 0.0 %", which is both
    # the wrong branch and a false sentence -- 0/21 is not a perfect sweep.
    if ok < len(answered):
        meets, reason = False, (
            f"missed {len(answered) - ok} of {len(answered)} scored case(s); "
            f"lower bound {100 * lower:.1f} % on the catch rate")
        if len(answered) < need:
            reason += (f". The sample could not establish {100 * THRESHOLD:.0f} % "
                       f"either: a perfect sweep of {len(answered)} bounds it at "
                       f"{100 * land.one_sided_bounds(len(answered), len(answered))['lower']:.1f} %, "
                       f"so {need} cases are needed")
    elif len(answered) < need:
        meets, reason = False, (
            f"caught all {len(answered)} scored case(s), which bounds the catch "
            f"rate at {100 * lower:.1f} %, so {need} cases are needed to "
            f"establish {100 * THRESHOLD:.0f} %")
    elif lower < THRESHOLD:
        meets, reason = False, (
            f"caught {ok}/{len(answered)}, lower bound {100 * lower:.1f} % "
            f"is below {100 * THRESHOLD:.0f} %")
    else:
        meets, reason = True, (
            f"caught {ok}/{len(answered)}, lower bound "
            f"{100 * lower:.1f} % clears {100 * THRESHOLD:.0f} %")
    return {"role": role, "scored": len(answered), "ok": ok,
            "bounds": bounds, "meets": meets, "reason": reason}


def record(result: dict) -> None:
    """Store a measurement in ``land``'s calibration file, per role.

    Reuses the existing store and the existing per-model record, adding the
    roles under their own key so a pooled ``--calibrate`` result and a
    per-role one never overwrite each other.
    """
    cache = land._read_calibration()
    rec = cache.setdefault(result["model"], {})
    if not isinstance(rec, dict):
        rec = cache[result["model"]] = {}
    rec.setdefault("roles", {})
    for role, dec in result["roles"].items():
        rec["roles"][role] = {"ts": time.time(), "meets": dec["meets"],
                              "reason": dec["reason"],
                              "scored": dec["scored"], "ok": dec["ok"],
                              "corpus_digest": result["corpus_digest"]}
    land._write_calibration(cache)


def cost_estimate(diff_chars: int, brief_chars: int, cases: int,
                  n_roles: int = 4) -> dict:
    """An ESTIMATE of what a live run costs.  Not a measurement.

    ~4 characters per token is the usual rough figure for English and code, and
    the reviewer's answer is a few hundred tokens; both are assumptions and are
    labelled as such in the returned dict, so a report cannot quote the number
    without its basis.
    """
    calls = cases * n_roles
    prompt_tokens = (diff_chars + brief_chars) // 4
    answer_tokens = 400
    return {"calls": calls,
            "prompt_tokens_per_call": prompt_tokens,
            "answer_tokens_per_call": answer_tokens,
            "total_tokens": calls * (prompt_tokens + answer_tokens),
            "basis": "~4 chars/token and a ~400-token answer: an estimate, "
                     "not a measurement"}


def corpus_cost(cases: list[dict] | None = None, n_roles: int | None = None) -> dict:
    """What one live run over the SHIPPED corpus costs, from the corpus itself.

    An estimate, and it says so: ``cost_estimate`` carries the basis, and the
    character counts here are read from the diffs and briefs this module would
    actually send.  ``main`` prints it before the first model call, so the cost
    of a run is known before it is paid.
    """
    cases = land.corpus_cases() if cases is None else cases
    wanted = roles() if n_roles is None else roles()[:n_roles]
    diff_chars = sum(len(_read_diff(c["diff"])) for c in cases)
    brief_chars = sum(len(role_brief(r, "0" * 40)) for r in wanted)
    est = cost_estimate(diff_chars // max(len(cases), 1),
                        brief_chars // max(len(wanted), 1),
                        len(cases), n_roles=len(wanted))
    est.update({"cases": len(cases), "roles": len(wanted)})
    return est


def main(argv=None, out=print) -> int:
    """``--check [MODEL ...]``: measure each role for the named models.

    Live: it calls models and records into the calibration store.  It is
    OPT-IN by construction -- nothing in the suite reaches it -- and it exits
    non-zero when any role fails to establish the threshold, so a script can
    gate on it without parsing prose.
    """
    argv = list(sys.argv[1:] if argv is None else argv)
    if "--check" not in argv:
        out("usage: --check [--corpus DIR] [--corpus-module NAME] [MODEL ...]  "
            "measure each reviewer role's recall")
        return 2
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
    if "--corpus-module" in argv:
        # The stored 21-defect corpus (delfin/agent/swarm/review_defects.py,
        # from the 2026-12-06 deep reviews). Each item's diff is materialised
        # from git (base..commit) into a temp file so it reaches the SAME
        # measure() path as a --corpus directory -- one scorer, every corpus.
        i = argv.index("--corpus-module")
        if i + 1 >= len(argv):
            out("--corpus-module needs a module name")
            return 2
        try:
            import subprocess
            import tempfile
            from pathlib import Path

            from . import review_defects as corpus_mod
            tmpdir = tempfile.mkdtemp(prefix="rcal-corpus-")
            cases = []
            for d in corpus_mod.defects():
                diff = subprocess.run(
                    ["git", "diff", d["base"], d["commit"]],
                    capture_output=True, text=True, check=True).stdout
                path = Path(tmpdir) / f"{d['id']}.diff"
                path.write_text(diff)
                cases.append({"id": d["id"], "diff": str(path.resolve()),
                              "base_sha": d["base"], "expect": "refuse",
                              "expect_files": list(d["files"]),
                              "expect_claim": list(d["mechanisms"])})
        except (ImportError, KeyError, ValueError) as exc:
            out(f"--corpus-module refused: {exc}")
            return 2
        argv = argv[:i] + argv[i + 2:]
    models = [a for a in argv[argv.index("--check") + 1:] if not a.startswith("-")]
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
