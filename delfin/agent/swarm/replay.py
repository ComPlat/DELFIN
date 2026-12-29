"""The reviewer replayed over the defect corpus that shipped past it, with its cost.

The swarm's own reviewer passed merged pull requests that a retrospective
deep review then found real defects in. The corpus that holds them is already
on main -- ``review_defects`` (38 defects, 6 controls, every diff shipped in
``review_corpus.tar.gz`` with a recorded digest) -- and so is the scorer that
judges answers against it: ``review_recall.module_corpus`` builds the
population, ``land._score_cases`` is the one row loop, ``land._case_caught``
the one catch predicate. This module adds exactly ONE thing: the corpus is
replayed through the GATE's own ask (``land.review_diff``, under
``land.REVIEW_SYSTEM``, the instruction the landing gate uses -- not a role's
brief), ``repeats`` times per model, and the cost of the replay is printed
BEFORE the first call and recorded beside the result.

Why a replay and not another scorer. ``land.calibrate`` asks its question over
cases written while looking at the instruction; ``review_recall`` asks it
under a role's brief. Neither answers "how does the instrument the landing
gate actually runs perform on the defects that shipped past it, and what does
asking cost". The row loop, the catch predicate and the population are NOT
re-implemented here -- a second scorer is a second answer -- so the numbers
below mean the same thing the gate's numbers mean.

A refusal of a sound control is a FALSE FINDING and is reported beside the
recall, because recall alone is bought by refusing everything. An unanswered
row (``verdict: unusable``) is an abstention: counted, named, kept OUT of both
rates -- an endpoint that stopped answering did not read the code.

FAILS CLOSED. A corpus that will not load, a ``--repeats`` outside
``1..REPEATS_MAX``, or a missing ``--check`` is a refusal with its reason and
exit 2, never a table over fewer cases than it claims. The cap is not a
threshold a run can cross: it IS the worst case the run can ask (items x
models x repeats x the gate's retry policy), so the run is bounded by the
same arithmetic, and the cap is printed before the first call and recorded
beside the requests used, so a person sees the usage against the bound.

Entry point::

    delfin-agent swarm wave recall --replay MODEL [MODEL ...] --check
        [--repeats N]

which routes here; ``python -m delfin.agent.swarm.replay --check ...`` is the
same act by another spelling, and ``main`` is the boundary both pass through.
"""

from __future__ import annotations

import sys
import time

from . import land, review_defects, review_recall, review_repeats

#: The cap on repeats: a ceiling so a typo (``--repeats 300``) is refused
#: instead of paid for. NOT a second copy: review_repeats owns this bound and
#: the refusal text, so the two live verbs cannot drift apart and quote
#: different ceilings for the same flag.
REPEATS_MAX = review_repeats.REPEATS_MAX
#: Default repeats: three, so one queue hiccup is not a miss and one lucky
#: answer is not a catch. Changing it changes the instrument. Bound to the
#: same source for the same reason.
DEFAULT_REPEATS = review_repeats.REPEATS_DEFAULT

#: The brief a historical diff gets. There is no task brief in the history,
#: so the case's own id is used under one fixed sentence -- identical on every
#: item, derived from the corpus rather than invented per diff.
BRIEF_PREAMBLE = (
    "This is a merged pull request of this repository, replayed. The task "
    "brief its author was given is not available; the item is:\n\n")

#: One line of model text, safe for a terminal: ESC and every other C0/C1
#: control character removed (CR/LF folded to a space), so a model reply that
#: forges terminal control cannot rewrite the lines a person reads below it.
#: Deliberately NOT ``episodes._one_line``, which collapses whitespace but
#: keeps ESC and CR (read at delfin/agent/episodes.py:54): a different
#: contract, and that helper is private to the episode store. The one text
#: a person reads back from a run that this module did not build itself is
#: the model id (``--check`` takes it from argv), which is scrubbed here.
def _scrub_for_terminal(text: str) -> str:
    import re
    return re.sub(r"[\x00-\x1f\x7f-\x9f]", " ", str(text or "")).strip()


def brief_for(case: dict) -> str:
    """The gate-style brief for one corpus case: preamble plus the item id."""
    return BRIEF_PREAMBLE + str(case.get("id") or "") + "\n"


def _store():
    """Where the replay record is written; read at call time so a test can
    redirect ``land.ROOT`` and the store follows."""
    return land.ROOT / "review_replay.json"


def max_requests(models: list, repeats: int) -> int:
    """The arithmetic cap: items x models x repeats x the gate's own retry
    policy (``land.REVIEW_ATTEMPTS``), from the corpus itself.

    Defined from the corpus, so adding an item raises the cap by itself and a
    stale constant cannot silently truncate a replay. The retry factor is
    ``review_diff``'s worst case: it may ask the same model about the same
    diff twice, and the cap must cover the instrument as it is, not an
    idealised single-attempt version of it.
    """
    items = len(review_defects.defects()) + len(review_defects.controls())
    return items * len(models) * max(1, repeats) * land.REVIEW_ATTEMPTS


def run(models: list, *, repeats: int = DEFAULT_REPEATS, out=print,
        write: bool = True) -> dict:
    """Replay every corpus item against every model, ``repeats`` times.

    Output: ``{"models": {m: {"recall", "caught", "positives", "controls",
    "false_findings", "abstentions", "requests", "rows"}}, "repeats",
    "requests", "cap", "corpus_digest", "review_system_chars"}``. The ask is
    ``land.review_diff`` -- the gate's own question under the gate's own
    instruction -- so this measures the instrument that lands branches.
    """
    from . import review_recall as rr
    models = list(models)
    with rr.module_corpus("review_defects") as cases:
        positives = sum(1 for c in cases if c["expect"] == "refuse")
        cap = max_requests(models, repeats)
        runs = {m: [] for m in models}
        calls = {m: 0 for m in models}
        for m in models:
            for _ in range(max(1, int(repeats))):
                scored = land._score_cases(m, cases, brief_for, land.review_diff)
                runs[m].extend(scored["rows"])
                calls[m] += scored["calls"]
        out_ = {}
        for m in models:
            rows = runs[m]
            pos = [r for r in rows if r["expect"] == "refuse" and r["counted"]]
            ctl = [r for r in rows if r["expect"] == "pass" and r["counted"]]
            caught = sum(1 for r in pos if r["ok"])
            out_[m] = {
                "recall": (caught / len(pos)) if pos else None,
                "caught": caught, "positives": len(pos),
                "controls": len(ctl),
                "false_findings": sum(1 for r in ctl
                                      if r["verdict"] == "refuse"),
                "abstentions": sum(1 for r in rows
                                   if r["verdict"] == "unusable"),
                "requests": calls[m],
                "rows": rows,
            }
        record = {
            "ts": time.time(),
            "iso": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            "repeats": repeats,
            "models": out_,
            "requests": sum(calls.values()),
            "cap": cap,
            "corpus_digest": rr.population_digest(cases),
            "review_system_chars": len(land.REVIEW_SYSTEM),
        }
        if write:
            from delfin.agent.state_file import write_json_atomic
            write_json_atomic(_store(), record, indent=1)
    return record


def summary(record: dict) -> list:
    """The record as the lines a person reads: recall beside its cost."""
    lines = []
    for model, got in sorted((record.get("models") or {}).items()):
        recall = got["recall"]
        lines.append(
            f"{_scrub_for_terminal(model)}: recall {got['caught']}/{got['positives']}"
            + (" (n/a)" if recall is None else f" ({100.0 * recall:.1f} %)")
            + f", false findings {got['false_findings']}/{got['controls']}, "
            f"abstentions {got['abstentions']}, {got['requests']} request(s)")
    lines.append(f"requests used: {record.get('requests')} of cap "
                 f"{record.get('cap')}; instruction "
                 f"{record.get('review_system_chars')} chars")
    return lines


def _parse(argv: list):
    """``--check [--repeats N] MODEL ...`` or ``(None, refusal)``."""
    if "--check" not in argv:
        return None, ("usage: --check [--repeats N] MODEL [MODEL ...]  replay "
                      "the shipped defect corpus against the gate's reviewer "
                      "and report recall beside cost; --repeats calls models, "
                      "so it is opt-in with --check")
    argv = list(argv)
    argv.remove("--check")
    repeats = DEFAULT_REPEATS
    if "--repeats" in argv:
        i = argv.index("--repeats")
        if i + 1 >= len(argv):
            return None, "--repeats needs a number"
        try:
            repeats = int(argv[i + 1])
        except ValueError:
            return None, f"--repeats needs a whole number, not {argv[i+1]!r}"
        if not 1 <= repeats <= REPEATS_MAX:
            return None, (f"--repeats must be between 1 and {REPEATS_MAX}, "
                          f"not {repeats}")
        argv = argv[:i] + argv[i + 2:]
    models = [a for a in argv if not a.startswith("--")]
    if not models:
        return None, ("--check needs at least one model id; a replay is a "
                      "property of a model answering the gate's question")
    return {"repeats": repeats, "models": models}, None


def main(argv=None, out=print) -> int:
    """``--check [--repeats N] MODEL ...``: measure, print, record.

    Live: it calls models and writes the record, so it is OPT-IN by
    construction with the same word the one-shot scorer requires. Exit 0 when
    it ran, 2 for a refusal. The cost is printed BEFORE the first call, from
    the corpus on disk.
    """
    argv = list(sys.argv[1:] if argv is None else argv)
    opts, refusal = _parse(argv)
    if opts is None:
        out(refusal)
        return 2
    models, repeats = opts["models"], opts["repeats"]
    try:
        with review_recall.module_corpus("review_defects") as cases:
            diffs = [land.case_diff(c) for c in cases]
            est = review_recall.cost_estimate(diffs, [brief_for(cases[0])],
                                              n_roles=1)
            cap = max_requests(models, repeats)
        need = est["calls"] * repeats
        out(f"{len(cases)} case(s), {len(models)} model(s), {repeats} "
            f"repeat(s): up to {est['calls'] * repeats} request(s), cap "
            f"{cap}")
    except (ImportError, OSError, ValueError, KeyError) as exc:
        out(f"the corpus refused: {exc}")
        return 2
    record = run(models, repeats=repeats, out=out, write=True)
    for line in summary(record):
        out(line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())