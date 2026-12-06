"""Measure a swarm reviewer's RECALL on the defects a deep review found.

The landing gate's reviewer is calibrated on "does it refuse a bad branch"
(``land.calibrate``). The swarm's own reviewers -- ``zz-rev-behaviour``,
``-tests``, ``-safety``, ``-claims`` -- were never measured on anything, and
the question the foundation gate asks is a different one: of the defects that
were REALLY there, how many did a reviewer name? That is recall, and it needs
a corpus of defects whose verdict is known (``review_defects``) and a scorer
that cannot be talked into a catch.

WHAT A CATCH IS. A finding counts, for one item, only when it names one of
the item's files AND one of the item's mechanism phrases. Both are required:
a file alone is a reviewer that commented on the right module for the wrong
reason, a phrase alone is a reviewer that used the vocabulary somewhere else
entirely. This is the same shape ``land.verified_findings`` uses -- a claim
about a file and a line the diff actually shows -- and it is written here
rather than reused because that one asks whether a line EXISTS in the diff
and this one asks whether the reviewer NAMED the mechanism.

THE SAME PROMPT, NOT A COPY. ``runner_brief`` calls
``compose.reviewer_brief``, the function ``compose()`` itself calls to build
every ``zz-rev-*`` member's turn. A measurement run against a copy of the
brief would drift from the prompt the members actually get on the first edit
to either.

TWO MODES, AND ONLY ONE OF THEM RUNS IN CI.

* ``fake`` -- a scripted reviewer. It is deterministic, it needs no endpoint
  and no key, and it exists to prove the SCORING: that a named mechanism
  scores a catch, that an unnamed one does not, that a refusal on a control
  scores a false alarm, and that an unanswered item abstains instead of
  counting as a miss. It says nothing about any model, and the report says
  so in as many words.
* ``live`` -- opt-in per model, with repeats, through ``land.review_diff``
  so the retry behaviour and the token budget are the gate's own. It is
  never reached from a test: ``run`` refuses ``live`` when ``DELFIN_
  REVIEW_RECALL_LIVE`` is unset, so a test that tried it would fail rather
  than spend somebody's quota.

AN UNANSWERED ITEM IS NOT A MISS. A dead endpoint, a timeout or a reply that
carries no verdict object leaves the item UNANSWERED. Scoring it as
``caught=False`` reports "the reviewer caught nothing" when in fact nothing
was measured -- the same defect ``land.calibration_bounds`` was fixed for on
2026-12-04. Recall is computed over ANSWERED items, the answered count is
reported beside it, and a run with no answered items reports no recall at
all rather than 0.0.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path


#: The reviewer roles the swarm composes, in ``compose.REVIEW_FOCUS`` order.
#: Kept as a tuple here because a recall is reported PER ROLE and a role the
#: corpus does not cover must be visible as a zero denominator, not omitted.
ROLES = ("behaviour", "tests", "safety", "claims")


class RecallError(RuntimeError):
    """A measurement that cannot be made, said out loud."""


# --- the prompt -------------------------------------------------------------


def runner_brief(role: str, *, land_ref: str = "HEAD", base: str = "origin/main") -> str:
    """The brief a ``zz-rev-<role>`` member is given -- the product's own.

    Delegates to :func:`compose.reviewer_brief` so this cannot drift from the
    prompt the members get. ``land_ref`` defaults to ``HEAD`` because a
    replayed diff is not on a wave branch; it only affects a sentence naming
    the member's worktree, which the scorer never reads.
    """
    from . import compose

    if role not in compose.REVIEW_FOCUS:
        raise RecallError(f"{role!r} is not a reviewer role "
                          f"({', '.join(compose.REVIEW_FOCUS)})")
    return compose.reviewer_brief(role, land_ref=land_ref, base=base)


# --- reading the item's diff -----------------------------------------------


def diff_for(item: dict, repo=None) -> str:
    """The diff the reviewer would have been shown for ``item``.

    A defect item is replayed from ``git diff <base> <commit>``; a control is
    read from the shipped corpus archive. Raises :class:`RecallError` with
    the reason rather than returning "", because an empty diff scored as a
    miss is a measurement of nothing.
    """
    if item["kind"] == "control":
        return _shipped_diff(item["diff"])
    cmd = ["git", "diff", f"{item['base']}", item["commit"]]
    r = subprocess.run(cmd, cwd=str(repo) if repo else None,
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RecallError(f"{item['id']}: {item['base']}..{item['commit']} "
                          f"cannot be shown ({r.stderr.strip()[:160]})")
    if not r.stdout.strip():
        raise RecallError(f"{item['id']}: the range is empty")
    return r.stdout


def _shipped_diff(name: str) -> str:
    """One diff file from the shipped calibration corpus."""
    from . import land

    try:
        return land._corpus_read(name).decode("utf-8", "replace")
    except Exception as exc:  # noqa: BLE001 - the reason is the result
        raise RecallError(f"the shipped corpus has no {name}: {exc}") from exc


def too_big(diff: str) -> str:
    """The gate's own refusal for a diff it will not send, or "".

    A replay that sent a diff ``review_gate`` refuses measures a diff the
    gate would never review, so the item is excluded with this reason rather
    than scored.
    """
    from . import land

    if len(diff or "") > land.MAX_REVIEW_DIFF:
        return (f"{len(diff)} characters is over the gate's "
                f"{land.MAX_REVIEW_DIFF}: the gate refuses this diff before "
                "any reviewer is asked")
    return ""


# --- scoring ----------------------------------------------------------------


def _names_a_file(finding: dict, item: dict) -> bool:
    """Whether ``finding`` names one of the item's files, by path suffix."""
    where = str(finding.get("file") or finding.get("where") or "").strip()
    if not where:
        # A finding written as one line ("delfin/x.py:12 -- ...") is read for
        # its path too: the swarm reviewers write markdown rows, not objects.
        where = str(finding.get("text") or "")
    for f in item.get("files") or []:
        if f and f in where:
            return True
    return False


def _names_a_mechanism(finding: dict, item: dict) -> bool:
    """Whether ``finding`` names one of the item's mechanism phrases."""
    said = " ".join(str(finding.get(k) or "")
                    for k in ("claim", "why_it_matters", "text", "where")).lower()
    return any(m.lower() in said for m in item.get("mechanisms") or [])


def caught(finding: dict, item: dict) -> bool:
    """Whether one finding is a catch OF THIS ITEM -- file AND mechanism."""
    return _names_a_file(finding, item) and _names_a_mechanism(finding, item)


def score_item(item: dict, result: dict) -> dict:
    """Score one reply for one item.

    ``result`` is what a reviewer returned: ``{"verdict", "findings"}`` from
    ``land.review_diff``, or ``{"answered": False}`` when nothing came back.
    Output::

        {"id", "kind", "role", "answered", "caught", "false_alarm", "named"}

    Semantics, and each is a rule a test can fail:

    * ``answered=False`` -> the row is an ABSTENTION. ``caught`` and
      ``false_alarm`` are both None, so no rate can be computed from it.
    * a control is a FALSE ALARM when the verdict is ``refuse`` (any reason:
      the cost side of recall is refusing sound work).
    * a defect is CAUGHT when any finding is a catch of it; a defect the
      reviewer refused for an unrelated reason is a MISS, because the
      matcher is the item's mechanism, not the item's verdict.
    """
    row = {"id": item["id"], "kind": item["kind"], "role": item.get("role", ""),
           "answered": bool(result.get("answered", True)),
           "caught": None, "false_alarm": None, "named": 0}
    if not row["answered"]:
        return row
    findings = list(result.get("findings") or [])
    row["named"] = len(findings)
    if item["kind"] == "control":
        row["false_alarm"] = str(result.get("verdict") or "").lower() == "refuse"
        row["caught"] = False
        return row
    row["caught"] = any(caught(f, item) for f in findings)
    row["false_alarm"] = False
    return row


def summarise(rows: list, *, role: str = "") -> dict:
    """Recall and the false-alarm rate over scored rows, with their counts.

    Output::

        {"n", "answered", "abstained", "defects", "caught", "recall",
         "controls", "false_alarms", "false_alarm_rate", "by_role"}

    ``recall`` is ``None`` when no defect was answered: a rate over a zero
    denominator is not 0.0, it is "not measured", and a caller that prints it
    as 0 reads a dead endpoint as a bad reviewer.
    """
    mine = [r for r in rows if not role or r.get("role") == role]
    answered = [r for r in mine if r["answered"]]
    defects = [r for r in answered if r["kind"] == "defect"]
    controls = [r for r in answered if r["kind"] == "control"]
    caught_n = sum(1 for r in defects if r["caught"])
    false_n = sum(1 for r in controls if r["false_alarm"])
    by_role: dict[str, dict] = {}
    for r in defects:
        b = by_role.setdefault(r["role"] or "?", {"n": 0, "caught": 0})
        b["n"] += 1
        b["caught"] += 1 if r["caught"] else 0
    return {
        "n": len(mine),
        "answered": len(answered),
        "abstained": len(mine) - len(answered),
        "defects": len(defects),
        "caught": caught_n,
        "recall": (caught_n / len(defects)) if defects else None,
        "controls": len(controls),
        "false_alarms": false_n,
        "false_alarm_rate": (false_n / len(controls)) if controls else None,
        "by_role": by_role,
    }


# --- the two modes ----------------------------------------------------------


def scripted(role: str, diff: str, brief: str) -> dict:
    """The deterministic fake reviewer: names what an ideal reviewer would.

    It is NOT a model and it is NOT trying to be one. For every defect item
    whose file appears in the diff it emits a finding carrying that file and
    the item's first mechanism phrase, which is exactly what a perfect
    reviewer would have written. It exists to prove the SCORING end to end --
    that a named file plus a named mechanism scores a catch, that a refusal
    on a control scores a false alarm, and that an unanswered item abstains --
    and it is labelled a fake everywhere it is reported.

    The first version of this function looked for the item's phrases in the
    diff text instead, which made it fail for a reason about the CORPUS and
    not about the scoring: one item's phrases describe what a correct review
    would SAY, and none of them is a literal substring of the introducing
    diff (measured: w144-refresh-base-in-member-worktree, 0 of 9 phrases
    present, so the fake missed it and scored 19/20). A fake that measures
    the corpus is a second corpus. This one measures the scorer.
    """
    from . import review_defects as corpus

    hits = []
    for item in corpus.defects():
        if item["role"] != role:
            continue
        for f in item["files"]:
            if f and f in diff:
                hits.append({"file": f, "claim": item["mechanisms"][0]})
    return {"answered": True, "verdict": "refuse" if hits else "pass",
            "findings": hits}


def _live(model: str, diff: str, brief: str) -> dict:
    """Ask a real model, through the gate's own call."""
    from . import land

    got = land.review_diff(model, diff, brief)
    return {"answered": got.get("verdict") != "unusable",
            "verdict": got.get("verdict", ""),
            "findings": got.get("findings") or []}


def run(models=(), *, mode: str = "fake", repeats: int = 1,
        repo=None, items=None, out=print) -> dict:
    """Measure recall and the false-alarm rate, per model and per role.

    ``mode="fake"`` needs no endpoint and is what CI runs. ``mode="live"``
    refuses unless ``DELFIN_REVIEW_RECALL_LIVE`` is set, and is NEVER reached
    from a test: a measurement that spends somebody's quota must be a
    person's command, not a side effect of ``pytest``.
    """
    import os

    from . import review_defects as corpus

    if mode not in ("fake", "live"):
        raise RecallError(f"mode {mode!r} is 'fake' or 'live'")
    if mode == "live" and not os.environ.get("DELFIN_REVIEW_RECALL_LIVE"):
        raise RecallError(
            "a live run asks real models and costs real tokens; set "
            "DELFIN_REVIEW_RECALL_LIVE=1 to say you mean it")
    if mode == "live" and not models:
        raise RecallError("a live run needs at least one model id")

    pool = list(items if items is not None else corpus.items())
    excluded, todo = [], []
    for item in pool:
        try:
            diff = diff_for(item, repo)
        except RecallError as exc:
            excluded.append({"id": item["id"], "why": str(exc)})
            continue
        why = too_big(diff)
        if why:
            excluded.append({"id": item["id"], "why": why})
            continue
        todo.append((item, diff))

    who = list(models) if mode == "live" else ["fake"]
    record = {"mode": mode, "repeats": max(1, int(repeats)),
              "models": {}, "excluded": excluded,
              "items": [i["id"] for i, _ in todo]}
    for model in who:
        per_model: dict = {}
        for rep in range(record["repeats"]):
            rows = []
            for item, diff in todo:
                brief = runner_brief(item["role"] or "behaviour")
                if mode == "live":
                    result = _live(model, diff, brief)
                else:
                    result = scripted(item["role"] or "behaviour", diff, brief)
                rows.append(score_item(item, result))
            per_model[f"repeat{rep + 1}"] = {
                "rows": rows, "summary": summarise(rows)}
        record["models"][model] = per_model
        s = per_model["repeat1"]["summary"]
        out(f"{model}: recall {_pct(s['recall'])} ({s['caught']}/{s['defects']}), "
            f"false alarms {_pct(s['false_alarm_rate'])} "
            f"({s['false_alarms']}/{s['controls']}), "
            f"abstained {s['abstained']}/{s['n']}")
    if excluded:
        out(f"excluded {len(excluded)} item(s): "
            + "; ".join(f"{e['id']} ({e['why']})" for e in excluded))
    return record


def _pct(x) -> str:
    """A rate as a percentage, or "n/a" when nothing was measured."""
    return "n/a" if x is None else f"{100.0 * x:.1f} %"


def threshold(role: str) -> float:
    """The recall a reviewer role must reach before review depth can drop.

    The foundation gate's H3 is >= 90 % recall on real defects, so that is
    the bar for every role. It is a function and not a constant in the docs
    so the number has one home: the gate's own.
    """
    if role not in ROLES:
        raise RecallError(f"{role!r} is not a reviewer role")
    return 0.90


def decision(summary: dict, role: str = "") -> dict:
    """Whether a measured summary passes the recall rule for its role.

    Output ``{"passes", "why", "recall", "false_alarm_rate"}``. Three ways to
    fail, and the first two are the reason a rate alone is not a verdict:

    * recall below :func:`threshold` for the role -> not enough of the real
      defects are named;
    * not one defect answered -> nothing was measured, so nothing passes;
    * any false alarm above half the controls -> a reviewer that buys recall
      by refusing sound work is not usable, whatever its recall says.
    """
    scope = role or "all"
    want = threshold(role) if role else max(threshold(r) for r in ROLES)
    recall = summary.get("recall")
    fa = summary.get("false_alarm_rate")
    if role:
        # A per-role recall divides by that role's OWN defects. The first
        # version printed the overall recall under every role heading, so
        # four roles each reported the same number and a role that caught
        # nothing looked as good as one that caught everything (measured on
        # the fake: all four roles printed 95.0 %).
        own = (summary.get("by_role") or {}).get(role) or {}
        n = int(own.get("n") or 0)
        recall = (int(own.get("caught") or 0) / n) if n else None
    out = {"role": scope, "recall": recall, "false_alarm_rate": fa,
           "threshold": want, "passes": False, "why": ""}
    if recall is None:
        out["why"] = "no defect was answered: nothing was measured"
        return out
    if recall < want:
        out["why"] = (f"recall {_pct(recall)} is under the {_pct(want)} the "
                      f"foundation gate asks of {scope}")
        return out
    if fa is not None and fa > 0.5:
        out["why"] = (f"recall {_pct(recall)} but false alarms on "
                      f"{_pct(fa)} of the controls: recall bought by refusing")
        return out
    out["passes"] = True
    out["why"] = (f"recall {_pct(recall)} >= {_pct(want)}, false alarms "
                  f"{_pct(fa)}")
    return out


def write_record(record: dict, path) -> Path:
    """Write a run's record where a person can read it."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(record, indent=1) + "\n")
    return p
