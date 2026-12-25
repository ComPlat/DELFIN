"""A reviewer's verdict as two values, and when a bundle counts as blocked.

Measured on the seeded case set (2026-12-22): the swarm's read-only reviewers
named 6 of 18 real defects and raised an alarm on 4 of 4 sound changes. The
cause is the verdict itself. A reviewer's report counted as a refusal when it
listed any finding at all, and almost every report lists some -- a stale
comment, a wish for another test, a number in a report that could not be
re-derived. Over the recorded member verdicts the status was
``approve_with_risks`` 791 times, ``reject`` 120 times and ``approve`` 98
times: a word that is nearly constant separates nothing.

This module makes the verdict a decision with a rule a person can check:

* :func:`reviewer_verdict` -- one reviewer BLOCKS only with a finding that
  (a) is ranked above a note, (b) names a file and a line that the diff it
  reviewed shows (``land.verified_findings``, the same place check the land
  stage's reviewer pair uses), and (c) states a concrete trigger: the input,
  call or condition under which the defect shows. Everything else is a note
  and does not move the verdict.
* :func:`bundle_verdict` -- a bundle counts as reviewer-blocked only when
  reviewers of two DIFFERENT model families (``land.model_family``) block with
  findings in the same file, or when one blocking finding is of high severity
  or about security. One family's agreement with itself is not independent
  evidence; that is the rule ``compose`` already applies to lander and
  reviewers.

A report reaches this module either as structured findings (``{"file",
"line", "severity", "trigger", "claim", "kind"?}``) or as the prose
``scratch/REVIEW.md`` the wave's reviewers write; :func:`parse_report` reads
the prose into the same shape. Reading prose is the weaker instrument and is
named as such: a severity word and a ``file:line`` are read from the row, and a
trigger is an explicit ``trigger:`` label or, in reports written before the
label existed, a conditional clause or a code expression in the row.
"""
from __future__ import annotations

import re
from collections.abc import Iterable, Mapping
from pathlib import PurePosixPath

from . import land

#: Severity words a report uses -> the rank this module decides on. A word not
#: here leaves the row unranked, and an unranked row never blocks.
SEVERITY_WORDS: dict[str, str] = {
    "blocks": "high", "block": "high", "blocker": "high", "blocking": "high",
    "must fix": "high", "must-fix": "high", "critical": "high", "high": "high",
    "should fix": "medium", "should-fix": "medium", "medium": "medium",
    "major": "medium",
    "note": "low", "nit": "low", "minor": "low", "low": "low",
    "unconfirmed": "unconfirmed",
}

#: The ranks that may carry a block. ``low`` is a note by definition and an
#: ``unconfirmed`` finding is, by the brief's own words, not a finding.
BLOCKING_RANKS = frozenset({"high", "medium"})

_SEV_RE = re.compile(r"\b(" + "|".join(sorted(
    (re.escape(w) for w in SEVERITY_WORDS), key=len, reverse=True)) + r")\b", re.I)
#: How far into a row the severity word is looked for: the row's own label
#: (its first cells, its list marker), not a word quoted in its evidence.
_SEV_SPAN = 160

#: ``path:line`` (a range ``:614-620`` reads as its first line).
_LOC_RE = re.compile(
    r"((?:[\w.-]+/)*[\w.-]+\.(?:py|md|ya?ml|toml|json|txt|cfg|ini|sh|tsv|csv|"
    r"diff|out)):(\d+)")
_TRIGGER_LABEL = re.compile(r"\btrigger\s*[:=]\s*([^|]+)", re.I)
_CONDITION = re.compile(
    r"\b(?:when(?:ever)?|if|unless|given|once|on (?:a|an|any|every|each)|"
    r"for (?:a|an|any|every|each))\s+[^.;|]{4,}", re.I)
_CODE_EXPR = re.compile(r"`[^`]*(?:\(|==|!=|\s=\s|->|\bis\b|\bnot\b)[^`]*`")
_SECURITY = re.compile(r"\bsecurity\b", re.I)
_REVIEW_HEAD = re.compile(r"(?m)^#*\s*(?=REVIEW\s+[\w-]+:)")


def report_passages(text: str) -> list[str]:
    """A prose report as passages: one per blank-line block or row.

    A list item, a table row or a heading starts a new passage, so one row's
    words are never credited to the file another row named. This is the one
    splitter: ``review_recall.findings_from_text`` uses it too.
    """
    passages: list[list[str]] = [[]]
    for line in str(text or "").splitlines():
        bare = line.strip()
        if not bare:
            passages.append([])
            continue
        if re.match(r"([-*+|]|\d+[.)]|#+|F\d+\b)", bare) and passages[-1]:
            passages.append([])
        passages[-1].append(bare)
    return [" ".join(p) for p in passages if p]


def split_reports(text: str) -> list[tuple[str, str]]:
    """Several concatenated ``REVIEW <role>: ...`` reports as ``(role, text)``."""
    out = []
    for part in _REVIEW_HEAD.split(str(text or "")):
        m = re.match(r"REVIEW\s+([\w-]+):", part)
        if m:
            out.append((m.group(1), part))
    return out


def row_trigger(row: str) -> str:
    """The concrete trigger a prose row states, or "" when it states none."""
    for pattern in (_TRIGGER_LABEL, _CONDITION, _CODE_EXPR):
        m = pattern.search(row)
        if m:
            return (m.group(1) if m.groups() else m.group(0)).strip()
    return ""


def parse_report(text: str) -> list[dict]:
    """The findings a prose review report states, one per row with a place.

    Input: a ``scratch/REVIEW.md`` text. Output: ``[{"file", "line",
    "places", "severity", "trigger", "kind", "claim"}]`` where ``severity``
    is a rank of :data:`SEVERITY_WORDS` or "" and ``places`` lists every
    ``(file, line)`` the row names, first first. A row that names no
    ``file:line`` is not a finding: it cannot block, so it is not returned.
    """
    out = []
    for row in report_passages(text):
        places = [(f, int(n)) for f, n in _LOC_RE.findall(row) if int(n) > 0]
        if not places:
            continue
        m = _SEV_RE.search(row[:_SEV_SPAN])
        severity = SEVERITY_WORDS.get(m.group(1).lower(), "") if m else ""
        out.append({"file": places[0][0], "line": places[0][1],
                    "places": places, "severity": severity,
                    "trigger": row_trigger(row),
                    "kind": "security" if _SECURITY.search(row[:_SEV_SPAN]) else "",
                    "claim": row})
    return out


def _resolve(name: str, paths: Iterable[str]) -> str:
    """``name`` as the diff spells it: exact, or the one diff path ending in it."""
    paths = list(paths)
    if name in paths:
        return name
    tail = "/" + name.lstrip("./")
    hits = [p for p in paths if p.endswith(tail)]
    return hits[0] if len(hits) == 1 else name


def locate(finding: Mapping, diff: str) -> dict | None:
    """The finding at the first of its places the diff confirms, or None.

    The place check is ``land.verified_findings``: a file the diff never
    touches, or a line past the end of a file the branch adds, is refuted. A
    reviewer report about the lander's own PR text names a place in no diff
    and so locates nothing.
    """
    known = land.diff_places(diff).ranges
    places = finding.get("places") or [(finding.get("file"), finding.get("line"))]
    for name, line in places:
        cand = {"file": _resolve(str(name or "").strip(), known), "line": line,
                "claim": str(finding.get("claim") or "").strip() or "-"}
        reported, _held = land.verified_findings({"findings": [cand]}, diff)
        if reported:
            return {**dict(finding), "file": reported[0]["file"],
                    "line": reported[0]["line"]}
    return None


def is_blocking(finding: Mapping) -> bool:
    """Ranked above a note and states a trigger. The place is ``locate``'s."""
    return (str(finding.get("severity") or "") in BLOCKING_RANKS
            and bool(str(finding.get("trigger") or "").strip()))


def reviewer_verdict(findings: Iterable[Mapping], diff: str) -> dict:
    """One reviewer: ``{"verdict": "block" | "pass", "blocking", "notes"}``.

    BLOCK only with at least one finding that is ranked above a note, names a
    file and line the diff shows, and states a concrete trigger. Every other
    finding -- a risk without a place, a place without a trigger, a note -- is
    kept in ``notes`` and does not move the verdict.
    """
    blocking, notes = [], []
    for f in findings:
        if not isinstance(f, Mapping):
            continue
        placed = locate(f, diff) if is_blocking(f) else None
        (blocking if placed else notes).append(placed or dict(f))
    return {"verdict": "block" if blocking else "pass",
            "blocking": blocking, "notes": notes}


def _report_findings(report: Mapping) -> list:
    found = report.get("findings")
    return list(found) if found is not None else parse_report(report.get("text") or "")


def bundle_verdict(reports: Iterable[Mapping], diff: str, *,
                   agreement: bool = True) -> dict:
    """Whether a bundle counts as reviewer-blocked.

    Input: ``[{"role", "model", "findings" | "text"}]``, one per reviewer, and
    the diff they reviewed. Output: ``{"verdict": "block" | "pass", "why",
    "findings", "reviewers"}`` -- ``findings`` are the blocking findings the
    verdict rests on (each tagged with ``role`` and ``family``), ``reviewers``
    each reviewer's own binary verdict.

    With ``agreement`` (the rule): blocked when one blocking finding is of
    high severity or about security, or when blocking findings of reviewers of
    two different KNOWN families name the same file. A family ``model_family``
    does not know cannot be shown to differ, so it never makes an agreement.
    Without ``agreement``: blocked when any reviewer blocks -- the
    per-reviewer rule alone, kept so the two can be measured apart.
    """
    per, pool = [], []
    for r in reports:
        model = str(r.get("model") or "")
        family = land.model_family(model)
        v = reviewer_verdict(_report_findings(r), diff)
        per.append({"role": str(r.get("role") or ""), "model": model,
                    "family": family, "verdict": v["verdict"],
                    "blocking": len(v["blocking"])})
        pool += [{**f, "role": str(r.get("role") or ""), "family": family}
                 for f in v["blocking"]]
    if not pool:
        return {"verdict": "pass", "why": "no reviewer named a located, "
                "triggerable defect", "findings": [], "reviewers": per}
    if not agreement:
        return {"verdict": "block", "why": f"{len(pool)} blocking finding(s)",
                "findings": pool, "reviewers": per}
    severe = [f for f in pool if f.get("severity") == "high"
              or f.get("kind") == "security"]
    if severe:
        return {"verdict": "block", "why": "a high-severity or security finding",
                "findings": severe, "reviewers": per}
    agreed = [f for f in pool if f["family"] and any(
        g["family"] and g["family"] != f["family"]
        and PurePosixPath(g["file"]) == PurePosixPath(f["file"]) for g in pool)]
    if agreed:
        return {"verdict": "block", "why": "two model families block on "
                + ", ".join(sorted({f["file"] for f in agreed})),
                "findings": agreed, "reviewers": per}
    families = sorted({f["family"] or "unknown" for f in pool})
    return {"verdict": "pass", "why": "blocking findings from one family only ("
            + ", ".join(families) + "), none high or security",
            "findings": [], "reviewers": per}
