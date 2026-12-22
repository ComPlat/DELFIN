"""A rule: an applicable-to predicate over a subject, and what it found.

The draft's section 4 wants the scattered result checks (``result_critic``,
``scientific_lint``) to hang off the ontology's terms and be described in ONE
place, with the severity decision (E3) being: an error only for what is
physically impossible or inconsistent, everything else a warning.

This module is the TYPE, not the checking. Step 1 builds the fields a rule
needs; step 3 assigns the existing checks to the terms and adds the new
consistency rules. A :class:`Rule` here therefore carries:

* ``applies_to`` -- the kind of subject it judges, so the result gate can ask
  "which rules apply to a Property?" without a registry of its own;
* ``check`` -- the callable. It returns a :class:`Finding`, never a bool: a
  bool discards the reason, and a finding without a reason cannot be acted
  on or argued with.

``Finding.severity`` is one of ``ok``, ``warning``, ``error``. There is no
``info``: a third passing grade invites a rule that never blocks anything and
never says anything either.

A rule that cannot run must not report ``ok``. :func:`run_rule` turns an
exception from a rule into an ERROR finding naming the exception, because a
check that crashed and a check that passed read identically otherwise -- the
fail-closed rule, applied to the smallest unit here.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Tuple

OK = "ok"
WARNING = "warning"
ERROR = "error"

#: The severities, most severe last, in the order a report sorts them.
SEVERITIES: Tuple[str, ...] = (OK, WARNING, ERROR)


@dataclass(frozen=True)
class Finding:
    """What one rule found about one subject.

    ``reason`` is required for anything but ``ok``, and is what a person
    reads: "the value was derived from a measurement at 298 K and a reference
    taken at 77 K" is a finding; "inconsistent" is not.

    ``evidence`` carries the values the verdict was made from, so a reader
    can check the rule rather than trust it.
    """

    rule: str
    severity: str
    reason: str = ""
    evidence: Tuple[Tuple[str, Any], ...] = ()

    def __post_init__(self) -> None:
        if self.severity not in SEVERITIES:
            raise ValueError(
                f"severity must be one of {SEVERITIES}, got {self.severity!r}")
        if self.severity != OK and not self.reason.strip():
            raise ValueError(
                f"a {self.severity} finding from rule {self.rule!r} needs a "
                "reason; a finding nobody can act on is not a finding")

    def to_json(self) -> dict[str, Any]:
        """A JSON-ready dict."""
        out: dict[str, Any] = {"rule": self.rule, "severity": self.severity}
        if self.reason:
            out["reason"] = self.reason
        if self.evidence:
            out["evidence"] = {str(k): v for k, v in self.evidence}
        return out


def ok(rule: str, evidence=()) -> Finding:
    """A passing finding; ``evidence`` may still record what was checked."""
    return Finding(rule, OK, "", tuple(evidence))


def warning(rule: str, reason: str, evidence=()) -> Finding:
    """A finding that does not block the result but must be reported."""
    return Finding(rule, WARNING, reason, tuple(evidence))


def error(rule: str, reason: str, evidence=()) -> Finding:
    """A finding that rejects the result: physically impossible or inconsistent."""
    return Finding(rule, ERROR, reason, tuple(evidence))


@dataclass(frozen=True)
class Rule:
    """One check, tied to the kind of subject it judges.

    ``check(subject) -> Finding``. ``subject`` is whatever the rule declared
    in ``applies_to``; the gate is responsible for passing the right one.
    ``applies_to`` is a kind NAME, not a class, so :func:`run_rule` cannot
    check the subject's type; what it guarantees is that a rule failing on an
    attribute the subject does not have becomes an ERROR finding naming the
    exception, never a pass.

    ``severity_if_silent`` does not exist: a rule states its severity in every
    finding it produces, because the same rule can pass on one subject and
    fail hard on another and a per-rule default would flatten that.
    """

    name: str
    applies_to: str
    check: Callable[[Any], Finding]
    #: One sentence: what the rule protects, in the terms a report uses.
    description: str = ""
    #: Where the rule came from: a manual section, a paper, or "delfin
    #: result_critic". Empty means "asserted here", which is a review finding.
    source: str = ""


def run_rule(rule: Rule, subject: Any) -> Finding:
    """Run ``rule`` on ``subject``, converting a crash into an ERROR finding.

    Fail-closed: a rule that raises must not read as a pass. The exception is
    named in the reason, and the evidence carries its type, so a report says
    which check could not run instead of quietly dropping it.
    """
    try:
        finding = rule.check(subject)
    except Exception as exc:                    # noqa: BLE001 -- fail closed
        return error(rule.name,
                     f"the rule could not run: {type(exc).__name__}: {exc}",
                     (("exception_type", type(exc).__name__),))
    if not isinstance(finding, Finding):
        return error(rule.name,
                     "the rule returned "
                     f"{type(finding).__name__} instead of a Finding; a rule "
                     "must return a verdict, not a value")
    if finding.rule != rule.name:
        # A rule reporting under another name loses the trail back to the
        # rule that made the claim; keep both rather than overwriting.
        return Finding(rule.name, finding.severity, finding.reason,
                       finding.evidence + (("reported_as", finding.rule),))
    return finding


def worst(findings) -> str:
    """The most severe severity among ``findings``; ``ok`` for an empty list."""
    rank = {s: i for i, s in enumerate(SEVERITIES)}
    return max((f.severity for f in findings), key=lambda s: rank[s], default=OK)
