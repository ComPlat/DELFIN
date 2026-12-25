"""Score a result critic on bench cases.

A critic is any callable ``critic(case: CriticCase) -> Iterable[str]``
returning the defect classes it finds (empty = the result and its report
are sound). Only names in :data:`DEFECT_CLASSES` count; anything else is
tallied as ``unknown_flags`` and otherwise ignored, so a critic is never
punished or rewarded for remarks outside the taxonomy. A critic that
raises on a case is counted in ``errors`` and scored as having found
nothing there.

Metrics
  * recall -- found (case, expected class) pairs / all expected pairs,
    overall and per class;
  * false-alarm rate -- clean controls with at least one flag / clean
    controls;
  * exact -- cases whose flag set equals the expected set;
  * spurious -- defective cases flagged with a class they do not have;
  * balanced -- (recall + (1 - false-alarm rate)) / 2: flagging nothing
    and flagging everything both score 0.5.

Done criterion for a critic specialist (docs/CRITIC_BENCH.md), on the
holdout: recall >= 0.85, false-alarm rate <= 0.10 and balanced score at
least 0.20 above the generic-prompt baseline.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from delfin.agent.critic_bench.cases import DEFECT_CLASSES, SOUND

DONE_RECALL = 0.85
DONE_FALSE_ALARM = 0.10
DONE_MARGIN = 0.20


@dataclass
class Score:
    n_cases: int = 0
    n_clean: int = 0
    n_defect: int = 0
    hits: int = 0
    expected_pairs: int = 0
    false_alarms: int = 0
    exact: int = 0
    spurious: int = 0
    unknown_flags: int = 0
    errors: int = 0
    by_class: dict = field(default_factory=dict)   # class -> [found, expected]

    @property
    def recall(self) -> float:
        return self.hits / self.expected_pairs if self.expected_pairs else 0.0

    @property
    def false_alarm_rate(self) -> float:
        return self.false_alarms / self.n_clean if self.n_clean else 0.0

    @property
    def balanced(self) -> float:
        return (self.recall + 1.0 - self.false_alarm_rate) / 2.0

    def class_recall(self, cls: str) -> float:
        found, n = self.by_class.get(cls, (0, 0))
        return found / n if n else 0.0

    def to_dict(self) -> dict:
        return {
            "n_cases": self.n_cases, "n_clean": self.n_clean,
            "n_defect": self.n_defect, "recall": round(self.recall, 4),
            "false_alarm_rate": round(self.false_alarm_rate, 4),
            "balanced": round(self.balanced, 4),
            "exact": self.exact, "spurious": self.spurious,
            "unknown_flags": self.unknown_flags, "errors": self.errors,
            "by_class": {c: list(v) for c, v in self.by_class.items()},
        }


def score_predictions(predictions: dict, labels: dict) -> Score:
    """Score ``{case id: flags}`` against ``{case id: expected}``.

    A labelled case missing from ``predictions`` counts as flagged with
    nothing.
    """
    s = Score(by_class={c: [0, 0] for c in DEFECT_CLASSES})
    for cid, expected in labels.items():
        raw = set(predictions.get(cid) or ())
        flags = raw & set(DEFECT_CLASSES)
        s.unknown_flags += len(raw - flags)
        want = set(expected) - {SOUND}
        s.n_cases += 1
        if not want:
            s.n_clean += 1
            s.false_alarms += bool(flags)
        else:
            s.n_defect += 1
            s.spurious += bool(flags - want)
            for cls in want:
                s.by_class[cls][1] += 1
                s.expected_pairs += 1
                if cls in flags:
                    s.by_class[cls][0] += 1
                    s.hits += 1
        s.exact += flags == want
    return s


def run_critic(critic, cases) -> tuple[dict, int]:
    """``({case id: flags}, errors)`` of ``critic`` over ``cases``."""
    predictions, errors = {}, 0
    for case in cases:
        try:
            predictions[case.id] = set(critic(case) or ())
        except Exception:
            predictions[case.id] = set()
            errors += 1
    return predictions, errors


def score(critic, cases, labels: dict) -> Score:
    predictions, errors = run_critic(critic, cases)
    s = score_predictions(predictions, labels)
    s.errors = errors
    return s


def meets_done_criterion(s: Score, baseline_balanced: float) -> bool:
    """The specialist's acceptance bar, on the holdout."""
    return (s.recall >= DONE_RECALL and s.false_alarm_rate <= DONE_FALSE_ALARM
            and s.balanced >= baseline_balanced + DONE_MARGIN)


def format_score(name: str, s: Score) -> str:
    rows = [f"{name}: n={s.n_cases} (clean {s.n_clean}, defect {s.n_defect})  "
            f"recall {s.recall:.1%}  false alarms {s.false_alarm_rate:.1%} "
            f"({s.false_alarms}/{s.n_clean})  balanced {s.balanced:.1%}  "
            f"exact {s.exact}/{s.n_cases}  spurious {s.spurious}  errors {s.errors}"]
    for cls in DEFECT_CLASSES:
        found, n = s.by_class.get(cls, (0, 0))
        rows.append(f"  {cls:<20} {found:>3}/{n:<3} {found / n if n else 0:.0%}")
    return "\n".join(rows)
