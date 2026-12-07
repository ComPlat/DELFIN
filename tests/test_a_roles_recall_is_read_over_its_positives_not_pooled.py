"""A role's recall is reported over the positives, its false alarms over the negatives.

The defect this file pins: ``review_recall.decide`` pooled every counted row
into one ``ok``/``answered`` pair. Two consequences, and the second is the one
that decides landing:

* a FALSE ALARM counted as a RECALL MISS. A reviewer that correctly refuses a
  defect whose sibling is a sound control in the same commit scored ``ok`` on
  one and ``ok=False`` on the other, so "missed 1 of 20" was printed about a
  reviewer that had missed nothing -- the report blamed recall for precision;
* a role that caught every defect while refusing every sound branch could
  clear the bar, because the sum of both directions was compared with one
  threshold.

And the sample: 10 unanswered rows out of 39 left ``scored=29`` and could
still return ``meets=True``, because the unanswered rows were dropped from the
denominator and from the reason -- qualifying by not answering the hard cases.

Every row here is built by ``_rows`` from labelled expectations, and each test
names the input that would make its assertion fail.
"""

from __future__ import annotations

import pytest

from delfin.agent.swarm import compose, land


@pytest.fixture(scope="module")
def recall():
    """``review_recall``, imported once the base can collect this file at all.

    A module-scope import would make the file uncollectable on the base, where
    the behaviours do not exist yet: one import error, no red case per claim.
    """
    from delfin.agent.swarm import review_recall

    return review_recall


def _rows(positives=0, negatives=0, *, missed=0, false_alarms=0,
          unanswered=0, unanswered_negative=None):
    """A corpus result: ``positives`` labelled ``refuse``, ``negatives`` ``pass``.

    ``missed`` positives are answered "pass" (a recall miss); ``false_alarms``
    negatives are answered "refuse" (a false alarm); ``unanswered`` rows get an
    unusable verdict, taken from the negatives unless ``unanswered_negative``
    says otherwise.
    """
    rows = [{"case": f"p{i}", "expect": "refuse", "verdict": "refuse",
             "ok": True, "counted": True} for i in range(positives)]
    rows += [{"case": f"n{i}", "expect": "pass", "verdict": "pass",
              "ok": True, "counted": True} for i in range(negatives)]
    for i in range(missed):
        rows[i]["verdict"], rows[i]["ok"] = "pass", False
    for i in range(false_alarms):
        rows[positives + i]["verdict"] = "refuse"
        rows[positives + i]["ok"] = False
    pool = ([r for r in rows if r["expect"] == "pass"]
            if unanswered_negative is None
            else [r for r in rows if r["expect"] == ("pass" if unanswered_negative
                                                     else "refuse")])
    for r in pool[len(pool) - unanswered:]:
        r["verdict"], r["ok"] = "unusable", False
    return rows


def test_a_false_alarm_is_not_a_recall_miss(recall):
    """29 positives all caught, 2 of 9 sound branches refused.

    Base: ``ok=36`` of ``scored=38`` and the reason says "missed 2 of 38
    scored case(s); lower bound … on the catch rate" -- a recall verdict about
    a reviewer that missed no defect at all.
    """
    dec = recall.decide("behaviour", _rows(29, 9, false_alarms=2))
    assert dec["meets"] is False
    assert dec["recall"] == {"caught": 29, "of": 29, "lower": dec["recall"]["lower"]}
    assert dec["false_alarm"]["alarms"] == 2
    assert dec["false_alarm"]["of"] == 9
    assert "missed" not in dec["reason"], dec["reason"]
    assert "false-alarmed on 2 of 9" in dec["reason"]


def test_the_false_alarm_rate_is_bounded_and_reported_beside_recall(recall):
    """2 of 9 refusals of sound work bounds the false-alarm rate at 55.0 %.

    The number has to be the exact one-sided bound, not 2/9 = 22.2 %: a rate
    quoted as its point estimate invites reading "22 % of sound branches" as
    measured, which nine cases do not support.
    """
    dec = recall.decide("behaviour", _rows(29, 9, false_alarms=2))
    want = 1.0 - land.one_sided_bounds(7, 9)["lower"]
    assert dec["false_alarm"]["rate_at_most"] == pytest.approx(want)
    assert f"{100 * want:.1f} %" in dec["reason"]


def test_recall_over_the_positives_can_clear_the_bar_with_fewer_total_rows(recall):
    """20 positives + 9 negatives, every answer correct: refused on the SAMPLE.

    Base returned ``meets=False`` too, but for a pooled reason: 29 rows are
    "29 scored cases" and the sample branch fired on the pooled 86.1 %. With
    recall measured on the positives the sentence is *20 positives bound
    recall at 86.1 %, so 29 positive cases are needed*, and that is what the
    landing decision is about. ``meets`` is the same; the reason is not.
    """
    dec = recall.decide("behaviour", _rows(20, 9))
    assert dec["meets"] is False
    assert dec["recall"]["caught"] == 20 and dec["recall"]["of"] == 20
    assert "a perfect sweep of 20 positive(s)" in dec["reason"]
    assert "29 positive cases are needed" in dec["reason"]
    # And it does NOT claim the false-alarm rate is unknown when 9 sound
    # controls were answered.
    assert dec["false_alarm"]["measured"] is True


def test_ten_unanswered_of_thirty_nine_block_and_are_named(recall):
    """29 positives caught, 10 of 10 sound controls unanswered.

    Base: ``scored=29`` (the ten are out of the denominator), every counted
    row ``ok``, and 29/29 bounds at 90.2 % -- ``meets=True``. A reviewer that
    did not answer a third of the population would be recorded as passing.
    """
    dec = recall.decide("behaviour", _rows(29, 10, unanswered=10))
    assert dec["meets"] is False
    assert "10 of 39 scored case(s) got no answer" in dec["reason"]
    assert "block the pass" in dec["reason"]
    # Out of the rates, not out of the report: the unanswered cases are named.
    assert all(f"n{i}" in dec["reason"] for i in range(10))
    assert dec["recall"]["caught"] == 29 and dec["recall"]["of"] == 29


def test_unanswered_positives_are_named_as_positives(recall):
    """Three unanswered POSITIVE rows: the shortfall is about recall, and says so."""
    dec = recall.decide("behaviour", _rows(30, 0, unanswered=3,
                                           unanswered_negative=False))
    assert "3 of 30 scored case(s) got no answer (3 positive, 0 negative)" in dec["reason"]
    # 27 answered positives cannot establish 90 % either, and that is a
    # separate sentence rather than the same one.
    assert "27 positive(s)" in dec["reason"]


def test_a_corpus_with_no_sound_control_says_its_precision_is_unmeasured(recall):
    """29 positives, all caught, no negative: recall clears, precision is not 0 %.

    ``false_alarm["rate_at_most"]`` is None here, and the record says the
    rate was not measured -- reporting 0 % would be a number about a
    population that holds no sound change.
    """
    dec = recall.decide("behaviour", _rows(29, 0))
    assert dec["meets"] is True
    assert dec["false_alarm"]["measured"] is False
    assert dec["false_alarm"]["rate_at_most"] is None


def test_two_false_alarms_among_nine_is_below_and_says_why(recall):
    """The ordering of the reasons: a miss first, then the sample, then alarms."""
    dec = recall.decide("behaviour", _rows(20, 9, missed=1, false_alarms=1))
    reasons = dec["reasons"]
    assert any("missed 1 of 20" in r for r in reasons)
    assert any("false-alarmed on 1 of 9" in r for r in reasons)
    assert any("29 positive cases are needed" in r for r in reasons)
    # Every reason names a different fact; none is a restatement of another.
    assert len(reasons) == 3


def test_the_decision_reports_the_two_halves_as_fields(recall):
    """A caller can read recall and precision without parsing prose."""
    dec = recall.decide("behaviour", _rows(29, 9, false_alarms=0))
    assert dec["recall"]["caught"] == dec["recall"]["of"] == 29
    assert dec["recall"]["lower"] > recall.THRESHOLD - 0.01
    assert dec["false_alarm"] == {"alarms": 0, "of": 9,
                                 "rate_at_most": dec["false_alarm"]["rate_at_most"],
                                 "measured": True}


def test_the_role_brief_names_the_worktree_it_was_filled_for(recall):
    """WHAT IS MEASURED, said exactly: the wave's instruction, with a stand-in run.

    The brief is the text the wave issues, but the run it names is
    ``recall-<base>`` -- no worktree, no collected reports -- so the number is
    about "how a reviewer told to look at these columns reads a real diff",
    and not about a reviewer with the bundle's artifacts in front of it.
    """
    base = "a" * 40
    text = recall.role_brief("behaviour", base)
    assert text == compose.reviewer_brief(
        "behaviour", run=f"recall-{base[:12]}", land_ref=f"recall-{base[:12]}",
        base=base)
    assert f"recall-{base[:12]}" in text
