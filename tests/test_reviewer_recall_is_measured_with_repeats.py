"""Reviewer recall is measured with REPEATS, and the spread is reported.

Foundation gate H3 ("the reviewers reach 90 % recall on real defects") was
unmeasured, and the one scorer that exists -- ``review_recall.measure`` --
answers it once.  One sample of a sampling process says nothing about that
process's spread: a model that catches 17 of 20 on Monday and 19 on Tuesday has
a rate somewhere between, and the single number cannot say so.

The properties this file holds, and the input that would break each:

* three repeats catching 18, 17 and 19 of 20 give EXACTLY that mean, min and max
  and the exact Clopper-Pearson bound on the pooled 54/60.  Breaks if the
  summary averages the wrong denominator, pools per-repeat *rates* instead of
  counts, or reports the pooled bound as the per-repeat one.
* a model that refuses every sound control reports a false-alarm rate of 6/6,
  separately from recall.  Breaks if the two directions are pooled (which is the
  defect ``test_a_roles_recall_is_read_over_its_positives_not_pooled.py`` pins
  one layer down).
* an UNANSWERED row is named and is NOT scored as caught: the denominator
  shrinks, the case is listed, and the pass is blocked.  Breaks if an unusable
  verdict counts as a miss (blames the model for the endpoint) or as a catch
  (qualifies by not answering).
* two repeats that disagree on one case report it as UNSTABLE, by case id.
  Breaks if the mean is the only thing kept.
* the cost line is printed BEFORE the first model call.  Breaks if the estimate
  moves below the loop, which is how a run gets paid for before it is priced.
* the entry point is ``python -m delfin.agent.swarm.review_repeats``: ``main``
  is driven through its argv, and every repeat is stored through
  ``review_recall.record`` -- there is one store, not two.

The model is never called.  ``ask`` is the seam ``review_recall.measure``
already has, and the fake answers with the shape ``land.review_diff`` returns.
Nothing here binds to the host: the population is written into ``tmp_path``, and
the calibration store is redirected to it, so no real state is touched.

RED ON THE BASE, for the reason it names: ``delfin/agent/swarm/review_repeats.py``
does not exist there, so every case below fails on import on the base and
passes on the branch.  ``test_the_pooled_bound_is_weaker_than_one_perfect_sample``
is the control: it reads only ``land`` and ``review_recall``, and passes on both
trees, so a green branch cannot be a broken harness.
"""

from __future__ import annotations

import pytest

from delfin.agent.swarm import land, review_recall


@pytest.fixture()
def repeats():
    """``review_repeats`` imported on first use, so the base stays collectable.

    A module-scope import would make this file UNCOLLECTABLE on the base, where
    the module does not exist: pytest would report one import error and the land
    gate would get no verdict per claim.  Importing on access keeps every test
    collectable, so each fails on the base with the reason it names.
    """
    from delfin.agent.swarm import review_repeats

    return review_repeats


def _population(tmp_path, *, defects=20, controls=6):
    """A population whose every case is a file on disk, with its own diff.

    Written into ``tmp_path`` so ``land.case_diff`` reads it by absolute path:
    no corpus, no git, nothing from the host.  A defect's diff names a file the
    fake's finding must point at, so "caught" is about the right file.
    """
    cases = []
    for i in range(defects):
        path = tmp_path / f"d{i}.diff"
        path.write_text(f"diff --git a/case{i}.py b/case{i}.py\n+defect {i}\n")
        cases.append({"id": f"d{i}", "kind": "defect", "diff": str(path),
                      "base_sha": "", "expect": "refuse",
                      "expect_files": [f"case{i}.py"], "expect_claim_any": []})
    for i in range(controls):
        path = tmp_path / f"c{i}.diff"
        path.write_text(f"diff --git a/sound{i}.py b/sound{i}.py\n+sound {i}\n")
        cases.append({"id": f"c{i}", "kind": "control", "diff": str(path),
                      "base_sha": "", "expect": "pass",
                      "expect_files": [], "expect_claim_any": []})
    return cases


class _Model:
    """A fake reviewer: which defects it MISSES on each repeat, and its controls.

    ``missing`` is one set of defect indices per repeat, so repeat 0 missing
    ``{3, 7}`` catches 18 of 20.  ``controls`` is the verdict it gives a sound
    control (``pass`` to be right, ``refuse`` to false-alarm); ``unusable`` names
    defect indices it never answers at all.

    ``roles_per_repeat`` is how many roles one repeat asks -- 1 when a test
    passes ``model_roles=["behaviour"]`` and ``len(review_recall.roles())`` for
    a run that measures every role -- because a case is asked ONCE per role per
    repeat, so a diff's calls so far divided by that number is the repeat.  It
    is stated by the caller rather than derived, so a test that measures one
    role cannot silently be read as repeat 0 of four.
    """

    def __init__(self, missing, *, controls="pass", unusable=(), roles_per_repeat=1):
        self.missing = [set(m) for m in missing]
        self.controls = controls
        self.unusable = set(unusable)
        self.roles_per_repeat = max(1, int(roles_per_repeat))
        self.seen: list[dict] = []
        self._per_diff: dict[str, int] = {}

    def __call__(self, model, diff, brief):
        self._per_diff[diff] = self._per_diff.get(diff, 0) + 1
        repeat = (self._per_diff[diff] - 1) // self.roles_per_repeat
        self.seen.append({"diff": diff, "brief": brief, "repeat": repeat})
        if diff.startswith("diff --git a/sound"):
            return {"verdict": self.controls, "findings": [], "notes": [],
                    "calls": 1}
        index = int(diff.split("a/case")[1].split(".py")[0])
        if index in self.unusable:
            return {"verdict": "unusable", "findings": [], "notes": ["no answer"],
                    "calls": 2}
        if index in self.missing[min(repeat, len(self.missing) - 1)]:
            return {"verdict": "pass", "findings": [], "notes": [], "calls": 1}
        return {"verdict": "refuse",
                "findings": [{"file": f"case{index}.py", "line": 1,
                              "claim": "a real defect",
                              "why_it_matters": "it breaks behaviour"}],
                "notes": [], "calls": 1}


def _isolated(monkeypatch, tmp_path):
    """Redirect the ONE calibration store into ``tmp_path``."""
    monkeypatch.setattr(land, "REVIEW_CALIBRATION", tmp_path / "cal.json")


def test_three_repeats_report_mean_min_max_and_the_pooled_bound(repeats, tmp_path,
                                                                monkeypatch):
    """18, 17 and 19 of 20 defects caught: exact spread, exact pooled bound.

    The input that breaks it: a summariser that averages the rates instead of
    the counts, or one that reports the pooled 54/60 as if it were the worst
    repeat.  ``one_sided_bounds(54, 60)["lower"]`` is 0.812143 and 17/20 alone
    bounds recall at 0.656250 -- the two numbers are not interchangeable.
    """
    _isolated(monkeypatch, tmp_path)
    cases = _population(tmp_path)
    ask = _Model([{3, 7}, {3, 7, 11}, {5}])
    summary = repeats.run_repeats("alias-test", repeats=3, cases=cases, ask=ask,
                                  model_roles=["behaviour"])
    row = summary["roles"]["behaviour"]
    assert row["recall"]["caught"] == [18, 17, 19]
    assert row["recall"]["of"] == [20, 20, 20]
    # Exact, not approximate: the mean is these three rates over three repeats.
    assert row["recall"]["mean"] == (18 / 20 + 17 / 20 + 19 / 20) / 3
    assert row["recall"]["min"] == 17 / 20
    assert row["recall"]["max"] == 19 / 20
    # The pooled count is the SUM of the repeats, and its bound is the product's.
    assert row["pooled"]["caught"] == 54
    assert row["pooled"]["of"] == 60
    assert row["pooled"]["lower"] == land.one_sided_bounds(54, 60)["lower"]
    # The conservative reading is a per-repeat bound, never the pooled one.
    assert row["worst_repeat_lower"] == land.one_sided_bounds(17, 20)["lower"]
    assert row["worst_repeat_lower"] < row["pooled"]["lower"] < row["recall"]["min"]
    assert summary["repeats"] == 3
    assert row["unanswered"]["total"] == 0


def test_a_model_that_refuses_every_control_has_a_false_alarm_rate_of_6_of_6(
        repeats, tmp_path, monkeypatch):
    """Perfection on defects is bought by refusing controls: reported, not hidden.

    The input that breaks it: a summary that counts a false alarm as a recall
    miss, which would print 0 alarms and 20 of 26 caught instead of 6 of 6.
    """
    _isolated(monkeypatch, tmp_path)
    cases = _population(tmp_path)
    ask = _Model([set()] * 3, controls="refuse")
    summary = repeats.run_repeats("alias-test", repeats=3, cases=cases, ask=ask,
                                  model_roles=["behaviour"])
    row = summary["roles"]["behaviour"]
    assert row["false_alarm"]["alarms"] == [6, 6, 6]
    assert row["false_alarm"]["of"] == [6, 6, 6]
    assert row["false_alarm"]["mean"] == 1.0
    # Every defect was caught, and the role still does not pass.
    assert row["recall"]["caught"] == [20, 20, 20]
    assert row["meets_all"] is False
    assert row["meets_any"] is False
    # The worst-case false-alarm rate is the product's own bound, on the pooled
    # controls: 1 - one_sided_bounds(0 correct of 18)["lower"], which is 1.0.
    assert row["false_alarm"]["rate_at_most"] == pytest.approx(1.0)


def test_an_unanswered_row_is_named_and_never_scored_as_caught(repeats, tmp_path,
                                                               monkeypatch):
    """One defect the endpoint never answers: out of the rate, into the block.

    ``calibration_bounds``' contract, reached through the repeats: the row is
    not a wrong judgement (it is out of the denominator) and it is not a catch
    (the pass is blocked and the case is named).  The input that breaks it: a
    summariser that reads ``ok`` alone, which would score 19 of 20 and lose the
    fact that one answer never arrived.
    """
    _isolated(monkeypatch, tmp_path)
    cases = _population(tmp_path)
    ask = _Model([set()] * 2, unusable={4})
    summary = repeats.run_repeats("alias-test", repeats=2, cases=cases, ask=ask,
                                  model_roles=["behaviour"])
    row = summary["roles"]["behaviour"]
    # The denominator shrank by the unanswered case, in every repeat.
    assert row["recall"]["of"] == [19, 19]
    assert row["recall"]["caught"] == [19, 19]
    assert row["unanswered"]["total"] == 2
    assert "d4" in row["unanswered"]["cases"]
    assert row["unanswered"]["per_repeat"] == [["d4"], ["d4"]]
    assert row["meets_all"] is False
    assert any("d4" in r for r in row["reasons"])


def test_a_case_answered_differently_between_repeats_is_reported_instable(
        repeats, tmp_path, monkeypatch):
    """Two repeats that disagree on one defect: the mean alone would hide it.

    The input that breaks it: a summary that keeps only the rates.  ``d11`` is
    missed on repeat 0 and caught on repeat 1, so it must appear by id.
    """
    _isolated(monkeypatch, tmp_path)
    cases = _population(tmp_path)
    ask = _Model([{11}, set()])
    summary = repeats.run_repeats("alias-test", repeats=2, cases=cases, ask=ask,
                                  model_roles=["behaviour"])
    unstable = summary["unstable"]
    assert len(unstable) == 1, unstable
    assert unstable[0]["cases"] == ["d11"]
    assert unstable[0]["role"] == "behaviour"
    assert unstable[0]["verdicts"] == ["pass", "refuse"]
    # And the spread says the same thing: one miss in one repeat of two.
    assert summary["roles"]["behaviour"]["recall"]["caught"] == [19, 20]


def _as_module_corpus(monkeypatch, cases):
    """Serve ``cases`` where ``--corpus-module`` would serve a corpus module.

    ``main`` reaches the population through ``review_recall.module_corpus``, so
    the fake replaces THAT -- the same door the operator's ``--corpus-module
    review_defects`` goes through.  ``measure`` is then handed a list of cases
    rather than ``cases=None``, which is what keeps it from digesting the
    shipped corpus the temporary population is not part of.
    """
    import contextlib

    @contextlib.contextmanager
    def fake_module_corpus(name="review_defects", repo=None):
        assert name == "review_defects", name
        yield cases

    monkeypatch.setattr(review_recall, "module_corpus", fake_module_corpus)


def test_the_cost_is_printed_before_the_first_call(repeats, tmp_path, monkeypatch):
    """A repeat count is priced before it is paid, from the corpus on disk.

    The input that breaks it: an estimate moved below the model loop, which is
    how a run is paid for before anyone learns what it costs.  The estimate is
    ``review_recall.corpus_cost``'s, multiplied by the repeats -- one estimator.

    "Before" is measured, not inferred from line order: the wrapper records how
    many calls had already happened at the moment each line was printed, so an
    estimate printed after the model loop fails even though it is not the last
    line.  ``assert estimate[0] < len(lines) - 1`` alone held for that mutation.
    """
    _isolated(monkeypatch, tmp_path)
    cases = _population(tmp_path)
    _as_module_corpus(monkeypatch, cases)
    lines: list[str] = []
    calls: list[int] = []
    #: How many model calls had happened when the estimate line was printed.
    at_estimate: list[int] = []
    inner = _Model([set()] * 2)

    def counted(model, diff, brief):
        calls.append(1)
        return inner(model, diff, brief)

    def out(line):
        lines.append(line)
        if "call(s) x 2 repeat(s)" in line:
            at_estimate.append(len(calls))

    rc = repeats.main(["--check", "--models", "alias-test", "--repeats", "2",
                       "--corpus-module", "review_defects"],
                      out=out, ask=counted)
    assert rc in (0, 1), lines
    estimate = [i for i, line in enumerate(lines) if "call(s) x 2 repeat(s)" in line]
    assert estimate, lines
    cost = review_recall.corpus_cost(cases)
    assert f"{cost['calls'] * 2} call(s)" in lines[estimate[0]]
    # Zero calls had happened when the price was printed: the line is not merely
    # early among the output, it precedes every model call.
    assert at_estimate == [0], (
        f"{at_estimate} call(s) had happened when the estimate printed")
    # The fake is asked once per case per role per repeat -- ``REVIEW_ATTEMPTS``
    # retries happen inside ``land.review_diff``, which the estimate counts and
    # this seam does not see, so the two numbers are different BY CONSTRUCTION.
    assert len(calls) == len(cases) * len(review_recall.roles()) * 2
    assert len(calls) <= cost["calls"] * 2, "the estimate is not an upper bound"


def test_the_repeat_set_is_recorded_once_in_the_one_store(repeats, tmp_path, monkeypatch):
    """Records go through ``review_recall.record``: one store, the whole set.

    The inputs that break it: a module with a store of its own, a run that
    measures and records nothing -- which is how a measurement is lost when
    the console scrolls -- and one write PER REPEAT, where each repeat
    overwrote the entry before it and the store kept only the LAST repeat's
    verdict, losing the spread (the shape the base had). The population is
    ``min_scored()`` defects so that a clean sweep CAN meet the threshold and
    exit 0: over 20 defects every role fails for the sample size alone, which is
    a different claim.

    The write is counted AND the entry is read back: one calibration write
    for the two-repeat set, and that entry says ``n=2`` and carries both
    repeats, which is what tells "recorded the set once" apart from
    "recorded the last repeat once".
    """
    _isolated(monkeypatch, tmp_path)
    need = review_recall.min_scored()
    _as_module_corpus(monkeypatch, _population(tmp_path, defects=need))
    writes: list[int] = []
    real_record = review_recall.record

    def counted_record(result):
        writes.append(1)
        return real_record(result)

    monkeypatch.setattr(review_recall, "record", counted_record)
    rc = repeats.main(["--check", "--models", "alias-test", "--repeats", "2",
                       "--corpus-module", "review_defects"],
                      out=lambda *a: None,
                      ask=_Model([set()] * 2, roles_per_repeat=len(
                          review_recall.roles())))
    assert rc == 0
    # ONE write for the whole set, through the product's own record(): the
    # entry holds both repeats, so nothing is lost between them.
    assert len(writes) == 1, f"recorded {len(writes)} time(s), not once per set"
    stored = land._read_calibration()
    assert review_recall.roles_key("alias-test") in stored
    rec = stored[review_recall.roles_key("alias-test")]
    assert rec["corpus_digest"]
    assert set(rec["roles"]) == set(review_recall.roles())
    assert rec["n"] == 2
    assert rec["roles"]["behaviour"]["recall"]["of"] == 2 * need
    assert [r["recall"]["of"] for r in rec["roles"]["behaviour"]["repeats"]] \
        == [need, need]


@pytest.mark.parametrize("argv", [
    [],
    ["--models"],
    ["--models", "alias-test", "--repeats", "0"],
    ["--models", "alias-test", "--repeats", str(repeats_max := 21)],
    ["--models", "alias-test", "--repeats", "many"],
])
def test_a_usage_error_is_a_refusal_with_exit_code_2(repeats, argv):
    """No model, no repeats, too many, not a number: refused, never measured.

    The input that breaks it: a parser that falls back to a default, which is
    how a bill is run without a model being named for it.
    """
    lines: list[str] = []
    assert repeats.main(argv, out=lines.append) == 2
    assert lines, "a refusal must say why"
    assert 1 <= repeats.REPEATS_DEFAULT <= repeats.REPEATS_MAX < 21


def test_a_repeat_count_outside_the_range_is_refused_by_the_function_too(repeats,
                                                                        tmp_path):
    """The function refuses as well as the verb: a caller cannot pass 0 silently."""
    cases = _population(tmp_path, defects=1, controls=1)
    with pytest.raises(ValueError):
        repeats.run_repeats("alias-test", repeats=0, cases=cases, ask=_Model([set()]))
    with pytest.raises(ValueError):
        repeats.run_repeats("alias-test", repeats=repeats.REPEATS_MAX + 1,
                            cases=cases, ask=_Model([set()]))


def test_the_parser_accepts_both_ends_and_refuses_a_flag_with_no_value(repeats):
    """Each boundary the parser sits on, with the input that would break it.

    A one-inside-an-inclusive-range test is the commonest way a range check
    becomes ``1 < n < MAX``: it refuses the two run sizes a person most often
    asks for.  And ``--repeats`` with nothing after it must be a REFUSAL, not
    an ``IndexError`` raised out of the verb -- a traceback where a script
    expects a refusal it can read (``review_recall``'s corpus-module comment
    records the same defect one module over).

    The inputs that break it: ``1`` or ``REPEATS_MAX`` refused (an exclusive
    bound), and a bare ``--repeats`` indexing past the end of ``argv``.
    """
    lo, _ = repeats._parse(["--models", "m", "--repeats", "1"])
    assert lo is not None and lo["repeats"] == 1, lo

    hi, _ = repeats._parse(["--models", "m", "--repeats", str(repeats.REPEATS_MAX)])
    assert hi is not None and hi["repeats"] == repeats.REPEATS_MAX, hi

    parsed, refusal = repeats._parse(["--models", "m", "--repeats"])
    assert parsed is None
    assert refusal == "--repeats needs a number", refusal


@pytest.mark.parametrize("argv,expected", [
    (["--models", "m", "--corpus-module", "mymod"], "mymod"),
    (["--models", "m", "--corpus-module"], "review_defects"),
    (["--models", "m", "--corpus-module", "-x"], "review_defects"),
])
def test_the_corpus_module_flag_reads_its_name_only_when_one_follows(repeats,
                                                                    argv, expected):
    """A named module is used; a flag with no name falls back to the default.

    The fallback is the sibling's: ``review_recall`` reads ``--corpus-module``
    the same way (a flag followed by no name selects ``review_defects``), so a
    caller who writes it twice gets one meaning rather than two.  The input
    that breaks it: an ``i + 1 < len(argv)`` check off by one, which either
    reads the next flag as a module name or indexes past the end.
    """
    parsed, refusal = repeats._parse(argv)
    assert refusal is None, refusal
    assert parsed["module"] == expected, parsed


def test_the_entry_point_is_refused_without_the_opt_in(repeats, tmp_path,
                                                       monkeypatch):
    """``main`` makes no live call unless ``--check`` was given: the gate.

    The verb is one spelling of this act and ``python -m`` another; both pass
    through ``main``.  Enforcing the opt-in HERE is what makes a text rule in
    the dispatcher a convenience rather than the control -- a second route
    added later cannot reach the live path without the same word.

    The input that breaks it: ``--repeats`` honoured without ``--check``, red
    before the fix, which is the bypass the review found.
    """
    _isolated(monkeypatch, tmp_path)
    calls: list[str] = []

    def counted(model, diff, brief):
        calls.append(diff)
        return {"verdict": "unusable", "findings": [], "notes": ["no answer"],
                "calls": 1}

    lines: list[str] = []
    rc = repeats.main(["--models", "alias-test", "--repeats", "1"],
                      out=lines.append, ask=counted)
    assert rc == 2, lines
    assert not calls, f"a model was asked without the opt-in: {len(calls)} call(s)"
    assert any("--check" in line for line in lines), lines


def test_a_repeat_count_that_is_not_a_whole_number_is_refused(repeats, tmp_path):
    """``many`` is refused by the function, not passed through as a rate.

    The input that breaks it: an ``int()`` whose exception is swallowed, which
    returns ``None`` from a function whose contract is a summary dict -- and
    the caller then reports on a measurement that never happened.
    """
    cases = _population(tmp_path, defects=1, controls=1)
    with pytest.raises(ValueError):
        repeats.run_repeats("alias-test", repeats="many", cases=cases,
                            ask=_Model([set()]))


def test_the_function_accepts_the_two_ends_of_the_range(repeats, tmp_path,
                                                       monkeypatch):
    """``run_repeats`` accepts 1 and ``REPEATS_MAX``, not only the middle.

    The range check exists twice -- once in ``_parse`` for the verb and once in
    ``run_repeats`` for a Python caller -- and an exclusive bound written in
    only one of them is the defect this pins.  One repeat is a point
    measurement, which is exactly what a caller comparing against the old
    single-shot scorer asks for; refusing it silently removes that comparison.

    The input that breaks it: ``1 < repeats < MAX``, which refuses both ends.
    """
    _isolated(monkeypatch, tmp_path)
    cases = _population(tmp_path, defects=1, controls=1)
    for n in (1, repeats.REPEATS_MAX):
        summary = repeats.run_repeats("alias-test", repeats=n, cases=cases,
                                      ask=_Model([set()]))
        assert summary["repeats"] == n, (n, summary)


def test_no_home_path_in_what_this_adds(repeats):
    """The module carries no home path and no site data (repo invariant)."""
    text = open(repeats.__file__, encoding="utf-8").read()
    assert "/home/" not in text
    assert "~/" not in text


def test_the_pooled_bound_is_weaker_than_one_perfect_sample():
    """CONTROL: green on the base and on the branch -- the harness is sane.

    Reads only ``land`` and ``review_recall``, so it cannot be red for the
    module's absence.  It states the fact the table's ``pooled`` column is easy
    to misread: repeating an imperfect sample does not buy the evidence a bigger
    sample would -- 54/60 bounds recall at 81.2 %, below one perfect 20/20.
    """
    assert land.one_sided_bounds(54, 60)["lower"] < land.one_sided_bounds(20, 20)["lower"]
    assert review_recall.min_scored() == 29
    assert land.one_sided_bounds(19, 20)["lower"] < review_recall.THRESHOLD
