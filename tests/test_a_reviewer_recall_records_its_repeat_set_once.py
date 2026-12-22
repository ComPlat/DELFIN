"""A REPEAT SET is recorded once, as one entry holding every repeat and the spread.

Measured on ``origin/main`` 0b423a7f: ``review_repeats.run_repeats`` calls
``review_recall.record(result)`` once per repeat (``review_repeats.py:288``),
and ``record`` keeps ONE entry per key, replacing each role's stored decision
with the newest one (``review_recall.py:296``). The store therefore ends with
only the LAST repeat: after three repeats at recall 1.0, 0.5 and 0.0 it says
"0.0", and the spread the repeats exist to measure survives only on the
console, which scrolls.

The contract this file holds:

* the set is written ONCE (one calibration write), not once per repeat;
* the entry says ``n=3`` and its recall carries min 0.0, mean 0.5, max 1.0
  over the pooled counts 3/6, with the product's own bound on them -- the
  last repeat's verdict alone is not the measurement;
* every repeat's own decision is still IN the entry (an analysis afterwards
  can read what each repeat said);
* the entry's pass is the CONSERVATIVE one: a set meets only when every
  repeat met -- one good repeat out of three does not pass, which a pooled
  rate or an "any repeat" vote would let through;
* ``stored_recall`` -- the reader that shows recall -- gives the pooled value
  and ``n``, and an OLD single-run entry (the shape main wrote) reads back as
  ``n=1`` carrying its own rates, never a crash and never a dropped entry;
* a set that is not one set -- empty, or two different corpora or models --
  is refused before anything is written.

The entry point is ``review_repeats.main`` -- the verb a person types
(``delfin-agent swarm wave recall --repeats N``) -- driven through argv with
the deterministic ``ask`` seam ``review_recall.measure`` already has; the
model is never called. Direct ``record`` / ``stored_recall`` cases below state
the store contract itself, each naming the input that would break it.

RED ON THE BASE for the reason named in each case: ``record`` there indexes
``result["model"]`` (a TypeError on a list -- the base has no repeat set to
record once), and ``stored_recall`` does not exist (AttributeError).
``test_decide_over_pooled_rows_is_the_products_own_decision`` is the control:
it drives ``decide`` as the base defines it and passes on both trees.
"""

from __future__ import annotations

import contextlib

import pytest

from delfin.agent.swarm import land, review_recall, review_repeats


def _isolated(monkeypatch, tmp_path):
    """Redirect the ONE calibration store into ``tmp_path``."""
    monkeypatch.setattr(land, "REVIEW_CALIBRATION", tmp_path / "cal.json")


def _population(tmp_path, *, defects=2, controls=1, tag=""):
    """A tiny population on disk; the rates it supports are exact fractions."""
    cases = []
    for i in range(defects):
        path = tmp_path / f"{tag}d{i}.diff"
        path.write_text(f"diff --git a/{tag}case{i}.py b/{tag}case{i}.py\n"
                        f"+defect {i}\n")
        cases.append({"id": f"{tag}d{i}", "kind": "defect", "diff": str(path),
                      "base_sha": "", "expect": "refuse",
                      "expect_files": [f"{tag}case{i}.py"],
                      "expect_claim_any": []})
    for i in range(controls):
        path = tmp_path / f"{tag}c{i}.diff"
        path.write_text(f"diff --git a/{tag}sound{i}.py b/{tag}sound{i}.py\n"
                        f"+sound {i}\n")
        cases.append({"id": f"{tag}c{i}", "kind": "control", "diff": str(path),
                      "base_sha": "", "expect": "pass",
                      "expect_files": [], "expect_claim_any": []})
    return cases


class _Script:
    """Catches each defect index in ``per_repeat``'s set, repeat by repeat.

    The shape is ``land.review_diff``'s own return: controls always pass (so
    this file is only about recall), and a named defect is refused claiming
    its file, which ``land._case_caught`` counts as caught. The repeat index
    advances when the FIRST diff of the population arrives again -- each
    ``measure`` call walks the population in order, so this is the cycle
    boundary, not an arrival guess.
    """

    def __init__(self, per_repeat):
        self.per_repeat = list(per_repeat)
        self.epoch = 0
        self.first = None
        self.calls: list[tuple[str, str]] = []

    def __call__(self, model, diff, brief):
        self.calls.append((model, brief))
        if diff.startswith("diff --git a/") and "sound" in diff:
            return {"verdict": "pass", "findings": [], "notes": [], "calls": 1}
        if self.first is None:
            self.first = diff
        elif diff == self.first:
            self.epoch += 1
        index = int(diff.split("case")[1].split(".py")[0])
        caught = index in self.per_repeat[min(self.epoch, len(self.per_repeat) - 1)]
        if caught:
            return {"verdict": "refuse",
                    "findings": [{"file": f"case{index}.py", "line": 1,
                                  "claim": "a real defect",
                                  "why_it_matters": "it breaks behaviour"}],
                    "notes": [], "calls": 1}
        return {"verdict": "pass", "findings": [], "notes": [], "calls": 1}


def _as_module_corpus(monkeypatch, cases):
    """Serve ``cases`` where ``--corpus-module`` would serve a corpus module."""

    @contextlib.contextmanager
    def fake_module_corpus(name="review_defects", repo=None):
        assert name == "review_defects", name
        yield cases

    monkeypatch.setattr(review_recall, "module_corpus", fake_module_corpus)


def test_the_recorded_entry_holds_every_repeat_and_the_pooled_summary(
        tmp_path, monkeypatch):
    """THE package claim: 1.0, 0.5, 0.0 leave n=3 with min 0.0, not "the last".

    Three repeats catching 2, 1 and 0 of 2 defects: the entry says n=3, the
    recall says mean 0.5 / min 0.0 / max 1.0 over pooled counts 3/6, and the
    pooled bound is ``land.one_sided_bounds(3, 6)``'s -- the product's own
    number. The input that breaks it: the base, where each repeat overwrites
    the role's stored decision and the final entry holds only the LAST
    repeat's shape -- no ``n``, no ``min``, and a recall of 0.0 presented as
    the whole measurement.
    """
    _isolated(monkeypatch, tmp_path)
    cases = _population(tmp_path)
    summary = review_repeats.run_repeats(
        "alias-test", repeats=3, cases=cases,
        ask=_Script([{0, 1}, {0}, set()]), model_roles=["behaviour"])
    assert summary["roles"]["behaviour"]["recall"]["caught"] == [2, 1, 0]

    stored = land._read_calibration()
    entry = stored[review_recall.roles_key("alias-test")]
    dec = entry["roles"]["behaviour"]
    assert entry["n"] == 3 and dec["n"] == 3, (
        f"the entry says n={entry.get('n')}, not 3 repeats")
    assert len(dec["repeats"]) == 3, "a repeat's own result is missing"
    # Every repeat is in there, per-repeat counts in repeat order.
    assert [r["recall"]["caught"] for r in dec["repeats"]] == [2, 1, 0]
    assert [r["recall"]["of"] for r in dec["repeats"]] == [2, 2, 2]
    rec = dec["recall"]
    assert rec["n"] == 3
    assert rec["mean"] == 0.5 and rec["min"] == 0.0 and rec["max"] == 1.0
    assert rec["caught"] == 3 and rec["of"] == 6
    assert rec["lower"] == land.one_sided_bounds(3, 6)["lower"]
    # The reader a display would use shows the SAME pooled value and n.
    shown = review_recall.stored_recall("alias-test")
    assert shown["n"] == 3
    assert shown["roles"]["behaviour"]["recall"] == rec


def test_the_store_is_written_once_for_the_set_not_once_per_repeat(
        tmp_path, monkeypatch):
    """One entry per set, through the typed verb.

    The input that breaks it: the base, which writes once per repeat, each
    write overwriting the last -- three writes for a three-repeat set, and
    the final entry the third repeat alone. Counted here are the calibration
    WRITES during the run: 3 on the base, exactly 1 for the set here.
    """
    _isolated(monkeypatch, tmp_path)
    cases = _population(tmp_path)
    _as_module_corpus(monkeypatch, cases)
    writes: list[str] = []
    real_write = land._write_calibration

    def counted(cache):
        writes.append("w")
        return real_write(cache)

    monkeypatch.setattr(land, "_write_calibration", counted)
    rc = review_repeats.main(
        ["--check", "--models", "alias-test", "--repeats", "3",
         "--corpus-module", "review_defects"], out=lambda *a: None,
        ask=_Script([{0, 1}, {0}, set()]))
    assert rc in (0, 1), f"a measured sweep over 2 defects must run: {rc}"
    assert len(writes) == 1, (f"the store was written {len(writes)} time(s) for "
                              "one repeat set: the base overwrote its own entry")
    entry = land._read_calibration()[review_recall.roles_key("alias-test")]
    assert entry["n"] == 3


def test_one_good_repeat_out_of_three_does_not_pass_the_set(
        tmp_path, monkeypatch):
    """29, 28... here: perfect, perfect, miss -- the entry does not meet.

    ``min_scored()`` defects so a clean repeat CAN meet (the population size
    is not the blocker here). The input that breaks it: a set-level pass
    taken from the pooled rate or from ``any`` repeat -- with per-repeat
    meets [True, ..., False], both say pass, while repeats are not
    independent and the module's own conservative reading is that the set
    meets only when every repeat met.
    """
    _isolated(monkeypatch, tmp_path)
    need = review_recall.min_scored()
    cases = _population(tmp_path, defects=need)
    full = set(range(need))
    review_recall.record([
        review_recall.measure("alias-test", cases=cases,
                              ask=_Script([{i for i in full if i != drop}]),
                              model_roles=["behaviour"])
        for drop in (None, None, 0)])
    entry = land._read_calibration()[review_recall.roles_key("alias-test")]
    dec = entry["roles"]["behaviour"]
    per_repeat = [r["meets"] for r in dec["repeats"]]
    assert per_repeat == [True, True, False], per_repeat
    assert dec["meets"] is False, (
        "a set whose last repeat missed a defect passed: the set pass must be "
        "every repeat met, not any repeat and not the pooled rate alone")
    assert dec["recall"]["caught"] == 3 * need - 1
    assert dec["recall"]["of"] == 3 * need
    assert dec["recall"]["min"] == (need - 1) / need


def test_a_single_result_still_records_one_repeat_with_its_own_reason(
        tmp_path, monkeypatch):
    """The old spelling (one result) is a set of ONE: n=1, rates carried, no spread."""
    _isolated(monkeypatch, tmp_path)
    cases = _population(tmp_path)
    result = review_recall.measure("alias-test", cases=cases,
                                   ask=_Script([{0, 1}]),
                                   model_roles=["behaviour"])
    review_recall.record(result)
    entry = land._read_calibration()[review_recall.roles_key("alias-test")]
    dec = entry["roles"]["behaviour"]
    assert entry["n"] == 1 and dec["n"] == 1
    rec = dec["recall"]
    assert rec["mean"] == rec["min"] == rec["max"] == 1.0
    assert rec["of"] == 2
    assert dec["reason"] == result["roles"]["behaviour"]["reason"]
    assert dec["meets"] == result["roles"]["behaviour"]["meets"]
    assert dec["scored"] == result["roles"]["behaviour"]["scored"]


def test_an_old_single_run_entry_stays_readable(tmp_path, monkeypatch):
    """Entries the base wrote have no n/spread -- they read as n=1, not a crash.

    The input that breaks it: a reader that indexes ``dec["recall"]["min"]``
    (or ``entry["n"]``) straight away -- KeyError on every stored measurement
    taken before this change. Hand-written below in the base's exact shape.
    """
    _isolated(monkeypatch, tmp_path)
    old = {review_recall.roles_key("legacy-model"): {
        "ts": 1.0, "corpus_digest": "d", "corpus_cases": ["x1"],
        "roles": {"behaviour": {
            "ts": 1.0, "meets": False, "reason": "r", "reasons": ["r"],
            "scored": 18, "ok": 16,
            "recall": {"caught": 16, "of": 18, "lower": 0.656},
            "false_alarm": {"alarms": 2, "of": 6, "rate_at_most": 0.5,
                            "measured": True},
            "corpus_digest": "d"}}}}
    land._write_calibration(old)
    shown = review_recall.stored_recall("legacy-model")
    assert shown is not None and shown["n"] == 1
    dec = shown["roles"]["behaviour"]
    assert dec["meets"] is False
    assert dec["recall"] == {"caught": 16, "of": 18, "lower": 0.656,
                             "n": 1, "mean": 16 / 18, "min": 16 / 18,
                             "max": 16 / 18}
    assert dec["false_alarm"]["rate_at_most"] == 0.5
    # A model nobody measured reads as nothing, not as an empty success.
    assert review_recall.stored_recall("nobody") is None


@pytest.mark.parametrize("why", ["empty", "mixed corpus digest", "mixed model"])
def test_a_set_that_is_not_one_set_is_refused_and_writes_nothing(
        tmp_path, monkeypatch, why):
    """Empty, mixed digest, mixed model: refused, the store untouched.

    The inputs that break it: a ``record([])`` that stores n=0 (a measurement
    that never happened, shown as a measurement), and one that silently pools
    two different corpora or two models into one entry. Built here from two
    real measurements over two different populations, so the refusal is about
    the guard, not about a made-up shape.
    """
    _isolated(monkeypatch, tmp_path)
    cases_a = _population(tmp_path)
    cases_b = _population(tmp_path, defects=3, tag="b")
    ra = review_recall.measure("alias-test", cases=cases_a, ask=_Script([{0, 1}]),
                               model_roles=["behaviour"])
    rb = review_recall.measure("alias-test", cases=cases_b, ask=_Script([{0, 1}]),
                               model_roles=["behaviour"])
    rc = review_recall.measure("other-model", cases=cases_a, ask=_Script([{0, 1}]),
                               model_roles=["behaviour"])
    payload = {"empty": [], "mixed corpus digest": [ra, rb],
               "mixed model": [ra, rc]}[why]
    with pytest.raises(ValueError):
        review_recall.record(payload)
    assert land._read_calibration() == {}, "a refused set still wrote"


def test_decide_over_pooled_rows_is_the_products_own_decision():
    """CONTROL, green on the base and the branch: ``decide`` over pooled rows.

    This drives ``review_recall.decide`` (which the stored per-repeat
    decisions come from) exactly as the base defines it: rows of a
    2-defect/1-control population answered as caught 3 times and missed 3
    times must give the decision ``decide`` itself gives, with the product's
    bound. A green branch with a red control would mean the harness, not the
    change, broke.
    """
    rows = ([{"case": "d0", "expect": "refuse", "ok": True, "counted": True,
              "verdict": "refuse"},
             {"case": "d1", "expect": "refuse", "ok": False, "counted": True,
              "verdict": "pass"},
             {"case": "c0", "expect": "pass", "ok": True, "counted": True,
              "verdict": "pass"}] * 3)
    dec = review_recall.decide("behaviour", rows)
    assert dec["recall"]["caught"] == 3 and dec["recall"]["of"] == 6
    assert dec["recall"]["lower"] == land.one_sided_bounds(3, 6)["lower"]
    assert dec["false_alarm"]["alarms"] == 0 and dec["false_alarm"]["of"] == 3
    assert dec["meets"] is False


def test_the_verb_reads_the_entry_back_and_reports_what_was_stored(
        tmp_path, monkeypatch, capsys):
    """The verb a person types reports the STORE, not the summary it built.

    ``record`` writing a correct entry is half the package; the other half is
    that whoever reads recall SEES the pooled value and ``n``. Driven here
    through ``review_repeats.main`` -- the boundary ``delfin-agent swarm wave
    recall --repeats N`` reaches (``cli_swarm.py:457``), not the helper -- so a
    ``stored_recall`` nothing calls would fail this file.

    The input that breaks it: a closing line that restates ``summary``
    (true even when the store kept nothing), and a reader that is never
    reached from the verb. Both print an ``n`` no entry backs, which is the
    "reported what was kept as if it were the measurement" defect.
    """
    # The script the verb's four roles are answered under: per repeat, the
    # defect indices caught. 1.0, 0.5 and 0.0 over two defects.
    per = [{0, 1}, {0}, set()]
    epoch: dict[str, int] = {}
    first: dict[str, str | None] = {}

    def ask(model, diff, brief):
        # The repeat boundary is a PASS over the population, which starts when
        # the population's first case is asked again under the same role. The
        # same case under a DIFFERENT role's brief is a different question, so
        # the mark is per role: a counter shared between roles would report
        # repeats for a population never measured that often.
        role = brief.split("REVIEWER (")[1].split(")")[0]
        if role not in first:
            first[role] = diff
            epoch[role] = 0
        elif diff == first[role]:
            epoch[role] += 1
        if "sound" in diff:
            return {"verdict": "pass", "findings": [], "notes": [], "calls": 1}
        idx = int(diff.split("case")[1].split(".py")[0])
        caught = idx in per[epoch[role] % len(per)]
        if caught:
            return {"verdict": "refuse",
                    "findings": [{"file": f"case{idx}.py", "line": 1,
                                  "claim": "a real defect",
                                  "why_it_matters": "it breaks behaviour"}],
                    "notes": [], "calls": 1}
        return {"verdict": "pass", "findings": [], "notes": [], "calls": 1}

    _isolated(monkeypatch, tmp_path)
    cases = _population(tmp_path)
    _as_module_corpus(monkeypatch, cases)
    lines: list[str] = []
    rc = review_repeats.main(
        ["--check", "--models", "alias-test", "--repeats", "3",
         "--corpus-module", "review_defects"],
        out=lines.append, ask=ask)
    assert rc in (0, 1), f"a measured sweep over 2 defects must run: {rc}"
    closing = [ln for ln in lines if "as ONE entry" in ln]
    assert closing, f"the verb printed no recorded line: {lines}"
    said = closing[0]
    assert "n=3" in said, f"the verb does not report the stored n: {said!r}"
    # The number it printed is the one the store holds, not a restatement of
    # the summary: build the same percentage from the entry itself.
    entry = land._read_calibration()[review_recall.roles_key("alias-test")]
    assert entry["n"] == 3
    # The role the line reports is the entry's FIRST, which is ``roles()[0]``
    # over the roles the wave runs -- not a fixed name. Pinning "behaviour"
    # only held while four roles existed and behaviour sorted first; a fifth
    # reviewer focus (adversary) sorts ahead of it, and the property under
    # test is the store's order, not that particular name.
    role = next(r for r in review_recall.roles() if r in entry["roles"])
    rate = entry["roles"][role]["recall"]
    assert f"mean {100 * rate['mean']:.1f}%" in said, (
        f"the verb printed a mean the store does not hold: {said!r} vs {rate!r}")
    assert f"min {100 * rate['min']:.1f}%" in said
    assert f"max {100 * rate['max']:.1f}%" in said
    # The spread is a real one for this population: 1.0, 0.5, 0.0.
    assert (rate["min"], rate["mean"], rate["max"]) == (0.0, 0.5, 1.0), rate
    # The ROLE the line reports is the entry's first, and the entry's order is
    # deterministic. ``record`` used to iterate a SET of the roles seen, whose
    # order depends on the hash seed: the same measurement wrote its roles in a
    # different order each run, so a reader taking the first role reported a
    # different role's recall. Pinned to ``roles()``, which is the order the
    # four reviewers run in -- not to one incidental ordering.
    stored_order = list(entry["roles"])
    assert stored_order == [r for r in review_recall.roles() if r in stored_order], (
        f"the entry's roles are not in roles() order: {stored_order}")
    assert stored_order[0] == role, (
        f"the verb reported {role!r}, the store's first role is {stored_order[0]!r}")

