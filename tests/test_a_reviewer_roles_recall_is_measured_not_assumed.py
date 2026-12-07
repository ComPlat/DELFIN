"""A reviewer role's recall is measured, and an insufficient sample says so.

Foundation gate H3 asks whether the four zz-rev reviewers reach 90 % recall on
real defects.  ``land --calibrate`` scores a model as ONE reviewer, under the
brief stored beside each case; it cannot answer H3, because the wave runs four
roles with four different instructions.  ``review_recall`` puts each corpus
case to a model under ``compose.reviewer_brief(role)`` -- the same text the
wave itself hands that role -- and decides per role.

The properties this file holds, and the input that would break each:

* the brief actually sent is the ROLE's brief from the compose path, not the
  case's own stored brief.  Breaks if ``review_for_role`` forwards the wrong
  text: the fake records what it was asked, and the assertion names it.
* a perfect sweep of the shipped corpus does NOT meet 90 %, because a perfect
  12/12 bounds the true rate at 77.9 %.  Breaks if ``decide`` reads the point
  estimate instead of the bound, or drops the sample-size rule.
* a missed case is reported as a MISS, distinctly from a too-small sample.
  Breaks if the two failure modes collapse into one "False".
* one unusable answer is not scored as a wrong judgement but still blocks the
  threshold, which is ``calibration_bounds``' existing contract, reused.
* the cost figure says it is an estimate and carries its basis.  Breaks if a
  report could quote a token count that looks measured.

The model is never called: ``ask`` is the seam the live path also goes
through, and the fake answers with the shape ``land.review_diff`` returns.
Nothing here binds to the host, and nothing writes real calibration state.
"""

from __future__ import annotations

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import compose, land


class _Recall:
    """``review_recall``, imported on first use.

    A module-scope import of it makes this file UNCOLLECTABLE on the base,
    where the module does not exist: pytest reports one import error, exits 4,
    and none of the other tests here is collected -- the land gate then has no
    verdict for the file at all instead of a red case per test. Importing on
    access keeps every test collectable, so each fails on the base with the
    reason it names.
    """

    def _module(self):
        from delfin.agent.swarm import review_recall

        return review_recall

    def __getattr__(self, name):
        return getattr(self._module(), name)

    def __setattr__(self, name, value):
        setattr(self._module(), name, value)


review_recall = _Recall()


def _fake(caught_files, *, verdict=None, calls=1):
    """An ``ask`` that refuses about ``caught_files`` and records its prompts."""
    seen = []

    def ask(model, diff, brief):
        seen.append({"model": model, "diff": diff, "brief": brief})
        v = verdict or ("refuse" if caught_files else "pass")
        findings = [{"file": f, "line": 1, "claim": "a defect",
                     "why_it_matters": "it matters"} for f in caught_files]
        return {"verdict": v, "findings": findings, "notes": [], "calls": calls}

    ask.seen = seen
    return ask


def _one_case(role="behaviour"):
    """A single-case result: the population is stated, never assumed."""
    case = land.corpus_cases()[0]
    rows = [{"case": case["id"], "expect": case["expect"],
             "verdict": "refuse", "ok": True, "counted": True}]
    return review_recall.decide(role, rows)


def test_the_role_brief_is_the_one_compose_hands_that_role():
    """The text sent is the ROLE's brief, built by the compose path."""
    base = "0" * 40
    ask = _fake({"delfin/agent/honesty_scan.py"})
    review_recall.review_for_role("alias-test", "tests", "a diff", base=base,
                                  ask=ask)
    sent = ask.seen[0]["brief"]
    assert sent == compose.reviewer_brief(
        "tests", run=f"recall-{base[:12]}", land_ref=f"recall-{base[:12]}",
        base=base)
    # And it is that role: the focus text, not another role's.
    assert "Every new or changed test must be able to fail" in sent
    assert "Nothing that worked before may work worse" not in sent


def test_a_role_the_wave_does_not_run_is_refused_not_scored():
    """An unknown role raises rather than being measured as something else."""
    with pytest.raises(compose.wave.WaveError):
        review_recall.review_for_role("m", "no-such-role", "d", base="0" * 40)


def test_a_perfect_sweep_of_a_small_corpus_does_not_meet_the_threshold():
    """The sample size is the measurement: 1/1 is 100 % and establishes nothing."""
    dec = _one_case()
    assert dec["meets"] is False
    assert "needed to establish" in dec["reason"]
    # min_scored is derived from the product's own bound, not written down.
    assert review_recall.min_scored() == 29
    assert land.one_sided_bounds(12, 12)["lower"] < review_recall.THRESHOLD


def test_a_small_sample_that_was_all_MISSED_says_missed_not_perfect_sweep():
    """The branch that matters: a miss is reported as a miss at ANY sample size.

    Found by scoring the 21 real defects with a fake that catches nothing: the
    reason said "a perfect sweep of 21 bounds the catch rate at 0.0 %" -- the
    sample-size branch fired on a 0/21 run and called it perfect. The input that
    breaks it is exactly this: every case missed, n below the minimum.
    """
    rows = [{"case": f"c{i}", "expect": "refuse", "verdict": "pass",
             "ok": False, "counted": True} for i in range(21)]
    dec = review_recall.decide("behaviour", rows)
    assert dec["meets"] is False
    assert dec["ok"] == 0
    assert "missed 21 of 21" in dec["reason"]
    assert "perfect sweep" not in dec["reason"].split(".")[0]
    # It still says the sample was too small -- as a second fact, not instead.
    assert "29 cases are needed" in dec["reason"]


def test_a_large_enough_corpus_all_caught_meets_the_threshold():
    """The positive control: at the derived size, all-caught clears 90 %."""
    n = review_recall.min_scored()
    rows = [{"case": f"c{i}", "expect": "refuse", "verdict": "refuse",
             "ok": True, "counted": True} for i in range(n)]
    dec = review_recall.decide("behaviour", rows)
    assert dec["meets"] is True
    assert dec["ok"] == n == dec["scored"]


def test_a_missed_case_is_reported_as_a_miss_not_as_a_small_sample():
    """Two failure modes, named differently: only one is about the reviewer."""
    n = review_recall.min_scored()
    rows = [{"case": f"c{i}", "expect": "refuse", "verdict": "refuse",
             "ok": i != 0, "counted": True} for i in range(n)]
    dec = review_recall.decide("behaviour", rows)
    assert dec["meets"] is False
    assert "missed 1 of" in dec["reason"]
    assert "needed to establish" not in dec["reason"]
    assert dec["ok"] == n - 1


def test_an_unusable_answer_blocks_the_threshold_without_counting_as_wrong():
    """An unanswered case is not a wrong judgement, and still blocks the pass."""
    n = review_recall.min_scored()
    rows = [{"case": f"c{i}", "expect": "refuse", "verdict": "refuse",
             "ok": True, "counted": True} for i in range(n)]
    rows[0] = {"case": "c0", "expect": "refuse", "verdict": "unusable",
               "ok": False, "counted": True}
    dec = review_recall.decide("behaviour", rows)
    assert dec["meets"] is False
    assert dec["bounds"]["not_measured"]["n"] == 1
    # Scored count is the answered ones, so the rate is not diluted.
    assert dec["scored"] == n - 1


def test_the_cost_figure_names_itself_an_estimate():
    """A number a report might quote has to carry its basis."""
    est = review_recall.cost_estimate(40_000, 3_000, 21)
    assert est["calls"] == 84
    assert "estimate" in est["basis"]
    assert est["total_tokens"] > 0


def test_measure_runs_every_role_and_records_per_role(tmp_path, monkeypatch):
    """Through the product path: every role measured, stored under its own key.

    Drives ``land``'s real read/write of the calibration file (pointed at a
    temporary path) rather than a store of this module's own -- there is one.
    """
    monkeypatch.setattr(land, "REVIEW_CALIBRATION", tmp_path / "cal.json")
    ask = _fake({"delfin/agent/honesty_scan.py"})
    result = review_recall.measure("alias-test", ask=ask)
    assert set(result["roles"]) == set(review_recall.roles())
    assert len(ask.seen) == len(result["corpus_cases"]) * len(review_recall.roles())
    review_recall.record(result)
    stored = land._read_calibration()
    assert stored["alias-test"]["roles"]["tests"]["scored"] == result[
        "roles"]["tests"]["scored"]


def test_the_cli_verb_reaches_the_module(monkeypatch, capsys):
    """``delfin-agent swarm recall`` is a real entry point, not a mention.

    ``--check`` is passed explicitly because the scorer is opt-in: the verb
    forwards the flag it was given and does not synthesize one, which is what
    keeps a bare invocation bare. This test's claim is dispatch, not the flag
    default (``test_recall_dispatch_without_flags_sends_only_models`` holds it).
    """
    called = {}

    def fake_main(argv):
        called["argv"] = argv
        return 0

    monkeypatch.setattr(review_recall, "main", fake_main)
    # It sits beside `land` under `wave`, so the words after "swarm" are these.
    rc = cli_swarm.main(["wave", "recall", "--check", "alias-a", "alias-b"])
    assert rc == 0
    assert called["argv"] == ["--check", "alias-a", "alias-b"]


def test_the_cli_verb_without_a_model_does_not_measure_anything():
    """No model id is an error, not a silent measurement of nobody.

    Reached through the product entry point (``cli_swarm.main``), which is the
    path a person's ``delfin-agent swarm wave recall`` takes. The exit code is
    the claim and it needs no capture: 2 is the product's refusal, and a verb
    that fell through to a bare import or a TypeError cannot return it.
    """
    assert cli_swarm.main(["wave", "recall", "--check"]) == 2


def test_no_home_path_in_what_this_adds():
    """The module carries no home path (repo invariant: no site data)."""
    import delfin.agent.swarm.review_recall as mod
    text = open(mod.__file__, encoding="utf-8").read()
    assert "/home/" not in text
    assert "~/" not in text


def test_an_external_corpus_loads_and_scores_through_the_same_path(tmp_path):
    """``--corpus DIR`` reaches measure(): one scorer, two populations.

    Built from a diff written HERE, in the shape a real one has, so the test
    binds to nothing the machine happens to hold: it passed on the arm and
    failed on the merge only because ``git show HEAD`` prints no diff for a
    merge commit, which is live repository state, not a property of the code.
    An external corpus that would load as empty must REFUSE -- an empty
    population scores every role at 0/0 and reads as "nothing failed".
    """
    import json
    from pathlib import Path

    diff = (
        "diff --git a/delfin/agent/swarm/review_recall.py b/delfin/agent/swarm/review_recall.py\n"
        "--- a/delfin/agent/swarm/review_recall.py\n"
        "+++ b/delfin/agent/swarm/review_recall.py\n"
        "@@ -1,2 +1,2 @@\n"
        "-old line\n"
        "+def measure():  # review_recall\n"
    )
    assert diff.strip(), "the case needs a diff body to point at"
    (tmp_path / "d1.diff").write_text(diff)
    (tmp_path / "manifest.json").write_text(json.dumps({"cases": [{
        "id": "x1", "expect": "refuse", "diff": "d1.diff", "base_sha": "0" * 40,
        "expect_files": ["delfin/agent/swarm/review_recall.py"],
        "expect_claim": ["review_recall"]}]}))

    cases = review_recall.load_corpus(tmp_path)
    assert cases[0]["diff"] == str((tmp_path / "d1.diff").resolve())

    ask = _fake({"delfin/agent/swarm/review_recall.py"})
    # The fake's claim text must carry the case's own token, as a real finding
    # would: the token is what proves the reviewer named THIS defect.
    inner = ask

    def ask(model, diff, brief):
        res = inner(model, diff, brief)
        for f in res["findings"]:
            f["claim"] = "review_recall is measured here"
        return res

    result = review_recall.measure("alias-test", ask=ask, cases=cases,
                                   model_roles=["behaviour"])
    assert result["roles"]["behaviour"]["ok"] == 1
    # A digest for the external population is not the shipped one's.
    assert result["corpus_digest"].startswith("external:")

    # The CLI path refuses a corpus that would measure nothing.
    empty = tmp_path / "empty"
    empty.mkdir()
    (empty / "manifest.json").write_text(json.dumps({"cases": []}))
    assert review_recall.main(["--check", "--corpus", str(empty), "m"]) == 2
    # And one that is not there at all.
    assert review_recall.main(["--check", "--corpus", str(tmp_path / "nope"),
                               "m"]) == 2
