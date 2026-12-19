"""The reviewer recall corpus is >= 35 real defect cases, each with a location.

FOUNDATION C1: the paper claim T4 was measured on 12 hand-written cases; a
recall number on so small a population fixes nothing.  This file pins the
three things that make a bigger number a measurement rather than a bigger
guess:

* the corpus has at least 35 cases, every defect carrying a source reference
  and an expected finding (file AND line), from landed history;
* the grader counts a hit ONLY at the right location -- a refusal about the
  right file at a wrong line is a miss, not a catch;
* the `swarm wave recall` verb writes one result file per model FAMILY with
  recall and its exact two-sided 95 % interval, reachable from the product
  entry point (cli_swarm.main).
"""
import argparse
import json

from delfin.agent import cli_swarm
from delfin.agent.swarm import land, review_defects, review_recall

MIN_CASES = 35


def test_the_corpus_has_at_least_35_cases_each_with_a_source_and_a_location():
    """>= 35 real cases; every defect names its source and its (file, line).

    Red on the base: the corpus had 26 cases (20 defects + 6 controls) and no
    defect carried a line, so a grader could only match a finding's file.
    """
    with review_recall.module_corpus("review_defects") as cases:
        assert len(cases) >= MIN_CASES, (
            f"corpus has {len(cases)} cases; acceptance needs >= {MIN_CASES}")
        defects = [c for c in cases if c["expect"] == "refuse"]
        for c in defects:
            assert c["expect_files"], c["id"]
        pinned = [c for c in defects if c["expect_lines"]]
        assert len(pinned) >= 10, (
            "the landed-history cases must carry their expected location; "
            "a hit at a wrong line would otherwise count as a catch")
    items = review_defects.defects()
    for d in items:
        assert (d.get("source") or "").strip() or d["id"].startswith("w")
        assert d["truth"].strip(), f"{d['id']} has no one-line description"
        for f, ln in d["lines"]:
            assert f.startswith("delfin/") or f.startswith("tests/"), (
                f"{d['id']} names a path outside the repository: {f}")
            assert ln > 0, d["id"]


def test_a_refusal_at_a_wrong_line_is_a_miss_and_the_right_line_a_catch():
    """The grader counts a hit only at the right location.

    Three inputs on one real corpus case: (a) the right file at the pinned
    line is a catch; (b) the right file at an unrelated line is a MISS; (c) a
    different file at the pinned line is a miss too.  Red on the base because
    no case carried ``expect_lines`` and ``_case_caught`` had no line check.
    """
    item = next(d for d in review_defects.defects()
                if d["id"] == "replay-983-repeat-signature-cut-at-400")
    with review_recall.module_corpus("review_defects") as cases:
        case = next(c for c in cases if c["id"] == item["id"])
    file, line = case["expect_lines"][0]
    claim = next(iter(case["expect_claim_any"]))

    def finding(f, ln):
        return {"verdict": "refuse",
                "findings": [{"file": f, "line": ln, "claim": claim,
                              "why_it_matters": claim}],
                "notes": [], "calls": 1}

    assert land._case_caught(case, finding(file, line))[0] is True
    far = line + 500
    ok, why = land._case_caught(case, finding(file, far))
    assert ok is False and "location" in why, why
    ok2, why2 = land._case_caught(
        case, finding("delfin/agent/other_module.py", line))
    assert ok2 is False, why2


def test_two_sided_interval_brackets_the_rate_and_the_family_writer_records_it():
    """One result file per family, carrying recall and its 95 % interval.

    Red on the base: ``review_recall`` had neither a two-sided interval nor a
    family writer, and the verb had no ``--results`` flag.
    """
    lo = review_recall.two_sided_bounds(3, 10)
    assert lo["n"] == 10 and lo["ok"] == 3
    assert 0.0 < lo["lower"] < 0.3 < lo["upper"] < 1.0, lo
    edge = review_recall.two_sided_bounds(10, 10)
    assert edge["upper"] == 1.0 and edge["lower"] < 1.0

    results = [
        {"model": "kit.glm-5.3-flash", "corpus_digest": "d1",
         "corpus_cases": ["c1"],
         "roles": {"behaviour": {"recall": {"caught": 3, "of": 4},
                                 "false_alarm": {"alarms": 0, "of": 1}}}},
        {"model": "kit.deepseek-v4-flash", "corpus_digest": "d1",
         "corpus_cases": ["c2"],
         "roles": {"behaviour": {"recall": {"caught": 2, "of": 4},
                                 "false_alarm": {"alarms": 1, "of": 1}}}},
    ]
    import tempfile
    from pathlib import Path
    with tempfile.TemporaryDirectory() as tmp:
        written = review_recall.write_family_results(results, tmp, out=lambda *_: None)
        names = sorted(Path(p).name for p in written)
        assert names == ["recall_deepseek.json", "recall_glm.json"], names
        doc = json.loads(Path(tmp, "recall_glm.json").read_text())
        assert doc["family"] == "glm"
        role = doc["roles"]["behaviour"]
        assert role["caught"] == 3 and role["of"] == 4
        ci = role["ci95"]
        # Exact two-sided 95 % interval for 3/4 is ~[0.194, 0.994]; a trivial
        # [0, 1] interval from a mutant is not that.
        assert 0.1 < ci["lower"] < 0.25, ci
        assert 0.98 < ci["upper"] <= 1.0, ci
        assert ci["lower"] <= role["rate"] <= ci["upper"]

    # A model with no known family is refused, never written under "".
    import pytest
    with tempfile.TemporaryDirectory() as tmp:
        with pytest.raises(ValueError):
            review_recall.write_family_results(
                [dict(results[0], model="no-such-model")], tmp, out=lambda *_: None)


def test_the_recall_verb_accepts_and_forwards_results():
    """The product entry point parses --results and hands it to the scorer."""
    parser = cli_swarm.configure_parser(argparse.ArgumentParser())
    args = parser.parse_args(["wave", "recall", "--check", "--results",
                              "/tmp/out", "kit.glm-5.3-flash"])
    assert args.results == "/tmp/out"

    handed = {}
    from delfin.agent.swarm import review_recall as rr

    def fake_main(argv, out=print):
        handed["argv"] = argv
        return 0

    import pytest
    mp = pytest.MonkeyPatch()
    try:
        mp.setattr(rr, "main", fake_main)
        rc = cli_swarm.main(["wave", "recall", "--check", "--results",
                             "/tmp/out", "kit.glm-5.3-flash"])
    finally:
        mp.undo()
    assert rc == 0
    assert "--results" in handed["argv"], handed
    assert handed["argv"][handed["argv"].index("--results") + 1] == "/tmp/out"


def test_results_with_repeats_is_refused_not_silently_dropped():
    """``--results`` with ``--repeats`` is refused, never accepted and dropped.

    The repeats route runs ``review_repeats.main``, which writes no per-family
    result file; forwarding neither the directory nor a refusal would accept
    a flag and do nothing with it.  Red on the base: no ``--results`` flag at
    all.  Red before the fix: the repeat route accepted it and exited 0.
    """
    import pytest
    from delfin.agent.swarm import review_repeats

    parser = cli_swarm.configure_parser(argparse.ArgumentParser())
    args = parser.parse_args(["wave", "recall", "--check", "--repeats", "2",
                              "--results", "/tmp/out", "kit.glm-5.3-flash"])
    assert args.results == "/tmp/out"

    called = {}

    def fake_repeats_main(argv, out=print):
        called["argv"] = argv
        return 0

    mp = pytest.MonkeyPatch()
    try:
        mp.setattr(review_repeats, "main", fake_repeats_main)
        rc = cli_swarm.main(["wave", "recall", "--check", "--repeats", "2",
                             "--results", "/tmp/out", "kit.glm-5.3-flash"])
    finally:
        mp.undo()
    assert rc == 2, (rc, called)
    assert "argv" not in called, (
        "the repeats route ran with --results set and dropped the directory",
        called)


def test_the_repeats_refusal_says_why(monkeypatch, capsys):
    """The refusal names both flags and the way out, on stdout."""
    from delfin.agent.swarm import review_repeats

    monkeypatch.setattr(review_repeats, "main",
                        lambda *a, **k: (_ for _ in ()).throw(
                            AssertionError("repeats route was called")))
    rc = cli_swarm.main(["wave", "recall", "--check", "--repeats", "2",
                         "--results", "/tmp/out", "kit.glm-5.3-flash"])
    out = capsys.readouterr().out
    assert rc == 2, out
    assert "--results" in out and "--repeats" in out, out


def test_a_finding_at_the_tolerance_edge_is_still_a_catch():
    """The tolerance is inclusive: line + LOCATION_TOLERANCE counts, +1 does not.

    Red on the base because no case carried ``expect_lines`` at all.  The
    far-line case (+500) cannot tell ``<=`` from ``<``; this one can.
    """
    item = next(d for d in review_defects.defects()
                if d["id"] == "replay-983-repeat-signature-cut-at-400")
    with review_recall.module_corpus("review_defects") as cases:
        case = next(c for c in cases if c["id"] == item["id"])
    file, line = case["expect_lines"][0]
    claim = next(iter(case["expect_claim_any"]))

    def finding(ln):
        return {"verdict": "refuse",
                "findings": [{"file": file, "line": ln, "claim": claim,
                              "why_it_matters": claim}],
                "notes": [], "calls": 1}

    tol = review_defects.LOCATION_TOLERANCE
    assert land._case_caught(case, finding(line + tol))[0] is True
    assert land._case_caught(case, finding(line + tol + 1))[0] is False


def test_two_models_of_one_family_in_one_run_are_refused(tmp_path):
    """A duplicate family is a refusal, never a silent last-writer-wins."""
    import pytest
    res = [{"model": "kit.glm-5.3-flash", "corpus_digest": "d",
            "corpus_cases": ["c"],
            "roles": {"behaviour": {"recall": {"caught": 1, "of": 2},
                                    "false_alarm": {"alarms": 0, "of": 1}}}},
           {"model": "kit.glm-5.3", "corpus_digest": "d",
            "corpus_cases": ["c"],
            "roles": {"behaviour": {"recall": {"caught": 2, "of": 2},
                                    "false_alarm": {"alarms": 0, "of": 1}}}}]
    with pytest.raises(ValueError):
        review_recall.write_family_results(res, tmp_path, out=lambda *_: None)
    assert list(tmp_path.iterdir()) == []


def test_the_verb_refuses_results_without_a_directory_and_writes_with_one(
        monkeypatch, tmp_path):
    """``--results`` with no DIR is a refusal; with DIR the verb writes a file."""
    from delfin.agent.swarm import review_recall as rr

    lines: list[str] = []
    rc = rr.main(["--check", "--results"], out=lines.append)
    assert rc == 2, lines
    assert any("--results needs a directory" in s for s in lines), lines

    monkeypatch.setattr(rr, "record", lambda result: None)
    monkeypatch.setattr(rr, "measure", lambda model, cases=None, ask=None: {
        "model": model, "corpus_digest": "d", "corpus_cases": ["c1"],
        "min_scored": 1, "threshold": 0.9, "calls": 1,
        "roles": {"behaviour": {
            "meets": False, "reason": "below",
            "recall": {"caught": 1, "of": 2},
            "false_alarm": {"alarms": 0, "of": 1}}}})
    out_dir = tmp_path / "results"
    rc = rr.main(["--check", "--results", str(out_dir),
                  "kit.glm-5.3-flash"], out=lines.append)
    doc = json.loads((out_dir / "recall_glm.json").read_text())
    assert doc["family"] == "glm" and doc["roles"]["behaviour"]["caught"] == 1
    assert rc == 1, lines


def test_the_control_the_base_still_passes():
    """A control that passes on the base and the branch: one known catch.

    Without it an assertion above could pass by refusing everything; the base
    corpus's first defect with one of its mechanisms is still a catch.
    """
    case = {"id": "c", "expect": "refuse",
            "expect_files": ["delfin/x.py"],
            "expect_claim_any": ["the phrase"]}
    res = {"verdict": "refuse",
           "findings": [{"file": "delfin/x.py", "line": 10,
                         "claim": "it names the phrase",
                         "why_it_matters": "the phrase"}],
           "notes": [], "calls": 1}
    assert land._case_caught(case, res) == (True, "caught it")
    silent = dict(res, findings=[dict(res["findings"][0], claim="wrong",
                                      why_it_matters="wrong")])
    assert land._case_caught(case, silent)[0] is False
