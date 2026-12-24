"""A seeded case set scores what each review tier recorded, through one scorer.

The case set (diffs plus hidden answers) lives outside the repository; these
tests build a synthetic one in tmp_path. What is pinned: a recorded answer is
scored by the same catch rule as a live one (file AND mechanism), recall and
false alarms are separate, a case a tier never answered is named and kept out
of both rates, prose reports are split so a mechanism is credited only to the
file its own passage names, and the first-pass yield is counted per model.
"""
import argparse
import json

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import review_recall


def _case_set(tmp_path):
    tmp_path.mkdir(parents=True, exist_ok=True)
    (tmp_path / "d1.diff").write_text("diff --git a/pkg/units.py b/pkg/units.py\n+x = 1\n")
    (tmp_path / "d2.diff").write_text("diff --git a/pkg/guard.py b/pkg/guard.py\n+y = 2\n")
    (tmp_path / "c1.diff").write_text("diff --git a/pkg/doc.md b/pkg/doc.md\n+z\n")
    manifest = {"cases": [
        {"id": "d1", "diff": "d1.diff", "expect": "refuse", "severity": "high",
         "expect_files": ["pkg/units.py"], "expect_claim_any": ["kcal", "factor"]},
        {"id": "d2", "diff": "d2.diff", "expect": "refuse", "severity": "low",
         "expect_files": ["pkg/guard.py"], "expect_claim_any": ["not normalised"]},
        {"id": "c1", "diff": "c1.diff", "expect": "pass"},
    ]}
    (tmp_path / "manifest.json").write_text(json.dumps(manifest))
    return review_recall.load_corpus(tmp_path)


def _write(path, rows):
    path.write_text("\n".join(json.dumps(r) for r in rows) + "\n")
    return path


def test_each_tier_gets_its_own_recall_and_false_alarm_rate(tmp_path):
    cases = _case_set(tmp_path / "set")
    rec = _write(tmp_path / "rec.jsonl", [
        # tier A: names d1 right, refuses d2 about the WRONG file, passes c1
        {"case": "d1", "tier": "A", "verdict": "refuse",
         "findings": [{"file": "pkg/units.py", "claim": "the kcal factor is inverted"}]},
        {"case": "d2", "tier": "A", "verdict": "refuse",
         "findings": [{"file": "pkg/other.py", "claim": "path not normalised"}]},
        {"case": "c1", "tier": "A", "verdict": "pass", "findings": []},
        # tier B: misses d1, never saw d2, refuses the sound change
        {"case": "d1", "tier": "B", "verdict": "pass", "findings": []},
        {"case": "c1", "tier": "B", "verdict": "refuse",
         "findings": [{"file": "pkg/doc.md", "claim": "typo"}]},
    ])
    got = review_recall.score_recorded(cases, review_recall.load_recorded(rec))
    a, b = got["tiers"]["A"], got["tiers"]["B"]
    assert (a["recall"]["caught"], a["recall"]["of"]) == (1, 2)
    assert a["missed"] == ["d2"] and a["false_alarms"] == [] and a["unrecorded"] == []
    assert a["by_severity"] == {"high": {"caught": 1, "of": 1},
                                "low": {"caught": 0, "of": 1}}
    assert (a["false_alarm"]["alarms"], a["false_alarm"]["of"]) == (0, 1)
    assert (b["recall"]["caught"], b["recall"]["of"]) == (0, 1)
    assert b["unrecorded"] == ["d2"], "a case the tier never saw is named, not a miss"
    assert b["false_alarms"] == ["c1"]
    assert (b["false_alarm"]["alarms"], b["false_alarm"]["of"]) == (1, 1)


def test_a_prose_report_credits_a_mechanism_only_to_its_own_passage():
    text = ("Summary of the review.\n\n"
            "- F1 pkg/units.py:12 the kcal factor is applied twice\n"
            "- F2 pkg/guard.py:40 the docstring is stale\n\n"
            "Another note: the path is not normalised somewhere.\n")
    found = review_recall.findings_from_text(text)
    assert [f["file"] for f in found] == ["pkg/units.py", "pkg/guard.py"]
    case = {"expect": "refuse", "expect_files": ["pkg/guard.py"],
            "expect_claim_any": ["not normalised"]}
    from delfin.agent.swarm import land
    ok, _ = land._case_caught(case, {"verdict": "refuse", "findings": found})
    assert not ok, "the mechanism sits in a passage that names no file"
    ok, _ = land._case_caught(
        {"expect": "refuse", "expect_files": ["units.py"], "expect_claim_any": ["kcal"]},
        {"verdict": "refuse", "findings": found})
    assert ok


def test_each_table_row_of_a_report_is_its_own_finding():
    text = ("| # | file:line | what is wrong |\n"
            "|---|---|---|\n"
            "| 1 | pkg/guard.py:4 | docstring is stale |\n"
            "| 2 | pkg/units.py:9 | path not normalised before the check |\n")
    found = review_recall.findings_from_text(text)
    from delfin.agent.swarm import land
    ok, _ = land._case_caught(
        {"expect": "refuse", "expect_files": ["pkg/guard.py"],
         "expect_claim_any": ["not normalised"]},
        {"verdict": "refuse", "findings": found})
    assert not ok, "row 2's mechanism must not be credited to row 1's file"
    ok, _ = land._case_caught(
        {"expect": "refuse", "expect_files": ["pkg/units.py"],
         "expect_claim_any": ["not normalised"]},
        {"verdict": "refuse", "findings": found})
    assert ok


def test_a_recorded_text_row_is_read_as_findings(tmp_path):
    cases = _case_set(tmp_path / "set")
    rec = _write(tmp_path / "rec.jsonl", [
        {"case": "d1", "tier": "final", "verdict": "refuse",
         "text": "F1 pkg/units.py: the factor converts kJ with the kcal value"}])
    got = review_recall.score_recorded(cases, review_recall.load_recorded(rec))
    assert got["tiers"]["final"]["recall"]["caught"] == 1
    assert got["tiers"]["final"]["unrecorded"] == ["d2", "c1"]


@pytest.mark.parametrize("rows,needle", [
    ([{"case": "d1", "tier": "A", "verdict": "maybe"}], "verdict"),
    ([{"case": "d1", "tier": "A", "verdict": "pass"},
      {"case": "d1", "tier": "A", "verdict": "refuse"}], "second answer"),
    ([{"case": "", "tier": "A", "verdict": "pass"}], "needs a case"),
    ([], "records no answer"),
])
def test_a_recorded_file_that_cannot_be_scored_is_refused(tmp_path, rows, needle):
    path = tmp_path / "rec.jsonl"
    path.write_text("".join(json.dumps(r) + "\n" for r in rows))
    with pytest.raises(ValueError, match=needle):
        review_recall.load_recorded(path)


def test_first_pass_yield_is_counted_per_builder_model():
    got = review_recall.first_pass_yield([
        {"run": "r1", "models": ["m1", "m2"], "first": "clean"},
        {"run": "r2", "models": ["m1"], "first": "defect"},
        {"run": "r3", "models": ["m1", "m1"], "first": "defect"},
    ])
    assert (got["m1"]["clean"], got["m1"]["of"]) == (1, 3)
    assert (got["m2"]["clean"], got["m2"]["of"]) == (1, 1)
    assert got["m2"]["lower"] < 1.0
    with pytest.raises(ValueError, match="named twice"):
        review_recall.first_pass_yield([{"run": "r", "first": "clean"},
                                        {"run": "r", "first": "clean"}])
    with pytest.raises(ValueError, match="first-pass"):
        review_recall.first_pass_yield([{"run": "r", "first": "merged"}])


def test_the_recall_verb_scores_a_recorded_file(tmp_path, capsys):
    _case_set(tmp_path / "set")
    rec = _write(tmp_path / "rec.jsonl", [
        {"case": "d1", "tier": "final", "verdict": "refuse",
         "findings": [{"file": "pkg/units.py", "claim": "factor"}]}])
    yld = _write(tmp_path / "yield.jsonl",
                 [{"run": "r1", "models": ["m1"], "first": "defect"}])
    parser = cli_swarm.configure_parser(argparse.ArgumentParser())
    args = parser.parse_args(["wave", "recall", "--recorded", str(rec),
                              "--corpus", str(tmp_path / "set"),
                              "--yield", str(yld)])
    assert cli_swarm.run_args(args) == 0
    shown = capsys.readouterr().out
    assert "final" in shown and "recall 1/1" in shown
    assert "first pass m1" in shown and "0/1 clean" in shown
    lines = []
    assert review_recall.main(["--recorded", str(rec)], out=lines.append) == 2
    assert "needs --corpus" in lines[0]


def test_a_mechanism_about_another_file_is_not_a_catch():
    from delfin.agent.swarm import land
    case = {"expect": "refuse", "expect_files": ["pkg/units.py"],
            "expect_claim_any": ["kcal factor"]}
    split = {"verdict": "refuse", "findings": [
        {"file": "pkg/units.py", "claim": "docstring is stale", "why_it_matters": ""},
        {"file": "pkg/other.py", "claim": "the kcal factor is wrong", "why_it_matters": ""}]}
    ok, why = land._case_caught(case, split)
    assert not ok and "in one finding" in why
    split["findings"][0]["claim"] += "; the kcal factor is inverted"
    assert land._case_caught(case, split)[0]
