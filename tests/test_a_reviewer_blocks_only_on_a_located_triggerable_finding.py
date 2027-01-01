"""A swarm reviewer's verdict is BLOCK or PASS, and a bundle needs two families.

Measured on the seeded case set (2026-12-22): counting any listed finding as a
refusal flagged 4 of 4 sound changes, because almost every report lists a
stale comment or a wish for another test. What is pinned here:

* one reviewer BLOCKS only with a finding ranked above a note that names a
  file and line of the diff it reviewed and states a trigger -- a note, a
  place outside the diff, or a risk without a trigger leaves it at PASS;
* a bundle counts as blocked only when reviewers of two DIFFERENT model
  families block in the same file, or one blocking finding is high severity
  or about security -- one family agreeing with itself is not enough;
* the scorer re-decides recorded reviewer reports under that rule, beside the
  recorded verdict, through the same catch predicate;
* the wave can hand its review roles to two families, and the brief states
  the rule.

No model is called; every model id is a fixture.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent.swarm import compose, review_recall, review_verdict, wave

GLM, DS, MIS = "kit.glm-5.3-flash", "kit.deepseek-v4-flash", "kit.mistral-small-4-119b-a8b"

DIFF = """diff --git a/pkg/units.py b/pkg/units.py
--- a/pkg/units.py
+++ b/pkg/units.py
@@ -10,3 +10,4 @@
 a = 1
-b = 2
+b = 3
+c = 4
 d = 5
diff --git a/pkg/new.py b/pkg/new.py
new file mode 100644
--- /dev/null
+++ b/pkg/new.py
@@ -0,0 +1,3 @@
+def f(x):
+    return x
+
"""


def _f(file="pkg/units.py", line=11, severity="medium", trigger="when b is read",
       kind="", claim="b is off by one"):
    return {"file": file, "line": line, "severity": severity, "trigger": trigger,
            "kind": kind, "claim": claim}


# --- one reviewer -----------------------------------------------------------

def test_a_located_triggerable_finding_above_a_note_blocks():
    got = review_verdict.reviewer_verdict([_f()], DIFF)
    assert got["verdict"] == "block"
    assert [(f["file"], f["line"]) for f in got["blocking"]] == [("pkg/units.py", 11)]


@pytest.mark.parametrize("finding, why", [
    (_f(severity="low"), "a note"),
    (_f(severity=""), "an unranked row"),
    (_f(severity="unconfirmed"), "an unconfirmed finding"),
    (_f(trigger=""), "no trigger"),
    (_f(file="scratch/arms/zz-land/PR.md", line=40), "a place in no diff"),
    (_f(file="pkg/new.py", line=40), "a line past the end of an added file"),
])
def test_anything_less_is_a_note_and_the_reviewer_passes(finding, why):
    got = review_verdict.reviewer_verdict([finding], DIFF)
    assert got["verdict"] == "pass", why
    assert len(got["notes"]) == 1 and got["blocking"] == []


def test_a_bare_file_name_is_located_when_the_diff_has_exactly_one():
    got = review_verdict.reviewer_verdict([_f(file="units.py")], DIFF)
    assert got["verdict"] == "block"
    assert got["blocking"][0]["file"] == "pkg/units.py"


def test_a_bare_file_name_two_diff_paths_end_in_is_not_located():
    twice = DIFF + DIFF.replace("pkg/units.py", "other/units.py")
    assert review_verdict.reviewer_verdict([_f(file="units.py")], twice)["verdict"] == "pass"


def test_a_severity_word_deep_in_a_rows_evidence_does_not_rank_it():
    row = ("- pkg/units.py:11 when b is read it is wrong; evidence: " + "x " * 100
           + "and an earlier report said should fix\n")
    assert review_verdict.parse_report(row)[0]["severity"] == ""


# --- the bundle -------------------------------------------------------------

def _rep(model, *findings, role="r"):
    return {"role": role, "model": model, "findings": list(findings)}


def test_one_family_agreeing_with_itself_does_not_block_a_bundle():
    got = review_verdict.bundle_verdict(
        [_rep(GLM, _f(), role="behaviour"), _rep(GLM, _f(line=12), role="tests")], DIFF)
    assert got["verdict"] == "pass"
    assert "one family" in got["why"]


def test_two_families_on_the_same_file_block_the_bundle():
    got = review_verdict.bundle_verdict([_rep(GLM, _f()), _rep(DS, _f(line=12))], DIFF)
    assert got["verdict"] == "block"
    assert {f["family"] for f in got["findings"]} == {"glm", "deepseek"}


def test_two_families_on_different_files_do_not_agree():
    got = review_verdict.bundle_verdict(
        [_rep(GLM, _f()), _rep(DS, _f(file="pkg/new.py", line=2))], DIFF)
    assert got["verdict"] == "pass"


def test_an_unknown_family_cannot_make_an_agreement():
    got = review_verdict.bundle_verdict(
        [_rep(GLM, _f()), _rep("some-unlisted-model", _f(line=12))], DIFF)
    assert got["verdict"] == "pass"


@pytest.mark.parametrize("finding", [_f(severity="high"), _f(kind="security")])
def test_one_high_or_security_finding_blocks_alone(finding):
    got = review_verdict.bundle_verdict([_rep(MIS, finding)], DIFF)
    assert got["verdict"] == "block"


def test_without_agreement_any_blocking_reviewer_blocks():
    """The per-reviewer rule, kept so the two rules can be measured apart."""
    reps = [_rep(GLM, _f())]
    assert review_verdict.bundle_verdict(reps, DIFF)["verdict"] == "pass"
    assert review_verdict.bundle_verdict(reps, DIFF, agreement=False)["verdict"] == "block"


# --- prose reports ----------------------------------------------------------

REPORT = """REVIEW behaviour: 3 findings
VERDICT: BLOCK

| # | severity | where | what |
|---|---|---|---|
| 1 | should fix | `pkg/units.py:11` | trigger: `convert(1.0, "kj")` returns the kcal value |
| 2 | note | `pkg/units.py:12` | the comment is stale |
| 3 | should fix | `scratch/arms/zz-land/PR.md:40` | when re-run the count is 7 not 5 |

- Checks run: the suite, 12 passed.
"""


def test_a_prose_report_is_read_into_ranked_located_findings():
    found = review_verdict.parse_report(REPORT)
    assert [(f["file"], f["severity"]) for f in found] == [
        ("pkg/units.py", "medium"), ("pkg/units.py", "low"),
        ("scratch/arms/zz-land/PR.md", "medium")]
    assert found[0]["trigger"].startswith("`convert(1.0")
    got = review_verdict.reviewer_verdict(found, DIFF)
    assert [f["line"] for f in got["blocking"]] == [11], (
        "the note and the finding about the report text are notes")


def test_the_declared_verdict_word_does_not_decide():
    text = "REVIEW tests: 1 findings\nVERDICT: BLOCK\n\n1. note -- pkg/units.py:11 stale\n"
    assert review_verdict.reviewer_verdict(
        review_verdict.parse_report(text), DIFF)["verdict"] == "pass"


def test_concatenated_reports_split_per_role():
    text = REPORT + "\n\n# REVIEW tests: 0 findings\nnothing\n"
    assert [r for r, _ in review_verdict.split_reports(text)] == ["behaviour", "tests"]


# --- the scorer -------------------------------------------------------------

def _case_set(tmp_path):
    tmp_path.mkdir(parents=True, exist_ok=True)
    (tmp_path / "d1.diff").write_text(DIFF)
    (tmp_path / "c1.diff").write_text(DIFF)
    manifest = {"cases": [
        {"id": "d1", "diff": "d1.diff", "expect": "refuse", "severity": "high",
         "expect_files": ["pkg/units.py"], "expect_claim_any": ["kcal"]},
        {"id": "c1", "diff": "c1.diff", "expect": "pass"},
    ]}
    (tmp_path / "manifest.json").write_text(json.dumps(manifest))
    return review_recall.load_corpus(tmp_path)


_NOTE_ONLY = ("REVIEW claims: 2 findings\n\n1. note -- pkg/units.py:12 stale comment\n"
              "2. should fix -- scratch/arms/zz-land/PR.md:3 when re-run 7 not 5\n")
_KCAL = ("REVIEW behaviour: 1 findings\n\n1. should fix -- pkg/units.py:11 -- "
         "trigger: converting kJ returns the kcal factor\n")


def _recorded(tmp_path):
    rows = [
        {"case": "d1", "tier": "swarm_reviewer", "verdict": "refuse", "text": _KCAL,
         "reports": [{"role": "behaviour", "model": GLM, "text": _KCAL},
                     {"role": "tests", "model": DS, "text": _KCAL}]},
        {"case": "c1", "tier": "swarm_reviewer", "verdict": "refuse", "text": _NOTE_ONLY,
         "reports": [{"role": "claims", "model": GLM, "text": _NOTE_ONLY}]},
    ]
    path = tmp_path / "rec.jsonl"
    path.write_text("".join(json.dumps(r) + "\n" for r in rows))
    return review_recall.load_recorded(path)


def test_the_scorer_re_decides_recorded_reports_under_each_rule(tmp_path):
    cases = _case_set(tmp_path / "set")
    rec = _recorded(tmp_path)
    old = review_recall.score_recorded(cases, rec)["tiers"]["swarm_reviewer"]
    new = review_recall.score_recorded(cases, rec, rule="bundle")["tiers"]["swarm_reviewer"]
    assert old["false_alarms"] == ["c1"], "the recorded verdict refused the sound change"
    assert new["false_alarms"] == [] and new["recall"]["caught"] == 1
    one = review_recall.score_recorded(cases, rec, rule="reviewer")["tiers"]["swarm_reviewer"]
    assert one["false_alarms"] == [] and one["recall"]["caught"] == 1
    with pytest.raises(ValueError):
        review_recall.score_recorded(cases, rec, rule="loose")


def test_one_family_alone_is_not_a_catch_under_the_bundle_rule(tmp_path):
    cases = _case_set(tmp_path / "set")
    rec = _recorded(tmp_path)
    rec[0]["reports"] = [{**r, "model": GLM} for r in rec[0]["reports"]]
    got = review_recall.score_recorded(cases, rec, rule="bundle")["tiers"]["swarm_reviewer"]
    assert got["missed"] == ["d1"]
    one = review_recall.score_recorded(cases, rec, rule="reviewer")["tiers"]["swarm_reviewer"]
    assert one["missed"] == [], "the per-reviewer rule needs no second family"


def test_a_row_of_concatenated_reports_is_split_per_role_with_its_model(tmp_path):
    cases = _case_set(tmp_path / "set")
    path = tmp_path / "split.jsonl"
    path.write_text(json.dumps({
        "case": "d1", "tier": "swarm_reviewer", "verdict": "refuse",
        "text": _KCAL + "\n\n" + _KCAL.replace("behaviour", "tests"),
        "reviewer_models": {"behaviour": GLM, "tests": DS}}) + "\n")
    rec = review_recall.load_recorded(path)
    assert [(r["role"], r["model"]) for r in rec[0]["reports"]] == [
        ("behaviour", GLM), ("tests", DS)]
    got = review_recall.score_recorded(cases, rec, rule="bundle")["tiers"]["swarm_reviewer"]
    assert got["recall"]["caught"] == 1, "two families agree on units.py"


def test_the_report_prints_both_rules_beside_the_recorded_one(tmp_path):
    cases_dir = tmp_path / "set"
    _case_set(cases_dir)
    _recorded(tmp_path)
    lines: list[str] = []
    rc = review_recall.main(["--recorded", str(tmp_path / "rec.jsonl"),
                             "--corpus", str(cases_dir)], out=lines.append)
    assert rc == 0
    names = [ln.split()[0] for ln in lines[1:]]
    assert names == ["swarm_reviewer", "swarm_reviewer+reviewer", "swarm_reviewer+bundle"]


# --- the wave ---------------------------------------------------------------

def _tasks(reviewer, lander=MIS):
    return compose.compose(
        "r1", [{"id": "p1", "title": "t", "body": "b"}], arms=[{"provider": "kit", "model": GLM}],
        integrator={"provider": "kit", "model": GLM}, lander={"provider": "kit", "model": lander},
        reviewer=reviewer, fixer={"provider": "kit", "model": GLM})


def test_the_review_roles_take_two_families_in_turn():
    tasks = _tasks([{"provider": "kit", "model": GLM}, {"provider": "kit", "model": DS}])
    models = [t["model"] for t in tasks if t["id"].startswith("zz-rev-")]
    assert len(models) == len(compose.REVIEW_FOCUS) and set(models) == {GLM, DS}


def test_a_reviewer_of_the_landers_family_is_refused_from_a_list_too():
    with pytest.raises(wave.WaveError):
        _tasks([{"provider": "kit", "model": GLM}, {"provider": "kit", "model": MIS}])


def test_the_brief_states_the_binary_rule():
    text = compose.reviewer_brief("behaviour", run="r1", land_ref="r1/zz-land",
                                  base="origin/main")
    assert "VERDICT: BLOCK" in text and "trigger:" in text
    assert "two model families" in text
