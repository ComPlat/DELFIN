"""One failed repeat fails the repeat verb's exit code, as it fails the entry.

``review_repeats.main`` promises exit 0 only "when every role met the
threshold in every repeat" and 1 "when any role failed in any repeat", and the
stored entry agrees (a set meets only when every repeat met). The exit code
was computed as ``not (meets_all or meets_any)``, i.e. it failed only when NO
repeat met: a set with one good and one bad repeat exited 0 while the store
said it failed (reproduced on origin/main 892d55cc1), so a script gating on
the exit code took a failed set as a pass.

Driven through ``main`` -- the boundary ``delfin-agent swarm wave recall
--repeats N`` reaches -- with the deterministic ``ask`` seam; no model runs.
"""
from __future__ import annotations

import contextlib

import pytest

from delfin.agent.swarm import land, review_recall, review_repeats


def _population(tmp_path, defects, controls=2):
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


def _scripted(per_repeat, only_role=None):
    """Per role, repeat by repeat: the defect indices NOT caught. With
    ``only_role`` the misses apply to that role alone; every other role
    catches everything."""
    epoch: dict[str, int] = {}
    first: dict[str, str] = {}

    def ask(model, diff, brief):
        role = brief.split("REVIEWER (")[1].split(")")[0]
        if role not in first:
            first[role], epoch[role] = diff, 0
        elif diff == first[role]:
            epoch[role] += 1
        if "sound" in diff:
            return {"verdict": "pass", "findings": [], "notes": [], "calls": 1}
        idx = int(diff.split("case")[1].split(".py")[0])
        if (only_role in (None, role)
                and idx in per_repeat[min(epoch[role], len(per_repeat) - 1)]):
            return {"verdict": "pass", "findings": [], "notes": [], "calls": 1}
        return {"verdict": "refuse",
                "findings": [{"file": f"case{idx}.py", "line": 1,
                              "claim": "a real defect",
                              "why_it_matters": "it breaks behaviour"}],
                "notes": [], "calls": 1}
    return ask


@pytest.fixture
def corpus(tmp_path, monkeypatch):
    monkeypatch.setattr(land, "REVIEW_CALIBRATION", tmp_path / "cal.json")
    need = review_recall.min_scored()
    cases = _population(tmp_path, need)

    @contextlib.contextmanager
    def served(name="review_defects", repo=None):
        yield cases

    monkeypatch.setattr(review_recall, "module_corpus", served)
    return need


def _main(ask):
    return review_repeats.main(
        ["--check", "--models", "alias-test", "--repeats", "2",
         "--corpus-module", "review_defects"], out=lambda *a: None, ask=ask)


def _stored_meets():
    entry = land._read_calibration()[review_recall.roles_key("alias-test")]
    return {role: block["meets"] for role, block in entry["roles"].items()}


def test_one_good_and_one_bad_repeat_exits_1(corpus):
    rc = _main(_scripted([set(), set(range(corpus))]))
    stored = _stored_meets()
    assert stored and not any(stored.values()), stored
    assert rc == 1, f"the store says failed {stored}, the exit code said {rc}"


def test_one_role_failing_one_repeat_exits_1(corpus):
    """Every other role met in both repeats; one role missed in one."""
    rc = _main(_scripted([set(), set(range(corpus))], only_role="behaviour"))
    stored = _stored_meets()
    assert stored["behaviour"] is False and any(stored.values()), stored
    assert rc == 1, f"the store says {stored}, the exit code said {rc}"


def test_every_repeat_met_exits_0(corpus):
    """Control: both repeats catch every defect -> the entry meets, exit 0."""
    rc = _main(_scripted([set(), set()]))
    stored = _stored_meets()
    assert stored and all(stored.values()), stored
    assert rc == 0


def test_no_repeat_met_exits_1(corpus):
    """Control: nothing caught in either repeat -> exit 1, before and after."""
    every = set(range(corpus))
    assert _main(_scripted([every, every])) == 1
