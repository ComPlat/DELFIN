"""The reviewer recall corpus is big enough to measure, and no answer counts.

Two claims, each red on ``origin/main`` for the reason it names:

* the corpus has at least 35 real defects and 15 sound controls, every one
  parseable through ``swarm wave recall --check --corpus-module
  review_defects``, every defect naming the role that must catch it. Red on
  the base because the base ships 20 defects and 6 controls -- a recall
  measured over 20 defects bounds the catch rate below the 90 % the package
  needs (29 positives are the minimum), which is what the corpus existed to
  fix.

* a reviewer stub that answers NOTHING is scored ``no_answer``: its own
  counted outcome in the decision, never a pass, never silently dropped. Red
  on the base because ``decide``'s decision carried no ``no_answer`` field --
  the unanswered rows blocked the pass but the count was prose in ``reasons``
  only, so nothing could read how many cases the gate never obtained.
"""
import hashlib
import io
import subprocess
import tarfile

import pytest

from delfin.agent.swarm import land, review_defects, review_recall

THRESHOLD = review_recall.THRESHOLD


def test_the_corpus_has_at_least_35_defects_and_15_controls():
    """The corpus is big enough for a 90 % claim: 35 defects, 15 controls."""
    assert len(review_defects.defects()) >= 35
    assert len(review_defects.controls()) >= 15
    # And every defect names the role that must catch it -- a case whose role
    # is unreadable scores no role's recall, so it counts as caught by nobody.
    for d in review_defects.defects():
        assert d["role"] in ("behaviour", "tests", "safety", "claims"), d["id"]


def test_every_corpus_case_parses_through_the_recall_verb():
    """``module_corpus`` loads all 51 cases with a diff each, no git at all."""
    def no_git(*a, **k):
        raise AssertionError("git was run for a shipped diff")

    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(land, "git", no_git)
    from delfin.agent import safe_git
    monkeypatch.setattr(safe_git, "run", no_git)
    with review_recall.module_corpus("review_defects") as cases:
        assert len(cases) >= 50
        defects = [c for c in cases if c["expect"] == "refuse"]
        controls = [c for c in cases if c["expect"] == "pass"]
        assert len(defects) >= 35
        assert len(controls) >= 15
        for c in cases:
            assert c["diff"], c["id"]
            assert land.case_diff(c).startswith("diff --git"), c["id"]
        for c in defects:
            assert c["role"], c["id"]
            assert c["expect_files"], c["id"]
            assert c["expect_claim_any"], c["id"]
        monkeypatch.undo()


def test_every_shipped_defect_diff_hashes_to_its_record():
    """A shipped diff is the diff the reviewer would have been shown.

    Red on the base: the base shipped 20 defects but ``rebuild_archive``
    wrote no control diffs and no ``skipped`` record, so the assertions
    below pin the control replay this branch added -- the lines the
    mutation proof names (review_defects.py:793, 802, 806, 834).
    """
    assert review_defects.unresolved() == []
    for d in review_defects.defects():
        data = land._corpus_read(d["diff"])
        assert hashlib.sha256(data).hexdigest() == d["sha256"] != "", d["id"]
    # The control replay is shipped too: the corpus carries git-backed
    # controls whose diff member ``control_<commit>.diff`` is present in the
    # archive, its bytes a real git diff. Red on the base: the base shipped
    # no git-backed control and ``rebuild_archive`` wrote none -- exactly the
    # lines the mutation proof names (review_defects.py:793, 802, 806, 834).
    backed = [c for c in review_defects.controls()
              if c["diff"].startswith("control_")]
    assert backed, "no git-backed control shipped"
    for ctrl in backed:
        data = land._corpus_read(ctrl["diff"])
        assert data.startswith(b"diff --git"), ctrl["id"]


def test_a_stub_that_answers_nothing_is_scored_no_answer():
    """A reviewer that answers nothing is its own counted outcome.

    ``decide`` builds ``no_answer`` in BOTH of its returns: the empty refusal
    (nothing answered, so there is no recall) and the main return -- where the
    unanswered rows stay out of both rates, keep blocking ``meets``, and are
    now COUNTED: n of the population, positives and negatives, the case ids.
    Red on the base: ``decide`` returned no ``no_answer`` field, so a role
    whose endpoint timed out read as ``scored`` over fewer cases with the
    count of what was never measured lost in prose.
    """
    n = review_recall.min_scored()
    rows = [{"case": f"c{i}", "expect": "refuse", "verdict": "refuse",
             "ok": True, "counted": True} for i in range(n)]
    # Two roles the gate could not obtain an answer for: a timeout on a
    # positive and a timeout on a sound control.
    rows[0] = {"case": "c0", "expect": "refuse", "verdict": "unusable",
               "ok": False, "counted": True}
    rows.append({"case": "sound-0", "expect": "pass", "verdict": "unusable",
                 "ok": False, "counted": True})
    dec = review_recall.decide("behaviour", rows)
    # THE OUTCOME IS COUNTED, not folded away.
    assert dec["no_answer"]["n"] == 2, dec
    assert dec["no_answer"]["of"] == n + 1
    assert dec["no_answer"]["positives"] == 1
    assert dec["no_answer"]["negatives"] == 1
    assert "c0" in dec["no_answer"]["cases"]
    assert "sound-0" in dec["no_answer"]["cases"]
    # NEVER A PASS: it blocks the threshold and names itself.
    assert dec["meets"] is False
    assert any("no answer" in r for r in dec["reasons"])
    # AND IT IS NOT A WRONG JUDGEMENT EITHER: out of both rates.
    assert dec["scored"] == n - 1
    assert dec["recall"]["caught"] == n - 1
    assert dec["recall"]["of"] == n - 1


def test_a_stub_that_answers_nothing_at_all_is_refused_and_counted():
    """Nothing answered: the decision refuses, and still counts the no-answers.

    A dead endpoint leaves every item unusable; the run refuses (exit 2 in
    ``main``) rather than reporting 0.0 recall -- and the decision carries the
    ``no_answer`` count so the refusal says how much judgement was never
    obtained.
    """
    rows = [{"case": f"case-{i}", "expect": "refuse",
             "verdict": "unusable", "ok": False, "counted": True}
            for i in range(5)]
    dec = review_recall.decide("behaviour", rows)
    assert dec["meets"] is False
    assert dec["scored"] == 0
    assert dec["no_answer"]["n"] == 5
    assert dec["no_answer"]["of"] == 5
    assert dec["no_answer"]["measured"] is True
    assert len(dec["no_answer"]["cases"]) == 5


def _one_control(monkeypatch, commit, cid="mutant-control"):
    """The shipped corpus, reduced to ONE git-backed control."""
    ctrl = [c for c in review_defects.CONTROLS if c.diff.startswith("control_")][0]
    ctrl = ctrl._replace(diff=f"control_{commit}.diff", id=cid)
    monkeypatch.setattr(review_defects, "CONTROLS", (ctrl,))
    monkeypatch.setattr(review_defects, "DEFECTS", ())
    monkeypatch.setattr(review_defects, "DIFF_SHA256", {})


def _tiny_archive(path):
    raw = io.BytesIO()
    with tarfile.open(fileobj=raw, mode="w:gz") as tar:
        info = tarfile.TarInfo("./manifest.json")
        info.size = 2
        tar.addfile(info, io.BytesIO(b"{}"))
    path.write_bytes(raw.getvalue())


def _repo(tmp_path):
    """A real two-commit git checkout; returns (path, head sha)."""
    repo = tmp_path / "checkout"
    repo.mkdir()
    env = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@e",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@e",
           "HOME": str(tmp_path), "PATH": "/usr/bin:/bin"}

    def git(*args):
        return subprocess.run(["git", *args], cwd=repo, capture_output=True,
                              check=True, text=True, env=env).stdout.strip()

    git("init", "-q", ".")
    (repo / "f.txt").write_text("one\n")
    git("add", "f.txt")
    git("commit", "-q", "-m", "one")
    (repo / "f.txt").write_text("two\n")
    git("commit", "-q", "-am", "two")
    return repo, git("rev-parse", "HEAD")


def test_rebuild_writes_a_control_diff_from_git(tmp_path, monkeypatch):
    """Kill mutant 793 (``not name.startswith(\"control_\")``).

    A git-backed control's diff member is written into the archive from the
    checkout's git. Negating the guard flips which records are written: the
    mutant skips every control, so ``control_<commit>.diff`` would be absent
    and this assertion fails.
    """
    repo, head = _repo(tmp_path)
    want = subprocess.run(["git", "diff", f"{head}^", head], cwd=repo,
                          capture_output=True, check=True).stdout
    _one_control(monkeypatch, head)
    archive = tmp_path / "corpus.tar.gz"
    _tiny_archive(archive)
    review_defects.rebuild_archive(repo, archive)
    with tarfile.open(archive) as tar:
        names = {m.name: tar.extractfile(m).read() for m in tar.getmembers()}
    assert names[f"./control_{head}.diff"] == want


def test_rebuild_names_a_control_it_cannot_replay(tmp_path, monkeypatch):
    """Kill mutants 802, 806, 834.

    A commit the checkout cannot show is a *shortfall to report*, never a
    refusal: ``skipped[ctrl.id] = commit`` at 802 (cat-file) and 806 (git
    diff), and ``out["skipped"] = skipped`` at 834 -- the shortfall is named
    beside the digests. Negating 802 or 806 drops the control from ``skipped``
    while still writing nothing for it (or writes an empty diff); negating
    834 drops the ``skipped`` record from the return, so nobody reads it.
    Each assertion below names the exact entry the mutant flips.
    """
    repo = tmp_path / "checkout"
    repo.mkdir()
    env = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@e",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@e",
           "HOME": str(tmp_path), "PATH": "/usr/bin:/bin"}
    subprocess.run(["git", "init", "-q", "."], cwd=repo, check=True,
                   env=env, capture_output=True)
    ghost = "1" * 40
    _one_control(monkeypatch, ghost)
    archive = tmp_path / "corpus.tar.gz"
    _tiny_archive(archive)
    out = review_defects.rebuild_archive(repo, archive)
    # Mutant 802/806 (negated `returncode != 0`): the refused replay must
    # still be named per control id, not dropped.
    assert out["skipped"]["mutant-control"] == ghost
    # Mutant 834 (negated `if skipped`): the record must reach the return.
    assert out.get("skipped"), "skipped shortfall not named in the return"
    # The shipped control member is untouched (kept as it is).
    with tarfile.open(archive) as tar:
        names = {m.name for m in tar.getmembers()}
    assert "./manifest.json" in names
    assert f"./control_{ghost}.diff" not in names


def test_a_fully_answered_run_has_an_empty_no_answer_outcome():
    """The control case: every row answered, ``no_answer`` is empty and says so."""
    n = review_recall.min_scored()
    rows = [{"case": f"c{i}", "expect": "refuse", "verdict": "refuse",
             "ok": True, "counted": True} for i in range(n)]
    dec = review_recall.decide("behaviour", rows)
    assert dec["no_answer"]["n"] == 0
    assert dec["no_answer"]["measured"] is False
    assert dec["no_answer"]["cases"] == []
