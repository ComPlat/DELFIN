"""A held result judged on an older ``scratch/PR.md`` is measured again, and
never counted toward the hold.

``scratch/PR.md`` is not part of the measured HEAD (``scratch/`` is ignored):
the duty reads it from the worktree, and the prior-art, claim, not-red-reason
and waiver findings are judged on that text. The record was keyed by HEAD
alone and re-measured only on a new HEAD or a moved main, so a lander that
answered its findings in PR.md alone kept its old result: cd-w5 (2026-12-21)
answered 6 prior-art findings at 13:18 and was held "the same 6 finding(s) 4x"
on a result measured at 12:15, before the answer existed.

Now the record carries the digest of the report it read (``report_sha``); a
changed report makes the result due for a fresh measurement (under the same
per-HEAD cap as a moved main), a stale result is not counted, and the hold's
key includes the report digest so an edited report starts a fresh count.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_the_harness_runs_the_landers_self_check import (  # noqa: E402
    RUN,
    TID,
    Repo,
    _real_pytest,
)
from test_the_land_gate_cannot_be_final_without_a_clean_result import (  # noqa: E402
    _advance,
    _counting,
    _held_bundle,
)

from delfin.agent.swarm import landcheck, member_files, stages, wave  # noqa: E402


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


@pytest.fixture
def seam(monkeypatch):
    """The duty starter runs the duty inline with REAL pytest behind the
    cage seam; ``wave.resume`` records its notes (as the gate suite does)."""
    def start(run, tid, wt, base):
        code = landcheck.main(["--run", run, "--tid", tid,
                               "--worktree", str(wt), "--base", base])
        return {"id": tid, "did": "land-test started", "why": f"inline (exit {code})"}

    resumed: list[str] = []
    monkeypatch.setattr(wave, "resume",
                        lambda run, tid, note="", **kw: (resumed.append(note),
                                                         {"resumed": True})[1])
    real = landcheck.run

    def through_the_cage(wt, base, **kw):
        kw.setdefault("caged_pytest", _real_pytest)
        kw.setdefault("cage", (True, ""))
        return real(wt, base, **kw)
    monkeypatch.setattr(landcheck, "run", through_the_cage)
    return start, resumed


def _answer(repo, text: str) -> None:
    member_files.write_text(repo.wt, "scratch/PR.md", text, make_dirs=True)


def test_the_record_carries_the_report_it_was_judged_on(repo, seam):
    _answer(repo, "Fixes decide.\n")
    held = _held_bundle(repo)
    assert held.get("report_sha") and held["report_sha"] != "absent", held.get("report_sha")


def test_an_answer_in_the_report_alone_is_measured_again(repo, seam):
    """Red on main: the edited report started no duty; the old result stood."""
    start, _resumed = seam
    counted, calls = _counting(start)
    _held_bundle(repo)
    _advance(counted)                       # the held result is served
    _advance(counted)
    assert calls == [], f"a duty started while nothing changed: {calls}"
    _answer(repo, "The finding about decide is answered here.\n")
    _advance(counted)
    assert calls == [TID], calls
    again = landcheck.read_record(RUN, TID)
    assert again["report_sha"] == stages.land_stale.report_digest(repo.wt)


def test_a_stale_result_is_not_counted_toward_the_hold(repo, seam):
    """Red on main: the lander ending again and again on the stale result was
    held 'the same N finding(s)' for a person."""
    _held_bundle(repo)
    _answer(repo, "Answered.\n")
    rows = [stages._self_check_hold(RUN, TID, repo.wt)
            for _ in range(stages.MAX_RESUMES + 2)]
    assert all(r and r["did"] == "self-check re-measure due" for r in rows), rows
    assert not (repo.root / RUN / f"{TID}.landtest_seen").exists()


def test_the_re_measures_are_bounded_and_then_the_hold_counts(repo, seam):
    """Editing the report cannot buy unlimited duties: past the per-HEAD cap
    the result is counted again and the lander is held."""
    held = _held_bundle(repo)
    (repo.root / RUN / f"{TID}.landtest_remeasured").write_text(
        " ".join([held["head"]] * stages.MAX_RESUMES) + "\n")
    _answer(repo, "Answered.\n")
    rows = [stages._self_check_hold(RUN, TID, repo.wt)
            for _ in range(stages.MAX_RESUMES + 1)]
    assert rows[-1]["did"] == "held on its self-check", rows


def test_an_unchanged_report_keeps_the_old_count(repo, seam):
    """Control: with the report as it was measured, the hold counts as before."""
    _held_bundle(repo)
    rows = [stages._self_check_hold(RUN, TID, repo.wt)
            for _ in range(stages.MAX_RESUMES + 1)]
    assert rows[-1]["did"] == "held on its self-check", rows


def test_a_fresh_measurement_of_an_edited_report_starts_a_fresh_count(repo, seam):
    """Three endings on the old result were counted; the lander answers in
    PR.md, the result is measured again with the same findings: the new
    result is resumed once more instead of holding on the old count."""
    _held_bundle(repo)
    for _ in range(stages.MAX_RESUMES):
        assert stages._self_check_hold(RUN, TID, repo.wt)["did"] == "self-check again"
    _answer(repo, "Answered.\n")
    again = landcheck.run(repo.wt, repo.base)
    landcheck.write_record(RUN, TID, again)
    row = stages._self_check_hold(RUN, TID, repo.wt)
    assert row["did"] == "self-check again", row
