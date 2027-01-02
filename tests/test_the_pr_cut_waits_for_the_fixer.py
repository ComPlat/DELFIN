"""A run's pull request is cut only once every stage of its land line ended.

Measured 2026-12-29 (final-tier triage of 7 jammed runs): in 4 of them
(v5-script-hygiene, r-dedup-headless-engine-factory, r-split-cli-leaves,
b5-trajectory-export-data) the PR was cut from ``wave/<run>/zz-land`` when
``zz-land.final`` appeared. ``zz-fix`` is composed to start after the
reviewers, which start after ``zz-land.final`` -- so it ran hours later, and
its commits (e.g. a023798c6 on r-dedup's zz-fix) never reached the PR. Each
PR shipped without its own review fixes and failed final review.

The cases drive the product's landing path, ``land.land`` (the function
``delfin-agent swarm wave land`` and the ``wave_land`` MCP tool call), in a
dry run, and the operator's cut (``python -m delfin.agent.swarm.landline``,
``landline.main``). The checks and the independent review inside
``land.land`` are replaced by passes: they judge the branch's content, and
the question here is only WHICH branch reaches them and WHEN.

Red on origin/main: ``land.land`` reports zz-land "ready" (would push and
open it) while zz-fix has not finished, and ``landline.cut`` / ``main`` do
not exist.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_the_harness_runs_the_landers_self_check import (  # noqa: E402
    RUN,
    Repo,
    TID,
)
from test_the_land_gate_measures_the_landing_head import (  # noqa: E402
    FIXER,
    _add_fixer,
)

from delfin.agent.swarm import land, landline  # noqa: E402


@pytest.fixture
def repo(tmp_path, monkeypatch):
    r = Repo(tmp_path, monkeypatch)
    r.change("delfin/bundle.py", "BUNDLE = 1\n")
    r.commit("the lander's bundle")
    _git("push", "-q", "origin", "bundle", cwd=r.wt)
    _git("fetch", "-q", "origin", cwd=r.wt)
    monkeypatch.setattr(land, "ROOT", tmp_path)
    # The content checks pass: what is measured is which member gets past them.
    monkeypatch.setattr(land, "check", lambda wt, base, **k: (True, "checked"))
    monkeypatch.setattr(land, "members_section", lambda run: {"text": ""})
    monkeypatch.setattr(land, "squash_message",
                        lambda wt, base, title, msg="", **k: ("squash", ""))
    monkeypatch.setattr(land, "review_gate",
                        lambda wt, run, tid, a: (True, "reviewed", {}))
    return r


def _git(*args: str, cwd: Path) -> str:
    return subprocess.run(["git", *args], cwd=str(cwd), check=True,
                          capture_output=True, text=True).stdout.strip()


def _pr_md(wt: Path) -> None:
    (wt / "scratch").mkdir(exist_ok=True)
    (wt / "scratch" / "PR.md").write_text(
        "Bundle the change\n\nThe body.\n\n## Proof of effect\n"
        "- Entry path: the wave's land stage (delfin/bundle.py)\n"
        "- Real run: the fixture's landing\n"
        "- Evidence: BUNDLE is 1 on the branch, absent on the base\n"
        "- Artifact: the run's events.jsonl\n")


def _outcomes(repo: Repo) -> dict:
    got = land.land([RUN], dry_run=True, log=lambda *_: None)
    return {r["id"]: (r["outcome"], r["why"]) for r in got}


def _events(repo: Repo) -> list[dict]:
    p = repo.root / RUN / "events.jsonl"
    if not p.exists():
        return []
    return [json.loads(line) for line in p.read_text().splitlines() if line]


def _final(repo: Repo, tid: str) -> None:
    (repo.root / RUN / f"{tid}.final").write_text("ended\n")


def test_zz_land_is_not_cut_while_the_fixer_has_not_finished(repo):
    """The measured order: zz-land finalled, zz-fix still to end with a
    commit zz-land lacks. The PR must not be cut from zz-land.

    Red on origin/main: zz-land comes out "ready" (would push and open)."""
    fixer_wt, fixer_head = _add_fixer(repo)
    _final(repo, TID)
    _pr_md(repo.wt)
    got = _outcomes(repo)
    outcome, why = got[TID]
    assert outcome == "skipped", got
    assert "zz-fix" in why and "has not finished" in why, why
    blocked = [e for e in _events(repo) if e["kind"] == "land_blocked"]
    assert blocked and blocked[0]["id"] == TID, _events(repo)


def test_a_fixer_only_composed_blocks_the_cut_too(repo):
    """zz-fix is in the task list but not launched yet (the reviewers still
    run): that is the window the 4 measured PRs were cut in."""
    tasks_p = repo.root / RUN / "tasks.json"
    tasks = json.loads(tasks_p.read_text())
    tasks.append({"id": FIXER, "base": "wave/r140/zz-land"})
    tasks_p.write_text(json.dumps(tasks))
    _final(repo, TID)
    _pr_md(repo.wt)
    c = landline.cut(RUN)
    assert c["head"] == "" and "zz-fix" in c["why"], c
    assert _outcomes(repo)[TID][0] == "skipped"


def test_once_the_fixer_finished_the_run_lands_from_its_head(repo):
    """Every stage finished: the cut is zz-fix's head (which carries
    zz-land's), zz-land is not opened on its own, zz-fix is."""
    fixer_wt, fixer_head = _add_fixer(repo)
    _final(repo, TID)
    _final(repo, FIXER)
    _pr_md(repo.wt)
    _pr_md(fixer_wt)
    c = landline.cut(RUN)
    assert c["why"] == "" and c["stage"] == FIXER and c["head"] == fixer_head, c
    assert landline.contains(fixer_wt, _git("rev-parse", "HEAD", cwd=repo.wt),
                             c["head"])
    got = _outcomes(repo)
    assert got[TID][0] == "skipped" and "lands from zz-fix" in got[TID][1], got
    assert got[FIXER][0] == "ready", got


def test_a_fixer_resumed_after_the_cut_blocks_the_next_cut(repo):
    """zz-fix resumed later: its .final is parked, so the next cut waits;
    when it finishes again the cut is its NEW head."""
    fixer_wt, _ = _add_fixer(repo)
    _final(repo, TID)
    _final(repo, FIXER)
    assert landline.cut(RUN)["why"] == ""
    landline.park_final(RUN, FIXER)
    c = landline.cut(RUN)
    assert c["head"] == "" and "resumed after its final" in c["why"], c
    (fixer_wt / "delfin" / "fix2.py").write_text("FIX2 = 1\n")
    _git("add", "-A", cwd=fixer_wt)
    _git("commit", "-qm", "the resumed fixer's commit", cwd=fixer_wt)
    _final(repo, FIXER)
    assert landline.cut(RUN)["head"] == _git("rev-parse", "HEAD", cwd=fixer_wt)


def test_a_diverged_line_is_blocked_not_merged(repo):
    """zz-fix's branch misses zz-land's head: nothing is cut."""
    _add_fixer(repo, from_main=True)
    _final(repo, TID)
    _final(repo, FIXER)
    c = landline.cut(RUN)
    assert c["head"] == "" and "does not contain the finished zz-land" in c["why"], c


def test_the_operator_cut_exits_3_and_records_while_blocked(repo, capsys):
    """``python -m delfin.agent.swarm.landline RUN``: what the PR script asks."""
    fixer_wt, fixer_head = _add_fixer(repo)
    _final(repo, TID)
    assert landline.main([RUN]) == 3
    out = json.loads(capsys.readouterr().out)
    assert out["head"] == "" and "zz-fix" in out["why"]
    assert any(e["kind"] == "land_blocked" for e in _events(repo))
    _final(repo, FIXER)
    assert landline.main([RUN]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["head"] == fixer_head and out["branch"] == "zzfixline", out
    assert landline.main([]) == 2


def test_control_a_run_without_a_fixer_lands_zz_land(repo):
    """Control, green on both sides: a line of one stage is cut from it."""
    _final(repo, TID)
    _pr_md(repo.wt)
    assert _outcomes(repo)[TID][0] == "ready"


def test_a_pr_md_without_its_proof_of_effect_is_refused_by_the_land_loop(repo):
    """The land loop itself asks: the same run that is ready with the
    section (the control above) is refused without it, and for that reason.
    Fails when the call in ``land.land`` is removed or answered with ""."""
    _final(repo, TID)
    (repo.wt / "scratch").mkdir(exist_ok=True)
    (repo.wt / "scratch" / "PR.md").write_text("Bundle the change\n\nThe body.\n")
    outcome, why = _outcomes(repo)[TID]
    assert outcome == "refused", (outcome, why)
    assert "Proof of effect" in why, why
    # one missing line of the four is the same refusal, by its name
    (repo.wt / "scratch" / "PR.md").write_text(
        "Bundle the change\n\n## Proof of effect\n"
        "- Entry path: the wave's land stage (delfin/bundle.py)\n"
        "- Real run: the fixture's landing\n"
        "- Artifact: the run's events.jsonl\n")
    outcome, why = _outcomes(repo)[TID]
    assert outcome == "refused" and "no 'Evidence:' line" in why, (outcome, why)


def test_the_cut_of_a_one_stage_line_is_zz_land(repo):
    _final(repo, TID)
    c = landline.cut(RUN)
    assert c["why"] == "" and c["stage"] == TID, c
    assert c["head"] == _git("rev-parse", "HEAD", cwd=repo.wt), c
