"""The swarm finds its own weaknesses and turns each into a drafted wave.

Five readers (flaky CI candidates, escaped final-tier findings, land-check
infrastructure errors, jammed runs, the reachability ratchet) fill one
ledger; a weakness seen twice (a security one once) gets a wave spec
DRAFTED into PROPOSALS; **nothing is ever started** -- every propose test
spies on ``wave.start`` and fails if it moves. The ledger de-duplicates by
class+location and counts distinct evidence records, so two fake CI logs
that show the same untouched-test failure yield ONE row with count 2 and
ONE proposal, and re-scanning the same logs changes nothing.

Every claim is driven through ``cli.main`` -- parser, dispatch, exit code,
stdout -- never the module's helpers, so what is proven is that
`delfin-agent swarm weakness ...` does it. The daily measurement runs on
fixtures here too.

RED ON THE BASE: ``swarm weakness`` is not a verb on origin/main (argparse
exits 2, code 120 before cli.main returns), the ledger module does not
exist, and ``wave status`` carries no ``weakness_open`` key. The control at
the bottom (an unknown verb is refused; ``--help`` works) passes on both.
"""
from __future__ import annotations

import json
import os
from datetime import datetime, timezone
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import wave


def _weakness():
    """The bundle-added module, imported when a test runs, not at collection.

    On origin/main it does not exist; a module-level import makes this whole
    file uncollectable there, and the land duty then records the base run as
    NOT MEASURED instead of each case red on its own terms (same convention as
    tests/test_a_bundle_names_what_main_already_has.py).
    """
    from delfin.agent.swarm import weakness

    return weakness


def _weakness_sources():
    """The bundle-added sources module, imported per test for the same reason."""
    from delfin.agent.swarm import weakness_sources

    return weakness_sources

# ---------------------------------------------------------------------------
# Fixtures: a waves root with the operator's roster, at a fixed clock
# ---------------------------------------------------------------------------

_ROSTER = {
    "arms": [{"provider": "prov-a", "model": "model-a-flash"},
             {"provider": "prov-a", "model": "model-a-2-flash"}],
    "integrator": {"provider": "prov-a", "model": "model-a-glm"},
    "lander": {"provider": "prov-b", "model": "model-b-large"},
    "reviewer": {"provider": "prov-b", "model": "model-b-mistral"},
    "fixer": {"provider": "prov-a", "model": "model-a-glm"},
}
_FAMILIES = {"model-a-flash": "fam-a", "model-a-2-flash": "fam-a",
             "model-a-glm": "fam-a", "model-b-large": "fam-c",
             "model-b-mistral": "fam-b"}

#: Noon UTC on a fixed day: every "today" in these tests is this date, and
#: every relative date is stated as an ISO string, so no assertion depends
#: on the machine's clock or timezone.
TODAY = "2026-12-15"
NOW = datetime(2026, 12, 15, 12, 0, tzinfo=timezone.utc).timestamp()


def _config(root: Path, roster: dict | None) -> dict:
    return dict(wave._DEFAULTS, waves_root=str(root), rework_roster=roster,
                min_available_gb=0, max_load_per_core=1e9)


@pytest.fixture
def waves_root(tmp_path, monkeypatch) -> Path:
    weakness = _weakness()
    root = tmp_path / "waves"
    (root / "weakness" / "ci").mkdir(parents=True)
    monkeypatch.setattr(wave, "settings", lambda: _config(root, _ROSTER))
    monkeypatch.setattr(weakness, "run_age_limit_d", lambda: 21.0)
    from delfin.agent.swarm import rework
    monkeypatch.setattr(rework.land, "MODEL_FAMILY",
                        dict(rework.land.MODEL_FAMILY, **_FAMILIES))
    return root


@pytest.fixture
def never_start(monkeypatch):
    """A spy on the start path: any call fails the test named by the docstring."""
    def _boom(*a, **k):
        raise AssertionError(f"wave.start was called: {a} {k}")
    monkeypatch.setattr(wave, "start", _boom)


def _scan(root: Path, capsys, *extra) -> dict:
    rc = cli.main(["swarm", "weakness", "scan", *extra])
    out = json.loads(capsys.readouterr().out)
    return {"rc": rc, **out}


def _ci_report(root: Path, run: str, day: str, log: str,
               changed: list[str] | None):
    rep = {"run": run, "date": day, "log": log}
    if changed is not None:
        rep["changed_files"] = changed
    p = root / "weakness" / "ci" / f"{run}.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rep))
    return p


# -- the five sources, each on a fixture ----------------------------------------

def test_two_fake_ci_logs_of_one_untouched_failure_yield_one_row_count_two(
        waves_root, capsys, never_start):
    """(a) flaky candidates: the same FAILED test in two runs that changed a
    DIFFERENT file each -> one ledger row, count 2, one proposal, started: no.

    The count comes from the two DISTINCT CI records; a third scan over the
    same two logs is a dup and must not move anything."""
    weakness = _weakness()
    _ci_report(waves_root, "r7", TODAY,
               "FAILED tests/test_x.py::test_flaky - assert 0 == 1\n"
               "FAILED tests/test_x.py::test_flaky - assert 0 == 1\n",
               ["delfin/agent/engine.py"])
    _ci_report(waves_root, "r8", TODAY,
               "FAILED tests/test_x.py::test_flaky - AssertionError\n",
               ["delfin/agent/api_client.py"])
    first = _scan(waves_root, capsys)
    assert first["rc"] == 0
    assert first["recorded"]["new"] == 1
    row = weakness.read_ledger()[0]
    assert row["class"] == "flaky-test" and row["location"] == "tests/test_x.py::test_flaky"
    # The two fake logs are the two sightings: one row, count 2, drafted.
    assert row["count"] == 2
    assert row["status"] == "proposed", "count 2 drafts a wave"
    props = list((waves_root / "weakness" / "PROPOSALS").glob("*.json"))
    assert len(props) == 1, "exactly one proposal for one repeated weakness"
    # A rescan over the same two logs is all dups and moves nothing: the
    # two CI records fold into the one row they created the first time.
    second = _scan(waves_root, capsys)
    assert second["recorded"] == {"new": 0, "seen": 0, "dup": 2}
    assert weakness.read_ledger()[0]["count"] == 2
    _scan(waves_root, capsys)                      # third scan: idempotent
    assert weakness.read_ledger()[0]["count"] == 2
    assert len(list((waves_root / "weakness" / "PROPOSALS").glob("*.json"))) == 1
    spec = json.loads(props[0].read_text())
    body = spec["packages"][0]["body"]
    for needle in ("RED ON MAIN", "MUTATION PROOF", "REAL CALLER",
                   "CI run r7", "CI run r8"):
        assert needle in body, f"the drafted brief lacks {needle!r}"


def test_a_failure_in_a_file_the_run_touched_is_not_flaky(waves_root, capsys,
                                                          never_start):
    """The run changed the test's own file: its red is its own business."""
    weakness = _weakness()
    _ci_report(waves_root, "r9", TODAY,
               "FAILED tests/test_x.py::test_new - assert 0 == 1\n",
               ["tests/test_x.py"])
    out = _scan(waves_root, capsys)
    assert out["recorded"]["new"] == 0 and weakness.read_ledger() == []


def test_a_ci_report_without_changed_files_is_a_named_gap_not_a_flake(
        waves_root, capsys, never_start):
    """Claiming "the run did not touch that file" about a run whose changes
    were never read is an unfounded claim: the report lands in gaps."""
    weakness = _weakness()
    _ci_report(waves_root, "r10", TODAY, "FAILED tests/test_y.py::t - x\n", None)
    out = _scan(waves_root, capsys)
    assert out["recorded"]["new"] == 0 and weakness.read_ledger() == []
    assert any("changed_files" in g["why"] for g in out["gaps"] if g["source"] == "ci")


def test_a_merged_final_verdict_records_escaped_findings(waves_root, capsys,
                                                         never_start):
    """(b) the review record the harness wrote: findings under the final
    MERGE verdict are escapes; a REWORK verdict is not."""
    weakness = _weakness()
    reviews = waves_root / "reviews"
    reviews.mkdir()
    (reviews / "1042.json").write_text(json.dumps({
        "pr": 1042, "branch": "feat/x", "verdicts": ["REWORK", "MERGE"],
        "reviewed_at": TODAY,
        "findings": [
            {"id": "f1", "severity": "note", "file": "delfin/agent/office.py",
             "line": 10, "failure": "claim quoted as result", "fix": "run it",
             "class": "claim-drift"},
            {"id": "f2", "severity": "note", "file": "delfin/agent/cage.py",
             "line": 3, "failure": "sandbox path leak", "fix": "close it"},
        ]}))
    (reviews / "1043.json").write_text(json.dumps({
        "pr": 1043, "branch": "feat/y", "verdicts": ["REWORK"],
        "reviewed_at": TODAY,
        "findings": [{"id": "f1", "severity": "blocks", "file": "delfin/x.py",
                      "line": 1, "failure": "broken", "fix": "mend"}]}))
    out = _scan(waves_root, capsys)
    rows = {r["location"]: r for r in weakness.read_ledger()}
    assert out["recorded"]["new"] == 2
    assert rows["claim-drift"]["class"] == "escape-class"
    assert rows["delfin/agent/cage.py:3"]["security"] is True
    assert "1043" not in json.dumps(rows), "a REWORK verdict already routed its PR"
    # The security escape proposes at once -- one containment sighting is the
    # whole signal -- while the plain escape waits for its second sighting.
    by_loc = {r["location"]: r for r in weakness.read_ledger()}
    assert by_loc["delfin/agent/cage.py:3"]["status"] == "proposed"
    assert by_loc["claim-drift"]["status"] == "open"


def test_landcheck_infra_errors_are_classified_and_bundle_findings_are_not(
        waves_root, capsys, never_start):
    """(c) a finding that is a git/tool/budget error is a weakness of the
    DUTY; a finding about the bundle is not. Every infra class in
    landcheck.blocking_findings' vocabulary must be classified -- the pin
    against a new land-check sentence reading as a bundle complaint."""
    weakness = _weakness()
    run = waves_root / "runA"
    run.mkdir()
    result = {
        "base_unresolved": "origin/main cannot be read",
        "not_measured": "pytest gave no exit code",
        "truncated": True, "skipped_steps": ["mutation"],
        "prior_art_error": "git archive timed out",
        "classes_not_measured": ["the text-only scan"],
        "own": [{"test": "tests/test_real.py::t", "state": "fail"}],
    }
    (run / "arm1.landtest_result.json").write_text(json.dumps(result))
    out = _scan(waves_root, capsys)
    rows = weakness.read_ledger()
    classes = {r["location"] for r in rows}
    assert all(r["class"] == "landcheck-infra" for r in rows)
    for expected in ("base not usable", "no verdict from the test run",
                     "duty ran out of budget", "prior-art scan failed",
                     "review-class checks did not run"):
        assert expected in classes, f"{expected} not classified"
    assert not any("fails only once merged" in json.dumps(r) for r in rows), \
        "a bundle finding (own) is not an infrastructure weakness"
    assert out["recorded"]["new"] == len(rows)


def test_a_jammed_run_is_found_and_a_final_run_is_not(waves_root, capsys,
                                                      never_start):
    """(d) runs older than the jam limit whose members never reached final."""
    weakness = _weakness()
    old = waves_root / "oldrun"
    old.mkdir()
    (old / "state.json").write_text(json.dumps(
        {"agents": {"arm1": {"started": NOW - 40 * 86400, "pid": 1}}}))
    (old / "arm1.log").write_text("nothing since\n")
    stamp = NOW - 30 * 86400
    for p in old.rglob("*"):
        os.utime(p, (stamp, stamp))
    os.utime(old, (stamp, stamp))
    # The observer's cursor is rewritten on every tick for every run, and a
    # member worktree may be touched by anything: neither is run activity.
    (old / ".observed.json").write_text("{}")
    (old / "arm1").mkdir()
    (old / "arm1" / "touched.py").write_text("")
    for p in (old / ".observed.json", old / "arm1" / "touched.py"):
        os.utime(p, (NOW, NOW))
    done = waves_root / "donerun"
    done.mkdir()
    (done / "state.json").write_text(json.dumps(
        {"agents": {"arm1": {"started": NOW - 40 * 86400, "pid": 1}}}))
    (done / "arm1.final").write_text("")
    stamp2 = NOW - 25 * 86400
    for p in done.rglob("*"):
        os.utime(p, (stamp2, stamp2))
    _scan(waves_root, capsys)
    rows = [r for r in weakness.read_ledger() if r["class"] == "stale-run"]
    assert [r["location"] for r in rows] == ["oldrun"], \
        "the jam is the idle run with an unfinished member, not the finished one"


def test_the_reachability_ratchet_feeds_the_ledger_and_a_failed_scan_refuses(
        waves_root, capsys, never_start, tmp_path):
    """(e) newly unmounted names enter the ledger; a scan that did not
    measure refuses the sweep instead of reporting clean (fail closed)."""
    weakness = _weakness()
    weakness_sources = _weakness_sources()
    row = {"newly_unreachable": ["delfin/agent/orphan.py::helper"],
           "commit": "deadbeef"}
    obs = weakness_sources.reachability_observations(row)
    weakness.record(obs)
    assert weakness.read_ledger()[0]["location"] == "delfin/agent/orphan.py::helper"
    capsys.readouterr()
    # A --tree that is not a DELFIN checkout: the scan cannot measure it
    # (its definition count is below the ratchet's floor), so the VERB fails
    # closed with the reason instead of folding in an empty list.
    empty_tree = tmp_path / "not-delfin"
    empty_tree.mkdir()
    rc = cli.main(["swarm", "weakness", "scan", "--tree", str(empty_tree)])
    assert rc == 1, "a tree the scan could not measure must not read as clean"
    assert "not measured" in json.loads(capsys.readouterr().out)["error"]
    with pytest.raises(weakness.WeaknessError, match="not measure"):
        weakness_sources.reachability_observations({"error": "below the floor"})


def test_an_unreadable_ci_inbox_is_named_not_silently_empty(waves_root, capsys,
                                                            never_start):
    p = waves_root / "weakness" / "ci" / "broken.json"
    p.write_text("{not json")
    out = _scan(waves_root, capsys)
    assert any(g["source"] == "ci-report" and "broken.json" in g["why"]
               for g in out["gaps"])


# -- the proposal rules -------------------------------------------------------------

def test_a_single_security_finding_yields_a_proposal(waves_root, capsys,
                                                     never_start):
    """PROPOSE_AFTER_SECURITY == 1: one containment sighting drafts a wave."""
    weakness = _weakness()
    reviews = waves_root / "reviews"
    reviews.mkdir()
    (reviews / "2000.json").write_text(json.dumps({
        "pr": 2000, "branch": "feat/z", "verdicts": ["MERGE"],
        "reviewed_at": TODAY,
        "findings": [{"id": "f1", "severity": "blocks",
                      "file": "delfin/agent/sandbox.py", "line": 7,
                      "failure": "escape", "fix": "close",
                      "security": True}]}))
    _scan(waves_root, capsys)
    rows = weakness.read_ledger()
    assert len(rows) == 1 and rows[0]["count"] == 1
    assert rows[0]["status"] == "proposed"
    props = list((waves_root / "weakness" / "PROPOSALS").glob("*.json"))
    assert len(props) == 1
    spec = json.loads(props[0].read_text())
    assert spec["priority"] == 14, "a security wave drafts at the higher priority"
    assert spec["tasks"], "the roster composed the draft's task list"
    models = {t.get("model") for t in spec["tasks"] if t.get("model")}
    assert models <= {m["model"] for m in _ROSTER["arms"]} | {
        _ROSTER[r]["model"] for r in ("integrator", "lander", "reviewer", "fixer")}


def test_a_refused_weakness_is_never_re_proposed_without_a_person(
        waves_root, capsys, never_start):
    weakness = _weakness()
    _ci_report(waves_root, "r5", TODAY, "FAILED tests/test_z.py::t - x\n",
               ["delfin/agent/engine.py"])
    _scan(waves_root, capsys)
    rid = weakness.read_ledger()[0]["id"]
    rc = cli.main(["swarm", "weakness", "refuse", rid, "works on the runner only"])
    assert rc == 0
    cap = capsys.readouterr()
    assert json.loads(cap.out)["status"] == "refused"
    # Same evidence again (a new record, same weakness): the count moves, the
    # status does not; propose refuses and the sweep records the refusal gap.
    _ci_report(waves_root, "r6", TODAY, "FAILED tests/test_z.py::t - x\n",
               ["delfin/agent/api_client.py"])
    out = _scan(waves_root, capsys)
    assert out["recorded"]["seen"] == 1
    assert weakness.get(rid)["status"] == "refused"
    # The sweep must report the RECURRING REFUSAL as itself -- "refused but
    # seen again, a person may revisit" -- not as a proposal it attempted and
    # the ledger refused: those read differently to the operator, and a
    # should_propose that let refused rows through would take the second
    # shape (killed here, not by the propose() guard).
    assert any(g["source"] == "propose" and "has been seen" in g["why"]
               and rid in g["why"] for g in out["gaps"]), out["gaps"]
    rc = cli.main(["swarm", "weakness", "propose", rid])
    assert rc == 1
    assert "person" in json.loads(capsys.readouterr().out)["error"]


def test_the_lifecycle_moves_open_proposed_in_wave_fixed(waves_root, capsys,
                                                         never_start):
    weakness = _weakness()
    _ci_report(waves_root, "r3", TODAY, "FAILED tests/test_l.py::t - x\n",
               ["delfin/agent/engine.py"])
    _ci_report(waves_root, "r4", TODAY, "FAILED tests/test_l.py::t - x\n",
               ["delfin/agent/cli.py"])
    _scan(waves_root, capsys)
    rid = weakness.read_ledger()[0]["id"]
    rc = cli.main(["swarm", "weakness", "adopt", rid, "fixwave1"])
    assert rc == 0
    assert json.loads(capsys.readouterr().out)["status"] == "in-wave"
    rc = cli.main(["swarm", "weakness", "fix", rid, "PR #999"])
    assert rc == 0
    row = json.loads(capsys.readouterr().out)
    assert row["status"] == "fixed" and row["fixed_by"] == "PR #999"
    assert row["fixed_at"]


def test_fix_before_propose_is_refused(waves_root, capsys, never_start):
    weakness = _weakness()
    _ci_report(waves_root, "r2", TODAY, "FAILED tests/test_f.py::t - x\n",
               ["delfin/agent/engine.py"])
    _scan(waves_root, capsys)
    rid = weakness.read_ledger()[0]["id"]
    rc = cli.main(["swarm", "weakness", "fix", rid, "PR #1"])
    assert rc == 1, "an open weakness nobody drafted a wave for has no fix to record"
    assert "open" in json.loads(capsys.readouterr().out)["error"]


# -- the daily measurement -------------------------------------------------------------

def _row(rid, cls, loc, first, proposed="", fixed="", status="open"):
    return {"id": rid, "class": cls, "location": loc, "security": False,
            "count": 1, "first_seen": first, "last_seen": first,
            "status": status, "evidence": [],
            **({"proposed_at": proposed} if proposed else {}),
            **({"fixed_at": fixed} if fixed else {})}


def test_the_daily_report_counts_found_proposed_fixed_and_the_median_span():
    weakness = _weakness()
    rows = [
        _row("a", "flaky-test", "x::a", "2026-12-01", "2026-12-02", "2026-12-11",
             "fixed"),                      # span 10
        _row("b", "stale-run", "runB", "2026-12-05", "2026-12-05", "2026-12-07",
             "fixed"),                      # span 2 -> median of {10,2} is 6
        _row("c", "escape-class", "claim-drift", "2026-12-14", status="open"),
        _row("d", "dead-code", "old::fn", "2026-10-01", "2026-10-02",
             "2026-10-09", "fixed"),        # outside the 30-day window
    ]
    rep = weakness.daily_report(rows, days=30, now=NOW)
    days = {d["day"]: d for d in rep["days"]}
    assert days["2026-12-01"]["found"] == 1
    assert days["2026-12-11"]["fixed"] == 1
    assert days["2026-12-11"]["median_first_to_fixed_d"] == 10.0
    assert rep["totals"]["found"] == 3 and rep["totals"]["fixed"] == 2
    assert rep["totals"]["median_first_to_fixed_d"] == 6.0
    assert "2026-10-01" not in days, "the window is 30 days back from today"
    assert rep["population"].startswith("the weakness ledger (4 rows)")


def test_landed_pr_findings_lists_every_record_including_the_unreadable(
        waves_root):
    weakness = _weakness()
    reviews = waves_root / "reviews"
    reviews.mkdir()
    (reviews / "5.json").write_text(json.dumps(
        {"pr": 5, "branch": "b", "verdicts": ["MERGE"],
         "findings": [{"id": "f1", "severity": "note", "file": "d/x.py",
                       "line": 1, "failure": "a", "fix": "b"},
                      {"id": "f2", "severity": "note", "file": "d/sandbox.py",
                       "line": 2, "failure": "c", "fix": "d"}]}))
    (reviews / "6.json").write_text("{oops")
    rows = weakness.landed_pr_findings(waves_root)
    assert len(rows) == 2
    five = next(r for r in rows if r.get("pr") == 5)
    six = next(r for r in rows if "unreadable" in r)
    assert five["n_findings"] == 2 and five["security"] is True
    assert six["pr"] == "6"


# -- where the operator sees it ----------------------------------------------------------

def test_wave_status_shows_the_open_weakness_count(waves_root, capsys,
                                                   never_start):
    run = waves_root / "w1"
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {}}))
    (run / "tasks.json").write_text("[]")
    rc = cli.main(["swarm", "wave", "status", "w1"])
    assert rc == 0
    assert json.loads(capsys.readouterr().out)["weakness_open"] == 0
    _ci_report(waves_root, "r1", TODAY, "FAILED tests/test_s.py::t - x\n",
               ["delfin/agent/engine.py"])
    _scan(waves_root, capsys)
    rc = cli.main(["swarm", "wave", "status", "w1"])
    assert json.loads(capsys.readouterr().out)["weakness_open"] == 1


def test_an_unreadable_ledger_shows_none_never_a_clean_zero(waves_root, capsys,
                                                            never_start):
    run = waves_root / "w2"
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {}}))
    (run / "tasks.json").write_text("[]")
    ledger = waves_root / "weakness" / "ledger.jsonl"
    ledger.parent.mkdir(parents=True, exist_ok=True)
    ledger.write_text("this is not jsonl\n")
    rc = cli.main(["swarm", "wave", "status", "w2"])
    assert rc == 0
    assert json.loads(capsys.readouterr().out)["weakness_open"] is None


def test_list_and_show_and_report_run_through_the_verb(waves_root, capsys,
                                                       never_start):
    _ci_report(waves_root, "r0", TODAY, "FAILED tests/test_p.py::t - x\n",
               ["delfin/agent/engine.py"])
    _scan(waves_root, capsys)
    rc = cli.main(["swarm", "weakness", "list"])
    lst = json.loads(capsys.readouterr().out)
    assert rc == 0 and len(lst["rows"]) == 1
    rid = lst["rows"][0]["id"]
    rc = cli.main(["swarm", "weakness", "show", rid])
    assert rc == 0 and json.loads(capsys.readouterr().out)["id"] == rid
    rc = cli.main(["swarm", "weakness", "show", "nosuchid"])
    assert rc == 1 and "nosuchid" in json.loads(capsys.readouterr().out)["error"]
    rc = cli.main(["swarm", "weakness", "report", "--days", "30"])
    rep = json.loads(capsys.readouterr().out)
    assert rc == 0 and rep["totals"]["found"] == 1


# -- the findings series and the ledger's refusals --------------------------------------

def test_findings_per_pr_verb_prints_the_review_series(waves_root, capsys,
                                                       never_start):
    """The ``findings-per-pr`` verb is its own branch of the dispatch: it must
    answer with the series rather than fall through to the usage line."""
    reviews = waves_root / "reviews"
    reviews.mkdir()
    (reviews / "7.json").write_text(json.dumps({
        "pr": 7, "branch": "b", "verdicts": ["MERGE"],
        "reviewed_at": TODAY,
        "findings": [{"id": "f1", "severity": "note", "file": "d/x.py",
                      "line": 1, "failure": "a", "fix": "b"}]}))
    rc = cli.main(["swarm", "weakness", "findings-per-pr"])
    got = json.loads(capsys.readouterr().out)
    assert rc == 0
    assert len(got["rows"]) == 1 and got["rows"][0]["pr"] == 7


def test_a_ledger_path_that_cannot_be_read_refuses_the_list_verb(
        waves_root, capsys, never_start):
    """An OSError on the ledger path (here: a directory in its place) is a
    named refusal from the verb, never a traceback or a clean empty list."""
    (waves_root / "weakness" / "ledger.jsonl").mkdir(parents=True)
    rc = cli.main(["swarm", "weakness", "list"])
    got = json.loads(capsys.readouterr().out)
    assert rc == 1
    assert "cannot be read" in got["error"]


def test_a_ledger_row_of_another_shape_refuses_the_list_verb(
        waves_root, capsys, never_start):
    """JSON that is not a weakness row (its class is not one the ledger
    knows) is refused by name, never shown as a clean list."""
    ledger = waves_root / "weakness" / "ledger.jsonl"
    ledger.parent.mkdir(parents=True, exist_ok=True)
    ledger.write_text(json.dumps({
        "id": "abc", "class": "not-a-class", "location": "x", "count": 1,
        "status": "open", "first_seen": TODAY, "last_seen": TODAY,
        "evidence": []}) + "\n")
    rc = cli.main(["swarm", "weakness", "list"])
    got = json.loads(capsys.readouterr().out)
    assert rc == 1
    assert "is not a weakness row" in got["error"]


def test_an_observation_with_a_bad_seen_date_is_refused(waves_root):
    """The seen date is parsed as an ISO date before it reaches a row: a date
    that cannot be read fails the call, it does not land as a None day."""
    weakness = _weakness()
    with pytest.raises(weakness.WeaknessError, match="ISO date"):
        weakness.record([{"class": "flaky-test",
                          "location": "tests/s.py::t",
                          "seen": "not-a-date",
                          "evidence": {"key": "ci:r1:tests/s.py::t"}}])


def test_an_observation_of_an_unknown_class_is_refused(waves_root):
    weakness = _weakness()
    with pytest.raises(weakness.WeaknessError, match="not one of"):
        weakness.record([{"class": "not-a-class", "location": "x",
                          "evidence": {"key": "k"}}])


def test_an_observation_without_a_location_is_refused(waves_root):
    weakness = _weakness()
    with pytest.raises(weakness.WeaknessError, match="needs a location"):
        weakness.record([{"class": "flaky-test", "location": "  ",
                          "evidence": {"key": "k"}}])


def test_an_observation_without_an_evidence_key_is_refused(waves_root):
    weakness = _weakness()
    with pytest.raises(weakness.WeaknessError, match="needs an evidence key"):
        weakness.record([{"class": "flaky-test",
                          "location": "tests/s.py::t", "evidence": {}}])


# The CONTROL (an unknown swarm verb is still refused; --help still works)
# lives in tests/test_an_unknown_swarm_verb_is_still_refused.py: it must
# pass on the base too, and on the base THIS file dies at collection --
# delfin/agent/swarm/weakness.py does not exist there -- so a control kept
# here could not run on either side of its own change.
