"""A review verdict starts its own rework wave, on the operator's terms.

The operator hand-built five rework waves with the same recipe (w150, w151,
w152, w161; owner-agreed 2026-11-30): take the review's findings, at most 4
items per package, base = the PR's branch, 2 arms + one integrator + the
lander + four reviewers + a fixer, priority 12 -- and 14 when a "blocks"
finding sits on a containment file. Two limits of that recipe are a person's,
not the harness's: the models come from ``agent.swarm.rework_roster``, and a
PR that failed its second review is RECOMMENDED for closing -- only
``--close`` closes it.

This file drives ``cli.main`` -- the same entry point ``delfin-agent swarm
wave rework`` reaches -- and asserts on what the verb composes and starts,
never on a helper called directly.

No model and no network: the roster is a temporary setting, the waves root is
a temporary directory, and ``gh`` is a stand-in.
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import compose, rework, wave

#: The roster the operator's setting names in these tests: two families, so
#: compose's own independence check passes, and two arm models.
_ROSTER = {
    "arms": [{"provider": "prov-a", "model": "model-a-flash"},
             {"provider": "prov-a", "model": "model-a-2-flash"}],
    "integrator": {"provider": "prov-a", "model": "model-a-glm"},
    "lander": {"provider": "prov-b", "model": "model-b-large"},
    "reviewer": {"provider": "prov-b", "model": "model-b-mistral"},
    "fixer": {"provider": "prov-a", "model": "model-a-glm"},
}

_RECORD = json.loads(
    (Path(__file__).parent / "fixtures/rework/record-1042.json").read_text())

#: The families of the test roster's models. The roster check refuses a
#: model whose family is unknown, and a reviewer that shares a family with
#: any author (arms, integrator, lander, fixer); these three families pass.
_FAMILIES = {"model-a-flash": "fam-a", "model-a-2-flash": "fam-a",
             "model-a-glm": "fam-a", "model-b-large": "fam-c",
             "model-b-mistral": "fam-b"}


@pytest.fixture(autouse=True)
def _known_families_and_forge(monkeypatch):
    """The test roster's families, and a forge repository named outright: a
    close on an unreadable forge refuses rather than guessing one."""
    monkeypatch.setattr(rework.land, "MODEL_FAMILY",
                        dict(rework.land.MODEL_FAMILY, **_FAMILIES))
    monkeypatch.setattr(rework.land, "_forge_repo", lambda repo: "owner/repo")



def _config(root: Path, roster: dict | None) -> dict:
    return dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
                max_load_per_core=1e9, max_parallel=1,
                rework_roster=roster,
                slice=f"delfin-test-{os.getpid()}.slice")


@pytest.fixture
def waves_root(tmp_path, monkeypatch) -> Path:
    """A waves root the verb reads records from and writes runs into, with
    the operator's roster in the setting."""
    root = tmp_path / "waves"
    root.mkdir()
    monkeypatch.setattr(wave, "settings", lambda: _config(root, _ROSTER))
    return root


@pytest.fixture
def no_roster(tmp_path, monkeypatch) -> Path:
    """The same root, and no roster set: the shipped state."""
    root = tmp_path / "waves"
    root.mkdir()
    monkeypatch.setattr(wave, "settings", lambda: _config(root, None))
    return root


def _write_record(root: Path, rec: dict) -> Path:
    p = root / "reviews" / f"{rec['pr']}.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rec, indent=1))
    return p


# -- 1. the roster is the operator's setting, and nothing else --------------

def test_the_wave_runs_on_the_roster_the_setting_names(waves_root, capsys):
    """Every composed member carries a model from ``rework_roster``: the two
    arms, the integrator, the lander, the four reviewers and the fixer. No
    model id of the module's own reaches a task.

    On base this test cannot be collected (the fixture's ``rework_roster`` is
    an unknown setting and the module has no setting reader at all) and, more
    to the point, the composed members carried ``kit.*`` ids chosen in code --
    measured on the base with ``_roster_or_refuse``."""
    rec_path = _write_record(waves_root, _RECORD)
    rc = cli.main(["swarm", "wave", "rework", "1042",
                   "--record", str(rec_path), "--dry-run"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    named = {(m["provider"], m["model"]) for m in _ROSTER["arms"]} | {
        (_ROSTER[r]["provider"], _ROSTER[r]["model"])
        for r in ("integrator", "lander", "reviewer", "fixer")}
    for t in out["tasks"]:
        key = (t.get("provider"), t.get("model"))
        assert key in named, f"{t['id']} runs on {key}, which the roster does not name"


def test_no_roster_refuses_the_wave_with_the_key_named(no_roster, capsys):
    """Without the setting the verb refuses and says which key to write. It
    does not fall back to a model id of its own: a wave composed on guessed
    ids is reviewed by a model nobody chose.

    On base the verb composes happily with ``kit.*`` ids from
    ``land.kit_reviewer_models`` -- this test is red because it never sees a
    refusal at all."""
    rec_path = _write_record(no_roster, _RECORD)
    rc = cli.main(["swarm", "wave", "rework", "1042",
                   "--record", str(rec_path), "--dry-run"])
    printed = capsys.readouterr().out
    assert rc != 0, f"a rework without a roster was composed: {printed[:400]}"
    assert "agent.swarm.rework_roster" in printed, \
        "the refusal names the key a person must write"


# -- 3. the recipe: two arms, the record's priority ------------------------

def test_two_arms_and_the_record_priority(waves_root, capsys):
    """The composed wave has 2 arms per package and the record's priority
    (14 here: its first finding is ``blocks`` on the containment guard). On
    base it has 0 arms -- the integrator works alone -- and 12 by constant."""
    rec_path = _write_record(waves_root, _RECORD)
    rc = cli.main(["swarm", "wave", "rework", "1042",
                   "--record", str(rec_path), "--dry-run"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    arms = [t["id"] for t in out["tasks"] if "-a" in t["id"][2:]]
    assert len([a for a in arms if a.startswith("rw-1-a")]) == 2, \
        f"package rw-1 has {arms}, and the recipe runs two arms"
    assert out["priority"] == rework.priority_for(_RECORD)
    # And the arms are the roster's: they are members of different models.
    models = {t.get("model") for t in out["tasks"] if t["id"].startswith("rw-1-a")}
    assert len(models) == 2, f"two arms ran one model: {models}"


def test_a_blocking_containment_finding_runs_at_a_higher_priority(waves_root, capsys):
    """A "blocks" finding on a containment file lifts the wave to 14; the
    same severity on a file that decides nothing stays 12, and a number a
    person wrote higher is never lowered.

    Measured on the base: the priority was the constant 12 in every case, so
    a containment finding waited behind cosmetic ones. The fixture's own
    first finding is ``blocks`` on ``swarm/guard.py`` -- the guard that
    decides what the swarm may do -- so the unmodified record already asks
    for 14."""
    rec_path = _write_record(waves_root, _RECORD)
    rc = cli.main(["swarm", "wave", "rework", "1042",
                   "--record", str(rec_path), "--dry-run"])
    assert rc == 0
    assert json.loads(capsys.readouterr().out)["priority"] == 14, \
        "a blocking finding on the containment guard is escalated"

    plain = dict(_RECORD, findings=[
        dict(_RECORD["findings"][0], severity="blocks",
             file="delfin/agent/swarm/compose.py")])
    assert rework.priority_for(plain) == 12, \
        "a blocking finding on a file that decides nothing is the recipe's 12"
    assert rework.priority_for(dict(_RECORD, priority=20)) == 20, \
        "a person's higher number is never lowered"
    # The words are read per segment, not as substrings: these decide nothing.
    for decoy in ("delfin/agent/author.py", "delfin/agent/aggregate.py",
                  "delfin/agent/delegate.py"):
        one = dict(_RECORD, findings=[
            dict(_RECORD["findings"][0], severity="blocks", file=decoy)])
        assert rework.priority_for(one) == 12, decoy


# -- 4. the brief carries what a member needs ------------------------------

def test_every_package_brief_carries_the_preamble_and_the_findings_in_full(
        waves_root, capsys):
    """Each package body starts with the hand recipe's preamble, then the
    findings with their failure scenario AND the fix asked, then the record's
    probes verbatim. On base the body is a bullet list with no preamble and
    no probes."""
    rec = dict(_RECORD, probes="def test_shows_it():\n    assert rework.plan(rec)\n")
    rec_path = _write_record(waves_root, rec)
    rc = cli.main(["swarm", "wave", "rework", "1042",
                   "--record", str(rec_path), "--dry-run"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    # The recipe pins the package BODY; compose hands it to the arms and to
    # the integrator inside its own text, so the body is what is asserted on
    # and the composed briefs are checked for carrying it.
    packages = rework.plan(rec)
    assert packages
    head = "REWORK of draft PR #1042 (branch wave/w163/ar-a1 = your base)."
    for p in packages:
        assert p["body"].startswith(head), p["body"][:200]
        assert "test RED on the base for the stated reason and GREEN after" in p["body"]
        assert "keep the PR's scope" in p["body"]
        assert "Failure:" in p["body"] and "Fix asked:" in p["body"], \
            "a finding is carried with what happened and what to do"
        assert "def test_shows_it()" in p["body"], "the reviewer's probe, verbatim"
    for t in out["tasks"]:
        if t["id"].endswith("-a1") or t["id"].endswith("-int"):
            assert head in t["brief"], f"{t['id']} does not carry the package body"


# -- 5. the product writes the record -------------------------------------

def test_the_verb_writes_the_record_the_tick_then_consumes(waves_root, tmp_path,
                                                           capsys):
    """``review-record`` writes ``<waves_root>/reviews/<pr>.json`` 0600 and
    validated; the tick then starts that PR's wave from it, with no
    hand-written file anywhere.

    On base the verb does not exist (argparse exits 2), so no record and no
    wave exist either."""
    findings = {"findings": _RECORD["findings"],
                "probes": ["def test_one(): pass"]}
    src = tmp_path / "findings.json"
    src.write_text(json.dumps(findings))
    rc = cli.main(["swarm", "wave", "review-record", "1042", "--verdict", "REWORK",
                   "--branch", "wave/w163/ar-a1", "--findings", str(src)])
    assert rc == 0, capsys.readouterr().out
    capsys.readouterr()
    written = waves_root / "reviews" / "1042.json"
    assert written.exists()
    assert (written.stat().st_mode & 0o777) == 0o600, \
        "the record is the reviewer's own file"
    rec = json.loads(written.read_text())
    assert rec["verdicts"] == ["REWORK"] and rec["branch"] == "wave/w163/ar-a1"
    assert rec["probes"] == ["def test_one(): pass"]

    started = rework.pending_verdicts(waves_root)
    assert [r["pr"] for r in started] == [1042], \
        "the tick's own reader finds the record the verb wrote"

    # A second review APPENDS its verdict: that is the second REWORK.
    rc = cli.main(["swarm", "wave", "review-record", "1042", "--verdict", "REWORK",
                   "--findings", str(src)])
    assert rc == 0, capsys.readouterr().out
    assert json.loads(written.read_text())["verdicts"] == ["REWORK", "REWORK"]


def test_a_record_the_recipe_cannot_use_is_refused_and_nothing_is_written(
        waves_root, tmp_path, capsys):
    """A finding with no fix asked is refused, and the file does not appear:
    a record written and then refused would be composed by the tick before
    anyone read the refusal. The control case beside it writes fine."""
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps({"findings": [
        {"id": "f1", "severity": "blocks", "file": "x.py",
         "failure": "it breaks", "fix": "", "verdict": "REWORK"}]}))
    rc = cli.main(["swarm", "wave", "review-record", "1043", "--verdict", "REWORK",
                   "--branch", "b", "--findings", str(bad)])
    out = capsys.readouterr().out
    assert rc != 0 and "fix" in out, out
    assert not (waves_root / "reviews" / "1043.json").exists()


# -- 2. the tick never closes a PR ----------------------------------------

def test_a_second_rework_verdict_recommends_closing_and_closes_nothing(
        waves_root, monkeypatch, capsys):
    """A record with two REWORK verdicts: the tick records a recommendation
    naming the PR and its verdicts, calls no ``gh`` at all, and
    ``wave.status`` carries the row. On base the tick calls
    ``gh pr close --comment`` -- measured with the stand-in below."""
    calls: list[list[str]] = []
    def fake_sh(cmd, repo=None, timeout=1800):
        calls.append(list(cmd))
        return subprocess.CompletedProcess(cmd, 0, "closed", "")
    monkeypatch.setattr(rework.land, "sh", fake_sh)

    second = dict(_RECORD, verdicts=["REWORK", "REWORK"])
    _write_record(waves_root, second)
    out = rework.start_from_record("rework-1042", second, repo=str(waves_root))
    assert out["started"] is False, "a second REWORK starts no wave"
    assert out["closed"] is False, "the tick closes nothing"
    assert calls == [], f"a PR was closed without a person: {calls}"
    rec_line = out["close_recommended"]
    assert rec_line["pr"] == 1042 and rec_line["rework"] == 2
    assert "--close" in rec_line["command"]

    events = wave.run_dir("rework-1042") / "events.jsonl"
    kinds = [json.loads(x)["kind"] for x in events.read_text().splitlines() if x]
    assert "close_recommended" in kinds, kinds

    # And the same line is where a person looks: the status.
    row = wave.status("rework-1042")["rework_close_recommended"]
    assert [r["pr"] for r in row] == [1042], row


def test_close_is_a_persons_command_and_needs_the_second_verdict(
        waves_root, monkeypatch, capsys):
    """``--close`` closes a PR that failed twice, and refuses one that did
    not: the recipe's rule is about a second review, and a person typing the
    command does not change what the record says. On base there is no
    ``--close`` flag at all (argparse exits 2)."""
    calls: list[list[str]] = []
    def fake_sh(cmd, repo=None, timeout=1800):
        calls.append(list(cmd))
        return subprocess.CompletedProcess(cmd, 0, "", "")
    monkeypatch.setattr(rework.land, "sh", fake_sh)

    _write_record(waves_root, _RECORD)          # one REWORK only
    rc = cli.main(["swarm", "wave", "rework", "1042", "--close",
                   "--record", str(waves_root / "reviews" / "1042.json")])
    assert rc != 0, "a PR that failed once was closed"
    assert calls == []

    capsys.readouterr()
    second = dict(_RECORD, verdicts=["REWORK", "REWORK"])
    p = _write_record(waves_root, second)
    calls.clear()
    rc = cli.main(["swarm", "wave", "rework", "1042", "--close",
                   "--record", str(p)])
    assert rc == 0, capsys.readouterr().out
    closes = [c for c in calls if "close" in c]
    assert len(closes) == 1, calls
    assert "--force" not in closes[0] and "-d" not in closes[0], \
        "the branch is kept: no force-push, no delete"
    state = json.loads((wave.run_dir("rework-1042") / "rework" / "1042.json").read_text())
    assert state["closed"] is True


# -- 6. the tick composes nothing for a record already acted on -----------

def test_the_tick_skips_a_record_whose_wave_exists(waves_root, monkeypatch):
    """A record already started is not handed to the composer again: the
    tick's reader returns it only until its wave exists.

    On base ``pending_verdicts`` returned every record on every tick,
    including the started ones (measured: ``start_from_record`` was called
    again for each)."""
    rec_path = _write_record(waves_root, _RECORD)
    assert [r["pr"] for r in rework.pending_verdicts(waves_root)] == [1042]
    run = rework._rework_run(1042)
    (wave.run_dir(run) / "rework").mkdir(parents=True, exist_ok=True)
    (wave.run_dir(run) / "rework" / "1042.json").write_text(
        json.dumps({"attempts": 1, "wave": run, "pr": 1042, "closed": False}))
    assert rework.pending_verdicts(waves_root) == [], \
        "a record whose wave exists is composed again"


# -- the control: compose itself is unchanged --------------------------------

def test_a_hand_composed_wave_is_unchanged():
    """compose's own briefs are not what this changes: the control passes on
    the base and after. A rework wave and a hand wave differ only in the
    arguments the verb passes."""
    spec = {"provider": "prov-a", "model": "model-a-glm"}
    other = {"provider": "prov-b", "model": "model-b-large"}
    tasks = compose.compose(
        "ctl", [{"id": "p1", "title": "one", "body": "do one"}],
        arms=[], integrator=spec, lander=spec, reviewer=other, fixer=spec,
        base="origin/main", stages=("integrate", "land", "review", "fix"))
    ids = [t["id"] for t in tasks]
    assert "p1-int" in ids and "zz-land" in ids
    assert any(i.startswith("zz-rev-") for i in ids), \
        "compose still builds the four reviewers"
