"""The rework crew is the operator's, and closing a PR stays a person's act.

This is the landing proof for the rework package: five claims, each one red on
the base and green on this branch, driven through ``cli.main`` -- the entry
point ``delfin-agent swarm wave ...`` reaches -- and, for the tick, through
the function the tick itself calls.

Why a second file beside
``test_a_rework_verdict_composes_the_wave_the_operator_built.py``: that file
is rewritten by the change, so on the base it carries a different set of
tests. A proof that cites it would measure the base's older tests, not these
claims. This file is new on the branch and therefore red on the base for the
plain reason that it is not there yet, and red for the reason each case
states when its tests are run against the base's code.

No model, no network, no ``gh``: the roster is a temporary setting, the waves
root a temporary directory, and every command that would reach the forge is
a stand-in.
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import rework, wave

#: The operator's roster: two families, so compose's own independence check
#: passes, and two arm models.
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


def _root(tmp_path, monkeypatch, roster: dict | None) -> Path:
    root = tmp_path / "waves"
    (root / "reviews").mkdir(parents=True)
    monkeypatch.setattr(wave, "settings", lambda: _config(root, roster))
    return root


def _write_record(root: Path, **over) -> Path:
    rec = dict(_RECORD, **over)
    p = root / "reviews" / f"{rec['pr']}.json"
    p.write_text(json.dumps(rec, indent=1))
    return p


@pytest.fixture
def root(tmp_path, monkeypatch) -> Path:
    """A waves root with the operator's roster in the setting."""
    return _root(tmp_path, monkeypatch, _ROSTER)


@pytest.fixture
def no_roster(tmp_path, monkeypatch) -> Path:
    """The same root, and no roster: the shipped state."""
    return _root(tmp_path, monkeypatch, None)


@pytest.fixture
def no_gh(monkeypatch) -> list[list[str]]:
    """Every command that would have reached the forge, and a fake answer."""
    calls: list[list[str]] = []

    def fake_sh(cmd, repo=None, timeout=1800):
        calls.append(list(cmd))
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(rework.land, "sh", fake_sh)
    return calls


# -- 1. no roster, no wave -------------------------------------------------

def test_a_wave_without_a_roster_is_refused_and_names_the_key(no_roster, capsys):
    """Unset, the setting refuses the wave and names itself. It does not fall
    back to a model id chosen in code: a wave composed on guessed ids is
    reviewed by a model nobody chose.

    On the base the verb composes with ``kit.*`` ids and exits 0 -- there is
    no refusal at all, and this test is red because it never sees one.
    """
    rec = _write_record(no_roster)
    rc = cli.main(["swarm", "wave", "rework", "1042",
                   "--record", str(rec), "--dry-run"])
    out = capsys.readouterr().out
    assert rc != 0, f"a rework wave was composed without a roster: {out[:300]}"
    assert "agent.swarm.rework_roster" in out, \
        "the refusal names the key a person has to write"


# -- 2. every member runs the roster's model -------------------------------

def test_every_composed_member_takes_its_model_from_the_setting(root, capsys):
    """Each task carries a (provider, model) pair the roster names, and each
    package runs two arms.

    On the base every task carries a ``kit.*`` id from the landing gate's own
    local list, and no package runs an arm -- measured on the base:
    ``rw-1-int runs on ('kit', 'kit.glm-5.3-flash')`` and ``rw-1 has []``.
    """
    rec = _write_record(root)
    assert cli.main(["swarm", "wave", "rework", "1042",
                     "--record", str(rec), "--dry-run"]) == 0
    composed = json.loads(capsys.readouterr().out)
    named = {(m["provider"], m["model"]) for m in _ROSTER["arms"]} | {
        (_ROSTER[r]["provider"], _ROSTER[r]["model"])
        for r in ("integrator", "lander", "reviewer", "fixer")}
    for task in composed["tasks"]:
        pair = (task.get("provider"), task.get("model"))
        assert pair in named, f"{task['id']} runs on {pair}, which the roster does not name"
    for pkg in ("rw-1", "rw-2", "rw-3"):
        arms = [t for t in composed["tasks"]
                if t["id"].startswith(f"{pkg}-a")]
        assert len(arms) == 2, f"{pkg} has {len(arms)} arm(s), and the recipe runs two"


# -- 3. the product writes the record --------------------------------------

def test_the_persons_verb_writes_the_record_the_recipe_reads(root, tmp_path, capsys):
    """``review-record`` writes the record 0600 and the recipe then composes
    from it, with no hand-written JSON anywhere.

    On the base the verb does not exist: argparse exits 2 with
    ``invalid choice: 'review-record'``.
    """
    findings = tmp_path / "findings.json"
    findings.write_text(json.dumps({"findings": _RECORD["findings"],
                                    "probes": ["def test_one(): pass"]}))
    rc = cli.main(["swarm", "wave", "review-record", "1042", "--verdict", "REWORK",
                   "--branch", "wave/w163/ar-a1", "--findings", str(findings)])
    assert rc == 0, capsys.readouterr().out
    capsys.readouterr()
    written = root / "reviews" / "1042.json"
    assert written.is_file(), "the record was not written"
    assert (written.stat().st_mode & 0o777) == 0o600, \
        "the record is the reviewer's own file"
    rec = json.loads(written.read_text())
    assert rec["verdicts"] == ["REWORK"] and rec["branch"] == "wave/w163/ar-a1"
    # And the recipe reads it back: the same record composes a wave.
    assert cli.main(["swarm", "wave", "rework", "1042",
                     "--record", str(written), "--dry-run"]) == 0
    assert len(json.loads(capsys.readouterr().out)["tasks"]) >= 3


# -- 4. the tick recommends, it does not close ----------------------------

def test_the_tick_records_a_close_recommendation_and_calls_no_gh(
        root, no_gh, capsys):
    """A record with two REWORK verdicts is RECOMMENDED for closing: the
    tick records the recommendation naming the PR and its verdicts and calls
    nothing that reaches the forge.

    On the base the tick runs ``gh pr close --comment`` from an unattended
    pass -- measured on the base, this test's ``no_gh`` list fills.
    """
    rec = dict(_RECORD, verdicts=["REWORK", "REWORK"])
    _write_record(root, verdicts=rec["verdicts"])
    out = rework.start_from_record("rework-1042", rec, repo=str(root))
    assert no_gh == [], f"a PR was closed without a person: {no_gh}"
    assert out["closed"] is False, "the tick closes nothing"
    assert "close_recommended" in out, "the recommendation is not recorded"
    line = out["close_recommended"]
    assert line["pr"] == 1042 and line["rework"] == 2 and "--close" in line["command"]


# -- 5. closing is a person's command, and needs the second review --------

def test_close_is_refused_before_the_second_rework_verdict(root, no_gh, capsys):
    """``--close`` on a record with ONE REWORK verdict is refused and nothing
    reaches the forge: a person typing the command does not change what the
    record says.

    On the base there is no ``--close`` at all: argparse exits 2 with
    ``unrecognized arguments: --close``.
    """
    rec = _write_record(root, verdicts=["REWORK"])
    rc = cli.main(["swarm", "wave", "rework", "1042",
                   "--record", str(rec), "--close"])
    out = capsys.readouterr().out
    assert rc != 0, f"a PR was closed on its first REWORK verdict: {out[:300]}"
    assert "second review" in out, out[:300]
    assert no_gh == [], f"the forge was reached anyway: {no_gh}"


def test_an_allowed_close_with_no_forge_answers_instead_of_traceback(
        root, monkeypatch, capsys):
    """``--close`` on a record that HAS failed its second review, on a machine
    with no ``gh``, answers with a JSON error and a non-zero exit.

    The guard passes here, so the call reaches ``close_pr`` -- and on the
    branch this test was written against it raised ``FileNotFoundError`` out
    of ``subprocess.run``, replacing the command's answer with a traceback.
    A person running the recipe on a host without the forge CLI is told that
    the forge CLI is missing; the recipe does not die inside it.

    Red on the base for the plain reason the base has no ``--close``
    (argparse exits 2 and prints usage, not this answer).
    """
    def no_forge(cmd, repo=None, timeout=1800):
        raise FileNotFoundError(2, "No such file or directory", "gh")

    monkeypatch.setattr(rework.land, "sh", no_forge)
    rec = _write_record(root, verdicts=["REWORK", "REWORK"])
    rc = cli.main(["swarm", "wave", "rework", "1042",
                   "--record", str(rec), "--close"])
    out = capsys.readouterr().out
    assert rc != 0, f"a close that never reached the forge reported success: {out[:300]}"
    answer = json.loads(out)
    assert "error" in answer, out[:300]
    assert "gh" in answer["error"], out[:300]


# -- control: the case that must NOT move ---------------------------------

def test_the_first_rework_of_a_pr_still_composes_three_packages(root, capsys):
    """The shipped behaviour the change must not break: a first REWORK composes
    a wave for the record's three packages. Green on the base and on the
    branch -- the control case for the five above."""
    rec = _write_record(root)
    assert cli.main(["swarm", "wave", "rework", "1042",
                     "--record", str(rec), "--dry-run"]) == 0
    composed = json.loads(capsys.readouterr().out)
    ids = {t["id"] for t in composed["tasks"]}
    for pkg in ("rw-1", "rw-2", "rw-3"):
        assert any(i.startswith(pkg) for i in ids), f"{pkg} is missing from {sorted(ids)[:6]}"
