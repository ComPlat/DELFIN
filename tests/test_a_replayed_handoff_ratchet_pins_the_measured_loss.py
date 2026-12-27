"""A long task's state survives save, resume and compaction TOGETHER, counted.

The three handoff boundaries a long unattended task crosses — a compaction, a
session save/resume, a second compaction (and the crash-resume variant) — each
had a test of its own; the CHAIN had none, so nothing measured how many task-
state items the resumed session's context no longer carries. This suite drives
that chain through the product's own entry points (``repl_commands`` ``/compact``,
``cli._save_session``, ``cli._resume_or_create`` -> ``engine.restore_state``,
``/compact`` again) over twelve constructed long transcripts
(:mod:`delfin.agent.longhorizon.fixtures`) whose planted items carry a stated
keep/lose contract, and counts the lost items per handoff and per class.

Red on origin/main for the reason named in the brief — the measurement does
not exist: ``import delfin.agent.longhorizon.handoff_replay`` fails there
(``tests/fixtures/handoff_loss.txt`` is absent too). The control that must be
GREEN on both trees lives in its own file,
``test_the_control_chain_round_trips_a_goal_on_any_tree.py`` — it drives the
same three boundaries using only machinery that already exists on main, so
this suite's red there is proven to be the missing measurement, not a broken
harness.

What each test proves WITHOUT trusting the fixture's own prediction:

* the zero-loss transcript measures exactly zero lost, and the counter is not
    hard-wired to zero — forcing the working-state block to drop everything
    makes the same transcript measure losses, so a zero is a real zero;
* planted drops are counted exactly: N probes planted in content the extractive
    summary provably drops are reported as exactly those N lost, by name — the
    count is derived from the message, not from the contract;
* the systematic per-class losses match the ratchet fixture row for row, and
    a class that loses MORE than its row fails (the ratchet direction).
"""
from __future__ import annotations

import tempfile
from pathlib import Path

import pytest

from delfin.agent.longhorizon import fixtures as fx

ROOT = Path(__file__).resolve().parents[1]
RATCHET = ROOT / "tests" / "fixtures" / "handoff_loss.txt"


@pytest.fixture
def hr():
    """The measurement module, imported per test — never at module top.

    The land gate's mutation proof negates the module's ``__main__`` guard;
    a top-level import would then run ``main()`` at collection time with
    pytest's argv, and the SystemExit turns the whole run into
    ``INTERNALERROR`` (exit 3) — no verdict. Imported inside the test, the
    same mutant yields a normal FAILED test (exit 1): a kill, not a crash.
    """
    from delfin.agent.longhorizon import handoff_replay
    return handoff_replay


@pytest.fixture(scope="module")
def population():
    """The full-chain measurement over all twelve transcripts, once."""
    from delfin.agent.longhorizon import handoff_replay
    root = Path(tempfile.mkdtemp(prefix="handoff-pop-"))
    return handoff_replay.measure_population(root)


# --------------------------------------------------------------------------
# 1. zero-loss control (and the counter can see a loss)

def test_the_zero_loss_transcript_measures_zero_lost(hr):
    """Every fixture named ZERO_LOSS measures exactly zero lost at every
    handoff — a product-path change may not add loss to these transcripts
    without editing ZERO_LOSS and this line together."""
    for name in fx.ZERO_LOSS:
        root = Path(tempfile.mkdtemp(prefix="handoff-zero-"))
        res = hr.replay_chain(name, root)
        assert res["chain_errors"] == [], res["chain_errors"]
        lost = [(it["probe"], h)
                for it in res["items"]
                for h in ("after_c1", "after_resume", "after_c2")
                if it["expect"].get(h) != "n/a"
                and not res["survives"][it["probe"]].get(h)]
        assert lost == [], f"{name} lost items: {lost}"


def test_the_counter_is_not_hardwired_to_zero(hr, tmp_path, monkeypatch):
    """Forcing the block to emit nothing makes the SAME transcript lose items.

    If a zero from the control above were the counter always answering
    "carried", this would still report zero and the control would prove
    nothing. It must report losses here, and name them.
    """
    from delfin.agent import working_state
    monkeypatch.setattr(working_state, "build_working_state_block",
                        lambda *a, **k: "")
    root = tmp_path / "forced"
    res = hr.replay_chain("engine_nothinglost", root)
    lost = [it["probe"] for it in res["items"]
            if not res["survives"][it["probe"]].get("after_c1")]
    # With the block gone, the store-carried items (goal, plan step, decision)
    # are no longer in the summary row's block — the counter must see them.
    assert "TASK-NL416" in lost or "STEP-NL416" in lost, (
        "the counter reported zero lost even with the working-state block "
        "forced empty — it cannot detect a loss, so the zero-loss control "
        "measured nothing")


# --------------------------------------------------------------------------
# 2. planted drops counted exactly (count derived from the message)

def test_planted_machine_prose_drops_are_counted_exactly(hr):
    """Numbers planted only in compacted machine prose are lost, and exactly
    those — the expected set is derived from the transcript, not the contract.

    GAP-ST412 sits in a ``[Command results]`` turn past the kept tail; the
    extractive summary keeps a machine turn only when it matches an error
    pattern, which this one does not. So it is a planted drop. The store-
    carried probes in the same fixture are NOT planted drops. The counter must
    agree with the message, per handoff.
    """
    root = Path(tempfile.mkdtemp(prefix="handoff-plant-"))
    res = hr.replay_chain("engine_stores", root)
    assert res["chain_errors"] == []
    # The planted-drop set, read off the transcript itself: the machine turn
    # carrying GAP-ST412 has no error keyword, so the extractive branch
    # drops it; nothing else in the fixture plants a drop.
    _seed, _hist, _items, _spec = fx.build(
        "engine_stores", Path(tempfile.mkdtemp(prefix="handoff-src-")), "s")
    dropped_turn = next(m for m in _hist if "GAP-ST412" in m["content"])
    assert not dropped_turn["content"].lstrip().startswith(
        ('{"error"',)), "fixture defect: an error-shaped turn is kept"
    assert "error" not in dropped_turn["content"][:400].lower(), (
        "fixture defect: the planted turn matches the error pattern, so the "
        "extractive summary would KEEP it and the planted drop is not planted")
    for h in ("after_c1", "after_resume", "after_c2"):
        assert not res["survives"]["GAP-ST412"].get(h), (
            f"GAP-ST412 counted carried at {h}; the extractive summary drops "
            "non-error machine turns, so this planted drop was not counted")
    # a store-carried probe in the SAME fixture is counted kept: the counter
    # distinguishes them, so the drop above is a real detection not a blanket.
    assert res["survives"]["STEP-ST412"]["after_c1"]
    assert res["survives"]["TASK-ST412"]["after_c1"]


def test_the_open_item_class_is_lost_and_named_by_its_carrier_gap(population):
    """The systematic loss the brief predicts (open items dropped) is real,
    with its cause: a TaskState finding never enters the working-state block.
    """
    row = population["class_handoff"]["open_item"]["after_c1"]
    assert row["lost_fixtures"] == 4, (
        f"expected the four store-bearing fixtures with a finding to lose it; "
        f"got {row}")
    # the item is in the persistent store yet absent from the block -> the
    # reader, not the store, is the gap: name the code line in PR.md.
    from delfin.agent import working_state
    src = Path(working_state.__file__).read_text("utf-8")
    reader = src[src.index("def _task_state_lines"):]
    reader = reader[:reader.index("\ndef ", 5)]
    assert "st.findings" not in reader, (
        "_task_state_lines now reads st.findings: the open_item loss the "
        "ratchet pins has been fixed — lower the open_item rows in "
        "tests/fixtures/handoff_loss.txt in the same change")


# --------------------------------------------------------------------------
# 3. the ratchet: measured numbers pinned, may only improve

def _read_ratchet():
    rows = {}
    for line in RATCHET.read_text("utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        cls, handoff, lost, n = line.split("\t")
        rows[(cls, handoff)] = (int(lost), int(n))
    return rows


def test_the_ratchet_fixture_exists_and_is_populated():
    """The pin file is present on the branch (absent on main -> red there)."""
    assert RATCHET.is_file(), "the handoff-loss ratchet fixture is missing"
    rows = _read_ratchet()
    assert rows, "the ratchet fixture holds no rows"
    # the known systematic rows are present with their measured non-zero
    # value, over the population that actually planted the class (rule 9:
    # a rate over fixtures that never carried the item would understate it)
    assert rows[("open_item", "after_c1")] == (4, 4)
    assert rows[("key_number", "after_c1")] == (4, 4)


def test_measured_loss_matches_the_ratchet_and_cannot_have_grown(population):
    """Per class per handoff, the measurement equals the pinned row; a class
    that lost MORE than its row fails (that is the ratchet's whole point)."""
    rows = _read_ratchet()
    measured = {}
    for cls, per in population["class_handoff"].items():
        for h, cell in per.items():
            measured[(cls, h)] = (cell["lost_fixtures"], cell["n"])
    # every pinned class must still be measured (a class vanishing from the
    # report is a fixture gone, not an improvement)
    for key, (lost, n) in rows.items():
        assert key in measured, f"ratchet row {key} no longer measured"
    # nothing may have grown
    grown = [(k, rows[k], measured[k]) for k in rows
             if measured[k][0] > rows[k][0]]
    assert not grown, (
        "task-state loss grew past the pinned ratchet (a change lost more "
        f"items): {grown}")


def test_the_ratchet_numbers_are_the_measurement_itself(population):
    """Not merely a ceiling: the rows equal the current measurement exactly,
    so an improvement must be reflected in the fixture in the same change.
    """
    rows = _read_ratchet()
    for cls, per in population["class_handoff"].items():
        for h, cell in per.items():
            assert rows[(cls, h)] == (cell["lost_fixtures"], cell["n"]), (
                f"row {cls}/{h} = {rows[(cls, h)]} but the measurement is "
                f"{(cell['lost_fixtures'], cell['n'])}; update the fixture")


# --------------------------------------------------------------------------
# 4. intervals are real (the population statistic, with its bound)

def test_each_systematic_class_reports_a_wilson_interval(population):
    """The rate is a share over the population that PLANTED the class, with a
    stated 95% interval, and an interval on a systematic (rate 1) class is
    tight at the top."""
    from delfin.agent.benchmark import wilson_interval
    # planted populations are fixture constants: 12 transcripts exist, but
    # open_item/key_number ride exactly 4 of them and standing_note 2 — a
    # rate over all 12 would understate a loss every carrier of the item
    # suffers (rule 9: the population must be the one the statistic answers)
    planted = {"open_item": 4, "key_number": 4, "standing_note": 2}
    for cls, n_expected in planted.items():
        cell = population["class_handoff"][cls]["after_c1"]
        assert cell["n"] == n_expected < population["n_fixtures"] == 12
        assert cell["lost_fixtures"] == cell["n"]      # systematic: all lose
        assert cell["rate"] == 1.0
        lo, hi = wilson_interval(cell["lost_fixtures"], cell["n"])
        assert cell["ci95"] == [lo, hi]
        assert lo <= cell["rate"] == hi == 1.0


def test_the_nothinglost_class_intervals_start_at_zero(population):
    """A class measured at zero lost has an interval whose lower bound is
    zero (Wilson behaves at the extreme) — the report does not fake a floor.
    """
    cell = population["class_handoff"]["goal"]["after_c1"]
    assert cell["lost_fixtures"] == 0
    assert cell["ci95"][0] == 0.0
    assert 0.0 < cell["ci95"][1] < 0.30   # honest: zero lost is not zero risk


# --------------------------------------------------------------------------
# 5. determinism: no model call, and the LLM path is named as a stub path

def test_the_deterministic_chain_makes_no_model_call(hr):
    """A 'null' fixture must never reach the transport; the stub client
    raises if it does, so a completed chain attests zero calls."""
    for name in ("engine_baseline", "engine_stores", "engine_long"):
        root = Path(tempfile.mkdtemp(prefix="handoff-nocall-"))
        res = hr.replay_chain(name, root)
        assert res["chain_errors"] == []
        assert res["summary_calls"] == 0, (
            f"{name} reached the transport on a deterministic fixture")
        assert set(res["kinds"]) == {"summary", "summary"}, res["kinds"]


def test_the_llm_fixture_drives_the_summariser_and_the_fallback(hr):
    """The LLM-path fixture actually calls the summariser; the failing-client
    fixture enters it and falls back — both attested by call counts, so the
    fallback is not measured against a path that was never entered."""
    root = Path(tempfile.mkdtemp(prefix="handoff-llm-"))
    llm = hr.replay_chain("engine_llm", root)
    assert llm["summary_calls"] >= 1, "the summariser stub was never called"
    assert llm["survives"]["LM418-RECAP"]["after_c1"], (
        "the scripted recap was not carried — the LLM branch did not run")
    root2 = Path(tempfile.mkdtemp(prefix="handoff-fail-"))
    fail = hr.replay_chain("engine_llm_declines", root2)
    assert fail["summary_calls"] >= 1, (
        "the failing client was never entered: the fallback was measured "
        "against a summariser that was never asked and never failed")
    assert fail["chain_errors"] == []


# --------------------------------------------------------------------------
# 6. crash-resume: the surviving mid-turn checkpoint yields its note

def test_a_crash_between_turns_restores_the_recovery_note(hr):
    """With a checkpoint newer than the save, the resumed context carries the
    [recovered] note naming the interrupted turn."""
    root = Path(tempfile.mkdtemp(prefix="handoff-crash-"))
    res = hr.replay_chain("engine_nothinglost", root, crash=True)
    assert res["chain_errors"] == []
    probe = "RECOVER-engine_nothinglost"
    assert res["survives"][probe]["after_resume"], (
        "the crash-recovery note was lost at the resume handoff")
    assert res["survives"][probe]["after_c2"], (
        "the recovery note survived the resume but not the next compaction")


def test_the_crash_population_skips_the_unplanted_handoff_count(hr):
    """measure_population's n/a skip is real: crash_recovery is planted only
    from the resume handoff on, so it carries no count at after_c1, and the
    note must not be lost at resume or c2. Without the skip an item that was
    never planted at a handoff would count lost there (a missing verdict
    reads as False), inflating every crash run."""
    root = Path(tempfile.mkdtemp(prefix="handoff-crashpop-"))
    rep = hr.measure_population(root, ["engine_nothinglost"], crash=True)
    cell = rep["class_handoff"]["crash_recovery"]
    assert cell.get("after_c1", {}).get("n", 0) == 0, (
        "the crash class was counted at the compaction handoff, where it is "
        "not planted — the n/a expectation is ignored")
    assert cell["after_resume"]["lost_fixtures"] == 0
    assert cell["after_c2"]["lost_fixtures"] == 0


def test_the_control_file_does_not_import_the_new_module():
    """The red-on-main proof needs the control to run on main: its source
    must stay free of the new module's name (a rename or import creep here
    would silently make the control red on main and gut the proof)."""
    src = (ROOT / "tests" /
           "test_the_control_chain_round_trips_a_goal_on_any_tree.py"
           ).read_text("utf-8")
    assert "handoff_replay" not in src, (
        "the control file must run on main; it may not import the new "
        "measurement module")
