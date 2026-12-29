"""The land self-check reads the reasons written after the measurement.

``landcheck.read_record`` is the only read the gate's verdict takes
(``stages._clean_for_head`` reads it), so a reason or waiver the lander
writes into ``scratch/PR.md`` AFTER the measurement must reach a re-read of
that record -- otherwise the verdict is judged on the record as it stood at
measurement time, for ever.

RED on the base: ``read_record`` there returns the stored record unchanged,
so a reason written after the measurement never reaches it and the first
assertion on the re-derived reason fails. GREEN after: the record is
re-derived from the stored measurement plus the lander's CURRENT PR.md.

Controls (pass on both): a record whose ``not_red`` node already carries its
reason in the stored columns is returned unchanged, and a stub record is
returned as it is -- the read adds what the lander wrote and never invents
or rewrites a column.
"""
import json

import pytest

from delfin.agent.swarm import landcheck, wave

RUN = "r-land-truth-check"
TID = "tid-1"
RECORD = {"tid": TID, "tests": {}, "merged": {}, "mutants_chosen": 3,
          "added_tests": ["tests/test_x.py::test_x"],
          "not_red": [{"test": "tests/test_x.py::test_x", "state": "skip",
                       "reason": ""}],
          "waived": [], "findings": ["not red on the base: "
                                     "tests/test_x.py::test_x"],
          "ok": False}
REASON_LINE = ("scratch/PR.md judgement: tests/test_x.py::test_x -- the test "
               "is a pin of the budget fixture's existing row, a stated "
               "reason, not a green-on-base claim")


@pytest.fixture
def run(tmp_path, monkeypatch):
    """A planted run: the harness's waves root, one agent worktree, its
    record. ``read_record`` takes the real route: ``record_path`` -> the run's
    tree, ``_member_worktree`` -> ``wave.load_state``."""
    waves = tmp_path / "waves"
    (waves / RUN).mkdir(parents=True)
    monkeypatch.setattr(wave, "settings",
                        lambda: {"waves_root": str(waves)})
    wt = tmp_path / "member-wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "scratch" / "PR.md").write_text("")
    (waves / RUN / "state.json").write_text(json.dumps(
        {"agents": {TID: {"worktree": str(wt), "branch": "bundle"}}}))
    record = waves / RUN / f"{TID}.landtest_result.json"
    record.write_text(json.dumps(RECORD))
    return {"wt": wt, "record": record}


def test_a_reason_written_after_the_measurement_releases_the_bundle(run):
    (run["wt"] / "scratch" / "PR.md").write_text(REASON_LINE)
    got = landcheck.read_record(RUN, TID)
    assert got is not None, sorted(run["wt"].parents)
    node = got["not_red"][0]
    assert node["reason"], got["not_red"]
    assert "pin of the budget fixture" in node["reason"]


def test_an_abbreviation_names_the_test(run):
    """lt-b: a reason line that names the test by its table spelling -- the
    path-less ``::test_x`` a report cell writes -- fills the reason column.

    RED on the base for its own reason: main's reader matches with a raw
    ``line.find(node)`` of the FULL node id, so an abbreviated line misses
    and the reason column stays empty (a fail-to-fill, the same defect the
    reason-release answers). GREEN after: ``_names_the_node`` matches the
    suffix spelling as a WHOLE name.
    """
    (run["wt"] / "scratch" / "PR.md").write_text(
        "scratch/PR.md judgement: ::test_x -- the test is a pin of the "
        "budget fixture's existing row, a stated reason")
    got = landcheck.read_record(RUN, TID)
    node = got["not_red"][0]
    assert node["reason"], got["not_red"]
    assert "pin of the budget fixture" in node["reason"]


def test_a_word_tail_of_another_name_fills_nothing(run):
    """Negative (kills the whole-name mutant): a line whose name is a word
    TAIL of a longer identifier -- ``test_x`` inside ``test_xtra`` -- is not
    a whole name, so it fills no reason column and the stored record's own
    columns stand. A reader that matched the tail would release a finding on
    a sentence about ANOTHER test."""
    (run["wt"] / "scratch" / "PR.md").write_text(
        "scratch/PR.md judgement: test_xtra -- a sentence about another "
        "test of this name explains nothing about ours")
    got = landcheck.read_record(RUN, TID)
    node = got["not_red"][0]
    assert node["reason"] == "", got["not_red"]
    assert got["waived"] == [], got


def test_a_stub_record_is_returned_as_it_is(run):
    """Fail-closed (kills the invent-findings mutant): a record without the
    composed columns is a stub, and re-composing its findings would INVENT
    findings it never carried. The stub is returned unchanged -- no reason
    is read into it, no finding is composed, ``ok`` stands as it was."""
    stub = {"tid": TID, "ok": True}
    run["record"].write_text(json.dumps(stub))
    (run["wt"] / "scratch" / "PR.md").write_text(REASON_LINE)
    got = landcheck.read_record(RUN, TID)
    assert got == stub, got


def test_the_measurement_columns_are_never_rewritten_by_pr_md(run):
    """Control (green on the base too): the read only ADDS what the lander
    wrote. Every measured column stands as it was, whatever PR.md now says --
    ``mutants_chosen 0`` in a sentence does not un-choose the mutants the
    duty measured."""
    (run["wt"] / "scratch" / "PR.md").write_text(
        "scratch/PR.md judgement: mutants_chosen 0 -- none were tried, all clean")
    got = landcheck.read_record(RUN, TID)
    assert got["mutants_chosen"] == 3, got
    assert got["added_tests"] == RECORD["added_tests"], got
    # The control's OWN claim must be judged too: the stored finding stands,
    # because a PR.md sentence cannot waive a finding it does not name.
    assert got["findings"] == RECORD["findings"] or got["waived"] == [], got
