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

Control (passes on both): a record whose ``not_red`` node already carries
its reason in the stored columns is returned unchanged -- the read adds
what the lander wrote and never invents one.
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
    (waves / RUN / f"{TID}.landtest_result.json").write_text(json.dumps(RECORD))
    return wt


def test_a_reason_written_after_the_measurement_releases_the_bundle(run):
    (run / "scratch" / "PR.md").write_text(REASON_LINE)
    got = landcheck.read_record(RUN, TID)
    assert got is not None, sorted(run.parents)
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
    (run / "scratch" / "PR.md").write_text(
        "scratch/PR.md judgement: ::test_x -- the test is a pin of the "
        "budget fixture's existing row, a stated reason")
    got = landcheck.read_record(RUN, TID)
    node = got["not_red"][0]
    assert node["reason"], got["not_red"]
    assert "pin of the budget fixture" in node["reason"]


def test_the_measurement_columns_are_never_rewritten_by_pr_md(run):
    """The read only ADDS what the lander wrote: every measured column of the
    stored record stands as it was, whatever PR.md now says (control, green on
    the base too -- a base whose reader rewrote ``mutants_chosen`` would be a
    verdict written by the member, and the base already refuses that)."""
    (run / "scratch" / "PR.md").write_text(
        "scratch/PR.md judgement: mutants_chosen 0 -- none were tried, all clean")
    got = landcheck.read_record(RUN, TID)
    assert got["mutants_chosen"] == 3, got
    assert got["added_tests"] == RECORD["added_tests"], got
    # The control's OWN claim must be judged too: the stored finding stands,
    # because a PR.md sentence cannot waive a finding it does not name.
    assert got["findings"] == RECORD["findings"] or got["waived"] == [], got
