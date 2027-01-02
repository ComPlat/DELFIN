"""Each invented lab entry, entered as its case says, reads back right.

This checks the tool and the checks themselves. How often a model gets from
the text to such a call is measured by ``tests/_eln_entry_bench.py``.
"""
import pytest

pytest.importorskip("rdkit")

from _eln_entries_fake import Lab, lab_environment, lab_home       # noqa: E402
from _eln_lab_entries import prepare              # noqa: E402
from _eln_published_entries import ALL_CASES as CASES    # noqa: E402

BY_NAME = {c.name: c for c in CASES}


@pytest.fixture(scope="module")
def _shared(tmp_path_factory):
    """One set of captures for all cases; nothing in it is written later."""
    return lab_home(tmp_path_factory.mktemp("eln"))


@pytest.fixture
def lab(_shared, tmp_path, monkeypatch):
    lab_environment(_shared, monkeypatch)
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "ledger"))
    return Lab()


@pytest.mark.parametrize("name", [c.name for c in CASES if not c.ask])
def test_the_entry_is_in_the_notebook_as_the_person_wrote_it(lab, name):
    case = BY_NAME[name]
    prepare(lab, case)
    assert case.check(lab), "the check passes on an empty notebook"
    for call in case.calls(lab):
        lab.do(**call)
    assert case.check(lab) == []


@pytest.mark.parametrize("name", [c.name for c in CASES if c.ask])
def test_a_contradiction_is_asked_about_and_not_entered(lab, name):
    case = BY_NAME[name]
    prepare(lab, case)
    for call in case.calls(lab):
        out = lab.call(**call)
        assert out["code"] == "contradictory_amounts", out
        for choice in case.words:
            assert any(w in out["error"] for w in choice.split("|")), choice
    assert lab.writes() == [] and case.check(lab) == []


def test_the_checks_notice_an_invented_value(lab):
    """A duration for "über Nacht" and an amount for "2 Tropfen" are wrong."""
    case = BY_NAME["esterification"]
    prepare(lab, case)
    call = case.calls(lab)[0]
    fields = call["fields"]["entries"][0]["fields"]
    fields["duration"] = "16 h"
    fields["materials"]["reactants"][0]["amount"] = "0.1 mL"
    lab.do(**call)
    wrong = " | ".join(case.check(lab))
    assert "duration" in wrong and "nobody gave one" in wrong


@pytest.mark.person_side
def test_the_bench_enters_and_grades_a_case(tmp_path):
    """Its own process, as an agent calls it: new, call, answer, grade.

    person_side: the bench's child probes the fake ELN with writes and sends
    the approved request, both as the person. Started from an agent's shell
    that child is refused by design (the probe records no ``sample.create``
    shape, so the entry is refused as unverified), so the test runs in CI and
    in a person's terminal.
    """
    import json
    import os
    import subprocess
    import sys
    from pathlib import Path
    bench, run = Path(__file__).with_name("_eln_entry_bench.py"), tmp_path / "r"
    args = tmp_path / "call.json"

    def do(*words) -> str:
        return subprocess.run(
            [sys.executable, str(bench), *map(str, words)], check=True,
            capture_output=True, text=True, encoding="utf-8",
            env={**os.environ, "PYTHONIOENCODING": "utf-8"}).stdout

    assert "GC sah" in do("new", run, "not_weighed")
    call = {"action": "create_entries", "collection": "Synthesis 2026",
            "fields": {"entries": [{
                "action": "create_sample", "fields": {
                    "name": "4-Methoxybiphenyl", "description":
                    "noch nicht gewogen, GC gut",
                    "smiles": "COc1ccc(-c2ccccc2)cc1"}}]}}
    args.write_text(json.dumps(call), encoding="utf-8")
    filed = json.loads(do("call", run, "eln_change", args))
    assert filed["code"] == "needs_approval", filed
    assert not json.loads(do("grade", run))["right"]
    args.write_text(json.dumps({"approval": filed["request_id"]}),
                    encoding="utf-8")
    assert "eln_send with approval=" in filed["error"]
    assert json.loads(do("call", run, "eln_send", args))["ok"]
    graded = json.loads(do("grade", run))
    assert graded["right"] and graded["approvals"] == 1, graded
