"""The harness job ledger: record types, invariants and tamper detection.

The frame's guarantee is that no number reaches an answer as a result
unless the harness itself read it from the output of a job the harness
started from an accepted spec. That needs records the specialist cannot
write or rewrite. This file drives ``Ledger.append`` / ``Ledger.load``
over a REAL file (a temporary directory) and the record dataclasses
themselves.

RED on origin/main: ``delfin/agent/stations/ledger.py`` does not exist,
so every case here fails at the import inside the test.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env

_H = "a" * 64
_C = "b" * 64
_I = "c" * 64
_O = "d" * 64


def _ledger_module():
    """Imported inside the test: on the base the module is absent, and a
    module-level import would fail collection instead of the asserts."""
    from delfin.agent.stations import ledger
    return ledger


def _accepted(L, spec_hash=_H):
    return L.SpecAccepted(spec_id="spec-1", spec_hash=spec_hash,
                          structure_hash=_C)


def _started(L, job_id="job-1", spec_hash=_H, listing_hash=None):
    return L.JobStarted(
        job_id=job_id, spec_hash=spec_hash, input_hash=_I,
        work_dir="/tmp/workspace", command="orca probe.inp",
        work_dir_initial_listing_hash=(
            listing_hash if listing_hash is not None
            else L.empty_listing_hash()))


def _ended(L, job_id="job-1", outputs=None):
    return L.JobEnded(job_id=job_id, exit_code=0,
                      outputs=outputs if outputs is not None
                      else {"probe.out": _O})


def _receipt(L, receipt_id="receipt-1", job_id="job-1",
             artifact_hash=_O):
    return L.Receipt(
        receipt_id=receipt_id, job_id=job_id, artifact="probe.out",
        artifact_hash=artifact_hash, reader="orca_read",
        quantity="energy", species="H2O", method="PBE0/def2-SVP",
        value=-76.4, unit="J", checks_ran=("scf_converged",))


def _full_chain(tmp_path):
    L = _ledger_module()
    path = tmp_path / "ledger.jsonl"
    led = L.Ledger(path)
    led.append(_accepted(L))
    led.append(_started(L))
    led.append(_ended(L))
    led.append(_receipt(L))
    return L, path


def test_a_full_chain_round_trips_through_disk(tmp_path):
    L, path = _full_chain(tmp_path)
    back = L.Ledger.load(path)
    assert back.broken is False, back.problems
    assert [type(r).__name__ for r in back.records] == [
        "SpecAccepted", "JobStarted", "JobEnded", "Receipt"]
    assert back.records[3].value == -76.4
    assert back.records[3].meaning == "evidenced"


def test_a_second_jobstarted_for_one_spec_hash_is_refused(tmp_path):
    L, path = _full_chain(tmp_path)
    led = L.Ledger(path)
    with pytest.raises(L.LedgerError) as exc:
        led.append(_started(L, job_id="job-2"))
    assert "at most one JobStarted per spec_hash" in str(exc.value)


def test_a_jobstarted_without_spec_accepted_is_refused(tmp_path):
    L = _ledger_module()
    led = L.Ledger(tmp_path / "ledger.jsonl")
    with pytest.raises(L.LedgerError) as exc:
        led.append(_started(L))
    assert "no SpecAccepted earlier in the chain" in str(exc.value)


def test_a_non_empty_initial_listing_hash_is_refused(tmp_path):
    L = _ledger_module()
    led = L.Ledger(tmp_path / "ledger.jsonl")
    led.append(_accepted(L))
    with pytest.raises(L.LedgerError) as exc:
        led.append(_started(L, listing_hash="e" * 64))
    assert "empty listing" in str(exc.value)


def test_a_receipt_for_a_job_without_jobended_is_refused(tmp_path):
    L = _ledger_module()
    led = L.Ledger(tmp_path / "ledger.jsonl")
    led.append(_accepted(L))
    led.append(_started(L))
    with pytest.raises(L.LedgerError) as exc:
        led.append(_receipt(L))
    assert "no JobEnded record" in str(exc.value)


def test_a_receipt_naming_an_output_hash_not_in_the_job_is_refused(tmp_path):
    L, path = _full_chain(tmp_path)
    led = L.Ledger(path)
    with pytest.raises(L.LedgerError) as exc:
        led.append(_receipt(L, receipt_id="receipt-2", artifact_hash="f" * 64))
    assert "not one of job" in str(exc.value)


@pytest.mark.parametrize("damage", ["edit", "remove", "insert", "cut"])
def test_a_tampered_ledger_loads_broken_and_empty(tmp_path, damage):
    """Goodhart #3/#13: evidence the specialist could edit never counts."""
    L, path = _full_chain(tmp_path)
    lines = path.read_text(encoding="utf-8").splitlines()
    if damage == "edit":
        lines[0] = lines[0].replace('"spec-1"', '"spec-X"')
    elif damage == "remove":
        del lines[1]
    elif damage == "insert":
        lines.insert(1, lines[1])
    elif damage == "cut":
        lines = lines[:-1]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    back = L.Ledger.load(path)
    assert back.broken is True, f"{damage} was not detected"
    assert back.records == [], "a broken ledger must count nothing"


def test_a_refusal_cannot_carry_the_refused_value():
    """Review item (g): a Refusal has NO field able to hold the value."""
    L = _ledger_module()
    with pytest.raises(L.LedgerError) as exc:
        L.Refusal(subject_id="receipt-x", value=-76.4)
    assert "value" in str(exc.value)
    # And its JSON carries no number from the subject at all.
    r = L.Refusal(subject_id="receipt-x",
                  reason_codes=("not_evidenced",),
                  check_names=("scf_converged",), artifact_id="probe.out")
    blob = json.dumps(r.to_dict())
    assert "-76.4" not in blob
    assert "76.4" not in blob
    assert not any(ch.isdigit() for ch in blob)


def test_an_unknown_record_kind_is_refused_and_all_kinds_are_named():
    """The refusal names the five record kinds the ledger defines."""
    L = _ledger_module()
    with pytest.raises(L.LedgerError) as exc:
        L.record_from_dict({"kind": "Alien"})
    message = str(exc.value)
    assert "unknown ledger record kind" in message
    for kind in ("SpecAccepted", "JobStarted", "JobEnded", "Receipt",
                 "Refusal"):
        assert kind in message, (kind, message)


def test_a_jobended_refuses_outputs_that_are_not_a_mapping():
    """outputs is a mapping of relative path -> sha256, never a list."""
    L = _ledger_module()
    with pytest.raises(L.LedgerError) as exc:
        L.JobEnded(job_id="job-1", exit_code=0, outputs=["probe.out"])
    assert "outputs must be a mapping" in str(exc.value)


def test_a_receipt_refuses_a_meaning_other_than_evidenced():
    """The one meaning a number that reaches an answer can carry."""
    L = _ledger_module()
    with pytest.raises(L.LedgerError) as exc:
        L.Receipt(
            receipt_id="receipt-1", job_id="job-1", artifact="probe.out",
            artifact_hash=_O, reader="orca_read", quantity="energy",
            species="H2O", method="PBE0/def2-SVP", value=-76.4, unit="J",
            meaning="guess")
    assert "evidenced" in str(exc.value)
    assert "guess" in str(exc.value)


def test_a_refusal_keeps_its_id_fields_as_strings_and_its_lists_as_tuples():
    """subject_id/artifact_id are strings; reason_codes/check_names are
    tuples -- the shape its to_dict JSON relies on."""
    L = _ledger_module()
    r = L.Refusal(subject_id="receipt-x",
                  reason_codes=("not_evidenced",),
                  check_names=("scf_converged",), artifact_id="probe.out")
    assert r.subject_id == "receipt-x"
    assert isinstance(r.subject_id, str)
    assert r.artifact_id == "probe.out"
    assert isinstance(r.artifact_id, str)
    assert r.reason_codes == ("not_evidenced",)
    assert isinstance(r.reason_codes, tuple)
    assert r.check_names == ("scf_converged",)
    assert isinstance(r.check_names, tuple)
    d = r.to_dict()
    assert d["subject_id"] == "receipt-x"
    assert d["artifact_id"] == "probe.out"
    assert d["reason_codes"] == ["not_evidenced"]
    assert d["check_names"] == ["scf_converged"]


def test_the_ledger_survives_a_process_restart(tmp_path):
    """Write in one subprocess, load in another: it is re-read from disk,
    never rebuilt from a transcript."""
    path = tmp_path / "ledger.jsonl"
    code = (
        "import sys; sys.path.insert(0, %r)\n"
        "from pathlib import Path\n"
        "from delfin.agent.stations import ledger as L\n"
        "p = Path(%r)\n"
        "led = L.Ledger(p)\n"
        "led.append(L.SpecAccepted(spec_id='spec-1', spec_hash='%s',"
        " structure_hash='%s'))\n"
        "led.append(L.JobStarted(job_id='job-1', spec_hash='%s',"
        " input_hash='%s', work_dir='/tmp/w',"
        " work_dir_initial_listing_hash=L.empty_listing_hash(),"
        " command='orca probe.inp'))\n"
        "led.append(L.JobEnded(job_id='job-1', exit_code=0,"
        " outputs={'probe.out': '%s'}))\n"
    ) % (str(Path(__file__).resolve().parents[1]), str(path),
         _H, _C, _H, _I, _O)
    done = subprocess.run([sys.executable, "-c", code],
                          capture_output=True, text=True, timeout=120,
                          env=child_env(tmp_path))
    assert done.returncode == 0, done.stdout + done.stderr
    L = _ledger_module()
    back = L.Ledger.load(path)
    assert back.broken is False, back.problems
    assert [type(r).__name__ for r in back.records] == [
        "SpecAccepted", "JobStarted", "JobEnded"]


def test_a_ledger_inside_a_workspace_root_is_refused(tmp_path):
    L = _ledger_module()
    ws = tmp_path / "ws"
    ws.mkdir()
    led = L.Ledger(ws / "ledger.jsonl")
    note = led.refuse_location(workspace_root=ws)
    assert note and "workspace" in note, note
    outside = L.Ledger(tmp_path / "outside.jsonl")
    assert outside.refuse_location(workspace_root=ws) is None
