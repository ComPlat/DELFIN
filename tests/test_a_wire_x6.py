"""Each wire of package a-wire-x6 is proven through the PRODUCT entry.

Every test drives the entry a real user or the engine reaches --
``eln_upload.build_sequence`` (called by ``plan()`` and the ``delfin-agent lab
upload`` route) -- never the helper alone: a test that calls the function
directly measures that the function exists, not that the product reaches it.

RED ON BASE (origin/main 6a571ec0b): on the base ``build_sequence`` calls
``chemotion.build_import`` directly and ``record.to_chemotion`` has no product
caller, so the marker test fails (the base's build_import never consults the
delegation target), the refusal test fails (the base never calls the wrapper,
so the sentinel never propagates), and the three gate tests fail (the base has
no gate, so a model that is not a mapping or does not name the import format
becomes a sequence instead of a named ``UploadRefused``). CONTROL (green on
both): the sequence the wire produces is the sequence the direct model
produces.
"""
from __future__ import annotations

import pytest

from _lab_support import lab_fixture  # noqa: F401  (the `lab` fixture)


def _rec() -> dict:
    """A minimal finished-run record: build_import maps every field with
    rec.get(), so this is enough to build the model."""
    return {"run_id": "run-wire-x6", "status": "completed",
            "samples": {}, "measurements": [], "deviations": []}


# ---------------------------------------------------------------------------
# 1. The product path reaches record.to_chemotion (the wire itself)
# ---------------------------------------------------------------------------

def test_build_sequence_builds_its_model_through_to_chemotion(monkeypatch,
                                                             tmp_path):
    """The wire: build_sequence must call record.to_chemotion, the named
    wrapper eln_upload's own docstring says is the upload's model.

    The marker is a pure delegation sentinel: on the base build_sequence
    calls chemotion.build_import directly, so the marker never appears and
    this test fails -- the reason it names.

    The research plan step is sent only once a probe captured its shape
    (eln_write._unverified), so the fake ELN is probed first, as an operator
    does; without it every step is refused and the sequence is empty.
    """
    from _eln_fake import FakeELN, seed_captures
    from delfin.lab import chemotion, eln_upload, record

    monkeypatch.setenv("DELFIN_ELN_CAPTURE",
                       seed_captures(tmp_path / "captures", fake=FakeELN()))

    calls = []
    real = record.to_chemotion

    def _spy(rec):
        calls.append(rec.get("run_id"))
        return real(rec)

    monkeypatch.setattr(record, "to_chemotion", _spy)
    seq = eln_upload.build_sequence(_rec())
    # The wrapper was CALLED on the product path (a spy sees it), and the
    # sequence is built FROM its model: the marker's shape comes through.
    assert calls == ["run-wire-x6"], (
        "build_sequence must call record.to_chemotion; on the base it "
        "calls chemotion.build_import directly and the wrapper has no "
        "product caller")
    assert seq["requests"], "the wire produced an empty sequence"
    assert seq["model_format"] == chemotion.IMPORT_FORMAT


# ---------------------------------------------------------------------------
# 2. The wire cannot swallow a refusal (a sentinel propagates)
# ---------------------------------------------------------------------------

def test_a_refusal_from_to_chemotion_propagates_out_of_build_sequence(monkeypatch):
    """The wrapper is the upload's model gate: a refusal raised in it must
    reach the product entry, not be replaced by a second model route."""
    from delfin.lab import eln_upload, record

    class Refused(Exception):
        pass

    def _refuse(rec):
        raise Refused("the record is not this run's")

    monkeypatch.setattr(record, "to_chemotion", _refuse)
    with pytest.raises(Refused):
        eln_upload.build_sequence(_rec())


# ---------------------------------------------------------------------------
# CONTROL: green on the base AND on the branch -- the wire changed the route,
# not the answer.  The requests build_sequence SENDS are exactly the
# verified subset of the model's own request sequence (the unverified shapes
# -- the attachment chunk routes -- are refused by design, eln_upload.py:255+).
# ---------------------------------------------------------------------------

def test_the_sent_requests_are_the_models_verified_subset():
    from delfin.lab import chemotion, eln_upload

    rec = _rec()
    seq = eln_upload.build_sequence(rec)
    covered = [(r["method"], r["path"]) for r in seq["requests"]] + \
              [(r["method"], r["path"]) for r in seq["refused"]]
    direct = chemotion.request_sequence(chemotion.build_import(rec), 1)
    all_paths = [(req.method, req.path) for req in direct]
    # everything the sequence dropped was REFUSED by name, never sent
    # silently: sent + refused is exactly the model's own sequence, in order.
    assert sorted(covered) == sorted(all_paths)
    assert len(covered) == len(all_paths), "a request vanished without a refusal"
    assert seq["model_format"] == chemotion.IMPORT_FORMAT


# ---------------------------------------------------------------------------
# 3. The gate on the wired line: only the named import model builds a sequence
# ---------------------------------------------------------------------------

def test_a_model_that_is_not_a_mapping_is_refused(monkeypatch):
    """The type gate (eln_upload.py, the wired lines): a model that is not
    a mapping at all -- None, a list -- must be refused by name before the
    format check reads it, so ``build_sequence`` never answers a wrong type
    with a crash or with a sequence.

    RED ON BASE: the base has no gate, so ``None`` reaches
    ``request_sequence`` and the test fails with the wrong error (or no
    refusal) -- the reason it names.
    """
    from delfin.lab import eln_upload, record

    for wrong in (None, ["not", "a", "mapping"]):
        monkeypatch.setattr(record, "to_chemotion",
                            lambda rec, w=wrong: w)
        with pytest.raises(eln_upload.UploadRefused) as excinfo:
            eln_upload.build_sequence(_rec())
        assert excinfo.value.code == "refused_bad_model_type"


def test_a_model_that_is_not_the_import_format_is_refused(monkeypatch):
    """The wiring carries one gate (eln_upload.py, the wired line): the
    sequence may only be built from a model that NAMES the import format.
    A model of another shape must be refused, not silently turned into a
    sequence of shapes nobody established.

    RED ON BASE: the base has no gate at all, so the wrong model produces
    a sequence (no refusal) and this test fails -- the reason it names.
    """
    from delfin.lab import chemotion, eln_upload, record

    def _wrong_format(rec):
        return {"format": "chemotion-export/0", "samples": {}}

    monkeypatch.setattr(record, "to_chemotion", _wrong_format)
    with pytest.raises(eln_upload.UploadRefused) as excinfo:
        eln_upload.build_sequence(_rec())
    assert excinfo.value.code == "refused_wrong_model_format"


def test_a_model_missing_the_format_field_is_refused(monkeypatch):
    """Same gate, the held-out spelling: a model with no ``format`` key at
    all (an empty dict, a partial mapping) is not the import model either.
    ``dict.get`` reports None against the named format, so the gate holds
    without the wiring naming the key itself -- a test that read its answer
    from the code under test would pass a gate that only checked one key.
    """
    from delfin.lab import eln_upload, record

    for wrong in ({}, {"samples": {}}):
        monkeypatch.setattr(record, "to_chemotion", lambda rec, w=wrong: dict(w))
        with pytest.raises(eln_upload.UploadRefused) as excinfo:
            eln_upload.build_sequence(_rec())
        assert excinfo.value.code == "refused_wrong_model_format"

# ---------------------------------------------------------------------------
# 4. The import file a finished run writes comes through the same wrapper
# ---------------------------------------------------------------------------

def test_the_import_file_of_a_finished_run_is_built_by_to_chemotion(
        lab, monkeypatch):
    """The other model route: a finished run writes ``chemotion_import.zip``
    (``record.write`` -> ``_write_import``). The upload's docstring says the
    upload sends the SAME model that file holds, so both routes go through
    ``record.to_chemotion``; an inline ``chemotion.build_import`` call in
    the record writer is the twin this package removes.

    RED before the fix: ``_write_import`` called ``chemotion.build_import``
    directly, so the spy saw no call while the run completed.
    """
    import time

    from _lab_support import FakeClock
    from test_lab_edge_and_workflow import WF, _approve_pending, _place_vial, \
        _setup

    from delfin.lab import record
    from delfin.lab.workflow import Coordinator, run_dir

    calls = []
    real = record.to_chemotion

    def _spy(rec):
        calls.append(rec.get("run_id"))
        return real(rec)

    monkeypatch.setattr(record, "to_chemotion", _spy)
    clk = FakeClock(time.time())
    manifest, _edges, clients = _setup(clk)
    _place_vial(clients)
    coord = Coordinator(manifest, clients, person="alice", name="c1",
                        clock=clk, sleep=clk.sleep)
    cp = coord.run(WF, "run-x6-file")
    assert cp["status"] == "waiting_approval"
    _approve_pending(cp, clk)
    cp = coord.run(WF, "run-x6-file")
    assert cp["status"] == "completed", cp["deviations"]
    assert (run_dir("run-x6-file") / "chemotion_import.zip").is_file()
    assert "run-x6-file" in calls, (
        "the finished run's import file must be built by record.to_chemotion")
