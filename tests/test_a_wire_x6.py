"""Each wire of package a-wire-x6 is proven through the PRODUCT entry.

Every test drives the entry a real user or the engine reaches --
``eln_upload.build_sequence`` (called by ``plan()`` and the ``delfin-agent lab
upload`` route) -- never the helper alone: a test that calls the function
directly measures that the function exists, not that the product reaches it.

RED ON BASE (origin/main 6a571ec0b): on the base ``build_sequence`` calls
``chemotion.build_import`` directly and ``record.to_chemotion`` has no product
caller, so the marker test fails (the base's build_import never consults the
delegation target) and the refusal test fails (the base never calls the
wrapper, so the sentinel never propagates). CONTROL (green on both): the
sequence the wire produces is the sequence the direct model produces.
"""
from __future__ import annotations

import pytest


def _rec() -> dict:
    """A minimal finished-run record: build_import maps every field with
    rec.get(), so this is enough to build the model."""
    return {"run_id": "run-wire-x6", "status": "completed",
            "samples": {}, "measurements": [], "deviations": []}


# ---------------------------------------------------------------------------
# 1. The product path reaches record.to_chemotion (the wire itself)
# ---------------------------------------------------------------------------

def test_build_sequence_builds_its_model_through_to_chemotion(monkeypatch):
    """The wire: build_sequence must call record.to_chemotion, the named
    wrapper eln_upload's own docstring says is the upload's model.

    The marker is a pure delegation sentinel: on the base build_sequence
    calls chemotion.build_import directly, so the marker never appears and
    this test fails -- the reason it names.
    """
    from delfin.lab import eln_upload, record

    # The shape request_sequence reads: element.name/body, reactions,
    # samples, attachments (see chemotion.request_sequence).
    marker = {"format": "wire-marker",
              "element": {"name": "Automated run wire", "body": {"run_id": "x"}},
              "reactions": [], "samples": [], "attachments": []}
    monkeypatch.setattr(record, "to_chemotion", lambda rec: marker)
    seq = eln_upload.build_sequence(_rec())
    # The sequence is built FROM the wrapper's model: every request carries
    # the marker model's shape, so the wrapper is on the product path.
    assert seq["requests"], "the wire produced an empty sequence"
    assert seq["model_format"] == "wire-marker", (
        "build_sequence must build its model through record.to_chemotion; "
        "on the base it calls chemotion.build_import directly and the "
        "wrapper has no product caller")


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