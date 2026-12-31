"""The ELN upload's model comes from ``record.to_chemotion``, guarded.

Red on origin/main for two reasons:
- ``build_sequence`` called ``chemotion.build_import`` directly, so a
  patched ``record.to_chemotion`` was never reached (the route test).
- no format guard existed at the wired call, so a thinner model
  (``chemotion-export/0`` -- the defect ``to_chemotion``'s docstring
  records) was silently sequenced (the guard test).

Control: ``model_format`` is ``delfin.lab.chemotion-import/1`` on both --
the model is unchanged on the happy path, only its route and its guard
are new.
"""
import pytest

from delfin.lab import eln_upload
from delfin.lab import record as record_mod
from delfin.lab.chemotion import IMPORT_FORMAT


MINIMAL_REC = {
    "run_id": "r1",
    "started": "2026-12-30T00:00:00Z",
    "ended": "2026-12-30T01:00:00Z",
    "research_plan": {"title": "t"},
    "reaction": {},
    "samples": [],
}


def _patched_model(monkeypatch, format_value):
    """Patch ``record.to_chemotion`` to return a model with a set format."""
    real = record_mod.to_chemotion

    def spy(rec):
        model = real(rec)
        model["format"] = format_value
        return model

    monkeypatch.setattr(record_mod, "to_chemotion", spy)


def test_build_sequence_routes_the_model_through_to_chemotion(monkeypatch):
    calls = []
    real = record_mod.to_chemotion

    def spy(rec):
        calls.append(rec)
        return real(rec)

    monkeypatch.setattr(record_mod, "to_chemotion", spy)
    eln_upload.build_sequence(
        MINIMAL_REC, collection_id=1, server="https://example.invalid")
    assert calls, "build_sequence never called record.to_chemotion"


def test_build_sequence_refuses_a_wrong_format_model(monkeypatch):
    _patched_model(monkeypatch, "chemotion-export/0")
    with pytest.raises(ValueError, match="chemotion-export/0"):
        eln_upload.build_sequence(
            MINIMAL_REC, collection_id=1, server="https://example.invalid")


def test_build_sequence_accepts_the_import_format(monkeypatch):
    _patched_model(monkeypatch, IMPORT_FORMAT)
    out = eln_upload.build_sequence(
        MINIMAL_REC, collection_id=1, server="https://example.invalid")
    assert out["model_format"] == IMPORT_FORMAT
