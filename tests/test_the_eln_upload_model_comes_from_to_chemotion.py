"""The ELN upload's model comes from ``record.to_chemotion``, not a twin.

Red on origin/main: ``build_sequence`` called ``chemotion.build_import``
directly, so ``record.to_chemotion`` had no product caller (the ledger's
point for ``delfin/lab/record.py:91``). The spy below proves the call goes
through ``to_chemotion`` now. Control: ``build_sequence`` still returns the
same ``model_format`` on both — the model is unchanged, only its route.
"""
from delfin.lab import eln_upload
from delfin.lab import record as record_mod


MINIMAL_REC = {
    "run_id": "r1",
    "started": "2026-12-30T00:00:00Z",
    "ended": "2026-12-30T01:00:00Z",
    "research_plan": {"title": "t"},
    "reaction": {},
    "samples": [],
}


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


def test_build_sequence_model_format_is_unchanged():
    out = eln_upload.build_sequence(
        MINIMAL_REC, collection_id=1, server="https://example.invalid")
    assert out.get("model_format") == "delfin.lab.chemotion-import/1"
    assert "requests" in out and "refused" in out
