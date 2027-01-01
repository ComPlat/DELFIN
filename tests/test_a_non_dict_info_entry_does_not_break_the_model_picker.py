"""The model picker survives a /v1/models entry whose ``info`` is not a dict.

``choices._served_models`` read ``(entry.get("info") or {}).get("id")``:
when an entry's ``info`` is a string or any other non-dict, ``.get`` raises
``AttributeError`` out of ``choices()`` -- the same defect #1635 fixed in
``model_capabilities._remember_served`` (whose guard is now
``e.get("info") if isinstance(e.get("info"), dict) else {}``; this file
applies the same one-line guard, not a new helper).

Driven through ``choices()``, the product entry point the session service
dispatches (``worker._m_session_choices``), with the wire stubbed at
``model_capabilities._http_get_json`` -- no network.

RED on the base: AttributeError: 'str' object has no attribute 'get'.
"""

from __future__ import annotations

from delfin.agent import model_capabilities as MC
from delfin.agent.service import choices as CH


class _Client:
    _base_url = "https://example.invalid/v1"
    _api_key = "k"
    model = "kit.some-model"


class _Engine:
    client = _Client()
    provider = "kit"


def test_a_non_dict_info_entry_survives_the_model_choice_list(monkeypatch):
    """A weird entry is skipped-or-fallback'd, never raises; a good entry
    next to it is still offered.  A non-dict ``meta`` is guarded too: the
    entry is still offered with a plain detail, never an AttributeError."""
    monkeypatch.setattr(
        MC, "_http_get_json",
        lambda url, timeout, api_key="": {"data": [
            {"id": "kit.broken-info", "info": "weird"},          # non-dict info
            {"id": "kit.good", "info": {"id": "kit.good-alias",
                                        "meta": {"description": "a model"}}},
            {"id": "kit.broken-meta", "info": {"meta": "not-a-dict"}},
        ]},
    )
    # The picker's own cache must not leak between calls in one session.
    CH._models_cache.clear()
    try:
        out = CH.choices(_Engine(), "model")
    finally:
        CH._models_cache.clear()
    values = [c["value"] for c in out["choices"]]
    assert "kit.good-alias" in values, values
    assert "kit.broken-info" in values, values   # entry["id"] fallback
    # The non-dict ``meta`` entry is offered with its id, never raises.
    assert "kit.broken-meta" in values, values


def test_a_list_info_entry_never_makes_choices_raise(monkeypatch):
    """Only a dict info can carry id/meta; a list raises AttributeError on
    ``.get`` -- the base tree's failure. The fix guards with isinstance."""
    monkeypatch.setattr(
        MC, "_http_get_json",
        lambda url, timeout, api_key="": {"data": [
            {"id": "kit.list-info", "info": ["not", "a", "dict"]},
        ]},
    )
    CH._models_cache.clear()
    try:
        out = CH.choices(_Engine(), "model")
    finally:
        CH._models_cache.clear()
    # No raise: either the fallback id is offered or the entry is skipped.
    assert isinstance(out, dict) and "choices" in out
    assert "kit.list-info" in [c["value"] for c in out["choices"]]