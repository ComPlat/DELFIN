"""A /v1/models entry with a non-dict ``info`` never makes ``resolve`` raise.

``model_capabilities._remember_served`` read ``(info or {}).get("id")``,
which raises ``AttributeError`` when an entry's ``info`` field is a string
or any other non-dict (the sibling readers in ``_discover_openai_models``
guard with ``isinstance(info, dict)``). The exception escaped
``resolve()``, whose contract is "Never raises; degrades to a safe
fallback", and the caller in ``api_client`` caught it into ``_caps = None``
-- the capability record silently disappeared instead of falling back.

Driven through ``resolve``, the product entry point, with a stubbed
``_http_get_json`` -- no network.
"""

from __future__ import annotations

import pytest

from delfin.agent import model_capabilities as MC

URL = "https://example.invalid/v1"


@pytest.fixture(autouse=True)
def _isolate(monkeypatch, tmp_path):
    monkeypatch.setattr(MC, "_CACHE_PATH", tmp_path / "caps_cache.json")
    monkeypatch.setattr(MC, "_disk_loaded", True)   # skip disk load
    monkeypatch.setattr(MC, "_SERVED_CACHE", {})
    monkeypatch.setattr(MC, "_configured_num_ctx_cap", lambda: 32_768)
    MC._CACHE.clear()
    yield
    MC._CACHE.clear()


def test_resolve_returns_the_static_fallback_for_a_non_dict_info(monkeypatch):
    """RED on base: AttributeError ('str' object has no attribute 'get')."""
    monkeypatch.setattr(
        MC, "_http_get_json",
        lambda url, timeout, api_key="": {"data": [
            {"id": "kit.glm-5.3-flash", "info": "weird",
             "max_model_len": 262_144},
        ]},
    )
    caps = MC.resolve("kit", "kit.glm-5.3-flash", URL)
    assert caps is not None
    assert caps.model == "kit.glm-5.3-flash"
    assert caps.context_window > 0


def test_the_non_dict_entry_still_yields_its_served_id(monkeypatch):
    """The fallback id (``entry["id"]``) is still recorded as served, and
    a dict ``info.id`` still wins over it."""
    monkeypatch.setattr(
        MC, "_http_get_json",
        lambda url, timeout, api_key="": {"data": [
            {"id": "alias-glm-5.3-flash", "info": "weird"},
            {"id": "fallback", "info": {"id": "alias-fast"}},
        ]},
    )
    caps = MC.resolve("kit", "kit.glm-5.3-flash", URL)
    assert caps is not None
    served = MC.kit_models_served(URL)
    assert "alias-glm-5.3-flash" in served
    assert "alias-fast" in served
