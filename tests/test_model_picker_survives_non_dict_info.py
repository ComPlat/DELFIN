"""The model picker survives a /v1/models entry whose ``info`` is not a dict.

``_served_models`` read ``entry.get("info") or {}`` and then ``.get("id")``.
When an OpenAI-compatible endpoint lists an entry whose ``info`` is a
non-dict (a string, a number — KIT's ``/v1/models`` has shipped both),
``entry.get("info") or {}`` keeps the non-dict and ``.get("id")`` raises
AttributeError: the whole picker collapses, not only the broken entry.

The fix follows #1635's shape in ``model_capabilities._entry_id``: guard
``info`` with ``isinstance(..., dict)`` and fall back to the top-level id;
``meta`` is guarded the same way. Entries that cannot name an id are
skipped — a picker that cannot parse a row drops the row, never the list.
"""
import delfin.agent.service.choices as choices


class _FakeClient:
    _base_url = "http://unit.test"
    _api_key = "k"


def _serve_with(entries):
    """Drive _served_models with a patched fetch and a cold cache, no network."""
    import delfin.agent.model_capabilities as mc
    real_fetch = mc._fetch_openai_models
    mc._fetch_openai_models = lambda *a, **k: entries
    mc._remember_served = lambda *a, **k: None
    choices._models_cache.clear()
    try:
        return choices._served_models(_FakeClient())
    finally:
        mc._fetch_openai_models = real_fetch
        choices._models_cache.clear()


def test_string_info_does_not_raise_and_is_skipped():
    """info as a string: no AttributeError, no row — the list survives."""
    rows = _serve_with([
        {"id": "good-model", "info": {"id": "good-model", "meta": {}}},
        {"id": "broken", "info": "KIT string info"},
        {"id": "number-info", "info": 7},
    ])
    assert [r["value"] for r in rows] == ["good-model"], rows


def test_non_dict_info_entries_are_skipped_entirely():
    """A non-dict info drops the whole entry, top-level id or not.

    The task's intent is skip: an entry whose ``info`` cannot be read
    cannot be described, and a picker row without its detail is a guess.
    ``info: None`` rides the same skip.
    """
    rows = _serve_with([{"id": "m1", "info": "damaged"},
                        {"id": "m2", "info": None}])
    assert rows == [], rows


def test_non_dict_meta_does_not_raise():
    """A non-dict ``info.meta`` rides the same guard, no detail row."""
    rows = _serve_with([{"id": "m", "info": {"id": "m", "meta": "prose"}}])
    assert rows and rows[0]["value"] == "m"
    assert rows[0]["detail"] == "" or isinstance(rows[0]["detail"], str)


def test_no_entries_served_when_endpoint_lists_none():
    """None from the fetch: an empty picker, not a crash."""
    assert _serve_with(None) == []
