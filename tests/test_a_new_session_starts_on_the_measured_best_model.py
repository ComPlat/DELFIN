"""A KIT or Blablador session nobody chose a model for runs the measured best.

2026-12-03: the dashboard had no Blablador default, so the selector took
whichever id of the live listing sorted first -- ``01 - GPT-OSS-120b``, a
model nobody had measured for the agent. Offline it offered the Claude list,
which a Blablador key cannot run, and a client built without a model fell to
the OpenAI client's own default. People who do not know the models take what
the selector shows, so what it shows has to be the measured best.
"""

from __future__ import annotations

import io
import json
import urllib.request

import ipywidgets as widgets
import pytest

from delfin.agent import api_client as A
from delfin.agent import model_capabilities as mc
from delfin.dashboard import tab_agent as T
from delfin.dashboard.context import DashboardContext

RANKED = mc.MODEL_PREFERENCE_BY_PROVIDER["blablador"]
# The live listing's shape: numbered display ids sort before every alias.
LISTING = ["01 - GPT-OSS-120b - an open model", "alias-fast", "alias-eve",
           RANKED[1], RANKED[0], "zz-unranked"]


def test_the_first_ranked_model_the_listing_serves_is_chosen():
    assert mc.best_model("blablador", LISTING) == RANKED[0]
    assert mc.best_model("blablador", [m for m in LISTING if m != RANKED[0]]) \
        == RANKED[1]


def test_an_unreadable_listing_gives_the_ranking_head_not_nothing(monkeypatch):
    monkeypatch.setattr(mc, "kit_models_served", lambda *a, **k: set())
    assert mc.best_model("blablador") == RANKED[0]
    assert mc.best_model("kit") == mc._KIT_PREFERENCE[0]


def test_a_provider_without_a_ranking_keeps_its_own_default():
    assert mc.best_model("openai", ["gpt-5.4"]) == ""
    assert mc.best_model("claude") == ""


@pytest.mark.parametrize("provider", ["blablador", "kit"])
def test_a_client_built_without_a_model_runs_the_best(monkeypatch, provider):
    monkeypatch.setattr(mc, "kit_models_served", lambda *a, **k: set())
    client = A.create_client(backend="api", provider=provider,
                             api_key="test-key", model="")
    assert client.model == mc.MODEL_PREFERENCE_BY_PROVIDER[provider][0]


# -- through the dashboard ---------------------------------------------------

class _Reply(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def _walk(w):
    yield w
    for c in getattr(w, "children", ()) or ():
        yield from _walk(c)


def _dropdown(widget, description):
    found = [w for w in _walk(widget) if isinstance(w, widgets.Dropdown)
             and w.description == description]
    assert len(found) == 1, [w.description for w in _walk(widget)
                             if isinstance(w, widgets.Dropdown)]
    return found[0]


def _tab(tmp_path, monkeypatch, *, served, saved=None,
         keys=("BLABLADOR_API_KEY",), switch=True):
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    for name in ("ANTHROPIC_API_KEY", "OPENAI_API_KEY", "KIT_TOOLBOX_API_KEY",
                 "BLABLADOR_API_KEY", "DELFIN_SETTINGS_DEFAULTS"):
        monkeypatch.delenv(name, raising=False)
    for name in keys:
        monkeypatch.setenv(name, "test-key")
    if saved is not None:
        (tmp_path / "home" / ".delfin_settings.json").write_text(
            json.dumps({"agent": saved}))

    def _urlopen(req, *a, **k):
        url = req.full_url if hasattr(req, "full_url") else str(req)
        if served is None or not url.startswith(mc._BLABLADOR_BASE_URL):
            raise OSError("offline in this test")
        return _Reply(json.dumps({"data": [{"id": m} for m in served]}).encode())

    monkeypatch.setattr(urllib.request, "urlopen", _urlopen)
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           agent_dir=tmp_path / "agent_workspace",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script: None
    widget, _refs = T.create_tab(ctx)
    provider = _dropdown(widget, "Provider:")
    if switch and provider.value != "blablador":
        provider.value = "blablador"
    if not switch:
        return provider, _dropdown(widget, "Model:")
    return _dropdown(widget, "Model:")


def test_the_dashboard_selects_the_best_and_marks_three_tiers(tmp_path,
                                                             monkeypatch):
    """Best first as "★ … (recommended)", the rest of the measured ranking
    next as "✓ …" in ranking order, unmeasured ids last and unmarked."""
    model = _tab(tmp_path, monkeypatch, served=LISTING)
    assert model.value == RANKED[0]
    labels = [lbl for lbl, _ in model.options]
    values = [v for _, v in model.options]
    assert values[:2] == [RANKED[0], RANKED[1]]
    assert labels[0].startswith("★ ") and labels[0].endswith("(recommended)")
    assert labels[1].startswith("✓ ")
    assert sum("(recommended)" in lbl for lbl in labels) == 1
    unranked = [lbl for lbl, v in model.options if v not in RANKED]
    assert unranked and not any(lbl[:2] in ("★ ", "✓ ") for lbl in unranked)
    assert "01 - GPT-OSS-120b - an open model" in values   # still offered


def test_offline_the_dashboard_offers_the_ranking_not_the_claude_list(
        tmp_path, monkeypatch):
    model = _tab(tmp_path, monkeypatch, served=None)
    assert [v for _, v in model.options] == list(RANKED)
    assert model.value == RANKED[0]
    assert model.options[0][0].startswith("★ ")
    assert all(lbl.startswith("✓ ") for lbl, _ in model.options[1:])


def test_a_saved_choice_wins_over_the_recommendation(tmp_path, monkeypatch):
    """The ranking fills an empty choice; it never replaces one the person
    saved -- even when the saved model is not the ranking's head."""
    provider, model = _tab(tmp_path, monkeypatch, served=LISTING,
                           saved={"provider": "blablador", "model": RANKED[1]},
                           switch=False)
    assert provider.value == "blablador"
    assert model.value == RANKED[1]


def test_a_saved_blablador_provider_is_restored_beside_a_kit_key(
        tmp_path, monkeypatch):
    """With a KIT and a Blablador key, a saved Blablador choice used to
    open on KIT: the restore list named claude, openai and kit only."""
    provider, model = _tab(tmp_path, monkeypatch, served=LISTING,
                           saved={"provider": "blablador", "model": "alias-eve"},
                           keys=("KIT_TOOLBOX_API_KEY", "BLABLADOR_API_KEY"),
                           switch=False)
    assert provider.value == "blablador"
    assert model.value == "alias-eve"


def test_the_routers_refusal_moves_the_turn_to_the_next_model():
    """deepseek-v4.1-flash-at-hzdr is in the ranking; when the router lists
    it but cannot place it (HTTP 400 "Unsupported model or no available
    clients", measured 2026-11-22), the turn must fall back, not end."""
    class _E(Exception):
        status_code = 400
    exc = _E("Error code: 400 - {'error': 'Unsupported model or no available clients'}")
    assert A._is_model_not_found_error(exc)
