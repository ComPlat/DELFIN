"""A restored session runs its own provider's model, never a stale one.

Measured on the Pi on 2026-12-01: a person's dashboard restored a session
saved on Blablador while the selectors stood on KIT. The restore set the
provider selector to Blablador with its observer suppressed, so the model
list was still KIT's; the session's model was "not an option" and was
skipped, and the engine was built with Blablador and a KIT model. Every
turn ended with "HTTP 404: Model 'kit.mistral-small-4-119b-a8b' not
found". The reverse happened too (KIT with a Blablador model).

sync_provider_and_model loads the provider's models before it sets the
model, and keeps the session's own model selectable when the provider
does not list it. Real ipywidgets selectors, no stubs.
"""
from __future__ import annotations

import pytest

widgets = pytest.importorskip("ipywidgets")

from delfin.dashboard.tab_agent import sync_provider_and_model  # noqa: E402

KIT = [("DeepSeek V4 flash", "kit.deepseek-v4-flash"), ("Mistral small 4", "kit.mistral-small-4-119b-a8b")]
BLABLADOR = [("Kimi-K3", "90 - Kimi-K3 1M on Juwels Booster"),
             ("Hydrogen", "10 - Hydrogen 1.0 - a scientific model for chemistry, materials science, and life sciences")]
LISTS = {"kit": KIT, "blablador": BLABLADOR}


def _selectors(provider: str):
    providers = widgets.Dropdown(options=[("KIT", "kit"), ("Blablador", "blablador")], value=provider)
    models = widgets.Dropdown(options=LISTS[provider], value=LISTS[provider][0][1])
    return providers, models


def test_a_blablador_session_restored_on_kit_selectors_runs_its_blablador_model():
    providers, models = _selectors("kit")
    hydrogen = BLABLADOR[1][1]
    sync_provider_and_model(providers, models, LISTS.__getitem__, "blablador", hydrogen)
    assert providers.value == "blablador"
    assert models.value == hydrogen
    assert [v for _l, v in models.options] == [v for _l, v in BLABLADOR], "the list is Blablador's"
    assert not any(v.startswith("kit.") for _l, v in models.options)


def test_a_kit_session_restored_on_blablador_selectors_runs_its_kit_model():
    providers, models = _selectors("blablador")
    sync_provider_and_model(providers, models, LISTS.__getitem__, "kit", "kit.deepseek-v4-flash")
    assert (providers.value, models.value) == ("kit", "kit.deepseek-v4-flash")


def test_a_model_the_provider_no_longer_lists_stays_the_sessions_own():
    providers, models = _selectors("kit")
    sync_provider_and_model(providers, models, LISTS.__getitem__, "kit", "kit.some-retired-model")
    assert models.value == "kit.some-retired-model"
    assert providers.value == "kit"


def test_an_unknown_provider_leaves_the_selectors_alone():
    providers, models = _selectors("kit")
    sync_provider_and_model(providers, models, LISTS.__getitem__, "nosuch", "")
    assert (providers.value, models.value) == ("kit", "kit.deepseek-v4-flash")
