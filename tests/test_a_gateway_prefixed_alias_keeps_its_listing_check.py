"""A gateway-prefixed alias id keeps the alias check, never a pseudo-family.

``model_families.family_of`` tested the ``alias-`` prefix on the raw id
only. An id that carries a gateway prefix (``kit.alias-code``) therefore
skipped the table lookup's alias rule and the listing check, fell through
to the leading-alphabetic-run heuristic and returned the pseudo-family
``alias`` -- as if every vendor's alias were one family. On the classifier
gate that let a same-vendor alias (``alias-large``, also Qwen) judge the
actor, and without a listing it treated an unvouched alias as a known
family instead of unknown.

Driven through the product callers: ``model_capabilities.model_family``
(the classifier gate's family question) and ``model_capabilities.
classifier_choice`` (the judge picker), with the listing seeded the way
the product seeds it, through ``_remember_served``.
"""

from __future__ import annotations

import pytest

from delfin.agent import model_capabilities as MC
from delfin.agent import model_families as F

URL = "https://example.invalid/v1"

#: The listing's machine fields (vLLM ``root``) naming what serves each
#: alias. Both Qwen aliases are the same family; alias-fast is another.
LISTING = [
    {"id": "alias-code", "root": "Qwen/Qwen3.8-27B"},
    {"id": "alias-large", "root": "Qwen/Qwen3.8-Flash"},
    {"id": "alias-fast", "root": "openai/gpt-oss-120b"},
]


@pytest.fixture(autouse=True)
def _fresh(monkeypatch):
    """Per-test alias check and served cache."""
    monkeypatch.setattr(F, "_alias_seen", {})
    monkeypatch.setattr(MC, "_SERVED_CACHE", {})


def _seed_listing():
    MC._remember_served(URL, LISTING)


def test_a_gateway_prefixed_alias_needs_the_listing_like_the_bare_one():
    """RED on base: ``kit.alias-code`` returned the pseudo-family ``alias``
    where ``alias-code`` returned ``qwen``."""
    _seed_listing()
    assert MC.model_family("alias-code", URL) == "qwen"        # control
    assert MC.model_family("kit.alias-code", URL) == "qwen"


def test_a_gateway_prefixed_alias_without_a_listing_is_unknown():
    """RED on base: without the listing the prefixed alias still answered
    ``alias`` instead of unknown ("")."""
    assert MC.model_family("alias-code", URL) == ""            # control
    assert MC.model_family("kit.alias-code", URL) == ""


def test_an_unknown_gateway_prefixed_alias_is_unknown_not_alias():
    """RED on base: an alias the table has never seen, behind a gateway
    prefix, came back as the pseudo-family ``alias``."""
    _seed_listing()
    assert MC.model_family("kit.alias-never-seen", URL) == ""
    assert F.family_of("kit.alias-never-seen") == ""


def test_a_listing_that_spells_the_alias_with_a_gateway_prefix_vouches():
    """Sibling site: the listing writer and the checker key on the id with
    the gateway prefix stripped, so a listing that names ``kit.alias-code``
    is the same evidence as one that names ``alias-code``."""
    MC._remember_served(URL, [
        {"id": "kit.alias-code", "root": "Qwen/Qwen3.8-27B"},
    ])
    assert MC.model_family("alias-code", URL) == "qwen"
    assert MC.model_family("kit.alias-code", URL) == "qwen"


def test_the_classifier_gate_does_not_pick_a_same_vendor_alias_as_judge():
    """RED on base: with both aliases served and vouched as Qwen, the actor
    on ``kit.alias-code`` was judged independent of an ``alias-large``
    judge of the SAME family, because the actor read as ``alias``."""
    _seed_listing()
    picked = MC.classifier_choice(
        served={"kit.alias-code", "alias-large"}, session_model="kit.alias-code",
        cfg_model="", cfg_explicit=False, base_url=URL)
    assert picked == ""          # no independent judge exists on this roster
    # Control (green on both): a genuinely different family still qualifies.
    assert MC.classifier_choice(
        served={"kit.alias-code", "alias-fast"}, session_model="kit.alias-code",
        cfg_model="", cfg_explicit=False, base_url=URL) == "alias-fast"
