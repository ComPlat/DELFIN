"""The one table of provider facts -- adding a provider is adding a record.

Measured on this branch's base (``scratch/provider_census.py``): the product
compared a provider-name literal in **43** places and kept **15** separate
provider tables, five of them a copy of the same provider->key-name map, with
three different spellings (``api``, ``anthropic``, ``claude``) for the same
provider.  Nothing was wrong by itself; the copies had drifted, and a provider
added to one of them was silently absent from the others -- the failure this
module removes.

**Why here, and not in one of the four modules that already describe
providers.**  ``provider_profile`` holds a *learned* behavioural profile per
provider (EMA of success, failures) and is imported by nothing here;
``model_profiles`` holds per-model *behaviour* knobs; ``model_routing`` decides
*which* model runs; ``model_capabilities`` resolves per-model *facts* (window,
vision, effort).  A record here is a fact that is true before any session
runs and that all four need equally: which env var holds its key, which
endpoint it answers on, which header spends the key, whether our executor gate
covers it, whether its endpoint caches, whether it bills USD, which model is
its strong/cheap tier.  Putting those in any of the four would make that
module the dependency of the other three; ``model_capabilities`` is the import
graph's leaf (it imports only ``delfin.user_settings``, lazily) and already
owns the endpoint constants, so the table sits beside it and imports nothing.

**What is deliberately NOT here.**  Per-model facts -- context window, vision,
reasoning effort, ranked fallback rosters -- stay in ``model_capabilities``
(``_STATIC``, ``_KIT_PREFERENCE``, ``_BLABLADOR_PREFERENCE``).  They are
measured per model, they are large, and duplicating them here is how the
copies drifted in the first place.  A record says only which providers *have*
such a roster (``roster``); the roster itself is read where it is measured.

Every list this module derives keeps the name and the value its callers
already import, so no caller changes in this wave.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Tuple

__all__ = [
    "ProviderRecord",
    "PROVIDERS",
    "canonical",
    "record",
    "top_level_ids",
    "ids_with",
    "gated_providers",
    "usage_reporting_providers",
    "litellm_providers",
    "non_billing_providers",
    "key_names",
    "run_key_names",
    "provider_labels",
    "provider_key_names",
    "keyed_providers",
    "endpoints",
    "base_url",
    "builders",
    "live_checks",
    "provider_tiers",
    "provider_aliases",
    "has_roster",
]


@dataclass(frozen=True)
class ProviderRecord:
    """Every provider-level fact the product repeats.

    Fields are defaults-on-purpose: a provider that has no key (a local
    server) or no CLI program simply omits them, and the derived lists skip
    it.  Nothing is inferred from a name.
    """

    id: str
    #: Label the *setup* text shows ("KIT Toolbox", "API"): what a person is
    #: offered when choosing where to connect.
    label: str = ""
    #: Label the *credential report* shows ("KIT", "Anthropic"): the name a
    #: person recognises in a list of keys, which is not the menu word.  Two
    #: surfaces, two words for one provider -- recorded once here rather than
    #: relearned by whichever module was edited last.
    report_label: str = ""
    #: Other spellings callers pass for this same provider.  ``canonical``
    #: resolves them; the derived lists answer for the id, not the alias,
    #: except where a caller passes the alias (see ``non_billing_providers``).
    aliases: Tuple[str, ...] = ()
    #: Base URL of its OpenAI-compatible (or Anthropic) API, "" when the
    #: endpoint is the machine itself (a local server) or is owned by another
    #: module.  The KIT and Blablador URLs stay in ``model_capabilities``,
    #: which owns them (``test_one_capability_answer_per_question`` forbids
    #: spelling the KIT literal anywhere else); the record reaches them
    #: through ``model_capabilities`` rather than repeating them.
    endpoint: str = ""
    #: Name of the function in ``api_client`` that builds this provider's
    #: client.  Every chat provider has one; the name is stable, the function
    #: is the one that takes its own arguments, so it is a decision this table
    #: does not try to encode -- but *which* is not looked up by spelling the
    #: provider id in a branch.
    builder: str = ""
    #: Environment variable the credential loader reads for it, "" when the
    #: provider needs no key.
    key_env: str = ""
    #: Program the CLI backend runs for this provider, "" when there is none.
    cli_program: str = ""
    #: Position in the keyed-provider list (a person's setup order); -1 for a
    #: provider whose key the setup text never offers.
    order: int = -1
    #: Whether DELFIN's executor gate covers it (``boundaries.run_gate``).
    gated: bool = False
    #: Whether its endpoint is a LiteLLM gateway that honours the response
    #: cache field (measured 2026-12-01: both replay identical requests).
    litellm: bool = False
    #: Whether it bills no USD per call -- a fact, not a fallback, so the
    #: honest display is tokens rather than dollars.
    free: bool = False
    #: Its strong/cheap tier models; empty when none is curated.
    tiers: Dict[str, str] = field(default_factory=dict)
    #: (header name, value template) the forwarder spends the key with.
    header: Tuple[str, str] = ("", "")
    #: The API shape below the base URL: "openai" (chat completions + models)
    #: or "anthropic" (messages + count_tokens + models).
    routes: str = ""
    #: Whether ``doctor --live`` can ask this endpoint whether its key works.
    live_check: bool = False
    #: Whether ``model_capabilities`` measures a ranked fallback roster for
    #: it.  The roster itself is per-model data and stays there.
    roster: bool = False
    #: Whether the endpoint reports token usage on every real answer, which
    #: is what lets an empty answer be told apart from a turn no model ran.
    usage_reports: bool = False


#: The table.  Order is the keyed-provider order, so ``keyed_providers()``
#: and the setup text it feeds stay in the order a person reads them.
PROVIDERS: Dict[str, ProviderRecord] = {
    "kit": ProviderRecord(
        id="kit",
        label="KIT Toolbox",
        report_label="KIT",
        builder="_create_kit_client",
        key_env="KIT_TOOLBOX_API_KEY",
        order=0,
        gated=True,
        litellm=True,
        free=True,
        # KIT's cheap tier is DeepSeek V4 Flash, not azure.gpt-5-nano: the
        # toolbox bills nothing either way, so "cheap" there means fast and
        # free of the GLM queue -- and a read-only subagent spawned from a
        # DeepSeek session stayed on a model the user never picked (the run
        # itself said "ran on azure.gpt-5-nano").  With DeepSeek as the tier,
        # a DeepSeek parent keeps its model and a GLM parent's subagents skip
        # the queue.
        tiers={"strong": "kit.glm-5.3-flash", "cheap": "kit.deepseek-v4-flash"},
        header=("Authorization", "Bearer {}"),
        routes="openai",
        live_check=True,
        roster=True,
        usage_reports=True,
    ),
    "openai": ProviderRecord(
        id="openai",
        label="OpenAI",
        report_label="OpenAI",
        aliases=("codex",),
        endpoint="https://api.openai.com/v1",
        builder="_create_openai_client",
        key_env="OPENAI_API_KEY",
        cli_program="codex",
        order=1,
        gated=True,
        tiers={"strong": "gpt-5.4", "cheap": "gpt-5.4-mini"},
        header=("Authorization", "Bearer {}"),
        routes="openai",
    ),
    "claude": ProviderRecord(
        id="claude",
        label="API",
        report_label="Anthropic",
        # One provider, three spellings in the product's history: the profile
        # store and the CLI default say "claude", the Anthropic client and the
        # distiller say "anthropic", and the agent tab's key map says "api".
        # Before this table the key map answered for "api" only, so a caller
        # that passed "anthropic" -- which the client, the engine and the
        # distiller all do -- was told no key was needed.
        aliases=("anthropic", "api"),
        endpoint="https://api.anthropic.com/v1",
        builder="_create_anthropic_client",
        key_env="ANTHROPIC_API_KEY",
        cli_program="claude",
        order=2,
        tiers={"strong": "sonnet", "cheap": "haiku"},
        header=("x-api-key", "{}"),
        routes="anthropic",
    ),
    "blablador": ProviderRecord(
        id="blablador",
        label="Blablador",
        report_label="Blablador",
        builder="_create_blablador_client",
        key_env="BLABLADOR_API_KEY",
        litellm=True,
        free=True,
        header=("Authorization", "Bearer {}"),
        routes="openai",
        live_check=True,
        roster=True,
        usage_reports=True,
    ),
    "ollama": ProviderRecord(
        id="ollama",
        label="Ollama",
        gated=True,
        free=True,
        tiers={"strong": "qwen3-coder:32b", "cheap": "qwen2.5-coder:7b"},
        builder="_create_ollama_client",
        routes="openai",
    ),
    # Servers a person runs themselves: no key, no endpoint we could know, no
    # USD per call.  They appear in the table so that the free list is data
    # rather than a second literal set in ``pricing``.
    "local": ProviderRecord(id="local", label="local", free=True),
    "vllm": ProviderRecord(id="vllm", label="vLLM", free=True),
    "lmstudio": ProviderRecord(id="lmstudio", label="LM Studio", free=True),
    "llamacpp": ProviderRecord(
        id="llamacpp", label="llama.cpp", aliases=("llama.cpp",), free=True),
}


def canonical(name: str) -> str:
    """The id a spelling names, or the spelling itself when unknown.

    Never raises and never guesses: an id this table does not know is
    returned lowercased and stripped, so an unknown provider keeps behaving
    exactly as it did before the table existed.
    """
    key = (name or "").strip().lower()
    if not key:
        return ""
    if key in PROVIDERS:
        return key
    for record_ in PROVIDERS.values():
        if key in record_.aliases:
            return record_.id
    return key


def record(name: str) -> ProviderRecord | None:
    """The record for a spelling, or None when the table does not know it."""
    return PROVIDERS.get(canonical(name))


def top_level_ids() -> Tuple[str, ...]:
    """Every canonical id, in table order."""
    return tuple(PROVIDERS)


def ids_with(attribute: str) -> Tuple[str, ...]:
    """Ids whose record sets ``attribute`` truthy, in table order.

    A misspelled attribute raises: a derivation that silently matched nothing
    would hand back an empty list and every caller would see "no provider".
    """
    for name in PROVIDERS.values():
        if not hasattr(name, attribute):
            raise AttributeError(
                f"ProviderRecord has no field {attribute!r}; "
                f"fields are {sorted(name.__dataclass_fields__)}")
    return tuple(key for key, name in PROVIDERS.items() if getattr(name, attribute))


# --- One derived list per place that used to keep its own copy --------------


def gated_providers() -> Tuple[str, ...]:
    """``boundaries.GATED_PROVIDERS`` -- providers the executor gate covers."""
    return ids_with("gated")


def usage_reporting_providers() -> frozenset[str]:
    """``cli._USAGE_REPORTING_PROVIDERS`` -- measured on every real answer."""
    return frozenset(ids_with("usage_reports"))


def litellm_providers() -> Tuple[str, ...]:
    """``response_cache.LITELLM_PROVIDERS`` -- honour the cache-off field."""
    return ids_with("litellm")


def non_billing_providers() -> frozenset[str]:
    """``pricing.NON_BILLING_PROVIDERS`` -- no USD per call.

    Ids *and* the spellings a caller may pass for them: ``pricing`` compares
    the provider string it was handed, and one of them is spelled with a dot
    (``llama.cpp``) but means the same local server.  Widening by alias here
    keeps the set exactly what it was -- the aliases of a free provider are
    free, and the paid providers' aliases (``codex``, ``anthropic``, ``api``)
    are not in it.
    """
    names: set[str] = set()
    for key in ids_with("free"):
        names.add(key)
        names.update(PROVIDERS[key].aliases)
    return frozenset(names)


def key_names() -> Dict[str, str]:
    """``{provider or spelling: env var}`` for every keyed provider.

    Answers for the id *and* its aliases, which is the drift this table
    removes: the five copies of this map disagreed about whether the Claude
    provider is spelt ``api``, ``anthropic`` or ``claude``.
    """
    names: Dict[str, str] = {}
    for key, name in PROVIDERS.items():
        if not name.key_env:
            continue
        names[key] = name.key_env
        for alias in name.aliases:
            names[alias] = name.key_env
    return names


#: The spellings a ``--provider`` argument never takes: ``api`` is the agent
#: tab's menu word for the API backend, not a provider a run is started with
#: (``tests/test_a_wave_is_run_through_delfin.py`` pins the argv ones).
ARGV_UNREACHABLE_SPELLINGS = frozenset({"api"})


def run_key_names() -> Dict[str, str]:
    """``{provider: env var}`` for the spellings a run may be started with.

    ``key_names()`` answered for every spelling the product *stores*, and
    ``bench_ab`` copies the credential of the provider under test into a
    side's worker: that worker is started from an argv spelling, so the map
    it consults must be the argv one.
    """
    names: Dict[str, str] = {}
    for key, name in PROVIDERS.items():
        if name.key_env:
            names[key] = name.key_env
    for key, name in PROVIDERS.items():
        if not name.key_env:
            continue
        for alias in name.aliases:
            if alias not in ARGV_UNREACHABLE_SPELLINGS:
                names[alias] = name.key_env
    return names


def provider_key_names() -> Tuple[str, ...]:
    """Every provider's env var, once each, in table order.

    ``process_guard`` asks which provider keys are exported in this shell;
    the answer is the set of key names the table declares, not a fourth copy
    of them.
    """
    names: list[str] = []
    for name in PROVIDERS.values():
        if name.key_env and name.key_env not in names:
            names.append(name.key_env)
    return tuple(names)


def provider_labels() -> Dict[str, str]:
    """``{provider id: report label}`` for the providers a key connects.

    The credential report prints a label, never the credential; the label is
    a provider fact and lives with the rest of them.
    """
    return {key: name.report_label for key, name in PROVIDERS.items()
            if name.key_env and name.report_label}


def keyed_providers() -> Tuple[Tuple[str, str, str], ...]:
    """``model_setup.KEYED_PROVIDERS`` -- (key name, provider id, label).

    In the order a person is offered them, which is the table's own order
    among the providers that carry an ``order``.
    """
    ordered = sorted((name for name in PROVIDERS.values() if name.order >= 0),
                     key=lambda name: name.order)
    return tuple((name.key_env, name.id, name.label) for name in ordered)


def endpoints() -> Dict[str, str]:
    """``{provider: base URL}`` for every provider whose URL is known here.

    A provider whose URL another module owns (KIT, Blablador: the literals
    live in ``model_capabilities``) is absent rather than copied; use
    :func:`base_url` to ask for any provider's URL.
    """
    return {key: name.endpoint for key, name in PROVIDERS.items()
            if name.endpoint}


def base_url(provider: str) -> str:
    """The URL a provider answers on, "" when it is the machine itself.

    Reaches the two URLs ``model_capabilities`` owns instead of repeating
    them, so the string has one home and the table still answers for it.
    """
    name = record(provider)
    if name is None:
        return ""
    if name.endpoint:
        return name.endpoint
    from . import model_capabilities as _mc
    owned = {"kit": "_KIT_BASE_URL", "blablador": "_BLABLADOR_BASE_URL"}
    attribute = owned.get(name.id, "")
    return str(getattr(_mc, attribute, "")) if attribute else ""


def builders() -> Dict[str, str]:
    """``{provider: the ``api_client`` function that builds its client}``."""
    return {key: name.builder for key, name in PROVIDERS.items() if name.builder}


def live_checks() -> Dict[str, Tuple[str, str]]:
    """``doctor._LIVE_PROVIDERS`` -- {provider: (endpoint, key name)}.

    Built from the same two fields the clients use, so a provider cannot be
    checked at one address and used at another.
    """
    names: Dict[str, Tuple[str, str]] = {}
    for key, name in PROVIDERS.items():
        if not (name.live_check and name.key_env):
            continue
        url = base_url(key)
        if url:
            names[key] = (url, name.key_env)
    return names


def provider_tiers() -> Dict[str, Dict[str, str]]:
    """``model_routing._PROVIDER_TIERS`` -- built-in strong/cheap per provider.

    A copy per call: the caller may add to it, and the table is data.
    """
    return {key: dict(name.tiers) for key, name in PROVIDERS.items() if name.tiers}


def provider_aliases() -> Dict[str, str]:
    """``provider_profile._PROVIDER_ALIASES`` -- spelling -> id.

    The id maps to itself, so a caller that looks up a canonical name still
    finds it.
    """
    names = {key: key for key in PROVIDERS}
    for key, name in PROVIDERS.items():
        for alias in name.aliases:
            names[alias] = key
    return names


def has_roster() -> Tuple[str, ...]:
    """Providers ``model_capabilities`` measured a ranked roster for."""
    return ids_with("roster")
