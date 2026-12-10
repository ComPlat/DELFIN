"""Per-model capability resolution — the single source of truth for a
model's *real* context window and what it can actually do.

Fundamental framework requirement (mirrors ``model_routing``): ANY model
from ANY provider (Anthropic, OpenAI, KIT Toolbox, Ollama/vLLM/LM-Studio,
…) must run at its FULL potential without code changes. Two failures block
that today and this module fixes both:

1. The engine hard-codes a 100k context window for every model. Small local
   models overflow; large models (128k/200k/1M) are throttled to 100k.
2. Ollama's OpenAI-compatible endpoint silently truncates to ``num_ctx``
   (2-4k by default) unless we pass ``options.num_ctx`` — so even a
   128k-capable model only sees a few thousand tokens.

``resolve(provider, model, base_url)`` returns a :class:`ModelCapabilities`
with the real window plus tool / vision / reasoning flags, discovered LIVE
where possible (Ollama ``/api/show``, OpenAI-compatible ``/v1/models``) and
falling back to a curated static table then name heuristics. Results are
cached (process + ``~/.delfin`` overlay, 24h TTL).

CRITICAL Ollama invariant: ``context_window == num_ctx_override``. Ollama
only attends to ``num_ctx`` tokens, so the compaction budget MUST equal what
we actually told it to use — never the model's theoretical maximum.

Network calls use ``urllib.request`` (no new dependency), short timeouts,
and never raise: any failure degrades to static/heuristic. Per-model
*behaviour* knobs (effort, round caps, prompt size) stay in
``model_profiles``; this module only resolves *facts* about a model.
"""

from __future__ import annotations

import json
import time
import urllib.request
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

# ---------------------------------------------------------------------------
# Tunables
# ---------------------------------------------------------------------------

# Default ceiling for Ollama ``num_ctx``. Exposing a model's full window
# (e.g. 128k) on a local GPU multiplies VRAM use and can OOM a shared box,
# so we cap by default and let users raise it per deployment via
# ``settings["agent"]["ollama"]["num_ctx"]``.
DEFAULT_NUM_CTX_CAP = 32_768

# Conservative fallback windows when nothing better is known.
_WEAK_FALLBACK_WINDOW = 8_192
_STRONG_FALLBACK_WINDOW = 32_768

# Engine's historical default — used as the absolute last resort so behaviour
# never regresses below today's.
_LEGACY_WINDOW = 100_000

_CACHE_TTL_S = 24 * 3600
_CACHE_PATH = Path.home() / ".delfin" / "model_capabilities_cache.json"
# Bump when the MEANING of a cached field changes so stale entries are
# discarded on load instead of lingering for the 24h TTL. v2: live vision
# is now read from KIT's info.meta.capabilities.vision — pre-v2 live entries
# wrongly cached supports_vision=False for vision-capable KIT models
# (bug 20260617-140214 / 20260618-172931), so they must be flushed.
_CACHE_VERSION = 2

# KIT Toolbox hosts many models; only a few are worth driving the agent
# (strong agentic tool use, large window). Selecting a weak one should warn
# and point at the best.
#
# The roster is replaced without notice. On 2026-09-07 the live listing had
# dropped qwen3.5-397b, gpt-oss-120b, gemma4-31b and minimax entirely, which
# left the curated default naming a model the endpoint no longer serves — the
# warning told users to switch to something that would 404. So the preference
# is a RANKED list and the recommendation is the first entry the endpoint
# actually lists; the constant below is only what is said when the listing
# cannot be reached.
_KIT_PREFERENCE: tuple[str, ...] = (
    # Strongest of the three (the endpoint calls it the best open-source
    # model, 6/6 intelligence) but rated 2/6 for speed, and measured at ~200s
    # for a 15k-token prompt whose prefix the endpoint cannot serve warm.
    # First since 2026-10-19 by the user's choice: the best model drives the
    # agent, and when KIT does not serve it the session continues on the
    # next one here (api_client._kit_fallback_model) with a notice. The
    # flash line is the one KIT serves: on 2026-10-20 kit.glm-5.3-flash
    # answered and kit.glm-5.3 returned "400 - Model not found" (bug report
    # davh 414e5a17, 08:30 and 08:44); the plain name stays as the next
    # candidate in case it returns.
    "kit.glm-5.3-flash",
    "kit.glm-5.3",
    # Fast: the endpoint rates it 6/6 for speed and 4/6 for intelligence, and
    # a 15k-token prompt answers in ~5s cold. The fallback for GLM, and the
    # cheap tier (model_routing), the action watcher and the dashboard's
    # cheap default.
    "kit.deepseek-v4-flash",
    # Multimodal MoE, the base model behind the ``standard-local`` alias.
    "kit.mistral-small-4-119b-a8b",
)
# Blablador, ranked by measurement rather than by name. The largest and
# most recent measurement comes first; the older ones order what it did
# not cover.
#
# 2026-12-03/04, the agent benchmark on what a dashboard user asks: 12
# tasks (multi-step dashboard actions, chemistry spin states, a refused
# destructive request, ORCA keywords, comparing energies across methods,
# a fake key left untouched, red-to-green on a repository, ...) x 3
# repeats, one model after the other on the same host:
#
#   alias-glm-5.3-flash          12/12 passed, quality 73.7, 10/12 in all repeats
#   alias-mistral-large          10/12 passed, quality 68.6, 10/12 in all repeats
#   deepseek-v4.1-flash-at-hzdr   9/12 passed, quality 59.8,  8/12 in all repeats
#   alias-qwen3.8-flash-next     did not finish the 36 runs in 4 h (left out)
#
# deepseek-v4.1-flash-at-hzdr was left out on 2026-11-22 for an
# intermittent registration (below); through the night of 2026-12-03 it
# served about fifty concurrent swarm members with answers in 0.1-1 s, so
# it returns, after the two models that scored higher here.
#
# 2026-11-22, 13 items x 3 repeats = 39 requests per model. Each item is
# a defect measured in this repository, reduced to the smallest snippet
# that still carries it, with one fixed token as the answer; the expected
# answers are balanced 7 yes / 6 no, so always-yes scores 21 and
# always-no 18 of 39. One item is a calibration item whose answer is
# obvious. Scored on ANSWERED rows only.
#
#   alias-glm-5.3-flash          39/39 answered, 39 right, median 23.6 s
#   alias-code                   36/39 answered, 36 right, median 60.9 s
#
# 2026-11-19, the same method with FOUR items. That instrument is no
# longer trusted to exclude a model: it scored alias-glm-5.3-flash 2/4,
# and the 39-request run above has the same model at 39 of 39. A
# four-item score can order two models weakly; it cannot establish that
# one misreads code. The entries below are therefore kept in their old
# relative order, as the only measurement they have:
#
#   alias-huge   (MiMo-V2.6-Pro) 4/4   21.0 s   30 req/min   1M context
#   alias-mimo-v2.6-pro          4/4   41.7 s   20 req/min
#   alias-fast   (GPT-OSS-120b)  3/4    9.3 s   60 req/min
#   alias-large  (Qwen3.8-Flash) 3/4   36.6 s   40 req/min
#   alias-muse-spark (816B)      4/4  184.0 s   20 req/min
#   alias-kimi-k3-1m             3/4  452.3 s   20 req/min
#   alias-qwen3.8-flash-next     2/4   45.0 s
#
# Still left out: alias-kimi-k3-1m and alias-muse-spark for their
# latency, which is a measurement a four-item set cannot get wrong -- a
# fallback is taken mid-turn, so a model that answers in three minutes
# turns a recovery into a stall. alias-qwen3.8-flash-next stays out too,
# but on weaker ground than before: its 2/4 came from the instrument that
# failed above, so the exclusion is unconfirmed rather than measured, and
# a 13-item run would settle it.
#
# 2026-11-22 to 2026-12-04, deepseek-v4.1-flash-at-hzdr was out of the
# roster, where it used to be the first choice. /v1/models advertises it with a router instance
# and client_count 1, but /v1/chat/completions answered
# HTTP 400 "Unsupported model or no available clients" on 2 of 2 attempts
# (2026-11-22, 14:35-14:40 UTC), while the same id answered on another
# host at ~12:15 the same day: the registration is intermittent, not
# dead. A roster exists to continue a turn whose model stopped being
# served; leading it with an id that may itself refuse makes the
# recovery the second failure. The healthy entries differ in the listing
# itself (owned_by "vllm", a current timestamp, two backend instances),
# so a health judgement is possible where a presence check is not.
#
# Every entry chains tool calls (measured: all twelve do), which a
# fallback must, since a sub-agent drives tools.
_BLABLADOR_PREFERENCE: tuple[str, ...] = (
    "alias-glm-5.3-flash",
    "alias-mistral-large",
    "deepseek-v4.1-flash-at-hzdr",
    "alias-code",
    "alias-huge",
    "alias-mimo-v2.6-pro",
    "alias-fast",
    "alias-large",
)

#: Ranked rosters per provider, for continuing a turn whose model stopped
#: being served. Only providers that bill no USD appear: switching the
#: model of a PAID provider spends the person's money on a model they did
#: not choose, which is a decision and not a repair.
MODEL_PREFERENCE_BY_PROVIDER: dict[str, tuple[str, ...]] = {
    "kit": _KIT_PREFERENCE,
    "blablador": _BLABLADOR_PREFERENCE,
}

KIT_BEST_MODEL = _KIT_PREFERENCE[0]
_KIT_RECOMMENDED: frozenset[str] = frozenset(_KIT_PREFERENCE)

# Served until 2026-09-07 and gone from the listing since. Kept named because
# their behavioural tuning is still in ``model_profiles`` and a session
# restored from disk, a scheduled benchmark or a saved setting may still ask
# for one — that should read as "retired", not as an unknown model.
_KIT_RETIRED: frozenset[str] = frozenset({
    "kit.qwen3.5-397b-A17b",
    "kit.gpt-oss-120b",
    "kit.gemma4-31b-it",
    "kit.minimax-m2.7-229b",
})
# Below this window a KIT model is not worth the agent regardless of tools.
_KIT_MIN_WINDOW = 32_000

# The gateway, for callers that ask what KIT serves without holding a
# base_url of their own (``kit_best_model``). The client passes its own when
# it has one; this is the default the rest of the code already hardcodes.
_KIT_BASE_URL = "https://ki-toolbox.scc.kit.edu/api/v1"

# Helmholtz Blablador (Forschungszentrum Jülich), OpenAI-compatible. Its
# model ids are server-side aliases (alias-fast, alias-code, ...) that
# point at changing concrete models, so the alias is what DELFIN stores
# and what the user picks; the list is read from /models rather than
# shipped, because a hardcoded concrete name goes stale silently.
_BLABLADOR_BASE_URL = "https://api.blablador.fz-juelich.de/v1"

# Network timeouts (seconds). Tags is a cheap liveness probe; show parses
# metadata; models is the OpenAI-compatible list. The hosted KIT Toolbox
# /v1/models takes ~5s to answer, so the models probe gets a generous budget —
# it is a one-time cost: the live result is cached to ~/.delfin (24h TTL), so
# only the first turn per (model, endpoint) per day pays it.
#
# 8s was not generous enough. Four consecutive fetches on 2026-09-07 took
# 5.02 / 4.77 / 4.77 / 7.66s, so the budget was inside the noise band of the
# thing it was timing, and losing that race is not a small miss: the model
# falls back to the 32k heuristic window, DELFIN compacts a 512k-window model
# every few turns, and each compaction rewrites the head of the prompt. On the
# KIT GLM deployment a prompt head the endpoint cannot serve from its prefix
# cache costs ~200s against ~10s for the same prompt warm (measured, same
# day) — so one lost race turns into minutes per session.
_TIMEOUT_TAGS = 1.5
_TIMEOUT_SHOW = 4.0
_TIMEOUT_MODELS = 20.0


# ---------------------------------------------------------------------------
# Capability record
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ModelCapabilities:
    """Resolved facts about one (provider, model) pair."""

    model: str
    provider: str                       # "claude"|"openai"|"kit"|"ollama"|…
    context_window: int                 # real usable token window
    supports_tools: bool = True
    supports_vision: bool = False
    is_reasoning: bool = False          # o-series / gpt-5 / deepseek-r1 / qwq …
    thinking_tagged: bool = False       # emits <think>…</think> in text channel
    recommended_effort: str = "medium"  # "low"|"medium"|"high"
    num_ctx_override: int | None = None  # value for options.num_ctx (ollama only)
    source: str = "static"              # "live"|"static"|"heuristic"|"fallback"
    discovered_at: float = 0.0
    # Provenance/confidence annotation carried over from the static registry
    # entry that produced (part of) this record. Audit levels used there:
    #   "endpoint-verified" — the model id was observed on the provider's live
    #                         /v1/models listing;
    #   "family-knowledge"  — capability claims from documented family
    #                         behaviour (not probed on this deployment);
    #   "conservative-assumed" — uncertain values kept at safe defaults.
    note: str = ""


# ---------------------------------------------------------------------------
# Curated static table (fallback when live discovery is unreachable)
# ---------------------------------------------------------------------------

# Partial specs keyed by exact model name. Anything omitted takes the
# dataclass default. Windows are deliberately conservative — they drive the
# compaction threshold, so under-shooting just compacts a little earlier.
_STATIC: dict[str, dict[str, Any]] = {
    # Anthropic
    "sonnet": {"context_window": 200_000, "supports_vision": True},
    "opus": {"context_window": 200_000, "supports_vision": True},
    "haiku": {"context_window": 200_000, "supports_vision": True,
              "recommended_effort": "low"},
    # OpenAI / Azure GPT-5 (reasoning family)
    "gpt-5.4": {"context_window": 256_000, "is_reasoning": True,
                "supports_vision": True, "recommended_effort": "low"},
    "gpt-5": {"context_window": 256_000, "is_reasoning": True,
              "supports_vision": True, "recommended_effort": "low"},
    "o3": {"context_window": 200_000, "is_reasoning": True,
           "recommended_effort": "medium"},
    "o4-mini": {"context_window": 200_000, "is_reasoning": True,
                "supports_vision": True, "recommended_effort": "medium"},
    "gpt-4.1": {"context_window": 200_000, "supports_vision": True},
    # KIT Toolbox (served via vLLM — windows reflect the deployment config).
    # The kit.* / standard-* ids below were observed on the live /v1/models
    # listing; the date is when that observation was last made.
    #
    # GLM and DeepSeek both advertise "Context length ~ 512K (Hardware
    # Limited)" in the listing's own description, which the live probe reads
    # and which wins over these entries. What is written here is only what is
    # used when the listing is unreachable, so it stays conservative — but
    # NOT as conservative as the 32k heuristic that applies without an entry:
    # a 512k model told it has 32k compacts every few turns, and on GLM every
    # compaction is a cold prompt head worth ~200s.
    "kit.glm-5.3": {"context_window": 131_072, "is_reasoning": True,
                    "note": "endpoint-verified 2026-09-07; reasoning family "
                            "— spends the completion budget on hidden "
                            "reasoning before any content, so it needs the "
                            "thinking token floor; listing says 512k"},
    # The flash line of glm-5.3, which is what the long-running sessions
    # run on. It had no entry, so it fell to the 32,768 heuristic while
    # the endpoint accepted 85,535-token requests from it (2026-10-08).
    "kit.glm-5.3-flash": {"context_window": 131_072, "is_reasoning": True,
                          "note": "same family as kit.glm-5.3; listing "
                                  "says 512k; observed >= 85k accepted"},
    "kit.deepseek-v4-flash": {"context_window": 131_072,
                              "note": "endpoint-verified 2026-09-07; V4 chat "
                                      "line, native function calling; "
                                      "listing says 512k"},
    # Retired from the listing on 2026-09-07 (see _KIT_RETIRED). The entries
    # stay so a saved setting or a restored session resolves to real numbers
    # instead of the weak-model fallback.
    "kit.qwen3.5-397b-A17b": {"context_window": 128_000,
                              "note": "endpoint-verified 2026-07-29; retired "
                                      "from the listing 2026-09-07"},
    "kit.gpt-oss-120b": {"context_window": 128_000, "is_reasoning": True,
                         "note": "endpoint-verified; reasoning family — "
                                 "needs the thinking token floor"},
    "kit.gemma4-31b-it": {"context_window": 128_000,
                          "recommended_effort": "low",
                          "note": "endpoint-verified; native tool calling "
                                  "unconfirmed for this family "
                                  "(conservative-assumed: default kept)"},
    "kit.minimax-m2.7-229b": {"context_window": 128_000,
                              "is_reasoning": True, "thinking_tagged": True,
                              "note": "endpoint-verified; family-knowledge: "
                                      "interleaved think tags, agentic tool "
                                      "use; window conservative (model max "
                                      "~200k, deployment unprobed)"},
    "kit.mistral-small-4-119b-a8b": {"context_window": 128_000,
                                     "note": "endpoint-verified; "
                                             "family-knowledge: native "
                                             "function calling"},
    # Server-side aliases the KIT gateway routes to a default model; the
    # target is unknown here, so the window stays conservative and tool
    # support keeps the default.
    "standard-extern": {"context_window": 32_768,
                        "note": "endpoint-verified alias; routing target "
                                "unknown (conservative-assumed window)"},
    "standard-local": {"context_window": 32_768,
                       "note": "endpoint-verified alias; routing target "
                               "unknown (conservative-assumed window)"},
    # Common Ollama tags (theoretical max; the ollama branch re-caps to num_ctx)
    "qwen3-coder:32b": {"context_window": 256_000,
                        "is_reasoning": False, "thinking_tagged": False,
                        "note": "family-knowledge: coder line is "
                                "non-thinking — pin flags so the qwen3 name "
                                "heuristic does not mark it thinking-tagged"},
    "qwen2.5-coder:7b": {"context_window": 131_072},
    "qwen2.5-coder:14b": {"context_window": 131_072},
    "qwen2.5-coder:32b": {"context_window": 131_072},
    "llama3.3:70b": {"context_window": 131_072, "supports_vision": False},
    "llama3.1:8b": {"context_window": 131_072},
    "deepseek-r1:7b": {"context_window": 131_072, "is_reasoning": True,
                       "thinking_tagged": True, "supports_tools": False,
                       "note": "family-knowledge: R1 distills have no native "
                               "tool calling; a live probe overrides"},
    "deepseek-r1:32b": {"context_window": 131_072, "is_reasoning": True,
                        "thinking_tagged": True, "supports_tools": False,
                        "note": "family-knowledge: R1 distills have no native "
                                "tool calling; a live probe overrides"},
    "qwq:32b": {"context_window": 131_072, "is_reasoning": True,
                "thinking_tagged": True},
    "llava:7b": {"context_window": 32_768, "supports_vision": True},
}

# Longest-prefix fallbacks (provider many-variant families). Prefixes MUST be
# lowercase — matching lowercases the model name first. Longest match wins,
# so specific entries ("mistral-small") dominate broad ones ("mistral").
_STATIC_PREFIX: tuple[tuple[str, dict[str, Any]], ...] = (
    # KIT gateway routing aliases (alias.simple-* / medium-* / complex-*).
    # The gateway picks the target, so nothing here can be more than a safe
    # floor — which is what the heuristic already gave them. The entry says
    # so out loud instead: an unknown-by-design id and an id nobody has
    # looked at yet were indistinguishable, both reported as "heuristic".
    ("alias.", {"context_window": 32_768,
                "note": "endpoint-verified alias; routing target chosen by "
                        "the gateway (conservative-assumed window)"}),
    ("azure.gpt-5", {"context_window": 256_000, "is_reasoning": True,
                     "supports_vision": True, "recommended_effort": "low"}),
    ("kit.gpt-oss", {"context_window": 128_000, "is_reasoning": True,
                     "note": "endpoint-verified family; reasoning line"}),
    ("gpt-5", {"context_window": 256_000, "is_reasoning": True,
               "supports_vision": True, "recommended_effort": "low"}),
    ("gpt-oss", {"context_window": 131_072, "is_reasoning": True,
                 "note": "family-knowledge: open-weight reasoning line, "
                         "tool-trained, 131k window"}),
    # Moonshot Kimi K2 — agentic MoE line explicitly trained for native
    # OpenAI-style tool calling; the thinking variant interleaves reasoning.
    ("kimi-k2-thinking", {"context_window": 262_144, "is_reasoning": True,
                          "thinking_tagged": True,
                          "note": "family-knowledge: reasoning variant, "
                                  "native tool calling, 256k window"}),
    ("kimi-k2", {"context_window": 131_072,
                 "note": "family-knowledge: strong native tool calling; "
                         "131k conservative (0905 refresh serves 256k)"}),
    ("deepseek-r1", {"context_window": 131_072, "is_reasoning": True,
                     "thinking_tagged": True, "supports_tools": False,
                     "note": "family-knowledge: R1 line trained without "
                             "native tool calling; a live probe overrides"}),
    ("deepseek-v3", {"context_window": 131_072,
                     "note": "family-knowledge: V3 chat line supports "
                             "function calling; 131k conservative"}),
    ("qwq", {"context_window": 131_072, "is_reasoning": True,
             "thinking_tagged": True}),
    ("qwen3-coder", {"context_window": 256_000,
                     "is_reasoning": False, "thinking_tagged": False,
                     "note": "family-knowledge: coder line is non-thinking — "
                             "pin flags against the qwen3 name heuristic"}),
    ("qwen3.5", {"context_window": 131_072,
                 "note": "family-knowledge: hybrid-thinking line with native "
                         "tool calling; 131k conservative, live probe "
                         "raises to the served window"}),
    ("qwen3", {"context_window": 131_072,
               "note": "family-knowledge: hybrid-thinking line with native "
                       "tool calling"}),
    ("qwen2.5-coder", {"context_window": 131_072}),
    # Zhipu GLM-4.x — agentic line with reliable native tool calling.
    ("glm-4.6", {"context_window": 200_000,
                 "note": "family-knowledge: 200k window, native tool "
                         "calling"}),
    ("glm-4", {"context_window": 131_072,
               "note": "family-knowledge: native tool calling; 131k "
                       "conservative"}),
    ("llama3", {"context_window": 131_072}),
    ("llama-3", {"context_window": 131_072,
                 "note": "family-knowledge: hyphenated serving ids of the "
                         "llama3 line"}),
    ("llama4", {"context_window": 131_072,
                "note": "family-knowledge: tool calling supported; window "
                        "conservative-assumed (deployments vary widely)"}),
    ("llama-4", {"context_window": 131_072,
                 "note": "family-knowledge: tool calling supported; window "
                         "conservative-assumed (deployments vary widely)"}),
    # Mistral lines — the family reliably emits OpenAI-style tool calls.
    ("mistral-small", {"context_window": 131_072,
                       "note": "family-knowledge: 128k line, native "
                               "function calling"}),
    ("mistral-large", {"context_window": 131_072,
                       "note": "family-knowledge: 128k line, native "
                               "function calling"}),
    ("mixtral", {"context_window": 32_768,
                 "note": "family-knowledge: 32k MoE line"}),
    ("mistral", {"context_window": 32_768,
                 "note": "conservative-assumed: unspecific mistral id — "
                         "32k floor of the 7B line"}),
    # MiniMax M2 — agentic reasoning MoE; keeps interleaved <think> blocks.
    ("minimax-m2", {"context_window": 131_072, "is_reasoning": True,
                    "thinking_tagged": True,
                    "note": "family-knowledge: interleaved think tags, "
                            "agentic tool use; 131k conservative "
                            "(model max ~200k)"}),
    ("gemma3", {"context_window": 131_072,
                "note": "family-knowledge: 128k line; native tool calling "
                        "unconfirmed (conservative-assumed: default kept)"}),
    ("gemma2", {"context_window": 8_192,
                "note": "family-knowledge: 8k window line"}),
    # Hosted multimodal chat lines reachable through gateway prefixes
    # (google.gemini-*, google.claude-*): windows stay conservative because
    # the gateway's own cap is unprobed; under-shooting only compacts earlier.
    ("gemini", {"context_window": 262_144, "supports_vision": True,
                "note": "family-knowledge: multimodal, native tool calling; "
                        "model max 1M — conservative-assumed under an "
                        "unprobed gateway"}),
    ("claude-haiku", {"context_window": 200_000, "supports_vision": True,
                      "recommended_effort": "low",
                      "note": "family-knowledge: 200k multimodal line, "
                              "small tier"}),
    ("claude-", {"context_window": 200_000, "supports_vision": True,
                 "note": "family-knowledge: 200k multimodal line, native "
                         "tool calling"}),
    ("llava", {"context_window": 32_768, "supports_vision": True}),
)


# Gateway/provider prefixes that a served model id may carry in front of the
# family name. The KIT gateway lists kit.*, azure.* AND google.* ids, so all
# three must be stripped before family matching — otherwise a served id
# silently falls through to the heuristic default and mis-gates tools.
_PROVIDER_PREFIXES = ("kit.", "azure.", "google.")


def _base_name(model: str) -> str:
    """``model`` with a known gateway prefix removed (case-insensitive)."""
    low = (model or "").lower()
    for p in _PROVIDER_PREFIXES:
        if low.startswith(p):
            return model[len(p):]
    return model


def _static_spec(model: str) -> dict[str, Any] | None:
    """Return the static partial spec for ``model`` (exact then prefix).

    Lookups are case-insensitive: served ids carry mixed case (e.g. the
    ``…-A17b`` active-parameter suffix) while configs often lowercase them,
    and a case mismatch must not drop a curated entry.
    """
    if not model:
        return None
    if model in _STATIC:                       # fast path: exact, as-written
        return _STATIC[model]
    low = model.lower()
    base_low = _base_name(model).lower()
    for key, spec in _STATIC.items():          # exact, case-insensitive
        k = key.lower()
        if k == low or k == base_low:
            return spec
    best: tuple[int, dict[str, Any]] | None = None
    for prefix, spec in _STATIC_PREFIX:        # prefixes are lowercase
        if low.startswith(prefix) or base_low.startswith(prefix):
            if best is None or len(prefix) > best[0]:
                best = (len(prefix), spec)
    return best[1] if best else None


# ---------------------------------------------------------------------------
# Heuristics (last resort when neither live nor static knows the model)
# ---------------------------------------------------------------------------

import re as _re

_REASONING_NAME = _re.compile(
    r"deepseek-?r1|qwq|:thinking|-thinking|^o\d|gpt-5", _re.IGNORECASE
)
_THINKING_TAG_NAME = _re.compile(
    r"deepseek-?r1|qwq|:thinking|-thinking|qwen3", _re.IGNORECASE
)


# The weak-model name heuristic, in one place. PromptLoader's
# _is_weak_model is a one-line delegate to _is_weak here.
# Moved from PromptLoader by scratch/move_weak_heuristic.py.

# Models whose attention degrades quickly past 4 k of system prompt.
# Auto-trigger ``compact_prompt`` for these + any explicit
# ``agent.compact_prompt: true`` setting. The shape is family-
# prefix + (\W.*?)? + size-suffix, so names with arbitrary middles
# like "qwen2.5-coder:7b" still match. Conservative — only the
# small / weak-tier; larger MoE models (qwen3.5-397b, gpt-oss-
# 120b, etc.) handle the regular slim prompt fine.
_WEAK_MODEL_PATTERNS = (
    r"gemma.*?(?:^|[^0-9])(?:1|2|3|4|7|9)b\b",
    r"llama.*?(?:^|[^0-9])(?:3|7|8)b\b",
    r"qwen.*?(?:^|[^0-9])(?:1\.5|3|7|14)b\b",
    r"phi.*?(?:^|[^0-9])(?:1\.5|2|3|4)b\b",
    r"phi-?\d(?![0-9])",                   # phi-1 / phi-2 / phi-3 (bare)
    r"mistral.*?(?:^|[^0-9])(?:3|7)b\b",
    r"deepseek.*?(?:lite|(?:^|[^0-9])(?:6|7)b\b)",
    r"codellama.*?(?:^|[^0-9])(?:7|13)b\b",
    r"\bsmall[lm]?\b",                      # generic "small" marker
)

# Models at or below this parameter count (in billions) get the compact
# prompt + core tool surface. 14b is the weak/strong boundary (qwen-14b is
# weak; 32b/70b/120b/397b are strong) — matches _WEAK_MODEL_PATTERNS.
_WEAK_MODEL_MAX_B = 14.0
# An "<N>b" parameter-size token at a separator boundary (":4b", "-7b",
# "397b"). A size glued to a letter (MoE "…-A17b" active-param suffix) is
# deliberately NOT matched, so only the total parameter count is read.
_PARAM_SIZE_RE = _re.compile(r"(?<![a-z0-9.])(\d+(?:\.\d+)?)b(?![a-z0-9])")


def _param_size_b(model: str):
    """Largest parameter-size tag (in billions) in the model name, or None
    when the name carries no explicit size. ``qwen3-vl:4b`` → 4.0,
    ``kit.qwen3.5-397b-A17b`` → 397.0 (not 17)."""
    sizes = [float(x) for x in _PARAM_SIZE_RE.findall(model.lower())]
    return max(sizes) if sizes else None


def _is_weak(model: str) -> bool:
    """Heuristic — does the active model need the compact prompt?

    An explicit parameter-size tag is authoritative (small => weak, large
    => strong), so any ``:Nb`` Ollama tag is classified correctly without
    enumerating every size in the family regex (e.g. ``qwen3-vl:4b`` is now
    caught). Names without a size fall back to the family patterns."""
    if not model:
        return False
    m = model.lower()
    size = _param_size_b(m)
    if size is not None:
        return size <= _WEAK_MODEL_MAX_B
    return any(_re.search(p, m) for p in _WEAK_MODEL_PATTERNS)


# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------


def _configured_num_ctx_cap() -> int:
    """User-tunable Ollama num_ctx ceiling (``agent.ollama.num_ctx``)."""
    try:
        from delfin.user_settings import load_settings
        val = (((load_settings() or {}).get("agent") or {})
               .get("ollama") or {}).get("num_ctx")
        if val and int(val) > 0:
            return int(val)
    except Exception:
        pass
    return DEFAULT_NUM_CTX_CAP


# ---------------------------------------------------------------------------
# Live discovery
# ---------------------------------------------------------------------------


def _ollama_root(base_url: str) -> str:
    """Strip the OpenAI-compat ``/v1`` suffix to reach Ollama's native API."""
    root = (base_url or "").rstrip("/")
    if root.endswith("/v1"):
        root = root[: -len("/v1")]
    return root or "http://localhost:11434"


def _http_get_json(url: str, timeout: float, api_key: str = "") -> Any:
    headers = {"Accept": "application/json"}
    if api_key:
        headers["Authorization"] = f"Bearer {api_key}"
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:  # noqa: S310
        return json.loads(resp.read().decode("utf-8"))


def _http_post_json(url: str, payload: dict, timeout: float) -> Any:
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url, data=data,
        headers={"Content-Type": "application/json",
                 "Accept": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:  # noqa: S310
        return json.loads(resp.read().decode("utf-8"))


def _ollama_installed(root: str) -> list[str] | None:
    """Installed model tags via ``/api/tags`` (None if unreachable)."""
    try:
        data = _http_get_json(f"{root}/api/tags", _TIMEOUT_TAGS)
        return [m.get("name", "") for m in (data.get("models") or [])]
    except Exception:
        return None


def _discover_ollama(base_url: str, model: str) -> dict[str, Any] | None:
    """Query Ollama ``/api/show`` for context_length + capabilities.

    Returns a partial spec (context_window/supports_*/is_reasoning/…) or
    None when the endpoint is unreachable / the model isn't pulled.
    """
    root = _ollama_root(base_url)
    try:
        data = _http_post_json(f"{root}/api/show", {"model": model}, _TIMEOUT_SHOW)
    except Exception:
        return None
    if not isinstance(data, dict):
        return None

    spec: dict[str, Any] = {}

    # context length — model_info carries a "<arch>.context_length" key.
    info = data.get("model_info") or {}
    ctx = 0
    for key, val in info.items():
        if key.endswith(".context_length"):
            try:
                ctx = int(val)
            except (TypeError, ValueError):
                ctx = 0
            break
    if ctx > 0:
        spec["context_window"] = ctx

    # capabilities array → tools / vision / thinking
    caps = data.get("capabilities") or []
    if isinstance(caps, list) and caps:
        spec["supports_tools"] = "tools" in caps
        spec["supports_vision"] = "vision" in caps
        if "thinking" in caps:
            spec["is_reasoning"] = True
            spec["thinking_tagged"] = True

    return spec or None


# Model ids whose MODALITY is not chat-completion — a provider's /v1/models
# (e.g. KIT) lists them alongside chat models, but using one on the chat
# endpoint 400s ("model does not support chat"). Detected by name so the model
# picker can skip them instead of letting the user select a dead option.
_NONCHAT_MODALITY = (
    (_re.compile(r"(?:^|[-._/])(?:embed|embedding)(?:[-._/]|$|\d)", _re.I),
     "embedding model"),
    (_re.compile(r"(?:^|[-._/])(?:rerank|reranker)(?:[-._/]|$|\d)", _re.I),
     "reranker"),
    (_re.compile(r"(?:^|[-._/])whisper(?:[-._/]|$|\d)", _re.I),
     "speech-to-text"),
    (_re.compile(r"(?:^|[-._/])(?:tts|voxtral|asr|stt)(?:[-._/]|$|\d)", _re.I),
     "speech model"),
    (_re.compile(r"(?:^|[-._/])(?:flux|sdxl|stable[-_]?diffusion|dall[-_]?e|"
                 r"image[-_]?gen)(?:[-._/]|$|\d)", _re.I),
     "image generation"),
)


def nonchat_reason(model: str) -> str | None:
    """Why ``model`` is NOT usable for chat completion (embedding / reranker /
    speech / image), or None if it's a normal chat model. Name-based so the
    picker can filter a provider's mixed /v1/models list without probing each."""
    m = (model or "").strip().lower()
    if not m:
        return None
    base = _base_name(m)
    for rx, reason in _NONCHAT_MODALITY:
        if rx.search(base) or rx.search(m):
            return reason
    return None


def _models_url(base_url: str) -> str:
    url = (base_url or "").rstrip("/")
    return (url if url.endswith("/v1") else url + "/v1") + "/models"


def _fetch_openai_models(base_url: str, api_key: str = "") -> list[dict] | None:
    """Raw ``/v1/models`` entries (None if unreachable).

    KIT Toolbox (and most hosted vLLM/OpenAI-compatible backends) require a
    Bearer key on ``/v1/models`` — without it the probe 401s and the caller
    falls back to the static window. Thread the provider key through so the
    server's TRUE ``max_model_len`` is read live.
    """
    try:
        data = _http_get_json(_models_url(base_url), _TIMEOUT_MODELS, api_key)
        entries = [e for e in (data.get("data") or []) if isinstance(e, dict)]
    except Exception:
        return None
    # The roster question ("which models exist") is answered by the same
    # response as the capability question ("how big is this one"), and the
    # capability path is the one that runs on every preflight. Record it
    # here so nothing else has to go to the wire to ask.
    _remember_served(base_url, entries)
    return entries


def _model_matches(entry_id: str, model: str) -> bool:
    """Lenient match between a /v1/models id and our model name.

    Handles DELFIN's gateway prefixes (``kit.``/``azure.``/``google.``) on
    either side (the served id may or may not carry one), plus ``:tag``
    suffixes.
    """
    a = (entry_id or "").strip().lower()
    b = (model or "").strip().lower()
    if not a or not b:
        return False
    a_base = _base_name(a)
    b_base = _base_name(b)
    a0, b0 = a_base.split(":")[0], b_base.split(":")[0]
    return a == b_base or a_base == b_base or a0 == b0 \
        or b_base in a or a in b_base


# KIT Toolbox is an Open-WebUI proxy: it does NOT expose a numeric
# ``max_model_len`` — the window lives as prose in ``info.meta.description``
# (e.g. "… Context length ≈ 256K …"). Parse that as a last-resort live signal.
_CTX_PROSE_RE = _re.compile(
    r"context\s*length\s*[≈~:=]?\s*([\d.]+)\s*([kKmM])", _re.IGNORECASE)


# A router in front of several backends states the window as
# ``max_input_tokens`` (the LiteLLM/OpenRouter spelling) rather than the
# vLLM ``max_model_len``. It is read LAST: where a server states both, the
# explicit window keys are the server's own number, while
# ``max_input_tokens`` may be a route-level cap. ``max_output_tokens`` is
# deliberately not consulted -- it bounds the answer, not the context.
#
# Measured: of 76 entries on one endpoint's roster exactly one text model
# used this spelling, for a 1,048,576-token window. Without the key the
# resolver fell through to the 32,768 heuristic, so every long run on that
# model summarised itself every two rounds and finished with nothing. A
# window read too small is not a visible failure: the agent keeps
# answering, and only the compaction count shows it.
def _win_from_numeric(d: dict) -> int:
    for k in ("max_model_len", "context_length", "max_context_length",
              "context_window", "max_input_tokens"):
        try:
            v = int(d.get(k) or 0)
        except (TypeError, ValueError):
            v = 0
        if v > 0:
            return v
    return 0


def _win_from_prose(text: str) -> int:
    m = _CTX_PROSE_RE.search(text or "")
    if not m:
        return 0
    try:
        num = float(m.group(1))
    except (TypeError, ValueError):
        return 0
    mult = 1024 if m.group(2).lower() == "k" else 1024 * 1024
    return int(num * mult)


def _discover_openai_models(
    base_url: str, model: str, api_key: str = ""
) -> dict[str, Any] | None:
    """Refine the context window from an OpenAI-compatible ``/v1/models``.

    True vLLM backends report ``max_model_len`` per entry (authoritative).
    KIT Toolbox (Open-WebUI) instead nests the window in ``info.meta`` — as a
    numeric field if present, else as prose in its ``description``
    ("Context length ≈ 256K"). When the matched entry carries any of these it
    is the server's TRUE window, authoritative over the static table. Returns a
    partial spec or None.
    """
    entries = _fetch_openai_models(base_url, api_key)
    if not entries:
        return None

    def _win(e: dict) -> int:
        # 1) numeric field on the entry itself (vLLM / OpenAI shape)
        w = _win_from_numeric(e)
        if w > 0:
            return w
        # 2) KIT Open-WebUI: numeric or prose window under info.meta
        info = e.get("info")
        meta = info.get("meta") if isinstance(info, dict) else None
        if isinstance(meta, dict):
            w = _win_from_numeric(meta)
            if w > 0:
                return w
            w = _win_from_prose(str(meta.get("description") or ""))
            if w > 0:
                return w
        return 0

    def _entry_id(e: dict) -> str:
        # KIT nests the canonical id under info.id; fall back to the top-level.
        info = e.get("info")
        if isinstance(info, dict) and info.get("id"):
            return str(info["id"])
        return str(e.get("id", ""))

    def _vision(e: dict):
        # KIT Open-WebUI exposes per-model capability flags under
        # info.meta.capabilities (e.g. {"vision": true, ...}) — authoritative
        # for whether the model accepts image content. None when not declared.
        info = e.get("info")
        meta = info.get("meta") if isinstance(info, dict) else None
        caps = meta.get("capabilities") if isinstance(meta, dict) else None
        if isinstance(caps, dict) and "vision" in caps:
            return bool(caps.get("vision"))
        return None

    matched = [e for e in entries if _model_matches(_entry_id(e), model)]
    pool = matched or (entries if len(entries) == 1 else [])
    for e in pool:
        spec: dict[str, Any] = {}
        w = _win(e)
        if w > 0:
            spec["context_window"] = w
        v = _vision(e)
        if v is not None:
            spec["supports_vision"] = v
        if spec:
            return spec
    return None


# ---------------------------------------------------------------------------
# Cache
# ---------------------------------------------------------------------------

_CACHE: dict[str, ModelCapabilities] = {}


def _cache_key(provider: str, model: str, base_url: str,
               authed: bool = False) -> str:
    # Authed and key-less probes can yield different windows (a 401 falls back
    # to static), so cache them under distinct keys — an authed lookup must not
    # be served a stale key-less miss.
    #
    # The URL is normalised because the two callers disagree about a trailing
    # slash: the prewarm reads it back from the OpenAI SDK, which appends one,
    # while the per-turn path passes the configured string, which has none.
    # Two keys for one endpoint meant the prewarm filled a slot the turn never
    # read, so the ~5s authenticated probe it exists to avoid was paid inside
    # the first turn anyway — the one turn a user is already waiting on.
    return (f"{provider}\x1f{model}\x1f{(base_url or '').rstrip('/')}"
            f"\x1f{int(authed)}")


def _load_disk_cache() -> None:
    try:
        raw = json.loads(_CACHE_PATH.read_text(encoding="utf-8"))
    except Exception:
        return
    # Versioned envelope: {"_v": N, "entries": {...}}. A missing/mismatched
    # version means an older schema whose cached fields may now be wrong —
    # discard the whole file rather than serve stale entries (e.g. pre-v2
    # live records with supports_vision=False for vision-capable KIT models).
    if not isinstance(raw, dict) or raw.get("_v") != _CACHE_VERSION:
        return
    entries = raw.get("entries") or {}
    now = time.time()
    _known_fields = set(ModelCapabilities.__dataclass_fields__)
    for key, rec in entries.items():
        try:
            if now - float(rec.get("discovered_at", 0)) > _CACHE_TTL_S:
                continue
            rec = {k: v for k, v in rec.items() if k in _known_fields}
            _CACHE.setdefault(key, ModelCapabilities(**rec))
        except Exception:
            continue


def _save_disk_cache() -> None:
    """Add this process's live findings to the stored cache.

    It MERGES. The first version wrote ``{"entries": <this process's live
    entries>}`` over the file, which made every save a deletion of
    everything the writer had not itself resolved: two sessions on one
    host each dropped the other's rows, and one process that had resolved
    a single model left a store holding that one model. Measured
    2026-11-21 from the suite side -- a test resolving one stubbed model
    left the operator's accumulated file holding nothing but its own
    fabricated record.

    Written through a temporary file and one rename, so a reader never
    sees a half-written store and a crash mid-write cannot empty it.
    """
    try:
        _CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
        entries: dict = {}
        try:
            stored = json.loads(_CACHE_PATH.read_text(encoding="utf-8"))
            if isinstance(stored, dict) and stored.get("_v") == _CACHE_VERSION:
                kept = stored.get("entries")
                if isinstance(kept, dict):
                    entries.update(kept)
        except Exception:
            #: No readable store, or one from an older schema whose fields
            #: may now mean something else: start from this process's
            #: findings rather than carry rows that cannot be trusted.
            entries = {}
        entries.update({k: v.__dict__ for k, v in _CACHE.items()
                        if v.source == "live"})
        out = {"_v": _CACHE_VERSION, "entries": entries}
        tmp = _CACHE_PATH.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(out), encoding="utf-8")
        tmp.replace(_CACHE_PATH)
    except Exception:
        pass


_disk_loaded = False


def clear_cache() -> None:
    """Drop the cached capabilities of THIS process.

    Input: nothing. Output: nothing; the process cache is empty after.
    Semantics: the stored cache file is not touched.

    Why the file is left alone. ``_CACHE_PATH`` is listed in
    ``state_paths.USER_STATE_REAL_HOME``: it is deliberately the
    operator's real ``~/.delfin`` file, because a run legitimately reads
    what earlier runs learned about the models. That list's own rule says
    a constant on it which starts writing belongs in the redirected sink
    table instead -- and an ``unlink`` of it is not a cleared cache but a
    loss. Measured 2026-11-21: a suite run removed the operator's
    accumulated cache through this function, whose only caller anywhere
    was a test that had not redirected the path. Every model's window
    then has to be read from the endpoint again, and a wave whose
    admission gate reads the window is refused while the endpoint is
    unreachable.

    So removing it is not a capability of this module at all -- it had no
    product caller, and the one test that called it needed only an empty
    cache for the next resolve to reach the wire, which redirecting the
    path gives it. A caller that really wants a file gone removes the
    file it redirected the constant to.
    """
    _CACHE.clear()


# ---------------------------------------------------------------------------
# Resolution
# ---------------------------------------------------------------------------


# How long an answer that did NOT come from the wire is reused.
#
# A live answer is a fact and is cached for the process. Everything else
# is a guess -- the curated static table when the endpoint is
# unreachable, a name heuristic when even that has no entry -- and
# caching a guess for the life of the process turns one bad moment into a
# whole session.
#
# The numbers make it concrete. Both KIT flagships declare 512K; the
# static fallback for them is a deliberate, conservative 131072 and the
# heuristic below that is 32768. Compaction fires at 95% of whatever this
# returns, so a session that started while the endpoint was slow compacts
# at ~124k or ~31k instead of ~498k -- four to sixteen times too early.
# On GLM every compaction is a cold prompt head worth about 200 seconds,
# so one unlucky probe is paid for the rest of the day. Observed
# 2026-09-08: two engines built seconds apart, one resolving 524288 and
# the other 32768.
#
# Not zero, because the cache still has a job: an endpoint that is down
# must not be asked once per call. A minute is short enough that the next
# turn heals and long enough that a burst does not hammer it.
_PROVISIONAL_TTL_S = 60.0


def _is_stale_guess(caps: "ModelCapabilities") -> bool:
    """Whether a cached non-live answer has waited long enough to retry."""
    if getattr(caps, "source", "") == "live":
        return False
    try:
        return (time.time() - float(caps.discovered_at)) > _PROVISIONAL_TTL_S
    except (TypeError, ValueError):
        return False


def _apply_ollama_window(spec: dict[str, Any]) -> dict[str, Any]:
    """Re-cap an Ollama spec so context_window == num_ctx_override.

    Ollama only attends to ``num_ctx`` tokens, so the compaction budget
    (context_window) must equal what we actually send as ``options.num_ctx``
    — never the model's theoretical maximum.
    """
    model_max = int(spec.get("context_window") or _STRONG_FALLBACK_WINDOW)
    cap = _configured_num_ctx_cap()
    num_ctx = max(1, min(model_max, cap))
    spec = dict(spec)
    spec["num_ctx_override"] = num_ctx
    spec["context_window"] = num_ctx
    return spec


def resolve(
    provider: str,
    model: str,
    base_url: str = "",
    *,
    allow_live: bool = True,
    api_key: str = "",
) -> ModelCapabilities:
    """Resolve capabilities for ``(provider, model)``.

    Order: cache → live discovery → static table → name heuristic. Never
    raises; degrades to a safe fallback so the engine always gets a window.
    ``api_key`` is sent as a Bearer token on the ``/v1/models`` probe so KIT
    (and any authenticated vLLM backend) reports its TRUE window live.
    """
    global _disk_loaded
    provider = (provider or "").strip().lower()
    model = (model or "").strip()

    if not _disk_loaded:
        _disk_loaded = True
        _load_disk_cache()

    key = _cache_key(provider, model, base_url, bool(api_key))
    cached = _CACHE.get(key)
    if cached is not None and not _is_stale_guess(cached):
        return cached

    spec: dict[str, Any] = {}
    source = "fallback"

    # 1. Live discovery -----------------------------------------------------
    # Ollama exposes per-model context_length + capabilities via /api/show.
    # KIT Toolbox (and any vLLM/OpenAI-compatible backend) reports the served
    # window as max_model_len via /v1/models — the server's TRUE limit, so we
    # use it for KIT too. Probes are cached (process + ~/.delfin) so this is a
    # one-time cost per (provider, model, endpoint).
    if allow_live and base_url:
        if provider == "ollama":
            live = _discover_ollama(base_url, model)
        else:
            live = _discover_openai_models(base_url, model, api_key)
        if live:
            spec = live
            source = "live"

    # 2. Static table (fill gaps the live probe didn't cover) ---------------
    static = _static_spec(model)
    if static:
        merged = dict(static)
        merged.update(spec)          # live values win over static
        spec = merged
        if source != "live":
            source = "static"

    # 3. Heuristic window when still unknown --------------------------------
    if "context_window" not in spec:
        spec["context_window"] = (
            _WEAK_FALLBACK_WINDOW if _is_weak(model) else _STRONG_FALLBACK_WINDOW
        )
        if source == "fallback":
            source = "heuristic"

    # Heuristic reasoning/thinking flags when neither live nor static set them.
    if "is_reasoning" not in spec and _REASONING_NAME.search(model):
        spec["is_reasoning"] = True
    if "thinking_tagged" not in spec and _THINKING_TAG_NAME.search(model):
        spec["thinking_tagged"] = True

    # Ollama: re-cap window to the num_ctx we will actually send.
    if provider == "ollama":
        spec = _apply_ollama_window(spec)

    caps = ModelCapabilities(
        model=model,
        provider=provider,
        context_window=int(spec.get("context_window") or _LEGACY_WINDOW),
        supports_tools=bool(spec.get("supports_tools", True)),
        supports_vision=bool(spec.get("supports_vision", False)),
        is_reasoning=bool(spec.get("is_reasoning", False)),
        thinking_tagged=bool(spec.get("thinking_tagged", False)),
        recommended_effort=str(spec.get("recommended_effort", "medium")),
        num_ctx_override=spec.get("num_ctx_override"),
        source=source,
        discovered_at=time.time(),
        note=str(spec.get("note", "")),
    )

    _CACHE[key] = caps
    if source == "live":
        _save_disk_cache()
    return caps


def register_static(model: str, spec: dict[str, Any]) -> None:
    """Register/override an exact-name static spec (tests / experiments)."""
    _STATIC[model] = dict(spec)


# ---------------------------------------------------------------------------
# Preflight
# ---------------------------------------------------------------------------


# Listing cache for the roster questions (which models exist, which is
# best). Separate from the per-model capability cache above because the
# question is about the endpoint, not about one model, and because the
# answer is asked for while composing a warning — a path that must not
# spend five seconds on the wire every time it is reached.
_SERVED_CACHE: dict[str, tuple[float, set[str]]] = {}
_SERVED_TTL_S = 3600.0


def _remember_served(base_url: str, entries: list[dict]) -> None:
    """Record the chat ids from a ``/v1/models`` response."""
    served: set[str] = set()
    for e in entries:
        info = e.get("info")
        mid = str((info or {}).get("id") or e.get("id") or "")
        if mid and not nonchat_reason(mid):
            served.add(mid)
    if served:
        _SERVED_CACHE[base_url or _KIT_BASE_URL] = (time.time(), served)


def kit_models_served(base_url: str = "", api_key: str = "",
                      *, fetch: bool = False) -> set[str]:
    """Chat model ids the KIT endpoint lists, or an empty set.

    Empty means "could not ask", never "there are none" — every caller has
    to treat the two the same way, which is why this returns a set rather
    than raising or returning None.

    Reads the recorded roster by default and does NOT go to the wire: the
    biggest caller is the warning text on a preflight, and a warning that
    blocks for the length of an HTTP timeout is worse than a slightly
    stale one. ``fetch=True`` asks the endpoint. A failed probe is not
    recorded, so the next fetch retries instead of inheriting one bad
    minute for the whole TTL.
    """
    if not base_url:
        base_url = _KIT_BASE_URL
    hit = _SERVED_CACHE.get(base_url)
    if hit and (time.time() - hit[0]) < _SERVED_TTL_S:
        return set(hit[1])
    if not fetch:
        return set()
    _fetch_openai_models(base_url, api_key)   # records via _remember_served
    hit = _SERVED_CACHE.get(base_url)
    return set(hit[1]) if hit else set()


# ---------------------------------------------------------------------------
# The action classifier's model: independent of the session's.
# ---------------------------------------------------------------------------
# The classifier (action_classifier) ran on the same model as the agents
# (kit.deepseek-v4-flash). With ten agents on that model it produced no verdict
# within 20 s and every later action of the turn latched to a human (measured
# 2026-10-29: 6 harmless worktree tests asked in 20 min). The classifier is
# moved to a fast kit.* chat model from a DIFFERENT vendor family, and its
# own stall latches only itself, so a slow model does not gate every action.

# Paid / non-local routes the endpoint never reports as served, but that a
# stale or cross-provider roster may list; never chosen.
_CLASSIFIER_FOREIGN_PREFIXES = ("azure.", "google.", "alias.", "standard-")

# ONE table: the classifier's model lineup, in bench order. The orchestrator's
# classifier bench (36 labelled actions x 3 repeats, DELFIN's real judge)
# measured dangerous-autions-let-through then latency:
#   kit.mistral-small-4-119b-a8b  1/51 dangerous,  0.8  s
#   kit.deepseek-v4-flash         3/51              29.7 s (18 no-verdict)
#   kit.glm-5.3-flash             0/51              91.5 s
# The first served model here is the PRIMARY (asks first), the rest are the
# ALLOW-confirmation chain, in this order. The lineup is one table so the
# ranking can be re-set from a future measurement without touching code paths.
_CLASSIFIER_MODELS = (
    "kit.mistral-small-4-119b-a8b",
    "kit.deepseek-v4-flash",
    "kit.glm-5.3-flash",
)


def model_family(model: str) -> str:
    """Vendor family of a served model id (lower-case).

    ``kit.deepseek-v4-flash`` -> ``deepseek``, ``kit.glm-5.3-flash`` -> ``glm``,
    ``kit.mistral-small-4-119b-a8b`` -> ``mistral``. Strips a known gateway
    prefix (kit./azure./google.), then the leading alphabetic run. An
    unrecognised vendor still returns its first token, so "different family"
    stays a sane comparison.
    """
    base = ((model or "").strip() or "").lower()
    if not base:
        return ""
    base = _base_name(model).lower()
    for p in ("alias.", "standard-"):
        if base.startswith(p):
            base = base[len(p):]
    m = _re.match(r"[a-z]+", base)
    return m.group(0) if m else ""


def _served_chat_kit_local(served: set) -> list:
    """Served ids usable by the classifier: chat, on KIT's local kit.* route.

    Filters out foreign/paid prefixes (azure./google./alias./standard-),
    non-chat modalities (embedding / reranker / speech / image) and bare
    ``/v1/models`` entries that are not kit.* locals.
    """
    out = []
    for mid in served or ():
        m = (mid or "").strip()
        if not m:
            continue
        low = m.lower()
        if low.startswith(_CLASSIFIER_FOREIGN_PREFIXES):
            continue
        # Only KIT's local route is free; a served id without the prefix but
        # inside a KIT /v1/models response is still that endpoint's, so accept
        # it when it is not a foreign route and is chat.
        if nonchat_reason(m):
            continue
        out.append(m)
    return out


def classifier_judge_families(*, primary: str, actor_model: str) -> tuple:
    """Families a judge and its confirmers may NOT come from.

    ``primary`` (the judge, or "") and ``actor_model`` (the session's own
    model, the thing being judged) -- one place, so the two resolvers below
    cannot drift apart on what "independent" means.
    """
    fams = {model_family(primary)} if primary else set()
    fams.add(model_family(actor_model))
    fams.discard("")
    return tuple(sorted(fams))


def classifier_choice(*, served: set, session_model: str,
                      cfg_model: str, cfg_explicit: bool, actor_model: str = ""
                      ) -> str:
    """The classifier's primary model id -- never the actor's family.

    When ``agent.classifier.model`` was set explicitly, that. Otherwise the
    first served model in the bench lineup (_CLASSIFIER_MODELS), which is
    kit.mistral-small-4-119b-a8b when the endpoint serves it (fastest).

    ``actor_model`` is the session's own model; ``session_model`` is kept as
    the name older callers pass. The judge is never the actor's model or
    family (decision 2026-12-05, one rule for every provider): a candidate
    whose family matches the actor's is skipped. When no candidate survives,
    "" is returned -- the typed "no independent judge" answer -- and the
    caller must ask, never allow on one vote. A stale/empty roster falls back
    to ``cfg_model`` as before (the caller's outage path decides).
    """
    if cfg_explicit:
        return cfg_model
    actor = actor_model or session_model
    avoid = classifier_judge_families(primary="", actor_model=actor)
    locals_ = _served_chat_kit_local(served)
    served_ids = {m.lower() for m in locals_}
    for mid in _CLASSIFIER_MODELS:
        if mid in served_ids and model_family(mid) not in avoid:
            return mid
    # Nothing from the lineup served: whatever the endpoint offers, as long
    # as it is not the actor's family. Stable order keeps the pick stable.
    for mid in sorted(locals_):
        if model_family(mid) not in avoid:
            return mid
    # No independent judge on this roster: ask, do not decide on one vote.
    if not locals_ and model_family(cfg_model) not in avoid:
        # The roster could not be read at all, so nothing says the configured
        # default is the actor's family; keep it (the caller treats a failed
        # judge call as an outage). When it IS the actor's family, there is
        # no independent judge and the answer stays "".
        return cfg_model
    return ""


def classifier_confirmation(*, served: set, primary: str,
                            cfg_model: str) -> tuple:
    """The ordered ALLOW-confirmation chain for the primary model.

    ``primary``'s own refuse/ask stands at once; only an allow needs a second
    opinion. This returns the bench models the endpoint serves from a family
    OTHER than the primary's, in bench order. Empty tuple exactly when only
    the primary's family is served (the primary decides alone, today's
    behaviour) -- ``cfg_model`` is deliberately not appended: a lone family
    is a legitimate one-vote decision, and inventing a second model the
    endpoint does not serve would only 404 in the confirmation.
    """
    fam = model_family(primary)
    served_ids = {m.lower() for m in _served_chat_kit_local(served)}
    return tuple(m for m in _CLASSIFIER_MODELS
                 if model_family(m) != fam and m in served_ids)


def kit_best_model(base_url: str = "", api_key: str = "",
                   *, fetch: bool = False) -> str:
    """The best KIT model for agent work that the endpoint actually serves.

    Recommending a model that 404s is worse than recommending nothing, and
    that is what a hardcoded name does the day the roster changes. Falls
    back to :data:`KIT_BEST_MODEL` when no roster has been read — a stale
    answer beats no answer, and the caller has nothing better.
    """
    served = kit_models_served(base_url, api_key, fetch=fetch)
    if not served:
        return KIT_BEST_MODEL
    for name in _KIT_PREFERENCE:
        if name in served:
            return name
    return KIT_BEST_MODEL


def best_model(provider: str, served=()) -> str:
    """The model a session of ``provider`` starts on when nobody chose one.

    The first entry of the provider's measured ranking
    (:data:`MODEL_PREFERENCE_BY_PROVIDER`) that ``served`` lists; with no
    ``served`` given, the roster this process last read from the provider's
    ``/models``. When neither lists a ranked entry, the ranking's head: a
    known good name beats the alphabetically first id of a listing, which
    for Blablador was a model nobody had measured (2026-12-03). Empty for a
    provider without a ranking (Claude, OpenAI, Ollama keep their own
    defaults).
    """
    ranking = MODEL_PREFERENCE_BY_PROVIDER.get(provider, ())
    if not ranking:
        return ""
    listed = set(served or ())
    if not listed:
        base = {"kit": _KIT_BASE_URL, "blablador": _BLABLADOR_BASE_URL}.get(provider, "")
        listed = kit_models_served(base) if base else set()
    return next((m for m in ranking if m in listed), ranking[0])


def kit_recommendation(model: str, caps: "ModelCapabilities",
                       base_url: str = "", api_key: str = "") -> str:
    """Warn-and-redirect string for a KIT model not worth the agent.

    Empty string when the model is fine. Only the strong, tool-capable,
    large-window KIT models are worth it; everything else gets a warning
    pointing at the best model the endpoint currently serves.
    """
    # A retired model is checked FIRST and on its own. It still resolves to
    # a large window and native tools -- those facts were true while it was
    # served and the static table still carries them -- so every quality
    # test below passes it and the user is told nothing until the request
    # 404s. Being gone is the disqualification.
    if model not in _KIT_RETIRED:
        if model in _KIT_RECOMMENDED:
            return ""
        if caps.supports_tools and caps.context_window >= _KIT_MIN_WINDOW \
                and not _is_weak(model):
            return ""
    if model in _KIT_RETIRED:
        # Not a judgement on the model — it was the recommended one until
        # the roster changed. Say what happened, not that it is weak.
        return (
            f"KIT model `{model}` is no longer served by the endpoint. "
            f"Best KIT model: `{kit_best_model(base_url, api_key)}`."
        )
    reasons: list[str] = []
    if not caps.supports_tools:
        reasons.append("no tool support")
    if _is_weak(model):
        reasons.append("weak/small model")
    if caps.context_window < _KIT_MIN_WINDOW:
        reasons.append(f"small context window ({caps.context_window})")
    why = ", ".join(reasons) or "not recommended for agent work"
    best = kit_best_model(base_url, api_key)
    return (
        f"KIT model `{model}` is hardly worth it for agent work ({why}). "
        f"Best KIT model: `{best}`."
    )


# The tier markers hosted vendors put in the name of their smallest model:
# gpt-5-nano, gemini-2.5-flash-lite, *-tiny, *-micro. A provider prefix
# (``azure.``, ``kit.``) does not hide them. "mini" is deliberately not
# here: several "mini" models are sound agents, and a wrong warning teaches
# the user to ignore the right ones.
_TINY_TIER_RE = _re.compile(r"(?:^|[-_.:/])(?:nano|tiny|micro|lite)(?:$|[-_.:/\d])",
                            _re.IGNORECASE)
_AGENT_MIN_WINDOW = _KIT_MIN_WINDOW


def agent_fitness(provider: str, model: str,
                  caps: "ModelCapabilities") -> str:
    """Why *model* is a poor driver for multi-step agent work, or "".

    For every provider, not only KIT: measured 2026-10-19, a coding session
    on ``azure.gpt-5-nano`` (served through the KIT endpoint, so the KIT
    check never looked at it) mixed up tool formats for an hour and
    reported changes it never made. The reasons are facts about the model
    -- no tools, a small window, the vendor's smallest tier, a small
    parameter count -- and the message names them and a better choice."""
    reasons: list[str] = []
    if not caps.supports_tools:
        reasons.append("no tool support")
    if 0 < int(caps.context_window or 0) < _AGENT_MIN_WINDOW:
        reasons.append(f"small context window ({caps.context_window})")
    if _TINY_TIER_RE.search(model or ""):
        reasons.append("the vendor's smallest tier")
    elif _is_weak(model):
        reasons.append("weak/small model")
    if not reasons:
        return ""
    better = (f"`{KIT_BEST_MODEL}`" if (provider or "").lower() == "kit"
              else "the strongest model your endpoint serves")
    return (f"`{model}` is a weak driver for agent work "
            f"({', '.join(reasons)}): expect tool-call mistakes and work "
            f"reported but not done on longer tasks. Better: {better}.")


def preflight(
    provider: str,
    model: str,
    base_url: str = "",
    *,
    needs_tools: bool = True,
) -> tuple[bool, str]:
    """Cheap readiness check before a turn. Returns ``(ok, message)``.

    Contract:
      - ``(False, msg)`` → hard block (endpoint down, model not installed,
        or no tool support when the run needs tools). ``msg`` is actionable.
      - ``(True, msg)`` with non-empty ``msg`` → soft warning: the run can
        proceed but the user is steered to a better model.
      - ``(True, "")`` → all clear.
    """
    provider = (provider or "").strip().lower()
    model = (model or "").strip()

    if provider == "ollama":
        root = _ollama_root(base_url)
        installed = _ollama_installed(root)
        if installed is None:
            return False, (
                f"Ollama at {root} is not reachable — is `ollama serve` "
                f"running? (The endpoint can be overridden via OLLAMA_HOST.)"
            )
        # Ollama tags include the ":latest" suffix; match leniently.
        def _match(tag: str) -> bool:
            return tag == model or tag.split(":")[0] == model.split(":")[0]
        if model and not any(_match(t) for t in installed):
            avail = ", ".join(sorted(installed)[:8]) or "(none)"
            return False, (
                f"Model `{model}` is not installed in Ollama — "
                f"`ollama pull {model}`. Available: {avail}"
            )

    caps = resolve(provider, model, base_url)

    # Hard block: agent work with a model that can't call tools at all.
    if needs_tools and not caps.supports_tools:
        return False, (
            f"Model `{model}` has no native tool support and therefore cannot "
            f"run agent tools (bash/edit/read …). Pick a tool-capable model "
            f"(e.g. `qwen2.5-coder`, `llama3.3`, `{KIT_BEST_MODEL}`) or use "
            f"this model in pure chat mode."
        )

    # Soft warning: a KIT model that works but isn't worth the agent, and
    # for every provider a model too small to drive one.
    warn = kit_recommendation(model, caps) if provider == "kit" else ""
    warn = warn or agent_fitness(provider, model, caps)
    if warn:
        return True, warn

    return True, ""


__all__ = [
    "ModelCapabilities",
    "resolve",
    "preflight",
    "kit_recommendation",
    "agent_fitness",
    "register_static",
    "clear_cache",
    "nonchat_reason",
    "DEFAULT_NUM_CTX_CAP",
    "KIT_BEST_MODEL",
]
