"""One chat completion through DELFIN's own provider table.

The endpoint and the credential NAME come from
``delfin.agent.swarm.land_routes.provider_route`` and the key from the same
store the swarm's reviewer reads (``land.kit_key``): no second place that
knows where a provider lives. Only non-billing providers are accepted, and
only the primary key of each (a numbered spare key is never used here).
"""
from __future__ import annotations

import json
import time
import urllib.error
import urllib.request

ALLOWED_KEYS = frozenset({"KIT_TOOLBOX_API_KEY", "BLABLADOR_API_KEY"})
MAX_TOKENS = 6000
TIMEOUT_S = 300


def route(provider: str) -> tuple[str, str]:
    from delfin.agent.pricing import NON_BILLING_PROVIDERS
    from delfin.agent.swarm.land_routes import provider_route
    if provider not in NON_BILLING_PROVIDERS:
        raise RuntimeError(f"{provider} bills per token; the harness does not use it")
    base, key_name = provider_route(provider)
    if key_name not in ALLOWED_KEYS:
        raise RuntimeError(f"{provider} resolves to credential {key_name}, not allowed here")
    return base, key_name


def chat(provider: str, model: str, messages: list[dict], *, seed: int,
         temperature: float) -> tuple[str, dict]:
    """``(text, meta)``; meta records the served model id and the token usage."""
    from delfin.agent.swarm import land
    base, key_name = route(provider)
    key = land.kit_key(key_name)
    if not key:
        raise RuntimeError(f"no {key_name} available")
    body = json.dumps({"model": model, "messages": messages, "seed": seed,
                       "temperature": temperature, "max_tokens": MAX_TOKENS}).encode()
    last = ""
    for attempt in range(5):
        req = urllib.request.Request(
            base + "/chat/completions", data=body,
            headers={"Authorization": "Bearer " + key, "Content-Type": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=TIMEOUT_S) as r:
                data = json.loads(r.read())
            choice = data["choices"][0]
            text = (choice["message"].get("content") or "").strip()
            return text, {"served": data.get("model", model), "usage": data.get("usage", {}),
                          "finish": choice.get("finish_reason")}
        except urllib.error.HTTPError as exc:
            last = f"HTTP {exc.code}"
            if exc.code not in (408, 429, 500, 502, 503, 504):
                raise RuntimeError(last) from exc
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last = type(exc).__name__
        time.sleep(min(60, 8 * (attempt + 1)))
    raise RuntimeError(f"no answer after 5 attempts ({last})")
