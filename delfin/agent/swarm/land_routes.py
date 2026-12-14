"""Where the land gate sends a review, and which interpreter runs a repository's tests.

Two lookups the gate in :mod:`delfin.agent.swarm.land` makes per call
instead of once per process:

* :func:`review_route` -- the endpoint and the credential NAME for a reviewer
  model id. A wave's reviewers run on KIT and on Blablador; a single fixed
  KIT endpoint answered every Blablador id with HTTP 400, so no Blablador
  reviewer could be calibrated. The provider of an id is resolved through
  the product's existing answers (``pricing.infer_provider``, the ranked
  rosters ``model_capabilities.MODEL_PREFERENCE_BY_PROVIDER``, and each
  provider's own ``/models`` listing), and the endpoint and key name through
  the swarm's provider table (``realrun.provider_endpoint`` and
  ``realrun.PROVIDER_KEYS``). Nothing here is a second table.
* :func:`test_python` -- the interpreter a worktree's tests run on, from the
  ONE per-repository setting ``agent.swarm.test_python_by_repo``
  (``{repository path: interpreter}``); every repository it does not name,
  DELFIN's own included, keeps ``agent.swarm.test_python`` (``land.PYCI``).

Both fail closed: a model whose provider cannot be resolved, or whose
provider bills per token or has no known endpoint, is not sent anywhere.
"""
from __future__ import annotations

from pathlib import Path


def review_provider(model: str) -> str:
    """The provider that serves ``model``, or "" when none can be named.

    Asked in order, the first answer wins: the id's own form
    (``pricing.infer_provider``: ``kit.`` and the named Blablador aliases),
    the product's ranked rosters, then the ``/models`` listing of each
    ranked provider (read with that provider's own key, cached for an hour
    by ``kit_models_served``). An id served by none of them is "".
    """
    from delfin.agent.model_capabilities import (
        MODEL_PREFERENCE_BY_PROVIDER,
        kit_models_served,
    )
    from delfin.agent.pricing import infer_provider

    from . import land
    mid = (model or "").strip()
    if not mid:
        return ""
    found = infer_provider(mid)
    if found:
        return found
    for provider, ranked in MODEL_PREFERENCE_BY_PROVIDER.items():
        if mid in ranked:
            return provider
    for provider in MODEL_PREFERENCE_BY_PROVIDER:
        base, key_name = provider_route(provider)
        key = land.kit_key(key_name) if key_name else ""
        if base and key and mid in kit_models_served(base, key, fetch=True):
            return provider
    return ""


def provider_route(provider: str) -> tuple[str, str]:
    """``(base URL, credential name)`` of ``provider``, "" for what is unknown.

    The swarm's provider table answers; KIT keeps the gate's own settings
    (``agent.swarm.review_base_url`` and ``review_key_name``), so a KIT id
    reaches exactly the endpoint it reached before this lookup existed.
    """
    from . import land
    from .realrun import PROVIDER_KEYS, provider_endpoint
    base = provider_endpoint(provider)
    if base and base == land._kit_base_url():
        return land.KIT_BASE_URL, land.REVIEW_KEY_NAME
    return base, PROVIDER_KEYS.get(str(provider or "").strip().lower(), "")


def review_route(model: str) -> tuple[str, str]:
    """``(base URL, credential name)`` a review by ``model`` is sent to.

    Raises RuntimeError, having sent nothing, when the provider is unknown,
    bills per token (a review sends the repository's diff, and spending a
    person's money on that is not this gate's decision), or has no endpoint
    or credential name in the provider table.
    """
    from delfin.agent.pricing import NON_BILLING_PROVIDERS
    provider = review_provider(model)
    if not provider:
        raise RuntimeError(f"no provider is known to serve {model!r}; "
                           "the review was not sent")
    if provider not in NON_BILLING_PROVIDERS:
        raise RuntimeError(f"{model!r} is served by {provider}, which bills per "
                           "token; a review is sent only to a non-billing provider")
    base, key_name = provider_route(provider)
    if not (base and key_name):
        raise RuntimeError(f"{model!r} is served by {provider}, whose endpoint or "
                           "credential is not in the provider table; the review "
                           "was not sent")
    return base, key_name


def test_python(wt) -> str:
    """The interpreter the tests of worktree ``wt`` run on.

    The repository is the one the worktree belongs to (its git common
    directory's parent), resolved through the gate's ``safe_git``; a path
    ``agent.swarm.test_python_by_repo`` names maps to its interpreter, any
    other to ``land.PYCI``. An unset mapping asks git nothing.
    """
    from . import land
    by_repo = land._S.get("test_python_by_repo") or {}
    if not isinstance(by_repo, dict) or not by_repo:
        return land.PYCI
    common = land.git(["rev-parse", "--path-format=absolute", "--git-common-dir"],
                      wt).stdout.strip()
    if not common:
        return land.PYCI
    repo = Path(common).resolve()
    repo = repo.parent if repo.name == ".git" else repo
    for path, python in by_repo.items():
        if python and Path(str(path)).expanduser().resolve() == repo:
            return str(python)
    return land.PYCI
