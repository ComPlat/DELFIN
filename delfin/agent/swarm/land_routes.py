"""Where the land gate sends a review, and how a repository's tests run (interpreter, variables).

Three lookups the gate in :mod:`delfin.agent.swarm.land` makes per call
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
  per-repository setting ``agent.swarm.test_python_by_repo``
  (``{repository path: interpreter}``); every repository it does not name,
  DELFIN's own included, keeps ``agent.swarm.test_python`` (``land.PYCI``).
* :func:`test_cage` -- the variables a worktree's caged tests get, from
  ``agent.swarm.test_env_by_repo`` (``{repository path: {VAR: value}}``),
  resolved by the same :func:`_by_repo`; checked, and nothing for any
  repository it does not name.

All fail closed: a model whose provider cannot be resolved, or whose
provider bills per token or has no known endpoint, is not sent anywhere; a
variable that would weaken the cage refuses the run.
"""
from __future__ import annotations

import os
import re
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


def _by_repo(wt, key: str):
    """The value the setting ``agent.swarm.<key>`` maps the repository of
    worktree ``wt`` to, or None.

    The repository is the one the worktree belongs to (its git common
    directory's parent), resolved through the gate's ``safe_git``; a mapping
    key is a repository path. An unset mapping asks git nothing. The one
    resolver of every ``*_by_repo`` setting.
    """
    from . import land
    by_repo = land._S.get(key) or {}
    if not isinstance(by_repo, dict) or not by_repo:
        return None
    common = land.git(["rev-parse", "--path-format=absolute", "--git-common-dir"],
                      wt).stdout.strip()
    if not common:
        return None
    repo = Path(common).resolve()
    repo = repo.parent if repo.name == ".git" else repo
    for path, value in by_repo.items():
        if value and Path(str(path)).expanduser().resolve() == repo:
            return value
    return None


def test_python(wt) -> str:
    """The interpreter the tests of worktree ``wt`` run on: the one
    ``agent.swarm.test_python_by_repo`` maps its repository to
    (:func:`_by_repo`), else ``land.PYCI``."""
    from . import land
    return str(_by_repo(wt, "test_python_by_repo") or land.PYCI)


#: A variable name ``test_env_by_repo`` may set.
_ENV_NAME = re.compile(r"^[A-Z_][A-Z0-9_]*$")
#: Names it may not set: the cage's own (HOME, the XDG and temp directories),
#: the interpreter's (PATH, PYTHON*, the dynamic loader's LD_*), git's, and the
#: shell start-up files a ``sh -c`` reads.
_ENV_REFUSED = frozenset({"PATH", "HOME", "BASH_ENV", "ENV", "TMPDIR", "TMP", "TEMP"})
_ENV_REFUSED_PREFIXES = ("PYTHON", "LD_", "XDG_", "GIT_")
_ENV_REFUSED_PARTS = ("KEY", "TOKEN", "SECRET", "PASSWORD")


def test_cage(wt) -> dict:
    """What the caged test run of worktree ``wt`` adds for its repository:
    ``{"env": {VAR: value}, "read": [paths]}``, or ``{}``.

    From ``agent.swarm.test_env_by_repo`` (``{repository path: {VAR: value}}``,
    resolved like ``test_python_by_repo`` by :func:`_by_repo`): every
    repository it does not name, DELFIN's own included, gets nothing, so its
    land tests see what CI sees. A value that is an absolute path is bound
    into the cage read-only (``branch_cage.argv``'s ``read``; a program with its
    environment's prefix): a file under a home directory or /tmp is otherwise
    hidden there and the variable would name nothing.

    Fails closed: raises ``branch_cage.CageUnavailable`` -- every caller's
    "the tests were not run" -- for a mapping that is not ``{name: string}``,
    a name outside ``^[A-Z_][A-Z0-9_]*$`` or one that would weaken the cage or
    the interpreter (PATH, PYTHON*, LD_*, HOME, XDG_*, GIT_*, BASH_ENV, ENV,
    the temp directories, a name holding KEY, TOKEN, SECRET or PASSWORD, any
    name the cage would drop as a secret), a value with a NUL, and an absolute
    path that does not exist.
    """
    from . import branch_cage
    got = _by_repo(wt, "test_env_by_repo")
    if got is None:
        return {}

    def refuse(why: str):
        raise branch_cage.CageUnavailable(
            f"agent.swarm.test_env_by_repo {why}; the tests were not run")
    if not isinstance(got, dict):
        refuse("maps this repository to something that is not {name: value}")
    env: dict[str, str] = {}
    read: list[str] = []
    for name, value in got.items():
        name = str(name)
        if not _ENV_NAME.match(name):
            refuse(f"names {name[:40]!r}, which is not a variable name")
        if (name in _ENV_REFUSED or name.startswith(_ENV_REFUSED_PREFIXES)
                or any(p in name for p in _ENV_REFUSED_PARTS)
                or name not in branch_cage.scrub_env({name: "x"}, base={})):
            refuse(f"may not set {name}: it would weaken the cage or the interpreter")
        if not isinstance(value, str) or "\0" in value:
            refuse(f"sets {name} to something that is not a string")
        if os.path.isabs(value):
            if not os.path.exists(value):
                refuse(f"sets {name} to a path that does not exist")
            read.append(value)
        env[name] = value
    return {"env": env, "read": read} if env else {}
