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
  ``agent.swarm.test_env_by_repo`` (``{repository path: {"prefix": "SQC_",
  "env": {VAR: value}}}``), resolved by the same :func:`_by_repo`; checked,
  and nothing for any repository it does not name.

Both resolve the repository the harness owns for the run, never one the
member's worktree names (:func:`_by_repo`).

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


def _by_repo(wt, key: str, run: str):
    """The value the setting ``agent.swarm.<key>`` maps the repository of
    worktree ``wt`` to, or None. The one resolver of every ``*_by_repo``
    setting.

    The repository is the one the HARNESS owns for ``run``
    (``landcheck.operator_repo``: the run's ``state["repo"]``), never one the
    worktree names: its ``.git`` file and its gitdir's ``commondir`` are the
    member's to write, and a member that pointed them at another repository
    would otherwise get that repository's interpreter, variables and binds.
    There is no fallback to the worktree: with the mapping set, a call that
    names no run, or a run whose state names no repository, raises
    ``branch_cage.CageUnavailable`` (the tests are not run). The repository's
    git common directory's parent is compared with each mapping key; an unset
    mapping asks git nothing.
    """
    from . import land
    from .branch_cage import CageUnavailable
    from .landcheck import operator_repo
    by_repo = land._S.get(key) or {}
    if not isinstance(by_repo, dict) or not by_repo:
        return None
    try:
        if not run:
            raise ValueError("no run is named")
        where = operator_repo(run, wt, strict=True)
    except ValueError as exc:
        raise CageUnavailable(f"agent.swarm.{key} is set and the repository of "
                              f"{Path(wt).name} cannot be told ({exc}); the tests "
                              "were not run") from exc
    common = land.git(["rev-parse", "--path-format=absolute", "--git-common-dir"],
                      where).stdout.strip()
    if not common:
        return None
    repo = Path(common).resolve()
    repo = repo.parent if repo.name == ".git" else repo
    for path, value in by_repo.items():
        if value and Path(str(path)).expanduser().resolve() == repo:
            return value
    return None


def test_python(wt, run: str) -> str:
    """The interpreter the tests of worktree ``wt`` (of ``run``) run on.

    Three answers, in this order: an exact path ``agent.swarm.
    test_python_by_repo`` maps the repository to (:func:`_by_repo`, the
    operator's setting); else the ENVIRONMENT the SHIPPED default names for
    the repository (:mod:`repo_python`: the checkout's NAME, ``sqc`` ->
    ``sqc``, resolved on this host, configured per name by ``agent.swarm.
    test_python_env_by_repo``); else ``land.PYCI``. A repository the shipped
    table does not name, or one whose environment is not installed here, is
    answered exactly as before this default existed -- no path is handed out
    that is not there, and git is asked nothing for an unnamed repository.
    The repository is the run's (``landcheck.operator_repo``), never one the
    member's worktree names; an unreadable state falls back rather than
    refusing, because the shipped default must not break a call the empty
    mapping already answered.
    """
    from . import land, repo_python
    by_path = _by_repo(wt, "test_python_by_repo", run)
    if by_path:
        return str(by_path)
    from .landcheck import operator_repo
    try:
        where = operator_repo(run, wt)
    except Exception:
        return str(land.PYCI)
    found = repo_python.python_for_repo(where, settings=land._S,
                                        environ=os.environ)
    if not found:
        return str(land.PYCI)
    # The SAME program under two names is one answer: an environment's
    # ``bin/python`` and a run started as ``bin/python3`` are the same
    # interpreter, and answering a different string for it would make every
    # caller's equality check against ``land.PYCI`` (realrun.probe_python's
    # "is this just DELFIN's own?") depend on spelling.
    try:
        if os.path.realpath(found) == os.path.realpath(str(land.PYCI)):
            return str(land.PYCI)
    except OSError:
        pass
    return str(found)


#: A variable name, and the per-repository prefix every name must carry.
_ENV_NAME = re.compile(r"^[A-Z_][A-Z0-9_]*$")
_ENV_PREFIX = re.compile(r"^[A-Z][A-Z0-9]+_$")
#: Prefix stems no repository may claim: the interpreter's, the loader's and
#: libc's, git's, the shells', the cage's own and the TLS and proxy settings.
_RESERVED_STEMS = ("PYTHON", "PYTEST", "COVERAGE", "DELFIN", "GIT", "XDG", "LD",
                   "SSL", "GLIBC", "MALLOC", "GCONV", "OPENSSL", "CURL", "REQUESTS",
                   "HTTP", "HTTPS", "FTP", "NO", "ALL", "SSH", "GH", "LC", "BASH",
                   "NODE", "PERL", "RUBY", "JAVA", "CONDA", "KIT", "TMP", "HOME", "PATH")
_ENV_SECRET_PARTS = ("KEY", "TOKEN", "SECRET", "PASSWORD")


def test_cage(wt, run: str) -> dict:
    """What the caged test run of worktree ``wt`` (of ``run``) adds for its
    repository: ``{"setenv": {VAR: value}, "read": [paths]}``, or ``{}``.

    From ``agent.swarm.test_env_by_repo``, ``{repository path: {"prefix":
    "SQC_", "env": {VAR: value}}}``, resolved like ``test_python_by_repo`` by
    :func:`_by_repo`: every repository it does not name, DELFIN's own
    included, gets nothing, so its land tests see what CI sees. The variables
    are set by bwrap for the command alone (``branch_cage.argv``'s
    ``setenv``), not in the environment of bwrap or its wrappers. A value that
    is an absolute path is resolved HERE, once: the variable names the
    resolved path and the cage binds that path read-only (a program with its
    environment's prefix), so a link swapped later redirects nothing.

    Fails closed: raises ``branch_cage.CageUnavailable`` -- every caller's
    "the tests were not run" -- for a setting that is not a mapping; an entry
    that is not ``{"prefix", "env"}``; a prefix outside ``^[A-Z][A-Z0-9]+_$``
    or on a reserved stem (``_RESERVED_STEMS``); a name that is not a
    variable name, does not carry the prefix, holds KEY, TOKEN, SECRET or
    PASSWORD or is a secret's name to ``scrub.is_secret_env_name``; a value that is not a non-empty string or holds a NUL; a value
    that looks like a path (``/``, ``~`` or ``.``) and is not absolute; and an
    absolute path that is missing, neither a regular file nor a directory,
    a home directory or one containing it, or equal to, under or containing
    a path the cage masks (``branch_cage.masked_paths``), a hidden data root
    (``cage_roots.hidden_roots``), ``~/.delfin`` or
    ``~/.ssh``; a directory, or a program's bound prefix, that holds a socket,
    fifo or device or is too large to check (``branch_cage.special_file_in``);
    and, with the mapping set, no run or a run with no repository
    (:func:`_by_repo`).
    """
    import stat

    from delfin.agent.scrub import is_secret_env_name

    from . import branch_cage, land

    def refuse(why: str):
        raise branch_cage.CageUnavailable(
            f"agent.swarm.test_env_by_repo {why}; the tests were not run")
    top = land._S.get("test_env_by_repo")
    if top and not isinstance(top, dict):
        refuse("is not a mapping of repository paths")
    got = _by_repo(wt, "test_env_by_repo", run)
    if got is None:
        return {}
    if not isinstance(got, dict) or set(got) != {"prefix", "env"}:
        refuse('maps this repository to something that is not {"prefix", "env"}')
    prefix, values = got["prefix"], got["env"]
    if not (isinstance(prefix, str) and _ENV_PREFIX.match(prefix)):
        refuse(f"names the prefix {str(prefix)[:20]!r}, which is not NAME_")
    stem = prefix[:-1]
    if stem in _RESERVED_STEMS or stem.startswith(("PYTHON", "PYTEST", "DELFIN", "GIT", "LD")):
        refuse(f"may not claim the prefix {prefix}: it is reserved")
    if not isinstance(values, dict) or not values:
        refuse("gives no {name: value} mapping")
    homes = branch_cage.hidden_homes()
    guarded = [*branch_cage.masked_paths(homes), *branch_cage.cage_roots.hidden_roots(),
               *(os.path.join(h, d) for h in homes for d in (".delfin", ".ssh"))]
    setenv: dict[str, str] = {}
    read: list[str] = []
    for name, value in values.items():
        name = str(name)
        if not (_ENV_NAME.match(name) and name.startswith(prefix) and name != prefix):
            refuse(f"names {name[:40]!r}, which is not a variable name with {prefix}")
        if any(p in name for p in _ENV_SECRET_PARTS) or is_secret_env_name(name):
            refuse(f"may not set {name}: a credential is never handed to branch code")
        if not isinstance(value, str) or not value or "\0" in value:
            refuse(f"sets {name} to something that is not a non-empty string")
        if not os.path.isabs(value):
            if value.startswith(("~", ".")) or "/" in value:
                refuse(f"sets {name} to a path that is not absolute")
            setenv[name] = value
            continue
        real = os.path.realpath(value)
        try:
            mode = os.lstat(real).st_mode
        except OSError:
            refuse(f"sets {name} to a path that does not exist")
        if not (stat.S_ISREG(mode) or stat.S_ISDIR(mode)):
            refuse(f"sets {name} to a path that is neither a file nor a directory")
        # A directory brings everything below it: a host socket there (tmux,
        # an ssh agent, a service) would be reachable from the cage. The same
        # for the prefix a program is bound with.
        tops = [real] if stat.S_ISDIR(mode) else (
            branch_cage._prefix_of(real) if os.access(real, os.X_OK) else [])
        for top in [t for t in tops if not any(t != o and branch_cage._under(t, o) for o in tops)]:
            special = branch_cage.special_file_in(top)
            if special:
                refuse(f"sets {name} to a path that brings {special} into the cage")
        under = branch_cage._under
        if (any(under(h, real) for h in homes)
                or any(under(real, g) or under(g, real) for g in guarded)):
            refuse(f"sets {name} to a path the cage hides (a home or a secret)")
        setenv[name] = real
        read.append(real)
    return {"setenv": setenv, "read": read}
