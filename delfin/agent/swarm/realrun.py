"""A member's real runs: its change used the way a person would use it.

A member cannot make a real run itself: its cage strips every provider
key from the environment, and that is right. So it writes what it wants
run into ``scratch/realrun.json``, and the stage (``swarm/stages.py``)
runs it here, outside the cage, twice -- on the member's base and on its
branch HEAD -- with the same prompt and model, each in a fresh HOME and
workspace that are removed afterwards, a stop included. A test passing is
not a run: until 2026-11-22 members reported green suites for changes
whose behaviour nobody had seen.

``scratch/realrun.json``::

    {"probes": [{"name": "inline-xyz", "prompt": "...", "workspace": "empty" | "repo",
                 "turns": 20}],
     "provider": "kit", "model": "...",      # default: the member's own
     "grants": ["eln-test"]}                 # optional: operator grants by name

At most three probes; a name is ``[a-z0-9-]{1,40}``; a prompt at most 2000
characters; at most 40 turns. Output: ``scratch/realrun/<probe>-<side>.jsonl``
(redacted: secrets, and home paths as ``<home>``) and
``scratch/realrun/summary.md``, a table of stop reason, tool calls,
tokens, seconds and error per probe and side, then each final answer.

The side's code is the member's, so each run starts in the branch cage
(``branch_cage.run``): the run's HOME and workspace are its only writable
trees, the code copy is read-only, the person's home and its secrets are
absent, and the environment holds nothing of the harness's. The network
is the cage's own: the run reaches the provider's endpoint
(``provider_endpoint``) through the cage's forwarder and nothing else --
not a service on the host's loopback, not another host. A provider whose
endpoint is not known here gets no run.

The run holds no credential. What a branch's code can read it can print,
encode and commit, and a redaction of the output has to recognise every
encoding to stop it -- which no redaction can (a review on 2026-12-04 got
a granted token through 19 of 22 encodings it tried). So the provider key
never enters the cage: the run's client is given a placeholder
(:data:`PLACEHOLDER`) under the key's name, and the cage's forwarder
answers the endpoint itself (``branch_cage.Injection``), drops whatever
credential header the run sent, adds the real key and sends the request
on, over TLS of its own, verifying the provider's certificate. It sends
on only the provider API calls a run makes (:func:`provider_routes`:
chat completions and the model list; the messages API for Anthropic),
POST and GET. The key exists in this process alone. Redaction of the
output (:func:`_redact`) stays, as a second line behind that, not as the
reason a key does not leave.

Each run is ``python -P -m delfin.agent.cli chat`` with ``PYTHONPATH`` on
the side's code copy, checked to import from there: ``-P`` because a
``repo`` workspace is itself a copy of the repository, which ``python
-m`` would otherwise put first on the path (all six runs of one member
were refused by that check, 2026-11-24).

Each side's commit is resolved ONCE, before any probe runs, and that one
sha is what the side's code copy, its ``repo`` workspace and the run's
record (``commits`` in the ``realrun`` event) name. It used to be
resolved per probe, so a commit landing mid-run made a probe's workspace a
different commit from the code the same probe ran.

A probe's commands resolve ``python`` on the repository's own interpreter
when ``agent.swarm.test_python_by_repo`` names one for that repository
(:func:`probe_python`, the same key ``land_routes.test_python`` reads), and
on DELFIN's own otherwise -- DELFIN's own repository included. Only the
PATH the probe's child commands see changes; DELFIN's CLI keeps running on
``sys.executable``, because its code needs its own environment.

Grants. A probe that must reach a service besides the model -- the group's
ELN test instance -- asks for an operator's grant by name (``"grants"``).
A grant is defined in the operator's settings only,
``agent.swarm.realrun_grants`` (:func:`resolve_grants`), and is honoured
only for the runs its ``waves`` list names, for the members its optional
``members`` list names, and only with credential names from
:data:`GRANTABLE_CREDENTIALS`, a table in code that no setting widens:
never a model key, a GitHub token or SSH material. A granted credential is
spent the way the model key is: the forwarder answers the grant's hosts
itself, adds the credential's header (``Authorization: Bearer`` for the
ELN), passes only the routes the credential's table entry lists (the ELN
tools' routes; never the token, user or admin endpoints) and relays no
response that carries the value back in any spelling
:func:`secret_in` knows. The run gets the credential's name with a
placeholder value, so its client's code path runs. Each grant used or
refused is recorded in the run's events, by name; no value is ever
recorded.

Temporary trees. Each run's HOME and workspace live under
``<tmp>/delfin-realrun-*`` and are removed when the run ends; a harness
killed in the middle leaves them, so :func:`sweep_stale_run_dirs` removes such
trees once they are old and no process uses them (each wave start and
each tick).
"""
from __future__ import annotations

import json
import os
import re
import stat
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from types import MappingProxyType
from urllib.parse import urlsplit

from delfin.agent import provider_table as _provider_table

from . import wave

MAX_PROBES = 3
_NAME = re.compile(r"^[a-z0-9-]{1,40}$")
#: The key each provider's client reads (``api_client.create_client``,
#: pinned by tests/test_a_wave_is_run_through_delfin.py).
PROVIDER_KEYS = {"kit": "KIT_TOOLBOX_API_KEY", "blablador": "BLABLADOR_API_KEY",
                 "openai": "OPENAI_API_KEY", "anthropic": "ANTHROPIC_API_KEY"}
#: The endpoints of the providers whose clients read a fixed URL
#: (``api_client.create_client``); the two hosted ones are the client's.
_FIXED_ENDPOINTS = {"openai": "https://api.openai.com/v1",
                    "anthropic": "https://api.anthropic.com/v1"}


#: What a caged run holds where a credential would be: the variable is set,
#: so the client's code path runs, and the value is worth nothing.
PLACEHOLDER = "delfin-realrun-placeholder-not-a-credential"

#: How the forwarder spends each provider's key: the header and its form.
_PROVIDER_HEADER = {"kit": ("Authorization", "Bearer {}"),
                    "blablador": ("Authorization", "Bearer {}"),
                    "openai": ("Authorization", "Bearer {}"),
                    "anthropic": ("x-api-key", "{}")}
#: The API calls a run makes, below the endpoint's own path: the
#: OpenAI-compatible client (``api_client.OpenAIClient``: chat completions;
#: ``model_capabilities._models_url``: the model list) and the Anthropic one.
_OPENAI_ROUTES = (("POST", "/chat/completions"), ("GET", "/models"))
_ANTHROPIC_ROUTES = (("POST", "/messages"), ("POST", "/messages/count_tokens"),
                     ("GET", "/models"))


def provider_routes(provider: str, endpoint: str) -> tuple:
    """``(METHOD, path regex)`` pairs the forwarder sends on to *provider*'s
    *endpoint*; the endpoint's path is their prefix.

    Which shape a provider speaks is a fact of the one provider table
    (``routes``), not a name every caller compares: the forwarder asks the
    record, so a provider the table says speaks Anthropic's shape is
    forwarded that way without this function being edited.
    """
    base = re.escape(urlsplit(endpoint).path.rstrip("/"))
    record = _provider_table.record(provider)
    table = _ANTHROPIC_ROUTES if record and record.routes == "anthropic" \
        else _OPENAI_ROUTES
    return tuple((m, base + re.escape(p)) for m, p in table)


#: The ELN routes a granted ELN token is spent on: the reads the ELN tools
#: make and the writes ``eln_write`` makes after a person's approval
#: (``eln_routes.ELN_ROUTES``). Never ``authentication/token`` (mints a
#: token), the user, admin and ui_state endpoints, or the deleting ones.
_ELN_ROUTES = (("GET", "/api/v1/collections"),
               ("POST", "/api/v1/search/[a-z_]+"),
               ("POST", "/api/v1/samples"),
               ("POST", "/api/v1/reactions"),
               ("POST", "/api/v1/research_plans"),
               ("POST", "/api/v1/attachments/upload_chunk"),
               ("POST", "/api/v1/attachments/upload_chunk_complete"),
               ("POST", "/api/v1/attachments"))

#: The credential NAMES an operator's grant may hand a real run, and how
#: the forwarder spends each one: header, form, routes. A table in code,
#: never a setting: no grant can name a model key (the run's own provider
#: key is spent apart, :data:`PROVIDER_KEYS`), a GitHub token or SSH
#: material. ``CHEMOTION_USER`` was here while the value went into the
#: run's HOME; the forwarder needs the token alone (``eln_api``: every
#: call is ``Authorization: Bearer``), so the user name is not granted.
GRANTABLE_CREDENTIALS = MappingProxyType({
    "CHEMOTION_API_TOKEN": MappingProxyType(
        {"header": "Authorization", "form": "Bearer {}", "routes": _ELN_ROUTES}),
})
#: The variables a grant may set in the run's environment: addresses, never
#: secrets (:func:`resolve_grants` refuses a value holding a granted one).
GRANTABLE_ENV = frozenset({"DELFIN_ELN_URL"})
#: Grants one request may name.
MAX_GRANTS = 4
_HOST_LABEL = re.compile(r"^(?!-)[a-z0-9-]{1,63}(?<!-)$")


def grant_host(entry) -> tuple[str, int]:
    """``(host, port)`` of one host a grant names: ``"name"`` or
    ``"name:port"`` (443 by default). No scheme, path, user part or
    wildcard; an IP literal only as written. Raises ``ValueError``."""
    import ipaddress
    text = str(entry or "").strip()
    if (not text or len(text) > 260 or "://" in text
            or any(c in text for c in "*/@?#\\%") or any(c.isspace() for c in text)):
        raise ValueError(f"{text[:80]!r} is not a host name")
    parts = urlsplit("//" + text)
    port = parts.port                 # ValueError for a bad port
    if port is None:
        if text.endswith(":"):
            raise ValueError(f"{text[:80]!r} names no port after its colon")
        port = 443
    elif port == 0:
        raise ValueError(f"{text[:80]!r}: port 0 is not a port")
    host = parts.hostname or ""
    try:
        return str(ipaddress.ip_address(host)), port
    except ValueError:
        pass
    labels = host.split(".")
    if len(host) > 253 or len(labels) < 2 or not all(_HOST_LABEL.match(x) for x in labels):
        raise ValueError(f"{text[:80]!r} is not a host name")
    return host, port


def _requested_grants(req: dict) -> tuple[list[str], list[str]]:
    """The grant names *req* asks for, and notes on what was dropped. A
    definition written into realrun.json is never read: only its name."""
    raw = req.get("grants") if isinstance(req, dict) else None
    notes: list[str] = []
    if isinstance(raw, dict):
        notes.append("realrun.json defines grants; a grant is the operator's, so "
                     "only the names were read")
        raw = list(raw)
    if raw is None:
        return [], notes
    if not isinstance(raw, list):
        return [], notes + ["realrun.json's grants is not a list of names; none was asked for"]
    names: list[str] = []
    for item in raw:
        name = str(item) if isinstance(item, str) else ""
        if not _NAME.match(name):
            notes.append("an entry of grants is not a grant name [a-z0-9-]{1,40}")
        elif name not in names:
            names.append(name)
    if len(names) > MAX_GRANTS:
        notes.append(f"at most {MAX_GRANTS} grants; the rest were not asked for")
        names = names[:MAX_GRANTS]
    return names, notes


def _holds(text: str, secret: str) -> bool:
    if not secret:
        return False
    return secret in text or bool(len(secret) >= _MIN_SECRET and secret_in(text, secret))


def _member_listed(tid: str, members) -> bool:
    """Whether a grant's ``members`` entry names *tid*: an exact task id,
    or a prefix written with a trailing ``*`` (``"p1-*"``)."""
    for m in members:
        m = str(m)
        if m.endswith("*") and len(m) > 1 and tid.startswith(m[:-1]):
            return True
        if m == tid:
            return True
    return False


def resolve_grants(run_name: str, requested, *, member: str = "",
                   provider_key: str = "") -> dict:
    """What the operator grants member *member* of run *run_name* of the
    grants *requested*.

    Input: the grant names the member asked for; the operator's
    ``agent.swarm.realrun_grants`` (``wave.settings``, the operator's own
    settings file -- nothing the member wrote is read). A grant is honoured
    whole or not at all: it must exist there, list *run_name* in its
    ``waves``, list *member* in its ``members`` when it has that key (an
    exact task id, or a prefix ending in ``*``), name one credential from
    :data:`GRANTABLE_CREDENTIALS` that is stored for the operator, only
    hosts :func:`grant_host` accepts, and only variables in
    :data:`GRANTABLE_ENV` whose values hold no granted credential (nor
    *provider_key*).

    Output: ``{"credentials": {NAME: value}, "hosts": [(host, port)],
    "inject": [(host, port, NAME)], "env": {NAME: value}, "used": [{"grant",
    "credentials", "hosts"}], "refused": [{"grant", "why"}]}``. ``inject``
    says which credential the forwarder adds for which host; ``used`` and
    ``refused`` carry names only; the values are in ``credentials`` alone."""
    out: dict = {"credentials": {}, "hosts": [], "inject": [], "env": {}, "used": [],
                 "refused": []}
    try:
        table = wave.settings().get("realrun_grants") or {}
    except Exception:
        table = {}
    if not isinstance(table, dict):
        table = {}
    from delfin.agent.credential_read import read_credential
    for name in requested:
        spec = table.get(name)
        why = ""
        creds: dict[str, str] = {}
        hosts: list[tuple[str, int]] = []
        env: dict[str, str] = {}
        if not isinstance(spec, dict):
            why = "no grant of this name in the operator's settings (agent.swarm.realrun_grants)"
        else:
            waves = spec.get("waves")
            members = spec.get("members")
            cnames = spec.get("credentials") or []
            if not isinstance(waves, list) or run_name not in [str(w) for w in waves]:
                why = f"the grant does not list the run {run_name} in its waves"
            elif members is not None and not (isinstance(members, list) and members):
                why = "the grant's members is not a list of task ids"
            elif members is not None and not _member_listed(str(member), members):
                why = f"the grant does not list the member {str(member)[:60]} in its members"
            elif not isinstance(cnames, list) or not cnames:
                why = "the grant names no credential list"
            else:
                for c in cnames:
                    c = str(c)
                    if c not in GRANTABLE_CREDENTIALS:
                        why = (f"{c[:60]} is not a grantable credential (grantable: "
                               + ", ".join(sorted(GRANTABLE_CREDENTIALS)) + ")")
                        break
                    value = read_credential(c)
                    if not value:
                        why = f"{c} is not stored for the operator on this host"
                        break
                    creds[c] = value
            if not why and len(creds) > 1:
                why = ("the grant names more than one credential; a grant spends one, "
                       "added to every request to its hosts")
            if not why:
                for h in spec.get("hosts") or []:
                    try:
                        hosts.append(grant_host(h))
                    except ValueError as exc:
                        why = f"host {exc}"
                        break
                if not why and not hosts:
                    why = "the grant names no host to spend its credential at"
            if not why and any(h in out["hosts"] for h in hosts):
                why = "a host of this grant is already another grant's"
            if not why:
                held = [provider_key, *out["credentials"].values(), *creds.values()]
                given = spec.get("env") or {}
                if not isinstance(given, dict):
                    why = "the grant's env is not a mapping"
                for k, v in (given.items() if not why else ()):
                    k, v = str(k), v if isinstance(v, str) else None
                    if k not in GRANTABLE_ENV:
                        why = (f"{k[:60]} is not a grantable variable (grantable: "
                               + ", ".join(sorted(GRANTABLE_ENV)) + ")")
                    elif v is None or len(v) > 2000 or any(ord(ch) < 32 for ch in v):
                        why = f"{k}'s value is not one line of text"
                    elif any(_holds(v, s) for s in held):
                        why = f"{k}'s value holds a granted credential; a variable is never a secret"
                    if why:
                        break
                    env[k] = v
        if why:
            out["refused"].append({"grant": name, "why": why})
            continue
        out["credentials"].update(creds)
        out["hosts"] += [h for h in hosts if h not in out["hosts"]]
        out["inject"] += [(h, p, c) for h, p in hosts for c in sorted(creds)]
        out["env"].update(env)
        out["used"].append({"grant": name, "credentials": sorted(creds),
                            "hosts": [f"{h}:{p}" for h, p in hosts]})
    return out


def provider_endpoint(provider: str) -> str:
    """The URL a run with ``provider`` must reach, or "" for a provider
    whose endpoint is not known here: the cage then has nowhere to forward
    to and the run is not started. KIT and Blablador come from
    ``model_capabilities``, the same constants the client uses."""
    p = str(provider or "").strip().lower()
    try:
        from delfin.agent import model_capabilities as _mc
        if p == "kit":
            return str(_mc._KIT_BASE_URL)
        if p == "blablador":
            return str(_mc._BLABLADOR_BASE_URL)
    except Exception:  # fail-closed: '' is 'endpoint unknown': the cage then has nowhere to forward to and the run is not started
        return ""
    return _FIXED_ENDPOINTS.get(p, "")


def read_request(worktree: Path) -> dict:
    """The member's ``scratch/realrun.json``, checked; WaveError names what
    is wrong."""
    from . import member_files
    try:
        req = json.loads(member_files.read_text(worktree, "scratch/realrun.json", limit=1 << 20))
    except (OSError, ValueError) as exc:
        raise wave.WaveError(f"scratch/realrun.json is missing or not JSON ({exc})")
    probes = req.get("probes") if isinstance(req, dict) else None
    if not isinstance(probes, list) or not 1 <= len(probes) <= MAX_PROBES:
        raise wave.WaveError(f"realrun.json needs 1 to {MAX_PROBES} probes")
    for p in probes:
        if not isinstance(p, dict) or not _NAME.match(str(p.get("name") or "")):
            raise wave.WaveError("a probe's name is [a-z0-9-]{1,40}")
        if not str(p.get("prompt") or "").strip() or len(p["prompt"]) > 2000:
            raise wave.WaveError(f"probe {p['name']}: the prompt is empty or over 2000 characters")
        if p.get("workspace", "") not in ("", "empty", "repo"):
            raise wave.WaveError(f"probe {p['name']}: workspace is 'empty' or 'repo'")
        p["turns"] = min(int(p.get("turns") or 30), 40)
    return req

#: The forms machinery lives in :mod:`delfin.agent.output_guard` now: the
#: transcript scrub (``_redact_tool_result``) needs it for a HELD value, not
#: only for a granted run key. Re-exported here because the land gate
#: (:mod:`delfin.agent.swarm.land`) and the tests that pin the land gate's
#: behaviour name these functions in this module, and those callers are
#: unchanged by the move.
from delfin.agent.output_guard import (  # noqa: E402,F401  (re-export)
    _MIN_SECRET,
    _SEPARATORS,
    _tolerant,
    credential_forms,
    credential_spellings,
    _TOKEN,
    _ESCAPED,
    _MAX_INFLATED,
    _MAX_TOKENS,
    _decodes,
    _decoded_form,
    secret_in,
    redact_secret,
)




def _redact(text: str, secrets=()) -> str:
    """*text* with every form of every granted key (:func:`secret_in`), every
    credential DELFIN holds, every credential shape and every home path
    removed. *secrets* are the keys this run was granted; the plain value of
    a held credential is removed either way."""
    for secret in sorted(set(s for s in secrets if s), key=len, reverse=True):
        if len(secret) < _MIN_SECRET:
            # Too short for the encoded forms (a granted user name): the
            # value itself, where it stands as a word.
            if len(secret) >= 3:
                text = re.sub(r"(?<![A-Za-z0-9])" + re.escape(secret) + r"(?![A-Za-z0-9])",
                              "[redacted:credential]", text)
            continue
        text = redact_secret(text, secret)
    try:
        from delfin.agent.bug_report import redact_for_report
        text = redact_for_report(text)[0]
    except Exception:
        text = re.sub(r"[A-Za-z0-9_\-]{32,}", "<long>", text)
    return re.sub(r"/home/[^/\s\"'`]*", "<home>", text)


def probe_python(wt, run: str) -> tuple[str, dict]:
    """What a probe of worktree *wt* (of *run*) gets for its repository: the
    interpreter ``python`` resolves to, or "" for none of its own (then
    DELFIN's, which is what every probe had), and the cage additions
    ``{"setenv": {VAR: value}, "read": [paths]}`` or ``{}``.

    ONE resolver for both, and the land gate's: ``land_routes.test_python``
    answers which interpreter a repository's tests run on (``agent.swarm.
    test_python_by_repo``, defaulting to ``land.PYCI``), and
    ``land_routes.test_cage`` the variables and read binds they run with
    (``agent.swarm.test_env_by_repo``). The two are asked together because
    they are one environment: a probe that ran the project's interpreter
    without the project's variables (an SQC wave's ``SQC_TBLITE``) would
    measure an environment no land test of that repository ever sees. Every
    check of ``test_cage`` holds here unchanged -- prefix-only names, no
    secret's name, no socket below a bind -- and so does its refusal with
    the mapping set and no run, or a run whose state names no repository
    (``branch_cage.CageUnavailable``; :func:`_one` reports the run as not
    started). The repository is the run's (``state["repo"]``), never one the
    worktree names; with neither mapping set git is not asked at all.

    The interpreter is translated into what the probe's environment needs:
    "" when it is DELFIN's own, because "" is the signal :func:`_probe_env`
    reads as "leave the PATH exactly as it was", and prepending DELFIN's own
    interpreter directory to a PATH that already begins with it would be a
    change for every existing run.

    The interpreter has to be reachable INSIDE the cage: under the worktree
    (bound read-write) or outside every hidden home (the cage binds an
    interpreter's prefix read-only, ``branch_cage._prefix_of``). One under a
    home directory is not visible there, and the probe's ``python`` then
    fails -- the cage's rule, unchanged by this.
    """
    from . import land, land_routes
    answered, cage = (str(land_routes.test_python(wt, run) or ""),
                      land_routes.test_cage(wt, run))
    return ("" if not answered or answered == str(land.PYCI) else answered), cage


def _probe_env(code: Path, python: str = "") -> dict:
    """The environment a probe's cage filters (``branch_cage.scrub_env``):
    the harness's PATH, with the repository's own interpreter's directory at
    the FRONT when it has one (taken out of wherever it already sits, if a
    second copy were already on PATH), plus the side's code copy on
    ``PYTHONPATH``.

    Only PATH moves. The probe's own commands (``python -m pytest``, ``python
    script.py``) then resolve the repository's interpreter, while DELFIN's CLI
    keeps running on ``sys.executable`` -- DELFIN's code needs DELFIN's
    environment, and running it under a project's interpreter would measure
    the project's environment instead of the member's change.
    """
    path = os.environ.get("PATH", "/usr/bin:/bin")
    if python:
        first = os.path.dirname(os.path.abspath(python))
        if first:
            parts = [p for p in path.split(os.pathsep) if p != first]
            path = os.pathsep.join([first, *parts])
    return {"PATH": path, "LANG": "C.UTF-8", "PYTHONPATH": str(code)}


def _archive(repo: Path, ref: str, dest: Path) -> str:
    """*dest* as a copy of *repo* at the commit *ref* names, and that commit.

    The ref is resolved to a sha FIRST and the sha is what is archived, so
    the copy cannot be cut from a commit that landed between the resolution
    and the archive. The sha is returned rather than resolved again by the
    caller: one resolution per side is the whole point (:func:`run`)."""
    sha = _commit_of(repo, ref)
    dest.mkdir(parents=True)
    from delfin.agent import safe_git
    r = safe_git.run(["archive", sha], str(repo), text=False, timeout=300)
    if r.returncode != 0:
        raise wave.WaveError(f"git archive {sha} failed: {r.stderr[-300:]!r}")
    tar = r.stdout
    subprocess.run(["tar", "-x", "-C", str(dest)], input=tar, check=True)
    return sha


def _commit_of(repo: Path, ref: str) -> str:
    """The commit *ref* names in *repo*, or WaveError. A ref an operator wrote
    (``origin/main``) and a symbolic ``HEAD`` both come back as a sha, which
    is what :func:`_workspace` needs: a repository cannot be checked out from
    a ref name that only exists in ANOTHER repository."""
    from delfin.agent import safe_git
    r = safe_git.run(["rev-parse", "--verify", "--quiet", f"{ref}^{{commit}}"],
                     str(repo), timeout=60)
    sha = (r.stdout or "").strip() if r.returncode == 0 else ""
    if not sha:
        raise wave.WaveError(f"{ref} is not a commit in {repo}: "
                             f"{(r.stderr or '').strip()[-200:]!r}")
    return sha


def _workspace(dest: Path, repo: Path, sha: str) -> None:
    """*dest* as a git REPOSITORY checked out at *sha*, built from *repo*.

    A probe whose task is about the repository itself -- ``git log``,
    ``git status``, a commit -- cannot run in a ``git archive``: an archive
    carries no ``.git``, and both commands exit 128 with ``fatal: not a git
    repository`` there (measured on 0b423a7f in an archive copy). The
    ``"workspace": "repo"`` mode was exactly that archive, so a member could
    not make the probe its task called for.

    Why not a clone, or a worktree: both share state with the repository they
    come from, and the repository here is the MEMBER's tree or the main
    checkout. ``git clone --shared``/``--local`` writes an ``alternates``
    path into the new repository's object store (an absolute path, so the
    copy a probe runs in would break), and a worktree shares the object store
    outright -- a ``git prune`` in the probe's workspace would then reach the
    member's. The rule is that nothing a probe does may move or delete the
    member's branches or objects.

    So the objects are PACKED here and INDEXED there: ``pack-objects`` runs in
    *repo* (through :func:`safe_git.run`, which neutralises the repository's
    own program-naming config) and its stream is ``index-pack``ed into *dest*,
    which leaves *dest* with its own object store holding the history of
    *sha* and sharing nothing. Measured on this repository at 0b423a7f:
    41 s, 85 MiB and 13,710 commits for the full history; a ``--depth=1``
    fetch is 8 s but leaves ONE commit, and a probe that asks what the
    history says would then get a different answer.

    Then: no remote (so a push has nowhere to go -- a destination would have
    to be added by name first, and no ref of the source is carried over), no
    branch or tag (``checkout --detach``: the probe may commit on its own
    branch without the workspace claiming to BE any of the source's), and the
    worktree written out. ``git status`` in it is clean, which is what makes
    a probe's ``git diff`` mean the probe's own change.
    """
    import shutil

    from delfin.agent import safe_git
    dest = Path(dest)
    if dest.exists():
        # The probe's workspace is created by the caller; git init wants an
        # empty directory, and a copy of a repository that is already there
        # would be judged by the wrong tree.
        shutil.rmtree(dest, ignore_errors=True)
    dest.mkdir(parents=True)
    init = safe_git.run(["init", "-q", "--template="], str(dest), timeout=120)
    if init.returncode != 0:
        raise wave.WaveError(f"git init in the workspace failed: "
                             f"{(init.stderr or '')[-300:]!r}")
    packed = safe_git.run(["pack-objects", "--stdout", "--revs"], str(repo),
                          text=False, timeout=900, input=f"{sha}\n".encode())
    if packed.returncode != 0:
        raise wave.WaveError(
            f"git pack-objects {sha[:10]} failed: {(packed.stderr or b'')[-300:]!r}")
    indexed = safe_git.run(["index-pack", "--stdin"], str(dest), text=False,
                           timeout=900, input=packed.stdout)
    if indexed.returncode != 0:
        raise wave.WaveError(f"git index-pack in the workspace failed: "
                             f"{(indexed.stderr or b'')[-300:]!r}")
    out = safe_git.run(["checkout", "-q", "--detach", sha], str(dest), timeout=600)
    if out.returncode != 0:
        raise wave.WaveError(f"git checkout --detach {sha[:10]} in the workspace "
                             f"failed: {(out.stderr or '')[-300:]!r}")


def _reassemble(text: str) -> str:
    """*text* with each run of ``{"type": "text"}`` events joined into one.

    ``cli._on_token`` emits one event per TOKEN (cli.py:595-604), so a key the
    model prints arrives in the log split over as many events as the model
    took to write it -- measured in review of the first version of this
    redaction (2026-11-30): ~13 fragments, no one of which holds the key, and
    a redaction per line therefore removed nothing. Joined first, the text is
    the model's actual answer and is redacted as one string.

    Only text events are joined: a ``tool_use``, a ``notice`` or the closing
    ``result`` line ends a run, because their order is the record of what
    happened. A line that is not JSON is kept as its own line, so a traceback
    in the log stays readable and its line breaks stay line breaks.
    """
    if '"type": "text"' not in text:
        return text
    out: list[str] = []
    run: list[str] = []
    def flush() -> None:
        if not run:
            return
        out.append(json.dumps({"type": "text", "text": "".join(run)},
                              ensure_ascii=False))
        run.clear()
    for line in text.splitlines():
        if line.startswith('{"type": "text"'):
            try:
                ev = json.loads(line)
            except ValueError:
                ev = None
            if isinstance(ev, dict) and isinstance(ev.get("text"), str):
                run.append(ev["text"])
                continue
        flush()
        out.append(line)
    flush()
    return "\n".join(out) + ("\n" if text.endswith("\n") else "")


def _summary(log) -> dict:
    """The row of one run from its log: the path of a log, or its text."""
    text = log if isinstance(log, str) else Path(log).read_text(errors="replace")
    tools, result = 0, {}
    for line in text.splitlines():
        if line.startswith('{"type": "tool_use"'):
            tools += 1
        elif line.startswith('{"type": "result"'):
            try:
                result = json.loads(line)
            except ValueError:
                pass
    return {"stop": result.get("stop_reason"), "tools": tools,
            "in": result.get("input_tokens"), "out": result.get("output_tokens"),
            "answer": (result.get("text") or "")[-1200:], "error": (result.get("error") or "")[:300]}


def injections(provider: str, endpoint: str, key: str, grants: dict | None = None) -> list:
    """The forwarder's :class:`branch_cage.Injection` list for one run: the
    model *endpoint* with *key* (when there is one) on the provider's routes,
    streamed and cut where the key appears; each granted ``(host, port, NAME)`` with its credential on the
    routes :data:`GRANTABLE_CREDENTIALS` lists for NAME, buffered and
    scanned for the value in every spelling :func:`secret_in` knows. The
    ELN routes are prefixed with the path of the grant's ``DELFIN_ELN_URL``
    when that URL names the host. Raises ``ValueError`` when a grant names
    the model endpoint itself."""
    from .branch_cage import Injection, _endpoint_address
    grants = grants or {}
    out: list = []
    ep = _endpoint_address(endpoint)
    if key and provider in _PROVIDER_HEADER:
        header, form = _PROVIDER_HEADER[provider]
        out.append(Injection(ep[0], ep[1], header=header, value=form.format(key),
                             secret=key, routes=provider_routes(provider, endpoint),
                             tls=urlsplit(endpoint).scheme == "https", stream=True,
                             scan=lambda text, _v=key: secret_in(text, _v),
                             spellings=[t for _, t in credential_spellings(key)]))
    creds = grants.get("credentials") or {}
    eln = urlsplit(str((grants.get("env") or {}).get("DELFIN_ELN_URL") or ""))
    for host, port, name in grants.get("inject") or []:
        if (str(host).lower(), int(port)) == (ep[0].lower(), ep[1]):
            raise ValueError(f"a grant names the model endpoint {host}:{port}; its "
                             "credential is the provider key's alone")
        use = GRANTABLE_CREDENTIALS[name]
        value = str(creds[name])
        prefix = ""
        try:
            if (eln.hostname or "").lower() == str(host).lower() and (eln.port or 443) == port:
                prefix = re.escape(eln.path.rstrip("/"))
        except ValueError:
            prefix = ""
        out.append(Injection(host, port, header=use["header"], value=use["form"].format(value),
                             secret=value, routes=[(m, prefix + p) for m, p in use["routes"]],
                             scan=lambda text, _v=value: secret_in(text, _v)))
    return out


def _is_sha(ref: str) -> bool:
    """Whether *ref* is already a resolved commit, not a ref name to resolve.

    ``_one`` requires a resolved commit: ``run`` passes the sha ``_archive``
    returned, and a ref name handed in instead is refused by name rather than
    resolved here -- resolving it here is the per-probe resolution ``run``
    removed.  This predicate is what decides, and it is reached from every
    ``run`` through ``_one``."""
    ref = str(ref or "")
    return len(ref) in (40, 64) and all(c in "0123456789abcdef" for c in ref.lower())


def chat_argv(prompt: str, ws, provider: str, model: str, *, turns: int,
              seconds: int = 1200) -> list[str]:
    """DELFIN's own headless run of *prompt* in *ws*: ``chat -p``, unattended,
    its commands isolated, bounded in seconds and turns, events as stream-json.
    ``-P``: see the module. The one argv a real run and the comparison
    harness (``bench_compare``) start DELFIN with."""
    return [sys.executable, "-P", "-m", "delfin.agent.cli", "chat", "-p", prompt,
            "--cwd", str(ws), "--provider", provider, "--model", model,
            "--permission-mode", "default", "--unattended", "--isolate",
            "--max-run-seconds", str(int(seconds)), "--max-run-turns", str(int(turns)),
            "--output-format", "stream-json"]


def _one(probe: dict, side: str, code: Path, provider: str, model: str, key: str,
         out: Path, *, worktree: Path | None = None, grants: dict | None = None,
         repo: Path | None = None, ref: str = "", run_name: str = "") -> dict:
    """One probe on one side; the row ``_summary`` makes of its log. The log
    is written below ``worktree`` (``scratch/realrun/<probe>-<side>.jsonl``)
    through ``member_files``; without a worktree, below ``out`` itself.
    ``grants`` is :func:`resolve_grants`' answer: its hosts and the model
    endpoint are answered by the cage's forwarder, which adds *key* and the
    granted credentials (:func:`injections`); the run's environment holds
    the credentials' names with :data:`PLACEHOLDER` values, and the
    grants' variables. *repo* and *ref* are this side's repository and the
    commit to build a ``repo`` workspace at (:func:`_workspace`); without them
    that mode refuses rather than handing the probe an archive with no
    ``.git`` in it.
    *run_name* is the run whose repository's interpreter, variables and read
    binds the probe gets (:func:`probe_python`); with ``test_env_by_repo`` or
    ``test_python_by_repo`` set and no run, the probe is not started.

    :func:`run` passes *ref* as the sha it resolved ONCE for the side, before
    the first probe. Resolving ``HEAD`` here instead -- in every probe -- is
    what let a commit landing mid-run make the workspace differ from the code
    copy the same probe ran, so a ref name handed in is refused here and said
    to be what is missing."""
    from .branch_cage import remove_tree
    grants = grants or {}
    creds = {str(k): str(v) for k, v in (grants.get("credentials") or {}).items() if v}
    granted_env = {str(k): str(v) for k, v in (grants.get("env") or {}).items()}
    secrets = (key, *creds.values())
    endpoint = provider_endpoint(provider)
    if not endpoint:
        return {"error": f"the run was not started: no endpoint is known for the "
                         f"provider {provider!r}, so the cage has nowhere to forward to"}
    try:
        inject = injections(provider, endpoint, key, grants)
    except ValueError as exc:
        return {"error": f"the run was not started: {exc}"}
    # Names only, with values worth nothing: the run's client sends them and
    # the forwarder replaces them (``branch_cage.Injection``).
    placeholders = {name: PLACEHOLDER for name in
                    ([PROVIDER_KEYS[provider]] if key and provider in PROVIDER_KEYS else [])
                    + sorted(creds)}
    # Not TemporaryDirectory: its cleanup recurses, and the run writes here.
    tmp = Path(tempfile.mkdtemp(prefix="delfin-realrun-"))
    try:
        home, ws = tmp / "home", tmp / "ws"
        home.mkdir()
        if probe.get("workspace") == "repo":
            # A probe whose task is about the repository needs one: an archive
            # holds no ``.git`` and ``git status``/``git log`` exit 128 there
            # (measured on 0b423a7f). Built from the SIDE's own source -- the
            # base side from the operator's checkout, the branch side from the
            # member's tree -- at the commit that side's code copy was cut
            # from, with an object store of its own and no remote
            # (:func:`_workspace`).
            if repo is None:
                raise wave.WaveError(
                    "a repo workspace needs the side's repository: _one was "
                    "called without one")
            if not ref:
                raise wave.WaveError(
                    "a repo workspace needs the side's resolved commit: _one "
                    "was called without one")
            if not _is_sha(ref):
                raise wave.WaveError(
                    f"a repo workspace needs the side's resolved commit, not the "
                    f"ref name {ref!r}: _one was called with a ref ``run`` would "
                    "have to resolve again per probe")
            _workspace(ws, Path(repo), ref)
            # A probe asked to "commit your fix" needs an identity, and this
            # home is one _one made: branch_cage writes its neutral
            # ~/.gitconfig only into a home IT made, and it is given this one
            # explicitly, so without this a commit there dies with "unable to
            # auto-detect email address" (measured). The identity is the
            # cage's own constant, not a second copy of it: one neutral
            # identity for code DELFIN runs on a person's behalf, and the file
            # says nothing about a person and can describe only this
            # throwaway workspace.
            from .branch_cage import _GITCONFIG
            (home / ".gitconfig").write_text(_GITCONFIG)
        else:
            ws.mkdir()
        # The side's code is the member's (on the branch side) and runs in
        # the branch cage: its HOME and workspace the only writable trees,
        # the code read-only, the person's home and its secrets absent. The
        # network is the cage's own, with a forwarder to the provider's
        # endpoint (and a grant's hosts) and to nothing else, which holds
        # every credential the run uses; the run holds placeholders.
        # The repository's own interpreter, when it has one, is the `python`
        # the probe's own commands resolve (``_probe_env``); DELFIN's CLI
        # below still runs on ``sys.executable``.
        from .branch_cage import CageUnavailable
        try:
            python, extra = probe_python(repo, run_name) if repo is not None else ("", {})
        except CageUnavailable as exc:
            return {"error": f"the run was not started: {exc}"}
        base_env = _probe_env(code, python)
        # systemd-run (wave._scoped) reaches the user manager through these;
        # the cage removes them before the run starts.
        outer = {name: os.environ[name] for name in ("XDG_RUNTIME_DIR",
                                                     "DBUS_SESSION_BUS_ADDRESS")
                 if os.environ.get(name)}

        def caged(cmd, *, timeout, wrap=None):
            from . import branch_cage
            return branch_cage.run(cmd, worktree=ws,
                                   read=[code, *extra.get("read", ())], home=home,
                                   base_env=base_env, setenv=extra.get("setenv") or None,
                                   env={**granted_env, "DELFIN_NO_BROWSER": "1"},
                                   grant=placeholders or None, endpoint=endpoint,
                                   inject=inject, cwd=ws,
                                   timeout=timeout, wrap=wrap, outer_env=outer)

        try:
            where = caged([sys.executable, "-P", "-c",
                           "import delfin, os; print(os.path.realpath(delfin.__file__))"],
                          timeout=300)
        except CageUnavailable as exc:
            return {"error": f"the run was not started: {exc}"}
        if not where.stdout.strip().startswith(os.path.realpath(code)):
            return {"error": "the run imported DELFIN from elsewhere: "
                             + _redact(where.stdout.strip() or where.stderr[-200:],
                                       secrets=secrets)}
        cmd = chat_argv(probe["prompt"], ws, provider, model, turns=probe["turns"])
        log = out / f"{probe['name']}-{side}.jsonl"
        t0 = time.time()
        try:
            proc = caged(cmd, timeout=1500,
                         wrap=lambda argv: wave._scoped(argv, wave.settings()))
            text = proc.stdout + ("\n" + proc.stderr[-4000:] if proc.stderr else "")
        except CageUnavailable as exc:
            return {"error": f"the run was not started: {exc}"}
        except subprocess.TimeoutExpired as exc:
            text = (exc.stdout or "") if isinstance(exc.stdout, str) else ""
            text += "\n(timed out after 1500 s)"
        # A second line, not the first: the run never held a key (the
        # forwarder adds them), so its output cannot carry one; the forms
        # this removes are what an output might hold if that ever failed.
        # Reassembled FIRST: text the model printed arrives one token per
        # event, and a redaction of each event on its own sees nothing.
        text = _redact(_reassemble(text), secrets=secrets)
        # Into the member's worktree through member_files: a link planted at
        # the log's name would otherwise take the write wherever it points.
        from . import member_files
        root, rel = ((worktree, f"scratch/realrun/{log.name}") if worktree is not None
                     else (out, log.name))
        try:
            member_files.write_text(root, rel, text)
        except OSError as exc:
            return {"error": f"the run's log could not be written: {exc}"}
        row = _summary(text)
        row["s"] = round(time.time() - t0)
        return row
    finally:
        remove_tree(tmp)


def run(run_name: str, tid: str) -> dict:
    """The member's real runs, base and branch; returns the rows and writes
    ``scratch/realrun/summary.md``."""
    st = wave.load_state(run_name)
    a = st["agents"].get(tid)
    if a is None:
        raise wave.WaveError(f"{run_name}/{tid} was never started")
    wt = Path(a["worktree"])
    req = read_request(wt)
    task = a.get("task") or {}
    provider = str(req.get("provider") or task.get("provider") or "kit")
    model = str(req.get("model") or task.get("model") or "")
    if not model:
        raise wave.WaveError("no model: name one in realrun.json or in the task")
    key = ""
    if provider in PROVIDER_KEYS:
        from delfin.agent.credential_read import read_credential
        key = read_credential(PROVIDER_KEYS[provider])
    repo = Path(st.get("repo") or ".")
    asked, grant_notes = _requested_grants(req)
    grants = resolve_grants(run_name, asked, member=tid, provider_key=key)
    for g in grants["used"]:
        wave.record(run_name, "realrun_grant", tid, grant=g["grant"], outcome="granted",
                    credentials=g["credentials"], hosts=g["hosts"])
    for g in grants["refused"]:
        wave.record(run_name, "realrun_grant", tid, grant=g["grant"], outcome="refused",
                    why=g["why"])
    from . import member_files
    out = wt / "scratch" / "realrun"
    member_files.mkdir(wt, "scratch/realrun")      # never over a link of the member's
    rows = []
    from .branch_cage import remove_tree
    # The archives hold whatever the branch committed, a tree nested beyond
    # recursion included: removed without recursion, never raising.
    codes = tempfile.mkdtemp(prefix="delfin-realrun-code-")
    try:
        sides = {"base": str(task.get("base") or "origin/main"), "branch": "HEAD"}
        # Each side's commit is resolved ONCE, inside ``_archive``, and the sha
        # it returns is what the code copy, the ``repo`` workspace and the
        # record all name. It used to be resolved per probe, so a commit
        # landing mid-run made the base or branch probe's workspace a different
        # commit from the code the same probe ran -- and nothing said which
        # commit was measured. Resolving at the archive and not beside it also
        # closes the smaller window between the resolution and the archive.
        repos = {"base": repo, "branch": wt}
        # ``_archive`` returns the sha it cut from, and that sha is the only
        # commit this run names. There is no fallback to the ref name: a ref
        # resolved again is the per-probe resolution this run removed, and a
        # repo workspace handed no sha refuses rather than guess one. A
        # caller whose stub returns nothing is refused here instead of
        # silently naming the ref it was given: the ref is not the commit the
        # copy was cut from.
        commits = {}
        for side, ref in sides.items():
            sha = _archive(repos[side], ref, Path(codes) / side)
            if not sha:
                raise wave.WaveError(
                    f"the archive of the {side} side ({ref}) returned no commit: "
                    "every probe and the run's record must name the commit its "
                    "code copy was cut from")
            commits[side] = sha
        for probe in req["probes"]:
            for side in sides:
                row = _one(probe, side, Path(codes) / side, provider, model, key, out,
                           worktree=wt, grants=grants, run_name=run_name,
                           # The side's repository, for a ``repo`` workspace:
                           # the member's tree on the branch side, the
                           # operator's checkout on the base side, at the
                           # commit resolved above.
                           repo=repos[side],
                           ref=commits[side])
                rows.append({"probe": probe["name"], "side": side, **row})
    finally:
        remove_tree(codes)
    granted = (key, *grants["credentials"].values())
    key = ""
    grants["credentials"] = {}
    lines = [f"# Real runs for {run_name}/{tid}", "",
             f"{provider} / {model}; each probe on the base ({sides['base']}, "
             f"{commits['base']}) and on the branch HEAD ({commits['branch']}), "
             "fresh HOME and workspace each.", ""]
    for g in grants["used"]:
        lines.append(f"Grant {g['grant']}: granted -- credential "
                     f"{', '.join(g['credentials'])}, added by the harness's forwarder to "
                     f"requests to {', '.join(g['hosts']) or '(none)'} (https upstream); the "
                     "run itself holds a placeholder.")
    for g in grants["refused"]:
        lines.append(f"Grant {g['grant']}: NOT granted, the probes ran without it -- {g['why']}.")
    for note in grant_notes:
        lines.append(f"Grants: {note}.")
    if grants["used"] or grants["refused"] or grant_notes:
        lines.append("")
    lines += ["| probe | side | stop | tool calls | in tok | out tok | s | error |",
              "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['probe']} | {r['side']} | {r.get('stop')} | {r.get('tools')} | "
                     f"{r.get('in')} | {r.get('out')} | {r.get('s')} | "
                     f"{(r.get('error') or '').replace('|', '/')[:120]} |")
    for r in rows:
        lines += ["", f"## {r['probe']} / {r['side']}: final answer (last 1200 characters)", "",
                  "```", r.get("answer") or "(none)", "```"]
    member_files.write_text(wt, "scratch/realrun/summary.md",
                            _redact("\n".join(lines) + "\n", secrets=granted))
    wave.record(run_name, "realrun", tid, rows=[{k: r.get(k) for k in ("probe", "side", "stop", "tools", "error")}
                                                for r in rows],
                # The commits the probes were RUN on, from this process and
                # not from the member's files: what the rows above measured.
                commits=dict(commits))
    return {"run": run_name, "id": tid, "rows": rows, "summary": str(out / "summary.md")}


def known_secrets() -> tuple:
    """Every value a real run's harness may hold: each provider's key and
    each grantable credential, as stored for the operator. For redacting a
    text that was made outside :func:`run` (a refusal it raised)."""
    from delfin.agent.credential_read import read_credential
    out = []
    for name in (*PROVIDER_KEYS.values(), *GRANTABLE_CREDENTIALS):
        value = read_credential(name)
        if value:
            out.append(value)
    return tuple(out)


def redact_note(text) -> str:
    """*text* through :func:`_redact` with :func:`known_secrets`: what the
    stage says to a member about a run that failed."""
    try:
        return _redact(str(text), secrets=known_secrets())
    except Exception:
        return "(the reason could not be shown)"


#: A real run's temporary tree older than this, and used by no process, is
#: a leftover of a harness that was stopped in the middle (a run's own
#: limit is 1500 s).
STALE_SECONDS = 6 * 3600


def _paths_in_use() -> set:
    """The directories and files live processes of this host hold: each
    one's working directory, root and open descriptors, resolved. What
    cannot be read (another account's processes) is left out."""
    held: set = set()
    try:
        pids = [p for p in os.listdir("/proc") if p.isdigit()]
    except OSError:
        return held
    for pid in pids:
        base = f"/proc/{pid}"
        links = [f"{base}/cwd", f"{base}/root"]
        try:
            links += [f"{base}/fd/{fd}" for fd in os.listdir(f"{base}/fd")]
        except OSError:
            pass
        for link in links:
            try:
                target = os.readlink(link)
            except OSError:
                continue
            if target.startswith("/"):
                held.add(target.split(" (deleted)")[0])
    return held


def sweep_stale_run_dirs(*, max_age_s: float = STALE_SECONDS, tmp=None, now=None) -> list[str]:
    """Remove the ``delfin-realrun-*`` trees under *tmp* (default: the
    temporary directory) that this account owns, that are older than
    *max_age_s* and that no live process uses (:func:`_paths_in_use`).
    Returns the paths removed; never raises. A run's trees are removed when
    it ends; these are the ones a killed harness left, with a run's HOME
    and copies of the member's code in them."""
    removed: list[str] = []
    try:
        base = Path(tmp or tempfile.gettempdir())
        now = time.time() if now is None else now
        uid = os.getuid()
        old = []
        for p in base.glob("delfin-realrun-*"):
            try:
                st = os.lstat(p)
            except OSError:
                continue
            if (stat.S_ISDIR(st.st_mode) and st.st_uid == uid
                    and now - st.st_mtime > max_age_s):
                old.append(str(p))
        if not old:
            return removed
        held = _paths_in_use()
        from .branch_cage import remove_tree
        for p in old:
            real = os.path.realpath(p)
            if any(h == real or h.startswith(real + "/") for h in held):
                continue
            remove_tree(p)
            if not os.path.lexists(p):
                removed.append(p)
    except Exception:  # best-effort: housekeeping of leftover temp trees; a failure removes nothing
        pass
    return removed
