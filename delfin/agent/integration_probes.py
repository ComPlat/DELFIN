"""One SAFE live probe per integration, through the production transport.

The defect this exists for was measured on 2026-12-04: the ELN client's
remote branch called ``urllib.request.open``, which does not exist, so the
client had never reached a real server -- while every one of its tests was
green against a fake on ``127.0.0.1``.  A production transport branch that
no run ever executes is invisible to tests that answer a higher layer, and
the only cure is a probe that goes through the SAME code a real call goes
through: the URL builder and the send function of that integration, not a
re-implementation of them.

So each probe here calls the product's own transport:

- ``model``   ``model_capabilities._models_url`` + ``_http_get_json`` (the
  ``/v1/models`` request the client's preflight makes), and
  ``_ollama_installed`` for its native ``/api/tags``;
- ``eln``     ``lab.eln_api.Client(...).collections()`` -- GET
  ``/api/v1/collections`` through ``_urlopen_send``;
- ``gh``      ``gh auth status`` (read-only);
- ``git``     ``safe_git.run(["ls-remote", "--heads", "origin"])``
  (read-only, and the same runner every other git read goes through);
- ``xtb``     ``qm_runtime.run_tool`` on an H2 single point in a temp dir;
- ``orca``    ``qm_health.check_tool("orca", depth="runs")`` -- presence and
  a version, never a licence-bound job;
- ``service`` ``service.client.probe()`` -- the messenger bridge/daemon
  hello over its Unix socket;
- ``sandbox`` ``api_client``'s own bwrap / Landlock / Seatbelt self-tests.

Every probe is bounded in time, writes nothing outside a temp directory, and
takes credentials only through :mod:`delfin.agent.credentials` -- and the
values are scrubbed out of every string this module returns or stores, so a
server that echoes the Authorization header back cannot put a key in the
report or in the store.

Two outcomes are deliberately NOT failures: an integration that is not
configured on this host reports ``not configured`` (an unconfigured ELN must
not make a doctor run exit non-zero), and a probe that ran and did not answer
reports ``failed`` with the error class and what to fix.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, TimeoutError as _FutureTimeout
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Optional

#: Whatever a probe answers with first, it answers within this. Each probe
#: passes its own, shorter, timeout to the call underneath; this is the
#: backstop for a call that has no timeout of its own (``run_tool``).
DEADLINE_S = 60.0

#: The store the x1 inventory reads.
STORE_NAME = "integration_probes.json"

#: What to do about an agent service that is not running: the same sentence
#: from both places in :func:`probe_service` that report one.
_START_SERVICE = ("start one with `delfin-agent service start` if you want "
                  "sessions to survive a closed window")

#: Where the store lives. None means "under the user's state root"; the
#: suite's state redirect (``state_paths.USER_STATE_SINKS``) points it at
#: the test's own directory, so a test run never writes the operator's.
_STORE_PATH: Optional[Path] = None

OK = "ok"
NOT_CONFIGURED = "not configured"
FAILED = "failed"

_DETAIL_LIMIT = 200

#: Credential values this process has read while probing. Only ever used to
#: SCRUB them out of text; never printed, never stored.
_TOUCHED: list[str] = []


@dataclass
class ProbeOutcome:
    """What one probe found.

    ``status`` is one of :data:`OK`, :data:`NOT_CONFIGURED`, :data:`FAILED`.
    ``error`` is the exception's class name when the transport raised --
    a class name carries no secret and is what a reader needs to tell a
    refused connection from a timeout.  ``fix`` is prose for the person.
    """

    name: str
    status: str
    detail: str = ""
    version: str = ""
    seconds: float = 0.0
    error: str = ""
    fix: str = ""

    @property
    def ok(self) -> bool:
        return self.status == OK

    def as_record(self) -> dict:
        """The store record: name, ok, seconds, version, error class.

        No credential value can reach here: :meth:`__post_init__`-time
        text is scrubbed by :func:`probe` before the outcome is built.
        """
        return {
            "ok": self.ok,
            "status": self.status,
            "seconds": round(self.seconds, 3),
            "version": self.version,
            "error": self.error,
            "detail": self.detail,
            "fix": self.fix,
        }


# ---------------------------------------------------------------------------
# The credential seam, and the scrubbing that follows it
# ---------------------------------------------------------------------------


def _credential(name: str) -> str:
    """A credential by NAME, through :mod:`delfin.agent.credentials`.

    The single route to a secret in this module, and the value is recorded
    in :data:`_TOUCHED` so :func:`_scrub` can take it back out of anything
    the probe reports.
    """
    try:
        from delfin.agent.credentials import load_credential

        value = str(load_credential(name) or "")
    except Exception:                                   # noqa: BLE001
        return ""
    if value and value not in _TOUCHED:
        _TOUCHED.append(value)
    return value


def _scrub(text: Any) -> str:
    """``text`` with every credential value this process read removed.

    A server is free to answer with the Authorization header it was sent,
    and an exception's message is then the key.  Replacing the value
    before it reaches a report row, a log line or the store is the only
    place that can be caught for certain.
    """
    out = str(text or "")
    for secret in _TOUCHED:
        if secret and secret in out:
            out = out.replace(secret, "<redacted>")
    return out


def _short(text: Any) -> str:
    out = _scrub(text).strip()
    return out if len(out) <= _DETAIL_LIMIT else out[:_DETAIL_LIMIT - 1] + "…"


def scrub_any(value: Any) -> Any:
    """``_scrub`` applied through a whole JSON-shaped value."""
    if isinstance(value, str):
        return _scrub(value)
    if isinstance(value, dict):
        return {k: scrub_any(v) for k, v in value.items()}
    if isinstance(value, list):
        return [scrub_any(v) for v in value]
    return value


# ---------------------------------------------------------------------------
# The probes
# ---------------------------------------------------------------------------


def _settings() -> dict:
    try:
        from delfin.user_settings import load_settings

        return load_settings() or {}
    except Exception:                                   # noqa: BLE001
        return {}


def _agent_settings() -> dict:
    return _settings().get("agent") or {}


def _openai_models(name: str, base_url: str, key_name: str,
                   label: str) -> ProbeOutcome:
    """``/v1/models`` on an OpenAI-compatible endpoint, by list.

    ``_models_url`` and ``_http_get_json`` are the functions the client's
    own model discovery uses, so the request this sends is the request a
    real turn makes -- same URL builder, same transport, same timeout
    constant.
    """
    from delfin.agent import model_capabilities as _mc

    key = _credential(key_name)
    if not key:
        return ProbeOutcome(
            name, NOT_CONFIGURED, f"no {key_name} stored",
            fix=f"delfin-agent credentials set {key_name}")
    url = _mc._models_url(base_url)
    try:
        data = _mc._http_get_json(url, _mc._TIMEOUT_MODELS, key)
    except Exception as exc:                            # noqa: BLE001
        return ProbeOutcome(
            name, FAILED,
            f"{label}: {type(exc).__name__}: {_short(exc)}",
            error=type(exc).__name__,
            fix="check the endpoint is reachable from this host, and that "
                "the stored key is still accepted")
    entries = [e for e in (data.get("data") or []) if isinstance(e, dict)]
    return ProbeOutcome(name, OK, f"{label} answered: {len(entries)} model(s)",
                        version=f"{len(entries)} models")


def probe_model_kit() -> ProbeOutcome:
    """KIT Toolbox: does the stored key list models, right now."""
    from delfin.agent import model_capabilities as _mc

    return _openai_models("model-kit", _mc._KIT_BASE_URL,
                          "KIT_TOOLBOX_API_KEY", "KIT Toolbox")


def probe_model_blablador() -> ProbeOutcome:
    """Blablador: the same question, at the address the client uses."""
    from delfin.agent import model_capabilities as _mc

    return _openai_models("model-blablador", _mc._BLABLADOR_BASE_URL,
                          "BLABLADOR_API_KEY", "Blablador")


def probe_model_ollama() -> ProbeOutcome:
    """A local Ollama, when one is configured: its native ``/api/tags``."""
    from delfin.agent import model_capabilities as _mc

    cfg = _agent_settings()
    host = str(cfg.get("ollama_host") or "").strip()
    provider = str(cfg.get("provider") or "").strip().lower()
    if not host and provider != "ollama":
        return ProbeOutcome(
            "model-ollama", NOT_CONFIGURED,
            "no local Ollama configured (agent.provider is not ollama and "
            "agent.ollama_host is empty)",
            fix="set agent.ollama_host, or start a session with "
                "--provider ollama, if you run a model locally")
    root = _mc._ollama_root(host)
    installed = _mc._ollama_installed(root)
    if installed is None:
        return ProbeOutcome(
            "model-ollama", FAILED, f"Ollama at {root} did not answer",
            error="unreachable",
            fix=f"is `ollama serve` running at {root}?")
    return ProbeOutcome("model-ollama", OK,
                        f"Ollama at {root}: {len(installed)} model(s)",
                        version=f"{len(installed)} models")


def probe_eln() -> ProbeOutcome:
    """Chemotion ELN: GET ``/api/v1/collections`` through the real client.

    ``Client.collections`` -> ``_send`` -> the route gate -> ``_transfer``
    -> ``_urlopen_send``.  That chain is the whole point: the branch that
    was dead on 2026-12-04 is the last link of it.
    """
    from delfin.lab import eln_api, eln_tools

    base = eln_tools.base_url()
    if not base:
        return ProbeOutcome(
            "eln", NOT_CONFIGURED,
            f"no ELN address configured ({eln_tools.BASE_URL_SETTING})",
            fix=f"set {eln_tools.BASE_URL_SETTING}, then store "
                f"{eln_api.TOKEN_NAME} with `delfin-agent credentials set`")
    if not _credential(eln_api.TOKEN_NAME):
        return ProbeOutcome(
            "eln", NOT_CONFIGURED,
            f"{eln_api.display_url(base)} configured, but no "
            f"{eln_api.TOKEN_NAME} is stored",
            fix=f"delfin-agent credentials set {eln_api.TOKEN_NAME}")
    client = eln_api.Client(base, _credential, timeout=10.0)
    try:
        data = client.collections()
    except eln_api.ClientError as exc:
        return ProbeOutcome(
            "eln", FAILED, _short(exc), error="ClientError",
            fix="check the address, the token, and that this host can reach "
                "the server")
    except Exception as exc:                            # noqa: BLE001
        return ProbeOutcome(
            "eln", FAILED, f"{type(exc).__name__}: {_short(exc)}",
            error=type(exc).__name__,
            fix="report this as a DELFIN bug: the ELN transport raised "
                "something its own code does not expect")
    own = data.get("own") or []
    shared = data.get("shared_with_me") or []
    return ProbeOutcome(
        "eln", OK,
        f"{eln_api.display_url(base)} answered: {len(own)} own, "
        f"{len(shared)} shared collection(s)",
        version=f"{len(own) + len(shared)} collections")


def probe_gh() -> ProbeOutcome:
    """GitHub CLI: is a login active. Read-only (``gh auth status``)."""
    if not shutil.which("gh"):
        return ProbeOutcome("gh", NOT_CONFIGURED, "gh is not on PATH",
                            fix="install the GitHub CLI")
    try:
        done = subprocess.run(["gh", "auth", "status"], capture_output=True,
                              text=True, timeout=15)
    except subprocess.TimeoutExpired:
        return ProbeOutcome("gh", FAILED, "gh auth status did not answer in 15 s",
                            error="TimeoutExpired",
                            fix="check network access to github from this host")
    except OSError as exc:
        return ProbeOutcome("gh", FAILED, f"could not run gh: {_short(exc)}",
                            error=type(exc).__name__,
                            fix="run 'gh auth status' by hand")
    if done.returncode != 0:
        return ProbeOutcome("gh", FAILED, "no active GitHub login",
                            error="not_authenticated",
                            fix="gh auth login")
    return ProbeOutcome("gh", OK, "a login is active")


def probe_git() -> ProbeOutcome:
    """git: version, and does origin answer. Read-only (``ls-remote``)."""
    from delfin.agent import safe_git

    workspace = os.environ.get("DELFIN_PROBE_WORKSPACE") or os.getcwd()
    if not shutil.which("git"):
        return ProbeOutcome("git", NOT_CONFIGURED, "git is not on PATH",
                            fix="install git")
    told = safe_git.run(["version"], workspace, timeout=10)
    version = _short(told.stdout).replace("git version ", "") if told.returncode == 0 else ""
    if not safe_git.is_checkout(workspace):
        return ProbeOutcome("git", NOT_CONFIGURED,
                            f"git {version} present; {workspace} is not a "
                            "git checkout".replace("  ", " "),
                            version=version,
                            fix="run the probe in a checkout to ask origin")
    remote = safe_git.run(["remote", "get-url", "--push", "origin"],
                          workspace, timeout=10)
    if remote.returncode != 0:
        return ProbeOutcome("git", NOT_CONFIGURED,
                            f"git {version} present; no origin remote here",
                            version=version, fix="git remote add origin <url>")
    asked = safe_git.run(["ls-remote", "--heads", "origin"], workspace,
                         timeout=20)
    if asked.returncode != 0:
        return ProbeOutcome(
            "git", FAILED, f"origin did not answer: {_short(asked.stderr)}",
            version=version, error="ls_remote_failed",
            fix="check that this host can reach the remote (a push answers "
                "the same question the hard way)")
    heads = len([ln for ln in (asked.stdout or "").splitlines() if ln.strip()])
    return ProbeOutcome("git", OK,
                        f"git {version}; origin answered with {heads} head(s)",
                        version=version, fix="")


_H2_XYZ = "2\nH2\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n"
_XTB_ENERGY_RE = re.compile(r"TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh")


def probe_xtb() -> ProbeOutcome:
    """xtb: one GFN2 single point on H2, in a temp dir, by the real runner.

    ``resolve_tool`` first and ``run_tool`` second, in that order on
    purpose: ``run_tool`` itself calls ``ensure_tool`` when a tool is
    missing, and a probe that INSTALLS things is not a probe. A missing
    xtb is "not configured" here; installing it stays the person's call.
    """
    from delfin import qm_runtime

    if qm_runtime.resolve_tool("xtb") is None:
        return ProbeOutcome("xtb", NOT_CONFIGURED, "xtb is not installed",
                            fix="install xtb, or load the module that has it")
    with tempfile.TemporaryDirectory(prefix="delfin-probe-xtb-") as work:
        xyz = Path(work) / "h2.xyz"
        xyz.write_text(_H2_XYZ, encoding="utf-8")
        try:
            done = qm_runtime.run_tool(
                "xtb", [str(xyz), "--gfn", "2", "--sp"], cwd=work,
                capture_output=True, text=True, check=False)
        except FileNotFoundError:
            return ProbeOutcome("xtb", NOT_CONFIGURED, "xtb is not installed",
                                fix="install xtb, or load the module that has it")
        except Exception as exc:                        # noqa: BLE001
            return ProbeOutcome(
                "xtb", FAILED, f"{type(exc).__name__}: {_short(exc)}",
                error=type(exc).__name__,
                fix="check the xtb installation")
    text = (done.stdout or "") + "\n" + (done.stderr or "")
    found = _XTB_ENERGY_RE.search(text)
    if done.returncode != 0 or not found:
        tail = [ln for ln in text.splitlines() if ln.strip()]
        return ProbeOutcome(
            "xtb", FAILED,
            "single point on H2: " + (_short(tail[-1]) if tail
                                      else f"exit {done.returncode}"),
            error=f"exit_{done.returncode}",
            fix="check the xtb installation: a build that cannot answer an "
                "H2 single point cannot be used for anything")
    energy = float(found.group(1))
    return ProbeOutcome("xtb", OK,
                        f"GFN2 single point on H2: {energy:.4f} Eh",
                        version=f"{energy:.4f} Eh")


def probe_orca() -> ProbeOutcome:
    """ORCA: present and startable, with a version. No licence-bound job.

    ``depth="runs"`` reads the version and starts nothing that costs a
    licence: ORCA has no ``--version`` (given one it opens it as an input
    file and exits 2), so the probe stops at "it is there and it starts".
    """
    from delfin import qm_health

    health = qm_health.check_tool("orca", depth="runs", timeout=15)
    level = str(getattr(health, "level", "absent") or "absent")
    if level == "absent":
        return ProbeOutcome(
            "orca", NOT_CONFIGURED,
            _short(getattr(health, "why", "")) or "ORCA is not installed",
            fix="unpack ORCA where DELFIN looks for it, or set ORCA_BINARY "
                "(it is licensed and fetched by whoever holds the licence)")
    if level == "fail":
        return ProbeOutcome(
            "orca", FAILED, _short(getattr(health, "why", "")) or "will not start",
            error="unstartable",
            fix=_short(getattr(health, "fix", "")) or "check the ORCA installation")
    version = str(getattr(health, "version", "") or "")
    return ProbeOutcome("orca", OK,
                        f"ORCA at {_short(getattr(health, 'path', ''))}"
                        + (f" ({version})" if version else " (starts)"),
                        version=version)


def probe_service() -> ProbeOutcome:
    """The messenger bridge / agent daemon: hello over its Unix socket.

    ``service.client.probe`` is the production handshake -- the same
    ``ServiceClient`` a window and the bridge itself use, including the
    two refusals that make it safe (the socket's directory must be this
    uid's and 0700; the peer must run as this uid).
    """
    from delfin.agent.service import client as _client

    hello, why = _client.probe(timeout=3.0)
    if hello:
        return ProbeOutcome(
            "service", OK,
            f"the agent service answered: protocol "
            f"{hello.get('protocolVersion')}",
            version=str(hello.get("protocolVersion") or ""))
    if why == "none":
        return ProbeOutcome(
            "service", NOT_CONFIGURED, "no agent service listening",
            fix=_START_SERVICE)
    # A refusal is only a fault when there is something there to refuse.
    # ``check_socket_dir`` refuses the DIRECTORY before the connect, so a
    # loose permissions bit on a runtime directory with no socket in it
    # reaches here as ``unsafe: ... is open to others`` -- measured on a
    # host with no service running at all, where the row then read as a
    # handshake failure. There is nothing to hand-shake with: the service
    # is simply not configured here, and the permission finding is a
    # hygiene note about the directory, not a broken integration.
    # A socket that IS there and is refused stays a FAIL, because that is
    # the case the refusal exists for (a planted or foreign socket).
    if not os.path.lexists(_client.rundir.socket_path()):
        return ProbeOutcome(
            "service", NOT_CONFIGURED,
            f"no agent service listening ({_short(why)})",
            fix=_START_SERVICE)
    return ProbeOutcome("service", FAILED, _short(why), error="handshake_failed",
                        fix="the socket answered but not with this protocol: "
                            "restart the service so both sides match")


def probe_sandbox() -> ProbeOutcome:
    """Which mechanism can hold a shell command here, by its own self-test.

    The three probes are the product's: ``_bwrap_functional`` runs the same
    namespace shape the real wrap uses, ``_landlock_functional`` asks the
    kernel for the Landlock ABI, ``_seatbelt_functional`` for Seatbelt.
    Asking about all three is what keeps a Landlock host from being told to
    install bubblewrap.
    """
    try:
        from delfin.agent import api_client as _api
    except Exception as exc:                            # noqa: BLE001
        return ProbeOutcome("sandbox", FAILED,
                            f"{type(exc).__name__}: {_short(exc)}",
                            error=type(exc).__name__,
                            fix="report this as a DELFIN bug")
    for name, probe in (("bwrap", _api._bwrap_functional),
                        ("Landlock", _api._landlock_functional),
                        ("Seatbelt", _api._seatbelt_functional)):
        try:
            if probe():
                return ProbeOutcome("sandbox", OK,
                                    f"{name} self-test passed", version=name)
        except Exception:                               # noqa: BLE001
            continue
    return ProbeOutcome(
        "sandbox", NOT_CONFIGURED, "no sandbox mechanism works on this host",
        fix="install bubblewrap, or run on a kernel with Landlock "
            "(Linux 5.13+); the write gate is what holds until then")


#: One entry per integration, in report order. The name is what
#: ``doctor --live NAME`` takes and what the store keys on.
PROBES: dict[str, Callable[[], ProbeOutcome]] = {
    "model-kit": probe_model_kit,
    "model-blablador": probe_model_blablador,
    "model-ollama": probe_model_ollama,
    "eln": probe_eln,
    "gh": probe_gh,
    "git": probe_git,
    "xtb": probe_xtb,
    "orca": probe_orca,
    "service": probe_service,
    "sandbox": probe_sandbox,
}


# ---------------------------------------------------------------------------
# Running them
# ---------------------------------------------------------------------------


def _bounded(fn: Callable[[], ProbeOutcome], name: str,
             deadline: float) -> ProbeOutcome:
    """``fn()``, or a FAILED outcome naming the timeout.

    ``run_tool`` builds a ``subprocess.run`` with no timeout of its own, so
    the only bound that holds for every probe is the one around the call.
    The worker is left to finish on its own: the report is what has to be
    bounded, and killing a thread is not something Python offers.
    """
    started = time.monotonic()
    pool = ThreadPoolExecutor(max_workers=1,
                              thread_name_prefix=f"probe-{name}")
    try:
        future = pool.submit(fn)
        try:
            outcome = future.result(timeout=deadline)
        except _FutureTimeout:
            return ProbeOutcome(name, FAILED, f"did not answer within "
                                f"{deadline:g} s", seconds=time.monotonic() - started,
                                error="timeout",
                                fix="check what it is waiting on: this probe is "
                                    "time-bounded on purpose")
        except Exception as exc:                        # noqa: BLE001
            return ProbeOutcome(name, FAILED,
                                f"{type(exc).__name__}: {_short(exc)}",
                                seconds=time.monotonic() - started,
                                error=type(exc).__name__,
                                fix="report this as a DELFIN bug: the probe "
                                    "raised instead of reporting")
    finally:
        pool.shutdown(wait=False)
    outcome.name = name
    if not outcome.seconds:
        outcome.seconds = time.monotonic() - started
    # Everything the outcome carries goes out scrubbed, whatever the probe
    # put in it: a transport that echoes the request is not this module's
    # to trust.
    outcome.detail = _short(outcome.detail)
    outcome.version = _short(outcome.version)
    outcome.fix = _short(outcome.fix)
    return outcome


def names(selection: str = "all") -> list[str]:
    """The probes ``selection`` names, or all of them.

    A name that is not a probe is refused loudly rather than silently
    skipping: ``delfin-agent doctor --live xtbb`` must not report a clean
    run of nothing.
    """
    wanted = str(selection or "all").strip()
    if wanted in ("", "all"):
        return list(PROBES)
    chosen = [n for n in (w.strip() for w in wanted.split(",")) if n]
    unknown = [n for n in chosen if n not in PROBES]
    if unknown:
        raise ValueError(
            f"no probe named {', '.join(unknown)}; the probes are "
            f"{', '.join(PROBES)}")
    return chosen


def probe(selection: str = "all", *,
          deadline: float = DEADLINE_S) -> list[ProbeOutcome]:
    """Run the selected probes and record each in the store.

    Never raises for a probe's own failure -- every one becomes an outcome.
    A bad NAME does raise: a report of zero probes reads as a clean run.
    """
    outcomes = []
    for name in names(selection):
        outcome = _bounded(PROBES[name], name, deadline)
        outcomes.append(outcome)
    record(outcomes)
    return outcomes


# ---------------------------------------------------------------------------
# The store the inventory reads
# ---------------------------------------------------------------------------


def store_path() -> Path:
    """``~/.delfin/integration_probes.json`` (``DELFIN_STATE`` honoured).

    ``_STORE_PATH`` is the seam the suite's state redirect sets, so a test
    run records its probe rows in its own directory instead of the user's
    store -- listed in ``state_paths.USER_STATE_SINKS`` like every other
    writer under ``~/.delfin``.
    """
    if _STORE_PATH is not None:
        return Path(_STORE_PATH)
    from delfin.agent import state_paths

    return state_paths.state_root() / STORE_NAME


def read_store() -> dict:
    """The store's ``{"probes": {name: record}}``, or an empty skeleton.

    A torn or unreadable file is an empty store and never an exception:
    this is read on the fast path of every doctor run, and a broken
    telemetry file must not break the report.
    """
    path = store_path()
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {"probes": {}}
    if not isinstance(data, dict) or not isinstance(data.get("probes"), dict):
        return {"probes": {}}
    return data


def record(outcomes: list[ProbeOutcome], *, now: Optional[float] = None) -> Path:
    """Merge ``outcomes`` into the store, owner-only, atomically.

    Merged rather than replaced: the inventory asks "has this ever run",
    and a one-integration run must not erase the eleven other answers.
    Written atomically because a reader (the inventory, a second session
    on a shared home) can be reading while this writes.
    """
    from delfin.agent import state_paths

    data = read_store()
    probes = data["probes"]
    stamp = time.time() if now is None else float(now)
    for outcome in outcomes:
        probes[outcome.name] = {**outcome.as_record(), "at": stamp}
    path = store_path()
    state_paths.write_text_atomic(path, scrub_any(
        json.dumps({"version": 1, "probes": probes,
                    "updated": stamp}, indent=1, sort_keys=True)))
    return path


__all__ = [
    "DEADLINE_S", "FAILED", "NOT_CONFIGURED", "OK", "PROBES", "ProbeOutcome",
    "STORE_NAME", "names", "probe", "probe_eln", "probe_gh", "probe_git",
    "probe_model_blablador", "probe_model_kit", "probe_model_ollama",
    "probe_orca", "probe_sandbox", "probe_service", "probe_xtb",
    "read_store", "record", "scrub_any", "store_path",
]
