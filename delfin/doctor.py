"""Installation self-check for DELFIN (``delfin doctor``).

Complements ``delfin-agent doctor`` (delfin/agent/doctor.py), which checks
the agent stack; this one checks what a calculation needs.

Each check is a small function returning a :class:`CheckResult`.  The
checks are deliberately cheap: they only locate binaries via ``PATH``
(``shutil.which``), run ``--version`` probes, touch the scratch
directory, and look at files/keys on disk.  They NEVER start a
computation and NEVER open a network connection; the one exception is
``check_clusters(budget=True)`` (``delfin doctor --budget``), which runs a
cluster's budget script over its open tunnel.

Status values:
    "ok"      — the prerequisite works
    "missing" — not installed / not configured (informational)
    "broken"  — present but does not work (e.g. found but fails to start)

``exit_code`` treats only ``"broken"`` as failure: a machine without
SLURM or without a KIT key is a valid setup, a machine whose ORCA
crashes on ``--version`` is not.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
import urllib.error
from dataclasses import dataclass, field
from pathlib import Path

from delfin.agent import credentialed_http
from delfin.agent import provider_table as _provider_table

__all__ = [
    "CheckResult",
    "check_orca",
    "check_opi",
    "check_xtb",
    "check_openmpi",
    "check_scratch_dir",
    "check_slurm",
    "check_kit_toolbox_key",
    "check_kit_toolbox_key_live",
    "check_blablador_key_live",
    "check_model_answers_live",
    "check_docs_index",
    "check_command_isolation",
    "check_no_exported_key",
    "check_clusters",
    "run_all",
    "exit_code",
]

OK = "ok"
MISSING = "missing"
BROKEN = "broken"

# Keep version probes snappy: these must never hang the doctor.
_PROBE_TIMEOUT_S = 15

# The KIT Toolbox model list endpoint, from the one constant that owns the URL.
_KIT_MODELS_URL = _provider_table.base_url("kit") + "/models"

#: The providers whose endpoint and key these live checks know, by the name
#: a session uses (``--provider``): (base URL, credential name). One table
#: for the key checks and the answer check, from the constants that own
#: the URLs, so a provider cannot be checked at one address and used at
#: another.
_LIVE_PROVIDERS: dict[str, tuple[str, str]] = _provider_table.live_checks()


@dataclass
class CheckResult:
    """Outcome of a single installation check.

    Fields:
        name: short identifier of the check (e.g. "orca").
        status: "ok" | "missing" | "broken".
        detail: one-line human-readable finding (never a secret value).
        fix_hint: how to fix a "missing"/"broken" result; "" when ok.
    """

    name: str
    status: str
    detail: str = ""
    fix_hint: str = field(default="")


def _probe(binary: str, args: list[str]) -> tuple[str | None, str | None]:
    """Run ``binary args``; return (resolved_path, first_output_line).

    Returns ``(None, reason)`` when the binary is not on PATH or the
    probe fails.  No network is involved — ``--version`` is local.
    """
    path = shutil.which(binary)
    if path is None:
        return None, f"{binary} not found on PATH"
    try:
        proc = subprocess.run(
            [path, *args],
            capture_output=True,
            text=True,
            timeout=_PROBE_TIMEOUT_S,
            check=False,
        )
    except (subprocess.TimeoutExpired, OSError) as exc:
        return path, f"{binary} found at {path} but failed to run: {exc}"
    if proc.returncode != 0:
        return path, (
            f"{binary} found at {path} but exited with code {proc.returncode}"
        )
    first_line = (proc.stdout or proc.stderr or "").strip().splitlines()
    return path, first_line[0] if first_line else ""


def _check_binary(name: str, binary: str, version_flag: str,
                  missing_hint: str) -> CheckResult:
    """Shared logic for the binary checks (ORCA, xtb, mpirun, sinfo)."""
    path, info = _probe(binary, [version_flag])
    if path is None:
        return CheckResult(name, MISSING, info or f"{binary} not found",
                           missing_hint)
    if info and info.startswith(f"{binary} found at"):
        return CheckResult(name, BROKEN, info,
                           f"check the {binary} installation at {path}")
    return CheckResult(name, OK, info or f"{binary} at {path}")


def _tool_health(name: str):
    """What DELFIN's own tool resolver knows about ``name``.

    ``qm_health.check_tool`` finds a tool the way DELFIN runs it (PATH,
    ``ORCA_BINARY``/``ORCA_PATH``, the qm_tools directory, dangling links)
    and knows each program's probe. ORCA has no ``--version``: given one it
    tries to open it as an input file and exits 2, so probing it that way
    reported every working ORCA as broken (review of the first run,
    2026-09-16). ``depth="runs"`` starts only what can be started safely.
    """
    from delfin import qm_health
    return qm_health.check_tool(name, depth="runs", timeout=_PROBE_TIMEOUT_S)


def _check_qm_tool(name: str, missing_hint: str) -> CheckResult:
    try:
        health = _tool_health(name)
    except Exception as exc:
        return CheckResult(name, BROKEN, f"could not check {name}: {exc}",
                           "report this as a DELFIN bug")
    level = str(getattr(health, "level", "absent") or "absent")
    path = str(getattr(health, "path", "") or "")
    why = str(getattr(health, "why", "") or "")
    fix = str(getattr(health, "fix", "") or "")
    if level == "absent":
        return CheckResult(name, MISSING, why or f"{name} not found", missing_hint)
    if level == "fail":
        return CheckResult(name, BROKEN,
                           f"{name} at {path}: {why}" if path else why,
                           fix or f"check the {name} installation")
    version = str(getattr(health, "version", "") or "")
    detail = f"{name} at {path}" + (f" ({version})" if version else "")
    return CheckResult(name, OK, detail)


def check_orca() -> CheckResult:
    """ORCA found where DELFIN looks for it: qm_runtime.find_orca_dir.

    The same function the installer wires ORCA with (settings, the tool
    resolver, unpacked orca_* directories), so the two cannot disagree.
    The directory found is handed to the health check as ORCA_BINARY for
    the duration of the check (unless the environment names one already),
    so the program checked is the one found; the environment is restored.
    With no ORCA directory found, the resolver's own verdict is reported.
    """
    hint = ("unpack ORCA (https://orcaforum.kofo.mpg.de) into ~/software and run "
            "install.sh again, or pass install.sh --orca DIR|TARBALL; or set ORCA_BINARY")
    try:
        from delfin.qm_runtime import find_orca_dir
        where = find_orca_dir()
    except Exception as exc:
        return CheckResult("orca", BROKEN, f"could not look for orca: {exc}",
                           "report this as a DELFIN bug")
    if not where:
        # The resolver's own verdict: it names a dangling link or a program
        # that will not start, which "not found" would hide.
        return _check_qm_tool("orca", hint)
    named = bool(os.environ.get("ORCA_BINARY"))
    if not named:
        os.environ["ORCA_BINARY"] = str(Path(where) / "orca")
    try:
        return _check_qm_tool("orca", hint)
    finally:
        if not named:
            os.environ.pop("ORCA_BINARY", None)


#: The OPI version every DELFIN installation carries (the ``orca`` extra
#: pins the same; tests/test_opi_is_the_same_everywhere.py).
OPI_VERSION = "3.0.0"


def check_opi() -> CheckResult:
    """ORCA's Python interface, in the one version DELFIN pins.

    Not installed is "missing" (DELFIN still reads ORCA's text output);
    another version is "broken": it may build an input or read an output
    differently from every other host.

    The hint installs OPI alone into the Python running this check, with
    numpy and rdkit held inside both OPI's and DELFIN's bounds. Rejected:
    `pip install "delfin-complat[orca]"`, the hint until 2026-11-13: on
    Python 3.11 (what install.sh builds) the set has no solution -- OPI
    wants numpy>=2.2.6, mendeleev declares numpy<2 below 3.12 -- and from
    a source checkout it fetches DELFIN from PyPI over the editable
    install. Measured in a Python 3.11 venv with DELFIN's pins: without
    the numpy bound pip takes numpy 2.4.6 (DELFIN admits <2.3); with it,
    numpy 2.2.6, rdkit 2025.9.6 and OPI install, pip names mendeleev's
    declared numpy<2, and mendeleev's element data reads as before (the
    Pi runs the same combination through its overrides)."""
    import sys
    from importlib import metadata
    hint = (f'{sys.executable} -m pip install "orca-pi=={OPI_VERSION}" '
            '"numpy>=2.2.6,<2.3" "rdkit>=2025.3.2,!=2026.3.6,<2026.10"')
    if sys.version_info < (3, 12):
        hint += ("  (pip then reports that mendeleev declares numpy<2 below Python "
                 "3.12; expected: its data reads the same on numpy 2.2)")
    try:
        found = metadata.version("orca-pi")
    except metadata.PackageNotFoundError:
        return CheckResult("opi", MISSING, "OPI (orca-pi) is not installed", hint)
    if found != OPI_VERSION:
        return CheckResult("opi", BROKEN,
                           f"OPI {found} is installed; DELFIN uses {OPI_VERSION}", hint)
    return CheckResult("opi", OK, f"OPI {found}")


def check_xtb() -> CheckResult:
    """xtb found and answers its version probe."""
    return _check_qm_tool(
        "xtb",
        "install xtb or add it to PATH (conda install xtb, or module load)",
    )


def check_openmpi() -> CheckResult:
    """mpirun (OpenMPI) found and answers ``mpirun --version``."""
    return _check_binary(
        "openmpi", "mpirun", "--version",
        "install OpenMPI (mpirun) or load the matching module",
    )


def check_scratch_dir(scratch_dir: str | os.PathLike | None = None) -> CheckResult:
    """Scratch directory exists and is writable.

    Resolution order: explicit argument, ``$DELFIN_SCRATCH``,
    ``$TMPDIR``, then the system temp directory.
    """
    if scratch_dir is None:
        scratch_dir = os.environ.get("DELFIN_SCRATCH") or os.environ.get(
            "TMPDIR") or tempfile.gettempdir()
    path = Path(scratch_dir)
    if not path.exists():
        return CheckResult(
            "scratch_dir", MISSING, f"{path} does not exist",
            f"create it (mkdir -p {path}) or point $DELFIN_SCRATCH "
            "at an existing directory",
        )
    probe = path / ".delfin_doctor_probe"
    try:
        probe.write_text("", encoding="utf-8")
        probe.unlink()
    except OSError as exc:
        return CheckResult(
            "scratch_dir", BROKEN, f"{path} exists but is not writable: {exc}",
            "fix permissions or choose another scratch directory "
            "via $DELFIN_SCRATCH",
        )
    return CheckResult("scratch_dir", OK, f"{path} exists and is writable")


def check_slurm() -> CheckResult:
    """SLURM visible via ``sinfo`` — optional, absence is not an error."""
    return _check_binary(
        "slurm", "sinfo", "--version",
        "optional: install SLURM client tools if you submit to a cluster",
    )


def _stored_key(name: str) -> str:
    """One key, through the shared reader. Never raises, never logs it."""
    from delfin.agent.credential_read import read_credential
    return read_credential(name, env_fallback=True)


def _reread_after_refusal(name: str, sent: str) -> str:
    """Re-read *name* from the store after the endpoint refused *sent*.

    The store module answers from the copy this process read; when the
    key was rotated after that read the 401 says the OLD key is refused,
    not that the stored key is. Only ``delfin-agent doctor --live``
    reaches this. Forget this process's copy through the store
    module's own reset, read again, and hand back the value ONLY when it
    differs: the same refused key re-sent proves nothing. Never logged.
    """
    try:
        from delfin.agent import credentials
        credentials.reset_keyring_state()
    except Exception:
        pass
    fresh = _stored_key(name)
    return fresh if fresh and fresh != sent else ""


def _key_live(check: str, models_url: str, key_name: str,
              timeout_s: float) -> CheckResult:
    """Whether the endpoint accepts the stored key: list its models.

    Read-only -- it lists models and sends nothing. The key travels to
    the endpoint it belongs to and nowhere else, and never appears in the
    result: an expired key and a wrong key are the same answer here, and
    printing either would put a secret in a log.

    A key being ACCEPTED is not a model answering: on 2026-11-23 this
    question had a yes while every Blablador model was refusing work.
    ``check_model_answers_live`` asks the second question.
    """
    key = _stored_key(key_name)
    if not key:
        return CheckResult(
            check, MISSING, f"no {key_name} to check",
            f"delfin-agent credentials set {key_name}")

    def _ask(k: str):
        # The one credentialed send: a held key goes only below its own
        # endpoint, whatever URL reached this function.
        return credentialed_http.send(models_url, timeout_s=timeout_s, api_key=k) or {}

    try:
        data = _ask(key)
        count = len(data.get("data") or [])
        return CheckResult(check, OK, f"accepted ({count} models offered)")
    except urllib.error.HTTPError as exc:
        if exc.code in (401, 403):
            # The key THIS call sent may be one the store rotated away
            # after this process read it: re-read before
            # counting the stored key refused, and retry once only with a
            # value that actually differs.
            fresh = _reread_after_refusal(key_name, key)
            if fresh:
                try:
                    data = _ask(fresh)
                    count = len(data.get("data") or [])
                    return CheckResult(
                        check, OK,
                        f"accepted after re-reading the store "
                        f"({count} models offered)")
                except urllib.error.HTTPError as retry_exc:
                    # The retry got its own answer: report THAT status,
                    # not the original refusal -- a fresh-key 500 is the
                    # server failing, not the stored key refused (the
                    # model-answer probe answers the same way).
                    if retry_exc.code in (401, 403):
                        return CheckResult(
                            check, MISSING,
                            f"the stored key is refused by the server "
                            f"(HTTP {retry_exc.code})",
                            f"delfin-agent credentials set {key_name}")
                    return CheckResult(
                        check, MISSING,
                        f"the server answered HTTP {retry_exc.code}")
                except Exception as retry_exc:
                    # No HTTP answer (timeout, DNS, reset): this says
                    # nothing about the key, so do not word it as refused.
                    return CheckResult(
                        check, MISSING,
                        f"could not be checked: {type(retry_exc).__name__}",
                        "this says nothing about the key; check the "
                        "connection first")
            return CheckResult(
                check, MISSING,
                f"the stored key is refused by the server (HTTP {exc.code})",
                f"delfin-agent credentials set {key_name}")
        return CheckResult(check, MISSING,
                           f"the server answered HTTP {exc.code}")
    except Exception as exc:
        # Unreachable is not the same as refused, and saying so keeps
        # somebody from replacing a key that was never the problem.
        return CheckResult(
            check, MISSING,
            f"could not be checked: {type(exc).__name__}",
            "this says nothing about the key; check the connection first")


def check_kit_toolbox_key_live(timeout_s: float = 15.0) -> CheckResult:
    """Ask the KIT-Toolbox whether the stored key is still accepted.

    Deliberately NOT part of run_all: it reaches the network, so it would
    make every doctor run wait on a remote host and could hang one that
    only wanted to know what is installed. ``delfin-agent doctor --live``
    runs it.
    """
    return _key_live("kit_toolbox_key_live", _KIT_MODELS_URL,
                     "KIT_TOOLBOX_API_KEY", timeout_s)


def check_blablador_key_live(timeout_s: float = 15.0) -> CheckResult:
    """Ask Blablador whether the stored key is still accepted.

    The same question as KIT's, through the same function. On its own it
    would have answered yes on the evening it mattered -- see
    ``check_model_answers_live``.
    """
    base, name = _LIVE_PROVIDERS["blablador"]
    return _key_live("blablador_key_live", base + "/models", name,
                     timeout_s)


def check_model_answers_live(provider: str, model: str,
                             timeout_s: float = 30.0) -> CheckResult:
    """Whether *model* on *provider* answers: one minimal prompt.

    MEASURED 2026-11-23: twenty-two agents on Blablador ended on a reply
    no model had produced -- "There's an issue with the selected model
    ..." with 0 tokens -- while the key was ACCEPTED and the model was
    LISTED. Neither of those is the question. A model that answers has
    read the prompt, so the verdict is the prompt tokens the endpoint
    reports, never the wording of its reply: a gateway's sentence changes,
    a count does not. A reasoning model that spends a small budget before
    writing a word has still read the prompt, and passes.

    Unlike the key checks this SENDS something: "Reply with exactly: OK",
    at most 64 tokens back. It is never part of a fast doctor run.
    """
    check = f"model_answers_live:{provider}"
    if provider not in _LIVE_PROVIDERS:
        return CheckResult(
            check, MISSING,
            f"no live check for provider {provider!r} "
            f"(known: {', '.join(sorted(_LIVE_PROVIDERS))})")
    base, key_name = _LIVE_PROVIDERS[provider]
    key = _stored_key(key_name)
    if not key:
        return CheckResult(check, MISSING, f"no {key_name} to check",
                           f"delfin-agent credentials set {key_name}")
    body = {"model": model,
            "messages": [{"role": "user", "content": "Reply with exactly: OK"}],
            "max_tokens": 64, "stream": False}

    def _ask(k: str):
        return credentialed_http.send(base + "/chat/completions", method="POST",
                                      body=body, timeout_s=timeout_s, api_key=k) or {}

    try:
        data = _ask(key)
    except urllib.error.HTTPError as exc:
        if exc.code not in (401, 403):
            return CheckResult(check, MISSING,
                               f"{model}: the server answered HTTP {exc.code}")
        # Same rotation case as _key_live: the refusal may be about a
        # key the store rotated away while this process kept its copy.
        fresh = _reread_after_refusal(key_name, key)
        if fresh:
            try:
                data = _ask(fresh)
            except urllib.error.HTTPError as exc2:
                exc = exc2
            except Exception as exc2:
                return CheckResult(
                    check, MISSING, f"{model}: could not be checked: "
                    f"{type(exc2).__name__}",
                    "this says nothing about the key or the model; check the "
                    "connection first")
            else:
                exc = None
        if exc is not None:
            if exc.code in (401, 403):
                return CheckResult(
                    check, MISSING,
                    f"{model}: the stored key is refused (HTTP {exc.code})",
                    f"delfin-agent credentials set {key_name}")
            return CheckResult(
                check, MISSING,
                f"{model}: the server answered HTTP {exc.code}")
    except Exception as exc:
        return CheckResult(
            check, MISSING, f"{model}: could not be checked: "
            f"{type(exc).__name__}",
            "this says nothing about the key or the model; check the "
            "connection first")
    usage = data.get("usage") if isinstance(data, dict) else None
    prompt_tokens = 0
    if isinstance(usage, dict):
        try:
            prompt_tokens = int(usage.get("prompt_tokens") or 0)
        except (TypeError, ValueError):
            prompt_tokens = 0
    if prompt_tokens > 0:
        return CheckResult(check, OK,
                           f"{model} answers ({prompt_tokens} prompt tokens)")
    reply = ""
    try:
        reply = str(((data.get("choices") or [{}])[0].get("message") or {})
                    .get("content") or "")
    except Exception:
        reply = ""
    return CheckResult(
        check, MISSING,
        f"{model}: the endpoint answered without running the model (no "
        f"prompt tokens reported); its reply was {reply[:160]!r}",
        "usually the model is not being served right now: retry later, "
        "or choose another model")


def check_kit_toolbox_key() -> CheckResult:
    """KIT-Toolbox API key configured — presence only, never the value.

    Looked up the way DELFIN looks it up: the environment first, then the
    credential store ``~/.delfin/credentials.json``. Reading only the
    environment reported the key missing for every user who had stored it.
    """
    try:
        from delfin.agent.credential_read import read_credential
        present = bool(read_credential("KIT_TOOLBOX_API_KEY",
                                       env_fallback=True))
    except Exception:
        present = bool(os.environ.get("KIT_TOOLBOX_API_KEY"))
    if present:
        # Presence, and the message says so. A stored key that the server
        # has since expired reads exactly like a working one here, and
        # then the run dies at engine start -- measured 2026-09-28, where
        # a benchmark trial was blocked by a key this check called
        # configured. check_kit_toolbox_key_live() is the one that asks.
        return CheckResult("kit_toolbox_key", OK,
                           "KIT_TOOLBOX_API_KEY is configured "
                           "(present; not checked against the server)")
    return CheckResult(
        "kit_toolbox_key", MISSING, "KIT_TOOLBOX_API_KEY is not configured",
        "store it with `delfin-agent credentials set KIT_TOOLBOX_API_KEY` "
        "or export KIT_TOOLBOX_API_KEY",
    )


def check_review_route() -> CheckResult:
    """Whether the review gate's own ``review_base_url`` is one the keyed
    send accepts: a URL below no provider endpoint counts only when the
    person's allow record names it (RT-47). Names the exact entry to add;
    the settings file is read, never written."""
    from delfin.agent import credentialed_http
    hint = credentialed_http.route_hint()
    if hint:
        return CheckResult("review_route", MISSING,
                           "agent.swarm.review_base_url is not in the allow record: "
                           "the review gate's requests to it are refused", hint)
    return CheckResult("review_route", OK,
                       "the review gate's endpoint is one the keyed send accepts")


def check_command_isolation() -> CheckResult:
    """What confines the agent's commands on THIS host.

    ok: bubblewrap works, or Landlock with the socket guard (seccomp user
    notification). missing: neither -- a locked session then refuses shell
    commands and an unattended run is held by path checks only. The setting
    ``agent.bash_isolation = "off"`` is named: it switches the isolation off
    by choice.
    """
    from delfin import native_windows
    if native_windows.is_native():
        return CheckResult("command_isolation", MISSING,
                           "none on Windows; the DELFIN agent and dashboard "
                           "do not start here",
                           "use the DELFIN app for Windows "
                           "(tools/windows-launcher/README.md) or WSL")
    try:
        from delfin.agent import shell_sandbox as SS
        from delfin.agent import socket_guard as SG
        bwrap = bool(SS._bwrap_functional())
        landlock = bool(SS._landlock_functional())
        guard = bool(SG.available())
    except Exception as exc:  # pragma: no cover - import environment issue
        return CheckResult("command_isolation", BROKEN,
                           f"could not probe isolation: {exc}",
                           "check your DELFIN installation (delfin.agent)")
    try:
        from delfin.user_settings import load_settings
        setting = str(((load_settings() or {}).get("agent") or {})
                      .get("bash_isolation", "auto") or "auto")
    except Exception:
        setting = "auto"
    parts = [f"bubblewrap {'works' if bwrap else 'unavailable'}",
             f"Landlock {'available' if landlock else 'unavailable'}",
             f"socket guard {'available' if guard else 'unavailable'}",
             f"agent.bash_isolation={setting}"]
    detail = ", ".join(parts)
    if setting.strip().lower() == "off":
        return CheckResult(
            "command_isolation", MISSING, detail + " (switched off)",
            "unattended runs are not isolated while agent.bash_isolation is "
            "\"off\"; set it to \"auto\" in ~/.delfin_settings.json unless a "
            "workflow needs raw bash")
    if bwrap or (landlock and guard):
        return CheckResult("command_isolation", OK, detail)
    return CheckResult(
        "command_isolation", MISSING, detail,
        "without bubblewrap or Landlock (Linux 5.13+) a locked session "
        "refuses shell commands and an unattended run is held by path "
        "checks only; install bubblewrap or use a newer kernel")


def check_no_exported_key() -> CheckResult:
    """No provider key exported in the environment -- names only."""
    try:
        from delfin.agent import process_guard
        names = process_guard.exported_provider_keys()
        advice = process_guard.exported_key_advice(names) if names else ""
    except Exception:
        names, advice = [], ""
    # A key nobody exports can still be readable: an alias sets it for one
    # command, and the line stays in a file the group may read. Asking the
    # environment alone answered a narrower question than this check's
    # name promises.
    try:
        from delfin.agent import credentials as _cred
        at_risk = _cred.keys_in_readable_shell_files()
    except Exception:
        at_risk = []
    if not names and not at_risk:
        return CheckResult("exported_keys", OK,
                           "no provider key exported or left in a "
                           "readable shell file")
    if not names:
        first = at_risk[0]
        return CheckResult(
            "exported_keys", MISSING,
            f"{first['name']} sits in {first['file']}:{first['line_no']}, "
            f"which {first['readable_by']} can read (mode {first['mode']})",
            f"Store it with `delfin-agent credentials set {first['name']}`, "
            "take the line out, and chmod 600 the file.")
    return CheckResult("exported_keys", MISSING,
                       f"{', '.join(names)} exported in the environment", advice)


def check_docs_index() -> CheckResult:
    """DELFIN doc-search index file exists and is readable JSON."""
    try:
        # Lazy import: the indexer is only needed for the path helper.
        from delfin.doc_server.indexer import get_default_index_path
        idx = get_default_index_path()
    except Exception as exc:  # pragma: no cover - import environment issue
        return CheckResult(
            "docs_index", BROKEN, f"could not resolve index path: {exc}",
            "check your DELFIN installation (delfin.doc_server)",
        )
    if not idx.exists():
        return CheckResult(
            "docs_index", MISSING, f"no index at {idx}",
            "run the doc indexer (delfin-docs-index) to build it",
        )
    try:
        json.loads(idx.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return CheckResult(
            "docs_index", BROKEN, f"index at {idx} is unreadable: {exc}",
            "rebuild it with delfin-docs-index",
        )
    return CheckResult("docs_index", OK, f"index present at {idx}")


def _cluster_modules():
    """The delfin.remote pieces the cluster check needs, or ImportError.

    One named seam instead of four import statements inside the check, for
    two reasons. It is the only thing that may raise ImportError for an
    absent optional package, so the handler cannot silently swallow an
    ImportError raised deeper in. And it is patchable: a test that has to
    behave the same on a machine WITH the cluster tunnel and one without
    replaces this function, where patching sys.modules does not work --
    once delfin.remote.clusters has been imported, ``from delfin.remote
    import clusters`` reads the attribute off the parent package and never
    consults sys.modules again. Measured on CI 2026-11-19, where the
    package is installed and a sys.modules-based test passed locally and
    failed there.
    """
    from delfin.remote import clusters as _clusters
    from delfin.remote import connection as _connection
    from delfin.remote.errors import RemoteError, RemoteRefused
    return _clusters, _connection, RemoteError, RemoteRefused


def _clusters_without_the_tunnel(settings: dict | None,
                                 exc: ImportError) -> list[CheckResult]:
    """What to report when the cluster tunnel is not installed.

    Nothing, unless ``remote.clusters`` names a cluster: a machine that does
    not submit to one is complete without the package, and a report it
    cannot act on is noise. Where a cluster IS configured the package is
    needed, so the row says which package and how to get it -- never that
    DELFIN crashed.

    The settings are read here rather than through ``delfin.remote``, whose
    import is the one that just failed.
    """
    if settings is None:
        try:
            from delfin.user_settings import load_settings
            settings = load_settings()
        except Exception:
            settings = {}
    remote = settings.get("remote") if isinstance(settings, dict) else None
    block = remote.get("clusters") if isinstance(remote, dict) else None
    if not isinstance(block, dict) or not block:
        return []
    named = ", ".join(sorted(str(k) for k in block))
    return [CheckResult(
        "clusters", MISSING,
        f"{len(block)} cluster(s) configured ({named}), and the cluster "
        f"tunnel is not installed: {exc}",
        "install the cluster tunnel package, or remove remote.clusters from "
        "~/.delfin_settings.json if you do not submit to a cluster",
    )]


def check_clusters(*, budget: bool = False, settings: dict | None = None,
                   ctun_config: str | os.PathLike | None = None) -> list[CheckResult]:
    """One result per cluster in ``remote.clusters`` (delfin.remote).

    "broken": DELFIN refuses the cluster until its problems are fixed (no
    pinned host key, a first-word budget guard, a file ctun reads where an
    agent could write it). "missing": usable, but nobody is logged in.
    "ok": logged in. Whether it is logged in is asked of the local control
    socket only; ``budget=True`` also runs the budget script over the open
    tunnel and reports what is left. No cluster configured: no results.

    The cluster tunnel is an optional dependency. Where it is not installed
    these imports raise, and before this was handled ``run_all`` caught the
    ImportError and reported "clusters: check crashed ... report this as a
    DELFIN bug" -- a machine that simply does not submit to a cluster was
    told it had found a defect, and the three count assertions of
    ``tests/test_delfin_doctor.py`` failed on every such machine. A missing
    optional package is reported as missing, and only where the settings
    actually name a cluster; otherwise there is nothing to say.
    """
    try:
        _clusters, _connection, RemoteError, RemoteRefused = _cluster_modules()
    except ImportError as exc:
        return _clusters_without_the_tunnel(settings, exc)

    results: list[CheckResult] = []
    for name, cluster in _clusters.load(settings=settings,
                                        ctun_config=ctun_config).items():
        label = f"cluster {name}"
        if not cluster.usable:
            results.append(CheckResult(
                label, BROKEN, "; ".join(cluster.problems),
                "fix this in ctun's config (`ctun config`) or in remote.clusters "
                "of ~/.delfin_settings.json"))
            continue
        try:
            conn = _connection.connect(name, settings=settings, ctun_config=ctun_config)
            live = conn.is_live()
        except RemoteRefused:
            results.append(CheckResult(
                label, OK, f"usable ({cluster.target}); the login is not checked from "
                "inside an agent session"))
            continue
        except RemoteError as exc:
            results.append(CheckResult(label, BROKEN, str(exc), ""))
            continue
        if not live:
            results.append(CheckResult(
                label, MISSING, f"usable ({cluster.target}), nobody is logged in",
                f"ctun login -t {name}"))
            continue
        detail = f"logged in ({cluster.target})"
        if budget:
            try:
                decision = conn.budget()
            except RemoteError as exc:
                results.append(CheckResult(
                    label, BROKEN, f"{detail}; the budget probe failed: {exc}",
                    "check the budget script in ctun's config (`ctun config --validate`)"))
                continue
            if decision.limit is None:
                detail += "; no session budget set"
            else:
                detail += f"; budget {decision.used} of {decision.limit} {decision.unit} used"
        results.append(CheckResult(label, OK, detail))
    return results


def run_all(scratch_dir: str | os.PathLike | None = None, *,
            cluster_budget: bool = False, settings: dict | None = None,
            ctun_config: str | os.PathLike | None = None) -> list[CheckResult]:
    """Run every check and return the results in a stable order.

    Never raises: a check that explodes is reported as "broken".
    ``cluster_budget`` also probes each logged-in cluster's budget.

    ``settings`` and ``ctun_config`` are passed to :func:`check_clusters`,
    which otherwise reads the live machine's configuration. A test that
    asserts anything about the result set supplies them: without that seam
    the number of rows, and whether they all pass, depended on whether the
    person running the tests happens to have a cluster configured and
    logged in.
    """
    checks = [
        check_orca,
        check_opi,
        check_xtb,
        check_openmpi,
        lambda: check_scratch_dir(scratch_dir),
        check_slurm,
        check_kit_toolbox_key,
        check_review_route,
        check_command_isolation,
        check_no_exported_key,
        check_docs_index,
    ]
    results: list[CheckResult] = []
    for check in checks:
        try:
            results.append(check())
        except Exception as exc:  # defensive: the doctor must complete
            results.append(CheckResult(
                getattr(check, "__name__", "unknown"), BROKEN,
                f"check crashed: {exc}", "report this as a DELFIN bug",
            ))
    try:
        results += check_clusters(budget=cluster_budget, settings=settings,
                                  ctun_config=ctun_config)
    except Exception as exc:  # defensive: the doctor must complete
        results.append(CheckResult(
            "clusters", BROKEN, f"check crashed: {exc}", "report this as a DELFIN bug"))
    return results


def exit_code(results: list[CheckResult]) -> int:
    """0 when nothing is "broken" (missing prerequisites are OK), else 1."""
    return 1 if any(r.status == BROKEN for r in results) else 0
