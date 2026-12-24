"""User-local DELFIN settings stored outside the git repo."""

from __future__ import annotations

import copy as _copy
import json
import os
from datetime import datetime, timezone
from pathlib import Path

try:
    import psutil  # type: ignore
except ImportError:
    psutil = None  # type: ignore

SETTINGS_FILE_NAME = ".delfin_settings.json"
LEGACY_TRANSFER_CONFIG_NAME = ".delfin_transfer_target.json"


def _detect_default_local_limits():
    cpu_count = os.cpu_count() or 1
    memory_mb = 1_400_000
    if psutil is not None:
        try:
            memory_mb = max(1, int(psutil.virtual_memory().total // (1024 * 1024)))
        except Exception:
            memory_mb = 1_400_000
    return max(1, int(cpu_count)), memory_mb


_DEFAULT_LOCAL_CORES, _DEFAULT_LOCAL_RAM_MB = _detect_default_local_limits()
DEFAULT_SETTINGS = {
    "transfer": {
        "ssh_control_path": "",
    },
    "paths": {},
    "runtime": {
        "backend": "auto",
        "orca_base": "",
        "qm_tools_root": "",
        "csp_tools_root": "",
        "mlp_tools_root": "",
        "tool_binaries": {},
        "local": {
            "orca_base": "",
            "max_cores": _DEFAULT_LOCAL_CORES,
            "max_ram_mb": _DEFAULT_LOCAL_RAM_MB,
            "allow_oversubscribe": False,
            "oversubscribe_factor": 1.0,
            "allow_live_load_bypass": False,
            "live_cpu_target_factor": 0.95,
            "live_min_free_ram_mb": 64_000,
        },
        "slurm": {
            "orca_base": "",
            "submit_templates_dir": "",
            "profile": "",
            # Comma-separated partitions a CPU job may start in; SLURM takes
            # whichever can run it first. Empty: the site profile's list, or
            # the submit template's own partition.
            "partitions": "",
            # The same for jobs that ask for a GPU. Empty: the site profile's
            # list, or every GPU partition scontrol reports.
            "gpu_partitions": "",
        },
    },
    "features": {
        "remote_archive_enabled": False,
    },
    "scheduling": {
        # Fraction of SLURM_MEM_PER_NODE the pool may promise. Default 0.90.
        # Above 0.99 risks OOM-SIGKILL (Linux cgroup is unforgiving), below
        # 0.50 wastes resources. Set lower (0.85) for correlation methods
        # (DLPNO-CC, MP2) where ORCA's real RSS may exceed %maxcore. Set
        # higher (0.95) for pure DFT-OPT setups where a user archive shows
        # real RSS = 80-82 % of promised.
        # Historical context: 5edfb89 (2026-05-05) introduced the cap at
        # 0.85 after JEW-R465 OOM (312 GB / 351 GB SLURM, two parallel
        # OCCUPIER jobs SIGKILL after 48 h). Default raised to 0.90 on
        # 2026-05-12 after a user-archive analysis.
        "slurm_mem_headroom": 0.90,
    },
    "ui": {
        "tabs": {
            "order": [],
            "hidden": [],
        },
        "viewer": {
            "enabled": True,
            "quality": "high",
            "representation": "ball_and_stick",
            "atom_scale": 0.28,
            "bond_radius": 0.11,
            "multiple_bonds": True,
            "depth_fog": True,
            "ambient_occlusion": False,
        },
    },
    "docs": {
        "enabled": False,
        "literature_path": "",
        "index_path": "",
    },
    "agent": {
        "backend": "cli",
        "model": "sonnet",
        "max_tokens": 4096,
        # When mid-conversation compaction triggers (>12 messages on
        # solo/dashboard), should we tear down the CLI subprocess and
        # restart it with the trimmed history? Default True preserves
        # the original behaviour (compaction actually shrinks the API
        # request size). Set False to keep the subprocess + session
        # cache alive and accept that compaction is local-RAM only.
        "compact_resets_cli": True,
        # Soft warning when cumulative session cost crosses this USD
        # mark. The agent shows a banner; nothing is blocked.
        "cost_soft_limit_usd": 5.0,
        # How long the agent's own state under ~/.delfin is kept, in days.
        # Nothing expired before, so a state tree only ever grew: tool
        # traces, turn metrics, sub-agent records, archived transcripts,
        # handoffs, bundles and filed bug reports going back months.
        #
        # Two numbers because the two kinds of file are not comparable.
        # Derived state is telemetry ABOUT work that is already finished.
        # A saved session is work the user can still resume, so deleting
        # one costs them something; it keeps the longer default and its
        # own setting. Either at 0 disables that half of the prune.
        "state_retention_days": 30,
        "session_retention_days": 90,
        # Per-turn tool-round budget for the OpenAI/KIT/Ollama agent loop.
        # The agent runs up to this many tool-call rounds in ONE user turn
        # before stopping with a "send continue" notice. 500 is high enough
        # that real multi-file work finishes in a single turn instead of
        # forcing manual nudges; the per-turn cost circuit-breaker
        # (cost_hard_limit_usd) and the consecutive-failure abort remain
        # the actual safety nets. 0 → uncapped (cost/fail-abort only).
        #
        # None means "unset", which is what lets the per-model profile
        # decide. Shipping a number here instead made "unset" impossible
        # to express, so the profile branch in _resolve_max_tool_rounds
        # was unreachable and every model got 500 rounds -- including the
        # small ones whose profiles ask for 10 or 20 precisely so that a
        # degenerate loop dies early. A user who wants a fixed number
        # still sets one and it still wins.
        "max_tool_rounds": None,
        # Per-run limits for a delegated sub-agent. Wall-clock is the one
        # that actually binds on a slow endpoint (a build task spends ~30 s
        # per tool call there); call count and output size have not been
        # the limit in measured runs. 0 → fall back to the module default.
        # Caps per delegated subagent. Raised 2026-10-08 from 40 calls and
        # 900 s, because the presets became specialists and two of them
        # cannot finish inside the old numbers: `verifier` runs the
        # covering tests and then the same tests on the base as a control,
        # and the full suite takes 2520 s on this installation -- a cap
        # below the thing a preset exists to do makes the preset useless,
        # and the run is billed for a report nobody can use. 40 calls was
        # sized for `explore`, which uses about ten.
        #
        # Caps, not targets: the cost circuit-breaker and the
        # consecutive-failure abort are unchanged, and a delegate that
        # finishes in four calls still costs four.
        "subagents": {
            "max_tool_calls": 120,
            "max_wall_s": 3600,
            "max_output_tokens": 16000,
        },
        # Department switches for the chemistry specialists shipped in
        # delfin/agent/pack/agents. A preset declares one as
        # `enabled_setting: agent.departments.<name>`;
        # subagents._build_preset_registry skips the preset while the key
        # is not truthy, so the type is not in the registry, is never
        # offered to the model, and a call for it hits the unknown-type
        # refusal. The two keys gate five presets:
        #   reactivity -- ts-finder, irc-checker, reactivity-department
        #   structure  -- metal-smiles-builder, xyz-editor
        # Both default True. They were off by absence (a missing key reads
        # as off), which made the five experts unreachable in a default
        # installation although they ship with it; the departments are
        # part of the product, so the default now offers them. Setting
        # either to False still removes its presets from the registry --
        # the switch keeps switching off.
        "departments": {
            "reactivity": True,
            "structure": True,
        },
        # Dashboard ACTION rounds: a round that issues at least one NEW
        # command is progress and only draws on the ceiling; a round that
        # re-issues what already ran this turn is charged against
        # action_repeat_limit, so a loop ends after the first repeat while
        # honest multi-step work runs on. 0 → ceiling disabled.
        #
        # 40, raised from 12. The ceiling is not what stops a degenerate
        # loop -- action_repeat_limit is, and it ends the turn on the first
        # repeated command. The ceiling only ever binds work where every
        # round brings NEW commands, which is honest multi-step work, and
        # 12 of those is few. A field report describes agents stopping
        # short of the task with steps left to take; the number it names is
        # this one, reached while agent.max_tool_rounds was set to 500 and
        # therefore never the limit that bit.
        "max_action_rounds": 40,
        "action_repeat_limit": 2,
        # Auto-verification: don't let the agent finish a turn with broken code.
        # When the model stops after editing .py files, the harness verifies
        # them and — on a problem — forces a bounded fix round (the model can't
        # just claim "done"). Modes:
        #   "smart" (default) — py_compile the edited files AND, if the
        #                       workspace has a detectable pytest setup, run it
        #                       (-x, 60s timeout) and enforce it passes. A
        #                       too-slow suite is probed once then skipped, so
        #                       it isn't re-run every turn.
        #   "syntax"          — py_compile only (fast; for big/slow projects).
        #   "command"         — run agent.auto_verify_command (your own check).
        #   "off"             — disable.
        "auto_verify": "smart",
        "auto_verify_command": "",
        # Who may push to the default branch. "contributor" (default): the
        # agent pushes a branch and hands over the pull-request link; a push
        # to main/master is refused. "maintainer": pushes to the default
        # branch are allowed, one per user request.
        "git_role": "contributor",
        # The role per repository, which wins over git_role in both
        # directions: {"github.com/<owner>/<repo>": "maintainer"}, keyed by
        # the normalised remote URL (a repository without a remote: its
        # absolute top-level path). Set with `/git role maintainer` in the
        # terminal, inside the repository. delfin/agent/git_role.py.
        "git_roles": {},
        # The address the agent's Co-Authored-By trailer carries. GitHub
        # attaches a co-author to an account by its email, so an address
        # nobody owns renders a line with no avatar that counts for
        # nobody; this is the DELFIN agent's own machine account, in its
        # noreply form so no personal address appears in the history.
        # The commits stay the user's: the agent is the co-author.
        "commit_coauthor_email":
            "330454853+delfin-agent@users.noreply.github.com",
        # Directory the "Bug Report" button writes reproducible bug
        # bundles into. Empty = per-user fallback (~/.delfin/agent_bugs).
        # Teams point this at a shared archive (env DELFIN_BUG_ARCHIVE
        # overrides this at runtime). NEVER hard-code a site path here.
        "bug_archive_dir": "",
        # Whether a written bug report is also copied to the shared remote
        # archive (<transfer.remote_path>/AGENT_BUGS), where its maintainers
        # read it. The report holds the session's transcript, so this is a
        # consent of its own, separate from configuring the transfer:
        #   "ask"    (default) -- only after a yes for that report (the
        #            dashboard's Send under the named host, the [y/N] of
        #            /bug and `delfin-agent bug report`); with nobody to ask
        #            (--yes, unattended) the report stays local.
        #   "never"  -- every report stays local.
        #   "always" -- standing opt-in: copied without asking, also in
        #            unattended runs. delfin/agent/bug_report.py.
        "bug_upload": "ask",
        # Complexity-based model routing (provider-agnostic, opt-in).
        # enabled=False → exactly today's behaviour (user's model for all).
        # strong_model/cheap_model override the built-in per-provider tier
        # table in delfin/agent/model_routing.py; use routing.providers.
        # <provider>.{strong_model,cheap_model} for per-provider overrides.
        "routing": {
            "enabled": False,
            "strong_model": "",
            "cheap_model": "",
        },
        # Proactive SLURM job monitoring (headless daemon). OPT-IN: default
        # off because the failure diagnosis costs tokens. The watch loop
        # itself is LLM-free; auto_diagnose=False keeps monitoring entirely
        # free (notification only, no LLM turn).
        # Filesystem isolation for the agent's bash tool (Stufe 5). A bubblewrap
        # namespace makes ONLY the workspace roots (workspace + granted extra
        # dirs) writable — closing the "a subprocess writes outside the sandbox"
        # gap regardless of how the command is obfuscated.
        #   "auto" (default) — isolate the unattended bypassPermissions mode
        #                      (no human approving commands) when bwrap actually
        #                      works here (probed; a broken bwrap falls back to
        #                      plain bash). Interactive modes run plain bash, so
        #                      the user's normal coding workflow (pip into any
        #                      venv, multi-dir projects) is fully preserved — the
        #                      user IS the control there, approving each command.
        #   "bwrap"          — force isolation in EVERY mode (max containment;
        #                      may need explicit dir grants for out-of-workspace
        #                      writes).
        #   "off"            — explicit escape hatch: never isolate (e.g. an HPC
        #                      node whose MPI/module workflow needs raw bash).
        "bash_isolation": "auto",
        # The network of an ISOLATED command (a locked session, an
        # unattended run, a forced isolation) -- modelled on the sandboxes
        # of coding agents: the command reaches the network only through
        # DELFIN's egress proxy, which lets through the allowed domains.
        #   mode "proxy" (default) -- allowed domains only, plus the SLURM
        #                          controller from slurm.conf;
        #        "none"          -- no network;
        #        "open"          -- unrestricted.
        # Cloud metadata addresses are refused in every mode, attended
        # commands included. allowed_domains ADDS to the built-in list
        # (PyPI, conda, GitHub); "*.example.org" covers subdomains.
        # upload_domains: hosts that may receive an upload (a write
        # request, or more than upload_ask_bytes) when nobody can be
        # asked; every other known host gets reads only in that case.
        "sandbox_network": {
            "mode": "proxy",
            "allowed_domains": [],
            "allowed_ports": [80, 443],
            "upload_domains": [],
        },
        # Eval loop (Stufe 4): mine outcome history for recurring failure
        # patterns, scaffold draft benchmark tasks, write a report. The
        # default pass is LLM-free (0 tokens); a live benchmark run stays
        # a deliberate manual command. Opt-in.
        # Auto-memory (Roadmap B1): one cheap LLM turn when a session
        # ends distills durable facts into the memory store (BM25 recall
        # already injects them into future turns). On by default — one
        # small cheap-tier call per session whose saved memories compound;
        # /memorize triggers it manually anytime, enabled: false opts out.
        # Which identity names the per-project memory store. "path" keys
        # on the checkout, so two clones learn separately; "repo" keys on
        # the first commit of the history, so every clone shares one.
        # Narrow by default: too wide puts one project's notes into
        # another's prompt.
        "memory_key": "path",
        # `delfin-agent tui` on a host with neither the window's binary nor
        # Bun installs a pinned Bun (SHA-256 checked) and the window's
        # packages (bun.lock) into ~/.delfin/tools on its first start.
        # false: it prints the manual commands instead
        # (DELFIN_TUI_AUTO_INSTALL=0 does the same for one shell).
        "tui_auto_install": True,
        "auto_memory": {
            "enabled": True,
            "model": "",
            "max_facts": 5,
        },
        # LLM-free daily health pass (outcome mining + telemetry report);
        # on by default, enabled: false opts out.
        "eval_loop": {
            "enabled": True,
            "window": 200,
            "threshold": 3,
        },
        "job_monitor": {
            "enabled": False,
            "interval_s": 600,
            "auto_diagnose": True,
            "webhook_url": "",
            # Which provider/model the diagnosis turn uses. Empty = the
            # agent defaults (agent.backend/model). Lets users pick a cheap
            # model for monitoring regardless of their interactive choice.
            "provider": "",
            "model": "",
            "backend": "",
        },
        "role_models": {
            "dashboard_agent": "auto",
            "session_manager": "auto",
            "critic_agent": "auto",
            "runtime_agent": "auto",
            "reviewer_agent": "auto",
            "builder_agent": "auto",
            "test_agent": "auto",
            "solo_agent": "auto",
        },
    },
}


def utc_now_iso():
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def normalize_ssh_transfer_settings(host, user, remote_path, port):
    """Validate and normalize SSH transfer settings."""
    host = str(host or "").strip()
    if not host or any(ch.isspace() for ch in host) or "@" in host:
        raise ValueError("Provide a valid SSH host or IP address.")

    user = str(user or "").strip()
    if not user or any(ch.isspace() for ch in user) or any(ch in user for ch in "@:"):
        raise ValueError("Provide a valid remote account name.")

    remote_path = str(remote_path or "").strip()
    if not remote_path:
        raise ValueError("Provide a remote destination folder.")
    if "\x00" in remote_path or "\n" in remote_path or "\r" in remote_path:
        raise ValueError("Remote destination contains unsupported control characters.")

    try:
        port = int(port)
    except Exception as exc:
        raise ValueError("SSH port must be a number.") from exc
    if not 1 <= port <= 65535:
        raise ValueError("SSH port must be between 1 and 65535.")

    return host, user, remote_path, port


def normalize_local_directory_setting(path_value, label):
    """Validate and normalize an optional local directory setting."""
    path_value = str(path_value or "").strip()
    if not path_value:
        return ""
    if "\x00" in path_value or "\n" in path_value or "\r" in path_value:
        raise ValueError(f"{label} contains unsupported control characters.")
    return str(Path(path_value).expanduser())


def normalize_choice_setting(value, label, allowed_values, default):
    normalized = str(value or "").strip().lower()
    if not normalized:
        return default
    if normalized not in allowed_values:
        allowed = ", ".join(sorted(allowed_values))
        raise ValueError(f"{label} must be one of: {allowed}.")
    return normalized


def normalize_positive_int_setting(value, label, default, minimum=1):
    if value in ("", None):
        return int(default)
    try:
        normalized = int(value)
    except Exception as exc:
        raise ValueError(f"{label} must be a whole number.") from exc
    if normalized < minimum:
        raise ValueError(f"{label} must be at least {minimum}.")
    return normalized


def normalize_positive_float_setting(value, label, default, minimum=1.0):
    if value in ("", None):
        return float(default)
    try:
        normalized = float(value)
    except Exception as exc:
        raise ValueError(f"{label} must be a number.") from exc
    if normalized < minimum:
        raise ValueError(f"{label} must be at least {minimum}.")
    return float(normalized)


def normalize_bounded_float_setting(value, label, default, *, minimum, maximum):
    """Validate a float setting that must lie within a closed range."""
    if value in ("", None):
        return float(default)
    try:
        normalized = float(value)
    except Exception as exc:
        raise ValueError(f"{label} must be a number.") from exc
    if normalized < minimum or normalized > maximum:
        raise ValueError(f"{label} must be between {minimum} and {maximum}.")
    return float(normalized)


def normalize_fraction_setting(value, label, default, *, minimum=0.0, maximum=1.0):
    """Validate a float setting that must lie within a closed [min, max] range."""
    return normalize_bounded_float_setting(
        value,
        label,
        default,
        minimum=minimum,
        maximum=maximum,
    )


def normalize_bool_setting(value, default=False):
    if value in ("", None):
        return bool(default)
    if isinstance(value, bool):
        return value
    normalized = str(value).strip().lower()
    if normalized in {"1", "true", "yes", "on", "enable", "enabled"}:
        return True
    if normalized in {"0", "false", "no", "off", "disable", "disabled"}:
        return False
    return bool(default)


def normalize_string_list_setting(value, label):
    if value in (None, ""):
        return []
    if not isinstance(value, list):
        raise ValueError(f"{label} must be a JSON array.")
    normalized = []
    seen = set()
    for item in value:
        text = str(item or "").strip()
        if not text or text in seen:
            continue
        seen.add(text)
        normalized.append(text)
    return normalized


#: runtime.mlp keys (read by delfin.mlp_tools.cluster_dispatch.MLPClusterConfig
#: and the guided set-up): str keys and int keys. 0 / "" mean "built-in default".
_MLP_RUNTIME_STR_KEYS = ("gres", "env_activation", "time_limit", "backend", "env_prefix")
_MLP_RUNTIME_INT_KEYS = ("cpus_per_task", "mem_mb")


def normalize_mlp_runtime(value):
    """``runtime.mlp`` as a dict of the known keys; unknown keys dropped.

    Strings are stripped and must be one line (an env_activation line is
    rendered into a job script, one step per ';'); integers are >= 0.
    """
    if value is None:
        value = {}
    if not isinstance(value, dict):
        raise ValueError("Settings key 'runtime.mlp' must be a JSON object.")
    out = {}
    for key in _MLP_RUNTIME_STR_KEYS:
        if key in value:
            text = str(value.get(key) or "").strip()
            if "\n" in text or "\r" in text:
                raise ValueError(f"Settings key 'runtime.mlp.{key}' must be one line.")
            out[key] = text
    for key in _MLP_RUNTIME_INT_KEYS:
        if key in value:
            try:
                number = int(value.get(key) or 0)
            except (TypeError, ValueError):
                raise ValueError(f"Settings key 'runtime.mlp.{key}' must be an integer.")
            if number < 0:
                raise ValueError(f"Settings key 'runtime.mlp.{key}' must be >= 0.")
            out[key] = number
    return out


#: Top-level runtime keys a dashboard payload may not hold: a save keeps them.
_RUNTIME_KEYS_WITHOUT_WIDGET = ("mlp", "orca_choice")


def normalize_orca_choice_setting(value):
    """``runtime.orca_choice``: "default", "highest" or a path, ``~`` expanded.

    A path that is not an ORCA directory is kept: loading the settings must
    not fail on it. ``delfin.orca_choice`` refuses it where a job would run
    it, and says what was found instead.
    """
    text = str(value or "").strip()
    if "\x00" in text or "\n" in text or "\r" in text:
        raise ValueError("ORCA choice contains unsupported control characters.")
    from delfin.orca_choice import normalize_choice

    return normalize_choice(text)


def carry_runtime_sections(previous_runtime, new_runtime):
    """``new_runtime`` plus the sections a widget payload does not hold.

    The dashboard rebuilds ``runtime`` from its widgets; ``runtime.mlp`` has
    no widget there, so without this a dashboard save dropped it.
    """
    merged = dict(new_runtime or {})
    previous = previous_runtime if isinstance(previous_runtime, dict) else {}
    for key in _RUNTIME_KEYS_WITHOUT_WIDGET:
        if key in previous and key not in merged:
            merged[key] = previous[key]
    return merged


def get_settings_path(base_path=None):
    return Path(base_path).expanduser() if base_path else (Path.home() / SETTINGS_FILE_NAME)


#: Names a settings file read UNDER the personal one. Set by the Windows
#: launcher's people mode (remote_bootstrap.sh) to the account's file, so
#: that several people on one account share its defaults (pi_install.sh
#: writes them) while each keeps their own choices.
SETTINGS_DEFAULTS_ENV = "DELFIN_SETTINGS_DEFAULTS"


def get_settings_defaults_path(settings_path=None):
    """The defaults file layered under ``settings_path``, or None.

    Input: the environment variable ``DELFIN_SETTINGS_DEFAULTS`` and the
    personal settings path (``get_settings_path(settings_path)``).
    Output: the defaults file's path, or None when the variable is unset or
    empty, or when it names the personal file itself (resolved through
    links: an account's own session, or a person whose file is still a link
    to the account's). None means no layer: the single-file behaviour.
    """
    raw = str(os.environ.get(SETTINGS_DEFAULTS_ENV, "") or "").strip()
    if not raw:
        return None
    defaults = Path(raw).expanduser()
    personal = get_settings_path(settings_path)
    try:
        if os.path.realpath(defaults) == os.path.realpath(personal):
            return None
    except (OSError, ValueError):
        return None
    return defaults


def settings_layers(settings_path=None):
    """The settings files in precedence order: personal first, then defaults.

    For readers that take one key from the raw files (a value nobody chose
    is not filled in) and report the file it came from.
    """
    layers = [get_settings_path(settings_path)]
    defaults = get_settings_defaults_path(settings_path)
    if defaults is not None:
        layers.append(defaults)
    return layers


def settings_stamp(settings_path=None):
    """A cache key that changes when any settings layer changes."""
    stamp = []
    for path in settings_layers(settings_path):
        try:
            st = path.stat()
            stamp.append((str(path), st.st_mtime_ns, st.st_size))
        except OSError:
            stamp.append((str(path), None, None))
    return tuple(stamp)


def _deep_merge(base, over):
    """``over`` on top of ``base``: dicts merge key by key, every other value
    (lists included) is replaced whole. Neither argument is modified."""
    merged = _copy.deepcopy(base) if isinstance(base, dict) else {}
    for key, value in (over or {}).items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = _deep_merge(merged[key], value)
        else:
            merged[key] = _copy.deepcopy(value)
    return merged


def _settings_diff(value, base):
    """What ``value`` holds that ``base`` does not: the personal file's content.

    Dicts are compared key by key; any other value that differs (a list
    included) is kept whole. A key ``base`` has and ``value`` lacks cannot be
    expressed and is not: the merged view always carries the base's keys.
    """
    out = {}
    for key, item in value.items():
        if key not in base:
            out[key] = _copy.deepcopy(item)
        elif isinstance(item, dict) and isinstance(base[key], dict):
            sub = _settings_diff(item, base[key])
            if sub:
                out[key] = sub
        elif item != base[key]:
            out[key] = _copy.deepcopy(item)
    return out


def _read_defaults_layer(defaults_path):
    """``(raw, base)`` of a defaults file: its JSON object, and what a person
    without overrides gets (DEFAULT_SETTINGS < this file, normalised, with
    the one-time updates applied). A missing, unreadable or invalid file is
    an empty layer: the person's own settings must still load, and the
    account's session reports the broken file when it loads it."""
    raw = {}
    try:
        data = _read_json(defaults_path)
        if isinstance(data, dict):
            _normalized_settings_dict(data)        # validates the shape
            raw = data
    except Exception:
        raw = {}
    base = _merge_missing_defaults(
        _apply_default_updates(_apply_security_updates(
            _normalized_settings_dict(raw))),
        DEFAULT_SETTINGS)
    return raw, base


def load_declared_settings(settings_path=None):
    """The settings as the files declare them, without filling in defaults.

    Input: the personal file and, when layered, the defaults file. Output:
    the defaults file's JSON with the personal file's merged on top
    (``_deep_merge``); {} for a file that is missing. Never writes. A
    personal file that is not valid JSON raises, as ``_read_json`` does.
    """
    path = get_settings_path(settings_path)
    declared = {}
    defaults = get_settings_defaults_path(settings_path)
    if defaults is not None:
        declared, _base = _read_defaults_layer(defaults)
    if path.exists():
        own = _read_json(path)
        if isinstance(own, dict):
            declared = _deep_merge(declared, own)
    return declared


def _read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _write_json_atomic(path, payload):
    target = Path(path)
    tmp_path = target.with_suffix(target.suffix + ".tmp")
    tmp_path.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
    try:
        tmp_path.chmod(0o600)
    except Exception:
        pass
    tmp_path.replace(target)
    try:
        target.chmod(0o600)
    except Exception:
        pass


def _normalized_settings_dict(payload):
    if payload is None:
        payload = {}
    if not isinstance(payload, dict):
        raise ValueError("Settings file must contain a JSON object.")
    normalized = dict(payload)
    transfer = normalized.get("transfer", {})
    if transfer is None:
        transfer = {}
    if not isinstance(transfer, dict):
        raise ValueError("Settings key 'transfer' must be a JSON object.")
    normalized["transfer"] = dict(transfer)
    paths = normalized.get("paths", {})
    if paths is None:
        paths = {}
    if not isinstance(paths, dict):
        raise ValueError("Settings key 'paths' must be a JSON object.")
    normalized_paths = {}
    for key, label in (
        ("calculations_dir", "Calculations path"),
        ("archive_dir", "Archive path"),
        ("office_dir", "Office path"),
        ("fixtures_dir", "Private fixtures store path"),
    ):
        normalized_paths[key] = normalize_local_directory_setting(
            paths.get(key, ""),
            label,
        )
    normalized["paths"] = normalized_paths
    runtime = normalized.get("runtime", {})
    if runtime is None:
        runtime = {}
    if not isinstance(runtime, dict):
        raise ValueError("Settings key 'runtime' must be a JSON object.")
    local_runtime = runtime.get("local", {})
    if local_runtime is None:
        local_runtime = {}
    if not isinstance(local_runtime, dict):
        raise ValueError("Settings key 'runtime.local' must be a JSON object.")
    slurm_runtime = runtime.get("slurm", {})
    if slurm_runtime is None:
        slurm_runtime = {}
    if not isinstance(slurm_runtime, dict):
        raise ValueError("Settings key 'runtime.slurm' must be a JSON object.")
    tool_binaries = runtime.get("tool_binaries", {})
    if tool_binaries is None:
        tool_binaries = {}
    if not isinstance(tool_binaries, dict):
        raise ValueError("Settings key 'runtime.tool_binaries' must be a JSON object.")
    normalized_tool_binaries = {}
    for key, value in tool_binaries.items():
        tool_name = str(key or "").strip().lower()
        if not tool_name:
            continue
        normalized_tool_binaries[tool_name] = normalize_local_directory_setting(
            value,
            f"{tool_name} binary",
        )
    normalized["runtime"] = {
        "backend": normalize_choice_setting(
            runtime.get("backend", DEFAULT_SETTINGS["runtime"]["backend"]),
            "Runtime backend",
            {"auto", "local", "slurm"},
            DEFAULT_SETTINGS["runtime"]["backend"],
        ),
        "orca_base": normalize_local_directory_setting(
            runtime.get("orca_base", ""),
            "Global ORCA path",
        ),
        "qm_tools_root": normalize_local_directory_setting(
            runtime.get("qm_tools_root", ""),
            "qm_tools root",
        ),
        "csp_tools_root": normalize_local_directory_setting(
            runtime.get("csp_tools_root", ""),
            "csp_tools root",
        ),
        "mlp_tools_root": normalize_local_directory_setting(
            runtime.get("mlp_tools_root", ""),
            "mlp_tools root",
        ),
        "tool_binaries": normalized_tool_binaries,
        "local": {
            "orca_base": normalize_local_directory_setting(
                local_runtime.get("orca_base", ""),
                "Local ORCA path",
            ),
            "max_cores": normalize_positive_int_setting(
                local_runtime.get("max_cores", DEFAULT_SETTINGS["runtime"]["local"]["max_cores"]),
                "Local max cores",
                DEFAULT_SETTINGS["runtime"]["local"]["max_cores"],
            ),
            "max_ram_mb": normalize_positive_int_setting(
                local_runtime.get("max_ram_mb", DEFAULT_SETTINGS["runtime"]["local"]["max_ram_mb"]),
                "Local max RAM (MB)",
                DEFAULT_SETTINGS["runtime"]["local"]["max_ram_mb"],
            ),
            "allow_oversubscribe": normalize_bool_setting(
                local_runtime.get(
                    "allow_oversubscribe",
                    DEFAULT_SETTINGS["runtime"]["local"]["allow_oversubscribe"],
                ),
                DEFAULT_SETTINGS["runtime"]["local"]["allow_oversubscribe"],
            ),
            "oversubscribe_factor": normalize_positive_float_setting(
                local_runtime.get(
                    "oversubscribe_factor",
                    DEFAULT_SETTINGS["runtime"]["local"]["oversubscribe_factor"],
                ),
                "Local oversubscribe factor",
                DEFAULT_SETTINGS["runtime"]["local"]["oversubscribe_factor"],
                minimum=1.0,
            ),
            "allow_live_load_bypass": normalize_bool_setting(
                local_runtime.get(
                    "allow_live_load_bypass",
                    DEFAULT_SETTINGS["runtime"]["local"]["allow_live_load_bypass"],
                ),
                DEFAULT_SETTINGS["runtime"]["local"]["allow_live_load_bypass"],
            ),
            "live_cpu_target_factor": normalize_positive_float_setting(
                local_runtime.get(
                    "live_cpu_target_factor",
                    DEFAULT_SETTINGS["runtime"]["local"]["live_cpu_target_factor"],
                ),
                "Local live CPU target factor",
                DEFAULT_SETTINGS["runtime"]["local"]["live_cpu_target_factor"],
                minimum=0.1,
            ),
            "live_min_free_ram_mb": normalize_positive_int_setting(
                local_runtime.get(
                    "live_min_free_ram_mb",
                    DEFAULT_SETTINGS["runtime"]["local"]["live_min_free_ram_mb"],
                ),
                "Local live minimum free RAM (MB)",
                DEFAULT_SETTINGS["runtime"]["local"]["live_min_free_ram_mb"],
                minimum=1,
            ),
        },
        "slurm": {
            "orca_base": normalize_local_directory_setting(
                slurm_runtime.get("orca_base", ""),
                "SLURM ORCA path",
            ),
            "submit_templates_dir": normalize_local_directory_setting(
                slurm_runtime.get("submit_templates_dir", ""),
                "SLURM submit templates path",
            ),
            "profile": str(slurm_runtime.get("profile", "") or "").strip(),
            "partitions": ",".join(
                part.strip()
                for part in str(slurm_runtime.get("partitions", "") or "").split(",")
                if part.strip()
            ),
            "gpu_partitions": ",".join(
                part.strip()
                for part in str(slurm_runtime.get("gpu_partitions", "") or "").split(",")
                if part.strip()
            ),
        },
    }
    if "mlp" in runtime:
        # Only when present: a settings file without it stays byte-identical.
        normalized["runtime"]["mlp"] = normalize_mlp_runtime(runtime.get("mlp"))
    if "orca_choice" in runtime:
        # Only when present, as runtime.mlp: "default", "highest" or a path.
        normalized["runtime"]["orca_choice"] = normalize_orca_choice_setting(
            runtime.get("orca_choice"))
    features = normalized.get("features", {})
    if features is None:
        features = {}
    if not isinstance(features, dict):
        raise ValueError("Settings key 'features' must be a JSON object.")
    normalized_features = dict(features)
    if "remote_archive_enabled" in normalized_features:
        normalized_features["remote_archive_enabled"] = bool(normalized_features["remote_archive_enabled"])
    normalized["features"] = normalized_features
    scheduling = normalized.get("scheduling", {})
    if scheduling is None:
        scheduling = {}
    if not isinstance(scheduling, dict):
        raise ValueError("Settings key 'scheduling' must be a JSON object.")
    scheduling_defaults = DEFAULT_SETTINGS.get("scheduling", {}) or {}
    headroom_default = scheduling_defaults.get("slurm_mem_headroom", 0.90)
    normalized["scheduling"] = {
        "slurm_mem_headroom": normalize_fraction_setting(
            scheduling.get("slurm_mem_headroom", headroom_default),
            "SLURM memory headroom",
            headroom_default,
            minimum=0.50,
            maximum=0.99,
        ),
    }
    docs = normalized.get("docs", {})
    if docs is None:
        docs = {}
    if not isinstance(docs, dict):
        raise ValueError("Settings key 'docs' must be a JSON object.")
    # Read the docs defaults defensively: DEFAULT_SETTINGS may be mocked
    # (tests) or come from an older version that predates the 'docs' section.
    docs_defaults = DEFAULT_SETTINGS.get("docs", {}) or {}
    docs_enabled_default = docs_defaults.get("enabled", False)
    normalized["docs"] = {
        "enabled": normalize_bool_setting(
            docs.get("enabled", docs_enabled_default),
            docs_enabled_default,
        ),
        "literature_path": normalize_local_directory_setting(
            docs.get("literature_path", ""),
            "Literature path",
        ),
        "index_path": normalize_local_directory_setting(
            docs.get("index_path", ""),
            "Doc index path",
        ),
    }
    ui = normalized.get("ui", {})
    if ui is None:
        ui = {}
    if not isinstance(ui, dict):
        raise ValueError("Settings key 'ui' must be a JSON object.")
    tabs = ui.get("tabs", {})
    if tabs is None:
        tabs = {}
    if not isinstance(tabs, dict):
        raise ValueError("Settings key 'ui.tabs' must be a JSON object.")
    default_ui = DEFAULT_SETTINGS.get("ui", {}) or {}
    default_tabs = default_ui.get("tabs", {}) or {}
    normalized_ui = dict(ui)
    normalized_ui["tabs"] = {
        "order": normalize_string_list_setting(
            tabs.get("order", default_tabs.get("order", [])),
            "Tab order",
        ),
        "hidden": normalize_string_list_setting(
            tabs.get("hidden", default_tabs.get("hidden", [])),
            "Hidden tabs",
        ),
    }
    viewer = ui.get("viewer", {})
    if viewer is None:
        viewer = {}
    if not isinstance(viewer, dict):
        raise ValueError("Settings key 'ui.viewer' must be a JSON object.")
    default_viewer = default_ui.get("viewer", {}) or {}
    quality = normalize_choice_setting(
        viewer.get("quality", default_viewer.get("quality", "high")),
        "3D viewer quality",
        {"low", "medium", "high"},
        default_viewer.get("quality", "high"),
    )
    # Before representation was configurable, the quality dropdown also
    # selected line/stick/ball-and-stick. Preserve that visual choice when an
    # existing settings file is migrated to the independent controls.
    legacy_representation = {
        "low": "line",
        "medium": "stick",
        "high": "ball_and_stick",
    }[quality]
    normalized_ui["viewer"] = {
        "enabled": normalize_bool_setting(
            viewer.get("enabled", default_viewer.get("enabled", True)),
            default_viewer.get("enabled", True),
        ),
        "quality": quality,
        "representation": normalize_choice_setting(
            viewer.get("representation", legacy_representation),
            "3D viewer representation",
            {"line", "stick", "ball_and_stick", "sphere"},
            default_viewer.get("representation", "ball_and_stick"),
        ),
        "atom_scale": normalize_bounded_float_setting(
            viewer.get("atom_scale", default_viewer.get("atom_scale", 0.28)),
            "3D viewer atom scale",
            default_viewer.get("atom_scale", 0.28),
            minimum=0.05,
            maximum=1.50,
        ),
        "bond_radius": normalize_bounded_float_setting(
            viewer.get("bond_radius", default_viewer.get("bond_radius", 0.11)),
            "3D viewer bond radius",
            default_viewer.get("bond_radius", 0.11),
            minimum=0.02,
            maximum=0.50,
        ),
        "multiple_bonds": normalize_bool_setting(
            viewer.get(
                "multiple_bonds",
                default_viewer.get("multiple_bonds", True),
            ),
            default_viewer.get("multiple_bonds", True),
        ),
        "depth_fog": normalize_bool_setting(
            viewer.get("depth_fog", default_viewer.get("depth_fog", True)),
            default_viewer.get("depth_fog", True),
        ),
        "ambient_occlusion": normalize_bool_setting(
            viewer.get(
                "ambient_occlusion",
                default_viewer.get("ambient_occlusion", False),
            ),
            default_viewer.get("ambient_occlusion", False),
        ),
    }
    normalized["ui"] = normalized_ui
    return normalized


def _merge_missing_defaults(payload, defaults):
    merged = dict(payload)
    for key, default_value in dict(defaults or {}).items():
        if key not in merged:
            # A DEEP copy. `dict(default_value)` copies one level, so a
            # section two levels down — agent.job_monitor, and every other
            # nested block — was handed out as the very object that lives
            # inside DEFAULT_SETTINGS. Anything that then wrote a setting
            # the ordinary way,
            #     cfg = settings.setdefault("agent", {}).setdefault(…)
            #     cfg["enabled"] = True
            # changed the DEFAULT for the rest of the process. Found on
            # 2026-09-18 through a suite failure nobody had written a test
            # for: one module enabled the job monitor, and a test in
            # another file then read the shipped default as True.
            merged[key] = (_copy.deepcopy(default_value)
                           if isinstance(default_value, dict)
                           else default_value)
            continue
        if isinstance(default_value, dict) and isinstance(merged.get(key), dict):
            merged[key] = _merge_missing_defaults(merged.get(key) or {}, default_value)
    return merged


def _legacy_transfer_path(settings_path):
    return Path(settings_path).with_name(LEGACY_TRANSFER_CONFIG_NAME)


#: One-time security updates applied to an existing settings file. Each runs
#: once per file and is recorded under "security_updates_applied", so a
#: choice the user makes afterwards is kept.
_ISOLATION_ON = "2026-09-shell-isolation-auto"


def _apply_security_updates(settings):
    """Apply the security updates this settings file has not had yet.

    2026-09: the shell isolation (bubblewrap, Landlock, Seatbelt, the socket
    guard and the network proxy) is what confines an unattended or locked
    session. A file that had ``agent.bash_isolation = "off"`` ran those
    sessions with none of it, usually because "off" was set once for an old
    reason. It is switched to "auto" once, with a notice the next front end
    shows; setting "off" again afterwards is respected.
    """
    applied = list(settings.get("security_updates_applied") or [])
    if _ISOLATION_ON in applied:
        return settings
    updated = dict(settings)
    agent = dict(updated.get("agent") or {})
    if str(agent.get("bash_isolation", "auto")).strip().lower() == "off":
        agent["bash_isolation"] = "auto"
        updated["agent"] = agent
        notices = list(updated.get("security_notices") or [])
        notices.append(
            "Security update: agent.bash_isolation was \"off\" and is now "
            "\"auto\". Locked and unattended sessions run isolated again "
            "(filesystem, the user's sessions, network through the proxy). If "
            "a workflow really needs raw bash, set it back to \"off\" in "
            "~/.delfin_settings.json; it will not be changed again.")
        updated["security_notices"] = notices
    updated["security_updates_applied"] = applied + [_ISOLATION_ON]
    return updated


#: One-time DEFAULT updates: a shipped default moved, and a file still
#: carrying the OLD default should follow it. Recorded the same way the
#: security updates are, so each runs once and a later choice is kept.
#:
#: Named apart from the security updates on purpose. Raising a cap is not
#: a security fix, and putting it under that name would make the record
#: say something untrue about why it happened.
_SUBAGENT_CAPS_RAISED = "2026-10-subagent-caps"

#: The values that are FINGERPRINTS of an old shipped default rather than
#: of a decision. 300 and 900 were the wall-clock defaults at different
#: times; 40 was the tool-call default. Anything else in the file is a
#: number somebody chose, and is left alone.
_OLD_SUBAGENT_DEFAULTS = {"max_wall_s": (300, 900), "max_tool_calls": (40,)}


def _apply_default_updates(settings):
    """Move a file that still carries an old shipped default onto the new one.

    2026-10: the subagent presets became specialists, and two of them
    cannot finish inside the old caps -- ``verifier`` runs the covering
    tests and then the same tests on the base as a control. A file holding
    the old default would have kept the new presets useless while the
    shipped default said otherwise, which is the drift this codebase has
    already paid for twice in these same numbers.

    Only the exact old defaults move. A file saying 1800 chose 1800, and
    the point of a setting is that it is respected; a migration that
    overwrote it would be the dashboard lying about what is in force.
    """
    applied = list(settings.get("default_updates_applied") or [])
    if _SUBAGENT_CAPS_RAISED in applied:
        return settings
    updated = dict(settings)
    agent = dict(updated.get("agent") or {})
    subs = dict(agent.get("subagents") or {})
    shipped = ((DEFAULT_SETTINGS.get("agent") or {}).get("subagents") or {})
    moved = []
    for key, fingerprints in _OLD_SUBAGENT_DEFAULTS.items():
        if key not in subs:
            continue                      # absent: the default already wins
        try:
            current = int(subs[key])
        except (TypeError, ValueError):
            continue
        target = int(shipped.get(key, current) or current)
        if current in fingerprints and target > current:
            subs[key] = target
            moved.append(f"{key} {current} -> {target}")
    if moved:
        agent["subagents"] = subs
        updated["agent"] = agent
        notices = list(updated.get("security_notices") or [])
        notices.append(
            "Settings update: the subagent caps in this file were the old "
            "shipped defaults and now follow the new ones ("
            + ", ".join(moved) + "). The specialist presets need the room; "
            "set your own numbers in ~/.delfin_settings.json and they will "
            "not be changed again.")
        updated["security_notices"] = notices
    updated["default_updates_applied"] = applied + [_SUBAGENT_CAPS_RAISED]
    return updated


def take_security_notices(settings_path=None):
    """The security notices not shown yet, removed from the settings file."""
    path = get_settings_path(settings_path)
    if get_settings_defaults_path(path) is not None:
        # Layered: the notices may come from the defaults file. Clearing
        # them is the person's own change, written through save_settings
        # (only the difference reaches the personal file).
        try:
            data = load_settings(path)
        except Exception:
            return []
        notices = [str(n) for n in (data.get("security_notices") or []) if n]
        if notices:
            data["security_notices"] = []
            try:
                save_settings(data, path)
            except Exception:
                pass
        return notices
    try:
        if not path.exists():
            return []
        data = _normalized_settings_dict(_read_json(path))
    except Exception:
        return []
    notices = [str(n) for n in (data.get("security_notices") or []) if n]
    if notices:
        data["security_notices"] = []
        try:
            _write_json_atomic(path, data)
        except Exception:
            pass
    return notices


def _load_layered(path, defaults_path):
    """``load_settings`` with a defaults file under the personal one.

    effective = DEFAULT_SETTINGS < defaults file < personal file, the
    personal file deep-merged on the base (``_read_defaults_layer``) and
    the result normalised. The personal file is rewritten only when its content is not
    already the difference to the defaults (an old full copy, or one a
    one-time update changed); a missing personal file is not created.
    """
    _defaults_raw, base = _read_defaults_layer(defaults_path)
    if not path.exists() and _legacy_transfer_path(path).exists():
        return None                       # the single-file migration below
    own_raw = _read_json(path) if path.exists() else None
    if own_raw is not None and not isinstance(own_raw, dict):
        raise ValueError("Settings file must contain a JSON object.")
    # Merged on the base, not on the defaults file's raw JSON: the base
    # carries the one-time update records, so an update the defaults have
    # had is not applied again over a person's later choice.
    normalized = _normalized_settings_dict(_deep_merge(base, own_raw or {}))
    merged = _merge_missing_defaults(
        _apply_default_updates(_apply_security_updates(normalized)),
        DEFAULT_SETTINGS)
    if own_raw is not None:
        own = _settings_diff(merged, base)
        if own != own_raw:
            _write_json_atomic(path, own)
    return merged


def load_settings(settings_path=None):
    path = get_settings_path(settings_path)
    defaults_path = get_settings_defaults_path(path)
    if defaults_path is not None:
        layered = _load_layered(path, defaults_path)
        if layered is not None:
            return layered
    if path.exists():
        normalized = _normalized_settings_dict(_read_json(path))
        merged = _merge_missing_defaults(
            _apply_default_updates(_apply_security_updates(normalized)),
            DEFAULT_SETTINGS)
        if merged != normalized:
            _write_json_atomic(path, merged)
        return merged

    legacy_path = _legacy_transfer_path(path)
    if legacy_path.exists():
        legacy = _read_json(legacy_path)
        host, user, remote_path, port = normalize_ssh_transfer_settings(
            legacy.get("host", ""),
            legacy.get("user", ""),
            legacy.get("remote_path", ""),
            legacy.get("port", 22),
        )
        migrated = {
            "transfer": {
                "host": host,
                "user": user,
                "remote_path": remote_path,
                "port": port,
                "updated_at": utc_now_iso(),
            }
        }
        saved = save_settings(migrated, path)
        if defaults_path is not None:
            return saved
        return _merge_missing_defaults(migrated, DEFAULT_SETTINGS)

    return _merge_missing_defaults({}, DEFAULT_SETTINGS)


def save_settings(settings, settings_path=None):
    """Write ``settings``; return the effective settings.

    Without a defaults layer (``get_settings_defaults_path`` is None): the
    normalised settings with every default filled in, written whole -- the
    single-file format. With one: ``settings`` is merged on the base,
    DEFAULT_SETTINGS < defaults file (a key the caller left out keeps the
    default, it does not fall back to DEFAULT_SETTINGS), normalised, and only the difference to
    DEFAULT_SETTINGS < defaults file is written, so a default changed later
    reaches everyone who did not set that key. Rejected: writing the whole
    effective dict to the personal file, which freezes every default at the
    moment of the person's first change.
    """
    path = get_settings_path(settings_path)
    defaults_path = get_settings_defaults_path(path)
    if defaults_path is not None:
        _defaults_raw, base = _read_defaults_layer(defaults_path)
        if settings is not None and not isinstance(settings, dict):
            raise ValueError("Settings file must contain a JSON object.")
        normalized = _merge_missing_defaults(
            _normalized_settings_dict(_deep_merge(base, settings or {})),
            base)
        _write_json_atomic(path, _settings_diff(normalized, base))
        return normalized
    normalized = _merge_missing_defaults(_normalized_settings_dict(settings), DEFAULT_SETTINGS)
    _write_json_atomic(path, normalized)
    return normalized


def load_transfer_settings(settings_path=None):
    path = get_settings_path(settings_path)
    settings = load_settings(path)
    payload = settings.get("transfer", {}) or {}
    if not payload:
        return None
    host, user, remote_path, port = normalize_ssh_transfer_settings(
        payload.get("host", ""),
        payload.get("user", ""),
        payload.get("remote_path", ""),
        payload.get("port", 22),
    )
    return {
        "host": host,
        "user": user,
        "remote_path": remote_path,
        "port": port,
        "settings_path": str(path),
    }


def load_runtime_settings(settings_path=None):
    path = get_settings_path(settings_path)
    settings = load_settings(path)
    return settings.get("runtime", {}) or _merge_missing_defaults({}, DEFAULT_SETTINGS["runtime"])


def save_transfer_settings(host, user, remote_path, port, settings_path=None):
    path = get_settings_path(settings_path)
    host, user, remote_path, port = normalize_ssh_transfer_settings(host, user, remote_path, port)
    settings = load_settings(path)
    settings["transfer"] = {
        "host": host,
        "user": user,
        "remote_path": remote_path,
        "port": port,
        "updated_at": utc_now_iso(),
    }
    save_settings(settings, path)
    return {
        "host": host,
        "user": user,
        "remote_path": remote_path,
        "port": port,
        "settings_path": str(path),
    }


def load_remote_archive_enabled(settings_path=None):
    path = get_settings_path(settings_path)
    try:
        settings = load_settings(path)
    except Exception:
        return bool(DEFAULT_SETTINGS.get("features", {}).get("remote_archive_enabled", False))
    features = settings.get("features", {}) or {}
    return bool(features.get("remote_archive_enabled", DEFAULT_SETTINGS["features"]["remote_archive_enabled"]))


def save_remote_archive_enabled(enabled, settings_path=None):
    path = get_settings_path(settings_path)
    settings = load_settings(path)
    features = settings.get("features", {}) or {}
    features["remote_archive_enabled"] = bool(enabled)
    settings["features"] = features
    save_settings(settings, path)
    return bool(features["remote_archive_enabled"])


def load_viewer_settings(settings_path=None):
    """Return the normalized global 3D-viewer settings."""
    default_viewer = DEFAULT_SETTINGS["ui"]["viewer"]
    try:
        settings = load_settings(settings_path)
    except Exception:
        return dict(default_viewer)
    viewer = (settings.get("ui", {}) or {}).get("viewer", {}) or {}
    return {
        "enabled": bool(viewer.get("enabled", default_viewer["enabled"])),
        "quality": str(viewer.get("quality", default_viewer["quality"])),
        "representation": str(
            viewer.get("representation", default_viewer["representation"])
        ),
        "atom_scale": float(viewer.get("atom_scale", default_viewer["atom_scale"])),
        "bond_radius": float(viewer.get("bond_radius", default_viewer["bond_radius"])),
        "multiple_bonds": bool(
            viewer.get("multiple_bonds", default_viewer["multiple_bonds"])
        ),
        "depth_fog": bool(viewer.get("depth_fog", default_viewer["depth_fog"])),
        "ambient_occlusion": bool(
            viewer.get("ambient_occlusion", default_viewer["ambient_occlusion"])
        ),
    }


def save_viewer_settings(
    enabled,
    quality,
    settings_path=None,
    *,
    representation=None,
    atom_scale=None,
    bond_radius=None,
    multiple_bonds=None,
    depth_fog=None,
    ambient_occlusion=None,
):
    """Persist global viewer settings while keeping the legacy call valid."""
    path = get_settings_path(settings_path)
    settings = load_settings(path)
    ui = settings.get("ui", {}) or {}
    viewer = ui.get("viewer", {}) or {}
    viewer["enabled"] = normalize_bool_setting(enabled, True)
    viewer["quality"] = normalize_choice_setting(
        quality, "3D viewer quality", {"low", "medium", "high"}, "high"
    )
    if representation is not None:
        viewer["representation"] = normalize_choice_setting(
            representation,
            "3D viewer representation",
            {"line", "stick", "ball_and_stick", "sphere"},
            DEFAULT_SETTINGS["ui"]["viewer"]["representation"],
        )
    if atom_scale is not None:
        viewer["atom_scale"] = normalize_bounded_float_setting(
            atom_scale,
            "3D viewer atom scale",
            DEFAULT_SETTINGS["ui"]["viewer"]["atom_scale"],
            minimum=0.05,
            maximum=1.50,
        )
    if bond_radius is not None:
        viewer["bond_radius"] = normalize_bounded_float_setting(
            bond_radius,
            "3D viewer bond radius",
            DEFAULT_SETTINGS["ui"]["viewer"]["bond_radius"],
            minimum=0.02,
            maximum=0.50,
        )
    if multiple_bonds is not None:
        viewer["multiple_bonds"] = normalize_bool_setting(multiple_bonds, True)
    if depth_fog is not None:
        viewer["depth_fog"] = normalize_bool_setting(depth_fog, True)
    if ambient_occlusion is not None:
        viewer["ambient_occlusion"] = normalize_bool_setting(
            ambient_occlusion,
            False,
        )
    ui["viewer"] = viewer
    settings["ui"] = ui
    save_settings(settings, path)
    return load_viewer_settings(path)


READ_MARKERS_DIR_NAME = ".delfin_meta"
READ_MARKERS_FILE_NAME = "read_markers.json"


def _read_markers_path(base_path=None):
    if base_path is not None:
        return Path(base_path).expanduser()
    return Path.home() / READ_MARKERS_DIR_NAME / READ_MARKERS_FILE_NAME


def load_read_markers(markers_path=None):
    """Return the per-folder read-marker dict, preserving sentinel keys.

    Ordinary entries are ``{folder_path: completion_ts_iso}``. Sentinel keys
    (e.g. ``__seeded_dirs__``) start and end with ``__`` and may carry list
    values — they are kept intact and ignored by the unread comparison.
    """
    path = _read_markers_path(markers_path)
    if not path.exists():
        return {}
    try:
        payload = _read_json(path)
    except Exception:
        return {}
    if not isinstance(payload, dict):
        return {}
    out = {}
    for k, v in payload.items():
        if not k:
            continue
        key = str(k)
        if key.startswith("__") and key.endswith("__"):
            out[key] = v
        else:
            out[key] = str(v)
    return out


def save_read_markers(markers, markers_path=None):
    path = _read_markers_path(markers_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    _write_json_atomic(path, dict(markers or {}))
    return dict(markers or {})


_LAST_RUNNING_KEY = "__last_running__"
_PENDING_UNREAD_KEY = "__pending_unread__"


def _load_str_set(markers, key):
    raw = markers.get(key)
    if not isinstance(raw, list):
        return set()
    return {str(item) for item in raw if item}


def update_calc_running_transitions(current_running, markers_path=None):
    """Update transition state and return the new set of unread folder paths.

    ``current_running`` is the set of folder-path strings currently observed as
    RUNNING. Any folder that was in the previously-observed running set but is
    no longer running becomes "unread" (regardless of whether it shows a green
    checkmark). The unread set is preserved until ``mark_calc_as_read`` is
    called for each folder.
    """
    current = {str(p) for p in (current_running or []) if p}
    markers = load_read_markers(markers_path)
    last_running = _load_str_set(markers, _LAST_RUNNING_KEY)
    pending = _load_str_set(markers, _PENDING_UNREAD_KEY)

    new_transitions = last_running - current
    pending |= new_transitions

    markers[_LAST_RUNNING_KEY] = sorted(current)
    markers[_PENDING_UNREAD_KEY] = sorted(pending)
    save_read_markers(markers, markers_path)
    return pending


def is_calc_unread(folder_path, markers_path=None):
    """Return True iff ``folder_path`` is in the pending-unread set."""
    folder_key = str(folder_path or "").strip()
    if not folder_key:
        return False
    markers = load_read_markers(markers_path)
    return folder_key in _load_str_set(markers, _PENDING_UNREAD_KEY)


def mark_calc_as_read(folder_path, markers_path=None):
    """Remove ``folder_path`` from the pending-unread set."""
    folder_key = str(folder_path or "").strip()
    if not folder_key:
        return
    markers = load_read_markers(markers_path)
    pending = _load_str_set(markers, _PENDING_UNREAD_KEY)
    if folder_key in pending:
        pending.discard(folder_key)
        markers[_PENDING_UNREAD_KEY] = sorted(pending)
        save_read_markers(markers, markers_path)


# --- ORCA Builder config templates ------------------------------------------
# Named, reusable ORCA Builder configurations (level of theory, keys, extra
# input, resources) so a user can save a setup once and re-apply it to new
# coordinates. Stored as a single JSON registry keyed by template name.
ORCA_TEMPLATES_FILE_NAME = ".delfin_orca_templates.json"
ORCA_TEMPLATES_KIND = "delfin_orca_builder_templates"


def get_orca_templates_path(base_path=None):
    """Return the path to the ORCA Builder templates registry file."""
    if base_path:
        return Path(base_path).expanduser()
    return Path.home() / ORCA_TEMPLATES_FILE_NAME


def load_orca_templates(path=None):
    """Return ``{name: payload_dict}``.

    A missing or unreadable/malformed file yields ``{}`` (never raises), so the
    dashboard can always build its template dropdown.
    """
    p = get_orca_templates_path(path)
    if not p.exists():
        return {}
    try:
        data = _read_json(p)
    except Exception:
        return {}
    templates = data.get("templates") if isinstance(data, dict) else None
    if not isinstance(templates, dict):
        return {}
    return {str(k): v for k, v in templates.items() if isinstance(v, dict)}


def save_orca_template(name, payload, path=None):
    """Add/overwrite the template ``name`` with ``payload`` and persist atomically."""
    name = str(name or "").strip()
    if not name:
        raise ValueError("Template name must not be empty.")
    templates = load_orca_templates(path)
    templates[name] = dict(payload)
    _write_json_atomic(
        get_orca_templates_path(path),
        {"kind": ORCA_TEMPLATES_KIND, "version": 1, "templates": templates},
    )


def delete_orca_template(name, path=None):
    """Remove the template ``name`` if present and persist atomically."""
    name = str(name or "").strip()
    templates = load_orca_templates(path)
    if name in templates:
        del templates[name]
        _write_json_atomic(
            get_orca_templates_path(path),
            {"kind": ORCA_TEMPLATES_KIND, "version": 1, "templates": templates},
        )
