"""Secret scrubbing for what the agent runs and what its tools return.

Two jobs, both on the path between the agent and the model:

- :func:`scrubbed_child_env` builds the environment every process an agent
  session starts runs on (shell tool, background job, test run, MCP server,
  hook, external agent CLI): without the variables that carry credentials,
  plus what such a process needs to work (the session scratch dir, the
  agent-session marker, DELFIN's own interpreter and QM tools on PATH, a
  thread cap).
- :func:`_redact_tool_result` redacts credentials in a tool result before
  it enters the context, the transcript and the tool trace.

Moved out of ``api_client`` on 2026-12-06 (agent-core decomposition, step 1,
docs/ARCHITECTURE_CORE.md section 3) without a change in behaviour. This
module imports nothing from ``api_client`` -- ``api_client`` imports from
here and re-exports the names its callers use -- so the move adds no
import-time cycle. The session scratch dir is cage state and stays in
``api_client`` with the cage builders that bind it; it is handed in as a
callable (``api_client._scrubbed_bash_env``) instead of imported.
"""
from __future__ import annotations

import os
import sys
from collections.abc import Callable

_SECRET_ENV_MARKERS = ("_API_KEY", "_TOKEN", "_SECRET", "_PASSWORD",
                       "_CREDENTIALS", "_PRIVATE_KEY")
_SECRET_ENV_NAMES = frozenset({
    "OPENAI_API_KEY", "ANTHROPIC_API_KEY", "KIT_TOOLBOX_API_KEY",
    "AWS_SECRET_ACCESS_KEY", "AWS_SESSION_TOKEN", "GH_TOKEN", "GITHUB_TOKEN",
    "HF_TOKEN", "NETRC", "PGPASSWORD",
})


def scrubbed_child_env(scratch_dir: Callable[[], str]) -> dict:
    """The process environment, without the keys the agent runs on.

    ``env`` and ``printenv`` are on the auto-allow list -- reaching for
    them is an ordinary debugging reflex, not an attack -- and a tool
    result goes straight into the transcript and then into the next
    request to the provider. The output guard only ever ran on the final
    answer, so a dump of the environment was never redacted anywhere.

    Removing the variables is better than redacting the output: there is
    then nothing to leak, whatever shape the command takes. Nothing the
    agent legitimately runs needs the model provider's own key.

    ``scratch_dir`` returns the session scratch dir; when it raises, no
    TMPDIR/TMP/TEMP/DELFIN_SESSION_SCRATCH is exported at all.
    """
    env = {k: v for k, v in os.environ.items()
           if k not in _SECRET_ENV_NAMES
           and not any(m in k.upper() for m in _SECRET_ENV_MARKERS)}
    # The session scratch dir: where the commands of THIS session keep
    # files they need across commands and the file tools must find. It
    # replaces TMPDIR/TMP/TEMP so nothing points at the fresh per-cage
    # /tmp; paths are absolute so a child that chdirs stays correct.
    try:
        _scratch = scratch_dir()
        for _t in ("TMPDIR", "TMP", "TEMP"):
            env[_t] = _scratch
        # Named export for code inside the cage that must find the
        # session scratch without guessing it from TMPDIR (a cage layer
        # may remap TMPDIR): DELFIN's ORCA scratch choice keys on this
        # together with DELFIN_AGENT_SESSION (orca._ensure_orca_scratch_dir).
        env["DELFIN_SESSION_SCRATCH"] = _scratch
    except Exception:
        pass
    # Every process an agent session starts says so: `delfin-agent
    # approvals approve` and the answer functions refuse under it
    # (approval_guard), and a nested DELFIN ignores DELFIN_CLASSIFIER=off
    # (_classifier_settings; action_classifier.AGENT_SESSION_ENV is the
    # same name). This is the one env every agent child is built from --
    # shell tool, background job, test run, external agent CLI.
    from .approval_guard import ENV_MARKER as _agent_marker
    env[_agent_marker] = str(os.getpid())
    # Nobody answers a prompt here: no terminal, and the editor's askpass
    # socket is refused inside the cage. git that asks anyway waits: the
    # editor's askpass makes a temp file, fails on a read-only TMPDIR, and
    # runs `cat` on the empty name -- reading the remote helper's open
    # stdin forever (9 push timeouts, 37 min, bug archive 2026-09-16..
    # 10-14). Fail instead; nothing here adds a credential.
    env["GIT_TERMINAL_PROMPT"] = "0"
    # Where a child's shell is, as the gates read it: no inherited $PWD (a
    # link spelling of another directory; bash then takes the real cwd),
    # no $OLDPWD for `cd -`, no CDPATH to redirect a relative cd.
    for _name in ("PWD", "OLDPWD", "CDPATH"):
        env.pop(_name, None)
    env["GCM_INTERACTIVE"] = "never"
    # The interpreter DELFIN itself runs on, reachable as `python`. A
    # script is the agent's way round a job no tool covers, and it needs
    # the packages DELFIN ships (openpyxl, pandas, numpy, rdkit). Measured
    # on a Raspberry Pi install: the service runs from its venv, the shell
    # saw only /usr/bin/python3 without openpyxl, and an agent that had
    # written a correct split script asked for a pip install instead of
    # running it. Added only when absent, so a PATH a person set (an
    # activated conda env on a cluster) keeps its order.
    try:
        _py_bin = os.path.dirname(sys.executable or "")
        _parts = env.get("PATH", "").split(os.pathsep) if env.get("PATH") else []
        if (_py_bin and os.path.isdir(_py_bin)
                and os.path.normcase(_py_bin) not in
                {os.path.normcase(x) for x in _parts}):
            env["PATH"] = os.pathsep.join([_py_bin] + _parts)
    except Exception:
        pass
    # DELFIN's own QM tools (xtb, crest, ...; qm_runtime, the same folders
    # DELFIN's calculation code resolves them from), reachable by name.
    # Measured on the Pi's shared installation, 2026-12-01: DELFIN's
    # workflows found xtb, the agent's shell answered "xtb: command not
    # found". Appended, and only folders that exist and are not on PATH
    # yet: a person's own xtb (a module, a conda env) keeps precedence.
    try:
        from ..qm_runtime import iter_qm_tools_bin_dirs as _qm_bins
        _parts = env.get("PATH", "").split(os.pathsep) if env.get("PATH") else []
        _have = {os.path.normcase(x) for x in _parts}
        _add = [str(d) for d in _qm_bins()
                if os.path.isdir(d) and os.path.normcase(str(d)) not in _have]
        if _add:
            env["PATH"] = os.pathsep.join(_parts + _add)
    except Exception:
        pass
    # A thread cap unless the user's environment sets one: an OpenMP
    # program started without it takes every core the host has (measured:
    # a GFN2-xTB scan of butane at 29 264 % CPU on a 384-core host), which
    # on a cluster login node are everyone's cores. Inside a Slurm
    # allocation the cap is the allocation, elsewhere the local limit
    # calc_policy admits unasked (2 on a login node, half the available
    # CPUs and at most four on a workstation): calc_policy.default_threads
    # is the one source, so the gate judges the number this shell sets. A
    # job submitted from here inherits it unless its script sets its own.
    # If that check cannot be consulted, one thread: never more than any
    # host's unasked limit (no second copy of the rule here).
    try:
        from . import calc_policy as _cp
        _cap = str(_cp.default_threads(_cp.host_kind(env), env))
    except Exception:
        _cap = "1"
    for _name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS",
                  "OPENBLAS_NUM_THREADS"):
        env.setdefault(_name, _cap)
    _editor = any(k.startswith("VSCODE_GIT_") for k in env)
    for k in [k for k in env if k.startswith("VSCODE_GIT_")]:
        env.pop(k, None)
    for k in ("GIT_ASKPASS", "SSH_ASKPASS"):
        if k in env and (_editor or "vscode" in env[k].lower()):
            env.pop(k, None)
    return env


def _redact_tool_result(text: str) -> str:
    """Redact credentials in a tool result before it enters the context.

    The output guard ran on the final ANSWER only, so anything a tool
    printed went into the transcript and then into every later request
    verbatim -- and the transcript is what a bug report bundles. Reading a
    file, echoing a variable or a stack trace that quotes a URL with a
    token in it all end up here.

    Best-effort and non-fatal by design: a guard that can break a tool
    result would cost more than it saves.
    """
    if not text:
        return text
    try:
        # scrub_secrets also replaces the exact values DELFIN holds, which
        # have no shape the pattern checks know (a KIT key). The size cap
        # guards only the super-linear pattern scan; above it the exact
        # values are still removed (a few bounded str.replace calls), so a
        # large result -- a read of a big log, a long stack trace -- can no
        # longer carry a stored credential into the transcript and the
        # tool trace on disk unredacted. Measured: the exact pass is
        # ~7 ms on 8 MB, the regex ~0.5 s, which is why only the latter
        # is capped.
        from .output_guard import scrub_secrets
        return scrub_secrets(text, exact_only=len(text) > 400_000)
    except Exception:
        return text
