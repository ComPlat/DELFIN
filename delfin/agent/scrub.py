"""Secret scrubbing for what the agent runs and what its tools return.

Two jobs, both on the path between the agent and the model:

- :func:`scrubbed_child_env` builds the environment every process an agent
  session starts runs on (shell tool, background job, test run, MCP server,
  hook, external agent CLI): only the variables on its allow-list, never
  one spelt like a credential, plus what such a process needs to work
  (the session scratch dir, the agent-session marker, DELFIN's own
  interpreter and QM tools on PATH, a thread cap).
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

import functools
import os
import re
import sys
from collections.abc import Callable

_SECRET_ENV_MARKERS = ("_API_KEY", "_TOKEN", "_SECRET", "_PASSWORD",
                       "_CREDENTIALS", "_PRIVATE_KEY")
_SECRET_ENV_NAMES = frozenset({
    "OPENAI_API_KEY", "ANTHROPIC_API_KEY", "KIT_TOOLBOX_API_KEY",
    "AWS_SECRET_ACCESS_KEY", "AWS_SESSION_TOKEN", "GH_TOKEN", "GITHUB_TOKEN",
    "HF_TOKEN", "NETRC", "PGPASSWORD", "SLURM_JWT",
})
#: Name endings that carry a credential however the rest is spelt: a
#: personal access token (``FOO_PAT``), a key, a password, an auth string.
#: Checked on top of the allow-list, so a family the list admits
#: (``DELFIN_*``, ``SLURM_*``) still loses ``DELFIN_LAB_KEY``.
_SECRET_ENV_ENDINGS = ("TOKEN", "SECRET", "_KEY", "_PAT", "_PASS",
                       "_PASSWD", "PASSWORD", "_PWD", "_AUTH", "COOKIE",
                       "CREDENTIALS", "_PW", "_CREDS")
#: Words that carry a credential wherever they stand in a name, beyond
#: ``_SECRET_ENV_MARKERS`` (which other modules read as they are).
_SECRET_ENV_WORDS = ("JWT", "APIKEY", "ACCESSKEY", "PASSPHRASE", "BEARER",
                     "AUTHORIZATION", "PASSWORT", "_KEY_", "_AUTH_")

#: The child environment is an ALLOW-list: a variable reaches a process
#: the agent starts only when its name is below (exact, or one of the
#: prefixes), or when the person names it in ``DELFIN_CHILD_ENV_PASS``
#: (comma-separated names; ``NAME*`` for a prefix) or an MCP server's or
#: hook's ``env`` entry names it. Everything else is dropped. A deny-list
#: of secret spellings let ``SVC_PAT`` or ``LAB_DB_KEY`` through; an
#: unknown name is now dropped whatever it is called.
#: Measured 2026-12-12: the names below are the ones DELFIN's code, its
#: tests, ORCA/OPI, xtb/crest, the batch systems, MPI, module systems and
#: conda/micromamba read (every ``os.environ`` read in delfin/ and tests/,
#: plus the families the QM programs and schedulers document).
_CHILD_ENV_NAMES = frozenset({
    # the process and the person
    "PATH", "HOME", "USER", "LOGNAME", "USERNAME", "SHELL", "PWD", "OLDPWD",
    "SHLVL", "HOSTNAME", "HOST", "HOSTTYPE", "OSTYPE", "MACHTYPE", "UID",
    "MAIL", "TZ", "LANG", "LANGUAGE", "EMAIL",
    # the standard locale categories (not LC_*: ssh forwards LC_* names
    # by default, and any name can be smuggled under that prefix)
    "LC_ALL", "LC_CTYPE", "LC_NUMERIC", "LC_TIME", "LC_COLLATE",
    "LC_MONETARY", "LC_MESSAGES", "LC_PAPER", "LC_NAME", "LC_ADDRESS",
    "LC_TELEPHONE", "LC_MEASUREMENT", "LC_IDENTIFICATION", "LC_TERMINAL",
    "LC_TERMINAL_VERSION",
    # desktop session, signing and Kerberos (paths and sockets, the cage
    # holds the sockets away from a caged command)
    "DBUS_SESSION_BUS_ADDRESS", "GNUPGHOME", "GPG_TTY", "KRB5CCNAME",
    "XML_CATALOG_FILES", "GSETTINGS_SCHEMA_DIR",
    # the terminal
    "TERM", "TERMINFO", "TERM_PROGRAM", "COLORTERM", "COLUMNS", "LINES",
    "TERM_PROGRAM_VERSION", "TMUX_PANE", "LS_COLORS", "LSCOLORS",
    "SSH_CONNECTION", "SSH_CLIENT",
    "NO_COLOR", "FORCE_COLOR", "CLICOLOR", "PAGER", "LESS", "EDITOR",
    "VISUAL", "DISPLAY", "WAYLAND_DISPLAY", "TMUX", "TMUX_TMPDIR",
    # scratch and libraries
    "TMPDIR", "TMP", "TEMP", "LD_LIBRARY_PATH", "LIBRARY_PATH", "CPATH",
    "C_INCLUDE_PATH", "CPLUS_INCLUDE_PATH", "PKG_CONFIG_PATH", "MANPATH",
    "INFOPATH", "DYLD_LIBRARY_PATH", "DYLD_FALLBACK_LIBRARY_PATH",
    # compilers and build tools
    "CC", "CXX", "FC", "F77", "F90", "CFLAGS", "CXXFLAGS", "FFLAGS",
    "FCFLAGS", "CPPFLAGS", "LDFLAGS", "MAKEFLAGS", "JAVA_HOME", "GOPATH",
    "CARGO_HOME", "RUSTUP_HOME", "BUN_INSTALL",
    "PLAYWRIGHT_BROWSERS_PATH", "UV_CACHE_DIR", "VIRTUAL_ENV",
    "PIP_CONFIG_FILE", "PIP_CONSTRAINT", "PIP_INDEX_URL",
    "PIP_EXTRA_INDEX_URL", "PIP_TRUSTED_HOST", "PIP_FIND_LINKS",
    "PIP_CACHE_DIR", "PIP_NO_CACHE_DIR", "PIP_NO_INPUT",
    "PIP_DISABLE_PIP_VERSION_CHECK", "PIP_REQUIRE_VIRTUALENV",
    "PIP_PREFER_BINARY", "NPM_CONFIG_PREFIX", "NPM_CONFIG_CACHE",
    "NPM_CONFIG_REGISTRY", "NPM_CONFIG_USERCONFIG",
    "NPM_CONFIG_GLOBALCONFIG", "NPM_CONFIG_UPDATE_NOTIFIER",
    "NPM_CONFIG_FUND", "NPM_CONFIG_AUDIT",
    "CONDA_PREFIX", "CONDA_DEFAULT_ENV", "CONDA_EXE", "CONDA_PYTHON_EXE",
    "CONDA_SHLVL", "CONDA_PKGS_DIRS", "CONDA_ENVS_PATH", "CONDA_ROOT",
    "CONDA_PROMPT_MODIFIER", "CONDA_ALWAYS_YES", "CONDARC",
    "MPLBACKEND", "MPLCONFIGDIR", "TEXMFVAR", "TEXINPUTS", "PERL5LIB",
    "R_LIBS", "R_LIBS_USER", "HF_HOME", "TORCH_HOME",
    "TOKENIZERS_PARALLELISM", "TORCHANI_NO_WARN_EXTENSIONS",
    "EASYOCR_MODULE_PATH", "DO_NOT_TRACK", "CI", "SKIP_SLOW_TESTS",
    # certificates and proxies (the cage sets its own proxy over these)
    "SSL_CERT_FILE", "SSL_CERT_DIR", "REQUESTS_CA_BUNDLE",
    "CURL_CA_BUNDLE", "NODE_EXTRA_CA_CERTS", "HTTP_PROXY", "HTTPS_PROXY",
    "NO_PROXY", "ALL_PROXY",
    # git and gh without their tokens; the SSH agent socket the cage
    # already holds away from a caged command
    "SSH_AUTH_SOCK", "GH_HOST", "GH_REPO", "GH_CONFIG_DIR",
    "GH_PROMPT_DISABLED", "GCM_INTERACTIVE",
    # QM programs and chemistry data
    "XTBPATH", "XTBHOME", "XTB4STDAHOME", "STD2HOME", "TURBODIR",
    "BABEL_DATADIR", "BABEL_LIBDIR", "CSDHOME", "CSD_HOME",
    "CSD_LICENCE_FILE", "LM_LICENSE_FILE", "RSH_COMMAND", "PARNODES",
    "OLLAMA_HOST", "OLLAMA_BASE_URL", "BROWSER", "AMBERHOME", "CCDC_ROOT",
    "MPICC", "MPICXX", "MPIFC", "MPIF77", "MPIF90", "MPIEXEC", "MPIRUN",
    # DELFIN's own tuning names without a DELFIN_ prefix (weddell, build,
    # installer, cluster bench)
    "BUILD_MULTIPLICITY", "CHARGE_BALANCE_TOL", "BVS_DEV_MAX",
    "UFF_E_MAX_KCAL_PER_ATOM", "VDW_OVERLAP_MAX_A3_ATOM",
    "POLYA_THEORY_PERM_CAP", "TORSION_TABLES_DEV_BINNING",
    "FRAGMENT_INDEX_MODE", "OWN_TREE_PURE_WINDOW", "BENCH_KEEP_WORK",
    "FORCE_CONDA_UPDATE", "FORCE_REDOWNLOAD", "FORCE_REINSTALL",
    # module systems
    "LOADEDMODULES", "_LMFILES_", "MODULEPATH", "MODULESHOME",
    # Windows and macOS basics
    "SYSTEMROOT", "SYSTEMDRIVE", "WINDIR", "COMSPEC", "PATHEXT",
    "APPDATA", "LOCALAPPDATA", "USERPROFILE", "PROGRAMDATA",
    "PROGRAMFILES", "PROGRAMFILES(X86)", "COMMONPROGRAMFILES",
    "NUMBER_OF_PROCESSORS", "PROCESSOR_ARCHITECTURE",
    "__CF_USER_TEXT_ENCODING",
})
_CHILD_ENV_PREFIXES = (
    "XDG_", "DELFIN_", "_DELFIN_", "PYTHON", "PYTEST_", "HYPOTHESIS_",
    "CONDA_PREFIX_", "_CE_", "MAMBA_", "MICROMAMBA_",
    "OMP_", "MKL_", "OPENBLAS_", "GOTO_", "KMP_", "NUMEXPR_", "BLIS_",
    "VECLIB_", "CUDA_", "NVIDIA_", "ROCM_", "HIP_",
    "ORCA", "OPI_", "XTB", "CREST_", "CENSO_", "GUPPY_", "WEDDELL", "EYE_",
    "EBROOT", "EBVERSION", "GAUSS_", "COD_FRAGMENT_", "CRYSTAL_FRAGMENT_",
    "CONF_", "INSTALL_",
    "SLURM_", "SBATCH_", "SRUN_", "SALLOC_", "PBS_", "LSB_", "LSF_", "SGE_",
    "OMPI_", "OPAL_", "PMIX_", "PMI_", "I_MPI_", "MPI_", "UCX_", "FI_",
    "HYDRA_", "MV2_", "PRTE_", "HWLOC_", "GOMP_",
    "LMOD", "MODULE", "_MODULETABLE", "__LMOD", "__MODULES", "BASH_FUNC_",
    "GIT_", "JUPYTER_", "JPY_", "NODE_", "NVM_", "COREPACK_",
)
#: Inside an admitted family, still dropped: git's command-line config
#: (``GIT_CONFIG_PARAMETERS``, ``GIT_CONFIG_KEY_n``/``VALUE_n``/``COUNT``)
#: can carry ``http.extraheader=Authorization: ...``. Dropped together,
#: since git refuses a COUNT whose pairs are missing.
_CHILD_ENV_DENIED = frozenset({"GIT_CONFIG_PARAMETERS", "GIT_CONFIG_COUNT"})
_CHILD_ENV_DENIED_PREFIXES = ("GIT_CONFIG_KEY_", "GIT_CONFIG_VALUE_")
#: URL-valued names passed with the ``user:password@`` part removed.
_URL_ENV_NAMES = frozenset({"HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY",
                            "PIP_INDEX_URL", "PIP_EXTRA_INDEX_URL",
                            "NPM_CONFIG_REGISTRY"})
#: Where a URL authority, or a bare ``user:password@host`` token, ends: a
#: path, query or fragment, whitespace, a quote, ``< >`` or a backslash
#: (JSON's ``\/``). A comma or semicolon does not end it: both are legal in
#: a password, and a host list (``http://u:p@h1,h2``) keeps its hosts.
_AUTHORITY_END = "\\s/?#\"'`<>\\\\"
#: The authority of every URL: after ``://`` or its JSON spelling ``:\/\/``.
#: The authority stops before the next ``://``, so in
#: ``http://a:b@h1,http://c:d@h2`` both URLs are seen. Every match starts at
#: ``://`` and stops before the next one, so two matches never share a
#: character and each character is read once: one pass, linear.
_USERINFO_RE = re.compile(r":(//|\\/\\/)((?:[^:" + _AUTHORITY_END
                          + r"]|:(?!//|\\/\\/))*)")
#: A scheme-less token, as an env value spells a proxy
#: (``HTTPS_PROXY=u:p@proxy:3128``): at the start of the text or after
#: whitespace or a quote (characters a token cannot hold, so tokens never
#: overlap), with an optional ``NAME=`` in front.
_BARE_TOKEN_RE = re.compile(
    r"(?:^|(?<=[\s\"'`]))([A-Za-z_][A-Za-z0-9_]*=)?([^" + _AUTHORITY_END
    + r"]*@[^" + _AUTHORITY_END + r"]*)")
#: What a bare token must hold after its ``@``: a host (a name or a
#: bracketed IPv6 address), a numeric port at most, then the end, a list
#: separator or a closing bracket. A container image digest
#: (``image:1.2-slim@sha256:<hex>``) is no host and stays.
_BARE_HOST_RE = re.compile(r"(?:\[[^\]]*\]|[\w%.-]+)(?::\d*)?(?:[,;)\]]|\Z)")
_LIST_SEP_RE = re.compile(r"([,;])")


def _strip_authority(seg: str, *, bare: bool, url_value: bool) -> str:
    """``seg`` (one authority, or a list of them) without its userinfo.

    The userinfo of an item runs to the LAST ``@`` in it -- the ``@`` urllib
    and curl split on, so a password holding a raw ``@`` goes whole. A
    ``,`` or ``;`` starts a new item only where the text on both sides holds
    an ``@``: ``u:p@h1;c:d@h2`` is two authorities, ``u:p;w@h`` one with a
    ``;`` in its password, ``u:p@h1,h2`` one with a host list.

    ``bare`` (no scheme in front): an item is stripped only when its
    userinfo holds a ``:`` (a password), so an address (``a@b.c``), scp's
    ``git@host:path`` and ``mailto:a@b.c`` stay, and only when a host
    follows (:data:`_BARE_HOST_RE`), not an image digest.

    ``url_value`` (the text is a URL-valued variable, nothing else): the
    whole ``seg`` is one item and every userinfo goes, with or without a
    password -- a ``TOKEN@proxy:3128`` is a credential there, and a raw
    ``@`` and ``;`` in one password leave no fragment."""
    if "@" not in seg:
        return seg
    if url_value:
        return seg[seg.rfind("@") + 1:]
    parts = _LIST_SEP_RE.split(seg)          # item, sep, item, sep, ...
    # Pieces are collected and joined once per item: appending to a
    # growing string would make a long list quadratic.
    groups: list[list[str]] = [[parts[0]]]
    has_at = "@" in parts[0]
    seps: list[str] = []
    for i in range(1, len(parts), 2):
        nxt = parts[i + 1]
        if has_at and "@" in nxt:
            seps.append(parts[i])
            groups.append([nxt])
        else:
            groups[-1] += [parts[i], nxt]
            has_at = has_at or "@" in nxt
    out = []
    for k, pieces in enumerate(groups):
        if k:
            out.append(seps[k - 1])
        item = "".join(pieces)
        at = item.rfind("@")
        if at < 0:
            out.append(item)
            continue
        user, host = item[:at], item[at + 1:]
        if bare:
            name = user.split(":", 1)[0]
            if (":" not in user or not name or "@" in name
                    or name.lower() == "mailto"
                    or not _BARE_HOST_RE.match(host)):
                out.append(item)
                continue
        out.append(host)
    return "".join(out)


def without_userinfo(value: str, *, url_value: bool = False) -> str:
    """``value`` with the userinfo (``user:password@``) of every URL in it
    removed, and nothing else changed:
    ``http://u:p@proxy:3128`` -> ``http://proxy:3128``,
    ``http://a:b@h1,http://c:d@h2`` -> ``http://h1,http://h2``.

    Every scheme (``ssh``, ``ftp``, ``postgres``, ``git+ssh``) and a user
    name without a password (``https://TOKEN@host``) are covered. A
    scheme-less ``user:password@host`` token is stripped too; one without a
    password (``a@b.c``, ``git@host:path``) is no credential and stays byte
    for byte. Linear in the length of ``value``.

    ``url_value``: ``value`` is the value of a URL-valued variable
    (:data:`_URL_ENV_NAMES`), so every ``@`` in an authority or a bare
    token ends a userinfo: ``TOKEN@proxy:3128`` -> ``proxy:3128``."""
    text = _USERINFO_RE.sub(
        lambda m: ":" + m.group(1) + _strip_authority(m.group(2), bare=False,
                                                url_value=url_value),
        str(value))
    return _BARE_TOKEN_RE.sub(
        lambda m: (m.group(1) or "") + _strip_authority(m.group(2), bare=True,
                                                       url_value=url_value),
        text)


@functools.lru_cache(maxsize=1)
def _qm_resolver_names() -> frozenset:
    """The names DELFIN's QM-program resolver reads (qm_runtime): ORCA,
    xtb, crest, Gaussian, Turbomole, DFTB+ and their EasyBuild roots."""
    try:
        from ..qm_runtime import _RESOLVER_ENV_VARS
    except Exception:  # best-effort: without it the fixed list still holds
        return frozenset()
    return frozenset(n.upper() for n in _RESOLVER_ENV_VARS)

#: Allowed names whose spelling only looks like a credential: a cache key
#: name (submit_delfin.sh), the pass list itself (a nested DELFIN hands
#: the same names on), git's client-key PATH, and the SSH agent socket
#: (passed before the allow-list; every cage holds sockets away).
_NOT_SECRET_ENV_NAMES = frozenset({"DELFIN_RUNTIME_KEY",
                                   "DELFIN_CHILD_ENV_PASS", "GIT_SSL_KEY",
                                   "SSH_AUTH_SOCK"})


def _pass_names() -> tuple[frozenset, tuple]:
    """The names and prefixes ``DELFIN_CHILD_ENV_PASS`` adds."""
    raw = os.environ.get("DELFIN_CHILD_ENV_PASS", "")
    items = [x.strip().upper() for x in raw.split(",") if x.strip()]
    # A prefix needs three characters: ``A*`` would pass half the world.
    return (frozenset(x for x in items if not x.endswith("*")),
            tuple(x[:-1] for x in items if x.endswith("*") and len(x) > 3))


def is_secret_env_name(name: str) -> bool:
    """True for a variable name that carries a credential by its spelling:
    a named provider key, a ``_SECRET_ENV_MARKERS`` word anywhere, or a
    ``_SECRET_ENV_ENDINGS`` ending (``FOO_PAT``, ``LAB_DB_KEY``)."""
    up = str(name).upper()
    if up in _NOT_SECRET_ENV_NAMES:
        return False
    return (name in _SECRET_ENV_NAMES or up in _SECRET_ENV_NAMES
            or any(m in up for m in _SECRET_ENV_MARKERS)
            or any(w in up for w in _SECRET_ENV_WORDS)
            or up.endswith(_SECRET_ENV_ENDINGS))


def child_env_admits(name: str, passed=None) -> bool:
    """Whether variable ``name`` may reach a process the agent starts:
    on the allow-list (or passed by the person) and not a credential by
    its spelling. ``passed`` is ``_pass_names()``, read once per env."""
    up = str(name).upper()
    names, prefixes = passed if passed is not None else _pass_names()
    if up in _CHILD_ENV_DENIED or up.startswith(_CHILD_ENV_DENIED_PREFIXES):
        return False
    allowed = (up in _CHILD_ENV_NAMES or up.startswith(_CHILD_ENV_PREFIXES)
               or up in _qm_resolver_names()
               or up in names or (prefixes and up.startswith(prefixes)))
    return bool(allowed) and not is_secret_env_name(name)


def scrubbed_child_env(scratch_dir: Callable[[], str]) -> dict:
    """The process environment, cut to the allow-list
    (:func:`child_env_admits`), without the keys the agent runs on.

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
    passed = _pass_names()
    env = {k: (without_userinfo(v, url_value=True)
               if k.upper() in _URL_ENV_NAMES else v)
           for k, v in os.environ.items() if child_env_admits(k, passed)}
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
    # Read from the parent: the allow-list already dropped VSCODE_GIT_*.
    _editor = any(k.startswith("VSCODE_GIT_") for k in os.environ)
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
