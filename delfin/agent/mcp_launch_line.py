"""Which registry package an MCP server's launch line starts.

``package_ref(command, args, env)`` reads the line the way the runner
itself would. It covers ``npx``/``pnpx``/``bunx``/``uvx``, the runner
verbs (``npm exec|x|init|create``, ``pnpm dlx|create``, ``yarn
dlx|create``, ``bun x|create``, ``uv tool run``, ``uv run --with``,
``pipx run``), each under any path and Windows name. It also sees through
``env``, ``cmd /c`` with plain words, and a POSIX shell's ``-c`` string.

Options are read from the runner's own option table
(``mcp_launch_options``). An option the table does not name is not
guessed to be a switch: the line is unresolved. The same holds for an
option that moves the fetch (another registry, a proxy, a TLS override,
a config file) and for an environment variable that does the same
(``npm_config_*``, ``UV_*``, ``*_proxy``, ``HOME``, ``PATH``, ...), set
on the line or in the server's ``env``. Variables a shell reads to define
commands (``BASH_FUNC_*``, ``BASH_ENV``, ...) make any shell on the line
unresolved.

None means the line starts no registry package: a built-in, a local
script, a local npm/pnpm verb (``npm run``, ``npm start``). A compound
shell string with no runner in it is the same as a local script
(``bash -c 'source .venv/bin/activate && python server.py'``). A line
the parser cannot see through is never None. It is a ``PackageRef``
whose ``unresolved`` says why, and the preflight refuses it (or warns,
in warn mode).
"""
from __future__ import annotations

import os
import re
import shlex
from dataclasses import dataclass, field
from typing import Any, Optional

from delfin.common.paths import is_within_or_unknown

from . import mcp_launch_options as O
from . import mcp_project_config

#: Exact version: semver (optionally with prerelease/build), a PEP 440
#: release, or a bare four-part number. No comparators, wildcards or
#: ORs — those name a MOVING set, which is the definition of unpinned.
_EXACT_VERSION_RE = re.compile(
    r"^\d+(\.\d+){1,3}(-[0-9A-Za-z.-]+)?(\+[0-9A-Za-z.-]+)?$")
#: A git-style commit digest used as a package version (npm resolves
#: ``name@<sha>`` through a repo-backed dependency).
_DIGEST_RE = re.compile(r"^[0-9a-f]{12,64}$", re.IGNORECASE)
#: Registry name grammars. A spec outside them (a URL, a path, a git or
#: ``alias@npm:`` spec) is not a registry release the check can name.
_NPM_NAME_RE = re.compile(
    r"^(?:@[a-z0-9][a-z0-9._~-]*/)?[a-z0-9][a-z0-9._~-]*$", re.IGNORECASE)
_PYPI_NAME_RE = re.compile(r"^[A-Za-z0-9](?:[A-Za-z0-9._-]*[A-Za-z0-9])?$")


@dataclass
class PackageRef:
    """The (ecosystem, name, version) triple a launch names."""

    ecosystem: str
    name: str
    version: str = ""
    #: Non-empty when the launch line goes through a wrapper, option or
    #: environment ``package_ref`` cannot see through: why. Never "no
    #: package".
    unresolved: str = ""

    @property
    def coords(self) -> str:
        return (f"{self.ecosystem}:{self.name}"
                + (f"@{self.version}" if self.version else ""))

    @property
    def pinned(self) -> bool:
        """Does the launch name immutable bytes: an exact version or digest?

        A range (``^1.2``, ``>=1,<2``, ``~=1.0``, ``1.*``) or a tag
        (``latest``) names a moving set — not a pin, whatever the entry
        intended.
        """
        v = self.version.strip()
        if not v:
            return False
        return bool(_DIGEST_RE.match(v) or _EXACT_VERSION_RE.match(v))


_POSIX_SHELLS = frozenset({"sh", "bash", "dash", "zsh", "ksh", "ash",
                           "mksh"})
#: Shells whose command language this parser does not read at all.
_OTHER_SHELLS = frozenset({"powershell", "pwsh", "fish", "csh", "tcsh",
                           "nu"})
_RUNNER_NAMES = frozenset({"npx", "pnpx", "bunx", "uvx", "npm", "pnpm",
                           "yarn", "bun", "uv", "pipx"})
_KNOWN = _RUNNER_NAMES | _POSIX_SHELLS | _OTHER_SHELLS | {"env", "cmd"}
#: In a ``-c`` string: expansions, substitutions, globs, braces,
#: comments, newlines. Present anywhere -> unresolved.
_SHELL_EXPANSION = frozenset("$`*?[]{}#\n\r")
_SHELL_OPERATORS = ";&|<>()"
#: ``cmd /c`` words are unwrapped only without these.
#: ``,;=`` delimit words as space does; a line break ends the command.
_CMD_META = frozenset('&|<>^%!"(),;=\r\n')
_ENV_VALUE_OPTS = frozenset({"-u", "--unset", "-C", "--chdir"})
_ENV_FLAG_OPTS = frozenset({"-", "-i", "--ignore-environment", "-0",
                            "--null", "-v", "--debug"})
#: Wrappers nested deeper than this are not unwrapped further.
_MAX_UNWRAP = 4


@dataclass
class _Ctx:
    """What the line has set so far: environment names (lower -> as
    written) and the unwrap depth."""

    env: dict[str, str] = field(default_factory=dict)
    depth: int = 0
    #: The PATH the child resolves its program on (None: this process's).
    path: Optional[str] = None
    #: The working directory the child starts in, for its project config.
    cwd: Optional[str] = None
    #: An ``env -C`` moved that directory somewhere this check did not read.
    moved_dir: bool = False

    def deeper(self) -> "_Ctx":
        return _Ctx(dict(self.env), self.depth + 1, self.path, self.cwd,
                    self.moved_dir)


def package_ref(command: str, args: list[str], env: Any = None, *,
                path: Optional[str] = None,
                cwd: Optional[str] = None) -> Optional[PackageRef]:
    """The registry package this launch starts; see the module docstring.

    ``env`` is the server's own ``env`` setting. A mapping entry is a
    value the config chose and is checked. A list entry, or a value that
    is exactly ``${NAME}`` of its own name, passes the person's own
    variable through and is not checked. ``path`` is the child's PATH
    (the program is resolved on it, as the spawn resolves it); ``cwd``
    the directory it starts in, whose project config files are read.
    """
    command = str(command or "")
    words = [str(a) for a in (args or [])]
    return (_batch_refusal(command, words, path)
            or _launch(command, words,
                       _Ctx(_written_env(env), path=path, cwd=cwd)))


def _written_env(env: Any) -> dict[str, str]:
    out: dict[str, str] = {}
    if isinstance(env, dict):
        for key, value in env.items():
            name = str(key)
            if str(value).strip() != "${%s}" % name:
                out[name.lower()] = name
    return out


def _base(word: str) -> str:
    """A program's name as the OS resolves it: any directory (``/`` or
    ``\\``), trailing dots, any Windows suffix and the npm CLI's
    ``-cli.js`` script spelling removed, lower-cased."""
    text = str(word or "").strip().rstrip("/\\")
    name = re.split(r"[/\\]", text)[-1].rstrip(". ").lower()
    name = re.sub(r"\.(cmd|exe|bat|com|ps1|js|cjs|mjs)$", "", name)
    return {"npx-cli": "npx", "npm-cli": "npm"}.get(name, name)


#: Windows lookup rules (PATHEXT); a module flag so a test can set it.
_WINDOWS = os.name == "nt"
#: Characters cmd.exe acts on in a batch file's command line; Python's
#: argument quoting does not escape them for cmd.
_BATCH_META = frozenset('&|<>^%!"()\r\n')


def resolve_program(word: str, path: Optional[str] = None) -> str:
    """The absolute file ``word`` runs as when spawned on ``path`` ("" if
    none): the one lookup the check and the spawn share. Only the PATH
    entries, in order: never the current directory first, as Windows'
    own search (and ``shutil.which`` there) puts it."""
    return _lookup(word, path)[0]


def _lookup(word: str, path: Optional[str]) -> "tuple[str, str]":
    """``(absolute file, the PATH entry it was found under)``."""
    if path is None:
        path = os.environ.get("PATH", os.defpath)
    names = [word]
    if _WINDOWS:
        exts = [e for e in os.environ.get(
            "PATHEXT", ".COM;.EXE;.BAT;.CMD").split(";") if e]
        if not any(word.lower().endswith(e.lower()) for e in exts):
            names = [word + e for e in exts]
    for folder in str(path).split(os.pathsep):
        for name in names:
            cand = os.path.join(folder, name)
            try:
                if os.path.isfile(cand) and os.access(cand, os.X_OK):
                    return os.path.abspath(cand), folder
            except (OSError, ValueError):  # an unusable entry holds nothing
                continue
    return "", ""


def _local_runner(command: str, ctx: _Ctx) -> str:
    """Why a runner name would start a file from the working directory
    rather than an installed runner, or "": found through a relative or
    empty PATH entry (POSIX reads an empty one as the current directory),
    or a file inside the working directory when that directory is not the
    home directory or above it (a person's own ``~/.local/bin``)."""
    if re.search(r"[/\\]", command):
        return ""
    found, folder = _lookup(command, ctx.path)
    if not found:
        return ""
    if not folder or not os.path.isabs(folder):
        return "a relative or empty PATH entry"
    cwd = os.path.realpath(ctx.cwd or os.getcwd())
    home = mcp_project_config.home_dir()
    holds_home = bool(home) and (
        home == cwd or home.startswith(cwd.rstrip(os.sep) + os.sep))
    # Inside refuses: a file whose place cannot be told (a link loop, a
    # component past PATH_MAX) may lie in the working directory.
    if is_within_or_unknown(found, cwd, include_root=False) and not holds_home:
        return "a file inside the working directory"
    return ""


def _batch_refusal(command: str, args: list[str],
                   path: Optional[str]) -> Optional[PackageRef]:
    """A ``.cmd``/``.bat`` program runs through cmd.exe, which acts on
    ``& | < > ^ % ! " ( )`` in any argument: such a line is unresolved."""
    program = command
    if not re.search(r"[/\\]", command):
        program = resolve_program(command, path) or command
    if not program.lower().rstrip(". ").endswith((".cmd", ".bat")):
        return None
    if not any(ch in _BATCH_META for arg in args for ch in arg):
        return None
    base = _base(program)
    return _unresolved("?" if "=" in base else base,
                       "a batch file's arguments pass through cmd.exe, "
                       "and one holds a character cmd acts on")


def _program(word: str, path: Optional[str] = None) -> str:
    """``_base``, or the base of the file it resolves to on the child's
    PATH when the name itself is not one this parser knows (``~/bin/nx
    -> npx``)."""
    name = _base(word)
    if name in _KNOWN:
        return name
    try:
        found = resolve_program(word, path)
        real = _base(os.path.realpath(found)) if found else ""
    except (OSError, ValueError):  # an unresolvable name keeps its own base
        real = ""
    return real if real in _KNOWN else name


def _shown(word: str) -> str:
    """The name part of an option or variable word, for a reason text:
    at most 40 name characters, never what follows (``--password:X``,
    ``--//host/:_authToken=X`` carry their value without ``=``)."""
    m = re.match(r"^-{0,2}[A-Za-z0-9_][A-Za-z0-9_.-]{0,39}", str(word))
    return m.group(0) if m else "?"


def _unresolved(what: str, why: str) -> PackageRef:
    """An unresolved ref named by the program ``_launch`` read (never a
    word holding ``=``: ``_launch`` names that one ``?``)."""
    return PackageRef(ecosystem="launcher", name=what or "?", unresolved=why)


def _launch(command: str, tokens: list[str],
            ctx: _Ctx) -> Optional[PackageRef]:
    """``package_ref`` for one (possibly nested) launch line."""
    base = _program(command, ctx.path)
    if "=" in base:
        # An assignment read as a program name (``sh -c 'A-B=secret npx'``,
        # never repeated: it may hold a secret), or zsh's ``=npx``, which
        # expands to the program's path.
        return _unresolved("?", "a program word holding '=' (zsh expands "
                                "'=name' to a program path)")
    if ctx.depth > _MAX_UNWRAP:
        return _unresolved(base, f"wrappers nested deeper than {_MAX_UNWRAP}")
    runner = _RUNNERS.get(base)
    if runner is not None:
        local = _local_runner(command, ctx)
        if local:
            return _unresolved(base, f"the name '{base}' resolves through "
                                     f"{local}, not to an installed runner")
        seen: set = set()
        ref = _with_env(runner(base, tokens, seen), base, ctx)
        return _with_place(ref, base, seen, ctx)
    if base == "env":
        return _env_ref(tokens, ctx)
    if base in _POSIX_SHELLS:
        return _shell_ref(base, tokens, ctx)
    if base == "cmd":
        return _cmd_ref(tokens, ctx)
    if base in _OTHER_SHELLS and tokens:
        return _unresolved(base, f"a {base} command line, which this "
                                 "check does not parse")
    if _names_a_runner(tokens):
        return _unresolved(base, f"an unknown wrapper '{_shown(base)}' around a "
                                 "package runner")
    return None


def _with_env(ref: Optional[PackageRef], base: str,
              ctx: _Ctx) -> Optional[PackageRef]:
    """A runner's package, unless the environment moves its fetch."""
    if ref is None or ref.unresolved:
        return ref
    for low, name in sorted(ctx.env.items()):
        if low in O.HARMLESS_ENV_NAMES:
            continue
        if (low.startswith(O.FETCH_ENV_PREFIXES)
                or low.endswith(O.FETCH_ENV_SUFFIXES)
                or low in O.FETCH_ENV_NAMES):
            return _unresolved(base, f"the environment sets "
                                     f"'{_shown(name)}', which changes where "
                                     "the runner fetches from or what runs "
                                     "with it")
    return ref


#: Options that start the runner in another directory, whose project
#: config (``.npmrc``, ``.yarnrc.yml``, ``bunfig.toml``, ``uv.toml``) this
#: check does not read; and the cache options that, offline, serve bytes
#: from a directory instead of the registry.
_DIR_FLAGS = frozenset({"--prefix", "-C", "--dir", "--cwd", "--directory",
                        "--project"})
_CACHE_FLAGS = frozenset({"--cache", "--cache-dir"})
_OFFLINE_FLAGS = frozenset({"--offline", "--prefer-offline"})


def _with_place(ref: Optional[PackageRef], base: str, seen: set,
                ctx: _Ctx) -> Optional[PackageRef]:
    """A runner's package, unless it runs from a directory or cache this
    check did not read, or a project config file there moves its fetch."""
    if ref is None or ref.unresolved:
        return ref
    moved = seen & _DIR_FLAGS
    if moved or ctx.moved_dir:
        flag = sorted(moved)[0] if moved else "env -C"
        return _unresolved(base, f"'{flag}' starts the runner in another "
                                 "directory, whose project config this check "
                                 "does not read")
    if seen & _CACHE_FLAGS and seen & _OFFLINE_FLAGS:
        return _unresolved(base, "an offline run from a given cache serves "
                                 "bytes the registry did not")
    why = mcp_project_config.finding(_FAMILY.get(base, ""), ctx.cwd,
                                     uv_project=_UV_PROJECT in seen)
    return _unresolved(base, why) if why else ref


#: Which project config files a runner reads (``mcp_project_config``).
_FAMILY = {"npx": "npm", "pnpx": "pnpm", "npm": "npm", "pnpm": "pnpm",
           "yarn": "yarn", "bunx": "bun", "bun": "bun", "uvx": "uv",
           "uv": "uv"}
#: Marks a ``uv run`` launch in ``seen``: uv's tool commands read no
#: project config, ``uv run`` does.
_UV_PROJECT = ":uv-run"


# ---------------------------------------------------------------------------
# option scanning


def _scan(base: str, tokens: list[str], *, values: frozenset,
          switches: frozenset, fetch: frozenset, carriers: frozenset,
          withs: frozenset = frozenset(), seen: Optional[set] = None):
    """Read options up to the first positional by one runner's table.

    Returns ``(carried, extra, rest)``: the carried package specs, the
    packages added beside them (``--with``, ``--preinstall``), and the
    words from the first positional on. Or an unresolved ref: an option
    the table does not name, or one that moves the fetch.
    """
    carried: list[str] = []
    extra: list[str] = []
    idx = 0
    while idx < len(tokens):
        tok = tokens[idx]
        if tok == "--":
            return carried, extra, tokens[idx + 1:]
        if not tok.startswith("-") or tok == "-":
            return carried, extra, tokens[idx:]
        flag, eq, value = tok.partition("=")
        if seen is not None:
            seen.add(flag)
        if flag in fetch:
            return _unresolved(base, f"'{_shown(flag)}' changes where the "
                                     "runner fetches from or what runs "
                                     "with it")
        if (not eq and not tok.startswith("--") and len(tok) > 2
                and all(f"-{ch}" in switches for ch in tok[1:])):
            idx += 1                    # a group of short switches: -vv, -qU
            continue
        takes = flag in values or flag in carriers or flag in withs
        if not takes and flag not in switches:
            return _unresolved(base, f"'{_shown(flag)}' is an option this "
                                     "check does not read")
        if takes and not eq:
            value = tokens[idx + 1] if idx + 1 < len(tokens) else ""
            idx += 1
        elif not takes and eq:
            return _unresolved(base, f"'{_shown(flag)}' takes no value")
        if flag in carriers and value.strip():
            carried.append(value)
        elif flag in withs:
            extra.append(value or "?")
        idx += 1
    return carried, extra, []


def _one_package(base: str, ecosystem: str, specs: list[str]
                 ) -> Optional[PackageRef]:
    """The one package these specs name; several are unresolved: one
    verdict cannot speak for several releases."""
    specs = [s for s in specs if s.strip()]
    if len(set(specs)) > 1:
        return _unresolved(base, f"the launch names {len(set(specs))} "
                                 "packages")
    return _parse_pkg_token(base, ecosystem, specs[0]) if specs else None


def _table_runner(base: str, ecosystem: str, tokens: list[str], tables,
                  lead: tuple = (), seen: Optional[set] = None
                  ) -> Optional[PackageRef]:
    """A runner whose first positional is the package unless a carrier
    names it (``bunx``, ``pnpm dlx``, ``yarn dlx``, ``uvx``, ``pipx
    run``)."""
    got = _scan(base, tokens, **tables, seen=seen)
    if isinstance(got, PackageRef):
        return got
    carried, extra, rest = got
    carried = list(lead) + carried
    specs = carried or rest[:1]
    if extra:
        return _unresolved(base, "the launch adds packages beside the one "
                                 "it runs")
    return _one_package(base, ecosystem, specs)


# ---------------------------------------------------------------------------
# npm


def _npm_option(key: str, npx: bool) -> str:
    """``switch``, ``value``, ``fetch``, or "" for an option npm does not
    define under this exact name (abbreviations included: refused)."""
    plain = key[3:] if key.startswith("no-") else key
    if key in O.NPM_FETCH_OPTIONS or plain in O.NPM_FETCH_OPTIONS:
        return "fetch"
    if npx:
        if key in O.NPX_SWITCHES:
            return "switch"
        if key in O.NPM_VALUE_OPTIONS or key in O.NPX_VALUE_OPTIONS:
            return "value"
        return ""
    if plain in ("browser", "color"):
        return ""           # Boolean or a value: nopt's reading depends on it
    if key in O.NPM_SWITCHES or (plain != key and plain in O.NPM_SWITCHES):
        return "switch"
    return "value" if key in O.NPM_VALUE_OPTIONS else ""


def _npx_ref(base: str, tokens: list[str],
             seen: Optional[set] = None) -> Optional[PackageRef]:
    """``npx`` as ``bin/npx-cli.js`` reads it: options up to the first
    positional (or ``--``), which is the package unless ``-p`` names it."""
    toks = list(tokens)
    carried: list[str] = []
    positional = ""
    idx = 0
    while idx < len(toks):
        arg = toks[idx]
        if arg == "--":
            positional = toks[idx + 1] if idx + 1 < len(toks) else ""
            break
        if not arg.startswith("-"):
            positional = arg
            break
        key, eq, value = arg.lstrip("-").partition("=")
        key = "package" if key == "p" else key
        if (key in O.NPM_SHORTHANDS and key not in O.NPX_REMOVED
                and key not in ("shell", "no-install")):
            toks[idx:idx + 1] = list(O.NPM_SHORTHANDS[key]) + (
                [value] if eq else [])
            continue
        kind = _npm_option(key, npx=True)
        if seen is not None:
            seen.add("--" + key)
        if kind == "fetch":
            return _unresolved(base, f"'--{_shown(key)}' changes where npm "
                                     "fetches from or what runs with it")
        if not kind:
            return _unresolved(base, f"'{_shown(arg)}' is an option this "
                                     "check does not read")
        nxt = toks[idx + 1] if idx + 1 < len(toks) else ""
        takes = (not eq and kind == "value"
                 and (key in O.NPX_VALUE_OPTIONS or not nxt.startswith("-")))
        if key == "package":
            value = value if eq else (nxt if takes else "")
            if value.strip():
                carried.append(value)
        idx += 2 if takes else 1
    return _one_package(base, "npm", carried or ([positional]
                                                 if positional else []))


def _npm_command(word: str) -> str:
    """npm's own command lookup (``cmd-list.js`` ``deref``): exact, alias,
    then a unique abbreviation, following aliases."""
    c = re.sub(r"[A-Z]", lambda m: "-" + m.group(0).lower(), word)
    if c in O.NPM_COMMANDS:
        return c
    if c in O.NPM_ALIASES:
        return O.NPM_ALIASES[c]
    hits = [n for n in O.NPM_COMMANDS | set(O.NPM_ALIASES)
            if n.startswith(c)] if c else []
    found = hits[0] if len(hits) == 1 else ""
    while found in O.NPM_ALIASES:
        found = O.NPM_ALIASES[found]
    return found


def _npm_words(base: str, tokens: list[str], seen: Optional[set] = None):
    """``npm`` as nopt reads it: options anywhere before ``--``. Returns
    ``(positionals, carried, after)`` or an unresolved ref."""
    toks = list(tokens)
    pos: list[str] = []
    carried: list[str] = []
    idx = 0
    while idx < len(toks):
        arg = toks[idx]
        if arg == "--":
            return pos, carried, toks[idx + 1:]
        if not arg.startswith("-") or arg == "-":
            pos.append(arg)
            idx += 1
            continue
        key, eq, value = arg.lstrip("-").partition("=")
        if not _npm_option(key, npx=False) and key in O.NPM_SHORTHANDS:
            if eq:
                return _unresolved(base, f"'{_shown(arg)}' is an option "
                                         "this check does not read")
            toks[idx:idx + 1] = list(O.NPM_SHORTHANDS[key])
            continue
        kind = _npm_option(key, npx=False)
        if seen is not None:
            seen.add("--" + (key[3:] if key.startswith("no-") else key))
        if kind == "fetch":
            return _unresolved(base, f"'--{_shown(key)}' changes where npm "
                                     "fetches from or what runs with it")
        if not kind:
            return _unresolved(base, f"'{_shown(arg)}' is an option this "
                                     "check does not read")
        nxt = toks[idx + 1] if idx + 1 < len(toks) else None
        if kind == "switch":
            idx += 2 if (not eq and nxt in ("true", "false")) else 1
            continue
        if not eq and nxt is not None and not nxt.startswith("-"):
            value = nxt
            idx += 1
        if key == "package" and value.strip():
            carried.append(value)
        idx += 1
    return pos, carried, []


def _create_spec(token: str) -> str:
    """``npm init <x>`` runs ``create-<x>``: ``foo`` -> ``create-foo``,
    ``@s`` -> ``@s/create``, ``@s/foo`` -> ``@s/create-foo``; the version
    stays."""
    at = token.rfind("@")
    name, ver = (token, "") if at <= 0 else (token[:at], token[at + 1:])
    if name.startswith("@"):
        scope, _, rest = name.partition("/")
        name = f"{scope}/create" + (f"-{rest}" if rest else "")
    else:
        name = "create-" + name
    return name + (f"@{ver}" if ver else "")


def _npm_ref(base: str, tokens: list[str],
             seen: Optional[set] = None) -> Optional[PackageRef]:
    got = _npm_words(base, tokens, seen)
    if isinstance(got, PackageRef):
        return got
    pos, carried, after = got
    verb = _npm_command(pos[0]) if pos else ""
    if verb == "exec":
        rest = pos[1:] + after
        return _one_package(base, "npm", carried or rest[:1])
    if verb == "init":
        rest = pos[1:] + after
        return (_one_package(base, "npm", [_create_spec(rest[0])])
                if rest else None)
    if verb in O.NPM_INSTALL_COMMANDS:
        return _unresolved(base, f"'npm {verb}' installs packages, and "
                                 "their install scripts run")
    return None


# ---------------------------------------------------------------------------
# pnpm, yarn, bun, uv, pipx

_PNPM = dict(values=O.PNPM_VALUE_OPTIONS, switches=O.PNPM_SWITCHES,
             fetch=O.PNPM_FETCH_OPTIONS, carriers=frozenset({"--package"}))
_YARN = dict(values=O.YARN_VALUE_OPTIONS, switches=O.YARN_SWITCHES,
             fetch=O.YARN_FETCH_OPTIONS,
             carriers=frozenset({"--package", "-p"}))
_BUN = dict(values=O.BUN_VALUE_OPTIONS, switches=O.BUN_SWITCHES,
            fetch=O.BUN_FETCH_OPTIONS, carriers=frozenset({"--package", "-p"}))
_UV_TOOL = dict(values=O.UV_VALUE_OPTIONS, switches=O.UV_SWITCHES,
                fetch=O.UV_FETCH_OPTIONS, carriers=frozenset({"--from"}),
                withs=O.UV_WITH_OPTIONS)
_UV_RUN = dict(_UV_TOOL, carriers=frozenset())
_PIPX = dict(values=O.PIPX_VALUE_OPTIONS, switches=O.PIPX_SWITCHES,
             fetch=O.PIPX_FETCH_OPTIONS,
             # ``--from``: the spelling the first preflight read; kept
             # as a carrier so such a line is still checked.
             carriers=frozenset({"--spec", "--from"}),
             withs=frozenset({"--preinstall"}))
#: runner -> (option table, {verb: action}). Actions: "run" (the
#: package runner), "create" (``create-<x>``), "install".
_VERBS = {
    "pnpm": (_PNPM, {"dlx": "run", "create": "create"}),
    "yarn": (_YARN, {"dlx": "run", "create": "create"}),
    "bun": (_BUN, {"x": "run", "create": "create"}),
}


def _js_verb_ref(base: str, tokens: list[str],
                 seen: Optional[set] = None) -> Optional[PackageRef]:
    """``pnpm|yarn|bun [opts] <verb> ...``. Another verb runs a local
    script or binary: no package."""
    tables, verbs = _VERBS[base]
    got = _scan(base, tokens, **tables, seen=seen)
    if isinstance(got, PackageRef):
        return got
    lead, _, rest = got
    verb = rest[0].lower() if rest else ""
    action = verbs.get(verb, "install" if verb in O.JS_INSTALL_VERBS else "")
    if action == "run":
        return _table_runner(base, "npm", rest[1:], tables, tuple(lead), seen)
    if action == "create":
        spec = next((w for w in rest[1:] if not w.startswith("-")), "")
        return _one_package(base, "npm", [_create_spec(spec)] if spec else [])
    if action == "install":
        return _unresolved(base, f"'{base} {verb}' installs packages, and "
                                 "their install scripts run")
    return None


def _uv_ref(base: str, tokens: list[str],
            seen: Optional[set] = None) -> Optional[PackageRef]:
    """``uv [opts] tool run ...`` (as ``uvx``) and ``uv [opts] run --with
    <pkg> <cmd>``; other uv verbs start no registry package."""
    got = _scan(base, tokens, **_UV_RUN, seen=seen)
    if isinstance(got, PackageRef):
        return got
    _, extra, rest = got
    if extra:
        return _unresolved(base, "'--with' before the uv verb")
    if [w.lower() for w in rest[:2]] == ["tool", "run"]:
        return _table_runner(base, "PyPI", rest[2:], _UV_TOOL, seen=seen)
    if rest[:1] == ["run"]:
        if seen is not None:
            seen.add(_UV_PROJECT)
        got = _scan(base, rest[1:], **_UV_RUN, seen=seen)
        if isinstance(got, PackageRef):
            return got
        specs = [s for v in got[1] for s in v.split(",")]
        if any(s == "?" or "/" in s or s.startswith(".") for s in specs):
            return _unresolved(base, "'--with' names a file or path")
        return _one_package(base, "PyPI", specs)
    return None


def _uvx_ref(base: str, tokens: list[str],
             seen: Optional[set] = None) -> Optional[PackageRef]:
    return _table_runner(base, "PyPI", tokens, _UV_TOOL, seen=seen)


def _bunx_ref(base: str, tokens: list[str],
              seen: Optional[set] = None) -> Optional[PackageRef]:
    return _table_runner(base, "npm", tokens, _BUN, seen=seen)


def _pipx_ref(base: str, tokens: list[str],
              seen: Optional[set] = None) -> Optional[PackageRef]:
    """``pipx [opts] run [opts] <spec|app>`` (``--spec`` carries it)."""
    got = _scan(base, tokens, **_PIPX, seen=seen)
    if isinstance(got, PackageRef):
        return got
    _, _, rest = got
    if rest[:1] != ["run"]:
        return None
    return _table_runner(base, "PyPI", rest[1:], _PIPX, seen=seen)


_RUNNERS = {"npx": _npx_ref, "pnpx": _npx_ref, "bunx": _bunx_ref,
            "uvx": _uvx_ref, "npm": _npm_ref, "pnpm": _js_verb_ref,
            "yarn": _js_verb_ref, "bun": _js_verb_ref, "uv": _uv_ref,
            "pipx": _pipx_ref}


# ---------------------------------------------------------------------------
# wrappers: env, shells, cmd


def _env_ref(tokens: list[str], ctx: _Ctx) -> Optional[PackageRef]:
    """``env [opts] [NAME=VALUE]... cmd args``: the launch of ``cmd``.
    Every word holding ``=`` before ``cmd`` is an assignment, as env
    reads it."""
    ctx = ctx.deeper()
    idx = 0
    while idx < len(tokens) and tokens[idx].startswith("-"):
        tok = tokens[idx]
        if tok == "--":
            idx += 1
            break
        flag, eq, value = tok.partition("=")
        if tok in ("-u", "--unset") and idx + 1 < len(tokens):
            ctx.env.pop(tokens[idx + 1].lower(), None)
        if flag in ("-C", "--chdir"):
            ctx.moved_dir = True
        if tok in _ENV_VALUE_OPTS:
            idx += 2
            continue
        if flag in _ENV_VALUE_OPTS or tok in _ENV_FLAG_OPTS:
            idx += 1
            continue
        return _unresolved("env", f"the env option '{_shown(flag)}' is not read "
                                  "by this check")
    while idx < len(tokens) and "=" in tokens[idx]:
        name, _, value = tokens[idx].partition("=")
        ctx.env[name.lower()] = name
        if name == "PATH":
            ctx.path = value
        idx += 1
    if idx >= len(tokens):
        return None
    return _launch(tokens[idx], tokens[idx + 1:], ctx)


def _shell_env(base: str, ctx: _Ctx) -> Optional[PackageRef]:
    for low, name in sorted(ctx.env.items()):
        if low.startswith(O.SHELL_ENV_PREFIXES) or low in O.SHELL_ENV_NAMES:
            return _unresolved(base, f"the environment sets "
                                     f"'{_shown(name)}', which a shell reads "
                                     "to define or run commands")
    return None


def _shell_ref(base: str, tokens: list[str],
               ctx: _Ctx) -> Optional[PackageRef]:
    """``sh [opts] -c '<string>' [args]``: the launch the string makes.

    Options may follow ``-c`` (``bash -c -O extglob '...'``); each ``o``
    or ``O`` in a short group, and ``--rcfile``/``--init-file``, takes
    the next word. A shell running a script file is a local script."""
    problem = _shell_env(base, ctx)
    if problem is not None:
        return problem
    idx = 0
    has_c = False
    while idx < len(tokens) and tokens[idx][:1] in ("-", "+"):
        tok = tokens[idx]
        idx += 1
        if tok in ("--", "-"):
            break
        if tok.startswith("--"):
            idx += tok in ("--rcfile", "--init-file")
            continue
        has_c = has_c or "c" in tok[1:]
        idx += tok[1:].count("o") + tok[1:].count("O")
    if not has_c or idx >= len(tokens):
        return (_unresolved(base, "a shell running a package runner")
                if _names_a_runner(tokens) else None)
    return _shell_string(base, tokens[idx], ctx)


def _shell_string(base: str, text: str,
                  ctx: _Ctx) -> Optional[PackageRef]:
    """One ``-c`` string. One plain command is unwrapped; a compound one
    (``;``, ``&&``, ``|``, redirections) starts no package only when no
    part of it names a runner or a shell."""
    if any(ch in _SHELL_EXPANSION for ch in text):
        return _unresolved(base, "a shell string with an expansion, glob, "
                                 "comment or newline")
    try:
        lex = shlex.shlex(text, posix=True, punctuation_chars=_SHELL_OPERATORS)
        lex.whitespace_split = True
        lex.commenters = ""
        words = list(lex)
    except ValueError:
        return _unresolved(base, "a shell string with unbalanced quotes")
    commands: list[list[str]] = [[]]
    targets: list[str] = []
    redirect = False
    for word in words:
        if word and all(ch in _SHELL_OPERATORS for ch in word):
            if "<<" in word:
                return _unresolved(base, "a shell here-document")
            redirect = "<" in word or ">" in word
            if not redirect:
                commands.append([])
            continue
        if redirect:
            targets.append(word)
            redirect = False
        else:
            commands[-1].append(word)
    commands = [c for c in commands if c]
    if _names_a_runner(targets):
        return _unresolved(base, "a package runner in a redirection")
    if len(commands) == 1:
        return _simple_command(commands[0], ctx)
    if _names_a_runner([w for c in commands for w in c]) or any(
            _base(c[0]) in _POSIX_SHELLS | _OTHER_SHELLS for c in commands):
        return _unresolved(base, "a package runner or a shell inside a "
                                 "compound shell command")
    if any(_simple_command(c, ctx) is not None for c in commands):
        return _unresolved(base, "a launch inside a compound shell command")
    return None


def _simple_command(words: list[str], ctx: _Ctx) -> Optional[PackageRef]:
    """One shell command: leading ``NAME=VALUE`` words and a bare ``exec``
    removed, then launched."""
    ctx = ctx.deeper()
    idx = 0
    while idx < len(words) and re.match(r"^[A-Za-z_]\w*=", words[idx]):
        name, _, value = words[idx].partition("=")
        ctx.env[name.lower()] = name
        if name == "PATH":
            ctx.path = value
        idx += 1
    words = words[idx:]
    if len(words) > 1 and words[0] == "exec" and not words[1].startswith("-"):
        words = words[1:]
    if not words:
        return None
    return _launch(words[0], words[1:], ctx)


def _cmd_ref(tokens: list[str], ctx: _Ctx) -> Optional[PackageRef]:
    """``cmd [/d /q /s ...] /c|/k <plain words>``: their launch."""
    idx = 0
    while (idx < len(tokens) and tokens[idx].lower() not in ("/c", "/k")
           and re.match(r"^/[a-z](:\w+)?$", tokens[idx], re.IGNORECASE)):
        idx += 1
    if idx >= len(tokens) or tokens[idx].lower() not in ("/c", "/k"):
        return (_unresolved("cmd", "a cmd line this check does not parse")
                if tokens else None)
    text = " ".join(tokens[idx + 1:])
    if any(ch in _CMD_META for ch in text):
        return _unresolved("cmd", "a cmd line with operators, quotes or "
                                  "variables")
    words = text.split()
    return _launch(words[0], words[1:], ctx.deeper()) if words else None


#: Words after a runner name that start a package (for the wrapper scan).
_FETCH_VERBS = (frozenset({"dlx", "create", "tool", "run", "init", "innit"})
                | O.JS_INSTALL_VERBS)


def _names_a_runner(tokens: list[str]) -> bool:
    """Does any word of these tokens start a package runner or a shell
    string? The test that keeps an unknown wrapper (``nice npx pkg``,
    ``script -c 'npx pkg'``) from reading as "no package"."""
    words = [w for t in tokens
             for w in re.split(r"[\s;&|()<>`'\"=$]+", t) if w]
    for i, word in enumerate(words):
        base, rest = _base(word), [w.lower() for w in words[i + 1:]]
        if base in ("npx", "pnpx", "bunx", "uvx"):
            return True
        if base == "npm" and any(
                _npm_command(w) in {"exec", "init"} | O.NPM_INSTALL_COMMANDS
                for w in rest):
            return True
        if base in ("pnpm", "yarn", "uv", "pipx") and _FETCH_VERBS & set(rest):
            return True
        if base == "bun" and (rest[:1] == ["x"] or _FETCH_VERBS & set(rest)):
            return True
        if (base in _POSIX_SHELLS | _OTHER_SHELLS | {"cmd"} and rest
                and rest[0][:1] in ("-", "/") and "c" in rest[0][1:]):
            return True
    return False


# ---------------------------------------------------------------------------
# the package spec


def _parse_pkg_token(base: str, ecosystem: str,
                     tok: str) -> Optional[PackageRef]:
    """Split ``[@scope/]name[@version]`` (npm) or ``name[extras]==ver`` /
    ``name@ver`` (PyPI). A name outside the registry's grammar is
    unresolved; its text is not repeated (it may be a URL or a token)."""
    tok = str(tok or "").strip()
    if not tok:     # (a ``-x`` after ``--`` is a spec too: no name grammar
        return None  # admits it, so it is unresolved below)
    if ecosystem == "PyPI":
        m = re.match(r"^([^\[\]<>=!~@;\s]*)(\[[^\]]*\])?\s*(.*)$", tok)
        name, rest = (m.group(1), m.group(3).strip()) if m else ("", "")
        ver = (rest[2:] if rest.startswith("==")
               else rest[1:] if rest.startswith("@") else rest)
        ok = _PYPI_NAME_RE.match(name)
    else:
        at = tok.rfind("@")
        name, ver = (tok, "") if at <= 0 else (tok[:at], tok[at + 1:])
        ok = _NPM_NAME_RE.match(name)
    if not ok or ":" in ver or "/" in ver:     # ``alias@npm:x``, git refs
        return _unresolved(base, "the package spec is not a registry name "
                                 "(a URL, a path, a git or alias spec)")
    return PackageRef(ecosystem=ecosystem, name=name, version=ver.strip())


__all__ = ["PackageRef", "package_ref"]
