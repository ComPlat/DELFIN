"""No test installs a package into a real environment.

Input: the interpreter running the suite (its site-packages, its
``conda-meta``) and every child process a test starts.

Output, installed once per session by ``tests/conftest.py``:

* Spawning. ``subprocess.Popen._execute_child`` (every ``subprocess`` and
  ``asyncio`` child), ``os.execv``/``os.execve`` and ``os.system`` refuse a
  package install whose target is not a temporary directory: ``pip
  install``/``uninstall`` (bare, ``<python> -m pip``, ``uv pip``),
  ``micromamba``/``mamba``/``conda`` ``install``/``create``/``update``/
  ``remove``, and ``npm``/``pnpm``/``yarn``/``bun`` ``install``/``add``/
  ``ci``. A ``sh -c`` / ``bash -c`` string is read the same way, also when a
  cage wraps it. Allowed: a stand-in (the program resolves into a temporary
  directory, as every installer test's fake ``micromamba``/``pip`` does),
  and a real tool whose target is temporary (``--target``/``--prefix``/
  ``-p`` there, a venv there, an ``npm install`` whose working directory is
  there), and ``--help``/``--dry-run``.
* Children of children. A refusal at the spawn sees only what this process
  starts. An installer script started here runs its own ``"$PY" -m pip``
  (finding A2-F01: a switch inverted in ``installer.switch_env`` made one
  test pip-install 108 packages into the shared environment). So the
  session environment every child inherits says "offline" to each package
  manager: ``PIP_NO_INDEX=1``, ``CONDA_OFFLINE``/``MAMBA_OFFLINE``,
  ``npm_config_offline``. A value the host already set is kept.
* Measured, not assumed. The per-test fixture compares the suite
  interpreter's site-packages and ``conda-meta`` before and after each test
  (one ``stat`` per directory; a listing only when the mtime moved), so an
  install that got past both layers above still fails the test that made
  it, with the names it added or removed.

A refusal raises :class:`HermeticInstallRefused` (a ``PermissionError``, so
the product's own "could not start" path runs) AND is recorded; the
per-test fixture fails the test at teardown, so a product ``except
Exception`` cannot hide it.

Rejected: PATH shims for ``pip``/``micromamba`` (``"$PY" -m pip``, the
A2-F01 spelling, never looks at PATH); a dead ``PIP_PROXY`` (a test that
serves its own index through the cage proxy would need a second
exemption); injecting the offline variables into an ``env=`` a test passes
explicitly (it changes what a cage test sees in its child's environment;
the site-packages comparison covers that case).

Known limit: an explicit ``env=`` without the offline variables, on a host
with a network, can still reach an index from a grandchild; the comparison
then fails the test afterwards instead of before.
"""

from __future__ import annotations

import os
import re
import shlex
import site
import subprocess
import sys
import sysconfig
import tempfile
import threading

#: Inherited by every child: each package manager is told it is offline.
OFFLINE_ENV = {
    "PIP_NO_INDEX": "1",
    "CONDA_OFFLINE": "true",
    "MAMBA_OFFLINE": "true",
    "npm_config_offline": "true",
}

_PIP_VERBS = frozenset({"install", "uninstall"})
_CONDA_TOOLS = frozenset({"micromamba", "mamba", "conda"})
_CONDA_VERBS = frozenset({"install", "create", "update", "upgrade", "remove", "uninstall"})
_NODE_TOOLS = frozenset({"npm", "pnpm", "yarn", "bun"})
_NODE_VERBS = frozenset({"install", "i", "ci", "add"})
_SHELLS = frozenset({"sh", "bash", "dash", "zsh"})
_HARMLESS = frozenset({"--help", "-h", "--dry-run", "--version"})
#: Options before a verb that take a value (``npm --prefix X install``).
_VALUED = frozenset({"--prefix", "-p", "-r", "--root-prefix", "-C", "--cwd",
                     "--python", "--directory"})


class HermeticInstallRefused(PermissionError):
    """A test started a package install into a real environment."""


_STATE: dict = {"installed": False, "originals": {}, "saved_env": {},
                "tmp_roots": (), "watched": {}, "throwaway": []}
_TRIPS: list[str] = []
_LOCK = threading.Lock()


# --------------------------------------------------------------------------
# where things are
# --------------------------------------------------------------------------

def _tmp_roots() -> tuple:
    roots = {"/tmp", tempfile.gettempdir()}
    return tuple(sorted({os.path.realpath(r).rstrip(os.sep) + os.sep for r in roots}))


def _under_tmp(path) -> bool:
    """Whether ``path`` (or the deepest part of it that exists) is in a
    temporary directory, after symlinks."""
    if not path:
        return False
    roots = (_STATE["tmp_roots"] or _tmp_roots()) + tuple(_STATE["throwaway"])
    probe = os.path.abspath(os.fsdecode(path))
    real = os.path.realpath(probe) + os.sep
    return any(real.startswith(r) for r in roots)


def throwaway(directory) -> None:
    """Count ``directory`` as temporary until the end of the current test.

    For a test whose scene must live OUTSIDE /tmp (a cage mounts a fresh
    tmpfs there, so a stand-in under /tmp would be invisible inside it) and
    which removes the directory itself: its stand-in installers are then
    stand-ins, as they would be under tmp_path."""
    _STATE["throwaway"].append(os.path.realpath(os.fsdecode(directory)).rstrip(os.sep) + os.sep)


def end_of_test() -> None:
    _STATE["throwaway"].clear()


def _resolve(prog: str, env, cwd) -> "str | None":
    """The file ``prog`` names, as the child would find it; ``None`` when
    the PATH has no such program (then it counts as the host's: refused)."""
    if os.sep in prog:
        return os.path.join(cwd or os.getcwd(), prog) if not os.path.isabs(prog) else prog
    search = env.get("PATH") if env is not None and hasattr(env, "get") else None
    import shutil
    return shutil.which(prog, path=search)


def _interpreter_is_temporary(python) -> bool:
    """A venv in tmp (its ``python`` is a symlink OUT of tmp, the venv's
    site-packages is still in it), or an interpreter that is itself there."""
    if not python:
        return False
    venv = os.path.dirname(os.path.dirname(os.path.abspath(python)))
    if os.path.isfile(os.path.join(venv, "pyvenv.cfg")):
        return _under_tmp(venv)
    return _under_tmp(python)


def _value(tokens, names) -> "str | None":
    for i, tok in enumerate(tokens):
        for name in names:
            if tok == name and i + 1 < len(tokens):
                return tokens[i + 1]
            if name.startswith("--") and tok.startswith(name + "="):
                return tok.split("=", 1)[1]
    return None


def _verb(tokens, start) -> "tuple[int, str]":
    i = start
    while i < len(tokens):
        tok = tokens[i]
        if tok.startswith("-"):
            i += 2 if tok in _VALUED else 1
            continue
        return i, tok
    return i, ""


# --------------------------------------------------------------------------
# the judgement
# --------------------------------------------------------------------------

def refusal(argv, *, cwd=None, env=None, depth=0, first_only=False) -> "str | None":
    """Why ``argv`` is an install into a real environment, or ``None``.

    An argv list is scanned whole, because a cage puts its own options
    before the command (``bwrap ... bash -c CMD``); ``first_only`` judges
    the program word alone (a shell command, already at its program)."""
    if depth > 4:
        return None
    if isinstance(argv, (str, bytes, os.PathLike)):
        return _shell_refusal(os.fsdecode(argv), cwd=cwd, env=env, depth=depth)
    tokens = [os.fsdecode(a) for a in (argv or [])
              if isinstance(a, (str, bytes, os.PathLike))]
    lookup = env if env is not None else os.environ
    for i, tok in enumerate(tokens[:1] if first_only else tokens):
        name = os.path.basename(tok)
        if name in _SHELLS and i + 2 < len(tokens) and tokens[i + 1].startswith("-") \
                and "c" in tokens[i + 1].lstrip("-") and not tokens[i + 1].startswith("--"):
            why = _shell_refusal(tokens[i + 2], cwd=cwd, env=env, depth=depth + 1)
            if why:
                return why
            continue
        rest = tokens[i + 1:]
        if set(rest) & _HARMLESS:
            continue
        # <python> [-I -s ...] -m pip VERB
        k = 0
        while k < len(rest) and rest[k].startswith("-") and rest[k] not in ("-m", "-c"):
            k += 1
        if name.startswith("python") and rest[k:k + 2] == ["-m", "pip"]:
            j, verb = _verb(rest, k + 2)
            if verb in _PIP_VERBS and not _pip_target_is_temporary(
                    rest[j + 1:], _resolve(tok, env, cwd), lookup, python=True):
                return " ".join(tokens[i:])
            continue
        # pip VERB / pip3 VERB
        if re.fullmatch(r"pip(3(\.\d+)?)?", name):
            j, verb = _verb(rest, 0)
            if verb in _PIP_VERBS and not _pip_target_is_temporary(
                    rest[j + 1:], _resolve(tok, env, cwd), lookup, python=False):
                return " ".join(tokens[i:])
            continue
        # uv pip VERB / uv add / uv sync
        if name == "uv":
            j, verb = _verb(rest, 0)
            if verb == "pip":
                k, sub = _verb(rest, j + 1)
                if sub in _PIP_VERBS and not _uv_target_is_temporary(
                        rest[k + 1:], tok, env, cwd, lookup):
                    return " ".join(tokens[i:])
            elif verb in ("add", "sync") and not (
                    _under_tmp(_resolve(tok, env, cwd)) or _under_tmp(cwd or os.getcwd())):
                return " ".join(tokens[i:])
            continue
        if name in _CONDA_TOOLS:
            j, verb = _verb(rest, 0)
            if verb == "env":
                j, verb = _verb(rest, j + 1)
            if verb in _CONDA_VERBS and not _conda_target_is_temporary(
                    rest, _resolve(tok, env, cwd), lookup):
                return " ".join(tokens[i:])
            continue
        if name in _NODE_TOOLS:
            j, verb = _verb(rest, 0)
            if verb in _NODE_VERBS and not _node_target_is_temporary(
                    rest, _resolve(tok, env, cwd), cwd, lookup):
                return " ".join(tokens[i:])
            continue
    return None


#: Words before the program of a shell command: keywords, and wrappers that
#: run the rest (their own ``-x`` flags and a ``timeout`` duration skipped).
_SHELL_KEYWORDS = frozenset({"{", "}", "!", "if", "then", "elif", "else", "fi",
                             "while", "until", "do", "done", "time"})
_WRAPPERS = frozenset({"env", "exec", "command", "nice", "nohup", "timeout",
                       "sudo", "stdbuf", "ionice"})
_SEPARATORS = ";&|()\n"


def _shell_refusal(text: str, *, cwd, env, depth) -> "str | None":
    """Each simple command of a shell string, judged on its program word.

    Only the command position counts (``echo pip install x`` installs
    nothing, ``"$UV" pip install`` is not a bare pip). A command whose
    program or arguments are not literal (``$VAR``, a backquote) cannot be
    judged from the text and is left to the offline environment and the
    site-packages comparison."""
    try:
        lex = shlex.shlex(text, posix=True, punctuation_chars=_SEPARATORS)
        lex.whitespace = " \t\r"
        lex.whitespace_split = True
        words = list(lex)
    except ValueError:
        return None
    segment: list = []
    for word in words + [";"]:
        if word and set(word) <= set(_SEPARATORS):
            why = _segment_refusal(segment, cwd=cwd, env=env, depth=depth)
            if why:
                return why
            segment = []
        else:
            segment.append(word)
    return None


def _segment_refusal(words: list, *, cwd, env, depth) -> "str | None":
    k = 0
    while k < len(words):
        word = words[k]
        if word in _SHELL_KEYWORDS or re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*=.*", word):
            k += 1
        elif os.path.basename(word) in _WRAPPERS:
            k += 1
            while k < len(words) and (words[k].startswith("-")
                                      or re.fullmatch(r"[0-9.]+[smhd]?", words[k])):
                k += 1
        else:
            break
    command = words[k:]
    if not command or any("$" in w or "`" in w for w in command):
        return None
    name = os.path.basename(command[0])
    if name in _SHELLS:
        return refusal(command, cwd=cwd, env=env, depth=depth + 1)
    tool = (name.startswith("python") or name in ("uv",) or name in _CONDA_TOOLS
            or name in _NODE_TOOLS or re.fullmatch(r"pip(3(\.\d+)?)?", name))
    if not tool:
        return None
    return refusal(command, cwd=cwd, env=env, depth=depth + 1, first_only=True)


def _pip_target_is_temporary(args, program, env, *, python) -> bool:
    for opt in (("--target", "-t"), ("--prefix",), ("--root",)):
        where = _value(args, opt)
        if where is not None:
            return _under_tmp(where)
    if "--user" in args:
        base = env.get("PYTHONUSERBASE") or env.get("HOME")
        return _under_tmp(base)
    if python:
        return _interpreter_is_temporary(program)
    # A bare pip: a stand-in script, or the pip of a venv, lives in tmp.
    return _under_tmp(program)


def _uv_target_is_temporary(args, tok, env, cwd, lookup) -> bool:
    if "--system" in args:
        return False
    for opt in (("--target",), ("--prefix",)):
        where = _value(args, opt)
        if where is not None:
            return _under_tmp(where)
    python = _value(args, ("--python", "-p"))
    if python:
        return _interpreter_is_temporary(python)
    if _under_tmp(_resolve(tok, env, cwd)):
        return True
    return _under_tmp(lookup.get("VIRTUAL_ENV")) or _under_tmp(
        os.path.join(cwd or os.getcwd(), ".venv"))


def _conda_target_is_temporary(args, program, env) -> bool:
    if _under_tmp(program):
        return True                      # a stand-in micromamba
    prefix = _value(args, ("-p", "--prefix"))
    if prefix is not None:
        return _under_tmp(prefix)
    if _value(args, ("-n", "--name")) is not None:
        return _under_tmp(env.get("MAMBA_ROOT_PREFIX") or env.get("CONDA_ENVS_PATH"))
    return _under_tmp(env.get("CONDA_PREFIX"))


def _node_target_is_temporary(args, program, cwd, env) -> bool:
    if _under_tmp(program):
        return True
    prefix = _value(args, ("--prefix", "--cwd", "-C", "--dir"))
    if "-g" in args or "--global" in args:
        return _under_tmp(prefix or env.get("npm_config_prefix")
                          or env.get("NPM_CONFIG_PREFIX") or env.get("BUN_INSTALL"))
    return _under_tmp(prefix or cwd or os.getcwd())


# --------------------------------------------------------------------------
# recording and the wrappers
# --------------------------------------------------------------------------

def _record(what: str) -> None:
    import traceback
    frames = [f for f in traceback.extract_stack()[:-3]
              if (os.sep + "delfin" + os.sep in f.filename
                  or os.path.basename(f.filename).startswith("test_"))
              and not f.filename.endswith("hermetic_install_guard.py")]
    where = " <- ".join(f"{os.path.basename(f.filename)}:{f.lineno} {f.name}"
                        for f in reversed(frames[-4:]))
    with _LOCK:
        _TRIPS.append(f"{what[:300]}  [at {where}]" if where else what[:300])


def take_trips() -> list:
    with _LOCK:
        out = list(_TRIPS)
        _TRIPS.clear()
    return out


def _check(argv, cwd=None, env=None) -> None:
    why = refusal(argv, cwd=os.fsdecode(cwd) if cwd else None, env=env)
    if why:
        _record(f"package install into a real environment: {why}")
        raise HermeticInstallRefused(
            "test guard: a package install outside a temporary directory "
            f"was refused: {why[:200]}")


def _execute_child(self, args, executable, *rest, **kw):
    # positional order (3.11-3.13): preexec_fn, close_fds, pass_fds, cwd, env, ...
    cwd = rest[3] if len(rest) > 3 else kw.get("cwd")
    env = rest[4] if len(rest) > 4 else kw.get("env")
    _check(args, cwd, env)
    return _STATE["originals"]["_execute_child"](self, args, executable, *rest, **kw)


def _wrap_exec(key):
    original = _STATE["originals"][key]

    def wrapper(path, args, *rest, **kw):
        env = rest[0] if (key == "execve" and rest) else kw.get("env")
        _check([path] + list(args or [])[1:], None, env)
        return original(path, args, *rest, **kw)
    wrapper.__name__ = getattr(original, "__name__", key)
    return wrapper


def _system(command):
    _check(os.fsdecode(command))
    return _STATE["originals"]["system"](command)


# --------------------------------------------------------------------------
# the measurement: did the suite interpreter's environment change?
# --------------------------------------------------------------------------

def watched_dirs() -> list:
    out = []
    for key in ("purelib", "platlib"):
        out.append(sysconfig.get_paths()[key])
    try:
        out.extend(site.getsitepackages())
    except AttributeError:
        pass
    out.append(os.path.join(sys.prefix, "conda-meta"))
    seen, keep = set(), []
    for d in out:
        real = os.path.realpath(d)
        if real not in seen and os.path.isdir(real):
            seen.add(real)
            keep.append(real)
    return keep


def _listing(directory: str) -> frozenset:
    try:
        return frozenset(n for n in os.listdir(directory) if n != "__pycache__")
    except OSError:
        return frozenset()


def _mtime(directory: str) -> int:
    try:
        return os.stat(directory).st_mtime_ns
    except OSError:
        return -1


def snapshot() -> None:
    _STATE["watched"] = {d: (_mtime(d), _listing(d)) for d in watched_dirs()}


def changes() -> list:
    """What appeared in or left the watched directories since the last
    call; the baseline moves on, so one change fails one test."""
    out = []
    for d, (mtime, names) in list(_STATE["watched"].items()):
        now = _mtime(d)
        if now == mtime:
            continue
        current = _listing(d)
        added, gone = sorted(current - names), sorted(names - current)
        _STATE["watched"][d] = (now, current)
        if added or gone:
            out.append(f"{d}: added {added[:12]}{' ...' if len(added) > 12 else ''}"
                       f" removed {gone[:12]}{' ...' if len(gone) > 12 else ''}")
    return out


# --------------------------------------------------------------------------
# install / uninstall
# --------------------------------------------------------------------------

def install() -> None:
    if _STATE["installed"]:
        return
    _STATE["tmp_roots"] = _tmp_roots()
    saved = {}
    for name, value in OFFLINE_ENV.items():
        if name not in os.environ:
            saved[name] = None
            os.environ[name] = value
    _STATE["saved_env"] = saved
    o = _STATE["originals"]
    o["_execute_child"] = subprocess.Popen._execute_child
    subprocess.Popen._execute_child = _execute_child
    for key in ("execv", "execve"):
        o[key] = getattr(os, key)
        setattr(os, key, _wrap_exec(key))
    o["system"] = os.system
    os.system = _system
    snapshot()
    _STATE["installed"] = True


def uninstall() -> None:
    if not _STATE["installed"]:
        return
    o = _STATE["originals"]
    subprocess.Popen._execute_child = o.pop("_execute_child")
    for key in ("execv", "execve"):
        setattr(os, key, o.pop(key))
    os.system = o.pop("system")
    for name in _STATE["saved_env"]:
        os.environ.pop(name, None)
    _STATE["saved_env"] = {}
    _STATE["installed"] = False
