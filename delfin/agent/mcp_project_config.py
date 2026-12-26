"""Project config files a package runner reads from its working directory.

An MCP server's process inherits DELFIN's working directory. npm, pnpm,
yarn and bun read ``.npmrc`` (and their own files) there and in its
parents; ``uv run`` reads ``uv.toml`` and ``pyproject.toml``. A file there
can name another registry, a proxy, a CA or a script shell, so a launch
the preflight read as ``npm:good@1.0.0`` would fetch from somewhere else.

Each file is read whole, as the runner reads it, and judged by what it
holds rather than by line patterns:

* ``.npmrc`` and ``.yarnrc`` (ini-style): every key must be on a short
  list of keys that change no fetch; any other key, a section header
  (read as a key), or a key the list cannot recognise (``${}``, spelled
  oddly) is a finding.
* ``.yarnrc.yml``: every line must be a plain top-level ``key: value``
  with a listed key; flow style, anchors, quoted or nested keys are
  findings (no YAML parser is a dependency, and this needs none).
* ``pnpm-workspace.yaml``: only the ``packages`` list; ``package.json``:
  a ``packageManager`` (which corepack and pnpm fetch) must be an exact
  ``name@x.y.z[+sha...]``.
* ``bunfig.toml``, ``uv.toml``, ``pyproject.toml``: parsed with
  ``tomllib``. bunfig is held to a short list of keys; uv files are
  checked for the settings that move a fetch.

A file that cannot be read, is larger than :data:`MAX_BYTES`, or does not
parse is a finding too: the check cannot say it is harmless.

The home directory (compared as real paths) and everything above it are
the person's own config and are not read; with no absolute ``HOME`` the
walk goes to ``/``. uv documents that tool commands (``uvx``, ``uv tool
run``) ignore project config, so the uv files are read for ``uv run``
only.
"""
from __future__ import annotations

import json
import os
import re
from typing import Optional

try:  # stdlib from 3.11
    import tomllib
except ImportError:  # pragma: no cover - 3.10 without tomllib
    try:
        import tomli as tomllib  # type: ignore[no-redef]
    except ImportError:
        tomllib = None  # a TOML file present is then a finding (cannot parse)

MAX_BYTES = 1 << 20

#: npm/pnpm keys that change neither where a package comes from nor what
#: runs with it. Per-host credentials (``//host/:_authToken``) only answer
#: the host they name.
NPMRC_KEYS = frozenset({
    "loglevel", "fund", "audit", "progress", "color", "update-notifier",
    "save", "save-exact", "save-prefix", "engine-strict", "package-lock",
    "legacy-peer-deps", "auto-install-peers", "strict-peer-dependencies",
    "shamefully-hoist", "node-linker", "lockfile", "prefer-frozen-lockfile",
    "ignore-scripts", "hoist-pattern", "public-hoist-pattern",
    "git-tag-version", "sign-git-tag", "message", "unicode"})
_HOST_CREDENTIAL = re.compile(
    r"^//[^\s=]+:(_authtoken|_auth|username|_password|email|always-auth)$")
YARNRC_KEYS = frozenset({"lastupdatecheck", "disable-self-update-check",
                         "save-prefix", "ignore-scripts"})
YARNRC_YML_KEYS = frozenset({
    "nodeLinker", "enableTelemetry", "enableGlobalCache", "compressionLevel",
    "enableProgressBars", "enableColors", "enableInlineBuilds",
    "enableMessageNames", "pnpMode", "nmMode", "nmHoistingLimits",
    "enableScripts", "defaultSemverRangePrefix", "preferInteractive"})
BUNFIG_KEYS = frozenset({"telemetry", "logLevel", "test"})
BUNFIG_INSTALL_KEYS = frozenset({
    "exact", "frozenLockfile", "production", "optional", "dev", "peer",
    "saveTextLockfile", "auto", "linker", "dryRun"})
#: uv settings (top level of ``uv.toml``, ``[tool.uv]`` of pyproject) that
#: change where packages come from, which packages, or what bytes count.
UV_FETCH_KEYS = frozenset({
    "index", "index-url", "extra-index-url", "find-links", "no-index",
    "index-strategy", "keyring-provider", "allow-insecure-host",
    "python-install-mirror", "pypy-install-mirror",
    "python-downloads-json-url", "sources", "pip", "override-dependencies",
    "constraint-dependencies", "build-constraint-dependencies",
    "dependency-metadata", "offline", "cache-dir", "extra-build-dependencies",
    "extra-build-variables", "no-sources",
    # members' own settings ([[tool.uv.index]], sources) are not read here
    "workspace"})


def finding(family: str, cwd: Optional[str], *, uv_project: bool = False
            ) -> str:
    """Why a project config file moves this runner family's fetch, or "".

    ``family`` is ``npm``, ``yarn``, ``bun`` or ``uv``; ``uv_project``
    says the launch is ``uv run`` (tool commands read no project config).
    The file is named relative to ``cwd``, never by its absolute path.
    """
    readers = _READERS.get(family, ())
    if family == "uv" and not uv_project:
        readers = ()
    if not cwd or not readers:
        return ""
    start = os.path.realpath(cwd)
    home = home_dir()
    here = start
    while here != home:
        for name, judge in readers:
            path = os.path.join(here, name)
            why = _judged(path, judge)
            if why:
                return f"the project config {os.path.relpath(path, start)} {why}"
        parent = os.path.dirname(here)
        if parent == here:
            break
        here = parent
    return ""


def home_dir() -> Optional[str]:
    """The real path where the person's own config starts, or None (scan
    to ``/``) for an unset-and-unknown, empty or relative ``HOME``."""
    home = os.environ.get("HOME")
    if home is None:
        home = os.path.expanduser("~")
        home = "" if home == "~" else home
    if not home or not os.path.isabs(home):
        return None
    return os.path.realpath(home)


def _judged(path: str, judge) -> str:
    try:
        with open(path, "rb") as fh:
            data = fh.read(MAX_BYTES + 1)
    except (FileNotFoundError, NotADirectoryError):  # absent: nothing read there
        return ""
    except OSError as exc:  # present but unreadable: not known harmless
        return f"cannot be read ({type(exc).__name__})"
    if len(data) > MAX_BYTES:
        return f"is larger than {MAX_BYTES} bytes"
    text = data.decode("utf-8", errors="replace")
    if text.startswith("\ufeff"):
        text = text[1:]
    return judge(text)


def _lines(text: str):
    for line in re.split(r"[\r\n]+", text):
        line = line.strip()
        if line and line[0] not in ";#":
            yield line


def _npmrc(text: str) -> str:
    for line in _lines(text):
        key = line.partition("=")[0].strip()
        if len(key) >= 2 and key[0] == key[-1] and key[0] in "\"'":
            key = key[1:-1]
        low = key.lower()
        if low not in NPMRC_KEYS and not _HOST_CREDENTIAL.match(low):
            return f"sets '{_name(key)}', a key not known to leave the fetch alone"
    return ""


def _yarnrc(text: str) -> str:
    for line in _lines(text):
        key = line.split(None, 1)[0].strip("\"'").lower()
        if key not in YARNRC_KEYS:
            return f"sets '{_name(key)}', a key not known to leave the fetch alone"
    return ""


_YML_LINE = re.compile(r"^([A-Za-z][A-Za-z0-9]*):(?:[ \t]+([^\s{\[&*!|>].*))?$")


def _yarnrc_yml(text: str) -> str:
    for raw in re.split(r"[\r\n]+", text):
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        m = _YML_LINE.match(raw.rstrip())
        if not m or m.group(1) not in YARNRC_YML_KEYS:
            return ("holds a line other than a listed top-level "
                    "'key: value'")
    return ""


#: ``packages:`` and its list items; anything else in the file (pnpm
#: reads settings there, a registry among them) is a finding.
_PNPM_WS_LINE = re.compile(
    r"""^(packages:\s*(\[\s*\])?|"""
    r"""\s+-\s+("[^"]*"|'[^']*'|[^\s"'{}\[\]&*!|>#][^\s#]*))$""")


def _pnpm_workspace(text: str) -> str:
    for raw in re.split(r"[\r\n]+", text):
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        if not _PNPM_WS_LINE.match(raw.rstrip()):
            return "holds a setting other than the 'packages' list"
    return ""


#: ``name@x.y.z`` with an optional ``+sha<N>.<hex>``: the form corepack
#: fetches from the registry; a URL or a range is a finding.
_PACKAGE_MANAGER = re.compile(
    r"^(npm|pnpm|yarn)@\d+\.\d+\.\d+(-[0-9A-Za-z.-]+)?"
    r"(\+sha(1|224|256|384|512)\.[0-9a-f]+)?$")


def _package_json(text: str) -> str:
    try:
        doc = json.loads(text)
    except ValueError:
        return "does not parse as JSON"
    value = doc.get("packageManager") if isinstance(doc, dict) else None
    if value is None or (isinstance(value, str)
                         and _PACKAGE_MANAGER.match(value)):
        return ""
    return "names a 'packageManager' corepack would fetch from elsewhere"


def _toml(text: str):
    if tomllib is None:
        return None
    try:
        return tomllib.loads(text)
    except (ValueError, RecursionError):  # TOMLDecodeError is a ValueError
        return None


def _bunfig(text: str) -> str:
    doc = _toml(text)
    if doc is None:
        return "does not parse as TOML"
    for key, value in doc.items():
        if key == "install" and isinstance(value, dict):
            extra = sorted(set(value) - BUNFIG_INSTALL_KEYS)
            if extra:
                return f"sets 'install.{_name(extra[0])}'"
        elif key not in BUNFIG_KEYS:
            return f"sets '{_name(key)}'"
    return ""


def _uv_settings(doc: dict, prefix: str) -> str:
    hit = sorted(set(doc) & UV_FETCH_KEYS)
    return f"sets '{prefix}{hit[0]}'" if hit else ""


def _uv_toml(text: str) -> str:
    doc = _toml(text)
    return "does not parse as TOML" if doc is None else _uv_settings(doc, "")


def _pyproject(text: str) -> str:
    doc = _toml(text)
    if doc is None:
        return "does not parse as TOML"
    tool = doc.get("tool")
    uv = tool.get("uv") if isinstance(tool, dict) else None
    return _uv_settings(uv, "tool.uv.") if isinstance(uv, dict) else ""


def _name(key: str) -> str:
    """The key for a reason text: name characters only, at most 40."""
    m = re.match(r"^[@A-Za-z0-9_.-]{1,40}", str(key))
    return m.group(0) if m else "?"


_NPMRC = (".npmrc", _npmrc)
_PACKAGE_JSON = ("package.json", _package_json)
_READERS = {
    "npm": (_NPMRC,),
    "pnpm": (_NPMRC, ("pnpm-workspace.yaml", _pnpm_workspace),
             _PACKAGE_JSON),
    "yarn": ((".yarnrc.yml", _yarnrc_yml), (".yarnrc", _yarnrc), _NPMRC,
             _PACKAGE_JSON),
    "bun": (("bunfig.toml", _bunfig), _NPMRC),
    "uv": (("uv.toml", _uv_toml), ("pyproject.toml", _pyproject)),
}

__all__ = ["finding", "home_dir", "MAX_BYTES"]
