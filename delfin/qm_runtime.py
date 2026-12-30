from __future__ import annotations

import os
import shlex
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from shutil import which
from typing import Iterable, Mapping, Optional, Sequence

from delfin.common.logging import get_logger
from delfin.system_tools import discover_system_tool_candidates

logger = get_logger(__name__)


@dataclass(frozen=True)
class ToolSpec:
    name: str
    env_vars: tuple[str, ...] = ()
    which_targets: tuple[str, ...] = ()
    aliases: tuple[str, ...] = ()
    prefer_qm_tools: bool = True
    locator_command: Optional[str] = None
    system_dirs: tuple[str, ...] = ()
    module_patterns: tuple[str, ...] = ()
    module_env_hints: tuple[str, ...] = ()


@dataclass(frozen=True)
class ResolvedTool:
    requested_name: str
    canonical_name: str
    path: str
    source: str


_TOOL_SPECS: tuple[ToolSpec, ...] = (
    ToolSpec(
        name="orca",
        env_vars=("ORCA_BINARY", "ORCA_PATH"),
        which_targets=("orca", "orca.exe"),
        aliases=("orca.exe",),
        prefer_qm_tools=False,
        locator_command="orca_locate",
        system_dirs=("/opt/orca", "/opt/bwhpc/common/chem/orca"),
        module_patterns=("chem/orca", "orca"),
        module_env_hints=("ORCA_BIN_DIR", "ORCA_PATH", "ORCA_HOME", "EBROOTORCA"),
    ),
    ToolSpec(
        name="gaussian",
        which_targets=("g16", "g09", "gaussian"),
        aliases=("g16", "g09"),
        prefer_qm_tools=False,
        system_dirs=("/opt/bwhpc/common/chem/gaussian",),
        module_patterns=("chem/gaussian", "gaussian"),
        module_env_hints=("g16root", "GAUSSIAN_HOME", "GAUSSIAN_ROOT"),
    ),
    ToolSpec(
        name="turbomole",
        env_vars=("TURBODIR", "TURBOMOLE_HOME", "TURBOMOLE_ROOT"),
        which_targets=("ridft", "dscf", "define"),
        aliases=("ridft", "dscf", "define"),
        prefer_qm_tools=False,
        system_dirs=("/opt/bwhpc/common/chem/turbomole",),
        module_patterns=("chem/turbomole", "turbomole"),
        module_env_hints=("TURBODIR", "TURBOMOLE_HOME", "TURBOMOLE_ROOT"),
    ),
    ToolSpec(
        name="xtb",
        which_targets=("xtb",),
        aliases=("gfnxtb",),
        system_dirs=("/opt/bwhpc/common/chem/xtb", "/opt/bwhpc/common/chem/crest"),
        module_patterns=("chem/xtb", "xtb"),
        module_env_hints=("XTBHOME", "XTBPATH", "EBROOTXTB"),
    ),
    ToolSpec(
        name="crest",
        which_targets=("crest",),
        system_dirs=("/opt/bwhpc/common/chem/crest", "/opt/bwhpc/common/chem/xtb"),
        module_patterns=("chem/crest", "crest"),
        module_env_hints=("CREST_HOME", "CREST_PATH", "EBROOTCREST"),
    ),
    ToolSpec(
        name="censo",
        which_targets=("censo",),
        prefer_qm_tools=False,
    ),
    ToolSpec(
        name="anmr",
        which_targets=("anmr",),
        prefer_qm_tools=False,
    ),
    ToolSpec(
        name="c2anmr",
        which_targets=("c2anmr",),
        prefer_qm_tools=False,
    ),
    ToolSpec(
        name="nmrplot",
        which_targets=("nmrplot", "nmrplot.py"),
        aliases=("nmrplot.py",),
        prefer_qm_tools=False,
    ),
    ToolSpec(
        name="std2",
        which_targets=("std2",),
        system_dirs=("/opt/bwhpc/common/chem/stda", "/opt/bwhpc/common/chem/xtb"),
        module_patterns=("chem/stda", "stda", "chem/std2", "std2"),
        module_env_hints=("STD2HOME", "STDAHOME"),
    ),
    ToolSpec(
        name="stda",
        which_targets=("stda",),
        system_dirs=("/opt/bwhpc/common/chem/stda", "/opt/bwhpc/common/chem/xtb"),
        module_patterns=("chem/stda", "stda"),
        module_env_hints=("STDAHOME",),
    ),
    ToolSpec(
        name="xtb4stda",
        which_targets=("xtb4stda",),
        system_dirs=("/opt/bwhpc/common/chem/stda", "/opt/bwhpc/common/chem/xtb"),
        module_patterns=("chem/stda", "stda", "chem/xtb4stda", "xtb4stda"),
        module_env_hints=("XTB4STDAHOME", "STDAHOME"),
    ),
    ToolSpec(
        name="dftb+",
        which_targets=("dftb+",),
        aliases=("dftbplus",),
        system_dirs=("/opt/bwhpc/common/chem/dftbplus",),
        module_patterns=("chem/dftbplus", "dftbplus", "dftb+"),
        module_env_hints=("DFTBPLUS_ROOT", "EBROOTDFTBPLUS"),
    ),
    ToolSpec(name="gnrs", which_targets=("gnrs",), aliases=("genarris",), prefer_qm_tools=False),
)

from delfin.tools.bio.environments import RECIPES as _BIO_RECIPES
_TOOL_SPECS += tuple(ToolSpec(name=command, which_targets=(command,), prefer_qm_tools=False,
                            module_patterns=(item.name, "bio/" + item.name, "chem/" + item.name),
                            module_env_hints=("EBROOT" + item.name.upper(), item.name.upper() + "_HOME"))
                     for item in _BIO_RECIPES.values() for command in item.commands)

_SPEC_BY_CANONICAL = {spec.name: spec for spec in _TOOL_SPECS}
_ALIAS_TO_CANONICAL = {
    alias: spec.name for spec in _TOOL_SPECS for alias in (spec.name,) + spec.aliases
}
_XTB4STDA_RUNTIME_FILES: tuple[str, ...] = (
    ".xtb4stdarc",
    ".param_stda1.xtb",
    ".param_stda2.xtb",
)
_SETTINGS_SELECTABLE_TOOL_NAMES: tuple[str, ...] = tuple(
    spec.name for spec in _TOOL_SPECS if spec.name not in {"orca", "gnrs"}
)


def get_packaged_qm_tools_root() -> Path:
    """The copy that ships with DELFIN."""
    return (Path(__file__).resolve().parent / "qm_tools").resolve()


def get_user_qm_tools_root() -> Path:
    """The copy the dashboard's install buttons write into."""
    return (Path.home() / ".delfin" / "qm_tools").resolve()


def get_qm_tools_root() -> Path:
    """Where a tool is installed to, which must be where it is looked for.

    It was neither, reliably. The Settings tab installs into the user's own
    copy, the Submit tab's install button and the agent's installer write into
    the packaged one, and this function answered "the packaged one" unless a
    setting had been saved. So a user pressed Install, the tools landed in
    ~/.delfin/qm_tools, and every one of them was then reported missing --
    measured on a real machine, with dftb+, stda and xtb4stda all present on
    disk and all reported absent.

    An explicit choice still wins; otherwise the user's own copy is preferred
    when it holds anything, because that is where the installers put things.
    """
    env_root = os.environ.get("DELFIN_QM_TOOLS_ROOT") or os.environ.get("DELFIN_QM_ROOT")
    if env_root:
        return Path(env_root).expanduser().resolve()
    user_root = get_user_qm_tools_root()
    try:
        if any((user_root / "bin").iterdir()):
            return user_root
    except OSError:
        pass
    return get_packaged_qm_tools_root()


def iter_qm_tools_bin_dirs() -> tuple:
    """Every tool directory worth looking in, the chosen one first.

    Both are searched, because a tool installed into either is installed. The
    alternative -- one of them winning and the other being invisible -- is
    what made an installed tool read as missing.
    """
    seen, out = set(), []
    for root in (get_qm_tools_root(), get_user_qm_tools_root(),
                 get_packaged_qm_tools_root()):
        candidate = root / "bin"
        key = str(candidate)
        if key in seen:
            continue
        seen.add(key)
        out.append(candidate)
    return tuple(out)


def get_qm_tools_bin_dir() -> Path:
    return get_qm_tools_root() / "bin"


def _tools_root(kind: str, env_key: str) -> Path:
    """The directory for one family of tools, chosen the way qm_tools is.

    An explicit setting wins; otherwise the user's own copy is preferred once
    it holds anything, because that is where the install buttons put things,
    and the packaged copy stands behind it.  Written once and used three
    times, because three roots that each decide for themselves is how a tool
    ends up installed where nothing looks for it.
    """
    env_root = os.environ.get(env_key)
    if env_root:
        return Path(env_root).expanduser().resolve()
    user_root = (Path.home() / ".delfin" / kind).resolve()
    try:
        if any((user_root / "bin").iterdir()):
            return user_root
    except OSError:
        pass
    return (Path(__file__).resolve().parent / kind).resolve()


def _tools_bin_dirs(kind: str, env_key: str) -> tuple:
    """Both copies, the chosen one first: a tool in either is installed."""
    seen, out = set(), []
    roots = [_tools_root(kind, env_key),
             (Path.home() / ".delfin" / kind).resolve(),
             (Path(__file__).resolve().parent / kind).resolve()]
    for root in roots:
        candidate = root / "bin"
        if str(candidate) in seen:
            continue
        seen.add(str(candidate))
        out.append(candidate)
    return tuple(out)


def get_csp_tools_root() -> Path:
    return _tools_root("csp_tools", "DELFIN_CSP_TOOLS_ROOT")


def get_csp_tools_bin_dir() -> Path:
    return get_csp_tools_root() / "bin"


def iter_csp_tools_bin_dirs() -> tuple:
    return _tools_bin_dirs("csp_tools", "DELFIN_CSP_TOOLS_ROOT")


def get_mlp_tools_root() -> Path:
    return _tools_root("mlp_tools", "DELFIN_MLP_TOOLS_ROOT")


def get_mlp_tools_bin_dir() -> Path:
    return get_mlp_tools_root() / "bin"


def iter_mlp_tools_bin_dirs() -> tuple:
    return _tools_bin_dirs("mlp_tools", "DELFIN_MLP_TOOLS_ROOT")


_CSP_TOOL_NAMES = frozenset({"gnrs", "genarris"})


def get_xtb4stda_runtime_root(*, env: Optional[Mapping[str, str]] = None) -> Path:
    env_map = env if env is not None else os.environ
    configured = env_map.get("XTB4STDAHOME")
    if configured:
        return Path(configured).expanduser()
    return get_qm_tools_root() / "share" / "xtb4stda"


def get_xtb4stda_runtime_status(
    *,
    env: Optional[Mapping[str, str]] = None,
) -> tuple[Path, list[str]]:
    runtime_root = get_xtb4stda_runtime_root(env=env)
    missing = [
        filename
        for filename in _XTB4STDA_RUNTIME_FILES
        if not (runtime_root / filename).is_file()
    ]
    return runtime_root, missing


def canonical_tool_name(name: str) -> str:
    normalized = str(name or "").strip()
    if not normalized:
        raise ValueError("Tool name must not be empty")
    return _ALIAS_TO_CANONICAL.get(normalized, normalized)


def binary_env_var_name(name: str) -> str:
    canonical = canonical_tool_name(name)
    return f"DELFIN_{canonical.upper().replace('+', 'PLUS').replace('-', '_')}_BINARY"


def settings_selectable_tools() -> tuple[str, ...]:
    return _SETTINGS_SELECTABLE_TOOL_NAMES


def supported_qm_tools() -> list[str]:
    names = [spec.name for spec in _TOOL_SPECS]
    bin_dir = get_qm_tools_bin_dir()
    if bin_dir.is_dir():
        for entry in sorted(bin_dir.iterdir(), key=lambda item: item.name):
            if not entry.is_file() or not os.access(entry, os.X_OK):
                continue
            if entry.name not in names:
                names.append(entry.name)
    return names


def _validate_candidate(candidate: str) -> Optional[str]:
    if not candidate:
        return None
    expanded = Path(candidate.strip()).expanduser()
    if not expanded.is_file():
        return None
    if not os.access(expanded, os.X_OK):
        return None
    # Resolving a venv's Python symlink selects the base environment instead.
    if expanded.name.startswith('python') and (expanded.parent.parent / 'pyvenv.cfg').is_file():
        return str(expanded.absolute())
    return str(expanded.resolve())


def _candidate_variants(candidate: str, spec: ToolSpec) -> Iterable[str]:
    text = str(candidate or "").strip()
    if not text:
        return

    expanded = Path(text).expanduser()
    if expanded.is_dir():
        seen: set[str] = set()
        for target in spec.which_targets or (spec.name,):
            combined = str(expanded / target)
            if combined in seen:
                continue
            seen.add(combined)
            yield combined
        return

    yield text


def _iter_locator_candidates(locator: str) -> Iterable[str]:
    locator_path = which(locator)
    if not locator_path:
        return
    try:
        result = subprocess.run([locator_path], check=False, capture_output=True, text=True)
    except Exception as exc:  # noqa: BLE001
        logger.debug("Failed to query %s: %s", locator, exc)
        return
    if result.returncode != 0:
        logger.debug("%s returned non-zero exit status %s", locator, result.returncode)
        return
    for line in result.stdout.splitlines():
        stripped = line.strip()
        if stripped:
            yield stripped


def active_env_bin_dir() -> Path:
    """The running interpreter's own ``bin`` directory.

    The resolver searches it for every tool, after the explicit settings and
    before PATH, so a tool installed into the same environment as DELFIN is
    found without a PATH entry. One function, so that both the search and
    its description (``where_tool_is_looked_for``) name the same place, and
    so that a test can replace the place with one of its own.
    """
    return Path(sys.executable).resolve().parent


def _iter_tool_candidates(spec: ToolSpec) -> Iterable[tuple[str, str]]:
    if spec.name in _CSP_TOOL_NAMES or any(a in _CSP_TOOL_NAMES for a in spec.aliases):
        for csp_dir in iter_csp_tools_bin_dirs():
            csp_bin = csp_dir / spec.name
            if csp_bin.exists():
                yield str(csp_bin), "csp_tools"

    if spec.prefer_qm_tools:
        for bin_dir in iter_qm_tools_bin_dirs():
            local_candidate = bin_dir / spec.name
            if local_candidate.exists():
                yield str(local_candidate), "qm_tools"

    generic_env_key = f"DELFIN_{spec.name.upper().replace('+', 'PLUS').replace('-', '_')}_BINARY"
    for key in (generic_env_key,) + spec.env_vars:
        value = os.environ.get(key)
        if value:
            for candidate in _candidate_variants(value, spec):
                yield candidate, f"env:{key}"

    active_bin_dir = active_env_bin_dir()
    for target in spec.which_targets or (spec.name,):
        active_candidate = active_bin_dir / target
        if active_candidate.exists():
            yield str(active_candidate), "active_env"

    for target in spec.which_targets:
        located = which(target)
        if located:
            yield located, "PATH"

    if spec.locator_command:
        for candidate in _iter_locator_candidates(spec.locator_command):
            yield candidate, spec.locator_command

    for candidate in discover_system_tool_candidates(
        spec.which_targets or (spec.name,),
        base_dirs=spec.system_dirs,
        module_patterns=spec.module_patterns,
        module_env_hints=spec.module_env_hints,
    ):
        source = candidate.source
        if source == "module" and candidate.module_name:
            source = f"module:{candidate.module_name}"
        yield candidate.path, source

    if not spec.prefer_qm_tools:
        from delfin.tools.bio.environments import RECIPES, prefix
        for item in RECIPES.values():
            if spec.name in item.commands:
                candidate = prefix(item) / "bin" / spec.name
                if candidate.is_file():
                    yield str(candidate), "bio_tools"
        for bin_dir in iter_qm_tools_bin_dirs():
            local_candidate = bin_dir / spec.name
            if local_candidate.exists():
                yield str(local_candidate), "qm_tools"


def _generic_tool_spec(name: str) -> ToolSpec:
    return ToolSpec(name=name, which_targets=(name,))


def resolve_tool(name: str) -> Optional[ResolvedTool]:
    """The tool lookup, walked once per found tool and environment.

    Every finder (orca.py, dashboard/saddle.py, dashboard/gfn_optimize.py,
    and the direct callers tadf_xtb, xtb_crest, hyperpol, backend_slurm,
    runtime_setup, calculators) walks this one function, so the candidate
    chain — qm_tools dirs, env overrides, the venv bin, PATH, the locator,
    and at the very end the login-shell module probe — is paid once per
    found tool, not once per finder.  The answer is keyed on the PATH,
    HOME, tool env vars and DELFIN_* overrides it was found under; a
    change to any of them asks again (``_resolver_env_key``).

    Only a found tool is kept, and only while its file is still there.
    A "not found" is never cached: an install inside the running process
    (installer.py, the dashboard's xtb install, a qm_tools setup) puts the
    tool where the chain looks without changing the environment, and the
    next ask has to see it.  A repeated miss stays cheap because the
    expensive stage, the module probe, keeps its own cache in
    system_tools.

    An explicit path stays outside the cache: it is user input pointing
    at a file that may exist by the time of a later ask.
    """
    direct_candidate = _validate_candidate(str(name))
    if direct_candidate:
        return ResolvedTool(
            requested_name=name,
            canonical_name=Path(direct_candidate).name,
            path=direct_candidate,
            source="explicit",
        )
    key = (name, _resolver_env_key())
    cached = _RESOLVED_TOOLS.get(key)
    if cached is not None and _validate_candidate(cached.path):
        return cached
    resolved = _walk_tool_candidates(name)
    if resolved is not None:
        _RESOLVED_TOOLS[key] = resolved
    else:
        _RESOLVED_TOOLS.pop(key, None)
    return resolved


# Environment variables the candidate chain reads besides the DELFIN_*
# family: a change to any of them makes a cached answer stale.
_RESOLVER_ENV_VARS = frozenset(
    {"PATH", "HOME", "MODULEPATH", "LOADEDMODULES"}
    | {key for spec in _TOOL_SPECS for key in spec.env_vars}
    | {key for spec in _TOOL_SPECS for key in spec.module_env_hints}
)

# Found tools per (requested name, environment key).
_RESOLVED_TOOLS: dict[tuple[str, tuple[tuple[str, str], ...]], ResolvedTool] = {}


def _resolver_env_key() -> tuple[tuple[str, str], ...]:
    """The part of the environment a lookup depends on, as a cache key.

    A process whose PATH, HOME, tool env vars or DELFIN_* overrides change
    (a test's monkeypatch, a shell that loads a module, a dashboard that
    re-points a tool) asks afresh instead of inheriting an answer that was
    true for a different environment.
    """
    return tuple(sorted(
        (key, value) for key, value in os.environ.items()
        if key in _RESOLVER_ENV_VARS or key.startswith("DELFIN_")
    ))


def _walk_tool_candidates(name: str) -> Optional[ResolvedTool]:
    """The canonical-name core of resolve_tool: one walk of the chain."""
    canonical = canonical_tool_name(name)
    spec = _SPEC_BY_CANONICAL.get(canonical, _generic_tool_spec(canonical))
    for candidate, source in _iter_tool_candidates(spec):
        valid = _validate_candidate(candidate)
        if valid:
            return ResolvedTool(
                requested_name=name,
                canonical_name=canonical,
                path=valid,
                source=source,
            )
        logger.debug("Discarding invalid %s candidate path: %r", canonical, candidate)
    return None


def find_tool_executable(name: str) -> Optional[str]:
    resolved = resolve_tool(name)
    return resolved.path if resolved else None


def clear_resolver_cache() -> None:
    """Forget every cached tool lookup.

    Call when something the resolver walks changes without the
    environment changing — ``apply_runtime_environment`` re-pointing a
    tool, or a test that patches the resolver's inputs.
    """
    _RESOLVED_TOOLS.clear()


def discover_tool_installations(name: str) -> list[ResolvedTool]:
    canonical = canonical_tool_name(name)
    spec = _SPEC_BY_CANONICAL.get(canonical, _generic_tool_spec(canonical))
    results: list[ResolvedTool] = []
    seen_paths: set[str] = set()
    for candidate, source in _iter_tool_candidates(spec):
        valid = _validate_candidate(candidate)
        if not valid or valid in seen_paths:
            continue
        seen_paths.add(valid)
        results.append(
            ResolvedTool(
                requested_name=name,
                canonical_name=canonical,
                path=valid,
                source=source,
            )
        )
    return results


def where_tool_is_looked_for(name: str) -> list[str]:
    """The places ``resolve_tool`` tries for *name*, in its order.

    Read from the same ToolSpec ``_iter_tool_candidates`` walks, so a
    "not found" can name what was searched instead of only saying it was
    not there.  Places, not results: nothing is probed.
    """
    canonical = canonical_tool_name(name)
    spec = _SPEC_BY_CANONICAL.get(canonical, _generic_tool_spec(canonical))
    targets = spec.which_targets or (spec.name,)
    qm_bins = [str(d) for d in iter_qm_tools_bin_dirs()]
    places: list[str] = []
    if spec.prefer_qm_tools:
        places += qm_bins
    places += ["$" + binary_env_var_name(spec.name)] + ["$" + k for k in spec.env_vars]
    places.append(str(active_env_bin_dir()))
    places.append("PATH (" + ", ".join(targets) + ")")
    if spec.locator_command:
        places.append(spec.locator_command)
    places += list(spec.system_dirs)
    if spec.module_patterns:
        places.append("modules " + ", ".join(spec.module_patterns))
    if not spec.prefer_qm_tools:
        places += qm_bins
    return places


def is_orca_dir(path: str | Path) -> bool:
    """An ORCA directory: ``orca`` and one of its companion programs.

    A lone ``orca`` is not enough: /usr/bin/orca is a screen reader on
    many desktops.
    """
    base = Path(path)
    return (os.access(base / "orca", os.X_OK)
            and any(os.access(base / companion, os.X_OK)
                    for companion in ("orca_plot", "orca_mdci")))


def _orca_version_key(path: Path) -> tuple:
    digits = []
    for part in path.name.replace("-", "_").split("_"):
        if part.isdigit():
            digits.append(int(part))
    return tuple(digits)


def find_orca_dir(extra_roots: Sequence[str | Path] = ()) -> str:
    """The ORCA directory DELFIN uses, or "" -- one answer for every asker.

    Input: ``extra_roots``, directories that may hold unpacked
    ``orca_*`` directories besides ~/software and ~ (the installer passes
    its --prefix). Output: the first ORCA directory (``is_orca_dir``) of

    1. the settings' ``runtime.orca_base`` (top level, local, slurm): the
       person's own choice;
    2. what the environment names, from DELFIN's tool resolver
       (``discover_tool_installations``: ORCA_BINARY, ORCA_PATH,
       DELFIN_ORCA_BINARY, PATH);
    3. unpacked ``orca_*`` directories under the roots, newest version
       first: an ORCA a person unpacked for DELFIN;
    4. the resolver's remaining candidates: the locator, the system
       directories, modules.

    Each candidate is taken as the directory of the resolved file.

    install_delfin.sh wires the answer into the settings and
    ~/.delfin_env.sh; ``delfin doctor`` (check_orca) reports it. Before,
    the two looked in different places and disagreed on one account: the
    installer said "not found", the doctor found /opt/orca_6_1_1.
    """
    seen: set[str] = set()

    def take(candidate) -> str:
        if not candidate:
            return ""
        path = Path(str(candidate)).expanduser()
        if path.is_file():
            path = path.parent
        try:
            resolved = str(path.resolve())
        except OSError:
            return ""
        if resolved in seen:
            return ""
        seen.add(resolved)
        return resolved if is_orca_dir(resolved) else ""

    try:
        import json
        settings_file = Path.home() / ".delfin_settings.json"
        runtime = (json.loads(settings_file.read_text(encoding="utf-8")).get("runtime")
                   or {}) if settings_file.is_file() else {}
    except Exception:
        runtime = {}
    for section in (runtime, runtime.get("local") or {}, runtime.get("slurm") or {}):
        found = take(section.get("orca_base") if isinstance(section, dict) else "")
        if found:
            return found

    resolved = list(discover_tool_installations("orca"))
    named = [c for c in resolved
             if c.source.startswith("env:") or c.source in ("PATH", "active_env")]
    for candidate in named:
        found = take(candidate.path)
        if found:
            return found

    roots = [Path(str(r)).expanduser() for r in extra_roots]
    roots += [Path.home() / "software", Path.home()]
    unpacked = []
    for root in roots:
        try:
            unpacked.extend(p for p in root.glob("orca_*") if p.is_dir())
        except OSError:
            continue
    for candidate in sorted(unpacked, key=_orca_version_key, reverse=True):
        found = take(candidate)
        if found:
            return found

    for candidate in resolved:
        found = take(candidate.path)
        if found:
            return found
    return ""


def _orca_binary(orca: str | Path | None) -> Optional[str]:
    """The ORCA binary: *orca* (a binary or its directory), else the one
    :func:`run_orca <delfin.orca.find_orca_executable>` runs."""
    if orca is None:
        return find_tool_executable("orca")
    path = Path(orca)
    return str(path / "orca") if path.is_dir() else str(path)


def orca_version_output(orca: str | Path | None = None, *,
                        timeout: float = 20.0) -> Optional[str]:
    """What ``orca -v`` prints (stdout and stderr), ``None`` when there is
    no ORCA or it cannot be started.

    ``orca -v`` prints the program header ("Program Version 6.1.1") and
    starts no calculation (measured on ORCA 6.1.1 and 7.0.0: 0.1 s).
    Input: an ORCA binary or its directory; default the ORCA DELFIN runs
    (``find_tool_executable("orca")``). Not cached: a long-running process
    sees an ORCA installed or upgraded under it. *timeout* in seconds.
    """
    binary = _orca_binary(orca)
    if not binary:
        return None
    try:
        proc = subprocess.run([binary, "-v"], capture_output=True, text=True,
                              timeout=timeout, stdin=subprocess.DEVNULL,
                              errors="replace", check=False)
    except (OSError, subprocess.SubprocessError):
        return None
    return (proc.stdout or "") + (proc.stderr or "")


def orca_version(orca: str | Path | None = None) -> Optional[tuple]:
    """The version of an ORCA, e.g. ``(6, 1, 1)``; ``None`` when there is
    no ORCA or it does not say. Input as :func:`orca_version_output`;
    the header is read by :func:`delfin.orca_knowledge.versions.banner_version`."""
    from delfin.orca_knowledge.versions import banner_version

    return banner_version(orca_version_output(orca), patch_required=True)


def check_tools(names: Optional[Sequence[str]] = None) -> list[tuple[str, Optional[ResolvedTool]]]:
    selected = list(names) if names else supported_qm_tools()
    results: list[tuple[str, Optional[ResolvedTool]]] = []
    for name in selected:
        results.append((name, resolve_tool(name)))
    return results


def _resolve_xtb4stda_home(root: Path) -> str:
    existing = os.environ.get("XTB4STDAHOME")
    if existing:
        return existing

    default_home = root / "share" / "xtb4stda"
    if not default_home.exists():
        return str(default_home)

    from delfin.runtime_setup import _shorten_xtb4stda_path
    return _shorten_xtb4stda_path(str(default_home))


def _prepare_tool_environment(extra_env: Optional[Mapping[str, str]] = None) -> dict[str, str]:
    env = os.environ.copy()
    root = get_qm_tools_root()
    # Every tool directory, not only the QM one. A CREST that calls out to a
    # tool from the CSP or MLP set found nothing on the PATH: those bins were
    # written by the installers, named in env.sh, and never put in front of a
    # subprocess by anything in Python.
    bins = [str(path) for path in
            (iter_qm_tools_bin_dirs() + iter_csp_tools_bin_dirs()
             + iter_mlp_tools_bin_dirs())
            if path.is_dir()]
    if not bins:
        bins = [str(root / "bin")]
    from delfin.common.paths import search_path

    env["PATH"] = search_path(*bins, inherited=env.get("PATH"))
    share_xtb4stda = root / "share" / "xtb4stda"
    if share_xtb4stda.exists():
        env.setdefault("XTB4STDAHOME", _resolve_xtb4stda_home(root))
    env.setdefault("STD2HOME", str(root))
    env.setdefault("OMP_STACKSIZE", "4G")
    if extra_env:
        env.update({str(k): str(v) for k, v in extra_env.items()})
    return env


def _module_wrapped_command(module_name: str, executable: str, args: Sequence[str]) -> list[str]:
    payload = " ".join([shlex.quote(executable), *[shlex.quote(str(arg)) for arg in args]])
    return ["bash", "-lc", f"module load {shlex.quote(module_name)} >/dev/null 2>&1 && exec {payload}"]


def run_tool(
    name: str,
    args: Sequence[str],
    *,
    cwd: Optional[str | Path] = None,
    env: Optional[Mapping[str, str]] = None,
    check: bool = False,
    capture_output: bool = False,
    text: bool = True,
    stdout=None,
    stderr=None,
    track_process: bool = False,
    timeout: Optional[float] = None,
    allow_install: bool = True,
    environment_module: Optional[str] = None,
) -> subprocess.CompletedProcess:
    resolved = resolve_tool(name)
    if resolved is None and allow_install:
        # Needed and not there. For anything DELFIN installs, that is a wait
        # rather than a wall -- and it is the moment to find out, because the
        # caller is about to use it. Imported here, not at the top: the health
        # layer asks this module where things are.
        try:
            from delfin.qm_health import ensure_tool

            told = ensure_tool(name)
            if told.get("ok"):
                resolved = resolve_tool(name)
        except Exception:
            resolved = None
    if resolved is None:
        raise FileNotFoundError(f"QM tool not found: {name}")

    if environment_module or resolved.source.startswith("module:"):
        module_name = environment_module or resolved.source.split(":", 1)[1]
        cmd = _module_wrapped_command(module_name, resolved.path, args)
    else:
        cmd = [resolved.path, *[str(arg) for arg in args]]
    env_map = _prepare_tool_environment(env)
    run_kwargs = {
        "cwd": str(cwd) if cwd is not None else None,
        "env": env_map,
        "check": check,
        "text": text,
    }
    if capture_output:
        run_kwargs["capture_output"] = True
    else:
        run_kwargs["stdout"] = stdout
        run_kwargs["stderr"] = stderr

    logger.info("Running QM tool %s from %s: %s", resolved.canonical_name, resolved.source, cmd)
    if not track_process:
        if timeout is not None:
            run_kwargs["timeout"] = timeout
        return subprocess.run(cmd, **run_kwargs)

    popen_kwargs = {
        "cwd": run_kwargs["cwd"],
        "env": env_map,
        "text": text,
        "start_new_session": True,
    }
    if capture_output:
        popen_kwargs["stdout"] = subprocess.PIPE
        popen_kwargs["stderr"] = subprocess.PIPE
    else:
        popen_kwargs["stdout"] = stdout
        popen_kwargs["stderr"] = stderr

    manager = None
    registration_token = None
    try:
        from delfin.global_manager import get_global_manager

        manager = get_global_manager()
    except Exception as exc:  # noqa: BLE001
        logger.debug("Failed to acquire global manager for %s: %s", resolved.canonical_name, exc)

    process = subprocess.Popen(cmd, **popen_kwargs)
    if manager is not None:
        try:
            registration_token = manager.register_subprocess(
                process,
                label=" ".join(cmd[:2]),
                cwd=run_kwargs["cwd"],
            )
        except Exception as exc:  # noqa: BLE001
            logger.debug("Failed to register QM tool subprocess %s: %s", resolved.canonical_name, exc)

    try:
        try:
            stdout_data, stderr_data = (process.communicate(timeout=timeout)
                                        if timeout is not None else process.communicate())
        except subprocess.TimeoutExpired:
            import signal
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except (ProcessLookupError, PermissionError):
                process.kill()
            stdout_data, stderr_data = process.communicate()
            raise subprocess.TimeoutExpired(cmd, timeout, output=stdout_data, stderr=stderr_data)
    finally:
        if manager is not None:
            try:
                manager.unregister_subprocess(registration_token)
            except Exception as exc:  # noqa: BLE001
                logger.debug("Failed to unregister QM tool subprocess %s: %s", resolved.canonical_name, exc)

    result = subprocess.CompletedProcess(
        cmd,
        process.returncode,
        stdout_data if capture_output else None,
        stderr_data if capture_output else None,
    )
    if check and process.returncode != 0:
        raise subprocess.CalledProcessError(
            process.returncode,
            cmd,
            output=result.stdout,
            stderr=result.stderr,
        )
    return result
