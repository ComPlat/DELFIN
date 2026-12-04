"""``delfin-agent plugins`` — validate a plugin directory against the pinned
contract, and list what the running workspace actually loads.

``validate <dir>`` is the command a plugin repository's CI runs: it walks
the plugin layout (``skills/*.md``, ``commands/*.md``, ``roles/*.md``,
``hooks.json``, ``mcp_servers.json``, ``manifest.yaml``), validates each
file against its kind's schema (``plugin_contract``) and prints one line
per file — ``ok`` or the errors with the failing field named. Exit 1 when
anything is invalid, so CI fails on the commit that breaks the contract.

Fidelity rule: a file is judged by the SAME reader the product uses. The
frontmatter here is parsed by ``skills._parse_frontmatter`` (folded block
scalars included), names come from the loader's stem/folder rules, and the
shape rules live in ``plugin_contract`` — never re-implemented loosely
here, or validate and load would disagree.

``list`` reuses the loaders' own discovery (``skills._skill_dirs``, the
hooks/MCP config paths) to print what DELFIN reads in this workspace and
HOME — read-only, the same files a session would actually pick up.

The parser block lives in ``cli.py`` (one ``sub.add_parser`` block calling
:func:`main`); this module is the mechanism, the CLI is the surface.
"""

from __future__ import annotations

import json
from pathlib import Path

from .plugin_contract import (
    CONTRACT_VERSION,
    SCHEMAS,
    SLASH_NAME_PATTERN,
    SKILL_NAME_PATTERN,
    ROLE_ID_PATTERN,
    name_ok,
    validate,
    write_golden_snapshots,
    schema_snapshot_path,
)


def _frontmatter(path: Path) -> tuple[dict, list[str]]:
    """(meta, errors) — the SAME reader skills/role_specs use, so folded
    ``description: >`` blocks read here exactly as the loader reads them
    (a line-based clone saw '>-' as the whole description of ten shipped
    skills while the loader saw the text)."""
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        return {}, [f"unreadable: {exc}"]
    from .skills import _parse_frontmatter
    meta, _body = _parse_frontmatter(text)
    if not meta and not text.startswith("---"):
        return {}, []          # absent frontmatter: loaders cope with it
    return meta, []


def _body(path: Path) -> str:
    from .skills import _parse_frontmatter
    try:
        _meta, body = _parse_frontmatter(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError):
        return ""
    return body


def validate_skill_md(path: Path) -> list[str]:
    """A ``skills/*.md`` file against skill_frontmatter + loader rules.

    The loader (skills._load_one) drops a skill whose name fails
    _SKILL_NAME_RE and falls back to the body's first heading when no
    description is given — so an absent description is only an error when
    the fallback has nothing to work with either.
    """
    meta, errs = _frontmatter(path)
    if errs:
        return errs
    name = (meta.get("name") or "").strip()
    if not name:
        # Folder-style: parent dir name; flat-style: stem (skills.py).
        name = path.parent.name if path.name == "SKILL.md" else path.stem
    if not name_ok(SKILL_NAME_PATTERN, name):
        return [f"{path.name}: name {name!r} does not match "
                f"{SKILL_NAME_PATTERN} (the loader drops this skill)"]
    desc = (meta.get("description") or "").strip()
    if not desc:
        from .skills import _first_heading
        if not _first_heading(_body(path)):
            return [f"{path.name}: no description and no body heading to "
                    "fall back to — the skill is reachable by nothing"]
    return []


def validate_slash_command_md(path: Path) -> list[str]:
    """A ``commands/*.md`` file. The loader names from the STEM and every
    frontmatter key is optional — so the only hard rule is the stem."""
    meta, errs = _frontmatter(path)
    if errs:
        return errs
    if not name_ok(SLASH_NAME_PATTERN, path.stem):
        return [f"{path.name}: file stem {path.stem!r} does not match "
                f"{SLASH_NAME_PATTERN} (the loader will not load it)"]
    errs = validate("slash_command_frontmatter", meta) if meta else []
    return [f"{path.name}: {e}" for e in errs]


def validate_role_md(path: Path) -> list[str]:
    """A ``roles/*.md`` file. role_specs refuses: no frontmatter, an id
    that is not the file stem or fails _ID_RE, a scope_lock outside its
    word set (validate() checks the words)."""
    meta, errs = _frontmatter(path)
    if errs:
        return errs
    if not meta:
        return [f"{path.name}: no frontmatter (role_specs refuses)"]
    rid = str(meta.get("id") or meta.get("name") or "").strip()
    if rid != path.stem or not name_ok(ROLE_ID_PATTERN, rid):
        return [f"{path.name}: id {rid!r} must match the file stem and "
                f"{ROLE_ID_PATTERN} (role_specs refuses)"]
    return [f"{path.name}: {e}" for e in validate("role_spec_frontmatter",
                                                  meta)]


def validate_json_kind(path: Path, kind: str) -> list[str]:
    """A JSON file against kind's schema through plugin_contract.validate."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        return [f"{path.name}: not valid JSON: {exc}"]
    errs = validate(kind, data)
    return [f"{path.name}: {e}" for e in errs] if errs else []


def validate_manifest(path: Path) -> list[str]:
    """``manifest.yaml`` against pack_manifest, through the YAML reader
    the pack loader itself uses (prompt_loader._parse_yaml)."""
    try:
        from .prompt_loader import _parse_yaml
        data = _parse_yaml(path)
    except ImportError:
        return [f"{path.name}: pyyaml is required to validate a manifest"]
    except Exception as exc:                # malformed YAML
        return [f"{path.name}: not valid YAML: {exc}"]
    if not isinstance(data, dict):
        return [f"{path.name}: manifest must be a mapping"]
    errs = validate("pack_manifest", data)
    return [f"{path.name}: {e}" for e in errs] if errs else []


def validate_dir(directory: Path) -> tuple[list[str], int]:
    """Validate ``directory`` as a plugin dir; (lines, n_errors).

    One line per file found, ``ok`` or the errors with the field named.
    """
    lines: list[str] = []
    n_errors = 0

    for path, kind in (("hooks.json", "hooks"),
                       ("mcp_servers.json", "mcp_servers")):
        p = directory / path
        if p.is_file():
            errs = validate_json_kind(p, kind)
            n_errors += bool(errs)
            lines.append(f"{path}: "
                         + ("ok" if not errs else "; ".join(errs)))
    manifest = directory / "manifest.yaml"
    if manifest.is_file():
        errs = validate_manifest(manifest)
        n_errors += bool(errs)
        lines.append(f"manifest.yaml: "
                     + ("ok" if not errs else "; ".join(errs)))

    for sub, fn in (("skills", validate_skill_md),
                    ("commands", validate_slash_command_md),
                    ("roles", validate_role_md)):
        d = directory / sub
        if not d.is_dir():
            continue
        for f in sorted(d.iterdir()):
            if f.suffix != ".md":
                continue
            errs = fn(f)
            n_errors += bool(errs)
            rel = f"{sub}/{f.name}"
            lines.append(f"{rel}: "
                         + ("ok" if not errs else "; ".join(errs)))

    return lines, n_errors


def list_plugins(workspace: Path | None) -> list[str]:
    """What the loaders read here, workspace and HOME: read-only."""
    from .skills import _skill_dirs, _candidates_in_dir
    from .hooks import _user_settings_path
    from .mcp_client import _user_config_path

    lines: list[str] = []
    for d in _skill_dirs(workspace):
        try:
            n = sum(1 for _ in _candidates_in_dir(d))
        except OSError:
            n = 0
        lines.append(f"skills: {n} candidate(s) in {d}")
    lines.append(f"hooks: {_user_settings_path()}"
                 " (+ trusted workspace settings.json)")
    lines.append(f"mcp servers: {_user_config_path()}"
                 " (+ trusted workspace .delfin/mcp_servers.json)")
    return lines


def main(args) -> int:  # argparse.Namespace from cli.py's parser block
    """Entry point for ``delfin-agent plugins`` (validate | list)."""
    action = getattr(args, "plugins_action", "")
    if action == "validate":
        directory = Path(args.directory).resolve()
        if not directory.is_dir():
            print(f"plugins: no such directory: {directory}")
            return 1
        lines, n_errors = validate_dir(directory)
        for line in lines:
            print(line)
        print(f"contract version {CONTRACT_VERSION}; "
              f"{n_errors} invalid file(s)")
        return 1 if n_errors else 0
    if action == "list":
        for line in list_plugins(Path.cwd()):
            print(line)
        return 0
    if action == "snapshot":
        # The regeneration half of the compatibility promise: the loaders
        # moved, so the goldens are re-derived HERE and committed with the
        # CONTRACT_VERSION bump that says the meaning changed. The drift
        # test only compares, so without a caller the documented
        # "regenerate the derived schemas" step had no way to be run.
        write_golden_snapshots()
        print(f"wrote contract version {CONTRACT_VERSION} snapshots to "
              f"{schema_snapshot_path()}")
        print("commit them together with the CONTRACT_VERSION bump")
        return 0
    print("plugins: unknown action (validate | list | snapshot)")
    return 1
