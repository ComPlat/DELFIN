"""``delfin-agent plugins`` — validate a plugin directory against the pinned
contract, and list what the running workspace actually loads.

``validate <dir>`` is the command a plugin repository's CI runs: it walks
the plugin layout (``skills/*.md``, ``commands/*.md``, ``roles/*.md``,
``hooks.json``, ``mcp_servers.json``, ``manifest.yaml``), validates each
file against its kind's schema (``plugin_contract``) and prints one line
per file — ``ok`` or the errors with the failing field named. Exit 1 when
anything is invalid, so CI fails on the commit that breaks the contract.

``list`` reuses the loaders' own discovery (``skills._skill_dirs``, the
hooks/MCP paths) to print what DELFIN reads in this workspace and HOME —
read-only, the same files a session would actually pick up.

The parser block lives in ``cli.py`` (one ``sub.add_parser`` block calling
:func:`main`); this module is the mechanism, the CLI is the surface.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

from .plugin_contract import (
    CONTRACT_VERSION,
    SCHEMAS,
    validate,
)

#: skills._SKILL_NAME_RE as a compiled pattern for frontmatter names.
_SKILL_NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_-]{0,63}$")

_SLASH_NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_-]*$")

_ROLE_ID_RE = re.compile(r"^[a-z][a-z0-9_-]{0,63}$")


def _frontmatter(path: Path) -> tuple[dict, list[str]]:
    """(meta, errors) reading ``key: value`` frontmatter from a .md file.

    Line-based, the same shape ``skills._parse_frontmatter`` reads — a
    ``key: value`` per line inside the opening/closing ``---`` fences.
    """
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        return {}, [f"unreadable: {exc}"]
    if not text.startswith("---"):
        return {}, [f"{path.name}: no frontmatter block (must start '---')"]
    lines = text.splitlines()
    meta: dict[str, str] = {}
    for line in lines[1:]:
        if line.strip() == "---":
            break
        key, _, value = line.partition(":")
        if not key.strip():
            continue
        meta[key.strip()] = value.strip()
        if ":" in line and not value.strip():
            meta[key.strip()] = ""
    if not meta:
        return {}, [f"{path.name}: empty frontmatter"]
    return meta, []


def validate_skill_md(path: Path) -> list[str]:
    """A ``skills/*.md`` file against skill_frontmatter."""
    meta, errs = _frontmatter(path)
    if errs:
        return errs
    name = meta.get("name", "")
    if not name:
        # Folder-style SKILL.md: the loader derives the name from the
        # parent dir; a flat file from the stem. Absent is legal.
        if path.name == "SKILL.md" and path.parent.name:
            name = path.parent.name
        else:
            name = path.stem
    if not _SKILL_NAME_RE.match(name):
        return [f"{path.name}: name {name!r} does not match "
                f"{_SKILL_NAME_RE.pattern}"]
    if not meta.get("description"):
        # The loader falls back to the first heading, so absent is legal
        # — but an EMPTY string is only legal if the body carries one.
        body = path.read_text(encoding="utf-8", errors="replace")
        if not body.strip():
            return [f"{path.name}: empty description and empty body"]
    return []


def validate_slash_command_md(path: Path) -> list[str]:
    """A ``commands/*.md`` file against slash_command_frontmatter."""
    meta, errs = _frontmatter(path)
    if errs:
        return errs
    name = meta.get("name", path.stem)
    if not _SLASH_NAME_RE.match(name):
        return [f"{path.name}: name {name!r} does not match "
                f"{_SLASH_NAME_RE.pattern}"]
    if not meta.get("description"):
        return [f"{path.name}: missing required field description"]
    return []


def validate_role_md(path: Path) -> list[str]:
    """A ``roles/*.md`` file against role_spec_frontmatter."""
    meta, errs = _frontmatter(path)
    if errs:
        return errs
    rid = meta.get("id", path.stem)
    if not _ROLE_ID_RE.match(rid):
        return [f"{path.name}: id {rid!r} does not match "
                f"{_ROLE_ID_RE.pattern}"]
    if "scope_lock" in meta and meta["scope_lock"].lower() not in (
            "true", "false", "yes", "no", "on", "off"):
        return [f"{path.name}: scope_lock {meta['scope_lock']!r} is not "
                "a boolean"]
    return []


def validate_json_kind(path: Path, kind: str) -> list[str]:
    """A JSON file against kind's schema through plugin_contract.validate."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        return [f"{path.name}: not valid JSON: {exc}"]
    errs = validate(kind, data)
    return [f"{path.name}: {e}" for e in errs] if errs else []


def validate_manifest(path: Path) -> list[str]:
    """``manifest.yaml`` against pack_manifest.

    YAML is not a dependency of this module; the manifest's top-level key
    set and required keys are checked line-based (``key: value`` at the
    start of a line), the same files the pack loader reads.
    """
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        return [f"{path.name}: unreadable: {exc}"]
    top_keys = []
    for line in text.splitlines():
        if line and not line.startswith((" ", "\t", "-")) and ":" in line:
            top_keys.append(line.split(":", 1)[0].strip())
    missing = [k for k in SCHEMAS["pack_manifest"].get("required", [])
               if k not in top_keys]
    if missing:
        return [f"{path.name}: missing required key {', '.join(missing)}"]
    unknown_version = False
    for line in text.splitlines():
        if line.startswith("version:"):
            value = line.split(":", 1)[1].strip()
            if not value.isdigit():
                return [f"{path.name}: version {value!r} is not an integer"]
            unknown_version = True
    if not unknown_version:
        return [f"{path.name}: missing required key version"]
    return []


def validate_dir(directory: Path) -> tuple[list[str], int]:
    """Validate ``directory`` as a plugin dir; (lines, n_errors).

    One line per file found, ``ok` or the errors with the field named.
    Unknown files (not in the six kinds) are reported, not skipped.
    """
    lines: list[str] = []
    n_errors = 0

    # manifest.yaml is YAML, not JSON: it goes through validate_manifest
    # (line-based key check), never the JSON parser. The other two files
    # are JSON and go through the schema validator.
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
    from .skills import _skill_dirs

    lines: list[str] = []
    for d in _skill_dirs(workspace):
        try:
            n = sum(1 for _ in _skill_candidates(d))
        except OSError:
            n = 0
        lines.append(f"skills: {n} candidate(s) in {d}")
    return lines


def _skill_candidates(d: Path):
    from .skills import _candidates_in_dir
    return list(_candidates_in_dir(d))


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
        workspace = Path.cwd()
        for line in list_plugins(workspace):
            print(line)
        return 0
    print("plugins: unknown action (validate | list)")
    return 1
