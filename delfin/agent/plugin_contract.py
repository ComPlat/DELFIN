"""The plugin contract, pinned: one JSON-Schema snapshot per plugin kind.

A plugin kind is a thing DELFIN's loaders already read. This module pins
WHAT they read as data: six JSON-Schema snapshots derived from the loader
definitions themselves (``hooks._VALID_EVENTS``, the ``skills.Skill`` field
set, the slash-command shape, ``role_specs``' frontmatter keys, ``mcp_client``
's documented config shape and ``delfin/agent/pack/manifest.yaml``'s
top-level keys), so a plugin author can validate a file before DELFIN ever
loads it and a CI in a plugin repository can fail a commit that would not
load.

``CONTRACT_VERSION`` is the compatibility promise: the snapshots a release
ships are the ones its loaders enforce. A loader change that changes a
schema MUST bump this version (the golden comparison in
``tests/test_a_plugin_directory_is_validated_against_the_pinned_contract``
goes red otherwise) -- that is the pin.

Validation uses :func:`structured_output.validate_json_schema`, the same
dependency-free subset validator the model-facing structured-output path
uses: no new dependency, and one documented subset.

The loaders stay the product. This module does not replace them; it
describes them. Where the two disagree, the loader wins and this schema is
wrong (that is a bug to file, not a variant to ship).
"""

from __future__ import annotations

import json
from pathlib import Path

from .structured_output import validate_json_schema

CONTRACT_VERSION = 1

#: hooks._VALID_EVENTS (delfin/agent/hooks.py:91) — the events a hook may
#: name. hooks_editor keeps the same four.
HOOK_EVENTS = ("PreToolUse", "PostToolUse", "UserPromptSubmit", "Stop")

#: skills.Skill fields (delfin/agent/skills.py:46) the frontmatter can
#: carry: name is derived from the file when absent (folder-style or
#: stem), description falls back to the first heading, domains is the
#: optional audience key.
_SKILL_NAME_RE = "^[A-Za-z][A-Za-z0-9_-]{0,63}$"

#: role_specs.RoleSpec frontmatter keys (delfin/agent/role_specs.py:131)
#: a spec file may state. ``scope_lock`` is a guarantee; ``tools`` is the
#: comma-separated allow list; ``memory_domain`` scopes the turn's memory.
_ROLE_SPEC_FIELDS = ("id", "description", "scope_lock", "tools",
                     "tool_groups", "memory_domain")

#: mcp_client documented config shape (delfin/agent/mcp_client.py:21).
#: ``servers`` is a map of server name -> definition; a definition is
#: stdio (``command``, optional ``args``/``env``/``roots``/``read_roots``/
#: ``enabled``) or HTTP (``type`` http/sse/streamable-http, ``url``).
MCP_TRANSPORT_TYPES = ("http", "sse", "streamable-http")

#: pack manifest top-level keys (delfin/agent/pack/manifest.yaml).
MANIFEST_KEYS = ("pack_name", "version", "purpose", "shared_context",
                 "routing", "agents")

HOOKS_SCHEMA = {
    "type": "object",
    "required": ["hooks"],
    "properties": {
        "hooks": {
            "type": "object",
            "required": ["event"],
            "properties": {
                # enum pinned from hooks._VALID_EVENTS. An event name
                # outside it would never fire: the loader reads only the
                # four its dispatch knows.
                "event": {"type": "string", "enum": list(HOOK_EVENTS)},
                "matcher": {"type": "string"},
                "command": {"type": "string"},
                "timeout_s": {"type": "number"},
                "type": {"type": "string", "enum": ["command"]},
            },
        },
    },
}

SKILL_FRONTMATTER_SCHEMA = {
    "type": "object",
    "required": ["name", "description"],
    "properties": {
        # _SKILL_NAME_RE: `[A-Za-z][A-Za-z0-9_-]{0,63}` — the same shape
        # skills._load_one accepts after the folder/stem fallback.
        "name": {"type": "string", "pattern": _SKILL_NAME_RE},
        "description": {"type": "string"},
        "domains": {
            "type": "array",
            "items": {"type": "string"},
        },
    },
}

SLASH_COMMAND_FRONTMATTER_SCHEMA = {
    "type": "object",
    "required": ["name", "description"],
    "properties": {
        # action_protocol._SLASH_SHAPE_RE without the leading "/": a bare
        # first token, letters/digits/_/-, must start a letter.
        "name": {"type": "string", "pattern": "^[A-Za-z][A-Za-z0-9_-]*$"},
        "description": {"type": "string"},
        "args": {"type": "string"},
    },
}

ROLE_SPEC_FRONTMATTER_SCHEMA = {
    "type": "object",
    "required": ["id"],
    "properties": {
        # role_specs._ID_RE: lowercase, starts a letter.
        "id": {"type": "string", "pattern": "^[a-z][a-z0-9_-]{0,63}$"},
        "description": {"type": "string"},
        "scope_lock": {"type": "boolean"},
        "tools": {"type": "array", "items": {"type": "string"}},
        "tool_groups": {"type": "array", "items": {"type": "string"}},
        "memory_domain": {"type": "string"},
        # role_specs.HOOKS_SUFFIX: a spec may name its hooks file; the
        # hooks inside it validate against HOOKS_SCHEMA.
        "hooks_file": {"type": "string"},
    },
}

MCP_SERVERS_SCHEMA = {
    "type": "object",
    "required": ["servers"],
    "properties": {
        "servers": {
            "type": "object",
            "required": [],
            # The per-server shape is documented in mcp_client's module
            # docstring: stdio (command/args/env/roots/read_roots/enabled)
            # or HTTP (type/url/headers/enabled). Recorded as the field
            # set both transports may carry; the loader refuses a stdio
            # entry without ``command`` and an HTTP entry without ``url``.
            "properties": {
                "command": {"type": "string"},
                "args": {"type": "array", "items": {"type": "string"}},
                "env": {"type": "object"},
                "enabled": {"type": "boolean"},
                "roots": {"type": "array", "items": {"type": "string"}},
                "read_roots": {"type": "array", "items": {"type": "string"}},
                "type": {"type": "string",
                         "enum": list(MCP_TRANSPORT_TYPES)},
                "url": {"type": "string"},
                "headers": {"type": "object"},
            },
        },
    },
}

PACK_MANIFEST_SCHEMA = {
    "type": "object",
    "required": ["pack_name", "version"],
    "properties": {
        "pack_name": {"type": "string"},
        "version": {"type": "integer"},
        "purpose": {"type": "string"},
        "shared_context": {"type": "array", "items": {"type": "string"}},
        "routing": {"type": "array", "items": {"type": "string"}},
        "agents": {
            "type": "array",
            "items": {
                "type": "object",
                "required": ["id", "prompt_file"],
                "properties": {
                    "id": {"type": "string"},
                    "prompt_file": {"type": "string"},
                    "writes_production_code": {"type": "boolean"},
                    "purpose": {"type": "string"},
                },
            },
        },
    },
}

#: The pinned contract. Kind name -> schema; ``hooks.json`` ->
#: "hooks", ``skills/*.md`` frontmatter -> "skill_frontmatter",
#: ``commands/*.md`` -> "slash_command_frontmatter", ``roles/*.md`` ->
#: "role_spec_frontmatter", ``mcp_servers.json`` -> "mcp_servers",
#: ``manifest.yaml`` -> "pack_manifest".
SCHEMAS = {
    "hooks": HOOKS_SCHEMA,
    "skill_frontmatter": SKILL_FRONTMATTER_SCHEMA,
    "slash_command_frontmatter": SLASH_COMMAND_FRONTMATTER_SCHEMA,
    "role_spec_frontmatter": ROLE_SPEC_FRONTMATTER_SCHEMA,
    "mcp_servers": MCP_SERVERS_SCHEMA,
    "pack_manifest": PACK_MANIFEST_SCHEMA,
}


def validate(kind: str, data: object) -> list[str]:
    """Errors (empty = valid) validating ``data`` against kind's schema.

    Uses the structured-output subset validator — the same one the
    model-facing path uses. Unknown schema keywords validate less, never
    raise.
    """
    schema = SCHEMAS.get(kind)
    if schema is None:
        return [f"$: unknown plugin kind {kind!r} "
                f"(known: {', '.join(sorted(SCHEMAS))})"]
    return validate_json_schema(data, schema)


def schema_snapshot_path() -> Path:
    """Where the golden snapshots live (delfin/agent/pack/contract/)."""
    return Path(__file__).resolve().parent / "pack" / "contract"


def write_golden_snapshots() -> None:
    """Write the current snapshots as the goldens.

    Deliberate, once, by the developer changing the contract — the same
    commit bumps CONTRACT_VERSION. The test compares, never regenerates.
    """
    out = schema_snapshot_path()
    out.mkdir(parents=True, exist_ok=True)
    snapshot = {"contract_version": CONTRACT_VERSION,
                "schemas": SCHEMAS}
    (out / "contract.schema.json").write_text(
        json.dumps(snapshot, indent=2, sort_keys=True) + "\n",
        encoding="utf-8")
    for kind, schema in SCHEMAS.items():
        (out / f"{kind}.schema.json").write_text(
            json.dumps(schema, indent=2, sort_keys=True) + "\n",
            encoding="utf-8")
