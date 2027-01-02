"""The plugin contract, pinned: one JSON-Schema snapshot per plugin kind.

A plugin kind is a thing DELFIN's loaders already read. This module pins
WHAT they read as data: six JSON-Schema snapshots derived from the loader
definitions themselves (``hooks._VALID_EVENTS``, the ``skills`` reader's
name pattern, the slash-command reader's keys, ``role_specs``' frontmatter
keys, ``mcp_client``'s documented config shape and the shipped pack
manifest's top-level keys), so a plugin author can validate a file before
DELFIN ever loads it and a CI in a plugin repository can fail a commit
that would not load.

``CONTRACT_VERSION`` is the compatibility promise: the snapshots a release
ships are the ones its loaders enforce. A loader change that changes a
schema MUST bump this version (the golden comparison in
``tests/test_a_plugin_directory_is_validated_against_the_pinned_contract``
goes red otherwise) -- that is the pin.

Two honesty rules govern what goes into a schema here:

* Only keywords ``structured_output.validate_json_schema`` actually
  implements (``type`` — including a list of types, ``enum``, ``required``,
  ``properties``, ``items``) are used. A keyword the validator ignores
  would make the schema look stricter than it is, so name patterns and
  boolean-word sets are enforced by ``validate``'s kind-specific checks
  instead, derived from the loaders' own regexes and word tuples.
* Every accepted shape must be a shape the loader really reads, and every
  refused shape a shape it really refuses. The loaders are the product;
  where the two disagree the loader wins and this schema is a bug. The
  fidelity tests in the proof file pin both directions per kind.

Validation uses :func:`structured_output.validate_json_schema`, the same
dependency-free subset validator the model-facing structured-output path
uses: no new dependency, and one documented subset.
"""

from __future__ import annotations

import json
import re
import tempfile
from dataclasses import dataclass
from pathlib import Path

from .structured_output import validate_json_schema

CONTRACT_VERSION = 1

#: hooks._VALID_EVENTS — the events a hook may name. A key outside it is
#: ignored by ``hooks._merge_hooks``: hooks that never fire look exactly
#: like hooks that had nothing to say, so the contract refuses them.
from .hooks import _VALID_EVENTS as HOOK_EVENTS  # noqa: E402

#: skills._SKILL_NAME_RE — the name a skill may carry (folder name or
#: frontmatter ``name``); the loader drops a skill whose name fails it.
from .skills import _SKILL_NAME_RE as _SKILL_NAMECompiled  # noqa: E402
SKILL_NAME_PATTERN = _SKILL_NAMECompiled.pattern

#: slash_commands._NAME_RE — the loader names a command from the file
#: stem, so a stem failing this pattern is a file the loader will not
#: load at all.
from .slash_commands import _NAME_RE as _SLASH_NAME  # noqa: E402
SLASH_NAME_PATTERN = _SLASH_NAME.pattern

#: role_specs._ID_RE — a role's id (or name) must match this AND equal
#: the file stem; role_specs refuses anything else.
from .role_specs import _ID_RE as _ROLE_ID  # noqa: E402
ROLE_ID_PATTERN = _ROLE_ID.pattern

#: role_specs._parse_bool's words: ``scope_lock: ture`` states an
#: intention the loader treats as an error, not as False.
from .role_specs import _FALSE, _TRUE  # noqa: E402

#: mcp_client's documented transports (``_server_from_config``: an entry
#: is HTTP when ``type`` is one of these or a ``url`` is present).
MCP_TRANSPORT_TYPES = ("http", "sse", "streamable-http")

#: Pack manifest top-level keys, read from the shipped pack manifest —
#: the file the pack loader reads. ``plugins validate`` reports a
#: manifest key outside this set, because no loader acts on one.
MANIFEST_KEYS = ("pack_name", "version", "purpose", "shared_context",
                 "routing", "agents")

HOOKS_SCHEMA = {
    "type": "object",
    "required": ["hooks"],
    "properties": {
        "hooks": {
            "type": "object",
            # The map is keyed BY EVENT NAME: _merge_hooks iterates
            # ``hooks.items()`` and drops keys outside _VALID_EVENTS. The
            # event names themselves cannot be schema keys (they would
            # need a keyword this validator lacks), so validate() checks
            # them against HOOK_EVENTS directly, and the ``event`` field
            # below — the optional redundant declaration some settings
            # files carry — is enum-pinned from the same tuple.
            "properties": {
                "event": {"type": "string", "enum": list(HOOK_EVENTS)},
                "matcher": {"type": "string"},
                "hooks": {
                    "type": "array",
                    "items": {
                        "type": "object",
                        "required": ["command"],
                        "properties": {
                            "command": {"type": "string"},
                            # ``timeout``: a number; values above 100 are
                            # read as milliseconds by hooks._parse_timeout.
                            "timeout": {"type": "number"},
                            "type": {"type": "string",
                                     "enum": ["command"]},
                            # api_client.env_spec accepts an object (set
                            # values) or a list of names (pass-through).
                            "env": {"type": ["object", "array"]},
                        },
                    },
                },
            },
        },
    },
}

SKILL_FRONTMATTER_SCHEMA = {
    "type": "object",
    "required": ["name", "description"],
    "properties": {
        # Name shape is enforced by validate() from SKILL_NAME_PATTERN;
        # a pattern keyword here would validate nothing.
        "name": {"type": "string"},
        # The loader falls back to the body's first heading, so an
        # absent description is legal; validate() refuses only when the
        # fallback has nothing to work with either.
        "description": {"type": "string"},
        # _parse_domains accepts a bare name, a comma list, or an inline
        # YAML list — all of which arrive as strings through the
        # line-based frontmatter reader.
        "domains": {"type": "string"},
    },
}

SLASH_COMMAND_FRONTMATTER_SCHEMA = {
    "type": "object",
    # slash_commands._load_one: frontmatter is OPTIONAL and every key is
    # optional; the name is the file stem. Requiring a key the loader
    # does not would refuse files it loads.
    "properties": {
        # Read but ignored by the loader (it names from the stem); pinned
        # as a string so a mapping there is caught.
        "name": {"type": "string"},
        "description": {"type": "string"},
        # The loader reads "argument-hint", with "argument_hint" as an
        # alias — the hyphenated form is the documented key.
        "argument-hint": {"type": "string"},
        "argument_hint": {"type": "string"},
    },
}

ROLE_SPEC_FRONTMATTER_SCHEMA = {
    "type": "object",
    "required": ["id"],
    "properties": {
        # id shape (and id == file stem) is enforced by validate()/the
        # file check from ROLE_ID_PATTERN.
        "id": {"type": "string"},
        # role_specs also accepts ``name`` as an alias for id.
        "name": {"type": "string"},
        "description": {"type": "string"},
        # The line-based reader sees a STRING here; the loader parses it
        # by word (_TRUE/_FALSE), and validate()'s extra check enforces
        # the word set — pinning {"type":"boolean"} would refuse every
        # real role file the reader hands us.
        "scope_lock": {"type": "string"},
        # The reader takes a comma list (or inline list) as one string.
        "tools": {"type": "string"},
        # SINGULAR: role_specs reads meta.get("tool_group").
        "tool_group": {"type": "string"},
        "memory_domain": {"type": "string"},
    },
}

MCP_SERVERS_SCHEMA = {
    "type": "object",
    "required": ["servers"],
    "properties": {
        "servers": {
            "type": "object",
            # Per-server shape from mcp_client's module docstring and
            # _server_from_config: stdio (command/args/env/roots/
            # read_roots/enabled) or HTTP (type/url/headers/enabled).
            # ``env`` is api_client.env_spec: an object sets values, a
            # list of names passes those variables through.
            "properties": {
                "command": {"type": "string"},
                "args": {"type": "array", "items": {"type": "string"}},
                "env": {"type": ["object", "array"]},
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

#: A station file (``delfin/agent/pack/stations/<id>.yaml``, format v1):
#: a LINEAR list of 1..7 stations. The shape pins types, required fields
#: and the ``result``/``harness`` enums; the rules the subset validator
#: cannot express -- unknown keys, the 1..7 list bound, exactly one of
#: ``preset``/``harness``, unique station names, a named preset that is
#: registered and (rule A2) delegates to nobody unless it is the
#: department's own manager -- live in ``stations.spec.check_station_document``
#: (the ONE place, reached through ``_check_station`` below). NO numeric
#: default appears anywhere in this schema: a check parameter the file
#: does not give is not supplied, never a built-in number.
STATION_SCHEMA = {
    "type": "object",
    "required": ["id", "version", "description", "stations"],
    "properties": {
        "id": {"type": "string"},
        "version": {"type": "integer"},
        "description": {"type": "string"},
        "stations": {
            "type": "array",
            "items": {
                "type": "object",
                "required": ["name"],
                "properties": {
                    "name": {"type": "string"},
                    "preset": {"type": "string"},
                    "harness": {"type": "string",
                                "enum": ["run", "read"]},
                    "checks": {"type": "array",
                               "items": {"type": "string"}},
                    "result": {"type": "string",
                               "enum": ["scientific", "text"]},
                    "params": {"type": "object"},
                },
            },
        },
    },
}

#: The pinned contract. Kind name -> schema; ``hooks.json`` ->
#: "hooks", ``skills/*.md`` frontmatter -> "skill_frontmatter",
#: ``commands/*.md`` -> "slash_command_frontmatter", ``roles/*.md`` ->
#: "role_spec_frontmatter", ``mcp_servers.json`` -> "mcp_servers",
#: ``manifest.yaml`` -> "pack_manifest", ``stations/*.yaml`` -> "station".
SCHEMAS = {
    "hooks": HOOKS_SCHEMA,
    "skill_frontmatter": SKILL_FRONTMATTER_SCHEMA,
    "slash_command_frontmatter": SLASH_COMMAND_FRONTMATTER_SCHEMA,
    "role_spec_frontmatter": ROLE_SPEC_FRONTMATTER_SCHEMA,
    "mcp_servers": MCP_SERVERS_SCHEMA,
    "pack_manifest": PACK_MANIFEST_SCHEMA,
    "station": STATION_SCHEMA,
}

_TRUE_WORDS = frozenset(_TRUE)
_FALSE_WORDS = frozenset(_FALSE)


def validate(kind: str, data: object) -> list[str]:
    """Errors (empty = valid) validating ``data`` against kind's schema.

    Runs the structured-output subset validator, then the kind's extra
    rules the subset cannot express (event names, id/name patterns,
    boolean words, transport completeness, manifest key set). Unknown
    schema keywords validate less, never raise.
    """
    schema = SCHEMAS.get(kind)
    if schema is None:
        return [f"$: unknown plugin kind {kind!r} "
                f"(known: {', '.join(sorted(SCHEMAS))})"]
    errors = list(validate_json_schema(data, schema))
    extra = _EXTRA_CHECKS.get(kind)
    if extra is not None and isinstance(data, (dict,)):
        errors.extend(extra(data))
    return errors


def _check_hooks(data: dict) -> list[str]:
    """Event keys outside _VALID_EVENTS: the loader ignores them."""
    out: list[str] = []
    hooks = data.get("hooks")
    if isinstance(hooks, dict):
        for event in hooks:
            if event not in HOOK_EVENTS:
                out.append(f"$.hooks.{event}: not a hook event "
                           f"(loader events: {', '.join(HOOK_EVENTS)})")
    return out


def _check_mcp(data: dict) -> list[str]:
    """Each server must be startable: stdio wants command, HTTP wants url."""
    out: list[str] = []
    servers = data.get("servers")
    if isinstance(servers, dict):
        for name, cfg in servers.items():
            if not isinstance(cfg, dict):
                continue
            ttype = str(cfg.get("type", "")).strip().lower()
            if ttype not in MCP_TRANSPORT_TYPES and not cfg.get("url") \
                    and not str(cfg.get("command", "")).strip():
                out.append(f"$.servers.{name}: stdio server without a "
                           "command and no url/type — the loader cannot "
                           "start it")
    return out


def _check_manifest(data: dict) -> list[str]:
    """A top-level key no manifest loader reads is worth naming."""
    out: list[str] = []
    for key in data:
        if key not in MANIFEST_KEYS:
            out.append(f"$.{key}: no pack-manifest loader reads this key")
    return out


def _check_words(scheme: str, words_true=_TRUE_WORDS,
                 words_false=_FALSE_WORDS):
    """A frontmatter value read as a boolean by word, not by type."""
    def check(data: dict) -> list[str]:
        raw = data.get(scheme)
        if raw is None:
            return []
        value = str(raw).strip().lower()
        if value in words_true or value in words_false:
            return []
        return [f"$.{scheme}: {raw!r} is neither true nor false "
                f"(loader words: {', '.join(sorted(words_true | words_false))})"]
    return check


def _check_station(data: dict) -> list[str]:
    """The station rules the JSON-Schema subset cannot express.

    Delegates to ``delfin.agent.stations.spec.check_station_document``,
    which is the ONE place those rules live (``load_station_file`` calls
    it too), so ``plugins validate`` and the parser cannot disagree. The
    import is lazy: ``stations.spec`` imports ROLE_ID_PATTERN from this
    module at load time, so a module-level import would be a cycle.
    """
    from .stations.spec import check_station_document
    return check_station_document(data)


_EXTRA_CHECKS = {
    "hooks": _check_hooks,
    "mcp_servers": _check_mcp,
    "pack_manifest": _check_manifest,
    "role_spec_frontmatter": _check_words("scope_lock"),
    "station": _check_station,
}


def name_ok(pattern: str, value: str) -> bool:
    """``value`` matches the loader pattern (compiled from the loader's
    own compiled regex source) — used by the file-level checks in
    cli_plugins, which is where the file stem is known."""
    try:
        return re.match(pattern, value) is not None
    except re.error:
        return False


def schema_snapshot_path() -> Path:
    """Where the golden snapshots live (delfin/agent/pack/contract/)."""
    return Path(__file__).resolve().parent / "pack" / "contract"


def _role_tool_group_key() -> str:
    """Which frontmatter key ``role_specs`` turns into ``tool_groups``.

    Asked of the loader, never copied from it. The spellings a rename
    would plausibly take are probed ONE AT A TIME through
    ``role_specs._read_spec``; the key whose probe comes back with
    ``tool_groups == ("office",)`` is the answer. A rename therefore MOVES
    this value and reddens the golden comparison — a copy of the string in
    a schema could never do that.

    A loader that reads a spelling outside the probed set answers ``""``:
    the pin then records that nothing is known rather than something
    wrong, and ``loader_patterns`` is what a reviewer reads to notice.

    Called only from :func:`loader_patterns` — reached by the snapshot
    command and the drift test, never at import time. Cost: one temporary
    directory and up to four 4-line files.
    """
    from .role_specs import _read_spec

    answer = "office"
    candidates = ("tool_group", "tool_groups", "tool-group", "group")
    with tempfile.TemporaryDirectory(prefix="delfin-contract-probe-") as d:
        for key in candidates:
            path = Path(d) / f"{key.replace('-', '_')}.md"
            path.write_text(
                f"---\nid: {path.stem}\n{key}: {answer}\n---\nbody\n",
                encoding="utf-8")
            spec = _read_spec(path)
            if spec is not None and spec.tool_groups == (answer,):
                return key
    return ""


def loader_patterns() -> dict[str, object]:
    """Every loader-derived pin a JSON schema cannot express.

    The schemas pin shapes; these pin the loader constants that decide
    whether a shape is READ at all — the name patterns a file must match
    to load, the word sets a boolean field accepts, and the frontmatter
    key the role loader maps to a tool group. They live in the golden as
    data, so a loader change that moves one of them reddens the same
    comparison a schema change does, and only a ``CONTRACT_VERSION`` bump
    says the meaning changed.
    """
    return {
        "skill_name": SKILL_NAME_PATTERN,
        "slash_command_name": SLASH_NAME_PATTERN,
        "role_id": ROLE_ID_PATTERN,
        "role_tool_group_key": _role_tool_group_key(),
        "role_bool_true_words": sorted(_TRUE_WORDS),
        "role_bool_false_words": sorted(_FALSE_WORDS),
    }


def snapshot_document() -> dict[str, object]:
    """The pinned document: version, schemas and loader-derived patterns."""
    return {
        "contract_version": CONTRACT_VERSION,
        "schemas": SCHEMAS,
        "loader_patterns": loader_patterns(),
    }


def _snapshot_texts() -> dict[str, str]:
    """File name -> the exact text the golden holds for it."""
    texts = {"contract.schema.json": json.dumps(
        snapshot_document(), indent=2, sort_keys=True)}
    for kind, schema in SCHEMAS.items():
        texts[f"{kind}.schema.json"] = json.dumps(
            schema, indent=2, sort_keys=True)
    return {name: text + "\n" for name, text in texts.items()}


#: The tracked golden directory was written and already said the same thing.
STATE_CURRENT = "current"
#: The tracked golden directory was written, carrying pins it did not have.
STATE_ABSENT = "absent"
#: The tracked golden directory was NOT written: a carried pin moved while
#: ``CONTRACT_VERSION`` stands unchanged.
STATE_MOVED = "moved"
#: Some other directory was written (the CLI default).
STATE_ELSEWHERE = "elsewhere"


@dataclass
class SnapshotResult:
    """What :func:`write_golden_snapshots` did, and why it did nothing."""

    directory: Path
    written: tuple[str, ...] = ()
    refusal: str = ""
    #: Which of the ``STATE_*`` outcomes this run had.
    state: str = STATE_ELSEWHERE
    #: Pins this run would install that the tracked document never carried.
    absent: tuple[str, ...] = ()


def write_golden_snapshots(out: Path | str) -> SnapshotResult:
    """Write the derived snapshots into ``out`` — never into the package.

    ``out`` is the caller's decision (the CLI's ``--out``, a test's
    ``tmp_path``), so no run of the command can silently rewrite the
    TRACKED goldens: a regeneration that healed a moved contract in place
    would make the drift comparison fail once and pass on the next run,
    which is a pin that cannot pin.

    The one thing it refuses: writing the TRACKED directory when a pin the
    tracked document ALREADY CARRIES holds a different value than the
    loader does now, while ``CONTRACT_VERSION`` is unchanged. That
    difference IS the contract moving, and the compatibility promise
    (docs/PLUGINS.md) says it must not be recorded without a version bump —
    so the refusal names the version and writes nothing at all (a
    half-written golden set is worse than none).

    A pin the tracked document does not carry yet is not a move of it: the
    golden cannot be comparing that value, so writing its first value
    changes no meaning the version promises. ``STATE`` is that
    distinction — ``moved`` refuses, ``absent`` installs, ``current``
    writes the same bytes back.

    Returns a :class:`SnapshotResult`; ``refusal`` empty means written.
    """
    target = Path(out).expanduser()
    texts = _snapshot_texts()
    derived = json.loads(texts["contract.schema.json"])
    tracked = schema_snapshot_path().resolve()
    try:
        resolved = target.resolve()
    except (OSError, RuntimeError):
        resolved = None
    state, absent = STATE_CURRENT, ()
    if resolved is not None and resolved == tracked:
        pin = target / "contract.schema.json"
        try:
            pinned = json.loads(pin.read_text(encoding="utf-8"))
        except FileNotFoundError:
            pinned = None            # no pin yet: the first one is written
        except (OSError, ValueError) as exc:
            # A pin that exists but cannot be read is not a pin to overwrite:
            # writing the derived golden over it would heal a broken pin with
            # whatever the code now says (measured: written, then an
            # UnboundLocalError).
            return SnapshotResult(
                directory=target, state=STATE_MOVED,
                refusal=(f"the tracked contract pin cannot be read "
                         f"({type(exc).__name__}); restore it from git before "
                         f"writing goldens -- nothing was written"))
        if pinned is not None and not isinstance(pinned, dict):
            return SnapshotResult(
                directory=target, state=STATE_MOVED,
                refusal=("the tracked contract pin is not a JSON object; "
                         "restore it from git -- nothing was written"))
        if isinstance(pinned, dict):
            if pinned.get("contract_version") == CONTRACT_VERSION:
                moved = _moved_pins(pinned, derived)
                if moved:
                    return SnapshotResult(
                        directory=target,
                        state=STATE_MOVED,
                        refusal=(
                            "the derived contract differs from the tracked "
                            f"goldens but CONTRACT_VERSION is still "
                            f"{CONTRACT_VERSION}; moved: "
                            + ", ".join(moved)
                            + "; bump CONTRACT_VERSION (the compatibility "
                            "promise) and run this again — nothing was "
                            "written"))
            state = STATE_CURRENT
            absent = tuple(_absent_pins(pinned, derived))
            if absent:
                state = STATE_ABSENT
    target.mkdir(parents=True, exist_ok=True)
    written: list[str] = []
    for name, text in texts.items():
        (target / name).write_text(text, encoding="utf-8")
        written.append(name)
    if resolved is not None and resolved == tracked:
        return SnapshotResult(directory=target, written=tuple(written),
                              state=state, absent=absent)
    return SnapshotResult(directory=target, written=tuple(written),
                          state=STATE_ELSEWHERE)


def _moved_pins(pinned: dict, derived: dict) -> list[str]:
    """The pins ``pinned`` carries that now hold a different value.

    Each is named the way a reader can act on it: ``schemas.<kind>``,
    ``loader_patterns.<key>``, ``contract_version``. A pin absent from the
    tracked document is skipped — there is nothing there to move — and a
    value only the derived side has is a new pin, reported by the caller
    as ``STATE_ABSENT`` rather than as a move.
    """
    out: list[str] = []
    if "contract_version" in pinned \
            and pinned["contract_version"] != derived.get("contract_version"):
        out.append("contract_version")
    for section in ("schemas", "loader_patterns"):
        was = pinned.get(section)
        now = derived.get(section)
        if not isinstance(was, dict):
            continue
        if not isinstance(now, dict):
            out.append(f"{section} (gone)")
            continue
        for key in sorted(was):
            if key not in now:
                out.append(f"{section}.{key} (gone)")
            elif was[key] != now[key]:
                out.append(f"{section}.{key}")
    return out


def _absent_pins(pinned: dict, derived: dict) -> list[str]:
    """The pins ``derived`` carries that ``pinned`` has never carried."""
    out: list[str] = []
    for section in ("schemas", "loader_patterns"):
        was = pinned.get(section)
        now = derived.get(section)
        was = was if isinstance(was, dict) else {}
        now = now if isinstance(now, dict) else {}
        out.extend(f"{section}.{key}" for key in sorted(now) if key not in was)
    return out
