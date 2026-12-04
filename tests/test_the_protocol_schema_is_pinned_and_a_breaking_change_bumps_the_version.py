"""The wire protocol is pinned: a committed golden, a breaking change needs
a version bump, and the TUI types are generated from the definition.

docs/TUI_PROTOCOL.md ("Versioning") states the rule; this test is the
mechanism that enforces it:

- ``delfin.agent.service.protocol.json_schema()`` must equal the committed
  golden ``tests/fixtures/protocol_v1.schema.json``.
- A difference is allowed only when every change is one a client can ignore:
  an added optional field, an added request/result/event type, or a raised
  ``protocolVersion`` with the golden regenerated.
- Any other difference is breaking without a bump, and fails until
  ``PROTOCOL_VERSION`` is raised and a new golden is committed.

Run through the real module the service imports (``worker.py`` reads
``protocol.PROTOCOL_VERSION`` to emit ``worker.ready``), never a copy.
"""

import copy
import json
from pathlib import Path

from delfin.agent.service import protocol

REPO = Path(__file__).resolve().parents[1]
GOLDEN = REPO / "tests" / "fixtures" / "protocol_v1.schema.json"

MISSING = (
    "tests/fixtures/protocol_v1.schema.json is missing: the protocol is not "
    "pinned. Commit the golden of json_schema() (python -m "
    "delfin.agent.service.protocol) so a breaking change cannot land silently."
)


def _load_golden() -> dict:
    if not GOLDEN.exists():
        raise FileNotFoundError(MISSING)
    return json.loads(GOLDEN.read_text(encoding="utf-8"))


def classify_changes(old: dict, new: dict) -> tuple[list[str], list[str]]:
    """Classify drift from the committed golden ``old`` to ``new``.

    Returns (breaking, allowed). Allowed: an added optional field, an added
    request/result/event type, a raised ``protocolVersion``. Everything else
    a client pinned to the old schema cannot ignore is breaking: a removed
    method, a removed or renamed field, a changed field type, a new required
    field, a lowered ``protocolVersion``.
    """
    breaking: list[str] = []
    allowed: list[str] = []
    for family in ("requests", "results", "events"):
        old_methods = old.get(family, {})
        new_methods = new.get(family, {})
        for method, old_spec in old_methods.items():
            if method not in new_methods:
                breaking.append(f"{family}.{method}: removed")
                continue
            new_spec = new_methods[method]
            for field, old_field in old_spec.get("properties", {}).items():
                if field not in new_spec.get("properties", {}):
                    breaking.append(f"{family}.{method}: field removed: {field}")
                elif old_field != new_spec["properties"][field]:
                    breaking.append(
                        f"{family}.{method}: field type changed: {field}")
            for field, spec in new_spec.get("properties", {}).items():
                if field not in old_spec.get("properties", {}):
                    if field in new_spec.get("required", []):
                        breaking.append(
                            f"{family}.{method}: new required field: {field}")
                    else:
                        allowed.append(
                            f"{family}.{method}: optional field added: {field}")
        for method in new_methods.keys() - old_methods.keys():
            allowed.append(f"{family}: type added: {method}")
    old_version = old.get("protocolVersion")
    new_version = new.get("protocolVersion")
    if new_version < old_version:
        breaking.append(f"protocolVersion lowered: {old_version} -> {new_version}")
    elif new_version > old_version:
        allowed.append(f"protocolVersion bumped: {old_version} -> {new_version}")
    return breaking, allowed


def verdict(old: dict, new: dict) -> str:
    """The one-line verdict for schema drift: equal, allowed, or breaking."""
    if old == new:
        return "pinned: the schema matches the golden"
    breaking, allowed = classify_changes(old, new)
    if breaking:
        if new.get("protocolVersion", 0) > old.get("protocolVersion", 0):
            return ("breaking, bumped: regenerate the golden "
                    "(python -m delfin.agent.service.protocol > "
                    "tests/fixtures/protocol_v1.schema.json)")
        return ("breaking without bump: " + "; ".join(breaking)
                + ". Raise PROTOCOL_VERSION and commit a new golden.")
    return ("allowed drift: " + "; ".join(allowed)
            + ". Regenerate the golden to pin it "
            "(python -m delfin.agent.service.protocol > "
            "tests/fixtures/protocol_v1.schema.json)")


def test_the_schema_matches_the_golden():
    assert protocol.json_schema() == _load_golden(), verdict(
        _load_golden(), protocol.json_schema())


def test_a_renamed_field_is_breaking_without_bump():
    renamed = copy.deepcopy(protocol.REQUESTS)
    renamed["session.prompt"] = {
        field if field != "text" else "body": kind
        for field, kind in renamed["session.prompt"].items()
    }
    mutated = protocol.json_schema() | {}
    mutated["requests"] = dict(mutated["requests"])
    mutated["requests"]["session.prompt"] = protocol._object_schema(
        renamed["session.prompt"])
    mutated["protocolVersion"] = protocol.PROTOCOL_VERSION
    breaking, allowed = classify_changes(_load_golden(), mutated)
    assert breaking, ("the checker found nothing breaking in a renamed field; "
                      "it cannot do its job")
    message = verdict(_load_golden(), mutated)
    assert message.startswith("breaking without bump"), message
    assert "session.prompt: field removed: text" in message, message
    assert "session.prompt: new required field: body" in message, message


def test_an_added_optional_field_is_allowed():
    drifted = copy.deepcopy(protocol.json_schema())
    drifted["requests"]["session.prompt"]["properties"]["note"] = {
        "type": "string"}
    breaking, allowed = classify_changes(_load_golden(), drifted)
    assert not breaking, breaking
    assert any("optional field added: note" in line for line in allowed), allowed
    assert verdict(_load_golden(), drifted).startswith("allowed drift")


def test_a_new_event_type_is_allowed():
    drifted = copy.deepcopy(protocol.json_schema())
    drifted["events"]["worker.newKind"] = drifted["events"]["worker.ready"]
    breaking, allowed = classify_changes(_load_golden(), drifted)
    assert not breaking, breaking
    assert any("events: type added: worker.newKind" in line for line in allowed)
    assert verdict(_load_golden(), drifted).startswith("allowed drift")


def test_a_bumped_version_with_a_stale_golden_says_so():
    drifted = copy.deepcopy(protocol.json_schema())
    drifted["protocolVersion"] = protocol.PROTOCOL_VERSION + 1
    drifted["requests"]["session.prompt"]["properties"]["text"] = {
        "type": "integer"}
    message = verdict(_load_golden(), drifted)
    assert message.startswith("breaking, bumped"), message


def test_the_committed_tui_types_match_the_live_protocol():
    """The TUI's generated.ts is derived from the live protocol, not a stale
    copy of it — proven without a host lookup: regenerate the schema with
    the same entry point gen-protocol.ts reads (python -m
    delfin.agent.service.protocol) and check the committed types carry every
    request, result and event name the golden pins. CI's tui.yml job runs
    the bun-side 'gen-protocol.ts --check' unconditionally as well; this
    half runs on every machine, so the guarantee binds to DELFIN alone."""
    generated = (REPO / "tui" / "src" / "protocol" / "generated.ts").read_text(
        encoding="utf-8")
    schema = protocol.json_schema()
    for family in ("requests", "results", "events"):
        for name in schema[family]:
            assert f'"{name}"' in generated or f"'{name}'" in generated, (
                f"tui/src/protocol/generated.ts does not mention {family} "
                f"type {name!r}: the committed types are stale against "
                "delfin.agent.service.protocol — regenerate with "
                "bun scripts/gen-protocol.ts (inside tui/)")
