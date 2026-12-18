"""The wire protocol is pinned: a committed golden, and a breaking change
needs a version bump.

``delfin.agent.service.protocol`` is the single definition of every message
(``json_schema()`` is what ``python -m delfin.agent.service.protocol`` prints
and what the TUI's generated types are made from). docs/TUI_PROTOCOL.md states
the versioning rule in prose; this test is the mechanism that enforces it:

- ``json_schema()`` must equal the committed golden
  ``tests/fixtures/protocol_v1.schema.json``.
- A difference is allowed only when a client pinned to the old schema can
  ignore it: an added optional field, an added request/result/event type, or
  a raised ``protocolVersion``.
- Any other difference — a removed method or field, a renamed field, a
  changed field type, a new required field, a lowered ``protocolVersion``, a
  changed or removed error code — is breaking, and stays red until
  ``PROTOCOL_VERSION`` is raised and a new golden is committed.

Every mutation below goes through the real ``protocol.json_schema()`` (the
worker's own function), never a copy of the schema, so a change in how the
schema is built cannot slip past either.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

try:
    from delfin.agent.service import protocol
except ImportError:  # a base tree without the service: every test fails its own
    class _Absent:
        def __getattr__(self, name):
            raise AssertionError(
                "delfin.agent.service.protocol does not exist on this tree")

    protocol = _Absent()

REPO = Path(__file__).resolve().parents[1]
GOLDEN = REPO / "tests" / "fixtures" / "protocol_v1.schema.json"

REGEN = ("python -m delfin.agent.service.protocol > "
         "tests/fixtures/protocol_v1.schema.json")

MISSING = (
    "tests/fixtures/protocol_v1.schema.json is missing: the protocol is not "
    f"pinned. Commit the golden (`{REGEN}`) so a breaking change cannot land "
    "silently.")


def _load_golden() -> dict:
    if not GOLDEN.exists():
        raise FileNotFoundError(MISSING)
    return json.loads(GOLDEN.read_text(encoding="utf-8"))


def classify_changes(old: dict, new: dict) -> tuple[list[str], list[str]]:
    """Classify drift from the committed golden ``old`` to ``new``.

    Returns ``(breaking, allowed)``. Allowed: an added optional field, an
    added request/result/event type, a raised ``protocolVersion``. Everything
    else a client pinned to the old schema cannot ignore is breaking: a
    removed method, a removed or renamed field, a changed field type, a new
    required field, a lowered ``protocolVersion``, a changed error code.
    """
    breaking: list[str] = []
    allowed: list[str] = []

    families = [("requests", "requests"), ("results", "results"),
                ("events", "events"),
                ("service.requests", "requests"),
                ("service.results", "results"),
                ("service.events", "events")]
    for label, key in families:
        old_methods = old.get("service", {}).get(key, {}) if label.startswith(
            "service.") else old.get(key, {})
        new_methods = new.get("service", {}).get(key, {}) if label.startswith(
            "service.") else new.get(key, {})
        for method, old_spec in old_methods.items():
            if method not in new_methods:
                breaking.append(f"{label}.{method}: removed")
                continue
            new_spec = new_methods[method]
            for field, old_field in old_spec.get("properties", {}).items():
                if field not in new_spec.get("properties", {}):
                    breaking.append(
                        f"{label}.{method}: field removed: {field}")
                elif old_field != new_spec["properties"][field]:
                    breaking.append(
                        f"{label}.{method}: field type changed: {field}")
            for field in new_spec.get("properties", {}):
                if field in old_spec.get("properties", {}):
                    continue
                if field in new_spec.get("required", []):
                    breaking.append(
                        f"{label}.{method}: new required field: {field}")
                else:
                    allowed.append(
                        f"{label}.{method}: optional field added: {field}")
        for method in new_methods:
            if method not in old_methods:
                allowed.append(f"{label}: type added: {method}")

    # The sessionSummary and attentionItem shapes are service objects, not
    # keyed by method: a removed field there is breaking the same way.
    for name in ("sessionSummary", "attentionItem"):
        old_spec = old.get("service", {}).get(name, {})
        new_spec = new.get("service", {}).get(name, {})
        for field, old_field in old_spec.get("properties", {}).items():
            if field not in new_spec.get("properties", {}):
                breaking.append(f"service.{name}: field removed: {field}")
            elif old_field != new_spec["properties"][field]:
                breaking.append(
                    f"service.{name}: field type changed: {field}")
        for field in new_spec.get("properties", {}):
            if field not in old_spec.get("properties", {}):
                if field in new_spec.get("required", []):
                    breaking.append(
                        f"service.{name}: new required field: {field}")
                else:
                    allowed.append(
                        f"service.{name}: optional field added: {field}")

    if old.get("durableEvents") != new.get("durableEvents"):
        # A durable event that stops being durable loses its replay contract.
        breaking.append("durableEvents changed")

    old_errors, new_errors = old.get("errors", {}), new.get("errors", {})
    for code_name, value in old_errors.items():
        if code_name not in new_errors:
            breaking.append(f"errors.{code_name}: removed")
        elif new_errors[code_name] != value:
            breaking.append(f"errors.{code_name}: code changed")
    for code_name in new_errors:
        if code_name not in old_errors:
            allowed.append(f"errors.{code_name}: added")

    old_version = old.get("protocolVersion")
    new_version = new.get("protocolVersion")
    if new_version < old_version:
        breaking.append(
            f"protocolVersion lowered: {old_version} -> {new_version}")
    elif new_version > old_version:
        allowed.append(
            f"protocolVersion bumped: {old_version} -> {new_version}")
    return breaking, allowed


def verdict(old: dict, new: dict) -> str:
    """The one-line verdict for schema drift: pinned, allowed, or breaking."""
    if old == new:
        return "pinned: the schema matches the golden"
    breaking, allowed = classify_changes(old, new)
    if breaking:
        if new.get("protocolVersion", 0) > old.get("protocolVersion", 0):
            return ("breaking, bumped: regenerate the golden "
                    f"(`{REGEN}`)")
        return ("breaking without bump: " + "; ".join(breaking)
                + ". Raise PROTOCOL_VERSION and commit a new golden.")
    return ("allowed drift: " + "; ".join(allowed)
            + f". Regenerate the golden to pin it (`{REGEN}`).")


def test_the_schema_matches_the_golden():
    """The live schema is exactly the committed golden."""
    assert protocol.json_schema() == _load_golden(), verdict(
        _load_golden(), protocol.json_schema())


def test_a_removed_field_is_breaking_without_a_bump():
    """Drop one field from ``session.prompt``: red, and it names the field.

    This is the mutation the pin exists for: a field removed from the wire
    is invisible until a client asks for it.
    """
    mutated = copy.deepcopy(protocol.json_schema())
    spec = mutated["requests"]["session.prompt"]
    del spec["properties"]["text"]
    spec["required"] = [f for f in spec["required"] if f != "text"]
    mutated["protocolVersion"] = protocol.PROTOCOL_VERSION
    breaking, _allowed = classify_changes(_load_golden(), mutated)
    assert any("session.prompt: field removed: text" in line
               for line in breaking), breaking
    message = verdict(_load_golden(), mutated)
    assert message.startswith("breaking without bump"), message


def test_a_renamed_field_is_breaking_without_a_bump():
    """Rename ``text`` to ``body``: both halves of the rename are breaking."""
    renamed = {("body" if field == "text" else field): kind
               for field, kind in protocol.REQUESTS["session.prompt"].items()}
    mutated = copy.deepcopy(protocol.json_schema())
    mutated["requests"]["session.prompt"] = protocol._object_schema(renamed)
    mutated["protocolVersion"] = protocol.PROTOCOL_VERSION
    breaking, _allowed = classify_changes(_load_golden(), mutated)
    assert breaking, ("the checker found nothing breaking in a renamed field; "
                      "it cannot do its job")
    message = verdict(_load_golden(), mutated)
    assert message.startswith("breaking without bump"), message
    assert "session.prompt: field removed: text" in message, message
    assert "session.prompt: new required field: body" in message, message


def test_a_removed_request_method_is_breaking_without_a_bump():
    """A whole request disappearing is the most breaking change there is."""
    mutated = copy.deepcopy(protocol.json_schema())
    del mutated["requests"]["session.replay"]
    breaking, _allowed = classify_changes(_load_golden(), mutated)
    assert any("requests.session.replay: removed" in line
               for line in breaking), breaking
    assert verdict(_load_golden(), mutated).startswith("breaking without bump")


def test_a_changed_error_code_is_breaking_without_a_bump():
    """Clients branch on the numeric codes; renumbering one breaks them."""
    mutated = copy.deepcopy(protocol.json_schema())
    mutated["errors"]["NOT_ALLOWED"] = mutated["errors"]["NOT_ALLOWED"] + 1
    breaking, _allowed = classify_changes(_load_golden(), mutated)
    assert any("errors.NOT_ALLOWED: code changed" in line
               for line in breaking), breaking
    assert verdict(_load_golden(), mutated).startswith("breaking without bump")


def test_a_new_required_field_is_breaking_without_a_bump():
    """A field every old client now has to send is not additive."""
    mutated = copy.deepcopy(protocol.json_schema())
    spec = mutated["requests"]["session.prompt"]
    spec["properties"]["requiredNew"] = {"type": "string"}
    spec["required"] = list(spec["required"]) + ["requiredNew"]
    breaking, _allowed = classify_changes(_load_golden(), mutated)
    assert any("new required field: requiredNew" in line
               for line in breaking), breaking


def test_an_added_optional_field_is_allowed():
    """The other side of the rule: a new optional field must NOT be red."""
    drifted = copy.deepcopy(protocol.json_schema())
    drifted["requests"]["session.prompt"]["properties"]["note"] = {
        "type": "string"}
    breaking, allowed = classify_changes(_load_golden(), drifted)
    assert not breaking, breaking
    assert any("optional field added: note" in line for line in allowed), allowed
    assert verdict(_load_golden(), drifted).startswith("allowed drift")


def test_a_new_event_type_is_allowed():
    """A new event kind is additive: a client that ignores it is unharmed."""
    drifted = copy.deepcopy(protocol.json_schema())
    drifted["events"]["worker.newKind"] = drifted["events"]["worker.ready"]
    breaking, allowed = classify_changes(_load_golden(), drifted)
    assert not breaking, breaking
    assert any("events: type added: worker.newKind" in line
               for line in allowed), allowed
    assert verdict(_load_golden(), drifted).startswith("allowed drift")


def test_a_bumped_version_with_a_stale_golden_says_so():
    """After a bump the drift is still there, and the message says what to do."""
    drifted = copy.deepcopy(protocol.json_schema())
    drifted["protocolVersion"] = protocol.PROTOCOL_VERSION + 1
    drifted["requests"]["session.prompt"]["properties"]["text"] = {
        "type": "integer"}
    message = verdict(_load_golden(), drifted)
    assert message.startswith("breaking, bumped"), message


def test_the_committed_tui_types_match_the_live_protocol():
    """``tui/src/protocol/generated.ts`` carries every name the schema has.

    The TUI's types are GENERATED from ``json_schema()``; the generated file
    is committed, so it can go stale. CI's tui job runs the bun-side check;
    this half needs only Python, so the guarantee binds to DELFIN alone and
    runs on any machine.
    """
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
