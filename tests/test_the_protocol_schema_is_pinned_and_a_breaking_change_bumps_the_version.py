"""The wire protocol is pinned: each release is frozen, and a breaking change
needs a version bump.

``delfin.agent.service.protocol`` is the single definition of every message
(``json_schema()`` is what ``python -m delfin.agent.service.protocol`` prints
and what the TUI's generated types are made from). docs/TUI_PROTOCOL.md states
the versioning rule in prose; this test is the mechanism that enforces it.
It mirrors the SDK's ``releases`` history (tests/test_sdk_surface_is_frozen.py):

- ``tests/fixtures/protocol_v{N}.schema.json`` is the FROZEN release record of
  protocol version N: written once, when N is introduced, and never
  regenerated. A new version adds a new file; the old ones stay.
- ``tests/fixtures/protocol_releases.json`` is the history, keyed by version
  like the SDK's ``releases``. Each entry carries the ``sha256`` of its frozen
  record (canonical JSON), so regenerating ``protocol_v{N}`` in place is red,
  and the ``additions`` made under N (below).
- The live ``json_schema()`` is classified against every frozen record with
  ``classify_changes``. A breaking difference — a removed method or field, a
  renamed field, a changed field type, a new required field, a lowered
  ``protocolVersion``, a changed or removed error code — is red unless
  ``PROTOCOL_VERSION`` is greater than N.
- Additive drift (an optional field, a new request/result/event type, a new
  error code) is what the protocol allows WITHOUT a bump, so it cannot go
  into a new frozen record. It is recorded in the current version's
  ``additions``: the exact lines ``classify_changes`` reports against that
  version's frozen record. An unrecorded addition is red (nothing reaches
  the wire unreviewed), and a recorded addition that is gone again is
  breaking: once it shipped under version N, a client may rely on it.

There is no exact-equality pin of the live schema. What stops a silent break
is that the record it is checked against is never regenerated; editing a
frozen record AND its hash together is still possible, but it is two
deliberate edits to release files, visible in any review.
Every mutation below goes through the real ``protocol.json_schema()`` (the
worker's own function), never a copy of the schema.
"""

from __future__ import annotations

import copy
import hashlib
import json
import re
import sys
from pathlib import Path

import pytest

try:
    from delfin.agent.service import protocol
except ImportError:  # a base tree without the service: every test fails its own
    class _Absent:
        def __getattr__(self, name):
            raise AssertionError(
                "delfin.agent.service.protocol does not exist on this tree")

    protocol = _Absent()

REPO = Path(__file__).resolve().parents[1]
RECORDS = REPO / "tests" / "fixtures"
RELEASES = RECORDS / "protocol_releases.json"

FREEZE = ("python -m delfin.agent.service.protocol > "
          "tests/fixtures/protocol_v{N}.schema.json")

_RECORD_NAME = re.compile(r"^protocol_v(\d+)\.schema\.json$")

#: The line ``classify_changes`` writes for a raised version: the bump itself,
#: not an addition to record.
_BUMP = "protocolVersion bumped"


def frozen_records() -> dict[int, dict]:
    """``{N: schema}`` for every committed ``protocol_v{N}.schema.json``."""
    records: dict[int, dict] = {}
    for path in sorted(RECORDS.glob("protocol_v*.schema.json")):
        match = _RECORD_NAME.match(path.name)
        if match:
            records[int(match.group(1))] = json.loads(
                path.read_text(encoding="utf-8"))
    return records


def release_history() -> dict[str, dict]:
    """``{"N": {"sha256": ..., "additions": [...]}}`` from the history file."""
    return json.loads(RELEASES.read_text(encoding="utf-8"))


def record_hash(schema: dict) -> str:
    """The content hash a release entry pins: canonical, whitespace-free."""
    return hashlib.sha256(json.dumps(schema, sort_keys=True).encode(
        "utf-8")).hexdigest()


def classify_changes(old: dict, new: dict) -> tuple[list[str], list[str]]:
    """Classify drift from the frozen release record ``old`` to ``new``.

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


def check_protocol_history(records: dict[int, dict],
                           releases: dict[str, dict],
                           live: dict) -> list[str]:
    """Problems (empty = fine) between every frozen release and ``live``.

    The protocol's counterpart of ``check_release_history`` for the SDK:
    breaking drift from release N needs ``PROTOCOL_VERSION > N``; additive
    drift from the CURRENT release must be exactly what its ``additions``
    record; every frozen record must still hash to what its release entry
    pins. A missing history fails closed.
    """
    if not records or not isinstance(releases, dict) or not releases:
        raise AssertionError(
            "no tests/fixtures/protocol_v{N}.schema.json or no "
            f"{RELEASES.name}: the protocol has no frozen release record, so "
            "a breaking change would pass. Commit the record of the current "
            f"version once (`{FREEZE}`) and its entry in {RELEASES.name}.")
    current = live.get("protocolVersion")
    problems: list[str] = []
    if current not in records:
        problems.append(
            f"PROTOCOL_VERSION {current} has no frozen record: commit it once "
            f"(`{FREEZE.format(N=current)}`) and keep the older ones")
    for version, record in sorted(records.items()):
        if record.get("protocolVersion") != version:
            problems.append(
                f"protocol_v{version}.schema.json records protocolVersion "
                f"{record.get('protocolVersion')}: the file name and its "
                "content must name the same release")
            continue
        entry = releases.get(str(version))
        if not isinstance(entry, dict) or "sha256" not in entry:
            problems.append(
                f"protocol_v{version}.schema.json has no entry with a sha256 "
                f"in {RELEASES.name}: a frozen record nothing pins can be "
                "regenerated in place")
        elif entry["sha256"] != record_hash(record):
            problems.append(
                f"protocol_v{version}.schema.json no longer matches the "
                f"sha256 {RELEASES.name} pins for it: a release record is "
                "frozen. A changed protocol goes into a NEW version and its "
                f"own record (`{FREEZE}`).")
        breaking, allowed = classify_changes(record, live)
        if breaking and not current > version:
            problems.append(
                f"breaking change since protocol v{version} without a bump: "
                + "; ".join(breaking)
                + ". Raise PROTOCOL_VERSION and freeze the new version in "
                f"its own record (`{FREEZE}`); never regenerate "
                f"protocol_v{version}.schema.json.")
        if version != current:
            continue
        drift = {line for line in allowed if not line.startswith(_BUMP)}
        promised = set((entry or {}).get("additions", []))
        for line in sorted(drift - promised):
            problems.append(
                f"unrecorded addition to protocol v{version}: {line}. "
                f"Add the line to {RELEASES.name} under "
                f"[\"{version}\"][\"additions\"].")
        for line in sorted(promised - drift):
            problems.append(
                f"breaking change in protocol v{version}: the recorded "
                f"addition '{line}' is gone. It shipped under v{version}, so "
                "taking it back needs a bump.")
    return problems


def test_the_live_schema_honours_every_frozen_release():
    """The enforcement: live schema vs every frozen record + the additions."""
    problems = check_protocol_history(frozen_records(), release_history(),
                                      protocol.json_schema())
    assert not problems, "\n".join(problems)


# --------------------------------------------------------------------------
# the classifier on single mutations
# --------------------------------------------------------------------------

def _v1() -> dict:
    return frozen_records()[1]


def test_a_removed_field_is_breaking():
    """Drop one field from ``session.prompt``: breaking, and it names it."""
    mutated = copy.deepcopy(protocol.json_schema())
    spec = mutated["requests"]["session.prompt"]
    del spec["properties"]["text"]
    spec["required"] = [f for f in spec["required"] if f != "text"]
    breaking, _allowed = classify_changes(_v1(), mutated)
    assert any("session.prompt: field removed: text" in line
               for line in breaking), breaking


def test_a_renamed_field_is_breaking():
    """Rename ``text`` to ``body``: both halves of the rename are breaking."""
    renamed = {("body" if field == "text" else field): kind
               for field, kind in protocol.REQUESTS["session.prompt"].items()}
    mutated = copy.deepcopy(protocol.json_schema())
    mutated["requests"]["session.prompt"] = protocol._object_schema(renamed)
    breaking, _allowed = classify_changes(_v1(), mutated)
    assert "requests.session.prompt: field removed: text" in breaking, breaking
    assert ("requests.session.prompt: new required field: body"
            in breaking), breaking


def test_a_changed_error_code_is_breaking():
    """Clients branch on the numeric codes; renumbering one breaks them."""
    mutated = copy.deepcopy(protocol.json_schema())
    mutated["errors"]["NOT_ALLOWED"] = mutated["errors"]["NOT_ALLOWED"] + 1
    breaking, _allowed = classify_changes(_v1(), mutated)
    assert any("errors.NOT_ALLOWED: code changed" in line
               for line in breaking), breaking


def test_a_new_required_field_is_breaking():
    """A field every old client now has to send is not additive."""
    mutated = copy.deepcopy(protocol.json_schema())
    spec = mutated["requests"]["session.prompt"]
    spec["properties"]["requiredNew"] = {"type": "string"}
    spec["required"] = list(spec["required"]) + ["requiredNew"]
    breaking, _allowed = classify_changes(_v1(), mutated)
    assert any("new required field: requiredNew" in line
               for line in breaking), breaking


def test_a_new_event_type_is_additive():
    """A new event kind is additive: a client that ignores it is unharmed."""
    drifted = copy.deepcopy(protocol.json_schema())
    drifted["events"]["worker.newKind"] = drifted["events"]["worker.ready"]
    breaking, allowed = classify_changes(_v1(), drifted)
    assert not breaking, breaking
    assert "events: type added: worker.newKind" in allowed, allowed


# --------------------------------------------------------------------------
# the real guard, wired: its shipped test against a mutated live schema
# --------------------------------------------------------------------------

def _live_with(monkeypatch, mutate) -> None:
    schema = copy.deepcopy(protocol.json_schema())
    mutate(schema)
    monkeypatch.setattr(protocol, "json_schema", lambda: schema)


def _drop_replay_turns(schema: dict) -> None:
    del schema["requests"]["session.replay"]["properties"]["turns"]


def test_a_dropped_field_without_a_bump_is_red(monkeypatch):
    """``turns`` leaves ``session.replay``: red, however the files are
    regenerated, because protocol_v1 is not one of them."""
    _live_with(monkeypatch, _drop_replay_turns)
    with pytest.raises(AssertionError,
                       match="session.replay: field removed: turns"):
        test_the_live_schema_honours_every_frozen_release()


def test_a_dropped_method_without_a_bump_is_red(monkeypatch):
    _live_with(monkeypatch,
               lambda s: s["requests"].pop("session.replay"))
    with pytest.raises(AssertionError,
                       match="requests.session.replay: removed"):
        test_the_live_schema_honours_every_frozen_release()


def _add_note(schema: dict) -> None:
    schema["requests"]["session.prompt"]["properties"]["note"] = {
        "type": "string"}


NOTE = "requests.session.prompt: optional field added: note"


def _releases_file(monkeypatch, tmp_path, releases: dict) -> None:
    fake = tmp_path / "protocol_releases.json"
    fake.write_text(json.dumps(releases), encoding="utf-8")
    monkeypatch.setattr(sys.modules[__name__], "RELEASES", fake)


def test_a_recorded_addition_without_a_bump_is_green(monkeypatch, tmp_path):
    """The other side of the rule: an optional field, recorded, passes."""
    _live_with(monkeypatch, _add_note)
    shipped = release_history()
    shipped["1"]["additions"].append(NOTE)
    _releases_file(monkeypatch, tmp_path, shipped)
    test_the_live_schema_honours_every_frozen_release()


def test_an_unrecorded_addition_is_red(monkeypatch):
    _live_with(monkeypatch, _add_note)
    with pytest.raises(AssertionError, match="unrecorded addition"):
        test_the_live_schema_honours_every_frozen_release()


def test_a_recorded_addition_that_is_gone_again_is_red(monkeypatch,
                                                       tmp_path):
    """Taking back what shipped under v1 is a removal like any other."""
    shipped = release_history()
    shipped["1"]["additions"].append(NOTE)
    _releases_file(monkeypatch, tmp_path, shipped)
    with pytest.raises(AssertionError, match="recorded addition .* is gone"):
        test_the_live_schema_honours_every_frozen_release()


def test_a_bump_with_a_new_frozen_record_makes_the_break_green(monkeypatch,
                                                               tmp_path):
    """Drop ``turns`` and raise the version to 2: v1 stays frozen, v2 is
    frozen beside it, and the guard is green."""
    def bump(schema: dict) -> None:
        _drop_replay_turns(schema)
        schema["protocolVersion"] = 2

    _live_with(monkeypatch, bump)
    records = tmp_path / "records"
    records.mkdir()
    (records / "protocol_v1.schema.json").write_text(
        json.dumps(_v1()), encoding="utf-8")
    (records / "protocol_v2.schema.json").write_text(
        json.dumps(protocol.json_schema()), encoding="utf-8")
    monkeypatch.setattr(sys.modules[__name__], "RECORDS", records)
    releases = release_history()
    releases["2"] = {"sha256": record_hash(protocol.json_schema()),
                     "additions": []}
    _releases_file(monkeypatch, tmp_path, releases)
    test_the_live_schema_honours_every_frozen_release()


def test_a_bump_without_its_frozen_record_is_red(monkeypatch):
    def bump(schema: dict) -> None:
        schema["protocolVersion"] = 2

    _live_with(monkeypatch, bump)
    with pytest.raises(AssertionError, match="has no frozen record"):
        test_the_live_schema_honours_every_frozen_release()


def test_regenerating_a_frozen_record_in_place_is_red(monkeypatch,
                                                     tmp_path):
    """The reported hole: drop ``turns`` and regenerate protocol_v1 with no
    bump. The live schema then equals the record, and the release history
    still refuses it, because v1 no longer hashes to what v1 shipped as."""
    _live_with(monkeypatch, _drop_replay_turns)
    records = tmp_path / "records"
    records.mkdir()
    (records / "protocol_v1.schema.json").write_text(
        json.dumps(protocol.json_schema()), encoding="utf-8")
    monkeypatch.setattr(sys.modules[__name__], "RECORDS", records)
    with pytest.raises(AssertionError, match="release record is frozen"):
        test_the_live_schema_honours_every_frozen_release()


def test_no_history_fails_closed():
    live = protocol.json_schema()
    for records, releases in (({}, release_history()),
                              (frozen_records(), {}),
                              (frozen_records(), [])):
        with pytest.raises(AssertionError, match="no frozen release record"):
            check_protocol_history(records, releases, live)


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
