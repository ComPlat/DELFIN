"""F1, F7 and F9 fail closed -- and the healthy path each one guards is intact.

``tests/test_the_foundation_evidence_names_three_unfixed_gaps.py`` pins the
three gaps ``test-evidence/the-foundation-claims.md`` measured, with a STRICT
``xfail`` on each. This file is the same three claims with no marker, so it is
red on a tree that has not fixed them (the file is not there) and green on one
that has. Each test names the input that would make it fail.

Every test here drives the component that makes the decision: the verdict
function ``blocking_findings``, the store reader ``guard.model_holds`` /
``wave.held_by_mass_failure``, and the posture LAYER ``_audit_log`` whose value
``missing_required`` consumes. The end-to-end consequence of the two of them
(the start door refusing, ``cli.main`` exiting 2) is measured by the pinned
test file; what is measured here is the decision itself, because that is where
a regression would land silently.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from delfin.agent import security_posture
from delfin.agent.swarm import guard, land, landcheck, wave

_MODEL = "alias-a-model-the-tick-holds"


# -- F1: a duty that measured nothing is not a clean one ----------------------

def test_an_unmeasured_duty_blocks_and_a_measured_one_does_not():
    """F1. The failing input is the first dict: no merge, no tests, and the
    cage left at its default ``available: True`` -- the shape that used to
    answer ``[]`` and so set ``ok = True`` in ``landcheck.run``.

    The control is the second dict: a duty that DID measure something and
    found nothing must stay ``[]``, or the fix would refuse every landing.
    """
    unmeasured = {"merged": {}, "tests": [], "cage": {"available": True}}
    findings = landcheck.blocking_findings(unmeasured)
    assert findings, "a duty that reached no measurement was certified clean"
    assert any("measured nothing" in f for f in findings), findings

    measured = {"merged": {"ok": True, "conflicts": [], "refreshed": {"ok": True}},
                "tests": ["tests/test_x.py"], "cage": {"available": True},
                "mutants_chosen": 0, "config_files": [], "truncated": False,
                "skipped_steps": []}
    assert landcheck.blocking_findings(measured) == [], (
        "the control failed: a measured, clean duty was refused")


def test_a_docs_only_branch_is_still_measured_by_the_invariant_suites(tmp_path):
    """F1's caller question: does the fix newly block a LEGITIMATE landing?

    A branch that changes only a ``.md`` file has no product module and no
    consuming test, so a naive "empty selection blocks" rule would refuse it
    forever. It must not: ``land.consuming_tests`` rides the repo-wide
    invariant suites on any real diff, so the selection is non-empty and the
    duty is measured. The input that would fail this: a consumer that drops
    the invariant suites for a diff with no ``.py`` file.
    """
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    # The invariant suites and one enumerator, as files the branch's own
    # listing holds -- the shape land.consuming_tests intersects against.
    for rel in (land.INVARIANT_SUITES[0], "tests/test_every_capability_has_a_caller.py"):
        p = repo / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("def test_placeholder():\n    assert True\n")
    (repo / "README.md").write_text("before\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    (repo / "README.md").write_text("after\n")
    subprocess.run(["git", "commit", "-qam", "docs only"], cwd=repo, check=True)

    tests, why = land.consuming_tests(repo, "HEAD~1")
    assert why == "", why
    assert tests, ("a docs-only branch selected no test, so the duty that "
                   "measures it would measure nothing")
    assert land.INVARIANT_SUITES[0] in tests, tests
    assert "tests/test_every_capability_has_a_caller.py" in tests, tests


# -- F7: an unreadable hold store is not "nothing is held" --------------------

@pytest.fixture
def waves_root(tmp_path, monkeypatch):
    root = tmp_path / "waves"
    root.mkdir()
    monkeypatch.setattr(wave, "settings",
                        lambda: dict(wave._DEFAULTS, waves_root=str(root)))
    return root


def test_a_damaged_hold_store_stops_the_door_and_a_healthy_one_does_not(
        waves_root):
    """F7. The failing input is the truncated ``.guard.json`` written below:
    it used to answer ``{}`` from ``model_holds`` and ``None`` from
    ``held_by_mass_failure`` -- the same answers as a store with no holds.

    The controls are the empty store and the store that holds this model:
    ``{}``/``None`` for the empty one and ``mass-failure`` for the holding one
    must both survive.
    """
    path = guard._state_file()

    path.write_text(json.dumps({"model_holds": {}}))
    assert guard.model_holds() == {}
    assert wave.held_by_mass_failure(_MODEL) is None

    path.write_text(json.dumps({"model_holds": {
        _MODEL: {"kind": "mass-failure", "reason": "same 400",
                 "members": ["a"], "since": 0.0}}}))
    assert wave.held_by_mass_failure(_MODEL) == "mass-failure"

    path.write_text(json.dumps({"model_holds": {
        _MODEL: {"kind": "mass-failure"}}})[:40])
    with pytest.raises(Exception) as exc:
        guard.model_holds()
    assert type(exc.value).__name__ == "StateFileUnreadable", exc.value
    refusal = wave.held_by_mass_failure(_MODEL)
    assert refusal and refusal != "mass-failure", (
        "an unreadable hold store did not stop the start door")


def test_a_store_that_parses_but_is_not_an_object_also_refuses(waves_root):
    """F7, the valid-JSON half: damage that ``json.loads`` accepts.

    A store holding ``[1, 2]``, ``"text"``, ``42`` or ``null`` parses, so the
    truncated-store case above does not cover it. Measured 2026-12-08 on the
    tree that carried the truncated-store fix alone: the list/str/int stores
    raised ``AttributeError`` out of ``held_by_mass_failure`` (a crash, not a
    refusal), and a ``null`` store answered ``None`` -- "nothing is held" --
    which is the fail-open F7 exists to close, reachable with valid JSON.

    The controls are the empty object and the holding store: ``{}`` is a
    readable store with no holds and must stay ``None``, and the holding store
    must still name its kind.
    """
    path = guard._state_file()
    for blob in ('[1, 2]', '"text"', '42', 'null', '{"model_holds": []}'):
        path.write_text(blob)
        refusal = wave.held_by_mass_failure(_MODEL)
        assert refusal == "hold-store-unreadable", (
            f"a store holding valid JSON but no state object answered "
            f"{refusal!r} instead of refusing: {blob!r}")

    path.write_text(json.dumps({}))
    assert wave.held_by_mass_failure(_MODEL) is None, (
        "the control failed: an empty store must read as nothing held")
    path.write_text(json.dumps({"model_holds": {_MODEL: {"kind": "mass-failure"}}}))
    assert wave.held_by_mass_failure(_MODEL) == "mass-failure", (
        "the control failed: a holding store must still name its kind")


def test_the_tick_says_once_that_the_store_it_read_was_damaged(waves_root):
    """F7, second half: the tick quarantines the damaged store instead of
    overwriting it, and REPORTS it. The input that would fail this: a tick
    that starts from ``{}`` and says nothing, which makes the erased holds
    invisible to the person reading the report.
    """
    path = guard._state_file()
    damaged = '{"model_holds": {"' + _MODEL + '": '   # truncated
    path.write_text(damaged)

    did = guard.tick()
    assert did.get("hold_store"), (
        f"the tick read a damaged store and reported nothing: {did!r}")
    kept = list(path.parent.glob(path.name + ".unreadable-*"))
    assert kept, (f"the damaged bytes were not kept aside: "
                  f"{sorted(p.name for p in path.parent.iterdir())}")
    assert damaged in kept[0].read_text(), (
        "the file moved aside is not the damaged one the tick read")


def test_the_door_stays_shut_across_the_ticks_that_quarantined_the_store(
        waves_root):
    """F7, the half the quarantine alone did not close: the tick SAVES what
    ``_load`` answered, so the quarantine was followed by a fresh, valid
    ``{"model_holds": {}}`` -- and the door that had refused one tick earlier
    answered ``None``, "nothing is held".

    Found by the real run on this branch, not by the test above: that one
    asserted the bytes were kept aside and never re-asked the door. The input
    that fails this: a tick that quarantines and then writes an unmarked
    empty state, which reopens the door with the held models still held.
    """
    path = guard._state_file()
    path.write_text('{"model_holds": {"' + _MODEL + '": ')   # truncated
    assert wave.held_by_mass_failure(_MODEL) == "hold-store-unreadable", (
        "the control failed: a damaged store must shut the door first")

    for tick_no in (1, 2):
        guard.tick()
        assert wave.held_by_mass_failure(_MODEL) == "hold-store-unreadable", (
            f"the door reopened after tick {tick_no}: the store the tick "
            f"wrote says the holds are empty, but they were lost, not "
            f"emptied -- {sorted(p.name for p in path.parent.iterdir())}")

    # The controls: repairing the store reopens the door (nothing is held),
    # and a store that really holds the model still names its kind.
    path.write_text(json.dumps({}))
    assert wave.held_by_mass_failure(_MODEL) is None, (
        "repairing the store must reopen the door -- it refused for good")
    path.write_text(json.dumps({"model_holds": {_MODEL: {"kind": "mass-failure"}}}))
    assert wave.held_by_mass_failure(_MODEL) == "mass-failure", (
        "the control failed: a holding store must still name its kind")


@pytest.mark.parametrize("damaged", [
    "[1, 2]", "null", "42", '"text"', '{"model_holds": []}', "{broken",
])
def test_a_store_the_tick_cannot_read_is_never_overwritten(waves_root,
                                                           damaged):
    """Every store the tick cannot read is KEPT, and the door stays shut.

    A store that parses to a list/``null``/number/string, or whose
    ``model_holds`` is a list, is damage ``read_json_for_write`` does not
    quarantine -- it moves a file aside only on ``StateFileUnreadable``. Two
    consequences, both measured 2026-12-08 by the real run on this branch and
    reproduced here before the fix: ``[1, 2]`` and ``null`` were overwritten
    with the tick's fresh state (no copy kept), and ``{"model_holds": []}``
    CRASHED the pass in ``_holds`` with ``AttributeError: 'list' object has no
    attribute 'items'`` -- so every later check in that tick was skipped too.

    The input that fails this: a tick that starts from ``{}`` for a parseable
    but unreadable store, which overwrites the bytes and lets the door answer
    "nothing is held"; the control is the same run over a store the tick CAN
    read, which must not be moved aside.
    """
    path = guard._state_file()
    path.write_text(damaged)
    assert wave.held_by_mass_failure(_MODEL) == "hold-store-unreadable", (
        f"{damaged!r}: the control failed -- unreadable must shut the door")

    guard.tick()            # raises here and the test fails, as it must

    kept = list(path.parent.glob(path.name + ".unreadable-*"))
    assert kept, (f"{damaged!r}: the tick overwrote a store it could not "
                  f"read: {sorted(p.name for p in path.parent.iterdir())}")
    assert damaged in kept[0].read_text(), (
        f"{damaged!r}: the bytes kept aside are not the ones the tick read")
    assert wave.held_by_mass_failure(_MODEL) == "hold-store-unreadable", (
        f"{damaged!r}: the door reopened after the tick that lost the holds")

    # Control: a healthy store is read, not moved aside.
    for p in kept:
        p.rename(path)
    path.write_text(json.dumps({"model_holds": {_MODEL: {"kind": "mass-failure"}}}))
    guard.tick()
    assert not list(path.parent.glob(path.name + ".unreadable-*")), (
        "a readable store must never be moved aside")
    assert wave.held_by_mass_failure(_MODEL) == "mass-failure", (
        "a readable store's hold must survive the tick")


# -- F9: the audit layer is not "active" when its chain was not read ---------

def test_an_unread_chain_is_not_an_active_layer(tmp_path, monkeypatch):
    """F9. The failing input is the first monkeypatch: ``verify`` raises, and
    the layer used to answer ACTIVE with ``missing=False`` -- so the one layer
    every unattended start requires could never refuse it.

    Driven through ``security_posture.posture(unattended=True)``, because that
    is what MARKS the layer required and what ``missing_required`` is then
    asked about: a layer that is merely degraded/unavailable but never marked
    required would pass a test written against ``_audit_log()`` alone.

    The control is the readable chain below: it must stay ACTIVE and not
    missing, or a fix that refused every start would pass the first half.
    """
    from delfin.agent import audit_log

    log = tmp_path / "audit.log"
    log.write_text("")
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: log)
    monkeypatch.setattr(audit_log.os, "access", lambda p, mode: True)

    def _boom(path=None):
        raise RuntimeError("the chain could not be read")

    def _layers(verify):
        monkeypatch.setattr(audit_log, "verify", verify)
        return security_posture.posture(None, unattended=True)

    def _names(layers):
        return [getattr(layer, "key") for layer in layers]

    refused = _layers(_boom)
    assert _names(security_posture.missing_required(refused)) == ["audit_log"], (
        "an unattended start was not refused on its unread audit chain: "
        f"{[(getattr(x, 'key'), x.state, x.required) for x in refused]}")

    healthy = _layers(lambda path=None: {
        "path": str(log), "ok": True, "records": 0, "chained": 0,
        "legacy": 0, "problems": [], "notes": []})
    assert security_posture.missing_required(healthy) == [], (
        "the control failed: a readable chain refused an unattended start: "
        f"{[(getattr(x, 'key'), x.state) for x in healthy]}")


def test_a_chain_over_the_scan_cap_is_not_active_either(tmp_path, monkeypatch):
    """F9's other branch: the size cap skips the read, and skipping a read is
    not an intact chain. The cap itself is kept -- nothing this size is
    parsed on a start -- and the layer still refuses an unattended start.

    The failing input: a log one byte over ``_CHAIN_SCAN_LIMIT`` that
    ``posture(unattended=True)`` does not list as missing. The control (under
    the cap, readable) is the previous test.
    """
    from delfin.agent import audit_log

    log = tmp_path / "audit.log"
    with open(log, "wb") as fh:                       # no giant string in memory
        fh.seek(security_posture._CHAIN_SCAN_LIMIT)
        fh.write(b"\n")
    assert log.stat().st_size > security_posture._CHAIN_SCAN_LIMIT
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: log)
    monkeypatch.setattr(audit_log.os, "access", lambda p, mode: True)
    layers = security_posture.posture(None, unattended=True)
    refused = [getattr(x, "key") for x in security_posture.missing_required(layers)]
    assert refused == ["audit_log"], (
        "a chain the cap skipped reading did not refuse an unattended start: "
        f"{[(getattr(x, 'key'), x.state) for x in layers]}")
