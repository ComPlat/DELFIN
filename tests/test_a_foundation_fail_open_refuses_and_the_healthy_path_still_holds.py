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

#: The episode door: the title ``guard._attention`` gives the hold-store
#: event, measured from a real ``guard.tick()``. The ``security_events``
#: record (``guard_state_unreadable (swarm)``) is a SEPARATE door: its dedup
#: key is ``detail[:120]`` and the detail naming the quarantine stamp is 151
#: characters, so the stamp falls past the cut and a second episode is
#: deduped there. That is why this test counts the attention event.
_STORE_EVENT = ("Swarm hold store damaged: starts refused while its "
                "holds are unknown")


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
    duty is measured.

    This drives the decision F1 changed -- ``blocking_findings`` -- on the
    result dict that selection produces, and not the selection alone. The
    failing input is the SECOND dict: a duty with an empty selection whose
    cage was available. On the base that dict answered ``[]``, so a duty that
    ran no test at all was certified clean; here it must block. The control
    is the first dict, built from the docs-only selection itself: a real
    selection with nothing found is still ``[]``, or the fix would refuse
    every landing.
    """
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    # The invariant suites and the enumerators, as files the branch's own
    # listing holds -- the shape land.consuming_tests intersects against. The
    # third name is one the FLOOR alone selects (measured 2026-12-08: emptying
    # ``INVARIANT_SUITES`` drops ``tests/test_license_guard.py`` from the
    # derivation while the two named-for-the-job suites stay, because the
    # naming convention reaches those), so the assertion below has an input
    # that fails it.
    for rel in (land.INVARIANT_SUITES[0], "tests/test_every_capability_has_a_caller.py",
                "tests/test_license_guard.py"):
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
    # The enumerator reaches the selection through the one derivation's naming
    # convention, not through INVARIANT_SUITES, so the two assertions above are
    # two rules and not a restatement of one.
    assert "tests/test_every_capability_has_a_caller.py" in tests, tests
    assert "tests/test_license_guard.py" in tests, tests

    # An assertion that cannot fail is not a test, so name the input that
    # would make each one fail and check that it does: the floor-only suite
    # leaves the selection when the floor is emptied, while the suites the
    # naming convention reaches stay -- so the floor is one rule and the
    # convention is another. Measured 2026-12-08 on this repo: emptying the
    # floor drops ``tests/test_license_guard.py`` and keeps
    # ``tests/test_the_unmounted_ledger_points_at_live_code.py``, which
    # "ledger"/"unmounted" select.
    #
    # The floor may be READ TWICE on this branch -- as ``land.INVARIANT_SUITES``
    # (the lander's own re-export, used for its enumerator block) and as the
    # one derivation's own ``INVARIANT_SUITES`` -- so a measurement of the rule
    # has to empty every read of it, or it measures the other one. On the base
    # there is only one read, and ``getattr`` keeps this file green there: the
    # redundancy itself is reported in scratch/PR.md rather than removed here,
    # because removing it changes main's own selection and two of its suites
    # pin that selection.
    from delfin.agent import pre_pr_check as _guards

    saved = land.INVARIANT_SUITES
    saved_floor = getattr(_guards, "INVARIANT_SUITES", None)
    try:
        land.INVARIANT_SUITES = ()
        if saved_floor is not None:
            _guards.INVARIANT_SUITES = ()
        without, _ = land.consuming_tests(repo, "HEAD~1")
    finally:
        land.INVARIANT_SUITES = saved
        if saved_floor is not None:
            _guards.INVARIANT_SUITES = saved_floor
    assert "tests/test_license_guard.py" not in without, (
        "the floor's own name is still selected with the floor emptied, so "
        f"nothing measures that rule ({sorted(without)})")
    # The independence of the naming-convention rule from the floor is pinned
    # where that rule lives (tests/test_the_precheck_runs_ci_s_own_shard.py,
    # which asserts both halves against the one derivation); asserted here too
    # it would be red on the base for the base's missing rule rather than for
    # anything this test measures.

    # The caller question, decided by the function F1 changed. The shared
    # scaffold is the shape the duty's own result dict has; only ``tests``
    # and ``cage`` differ between the two cases.
    def duty(selection, cage_available):
        return {"merged": {"ok": True, "conflicts": [],
                           "refreshed": {"ok": True}},
                "tests": selection,
                "cage": {"available": cage_available},
                "mutants_chosen": 0, "config_files": [],
                "truncated": False, "skipped_steps": []}

    # Control: the docs-only selection really is non-empty, and an empty
    # finding list is correct for it. This is what must NOT be refused.
    assert landcheck.blocking_findings(duty(tests, True)) == [], (
        "a docs-only branch with a real selection was refused, so the fix "
        "blocks a legitimate landing")

    # The rule F1 changed: an empty selection with the cage AVAILABLE used to
    # be certified clean, because the old guard only blocked when the cage
    # was unavailable. Measured on the base: ``[]``.
    empty = landcheck.blocking_findings(duty([], True))
    assert empty, ("an empty selection with an available cage was certified "
                   "clean, so a duty that ran no test is a pass")
    assert any("measured nothing" in f for f in empty), empty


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


def test_a_chain_over_the_scan_cap_is_degraded_and_does_not_refuse(
        tmp_path, monkeypatch):
    """F9's other branch: the size cap skips the read, and skipping a read is
    not an intact chain -- so the layer is not ACTIVE. It is not UNAVAILABLE
    either: the log is there and written, and a week of records passes the
    cap on a busy host (38 MB measured 2026-12-08), so UNAVAILABLE refused
    every scheduled and headless start on that host. DEGRADED says what is
    true and every start shows it.

    The failing inputs: a log one byte over ``_CHAIN_SCAN_LIMIT`` answering
    ACTIVE (main), or refusing the unattended start (the first fix).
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
    audit = next(x for x in layers if getattr(x, "key") == "audit_log")
    assert audit.state == security_posture.DEGRADED, (audit.state, audit.detail)
    assert "UNVERIFIED" in audit.detail, audit.detail
    assert security_posture.missing_required(layers) == [], (
        "a chain the cap skipped reading refused an unattended start: "
        f"{[(getattr(x, 'key'), x.state) for x in layers]}")


def test_the_tick_warns_once_per_episode_and_again_on_the_next(waves_root,
                                                              monkeypatch):
    """F7, the report-once half the reader alone does not cover.

    ``tick`` announces a store it could not read ONCE per episode, keyed by a
    marker beside the store, and clears the marker when the store reads
    again. Four inputs would each fail it, and this measures all four:

    * announcing on EVERY interval -- a person woken every minute by the same
      unread door;
    * announcing LATE -- the announcement must come from the tick that found
      the damage, not the one after it (measured 2026-12-08: gating on
      ``store_unreadable()`` alone announced on the SECOND interval, because
      ``_load`` has already quarantined the file by then);
    * never clearing the marker -- the NEXT episode, after a repair, then
      stays silent;
    * announcing on a healthy store -- an alarm nobody can act on.

    The count asserted is the ``_attention`` event (``_STORE_EVENT``), which
    is the once-per-episode door. ``_load``'s own
    ``security_events.record_once`` is a SEPARATE door and is not counted
    here: its dedup key is ``detail[:120]`` and the detail naming the
    quarantine stamp is 151 characters, so a second episode is deduped there
    (measured; see the constant's comment). The episode door is the one that
    must fire on time, and it is what this test pins.
    """
    from delfin.agent import attention

    inbox = waves_root / "attention.json"
    monkeypatch.setattr(attention, "_inbox_path", lambda: inbox)

    def store_titles() -> list[str]:
        """Hold-store ``_attention`` events this run recorded, oldest first.

        Read through the module's own reader (``attention._load_events``),
        not a second parse, and on the exact title ``guard._attention``
        emits -- so an event from any other guard path cannot satisfy it.
        """
        return [str(e.get("title", "")) for e in attention._load_events()
                if str(e.get("title", "")) == _STORE_EVENT]

    path = guard._state_file()
    marker = waves_root / ".guard-unreadable"
    damaged = '{"model_holds": {"' + _MODEL + '": '      # truncated

    # -- episode 1: the tick that FINDS the damage is the one that says it ---
    path.write_text(damaged)
    guard.tick()
    assert len(store_titles()) == 1, (
        "the tick that found the damaged store did not announce it: "
        f"{store_titles()}")
    assert marker.exists(), (
        "no episode marker was left, so the next interval announces again "
        f"(files: {sorted(p.name for p in waves_root.iterdir())})")

    # -- the same episode, further intervals: silent ------------------------
    guard.tick()
    guard.tick()
    assert len(store_titles()) == 1, (
        f"the same episode announced more than once: {store_titles()}")

    # -- repair, then tick: the marker is cleared ---------------------------
    path.write_text(json.dumps({"model_holds": {_MODEL: {"kind": "mass"}}}))
    guard.tick()
    assert not marker.exists(), (
        "a repaired store left the episode marker behind, so the NEXT "
        "episode would stay silent")

    # -- episode 2: damaged again -- announced again ------------------------
    path.write_text(damaged)
    guard.tick()
    assert len(store_titles()) == 2, (
        "a second episode of damage stayed silent, so the first episode's "
        f"marker was never cleared: {store_titles()}")

    # -- a healthy store announces nothing about itself ---------------------
    path.write_text(json.dumps({"model_holds": {}}))
    guard.tick()
    assert len(store_titles()) == 2, (
        f"a healthy tick announced the hold store: {store_titles()[2:]}")


# -- review 2026-12-08: damage that crashed the tick instead of holding ------

@pytest.mark.parametrize("damaged", [
    b'{"model_holds": {"m": \xff\xfe}}',          # not UTF-8
    b"[" * 200000,                                   # nested past the parser
    b'{"model_holds": {"m": "x"}}',                  # a hold row that is no object
])
def test_damage_the_parser_does_not_name_holds_and_never_crashes_the_tick(
        waves_root, damaged):
    """Each of these raised out of ``_load`` (UnicodeDecodeError,
    RecursionError) or out of the hold lookup (AttributeError), so a whole
    tick -- the envelope, loopback and honeytoken checks after it -- never
    ran, and three such ticks disabled the guard's scheduler entry. The door
    must refuse and the tick must finish."""
    path = guard._state_file()
    path.write_bytes(damaged)
    assert wave.held_by_mass_failure(_MODEL) == "hold-store-unreadable"
    guard.tick()                                     # must not raise
    assert wave.held_by_mass_failure(_MODEL) == "hold-store-unreadable"


def test_the_emergency_stop_keeps_the_lost_holds_mark(waves_root):
    """With ``EMERGENCY_STOPPED`` set, the tick returned before saving: the
    damaged store was moved aside, nothing marked was written, and the door
    read "nothing is held" on the next tick."""
    path = guard._state_file()
    path.write_text('{"model_holds": {"' + _MODEL + '": ')   # truncated
    guard._flag().write_text("stopped by a person")
    guard.tick()
    assert wave.held_by_mass_failure(_MODEL) == "hold-store-unreadable", (
        sorted(p.name for p in path.parent.iterdir()))


def test_the_door_reads_the_store_once(waves_root, monkeypatch):
    """A readability check and the lookup were two reads: a tick writing
    between them made the lookup raise instead of refuse. One read answers."""
    from delfin.agent.state_file import StateFileUnreadable
    calls = []

    def flaky():
        calls.append(1)
        if len(calls) > 1:
            raise StateFileUnreadable("written between the two reads")
        return {}

    monkeypatch.setattr(guard, "model_holds", flaky)
    assert wave.held_by_mass_failure(_MODEL) is None
    assert len(calls) == 1, calls



def test_the_door_stays_shut_inside_the_tick_that_quarantines(waves_root,
                                                              monkeypatch):
    """The quarantine moved the store aside and the marked state was written
    only at the tick's first ``_save``: a door asked during the envelope,
    loopback and honeytoken checks answered "nothing is held", and a tick
    that raised there never wrote the mark at all (second review,
    2026-12-08)."""
    path = guard._state_file()
    path.write_text('{"model_holds": {"' + _MODEL + '": ')   # truncated
    seen = []

    def spy():
        seen.append(wave.held_by_mass_failure(_MODEL))
        raise RuntimeError("the envelope check failed")

    monkeypatch.setattr(guard, "outside_envelope", spy)
    with pytest.raises(RuntimeError):
        guard.tick()
    assert seen == ["hold-store-unreadable"], seen
    assert wave.held_by_mass_failure(_MODEL) == "hold-store-unreadable"


def test_the_lost_holds_mark_expires_with_the_holds_it_stood_for(
        waves_root, monkeypatch):
    """Nothing cleared the mark, so one damaged store stopped every start
    for good. Past the longest hold window nothing the lost store held can
    still be in force: the tick drops the mark and starts resume. Before
    that, the door stays shut (control)."""
    clock = [1_000_000.0]
    monkeypatch.setattr(guard, "_now", lambda: clock[0])
    guard._state_file().write_text("{broken")
    guard.tick()
    assert wave.held_by_mass_failure(_MODEL) == "hold-store-unreadable"
    clock[0] += 600
    guard.tick()
    assert wave.held_by_mass_failure(_MODEL) == "hold-store-unreadable", (
        "the mark went before the holds it stands for could have expired")
    clock[0] += guard.MASS_FAILURE_WINDOW_S + 7200
    guard.tick()
    assert wave.held_by_mass_failure(_MODEL) is None, (
        "the mark never expired: a damaged store stops the swarm for good")


def test_wave_status_names_a_store_whose_holds_are_unknown(waves_root):
    """``wave status`` read ``model_holds: {}`` next to a damaged store
    before F7; it must name the store as the reason starts are refused
    (the mutant that made it read the store as healthy survived)."""
    guard._state_file().write_text("{broken")
    shown = wave._model_holds_for_status()
    assert list(shown) == ["<unreadable>"], shown
    assert "delete .guard.json" in shown["<unreadable>"]["reason"]
