"""HSR: the held secrets are read ONCE per check, not twice.

Input:  a credential store that ANSWERS a read and, once armed, is DAMAGED
        from then on -- the only state that tells "one read, both answers"
        apart from "two reads, one answer each". Two checks ask the values
        and the completeness of their own read today:
        ``output_guard.scrub_secrets_certified`` and
        ``swarm.land._harness_secrets`` (through ``land.credential_refusal``).
Output: what each check answers for that store. A check that reads once
        answers the store it found; a check that reads twice pairs the values
        of one store with the completeness of another.
Semantics: ``credentials.held_secret_values_complete`` returns the two
        answers from ONE CALL, and every reader of the held values makes
        that call once after this package -- measured on the base, the two
        checks called it TWICE each (``_known_secret_values`` and then
        ``_secret_lookup_complete``). Measured on the base with a store
        UNREADABLE during the first lookup and readable for the second:
        ``scrub_secrets_certified`` returned the text with the held key in
        clear and ``certified=True``. A store damaged on every read failed
        closed on the base as well; the fail-open case is the two-phase one.

        ONE CALL, not one read of the file: on the damaged path the call
        itself reads the store strictly and, where that raises, leniently --
        its own two steps, both inside the one answer.

        The store here stands in for ``credentials._read_store``: that is the
        one place a store is read, so a change there is visible to whatever
        path a reader takes. Nothing here reads or writes a real store --
        HOME and ``credentials._DEFAULT_PATH`` are redirected to ``tmp_path``.

Run: python -m pytest tests/test_hsr_one_read_of_the_held_secrets.py -q
"""

from __future__ import annotations

import pytest

from delfin.agent import credentials as cred
from delfin.agent import output_guard

# 32 lowercase hex characters and no prefix: nothing in
# ``output_guard._SECRET_CHECKS`` matches this shape, so the held-value pass
# is the only pass that can remove it -- which is what makes a check that did
# not run it report "clean" about this key.
KEY = "b7c19e4a2d8f3b60194c7e2a5d0b83f1"
TEXT = f"RuntimeError: upstream refused {KEY}"


@pytest.fixture
def store(tmp_path, monkeypatch):
    """A credential store of this test's own: readable, or damaged.

    ``credentials._read_store`` answers the values until ``arm()`` is called;
    afterwards it raises ``CredentialStoreUnreadable`` -- a store that exists
    and cannot be read, which is the state the completeness answer exists
    for. ``arm`` also zeroes the counter, so one check is measured on its
    own; ``reads()`` is that counter.
    """
    home = tmp_path / "home"
    real = home / ".delfin" / "credentials.json"
    real.parent.mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(cred, "_DEFAULT_PATH", real)
    monkeypatch.setattr(cred, "_index_names", lambda *_a, **_k: [])
    cred.reset_keyring_state()
    values = {"KIT_API_KEY": KEY}

    state = {"calls": 0, "damaged": False}

    def read_store(path=None, *, strict=False):
        if state["damaged"]:
            raise cred.CredentialStoreUnreadable(f"{real}: damaged")
        return dict(values)

    # Count the ONE call every reader must make, and let the real function
    # run underneath it: the answer has to be the product's, not the mock's.
    real_complete = cred.held_secret_values_complete

    def counted(*a, **k):
        state["calls"] += 1
        return real_complete(*a, **k)

    monkeypatch.setattr(cred, "_read_store", read_store)
    monkeypatch.setattr(cred, "held_secret_values_complete", counted)

    def arm():
        state["calls"] = 0
        state["damaged"] = True

    yield arm, lambda: state["calls"]
    cred.reset_keyring_state()


# -- check 1: the scrub that certifies an answer ----------------------------

def test_a_damaged_store_cannot_certify_a_text_and_its_key(store):
    """``output_guard.scrub_secrets_certified`` must read the store once.

    On the base a damaged store failed closed here too; what separates the
    two is the read count (the two-phase store below is the fail-open case).
    One call has one answer -- the key removed, or the text withheld.
    """
    arm, reads = store
    arm()
    value, certified = output_guard.scrub_secrets_certified(TEXT)
    assert KEY not in value, (
        "a store that could not be read certified a text still carrying the "
        f"key it holds: certified={certified}, reads={reads()}")
    assert reads() == 1, (
        f"the check asked for the held values {reads()} times; the values "
        "and the completeness have to come from one call")


def test_control_an_intact_store_is_still_certified(store):
    """CONTROL: the same store, readable. Key removed, certified -- on the
    base and on the branch, so a failure above cannot be a blanket.

    It asserts the ANSWER and not the call count: the count is what the
    defect is, and a control that asserted it would be the same test twice.
    """
    _arm, _reads = store
    value, certified = output_guard.scrub_secrets_certified(TEXT)
    assert certified is True, "an intact store refuses an ordinary text"
    assert KEY not in value and "[redacted:credential]" in value


# -- check 2: the land gate's own credential pass ---------------------------

def test_the_land_gate_reads_the_held_secrets_once(store):
    """``swarm.land._harness_secrets`` must read the store once.

    Measured on the base: with the store damaged, it returned an EMPTY value
    list with ``complete=True`` -- "this harness holds nothing, and I saw
    every store" about a store it could not read.
    """
    arm, reads = store
    from delfin.agent.swarm import land

    arm()
    values, complete = land._harness_secrets()
    assert reads() == 1, (
        f"the land gate asked for the held values {reads()} times; the "
        "values and the completeness have to come from one call")
    assert not complete, (
        "a store that could not be read was reported as read completely: "
        f"values={len(values)}, complete={complete}")


def test_control_the_land_gate_reads_an_intact_store(store):
    """CONTROL: a readable store -- the key found, complete. Passes on the
    base and on the branch; it asserts the answer, not the call count."""
    _arm, _reads = store
    from delfin.agent.swarm import land

    values, complete = land._harness_secrets()
    assert KEY in values and complete is True


# -- the fail-open case the one call closes, and the keyring retry ------------

def test_a_store_that_recovers_between_two_reads_never_certifies_the_key(
        tmp_path, monkeypatch):
    """Red on the base for security, not for a count: the base read the
    values (unreadable: none) and then the completeness (readable: True), and
    certified ``TEXT`` with KEY in clear. One call answers one store."""
    real = tmp_path / "home" / ".delfin" / "credentials.json"
    real.parent.mkdir(parents=True)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setattr(cred, "_DEFAULT_PATH", real)
    monkeypatch.setattr(cred, "_index_names", lambda *_a, **_k: [])
    cred.reset_keyring_state()
    reads = {"n": 0}

    def read_store(path=None, *, strict=False):
        # The first lookup reads strictly (raises) and then leniently (an
        # unreadable file reads as empty); every lookup after it finds the
        # store readable again.
        reads["n"] += 1
        if reads["n"] <= 2:
            if strict:
                raise cred.CredentialStoreUnreadable(f"{real}: damaged")
            return {}
        return {"KIT_API_KEY": KEY}

    monkeypatch.setattr(cred, "_read_store", read_store)
    value, certified = output_guard.scrub_secrets_certified(TEXT)
    assert not (certified and KEY in value), (value, certified)
    cred.reset_keyring_state()


def test_a_keyring_entry_that_fails_stays_incomplete_on_every_check(
        tmp_path, monkeypatch):
    """A keyring read that raised was marked as tried BEFORE the read, so
    the second and every later check of the process read as complete
    without the value: certified ``True`` with the key in clear from call 2
    on (review of #1091, on main and on the branch)."""
    real = tmp_path / "home" / ".delfin" / "credentials.json"
    real.parent.mkdir(parents=True)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setattr(cred, "_DEFAULT_PATH", real)
    monkeypatch.setattr(cred, "_read_store", lambda path=None, *, strict=False: {})
    monkeypatch.setattr(cred, "_index_names", lambda *_a, **_k: ["KIT_API_KEY"])
    cred.reset_keyring_state()
    state = {"broken": True}

    def kr_get(name):
        if state["broken"]:
            raise RuntimeError("keyring locked")
        return KEY

    monkeypatch.setattr(cred, "_kr_get", kr_get)
    for call in (1, 2, 3):
        value, certified = output_guard.scrub_secrets_certified(TEXT)
        assert not certified, f"check {call} certified with the keyring unread"
    # CONTROL: once the keyring answers, the key is removed and certified.
    state["broken"] = False
    value, certified = output_guard.scrub_secrets_certified(TEXT)
    assert certified and KEY not in value, (value, certified)
    cred.reset_keyring_state()
