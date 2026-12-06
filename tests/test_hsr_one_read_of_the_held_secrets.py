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
        damaged on its reads: ``scrub_secrets_certified`` returned the text
        with the held key in clear and ``certified=True``, and
        ``_harness_secrets`` returned an empty value list with
        ``complete=True``. Both failed OPEN, and the second is the answer the
        land gate reads as a clean branch.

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

    Measured on the base (``scratch/PR.md``): with the store damaged, the
    base paired an EMPTY value list with ``certified=True``, so it returned
    ``TEXT`` with KEY in clear and certified. One call has one answer -- the
    key removed, or the text withheld -- and never that pair.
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
