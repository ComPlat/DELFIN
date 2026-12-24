"""The start reads the log the active chain continues, found by its link.

Input: real records appended with ``audit_log.append`` and real
``delfin-agent audit rotate`` runs under ``tmp_path``, the trust store
beside them (a person's terminal: process store == account store). The
product entry points are ``cli.main(["audit", "rotate", ...])`` and the
start posture ``security_posture.posture``.

Measured defects this file pins (review of the rotate bundle, 2026-12-22):

* The start read ``latest_rotated_log`` -- the last ``audit-*.log`` by
  NAME. A second seal in one week was named ``...sealed-2.log``, which
  sorts before ``...sealed.log``, so the newest sealed file was never read:
  an edit to it left the posture ``active``.
* Any file created beside the log with a later name (an empty
  ``audit-9999-W99.log``) became "the rotated log", and a tampered sealed
  file was no longer read.
* ``rotate`` wrote into the account's log from a process whose trust store
  was redirected, signing with the scratch key -- the write the writer
  refusal (``audit_ownership.refusal_note``) exists to stop -- and wrote the
  fresh chain's first record past the one append path, without ``kid``.
* A posture read could create key material (``_audit_key`` creates the
  account key); a reader uses ``audit_ownership.reader_key``.
"""
from __future__ import annotations

import json
import os

import pytest

from delfin.agent import audit_log as AL
from delfin.agent import cli
from delfin.agent import security_events as SE

MARKER = "DELFIN_AGENT_SESSION"


@pytest.fixture(autouse=True)
def store(tmp_path, monkeypatch):
    monkeypatch.delenv(MARKER, raising=False)
    from delfin.agent import trust_store
    monkeypatch.setattr(trust_store, "store_dir",
                        lambda: tmp_path / "trust_store")
    monkeypatch.setattr(trust_store, "home_store_dir",
                        lambda: tmp_path / "trust_store")
    trust_store.forget_cached_keys()
    SE.clear()
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    import pathlib
    monkeypatch.setattr(pathlib.Path, "home",
                        classmethod(lambda cls: home))
    log = home / ".delfin" / "audit.log"
    monkeypatch.setattr(AL, "_default_log_path", lambda: log)
    real_access = AL.os.access
    monkeypatch.setattr(
        AL.os, "access",
        lambda path, mode: (True if str(path).startswith(str(home))
                            else real_access(path, mode)))
    yield {"log": log, "home": home, "tmp": tmp_path}
    trust_store.forget_cached_keys()
    SE.clear()


def _write(path, n=3, start=0):
    for i in range(start, start + n):
        AL.append(AL.make_record(tool="bash", decision="auto",
                                 command=f"echo {i}"), log_path=path)


def _edit_one_record(path, needle=b"echo 1"):
    data = path.read_bytes()
    assert needle in data, (needle, path)
    os.chmod(path, 0o600)
    path.write_bytes(data.replace(needle, b"echo X", 1))


def _state(log):
    from delfin.agent import security_posture as SP
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr("delfin.user_settings.load_settings",
                   lambda *a, **k: {"agent": {}})
        layers = SP.posture(None, unattended=True)
    layer = next(l for l in layers if l.key == "audit_log")
    return str(layer.state).lower(), layer.detail


def _rotate(log):
    assert cli.main(["audit", "rotate", "--log", str(log)]) == 0


# ---------------------------------------------------------------------------
# The file a start reads is the one the chain links to
# ---------------------------------------------------------------------------

def test_seals_in_one_week_sort_in_the_order_they_were_made(store):
    log = store["log"]
    _write(log, 1)
    _rotate(log)
    first = sorted(log.parent.glob("audit-*.log"))
    _write(log, 1)
    _rotate(log)
    both = sorted(log.parent.glob("audit-*.log"))
    assert len(both) == 2
    assert both[0] == first[0], ("a later seal sorts before an earlier "
                                 f"one: {[p.name for p in both]}")


def test_an_edit_to_the_newest_of_two_seals_refuses_the_start(store):
    log = store["log"]
    _write(log, 3)
    _rotate(log)
    _write(log, 3, 10)                 # echo 10, 11, 12
    _rotate(log)
    newest = AL._predecessor(log, json.loads(
        log.read_bytes().split(b"\n", 1)[0])["prev"])
    assert newest is not None and b"echo 11" in newest.read_bytes()
    _edit_one_record(newest, b"echo 11")
    assert not AL.verify(newest)["ok"]
    state, detail = _state(log)
    assert state == "tampered", detail
    assert newest.name in detail, detail


@pytest.mark.parametrize("decoy", ["empty", "clean copy"])
def test_a_file_named_later_does_not_replace_the_linked_log(store, decoy):
    log = store["log"]
    _write(log, 3)
    _rotate(log)
    sealed = next(log.parent.glob("audit-*.log"))
    clean = sealed.read_bytes()
    _edit_one_record(sealed)
    assert _state(log)[0] == "tampered"
    # A same-account process plants a file that sorts after every real one:
    # nothing at all, or a byte copy of the sealed log from before the edit
    # (every line still carries a valid signature).
    # The copy is named to sort FIRST: it ends on the same line as the
    # sealed log, so a reader that took the first file ending on the link
    # would read the clean copy instead of the edited original.
    name = "audit-9999-W99.log" if decoy == "empty" else "audit-0000-W00.log"
    (log.parent / name).write_bytes(b"" if decoy == "empty" else clean)
    state, detail = _state(log)
    assert state == "tampered", detail
    assert sealed.name in detail, detail


def test_an_empty_rotated_log_is_a_finding(store):
    """No writer leaves an empty ``audit-*.log``: rotation only ever moves a
    log that holds records. An empty one beside the chain was put there."""
    log = store["log"]
    _write(log, 3)
    assert _state(log)[0] == "active"
    (log.parent / "audit-2001-W01.log").write_bytes(b"")
    state, detail = _state(log)
    assert state == "tampered", detail
    assert "audit-2001-W01.log" in detail, detail


def test_a_clean_seal_and_its_fresh_chain_stay_active(store):
    """Control half: following the link must not flag a clean rotation."""
    log = store["log"]
    _write(log, 3)
    _rotate(log)
    _write(log, 2, 10)
    state, detail = _state(log)
    assert state == "active", detail


# ---------------------------------------------------------------------------
# Rotate is a writer like append: the refusal comes first, one append path
# ---------------------------------------------------------------------------

def test_rotate_refuses_a_redirected_store_before_any_key(store, monkeypatch):
    log = store["log"]
    _write(log, 3)
    before = log.read_bytes()
    from delfin.agent import trust_store
    monkeypatch.setattr(trust_store, "store_dir",
                        lambda: store["tmp"] / "scratch_store")
    trust_store.forget_cached_keys()
    opened = []
    real = trust_store.derived_key

    def spy(*a, **k):
        opened.append(a)
        return real(*a, **k)

    monkeypatch.setattr(trust_store, "derived_key", spy)
    assert cli.main(["audit", "rotate", "--log", str(log),
                     "--accept-damaged", "--reason", "x"]) == 1
    assert log.read_bytes() == before, "the account log was written"
    assert not list(log.parent.glob("audit-*.log")), "the log was moved"
    assert opened == [], "a key was opened before the refusal"
    assert not (store["tmp"] / "scratch_store").exists()


def test_the_fresh_chain_starts_through_the_append_path(store):
    log = store["log"]
    _write(log, 2)
    _rotate(log)
    from delfin.agent import trust_store
    first = json.loads(log.read_bytes().split(b"\n", 1)[0])
    assert first["decision"] == "chain_started"
    assert first.get("kid") == trust_store.key_id(AL._audit_key()), first
    assert first.get("ts"), first


# ---------------------------------------------------------------------------
# A posture read creates no key
# ---------------------------------------------------------------------------

def test_reading_an_accepted_seal_creates_no_key(store, monkeypatch):
    log = store["log"]
    _write(log, 3)
    _edit_one_record(log)
    assert cli.main(["audit", "rotate", "--log", str(log), "--accept-damaged",
                     "--reason", "traced"]) == 0
    from delfin.agent import trust_store
    empty = store["tmp"] / "keyless_store"
    monkeypatch.setattr(trust_store, "store_dir", lambda: empty)
    monkeypatch.setattr(trust_store, "home_store_dir", lambda: empty)
    trust_store.forget_cached_keys()
    state, detail = _state(log)
    assert state == "tampered", detail      # no key: no seal is honoured
    made = [p for p in empty.rglob("*")] if empty.exists() else []
    assert made == [], f"a posture read created {made}"
