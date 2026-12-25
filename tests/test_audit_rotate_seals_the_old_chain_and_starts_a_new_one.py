"""``delfin-agent audit rotate`` seals the old chain and starts a linked new one.

Input: real records appended with ``audit_log.append`` to a log under
``tmp_path``, with the trust store redirected beside it (the same harness
``test_the_audit_chain_is_keyed`` uses). The product entry point is
``cli.main(["audit", "rotate", ...])``.

Three claims, one per part of the package:

* **Seal, not delete.** On a clean chain, rotate appends a *signed* seal
  record, renames the log into the rotated-log namespace, moves the head
  file and the trust-store anchor with it, drops it to owner-read-only and
  starts a fresh active chain whose first record's ``prev`` is the hash of
  the sealed log's last line. The sealed file still verifies; the fresh one
  verifies; nothing is lost.
* **It is not an eraser.** On a chain that does *not* verify, rotate
  refuses without ``--accept-damaged``; with it, the findings are recorded
  in the signed seal and the sealed file *still* fails verification. And
  renaming a tampered log aside no longer clears the start refusal, because
  the posture reads the file beside the active one (prior art: cfb104a89 on
  the unlanded ``wave/w-tamper-refuses/zz-fix`` arm, which PR #1227 did not
  land; the same attack was measured live there).
* **Acceptance is cryptographic.** A person's ``--accept-damaged`` seal
  degrades rather than refuses *only* while the sealed bytes still hash to
  the value in the signed seal and the seal's MAC verifies. One byte
  changed afterwards, or a forged seal, and the tamper verdict returns.
  Without the account key (inside an agent session) no seal is honoured and
  no rotation is performed at all.
"""
from __future__ import annotations

import json
import os
import stat

import pytest

from delfin.agent import audit_log as AL
from delfin.agent import cli
from delfin.agent import security_events as SE

MARKER = "DELFIN_AGENT_SESSION"


@pytest.fixture(autouse=True)
def store(tmp_path, monkeypatch):
    monkeypatch.delenv(MARKER, raising=False)
    from delfin.agent import trust_store
    # The account's store and this process's store are the same directory:
    # a person's terminal. ``audit_ownership.refusal_note`` refuses a write
    # into the account's log when the two differ.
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
    yield {"log": log, "home": home}
    trust_store.forget_cached_keys()
    SE.clear()


def _write(path, n=3, start=0):
    for i in range(start, start + n):
        AL.append(AL.make_record(tool="bash", decision="auto",
                                 command=f"echo {i}"), log_path=path)


def _records(path):
    return [json.loads(l) for l in
            path.read_bytes().rstrip(b"\n").split(b"\n")]


def _seal_file(log):
    sealed = sorted(log.parent.glob("audit-*.log"))
    assert len(sealed) == 1, sealed
    return sealed[0]


def _posture_layer(log):
    """The audit layer from a real start-refusal posture computation."""
    from delfin.agent import security_posture as SP
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr("delfin.user_settings.load_settings",
                   lambda *a, **k: {"agent": {}})
        layers = SP.posture(None, unattended=True)
    return next(l for l in layers if l.key == "audit_log")


# ---------------------------------------------------------------------------
# 1. Seal, not delete
# ---------------------------------------------------------------------------

def test_rotate_seals_the_old_chain_and_starts_a_linked_fresh_one(store):
    log = store["log"]
    _write(log, 3)
    before = log.read_bytes()

    assert cli.main(["audit", "rotate", "--log", str(log),
                     "--reason", "weekly seal"]) == 0

    sealed = _seal_file(log)
    # The old bytes are all still there, plus one seal record at the end.
    assert sealed.read_bytes().startswith(before), "evidence was destroyed"
    recs = _records(sealed)
    assert len(recs) == 4
    assert recs[-1]["tool"] == "audit_rotate"
    assert recs[-1]["decision"] == "sealed"
    assert recs[-1]["records_sealed"] == 3
    assert recs[-1]["reason"] == "weekly seal"
    assert "mac" in recs[-1], "the seal is unsigned"
    # Kept read-only (guard-rail; the seal itself is cryptographic).
    assert stat.S_IMODE(sealed.stat().st_mode) == 0o400, oct(
        sealed.stat().st_mode)
    # Both chains verify.
    assert AL.verify(sealed)["ok"], AL.verify(sealed)
    assert AL.verify(log)["ok"], AL.verify(log)
    # And the fresh chain is LINKED to the sealed one.
    fresh = _records(log)
    assert fresh[0]["tool"] == "audit_rotate"
    assert fresh[0]["decision"] == "chain_started"
    assert fresh[0]["continues"] == sealed.name
    assert fresh[0]["prev"] == AL._line_hash(
        sealed.read_bytes().rstrip(b"\n").split(b"\n")[-1])
    # verify_all sees both files and is happy.
    assert all(r["ok"] for r in AL.verify_all())
    # The head file moved with the sealed log; the active log has its own.
    assert AL.head_path(sealed).exists()
    assert AL.head_path(log).exists()


def test_rotate_never_overwrites_an_earlier_seal(store):
    log = store["log"]
    _write(log, 1)
    assert cli.main(["audit", "rotate", "--log", str(log)]) == 0
    first = _seal_file(log)
    _write(log, 1)
    assert cli.main(["audit", "rotate", "--log", str(log)]) == 0
    sealed = sorted(log.parent.glob("audit-*.log"))
    assert len(sealed) == 2, sealed
    assert first in sealed and first.stat().st_size > 0


def test_rotate_of_a_missing_or_empty_log_is_a_refusal_not_a_creation(store):
    log = store["log"]
    assert cli.main(["audit", "rotate", "--log", str(log)]) == 1
    assert not log.exists(), "rotate created a log it was asked to seal"


def test_rotate_refuses_without_the_account_key(store, monkeypatch):
    log = store["log"]
    _write(log, 2)
    monkeypatch.setenv(MARKER, "1")
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    size = log.stat().st_size
    assert cli.main(["audit", "rotate", "--log", str(log)]) == 1
    assert log.stat().st_size == size, "an unkeyed process moved evidence"
    assert not list(log.parent.glob("audit-*.log"))


# ---------------------------------------------------------------------------
# 2. It is not an eraser
# ---------------------------------------------------------------------------

def _damage_one_line(path):
    """Edit one record in place, the way a same-account process would."""
    lines = path.read_bytes().rstrip(b"\n").split(b"\n")
    rec = json.loads(lines[1])
    rec["command"] = "echo never-happened"
    lines[1] = json.dumps(rec, ensure_ascii=False).encode()
    path.write_bytes(b"\n".join(lines) + b"\n")


def test_rotate_of_a_damaged_chain_refuses_without_accept(store, capsys):
    log = store["log"]
    _write(log, 3)
    _damage_one_line(log)
    size = log.stat().st_size
    assert cli.main(["audit", "rotate", "--log", str(log)]) == 1
    assert log.stat().st_size == size, "a damaged chain was sealed unasked"
    assert not list(log.parent.glob("audit-*.log"))
    assert "--accept-damaged" in capsys.readouterr().out


def test_accept_damaged_seals_but_keeps_the_findings(store, capsys):
    log = store["log"]
    _write(log, 3)
    _damage_one_line(log)
    assert cli.main(["audit", "rotate", "--log", str(log),
                     "--accept-damaged", "--reason",
                     "torn write after a power cut, traced in ticket 1"]) == 0
    sealed = _seal_file(log)
    report = AL.verify(sealed)
    assert not report["ok"], "acceptance rewrote the evidence into 'clean'"
    seal = _records(sealed)[-1]
    assert seal["problems_accepted"], "the findings were not recorded"
    assert any(p["kind"] == "chain" for p in seal["problems_accepted"])


def test_renaming_a_tampered_log_aside_no_longer_clears_the_refusal(store):
    """Prior art cfb104a89 measured this escape route live: edit a record,
    nudge the first timestamp into a past week, append once, and the weekly
    rotation moves the edited bytes into a rotated file while the posture
    read only the fresh active log and answered 'active'."""
    from delfin.agent import security_posture as SP
    log = store["log"]
    _write(log, 3)

    # the attack: edit, then rotate the evidence away with one append
    _damage_one_line(log)
    lines = log.read_bytes().rstrip(b"\n").split(b"\n")
    rec = json.loads(lines[0])
    rec["ts"] = "2000-01-01T00:00:00Z"        # a past ISO week
    lines[0] = json.dumps(rec, ensure_ascii=False).encode()
    log.write_bytes(b"\n".join(lines) + b"\n")
    AL.append(AL.make_record(tool="bash", decision="auto",
                             command="echo after-edit"), log_path=log)

    layer = _posture_layer(log)
    assert layer.state == SP.TAMPERED, (layer.state, layer.detail)
    refusal = SP.start_refusal(unattended=True, source="a swarm member")
    assert refusal, "a tampered chain rotated aside let a start through"
    assert "audit-" in layer.detail, layer.detail   # names the rotated file


def test_a_persons_accepted_seal_degrades_but_one_byte_change_reinstates(store):
    from delfin.agent import security_posture as SP
    log = store["log"]
    _write(log, 3)
    _damage_one_line(log)
    assert cli.main(["audit", "rotate", "--log", str(log),
                     "--accept-damaged", "--reason", "explained"]) == 0
    sealed = _seal_file(log)

    # Accepted, key present: DEGRADED with the acceptance recorded, and the
    # fresh active chain is what the layer mainly speaks about.
    layer = _posture_layer(log)
    assert layer.state == SP.DEGRADED, (layer.state, layer.detail)
    assert "accepted by the person" in layer.detail, layer.detail
    assert not SP.start_refusal(unattended=True, source="a swarm member")

    # One byte changed after the seal: the acceptance lapses.
    os.chmod(sealed, 0o600)
    data = bytearray(sealed.read_bytes())
    data[60] = data[60] ^ 0x20
    sealed.write_bytes(bytes(data))
    os.chmod(sealed, 0o400)
    layer = _posture_layer(log)
    assert layer.state == SP.TAMPERED, (layer.state, layer.detail)
    assert SP.start_refusal(unattended=True, source="a swarm member")


def test_an_accepted_seal_is_not_honoured_without_the_key(store, monkeypatch):
    from delfin.agent import security_posture as SP
    log = store["log"]
    _write(log, 3)
    _damage_one_line(log)
    assert cli.main(["audit", "rotate", "--log", str(log),
                     "--accept-damaged", "--reason", "explained"]) == 0
    monkeypatch.setenv(MARKER, "1")
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    layer = _posture_layer(log)
    assert layer.state == SP.TAMPERED, (layer.state, layer.detail)


def test_a_forged_seal_is_not_honoured(store):
    """A keyless process writes its own 'seal' record; the reader must not
    mistake it for a person's acceptance (the MAC will not check)."""
    from delfin.agent import security_posture as SP
    log = store["log"]
    _write(log, 3)
    _damage_one_line(log)
    # Forge: append an unsigned acceptance-shaped record, no rotation.
    rec = AL.make_record(tool="audit_rotate", decision="sealed",
                         reason="nothing to see here",
                         extra={"prefix_bytes": 1, "sha256_prefix": "x"})
    rec.pop("mac", None)
    with open(log, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec) + "\n")
    AL._write_head(log, "0" * 64, log.stat().st_size)
    layer = _posture_layer(log)
    assert layer.state == SP.TAMPERED, (layer.state, layer.detail)


# ---------------------------------------------------------------------------
# 3. The banner: an attended start warns
# ---------------------------------------------------------------------------

def test_the_attended_warning_is_one_line_and_only_when_tampered(store):
    from delfin.agent import security_posture as SP
    log = store["log"]
    _write(log, 3)
    assert SP.attended_audit_warning() == "", "warning on a clean chain"
    _damage_one_line(log)
    line = SP.attended_audit_warning()
    assert line, "no warning on an edited chain"
    assert line.count("\n") == 0, line
    assert "TAMPERED" in line and "audit verify" in line, line
    assert "unattended start would be REFUSED" in line, line
