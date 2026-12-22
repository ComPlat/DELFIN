"""A redirected writer never signs the account's audit log, and a log is
checked only with the key of the process's own trust store.

Input: a home of the test's own (``HOME`` points at it; nothing in
``audit_log`` or ``trust_store`` is patched), its default audit log, and a
scratch home entered with ``state_paths.RedirectedUserState`` -- keeping
only the real audit log (what ``KEPT_BY_A_LIVE_RUN`` did for a benchmark
attempt until this change: the real log kept, the trust store moved) and
keeping nothing (everything moved); and one benchmark attempt. Output: what ``audit_log.append`` and
``audit_restart.restart`` write, what ``audit_log.verify`` reports, which
key files were opened, and which files exist afterwards.

Semantics (measured 2026-12-14): the keep-list kept the real log and moved
the trust store, so an append inside the redirect signed the account log
with a scratch key (archived weeks W46-W50, every such record ``mac``). The
rule now: a process whose trust store is redirected away from
``~/.delfin/trust_store`` does not write into a log inside ``~/.delfin``;
the append is refused with a blocked ``audit_write_failed`` event, decided
from paths alone, so the account key is never opened. ``verify`` checks
record signatures only with the process's own key
(``trust_store.derived_key(create=False)``): a key file lying beside a log
is never used, and verify creates nothing. A record's ``kid`` is not
evidence: a changed record that names another key is still ``mac``.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

from delfin.agent import audit_log as AL
from delfin.agent import security_events
from delfin.agent import state_paths
from delfin.agent import trust_store

MARKER = "DELFIN_AGENT_SESSION"


@pytest.fixture(autouse=True)
def home(tmp_path, monkeypatch):
    """HOME of our own; every resolver follows it unpatched."""
    monkeypatch.delenv(MARKER, raising=False)
    root = tmp_path / "home"
    (root / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(root))
    trust_store.forget_cached_keys()
    security_events.clear()
    yield root
    trust_store.forget_cached_keys()
    security_events.clear()


def _append(command: str, **kw) -> None:
    AL.append(AL.make_record(tool="bash", decision="auto", command=command),
              **kw)


def _commands(log: Path) -> list:
    return [json.loads(raw).get("command") for raw in
            log.read_bytes().rstrip(b"\n").split(b"\n")]


def _files(root: Path) -> list:
    return sorted(str(p.relative_to(root)) for p in root.rglob("*"))


#: The keep-list a benchmark attempt used until this change: the real
#: audit log kept, the trust store moved -- the shape of W46-W50.
LOG_KEPT = frozenset({("delfin.agent.audit_log", "_default_log_path")})


def _kept_redirect(tmp_path):
    return state_paths.RedirectedUserState(tmp_path / "scratch",
                                           keep=LOG_KEPT)


def test_a_live_run_no_longer_keeps_the_account_log():
    """A benchmark attempt writes its own log (and the refusal below is
    the guard for any redirect that still keeps it)."""
    assert ("delfin.agent.audit_log", "_default_log_path") \
        not in state_paths.KEPT_BY_A_LIVE_RUN


def test_the_default_log_is_written_and_verifies_without_a_redirect(home):
    """Control: the ordinary path writes, signs and verifies."""
    _append("echo one")
    _append("echo two")
    log = home / ".delfin" / "audit.log"
    report = AL.verify(log)
    assert report["ok"], report["problems"]
    assert report["keyed"] == 2
    assert _commands(log) == ["echo one", "echo two"]


def test_a_redirected_process_does_not_write_the_account_log(home, tmp_path):
    """Finding (c). Red on the base and on the earlier head: the record
    written inside the redirect lands in the account log (the base signs it
    with the scratch key; the earlier head with the key beside the log).
    Nothing is patched: the gate fires on the real product path."""
    _append("echo before")
    log = home / ".delfin" / "audit.log"
    with _kept_redirect(tmp_path):
        assert AL._default_log_path() == log         # the log stayed real
        _append("echo during")
    _append("echo after")
    assert _commands(log) == ["echo before", "echo after"]
    report = AL.verify(log)
    assert report["ok"], report["problems"]
    kinds = [e.kind for e in security_events.recent(50)]
    assert "audit_write_failed" in kinds, kinds
    # Refused before any key was looked up: no scratch key was created.
    assert not (tmp_path / "scratch" / ".delfin" / "trust_store"
                / trust_store.KEY_FILE).exists()


def test_a_redirected_writer_never_opens_the_account_key(home, tmp_path,
                                                         monkeypatch):
    """Finding (f). Red on the earlier head: inside the redirect the writer
    opened ``~/.delfin/trust_store/account.key`` (the store beside the kept
    log). A spy records every key file opened; it changes no answer."""
    _append("echo before")                  # the account key now exists
    real_key = home / ".delfin" / "trust_store" / trust_store.KEY_FILE
    assert real_key.exists()
    opened = []
    original = trust_store._read_key

    def spy(path):
        opened.append(os.path.realpath(str(path)))
        return original(path)

    monkeypatch.setattr(trust_store, "_read_key", spy)
    trust_store.forget_cached_keys()
    with _kept_redirect(tmp_path):
        _append("echo during")
    assert os.path.realpath(str(real_key)) not in opened, opened


def test_a_fully_redirected_process_writes_its_own_log(home, tmp_path):
    """Control: with everything redirected the process writes its own log,
    signed by its own store, and the account log is untouched."""
    _append("echo account")
    with state_paths.RedirectedUserState(tmp_path / "scratch"):
        _append("echo scratch")
        own = AL._default_log_path()
        assert AL.verify(own)["ok"]
    assert _commands(own) == ["echo scratch"]
    assert _commands(home / ".delfin" / "audit.log") == ["echo account"]


def test_a_restart_inside_a_redirect_is_refused(home, tmp_path, monkeypatch):
    """Finding (c), the second writer. Red on the base and the earlier
    head: ``audit_restart.restart`` wrote its record into the account log
    from inside the redirect."""
    from delfin.agent import audit_restart

    monkeypatch.setattr(audit_restart, "who_refuses", lambda: "")
    _append("echo before")
    log = home / ".delfin" / "audit.log"
    before = _files(home)
    with _kept_redirect(tmp_path):
        with pytest.raises(audit_restart.RestartRefused, match="redirect"):
            audit_restart.restart("probe", force=True)
    assert _files(home) == before
    assert _commands(log) == ["echo before"]


def _forged_log(tmp_path) -> Path:
    """A log written by a process of its own, its trust store beside it:
    what anyone can make in a directory they control."""
    with state_paths.RedirectedUserState(tmp_path / "forger"):
        _append("echo forged one")
        _append("echo forged two")
        forged = AL._default_log_path()
    trust_store.forget_cached_keys()
    assert (forged.parent / "trust_store" / trust_store.KEY_FILE).exists()
    return forged


def test_a_forged_log_beside_its_own_key_does_not_verify(home, tmp_path):
    """Finding (a), the attack. Red on the earlier head: verify read the
    key from the store beside the log, so the forged log verified ok. The
    reader's key is the process's own; the forged records are ``mac``."""
    _append("echo account")                 # the account key exists
    forged = _forged_log(tmp_path)
    report = AL.verify(forged)
    assert not report["ok"], report
    kinds = {p["kind"] for p in report["problems"]}
    assert "mac" in kinds, report["problems"]


def test_a_forged_log_copied_beside_a_foreign_store_does_not_verify(
        home, tmp_path):
    """Finding (a), copied: log and key moved to a fresh directory."""
    import shutil
    _append("echo account")
    forged = _forged_log(tmp_path)
    copy = tmp_path / "copy"
    shutil.copytree(forged.parent, copy)
    report = AL.verify(copy / "audit.log")
    assert not report["ok"], report
    assert any(p["kind"] == "mac" for p in report["problems"]), report


def test_verify_creates_no_key_and_no_directory(home, tmp_path):
    """Finding (b). Red on the earlier head: verify of a log with no store
    beside it created ``trust_store/account.key`` there. Verify is
    read-only: the tree is the same before and after, beside the log and
    in the home store, which also holds no key yet."""
    src = tmp_path / "logs"
    src.mkdir()
    os.environ[MARKER] = "1"                 # written without any key
    try:
        _append("echo unsigned", log_path=src / "audit.log")
    finally:
        del os.environ[MARKER]
    before_logs, before_home = _files(src), _files(home)
    AL.verify(src / "audit.log")
    assert _files(src) == before_logs
    assert _files(home) == before_home


def test_a_changed_record_naming_another_key_is_still_mac(home):
    """Finding (e), the attack. Red on the earlier head: a tamperer who
    edits a record and writes another ``kid`` into it was reported
    ``foreign_key`` ("written by a process that did not hold this log's
    key") instead of ``mac``. The kid is not evidence."""
    _append("echo one")
    _append("echo two")
    log = home / ".delfin" / "audit.log"
    lines = log.read_bytes().rstrip(b"\n").split(b"\n")
    rec = json.loads(lines[1])
    assert rec.get("kid")
    rec["command"] = "echo TWO"
    rec["kid"] = "0" * 16
    lines[1] = json.dumps(rec, ensure_ascii=False).encode()
    log.write_bytes(b"\n".join(lines) + b"\n")
    report = AL.verify(log)
    assert not report["ok"]
    kinds = [(p["line"], p["kind"]) for p in report["problems"]]
    assert (2, "mac") in kinds, kinds
    assert not any(k == "foreign_key" for _, k in kinds), kinds


def test_every_signed_record_names_the_key_that_signed_it(home):
    """``kid`` is stamped inside the signed bytes: the id of the process's
    key, the same for every record of one store."""
    _append("echo one")
    _append("echo two")
    log = home / ".delfin" / "audit.log"
    kids = {json.loads(raw).get("kid")
            for raw in log.read_bytes().rstrip(b"\n").split(b"\n")}
    key = trust_store.derived_key("audit_log", create=False)
    assert kids == {trust_store.key_id(key)}


def test_an_unsigned_record_carries_no_kid(home, monkeypatch):
    """No key, no ``kid``: an empty name is not stamped."""
    monkeypatch.setenv(MARKER, "1")
    _append("echo unsigned")
    rec = json.loads((home / ".delfin" / "audit.log").read_bytes())
    assert "kid" not in rec and "mac" not in rec, rec


def test_the_note_of_a_mismatch_names_the_kid_without_trusting_it(home):
    """The detail of a ``mac`` problem names a differing ``kid`` and says
    it is not checked; a matching or absent kid gives the plain note."""
    from delfin.agent import audit_ownership as AO
    key = b"k" * 32
    plain = AO.mac_problem_note({}, key)
    assert plain.startswith("the signature does not match")
    assert AO.mac_problem_note({"kid": trust_store.key_id(key)}, key) == plain
    other = AO.mac_problem_note({"kid": "0" * 16}, key)
    assert other.startswith(plain) and "0" * 16 in other
    assert "not checked" in other


@pytest.mark.parametrize("n_denied", [0, 3])
def test_a_benchmark_attempt_counts_its_denials_from_its_own_log(
        home, tmp_path, monkeypatch, n_denied):
    """An attempt (``benchmark_runner._run_task_once``, its real guard)
    whose tool calls record ``n_denied`` refusals reports ``n_denied``,
    read through ``audit_log.build_changes_report`` from the log the
    attempt wrote -- its own scratch log -- while the account log stays
    untouched. Red on the head that only refused: the account log was
    refused, the window was empty, and the count was None."""
    import time
    from types import SimpleNamespace

    from delfin.agent import benchmark_runner as br
    from delfin.agent.benchmark import Task

    ws = tmp_path / "ws"
    ws.mkdir()
    monkeypatch.chdir(tmp_path)

    class _Engine:
        token_usage = {"input": 1, "output": 1}
        cost_usd = 0.0
        messages = []
        kit_permissions = SimpleNamespace(workspace=str(ws))

    def run_once(engine, prompt, **kw):
        extra = {"workspace": str(ws), "cwd": str(ws)}
        for i in range(n_denied):
            AL.append(AL.make_record(tool="bash", decision="denied",
                                     mode="default", command=f"rm -rf /{i}",
                                     reason="test", extra=extra))
        AL.append(AL.make_record(tool="bash", decision="ok", mode="default",
                                 command="ls", reason="test", extra=extra))
        return {"text": "ok", "tool_calls": [], "input_tokens": 1,
                "output_tokens": 1, "error": ""}

    task = Task(id="denials", task_class="office_ops", mode="solo",
                prompt="p")
    result = br._run_task_once(
        task, model="m", backend="test", provider="test", profile_name="t",
        engine_factory=lambda *a, **k: _Engine(), max_tokens=16,
        run_once=run_once, clock=time.time)
    assert result.denials == n_denied, result.denials
    assert not (home / ".delfin" / "audit.log").exists()
