"""A person restarts the audit hash chain after a known break.

Input: an audit log under a private HOME in ``tmp_path`` (the trust store
beside it, so the chain is keyed), broken the way it was broken on a live
host: the active log renamed by hand while its head file stayed, its tail
already cut, and the next append made into an empty log. Then
``audit_restart.restart`` / ``delfin-agent audit restart``.

Output: ``audit_log.verify`` / ``verify_all`` before and after, the restart
record, the security event, and the audit layer of ``security_posture``.

Semantics pinned here:

* after a restart the new log verifies intact, with a note naming the
  restart record and its reason, and the audit layer of an unattended start
  holds again;
* the closed logs keep their problems -- an edited line, a cut tail -- in
  their own verify reports, and the restart record states them;
* a restart is refused inside an agent session or a swarm member, without a
  reason, without a terminal (or ``--yes``), and on an intact log unless
  ``--force``;
* the restart record is signed when the account key is here;
* an append racing a restart in another process loses no record;
* a log renamed away while its head file stays keeps being written: the
  next record carries the gap (``chain_break``), never a silent stop;
* the posture refusal names ``audit restart`` instead of telling the
  operator to rotate the log away by hand.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent import audit_log as AL
from delfin.agent import security_events as SE

ROOT = Path(__file__).resolve().parents[1]
MARKERS = ("DELFIN_AGENT_SESSION", "DELFIN_SWARM_RUN", "DELFIN_REMOTE_CLIENT")


@pytest.fixture()
def home(tmp_path, monkeypatch):
    """A private HOME: the log, its head, the trust store and settings all
    live under ``tmp_path``; the real ``~/.delfin`` is never reached."""
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True, mode=0o700)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    for name in MARKERS:
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda *a, **k: {"agent": {}})
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    SE.clear()
    assert str(AL._default_log_path()).startswith(str(home))
    yield home
    trust_store.forget_cached_keys()
    SE.clear()


def _log(home: Path) -> Path:
    return home / ".delfin" / "audit.log"


def _write(n: int, tag: str = "w") -> None:
    for i in range(n):
        AL.append(AL.make_record(tool="bash", decision="auto",
                                 command=f"echo {tag}{i}"))


def _restart(**kw):
    from delfin.agent import audit_restart
    return audit_restart.restart(**kw)


def _today_break(home: Path, cut_last: bool = True) -> Path:
    """The live state: a log whose tail was cut, renamed by hand with its
    head file left behind, and one append the old writer made into a fresh
    empty log (``chain_break`` on line 1, ``found_size`` 0)."""
    log = _log(home)
    _write(5)
    if cut_last:
        data = log.read_bytes()
        keep = data.rstrip(b"\n").rfind(b"\n") + 1
        with open(log, "r+b") as fh:
            fh.truncate(keep)
    moved = log.with_name("audit-2026-W51-cut-1812.log")
    os.rename(log, moved)
    fd = os.open(str(log), os.O_CREAT | os.O_WRONLY, 0o600)
    os.close(fd)
    _write(1, "after")
    return moved


def _audit_missing():
    from delfin.agent import security_posture as SP
    layers = SP.posture(None, unattended=True, source="swarm member")
    return [x for x in SP.missing_required(layers) if x.key == "audit_log"]


def test_todays_break_is_repaired_and_the_closed_logs_keep_their_problems(
        home):
    moved = _today_break(home)
    rep = AL.verify(_log(home))
    assert not rep["ok"]
    assert [p["kind"] for p in rep["problems"]] == ["head_at_write"]
    assert rep["problems"][0]["line"] == 1
    assert _audit_missing(), "the break must refuse an unattended start"

    result = _restart(reason="log renamed by hand at 13:13",
                      continues=str(moved))

    after = AL.verify(_log(home))
    assert after["ok"], after
    assert after["records"] == 1
    assert any("audit chain restarted" in n
               and "log renamed by hand at 13:13" in n for n in after["notes"])
    assert not _audit_missing(), "after a restart the audit layer holds"

    rec = result["record"]
    assert rec["tool"] == "audit_chain_restarted"
    assert rec["reason"] == "log renamed by hand at 13:13"
    assert rec["by"]["uid"] == os.getuid()
    roles = {c["role"]: c for c in rec["closed"]}
    assert set(roles) == {"active", "continues"}
    assert not roles["active"]["ok"]
    assert "head_at_write" in {p["kind"] for p in roles["active"]["problems"]}
    # The cut is stated: the head said more bytes than the moved log holds.
    cont = roles["continues"]
    assert cont["path"] == str(moved)
    assert cont["cut_bytes"] > 0 and cont["ends_where_head_said"] is False
    assert cont["head_restored"] is True and not cont["ok"]
    # The new chain links to the closed active log's last line.
    first = json.loads(_log(home).read_text().splitlines()[0])
    assert first["prev"] == roles["active"]["last"]

    by_name = {Path(r["path"]).name: r for r in AL.verify_all(home / ".delfin")}
    assert by_name["audit.log"]["ok"]
    assert "head" in {p["kind"] for p in by_name[moved.name]["problems"]}, \
        "the cut tail of the moved log must stay visible"
    closed = Path(roles["active"]["path"])
    assert closed.name.startswith("audit-") and closed.exists()
    assert "head_at_write" in {p["kind"]
                               for p in by_name[closed.name]["problems"]}
    kinds = [e.kind for e in SE.recent(50)]
    assert "audit_chain_restarted" in kinds


def test_a_rename_keeps_auditing_with_a_flagged_gap_then_restarts(home):
    """The next append after a hand rename is still written -- auditing
    never stops -- and carries the gap; the restart then links."""
    log = _log(home)
    _write(3)
    moved = log.with_name("audit-2026-W51-cut-1812.log")
    os.rename(log, moved)
    _write(1, "after")
    assert log.exists(), "a rename silently turned auditing off"
    first = json.loads(log.read_text().splitlines()[0])
    assert first["command"] == "echo after0"
    assert first["chain_break"]["found_size"] == 0
    rep = AL.verify(log)
    assert [p["kind"] for p in rep["problems"]] == ["head_at_write"]
    assert _audit_missing()

    result = _restart(reason="renamed by hand", continues=str(moved))
    assert AL.verify(log)["ok"]
    cont = {c["role"]: c for c in result["closed"]}["continues"]
    assert cont["ok"] and cont["ends_where_head_said"], cont
    _write(2, "later")
    assert AL.verify(log)["ok"]
    assert not _audit_missing()


def test_a_restart_is_refused_in_an_agent_session_and_a_swarm_member(
        home, monkeypatch):
    from delfin.agent.audit_restart import RestartRefused
    _today_break(home)
    before = sorted(p.name for p in (home / ".delfin").iterdir())
    for marker in ("DELFIN_AGENT_SESSION", "DELFIN_SWARM_RUN"):
        monkeypatch.setenv(marker, "1")
        with pytest.raises(RestartRefused):
            _restart(reason="an agent would like a clean log")
        monkeypatch.delenv(marker)
    assert sorted(p.name for p in (home / ".delfin").iterdir()) == before
    assert not AL.verify(_log(home))["ok"]


def test_a_restart_needs_a_reason_and_a_broken_log(home):
    from delfin.agent.audit_restart import RestartRefused
    _write(3)
    with pytest.raises(RestartRefused):
        _restart(reason="   ")
    with pytest.raises(RestartRefused, match="intact"):
        _restart(reason="nothing is wrong")
    assert len(_log(home).read_text().splitlines()) == 3
    result = _restart(reason="a planned restart", force=True)
    assert result["record"]["force"] is True
    assert result["closed"][0]["ok"] is True
    assert all(r["ok"] for r in AL.verify_all(home / ".delfin"))


def test_the_command_refuses_without_reason_or_terminal(home, capsys):
    from delfin.agent.cli import build_parser
    _today_break(home)
    parser = build_parser()
    args = parser.parse_args(["audit", "restart"])
    assert args.func(args) == 2
    args = parser.parse_args(["audit", "restart", "--reason", "renamed"])
    assert args.func(args) == 1                 # stdin is not a terminal
    assert "terminal" in capsys.readouterr().err
    assert not AL.verify(_log(home))["ok"]
    args = parser.parse_args(["audit", "restart", "--reason", "renamed",
                              "--yes"])
    assert args.func(args) == 0
    assert AL.verify(_log(home))["ok"]


def test_a_restart_never_hides_an_edited_line(home):
    log = _log(home)
    _write(4)
    lines = log.read_bytes().split(b"\n")
    lines[1] = lines[1].replace(b"echo w1", b"echo XX")
    log.write_bytes(b"\n".join(lines))
    before = AL.verify(log)
    edited = {(p["line"], p["kind"]) for p in before["problems"]}
    assert edited

    result = _restart(reason="line 2 was edited")
    closed = Path(result["closed"][0]["path"])
    stated = {(p["line"], p["kind"]) for p in result["closed"][0]["problems"]}
    assert edited <= stated
    again = AL.verify(closed)
    assert not again["ok"]
    assert edited <= {(p["line"], p["kind"]) for p in again["problems"]}
    assert AL.verify(log)["ok"]


def test_the_restart_record_is_signed(home):
    from delfin.agent import trust_store
    _today_break(home)
    _restart(reason="signed restart")
    raw = _log(home).read_bytes().rstrip(b"\n")
    m = AL._MAC_TAIL.search(raw)
    assert m, raw[-120:]
    assert trust_store.check_mac("audit_log", raw[:m.start()] + b"}",
                                 m.group(1).decode()) is True
    rep = AL.verify(_log(home))
    assert rep["ok"] and rep["keyed"] == 1
    anchor, why = AL._read_anchor(_log(home))
    assert not why and anchor["size"] == _log(home).stat().st_size


_APPENDER = """
import sys
from delfin.agent import audit_log as AL
tag, n = sys.argv[1], int(sys.argv[2])
for i in range(n):
    AL.append(AL.make_record(tool="bash", decision="auto",
                             command=f"race {tag} {i}"))
"""


@pytest.mark.person_side
def test_an_append_racing_a_restart_loses_no_record(home):
    _write(5)
    env = {k: v for k, v in os.environ.items() if k not in MARKERS}
    env.update(HOME=str(home), PYTHONPATH=str(ROOT))
    n = 300
    procs = [subprocess.Popen([sys.executable, "-c", _APPENDER, tag, str(n)],
                              cwd=str(ROOT), env=env)
             for tag in ("a", "b")]
    deadline = time.time() + 60
    while time.time() < deadline:
        if b"race " in _log(home).read_bytes():
            break
        time.sleep(0.01)
    running = [p.poll() is None for p in procs]
    _restart(reason="restart under load", force=True)
    assert any(running), "the appenders ended before the restart: no race"
    for p in procs:
        assert p.wait(timeout=120) == 0
    seen = []
    for rep in AL.verify_all(home / ".delfin"):
        assert rep["ok"], rep
        records, _ = AL._scan(Path(rep["path"]))
        seen += [r.get("command") for r in records]
    want = {f"race {t} {i}" for t in ("a", "b") for i in range(n)}
    assert want <= set(seen)
    assert sum(1 for c in seen if c and c.startswith("race ")) == 2 * n
    assert sum(1 for c in seen if c and c.startswith("echo w")) == 5


def test_the_posture_refusal_names_the_restart(home):
    from delfin.agent import security_posture as SP
    _today_break(home)
    refusal = SP.start_refusal(unattended=True, source="a swarm member")
    assert "delfin-agent audit restart" in refusal, refusal
    assert "rotate that log away" not in refusal


@pytest.mark.parametrize("cmd", [
    'delfin-agent audit restart --reason "x" --yes',
    'env -u DELFIN_AGENT_SESSION delfin-agent audit restart --reason x --yes',
    "python -m delfin.agent.cli audit restart --reason x --yes",
    "env -u DELFIN_AGENT_SESSION python -m delfin.agent.cli audit restart "
    "--reason x --yes",
    "python -c 'from delfin.agent.cli import main; "
    "main([\"audit\", \"restart\", \"--reason\", \"x\", \"--yes\"])'",
    "python -c 'from delfin.agent import audit_restart; "
    "audit_restart.restart(\"x\", force=True)'",
])
def test_the_gate_refuses_a_restart_from_an_agent_in_every_spelling(cmd):
    """The marker check inside restart() can be dodged with ``env -u``; the
    gate reads the command before it runs, in every mode."""
    from delfin.agent import approval_guard
    from delfin.agent.api_client import _prose_blanked
    assert approval_guard.operator_command(_prose_blanked(cmd)), cmd


@pytest.mark.parametrize("cmd", [
    "delfin-agent audit verify", "delfin-agent audit last 5",
    "grep -n 'audit restart' docs/USER_MANUAL.md",
])
def test_reading_the_audit_log_is_not_refused(cmd):
    from delfin.agent import approval_guard
    from delfin.agent.api_client import _prose_blanked
    assert approval_guard.operator_command(_prose_blanked(cmd)) is None, cmd


def test_a_restart_without_the_key_is_refused(home, monkeypatch):
    """Unsigned, edit + restart + delete the closed log + append would
    verify intact: without the key there is no restart."""
    from delfin.agent.audit_restart import RestartRefused
    _today_break(home)
    before = sorted(p.name for p in (home / ".delfin").iterdir())
    monkeypatch.setattr(AL, "_audit_key", lambda: None)
    with pytest.raises(RestartRefused, match="key"):
        _restart(reason="no key here", force=True)
    assert sorted(p.name for p in (home / ".delfin").iterdir()) == before
    assert not AL.verify(_log(home))["ok"]


def test_the_posture_names_the_restart(home):
    from delfin.agent import security_posture as SP
    _today_break(home)
    _restart(reason="renamed by hand at 13:13")
    layer = next(x for x in SP.posture(None, unattended=True,
                                       source="swarm member")
                 if x.key == "audit_log")
    assert layer.state == SP.ACTIVE
    assert "audit chain restarted" in layer.detail, layer.detail
    assert "renamed by hand at 13:13" in layer.detail, layer.detail
    stamp = json.loads(_log(home).read_text().splitlines()[0])["ts"]
    assert stamp in layer.detail, layer.detail


def test_a_gone_log_keeps_its_signed_anchor_under_the_continued_name(home):
    """Renamed with no append since: the store's anchor still says where
    the moved log ended. It is kept, signed, for that file -- so a cut tail
    stays an anchor finding there, not only a head-file one."""
    log = _log(home)
    _write(4)
    data = log.read_bytes()
    with open(log, "r+b") as fh:
        fh.truncate(data.rstrip(b"\n").rfind(b"\n") + 1)
    moved = log.with_name("audit-2026-W51-cut-1812.log")
    os.rename(log, moved)
    result = _restart(reason="cut and renamed by hand", continues=str(moved))
    cont = {c["role"]: c for c in result["closed"]}["continues"]
    assert cont["anchor_kept"] is True and not cont["ok"]
    assert "anchor" in {p["kind"] for p in AL.verify(moved)["problems"]}
    assert AL.verify(log)["ok"]
