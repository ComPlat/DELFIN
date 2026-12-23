"""A refused landing never sits silently (package lst).

Measured 2026-12-14: 20 finished waves sat up to 30 hours with a refused
land-test (``<tid>.landtest_failed`` / ``<tid>.landtest_result.json`` with
``ok=false``) and no live member. ``wave status`` and ``wave runs`` showed
them like any other finished wave, and the operator found the jam only by
reading 20 result files by hand.

Everything here drives the real entry point: ``cli.main(['swarm','wave',
...])`` for status, runs and the tick. The wave directories are built from
the marker set the incident recorded -- never a copied member log, never a
path from the recording host.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from conftest import child_env

from delfin.agent import cli
from delfin.agent.swarm import guard, wave

# Absent on ``origin/main``: the import is tolerant so that this file is RED
# ON THE BASE FOR THE STATED REASONS (a missing ``landing`` block in the
# status/runs answers, a tick that raises nothing) rather than for an
# ImportError that would measure nothing about behaviour.
try:
    from delfin.agent.swarm import landing_state
except ImportError:                                        # pragma: no cover - base only
    landing_state = None                                    # type: ignore[assignment]

#: A fixed clock: the age asserted below is deterministic on any machine.
NOW = 1_800_000_000.0

_ALIVE: list = []

_HEAD = "aaaaaaaabbbbccccdddddddddddddddd"
_HEAD2 = "eeeeeeeeffff00001111111111111111"

_FINDINGS = [
    "not red on the base: tests/test_new.py::test_says_it_was_red (it could "
    "not run there: no case)",
    "the duty's test run gave no verdict: the base run timed out after 600s "
    "-- NOT measured, not green",
    "possible duplicate: new delfin/agent/swarm/landing_state.py resembles "
    "existing delfin/dashboard/branch_cleanup.py (delete with an undo log); "
    "name it under '## Prior art' in scratch/PR.md",
    "scratch/PR.md:12 claims 'measured' -- no command and output is named",
    "merge conflict: delfin/agent/cli.py",
    "the bundle ships test-run configuration (tests/conftest.py): it decides "
    "how its own failures are reported, so a person reads it",
]

_EXPECTED_CLASSES = [
    "not-red-on-base",
    "base-run-timeout",
    "possible-duplicate",
    "unsupported-claim",
    "merge-conflict",
    "test-config",
]


def _a_gone_pid(env=None) -> int:
    """A pid that has been started and reaped, so it is nobody's. A fixed
    large constant is an ordinary pid on some host (``pid_max`` is 2**22
    here and wraps) -- the same rule as ``tests/conftest.py``'s ``gone_pid``."""
    p = subprocess.Popen([sys.executable, "-c", "pass"], env=env)
    p.wait()
    return p.pid


def _a_live_pid(env=None) -> tuple[int, str]:
    from delfin.agent import proc_identity
    p = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(300)"],
                         env=env)
    _ALIVE.append(p)
    for _ in range(200):
        fp = proc_identity.process_start(p.pid)
        if fp:
            return p.pid, fp
        time.sleep(0.02)
    raise AssertionError("no process fingerprint on this host")


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root and the host seams the tick reads -- the fixture pattern
    of ``test_every_recorded_stall_shape_is_found_in_one_tick.py``."""
    root = tmp_path / "waves"
    root.mkdir()
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(guard, "_now", lambda: NOW)
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "_honeytoken", lambda: {"ran": False})
    monkeypatch.setattr(guard, "_rework_wave_stagings", lambda: [])
    monkeypatch.setattr(guard, "_ledger", lambda lim: {})
    monkeypatch.setattr(guard, "_limits", lambda: dict(guard._GUARD_DEFAULTS))
    monkeypatch.setattr(guard, "_state_file", lambda: root / "guard_state.json")
    monkeypatch.setattr(guard, "_resume_after_a_reboot",
                        lambda st: {"resumed": 0})
    BOX.clear()
    yield root
    for p in _ALIVE:
        p.kill()
    del _ALIVE[:]


BOX: list[dict] = []


@pytest.fixture(autouse=True)
def _capture_attention(monkeypatch):
    monkeypatch.setattr(guard, "_attention",
                        lambda kind, title, detail: BOX.append(
                            {"kind": kind, "title": title,
                             "detail": json.loads(detail)}))
    # The same fixed clock the guard fixture sets (``guard._now``): the ages
    # asserted below are computed from file mtimes against this instant, so
    # they are the same on every machine. Skipped where the module is absent
    # (the base), so the file fails there on its assertions, not in setup.
    if landing_state is not None:
        monkeypatch.setattr(landing_state.time, "time", lambda: NOW)


def _tiny_repo(path: Path, *, advance: bool = False) -> str:
    """A real one-commit repository; returns its HEAD sha.

    The stage's own head comparison (``stages._land_test_wanted``) is what keeps
    a recorded refusal from being re-measured every tick. It can only be
    satisfied by a *REAL* HEAD that matches the record, so the fixture builds a
    real repository rather than a fake sha. ``advance=True`` adds a commit to
    an existing repository, standing in for the lander pushing new work.
    """
    path.mkdir(parents=True, exist_ok=True)
    if not (path / ".git").exists():
        for args in (["init", "-q", "-b", "main"],
                     ["config", "user.email", "t@example.org"],
                     ["config", "user.name", "t"],
                     ["commit", "-q", "--allow-empty", "-m", "c"]):
            subprocess.run(["git", *args], cwd=path, check=True, capture_output=True)
    elif advance:
        subprocess.run(["git", "commit", "-q", "--allow-empty", "-m", "c2"],
                       cwd=path, check=True, capture_output=True)
    out = subprocess.run(["git", "rev-parse", "HEAD"], cwd=path,
                         check=True, capture_output=True, text=True)
    return out.stdout.strip()


def _write_record(d: Path, tid: str, result: dict, *, age_h=None,
                  held=True, record_head=None):
    """Write ``<tid>.landtest_result.json`` and the held-lander markers for the
    worktree's CURRENT head."""
    head = _tiny_repo(d / f"{tid}-wt")
    rec = dict(result)
    rec["head"] = record_head if record_head is not None else head
    rp = d / f"{tid}.landtest_result.json"
    rp.write_text(json.dumps(rec, indent=1, sort_keys=True) + "\n")
    when = NOW - (age_h if age_h is not None else 30.0) * 3600
    os.utime(rp, (when, when))
    if held:
        from delfin.agent.swarm import landcheck
        findings = [str(x) for x in rec.get("findings") or []]
        key = hashlib.sha256("\n".join(findings).encode()).hexdigest()[:16]
        (d / f"{tid}.landtest_seen").write_text(
            " ".join([key] * (landcheck.MAX_RESUMES + 1)) + "\n")
        served = hashlib.sha256(
            (str(rec.get("head") or "") + "\n" + "\n".join(findings)).encode()
        ).hexdigest()[:16]
        (d / f"{tid}.landtest_served").write_text(served + "\n")
    return rec


def _member(root: Path, run: str, tid: str, *, alive=False, final=False,
            result=None, age_h=None, held=True, record_head=None):
    """Write one member's run dir exactly as the incident left it.

    The member gets a real worktree whose HEAD is stamped into the land-test
    record, plus (``held=True``) the markers of a lander whose self-check
    resumes are spent: ``landtest_seen`` holding the findings key
    ``MAX_RESUMES + 1`` times. Without both, the stage would either start a
    *new* duty or resume the member inside the same tick -- and since the
    tick's landing reader runs after ``stages.advance``, the member would be
    alive again by the time the reader looked, so the alert would correctly
    not fire and the test's outcome would depend on host capacity. That is
    not the shape the incident measured: the incident is a HELD, DEAD lander.

    ``record_head`` overrides the sha written into the record, to build a
    record for a head the branch has since left.
    """
    d = root / run
    d.mkdir(parents=True, exist_ok=True)
    log = d / f"{tid}.log"
    log.write_text(json.dumps({"type": "result", "stop_reason": "done",
                                "tool_calls": [{"name": "bash"}],
                                "text": "ok"}) + "\n")
    stamp = NOW - (age_h or 30.0) * 3600
    os.utime(log, (stamp, stamp))
    if final:
        (d / f"{tid}.final").write_text("final\n")
    wt = d / f"{tid}-wt"
    _tiny_repo(wt)
    if result is not None:
        _write_record(d, tid, result, age_h=age_h, held=held,
                      record_head=record_head)
    env = child_env(root.parent)
    if alive:
        pid, fp = _a_live_pid(env)
    else:
        pid, fp = _a_gone_pid(env), ""
    st = wave.load_state(run)
    st.setdefault("agents", {})[tid] = {
        "pid": pid, "proc_start": fp, "log": str(log), "started": stamp,
        "worktree": str(wt), "branch": f"wave/{run}/{tid}", "resumes": 1,
        "task": {"id": tid, "base": "main", "brief": "b"}}
    st["driven"] = True
    st["stages"] = True
    st["repo"] = str(d)
    wave._save_state(run, st)
    tasks = []
    tp = d / "tasks.json"
    if tp.exists():
        try:
            tasks = json.loads(tp.read_text())
        except ValueError:
            tasks = []
    if not any(t.get("id") == tid for t in tasks):
        tasks.append({"id": tid, "base": "main"})
    tp.write_text(json.dumps(tasks))
    return d


def _refused_record(head: str = _HEAD, findings=None) -> dict:
    return {"ok": False, "head": head, "base": "origin/main",
            "findings": list(findings if findings is not None else _FINDINGS),
            "seconds": 91.0, "tests": 3}


def _cli(capsys, *argv):
    rc = cli.main(["swarm", "wave", *argv])
    out = capsys.readouterr().out.strip()
    return rc, json.loads(out)


def _refused_items(run: str) -> list[dict]:
    return [i for i in BOX if "landing refused" in i["title"] and f"{run}/" in i["title"]]


# -- the reader ----------------------------------------------------------------------


def test_classes_are_named_from_the_incidents_findings():
    """Every refusal class the incident names is named, and an unnamed
    finding is 'other' rather than silence."""
    got = landing_state.classify_findings(_FINDINGS + ["something brand new"])
    assert got[:6] == _EXPECTED_CLASSES, got
    assert got[-1] == "other", got


def test_unnamed_findings_are_classified_by_the_gates_own_classifier(tmp_path):
    """A record without a ``findings`` key is re-classified by
    ``landcheck.blocking_findings`` -- the existing classifier, not a copy."""
    rec = {"ok": False, "not_measured": "the run gave no verdict", "merged": {}}
    from delfin.agent.swarm import landcheck
    want = landcheck.blocking_findings(rec)
    got = landing_state._findings_of(rec)
    assert got == want and got, (got, want)


# -- the CLI: wave status / wave runs -------------------------------------------------


def test_wave_status_names_the_refused_classes_and_age(waves, capsys):
    """RED on the base: ``wave status`` answers the member row it always
    answered, with no ``landing`` block -- the refusal and its classes are
    invisible, which is the measured defect."""
    _member(waves, "w301", "zz-land", result=_refused_record(), age_h=30.0)
    rc, out = _cli(capsys, "status", "w301")
    assert rc == 0, out
    row = next(m for m in out["members"] if m["id"] == "zz-land")
    land = row["landing"]                       # KeyError on the base
    assert land["state"] == "refused", land
    assert land["classes"] == _EXPECTED_CLASSES, land
    assert land["age_min"] == pytest.approx(30.0 * 60, abs=1.0), land
    assert land["result_file"].endswith("zz-land.landtest_result.json"), land
    assert "a person decides" in land["decision"], land
    assert out["landing"]["refused"] == 1, out["landing"]
    assert out["landing"]["oldest_refusal_age_min"] == pytest.approx(1800.0, abs=1.0)


def test_wave_runs_counts_the_refusals(waves, capsys):
    """RED on the base: ``wave runs`` shows no landing block at all."""
    _member(waves, "w301", "zz-land", result=_refused_record(), age_h=30.0)
    _member(waves, "w302", "zz-land", result={"ok": True, "head": _HEAD,
                                              "findings": []})
    (waves / "w302" / "zz-land.final").write_text("final\n")
    rc, out = _cli(capsys, "runs")
    assert rc == 0, out
    by_run = {r["run"]: r for r in out["runs"]}
    assert by_run["w301"]["landing"]["refused"] == 1, by_run["w301"]
    assert by_run["w301"]["landing"]["classes"] == _EXPECTED_CLASSES
    assert by_run["w302"]["landing"]["refused"] == 0, by_run["w302"]
    assert by_run["w302"]["landing"]["classes"] == []
    # The rows the operator already reads are unchanged in shape and meaning.
    assert by_run["w301"]["states"].get("ended") == 1, by_run["w301"]


def test_a_green_wave_shows_no_refusal(waves, capsys):
    """CONTROL (green on the base and here): a green, final lander is a final
    lander and no refusal appears."""
    _member(waves, "w302", "zz-land", final=True,
            result={"ok": True, "head": _HEAD, "findings": []}, age_h=1.0)
    rc, out = _cli(capsys, "status", "w302")
    assert rc == 0
    row = next(m for m in out["members"] if m["id"] == "zz-land")
    assert row.get("landing", {}).get("state", "final") == "final"
    assert not _refused_items("w302")


def test_a_stale_head_refusal_is_counted_in_the_summary_and_runs(
        waves, capsys, monkeypatch):
    """A refused record for a head the branch has left is still a refusal:
    the run-level summary and ``wave runs`` report its count, classes and
    age (only the per-member ``state`` says it is stale and the stage owes
    a re-measure). It raises no inbox item."""
    _member(waves, "w310", "zz-land", result=_refused_record(), age_h=2.0,
            record_head=_HEAD)
    from delfin.agent.swarm import stages
    monkeypatch.setattr(
        stages, "_start_land_test",
        lambda run, tid, wt, base: {"id": tid, "did": "land-test started",
                                    "why": "stubbed in this test"})
    rc, out = _cli(capsys, "status", "w310")
    assert rc == 0, out
    row = next(m for m in out["members"] if m["id"] == "zz-land")
    assert row["landing"]["state"] == "refused-stale-head", row["landing"]
    assert out["landing"]["refused"] == 1, out["landing"]
    assert out["landing"]["classes"] == _EXPECTED_CLASSES, out["landing"]
    assert out["landing"]["oldest_refusal_age_min"] == pytest.approx(
        120.0, abs=1.0), out["landing"]

    rc, runs = _cli(capsys, "runs")
    assert rc == 0, runs
    by_run = {r["run"]: r for r in runs["runs"]}
    assert by_run["w310"]["landing"]["refused"] == 1, by_run["w310"]
    assert by_run["w310"]["landing"]["classes"] == _EXPECTED_CLASSES
    assert by_run["w310"]["landing"]["oldest_refusal_age_min"] == pytest.approx(
        120.0, abs=1.0), by_run["w310"]

    rc, out = _cli(capsys, "tick")
    assert rc == 0 and out["landing_refusals"] == 0, out
    assert not _refused_items("w310"), BOX


def test_status_says_whether_anyone_is_working_the_refusal(waves, capsys):
    """The status member row carries ``alive`` from the reader, so an
    operator can tell a jammed dead lander from one still being worked on."""
    _member(waves, "w311", "zz-land", alive=True, result=_refused_record(),
            age_h=0.2)
    rc, out = _cli(capsys, "status", "w311")
    assert rc == 0, out
    row = next(m for m in out["members"] if m["id"] == "zz-land")
    assert row["landing"]["alive"] is True, row["landing"]

    _member(waves, "w312", "zz-land", result=_refused_record(), age_h=0.2)
    rc, out = _cli(capsys, "status", "w312")
    assert rc == 0, out
    row = next(m for m in out["members"] if m["id"] == "zz-land")
    assert row["landing"]["alive"] is False, row["landing"]


# -- the tick ------------------------------------------------------------------------


def test_the_tick_raises_exactly_one_item_for_a_refused_wave(waves, capsys):
    """RED on the base: the tick raises nothing for a dead member holding a
    refused land-test -- 20 waves sat 30 h this way."""
    _member(waves, "w301", "zz-land", result=_refused_record(), age_h=30.0)
    _member(waves, "w302", "zz-land", final=True,
            result={"ok": True, "head": _HEAD, "findings": []})
    _member(waves, "w303", "zz-land", alive=True,
            result=_refused_record(), age_h=0.1)
    rc, out = _cli(capsys, "tick")
    assert rc == 0, out
    items = _refused_items("w301")
    assert len(items) == 1, BOX
    it = items[0]
    assert it["kind"] == "run_failed", it
    assert it["title"] == "Swarm w301/zz-land: landing refused (1800m)", it["title"]
    assert it["detail"]["classes"] == _EXPECTED_CLASSES, it["detail"]
    assert it["detail"]["result_file"].endswith("zz-land.landtest_result.json")
    assert it["detail"]["who_decides"] == "a person", it["detail"]
    # A green wave and a wave still being worked on raise nothing.
    assert not _refused_items("w302")
    assert not _refused_items("w303")
    assert out["landing_refusals"] == 1, out

    # Deduplicated per wave and head: a second pass raises nothing new.
    BOX.clear()
    rc, out = _cli(capsys, "tick")
    assert rc == 0 and out["landing_refusals"] == 0, out
    assert not _refused_items("w301"), BOX


def test_a_new_head_re_raises(waves, capsys):
    """The dedup key is the wave and the head: after new commits, the same
    wave raises again. No new commits -> no second item, ever."""
    _member(waves, "w301", "zz-land", result=_refused_record(), age_h=30.0)
    rc, out = _cli(capsys, "tick")
    assert rc == 0 and out["landing_refusals"] == 1, out
    BOX.clear()

    # Same head, same findings: still one item only.
    rc, out = _cli(capsys, "tick")
    assert rc == 0 and out["landing_refusals"] == 0, out

    # The lander commits: the branch moves, the duty runs again, and the new
    # head is refused in turn. The tick must speak again.
    d = waves / "w301"
    new_head = _tiny_repo(d / "zz-land-wt", advance=True)
    _write_record(d, "zz-land",
                  _refused_record(findings=["not red on the base: tests/test_new.py::t2"]),
                  age_h=0.0)
    rc, out = _cli(capsys, "tick")
    assert rc == 0 and out["landing_refusals"] == 1, out
    items = _refused_items("w301")
    assert len(items) == 1, BOX
    rc, st = _cli(capsys, "status", "w301")
    row = next(m for m in st["members"] if m["id"] == "zz-land")
    assert row["landing"]["state"] == "refused", row["landing"]
    assert row["landing"]["head"] == new_head[:12], row["landing"]
    assert row["landing"]["classes"] == ["not-red-on-base"], row["landing"]


def test_a_live_member_working_a_refusal_is_not_a_jam(waves, capsys):
    """CONTROL (green on the base and here): a member still alive on a
    refused head is the stage's business, not an operator item."""
    _member(waves, "w304", "zz-land", alive=True, result=_refused_record())
    rc, out = _cli(capsys, "tick")
    assert rc == 0
    assert not _refused_items("w304"), BOX


def test_a_defective_result_file_is_not_read_as_clean(waves, capsys):
    """Fail closed: a torn/invalid result file is 'unmeasured', never
    'clean' -- the reader must not turn a jam into a silent pass."""
    d = _member(waves, "w305", "zz-land")
    (d / "zz-land.landtest_result.json").write_text('{"ok": fal')
    rc, out = _cli(capsys, "status", "w305")
    assert rc == 0
    row = next(m for m in out["members"] if m["id"] == "zz-land")
    assert row["landing"]["state"] == "unmeasured", row["landing"]
    assert row["landing"]["classes"] == []


def test_a_record_for_a_head_the_branch_has_left_is_shown_not_alerted(
        waves, capsys, monkeypatch):
    """A record for an older head means the stage still owes a re-measure:
    visible in status, silent in the inbox (the held-lander stall reader
    owns the case where the stage cannot pay that debt). The duty starter
    is stubbed so the stage's own re-measure attempt -- not this package's
    subject -- spawns nothing."""
    d = _member(waves, "w308", "zz-land", result=_refused_record(), age_h=2.0,
                record_head=_HEAD)
    from delfin.agent.swarm import stages
    monkeypatch.setattr(
        stages, "_start_land_test",
        lambda run, tid, wt, base: {"id": tid, "did": "land-test started",
                                    "why": "stubbed in this test"})

    rc, out = _cli(capsys, "status", "w308")
    assert rc == 0
    row = next(m for m in out["members"] if m["id"] == "zz-land")
    assert row["landing"]["state"] == "refused-stale-head", row["landing"]
    assert row["landing"]["classes"] == _EXPECTED_CLASSES, row["landing"]

    rc, out = _cli(capsys, "tick")
    assert rc == 0 and out["landing_refusals"] == 0, out
    assert not _refused_items("w308"), BOX


def test_an_unreadable_wave_is_not_silent(waves, capsys, monkeypatch):
    """FAIL CLOSED: a run the reader cannot read raises one item naming the
    error (and does not count as a refusal class)."""
    _member(waves, "w309", "zz-land", result=_refused_record())

    def boom(run, **kw):
        raise OSError("disk vanished")

    monkeypatch.setattr(landing_state, "landing_state", boom)
    rc, out = _cli(capsys, "tick")
    assert rc == 0, out
    assert out["landing_refusals"] == 1, out
    unreadable = [i for i in BOX if "unreadable" in i["title"]]
    assert len(unreadable) == 1, BOX
    assert "OSError: disk vanished" in unreadable[0]["detail"]["error"], unreadable
    assert unreadable[0]["detail"]["who_decides"] == "a person"
    # The failure is not re-raised every tick for the same error, but a
    # changed error speaks again.
    BOX.clear()
    rc, out = _cli(capsys, "tick")
    assert rc == 0 and out["landing_refusals"] == 0, out

    def boom2(run, **kw):
        raise OSError("disk vanished differently")

    monkeypatch.setattr(landing_state, "landing_state", boom2)
    rc, out = _cli(capsys, "tick")
    assert rc == 0 and out["landing_refusals"] == 1, out


def test_no_attention_item_is_raised_twice_across_two_jams(waves, capsys):
    """One item per refused wave: two different waves each raise once, in
    the same pass, and neither raises twice."""
    for run in ("w306", "w307"):
        _member(waves, run, "zz-land", result=_refused_record(), age_h=12.0)
    rc, out = _cli(capsys, "tick")
    assert rc == 0 and out["landing_refusals"] == 2, out
    BOX.clear()
    rc, out = _cli(capsys, "tick")
    assert rc == 0 and out["landing_refusals"] == 0, out
