"""A TAMPERED audit chain refuses an unattended start; a merely-unverified one starts.

Input: ``security_posture.posture`` / ``start_refusal`` with the audit
layer's own verify forced (the way
``test_a_security_posture_command_says_what_holds_here`` forces the other
layers), the product's entry point ``cli.main(["security", "posture"])``
for the report, and ``swarm.launch.start_members(spec, execute=True)`` for
the swarm start.

Output: the layer's state, the refusal text, the CLI's line and JSON, and
whether start_members created any worktree.

Why this test exists. ``audit_log.verify`` distinguishes two very different
answers: ``problems`` naming an edited, removed or inserted line (kinds
``chain``, ``mac``, ``head``, ...) -- positive evidence a record was
changed -- and the bounded check's ``checkpoint`` problem, which only says
NOWHERE TRUSTWORTHY WAS FOUND TO START READING FROM. Until this change
``_chain_layer`` turned both into DEGRADED, and DEGRADED is not
``Layer.missing``, so ``missing_required`` never saw the audit layer and an
unattended start -- a swarm member, a schedule, the SSH door -- ran on a
log with a line proven edited. The one layer an unattended start requires
was the one its own verifier said was broken, silently.

What is pinned here:

* a verify report with a non-checkpoint problem gives the new TAMPERED
  state, counts as missing, and ``start_refusal`` for an unattended start
  is non-empty and names the audit layer;
* the same through the BOUNDED start path (the route a log over the scan
  cap takes): a proven edit reported by the bounded check is TAMPERED too;
* a checkpoint-only report (nowhere to start reading) stays DEGRADED and
  the start is NOT refused -- that is what the bounded-time start needs;
* the exception path (the chain could not be read at all) stays
  UNAVAILABLE and still refuses;
* a person's accepted exception (``allow_missing: ["audit_log"]``) still
  excuses a TAMPERED log;
* ``delfin-agent security posture`` prints the row as TAMPERED, says an
  unattended start is REFUSED here, still exits 0, and its ``--json``
  names the state and the missing key;
* ``start_members(execute=True)`` consults ``start_refusal`` BEFORE any
  side effect: refused, no worktree and no member settings exist.

Controls that pass on the base too, so a fix that refuses everything fails:
a clean chain starts everywhere; the checkpoint-only start still runs; a
dry run never consults the posture; an attended (person) start is never
refused by a tampered chain -- only unattended starts are; the swarm start
with a clean chain still creates its worktrees.
"""

from __future__ import annotations

import io
import textwrap
from pathlib import Path

import pytest


# ---------------------------------------------------------------------------
# The audit layer's verify, forced the way the other layer tests force theirs
# ---------------------------------------------------------------------------

def _report(problems):
    return {"path": "audit.log", "ok": not problems, "records": 3,
            "chained": 3, "legacy": 0, "problems": list(problems),
            "notes": []}


TAMPERED_PROBLEMS = [{"line": 4, "kind": "chain",
                      "detail": "prev does not match line 3"}]
CHECKPOINT_PROBLEM = [{"line": 0, "kind": "checkpoint",
                       "detail": "the log carries no checkpoint"}]


@pytest.fixture()
def forced(monkeypatch, tmp_path):
    """A private HOME and the audit layer's verify under the test's hand.

    Only the audit layer is forced: the cage, network and credentials keep
    this host's real states, which is what the start refusal is about --
    the ``audit_log`` requirement holds on every unattended start whatever
    the other layers do. ``bounded_problems`` answers the
    ``verify(bounded=True)`` call the large-log start path makes, so a test
    can drive that branch without building a 4 MB log.
    """
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    monkeypatch.delenv("DELFIN_REMOTE_CLIENT", raising=False)
    settings = {"agent": {}}
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda *a, **k: settings)

    from delfin.agent import audit_log
    log = home / ".delfin" / "audit.log"
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: log)
    real_access = audit_log.os.access
    monkeypatch.setattr(
        audit_log.os, "access",
        lambda path, mode: (True if str(path).startswith(str(home))
                            else real_access(path, mode)))
    state = {"problems": [], "bounded_problems": None, "raises": False,
             "log": log, "settings": settings}

    def _verify(path=None, *, bounded=False):
        if state["raises"]:
            raise RuntimeError("the chain could not be read")
        if bounded and state["bounded_problems"] is not None:
            return _report(state["bounded_problems"])
        return _report(state["problems"])

    monkeypatch.setattr(audit_log, "verify", _verify)
    return state


def _audit_layer(**kw):
    from delfin.agent import security_posture as SP
    layers = SP.posture(None, unattended=True, **kw)
    return next(l for l in layers if l.key == "audit_log"), layers


# ---------------------------------------------------------------------------
# The new state, and the refusal it feeds
# ---------------------------------------------------------------------------

def test_a_tampered_chain_reports_the_tampered_state_and_refuses(forced):
    """The defect: an edited line was DEGRADED, DEGRADED is not missing,
    so nothing refused the start. It must be its own refusing state."""
    from delfin.agent import security_posture as SP
    forced["problems"] = TAMPERED_PROBLEMS
    layer, layers = _audit_layer(source="a swarm member")
    assert layer.state == SP.TAMPERED, (layer.state, layer.detail)
    assert layer.missing, "TAMPERED must count as a layer that does not hold"
    assert any(l.key == "audit_log" for l in SP.missing_required(layers)), \
        [(l.key, l.state) for l in layers]
    refusal = SP.start_refusal(unattended=True, source="a swarm member")
    assert refusal, "an edited audit chain let an unattended start go ahead"
    assert "audit log" in refusal.lower(), refusal
    assert "nothing was run" in refusal, refusal
    # The way out must be the one for an EDITED chain, not the generic
    # "make the directory holding the audit log writable": `_fix_for` branches
    # on TAMPERED, and without this line that branch survived its mutant while
    # every operator was told to check a writable directory for an edit.
    # (The layer's own `detail` already says `delfin-agent audit verify`, so
    # asserting on that would pass with the branch gone.)
    assert "do not edit it back" in refusal, refusal


def test_a_foreign_key_record_refuses_and_is_named_as_such(forced):
    """A record signed by another store's key still refuses, and the
    posture's sentence says what it is instead of "a finding this version
    cannot read".

    Red on the base: ``foreign_key`` is not a kind that version knows, so
    the same report produces the generic unread-kinding text.
    """
    from delfin.agent import security_posture as SP
    forced["problems"] = [{
        "line": 2, "kind": "foreign_key",
        "detail": "the record was signed with another key than this log's"}]
    layer, _layers = _audit_layer(source="a swarm member")
    assert layer.state == SP.TAMPERED, (layer.state, layer.detail)
    assert "foreign_key" in layer.detail, layer.detail
    assert "another store's key" in layer.detail, layer.detail
    assert "cannot read" not in layer.detail, layer.detail


def test_a_proven_edit_on_the_bounded_start_path_also_refuses(forced,
                                                              monkeypatch):
    """The large-log branch (log over ``_CHAIN_SCAN_LIMIT``) verifies
    bounded. A bounded report naming a chain problem is proof of an edit
    (the reader hashed the bytes and they disagree), not the checkpoint's
    "nowhere to start" note -- that route must refuse too. The cap is
    lowered instead of writing 4 MB; the branch under test is the code,
    not the byte count."""
    from delfin.agent import security_posture as SP
    forced["log"].write_text("record\nrecord\n", encoding="utf-8")
    forced["bounded_problems"] = [{"line": 9, "kind": "chain",
                                   "detail": "prev does not match"}]
    monkeypatch.setattr(SP, "_CHAIN_SCAN_LIMIT", 4)
    layer, layers = _audit_layer(source="a scheduled fire")
    assert layer.state == SP.TAMPERED, (layer.state, layer.detail)
    assert any(l.key == "audit_log" for l in SP.missing_required(layers))
    refusal = SP.start_refusal(unattended=True, source="a scheduled fire")
    assert refusal and "audit log" in refusal.lower(), (
        f"the bounded start path accepted a proven edit: {refusal!r}")


def test_a_checkpoint_only_report_still_starts(forced, monkeypatch):
    """The control the package names: 'no trustworthy place to start' is
    not proof of an edit. On the bounded path it must stay DEGRADED and
    must NOT refuse -- every bounded start on a checkpointless large log
    would else die."""
    from delfin.agent import security_posture as SP
    forced["log"].write_text("record\nrecord\n", encoding="utf-8")
    forced["bounded_problems"] = [CHECKPOINT_PROBLEM[0]]
    monkeypatch.setattr(SP, "_CHAIN_SCAN_LIMIT", 4)
    layer, layers = _audit_layer(source="a swarm member")
    assert layer.state == SP.DEGRADED, (layer.state, layer.detail)
    assert not layer.missing
    assert SP.missing_required(layers) == [], (
        [(l.key, l.state) for l in layers])
    assert SP.start_refusal(unattended=True,
                            source="a swarm member") == "", (
        "a checkpoint-only (unverified) chain refused a start")


def test_a_swarm_start_refuses_when_the_posture_cannot_be_verified(
        swarm_repo, forced, monkeypatch):
    """The fail-closed half of the same guard, at the layer that runs.

    ``start_members`` wraps the consult in ``except Exception: raise
    LaunchError`` on purpose: a posture that cannot be computed is not a
    clean posture. ``start_refusal`` catches its own read failures, so the
    only way this guard is exercised is the call itself failing -- a broken
    import, a detector that raises before the inner ``try``. The start's
    first side effect is a worktree, so the refusal must come first. This
    drives it through the SWARM start, not through ``start_refusal``: a test
    that only calls the helper measures the helper, which is why the dropped
    ``raise`` survived the mutants of line 161."""
    from delfin.agent import security_posture as SP
    from delfin.agent.swarm import launch

    def _boom(*_a, **_k):
        raise RuntimeError("the posture could not be read")

    monkeypatch.setattr(SP, "start_refusal", _boom)
    monkeypatch.setenv("SLURM_JOB_ID", "1")   # not a login node: the refusal
    # under test is the fail-closed posture one, not the login-node guard's.
    with pytest.raises(launch.LaunchError) as exc:
        launch.start_members(_spec(swarm_repo), execute=True, repo=swarm_repo)
    assert "could not be verified" in str(exc.value), str(exc.value)
    assert not (swarm_repo / ".swarm").exists(), (
        "a start whose posture could not be verified created worktrees")


def test_an_unreadable_chain_still_refuses_as_unavailable(forced):
    """The F9 path is unchanged: verify raising is UNAVAILABLE and refuses."""
    from delfin.agent import security_posture as SP
    forced["raises"] = True
    layer, _layers = _audit_layer(source="a swarm member")
    assert layer.state == SP.UNAVAILABLE, layer.state
    assert "could not be read" in SP.start_refusal(
        unattended=True, source="a swarm member")


def test_an_unknown_problem_kind_refuses_instead_of_starting(forced):
    """Fail closed on a kind this code has never seen. The first version
    treated an unrecognized kind as DEGRADED and let the start go ahead --
    "probably clean" about bytes the reader cannot name, which is the one
    answer a tamper check may not give. A newer ``_scan`` adding a kind
    must refuse through the old reader, not pass unread."""
    from delfin.agent import security_posture as SP
    forced["problems"] = [{"line": 7, "kind": "a_kind_from_a_newer_scan",
                           "detail": "not one this version knows"}]
    layer, _layers = _audit_layer(source="a swarm member")
    assert layer.state == SP.TAMPERED, (layer.state, layer.detail)
    assert "cannot be called clean" in layer.detail, layer.detail
    refusal = SP.start_refusal(unattended=True, source="a swarm member")
    assert refusal, "an unrecognized chain finding let an unattended start go"


def test_a_tampered_chain_is_excused_by_the_persons_exception(forced):
    """The accepted-exception route must cover the new state too -- one way
    to accept a gap -- not just the UNAVAILABLE one it was written for."""
    from delfin.agent import security_posture as SP
    forced["problems"] = TAMPERED_PROBLEMS
    forced["settings"]["agent"]["security_posture"] = {
        "allow_missing": ["audit_log"]}
    assert SP.start_refusal(unattended=True,
                            source="a swarm member") == "", (
        "the person's accepted exception did not excuse a TAMPERED log")


# ---------------------------------------------------------------------------
# The same verdict from the REAL verifier on a REAL chain (no forced fake)
# ---------------------------------------------------------------------------

@pytest.fixture()
def store(tmp_path, monkeypatch):
    """A private HOME, a private trust store, no agent-session marker and
    no settings, so the writer signs what it appends and the posture reads
    this test's log (the way the bounded-chain test arranges its store,
    plus the posture's own home/settings isolation)."""
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda *a, **k: {"agent": {}})
    from delfin.agent import trust_store
    monkeypatch.setattr(trust_store, "store_dir",
                        lambda: tmp_path / "trust_store")
    trust_store.forget_cached_keys()
    yield tmp_path / "trust_store"
    trust_store.forget_cached_keys()


def _write_chain(tmp_path, n=5):
    from delfin.agent import audit_log
    log = tmp_path / "state" / "audit.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    for i in range(n):
        audit_log.append(audit_log.make_record(
            tool="bash", decision="auto", command=f"echo keep {i}"),
            log_path=log)
    return log


def test_a_real_chain_with_one_record_edited_is_tampered(tmp_path, store,
                                                         monkeypatch):
    """The forced-verify tests above pin the report handling; this one
    pins the whole route: the writer's own signed chain, one record edited
    in place on disk, the product's verifier finding it, and the posture
    refusing on it. A fake that behaved unlike the verifier would pass the
    tests above and fail this one."""
    from delfin.agent import audit_log, security_posture as SP
    log = _write_chain(tmp_path)
    # Edit record 2 in place, same byte length, so the file's size and the
    # head file stay consistent and only the chain/mac can catch it.
    data = log.read_bytes().split(b"\n")
    target = b"echo keep 2"
    at = data[2].find(target)
    assert at > 0, data[2][:80]
    data[2] = (data[2][:at] + b"echo KEEP 2" +
               data[2][at + len(target):])
    log.write_bytes(b"\n".join(data))
    rep = audit_log.verify(log)
    kinds = {p["kind"] for p in rep["problems"]}
    assert not rep["ok"] and kinds, (
        "the verifier did not even see this edit; the test would prove "
        f"nothing (kinds={kinds})")
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: log)
    layer, layers = _audit_layer(source="a swarm member")
    assert layer.state == SP.TAMPERED, (layer.state, layer.detail, kinds)
    assert SP.start_refusal(unattended=True,
                            source="a swarm member"), "real edit, no refusal"


def test_a_real_chain_written_partly_inside_a_session_still_starts(
        tmp_path, store, monkeypatch):
    """The control the kinds measurement forced. Inside an agent session
    the account key is unreachable, so a record appended there carries no
    signature: ``unkeyed``. That is not evidence of a change, and refusing
    it would end every unattended start on a host whose log ever ran a
    turn. Written for real: keyed records, one agent-session record, one
    keyed -- and the start must go ahead."""
    from delfin.agent import audit_log, security_posture as SP
    log = _write_chain(tmp_path, n=2)
    monkeypatch.setenv("DELFIN_AGENT_SESSION", "sess-fake")
    audit_log.append(audit_log.make_record(tool="bash", decision="auto",
                                           command="echo in session"),
                     log_path=log)
    monkeypatch.delenv("DELFIN_AGENT_SESSION")
    audit_log.append(audit_log.make_record(tool="bash", decision="auto",
                                           command="echo keyed again"),
                     log_path=log)
    rep = audit_log.verify(log)
    kinds = {p["kind"] for p in rep["problems"]}
    assert kinds == {"unkeyed"}, (
        "the benign case this control guards is not the one the writer "
        f"produces (kinds={kinds}) -- re-read _scan before trusting this")
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: log)
    layer, layers = _audit_layer(source="a swarm member")
    assert layer.state == SP.DEGRADED, (layer.state, layer.detail)
    assert SP.missing_required(layers) == [], (
        [(l.key, l.state) for l in layers])
    assert SP.start_refusal(unattended=True,
                            source="a swarm member") == "", (
        "an unsigned (agent-session) record refused an unattended start")


def test_a_tampered_chain_never_refuses_an_attended_start(forced):
    """Control on the attended side: with a person at it the same chain is
    reported but starts -- posture refuses unattended starts, not people."""
    from delfin.agent import security_posture as SP
    forced["problems"] = TAMPERED_PROBLEMS
    assert SP.start_refusal(unattended=False, source="person") == ""


# ---------------------------------------------------------------------------
# The posture command shows it (the product's entry point)
# ---------------------------------------------------------------------------

def _cli(argv, monkeypatch):
    from delfin.agent import cli as agent_cli
    monkeypatch.setattr("sys.stdin", io.TextIOWrapper(io.BytesIO(b"")))
    monkeypatch.chdir(Path.cwd())
    return agent_cli.main(argv)


def test_the_security_posture_command_shows_tampered_and_refused(
        forced, monkeypatch, capsys):
    forced["problems"] = TAMPERED_PROBLEMS
    monkeypatch.setenv("DELFIN_SWARM_RUN", "job-1")  # source: swarm member
    rc = _cli(["security", "posture"], monkeypatch)
    out = capsys.readouterr()
    text = out.out + out.err
    assert rc == 0, text          # states are the answer, not an error
    audit_line = [l for l in text.splitlines()
                  if l.strip().startswith("audit log")]
    assert audit_line, text
    assert "TAMPERED" in audit_line[0], audit_line
    assert "REFUSED" in text, text
    assert "audit log" in text, text


def test_the_security_posture_json_names_the_tampered_state(
        forced, monkeypatch, capsys):
    import json
    forced["problems"] = TAMPERED_PROBLEMS
    monkeypatch.setenv("DELFIN_SWARM_RUN", "job-1")
    rc = _cli(["security", "posture", "--json"], monkeypatch)
    out = capsys.readouterr()
    assert rc == 0, out.out + out.err
    data = json.loads(out.out)
    row = next(l for l in data["layers"] if l["key"] == "audit_log")
    assert row["state"] == "tampered", row
    assert "audit_log" in data["missing_required"], data["missing_required"]


# ---------------------------------------------------------------------------
# The swarm start consults start_refusal BEFORE any side effect
# ---------------------------------------------------------------------------

@pytest.fixture()
def swarm_repo(tmp_path, monkeypatch):
    """A git repo with a swarm.yaml (same shape as test_sw1_actions)."""
    import subprocess
    (tmp_path / "delfin" / "agent" / "swarm").mkdir(parents=True)
    (tmp_path / "delfin" / "agent" / "swarm" / "__init__.py").write_text(
        "", encoding="utf-8")
    (tmp_path / "delfin" / "pkg").mkdir(parents=True)
    (tmp_path / "delfin" / "pkg" / "core.py").write_text(
        "x = 1\n", encoding="utf-8")
    (tmp_path / "swarm.yaml").write_text(textwrap.dedent("""
        goal: Ship the feature
        packages:
          - name: core
            owned: ["delfin/pkg/**"]
            task: Build it
    """), encoding="utf-8")
    subprocess.run(["git", "init", "-b", "main", str(tmp_path)], check=True,
                   capture_output=True)
    env = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t",
           "HOME": str(tmp_path)}
    subprocess.run(["git", "add", "delfin", "swarm.yaml"], cwd=tmp_path,
                   check=True, capture_output=True, env=env)
    subprocess.run(["git", "commit", "-m", "init"], cwd=tmp_path, check=True,
                   capture_output=True, env=env)
    return tmp_path


def _spec(repo):
    from delfin.agent.swarm.spec import load_spec
    return load_spec(repo / "swarm.yaml")


def test_a_swarm_start_refuses_before_touching_the_repo(swarm_repo, forced,
                                                        monkeypatch):
    """self-a2 A9: start_members never consulted start_refusal, so the
    swarm -- a machine start with nobody at it -- began building member
    worktrees on a host whose posture refuses it. With an edit forced into
    verify, execute=True must refuse and create NOTHING."""
    from delfin.agent.swarm import launch
    forced["problems"] = TAMPERED_PROBLEMS
    monkeypatch.setenv("DELFIN_SWARM_RUN", "job-9")
    monkeypatch.setenv("SLURM_JOB_ID", "1")   # not a login node: the
    # refusal under test is the posture's, not the login-node guard's.
    with pytest.raises(launch.LaunchError) as exc:
        launch.start_members(_spec(swarm_repo), execute=True,
                             repo=swarm_repo)
    assert "audit log" in str(exc.value).lower(), str(exc.value)
    assert not (swarm_repo / ".swarm").exists(), (
        "the refused start created worktrees before refusing")


def test_a_person_typed_swarm_start_also_refuses(swarm_repo, forced,
                                                 monkeypatch):
    """A person who types `delfin-agent swarm start` has a terminal, but
    the members it creates do not. The first version of this check asked
    ``unattended_here()`` -- "is anyone at THIS process's stdin?" -- and so
    skipped itself in exactly that case. Measured 2026-12-12: with a tty on
    stdin, a chain with an edited record created the worktrees and returned
    them. The start is unattended by what it starts."""
    from delfin.agent.swarm import launch
    forced["problems"] = TAMPERED_PROBLEMS
    for var in ("DELFIN_SWARM_RUN", "DELFIN_REMOTE_CLIENT"):
        monkeypatch.delenv(var, raising=False)
    monkeypatch.setenv("SLURM_JOB_ID", "1")
    # A person at a terminal: the process's own stdin IS a tty.
    monkeypatch.setattr("sys.stdin", io.StringIO())
    monkeypatch.setattr("sys.stdin.isatty", lambda: True, raising=False)
    with pytest.raises(launch.LaunchError) as exc:
        launch.start_members(_spec(swarm_repo), execute=True,
                             repo=swarm_repo)
    assert "audit log" in str(exc.value).lower(), str(exc.value)
    assert not (swarm_repo / ".swarm").exists(), (
        "a person-typed start on a tampered chain created worktrees")


def test_a_swarm_start_with_a_clean_chain_still_starts(swarm_repo, forced,
                                                       monkeypatch):
    """Control: the same execute=True path with nothing wrong starts --
    the check refuses tampered chains, not swarms."""
    from delfin.agent.swarm import launch
    monkeypatch.setenv("DELFIN_SWARM_RUN", "job-9")
    monkeypatch.setenv("SLURM_JOB_ID", "1")
    result = launch.start_members(_spec(swarm_repo), execute=True,
                                  repo=swarm_repo)
    assert result["started"], result


def test_a_swarm_dry_run_never_consults_the_posture(swarm_repo, forced,
                                                    monkeypatch):
    """Control on the other half: a dry run has no side effect to protect
    and must not refuse -- it is how a person inspects the plan."""
    from delfin.agent.swarm import launch
    forced["problems"] = TAMPERED_PROBLEMS
    monkeypatch.setenv("DELFIN_SWARM_RUN", "job-9")
    plan = launch.plan_launch(_spec(swarm_repo))
    assert plan["dry_run"] is True and plan["members"]
    with pytest.raises(launch.LaunchError, match="execute"):
        launch.start_members(_spec(swarm_repo))
