"""A pytest run over the suite leaves nothing in the user's home.

Two measured ways a run wrote the operator's real ``~/.delfin`` even though
the suite has a per-test redirect:

* the ``dx-probe-*`` sandbox probes. ``conftest.requires_a_working_sandbox``
  is a decorator and ``sandbox_refusal_reason`` feeds a ``skipif``, so both
  run when a test module is IMPORTED -- during collection, before the
  autouse ``_isolate_user_state`` fixture exists. Each probe drives
  ``bash true`` through the product's ``_doc_executor``, which audits the
  call. Measured on this base: one ``pytest --collect-only`` over
  ``tests/test_agent_sandbox.py`` and
  ``tests/test_a_run_can_hide_paths_from_its_cage.py`` left
  ``.delfin/audit.log`` (3936 bytes), its ``.head``, its lock and two
  ``trust_store`` files in the fake home; a full-suite collection left a
  71686-byte audit log (68318 tests).
* the session-scoped sink table. ``_user_state_targets`` resolved every
  sink's MODULE OBJECT once; ``_run_pipeline`` in
  ``test_welle5l_t3b_daqiwaz_pyridine_coverage.py`` deletes every
  ``delfin*`` module from ``sys.modules`` and imports again, so from then
  on the redirect patched objects nobody used and the product wrote to the
  real home again. Measured on this base, that pair: 5 records in the fake
  home's ``audit.log`` (``write_file`` in ``chg-*`` dirs; 6 with the
  mcp-shell test added, 5 ``write_file`` + 1 ``bash``), none with the
  victim file alone.

Both proofs drive the REAL component in a CHILD pytest with ``HOME`` at a
fresh directory and snapshot every file under it: the claim is about what a
run of the suite writes to disk, and only a real run in a real pytest
measures that. The child's HOME is throwaway, so the proof is safe even
when it is red. Each proof carries its control (folded in after the
failing assertion): the collection proof also asserts the probe's ANSWER
did not change -- a fix that made the caged tests skip everywhere would
trade a stray audit line for eleven disarmed confinement tests -- and the
pair proof also asserts the victim file ALONE leaves nothing, so only the
ORDER can be what the fix changed.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parent


def _snapshot(root: Path) -> dict:
    """Every file under ``root``, keyed by path, valued by (size, mtime).

    A write moves the size or the mtime, so this catches a writer at any
    path under the home -- not only the ones anyone predicted.
    """
    if not root.exists():
        return {}
    return {
        p.relative_to(root).as_posix(): (p.stat().st_size, p.stat().st_mtime_ns)
        for p in root.rglob("*") if p.is_file()
    }


def _child_home(tmp_path: Path) -> Path:
    """A home for the child, OUTSIDE the checkout.

    Inside it, the suite's own checkout guard counts the files a real
    ``$HOME/.cache`` and ``$HOME/.config`` create as paths that appeared in
    the repository, and fails a test that has nothing to do with the claim.
    """
    home = tmp_path / "real_home"
    home.mkdir(parents=True, exist_ok=True)
    return home


def _child_env(home: Path) -> dict:
    """The parent's environment with HOME at the fake home.

    ``DELFIN_SCRATCH_STATE`` is dropped on purpose: the product's own
    scratch redirect would move the writes for a reason unrelated to the
    suite's fix, and then a green run would not say the suite is what kept
    the home clean.
    """
    env = dict(os.environ)
    env.pop("DELFIN_SCRATCH_STATE", None)
    env["HOME"] = str(home)
    env["PYTHONPATH"] = os.pathsep.join(
        [str(REPO)] + [p for p in env.get("PYTHONPATH", "").split(os.pathsep) if p])
    return env


def _run(env: dict, args: list, timeout: int) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "pytest", "-p", "no:cacheprovider",
         "-o", "addopts=", *args],
        cwd=str(REPO), env=env, capture_output=True, text=True,
        timeout=timeout)


# ---------------------------------------------------------------------------
# Cause 1: the collection-time probes
# ---------------------------------------------------------------------------

#: A module that asks for a working sandbox at IMPORT time (the decorator
#: and the skipif both run while it is imported, so collecting it is enough
#: to drive a probe), and one further such module -- collection alone is the
#: window in which the write happened.
_COLLECTS_A_PROBE = (
    "tests/test_agent_sandbox.py",
    "tests/test_a_run_can_hide_paths_from_its_cage.py",
)


def test_collecting_the_suite_writes_nothing_into_the_users_home(tmp_path):
    """The whole claim, on the real thing: ``--collect-only``, real conftest.

    A collection that leaves a file in ``$HOME`` has written the operator's
    state from a run that only listed tests. The snapshot is compared file
    by file, so a writer that skips the paths anyone predicted (a lock, a
    trust-store key, a rotated log) is still caught: the assertion lists
    what is THERE.
    """
    home = _child_home(tmp_path)
    before = _snapshot(home)
    run = _run(_child_env(home),
               ["--collect-only", "-q", *_COLLECTS_A_PROBE], timeout=600)
    out = run.stdout + run.stderr
    assert run.returncode == 0, out[-2000:]
    # The probe must actually have been asked, or a silent import failure
    # would make the write impossible for the wrong reason.
    assert "test(s) collected" in out or "tests collected" in out, out[-800:]
    after = _snapshot(home)
    appeared = {k: v for k, v in after.items() if k not in before}
    changed = {k: (before[k], v) for k, v in after.items()
               if k in before and before[k] != v}
    assert not appeared and not changed, (
        "collecting the suite wrote into the user's home: "
        f"appeared={sorted(appeared)} changed={sorted(changed)}\n"
        f"{out[-2000:]}")

    # Control (passes on the base and after the fix): the redirect must
    # move the RECORD, not the ANSWER. If wrapping the probe changed what
    # ``sandbox_is_functional`` says, the caged tests would start skipping
    # on a host where they run today. Driven in a child so the comparison
    # is not made inside the suite's own redirect.
    probe = tmp_path / "probe.py"
    probe.write_text(
        "import json, sys\n"
        "sys.path.insert(0, %r)\n"
        "import conftest\n"
        "print(json.dumps({\n"
        "    'functional': bool(conftest.sandbox_is_functional()),\n"
        "    'reason': conftest.sandbox_refusal_reason(),\n"
        "}))\n" % str(TESTS), encoding="utf-8")
    prun = subprocess.run(
        [sys.executable, "-c", probe.read_text(encoding="utf-8")],
        cwd=str(REPO), env=_child_env(_child_home(tmp_path / "probe_home")),
        capture_output=True, text=True, timeout=300)
    assert prun.returncode == 0, prun.stderr[-2000:]
    answer = json.loads(prun.stdout)
    assert isinstance(answer["functional"], bool)
    if answer["functional"]:
        assert "could not run" not in answer["reason"], answer
    else:
        assert answer["reason"], (
            "sandbox_is_functional said no without a reason; the skip line "
            f"would say nothing: {answer}")


# ---------------------------------------------------------------------------
# Cause 2: the order-dependent leak, as the measured pair
# ---------------------------------------------------------------------------

#: The test whose helper reimports delfin -- the CAUSE.
_REIMPORTS_DELFIN = (
    "tests/test_welle5l_t3b_daqiwaz_pyridine_coverage.py"
    "::test_phantom_13_exempt_default_on_preserves_md")

#: The tests that write through the product's tools -- the VICTIM. Alone
#: they leave nothing; after the reimport they left records.
_WRITES_THROUGH_THE_PRODUCT = (
    "tests/test_what_you_changed_is_not_what_someone_changed.py")


def _audit_records(home: Path) -> list:
    audit = home / ".delfin" / "audit.log"
    if not audit.exists():
        return []
    return [ln for ln in audit.read_text(encoding="utf-8").splitlines()
            if ln.strip()]


def test_a_reimported_delfin_does_not_send_a_later_test_to_the_real_home(
        tmp_path):
    """The bisected pair, in the leaking order.

    ``_run_pipeline`` deletes every ``delfin*`` module from ``sys.modules``
    and imports again; the suite's redirect kept patching the discarded
    module objects, and the product wrote into the real home. Measured on
    this base, this order leaves records in the fake home's audit log
    (5 ``write_file`` naming ``chg-*`` workspaces for this pair; one more
    ``bash`` when the mcp-shell test is run after it); the same victim
    file alone leaves none -- the control below.

    The count is the assertion, not the presence of a mechanism: what a
    reviewer needs is whether the operator's log grew.
    """
    home = _child_home(tmp_path)
    env = _child_env(home)
    before_delfin = _snapshot(home / ".delfin")
    run = _run(env, ["-q", _REIMPORTS_DELFIN, _WRITES_THROUGH_THE_PRODUCT],
               timeout=1800)
    out = run.stdout + run.stderr
    assert run.returncode == 0, out[-3000:]
    # Every file under .delfin, not just the audit log: measured on this
    # base this order also left .delfin/undo/<session>/journal.jsonl and
    # .delfin/agent_sessions/*.steps.jsonl behind -- those reach the home
    # through the SINK table while the audit records reach it through the
    # per-call resolvers, and a fix that closed only one of the two tables
    # would pass an audit-only assertion.
    after_delfin = _snapshot(home / ".delfin")
    records = _audit_records(home)
    assert not records, (
        f"{len(records)} record(s) reached the real audit log from a test "
        "pair that writes only through the suite's redirect; the sink "
        "table it patches was resolved before the reimport:\n"
        + "\n".join(records[:5]))
    appeared = sorted(set(after_delfin) - set(before_delfin))
    changed = sorted(k for k in after_delfin
                     if k in before_delfin
                     and before_delfin[k] != after_delfin[k])
    assert not appeared and not changed, (
        "the pair wrote user state into the home: "
        f"appeared={appeared} changed={changed}")

    # Control: the victim ALONE leaves nothing, so it is the ORDER that
    # leaked, not the victim file's own writes.
    alone_home = _child_home(tmp_path / "alone")
    alone = _run(_child_env(alone_home),
                 ["-q", _WRITES_THROUGH_THE_PRODUCT], timeout=900)
    aout = alone.stdout + alone.stderr
    assert alone.returncode == 0, aout[-3000:]
    alone_records = _audit_records(alone_home)
    assert not alone_records, (
        "the victim file writes into the real home ON ITS OWN, so the pair "
        "above measures something other than the order:\n"
        + "\n".join(alone_records[:5]))


# ---------------------------------------------------------------------------
# The probe's own contract, without needing a real cage
# ---------------------------------------------------------------------------

def test_a_probe_that_could_not_run_is_not_read_as_a_working_sandbox(monkeypatch):
    """The None/refusal split the shared probe helper introduced.

    ``_a_caged_command_can_run`` used to collapse "the probe itself failed"
    and "the cage refused" into one False, which was fine while only one
    caller existed. Now two callers share the driven command, and
    ``sandbox_refusal_reason`` must be able to tell them apart: a probe
    that could not run must NOT produce the empty reason a skip line would
    carry, and must not flip the functional answer either.

    Driven on this base the helper does not exist, so this fails there by
    name; on the branch it drives the real functions with the probe output
    stubbed -- the claim is the callers' mapping, not the host's cage.
    """
    import conftest
    from delfin.agent import shell_sandbox

    # The refusal-reason path asks bwrap first; the claim here is the
    # callers' mapping of the probe's answer, not this host's cage.
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: True)

    monkeypatch.setattr(conftest, "_drive_a_probe_command", lambda: None)
    assert conftest._a_caged_command_can_run() is False
    assert "could not run" in conftest.sandbox_refusal_reason()

    monkeypatch.setattr(
        conftest, "_drive_a_probe_command",
        lambda: "refused: sandbox could not be applied (bwrap: EBUSY)")
    assert conftest._a_caged_command_can_run() is False
    reason = conftest.sandbox_refusal_reason()
    assert "could not run" not in reason and "EBUSY" in reason, reason

    monkeypatch.setattr(conftest, "_drive_a_probe_command", lambda: "")
    assert conftest._a_caged_command_can_run() is True


def test_the_probe_runs_inside_a_throwaway_user_state():
    """Where the probe's audit record lands, checked without a cage.

    ``_probe_user_state`` must point the product's own audit sink at a
    temporary home for the duration and put it back after -- reusing
    ``RedirectedUserState``, so it covers exactly the sink table the suite
    and the benchmark read, and a failure inside the probe still restores.
    Driven through the real helper and the real sink module; only the
    command execution is left out, because the claim is where the record
    WOULD land, not whether this host has a cage.
    """
    import conftest
    from delfin.agent import audit_log

    before = audit_log._default_log_path()
    with conftest._probe_user_state():
        during = audit_log._default_log_path()
        assert "dx-probe-home-" in str(during), (
            f"the probe's audit sink did not move into a throwaway home: "
            f"{during} (was {before})")
        # A failure inside the probe must still restore the sink.
        try:
            with conftest._probe_user_state():
                raise RuntimeError("probe failed mid-run")
        except RuntimeError:
            pass
        assert audit_log._default_log_path() == during
    assert audit_log._default_log_path() == before
