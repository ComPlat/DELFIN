"""A builder meets the land check's proof before its own final (R1).

The jam it removes (measured 2026-12-18): 40 of 41 held land results failed
on the land check's mutation proof ("N of M mutants survived") and/or
"red_on_base: missing". Those checks ran only at land time, after the arms
and the integrator -- the members who WROTE the tests -- had gone final; the
lander got a rework note it could not act on and made 0 commits on it.

So the gate sits where the test is written. ``stages._mark_final`` (the one
writer of a final mark) asks :func:`gate` for every arm and integrator:

1. a builder whose HEAD adds no test function has nothing to prove here:
   final, unchanged (what it lacks is still the lander's to judge);
2. otherwise the proof (``proof_steps.measure``: the land check's own steps
   (3) and (4a) on the builder's HEAD merged with the base) runs DETACHED,
   as the lander's duty does -- the tick only polls it;
3. a result with findings the builder can fix (an added test green on the
   base, a mutant of its changed lines no added test kills) resumes the
   member with those lines and writes NO final;
4. after :data:`ROUNDS` such resumes -- the lander's own cap,
   ``landcheck.MAX_RESUMES`` -- or when the member writes
   ``scratch/BLOCKED.md``, it is HELD FOR A PERSON, never final: the marker
   ``<tid>.proof_held`` (a ``wave.HOLD_MARKERS`` name, lifted by a person's
   resume) and the event ``builder_proof_held``/``builder_proof_blocked`` (a
   ``stall_reader`` hold, so the tick names it). Nothing loops, and nothing
   waiting on the run starts meanwhile (``person_holds``).

A proof that could not be MADE (no cage, a base that did not resolve, a run
out of budget) is not the builder's to fix: it is said in the final mark and
the lander's duty measures it again.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

from . import landcheck, wave
from .inspect import role_of
from .person_holds import PROOF_HELD
from .proof_steps import RECORD_SUFFIX

#: Resumes on a failing proof before the final is written held. The lander's
#: cap, taken from the same constant so the two cannot drift apart.
ROUNDS = landcheck.MAX_RESUMES

NOTE = """
Before your final, the stage ran the land check's proof on your branch
(merged with the base): your added tests on the base, and one mutation at a
time of the decisive lines you changed. It does not pass yet, and nobody after
you can fix it -- the lander only bundles:

{findings}

A test you add must FAIL on the base (it measured nothing otherwise), or every
mutant of the lines you changed must make one of your tests fail. Strengthen
or rewrite the tests named above (assert the exact value or branch the mutant
flips), commit, and end your turn. A reason line in your own report does not
clear this proof. If it truly cannot be met, write the reason into
{blocked} and end your turn: a person then decides. Proof round {n} of {cap}.
"""

#: The member's way out of a proof it cannot meet: never a pass, a held final
#: with its own sentence for a person (a builder cannot excuse itself).
BLOCKED_REL = "scratch/BLOCKED.md"


def is_builder(tid: str) -> bool:
    """An arm or an integrator: the members whose branches carry new tests."""
    return role_of(tid) in ("arm", "integrator")


def detached(argv: list[str], log: Path) -> int:
    """Start ``argv`` as a detached, tracked process logging to ``log``; its pid.

    The one spawner of the stage's duties (the lander's land check and a
    builder's proof): the harness's PYTHONPATH, the operator's root as cwd, a
    session of its own, so the tick that started it is never blocked by it.
    """
    env = dict(os.environ)
    harness = str(wave.settings().get("harness") or "")
    if harness:
        env["PYTHONPATH"] = str(Path(harness).expanduser())
    with open(log, "ab") as fh:
        proc = subprocess.Popen(argv, cwd=str(wave.root()), env=env,
                                stdin=subprocess.DEVNULL, stdout=fh,
                                stderr=subprocess.STDOUT, start_new_session=True)
    return proc.pid


def in_flight_pid(path: Path) -> bool:
    """Whether the process that wrote ``path`` is still alive."""
    try:
        return wave.alive(int(path.read_text().strip()))
    except (OSError, ValueError):
        return False


#: Every duty the stage runs detached, in every run of the swarm: the lander's
#: land check and a builder's proof share ONE cap (``land_check_max_parallel``).
DUTY_MARKERS = ("landtest_running", "proof_running")


def duties_in_flight(run: str) -> int:
    """Land checks and builder proofs running now, in every run of this swarm."""
    root = wave.run_dir(run).parent
    return sum(1 for kind in DUTY_MARKERS for f in root.glob(f"*/*.{kind}")
               if in_flight_pid(f))


def duty_cap() -> int:
    """``agent.swarm.land_check_max_parallel`` (8), at least 1."""
    from . import land
    try:
        return max(1, int(land._swarm_settings().get("land_check_max_parallel") or 8))
    except (TypeError, ValueError):
        return 8


def start(run: str, tid: str, wt: Path, base: str) -> dict:
    """Start the builder's proof detached; the next tick polls its record."""
    d = wave.run_dir(run)
    pid = detached([sys.executable, "-P", "-W", "ignore", "-m",
                    "delfin.agent.swarm.proof_steps", "--run", run, "--tid", tid,
                    "--worktree", str(wt), "--base", base], d / f"{tid}.proof.log")
    (d / f"{tid}.proof_running").write_text(str(pid))
    wave.record(run, "builder_proof_started", tid, pid=pid, base=base)
    return {"id": tid, "did": "builder proof started",
            "why": f"detached pid {pid}, base {base}; no final until it is read"}


def _base(run: str, tid: str) -> str:
    try:
        task = wave.load_state(run)["agents"][tid]["task"]
    except (KeyError, TypeError, wave.WaveError):
        task = {}
    return landcheck.check_base(str((task or {}).get("base") or "origin/main"))


def _count(path: Path) -> int:
    try:
        return int(path.read_text().strip() or 0)
    except (OSError, ValueError):
        return 0


def gate(run: str, tid: str, wt: Path | None, text: str, *,
         starter=None) -> tuple[dict | None, str]:
    """``(row, text)``: a row means NOT final this tick; otherwise the final's
    text, with the proof's verdict appended when it has one to say."""
    if not is_builder(tid) or wt is None:
        return None, text
    d = wave.run_dir(run)
    held = d / f"{tid}.{PROOF_HELD}"
    if held.exists():               # a person's to lift (a resume clears it)
        return {"id": tid, "did": "held for a person",
                "why": held.read_text(errors="replace").strip()[:300]}, text
    running = d / f"{tid}.proof_running"
    if running.exists():
        if in_flight_pid(running):
            return {"id": tid, "did": "builder proof running",
                    "why": "the tick only polls; no final until it is read"}, text
        running.unlink(missing_ok=True)
    head = landcheck._head(wt)
    got = landcheck.read_record(run, tid + RECORD_SUFFIX)
    if not head:
        return None, text
    if got is None or str(got.get("head") or "") != head:
        try:
            base = _base(run, tid)
            if not landcheck.added_tests(Path(wt), base):
                return None, text                       # nothing to prove here
        except (ValueError, RuntimeError, OSError):
            return None, text
        if duties_in_flight(run) >= duty_cap():
            return {"id": tid, "did": "builder proof waiting for a slot",
                    "why": f"{duty_cap()} land duties already run in the swarm"}, text
        starts = d / f"{tid}.proof_starts"
        seen = starts.read_text().split() if starts.exists() else []
        if seen.count(head) >= ROUNDS:
            return None, text + (f"proof not measured: {seen.count(head)} runs on "
                                 f"{head[:12]} left no record (see {tid}.proof.log)\n")
        starts.write_text(" ".join(seen[-20:] + [head]) + "\n")
        row = (starter or start)(run, tid, wt, base)
        got = landcheck.read_record(run, tid + RECORD_SUFFIX)
        if got is None or str(got.get("head") or "") != head:
            return row, text
    return _serve(run, tid, wt, got, text)


def _serve(run: str, tid: str, wt: Path, got: dict,
           text: str) -> tuple[dict | None, str]:
    """Resume the builder with the fixable lines, or let the final through."""
    d = wave.run_dir(run)
    fixable = [str(f) for f in got.get("fixable") or []]
    if not fixable:
        gaps = [str(f) for f in got.get("unmeasured") or []]
        return None, text + (f"proof not measured: {gaps[0][:300]}\n" if gaps else "")
    rounds = d / f"{tid}.proof_rounds"
    n = _count(rounds)
    if wave._member_file(wt, BLOCKED_REL):
        from . import member_files
        said = " ".join(member_files.read_text(wt, BLOCKED_REL, limit=4096).split())
        return _hold(run, tid, "builder_proof_blocked", fixable,
                     f"BLOCKED by the member ({said[:300] or 'no reason'})"), text
    if n >= ROUNDS:
        return _hold(run, tid, "builder_proof_held", fixable,
                     f"{len(fixable)} proof finding(s) after {n} round(s)"), text
    note = NOTE.format(findings="\n".join(f"- {f}" for f in fixable[:20]),
                       n=n + 1, cap=ROUNDS, blocked=BLOCKED_REL)
    try:
        res = wave.resume(run, tid, note, wait_max_s=_wait_s())
    except wave.WaitTimeout:
        return {"id": tid, "did": "builder proof resume wait",
                "why": "no room for the resume; served next pass"}, text
    if isinstance(res, dict) and not res.get("resumed"):
        return {"id": tid, "did": "builder proof resume queued",
                "why": str(res.get("why") or "")}, text
    rounds.write_text(f"{n + 1}\n")
    wave.record(run, "builder_proof_resume", tid, round=n + 1, findings=len(fixable))
    return {"id": tid, "did": "builder proof findings",
            "why": f"{len(fixable)} finding(s); resumed, round {n + 1} of {ROUNDS}"}, text


def _hold(run: str, tid: str, kind: str, fixable: list[str], why: str) -> dict:
    """Hold the builder for a person: no final, the marker, one event.

    ``<tid>.proof_held`` is one of ``wave.HOLD_MARKERS`` (a person's resume
    lifts it) and the event one of ``stall_reader._STAGE_HOLD_EVENTS`` (the
    tick names the member as held for a person); while it stands nothing that
    waits on this run starts (``person_holds.proof_held_in``). The rounds start
    again after a person lifted it.
    """
    d = wave.run_dir(run)
    (d / f"{tid}.{PROOF_HELD}").write_text(why + "\n" + "\n".join(fixable) + "\n")
    (d / f"{tid}.proof_rounds").unlink(missing_ok=True)
    wave.record(run, kind, tid, findings=len(fixable), why=why[:300])
    return {"id": tid, "did": "held for a person", "why": f"{why}: {fixable[0][:200]}"}


def _wait_s() -> float:
    from . import stages  # lazy: stages imports this module
    return stages._stage_wait_s()
