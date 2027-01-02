"""MCP server for running and watching waves of DELFIN agents.

An orchestrator -- a person's own coding agent, another DELFIN session, an
IDE -- starts a wave, waits for what happens in it, reads what the members
produced, steers them and stops them, all through these tools instead of
scripts of its own around DELFIN's internals:

  wave_compose                                        the wave's task list from packages
  wave_runs, wave_status, wave_review, wave_log      read
  wave_watch                                          wait for the next events
  wave_start, wave_add_tasks, wave_resume, wave_stop  act
  wave_priority                                      set a run's priority (order only)
  wave_tick                                           one pass now
  wave_emergency_stop, wave_clear_stop                the brake
  wave_friction                                       what the members ran into
  wave_capacity                                       per model: live, calls, stalls, refused share, give-ups
  wave_land                                           checked, reviewed, opened as a PR
  wave_guard_install, wave_guard_remove               the tick as a service or schedule

``delfin-agent swarm wave mcp`` serves them on stdio. The handlers are
plain functions returning JSON text, testable without the ``mcp``
package; ``run_server`` only wires them up, as ``delfin/tools/mcp_server.py``
does.
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Any

from . import (
    code_identity,
    friction,
    guard,
    landing_state,
    member_objects,
    resume_refusal,
    run_gate,
    run_orphans,
    wave,
)


def _dumps(obj: Any) -> str:
    return json.dumps(obj, indent=1, default=str)


#: The harness code this server imported, fingerprinted once at its start
#: (``code_identity``): the server lives for days and never re-imports.
#: Unreadable at the start: "" -- no later read equals it, so it never acts.
#: Any failure, not only OSError: this import must not fail, or the server
#: and its emergency stop never start.
try:
    STARTED_ON = code_identity.fingerprint()
except Exception:
    STARTED_ON = ""


def _stale() -> bool:
    """Whether the swarm code on disk is no longer the code this process
    runs. Anything that prevents the answer counts as stale."""
    try:
        return code_identity.changed_since(STARTED_ON)
    except Exception:
        return True


def _answer(fn, *a, **kw) -> str:
    """``fn``'s result as JSON; a dict answer carries ``stale_code: true``
    when the code on disk changed since this server started."""
    try:
        got = fn(*a, **kw)
    except (wave.WaveError, ValueError) as exc:
        got = {"error": str(exc)}
    except subprocess.CalledProcessError as exc:
        got = {"error": f"git: {(exc.stderr or exc.stdout or '').strip()[:400]}"}
    if isinstance(got, dict) and _stale():
        got = dict(got, stale_code=True)
    return _dumps(got)


def _act(verb: str, fn, *a, **kw) -> str:
    """An acting verb: refused while this server runs code the disk no
    longer holds (measured 2027-01-01: servers started 2026-12-21 recorded
    branch names the cages of 2026-12-30 no longer grant). Refused rather
    than re-executed: a stdio server cannot start over under a client that
    already opened the session. ``wave_emergency_stop`` never comes here."""
    if _stale():
        return _dumps({"error": (
            f"{verb} refused: the swarm harness code on disk changed since this "
            "MCP server started, and this process still runs the old code. "
            "Restart (reconnect) the delfin-swarm MCP server, then ask again. "
            "Reading verbs still answer; wave_emergency_stop always works."),
            "stale_code": True})
    return _answer(fn, *a, **kw)


# -- handlers -------------------------------------------------------------------------

def h_runs() -> str:
    def runs():
        out = []
        for run in wave.runs():
            report = wave.status(run)
            members = report["members"]
            states = {}
            for m in members:
                states[m["state"]] = states.get(m["state"], 0) + 1
            land = landing_state.landing_state(run, report=report)
            out.append({"run": run, "priority": wave.priority(run),
                        "members": len(members), "states": states,
                        "final": sum("final" in m["marks"] for m in members),
                        # The orphan rule's verdict for this run (run_orphans
                        # is the one place that rule lives): a jam reader sees
                        # here which runs the tick will start when a slot
                        # frees, and which it will never touch.
                        "flow": run_orphans.classify(run)["verdict"],
                        "landing": {k: land[k] for k in (
                            "refused", "classes", "oldest_refusal_age_min")}})
        return {"root": str(wave.root()), "runs": out,
                "stopped": guard._flag().read_text().strip() if guard._flag().exists() else ""}
    return _answer(runs)


def h_status(run: str) -> str:
    """``wave.status`` plus the resumes the rules refused (``resume_refusals``)
    and each member's landing outcome (``landing``).

    Both are added HERE and not inside ``wave.status`` because
    ``swarm/wave.py`` is a containment path; ``wave status`` is the verb people
    read, and it is this handler that carries them. ``resume_refusals`` is
    always present (an empty list when nothing was refused), so a reader can
    tell "no refusal" from "this build does not report them". The landing
    reader is a post-process on the stage's own files, not a second status:
    the rows keep every key they had, and each gains ``landing`` -- so no
    existing reader of a member's ``state`` changes meaning when a wave is
    refused.
    """
    def status():
        run_gate.require_started(run)    # an unknown run is not an empty one
        report = wave.status(run)
        land = landing_state.landing_state(run, report=report)
        by_id = {r["id"]: r for r in land["members"]}
        for m in report["members"]:
            r = by_id.get(str(m.get("id"))) or {}
            m["landing"] = {k: v for k, v in r.items()
                            if k in ("state", "classes", "n_findings", "head",
                                     "result_file", "age_min", "decision",
                                     "alive")}
        report["landing"] = {k: land[k] for k in ("refused", "classes",
                                                  "oldest_refusal_age_min")}
        return dict(report, resume_refusals=resume_refusal.rows(run))
    return _answer(status)


def h_start(run: str, tasks: list, repo: str, stages_on: bool = True,
            parallel: int = 0, priority: int = 0, test_python: str = "") -> str:
    def start():
        if guard._flag().exists():
            raise wave.WaveError("the swarm is stopped (EMERGENCY_STOPPED): clear the stop first")
        res = wave.start(run, tasks, repo, parallel=parallel or None, wait=False)
        with wave._state_lock(run):
            st = wave.load_state(run)
            st["stages"] = bool(stages_on)
            st["driven"] = True
            # The interpreter THIS run's tests run on, chosen once here and read
            # by every land path (``gate_python``). Emptied of the key when the
            # caller names none, so a run without the field keeps the gate's own.
            st.pop("test_python", None)
            if test_python:
                st["test_python"] = str(test_python)
            try:
                st["priority"] = int(priority)
            except (TypeError, ValueError):
                raise wave.WaveError(f"a run priority is an integer (got {priority!r})")
            wave._save_state(run, st)
        return res
    return _act("wave_start", start)


def h_priority(run: str, n: int) -> str:
    def priority():
        run_gate.require_started(run)
        return wave.set_priority(run, n)
    return _act("wave_priority", priority)


def h_compose(run: str, packages: list, arms: list, integrator: dict, lander: dict,
              reviewer: dict | list, fixer: dict, base: str = "origin/main",
              stages: list | None = None, arm_refs: dict | None = None,
              priority: int = 0) -> str:
    """The whole task list of a wave from its packages; starts nothing.
    ``priority`` (default 0) is the run's intended priority, carried for the
    start that follows compose."""
    def composed():
        from . import compose
        kw = {"base": base, "arm_refs": arm_refs}
        if stages:
            kw["stages"] = tuple(stages)
        tasks = compose.compose(run, packages, arms=arms, integrator=integrator,
                                lander=lander, reviewer=reviewer, fixer=fixer, **kw)
        return {"run": run, "priority": priority, "tasks": tasks,
                "summary": [{"id": t["id"], "model": t.get("model"),
                             "after": t.get("after", [])} for t in tasks]}
    return _answer(composed)


def h_add_tasks(run: str, tasks: list) -> str:
    def add():
        run_gate.require_started(run)
        run_gate.refuse_add_to_closed(run)
        return wave.add_tasks(run, tasks)
    return _act("wave_add_tasks", add)


def h_watch(runs: list, timeout_s: float = 600, cursors: dict | None = None) -> str:
    def watch():
        for run in runs or ():           # an empty list means every run
            run_gate.require_started(run)
        return wave.watch(list(runs or wave.runs()),
                          timeout_s=min(float(timeout_s), 3600),
                          cursors=cursors or {})
    return _answer(watch)


def h_resume(run: str, member: str, note: str = "", fresh: bool = False,
             after_stop: bool = False, ignore_caps: bool = False) -> str:
    """Continue an ended member. ``after_stop`` is the person lifting their
    own stop: without it a stopped member is not restarted. A resume with
    no room under the caps is queued (run priority, then age) and the tick
    launches it; ``ignore_caps`` -- the verb's ``--ignore-caps`` -- is the
    person's explicit override, and no automatic path passes it.

    A REFUSAL is recorded as its own event before the answer is printed
    (``resume_refusal``): ``wave.resume`` answers a refusal with a sentence and
    no event, so a person reading ``wave status`` could not tell a resume the
    rules refused from one that launched (package rrd). The refusal's own
    sentence is kept -- it is the answer's word, and this adds the record, not
    a second reason.
    """
    def resume():
        run_gate.require_started(run)
        answer = wave.resume(run, member, note, fresh=fresh, wait_for_room=False,
                             after_stop=after_stop, ignore_caps=ignore_caps)
        if resume_refusal.is_refusal(answer):
            answer = dict(answer, refusal=resume_refusal.note_refusal(run, member, answer))
        return answer
    return _act("wave_resume", resume)


def h_stop(run: str, member: str = "") -> str:
    def stop():
        run_gate.require_started(run)
        return wave.stop(run, member)
    return _act("wave_stop", stop)


def h_tick() -> str:
    return _act("wave_tick", guard.tick)


def h_emergency_stop(why: str) -> str:
    """The brake works on stale code too: stopping with the old code beats
    not stopping, so this verb never passes ``_act``."""
    return _answer(guard.emergency_stop, why or "stopped by the orchestrator")


def _persons(verb: str, fn):
    """*fn* run only where a person runs it: lifting an emergency stop and
    a model's hold are a person's decisions (the CLI help says so), so the
    verb refuses inside an agent session, by the one rule every person-only
    verb asks (``approval_guard.inside_agent_session``: the marker, or the
    marker in this process's or an ancestor's start environment)."""
    def run(*args):
        from ..approval_guard import inside_agent_session
        if inside_agent_session():
            raise wave.WaveError(f"{verb} is a person's decision and is not "
                                 "run from inside an agent session: ask the "
                                 "user to run it")
        return fn(*args)
    return run


def h_clear_stop() -> str:
    return _act("wave_clear_stop", _persons("clear-stop", guard.clear_stop))


def h_release_hold(model: str, reason: str) -> str:
    return _act("wave_release_hold", _persons("release-hold", guard.release_hold),
                model, reason)


def h_review(run: str, member: str) -> str:
    """What a member produced: its write-up, its commits and diff size
    against its base, how its last session ended, its real runs."""
    def review():
        run_gate.require_started(run)
        st = wave.load_state(run)
        a = st["agents"].get(member)
        if a is None:
            raise wave.WaveError(f"{run}/{member} was never started")
        wt = Path(a["worktree"])
        base = str((a.get("task") or {}).get("base") or "origin/main")
        member_objects.import_run(run, st)     # its commits, every id rehashed
        held = member_objects.shared_store_held(st.get("repo"))
        if held:
            raise wave.WaveError(f"the shared git objects fail their check: {held}")

        def git(*args):
            from delfin.agent import safe_git
            return safe_git.out(wt, *args, timeout=60).strip()

        def text(rel: str, limit: int = 20000) -> str:
            # Through member_files: a linked PR.md handed a file of the
            # harness's to the client (reproduced 2026-11-29).
            from . import member_files
            try:
                return member_files.read_text(wt, rel, limit=4 << 20)[:limit]
            except OSError:
                return ""

        res = wave._last_result(Path(a["log"]))
        return {"run": run, "member": member, "branch": a["branch"], "base": base,
                "commits": git("log", "--oneline", f"{base}..HEAD").splitlines()[:50],
                "diffstat": git("diff", "--stat", f"{base}...HEAD").splitlines()[-40:],
                "uncommitted": git("status", "--porcelain").splitlines()[:40],
                "pr_md": text("scratch/PR.md"),
                "realrun_summary": text("scratch/realrun/summary.md", 8000),
                "last_session": {"stop_reason": res.get("stop_reason"),
                                 "error": (res.get("error") or "")[:400],
                                 "answer_tail": (res.get("text") or "")[-1500:]}}
    return _answer(review)


def h_log(run: str, member: str, tail: int = 80) -> str:
    """The member's recent steps: tool calls, notices, refusals and its
    text, newest last (redacted)."""
    def log():
        run_gate.require_started(run)
        a = wave.load_state(run)["agents"].get(member)
        if a is None:
            raise wave.WaveError(f"{run}/{member} was never started")
        out, text = [], []
        for line in Path(a["log"]).read_text(errors="replace").splitlines():
            if not line.startswith("{"):
                continue
            try:
                e = json.loads(line)
            except ValueError:
                continue
            t = e.get("type")
            if t == "text":
                text.append(e.get("text") or "")
                continue
            if text:
                out.append({"type": "text", "text": "".join(text)[-600:]})
                text = []
            if t == "tool_use":
                out.append({"type": "tool", "name": e.get("name"),
                            "input": json.dumps(e.get("input"))[:300]})
            elif t in ("notice", "permission_denied", "stall", "result"):
                out.append({"type": t, **{k: (str(v)[:300] if isinstance(v, str) else v)
                                          for k, v in e.items()
                                          if k in ("text", "tool", "reason_code", "class",
                                                   "stop_reason", "error")}})
        if text:
            out.append({"type": "text", "text": "".join(text)[-600:]})
        rows = out[-max(1, min(int(tail), 400)):]
        for r in rows:
            for k in ("text", "input", "error"):
                if isinstance(r.get(k), str):
                    r[k] = friction._redact(r[k])
        return {"run": run, "member": member, "steps": rows}
    return _answer(log)


def h_friction(runs: list | None = None, top: int = 30) -> str:
    def report():
        for run in runs or ():           # an empty list means every run
            run_gate.require_started(run)
        return friction.report(list(runs) if runs else None, top=int(top))
    return _answer(report)


def h_capacity() -> str:
    """Per model: live, cap, calls, stalls, refused share, give-ups, why."""
    def view():
        from . import capacity
        got = capacity.view()
        # The rows a person reads are ``SHOWN``; the count beside them is the
        # population, so the report cannot look complete when it is not.
        rows = got.get("models") or []
        got["shown"] = rows[:capacity.SHOWN]
        got["hidden"] = max(0, len(rows) - capacity.SHOWN)
        return got
    return _answer(view)


def h_land(runs: list | None = None, member: str = "", push: bool = False) -> str:
    """Check, independently review and (with ``push``) open the PRs of the
    members that wrote scratch/PR.md. Without ``push`` nothing leaves this
    machine: the checks and the review run, and each record says what would
    happen."""
    def land_them():
        from . import land
        # Every named run passes the run rule first, as at the CLI door:
        # ``..`` or an absolute path would otherwise be read (and logged
        # into) outside the waves root, and an unknown name crashed.
        for run in runs or ():
            run_gate.require_started(run)
        lines: list[str] = []
        results = land.land(list(runs) if runs else None, dry_run=not push,
                            only={member} if member else None, log=lines.append)
        return {"results": results, "log": lines}
    return _act("wave_land", land_them)


def h_land_test(run: str, member: str, base: str = "origin/main") -> str:
    """The land stage's test duty for one member: the tests that consume the
    change, once on the branch and once on the base, compared test by test;
    the phase's wall-clock seconds recorded into the run's event log."""
    def duty():
        from . import land, wave
        if wave.land_closed(run):
            raise wave.WaveError(f"{run} is closed (zz-land.closed): never measured again")
        st = wave.load_state(run)
        a = (st.get("agents") or {}).get(member)
        if not a:
            raise wave.WaveError(f"{run}/{member} has no member record")
        got = land.test_duty(Path(a["worktree"]), base, run=run, tid=member)
        return {"run": run, "member": member, **got}
    return _act("wave_land_test", duty)


def h_guard_install(every_minutes: int = 1, systemd: bool = False) -> str:
    if systemd:
        return _act("wave_guard_install", guard.install_unit, int(every_minutes) * 60)
    return _act("wave_guard_install", guard.install_entry, int(every_minutes))


def h_guard_remove() -> str:
    return _act("wave_guard_remove",
                lambda: {"removed": guard.remove_entry(), "unit_removed": guard.remove_unit()})


# -- the stdio server ----------------------------------------------------------------

def run_server(argv: list[str] | None = None) -> None:
    from delfin.mcp_compat import load_server_class

    mcp = load_server_class()(
        "delfin-swarm",
        instructions=(
            "Run and watch waves of DELFIN agents. A wave is a task list; each task is one "
            "caged agent session in its own git worktree and branch, started when what it "
            "waits for has ended. Start with wave_start, then call wave_watch in a loop: it "
            "returns when something happened (a member ended, went silent, crashed, became "
            "final). Read a member's work with wave_review and wave_log, steer it with "
            "wave_resume and a note, stop it with wave_stop. wave_emergency_stop stops "
            "everything; only a person should clear it. Members commit but cannot push: "
            "review and land their branches yourself."))

    @mcp.tool()
    def wave_runs() -> str:
        """Every run under the waves root: members by state, how many are final, and
        whether the swarm is stopped."""
        return h_runs()

    @mcp.tool()
    def wave_status(run: str) -> str:
        """One row per task of a run: state, commits, uncommitted files, PR.md written,
        how its last session ended, stage marks, minutes since its log grew."""
        return h_status(run)

    @mcp.tool()
    def wave_start(run: str, tasks: list, repo: str, stages: bool = True,
                   parallel: int = 0, priority: int = 0, test_python: str = "") -> str:
        """Start a wave: tasks = [{"id", "brief", "base"?, "provider"?, "model"?,
        "seconds"?, "turns"?, "after"?, "after_min"?, "after_wait_s"?, "collect"?,
        "attach"?, "hide"?, "no_realrun"?}], repo = the git repository. Starts what is
        ready now; the tick starts the rest as their dependencies end. With stages,
        every member that ends gets its real runs and a resume to read them. priority:
        an integer (default 0); the tick starts the highest-priority ready run first.
        test_python: the interpreter THIS run's tests run on (empty: the gate's own),
        read by every land path -- give it when the repository's tests need their own."""
        return h_start(run, tasks, repo, stages, parallel, priority, test_python)

    @mcp.tool()
    def wave_priority(run: str, n: int) -> str:
        """Set a run's priority to an integer (higher starts first when the tick
        picks a run to spend a free place on). A person's command: it reorders
        future starts, never touches the caps."""
        return h_priority(run, n)

    @mcp.tool()
    def wave_compose(run: str, packages: list, arms: list, integrator: dict, lander: dict,
                     reviewer: dict | list, fixer: dict, base: str = "origin/main",
                     stages: list | None = None, arm_refs: dict | None = None,
                     priority: int = 0) -> str:
        """The wave as it has been run, as a task list: packages [{id, title, body}];
        arms [{provider, model}, ...] of different families; integrator, lander,
        reviewer (another family than the lander; a list of two families lets a block
        rest on their agreement), fixer {provider, model}. Returns the
        tasks for wave_start; starts nothing. arm_refs {pkg: ["run/tid", ...]} reuses arms
        that already ran. priority (default 0) is the run's intended start priority.
        docs/ORCHESTRATING_WAVES.md says how."""
        return h_compose(run, packages, arms, integrator, lander, reviewer, fixer, base, stages,
                         arm_refs, priority)

    @mcp.tool()
    def wave_add_tasks(run: str, tasks: list) -> str:
        """Append tasks to a running wave (a later stage: reviewers after a lander, a
        fixer after them); they start when what they wait for has ended."""
        return h_add_tasks(run, tasks)

    @mcp.tool()
    def wave_watch(runs: list | None = None, timeout_s: float = 600,
                   cursors: dict | None = None) -> str:
        """Wait (at most timeout_s, up to 3600) until something happens in the runs
        (default: all); returns the events and the cursors to pass to the next call."""
        return h_watch(runs or [], timeout_s, cursors)

    @mcp.tool()
    def wave_review(run: str, member: str) -> str:
        """A member's write-up (scratch/PR.md), commits and diffstat against its base,
        uncommitted files, how its last session ended, and its real-run summary."""
        return h_review(run, member)

    @mcp.tool()
    def wave_log(run: str, member: str, tail: int = 80) -> str:
        """A member's recent steps (tool calls, notices, refusals, its text), redacted."""
        return h_log(run, member, tail)

    @mcp.tool()
    def wave_resume(run: str, member: str, note: str = "", fresh: bool = False) -> str:
        """Continue an ended member's session with a note (your review) ahead of its
        task; fresh starts a new session told to read the branch first.

        A member a person stopped is not resumed: the answer is
        ``why: "stopped by a person"``. Lifting a stop is that person's next
        decision, so it is not a parameter here -- they run
        ``delfin-agent swarm wave resume --after-stop``."""
        return h_resume(run, member, note, fresh)

    @mcp.tool()
    def wave_stop(run: str, member: str = "") -> str:
        """End the members of a run, or one member. Worktrees and commits stay."""
        return h_stop(run, member)

    @mcp.tool()
    def wave_tick() -> str:
        """Run one pass now: start what became ready, advance the stages, record events,
        check the host and the members' listeners."""
        return h_tick()

    @mcp.tool()
    def wave_emergency_stop(why: str) -> str:
        """Stop every member of every run and hold the swarm until a person clears it."""
        return h_emergency_stop(why)

    @mcp.tool()
    def wave_clear_stop() -> str:
        """Lift an emergency stop; members the host guard stopped are queued to resume. A person's decision: do not call it on your own."""
        return h_clear_stop()

    @mcp.tool()
    def wave_release_hold(model: str, reason: str) -> str:
        """Lift one model's hold after a person fixed its cause (a new key, verified). A person's decision: do not call it on your own."""
        return h_release_hold(model, reason)

    @mcp.tool()
    def wave_friction(runs: list | None = None, top: int = 30) -> str:
        """What the members ran into (refusals, retries, stalls, hints, crashes),
        grouped by reason and per model as rates per 100 tool calls."""
        return h_friction(runs, top)

    @mcp.tool()
    def wave_capacity() -> str:
        """Per model: how many members are live, the cap that binds it, the share
        of its calls the endpoint refused, members that gave up after their last
        retry, and why the cap is what it is."""
        return h_capacity()

    @mcp.tool()
    def wave_land(runs: list | None = None, member: str = "", push: bool = False) -> str:
        """Land members that wrote scratch/PR.md: branch checks, the tests they add,
        an independent review by a calibrated pair of another model family; with
        push=true the branch is pushed and its PR opened. Default: a dry run."""
        return h_land(runs, member, push)

    @mcp.tool()
    def wave_land_test(run: str, member: str, base: str = "origin/main") -> str:
        """The lander's test duty for one member: the tests that CONSUME the change,
        once on the branch and once on the base, compared test by test (a failure
        on both sides is pre-existing). Records the phase's wall-clock seconds in
        the run's event log. Runs no full suite: the full suite is CI's."""
        return h_land_test(run, member, base)

    @mcp.tool()
    def wave_guard_install(every_minutes: int = 1, systemd: bool = False) -> str:
        """Run the tick every N minutes (idempotent): with systemd=true as a user service
        that survives a reboot, otherwise as an entry of the scheduler daemon."""
        return h_guard_install(every_minutes, systemd)

    @mcp.tool()
    def wave_guard_remove() -> str:
        """Remove the tick: the scheduler entry and the user service."""
        return h_guard_remove()

    mcp.run()


def main(argv: list[str] | None = None) -> int:
    run_server(argv)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
