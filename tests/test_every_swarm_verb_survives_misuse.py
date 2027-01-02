"""Every ``swarm`` verb survives misuse (backlog 42).

The swarm suite covered the normal path. A verb that answers misuse with an
empty success is worse than one that crashes: the orchestrating script sees
exit 0 and carries on against a run that was never there. That is what this
file measures, for EVERY verb.

The verb list is walked out of the argparse tree, so a verb added without a row
in :data:`ROWS` fails :func:`test_every_verb_has_a_misuse_row` instead of going
unmeasured. A row says which misuse classes the verb is driven through and, for
a verb that cannot be driven through one, why -- driving a verb that serves
stdio, installs a scheduler entry or launches a session would measure this
machine instead of the product.

Classes:

  precondition   a run and member that do not exist
  bad-id         a run name that is a path, or carries ``..``, a space or a newline
  arguments      an extra positional, and an unknown flag
  twice          the same verb twice against the same run
  start-tasks    ``start`` with a missing or malformed tasks file
  bad-spec       ``compose`` with a missing or malformed spec
  bad-findings   ``review-record`` with a missing or malformed findings file
  bad-stdin      ``triage`` with stdin that is not JSON
  add-closed     ``add`` to a run a person closed (``zz-land.closed``)

Every case must end non-zero, with a one-line explanation on stderr naming the
problem, no traceback, and the run's state directory unchanged (see
``tests/_swarm_misuse.py:judge_misuse``). A refusal never rewrites a running
run's ``tasks.json``.

A verb whose handler cannot refuse without a change in a module this package
does not own -- ``swarm/wave.py`` belongs to wave w242 -- carries a strict
xfail naming its verb, its class and the reason: a finding this package
exposes but may not fix.
"""
from __future__ import annotations

import json

import pytest

from conftest import child_env
from tests._swarm_misuse import (
    BAD_IDS,
    Rig,
    ask_for,
    judge_misuse,
    name_dest,
    placeholders,
    takes_variadic,
    tree,
    verbs,
)

_ALL_VERBS = verbs()

_PRECOND = ("precondition", "bad-id", "arguments")
_NO_HANDLER = ("arguments",)

#: Every verb and the misuse classes it is driven through. A verb that is not
#: named here fails the ratchet; a verb whose value is a reason string instead
#: of a class tuple is not driven, and the reason says why.
ROWS: dict[str, tuple[str, ...] | str] = {
    # -- top-level swarm verbs ------------------------------------------------
    "init": "writes swarm.yaml into the working directory and takes no run "
            "name; its normal path is measured by tests/test_sw1_cli.py",
    "plan": ("precondition", "arguments"),
    "start": "creates worktrees and branches, and on a cluster login node "
             "submits a SLURM job; no misuse case here can drive it safely",
    "status": _NO_HANDLER,
    "jobs": _NO_HANDLER,
    "stop": "cancels scheduler jobs; refusing a job id that does not exist is "
            "measured by tests/test_swarm_start_job.py",
    "triage": ("arguments", "bad-stdin"),
    "inspect": _PRECOND,
    "behaviour": _PRECOND,
    "merge": ("bad-id", "arguments"),
    "verdict": ("precondition", "arguments", "twice"),
    "merge-run": ("precondition", "arguments"),
    # -- wave verbs ----------------------------------------------------------
    "wave start": ("arguments", "start-tasks", "twice"),
    "wave compose": ("arguments", "bad-spec"),
    "wave add": ("arguments", "add-closed", "twice"),
    "wave status": _PRECOND,
    "wave runs": _NO_HANDLER,
    "wave priority": ("precondition", "bad-id", "arguments", "twice"),
    "wave watch": "waits for the next event; with a run that does not exist it "
                  "waits out its timeout, so the case would measure the timeout "
                  "flag rather than a refusal",
    "wave review": _PRECOND,
    "wave resume": "launches a session in the member's worktree; a misuse case "
                   "must never start an agent",
    "wave stop": ("precondition", "bad-id", "arguments", "twice"),
    "wave tick": "starts whatever is ready and resumes members, so driving it "
                 "would launch sessions",
    "wave emergency-stop": ("arguments", "twice"),
    "wave clear-stop": ("arguments", "twice"),
    "wave friction": _NO_HANDLER,
    "wave capacity": _NO_HANDLER,
    "wave guard": "installs or removes a scheduler entry on this host; a misuse "
                  "case must not touch the machine's services",
    "wave land": ("precondition", "bad-id", "arguments"),
    "wave land-test": _PRECOND,
    "wave land-check": ("precondition", "arguments"),
    "wave rework": ("precondition", "arguments", "twice"),
    "wave review-record": ("arguments", "bad-findings", "twice"),
    "wave land-pcov": _PRECOND,
    "wave from-findings": ("arguments",),
    "wave mcp": "serves the verbs over stdio and never returns; driving it "
                "would block the suite",
    # -- verbs main's parser declares and this integration drives ------------
    "wave recall": ("arguments",),
    "wave release-hold": ("arguments",),
    # `wave approve` refuses without a terminal and otherwise STARTS the
    # approved wave, so only the argparse refusals are driven here.
    "wave approve": ("arguments",),
    # `swarm usage` reads the usage ledger and prints; no run name to misuse.
    "usage": ("arguments",),
    # `wave measure` and `wave gaming` (main, after this branch's base) take
    # a list of runs; a named run that was never started is refused.
    "wave measure": _PRECOND,
    "wave gaming": _PRECOND,
    "weakness scan": ("arguments",),
    "weakness list": ("arguments",),
    "weakness show": ("arguments",),
    "weakness propose": ("arguments",),
    "weakness refuse": ("arguments",),
    "weakness adopt": ("arguments",),
    "weakness fix": ("arguments",),
    "weakness report": ("arguments",),
    "weakness findings-per-pr": ("arguments",),
    # -- this package's own verbs (a-ops-wave-start) --------------------------
    # `wave force-approve` writes the force approval only with a terminal and
    # otherwise STARTS the forced wave, so only the argparse refusals are
    # driven here (the same reason `wave approve` carries one row).
    "wave force-approve": ("arguments",),
    # `queue start-next` starts the queue's head run through the start gate;
    # with a queue file the gate refuses, no session is launched (the gate
    # refusals are the package's own tests, tests/test_a_start_gate_refuses*).
    "queue start-next": ("arguments",),
}

#: Rows this package may expose but not fix: the refusal lives behind a layer
#: another wave owns. Key is ``<verb>|<class>``; the value is the reason.
_XFAIL = {
    # The three precondition rows below were strict xfails on the a1 base:
    # wave.load_state/stop/set_priority answered an empty or half-written
    # state for a run that did not exist, and the refusal sat behind wave.py.
    # The integrated branch now refuses at the CLI boundary (_run_or_refuse
    # in cli_swarm) BEFORE the verb reaches wave.py, so the cases pass and
    # the pins are lifted. Measured: XPASS(strict) on first integration.
    # `wave add|add-closed` was pinned here too, but a closed run is now
    # refused by swarm/run_gate.py, which the CLI and the MCP tool share,
    # so its pin was lifted rather than renewed: the test runs and passes.
    "wave stop|twice":
        "wave.stop marks EVERY agent it was named, whether or not it was "
        "already stopped, so a second `wave stop r m` answers stopped: [m] "
        "again and re-records the stop. Whether a repeat should say 'already "
        "stopped' is a rule inside swarm/wave.py, which this package does not "
        "own — measured on the integration: the case still fails, the pin "
        "stays",
}


def _norm(verb: list[str]) -> str:
    return " ".join(verb)


def _driven(klass: str) -> list[list[str]]:
    """The verbs whose row drives *klass*."""
    return [v for v in _ALL_VERBS
            if isinstance(ROWS.get(_norm(v)), tuple) and klass in ROWS[_norm(v)]]


def _case(verb: list[str], klass: str):
    """*verb* as a parametrize entry, carrying the strict xfail when it has one."""
    reason = _XFAIL.get(_norm(verb) + "|" + klass)
    if reason:
        return pytest.param(verb, marks=pytest.mark.xfail(strict=True, reason=reason),
                            id=_norm(verb))
    return pytest.param(verb, id=_norm(verb))


def _argv(verb: list[str], **override: str) -> list[str]:
    vals = placeholders(verb)
    vals.update(override)
    return list(verb) + [vals[d] for d in ask_for(verb)]


def _report(problems: list[str]) -> None:
    real = [p for p in problems if p]
    assert not real, "\n".join(real)


# -- the ratchet -------------------------------------------------------------

def test_every_verb_has_a_misuse_row():
    """A verb without a misuse row fails here rather than going unmeasured."""
    discovered = [_norm(v) for v in _ALL_VERBS]
    assert discovered, "the argparse tree yielded no verbs -- the walk is broken"
    missing = sorted(set(discovered) - set(ROWS))
    stale = sorted(set(ROWS) - set(discovered))
    _report([f"these verbs have no misuse row: {missing}" if missing else "",
             f"these rows name no verb the parser has: {stale}" if stale else ""])


def test_every_row_is_a_class_or_a_reason():
    """A row is either a tuple of known classes or a reason for not driving it."""
    known = {"precondition", "bad-id", "arguments", "twice", "start-tasks",
             "bad-spec", "bad-findings", "bad-stdin", "add-closed"}
    bad = []
    for verb, row in ROWS.items():
        if isinstance(row, str):
            if len(row.split()) < 5:
                bad.append(f"{verb}: the reason for not driving it is too short to judge")
            continue
        unknown = set(row) - known
        if unknown:
            bad.append(f"{verb}: unknown class {sorted(unknown)}")
        if not row:
            bad.append(f"{verb}: an empty class tuple measures nothing")
    _report(bad)


# -- precondition ------------------------------------------------------------

@pytest.mark.parametrize("verb", [_case(v, "precondition") for v in _driven("precondition")])
def test_a_run_that_does_not_exist_is_refused(verb, tmp_path):
    with Rig(child_env=child_env(tmp_path)) as rig:
        outcome = rig.run(_argv(verb, run="nosuchrun", member="nosuchmember", pr="424242"))
    _report(judge_misuse(outcome, what=f"swarm {_norm(verb)} (nonexistent run)"))


@pytest.mark.parametrize("verb", [_case(v, "bad-id") for v in _driven("bad-id")])
@pytest.mark.parametrize("bad", BAD_IDS, ids=lambda s: repr(s))
def test_an_id_that_is_a_path_or_carries_a_space_or_newline_is_refused(verb, bad, tmp_path):
    with Rig(child_env=child_env(tmp_path)) as rig:
        outcome = rig.run(_argv(verb, **{name_dest(verb): bad}))
    _report(judge_misuse(outcome,
                         what=f"swarm {_norm(verb)} (run name {bad!r})"))


# -- arguments ---------------------------------------------------------------

@pytest.mark.parametrize("verb", _driven("arguments"), ids=_norm)
def test_extra_and_unknown_arguments_are_refused(verb, tmp_path):
    problems = []
    with Rig(child_env=child_env(tmp_path)) as rig:
        if not takes_variadic(verb):
            problems += judge_misuse(
                rig.run(_argv(verb) + ["extra-argument"]),
                what=f"swarm {_norm(verb)} (extra positional)")
        problems += judge_misuse(
            rig.run(_argv(verb) + ["--not-a-flag"]),
            what=f"swarm {_norm(verb)} (unknown flag)")
    _report(problems)


# -- twice -------------------------------------------------------------------

#: The field in each acting verb's answer that reports the WORK it did, as
#: opposed to the request it is quoting back (``run``, ``why``, ``priority``).
#: An empty one means "nothing to do", which is the honest answer to a repeat.
_WORK_FIELD = {
    "start": "started",
    "add": "added",
    "stop": "stopped",
    "resume": "resumed",
    "emergency-stop": "stopped",
    "clear-stop": "resumed",
    "rework": "tasks",
    "review-record": "written",
    "verdict": "verdict",
    "priority": "priority",
}


@pytest.mark.parametrize("verb", [_case(v, "twice") for v in _driven("twice")])
def test_the_same_verb_twice_refuses_or_says_it_did_nothing(verb, tmp_path):
    """A verb run twice must not report work the second time that it did not do.

    Two honest answers are allowed and both are measured, because the verbs
    differ in what a repeat MEANS:

      refused        the request is now invalid (``wave add`` adding an id the
                     run already has: ``run r already has tasks new``), so the
                     second call ends non-zero with its reason on stderr
      did nothing    the request is well formed and already satisfied, so the
                     WORK field of the answer is empty (``started: []``) rather
                     than repeating what the first call reported

    What is forbidden is a second exit 0 whose work field claims the same work
    again. Fields that only quote the request back (``run``, ``why``) are not
    work and are not counted.
    """
    problems = []
    work = _WORK_FIELD.get(verb[1] if verb[0] == "wave" else verb[0], "")
    with Rig(child_env=child_env(tmp_path)) as rig:
        rig.started_run("r", "m")
        # The same request twice: a task list whose id the run already has.
        same = rig.tasks_file("same.json",
                              [{"id": "m", "brief": "work", "base": "main"}])
        argv = _argv(verb, run="r", member="m", tasks=str(same))
        first = rig.run(argv)
        second = rig.run(argv)
    if second.rc != 0:
        # A refusal owes the same answer every other refusal owes.
        problems += judge_misuse(second, what=f"swarm {_norm(verb)} (twice)")
    elif work:
        try:
            did = json.loads(second.stdout).get(work) if second.stdout.strip() else None
        except ValueError:
            did = None
        first_did = json.loads(first.stdout).get(work) if first.stdout.strip() else None
        if did not in (None, [], {}, "", 0, False) and did == first_did:
            problems.append(
                f"swarm {_norm(verb)} (twice): the second call reported "
                f"{work}={did!r} again -- the same work as the first call, which "
                f"the verb did not do twice")
    _report(problems)


# -- the tasks and spec files ------------------------------------------------

_TASK_CASES = (
    (None, "absent"),                        # no such file at all
    ("", "nil"),                             # zero bytes
    ("{not json", "truncated"),              # malformed JSON
    ("[]", "no-tasks"),                      # a valid but empty list
    ('{"a": 1}', "not-a-list"),              # an object, not a list
    ("[{}]", "task-with-no-fields"),         # a task with no id or brief
    ('[{"id": "../escape", "brief": "x"}]', "path-id"),
    ('[{"id": "a", "brief": "x", "base": 1}]', "wrong-type"),
)


@pytest.mark.parametrize("body,name", _TASK_CASES, ids=[c[1] for c in _TASK_CASES])
def test_start_refuses_a_missing_or_malformed_tasks_file(body, name, tmp_path):
    with Rig(child_env=child_env(tmp_path)) as rig:
        path = (rig.text_file(f"{name}.json", body)
                if body is not None else rig.home / "absent.json")
        outcome = rig.run(["wave", "start", "run", str(path), "--repo", str(rig.repo)])
    _report(judge_misuse(outcome, what=f"swarm wave start ({name} tasks file)"))


_SPEC_CASES = ((None, "absent"), ("", "nil"), ("{not json", "truncated"),
               ("[]", "not-an-object"))


@pytest.mark.parametrize("body,name", _SPEC_CASES, ids=[c[1] for c in _SPEC_CASES])
def test_compose_refuses_a_missing_or_malformed_spec_file(body, name, tmp_path):
    with Rig(child_env=child_env(tmp_path)) as rig:
        path = (rig.text_file(f"{name}-spec.json", body)
                if body is not None else rig.home / "absent-spec.json")
        outcome = rig.run(["wave", "compose", "run", str(path)])
    _report(judge_misuse(outcome, what=f"swarm wave compose ({name} spec file)"))


_FINDINGS_CASES = ((None, "absent"), ("", "nil"), ("{not json", "truncated"))


@pytest.mark.parametrize("body,name", _FINDINGS_CASES,
                         ids=[c[1] for c in _FINDINGS_CASES])
def test_review_record_refuses_a_missing_or_malformed_findings_file(body, name, tmp_path):
    with Rig(child_env=child_env(tmp_path)) as rig:
        path = (rig.text_file(f"{name}-findings.json", body)
                if body is not None else rig.home / "absent-findings.json")
        outcome = rig.run(["wave", "review-record", "424242", "--verdict", "REWORK",
                           "--findings", str(path)])
    _report(judge_misuse(outcome,
                         what=f"swarm wave review-record ({name} findings file)"))


@pytest.mark.parametrize("body", ("", "{not json", '"a string"'),
                         ids=("nil", "truncated", "not-a-queue"))
def test_triage_refuses_stdin_that_is_not_json(body, tmp_path):
    with Rig(child_env=child_env(tmp_path)) as rig:
        outcome = rig.run(["triage"], stdin=body)
    _report(judge_misuse(outcome, what="swarm triage (stdin is not JSON)"))


def test_triage_refuses_a_queue_file_that_is_not_json(tmp_path):
    """The ``--queue`` branch is a second way in, and must be the one it reads.

    ``triage`` reads its queue from stdin or from ``--queue PATH``. The two
    are separate branches of one ``try``, so a test that only drives stdin
    leaves the file branch unmeasured -- and it is the branch a caller with a
    saved queue uses.

    The distinguishing case is a *good* queue file with nothing on stdin. If
    the branches are swapped, the verb reads the empty stdin, refuses it, and
    the refusal still names the file, because the message is built from
    ``args.queue`` whichever branch ran. So the assertion is on the outcome
    that only the file branch can produce: exit 0 with the queue's own item
    listed.
    """
    with Rig(child_env=child_env(tmp_path)) as rig:
        queue = rig.text_file("queue.json", json.dumps(
            [{"id": "only-one", "role": "arm", "why": "waiting"}]))
        outcome = rig.run(["triage", "--queue", str(queue)], stdin="")
    assert outcome.rc == 0, (
        f"a good --queue file was not read (the stdin branch answered "
        f"instead?): rc={outcome.rc} stderr={outcome.stderr!r}")
    assert "only-one" in outcome.stdout, (
        f"the item in the queue file is not in the answer: {outcome.stdout!r}")

    with Rig(child_env=child_env(tmp_path)) as rig:
        bad = rig.text_file("bad.json", "{not json")
        outcome = rig.run(["triage", "--queue", str(bad)], stdin="")
    _report(judge_misuse(outcome, what="swarm triage (--queue is not JSON)"))
    assert "bad.json" in outcome.stderr, (
        f"the refusal does not name the file that was unreadable: "
        f"{outcome.stderr!r}")


@pytest.mark.parametrize("verb", [_case(["wave", "add"], "add-closed")])
def test_add_to_a_closed_run_is_refused(verb, tmp_path):
    with Rig(child_env=child_env(tmp_path)) as rig:
        rig.closed_run("c", "m")
        more = rig.tasks_file("more.json",
                              [{"id": "late", "brief": "more", "base": "main"}])
        outcome = rig.run(["wave", "add", "c", str(more)])
    _report(judge_misuse(outcome, what="swarm wave add (closed run)"))


def test_a_follow_up_member_joins_a_finished_run_that_is_not_closed(tmp_path):
    """Every task final is not closed: a fixer or a late lander may still
    join. Only the person's close marker refuses ``wave add``."""
    with Rig(child_env=child_env(tmp_path)) as rig:
        rig.finished_run("f", "m")
        more = rig.tasks_file("more.json",
                              [{"id": "late", "brief": "more", "base": "main"}])
        outcome = rig.run(["wave", "add", "f", str(more)])
    assert outcome.rc == 0, outcome.stderr
    assert json.loads(outcome.stdout)["added"] == ["late"]


# -- the pipe ----------------------------------------------------------------

_PIPE_VERBS = (["wave", "runs"], ["wave", "status", "x"],
               ["wave", "capacity"], ["jobs"])


@pytest.mark.parametrize("verb", _PIPE_VERBS, ids=_norm)
def test_a_closed_stdout_ends_the_verb_quietly(verb, tmp_path):
    """``swarm wave runs | head -1``: the reader stopped reading, which is its
    choice and not the verb's failure. Like git, gh and the coreutils the verb
    ends without a traceback or an ``Exception ignored`` line, and keeps the
    exit code it had: 0 for an answer, 1 with its reason for a refusal
    (``wave status x`` names a run that does not exist).

    ``child_env`` is the suite's helper for a child a test starts: the child
    imports DELFIN, so its ``~/.delfin`` sinks must resolve in the tmp home
    and not the operator's.
    """
    problems = []
    with Rig(child_env=child_env(tmp_path)) as rig:
        report = rig.home / "report.json"
        report.unlink(missing_ok=True)
        proc = rig.closed_pipe_child(report, verb)
        got = json.loads(report.read_text()) if report.exists() else {}
    what = f"swarm {_norm(verb)} (stdout a closed pipe)"
    if not got:
        _report([f"{what}: the child wrote no report (stderr {proc.stderr[-300:]!r})"])
    stderr = (got.get("stderr") or "").strip()
    if got.get("raised") or "Traceback" in stderr or "Exception ignored" in stderr:
        problems.append(f"{what}: the closed pipe was not quiet ({stderr[-300:]!r})")
    refusal = verb == ["wave", "status", "x"]
    if refusal:
        if got.get("rc") != 1 or "no run 'x'" not in stderr:
            problems.append(f"{what}: the refusal lost its exit or its reason "
                            f"(rc {got.get('rc')}, stderr {stderr!r})")
    else:
        if got.get("rc") != 0:
            problems.append(f"{what}: exit {got.get('rc')} for a reader that "
                            f"stopped reading")
        if stderr:
            problems.append(f"{what}: stderr was not quiet ({stderr!r})")
    _report(problems)


def test_a_verb_piped_to_a_file_carries_no_terminal_escapes(tmp_path):
    with Rig(child_env=child_env(tmp_path)) as rig:
        outcome = rig.run(["wave", "runs"])
    problems = []
    if "\x1b[" in outcome.stdout:
        problems.append("swarm wave runs (stdout not a tty): the answer carries "
                        "terminal escapes")
    if outcome.stdout and not outcome.stdout.endswith("\n"):
        problems.append("swarm wave runs (stdout not a tty): the answer does not "
                        "end with a newline")
    _report(problems)


# -- one rule, both doors ------------------------------------------------------
# The MCP tools the orchestrator calls (wave_status, wave_add_tasks, wave_stop,
# wave_priority) answer a misuse the way the CLI does: the rule lives in
# swarm/run_gate.py and both doors ask it.

def test_the_mcp_tools_refuse_a_run_that_was_never_started(tmp_path):
    from delfin.agent.swarm import mcp_server as MS
    with Rig(child_env=child_env(tmp_path)) as rig:
        before = tree(rig.waves)
        answers = {"status": MS.h_status("nosuchrun"),
                   "stop": MS.h_stop("nosuchrun"),
                   "priority": MS.h_priority("nosuchrun", 3),
                   "add": MS.h_add_tasks("nosuchrun", [
                       {"id": "late", "brief": "more", "base": "main"}])}
        after = tree(rig.waves)
    for name, out in answers.items():
        assert "no run 'nosuchrun'" in json.loads(out).get("error", ""), (name, out)
    assert after == before, "a refused MCP call created state"


def test_the_mcp_readers_of_one_run_leave_no_stray_run_directory(tmp_path):
    """review, log, resume, watch and friction on a run never started:
    refused with the same reason, and no ``<root>/nosuch`` with lock or
    cursor files left behind (measured before the gate: .state.lock,
    .observe.lock and .observed.json)."""
    from delfin.agent.swarm import mcp_server as MS
    with Rig(child_env=child_env(tmp_path)) as rig:
        answers = {"review": MS.h_review("nosuch", "m"),
                   "log": MS.h_log("nosuch", "m"),
                   "resume": MS.h_resume("nosuch", "m"),
                   "watch": MS.h_watch(["nosuch"], timeout_s=1),
                   "friction": MS.h_friction(["nosuch"])}
        stray = (rig.waves / "nosuch").exists()
    for name, out in answers.items():
        assert "no run 'nosuch'" in json.loads(out).get("error", ""), (name, out)
    assert not stray, "a refused MCP reader created the run's directory"


def test_the_mcp_land_refuses_a_run_name_outside_the_waves_root(tmp_path, monkeypatch):
    """wave_land asked no run rule: ``..`` or an absolute path read a
    state.json outside the waves root, and an unknown name crashed the
    handler with FileNotFoundError."""
    from delfin.agent.swarm import land
    from delfin.agent.swarm import mcp_server as MS
    with Rig(child_env=child_env(tmp_path)) as rig:
        monkeypatch.setattr(land, "ROOT", rig.waves)
        outside = rig.waves.parent
        (outside / "state.json").write_text(json.dumps(
            {"repo": str(rig.repo), "land": "none", "agents": {}}))
        answers = {name: json.loads(MS.h_land([name]))
                   for name in ("..", str(outside), "nosuchrun")}
        stray = (outside / "events.jsonl").exists()
    for name, got in answers.items():
        assert "error" in got and "log" not in got, (name, got)
    assert not stray, "a refused land wrote outside the waves root"


def test_the_mcp_add_refuses_a_closed_run_and_takes_a_finished_one(tmp_path):
    from delfin.agent.swarm import mcp_server as MS
    task = [{"id": "late", "brief": "more", "base": "main"}]
    with Rig(child_env=child_env(tmp_path)) as rig:
        rig.closed_run("c", "m")
        rig.finished_run("f", "m")
        closed = json.loads(MS.h_add_tasks("c", task))
        finished = json.loads(MS.h_add_tasks("f", task))
    assert "zz-land.closed" in closed.get("error", ""), closed
    assert finished.get("added") == ["late"], finished


def test_every_run_named_to_land_is_checked(tmp_path):
    """`wave land goodrun nosuchrun` used to check only the first name."""
    with Rig(child_env=child_env(tmp_path)) as rig:
        rig.started_run("good", "m")
        outcome = rig.run(["wave", "land", "good", "nosuchrun"])
    _report(judge_misuse(outcome, what="swarm wave land (second run unknown)"))
    assert "nosuchrun" in outcome.stderr, outcome.stderr


def test_a_pr_number_with_surrounding_blanks_is_a_pr_number():
    import argparse
    from delfin.agent import cli_swarm_guard as G
    assert G.check_ids(argparse.Namespace(pr=" 123 ")) is None
    assert G.check_ids(argparse.Namespace(pr="12a")) == 1
