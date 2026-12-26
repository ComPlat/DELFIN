"""Every swarm CLI verb survives misuse: twice, wrong order, unknown id,
bad arguments, piped output.

Backlog 42. The swarm tests covered the normal path only, so a misuse was
answered as if it were a request: `swarm wave status nosuchrun` printed an
empty run and exited 0, an id that was a path reached `wave._state_lock`
(which mkdirs the run directory) and left a directory behind, and a closed
stdout raised `BrokenPipeError` with a traceback.

The rows below are DERIVED FROM THE PARSER, never hand-listed: `verbs()`
walks `cli.build_parser()` and the cases come from each verb's own declared
surface. A verb added to `cli_swarm.configure_parser` without a misuse row
fails `test_the_rows_cover_every_verb_the_parser_declares`, because the walk
finds it and no case covers it.

What every case asserts, for every verb:

* a non-zero exit;
* a one-line explanation on **stderr** naming the problem, and no
  `Traceback` anywhere;
* the waves state tree unchanged (`_swarm_misuse.tree` before/after): no
  half-written run directory, and no overwrite of a run's `tasks.json`.

No case needed pinning: the argument validation and the messages in
`delfin/agent/cli_swarm.py` are enough for every verb the parser declares, so
`swarm/wave.py`, `api_client.py` and `engine.py` are untouched.
"""
from __future__ import annotations

import subprocess

import pytest

from tests import _swarm_boundary as M


@pytest.fixture()
def home(tmp_path, monkeypatch):
    """A private HOME, so `wave.root()` is the test's own directory."""
    h = tmp_path / "home"
    h.mkdir()
    monkeypatch.setenv("HOME", str(h))
    monkeypatch.setenv("DELFIN_SCRATCH_STATE", str(h / ".delfin-state"))
    return h


def _all_cases(home):
    """Every (verb, misuse) row the parser's own surface produces."""
    out = []
    for verb in M.verbs():
        out.extend(M.misuse_cases(verb, home))
    return out


def test_the_rows_cover_every_verb_the_parser_declares(home):
    """The anti-hand-list: this passes on both sides and is what makes a new
    verb a failure rather than an omission.

    If a verb is added and no row covers it, the set difference below is
    non-empty and this test names it. It also pins that the walk really
    reaches both groups, so a walk that silently found nothing cannot pass.
    """
    declared = {v.label for v in M.verbs()}
    assert declared, "the parser walk found no verb at all"
    # Both groups must be represented: a walk that stopped at `swarm` would
    # leave the wave verbs untested without failing anything.
    assert any(v.group == "swarm" for v in M.verbs())
    assert any(v.group == "wave" for v in M.verbs())
    covered = {c.verb for c in _all_cases(home)}
    missing = sorted(declared - covered)
    assert not missing, (
        "these verbs have no misuse row; add the case to "
        f"tests/_swarm_misuse.py::misuse_cases: {missing}")


@pytest.mark.parametrize("verb_name", [v.label for v in M.verbs()])
def test_every_verb_survives_every_misuse(verb_name, home):
    """One verb: every misuse class the package names, each asserted on the
    real `cli.main` in a private HOME.

    On base this file does not exist (it is the RED side); the individual
    failures it finds are listed in scratch/PR.md with the measured counts.
    """
    verb = next(v for v in M.verbs() if v.label == verb_name)
    cases = M.misuse_cases(verb, home)
    assert cases, f"{verb_name} produced no misuse case"
    root = M.waves_root(home)
    failures = []
    for case in cases:
        before = M.tree(root)
        result = M.run_probe(case.argv, home)
        after = M.tree(root)
        problem = _check(case, result, before, after)
        if problem:
            failures.append(f"{case.kind} ({' '.join(case.argv)}): {problem}")
    assert not failures, (
        f"{verb_name} does not survive misuse:\n  " + "\n  ".join(failures))


def _check(case, result, before, after) -> str:
    """What is wrong with this run, as one line, or "" when it is fine."""
    if result.returncode == 0:
        return (f"exit 0 for a misuse (stdout={result.stdout.strip()[:160]!r})")
    combined = f"{result.stdout}\n{result.stderr}"
    if "Traceback (most recent call last)" in combined:
        return "a traceback instead of an explanation"
    err = result.stderr.strip()
    if not err:
        return f"nothing on stderr (stdout={result.stdout.strip()[:160]!r})"
    lines = [ln for ln in err.splitlines() if ln.strip()]
    # argparse's own usage error is the standard two lines (`usage: ...` then
    # `prog: error: ...`). Anything else must be exactly one explanation.
    named = [ln for ln in lines if "ERROR:" in ln or "error:" in ln]
    if len(named) != 1:
        return f"{len(lines)} lines on stderr where one explanation belongs"
    if not lines[-1] == named[0]:
        return ("the last line on stderr is not the explanation: "
                f"{lines[-1][:120]!r}")
    if before != after:
        changed = sorted(set(after) - set(before)) or sorted(
            k for k in before if after.get(k) != before.get(k))
        return f"the waves state tree changed (e.g. {changed[:3]})"
    return ""


def test_a_good_invocation_is_not_refused(home):
    """Control, green on both sides: the misuse refusals must not refuse a
    legitimate call. `wave runs` reads the empty root and is happy."""
    result = M.run_probe(["swarm", "wave", "runs"], home)
    assert result.returncode == 0, result.stderr
    assert '"runs"' in result.stdout, result.stdout


def test_a_pipe_to_a_closed_reader_is_not_a_traceback(home):
    """The piped-output class, driven as a real closed pipe rather than a
    closed fd: `head -1` reads one line and exits."""
    argv = '["swarm", "wave", "runs"]'
    env = dict(M.os.environ)
    env["HOME"] = str(home)
    env["DELFIN_SCRATCH_STATE"] = str(home / ".delfin-state")
    env["PYTHONPATH"] = str(M.Path(__file__).resolve().parents[1])
    producer = subprocess.Popen(
        [M.sys.executable, "-c",
         "import json, sys\n"
         "from delfin.agent import cli\n"
         f"sys.exit(cli.main(json.loads({argv!r})) or 0)\n"],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env,
        cwd=str(home), text=True)
    # Read one line, then close: the producer's next write meets a dead pipe.
    producer.stdout.readline()
    producer.stdout.close()
    err = producer.stderr.read()
    producer.wait(timeout=120)
    assert "Traceback (most recent call last)" not in err, err
    # The reader chose to stop: exit 0 and nothing on stderr, as git, gh and
    # the coreutils do.
    assert producer.returncode == 0, err
    assert "Exception ignored" not in err and not err.strip(), err


def test_an_id_never_creates_a_waves_directory(home):
    """The exact defect: `wave priority ../evil 3` left a directory named
    `..` one level ABOVE the waves root, because `_state_lock` mkdirs the
    run directory before `run_dir` refuses the id. Nothing may be created
    outside the root for any of the id shapes."""
    root = M.waves_root(home)
    # The CLI creates its own scratch-state directory on any call at all.
    # Warm it up, so the comparison sees only what the misuse adds.
    M.run_probe(["swarm", "wave", "runs"], home)
    before = M.tree(home)
    for _label, value in M.BAD_IDS:
        M.run_probe(["swarm", "wave", "priority", value, "3"], home)
        M.run_probe(["swarm", "wave", "status", value], home)
    after = M.tree(home)
    assert after == before, (
        f"a misused id created paths: {sorted(set(after) - set(before))[:5]}")
    assert not root.exists() or M.tree(root) == {}, (
        f"a misused id wrote into the waves root: {M.tree(root)}")


def test_every_id_arg_name_the_parser_declares_is_checked(home):
    """Every id-carrying argument name the parser declares is one the gate
    checks -- derived from the parser, never from the guard's own tuple.

    ``cli_swarm_guard.check_ids`` walks ``ID_ARGS`` (cli_swarm_guard.py:56)
    and refuses a malformed value under each name. The names live in one
    tuple, so a mutant that drops one of them (``"tid"`` say) leaves that
    argument un-checked while every other test still passes: the misuse of
    a verb that takes only ``tid`` (``land-check --tid``) reaches the
    handler. The expected set therefore comes from the PARSER -- the same
    independence ``verbs()`` gives the rows -- and not from ``ID_ARGS``:
    a mutant that shrinks the tuple leaves a declared name unrefused and
    this test fails. Red on the base: ``cli_swarm_guard`` does not exist
    there, so no call refused anything.
    """
    from delfin.agent.cli_swarm_guard import ID_ARGS
    from delfin.agent.cli import build_parser
    from tests import _swarm_boundary as B

    declared = set()
    top = B._subparsers(build_parser())
    swarm = top.get("swarm")
    groups = B._subparsers(swarm) if swarm else {}
    # The expected set is written HERE, in the test, never filtered through
    # the guard's tuple: a mutant that shrinks ID_ARGS must not shrink this
    # test's own expectation (the earlier draft filtered through
    # `dest in ID_ARGS`, so the mutant removed the name from BOTH sides and
    # survived -- exactly what the land gate's proof round measured).
    expected = {"run", "runs", "member", "tid", "id"}
    for group_name in ("wave", "weakness"):
        if group_name not in groups:
            continue
        for _verb, sub in sorted(B._subparsers(groups[group_name]).items()):
            for action in sub._actions:
                dest = action.dest
                if dest in ("help", "swarm_cmd", "wave_cmd"):
                    continue
                if dest in expected:
                    declared.add(dest)
        # swarm-level verbs too (inspect, verdict: run/member)
        for action in groups[group_name]._actions:
            if action.dest in expected:
                declared.add(action.dest)
    for verb_name in ("inspect", "verdict", "merge-run", "behaviour"):
        if verb_name in groups:
            for action in groups[verb_name]._actions:
                if action.dest in expected:
                    declared.add(action.dest)
    for action in swarm._actions:
        if action.dest in expected:
            declared.add(action.dest)
    assert declared == expected, (
        f"the parser declares {sorted(declared)} but the test expects "
        f"{sorted(expected)}: missing="
        f"{sorted(expected - declared)}, extra={sorted(declared - expected)}"
    )
    for name in sorted(declared):
        argv = _argv_for(name, M.BAD_IDS[0][1])
        result = M.run_probe(argv, home)
        assert result.returncode != 0, (
            f"a malformed --{name} reached the handler unrefused "
            f"(stdout={result.stdout.strip()[:120]!r})")
        assert "ERROR" in result.stderr, (
            f"the refusal of --{name} is not the boundary's ERROR line: "
            f"{result.stderr!r}")
    assert set(ID_ARGS) == declared, (
        f"ID_ARGS and the parser disagree: guard-only="
        f"{sorted(set(ID_ARGS) - declared)}, parser-only="
        f"{sorted(declared - set(ID_ARGS))}")


def _argv_for(name: str, bad: str) -> list[str]:
    """A complete misuse argv for one id-carrying name: the verb declares
    the argument, every other required argument is filled, and *bad* — the
    ill-formed id — sits exactly where this verb reads it (else argparse
    refuses a missing argument before the gate is reached)."""
    if name == "run":
        return ["swarm", "wave", "status", bad]
    if name == "member":
        return ["swarm", "wave", "priority", bad, "3"]
    if name == "tid":
        return ["swarm", "wave", "land-check", "x", "--tid", bad,
                "--worktree", "/tmp/w"]
    if name == "id":
        return ["swarm", "weakness", "show", bad]
    if name == "runs":
        return ["swarm", "wave", "land", bad]
    raise KeyError(name)



def test_an_unknown_run_is_refused_not_reported_empty(home):
    """`wave status NOSUCH` answered an empty run with exit 0, so a typo read
    as a run with nothing in it."""
    result = M.run_probe(["swarm", "wave", "status", M.UNKNOWN_ID], home)
    assert result.returncode != 0, result.stdout
    assert M.UNKNOWN_ID in result.stderr or "no run" in result.stderr, \
        result.stderr
    assert "Traceback" not in result.stderr


def test_a_well_formed_id_reaches_the_verb_and_a_malformed_one_does_not(home):
    """The id gate decides on the shape of the id, not on whether one is there.

    ``_check_ids`` walks the id-carrying positionals and skips the ones this
    verb does not take -- ``status`` has ``run`` and no ``member``, ``runs``
    has neither. It used to be possible to get the comparison backwards and
    still pass every other test in this file, because a *malformed* id was
    then refused by the handler instead: exit 2 either way, same one line on
    stderr, same untouched tree. What changes is WHICH rule refuses it, and
    that only shows on a well-formed id.

    So both halves are asserted here. A well-formed id must get past the gate
    and be answered by the verb itself (`no run ...` under the waves root);
    a malformed one must be refused *by the gate*, whose wording says nothing
    was created. Swapping the gate's skip condition fails this: a
    well-formed id is then refused by the gate and never reaches the verb.
    """
    good = M.run_probe(["swarm", "wave", "status", M.UNKNOWN_ID], home)
    assert "no run" in good.stderr, good.stderr
    # The gate's own wording, which the handler's answer does not carry.
    assert "nothing was created" not in good.stderr, (
        f"a well-formed id was refused by the id gate instead of reaching the "
        f"verb: {good.stderr}")

    bad = M.run_probe(["swarm", "wave", "status", "../escape"], home)
    # rc 1: the refusal contract test_a_bad_run_name_answers_error_and_not_a_traceback.py
    # pins for the boundary (ERROR: on stderr, exit 1).
    assert bad.returncode == 1, bad.stderr
    assert "nothing was created" in bad.stderr, (
        f"a malformed id was not refused by the boundary gate: {bad.stderr}")


def test_a_misused_tid_is_refused_before_it_reaches_the_duty(home):
    """``--tid`` is an id too, and it is handed to a subprocess as a member.

    ``land-check`` passes ``--tid`` straight on to the detached duty, which
    resolves it into a member directory. It is not a positional, so a gate
    that walks only the positional ids leaves it open -- and the value still
    arrives as one argv element, so a path is not stopped by the shell.

    The gate must refuse it, with its own wording, before the duty is
    started. ``--worktree`` is required, so it is supplied with a path that
    does not exist: reaching the duty would fail for THAT reason, which is
    how the two refusals are told apart.
    """
    result = M.run_probe(
        ["swarm", "wave", "land-check", M.UNKNOWN_ID,
         "--tid", "../escape", "--worktree", str(home / "no-such-worktree")],
        home)
    # rc 1: the refusal contract test_a_bad_run_name_answers_error_and_not_a_traceback.py
    # pins for the boundary (ERROR: on stderr, exit 1).
    assert result.returncode == 1, (
        f"a traversing --tid was not refused by the boundary: "
        f"rc={result.returncode} stderr={result.stderr}")
    assert "../escape" in result.stderr, (
        f"the refusal does not name the id it refused: {result.stderr}")
    assert "worktree" not in result.stderr, (
        f"the duty was started and failed on the worktree instead of the id "
        f"being refused: {result.stderr}")


def test_a_running_runs_task_list_is_never_overwritten(home):
    """A misuse must not touch a real run. A run with a task list and a
    state is planted, then misused: its `tasks.json` bytes stay identical."""
    import json

    root = M.waves_root(home)
    run_dir = root / "live"
    run_dir.mkdir(parents=True)
    tasks = [{"id": "a", "task": "one", "package": "p1"}]
    (run_dir / "tasks.json").write_text(json.dumps(tasks), encoding="utf-8")
    (run_dir / "state.json").write_text(json.dumps({"agents": {}}),
                                       encoding="utf-8")
    before_tasks = (run_dir / "tasks.json").read_bytes()
    before_tree = M.tree(root)

    for argv in (["swarm", "wave", "add", "live", "missing.json"],
                 ["swarm", "wave", "start", "live", "missing.json"],
                 ["swarm", "wave", "priority", "live", "notanint"],
                 ["swarm", "wave", "stop", "live", "nomember"],
                 ["swarm", "wave", "resume", "live", "nomember"]):
        M.run_probe(argv, home)
        assert (run_dir / "tasks.json").read_bytes() == before_tasks, \
            f"{argv} rewrote a running run's tasks.json"
    assert M.tree(root) == before_tree, (
        f"a misuse changed the run: {sorted(set(M.tree(root)) - set(before_tree))[:5]}")
