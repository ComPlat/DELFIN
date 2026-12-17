"""A real run resolves its commits once, and a probe of a project runs on it.

Two defects in the real-run harness (``swarm/realrun.py``), measured by driving
``realrun.run`` -- the stage's own entry point, not a helper of it.

1. The commit a side was measured at was never resolved *once*. The side's
   code copy was cut with ``git archive <ref>`` and the ``"workspace": "repo"``
   probe then resolved ``HEAD`` AGAIN, per probe, in
   ``_one(... ref=...)`` -> ``_commit_of``. A commit landing between those two
   resolutions gave the probe a workspace at one commit while the code it ran
   was the other, and nothing in the record said which commit had been
   measured. ``run`` now resolves each side's commit once, before any probe,
   and passes the sha through to the archive, the workspace and the recorded
   event (``commits``). Here HEAD moves between the first resolution and the
   probes, and the run's code copy, its repo workspace and its record must all
   name the commit HEAD had when the run started.

2. Probes ran with DELFIN's environment for every repository. A wave on a
   project that has its own environment (the sqc repository keeps one) then
   measured DELFIN's interpreter, not the project's: ``python -m pytest`` in
   the probe resolved whatever DELFIN runs on. ``probe_python`` answers the
   interpreter ``agent.swarm.test_python_by_repo`` maps a repository to -- the
   key ``land_routes.test_python`` reads for the land gate, not a second
   mapping -- and ``_probe_env`` puts that interpreter's directory FIRST on
   the PATH the probe's cage filters. Only the probe's own child commands
   move: the DELFIN CLI of the run itself keeps ``sys.executable``, because
   its code needs DELFIN's environment and running it under a project's
   interpreter would measure the project instead of the member's change.

The control is the unchanged half: a repository the mapping does not name
(DELFIN's own among them) keeps the harness's PATH, which is what every probe
had before. It passes on both trees, as a control must.
"""
from __future__ import annotations

import json
import os
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent.swarm import branch_cage, land, realrun, wave

TID = "m1"
RUN = "w-rr1"
GIT = ["git", "-c", "user.name=Test", "-c", "user.email=test@example.invalid"]


def _git(*args, cwd, check=True) -> subprocess.CompletedProcess:
    return subprocess.run([*GIT, *args], cwd=str(cwd), capture_output=True,
                          text=True, check=check)


def _commit(repo: Path, name: str, body: str) -> str:
    (repo / name).write_text(body)
    _git("add", name, cwd=repo)
    _git("commit", "-qm", f"commit {name}", cwd=repo)
    return _git("rev-parse", "HEAD", cwd=repo).stdout.strip()


@pytest.fixture
def world(tmp_path, monkeypatch):
    """A project repository, a member's linked WORKTREE of it, and the
    operator's base checkout -- all real git, so ``_commit_of``, ``_archive``
    and ``_workspace`` run for real. Only the cage is replaced (it has its own
    suites) and the state is handed in (there is no wave to start here).

    The member's tree is a LINKED worktree on purpose: the mapping is written
    for the project's checkout, and a probe of the wave's worktree has to
    answer for the same repository.
    """
    project = tmp_path / "project"
    project.mkdir()
    _git("init", "-q", "--template=", "-b", "main", cwd=project)
    first = _commit(project, "README", "a project\n")
    member = tmp_path / "member"
    _git("worktree", "add", "-q", "-b", "wave/w1/p1", str(member), "main", cwd=project)
    second = _commit(member, "work.txt", "the member's change\n")

    base = tmp_path / "base-checkout"
    base.mkdir()
    _git("init", "-q", "--template=", "-b", "main", cwd=base)
    base_sha = _commit(base, "README", "the operator's base\n")

    (member / "scratch").mkdir()
    events: list[dict] = []
    calls: list[dict] = []
    state = {"agents": {TID: {"worktree": str(member),
                              "task": {"model": "m", "provider": "kit", "base": "main"}}},
             "repo": str(base)}
    mapping: dict = {}

    def cage(cmd, **kw):
        """The cage, replaced by a recorder that READS the workspace it is
        handed: what the probe would see is what this test asserts on."""
        calls.append({"cmd": [str(c) for c in cmd], "kw": kw})
        if any("delfin.__file__" in str(c) for c in cmd):
            code = kw["base_env"]["PYTHONPATH"]
            return subprocess.CompletedProcess(
                cmd, 0, os.path.join(os.path.realpath(code), "delfin", "__init__.py"), "")
        ws = Path(kw["worktree"])
        head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(ws),
                              capture_output=True, text=True)
        calls[-1]["workspace_head"] = head.stdout.strip()
        return subprocess.CompletedProcess(
            cmd, 0,
            json.dumps({"type": "result", "text": "done", "stop_reason": "end_turn",
                        "input_tokens": 1, "output_tokens": 2}) + "\n", "")

    monkeypatch.setattr(wave, "load_state", lambda name: state)
    monkeypatch.setattr(wave, "settings", lambda: {"realrun_grants": {}})
    monkeypatch.setattr(wave, "record", lambda run, kind, tid="", **d:
                        events.append({"run": run, "kind": kind, "id": tid, **d}))
    monkeypatch.setattr(wave, "_scoped", lambda argv, cfg: list(argv))
    # The one resolver a real run asks is the gate's ``land_routes.test_python``,
    # which reads the gate's settings SNAPSHOT (``land._S``) and defaults to
    # ``land.PYCI``. Patch that snapshot, not a reader the resolver no longer
    # consults: otherwise this fixture would measure its own stub.
    monkeypatch.setattr(land, "_S", {"test_python_by_repo": mapping})
    monkeypatch.setattr(branch_cage, "run", cage)

    def go(*, probes: int = 1) -> list[dict]:
        (member / "scratch" / "realrun.json").write_text(json.dumps({"probes": [
            {"name": f"probe{n}", "prompt": "what does git log -1 say",
             "workspace": "repo"} for n in range(probes)]}))
        realrun.run(RUN, TID)
        return calls

    def chats(seen) -> list[dict]:
        return [c for c in seen if "delfin.agent.cli" in c["cmd"]]

    return {"project": project, "member": member, "base": base, "mapping": mapping,
            "first": first, "second": second, "base_sha": base_sha,
            "events": events, "go": go, "chats": chats}


def _realrun_event(events) -> dict:
    got = [e for e in events if e["kind"] == "realrun" and e["id"] == TID]
    assert got, f"the run recorded no realrun event: {events}"
    return got[-1]


def test_the_branch_commit_is_resolved_once_and_the_whole_run_names_it(world, monkeypatch):
    """HEAD moves mid-run; the run must stay on the commit it started with.

    The move is a real commit in the member's tree, made while the run is
    running (during the archive step, which is after ``run`` resolved the
    branch commit and before any probe built its workspace). On the base the
    probe resolved ``HEAD`` again and so built its workspace at the LATER
    commit while its code copy was the earlier one; here the code copy, the
    workspace and the record are the same commit, and it is the one HEAD
    named when the run started.
    """
    real_archive = realrun._archive
    moved: list[str] = []

    def archive_then_move(repo, ref, dest):
        sha = real_archive(repo, ref, dest)
        # The commit lands AFTER the branch side's commit has been resolved
        # and its code cut: that is the window the defect lived in, a commit
        # arriving between the resolution the run keeps and the per-probe
        # resolution it used to make.
        if not moved and Path(dest).name == "branch":
            moved.append(_commit(world["member"], "landed.txt", "landed mid-run\n"))
        return sha

    monkeypatch.setattr(realrun, "_archive", archive_then_move)

    started_at = _git("rev-parse", "HEAD", cwd=world["member"]).stdout.strip()
    calls = world["go"](probes=2)
    assert moved and moved[0] != started_at, (
        "the fixture did not move HEAD: the test would prove nothing")

    record = _realrun_event(world["events"])
    branch = [c for c in world["chats"](calls)
              if c["kw"]["base_env"]["PYTHONPATH"].endswith("/branch")]
    assert len(branch) == 2, "one probe per side per probe name, both on the branch"

    # The commit every probe of the branch side was built at, as the cage saw it.
    heads = []
    for c in calls:
        if "workspace_head" in c and c["kw"]["base_env"]["PYTHONPATH"].endswith("/branch"):
            heads.append(c["workspace_head"])
    assert heads and set(heads) == {started_at}, (
        "the branch probes' workspaces are not all at the commit the run started "
        f"with ({started_at}): {heads}; HEAD moved to {moved[0]} mid-run")

    # And the run RECORDS that commit, outside the member's cage.
    assert record.get("commits"), (
        "the run recorded no commit for its sides, so nothing says what the "
        f"probes measured (event: { {k: v for k, v in record.items() if k != 'rows'} })")
    assert record["commits"].get("branch") == started_at, (
        f"the run recorded {record['commits'].get('branch')} for the branch, "
        f"but measured {started_at}")


def test_a_probe_of_a_project_with_its_own_environment_gets_it(world):
    """The probe's ``python`` is the repository's, resolvable on its PATH.

    The second environment is a real directory with a ``python`` program in
    it, so ``shutil.which`` on the PATH the run hands the cage answers
    whether a probe's ``python -m pytest`` would reach the project's
    interpreter at all. The DELFIN CLI of the run itself is the control: it
    must still be DELFIN's own interpreter.
    """
    env_bin = world["project"] / "env" / "bin"
    env_bin.mkdir(parents=True)
    python = env_bin / "python"
    python.write_text("#!/bin/sh\nexec \"$DELFIN_TEST_REAL_PYTHON\" \"$@\"\n")
    python.chmod(python.stat().st_mode | stat.S_IXUSR)
    # Both sides' checkouts are named, as an operator names every checkout of
    # the project it is running a wave on: the branch side is a linked worktree
    # of ``project`` (so it resolves through the git common directory to the
    # same key), the base side is the operator's own checkout at its own path.
    world["mapping"][str(world["project"])] = str(python)
    world["mapping"][str(world["base"])] = str(python)

    calls = world["go"](probes=1)
    chats = world["chats"](calls)
    assert len(chats) == 2, "one probe on the base, one on the branch"

    for c in chats:
        path = c["kw"]["base_env"]["PATH"]
        found = shutil.which("python", path=path)
        assert found == str(python), (
            "a probe of this project would run `python` on "
            f"{found!r}, not the project's interpreter {str(python)!r}; "
            f"PATH was {path!r}")
        assert path.split(os.pathsep)[0] == str(env_bin), (
            f"the project's interpreter is not FIRST on the probe's PATH: {path!r}")

    # The control that must hold: DELFIN's own CLI is not run on the project's
    # interpreter. Its code needs DELFIN's environment.
    for c in chats:
        assert c["cmd"][0] == sys.executable, (
            "the run started DELFIN's CLI on "
            f"{c['cmd'][0]!r} instead of this interpreter {sys.executable!r}")


def test_the_projects_interpreter_dir_is_moved_to_the_front_when_already_on_path(
        world, monkeypatch):
    """A project interpreter directory already on PATH is still FIRST.

    ``_probe_env`` puts the repository's own interpreter's directory at the
    front.  If that directory is already somewhere on the harness PATH (just
    not first), skipping it because it is "already there" leaves whatever
    precedes it first --  a different ``python`` than the project's.  It is
    taken out of where it sits and prepended, so ``shutil.which`` resolves the
    project's interpreter and the probe's PATH starts with its directory.

    Red on the base, where an interpreter directory already on PATH is left
    where it was.
    """
    env_bin = world["project"] / "env" / "bin"
    env_bin.mkdir(parents=True)
    python = env_bin / "python"
    python.write_text("#!/bin/sh\nexec \"$DELFIN_TEST_REAL_PYTHON\" \"$@\"\n")
    python.chmod(python.stat().st_mode | stat.S_IXUSR)
    world["mapping"][str(world["project"])] = str(python)
    world["mapping"][str(world["base"])] = str(python)

    # The interpreter's directory is already on PATH, but NOT first: a
    # directory ahead of it holds a python that must not win.
    ahead = world["project"] / "ahead" / "bin"
    ahead.mkdir(parents=True)
    harness = os.pathsep.join([str(ahead), str(env_bin),
                               os.environ.get("PATH", "/usr/bin:/bin")])
    monkeypatch.setenv("PATH", harness)

    calls = world["go"](probes=1)
    chats = world["chats"](calls)
    assert len(chats) == 2, "one probe on the base, one on the branch"
    for c in chats:
        path = c["kw"]["base_env"]["PATH"]
        assert path.split(os.pathsep)[0] == str(env_bin), (
            "the project's interpreter directory was already on PATH but not "
            f"first, and was left where it was: {path!r}")
        assert shutil.which("python", path=path) == str(python), (
            f"`python` on the probe's PATH resolved {shutil.which('python', path=path)!r}, "
            f"not the project's interpreter {str(python)!r}; PATH was {path!r}")


def test_a_repository_the_mapping_does_not_name_keeps_delfins_own(world):
    """CONTROL. Passes on the base and on the branch.

    DELFIN's own repository is not in the mapping (and a wave on another
    project must not change what DELFIN's own probes get), so the probe's PATH
    is the harness's and nothing is prepended. The mapping here names a
    DIFFERENT repository, which is the case that must not leak.
    """
    elsewhere = world["project"] / "elsewhere"
    elsewhere.mkdir()
    world["mapping"][str(elsewhere)] = str(elsewhere / "python")

    harness_path = os.environ.get("PATH", "/usr/bin:/bin")
    chats = world["chats"](world["go"](probes=1))
    assert len(chats) == 2, "one probe on the base, one on the branch"
    for c in chats:
        assert c["kw"]["base_env"]["PATH"] == harness_path, (
            "a repository the mapping does not name had its probe's PATH "
            f"changed: {c['kw']['base_env']['PATH']!r} != {harness_path!r}")



def test_a_failed_archive_names_the_commit_it_tried_and_not_the_ref(world, monkeypatch):
    """A failed cut refuses with the SHA it archived, which is the resolved-once one.

    ``run`` records ``_archive``'s return value as the commit its probes were
    measured at. So the failure has to name that commit too: a message naming
    the operator's ref (``HEAD``) tells a reader which NAME was asked for, not
    which commit was cut, and a swallowed failure would let the run announce a
    commit it never archived at all.

    Red on the base, which archives the ref itself and so names ``HEAD``: the
    sha assertion is what fails there, not the raise.
    """
    from delfin.agent import safe_git

    real_git_run = safe_git.run
    head_sha = _git("rev-parse", "HEAD", cwd=world["project"]).stdout.strip()
    assert head_sha and not head_sha.startswith("HEAD"), "no sha to archive"

    def archive_fails(args, cwd, **kw):
        if "archive" in args:
            # What git does for an object it cannot write: nothing on stdout,
            # a reason on stderr, non-zero.
            return subprocess.CompletedProcess(args, 128, b"", b"fatal: bad object")
        return real_git_run(args, cwd, **kw)

    monkeypatch.setattr(safe_git, "run", archive_fails)

    dest = world["member"] / "scratch" / "cut-ref"
    raised, returned = "", None
    try:
        returned = realrun._archive(world["project"], "HEAD", dest)
    except wave.WaveError as exc:
        raised = str(exc)
    assert raised, (
        "a failed git archive did not refuse: _archive returned "
        f"{returned!r}, which run() records as the commit the probes measured")
    assert head_sha in raised, (
        "the refusal names the ref that was asked for, not the commit it tried "
        f"to archive: {raised!r} (HEAD is {head_sha})")
    assert "bad object" in raised, (
        f"the refusal does not carry git's own reason: {raised!r}")


def test_a_repo_workspace_refuses_when_the_side_resolved_no_commit(world):
    """The commit guard refuses; ``_workspace`` is never asked to guess one.

    ``_one`` builds a ``repo`` workspace at the commit ``run`` resolved for the
    side. An empty ref means the run resolved nothing, and the workspace it
    would build is not the commit the probe's code copy came from -- so it
    refuses by name instead of resolving ``""`` into a confusing
    "not a commit in ..." from three frames down.

    Red on the base, which carries only the repository guard and falls through
    to ``_commit_of`` for the empty ref.
    """
    probe = {"name": "p", "prompt": "what does git log -1 say", "workspace": "repo"}
    out = world["member"] / "scratch"
    out.mkdir(parents=True, exist_ok=True)

    raised = ""
    try:
        realrun._one(probe, "base", world["base"], "kit", "m", "", out,
                     worktree=world["member"], repo=world["base"], ref="")
    except wave.WaveError as exc:
        raised = str(exc)
    assert raised, (
        "a repo workspace with no resolved commit did not refuse; _one "
        "returned a row for a probe built at a commit the run never resolved")
    assert "resolved commit" in raised, (
        "the refusal does not say the resolved commit is what is missing: "
        f"{raised!r}")
    # The empty ref is its own guard, not the ref-name guard downstream: with
    # ``if not ref:`` dropped, ``_is_sha("")`` still refuses with a message
    # that says "resolved commit" too, so that substring alone let the mutant
    # live (measured: drop_raise at realrun.py:754 passed this test).
    assert "was called without one" in raised, (
        "the refusal for an empty ref came from the ref-name guard instead: "
        f"{raised!r}")
    assert "ref name" not in raised, (
        "an empty ref is not a ref name and must not be reported as one: "
        f"{raised!r}")


def test_an_archive_that_names_no_commit_is_refused_not_defaulted_to_the_ref(
        world, monkeypatch):
    """``run`` refuses when ``_archive`` returns no sha.

    The ref name stands in for the commit in no branch of ``run``: an
    ``_archive`` that returns nothing (a stub, or a real one that stopped
    returning its sha) must refuse rather than let the ref it was given become
    the commit the probes and the record name -- the ref is not what the copy
    was cut from, and passing it on would bring back the per-probe resolution
    this bundle removed.

    Red on the base, where ``run`` ignores ``_archive``'s return completely
    and ``_one`` resolves the ref again for every probe.
    """
    def archive_returns_nothing(repo, ref, dest):
        (dest / "delfin").mkdir(parents=True)
        (dest / "delfin" / "__init__.py").write_text("")
        return ""

    monkeypatch.setattr(realrun, "_archive", archive_returns_nothing)

    raised = ""
    try:
        world["go"](probes=1)
    except wave.WaveError as exc:
        raised = str(exc)
    assert raised, (
        "an archive that returned no commit did not refuse: the run went on "
        "and named the ref name as the commit its probes measured")
    assert "returned no commit" in raised, (
        f"the refusal does not say the archive returned no commit: {raised!r}")
    assert not [e for e in world["events"] if e["kind"] == "realrun"], (
        "the run recorded a realrun event for a side whose archive named no "
        "commit")


def test_a_ref_name_instead_of_a_resolved_commit_is_refused(world, monkeypatch):
    """``_one`` refuses a ref name where the resolved sha belongs.

    The base resolves the ref name again inside every probe; with the
    resolution moved to the archive, a ref name reaching ``_one`` is the
    per-probe path coming back.  It must refuse by name rather than resolve
    ``HEAD`` again, so no workspace can be built from a ref the run never
    resolved.

    Red on the base, where ``run`` ignores ``_archive``'s return and ``_one``
    resolves the ref for every probe instead of refusing.
    """
    def archive_returns_a_ref_name(repo, ref, dest):
        (dest / "delfin").mkdir(parents=True)
        (dest / "delfin" / "__init__.py").write_text("")
        return "HEAD"

    monkeypatch.setattr(realrun, "_archive", archive_returns_a_ref_name)

    raised = ""
    try:
        world["go"](probes=1)
    except wave.WaveError as exc:
        raised = str(exc)
    assert raised, (
        "a ref name where the resolved commit belongs did not refuse: the "
        "probe resolved HEAD again, per probe")
    assert "resolved commit" in raised, (
        f"the refusal does not say the resolved commit is what is missing: "
        f"{raised!r}")
    assert not [e for e in world["events"] if e["kind"] == "realrun"], (
        "the run recorded a realrun event for a probe built at a ref name")
