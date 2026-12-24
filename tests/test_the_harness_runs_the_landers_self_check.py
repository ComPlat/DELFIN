"""The harness runs the lander's self-check, and it catches what a lander missed.

The field cases this file pins (2026-12-03, both landed waves failed their
independent deep review for reasons a lander's duty could have measured):

* w62 (PR #1011): a failure that only appears once the bundle is MERGED WITH
  CURRENT main, hidden because the comparison ran on a stale base;
* w67 (PR #1009): a new test that had never been red -- it passes on main.
* PR #1016: a mutant of a product line survived the tests the bundle added.
* PR #1015: one blank line at the top of a file gave 17 failures, because a
  test pinned line numbers.

Two kinds of test here, and the difference is the point:

* the SELECTION tests drive the product entry point (``cli_swarm.run_args``
  over ``build_parser``, the route ``delfin-agent swarm wave land-test`` takes)
  or the stage function the stage calls, on a planted repository, and assert
  the verdict each defect gets;
* where a test needs real pytest output, it runs REAL pytest on the planted
  tree -- on this host (unshared from the product's cage, since a nested
  unprivileged namespace refuses one, which is w131's measured finding) through
  the seam ``landcheck._measure`` takes. Production never passes that seam:
  ``landcheck.run`` reaches ``land.run_branch_code``, and a test below shows the
  product holds the line when the cage is unavailable.
"""

from __future__ import annotations

import json
import os
import subprocess
import time
import sys
from pathlib import Path

import pytest

from delfin.agent import cli_swarm
from delfin.agent.cli import build_parser
from delfin.agent.swarm import branch_cage
from delfin.agent.swarm import land as land_mod
from delfin.agent.swarm import landcheck, member_files, stages, wave

RUN = "r140"
TID = "zz-land"

BASE_PRODUCT = """\
VALUE = 1


def decide(value):
    return value
"""

#: The import line a test that consumes ``delfin.mod`` starts with. Exported so
#: the gate's own exploit suite plants the same shape without a second copy.
RED_TEST_HEADER = "from delfin.mod import decide\n\n\n"

# An EXISTING consumer of ``delfin.mod`` that main already has red: the
# control side must run it too, and its failure must be ``pre-existing``.
BASE_TEST = ("from delfin.mod import decide\n\n\n"
             "def test_old_asserts_something_false():\n"
             "    assert decide(1) == 99\n")


def _git(*args, cwd):
    return subprocess.run(["git", *args], cwd=str(cwd), capture_output=True,
                          text=True, check=True)


class Repo:
    """A planted repository: main, then a bundle branch on top of it."""

    def __init__(self, tmp_path: Path, monkeypatch):
        self.root = tmp_path
        self.wt = tmp_path / "bundle"
        self.wt.mkdir()
        env = {
            "GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "person@example.org",
            "GIT_COMMITTER_NAME": "person",
            "GIT_COMMITTER_EMAIL": "person@example.org",
            "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"),
            "HOME": str(tmp_path), "PATH": os.environ["PATH"],
        }
        for k, v in env.items():
            monkeypatch.setenv(k, v)
        _git("init", "-q", "-b", "main", cwd=self.wt)
        # A real (empty) origin: ``refresh_base`` fetches per land, and its
        # failure is a blocking "stale base" finding (item 10). A planted
        # repository with no remote would make every bundle look stale -- the
        # base here is the local ref the fixture sets, which IS what a person
        # would be merging from.
        origin = tmp_path / "origin.git"
        _git("init", "-q", "--bare", str(origin), cwd=tmp_path)
        _git("remote", "add", "origin", str(origin), cwd=self.wt)
        (self.wt / ".gitignore").write_text("scratch/\n")
        (self.wt / "delfin").mkdir()
        (self.wt / "delfin" / "__init__.py").write_text("")
        (self.wt / "delfin" / "mod.py").write_text(BASE_PRODUCT)
        (self.wt / "delfin" / "safe.py").write_text("LIMIT = 1\n")
        (self.wt / "tests").mkdir()
        (self.wt / "tests" / "test_old.py").write_text(BASE_TEST)
        _git("add", "-A", cwd=self.wt)
        _git("commit", "-qm", "base", cwd=self.wt)
        _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=self.wt)
        # main on the remote too, so a per-land fetch finds the ref it asks for.
        _git("push", "-q", "origin", "main", cwd=self.wt)
        # The bundle works on its own branch: that is what makes a later commit
        # on main a base the bundle has never seen (w62's defect).
        _git("checkout", "-q", "-b", "bundle", cwd=self.wt)
        self.base = "origin/main"
        self.land_test_state(monkeypatch)

    def change(self, rel: str, text: str) -> None:
        p = self.wt / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text)

    def commit(self, msg: str = "the bundle's change") -> str:
        _git("add", "-A", cwd=self.wt)
        _git("commit", "-qm", msg, cwd=self.wt)
        return _git("rev-parse", "HEAD", cwd=self.wt).stdout.strip()

    def advance_main(self, rel: str, text: str) -> None:
        """A newer commit on CURRENT main -- the base the bundle never saw."""
        _git("checkout", "-q", "main", cwd=self.wt)
        p = self.wt / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text)
        _git("add", "-A", cwd=self.wt)
        _git("commit", "-qm", "main moves on", cwd=self.wt)
        _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=self.wt)
        _git("push", "-q", "origin", "main", cwd=self.wt)
        _git("checkout", "-q", "bundle", cwd=self.wt)

    def land_test_state(self, monkeypatch) -> None:
        run = self.root / RUN
        run.mkdir(exist_ok=True)
        (run / "state.json").write_text(json.dumps({"agents": {TID: {
            "worktree": str(self.wt), "branch": "main",
            "log": str(self.root / "member.log"),
            # No live process: the member's session has ended, which is when
            # the stage acts on it. `wave.alive(0)` is TRUE (0 is the caller's
            # own process group to os.kill), so the fixture says so directly.
            "pid": 1, "resumes": 0,
            "task": {"id": TID, "base": self.base}}}}))
        (run / "tasks.json").write_text(json.dumps(
            [{"id": TID, "base": self.base}]))
        (self.root / "member.log").write_text('{"type": "result", "stop_reason": "end_turn"}\n')
        monkeypatch.setattr(wave, "root", lambda: self.root)
        monkeypatch.setattr(wave, "_state_path", lambda r: self.root / r / "state.json")
        monkeypatch.setattr(wave, "alive", lambda pid: False)


@pytest.fixture
def inline_duty(monkeypatch):
    """A land-test STARTER that runs the duty now, as the detached process would.

    The product starts the duty detached (P8) and the next tick polls it. A
    test cannot wait for a real child process, so this seam replaces ONLY the
    start: it calls the same ``landcheck.main`` argv the child runs, in this
    process, and writes the pid marker/record the child writes. Everything the
    verdict depends on -- the base, the record keyed by HEAD, the read path --
    stays the product's.
    """
    def start(run, tid, wt, base):
        import delfin.agent.swarm.landcheck as lc
        code = lc.main(["--run", run, "--tid", tid,
                        "--worktree", str(wt), "--base", base])
        return {"id": tid, "did": "land-test started", "why": f"inline (exit {code})"}
    return start


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _land_test(capsys):
    """The product entry: `delfin-agent swarm wave land-test RUN MEMBER`."""
    ns = build_parser().parse_args(["swarm", "wave", "land-test", RUN, TID])
    code = cli_swarm.run_args(ns)
    out = capsys.readouterr()
    return code, out.out + out.err


def _real_pytest(python, tree, tests, *, tag, limit, **_):
    """REAL pytest on ``tree``, unshared from the product's cage.

    This is the seam ``landcheck._measure`` accepts for a test; the product
    never passes it (``run_caged`` does). It writes a JUnit report exactly as
    the caged runner does, reads it back with the product's own ``cases``, and
    therefore reports what pytest actually did -- not what a fake was told to
    say. Why unshared: this host's uid has no capabilities, so a new network
    namespace is refused and ``branch_cage`` cannot build a cage here (w131's
    measured finding).
    """
    report = Path(tree) / f".{tag}-report.xml"
    subprocess.run([python, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                    "-p", "no:randomly", f"--junitxml={report}", *[str(t) for t in tests]],
                   cwd=str(tree), capture_output=True, text=True, timeout=600)
    if not report.is_file():
        raise RuntimeError(f"{tag}: real pytest wrote no report")
    return landcheck.cases(report)


# -- the harness-runs-the-duty property, and the cage -------------------------


def test_the_verb_asks_the_cage_and_holds_when_it_is_unavailable(repo, capsys,
                                                                 monkeypatch):
    """Red on the base, for the named reason: there `land-test` does not exist
    (an unknown verb). Here it runs, reaches the cage, and -- on a host that
    cannot build one -- reports the measurement as NOT MADE instead of running
    the bundle's code uncaged.

    The property: a stage that could not measure must never read as a stage
    that found nothing (the two 2026-12-03 landers ran hand-picked selections
    after the cage refused, and both missed failures CI then showed).
    """
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 1\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()
    member_files.write_text(repo.wt, "scratch/landtest.json", '{"base": "origin/main"}\n',
                            make_dirs=True)
    calls = []
    real = land_mod.run_branch_code

    def spy(cmd, tree, **kw):
        # Reached, then refused inside branch_cage.run: that refusal is the
        # point. What must not happen is the command coming back with output.
        calls.append(str(tree))
        return real(cmd, tree, **kw)

    monkeypatch.setattr(land_mod, "run_branch_code", spy)
    monkeypatch.setattr(branch_cage, "_PROBE_OK", False)
    monkeypatch.setattr(branch_cage, "_PROBE_WHY",
                        "bwrap: loopback: Failed RTM_NEWADDR: Permission denied")
    code, out = _land_test(capsys)
    assert code == 1, out
    # Either refusal is a refusal: the consuming duty's own cage check fires
    # first here, and the self-check reports NOT MADE when it gets that far.
    assert "the code was not run" in out or "NOT MADE" in out, out
    assert "Failed RTM_NEWADDR" in out, out
    # Nothing ran: pytest never produced a verdict, and the one call the spy
    # saw is the refusal itself (branch_cage.run raises before any exec).
    assert "green on the branch" not in out, out
    assert "did not run" in out or "not run" in out, out
    assert len(calls) <= 1, calls


def test_the_stage_serves_the_request_and_writes_the_result_into_the_worktree(
        repo, monkeypatch, inline_duty):
    """The member asks (``scratch/landtest.json``), the STAGE runs the duty in
    its own process, writes the result through ``member_files`` and resumes the
    member. Nothing about the duty is the member's own call: its sandbox cannot
    build the cage (w131).

    Measured with the cage reported unavailable, so the run reaches the stage's
    real code path and stops exactly where the product stops.
    """
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 1\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    head = repo.commit()
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, '{"base": "origin/main"}\n',
                            make_dirs=True)
    monkeypatch.setattr(branch_cage, "_PROBE_OK", False)
    monkeypatch.setattr(branch_cage, "_PROBE_WHY", "no namespace here")
    resumed = []

    def fake_resume(run, tid, note="", **kw):
        resumed.append(note)
        return {"resumed": True}

    monkeypatch.setattr(wave, "resume", fake_resume)
    # P8: the stage STARTS the duty detached; the next pass serves its record.
    rows = stages.advance(RUN, start_land_test=inline_duty)
    assert rows, "the stage did nothing: the member was treated as running"
    row = [r for r in rows if r["id"] == TID][0]
    assert row["did"] == "land-test findings", row
    # The result is in the MEMBER's worktree, written by the stage.
    body = json.loads(member_files.read_text(repo.wt, landcheck.RESULT_REL))
    assert body["cage"]["available"] is False
    assert "no namespace here" in body["cage"]["why"]
    assert body["findings"], body
    # The stage marked the HEAD it measured, and resumed the lander with it.
    done = (repo.root / RUN / f"{TID}.landtest_done").read_text().strip()
    assert done == head, (done, head)
    assert resumed and "outside your cage" in resumed[0], resumed
    assert any("no namespace here" in line for line in body["findings"])


def test_a_branch_the_self_check_refuses_is_not_marked_final(repo, monkeypatch,
                                                             inline_duty):
    """The land stage does not mark the lander final while its result carries a
    finding: it measures again, and after the same blocking result repeats it
    HOLDS the member for a person instead of finalizing it.

    The input that would make this fail: a stage that trusts the member's
    ending -- the lander would be final with a red bundle, which is exactly what
    happened on 2026-12-03.
    """
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 1\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    head = repo.commit()
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, '{"base": "origin/main"}\n',
                            make_dirs=True)
    (repo.root / RUN / f"{TID}.realrun").write_text("")     # its runs are read
    member_files.write_text(repo.wt, landcheck.RESULT_REL, json.dumps(
        {"findings": ["not red on the base: tests/test_new.py::test_new"]}) + "\n",
        make_dirs=True)
    # The HARNESS's record for this HEAD -- never the member's copy (P1).
    landcheck.write_record(RUN, TID, {
        "head": head, "seconds": 1.0, "cage": {"available": True, "why": ""},
        "findings": ["not red on the base: tests/test_new.py::test_new"]})
    resumed = []
    monkeypatch.setattr(wave, "resume",
                        lambda run, tid, note="", **kw: (resumed.append(note),
                                                         {"resumed": True})[1])
    rows = stages.advance(RUN)
    assert rows, "the stage did nothing: the member was treated as running"
    row = [r for r in rows if r["id"] == TID][0]
    # Its real run is read, so the tick reaches the real-run branch -- and that
    # branch now HOLDS on the harness's record instead of marking it final.
    assert row["did"] == "self-check again", row
    assert resumed and "not red on the base" in resumed[0], resumed
    assert not (repo.root / RUN / f"{TID}.final").exists()
    # Ending again on the unchanged HEAD: the duty is not re-run on a measured
    # HEAD, and the HOLD is what ends the loop -- every final mark goes through
    # it, so the lander never reaches final on a record that carries findings.
    for _ in range(stages.MAX_RESUMES + 3):
        (repo.root / RUN / f"{TID}.realrun").write_text("")
        rows = stages.advance(RUN)
    row = [r for r in rows if r["id"] == TID][0]
    assert row["did"] == "held on its self-check", row
    assert not (repo.root / RUN / f"{TID}.final").exists(), "held, not finalized"


# -- the three defects, on a synthetic bundle ---------------------------------


def test_a_failure_only_the_bundle_has_merged_with_main_is_yours(repo):
    """(a) A change is green on its stale base and red merged with a NEWER main.

    The bundle edits ``delfin/mod.py`` and tests ``decide``; main moves on and
    changes what ``decide`` receives. On the stale base the bundle is green; on
    the merged tree the bundle's own test fails, and main's tree does not have
    that test. The verdict has to be ``yours``.
    """
    # The bundle adds a function that reads main's constant, and a test for it.
    # Main later changes that constant on a line the bundle never touched, so
    # the three-way merge is CLEAN and the damage shows only on the MERGED tree
    # -- the case a stale-base comparison cannot see (w62).
    repo.change("delfin/extra.py",
                "from delfin.mod import VALUE\n\n\ndef doubled():\n"
                "    return VALUE * 2\n")
    repo.change("tests/test_new.py",
                "from delfin.extra import doubled\n\n"
                "def test_doubled_is_two():\n    assert doubled() == 2\n")
    repo.commit()
    repo.advance_main("delfin/mod.py", "VALUE = 2\n")
    # The cage verdict is passed explicitly: this host HAS no usable cage, and
    # the run below must measure with real pytest instead of reporting NOT MADE.
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""))
    assert result["merged"]["ok"], result["merged"]
    assert result["own"], result
    assert any("test_doubled_is_two" in n for n in result["own"]), result["own"]
    assert any("merged with current main" in f for f in result["findings"]), \
        result["findings"]
    # The control: the failure is in NEITHER the base's cases nor the
    # pre-existing set -- main alone does not run this test at all, so the only
    # thing that can be red is the bundle merged with main.
    assert not any("test_doubled_is_two" in n for n in result["pre_existing"])


def test_a_new_test_that_passes_on_main_is_not_red_on_the_base(repo):
    """(b) w67's defect: a test the bundle ADDS that was never red.

    The bundle adds a test asserting behaviour main already has. It passes on
    main (with main's product code and the bundle's test file), so it measured
    nothing -- reported as ``not red on the base`` with its node id, which is
    what stops a landing unless PR.md carries a one-line reason.
    """
    repo.change("delfin/mod.py",
                "def decide(value):\n    return value\n\n\ndef other():\n    return 1\n")
    repo.change("tests/test_never_red.py",
                "from delfin.mod import decide\n\n"
                "def test_decide_returns_its_input():\n    assert decide(3) == 3\n"
                "\n\ndef test_the_new_other_returns_one():\n    assert other() == 1\n")
    repo.commit()
    # The cage verdict is passed explicitly: this host HAS no usable cage, and
    # the run below must measure with real pytest instead of reporting NOT MADE.
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""))
    ids = [n["test"] for n in result["not_red"]]
    assert "tests/test_never_red.py::test_decide_returns_its_input" in ids, ids
    assert any("not red on the base" in f for f in result["findings"]), result["findings"]
    # The negative control: a test that IS red on main is not reported.
    assert "tests/test_never_red.py::test_other_is_one" not in ids, ids


def test_a_clean_bundle_has_no_findings_and_the_stage_proceeds(repo, monkeypatch,
                                                          inline_duty):
    """(c) A bundle whose new test is red on main and whose mutants are killed:
    no findings, ``ok`` true, and the stage marks the lander final.

    Every assertion here would fail on a version that reported a finding for
    any bundle (the failure mode of a gate nobody can pass).
    """
    repo.change("delfin/mod.py",
                "def decide(value):\n"
                "    if value > 1:\n"
                "        return value + 1\n"
                "    return value * 100\n")
    repo.change("tests/test_new.py",
                "from delfin.mod import decide\n\n"
                "def test_decide_adds_one_above_one():\n"
                "    assert decide(2) == 3\n\n\n"
                "def test_decide_multiplies_below_two():\n"
                "    assert decide(1) == 100\n")
    repo.commit()
    # The cage verdict is passed explicitly: this host HAS no usable cage, and
    # the run below must measure with real pytest instead of reporting NOT MADE.
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""))
    assert result["merged"]["ok"], result["merged"]
    assert not result["own"], result["own"]
    assert not result["not_red"], result["not_red"]
    assert result["mutants_chosen"] >= 1, result
    assert not [m for m in result["survived"] if m["blocking"]], result["survived"]
    assert result["findings"] == [], result["findings"]
    assert result["ok"] is True, result

    # And the stage lets it through -- on ITS record for this HEAD (P1/P2).
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, '{"base": "origin/main"}\n',
                            make_dirs=True)
    head = land_mod.git(["rev-parse", "HEAD"], repo.wt).stdout.strip()
    landcheck.write_record(RUN, TID, {"head": head, "seconds": 1.0, "findings": [],
                                      "cage": {"available": True, "why": ""}})
    (repo.root / RUN / f"{TID}.realrun").write_text("")
    rows = stages.advance(RUN)
    assert rows, "the stage did nothing: the member was treated as running"
    row = [r for r in rows if r["id"] == TID][0]
    assert row["did"] == "final", row
    assert (repo.root / RUN / f"{TID}.final").exists()


# -- the mutation gate and the drift check, unit level ------------------------


def test_a_security_relevant_surviving_mutant_blocks_and_an_ordinary_one_does_not(
        tmp_path, monkeypatch):
    """The mutant that no added test kills is reported with file:line; on a
    module in ``SECURITY_RELEVANT_MODULES`` it BLOCKS, off it it is a line in
    PR.md. The input that fails it: a mutant list where every survivor blocks
    (then the ordinary case is wrong) or none does (then the security case is).
    """
    import delfin.agent.swarm as pkg
    security = str(Path(pkg.__file__).parent / "sandbox.py")
    assert security.startswith(str(tmp_path)) is False
    assert "delfin/agent/sandbox.py" in landcheck.SECURITY_RELEVANT_MODULES
    assert landcheck._security_relevant("delfin/agent/sandbox.py")
    assert landcheck._security_relevant("delfin/agent/swarm/branch_cage.py")
    # The module whose hand-made mutants survived PR #1016's own tests.
    assert landcheck._security_relevant("delfin/agent/swarm/admission.py")
    assert not landcheck._security_relevant("delfin/agent/swarm/compose.py")
    blocking = landcheck.blocking_findings({
        "survived": [{"file": "delfin/agent/sandbox.py", "line": 12,
                      "kind": "negate_condition", "blocking": True}]})
    assert blocking and "security-relevant mutant survived" in blocking[0]
    admitting = landcheck.blocking_findings({
        "survived": [{"file": "delfin/agent/swarm/admission.py", "line": 84,
                      "kind": "drop_constant_element", "blocking": True}]})
    assert admitting and "security-relevant mutant survived" in admitting[0]
    ordinary = landcheck.blocking_findings({
        "survived": [{"file": "delfin/agent/swarm/compose.py", "line": 12,
                      "kind": "negate_condition", "blocking": False}],
        "tests": ["tests/test_x.py"], "cage": {"available": True}})
    assert ordinary == [], ordinary


def test_the_mutant_selection_is_bounded_sorted_and_applies(repo):
    """At most ``MAX_MUTANTS``, sorted by (file, line, column, kind), and every
    chosen mutant applies to the file it names -- a mutation recorded at one
    place and applied at another would report the wrong defect.

    The input that fails the sort assertion: any run whose list is not ordered;
    the one that fails ``applies``: a span recorded from a node's (line, column)
    and re-derived where a longer expression holds the same token.
    """
    body = ["def decide(value, other):",
            "    if value <= 1 and other > 2:",
            "        return True",
            "    if value:",
            "        raise ValueError('no')",
            "    return value <= other"]
    repo.change("delfin/mod.py", "\n".join(body) + "\n")
    repo.change("delfin/safe.py",
                'LIMIT = 1\nDIRS = ("a/", "b/", "c/")\n\n\n'
                "def allowed(p):\n    return p in DIRS\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()
    got = landcheck.mutants(repo.wt, repo.base)
    assert 0 < len(got) <= landcheck.MAX_MUTANTS, len(got)
    keys = [(m["file"], m["line"], m["column"], m["kind"]) for m in got]
    assert keys == sorted(keys), keys
    data = {}
    for m in got:
        data.setdefault(m["file"], landcheck._source(repo.wt, m["file"]))
    for m in got:
        mutated = landcheck.apply_mutation(data[m["file"]], m)
        assert mutated != data[m["file"]], m
        assert m["new"] or m["kind"] == "drop_constant_element", m
    kinds = {m["kind"] for m in got}
    assert "negate_condition" in kinds and "swap_operator" in kinds, kinds
    assert "drop_constant_element" in kinds, kinds
    # The membership element dropped is the LAST one, so the mutant is the one
    # reported: "c/" from DIRS.
    dropped = [m for m in got if m["kind"] == "drop_constant_element"]
    assert any('"c/"' in m["old"] for m in dropped), dropped


def test_two_runs_choose_the_same_mutants(repo):
    """Determinism (the package's P5): the same bundle gives the same mutants."""
    repo.change("delfin/mod.py",
                "def decide(v):\n    if v:\n        return True\n    return False\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()
    first = landcheck.mutants(repo.wt, repo.base)
    second = landcheck.mutants(repo.wt, repo.base)
    assert first == second
    assert json.dumps(first, sort_keys=True) == json.dumps(second, sort_keys=True)


def test_one_inserted_blank_line_pins_line_numbers_and_is_reported(repo):
    """PR #1015's defect: a test that reads a file by LINE NUMBER breaks when
    one blank line is inserted above it. It is reported as ``pins lines`` with
    the test id and blocks the landing.

    The negative control (the same bundle without the pinning test) is the
    ``clean bundle`` test above: no drift finding there.
    """
    repo.change("delfin/mod.py",
                "def decide(value):\n    return value + 1\n")
    repo.change("tests/test_new.py",
                "from pathlib import Path\n\n"
                "def test_the_first_line_of_the_module():\n"
                "    text = Path('delfin/mod.py').read_text().splitlines()\n"
                "    assert text[0].startswith('def decide')\n\n\n"
                "def test_decide():\n"
                "    from delfin.mod import decide\n"
                "    assert decide(1) == 2\n")
    repo.commit()
    # The cage verdict is passed explicitly: this host HAS no usable cage, and
    # the run below must measure with real pytest instead of reporting NOT MADE.
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""))
    pins = [p["test"] for p in result["pins_lines"]]
    assert any("test_the_first_line_of_the_module" in t for t in pins), (pins, result)
    assert any("pins lines" in f for f in result["findings"]), result["findings"]


def test_the_drift_selection_covers_core_files_and_exempts_the_ledger():
    """The five core files are always in the drift set, and the ONE ledger
    fixture that is a line anchor by design is exempt -- by name, and the list
    is pinned here so it cannot quietly grow."""
    assert landcheck.CORE_FILES == (
        "delfin/agent/api_client.py", "delfin/agent/engine.py",
        "delfin/agent/cli.py", "delfin/agent/repl.py",
        "delfin/agent/subagents.py")
    assert landcheck.LEDGER_ANCHORS == ("tests/fixtures/unmounted_capabilities.txt",)


def test_the_drift_set_is_the_bundles_files_plus_the_core_files(tmp_path):
    """On a planted tree: a changed ``.py`` under ``delfin/`` and each of the
    five core files come out; the exempt fixture does not."""
    wt = tmp_path / "r"
    (wt / "delfin" / "agent").mkdir(parents=True)
    (wt / "tests" / "fixtures").mkdir(parents=True)
    _git("init", "-q", "-b", "main", cwd=wt)
    (wt / "a.py").write_text("X = 1\n")
    _git("add", "-A", cwd=wt)
    _git("-c", "user.email=p@e", "-c", "user.name=p", "commit", "-qm", "b", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    (wt / "delfin" / "agent" / "repl.py").write_text("Y = 2\n")
    (wt / "delfin" / "new.py").write_text("Z = 3\n")
    (wt / "tests" / "fixtures" / "unmounted_capabilities.txt").write_text("1\n")
    _git("add", "-A", cwd=wt)
    _git("-c", "user.email=p@e", "-c", "user.name=p", "commit", "-qm", "c", cwd=wt)
    got = landcheck.drift_files(wt, "origin/main")
    assert "delfin/new.py" in got, got
    assert "delfin/agent/repl.py" in got, got
    # The core files are added to the set only when the tree HAS them (the real
    # repository does); here only the one planted core file is present.
    assert "delfin/agent/repl.py" in got and "delfin/agent/engine.py" not in got, got
    assert "tests/fixtures/unmounted_capabilities.txt" not in got, got
    assert got == sorted(got)


# -- the merge against current main -------------------------------------------


def test_a_bundle_that_conflicts_with_current_main_reports_the_files(repo):
    """A conflict with current main is a FINDING with its files, not a silent
    stale base: the bundle is unmeasured until it merges, and the stage says so.
    """
    repo.change("delfin/mod.py", "def decide(value):\n    return 'bundle'\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()
    repo.advance_main("delfin/mod.py", "def decide(value):\n    return 'main'\n")
    merged = landcheck.merged_tree(repo.wt, repo.base)
    assert merged["ok"] is False, merged
    assert merged["conflicts"] == ["delfin/mod.py"], merged
    findings = landcheck.blocking_findings({"merged": merged})
    assert findings and "delfin/mod.py" in findings[0], findings


def test_the_base_is_fetched_so_current_main_means_current(repo):
    """CURRENT main is fetched per land, not as of the wave's start.

    ``origin/main`` is a remote-tracking ref and the wave fetches it once, when
    it starts (``wave.refresh_harness``); a lander that runs a day later
    otherwise merges main as it was then -- the stale-base comparison w62 was
    refused for, inside the check meant to replace it.

    Failing input: a merge that reads the local ref without fetching. Before
    the fix the merged tree is the OLD main's and carries no ``refreshed``.
    """
    # A real remote to fetch from: the bundle's repository pushed to a bare
    # copy, so `git fetch origin` has somewhere to go.
    origin = repo.root / "origin.git"
    _git("init", "-q", "--bare", str(origin), cwd=repo.root)
    _git("remote", "set-url", "origin", str(origin), cwd=repo.wt)
    _git("push", "-q", "origin", "main", cwd=repo.wt)

    repo.change("delfin/mod.py", "def decide(value):\n    return value + 1\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()

    stale = _git("rev-parse", "refs/remotes/origin/main", cwd=repo.wt).stdout.strip()

    # main moves on IN THE REMOTE, after the bundle last fetched -- pushed from
    # another clone, so this repository's tracking ref is NOT touched. That is
    # exactly the window between a wave's start and its lander.
    other = repo.root / "other"
    _git("clone", "-q", str(origin), str(other), cwd=repo.root)
    # Start from the remote's main, so the new commit EXTENDS that history and
    # the push is a fast-forward. (`-B main` here would start an unborn branch
    # whose commit is a root, and the push would be refused.)
    _git("checkout", "-q", "origin/main", cwd=other)
    (other / "delfin").mkdir(exist_ok=True)
    (other / "delfin" / "moved_on.py").write_text("MOVED = 1\n")
    _git("add", "-A", cwd=other)
    _git("commit", "-qm", "main moved on", cwd=other)
    _git("push", "-q", "origin", "HEAD:main", cwd=other)
    assert _git("rev-parse", "refs/remotes/origin/main",
                cwd=repo.wt).stdout.strip() == stale

    refreshed = landcheck.refresh_base(repo.wt, repo.base)
    assert refreshed["ok"], refreshed
    assert refreshed["before"] == stale, refreshed
    assert refreshed["after"] != stale, refreshed
    assert refreshed["after"] == _git("rev-parse", "refs/remotes/origin/main",
                                      cwd=repo.wt).stdout.strip()

    merged = landcheck.merged_tree(repo.wt, repo.base)
    assert merged["ok"], merged
    assert merged["refreshed"]["ok"], merged
    # The merged tree carries main's NEW file: that is what "current" means.
    tree = _git("ls-tree", "-r", "--name-only", merged["tree"], cwd=repo.wt).stdout
    assert "delfin/moved_on.py" in tree, tree


def test_an_unreachable_remote_is_reported_and_never_called_current(repo):
    """A ref nobody could refresh is not reported as current.

    Failing input: a fetch whose failure is swallowed. ``ok`` is False and the
    sentence says the ref is as of the last fetch, so "merged with current
    main" is never printed for a ref nobody refreshed.
    """
    _git("remote", "set-url", "origin", str(repo.root / "nowhere.git"), cwd=repo.wt)
    refreshed = landcheck.refresh_base(repo.wt, repo.base)
    assert refreshed["ok"] is False, refreshed
    assert "as of the last fetch" in refreshed["why"], refreshed
    merged = landcheck.merged_tree(repo.wt, repo.base)
    assert merged["ok"], merged
    assert merged["refreshed"]["ok"] is False, merged


def test_the_merge_never_touches_the_bundles_own_branch(repo):
    """The merged tree is a git OBJECT: the branch, its index and its worktree
    are untouched, which is why the comparison can run on the current main
    without the bundle being rewritten (and without a merge commit)."""
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 1\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    head = repo.commit()
    before_state = (repo.wt / "delfin" / "mod.py").read_text()
    repo.advance_main("delfin/other.py", "OTHER = 1\n")
    # After main moved on and the branch was checked out again, this is the
    # state the merge must leave alone.
    before_status = land_mod.git(["status", "--porcelain"], repo.wt).stdout
    assert land_mod.git(["rev-parse", "HEAD"], repo.wt).stdout.strip() == head
    merged = landcheck.merged_tree(repo.wt, repo.base)
    assert merged["ok"], merged
    assert len(merged["tree"]) == 40
    assert land_mod.git(["rev-parse", "HEAD"], repo.wt).stdout.strip() == head
    assert (repo.wt / "delfin" / "mod.py").read_text() == before_state
    assert land_mod.git(["status", "--porcelain"], repo.wt).stdout == before_status
    assert not (repo.wt / ".git" / "MERGE_HEAD").exists()


def test_a_file_main_cannot_collect_is_not_blamed_on_the_bundle(repo):
    """A test main cannot even COLLECT is not 'yours' -- the false-blame direction.

    main is itself broken in an existing consumer: the module raises at import,
    and pytest then ABORTS THE WHOLE RUN ("Interrupted: 1 error during
    collection"), so the control report has one module-level error and NO
    per-test verdict at all -- measured, not assumed. Read naively ("not failed
    on the base" = "did not fail on the base"), every merged-side failure
    becomes a blocking "fails only once merged with current main" against a
    bundle that touched nothing there.

    Failing input: `own` = every merged-side failure the control has no case
    for. The duty must blame nobody when the control gave no per-test verdict.
    """
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 5\n")
    repo.change("tests/test_new.py",
                "from delfin.mod import decide\n\n"
                "def test_decide_adds_five():\n    assert decide(1) == 7\n")
    repo.commit()
    # main moves on and BREAKS its own existing consumer at import time.
    repo.advance_main("tests/test_old.py",
                      "raise RuntimeError('main cannot import this module')\n\n\n"
                      "def test_old_asserts_something_false():\n    assert False\n")
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""))
    # The control produced no per-test verdict for the existing consumer: the
    # only thing it could say is that main's own file is broken.
    assert result["control_tests"], result["control_tests"]
    # Nothing in that file is blamed on the bundle -- main broke it.
    blamed = [n for n in result["own"] if "test_old" in n]
    assert not blamed, (
        "main's own collection error was blamed on the bundle: "
        f"{blamed} (unmeasured_on_base={result.get('unmeasured_on_base')})")


def test_a_test_skipped_on_the_base_is_not_a_pass_there(repo):
    """A test SKIPPED on main never ran, so it is not evidence of anything.

    A module-level `pytest.skip` is a shape 12+ test files here already use. It
    must be reported as "not red on the base" -- it is not red because it did
    not run -- and the finding must SAY it was skipped, so a person reading it
    does not conclude the test passed on main.

    Failing input: a `cases()` that folds `<skipped/>` into "ok" and a finding
    that prints the bare id.
    """
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 3\n")
    repo.change("tests/test_new.py",
                "import pytest\n\n"
                "pytest.skip('not wired yet', allow_module_level=True)\n\n\n"
                "def test_decide_adds_three():\n    assert decide(1) == 4\n")
    repo.commit()
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""))
    entries = [e for e in result["not_red"] if "test_decide_adds_three" in e["test"]]
    assert entries, result["not_red"]
    assert entries[0].get("state") == "skip", entries
    findings = [f for f in result["findings"] if "test_decide_adds_three" in f]
    assert findings and "SKIPPED" in findings[0], findings


def test_a_reason_in_pr_md_explains_a_not_red_test_and_nothing_else_does(repo):
    """Item 2's escape hatch: a stated reason, for THAT test, in PR.md.

    "allowed only with a one-line reason in PR.md" -- so the reason is read from
    the lander's own pull-request text and must NAME the test. A blanket
    sentence explains no particular test and does not lift the finding.

    Failing input: a reason matched by substring over the whole file, or a
    reason that never reaches `blocking_findings`.
    """
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 4\n")
    repo.change("tests/test_new.py",
                "from delfin.mod import decide\n\n"
                "def test_decide_is_its_input():\n    assert decide(1) == 1\n")
    repo.commit()
    # The reason is present, but it does not name the test: no help.
    repo.change("scratch/PR.md", "# Bundle\n\nAll new tests pin existing behaviour.\n")
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""))
    node = [e for e in result["not_red"] if "test_decide_is_its_input" in e["test"]]
    assert node, result["not_red"]
    assert node[0]["reason"] == "", node
    assert any("not red on the base" in f for f in result["findings"]), result["findings"]

    # Now the reason NAMES it, and the task's own words are used: it pins
    # existing behaviour, so a green-on-main test is legitimate.
    repo.change("scratch/PR.md",
                "# Bundle\n\n- tests/test_new.py::test_decide_is_its_input: "
                "pins a behaviour main already has\n")
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""))
    node = [e for e in result["not_red"] if "test_decide_is_its_input" in e["test"]]
    assert node[0]["reason"].startswith("pins a behaviour"), node
    assert not [f for f in result["findings"] if "not red on the base" in f], \
        result["findings"]


def test_a_product_change_with_no_added_test_is_not_a_clean_mutant_run(repo):
    """`0 survived` must never be printed when no mutant was ever APPLIED.

    A bundle that changes a security-relevant module's decisions and adds no
    test function leaves the mutation gate with nothing to judge it by.
    Reporting an empty survivor list then reads as "every mutant was killed",
    which is the opposite of what happened: none was tried.

    Failing input: a gate that reports only the survivors it found.
    """
    repo.change("delfin/safe.py",
                "LIMIT = 1\n\n\ndef allowed(n):\n    if n < LIMIT:\n"
                "        return True\n    return False\n")
    repo.commit()
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""))
    assert result["mutants_chosen"], result
    assert result["mutants_applied"] == 0, result
    assert any("mutation gate measured nothing" in f
               for f in result["findings"]), result["findings"]
    assert result["ok"] is False, result


def test_a_test_the_base_does_not_have_is_not_blamed_on_the_bundle(repo):
    """The CONTROL must not be handed a test file main does not have.

    Measured on the first replay of origin/land/w67: pytest was given the
    bundle's three new test files while running on main's tree, exited on "file
    not found" before running anything, and the empty base report made every
    merged-side failure look like "yours".

    Two properties here, and the second is what proves the control really ran:
    a test file the base lacks is left out of the control (``control_missing``),
    and a failure that main has TOO is reported ``pre_existing`` -- not
    ``yours``. The input that fails the second: a base control that never
    executed, whose empty report classifies every failure as the bundle's.
    """
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 2\n")
    repo.change("tests/test_new.py",
                "from delfin.mod import decide\n\n"
                "def test_decide_adds_two():\n    assert decide(1) == 3\n")
    repo.commit()
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""))
    assert "tests/test_new.py" in result["tests"], result["tests"]
    # The base does not have the added file, so the control is not given it...
    assert "tests/test_new.py" in result["control_missing"], result["control_missing"]
    assert "tests/test_new.py" not in result["control_tests"]
    # ...but it DOES run the existing consumer, and its red is pre-existing.
    assert "tests/test_old.py" in result["control_tests"], result["control_tests"]
    assert any("test_old_asserts_something_false" in n
               for n in result["pre_existing"]), (result["pre_existing"],
                                                  result["own"])
    assert not result["own"], result["own"]


def test_the_merged_worktree_carries_main_and_the_bundle_and_has_git(repo):
    """The tree handed to pytest is main AND the bundle, checked out as a real
    WORKTREE (a ``git archive`` has no ``.git``, and the repository's own
    invariant suites then answer differently from CI -- measured on the first
    replay of origin/land/w112, where an archive-side ``git ls-files`` came back
    empty and the difference was reported as the bundle's failure)."""
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 1\n")
    repo.commit()
    repo.advance_main("delfin/from_main.py", "FROM_MAIN = 1\n")
    merged = landcheck.merged_tree(repo.wt, repo.base)
    import tempfile
    dest = Path(tempfile.mkdtemp(prefix="delfin-lsc-test-")) / "wt"
    try:
        landcheck.worktree_of_tree(repo.wt, merged["tree"], dest)
        assert (dest / "delfin" / "from_main.py").is_file(), "main's file is missing"
        assert "+ 1" in (dest / "delfin" / "mod.py").read_text(), \
            "the bundle's change is missing"
        # A real worktree: git answers in it, which an archive cannot.
        assert (dest / ".git").exists(), "the merged tree has no .git"
        files = land_mod.git(["ls-files", "delfin/mod.py"], dest).stdout
        assert "delfin/mod.py" in files, files
    finally:
        landcheck.drop_worktree(repo.wt, dest)
        branch_cage.remove_tree(dest)


def test_the_merged_worktree_stands_on_main_and_the_bundle(repo):
    """The merged commit has main and the bundle as parents, so a test that
    reads the history sees the history the merge will have on main. As a root
    commit it saw one commit, and a history sweep failed on the merged side
    only: ``assert 1 >= 15``, 29 landers held in one night (2026-12-07)."""
    repo.change("delfin/mod.py", "def decide(value):\n    return value + 1\n")
    repo.commit()
    repo.advance_main("delfin/from_main.py", "FROM_MAIN = 1\n")
    merged = landcheck.merged_tree(repo.wt, repo.base)
    head = land_mod.git(["rev-parse", "HEAD"], repo.wt).stdout.strip()
    result = {"merged": merged, "base_sha": merged["base_sha"], "head": head}
    import tempfile
    dest = Path(tempfile.mkdtemp(prefix="delfin-lsc-test-")) / "wt"
    try:
        landcheck.worktree_of_tree(repo.wt, merged["tree"], dest,
                                   landcheck._merged_parents(result))
        parents = land_mod.git(["rev-list", "--parents", "-n", "1", "HEAD"],
                               dest).stdout.split()[1:]
        assert parents == [merged["base_sha"], head], parents
        # main's history is reachable from the merged commit
        log = land_mod.git(["log", "--format=%H"], dest).stdout.split()
        assert merged["base_sha"] in log and head in log and len(log) > 2, log
    finally:
        landcheck.drop_worktree(repo.wt, dest)
        branch_cage.remove_tree(dest)


# -- the product keeps its promises ------------------------------------------


def test_the_verb_still_parses_and_reaches_the_duty():
    """Control: the route is the same one the lander's brief names, and
    ``--no-selfcheck`` is a real switch (an unknown option would exit 2)."""
    ns = build_parser().parse_args(["swarm", "wave", "land-test", RUN, TID,
                                    "--base", "origin/main"])
    assert ns.member == TID and ns.base == "origin/main"
    assert ns.no_selfcheck is False
    ns2 = build_parser().parse_args(["swarm", "wave", "land-test", RUN, TID,
                                     "--no-selfcheck"])
    assert ns2.no_selfcheck is True


def test_the_composed_lander_brief_tells_the_lander_to_ask(repo):
    """The brief is product text: it names the request file and says the tests
    are the stage's, because a lander that runs its own selection is the lander
    that missed the failures of 2026-12-03."""
    from delfin.agent.swarm import compose
    tasks = compose.compose(
        RUN, [{"id": "pkg", "title": "a package", "body": "do the thing"}],
        arms=[{"model": "m-e"}],
        integrator={"model": "m-a"}, lander={"model": "m-b"},
        reviewer={"model": "m-c"}, fixer={"model": "m-d"},
        base="origin/main", stages=["integrate", "land"],
        quorum=1, quorum_wait_s=1, arm_refs={})
    brief = [t for t in tasks if t["id"] == "zz-land"][0]["brief"]
    assert "scratch/landtest.json" in brief, brief[:400]
    assert "do not run tests yourself" in brief.lower() or \
        "ASK for the land stage" in brief, brief[:600]
    assert "MERGED WITH" in brief, brief[:800]
    assert "mutation" in brief, brief[:800]


def test_the_control_is_granted_no_less_time_than_its_pair_consumed(repo,
                                                                  monkeypatch):
    """The pair runs ONE selection, so the second side must get what the first took.

    Measured on a real bundle: the merged side used 1857.5 s and the control was
    granted 1417.0 s, and the control did not finish -- ``RuntimeError: base: the
    run did not finish within its 1417 s``, no verdict, not green. Both sides run
    the same selection, so a share taken from the time left AFTER the first side
    ran cannot be symmetric: ``0.4`` of what remains is strictly less than the
    first side spent, and ``0.4`` twice caps the pair at 64 % of the budget, so
    part of the cap can never be spent at all.

    The assertion is the property, not a number: the control's grant must not be
    below its pair's grant. It is read from the seam's own ``limit`` argument, so
    no wall-clock time is involved and the test passes on any machine.
    """
    repo.change("delfin/mod.py",
                "def decide(value):\n    return value\n\n\ndef other():\n    return 1\n")
    repo.change("tests/test_new.py",
                "from delfin.mod import decide\n\n"
                "def test_decide_returns_its_input():\n    assert decide(3) == 3\n")
    repo.commit()

    granted: list[tuple[str, float]] = []
    # A clock the test drives: the merged side "costs" 1857.5 s of the cap, the
    # figure the real bundle actually spent. `left()` is `cap - elapsed`
    # (landcheck.py:1411), so the control's grant is what the code gives a side
    # that starts after its pair has already run.
    now = [1000.0]
    # `time` is imported inside the functions (landcheck.py:1089, :1404), so the
    # module attribute is what both of them read.
    monkeypatch.setattr(time, "monotonic", lambda: now[0])

    def fake_pytest(python, tree, tests, *, tag, limit, **_):
        granted.append((tag, float(limit)))
        now[0] += 1857.5 if tag == "merged" else 0.0
        return {}

    landcheck.run(repo.wt, repo.base, caged_pytest=fake_pytest, cage=(True, ""),
                  budget_s=5400.0)

    by_tag = dict(granted)
    assert "merged" in by_tag and "base" in by_tag, granted
    assert by_tag["base"] >= by_tag["merged"], (
        "the control was granted %.1f s while its pair was granted %.1f s; the "
        "pair runs the same selection, so a share computed from the time left "
        "after the first side starves the second"
        % (by_tag["base"], by_tag["merged"]))
    # And the fix must not pay for the control by starving step (3): the two
    # shares together have to leave the rest of the cap for the added tests.
    assert by_tag["merged"] + by_tag["base"] < 5400.0 * 0.95, (
        "the two sides were granted %.1f s of a 5400 s cap, leaving too little "
        "for the added-tests step" % (by_tag["merged"] + by_tag["base"]))
