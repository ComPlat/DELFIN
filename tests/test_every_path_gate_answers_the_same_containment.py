"""Path containment answers the same at every gate, and fails closed.

Nine gates each carried a hand-rolled copy of "is this path inside that
root"; they now call ``delfin.common.paths.is_within``. A move that changes
an answer at a security-relevant gate is a regression, and a copy that
crashes where it should refuse is a bug. These tests drive the REAL product
entry points (the gate classifiers, the verifier, the timeline, the plugin
validator, the recalc planner) over the four inputs every containment check
is asked about — the root itself, a ``..`` escape, a symlink pointing out,
and a symlink loop — and pin the answer:

* root equality counts as INSIDE, except at the write-target gate, whose
  rule is strictly inside (the workspace root is not a write target);
* a symlink pointing out of the tree is OUTSIDE everywhere;
* a symlink loop is OUTSIDE wherever inside grants something, on every
  Python 3.10-3.14 (3.13+ ``Path.resolve()`` no longer raises on a loop and
  read it as inside until the owner followed the links itself). Red on the
  base: four copies let ``Path.resolve()``'s
  ``RuntimeError`` crash the caller (the recalc planner, the caged runner
  gate, the reviewer verifier, the swarm timeline), the shell reachability
  face read the loop as inside through ``realpath``, and the write-target
  gate raised a RuntimeError through the classifier's uncaught path. The
  one gate where inside REFUSES (the audit-log owner guard) keeps an
  unresolvable path inside, so it stays refused;
* a relative path is anchored at the workspace, never at the process cwd —
  the answer must not depend on where the interpreter happens to stand.

The control cases (real paths in, real paths out) pass on the base too and
are marked as such; the loop cases are the red-on-main ones, each naming
the copy whose behavior it pins.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

from delfin.common.paths import is_within


# ---------------------------------------------------------------------------
# the owner itself: every documented answer, both flag settings
# ---------------------------------------------------------------------------

@pytest.fixture()
def tree(tmp_path):
    """A root with a real child, an escaping link, and a self-loop link."""
    root = tmp_path / "root"
    (root / "sub").mkdir(parents=True)
    (root / "file.txt").write_text("x\n", encoding="utf-8")
    outside = tmp_path / "outside"
    outside.mkdir()
    os.symlink(str(outside), str(root / "escape"))
    os.symlink(str(root / "loop"), str(root / "loop"))  # loop onto itself
    os.symlink("loop", str(root / "a2b"))               # two-node loop
    os.symlink("a2b", str(root / "b2a"))
    return {"root": root, "outside": outside, "tmp": tmp_path}


class TestOwner:
    def test_the_root_itself_is_inside(self, tree):
        assert is_within(tree["root"], tree["root"]) is True

    def test_a_child_is_inside(self, tree):
        assert is_within(tree["root"] / "sub", tree["root"]) is True
        assert is_within(str(tree["root"] / "file.txt"), str(tree["root"])) is True

    def test_the_parent_is_outside(self, tree):
        assert is_within(tree["tmp"], tree["root"]) is False

    def test_a_sibling_with_the_same_prefix_is_outside(self, tree):
        trap = Path(str(tree["root"]) + "SIBLING")
        trap.mkdir()
        assert is_within(trap, tree["root"]) is False

    def test_dotdot_inside_the_tree_is_inside(self, tree):
        assert is_within(tree["root"] / "sub" / "..", tree["root"]) is True

    def test_dotdot_out_of_the_tree_is_outside(self, tree):
        assert is_within(tree["root"] / "sub" / ".." / "..", tree["root"]) is False

    def test_a_symlink_pointing_out_is_outside(self, tree):
        assert is_within(tree["root"] / "escape", tree["root"]) is False

    def test_a_link_loop_is_outside_not_a_crash(self, tree):
        # The same answer on every Python: 3.10-3.12 resolve() raises on a
        # loop, 3.13+ resolve() returns it lexically (inside). The owner
        # follows the links itself, so neither behaviour reaches the answer.
        assert is_within(tree["root"] / "loop", tree["root"]) is False
        assert is_within(tree["root"] / "a2b", tree["root"]) is False
        assert is_within(tree["root"] / "loop" / "x", tree["root"]) is False
        assert is_within(tree["root"] / "loop" / ".." / "sub",
                         tree["root"]) is False

    def test_resolve_links_agrees_with_realpath_off_the_loops(self, tree):
        # The own walk must not move any answer that has no loop in it:
        # a relative link, an absolute link, ``..`` after a link (which
        # pops the TARGET's parent, not the link's), a dangling link, a
        # missing tail, and a relative path.
        from delfin.common.paths import resolve_links
        root = tree["root"]
        os.symlink("sub", str(root / "rel"))
        os.symlink(str(tree["outside"]), str(root / "abs"))
        os.symlink("nowhere/deeper", str(root / "dangling"))
        os.symlink("../outside", str(root / "sub" / "up"))
        for rel in ("rel", "rel/..", "abs", "abs/../root/file.txt",
                    "dangling", "dangling/x", "sub/up", "sub/up/..",
                    "ghost/../sub", "escape/./", "file.txt/x", "."):
            got = resolve_links(root / rel)
            assert str(got) == os.path.realpath(root / rel), rel
        assert resolve_links("sub") == Path(os.path.realpath("sub"))
        # Path() drops "." segments, so a string carries one to the walk.
        for rel in ("sub/./..", "rel/./../sub", "./sub"):
            text = f"{root}/{rel}"
            assert str(resolve_links(text)) == os.path.realpath(text), rel
        with pytest.raises(ValueError):
            resolve_links(root / "a\0b")

    def test_resolve_links_raises_on_every_loop_shape(self, tree):
        import errno
        from delfin.common.paths import resolve_links
        for rel in ("loop", "a2b", "b2a", "loop/x", "loop/..", "sub/../a2b"):
            with pytest.raises(OSError) as exc:
                resolve_links(tree["root"] / rel)
            assert exc.value.errno == errno.ELOOP, rel

    def test_a_long_link_chain_below_the_limit_still_resolves(self, tree):
        # 40 links, the Linux MAXSYMLINKS: the kernel follows this many on
        # an open, so a gate must not refuse a chain the kernel would take.
        from delfin.common.paths import resolve_links
        root = tree["root"]
        prev = "sub"
        for i in range(40):
            os.symlink(prev, str(root / f"c{i}"))
            prev = f"c{i}"
        assert resolve_links(root / prev) == Path(os.path.realpath(root / "sub"))
        os.symlink(prev, str(root / "one-too-many"))
        assert is_within(root / "one-too-many", root) is False

    def test_a_root_through_a_loop_contains_nothing(self, tree):
        # The root is walked too: ``loop/..`` reads lexically as the root on
        # every Python's resolve(), but the kernel answers ELOOP for it, so
        # a path that never touches the loop must not be inside it.
        root = tree["root"]
        assert is_within(root / "file.txt", f"{root}/loop/..") is False
        assert is_within(root / "file.txt", f"{root}/a2b/..") is False

    def test_a_link_the_walk_cannot_read_is_not_inside(self, tree):
        # A link past PATH_MAX: readlink() on the absolute name fails with
        # ENAMETOOLONG, so a lexical walk would read it as a plain name
        # (inside), while a process standing deeper in the tree follows it
        # out. A component that cannot be inspected must not grant.
        import errno
        from delfin.common.paths import resolve_links
        root = tree["root"]
        seg = "d" * 200
        fds = [os.open(str(root), os.O_RDONLY)]
        try:
            for _ in range(22):
                os.mkdir(seg, dir_fd=fds[-1])
                fds.append(os.open(seg, os.O_RDONLY, dir_fd=fds[-1]))
            os.symlink(str(tree["outside"]), "out", dir_fd=fds[-1])
            far = f"{root}/" + "/".join([seg] * 22) + "/out/x"
            with pytest.raises(OSError) as exc:
                resolve_links(far)
            assert exc.value.errno == errno.ENAMETOOLONG
            assert is_within(far, root) is False
        finally:
            # Past PATH_MAX the tmp_path cleanup cannot remove it by name.
            if len(fds) == 23:
                os.unlink("out", dir_fd=fds[-1])
            for i in range(len(fds) - 1, 0, -1):
                os.close(fds[i])
                os.rmdir(seg, dir_fd=fds[i - 1])
            os.close(fds[0])

    def test_include_root_false_refuses_the_root_but_keeps_children(
            self, tree):
        assert is_within(tree["root"], tree["root"], include_root=False) is False
        assert is_within(tree["root"] / "sub", tree["root"],
                         include_root=False) is True

    def test_empty_path_or_root_is_outside(self, tree):
        # An empty path would otherwise fold to the process cwd and inherit
        # wherever the cwd happens to lie.
        assert is_within("", tree["root"]) is False
        assert is_within(tree["root"], "") is False

    def test_an_empty_path_is_outside_even_when_the_cwd_is_the_root(
            self, tree, monkeypatch):
        # Path("") resolves to the cwd: an empty word must not read as
        # inside just because the interpreter happens to stand in the root.
        monkeypatch.chdir(tree["root"])
        assert is_within("", tree["root"]) is False
        assert is_within("", tree["root"], include_root=False) is False

    def test_a_nonexistent_child_still_compares_inside(self, tree):
        # resolve(strict=False): the question is location, not existence.
        assert is_within(tree["root"] / "ghost", tree["root"]) is True


# ---------------------------------------------------------------------------
# gate 1: the bash self-service classifier (workspace_selfservice.classify)
# relative anchored at the WORKSPACE; the root itself is NOT a write target
# ---------------------------------------------------------------------------

def _pip_shape(reqs_rel: str, venv_rel: str = ".venv") -> str:
    return (f"{venv_rel}/bin/pip install -r {reqs_rel} --require-hashes "
            "--only-binary=:all:")


class TestSelfserviceGate:
    @pytest.fixture()
    def ws(self, tmp_path, monkeypatch):
        # Stand the interpreter somewhere ELSE: the relative words must be
        # anchored at the workspace, not the process cwd.
        elsewhere = tmp_path / "cwd-is-here"
        elsewhere.mkdir()
        monkeypatch.chdir(elsewhere)
        ws = tmp_path / "ws"
        (ws / ".venv" / "bin").mkdir(parents=True)
        (ws / "reqs.txt").write_text("pkgs==1.0 --hash=sha256:x\n",
                                     encoding="utf-8")
        (ws / "linkout").symlink_to(str(tmp_path / "outside"))
        (tmp_path / "outside").mkdir(exist_ok=True)
        (tmp_path / "outside" / "evil.txt").write_text("x", encoding="utf-8")
        os.symlink(str(ws / "loop"), str(ws / "loop"))
        return ws

    def _classify(self, cmd, ws):
        from delfin.agent import workspace_selfservice as SS
        return SS.classify(cmd, str(ws))

    def test_the_pinned_in_workspace_shape_is_auto(self, ws):
        # CONTROL — passes on the base too.
        assert self._classify(_pip_shape("reqs.txt"), ws) == "auto"

    def test_a_venv_at_the_workspace_root_itself_is_not_auto(self, ws,
                                                             tmp_path,
                                                             monkeypatch):
        # CONTROL on the base (measured: None), and the pin for the gate's
        # strictly-inside rule: the venv prefix "ws" (absolute or "./") IS
        # the workspace root, and the root is not a write target. A move
        # that hands this gate include_root=True flips it to "auto".
        (ws / "bin").mkdir()
        monkeypatch.chdir(ws)
        for prefix in (str(ws), "."):
            cmd = (f"{prefix}/bin/pip install -r reqs.txt --require-hashes "
                   "--only-binary=:all:")
            assert self._classify(cmd, ws) is None, prefix

    def test_a_requirement_reaching_out_is_not_auto(self, ws):
        # CONTROL — passes on the base too.
        assert self._classify(_pip_shape("../outside/evil.txt"), ws) is None
        assert self._classify(_pip_shape("linkout/evil.txt"), ws) is None

    def test_a_requirement_named_by_a_link_loop_refuses_not_crashes(self, ws):
        # RED on main: -r loop/reqs.txt joined and resolved raised
        # RuntimeError THROUGH classify (measured on the base copy), so the
        # gate call died instead of deciding. Now: not auto.
        assert self._classify(_pip_shape("loop/reqs.txt"), ws) is None

    def test_a_venv_under_a_link_loop_refuses_not_crashes(self, ws):
        assert self._classify(_pip_shape("reqs.txt", venv_rel="loop"), ws) is None


# ---------------------------------------------------------------------------
# gate 2: the read-only shapes (read_only_shapes.matches)
# root equality counts inside here; a "-"-prefixed word never reaches it
# ---------------------------------------------------------------------------

class TestReadOnlyShapes:
    def test_apply_check_on_a_workspace_child_matches(self, tmp_path):
        # CONTROL — passes on the base too.
        from delfin.agent import read_only_shapes as ROS
        p = tmp_path / "patch.diff"
        p.write_text("diff\n", encoding="utf-8")
        assert ROS.matches(f"git apply --check {p}", str(tmp_path)) == \
            "git_apply_check"

    def test_apply_check_on_the_root_itself_matches(self, tmp_path):
        # CONTROL — the root counts as inside at this gate (it was equality
        # OR parents on the base); pinned so the move cannot lose it.
        from delfin.agent import read_only_shapes as ROS
        assert ROS.matches(f"git apply --check {tmp_path}", str(tmp_path)) == \
            "git_apply_check"

    def test_apply_check_of_a_link_out_matches_nothing(self, tmp_path):
        from delfin.agent import read_only_shapes as ROS
        outside = tmp_path.parent / (tmp_path.name + "_outside")
        outside.mkdir()
        os.symlink(str(outside), str(tmp_path / "escape"))
        assert ROS.matches(f"git apply --check {tmp_path / 'escape'}",
                           str(tmp_path)) == ""

    def test_apply_check_of_a_link_loop_answers_not_a_crash(self, tmp_path):
        # CONTROL: this copy already caught `except Exception`, so the base
        # answered "" here too — pinned so the owner keeps that answer.
        from delfin.agent import read_only_shapes as ROS
        os.symlink(str(tmp_path / "loop"), str(tmp_path / "loop"))
        assert ROS.matches(f"git apply --check {tmp_path / 'loop' / 'p.diff'}",
                           str(tmp_path)) == ""


# ---------------------------------------------------------------------------
# gate 3: the shell reachability face (shell_reach.inside)
# ---------------------------------------------------------------------------

class TestShellReach:
    def test_inside_the_root_is_true(self, tmp_path):
        # CONTROL — passes on the base too.
        from delfin.agent import shell_reach as R
        child = tmp_path / "a" / "b"
        child.mkdir(parents=True)
        assert R.inside(str(child), str(tmp_path)) is True

    def test_the_root_equal_is_true(self, tmp_path):
        # CONTROL.
        from delfin.agent import shell_reach as R
        assert R.inside(str(tmp_path), str(tmp_path)) is True

    def test_an_empty_root_is_false(self, tmp_path):
        # CONTROL — fail closed without consulting the path.
        from delfin.agent import shell_reach as R
        assert R.inside(str(tmp_path), "") is False

    def test_a_link_loop_reads_outside_not_inside(self, tmp_path):
        # RED on main: realpath() does not raise on a loop — it returns the
        # link's own path — so the old copy answered True for a loop sitting
        # under the root, granting the /tmp-TMPDIR exemption (api_client) or
        # reading the script (shell_reach) through a path it cannot verify.
        from delfin.agent import shell_reach as R
        os.symlink(str(tmp_path / "loop"), str(tmp_path / "loop"))
        assert R.inside(str(tmp_path / "loop"), str(tmp_path)) is False


# ---------------------------------------------------------------------------
# gate 4: the reviewer citation check (subagents.verify_review_findings)
# ---------------------------------------------------------------------------

def _finding(file, line=1):
    return {"file": file, "line": line, "what": "the check is missing",
            "failure_scenario": "the input is never validated",
            "verified": True, "severity": "major"}


class TestReviewerVerifier:
    def test_a_citation_inside_the_workspace_is_kept(self, tmp_path):
        # CONTROL — passes on the base too.
        from delfin.agent import subagents as SA
        (tmp_path / "src").mkdir()
        (tmp_path / "src" / "main.py").write_text("one\n", encoding="utf-8")
        result = SA.verify_review_findings({"findings": [_finding("src/main.py")]},
                                           repo_root=str(tmp_path))
        assert [f["file"] for f in result["findings"]] == ["src/main.py"]

    def test_a_citation_through_a_link_loop_is_dropped_not_a_crash(
            self, tmp_path):
        # RED on main: candidate.resolve() raised RuntimeError on the loop;
        # verify_review_findings has no except around it, so the whole
        # review call died. Now the finding is withheld with the
        # outside-the-workspace reason.
        from delfin.agent import subagents as SA
        (tmp_path / "src").mkdir()
        (tmp_path / "src" / "main.py").write_text("one\n", encoding="utf-8")
        os.symlink(str(tmp_path / "loop"), str(tmp_path / "loop"))
        result = SA.verify_review_findings(
            {"findings": [_finding("loop/x.py"), _finding("src/main.py")]},
            repo_root=str(tmp_path))
        # RED on main: the loop's resolve() raised inside the loop body and
        # the function's catch-all turned the WHOLE review "unreadable" —
        # the verified citation died with it. Now only the unresolvable
        # finding is withheld, with the reason.
        assert result["status"] == "ok", result
        assert [f["file"] for f in result["findings"]] == ["src/main.py"]
        assert result["dropped"][0]["reason"] == (
            "loop/x.py is outside the workspace"), result["dropped"]

    def test_a_citation_pointing_out_through_a_link_is_dropped(self, tmp_path):
        # CONTROL — passes on the base too (resolve-based copy caught it).
        from delfin.agent import subagents as SA
        outside = tmp_path.parent / (tmp_path.name + "_outside")
        outside.mkdir()
        (outside / "x.py").write_text("one\n", encoding="utf-8")
        os.symlink(str(outside), str(tmp_path / "linkout"))
        result = SA.verify_review_findings(
            {"findings": [_finding("linkout/x.py")]}, repo_root=str(tmp_path))
        assert result["findings"] == []


# ---------------------------------------------------------------------------
# gate 5: the recalc / stack planner (stack_tests.plan) and the caged
# runner gate (caged_test_runners.admitted_runners)
# ---------------------------------------------------------------------------

class TestStackPlanner:
    def test_a_target_inside_the_workspace_plans(self, tmp_path):
        # CONTROL — passes on the base too.
        from delfin.agent import stack_tests as ST
        (tmp_path / "tests").mkdir()
        (tmp_path / "conftest.py").write_text("", encoding="utf-8")
        groups = ST.plan(str(tmp_path), "tests")
        assert [g.framework for g in groups] == ["pytest"]

    def test_a_target_under_a_link_loop_plans_the_root_fallback(
            self, tmp_path):
        # CONTROL: plan() checks existence first, so an unresolvable target
        # never reached the crashing resolve on main either — pinned so the
        # walk-up's loop answer (now False) keeps leading to the same plan.
        from delfin.agent import stack_tests as ST
        os.symlink(str(tmp_path / "loop"), str(tmp_path / "loop"))
        groups = ST.plan(str(tmp_path), "loop/src")
        assert [g.framework for g in groups] == ["pytest"]

    def test_detect_from_a_loop_dir_does_not_crash(self, tmp_path):
        # RED on main: _detect walking up from a path whose own directory
        # is a loop hit resolve() inside _inside, which caught OSError only
        # — the RuntimeError escaped plan()'s helper. The loop reads as
        # outside now, so the walk stops where it stands: root fallback.
        from delfin.agent import stack_tests as ST
        start = tmp_path / "loop" / "sub"
        os.symlink(str(tmp_path / "loop"), str(tmp_path / "loop"))
        fw, proj = ST._detect(start, tmp_path)
        assert fw == "pytest" and proj == tmp_path


class TestCagedRunners:
    def test_a_cargo_run_inside_the_workspace_is_admitted(self, tmp_path):
        # CONTROL — passes on the base too.
        from delfin.agent import caged_test_runners as C
        (tmp_path / "Cargo.toml").write_text("[package]\n", encoding="utf-8")
        assert C.admitted_runners("cargo test", str(tmp_path), str(tmp_path)) \
            == ["cargo test"]

    def test_a_cd_through_a_link_loop_admits_nothing_instead_of_crashing(
            self, tmp_path):
        # RED on main: admitted_runners("cd loop && cargo test") raised
        # RuntimeError through _inside (measured on the base copy). The
        # command runs no admitted runner now; the gate keeps it as an ask.
        from delfin.agent import caged_test_runners as C
        (tmp_path / "Cargo.toml").write_text("[package]\n", encoding="utf-8")
        os.symlink(str(tmp_path / "loop"), str(tmp_path / "loop"))
        assert C.admitted_runners("cd loop && cargo test",
                                  str(tmp_path), str(tmp_path)) == []

    def test_a_manifest_path_through_a_link_is_not_admitted(self, tmp_path):
        # CONTROL — passes on the base too.
        from delfin.agent import caged_test_runners as C
        outside = tmp_path.parent / (tmp_path.name + "_outside")
        outside.mkdir()
        (outside / "Cargo.toml").write_text("[package]\n", encoding="utf-8")
        os.symlink(str(outside), str(tmp_path / "linkout"))
        assert C.admitted_runners(
            "cargo test --manifest-path linkout/Cargo.toml",
            str(tmp_path), str(tmp_path)) == []


# ---------------------------------------------------------------------------
# gate 6: the swarm timeline (swarm.inspect.timeline) — the outside-worktree
# note over a real log, driven end to end
# ---------------------------------------------------------------------------

def _fake_run(tmp_path, monkeypatch, worktree, paths_named):
    """A one-member wave whose member's stream names ``paths_named``."""
    from delfin.agent.swarm import wave
    root = tmp_path / "waves"
    (root / "w1").mkdir(parents=True)
    events = [{"type": "session", "session_id": "s1"}]
    for p in paths_named:
        events.append({"type": "tool_use", "name": "read_file",
                       "input": {"path": p}})
    events.append({"type": "result", "session_id": "s1",
                   "stop_reason": "done", "files_changed": [],
                   "tokens_in": 1, "tokens_out": 1, "total_cost_usd": 0})
    log = root / "w1" / "m1.log"
    log.write_text("\n".join(json.dumps(e) for e in events), encoding="utf-8")
    (root / "w1" / "state.json").write_text(json.dumps({"agents": {"m1": {
        "pid": 1, "branch": "wave/w1/m1", "worktree": str(worktree),
        "log": str(log), "task": {"id": "m1", "model": "m",
                                  "brief": "PACKAGE m1"}}}}), encoding="utf-8")
    monkeypatch.setattr(wave, "settings", lambda: dict(
        wave._DEFAULTS, waves_root=str(root), min_available_gb=0))
    monkeypatch.setattr(wave, "root", lambda: root)
    return log


class TestSwarmTimeline:
    def test_paths_inside_the_worktree_are_not_flagged(self, tmp_path,
                                                       monkeypatch):
        # CONTROL — passes on the base too.
        from delfin.agent.swarm import inspect as IN
        wt = tmp_path / "wt"
        (wt / "a").mkdir(parents=True)
        _fake_run(tmp_path, monkeypatch, wt, [str(wt / "a" / "f.py"),
                                              str(tmp_path / "elsewhere")])
        view = IN.timeline("w1", "m1")
        assert view["attempted_outside_worktree"] == [str(tmp_path / "elsewhere")]

    def test_a_path_under_a_link_loop_flags_instead_of_crashing(
            self, tmp_path, monkeypatch):
        # RED on main: resolve() raised RuntimeError on the loop and the
        # whole timeline call died (caught OSError/ValueError only). The
        # note is fail-open — an unresolvable path names something outside
        # the worktree as far as this reader can tell, so it is flagged.
        from delfin.agent.swarm import inspect as IN
        wt = tmp_path / "wt"
        wt.mkdir()
        os.symlink(str(wt / "loop"), str(wt / "loop"))
        looped = str(wt / "loop" / "f.py")
        _fake_run(tmp_path, monkeypatch, wt, [looped])
        view = IN.timeline("w1", "m1")
        assert view["attempted_outside_worktree"] == [looped]


# ---------------------------------------------------------------------------
# gate 7: the plugin validator (cli_plugins.validate_skill_md)
# a link loop is refused, never read, never a crash
# ---------------------------------------------------------------------------

class TestPluginValidator:
    def _skill(self, path: Path):
        path.write_text("---\nname: demo\ndescription: demo skill\n---\n"
                        "body\n", encoding="utf-8")

    def test_a_skill_inside_the_root_validates(self, tmp_path):
        # CONTROL — passes on the base too.
        from delfin.agent.cli_plugins import validate_skill_md
        p = tmp_path / "SKILL.md"
        self._skill(p)
        assert validate_skill_md(p, tmp_path) == []

    def test_a_skill_link_out_of_the_root_is_named_not_read(self, tmp_path):
        # CONTROL — passes on the base too.
        from delfin.agent.cli_plugins import validate_skill_md
        outside = tmp_path.parent / (tmp_path.name + "_outside")
        outside.mkdir()
        self._skill(outside / "SKILL.md")
        os.symlink(str(outside / "SKILL.md"), str(tmp_path / "SKILL.md"))
        errs = validate_skill_md(tmp_path / "SKILL.md", tmp_path)
        assert errs and any("outside" in e or "contain" in e.lower()
                            for e in errs), errs

    def test_a_skill_behind_a_link_loop_is_refused_not_a_crash(self, tmp_path):
        # The base copy already caught RuntimeError here (this was the only
        # copy with the loop in its except list) — pinned so no other gate
        # drifts back while the owner keeps this answer.
        from delfin.agent.cli_plugins import validate_skill_md
        os.symlink(str(tmp_path / "loop"), str(tmp_path / "loop"))
        errs = validate_skill_md(tmp_path / "loop" / "SKILL.md", tmp_path)
        assert errs, "an unresolvable path must be refused, not read"


# ---------------------------------------------------------------------------
# gate 8: the audit-log owner guard (audit_ownership.refusal_note)
# every real path answers as before; a loop reads outside (pinned below)
# ---------------------------------------------------------------------------

class TestAuditOwnership:
    @pytest.fixture()
    def home(self, tmp_path, monkeypatch):
        from delfin.agent import trust_store
        root = tmp_path / "home"
        (root / ".delfin").mkdir(parents=True)
        monkeypatch.setenv("HOME", str(root))
        monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
        yield root

    def test_a_real_log_under_the_account_tree_is_refused(self, home,
                                                          monkeypatch,
                                                          tmp_path):
        # CONTROL — passes on the base too. A redirected store + a log path
        # inside ~/.delfin: the write to the account's state tree is refused.
        from delfin.agent import audit_ownership as AO, state_paths, trust_store
        redirect = state_paths.RedirectedUserState(tmp_path / "scratch")
        with redirect:
            note = AO.refusal_note(home / ".delfin" / "audit.log")
        assert note is not None and "redirected" in note

    def test_a_real_log_outside_the_account_tree_is_written(self, home,
                                                            tmp_path):
        # CONTROL — passes on the base too.
        from delfin.agent import audit_ownership as AO, state_paths
        log = tmp_path / "scratch" / "audit.log"
        log.parent.mkdir()
        with state_paths.RedirectedUserState(tmp_path / "scratch"):
            assert AO.refusal_note(log) is None

    def test_a_log_path_through_a_link_loop_is_refused_as_inside(
            self, home, tmp_path):
        # In this gate inside means REFUSE. A log path through a link loop
        # cannot be resolved, so it is not proven outside the account's
        # tree: it stays refused, as the realpath reading did on main.
        from delfin.agent import audit_ownership as AO, state_paths
        loop = home / ".delfin" / "loop"
        os.symlink(str(loop), str(loop))
        log = loop / "audit.log"
        with state_paths.RedirectedUserState(tmp_path / "scratch"):
            note = AO.refusal_note(log)
        assert note is not None and "redirected" in note

    def test_a_nul_byte_in_the_log_path_is_refused(self, home, tmp_path):
        # Raised on main (realpath of a NUL path); now refused, never let
        # through by a check that could not run.
        from delfin.agent import audit_ownership as AO, state_paths
        with state_paths.RedirectedUserState(tmp_path / "scratch"):
            note = AO.refusal_note(home / ".delfin" / "a\0b.log")
        assert note is not None

    def test_a_log_that_does_not_exist_yet_is_judged_by_where_it_would_be(
            self, home, tmp_path):
        from delfin.agent import audit_ownership as AO
        assert AO._inside(tmp_path / "not-yet" / "audit.log",
                          tmp_path / "elsewhere") is False
        assert AO._inside(tmp_path / "not-yet" / "audit.log",
                          tmp_path) is True


# ---------------------------------------------------------------------------
# the moved names answer through the owner: an exemption cannot be granted
# by a copy a test forgot to patch (one mechanism, one place — the runtime
# face of the structural test)
# ---------------------------------------------------------------------------

class TestOneMechanism:
    def test_the_site_helpers_delegate_and_do_not_answer_themselves(self,
                                                                    monkeypatch,
                                                                    tmp_path):
        """Every moved helper's answer comes from is_within.

        The gate: patch is_within to answer True for one probe call, and
        each site helper's answer MUST change with it. A copy that answers
        from its own body fails — that is exactly how a moved mechanism
        goes stale when the owner changes.
        """
        probe = str(tmp_path / "probe")
        calls = []
        real = is_within

        def fake(path, root, *, include_root=True):
            calls.append((str(path), str(root)))
            return True if str(path).endswith("probe") else real(
                path, root, include_root=include_root)

        import delfin.common.paths as P
        import delfin.agent.caged_test_runners as C
        import delfin.agent.stack_tests as S
        import delfin.agent.shell_reach as R
        import delfin.agent.audit_ownership as AO
        import delfin.agent.cli_plugins as CP
        import delfin.agent.read_only_shapes as RO
        import delfin.agent.workspace_selfservice as SS
        import delfin.agent.subagent_verify as SV
        from delfin.agent.swarm import inspect as IN
        for mod in (C, S, R, AO, CP, RO, SS, SV, IN):
            monkeypatch.setattr(P, "is_within", fake)
            # name-bound imports need the patch where they are used:
            for attr in ("is_within",):
                if hasattr(mod, attr):
                    monkeypatch.setattr(mod, attr, fake)
        assert C._inside(Path(probe), tmp_path) is True
        assert S._inside(Path(probe), tmp_path) is True
        assert R.inside(probe, str(tmp_path)) is True
        assert AO._inside(Path(probe), tmp_path) is True
        assert CP._contained(Path(probe), tmp_path) is True
        assert RO._inside(probe, str(tmp_path)) is True
        assert SS._inside(probe, str(tmp_path)) is True
        assert SV._inside_workspace(tmp_path, Path(probe)) is True
        assert IN._inside(probe, str(tmp_path)) is True
        assert calls, "no site reached the owner — the patch proved nothing"
