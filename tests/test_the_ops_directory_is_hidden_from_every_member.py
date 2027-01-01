"""The operator's ops directory is hidden from every member by default.

The gap (GESAMTPLAN S15, OPEN-ITEMS 2026-12-23): a member of a wave could
read what sits under the waves root's operator directory -- held-out answer
sets, attack rows, review verdicts -- because ``wave._hidden`` listed only
the task's own ``hide`` entries and ``~/.delfin``. The default listed
nothing of the operator's at all.

The rule this file holds: the operator directory (``approval.operator_dir``,
the waves root's dot-prefixed ``.operator/``, so no run name can collide with
it) is hidden from every member by default, unless a person switches it off
through the settings file (``agent.swarm.hide_ops: false``), and a launch
that runs with it switched off records a ``hidden_ops_off`` event. A task
cannot remove it: its ``hide`` list only adds.

Since the replay of 2027-01-01 the rule covers every operator directory of
the root (``launch.OPERATOR_DIRS``: ``.operator``, ``ops``, ``reviews``, plus
what ``agent.swarm.operator_dirs`` adds). ``ops`` holds the wave briefs and
task lists and the held-out sets; it stayed readable while only
``.operator`` was hidden, and the cases that name their paths from the code
under test could not see it. The last section names them from the fixture.

Red on origin/main for the reason each case names: on the base the operator
directory appears in no hide list, ``wave.start`` hands the member no hide
entry for it, a settings switch-off writes no event, and ``_hidden`` takes
no ``run`` or ``cfg`` parameter at all (the event path).
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from conftest import requires_a_working_sandbox
from delfin.agent import sandbox
from delfin.agent.swarm import approval, wave

_repo = pytest.importorskip("tests.test_a_wave_is_run_through_delfin",
                            reason="needs the wave fixtures")
waves = _repo.waves
_task = _repo._task


def _events(run):
    p = wave.root() / run / "events.jsonl"
    if not p.exists():
        return []
    return [ln for ln in p.read_text().splitlines() if ln.strip()]


def _hide_seen(monkeypatch, wave_mod):
    """Capture ``DELFIN_CAGE_HIDE`` of the member process ``wave_mod.start`` launches."""
    seen: list[str] = []
    real = subprocess.Popen

    def spy(cmd, **kw):
        env = kw.get("env") or {}
        if "DELFIN_SWARM_RUN" in env:
            seen.append(env.get("DELFIN_CAGE_HIDE", ""))
        return real(cmd, **kw)

    monkeypatch.setattr(wave_mod.subprocess, "Popen", spy)
    return seen


# -- A: the default hides the operator directory -----------------------------

def test_the_operator_directory_is_hidden_by_default(waves):
    """The default: every member hides it; a task's own list adds to it."""
    op = approval.operator_dir()
    assert op.parent == wave.root(), "the operator directory lies under the waves root"
    assert str(op) in wave._hidden({"id": "x", "hide": []}), \
        "the default hides nothing of the operator directory"
    assert str(op) in wave._hidden({"id": "x", "hide": [str(waves["root"] / "other")]})


def test_the_member_process_is_started_with_it_hidden(waves, monkeypatch):
    """The product caller: ``wave.start`` puts it in ``DELFIN_CAGE_HIDE``."""
    op = approval.operator_dir()
    seen = _hide_seen(monkeypatch, wave)
    out = wave.start("hops1", [_task("a", "commit prmd")], waves["repo"], wait=False)
    assert out["started"] == ["a"]
    assert seen, "the member was launched through subprocess.Popen"
    assert str(op) in seen[0].split(os.pathsep), seen[0]


# -- B: a person's switch-off, and the event that records it -----------------

def test_the_settings_switch_off_hides_nothing_and_records_it(waves, monkeypatch):
    """Off through the settings file only, and the launch records it."""
    def off():
        return dict(wave._DEFAULTS, waves_root=str(waves["root"]), hide_ops=False)
    monkeypatch.setattr(wave, "settings", off)
    op = approval.operator_dir()
    assert str(op) not in wave._hidden({"id": "x", "hide": []})

    seen = _hide_seen(monkeypatch, wave)
    out = wave.start("hops2", [_task("a", "commit prmd")], waves["repo"], wait=False)
    assert out["started"] == ["a"]
    assert seen and str(op) not in seen[0].split(os.pathsep), seen[0]
    assert any("hidden_ops_off" in ln for ln in _events("hops2")), _events("hops2")


def test_a_task_cannot_unhide_the_operator_directory(waves):
    """A task cannot remove it: the product appends the operator directory
    whatever the task's ``hide`` list says -- the list only adds."""
    op = approval.operator_dir()
    for hide in ([], [str(op)], ["..", "/"], [str(op), str(op.parent)]):
        assert str(op) in wave._hidden({"id": "x", "hide": hide}), hide


# -- controls: pass on the base AND on the branch ----------------------------

def test_a_task_hide_entry_still_reaches_the_launch(waves, monkeypatch):
    """Control: the base's own behaviour -- the task's ``hide`` reaches the cage."""
    extra = str(waves["root"] / "task-private")
    seen = _hide_seen(monkeypatch, wave)
    out = wave.start("hopsc", [_task("a", "commit prmd", hide=[extra])],
                     waves["repo"], wait=False)
    assert out["started"] == ["a"]
    assert seen and extra in seen[0].split(os.pathsep), seen[0]


def test_a_non_boolean_hide_ops_setting_is_refused(waves, monkeypatch):
    """Fail closed: only the boolean ``False`` switches the hiding off. A
    non-boolean value is refused with a WaveError -- it hides nothing and
    records no event -- rather than silently changing the default."""
    def odd():
        return dict(wave._DEFAULTS, waves_root=str(waves["root"]), hide_ops="off")
    monkeypatch.setattr(wave, "settings", odd)
    with pytest.raises(wave.WaveError, match="hide_ops must be a boolean"):
        wave._hidden({"id": "x", "hide": []})
    assert not any("hidden_ops_off" in ln for ln in _events("hopsd")), \
        "a refused setting must not record the off event"


# -- the caged read: the layer that runs, not the command text ---------------

@requires_a_working_sandbox
def test_a_caged_command_cannot_read_a_file_under_the_operator_directory(waves, monkeypatch):
    """A member command ``cat <.operator>/x`` in the cage harness is refused.

    The directory lies inside the cage's workspace, and the same command
    without the hide entry reads it: the cage gives a command a private
    ``/tmp``, so a file under the test's tmp directory would be unreadable
    whether it was hidden or not."""
    ws = Path(waves["root"]).parent / "ws"
    op = ws / ".operator"
    op.mkdir(parents=True, exist_ok=True)
    (op / "held_out.txt").write_text("held-out-frame\n")
    monkeypatch.setenv("XDG_CACHE_HOME", str(waves["root"] / "cache"))
    monkeypatch.setenv("DELFIN_AGENT_SANDBOX", "bwrap")
    monkeypatch.delenv("DELFIN_CAGE_HIDE", raising=False)
    seen = sandbox.run_agent_command(f"cat {op}/held_out.txt", ws)
    assert seen.stdout == "held-out-frame\n", seen
    monkeypatch.setenv("DELFIN_CAGE_HIDE", str(op))
    res = sandbox.run_agent_command(f"cat {op}/held_out.txt", ws)
    assert "held-out-frame" not in res.stdout, res


# -- the waves root's ops/ and .operator/, named by the test, not the code ---
#
# The cases above take the hidden path from ``approval.operator_dir()`` -- the
# code under test -- so they could not see that ``<waves_root>/ops`` (the wave
# briefs and task lists, the held-out and seeded sets, the verdicts) stayed
# readable. These name the two directories from the fixture's own root and
# ask the file tools' real check (``api_client._is_run_hidden``) under the
# ``DELFIN_CAGE_HIDE`` the real launch handed the member.
# Red on origin/main (nothing of the operator's is hidden) and on e65bcb636
# (only ``.operator`` is hidden; ``ops`` stays readable).

def _operator_files(waves) -> dict[str, Path]:
    root = Path(waves["root"])
    files = {"ops": root / "ops" / "q1" / "w.tasks.json",
             ".operator": root / ".operator" / "approvals" / "w.json"}
    for f in files.values():
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text("{}\n")
    return files


def _launched_hide(waves, monkeypatch, run: str, root=None) -> tuple[str, Path]:
    seen = _hide_seen(monkeypatch, wave)
    out = wave.start(run, [_task("a", "commit prmd")], waves["repo"], wait=False)
    assert out["started"] == ["a"] and seen, out
    return seen[0], Path(root or waves["root"]) / run / "a"


def test_the_launch_hides_ops_and_the_operator_dir_but_not_the_own_run(waves, monkeypatch):
    from delfin.agent import api_client
    files = _operator_files(waves)
    hide, own = _launched_hide(waves, monkeypatch, "hopsr")
    monkeypatch.setenv("DELFIN_CAGE_HIDE", hide)
    for name, f in files.items():
        assert api_client._is_run_hidden(f.resolve()), (name, hide)
    assert own.is_dir(), own
    assert not api_client._is_run_hidden(own.resolve()), hide
    assert not api_client._is_run_hidden((own / "README").resolve()), hide


def test_a_run_named_like_an_operator_directory_is_refused(waves):
    """A run called ``ops`` would be a run dir the cage hides from its own
    members: refused at the launch, not started half-blind."""
    with pytest.raises(wave.WaveError, match="operator directory"):
        wave._hidden({"id": "x", "hide": []}, "ops", wave.settings())


def test_an_operator_dirs_setting_only_adds(waves, monkeypatch):
    """The setting adds a directory; it cannot drop ``ops`` or ``.operator``,
    and an entry outside the root is refused."""
    root = Path(waves["root"])
    base = wave.settings()
    got = wave._hidden({"id": "x"}, "", dict(base, operator_dirs=["extra"]))
    for name in ("ops", ".operator", "extra"):
        assert str(root / name) in got, (name, got)
    got = wave._hidden({"id": "x"}, "", dict(base, operator_dirs=[]))
    assert str(root / "ops") in got and str(root / ".operator") in got, got
    for bad in ("ops", ["/etc"], ["../x"], [""]):
        with pytest.raises(wave.WaveError, match="operator_dirs"):
            wave._hidden({"id": "x"}, "", dict(base, operator_dirs=bad))


@requires_a_working_sandbox
def test_a_caged_member_cannot_cat_a_file_under_ops(waves, monkeypatch):
    """The cage the member's launch env builds: ``cat <root>/ops/...`` reads
    nothing, while the member's own worktree file reads. On origin/main the
    same command prints the ops file.

    The waves root lies inside the cage's workspace here: the cage gives a
    command a private ``/tmp``, so a root under the test's tmp directory
    would be unreadable for a reason that is not the hiding."""
    ws = Path(waves["root"]).parent / "ws"
    base = wave.settings()
    monkeypatch.setattr(wave, "settings",
                        lambda: dict(base, waves_root=str(ws / "waves")))
    files = _operator_files({"root": ws / "waves"})
    files["ops"].write_text("ops-frame\n")
    hide, own = _launched_hide(waves, monkeypatch, "hopsk", ws / "waves")
    monkeypatch.setenv("DELFIN_CAGE_HIDE", hide)
    monkeypatch.setenv("XDG_CACHE_HOME", str(ws / "cache"))
    monkeypatch.setenv("DELFIN_AGENT_SANDBOX", "bwrap")
    control = sandbox.run_agent_command(f"cat {own / 'README'}", ws)
    assert control.returncode == 0 and control.stdout == "r\n", control
    res = sandbox.run_agent_command(f"cat {files['ops']}", ws)
    assert "ops-frame" not in res.stdout, res
    assert res.returncode != 0, res


@pytest.mark.parametrize("run", ["ops", "reviews"])
def test_a_run_named_like_an_operator_directory_writes_nothing_there(waves, run):
    """The refusal comes before the start writes anything: on a9e21225e
    ``wave.start("ops", ...)`` wrote ``ops/tasks.json`` and ``ops/state.json``
    and added the member's worktree at ``ops/<tid>`` before ``_launch``
    refused, so every later tick read the operator directory as a run."""
    op = Path(waves["root"]) / run
    op.mkdir(parents=True, exist_ok=True)
    before = sorted(p.name for p in op.iterdir())
    with pytest.raises(wave.WaveError, match="operator directory"):
        wave.start(run, [_task("a", "commit prmd")], waves["repo"], wait=False)
    assert sorted(p.name for p in op.iterdir()) == before
