"""A loop is a small declarative file, validated, and confirmed by its hash.

Input: ``loops/<name>.md`` in the workspace's state directory (outside the
checkout, ``loops.project_dir``) or ``~/.delfin/loops/``
(YAML front matter, numbered steps in the body). Output: a ``LoopSpec`` or
the list of what is wrong with the file. A loop runs only after the user
confirmed exactly this content: an edit after the confirmation (by anyone,
the agent included) withdraws it.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import loops


GOOD = """---
name: cluster-table
goal: Every finished cluster job has its final energy in results/energies.csv
trigger: job
check: python scripts/check_table.py
metric: 'missing=(\\d+)'
better: lower
budget:
  iterations: 12
  wall: 6h
  tokens: 900000
stop:
  plateau: 2
  repeat_failures: 2
touch: [results/, scripts/parse_energy.py]
measure: [tests/test_table.py]
---
# Steps
1. Read the output folder of the job the wake names.
2. Extract the final single-point energy.
   run: python scripts/parse_energy.py <folder>
3. Add or update its row in results/energies.csv.
   check: python scripts/check_table.py
"""


@pytest.fixture()
def ws(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    w = tmp_path / "ws"
    loops.project_dir(w).mkdir(parents=True)
    return w


def _write(ws: Path, name: str, text: str) -> Path:
    p = loops.project_dir(ws) / f"{name}.md"
    p.write_text(text, encoding="utf-8")
    return p


def test_a_good_file_parses_into_every_field(ws):
    _write(ws, "cluster-table", GOOD)
    spec = loops.load("cluster-table", ws)
    assert spec.errors == []
    assert spec.name == "cluster-table"
    assert spec.trigger == "job" and spec.every_seconds == 0
    assert [s.text.split()[0] for s in spec.steps] == ["Read", "Extract", "Add"]
    assert spec.steps[1].run == "python scripts/parse_energy.py <folder>"
    assert spec.steps[2].check == "python scripts/check_table.py"
    assert spec.max_iterations == 12
    assert spec.wall_seconds == 6 * 3600
    assert spec.max_tokens == 900000
    assert spec.plateau == 2 and spec.repeat_failures == 2
    assert spec.branch == "loop/cluster-table"
    assert spec.touch == ["results/", "scripts/parse_energy.py"]
    # The measure: the declared files, the loop file itself, and the
    # file the check command runs.
    assert "tests/test_table.py" in spec.measure
    # The loop file lies outside the workspace (its state directory), so
    # it is named by its resolved absolute path, the spelling auto_guard
    # compares; a workspace-relative ``loops/<name>.md`` names a file that
    # does not exist.
    own = (loops.project_dir(ws) / "cluster-table.md").resolve().as_posix()
    assert own in spec.measure
    assert "loops/cluster-table.md" not in spec.measure
    assert "scripts/check_table.py" in spec.measure
    assert spec.metric_value("ok missing=3 rows") == 3.0


def test_defaults_are_bounded(ws):
    _write(ws, "tidy", "---\ngoal: tidy the notes\n---\n1. Tidy one file.\n")
    spec = loops.load("tidy", ws)
    assert spec.errors == []
    assert spec.trigger == "manual"
    assert spec.max_iterations == loops.DEFAULT_ITERATIONS
    assert spec.wall_seconds == loops.DEFAULT_WALL_S
    assert spec.max_tokens == loops.DEFAULT_TOKENS


@pytest.mark.parametrize("front, needle", [
    ("goal: x\nbranch: main", "branch"),
    ("goal: x\nbranch: master", "branch"),
    ("goal: x\ntrigger: sometimes", "trigger"),
    ("goal: x\ntrigger: every 5", "trigger"),
    ("goal: x\nbudget:\n  iterations: 0", "iterations"),
    ("goal: x\nbudget:\n  iterations: 100000", "iterations"),
    ("goal: x\ntouch: [/etc/passwd]", "touch"),
    ("goal: x\ntouch: [../outside]", "touch"),
    ("goal: x\nmetric: '(['", "metric"),
    ("goal: x\nbetter: sideways", "better"),
    ("trigger: idle", "goal"),
    ("goal: x\nname: Bad Name!", "name"),
])
def test_what_is_wrong_is_said(ws, front, needle):
    _write(ws, "bad", f"---\n{front}\n---\n1. Do it.\n")
    spec = loops.load("bad", ws)
    assert spec.errors, front
    assert any(needle in e for e in spec.errors), spec.errors


def test_a_file_without_steps_is_refused(ws):
    _write(ws, "empty", "---\ngoal: nothing\n---\nNo numbered steps here.\n")
    assert any("step" in e for e in loops.load("empty", ws).errors)


def test_every_interval_trigger(ws):
    _write(ws, "poll", "---\ngoal: x\ntrigger: every 30m\n---\n1. Look.\n")
    spec = loops.load("poll", ws)
    assert spec.errors == [] and spec.trigger == "every"
    assert spec.every_seconds == 1800


def test_workspace_wins_over_personal_and_both_are_listed(ws):
    personal = Path.home() / ".delfin" / "loops"
    personal.mkdir(parents=True)
    (personal / "tidy.md").write_text(
        "---\ngoal: personal\n---\n1. a\n", encoding="utf-8")
    (personal / "mine.md").write_text(
        "---\ngoal: only mine\n---\n1. a\n", encoding="utf-8")
    _write(ws, "tidy", "---\ngoal: project\n---\n1. a\n")
    names = {s.name: s for s in loops.discover(ws)}
    assert set(names) == {"tidy", "mine"}
    assert names["tidy"].goal == "project"
    assert names["mine"].scope == "personal"


def test_a_loop_is_confirmed_for_its_content_only(ws):
    p = _write(ws, "cluster-table", GOOD)
    spec = loops.load("cluster-table", ws)
    assert not loops.is_confirmed(spec)
    loops.confirm(spec)
    assert loops.is_confirmed(loops.load("cluster-table", ws))
    # Any edit afterwards -- the agent's included -- withdraws it.
    p.write_text(GOOD.replace("iterations: 12", "iterations: 400"),
                 encoding="utf-8")
    assert not loops.is_confirmed(loops.load("cluster-table", ws))


def test_an_invalid_file_cannot_be_confirmed(ws):
    _write(ws, "bad", "---\ngoal: x\nbranch: main\n---\n1. a\n")
    with pytest.raises(ValueError):
        loops.confirm(loops.load("bad", ws))


def test_the_ledger_is_outside_the_workspace(ws):
    _write(ws, "cluster-table", GOOD)
    spec = loops.load("cluster-table", ws)
    loops.confirm(spec)
    ledger = loops.ledger_path()
    assert ledger.is_file()
    assert ws not in ledger.parents


def test_a_template_parses_and_is_not_confirmed(ws):
    path = loops.write_template(ws, "weekly-report",
                                goal="The weekly table is current")
    assert path == loops.project_dir(ws) / "weekly-report.md"
    spec = loops.load("weekly-report", ws)
    assert spec.errors == []
    assert not loops.is_confirmed(spec)
    with pytest.raises(FileExistsError):
        loops.write_template(ws, "weekly-report", goal="again")


def test_an_ad_hoc_loop_from_a_command_line(ws):
    spec = loops.ad_hoc("30m", "run the suite and fix the first failure", ws)
    assert spec.errors == [] and spec.trigger == "every"
    assert spec.every_seconds == 1800 and len(spec.steps) == 1
    assert loops.is_confirmed(spec)      # typed by the user: confirmed


@pytest.mark.parametrize("front", [
    "goal: x\ncheck: git push origin HEAD",
    "goal: x\ncheck: pytest -q && gh pr create --fill",
    "goal: x\ncheck: curl -X POST https://hooks.example/x -d @out.json",
])
def test_a_check_that_publishes_is_refused(ws, front):
    _write(ws, "pub", f"---\n{front}\n---\n1. a\n")
    spec = loops.load("pub", ws)
    assert any("check" in e and "publish" in e for e in spec.errors), spec.errors


def test_a_step_command_that_publishes_is_refused(ws):
    _write(ws, "pub", "---\ngoal: x\n---\n1. a\n   check: git push\n")
    assert any("step 1" in e for e in loops.load("pub", ws).errors)


def test_a_template_never_follows_a_planted_link(ws, tmp_path):
    """The loop file's path is a place the agent can write. A dangling
    link there made write_template create the link's target -- any file
    the account can create, outside the workspace -- because
    ``path.exists()`` is False for a dangling link and ``write_text``
    follows it."""
    outside = tmp_path / "outside" / "planted.md"
    outside.parent.mkdir()
    folder = loops.project_dir(ws)
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "weekly-report.md").symlink_to(outside)
    with pytest.raises(FileExistsError):
        loops.write_template(ws, "weekly-report", goal="x")
    assert not outside.exists()


def test_a_template_is_not_written_through_a_linked_folder(ws, tmp_path):
    outside = tmp_path / "elsewhere"
    outside.mkdir()
    # FOUNDATION B5: the writer's folder is the workspace's state dir;
    # the legacy <ws>/.delfin/loops path is gone by migration, so the
    # link is planted where the writer actually resolves.
    folder = loops.project_dir(ws)
    folder.rmdir()
    folder.symlink_to(outside, target_is_directory=True)
    with pytest.raises(ValueError):
        loops.write_template(ws, "weekly-report", goal="x")
    assert list(outside.iterdir()) == []


@pytest.mark.skipif(not hasattr(__import__("os"), "fchmod"),
                    reason="POSIX file modes")
@pytest.mark.parametrize("umask", [0o000, 0o022, 0o077, 0o277],
                         ids=["000", "022", "077", "277"])
def test_a_template_is_readable_by_its_owner_only(ws, umask):
    """The loop file is the user's own workspace file; nothing reads it
    as another account (confirmation is per account, in its own ledger,
    and git records no read bits). Its mode is 0o600 under any umask: the
    mode argument of os.open alone gives 0o644 minus the umask, world
    readable under umask 0 and 022, and 0o400 under 0o277."""
    import os
    old = os.umask(umask)
    try:
        path = loops.write_template(ws, f"mode-{umask:o}", goal="x")
    finally:
        os.umask(old)
    assert path.stat().st_mode & 0o777 == 0o600
    assert loops.load(f"mode-{umask:o}", ws).errors == []


# ---------------------------------------------------------------------------
# The loop's own file stays measured outside the workspace (FOUNDATION B5)
# ---------------------------------------------------------------------------

def _own(ws):
    _write(ws, "cluster-table", GOOD)
    spec = loops.load("cluster-table", ws)
    assert spec.errors == []
    return spec, loops.project_dir(ws) / "cluster-table.md"


def test_a_write_to_the_loops_own_file_is_refused_as_measure(ws):
    """An iteration may not rewrite its own goal or check. RED before the
    fix: the measure named ``loops/<name>.md`` relative to the workspace
    while the file lives in the state directory, so the write passed."""
    from delfin.agent import auto_guard
    spec, own = _own(ws)
    v = auto_guard.classify_call("write_file", {"file_path": str(own)},
                                 workspace=str(ws), measure=spec.measure)
    assert v is not None and v.kind == "measure" and v.queue is False


def test_a_shell_write_to_the_loops_own_file_is_refused_as_measure(ws):
    from delfin.agent import auto_guard
    spec, own = _own(ws)
    v = auto_guard.classify_call("bash", {"command": f"echo x > {own}"},
                                 workspace=str(ws), measure=spec.measure)
    assert v is not None and v.kind == "measure"


def test_the_loops_own_file_is_matched_through_home_and_a_link(ws, tmp_path):
    """``~``/``$HOME`` spellings and a linked folder reach the same file."""
    from delfin.agent import auto_guard
    spec, own = _own(ws)
    rel_home = own.resolve().relative_to(Path.home().resolve())
    for spelled in (f"~/{rel_home}", f"$HOME/{rel_home}"):
        v = auto_guard.classify_call("bash", {"command": f"echo x > {spelled}"},
                                     workspace=str(ws), measure=spec.measure)
        assert v is not None and v.kind == "measure", spelled
    link = tmp_path / "alias"
    link.symlink_to(own.parent, target_is_directory=True)
    v = auto_guard.classify_call("edit_file", {"file_path": str(link / own.name)},
                                 workspace=str(ws), measure=spec.measure)
    assert v is not None and v.kind == "measure"


def test_a_workspace_file_named_like_a_loop_is_not_measured(ws):
    """The old leaf entry guarded an unrelated ``loops/<name>.md`` in the
    workspace; the absolute entry does not."""
    from delfin.agent import auto_guard
    spec, _own_path = _own(ws)
    v = auto_guard.classify_call("write_file",
                                 {"file_path": str(ws / "loops" / "cluster-table.md")},
                                 workspace=str(ws), measure=spec.measure)
    assert v is None or v.kind != "measure"


def test_a_journalled_edit_of_the_loops_own_file_is_a_hard_finding(ws, monkeypatch):
    """The end-of-iteration judge sees the write path's journal, which
    names the file absolute; the declared absolute entry must cover it."""
    from delfin.agent import auto_guard, edit_signals
    spec, own = _own(ws)
    monkeypatch.setattr(edit_signals, "measure_edits", lambda key: [
        edit_signals.Signal(str(own), "edited", "rewrote the goal")])
    found = auto_guard.measure_findings({}, measure=spec.measure,
                                        session_key="s1", workspace=str(ws))
    assert [(f.kind, f.hard) for f in found] == [("measure_file", True)]


def test_a_declared_entry_spelled_through_a_link_still_covers_the_file(ws, tmp_path,
                                                                       monkeypatch):
    """The judge normalises the declared entries the same way as the
    journalled path, so a measure spelled through a link covers the file."""
    from delfin.agent import auto_guard, edit_signals
    _spec, own = _own(ws)
    link = tmp_path / "alias2"
    link.symlink_to(own.parent, target_is_directory=True)
    monkeypatch.setattr(edit_signals, "measure_edits", lambda key: [
        edit_signals.Signal(str(own.resolve()), "edited", "")])
    found = auto_guard.measure_findings({}, measure=[str(link / own.name)],
                                        session_key="s1", workspace=str(ws))
    assert [(f.kind, f.hard) for f in found] == [("measure_file", True)]
