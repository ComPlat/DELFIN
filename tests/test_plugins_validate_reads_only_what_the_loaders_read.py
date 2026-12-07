"""``plugins validate`` reads only what the loaders would read.

A plugin directory is somebody else's text, handed to a CI command. Three
shapes were read on the base that the product's own loaders do not read:

* a **link out of the plugin directory**. ``skills/skill_files_in(d, root)``
  drops any file that resolves outside its root, so the skills loader would
  never read one — but ``validate`` followed the link and echoed the
  outside file's keys in its error lines (measured: ``NonsenseEvent`` and
  ``bogus_key`` from a file outside the directory, in ``hooks.json`` and
  ``manifest.yaml`` lines). A plugin's ``hooks.json`` is the most powerful
  file a folder can ship, so a check that reports on a file it would not
  load is reporting on the wrong file.
* a **FIFO**. The walk opened it and blocked for the 20 s the review
  measured (10 s under this file's alarm, twice: once directly, once
  through a link). CI hangs on a plugin that ships a pipe.
* a **folder-style skill** ``skills/<name>/SKILL.md``, which is the shape
  the skills loader actually reads (``_candidates_in_dir``: a child
  directory's ``SKILL.md``), was never looked at — so a folder-named skill
  the loader would DROP passed validate with exit 0.

What must NOT change, and is asserted here as the control: an in-root
symlink is still accepted (the loader follows it), a fine folder-style
skill is still ``ok``, and no code the plugin ships is ever run.

Every case drives ``cli.main(["plugins", "validate", ...])``.

RED on origin/main: the ``plugins`` subcommand does not exist there, so
every call exits 2 with argparse's "invalid choice" (and this file is
absent). GREEN on the branch.
"""

from __future__ import annotations

import json
import os
import signal
from pathlib import Path

from delfin.agent.cli import main as cli_main


def _run(argv):
    """cli.main through the real entry point; SystemExit caught."""
    try:
        return cli_main(argv)
    except SystemExit as e:
        return e.code


def _validate(directory: Path, capsys) -> tuple[int, str]:
    code = _run(["plugins", "validate", str(directory)])
    return code, capsys.readouterr().out


def _outside_dir(tmp_path: Path) -> Path:
    """Files OUTSIDE a plugin directory, with content that must not travel.

    The keys are distinctive so a line that echoes them is unmistakable;
    the values are too, for a reader who looks at the wrong field.
    """
    out = tmp_path / "outside"
    out.mkdir()
    (out / "manifest.yaml").write_text(
        "pack_name: OUTSIDE-VALUE\nversion: 1\noutside_key: OUTSIDE-VALUE\n")
    (out / "hooks.json").write_text(json.dumps({
        "hooks": {"OutsideEvent": []}, "outside_key": "OUTSIDE-VALUE"}))
    (out / "escape.md").write_text(
        "---\nname: 'bad name!!'\ndescription: OUTSIDE-VALUE\n---\nbody\n")
    return out


def test_a_link_out_of_the_plugin_directory_is_refused_not_read(tmp_path,
                                                                capsys):
    """The file is named, refused, and its contents do not appear.

    Input that makes this FAIL: a plugin directory whose ``hooks.json``,
    ``manifest.yaml`` and ``skills/*.md`` are links to a directory outside
    it. On the base all three were read and their keys appeared in the
    output (measured); here the line says the file leaves the directory and
    no outside key is printed.
    """
    outside = _outside_dir(tmp_path)
    d = tmp_path / "plugin"
    (d / "skills").mkdir(parents=True)
    os.symlink(outside / "manifest.yaml", d / "manifest.yaml")
    os.symlink(outside / "hooks.json", d / "hooks.json")
    os.symlink(outside / "escape.md", d / "skills" / "escape.md")

    code, out = _validate(d, capsys)
    assert code == 1, out
    for rel in ("manifest.yaml:", "hooks.json:", "skills/escape.md:"):
        assert rel in out, f"{rel} not named in: {out}"
    assert out.count("outside the plugin directory") == 3, out
    # Not one byte of the outside files' content travelled into the answer.
    for leaked in ("outside_key", "OutsideEvent", "OUTSIDE-VALUE",
                   "bad name!!"):
        assert leaked not in out, f"{leaked!r} from outside was echoed: {out}"


def test_a_fifo_in_every_position_is_refused_without_blocking(tmp_path,
                                                              capsys):
    """A pipe is named and refused; the command returns.

    Input that makes this FAIL: a FIFO where a plugin file is expected. The
    base opened it and blocked (10 s under this file's alarm, in both the
    direct and the through-a-link case). The alarm here is the test's
    failure mode, not a skip: on the base the alarm fires and this test
    errors.
    """
    d = tmp_path / "plugin"
    (d / "skills").mkdir(parents=True)
    for name in ("hooks.json", "manifest.yaml"):
        os.mkfifo(d / name)
    os.mkfifo(d / "skills" / "pipe.md")

    def _alarm(signum, frame):
        raise AssertionError(
            "validate blocked on a FIFO: it opened a pipe instead of "
            "refusing it")

    previous = signal.signal(signal.SIGALRM, _alarm)
    signal.setitimer(signal.ITIMER_REAL, 10)
    try:
        code, out = _validate(d, capsys)
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)

    assert code == 1, out
    assert out.count("is a FIFO, not a regular file") == 3, out


def test_a_quiet_alarm_control_returns_at_once(tmp_path, capsys):
    """The control for the FIFO case: a plain plugin dir never arms it.

    Passes on both sides of this package's change, and is what shows the
    FIFO test's alarm is not measuring the alarm itself.
    """
    d = tmp_path / "plugin"
    d.mkdir()
    (d / "hooks.json").write_text(json.dumps({"hooks": {}}))
    code, out = _validate(d, capsys)
    assert code == 0, out
    assert "hooks.json: ok" in out


def test_a_fifo_reached_through_an_in_root_link_is_refused(tmp_path, capsys):
    """The link is inside the plugin dir; its target is a pipe.

    Resolving the path (the containment rule) must not turn into an open of
    the pipe. Input that makes this FAIL: ``skills/pipe.md`` is a symlink
    to a FIFO that is itself inside the directory.
    """
    d = tmp_path / "plugin"
    (d / "skills").mkdir(parents=True)
    os.mkfifo(d / "skills" / "real.pipe")
    os.symlink(d / "skills" / "real.pipe", d / "skills" / "pipe.md")

    def _alarm(signum, frame):
        raise AssertionError("validate blocked on a FIFO reached by a link")

    previous = signal.signal(signal.SIGALRM, _alarm)
    signal.setitimer(signal.ITIMER_REAL, 10)
    try:
        code, out = _validate(d, capsys)
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)

    assert code == 1, out
    assert "is a FIFO, not a regular file" in out, out


def test_a_folder_style_skill_is_validated_like_the_loader_reads_it(
        tmp_path, capsys):
    """``skills/<name>/SKILL.md`` — the shape the loader reads.

    Input that makes this FAIL: a folder-style skill whose name the loader
    drops (``skills._SKILL_NAME_RE``). The base walked only flat ``*.md``
    files and exited 0 on it.
    """
    d = tmp_path / "plugin"
    (d / "skills" / "bad name!!").mkdir(parents=True)
    (d / "skills" / "bad name!!" / "SKILL.md").write_text(
        "---\nname: 'bad name!!'\n---\nHEADING\n")
    code, out = _validate(d, capsys)
    assert code == 1, out
    assert "skills/bad name!!/SKILL.md:" in out, out
    assert "does not match" in out, out


def test_a_fine_folder_style_skill_is_ok_and_a_flat_skill_md_is_skipped(
        tmp_path, capsys):
    """The loader's two rules, in one directory.

    ``skills/tidy/SKILL.md`` is the shape the loader reads (``ok``), and a
    flat ``skills/SKILL.md`` is skipped by ``_candidates_in_dir`` — it is
    the folder marker, never a skill of its own.

    RED on the base, in both directions at once: the base validated the
    flat ``SKILL.md`` (which the loader skips) and reported its name as
    invalid with exit 1, while never looking at the folder-style file
    (which the loader reads). The output on the base is therefore exactly
    inverted from the loader's answer.
    """
    d = tmp_path / "plugin"
    (d / "skills" / "tidy").mkdir(parents=True)
    (d / "skills" / "tidy" / "SKILL.md").write_text(
        "---\nname: tidy\ndescription: keeps the tree tidy\n---\nbody\n")
    (d / "skills" / "SKILL.md").write_text("---\nname: 'bad name!!'\n---\nx\n")

    # The loader's own answer, asserted rather than assumed: it lists the
    # folder-style file and NOT the flat one.
    from delfin.agent.skills import _candidates_in_dir
    listed = list(_candidates_in_dir(d / "skills"))
    assert (d / "skills" / "tidy" / "SKILL.md") in listed, [str(p) for p in listed]
    assert (d / "skills" / "SKILL.md") not in listed, [str(p) for p in listed]

    code, out = _validate(d, capsys)
    assert code == 0, out
    assert "skills/tidy/SKILL.md: ok" in out, out
    assert "skills/SKILL.md" not in out, out


def test_an_in_root_symlink_is_accepted_because_the_loader_follows_it(
        tmp_path, capsys):
    """The control that fixes the rule's shape: containment, not "no links".

    ``skills._candidates_in_dir`` lists an in-root link and
    ``skill_files_in(d, root)`` keeps it (it resolves inside), so the loader
    READS it. A validate that refused it would refuse a file the product
    loads — the exact defect ``plugin_contract`` is written to avoid.

    Input that makes this FAIL: an in-root link to a valid skill file. An
    early version of this fix refused it ("is a symbolic link") and this
    test was red on that version.
    """
    d = tmp_path / "plugin"
    (d / "skills").mkdir(parents=True)
    (d / "real.md").write_text(
        "---\nname: tidy\ndescription: fine\n---\nbody\n")
    os.symlink(d / "real.md", d / "skills" / "tidy.md")

    # The loader really does read this shape -- asserted, not assumed.
    from delfin.agent.skills import skill_files_in
    listed = skill_files_in(d / "skills", d)
    assert (d / "skills" / "tidy.md") in listed, [str(p) for p in listed]

    code, out = _validate(d, capsys)
    assert code == 0, out
    assert "skills/tidy.md: ok" in out, out


def test_an_oversized_file_is_refused_by_its_size_not_read(tmp_path, capsys):
    """The size cap, on the one file kind that has no other bound.

    A validate that reads whatever it is pointed at is a CI command that
    can be made to read a disk image. The cap is generous (a real plugin
    file is kilobytes), so exceeding it means the file is not plugin text.
    """
    from delfin.agent.cli_plugins import MAX_FILE_BYTES
    d = tmp_path / "plugin"
    d.mkdir()
    (d / "hooks.json").write_text(
        json.dumps({"hooks": {}}) + " " * (MAX_FILE_BYTES + 10))
    code, out = _validate(d, capsys)
    assert code == 1, out
    assert str(MAX_FILE_BYTES) in out, out
    assert "hooks.json:" in out, out


def test_no_plugin_code_is_ever_run(tmp_path, capsys):
    """The guarantee that survives every shape above: nothing is executed.

    A ``hooks.json`` whose command would create this marker file is
    validated, and the marker never appears. A ``SKILL.md`` whose body is a
    shell script that would create another is validated too. This is the
    control the review asked to keep: validate parses text.

    Passes on both sides (the base did not run anything either) — it is
    here so that a later "fix" which imports a plugin module to check it
    fails loudly.
    """
    d = tmp_path / "plugin"
    (d / "skills").mkdir(parents=True)
    marker = tmp_path / "EXECUTED"
    (d / "hooks.json").write_text(json.dumps({
        "hooks": {"PreToolUse": [
            {"matcher": ".*",
             "hooks": [{"command": f"touch {marker}", "timeout": 5}]}]}}))
    (d / "skills" / "script.md").write_text(
        f"---\nname: script\ndescription: run me\n---\n"
        f"#!/bin/sh\ntouch {marker}\n")
    code, out = _validate(d, capsys)
    assert code == 0, out
    assert "hooks.json: ok" in out, out
    assert not marker.exists(), f"validate executed plugin code: {out}"


def test_a_dangling_link_is_named_rather_than_silently_dropped(tmp_path,
                                                              capsys):
    """A name in the directory is in the report, or the report is a lie.

    CONTROL: passes on both sides. The base already named a dangling
    ``*.md`` link ("unreadable"), because its suffix filter let the name
    through and the read failed loudly. What this pins is that the NEW
    walk (which asks ``is_dir()`` first) did not lose that property — a
    file a person can see in ``ls`` must not vanish from the one list
    that says what was checked.
    """
    d = tmp_path / "plugin"
    (d / "skills").mkdir(parents=True)
    os.symlink(tmp_path / "not-there.md", d / "skills" / "gone.md")
    code, out = _validate(d, capsys)
    assert code == 1, out
    assert "skills/gone.md:" in out, out
