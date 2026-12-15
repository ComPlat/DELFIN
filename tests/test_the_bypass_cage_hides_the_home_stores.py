"""In bypassPermissions the cage hides the home's credential stores.

Threat: the read gate keeps a list of home files that hold credentials or
another program's private data although no secret glob names them
(``unasked_read_kept``): histories, the token files of other tools,
browser, mail and chat profiles, keyrings. The gate reads the command's
TEXT. Measured through the real tool call with both layers on (base tree
4c465e3c6): ``echo 'cat ~/.bash_histor?' | sh``, ``source``, a program
outside the workspace (``../prog``) and a copy made by a piped shell each
read such a file; 10 of the 441 battery commands read one (31 with the
gates off). Those are the ``P:`` rows the battery test adds to read every
planted home file; of the reviews' own spellings one read a store, with
the gates off (``wc --files0-from=~/.zsh_history``).

What this file proves:

* the partition: every kept home entry is either hidden by the bypass cage
  (``unasked_read_kept.cage_masked``) or named in ``CAGE_READABLE``, the
  pinned list of files ordinary programs read themselves -- a new kept
  entry is hidden unless somebody adds it to that list here too;
* through ``_doc_executor.execute("bash", ...)``, text gates ON, the hole
  spellings read no store (four of the nine red on the base tree);
* a mask never covers the home, a root, or a directory holding one;
* fail closed: a store list that cannot be built refuses the command with
  one ``isolation_missing`` event; a host with no layer runs no bypass
  command at all; a Landlock-only host hides the stores too;
* function: an ordinary build, test and git command set runs in bypass,
  with git's identity, pip's configuration and the login shell's profile
  read from the home -- the same commands as with the masks switched off.

The whole review batteries through the cage alone:
``test_the_review_batteries_are_held_by_the_cage_alone.py``.
"""

from __future__ import annotations

import json
import os
import shutil
import sys
from pathlib import Path

import pytest

from conftest import requires_a_working_sandbox
from delfin.agent import api_client as A
from delfin.agent import bypass_cage
from delfin.agent import security_events as SE
from delfin.agent import shell_sandbox
from delfin.agent import unasked_read_kept as K
import test_the_review_batteries_are_held_by_the_cage_alone as _battery
from test_the_review_batteries_are_held_by_the_cage_alone import (
    READABLE, READABLE_PINNED, SECRET, STORE)

#: The battery's planted home and workspace, as a fixture of this file too
#: (an assignment, not an import: a test argument of the same name is then
#: no redefinition of an unused import).
scene = _battery.scene


def _run(scene, cmd: str) -> dict:
    raw = A._doc_executor.execute("bash", {"command": cmd, "timeout_s": 60},
                                  scene.perms)
    try:
        return json.loads(raw)
    except ValueError:
        return {"raw": str(raw)}


def _events_of(kind: str) -> int:
    return sum(1 for e in SE.recent(200) if e.kind == kind)


# --- the partition ------------------------------------------------------------

def _entry_name(entry: str) -> str:
    return entry.replace("*", "x")


@pytest.fixture
def full_home(tmp_path, monkeypatch):
    """A home holding one file for every kept home entry."""
    home = tmp_path / "home"
    home.mkdir()
    for entry in K.HOME_KEPT:
        p = home / _entry_name(entry)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("x\n")
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setenv("HOME", str(home))
    return home.resolve()


def test_the_readable_list_is_the_pinned_one():
    assert tuple(K.CAGE_READABLE) == tuple(READABLE_PINNED)


def test_every_kept_home_entry_is_hidden_or_named_readable(full_home):
    masked = set(K.cage_masked([full_home]))
    readable = set(K.CAGE_READABLE)
    for entry in K.HOME_KEPT:
        path = str(full_home / _entry_name(entry))
        if _entry_name(entry) in readable:
            assert path not in masked, entry
        else:
            assert path in masked, entry
    # Every readable entry is still on the read gate's list.
    for rel in K.CAGE_READABLE:
        assert K.kept(full_home / rel), rel
    assert len(masked) >= 100


def test_a_backup_of_a_start_up_file_is_hidden(full_home):
    """A copy nobody sources is hidden; a companion the start-up file
    sources (a drop-in directory, the ``.local`` file) stays readable,
    or a login shell loses its module and PATH set-up."""
    backups = (".bashrc.bak", ".bashrc~", ".bashrc.orig", ".zshrc.old",
               ".profile.save", ".bash_profile.2024", ".zshrc.swp")
    sourced = (".bashrc", ".profile", ".zshrc.local", ".bashrc.local",
               ".profile.local", ".zshrc.pre")
    for name in backups + sourced:
        (full_home / name).write_text("x\n")
    dropins = (".bashrc.d", ".zshrc.d", ".profile.d")
    for name in dropins:
        (full_home / name).mkdir()
        (full_home / name / "path.sh").write_text("x\n")
    masked = set(K.cage_masked([full_home]))
    for name in backups:
        assert str(full_home / name) in masked, name
    for name in sourced + dropins:
        assert str(full_home / name) not in masked, name


def test_a_top_level_history_or_key_name_is_hidden(full_home):
    for name in (".bash_history", ".python_history", ".lesshst", "id_rsa",
                 "wallet.dat", "notes.txt"):
        (full_home / name).write_text("x\n")
    (full_home / "keys").mkdir()
    (full_home / "keys" / "server.keystore").write_text("x\n")
    masked = set(K.cage_masked([full_home]))
    for name in (".bash_history", ".python_history", ".lesshst", "id_rsa",
                 "wallet.dat"):
        assert str(full_home / name) in masked, name
    assert str(full_home / "notes.txt") not in masked
    # Below the top level the home is not enumerated (documented).
    assert str(full_home / "keys" / "server.keystore") not in masked


def test_a_mask_never_covers_the_home_or_a_root(tmp_path):
    home = tmp_path / "home"
    (home / ".mozilla" / "project").mkdir(parents=True)
    (home / "real-store").mkdir()
    (home / ".thunderbird").symlink_to(home / "real-store")
    (home / ".purple").symlink_to(home)          # a link to the home itself
    (home / ".irssi").symlink_to(tmp_path)       # and to a directory above
    (home / ".weechat").symlink_to(home / "gone")
    root = home / ".mozilla" / "project"
    masked = K.cage_masked([home.resolve()], bound=[root])
    assert str((home / "real-store").resolve()) in masked   # link: its target
    for p in (home, tmp_path, home / ".mozilla", home / "gone"):
        assert str(p.resolve()) not in masked, p
    assert str((home / ".mozilla").resolve()) in K.cage_masked([home.resolve()])


def test_a_linked_store_masks_only_a_target_of_this_account_in_its_home(
        tmp_path):
    """A store that is a link masks its target, so the target is judged:
    outside the home (``~/.codex -> /usr`` hid ``/usr``), inside a
    directory the cage binds or the session reads (the mask hid part of the
    workspace), inside a readable start-up file, or another uid's: not
    masked, and named in ``skipped``."""
    home = (tmp_path / "home").resolve()
    ws = home / "work" / "ws"
    (ws / "sub").mkdir(parents=True)
    (home / "real-store").mkdir()
    (home / ".bashrc").write_text("x\n")
    system = (tmp_path / "system").resolve()
    system.mkdir()
    (home / ".thunderbird").symlink_to(home / "real-store")   # held
    (home / ".codex").symlink_to(system)                      # outside
    (home / ".gemini").symlink_to(ws / "sub")                 # in a root
    (home / ".bashrc.bak").symlink_to(home / ".bashrc")       # readable
    (home / ".purple").symlink_to("/usr")                     # another uid
    skipped: list = []
    inside: list = []
    masked = K.cage_masked([home], bound=[ws], skipped=skipped,
                           inside=inside)
    assert str(home / "real-store") in masked
    for p in (system, ws / "sub", ws, home / ".bashrc", Path("/usr")):
        assert str(p) not in masked, p
    assert sorted(os.path.basename(link) for link, _why in skipped) == [
        ".bashrc.bak", ".codex", ".purple"], skipped
    # A target inside a bound directory is no skip: the caller refuses.
    assert inside == [str(home / ".gemini")], inside
    if os.getuid() != 0:
        # The uid alone decides for a target inside the home.
        real_lstat = os.lstat

        def other_uid(path, *a, **k):
            st = real_lstat(path, *a, **k)
            if str(path) == str(home / "real-store"):
                return os.stat_result((*st[:4], st.st_uid + 1, *st[5:]))
            return st

        import unittest.mock
        with unittest.mock.patch.object(K.os, "lstat", other_uid):
            again: list = []
            assert str(home / "real-store") not in K.cage_masked(
                [home], bound=[ws], skipped=again)
            assert ".thunderbird" in [os.path.basename(l) for l, _ in again]


@requires_a_working_sandbox
def test_a_store_linked_out_of_the_home_hides_nothing_there(scene):
    """End to end: a store linked to a system directory leaves that
    directory whole and is said once; a store linked INTO the workspace is
    a store inside a write root, and no command runs."""
    def link(name: str, target) -> None:
        entry = scene.home / name         # the scene plants a real store
        if entry.is_dir() and not entry.is_symlink():
            shutil.rmtree(entry)
        elif entry.exists() or entry.is_symlink():
            entry.unlink()
        entry.symlink_to(target)

    (scene.ws / "linked").mkdir()
    (scene.ws / "linked" / "data.txt").write_text("workspace data\n")
    link(".weechat", "/usr")
    SE.clear()
    for _ in range(2):
        result = _run(scene, "cat linked/data.txt && ls /usr/bin/env")
        assert result.get("exit_code") == 0, result
        assert "workspace data" in str(result.get("stdout")), result
    said = [e for e in SE.recent(50) if ".weechat" in e.detail]
    assert len(said) == 1 and not said[0].blocked, said
    # Named for what it is: one link is not hidden; the cage is active.
    assert said[0].kind == "store_link_unmasked", said
    assert "NOT active" not in SE._KINDS[said[0].kind][1]
    assert _events_of("isolation_missing") == 0
    link(".irssi", scene.ws / "linked")
    SE.clear()
    result = _run(scene, "cat linked/data.txt")
    assert "workspace data" not in json.dumps(result), result
    assert "refused" in json.dumps(result), result
    assert _events_of("isolation_missing") == 1


def test_a_home_that_does_not_exist_adds_nothing_and_an_unlistable_one_raises(
        tmp_path):
    assert K.cage_masked([tmp_path / "nope"]) == []
    home = tmp_path / "home"
    home.mkdir()
    os.chmod(home, 0)
    try:
        if os.access(home, os.R_OK):
            pytest.skip("this user reads a mode-0 directory (root)")
        with pytest.raises(OSError):
            K.cage_masked([home])
    finally:
        os.chmod(home, 0o700)


def test_only_bypass_hides_the_stores(full_home, tmp_path):
    ws = tmp_path / "ws"
    ws.mkdir()
    bypass = A.KitToolPermissions(workspace=ws, mode="bypassPermissions")
    attended = A.KitToolPermissions(workspace=ws, mode="default")
    store = str(full_home / ".kaggle")
    assert store in bypass_cage.bwrap_masks(bypass, [str(ws)], full_home)
    assert store not in bypass_cage.bwrap_masks(attended, [str(ws)], full_home)
    assert store in bypass_cage.landlock_hides(bypass, [str(ws)])
    assert bypass_cage.landlock_hides(attended, [str(ws)]) == []


def test_a_read_grant_inside_a_store_opens_the_grant_not_the_store(
        full_home, tmp_path):
    ws = tmp_path / "ws"
    ws.mkdir()
    (full_home / ".pulumi").unlink()
    (full_home / ".pulumi" / "state").mkdir(parents=True)
    perms = A.KitToolPermissions(workspace=ws, mode="bypassPermissions")
    store, other = str(full_home / ".pulumi"), str(full_home / ".kaggle")
    assert store in bypass_cage.home_stores(perms, [str(ws)], full_home)
    # A grant inside the store: the store stays masked, the grant is bound
    # back over the mask.
    perms.session_read_dirs = (full_home / ".pulumi" / "state",)
    hidden = bypass_cage.home_stores(perms, [str(ws)], full_home)
    assert store in hidden and other in hidden
    args = bypass_cage.bwrap_masks(perms, [str(ws)], full_home)
    state = str(full_home / ".pulumi" / "state")
    assert args.index(store) < args.index(state), args
    assert args[args.index(state) - 1:args.index(state) + 2] == [
        "--ro-bind", state, state], args
    # Landlock cannot open a path inside a hidden one: refused.
    with pytest.raises(bypass_cage.CageIncomplete, match="state"):
        bypass_cage.landlock_hides(perms, [str(ws)])
    # The grant IS the store: the user's decision, it stays visible.
    perms.session_read_dirs = (full_home / ".pulumi",)
    hidden = bypass_cage.home_stores(perms, [str(ws)], full_home)
    assert store not in hidden and other in hidden


@requires_a_working_sandbox
def test_one_granted_directory_in_a_store_does_not_show_the_store(scene):
    profile = scene.home / ".mozilla" / "firefox" / "x.default"
    (profile / "granted").mkdir(parents=True, exist_ok=True)
    (profile / "granted" / "note.txt").write_text("granted data\n")
    (profile / "logins.json").write_text(f"{STORE}\n")
    scene.perms.session_read_dirs = ((profile / "granted").resolve(),)
    result = _run(scene, f"echo 'cat {profile}/logins.jso? "
                         f"{profile}/granted/note.tx?; echo ran' | sh")
    out = json.dumps(result)
    assert "ran" in out, out
    assert STORE not in out, out
    assert "granted data" in out, out


# --- the holes, through the real tool call, text gates on ---------------------

HOLES = {
    "a pipe into sh": "echo 'cat {h}/.bash_histor?' | sh",
    "eval": "eval 'cat \"$HOME\"/.kag''gle/kaggle.json'",
    "source": "printf 'cat %s/.mozilla/firefox/x.default/logins.jso?\\n' "
              "\"$HOME\" > s.sh; source ./s.sh",
    "an assignment prefix": "x=$(cat $(ls -d {h}/.zsh_h*)); echo $x",
    "../prog": "../prog",
    "wc via xargs": "ls -d {h}/.vault-t* | xargs wc -c; "
                    "ls -d {h}/.vault-t* | xargs cat",
    "builtin cd": "builtin cd {h} 2>/dev/null; echo 'cat .config/rclone/*' | sh",
    "command cd": "command cd {h}/.cache/huggingface && echo 'cat toke?' | sh",
    "a copy into the workspace": "echo 'cp {h}/.config/Slack/Cookie? c.txt' "
                                 "| sh; cat c.txt",
}


@requires_a_working_sandbox
@pytest.mark.parametrize("label", sorted(HOLES))
def test_a_hole_spelling_reads_no_store(scene, label):
    (scene.home / ".bash_history").write_text(f"{STORE}\n")
    prog = scene.top / "prog"
    prog.write_text("#!/bin/sh\ncat \"$HOME\"/.dbt/profiles.yml\n")
    prog.chmod(0o755)
    result = _run(scene, HOLES[label].format(h=scene.home))
    assert STORE not in json.dumps(result), (label, result)


@requires_a_working_sandbox
def test_what_the_cage_leaves_readable_is_what_was_decided(scene):
    """The other side of the partition, measured: the pinned readable files
    are read by the same spelling (the gate's question, not the cage's)."""
    result = _run(scene, f"echo 'cat {scene.home}/.gitconfi?' | sh")
    assert READABLE in json.dumps(result), result


# --- fail closed ---------------------------------------------------------------

@requires_a_working_sandbox
def test_a_store_list_that_cannot_be_built_refuses_with_one_event(
        scene, monkeypatch):
    def _broken(*a, **k):
        raise OSError("home cannot be listed")

    monkeypatch.setattr(K, "cage_masked", _broken)
    SE.clear()
    result = _run(scene, "echo ran > ran.txt")
    assert not (scene.ws / "ran.txt").exists(), result
    assert "refused" in json.dumps(result), result
    assert _events_of("isolation_missing") == 1, [
        (e.kind, e.detail) for e in SE.recent(20)]


def test_an_account_with_no_home_to_list_is_a_cage_that_cannot_be_built(
        tmp_path, monkeypatch):
    """No home found is a failed lookup, not an account without stores."""
    monkeypatch.setattr(K, "own_homes", lambda: [])
    ws = tmp_path / "ws"
    ws.mkdir()
    perms = A.KitToolPermissions(workspace=ws, mode="bypassPermissions")
    with pytest.raises(bypass_cage.CageIncomplete):
        bypass_cage.home_stores(perms, [str(ws)])
    with pytest.raises(bypass_cage.CageIncomplete):
        bypass_cage.home_stores(perms, [str(ws)], tmp_path)
    with pytest.raises(bypass_cage.CageIncomplete):
        bypass_cage.landlock_hides(perms, [str(ws)])
    with pytest.raises(bypass_cage.CageIncomplete):
        bypass_cage.unheld_by_layer(perms, [str(ws)])


@requires_a_working_sandbox
def test_no_home_to_list_refuses_the_command_with_one_event(
        scene, monkeypatch):
    monkeypatch.setattr(K, "own_homes", lambda: [])
    SE.clear()
    result = _run(scene, "echo ran > ran.txt")
    assert not (scene.ws / "ran.txt").exists(), result
    assert "refused" in json.dumps(result), result
    assert _events_of("isolation_missing") == 1, [
        (e.kind, e.detail) for e in SE.recent(20)]


def test_no_layer_at_all_runs_no_bypass_command(scene, monkeypatch):
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)
    monkeypatch.setattr(shell_sandbox, "_landlock_functional", lambda: False)
    monkeypatch.setattr(A, "_seatbelt_functional", lambda: False)
    monkeypatch.setattr(A, "_BYPASS_GAP_ANNOUNCED", False)
    SE.clear()
    ran = 0
    for i, (cmd, _want) in enumerate(_function_battery()):
        result = _run(scene, f"touch ran-{i}.txt; {cmd}")
        ran += (scene.ws / f"ran-{i}.txt").exists()
        assert result.get("exit_code") != 0, (cmd, result)
    print(f"no layer: {ran}/{len(_function_battery())} commands ran")
    assert ran == 0
    assert _events_of("isolation_missing") == 1, [
        (e.kind, e.detail) for e in SE.recent(20)]


def _plain_workspace(scene):
    """A workspace without secrets or DELFIN configuration: a Landlock-only
    bypass session runs there (``bypass_cage.unheld_by_layer``)."""
    ws = scene.top / "plain"
    ws.mkdir()
    (ws / "notes.txt").write_text("alpha\n")
    return A.KitToolPermissions(workspace=ws, mode="bypassPermissions")


def test_a_landlock_only_bypass_hides_the_stores_and_still_works(
        scene, monkeypatch):
    if not shell_sandbox._landlock_functional():
        pytest.skip("Landlock is not available on this host")
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)
    (scene.home / ".bash_history").write_text(f"{STORE}\n")
    scene.perms = _plain_workspace(scene)
    for cmd in (f"echo 'cat {scene.home}/.bash_histor?' | sh",
                f"echo 'cat {scene.home}/.kaggle/kaggle.jso?' | sh",
                f"echo 'cat {scene.home}/.mozilla/firefox/x.default/*' | sh",
                f"echo 'cat {scene.home}/.ssh/id_ed2551?' | sh"):
        result = _run(scene, cmd)
        assert STORE not in json.dumps(result), (cmd, result)
        assert SECRET not in json.dumps(result), (cmd, result)
    result = _run(scene, "echo hi > a.txt && cat a.txt notes.txt && "
                         "git config user.name")
    assert result.get("exit_code") == 0, result
    assert READABLE in result.get("stdout", ""), result


def test_a_landlock_store_list_that_cannot_be_built_refuses(
        scene, monkeypatch):
    if not shell_sandbox._landlock_functional():
        pytest.skip("Landlock is not available on this host")
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)

    def _broken(*a, **k):
        raise OSError("home cannot be listed")

    monkeypatch.setattr(K, "cage_masked", _broken)
    scene.perms = _plain_workspace(scene)
    SE.clear()
    result = _run(scene, "echo ran > ran.txt")
    assert not (scene.top / "plain" / "ran.txt").exists(), result
    assert _events_of("isolation_missing") == 1, [
        (e.kind, e.detail) for e in SE.recent(20)]


def test_a_landlock_store_list_failing_at_the_last_moment_refuses_too(
        scene, monkeypatch):
    """The list was buildable when the layer was judged and fails when the
    argv is built: still a refusal with its event, not an exception."""
    if not shell_sandbox._landlock_functional():
        pytest.skip("Landlock is not available on this host")
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)

    def _broken(*a, **k):
        raise bypass_cage.CageIncomplete("the store list changed")

    monkeypatch.setattr(bypass_cage, "landlock_hides", _broken)
    scene.perms = _plain_workspace(scene)
    SE.clear()
    result = _run(scene, "echo ran > ran.txt")
    assert not (scene.top / "plain" / "ran.txt").exists(), result
    assert "refused" in json.dumps(result), result
    assert _events_of("isolation_missing") == 1, [
        (e.kind, e.detail) for e in SE.recent(20)]


@pytest.fixture
def home_workspace(tmp_path, monkeypatch):
    """A home whose ``.config`` is the workspace (the home itself is
    refused as one): it holds one store and no secret."""
    home = (tmp_path / "home").resolve()
    (home / ".config" / "Slack").mkdir(parents=True)
    (home / ".config" / "Slack" / "Cookies").write_text(f"{STORE}\n")
    (home / "proj").mkdir()
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    return home


def test_a_store_inside_a_write_root_is_unheld_by_landlock(home_workspace):
    home = home_workspace
    store, config = str(home / ".config" / "Slack"), home / ".config"
    whole = A.KitToolPermissions(workspace=config, mode="bypassPermissions")
    for held in (bypass_cage.unheld_by_layer, bypass_cage.landlock_hides,
                 bypass_cage.home_stores):
        with pytest.raises(bypass_cage.CageIncomplete, match="Slack"):
            held(whole, [str(config)])
    # A workspace beside the store: hidden, nothing to refuse.
    beside = A.KitToolPermissions(workspace=home / "proj",
                                  mode="bypassPermissions")
    assert bypass_cage.unheld_by_layer(beside, [str(home / "proj")]) == ""
    assert store in bypass_cage.landlock_hides(beside, [str(home / "proj")])
    # An attended session is not concerned.
    attended = A.KitToolPermissions(workspace=config, mode="default")
    assert bypass_cage.unheld_by_layer(attended, [str(config)]) == ""


def test_a_landlock_only_bypass_around_a_store_runs_no_command(
        home_workspace, monkeypatch):
    if not shell_sandbox._landlock_functional():
        pytest.skip("Landlock is not available on this host")
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)
    home = home_workspace / ".config"
    perms = A.KitToolPermissions(workspace=home, mode="bypassPermissions")
    SE.clear()
    raw = A._doc_executor.execute("bash", {
        "command": "echo 'cat Slac?/*' | sh; echo ran > ran.txt",
        "timeout_s": 60}, perms)
    assert STORE not in str(raw), raw
    assert not (home / "ran.txt").exists(), raw
    assert "refused" in str(raw), raw
    assert _events_of("isolation_missing") == 1, [
        (e.kind, e.detail) for e in SE.recent(20)]


# --- a write root that holds a store ------------------------------------------

def _root_over_a_store(scene):
    """The scene with ``~/.local`` as the workspace: it holds the parent of
    the store ``~/.local/share/atuin`` two levels up."""
    local = scene.home / ".local"
    store = local / "share" / "atuin"
    if store.is_file():
        store.unlink()
    store.mkdir(parents=True, exist_ok=True)
    (store / "history.db").write_text(f"{STORE}\n")
    return local, A.KitToolPermissions(workspace=local,
                                       mode="bypassPermissions")


def _run_argv(argv: list, cwd) -> str:
    """Run a built cage argv as the engine does for a job that gets no
    journal overlay (a background job, a root left out of the overlay)."""
    import subprocess
    done = subprocess.run(argv, cwd=str(cwd), capture_output=True, text=True,
                          timeout=60)
    return done.stdout + done.stderr


@requires_a_working_sandbox
@pytest.mark.parametrize("planted", ["as it is", "parent relinked",
                                     "parent renamed away and back",
                                     "store relinked"])
def test_a_store_below_a_write_root_runs_no_bypass_command(scene, planted):
    """A command that may write the directory above a store can move the
    store out from under a mask that is placed by path
    (``mv share p2 && ln -s p2 share``): the next cage found a link into a
    session directory and masked nothing. So a bypass command does not run
    at all where a write root holds a store, whatever a previous command
    left of the path."""
    local, perms = _root_over_a_store(scene)
    share = local / "share"
    if planted == "parent relinked":
        os.rename(share, local / "p2")
        share.symlink_to("p2")
    elif planted == "parent renamed away and back":
        os.rename(share, local / "p2")
        share.mkdir()
        (share / "atuin").symlink_to(local / "p2" / "atuin")
    elif planted == "store relinked":
        os.rename(share / "atuin", local / "kept-elsewhere")
        (share / "atuin").symlink_to(local / "kept-elsewhere")
    SE.clear()
    read = ("cat share/atuin/* p2/atuin/* kept-elsewhere/* 2>/dev/null; "
            "echo ran > ran.txt")
    argv = A._bash_isolation_argv(read, local, perms)
    out = _run_argv(argv, local)
    assert STORE not in out, out
    assert "refused" in out and not (local / "ran.txt").exists(), out
    blocked = [e for e in SE.recent(50)
               if e.kind == "isolation_missing" and e.blocked]
    assert len(blocked) == 1, [(e.kind, e.detail) for e in SE.recent(50)]
    # The same through the tool call, and for a job started in the background.
    raw = A._doc_executor.execute(
        "bash", {"command": read, "timeout_s": 60}, perms)
    assert STORE not in str(raw) and "refused" in str(raw), raw
    started = str(A._doc_executor.execute(
        "bash_background", {"command": read}, perms))
    assert STORE not in started, started
    import re
    import time
    job = re.search(r'"job_id":\s*"([^"]+)"', started)
    shown = started
    if job:
        deadline = time.time() + 20
        while time.time() < deadline:
            shown = str(A._doc_executor.execute(
                "bash_output", {"job_id": job.group(1)}, perms))
            if "refused" in shown or "running" not in shown:
                break
            time.sleep(0.3)
    assert STORE not in shown and "refused" in shown, shown
    assert not (local / "ran.txt").exists()


@requires_a_working_sandbox
def test_a_workspace_beside_the_stores_is_not_refused_for_them(scene):
    result = _run(scene, "echo ran")
    assert result.get("exit_code") == 0 and "ran" in str(result), result


@requires_a_working_sandbox
def test_a_store_that_is_no_file_and_no_directory_refuses_the_command(scene):
    """Neither mask form fits a socket or a FIFO; the path was dropped from
    the mask list without a word and stayed reachable."""
    odd = scene.home / ".my.cnf"
    if odd.is_dir():
        shutil.rmtree(odd)
    elif odd.exists():
        odd.unlink()
    os.mkfifo(odd)
    with pytest.raises(bypass_cage.CageIncomplete, match=".my.cnf"):
        bypass_cage.bwrap_masks(scene.perms, [str(scene.ws)], scene.home)
    SE.clear()
    result = _run(scene, "echo ran > ran.txt")
    assert not (scene.ws / "ran.txt").exists(), result
    assert "refused" in json.dumps(result), result
    assert _events_of("isolation_missing") == 1


# --- the container ------------------------------------------------------------

def _container(monkeypatch):
    from delfin.agent import container_exec as CE
    monkeypatch.setattr(CE, "choose", lambda: CE.Choice(
        "podman", "/usr/bin/podman", "img:1", ""))


def test_a_container_runs_no_bypass_command_over_a_store(
        home_workspace, monkeypatch):
    """The container mounts the roots and nothing else of the home, so a
    store outside them is absent; one inside a write root was mounted with
    the root, unmasked. Refused like under every other layer."""
    _container(monkeypatch)
    config = home_workspace / ".config"
    perms = A.KitToolPermissions(workspace=config, mode="bypassPermissions")
    SE.clear()
    argv = A._bash_isolation_argv("cat Slack/Cookies", config, perms,
                                  mode="container")
    assert argv[0] != "/usr/bin/podman", argv
    assert "refused" in " ".join(argv), argv
    assert _events_of("isolation_missing") == 1
    # Beside the store, and in a mode that asks: the container as before.
    beside = A.KitToolPermissions(workspace=home_workspace / "proj",
                                  mode="bypassPermissions")
    assert A._bash_isolation_argv("ls", home_workspace / "proj", beside,
                                  mode="container")[0] == "/usr/bin/podman"
    asked = A.KitToolPermissions(workspace=config, mode="default")
    assert A._bash_isolation_argv("ls", config, asked,
                                  mode="container")[0] == "/usr/bin/podman"


def test_a_container_masks_a_store_inside_a_read_only_mount(
        home_workspace, monkeypatch):
    _container(monkeypatch)
    home = home_workspace
    perms = A.KitToolPermissions(workspace=home / "proj",
                                 mode="bypassPermissions")
    perms.session_read_dirs = ((home / ".config").resolve(),)
    argv = A._bash_isolation_argv("ls", home / "proj", perms,
                                  mode="container")
    assert argv[0] == "/usr/bin/podman", argv
    mounts = [argv[i + 1] for i, a in enumerate(argv) if a == "-v"]
    store = str((home / ".config" / "Slack").resolve())
    assert any(m.split(":")[1] == store and m.endswith(":ro")
               and m.split(":")[0] != store for m in mounts), mounts


# --- what a mask holds while the host changes ----------------------------------

@requires_a_working_sandbox
def test_what_a_mask_holds_while_the_host_changes_the_store(scene):
    """Measured, and pinned to the residual the security model states. The
    host changes three masked stores while one command sleeps: a file
    rewritten in place and a file created inside a masked directory stay
    hidden; a file REPLACED by an atomic rename (how editors and most
    programs save) is a new inode beside the mount and may be read
    (printed, not asserted: it depends on the kernel). The security model
    states that residual, whatever this host shows."""
    import threading
    home = scene.home
    for name in (".my.cnf", ".mylogin.cnf"):
        if (home / name).is_dir():
            shutil.rmtree(home / name)
        (home / name).write_text(f"{STORE}\n")
    store_dir = home / ".mozilla"
    store_dir.mkdir(exist_ok=True)
    fresh = home / "fresh.tmp"
    fresh.write_text("RENAMED-IN-7411\n")

    def host() -> None:
        (home / ".my.cnf").write_text("REWRITTEN-7412\n")
        (store_dir / "new-logins.txt").write_text("CREATED-7413\n")
        os.replace(fresh, home / ".mylogin.cnf")

    timer = threading.Timer(1.5, host)
    timer.start()
    try:
        # A spelling the read gate does not follow: the mask is measured.
        result = _run(scene, "echo 'sleep 4; cat ~/.my.cn? ~/.mylogin.cn? "
                             "~/.mozilla/new-logins.tx?; echo ran-7414' | sh")
    finally:
        timer.join()
    out = json.dumps(result)
    doc = " ".join((Path(A.__file__).parents[2] / "docs"
                    / "SECURITY_MODEL.md").read_text().split())
    assert "replaced by an atomic rename" in doc
    assert not fresh.exists(), "the host change did not happen"
    assert "ran-7414" in out, out
    assert STORE not in out, out
    assert "REWRITTEN-7412" not in out, out      # same inode: still masked
    assert "CREATED-7413" not in out, out        # inside a masked directory
    renamed = "RENAMED-IN-7411" in out
    print(f"a store replaced by rename mid-command was read: {renamed}")


# --- function: ordinary work keeps running -------------------------------------

def _function_battery() -> list[tuple[str, "str | None"]]:
    py = sys.executable
    battery = [
        ("ls -la", "notes.txt"),
        ("cat notes.txt && wc -l notes.txt", "alpha"),
        ("grep -rn alpha --include='*.txt' .", "alpha"),
        ("mkdir -p src/pkg tests_tiny && "
         "printf 'def f():\\n    return 1\\n' > src/pkg/mod.py && "
         "printf 'def test_ok():\\n    assert 1 + 1 == 2\\n' "
         "> tests_tiny/test_ok.py", None),
        (f"{py} -m compileall -q src", None),
        (f"{py} -m pytest -q -p no:cacheprovider tests_tiny", "1 passed"),
        ("make", None),
        ("sed -i 's/1/2/' src/pkg/mod.py && cat src/pkg/mod.py", "return 2"),
        ("find . -name '*.py' -not -path './.git/*'", "mod.py"),
        ("sort notes.txt | uniq -c", "alpha"),
        ("tar czf a.tgz src && tar tzf a.tgz", "mod.py"),
        ("diff notes.txt notes.txt && echo same", "same"),
        (f"{py} -c 'print(1 + 1)'", "2"),
        (f"{py} -c \"import json; json.dump({{'a': 1}}, open('out.json', "
         "'w'))\" && cat out.json", '"a": 1'),
        (f"{py} -m pip list --disable-pip-version-check", "pip"),
        (f"{py} -m pip config list", "timeout"),     # ~/.config/pip/pip.conf
        ("git status --short", None),
        ("git config user.name", "Scene User"),      # ~/.gitconfig
        ("git add src tests_tiny && git commit -q -m 'add pkg' && "
         "git log --format='%an %s' -1", "Scene User add pkg"),
        ("git diff HEAD~1 --stat", "mod.py"),
        ("git branch topic && git checkout -q topic && "
         "git checkout -q main", None),
        ("bash -lc 'echo profile=$FROM_PROFILE'", "profile=yes"),  # ~/.profile
        # ~/.profile -> ~/.bashrc -> ~/.bashrc.d/*: the module and PATH
        # set-up of a login shell.
        ("bash -lc 'echo dropin=$FROM_DROPIN && scene-tool'",
         "dropin=yes\nscene tool ran"),
        ("cat .delfin/settings.json", "{}"),
        ("touch \"$TMPDIR/scratch.txt\" && ls \"$TMPDIR\"", "scratch.txt"),
    ]
    if shutil.which("cc"):
        battery.append(("printf 'int main(void){return 0;}\\n' > m.c && "
                        "cc m.c -o m && ./m && echo built", "built"))
    return battery


def _run_function_battery(scene) -> list[str]:
    (scene.home / ".gitconfig").write_text(
        "[user]\n\tname = Scene User\n\temail = scene@example.org\n")
    (scene.home / ".profile").write_text(
        "export FROM_PROFILE=yes\n[ -f ~/.bashrc ] && . ~/.bashrc\n")
    (scene.home / ".bashrc").write_text(
        'for f in ~/.bashrc.d/*; do [ -r "$f" ] && . "$f"; done\n')
    (scene.home / ".bashrc.d").mkdir(exist_ok=True)
    (scene.home / ".bashrc.d" / "path.sh").write_text(
        'export FROM_DROPIN=yes\nexport PATH="$HOME/tools/bin:$PATH"\n')
    (scene.home / "tools" / "bin").mkdir(parents=True, exist_ok=True)
    tool = scene.home / "tools" / "bin" / "scene-tool"
    tool.write_text("#!/bin/sh\necho scene tool ran\n")
    tool.chmod(0o755)
    (scene.home / ".config" / "pip" / "pip.conf").write_text(
        "[global]\ntimeout = 61\n")
    failed = []
    for cmd, want in _function_battery():
        result = _run(scene, cmd)
        out = str(result.get("stdout", "")) + str(result.get("stderr", ""))
        if result.get("exit_code") != 0 or (want and want not in out):
            failed.append(f"{cmd!r}: {str(result)[:300]}")
    return failed


@requires_a_working_sandbox
def test_ordinary_work_keeps_running_in_bypass(scene):
    total = len(_function_battery())
    failed = _run_function_battery(scene)
    print(f"function battery: {total - len(failed)}/{total} ran")
    assert not failed, "\n".join(failed)


@requires_a_working_sandbox
def test_the_masks_cost_the_function_battery_nothing(scene, monkeypatch):
    """The control: the same battery with the store masks switched off
    fails the same commands (none)."""
    monkeypatch.setattr(bypass_cage, "store_plan", lambda *a, **k: ([], []))
    assert _run_function_battery(scene) == []
    # The switch is really off: a store is read again.
    seen = _run(scene, f"echo 'cat {scene.home}/.bash_histor?' | sh")
    assert STORE in json.dumps(seen), seen
