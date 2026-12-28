"""A KIT settings save keeps the file private and never clobbers a damaged
file; the CLI gate's state file is private from its first byte.

* kit_settings._atomic_write_json built the temp as a fixed
  settings.json.tmp under the process umask and never chmodded: a person
  who had set chmod 600 on ~/.delfin/settings.json got the umask's mode
  back from any remember_permission save (measured on origin/main
  3d5d8a2c6: 0o664). The file holds allow-patterns and granted
  directories. The same fixed name is used by
  user_settings._write_json_atomic, so two saves could rename each
  other's half-written temp into place.
* _save_block read the file through the lenient _read_json, which answers
  {} for corrupt JSON: one save replaced the WHOLE file -- every other
  namespace's keys -- with only the kit block, no copy kept. It now reads
  with state_file.read_json_for_write, which moves the damaged bytes aside
  under an .unreadable-* name.
* cli_gate wrote the gate state's temp at the umask's mode and chmodded
  it 0600 only afterwards -- with umask 0000 the state file (the session's
  granted directories) was briefly world-readable.

The behaviour tests are red on origin/main; the two CONTROL tests pin the
unchanged bytes and are green on both trees.
"""

from __future__ import annotations

import json
import os
import stat
import threading
from pathlib import Path

from delfin.agent import cli_gate, kit_settings


# ---------------------------------------------------------------------------
# kit: the mode of a 0600 settings file survives a save
# ---------------------------------------------------------------------------

def test_a_private_settings_file_stays_private_after_a_kit_save(tmp_path):
    """chmod 600 + persist_default_mode -> still 0600 (0o664 on base)."""
    p = tmp_path / "settings.json"
    p.write_text(json.dumps({"other": {"keep": 1}}), encoding="utf-8")
    os.chmod(p, 0o600)

    old = os.umask(0o022)
    try:
        kit_settings.persist_default_mode("plan", scope="user", user_path=p)
    finally:
        os.umask(old)

    assert stat.S_IMODE(p.stat().st_mode) == 0o600
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["kit"]["default_mode"] == "plan"
    assert data["other"] == {"keep": 1}


def test_a_new_settings_file_is_created_private(tmp_path):
    """No prior file: the fresh one is 0600, not the umask's mode."""
    p = tmp_path / "settings.json"
    old = os.umask(0o022)
    try:
        kit_settings.persist_extra_dir(tmp_path / "work", scope="user",
                                       user_path=p)
    finally:
        os.umask(old)
    assert stat.S_IMODE(p.stat().st_mode) == 0o600


def test_the_settings_save_formats_exactly_as_before(tmp_path):
    r"""CONTROL (green on base too): indent 2, sorted keys, \n end, \u escapes.

    The mode and temp fixes must not change what a correct save writes --
    a person's hand-edited file may not reformat under them.
    """
    p = tmp_path / "settings.json"
    p.write_text('{"kit": {"default_mode": "plan", "allow_patterns": '
                 '["z", "a\\u00e4"]}, "agent": {"model": "m"}}\n',
                 encoding="utf-8")
    kit_settings.persist_extra_dir("/tmp/work", scope="user", user_path=p)
    text = p.read_text(encoding="utf-8")
    data = json.loads(text)
    assert text.endswith("\n")
    assert "\\u00e4" in text
    assert text.index('"agent"') < text.index('"kit"')   # sort_keys
    assert '\n  "agent"' in text                         # indent=2
    assert data["kit"]["extra_workspace_dirs"] == ["/tmp/work"]


# ---------------------------------------------------------------------------
# kit: a damaged settings file is kept aside, never replaced by the kit block
# ---------------------------------------------------------------------------

def _asides(p: Path) -> list[Path]:
    return sorted(q for q in p.parent.iterdir() if "unreadable" in q.name)


def test_a_corrupt_settings_file_is_quarantined_not_overwritten(tmp_path):
    """settings.json == '{' + one save -> bytes rescued, fresh file valid.

    On base the save replaced the file with {'kit': ...}: every key the
    person had (the agent block, the ssh block, ...) was gone with no copy.
    """
    p = tmp_path / "settings.json"
    p.write_text("{", encoding="utf-8")

    kit_settings.persist_default_mode("plan", scope="user", user_path=p)

    assert len(_asides(p)) == 1, ("the damaged file was neither kept aside "
                                  "nor left intact: the save clobbered it")
    assert _asides(p)[0].read_text(encoding="utf-8") == "{"
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["kit"]["default_mode"] == "plan"


def test_a_settings_file_that_is_not_an_object_is_kept_aside(tmp_path):
    """settings.json == '[1]' parses, but is no settings object: on main
    _save_block's lenient read answered {} and the save wrote over it with
    no copy. The owner's shape check moves it aside like a parse error."""
    p = tmp_path / "settings.json"
    p.write_text("[1]", encoding="utf-8")
    kit_settings.persist_default_mode("plan", scope="user", user_path=p)
    assert [a.read_text(encoding="utf-8") for a in _asides(p)] == ["[1]"]
    assert json.loads(p.read_text(encoding="utf-8"))["kit"]["default_mode"] \
        == "plan"


def test_a_damaged_file_holds_every_persist_entry_point(tmp_path):
    """The rescue is in _save_block, so all six persist_*/remove_* paths
    share it, and the damage is rescued exactly once."""
    p = tmp_path / "settings.json"
    p.write_text("{broken", encoding="utf-8")
    for call in (
        lambda: kit_settings.persist_extra_dir("/x", user_path=p),
        lambda: kit_settings.remove_extra_dir("/x", user_path=p),
        lambda: kit_settings.persist_read_dir(tmp_path, user_path=p),
        lambda: kit_settings.persist_pattern("^pytest", user_path=p),
        lambda: kit_settings.remove_pattern("^pytest", user_path=p),
        lambda: kit_settings.persist_default_mode("plan", user_path=p),
    ):
        call()
    assert len(_asides(p)) == 1, "the first damage must be rescued exactly once"
    assert _asides(p)[0].read_text(encoding="utf-8") == "{broken"


# ---------------------------------------------------------------------------
# kit: the fixed settings.json.tmp name is gone
# ---------------------------------------------------------------------------

def test_two_saves_never_share_a_temp_name(tmp_path):
    """A stale temp of the OLD fixed name is left alone by a new save.

    On base the save opens exactly that name -- here it overwrites the
    stale placeholder with the kit block, which is the half-write window
    the owner's mkstemp name closes.
    """
    p = tmp_path / "settings.json"
    kit_settings.persist_default_mode("plan", scope="user", user_path=p)
    stale = p.with_suffix(".json.tmp")
    stale.write_text('{"stale": true}', encoding="utf-8")

    kit_settings.persist_extra_dir(tmp_path / "b", scope="user", user_path=p)

    assert json.loads(stale.read_text(encoding="utf-8")) == {"stale": True}
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["kit"]["default_mode"] == "plan"
    stale.unlink()


def test_parallel_saves_keep_every_write_whole(tmp_path):
    """8 threads x 3 saves under the lock: no writer raised, the final
    file parses, and no temp of the old fixed name lingers."""
    p = tmp_path / "settings.json"
    kit_settings.persist_default_mode("plan", scope="user", user_path=p)

    errors: list[BaseException] = []

    def worker(i: int) -> None:
        try:
            for n in range(3):
                mode = "plan" if (i + n) % 2 else "default"
                kit_settings.persist_default_mode(mode, scope="user",
                                                  user_path=p)
        except BaseException as exc:  # noqa: BLE001 — reported below
            errors.append(exc)

    threads = [threading.Thread(target=worker, args=(i,)) for i in range(8)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert not errors, f"a concurrent save raised: {errors[0]!r}"
    json.loads(p.read_text(encoding="utf-8"))
    assert not p.with_suffix(".json.tmp").exists()


# ---------------------------------------------------------------------------
# cli_gate: the gate state file is private from the first byte
# ---------------------------------------------------------------------------

def test_cli_gate_state_is_created_private(tmp_path, monkeypatch):
    """write_state -> 0600 under umask 0000, with the temp never wider.

    On base the temp took the umask's mode at write_text and was chmodded
    only afterwards (a fully world-readable window; the final file 0600).
    write_state's chmod of the STATE DIRECTORY to 0700 is legitimate and
    stays: only a chmod on a FILE inside the gate folder says the temp was
    written world-readable first.
    """
    gate_dir = tmp_path / "cli_gate"
    monkeypatch.setattr(cli_gate, "state_dir", lambda: gate_dir)
    late_chmods: list = []
    real_chmod = os.chmod

    def spy_chmod(path, mode, *a, **k):
        p = Path(str(path))
        if p.parent == gate_dir and p.name != gate_dir.name:
            # A chmod on a file that ALREADY holds bytes means the temp
            # sat at the umask's mode while it was readable: the owner
            # chmods its mkstemp temp while it is still empty.
            try:
                size = p.stat().st_size
            except OSError:
                size = 0
            if size > 0:
                late_chmods.append((p.name, mode))
        return real_chmod(path, mode, *a, **k)

    monkeypatch.setattr(os, "chmod", spy_chmod)
    old = os.umask(0o000)
    try:
        token = cli_gate.new_token()
        path = cli_gate.write_state(token, workspace=str(tmp_path),
                                    mode="default", can_ask=False)
    finally:
        os.umask(old)
    assert stat.S_IMODE(path.stat().st_mode) == 0o600
    assert late_chmods == [], (
        f"a chmod on a state file that already held bytes ({late_chmods}) "
        "means the temp sat at the umask's mode while readable; the owner "
        "sets 0600 on its empty temp before a byte is written")


def test_cli_gate_state_bytes_are_unchanged(tmp_path, monkeypatch):
    """CONTROL (green on base): compact json.dumps, one line, no final \n."""
    monkeypatch.setattr(cli_gate, "state_dir",
                        lambda: tmp_path / "cli_gate")
    token = cli_gate.new_token()
    path = cli_gate.write_state(token, workspace=str(tmp_path),
                                mode="plan", can_ask=True)
    text = path.read_text(encoding="utf-8")
    assert "\n" not in text
    assert text == json.dumps(json.loads(text))
