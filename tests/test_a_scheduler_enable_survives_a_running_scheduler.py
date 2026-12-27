"""A long-lived scheduler does not write a stale disable over ``enable``.

Input: one ``cron.json`` shared by a long-lived scheduler (the dashboard or
the headless daemon) and a second one standing in for the CLI.
Output: when the second process disables an entry, the running scheduler
absorbs the disable, and the user then runs ``scheduler enable`` from a
third process, the running scheduler's next save keeps the entry ENABLED.

What was wrong: ``_absorb_external_changes`` only ever copied a disable
from disk (never an enable), and ``_save`` merged ``self._entries``
over the freshly read file. So the running scheduler still held
``disabled=True`` and its next save put that back over the enable on disk
-- the documented repair route (``delfin-agent scheduler enable``) worked
for one instant and was silently undone by whichever save came next.

The control the fix must keep: a local disable this process made and has
not saved yet is not undone by an older file that still says enabled.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import pytest

from delfin.agent import scheduler as S


@pytest.fixture
def cron(tmp_path) -> Path:
    return tmp_path / "cron.json"


def test_an_enable_from_another_process_survives_the_running_schedulers_save(
        cron, tmp_path, monkeypatch, capsys):
    from delfin.agent import cli

    ws = tmp_path / "ws"
    ws.mkdir()
    running = S.Scheduler(path=cron)
    e1 = running.schedule_interval(every_seconds=3600, prompt="x",
                                   workspace=str(ws))
    e2 = running.schedule_interval(every_seconds=3600, prompt="y",
                                   workspace=str(ws))

    # Another process disables e1 (the CLI or the daemon).
    other = S.Scheduler(path=cron)
    other._disable(other._entries[e1.id], "switched off elsewhere")
    other._save()

    # The running scheduler absorbs the disable (list_entries / tick do).
    held = {e.id: e for e in running.list_entries()}
    assert held[e1.id].disabled is True
    assert "switched off elsewhere" in held[e1.id].disabled_reason

    # The user lifts the disable through the product's CLI route.
    monkeypatch.setattr(S, "_DEFAULT_PATH", cron)
    rc = cli.main(["scheduler", "enable", e1.id])
    assert rc == 0, capsys.readouterr()
    on_disk = {e["id"]: e for e in json.loads(cron.read_text())["entries"]}
    assert on_disk[e1.id]["disabled"] is False

    # The running scheduler does an ordinary save (its other entry fires).
    running._entries[e2.id].next_fire_at = time.time() - 1
    assert running.tick(lambda ent: None) == 1

    after = {e["id"]: e for e in json.loads(cron.read_text())["entries"]}
    assert after[e1.id]["disabled"] is False
    assert after[e1.id]["disabled_reason"] == ""


def test_a_second_disable_after_the_enable_is_taken_again(cron, tmp_path):
    """The fix must not make a disable from another process invisible."""
    ws = tmp_path / "ws"
    ws.mkdir()
    running = S.Scheduler(path=cron)
    e1 = running.schedule_interval(every_seconds=3600, prompt="x",
                                   workspace=str(ws))

    other = S.Scheduler(path=cron)
    other._disable(other._entries[e1.id], "first disable")
    other._save()
    assert {e.id: e for e in running.list_entries()}[e1.id].disabled is True

    third = S.Scheduler(path=cron)
    changed, _ = third.enable(e1.id)
    assert changed is True
    assert {e.id: e for e in running.list_entries()}[e1.id].disabled is False

    fourth = S.Scheduler(path=cron)
    fourth._disable(fourth._entries[e1.id], "second disable")
    fourth._save()
    assert {e.id: e for e in running.list_entries()}[e1.id].disabled is True


def test_a_save_without_a_prior_absorb_keeps_the_external_disable(
        cron, tmp_path):
    """schedule_once saves without listing first: the external disable must
    still be in the file the save merges."""
    ws = tmp_path / "ws"
    ws.mkdir()
    running = S.Scheduler(path=cron)
    e1 = running.schedule_interval(every_seconds=3600, prompt="x",
                                   workspace=str(ws))

    other = S.Scheduler(path=cron)
    other._disable(other._entries[e1.id], "switched off elsewhere")
    other._save()

    # A schedule created here saves before this process ever read the file.
    running.schedule_once(delay_seconds=600, prompt="new", workspace=str(ws))

    after = {e["id"]: e for e in json.loads(cron.read_text())["entries"]}
    assert after[e1.id]["disabled"] is True
    assert "switched off elsewhere" in after[e1.id]["disabled_reason"]


def test_a_disable_after_this_process_saved_an_enable_is_taken_again(
        cron, tmp_path):
    """The baseline a save records is what the next absorb compares with."""
    ws = tmp_path / "ws"
    ws.mkdir()
    running = S.Scheduler(path=cron)
    e1 = running.schedule_interval(every_seconds=3600, prompt="x",
                                   workspace=str(ws))

    other = S.Scheduler(path=cron)
    other._disable(other._entries[e1.id], "first disable")
    other._save()
    running._save()                     # adopts the disable without listing
    assert {e.id: e for e in running.list_entries()}[e1.id].disabled is True

    third = S.Scheduler(path=cron)
    changed, _ = third.enable(e1.id)
    assert changed is True
    assert {e.id: e for e in running.list_entries()}[e1.id].disabled is False


def test_a_local_disable_is_not_undone_by_an_older_file(cron, tmp_path):
    """Control: decided here and not yet saved, the local flag wins."""
    ws = tmp_path / "ws"
    ws.mkdir()
    running = S.Scheduler(path=cron)
    e1 = running.schedule_interval(every_seconds=3600, prompt="x",
                                   workspace=str(ws))

    running._entries[e1.id].disabled = True      # decided here, not saved
    assert {e.id: e for e in running.list_entries()}[e1.id].disabled is True


def test_a_disable_after_this_process_enabled_an_entry_is_taken_again(
        cron, tmp_path):
    """After THIS process lifts a disable, its baseline is the enabled file
    -- another process disabling it afterwards must reach it again."""
    ws = tmp_path / "ws"
    ws.mkdir()
    running = S.Scheduler(path=cron)
    e1 = running.schedule_interval(every_seconds=3600, prompt="x",
                                   workspace=str(ws))

    other = S.Scheduler(path=cron)
    other._disable(other._entries[e1.id], "first disable")
    other._save()
    assert running.enable(e1.id)[0] is True          # lifted here, saved
    assert {e.id: e for e in running.list_entries()}[e1.id].disabled is False

    third = S.Scheduler(path=cron)
    third._disable(third._entries[e1.id], "second disable")
    third._save()
    held = {e.id: e for e in running.list_entries()}[e1.id]
    assert held.disabled is True
    assert "second disable" in held.disabled_reason


def test_an_enable_reaches_an_entry_this_process_disabled_and_saved(
        cron, tmp_path):
    """The baseline a save records covers a NEW entry too: an entry this
    process disabled itself (a fire callback failed three times) is still
    enabled by another process's `scheduler enable`."""
    ws = tmp_path / "ws"
    ws.mkdir()
    running = S.Scheduler(path=cron)
    e1 = running.schedule_interval(every_seconds=3600, prompt="x",
                                   workspace=str(ws))
    running._disable(running._entries[e1.id], "disabled here")
    running._save()                       # saves the disable it holds

    third = S.Scheduler(path=cron)
    changed, _ = third.enable(e1.id)
    assert changed is True

    held = {e.id: e for e in running.list_entries()}[e1.id]
    assert held.disabled is False
    assert held.disabled_reason == ""


def test_an_entry_without_a_baseline_adopts_the_disk_disable(cron, tmp_path):
    """No recorded baseline (``_disk_disabled`` never saw the entry): the
    one-way rule stands -- a disable read from disk is adopted. Negating
    the adoption condition must fail here: the disable would be skipped."""
    ws = tmp_path / "ws"
    ws.mkdir()
    running = S.Scheduler(path=cron)
    e1 = running.schedule_interval(every_seconds=3600, prompt="x",
                                   workspace=str(ws))
    # The docstring's no-baseline case: "an entry adopted before the
    # field" -- the entry is held, but ``_disk_disabled`` never saw it.
    running._disk_disabled.pop(e1.id, None)
    assert e1.id not in running._disk_disabled

    other = S.Scheduler(path=cron)
    other._disable(other._entries[e1.id], "disable from elsewhere")
    other._save()

    running._absorb_external_changes()
    held = {e.id: e for e in running.list_entries()}[e1.id]
    assert held.disabled is True
    assert held.disabled_reason == "disable from elsewhere"


def test_an_enable_from_elsewhere_does_not_fire_an_unconfirmed_entry_twice(
        cron, tmp_path):
    """Control: the ordinary enabled entry behaves exactly as before."""
    ws = tmp_path / "ws"
    ws.mkdir()
    running = S.Scheduler(path=cron)
    e1 = running.schedule_interval(every_seconds=3600, prompt="x",
                                   workspace=str(ws))
    fired: list = []
    e1.next_fire_at = time.time() - 1
    assert running.tick(fired.append) == 1
    assert [e.id for e in fired] == [e1.id]
    again = {e.id: e for e in S.Scheduler(path=cron).list_entries()}[e1.id]
    assert again.disabled is False
