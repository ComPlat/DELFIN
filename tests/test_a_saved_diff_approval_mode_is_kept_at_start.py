"""A saved diff_approval mode is the mode a session starts in."""

from __future__ import annotations

from types import SimpleNamespace

from delfin.agent import api_client, kit_settings, launch_guard


def test_the_cli_start_keeps_a_saved_diff_approval():
    mode, why = launch_guard.resolve_posture(
        persisted_mode="diff_approval", settings_path="/s/settings.json")
    assert (mode, why) == ("diff_approval", "/s/settings.json")


def test_a_client_keeps_a_saved_diff_approval():
    persisted = SimpleNamespace(default_mode="diff_approval")
    assert api_client._persisted_start_mode(persisted) == "diff_approval"


def test_a_saved_bypass_is_still_not_inherited():
    persisted = SimpleNamespace(default_mode="bypassPermissions")
    assert api_client._persisted_start_mode(persisted) == "default"
    mode, _ = launch_guard.resolve_posture(persisted_mode="bypassPermissions")
    assert mode == launch_guard.DEFAULT_MODE


def test_every_mode_that_can_be_saved_is_known_at_start():
    assert kit_settings._VALID_MODES <= launch_guard._VALID_MODES
