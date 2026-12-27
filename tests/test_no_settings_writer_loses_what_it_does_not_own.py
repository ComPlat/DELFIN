"""No Settings-tab button that writes the settings file loses what it does not own.

Each test drives the tab built on the fixed host profile of
``tests/support/settings_golden.py`` and fails on the code before the fix:

1. Every writer (Save Settings, the agent saves, Setup cluster, Prepare and
   every install or update click) keeps a hand-configured file as it was,
   except for the keys that button owns. Before, Save Settings and Setup
   cluster dropped ``runtime.mlp`` and every one of the runtime writers reset
   ``runtime.slurm.partitions`` to empty.
2. The classifier settings and Tool rounds can be saved by Save Settings:
   changing one alone enables it, and the press stores it.
3. Subagent limits, Action rounds and Memory key enable Save Settings.
4. Typing a new path into a tool-binary field or the global ORCA field, when
   one is configured, keeps the typed path and raises nothing.
"""

from __future__ import annotations

import json
import subprocess
import threading

import pytest

pytest.importorskip("ipywidgets")

from tests.support import settings_golden as golden  # noqa: E402

#: The golden's configured seed plus the second partition list.
SEED = json.loads(json.dumps(golden.SEEDS["configured"]))
SEED["runtime"]["slurm"]["gpu_partitions"] = "gpu-a"

_CLUSTER = ("paths.calculations_dir", "paths.archive_dir", "runtime.backend",
            "runtime.orca_base", "runtime.qm_tools_root", "runtime.local.",
            "runtime.slurm.profile", "runtime.slurm.submit_templates_dir",
            "runtime.slurm.orca_base")

#: Every button that writes the settings file -> the keys it may change when
#: pressed with every control as loaded (prefixes end in "."). Save Settings
#: and the agent saves own many keys, but pressed untouched they write back
#: what was loaded, so none of their keys may change.
WRITERS = {
    "save_btn": (),
    "jobmon_save_btn": (),
    "agentopt_save_btn": (),
    "agent_save_btn": ("agent.read_only_shapes.",),
    "setup_bwunicluster_btn": _CLUSTER,
    "prepare_qm_tools_btn": ("runtime.qm_tools_root",),
    "install_qm_tools_btn": ("runtime.qm_tools_root",),
    "update_qm_tools_btn": ("runtime.qm_tools_root",),
    "install_xtb_btn": ("runtime.qm_tools_root",),
    "install_crest_btn": ("runtime.qm_tools_root",),
    "install_dftbplus_btn": ("runtime.qm_tools_root",),
    "install_stda_btn": ("runtime.qm_tools_root",),
    "install_std2_btn": ("runtime.qm_tools_root",),
    "install_mopac_btn": ("runtime.qm_tools_root",),
    "install_gxtb_btn": ("runtime.qm_tools_root",),
    "install_csp_tools_btn": ("runtime.csp_tools_root",),
    "update_csp_tools_btn": ("runtime.csp_tools_root",),
    "install_mlp_tools_btn": ("runtime.mlp_tools_root",),
    "update_mlp_tools_btn": ("runtime.mlp_tools_root",),
}


@pytest.fixture
def tab(tmp_path, monkeypatch):
    """A built tab with stand-in installers; the environment is put back."""
    import os

    from delfin.dashboard import tab_settings

    environ = dict(os.environ)

    def installer(name):
        def run(*_a, **_k):
            return (tmp_path / "installed" / name,
                    subprocess.CompletedProcess([], 0, stdout="", stderr=""))
        return run

    def make(seed=SEED):
        built = golden.build(tmp_path, monkeypatch, seed)
        for name in ("csp_tools", "mlp_tools"):
            monkeypatch.setattr(tab_settings, f"run_{name}_installer", installer(name))
        return built
    yield make
    os.environ.clear()
    os.environ.update(environ)


def _flat(built):
    stored = json.loads(built.settings_path.read_text(encoding="utf-8"))
    return golden._flatten(golden._norm(stored, built.tmp))


def _press(built, name):
    running = set(threading.enumerate())
    built.control(name).click()
    for thread in set(threading.enumerate()) - running:
        thread.join(timeout=120)


def _owned(key, owned):
    return any(key == o or (o.endswith(".") and key.startswith(o)) for o in owned)


# 1 ---------------------------------------------------------------------------

@pytest.mark.parametrize("button", sorted(WRITERS))
def test_a_hand_configured_file_survives_every_writer(tab, button):
    built = tab()
    text, before = built.settings_path.read_text(encoding="utf-8"), _flat(built)
    assert before["runtime.mlp.gres"] == "gpu:1"
    assert before["runtime.slurm.partitions"] == "cpu-a,cpu-b"
    _press(built, button)
    if button != "jobmon_save_btn":     # its untouched press stores the same file
        assert built.settings_path.read_text(encoding="utf-8") != text, f"{button} did not run"
    after = _flat(built)
    lost = {key: (value, after.get(key, "<removed>"))
            for key, value in before.items()
            if after.get(key, "<removed>") != value and not _owned(key, WRITERS[button])}
    assert not lost, f"{button} changed keys it does not own: {lost}"


def test_the_helper_carries_the_partitions_and_lets_a_payload_win():
    from delfin.user_settings import carry_runtime_sections

    previous = {"mlp": {"gres": "gpu:1"},
                "slurm": {"profile": "a", "partitions": "p", "gpu_partitions": "g"}}
    merged = carry_runtime_sections(previous, {"slurm": {"profile": "b"}})
    assert merged == {"mlp": {"gres": "gpu:1"},
                      "slurm": {"profile": "b", "partitions": "p", "gpu_partitions": "g"}}
    own = carry_runtime_sections(previous, {"slurm": {"partitions": "q"}, "mlp": {}})
    assert own["slurm"] == {"partitions": "q", "gpu_partitions": "g"} and own["mlp"] == {}
    assert previous["slurm"]["profile"] == "a"      # the input is not changed


# 2 and 3 ---------------------------------------------------------------------

#: control -> (stored key path, how the stored value reads the widget value)
_AGENT_CONTROLS = {
    "classifier_enabled_toggle": (("agent", "classifier", "enabled"), bool),
    "classifier_broad_toggle": (("agent", "classifier", "scope"),
                                lambda v: "all" if v else "unattended"),
    "classifier_model_input": (("agent", "classifier", "model"), str),
    "classifier_rules_input": (("agent", "classifier", "user_rules"),
                               lambda v: [ln.strip() for ln in v.splitlines() if ln.strip()]),
    "max_tool_rounds_input": (("agent", "max_tool_rounds"), int),
    "subagent_wall_input": (("agent", "subagents", "max_wall_s"), int),
    "subagent_calls_input": (("agent", "subagents", "max_tool_calls"), int),
    "subagent_tokens_input": (("agent", "subagents", "max_output_tokens"), int),
    "max_action_rounds_input": (("agent", "max_action_rounds"), int),
    "memory_key_input": (("agent", "memory_key"), str),
}


@pytest.mark.parametrize("name", sorted(_AGENT_CONTROLS))
def test_an_agent_extra_changed_alone_is_saved_by_save_settings(tab, name):
    built = tab()
    widget, save = built.control(name), built.control("save_btn")
    assert save.disabled
    widget.value = golden._sentinel(name, widget, built.tmp)
    assert not save.disabled, f"{name} does not enable Save Settings"
    save.click()
    stored = json.loads(built.settings_path.read_text(encoding="utf-8"))
    path, read = _AGENT_CONTROLS[name]
    for part in path:
        stored = stored[part]
    assert stored == read(widget.value)


# 4 ---------------------------------------------------------------------------

@pytest.mark.parametrize("field, dropdown, key", [
    ("tool_binary_inputs[xtb]", "tool_detected_dropdowns[xtb]", ("tool_binaries", "xtb")),
    ("global_orca_input", "detected_orca_dropdown", ("orca_base",)),
])
def test_typing_a_new_path_over_a_configured_one_keeps_it(tab, field, dropdown, key):
    built = tab()
    widget = built.control(field)
    assert widget.value, "the seed configures a path here"
    typed = str(built.tmp / "typed" / "bin")
    widget.value = typed                     # raised TraitError before
    assert widget.value == typed
    assert built.control(dropdown).value == typed
    built.control("save_btn").click()
    stored = json.loads(built.settings_path.read_text(encoding="utf-8"))["runtime"]
    for part in key:
        stored = stored[part]
    assert stored == typed
