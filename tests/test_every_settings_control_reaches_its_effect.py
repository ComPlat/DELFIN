"""The eleven Settings-tab controls that did not reach their effect now do.

Each test drives the tab built on the fixed host profile of
``tests/support/settings_golden.py`` and fails on the code before the fix:

1. Local queue oversubscription, live-load bypass and the SLURM memory
   headroom enable Save Settings, and the headroom line says what is unsaved.
2. The agent model is shown, not picked: a KIT model survives Save Agent
   Settings.
3. The role-model overrides say they act only with Anthropic, and say when
   they are inactive.
4. The role defaults shown are the engine's.
5. The auto-memory / eval-loop help states the shipped defaults.
6. Reload reloads the DELFIN Agent section.
7. Setup cluster keeps the folders it does not set.
8. The cluster check is a set of doctor rows (the Verify button is gone).
9. The replaced agent-save functions are gone.
10. A save keeps ``agent.job_monitor.backend``.
11. Installs run off the kernel thread, one at a time.
"""

from __future__ import annotations

import ast
import json
import threading
from pathlib import Path

import pytest

pytest.importorskip("ipywidgets")

from tests.support import settings_golden as golden  # noqa: E402

TAB = Path(__file__).resolve().parents[1] / "delfin" / "dashboard" / "tab_settings.py"


@pytest.fixture
def tab(tmp_path, monkeypatch):
    """A built tab; the environment a save exports is put back after."""
    import os

    environ = dict(os.environ)

    def make(seed=golden.SEEDS["configured"]):
        return golden.build(tmp_path, monkeypatch, seed)
    yield make
    os.environ.clear()
    os.environ.update(environ)


def _stored(built):
    return json.loads(built.settings_path.read_text(encoding="utf-8"))


def _html(built, needle):
    import ipywidgets as widgets
    return [w.value for w, _p in golden._walk(built.tab)
            if isinstance(w, widgets.HTML) and needle in str(w.value)]


# 1 ---------------------------------------------------------------------------

@pytest.mark.parametrize("name", [
    "local_oversubscribe_toggle", "local_oversubscribe_factor_input",
    "local_live_load_toggle", "local_live_cpu_target_input",
    "local_live_min_ram_input", "slurm_mem_headroom_input"])
def test_a_queue_or_headroom_change_alone_can_be_saved(tab, name):
    built = tab()
    widget = built.control(name)
    assert built.control("save_btn").disabled
    widget.value = golden._sentinel(name, widget, built.tmp)
    assert not built.control("save_btn").disabled, f"{name} cannot be saved"
    built.control("save_btn").click()
    key = {"local_oversubscribe_toggle": ("runtime", "local", "allow_oversubscribe"),
           "local_oversubscribe_factor_input": ("runtime", "local", "oversubscribe_factor"),
           "local_live_load_toggle": ("runtime", "local", "allow_live_load_bypass"),
           "local_live_cpu_target_input": ("runtime", "local", "live_cpu_target_factor"),
           "local_live_min_ram_input": ("runtime", "local", "live_min_free_ram_mb"),
           "slurm_mem_headroom_input": ("scheduling", "slurm_mem_headroom")}[name]
    stored = _stored(built)
    for part in key:
        stored = stored[part]
    assert stored == pytest.approx(widget.value)


def test_the_headroom_line_says_what_is_saved_and_what_is_not(tab):
    built = tab()
    slider = built.control("slurm_mem_headroom_input")
    slider.value = 0.70
    line = _html(built, "of SLURM_MEM_PER_NODE.")[0]
    assert "85%" in line and "Unsaved" in line and "70%" in line, line
    built.control("save_btn").click()
    line = _html(built, "of SLURM_MEM_PER_NODE.")[0]
    assert "Active: <b>70%" in line and "Unsaved" not in line, line


# 2 ---------------------------------------------------------------------------

def test_a_kit_model_survives_save_agent_settings(tab):
    built = tab()
    assert "agent_model_input" not in built.names()
    built.control("agent_save_btn").click()
    agent = _stored(built)["agent"]
    assert agent["model"] == "kit.glm-5.3"
    assert agent["provider"] == "kit"
    line = _html(built, "change it in the <b>Agent</b> tab")
    assert line and "KIT Toolbox" in line[0] and "kit.glm-5.3" in line[0]


# 3 ---------------------------------------------------------------------------

def test_role_overrides_say_they_act_only_with_anthropic(tab):
    built = tab()
    assert _html(built, "Per-Role Model Overrides (Anthropic only)")
    assert _html(built, "Inactive now: the provider is KIT Toolbox")


def test_role_overrides_are_not_marked_inactive_for_anthropic(tab):
    seed = json.loads(json.dumps(golden.SEEDS["configured"]))
    seed["agent"]["provider"] = "claude"
    built = tab(seed)
    assert not _html(built, "Inactive now")


# 4 ---------------------------------------------------------------------------

def test_the_role_defaults_shown_are_the_engines(tab):
    from delfin.agent.engine import _ROLE_MODEL_MAP

    built = tab()
    for role, default in _ROLE_MODEL_MAP.items():
        if f"role_model_dropdowns[{role}]" not in built.names():
            continue
        want = "the Agent tab model" if default == "auto" else default
        row = next(w for w, _p in golden._walk(built.tab)
                   if built.control(f"role_model_dropdowns[{role}]")
                   in getattr(w, "children", ()))
        assert f"default: {want}<" in row.children[-1].value, (role, row.children[-1].value)


# 5 ---------------------------------------------------------------------------

def test_the_memory_help_states_the_shipped_defaults(tab):
    from delfin.user_settings import DEFAULT_SETTINGS

    built = tab()
    want = ("Defaults: auto-memory "
            + ("ON" if DEFAULT_SETTINGS["agent"]["auto_memory"]["enabled"] else "OFF")
            + ", eval loop "
            + ("ON" if DEFAULT_SETTINGS["agent"]["eval_loop"]["enabled"] else "OFF"))
    assert _html(built, want), want


# 6 ---------------------------------------------------------------------------

def test_reload_reloads_the_agent_section(tab):
    built = tab()
    stored = _stored(built)
    stored["agent"]["role_models"]["critic_agent"] = "haiku"
    stored["agent"]["read_only_shapes"] = {"enabled": False, "enabled_shapes": []}
    stored["agent"]["model"] = "kit.deepseek-v4-flash"
    built.settings_path.write_text(json.dumps(stored), encoding="utf-8")
    built.control("reload_btn").click()
    assert built.control("role_model_dropdowns[critic_agent]").value == "haiku"
    assert built.control("_ros_enabled").value is False
    assert _html(built, "kit.deepseek-v4-flash")


# 7 ---------------------------------------------------------------------------

def test_setup_cluster_keeps_the_office_folder(tab):
    built = tab()
    office = _stored(built)["paths"]["office_dir"]
    running = set(threading.enumerate())
    built.control("setup_bwunicluster_btn").click()
    # Only the thread the press started: other tests leave daemon threads
    # (egress proxies) that never end, and joining each cost 30 s.
    for thread in set(threading.enumerate()) - running:
        thread.join(timeout=30)
    paths = _stored(built)["paths"]
    assert paths["office_dir"] == office and office
    assert paths["calculations_dir"].endswith("seed/calc")


# 8 ---------------------------------------------------------------------------

def test_the_cluster_check_is_doctor_rows(tab, monkeypatch):
    from delfin import runtime_setup
    from delfin.agent import doctor, doctor_cluster

    built = tab()
    assert "verify_bwunicluster_btn" not in built.names()
    monkeypatch.setattr(doctor_cluster.shutil, "which",
                        lambda name: "/usr/bin/sbatch" if name == "sbatch" else None)
    monkeypatch.setattr(runtime_setup, "collect_bwunicluster_verification", lambda **kw: [
        {"name": "openmpi", "status": "missing", "detail": "/x/mpirun"},
        {"name": "orca", "status": "module", "detail": "orca/6"},
        {"name": "calc", "status": "ok", "detail": kw["calc_dir"]}])
    rows = {r["check"]: r for r in doctor_cluster.check_cluster_install({})}
    assert rows["cluster: openmpi"]["status"] == "WARN"
    assert "Full install" in rows["cluster: openmpi"]["fix"]
    assert rows["cluster: orca"]["status"] == "PASS"
    assert rows["cluster: calc"]["detail"].endswith("seed/calc")
    assert ("cluster install", "_check_cluster_install") in doctor._CHECK_ATTRS


def test_off_cluster_the_check_passes_with_one_row(tab, monkeypatch):
    from delfin.agent import doctor_cluster

    tab(None)
    monkeypatch.setattr(doctor_cluster.shutil, "which", lambda name: None)
    rows = doctor_cluster.check_cluster_install({})
    assert [r["status"] for r in rows] == ["PASS"]


# 9 ---------------------------------------------------------------------------

def test_the_replaced_agent_saves_are_gone():
    names = {node.name if isinstance(node, ast.FunctionDef) else node.id
             for node in ast.walk(ast.parse(TAB.read_text(encoding="utf-8")))
             if isinstance(node, (ast.FunctionDef, ast.Name))}
    assert "_save_agent_settings" not in names
    assert "_orig_save_agent" not in names


# 10 --------------------------------------------------------------------------

@pytest.mark.parametrize("button", ["save_btn", "jobmon_save_btn"])
def test_a_save_keeps_the_job_monitor_backend(tab, button):
    built = tab()
    built.control(button).click()
    assert _stored(built)["agent"]["job_monitor"]["backend"] == "cli"


# 11 --------------------------------------------------------------------------

def test_an_install_does_not_hold_the_kernel_and_runs_alone(tab, monkeypatch):
    """The click returns while the installer is still blocked on another thread.

    Event-driven, not timed: the stand-in installer blocks until the test
    releases it, so the click can only return before the release if the
    installer runs off the calling thread. Run on the caller, it returns at
    once instead of blocking, and the thread assertion fails without a hang.
    """
    from delfin.dashboard import tab_settings

    built = tab()
    caller = threading.current_thread()
    entered, release = threading.Event(), threading.Event()
    calls, workers = [], []

    def blocking_installer(*a, **k):
        calls.append(k.get("tools"))
        workers.append(threading.current_thread())
        entered.set()
        if threading.current_thread() is caller:
            raise RuntimeError("stand-in installer ran on the kernel thread")
        release.wait(20)
        raise RuntimeError("stand-in installer")

    monkeypatch.setattr(tab_settings, "run_qm_tools_installer", blocking_installer)
    built.control("install_xtb_btn").click()
    assert entered.wait(20), "the installer never started"
    assert workers[0] is not caller, "the click held the kernel thread"
    assert not release.is_set()
    for name in ("install_crest_btn", "install_micromamba_btn",
                 "prepare_qm_tools_btn", "install_qm_tools_btn"):
        assert built.control(name).disabled, f"{name} stays pressable"
    built.control("install_crest_btn").click()      # a stray click
    release.set()
    workers[0].join(20)
    assert not workers[0].is_alive(), "the install thread did not finish"
    assert calls == [["xtb"]], calls
    assert not built.control("install_crest_btn").disabled
