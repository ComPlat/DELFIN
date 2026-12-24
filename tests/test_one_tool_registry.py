"""One lookup, one "where it looked", one test seam for every external program.

``delfin.tool_registry.find_tool`` is the door: the ``"registry"`` scope is
the ToolSpec order of ``qm_runtime.resolve_tool``, the ``"path"`` scope is
PATH only. The ``tool_shadow`` fixture hides or stands in a program for
both scopes at once; the callers below were each a lookup of their own and
now ask through the door, so a shadowed tool is what they see.
"""
from __future__ import annotations

import re
import shutil
import sys
from pathlib import Path

import pytest

from delfin import qm_runtime, tool_registry
from delfin.tool_registry import find_tool, tool_not_found_message

ROOT = Path(__file__).resolve().parents[1]


def _stub(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/bin/sh\nexit 0\n")
    path.chmod(0o755)
    return path


# --- the door --------------------------------------------------------------

def test_the_path_scope_is_shutil_which_and_the_registry_scope_is_the_resolver():
    for name in ("sh", "definitely-not-a-program-xyz"):
        assert find_tool(name, scope="path") == shutil.which(name)
        assert find_tool(name) == qm_runtime.find_tool_executable(name)


def test_an_unknown_scope_is_refused():
    with pytest.raises(ValueError):
        find_tool("sh", scope="anywhere")


# --- the shadow ------------------------------------------------------------

def test_a_hidden_tool_is_missing_in_both_scopes_and_in_the_resolver(tool_shadow):
    assert find_tool("sh", scope="path")  # the host has a shell
    tool_shadow.hide("sh")
    assert find_tool("sh", scope="path") is None
    assert find_tool("sh") is None
    assert qm_runtime.resolve_tool("sh") is None
    with pytest.raises(FileNotFoundError, match=r"sh not found; looked in: "):
        qm_runtime.run_tool("sh", ["-c", "true"])


def test_a_stand_in_is_what_every_routed_caller_finds(tool_shadow):
    exe = str(tool_shadow.stand_in("xtb-gxtb"))
    from delfin import gxtb, qm_health, xtb_crest

    assert gxtb.discover() == exe
    assert xtb_crest._find_gxtb_for_goat() == exe
    assert qm_health.find_tool("gxtb")["path"] == exe
    assert qm_runtime.resolve_tool("xtb-gxtb").source == "stand-in"

    multiwfn = str(tool_shadow.stand_in("Multiwfn"))
    from delfin import analysis_tools

    assert analysis_tools.get_multiwfn_path() == multiwfn

    orca_plot = str(tool_shadow.stand_in("orca_plot"))
    from delfin.reporting import delfin_docx_report, esp_report

    assert esp_report._orca_plot_binary() == orca_plot
    assert delfin_docx_report._orca_plot_binary() == orca_plot


def test_the_funnel_orca_check_sees_the_shadow_and_names_the_places(tool_shadow):
    from delfin import guppy_sampling

    tool_shadow.hide("orca")
    said = guppy_sampling.orca_missing_for_optimise("xtb", "XTB2")
    assert said and "$DELFIN_ORCA_BINARY" in said
    tool_shadow.stand_in("orca")
    assert guppy_sampling.orca_missing_for_optimise("xtb", "XTB2") is None


def test_the_doctor_names_a_hidden_binary_as_missing(tool_shadow):
    from delfin import doctor

    tool_shadow.hide("sh")
    path, reason = doctor._probe("sh", ["-c", "true"])
    assert path is None
    assert reason == "sh not found on PATH"


def test_reveal_gives_back_the_hosts_tool_root(tool_shadow, tmp_path):
    from delfin import runtime_setup

    assert qm_runtime.get_user_qm_tools_root() == tmp_path / "qm_tools_root"
    tool_shadow.reveal_host_qm_tools()
    assert qm_runtime.get_user_qm_tools_root() == (
        Path.home() / ".delfin" / "qm_tools").resolve()
    assert runtime_setup.get_user_qm_tools_dir() != tmp_path / "qm_tools_root"


@pytest.mark.real_qm_tools_root
def test_the_marker_still_reveals_the_hosts_tool_root():
    assert qm_runtime.get_user_qm_tools_root() == (
        Path.home() / ".delfin" / "qm_tools").resolve()


# --- the g-xTB ToolSpec ------------------------------------------------------

def test_the_gxtb_override_outranks_the_tools_directory(qm_tools_root, tmp_path,
                                                         monkeypatch):
    """DELFIN_GXTB_BINARY wins over qm_tools/bin/xtb-gxtb, as it always did."""
    from delfin import gxtb

    in_tools = _stub(qm_tools_root / "bin" / "xtb-gxtb")
    named = _stub(tmp_path / "elsewhere" / "xtb-gxtb")
    qm_runtime.clear_resolver_cache()
    assert gxtb.discover() == str(in_tools.resolve())
    monkeypatch.setenv("DELFIN_GXTB_BINARY", str(named))
    assert gxtb.discover() == str(named.resolve())


def test_the_gxtb_spec_never_answers_with_the_ordinary_xtb(qm_tools_root,
                                                          monkeypatch):
    from delfin import gxtb

    _stub(qm_tools_root / "bin" / "xtb")
    monkeypatch.setenv("PATH", str(qm_tools_root / "bin"))
    monkeypatch.delenv("DELFIN_GXTB_BINARY", raising=False)
    monkeypatch.setenv("DELFIN_NO_MODULE_PROBE", "1")
    qm_runtime.clear_resolver_cache()
    if (Path(sys.executable).resolve().parent / "xtb-gxtb").exists():
        pytest.skip("the interpreter's own bin holds an xtb-gxtb")
    assert gxtb.discover() is None
    with pytest.raises(gxtb.GxtbNotFoundError, match=r"looked in: \$DELFIN_XTB_GXTB_BINARY"):
        gxtb.require()


# --- where it looked ---------------------------------------------------------

def test_where_names_the_override_first_only_for_an_env_first_spec():
    gx = tool_registry.where_tool_is_looked_for("xtb-gxtb")
    assert gx[:2] == ["$DELFIN_XTB_GXTB_BINARY", "$DELFIN_GXTB_BINARY"]
    xtb = tool_registry.where_tool_is_looked_for("xtb")
    bins = [str(d) for d in qm_runtime.iter_qm_tools_bin_dirs()]
    assert xtb[:len(bins)] == bins
    assert xtb.index("$DELFIN_XTB_BINARY") > xtb.index(bins[-1])
    assert tool_registry.where_tool_is_looked_for("git", scope="path") == ["PATH"]


def test_the_not_found_message_names_the_places():
    assert tool_not_found_message("git", scope="path") == "git not found on PATH"
    msg = tool_not_found_message("orca")
    assert msg.startswith("orca not found; looked in: $DELFIN_ORCA_BINARY, $ORCA_BINARY")
    assert "orca_locate" in msg and "/opt/orca" in msg


# --- the ratchet: no routed module goes back to a lookup of its own ----------

#: Modules this change routed through find_tool. A bare ``shutil.which``
#: or ``from shutil import which`` here is a second lookup again.
ROUTED = (
    "delfin/doctor.py", "delfin/qm_health.py", "delfin/gxtb.py",
    "delfin/xtb_crest.py", "delfin/orca.py", "delfin/tools/_environment.py",
    "delfin/runtime_setup.py", "delfin/cli_step.py", "delfin/cli_pipeline.py",
    "delfin/hpc_guard.py", "delfin/cli_voila.py", "delfin/review_team.py",
    "delfin/installer.py", "delfin/dashboard_job.py", "delfin/orca_read.py",
    "delfin/ts_goat_traj.py", "delfin/reporting/esp_report.py",
    "delfin/reporting/delfin_docx_report.py", "delfin/orca_knowledge/probe.py",
    "delfin/co2/CO2_Coordinator6.py",
    "delfin/analysis_tools/__init__.py", "delfin/analysis_tools/packmol_wrapper.py",
    "delfin/weddell/_config.py", "delfin/weddell/detectors/_crystal_api_utils.py",
    "delfin/mlp_tools/__init__.py", "delfin/mlp_tools/cluster_dispatch.py",
    "delfin/mlp_tools/orca_mlips.py", "delfin/mlp_tools/mlip_goat.py",
    "delfin/csp_tools/genarris_wrapper.py", "delfin/tools/_validate.py",
    "delfin/tools/_runtime.py", "delfin/tools/adapters/xtb_native.py",
    "delfin/tools/adapters/turbomole.py", "delfin/messenger/rootless.py",
    "delfin/agent/optional_tools.py", "delfin/agent/artifact_check.py",
    "delfin/agent/run_manifest.py", "delfin/agent/run_rerun.py",
    "delfin/agent/diagnostics.py", "delfin/agent/watch_checks.py",
    "delfin/agent/attention.py", "delfin/agent/auto_mode.py",
    "delfin/agent/patch_apply.py", "delfin/agent/forge_watch.py",
    "delfin/agent/chemdarwin/oracle.py", "delfin/agent/swarm/job.py",
    "delfin/agent/swarm/gate_python.py", "delfin/agent/container_exec.py",
    "delfin/agent/service/tui_setup.py", "delfin/agent/test_runner.py",
    "delfin/agent/model_setup.py", "delfin/agent/where.py",
    "delfin/agent/remote_gate.py", "delfin/api.py", "delfin/dev_precheck.py",
    "delfin/guppy_sampling.py",
)

#: Lookups left in a routed module on purpose: OS utilities that are not
#: tools DELFIN reports on, and a fallback after the registry has answered.
KEPT = {
    ("delfin/agent/artifact_check.py", '"bash"'),
    ("delfin/agent/swarm/job.py", '"script"'),
    ("delfin/messenger/rootless.py", '"ionice"'),
}

_LOOKUP = re.compile(r"shutil\.which\(([^,)]*)|^\s*from shutil import which", re.M)


@pytest.mark.parametrize("rel", ROUTED)
def test_a_routed_module_has_no_lookup_of_its_own(rel):
    text = (ROOT / rel).read_text(encoding="utf-8")
    code = "\n".join(line for line in text.splitlines()
                     if not line.lstrip().startswith("#"))
    left = [m.group(0) for m in _LOOKUP.finditer(code)
            if (rel, (m.group(1) or "").strip()) not in KEPT
            and "``" not in code[max(0, m.start() - 2):m.start()]]
    assert not left, f"{rel} looks a program up itself again: {left}"


# --- a miss is never remembered ----------------------------------------------

def test_a_tool_installed_after_a_miss_is_found_without_a_restart(
        qm_tools_root, tmp_path, monkeypatch):
    """A long-lived process (dashboard, agent session) asks, misses, the
    tool is installed, and the next ask finds it: in both scopes, without
    clearing any cache, and with the environment unchanged in between."""
    from delfin import gxtb

    path_dir = tmp_path / "on_path"
    path_dir.mkdir()
    monkeypatch.setenv("PATH", str(path_dir))
    monkeypatch.setenv("DELFIN_NO_MODULE_PROBE", "1")
    monkeypatch.delenv("DELFIN_GXTB_BINARY", raising=False)
    qm_runtime.clear_resolver_cache()
    if (Path(sys.executable).resolve().parent / "xtb-gxtb").exists():
        pytest.skip("the interpreter's own bin holds an xtb-gxtb")

    name = "delfin-late-tool"
    assert find_tool(name) is None
    assert find_tool(name, scope="path") is None
    assert gxtb.discover() is None

    late = _stub(path_dir / name)
    in_tools = _stub(qm_tools_root / "bin" / "xtb-gxtb")
    assert find_tool(name, scope="path") == str(late)
    assert find_tool(name) == str(late.resolve())
    assert gxtb.discover() == str(in_tools.resolve())
