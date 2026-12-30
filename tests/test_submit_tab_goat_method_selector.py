"""GOAT's method is a line of the CONTROL text: xTB or an orca-mlips MLIP.

CONTROL.txt's ``global_opt_method`` is "" (GOAT with the xTB_method) or
``mlip:<plugin>``.  The Submit tab has no selector of its own: it reads the
line, names a value it cannot read under the CONTROL, and says when a tool the
line needs is not installed.  Availability of each plugin is read from the
environments' metadata (no torch), and the installer offers MACE and UMA as
opt-in, licensed extras.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin import installer
from delfin.common import external_builders as eb
from delfin.dashboard import goat_method as gm
from delfin.define import TEMPLATE as _SHIPPED

#: The classic CONTROL these tests start from: the shipped template without the
#: global_opt_* lines it now lists, and with the older optimiser placeholder.
#: The shipped form is tested at the end of this file.
TEMPLATE = "".join(
    line for line in _SHIPPED.splitlines(keepends=True)
    if not line.startswith(("global_opt_method=", "global_opt_mlip_model=",
                            "global_opt_time_limit="))
).replace("global_optimizer=[none|GOAT|CREST]", "global_optimizer=[GOAT|CREST]")
from delfin.mlp_tools import orca_mlips as om

SCRIPT = Path(installer.__file__).parent / "ai_tools" / "install_ai_tools.sh"


def _only_goat(text: str = TEMPLATE) -> str:
    from delfin.config import set_control_value

    for key, value in (("global_optimizer", "GOAT"), ("calc_initial", "no"),
                       ("method", "classic")):
        text = set_control_value(text, key, value)
    return text


def _with_method(text: str, value: str) -> str:
    """*text* with its global_opt_method line set to *value*."""
    from delfin.config import set_control_value

    return set_control_value(text, "global_opt_method", value)


# ---- CONTROL text -> method ----------------------------------------------------

def test_a_text_without_the_line_is_xtb():
    assert gm.read_method(TEMPLATE) == (gm.XTB, "")
    assert gm.read_method(_with_method(_only_goat(), "")) == (gm.XTB, "")


@pytest.mark.parametrize("raw, expected", [
    ("", gm.XTB), ("none", gm.XTB), ("xtb", gm.XTB),
    ("MLIP: ORB", "mlip:orb"), ("mlip:aimnet2", "mlip:aimnet2"),
])
def test_every_spelling_the_validator_accepts_is_read(raw, expected):
    text = _only_goat() + f"global_opt_method={raw}\n"
    assert gm.read_method(text)[0] == expected


def test_an_unknown_value_is_named_as_such():
    text = _only_goat() + "global_opt_method=mlip:schnet\n"
    assert gm.read_method(text) == (gm.UNKNOWN, "mlip:schnet")
    line = gm.status_html("mlip:schnet")
    assert "global_opt_method=mlip:schnet" in line and "mlip:uma" in line
    assert "selector" not in line
    assert "&lt;b&gt;" in gm.status_html("<b>")


def test_an_mlip_goat_control_passes_validation_and_is_sent_to_a_gpu():
    from delfin.config import validate_control_text
    from delfin.mlp_tools.goat_gpu_submit import mlip_goat_method

    text = _with_method(_only_goat(), "mlip:orb")
    assert gm.read_method(text) == ("mlip:orb", "mlip:orb")
    errors = validate_control_text(text, converts_smiles=False)
    assert not [e for e in errors if "global_opt" in e or "global_optimizer" in e], errors
    assert mlip_goat_method(text) == "mlip:orb"
    assert mlip_goat_method(_with_method(text, "")) == ""


# ---- availability, from metadata ----------------------------------------------

def _dist(site: Path, name: str, version: str) -> None:
    meta = site / f"{name}-{version}.dist-info"
    meta.mkdir(parents=True)
    meta.joinpath("METADATA").write_text(f"Metadata-Version: 2.1\nName: {name}\nVersion: {version}\n")


def _env(root: Path, name: str, dists: dict, plugins=("aimnet2", "orb", "mace", "uma")) -> Path:
    """An environment of its own as install_ai_tools.sh leaves it (metadata only)."""
    prefix = root / ".mamba_env" / name
    (prefix / "bin").mkdir(parents=True)
    python = prefix / "bin" / "python"
    python.write_text("#!/bin/sh\nexit 1\n")
    python.chmod(0o755)
    site = prefix / "lib" / "python3.12" / "site-packages"
    site.mkdir(parents=True)
    for dist, version in dists.items():
        _dist(site, dist, version)
    for plugin in plugins:
        exe = prefix / "bin" / f"orca-mlips-{plugin}"
        exe.write_text("#!/bin/sh\n")
        exe.chmod(0o755)
    return site


@pytest.fixture()
def ai_root(tmp_path, monkeypatch):
    root = tmp_path / "ai_tools"
    root.mkdir()
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("DELFIN_AI_TOOLS_ROOT", str(root))
    monkeypatch.setenv("HOME", str(home))
    for var in ("DELFIN_ORCA_MLIPS_PYTHON", "DELFIN_ORCA_MLIPS_UMA_PYTHON", "DELFIN_OET_PYTHON",
                "HF_TOKEN",
                "HUGGING_FACE_HUB_TOKEN", "HF_TOKEN_PATH", "HF_HOME", "XDG_CACHE_HOME"):
        monkeypatch.delenv(var, raising=False)
    return root


def test_the_default_environment_has_aimnet2_and_orb_only(ai_root):
    _env(ai_root, "orca_mlips", {"orca_mlips": "1.3.0", "aimnet": "0.2.6", "orb_models": "0.5.5"})
    status = om.mlips_backend_status()
    assert status["aimnet2"]["installed"] and status["orb"]["installed"]
    assert status["orb"]["stack_version"] == "0.5.5"
    assert status["orb"]["progext"].endswith("/.mamba_env/orca_mlips/bin/orca-mlips-orb")
    mace = status["mace"]
    assert not mace["installed"] and mace["missing"] == "mace-torch is not installed"
    assert mace["install"] == "python -m delfin.installer --install orca-mlips-mace"
    assert mace["licence"]["non_commercial"]
    uma = status["uma"]
    assert not uma["installed"] and uma["install"] == "python -m delfin.installer --install orca-mlips-uma"
    assert uma["licence"]["gated"]


def test_nothing_installed_says_so_with_the_command(ai_root):
    status = om.mlips_backend_status()
    assert not any(entry["installed"] for entry in status.values())
    assert status["orb"]["missing"] == "orca-mlips is not installed"
    assert status["orb"]["install"] == "python -m delfin.installer --install orca-mlips"


def test_mace_is_installed_once_its_stack_is_in_the_environment(ai_root):
    site = _env(ai_root, "orca_mlips", {"orca_mlips": "1.3.0", "aimnet": "0.2.6",
                                       "orb_models": "0.5.5"})
    assert not installer.present(installer.find("orca-mlips-mace"))
    _dist(site, "mace_torch", "0.3.17")
    status = om.mlips_backend_status()
    assert status["mace"]["installed"] and status["mace"]["stack_version"] == "0.3.17"
    assert installer.present(installer.find("orca-mlips-mace"))
    # The default tool is still read from orca-mlips itself.
    assert installer.present(installer.find("orca-mlips"))


def test_uma_needs_its_environment_and_a_huggingface_login(ai_root, monkeypatch):
    _env(ai_root, "orca_mlips", {"orca_mlips": "1.3.0", "aimnet": "0.2.6", "orb_models": "0.5.5"})
    assert not installer.present(installer.find("orca-mlips-uma"))
    _env(ai_root, "orca_mlips_uma", {"orca_mlips": "1.3.0", "fairchem_core": "2.25.0"},
         plugins=("uma",))
    assert installer.present(installer.find("orca-mlips-uma"))
    uma = om.mlips_backend_status()["uma"]
    assert uma["installed"] and uma["progext"].endswith("/orca_mlips_uma/bin/orca-mlips-uma")
    assert uma["hf_login"] is False
    assert "hf auth login" in uma["missing"] and "huggingface-cli login" in uma["missing"]
    # ExtOpt names the UMA environment's command, not the default one's.
    assert om.resolve_progext("uma").endswith("/orca_mlips_uma/bin/orca-mlips-uma")
    assert om.resolve_progext("orb").endswith("/orca_mlips/bin/orca-mlips-orb")
    token = Path(os.environ["HOME"]) / ".cache" / "huggingface" / "token"
    token.parent.mkdir(parents=True)
    token.write_text("x")
    uma = om.mlips_backend_status()["uma"]
    assert uma["hf_login"] is True and uma["missing"] == ""
    token.unlink()
    monkeypatch.setenv("HF_TOKEN", "x")
    assert om.mlips_backend_status()["uma"]["hf_login"] is True


def _oet_env(root: Path, dists: dict, scripts=("aimnet2", "mace", "uma")) -> Path:
    """An environment holding FACCT's orca-external-tools (distribution oet)."""
    prefix = root / "oet_env"
    (prefix / "bin").mkdir(parents=True)
    python = prefix / "bin" / "python"
    python.write_text("#!/bin/sh\nexit 1\n")
    python.chmod(0o755)
    site = prefix / "lib" / "python3.12" / "site-packages"
    site.mkdir(parents=True)
    for dist, version in dists.items():
        _dist(site, dist, version)
    for backend in scripts:
        exe = prefix / "bin" / f"oet_{backend}"
        exe.write_text("#!/bin/sh\n")
        exe.chmod(0o755)
    return python


def test_either_provider_installed_counts_and_the_choice_stays_the_model(ai_root, monkeypatch):
    """The CONTROL names the model; orca-mlips or FACCT's orca-external-tools
    may run it, and either one installed makes it available (metadata only)."""
    _env(ai_root, "orca_mlips", {"orca_mlips": "1.3.0", "aimnet": "0.2.6", "orb_models": "0.5.5"})
    python = _oet_env(ai_root, {"oet": "1.2.0", "mace_torch": "0.3.17"})
    monkeypatch.setenv("DELFIN_OET_PYTHON", str(python))
    status = om.mlips_backend_status()
    mace = status["mace"]
    assert mace["installed"] and mace["provider"] == "orca-external-tools"
    assert mace["progext"].endswith("/oet_env/bin/oet_mace")
    assert mace["by_provider"]["orca-external-tools"]["version"] == "1.2.0"
    # ExtOpt through orca-mlips never names another provider's command.
    assert not om.resolve_progext("mace").endswith("oet_mace")
    # Both there: orca-mlips first, both listed.
    _dist(python.parent.parent / "lib" / "python3.12" / "site-packages", "aimnet", "0.2.6")
    aim = om.mlips_backend_status()["aimnet2"]
    assert aim["providers"] == ["orca-mlips", "orca-external-tools"] and aim["provider"] == "orca-mlips"
    # orca-external-tools has no ORB script: ORB is orca-mlips' alone.
    assert om.mlips_backend_status()["orb"]["providers"] == ["orca-mlips"]


def test_availability_imports_no_torch(tmp_path):
    from conftest import child_env
    code = ("import sys\n"
            "from delfin.mlp_tools.orca_mlips import mlips_backend_status\n"
            "mlips_backend_status()\n"
            "print('torch' in sys.modules or 'oet' in sys.modules)\n")
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                          timeout=300, env=child_env(tmp_path))
    assert done.returncode == 0, done.stderr[-800:]
    assert done.stdout.strip().splitlines()[-1] == "False"


# ---- the installer -------------------------------------------------------------

def test_mace_and_uma_are_licensed_opt_in_tools_of_the_catalog():
    mace = installer.find("orca-mlips-mace")
    uma = installer.find("orca-mlips-uma")
    assert mace is installer.find("orca_mlips_mace") and uma is installer.find("orca_mlips_uma")
    for tool, switch in ((mace, "INSTALL_ORCA_MLIPS_MACE"), (uma, "INSTALL_ORCA_MLIPS_UMA")):
        assert tool.licensed and tool.group == "ai" and tool.switch == switch
        assert switch in installer.switches("ai")
        assert tool.name not in installer.profile("all")
        assert tool.notice
    assert mace.own_env == "orca_mlips" and mace.dist == "mace-torch"
    assert "Academic Software License" in mace.notice and "non-commercial" in mace.notice
    assert uma.own_env == "orca_mlips_uma"
    assert "hf auth login" in uma.notice and "huggingface-cli login" in uma.notice
    assert "https://huggingface.co/facebook/UMA" in uma.notice
    info = eb.PROGRAMS["orca_mlips_uma"]
    assert info["managed_env"] == ".mamba_env/orca_mlips_uma"
    assert info["python_env"] == "DELFIN_ORCA_MLIPS_UMA_PYTHON"
    assert info["install"] == "python -m delfin.installer --install orca-mlips-uma"
    # The default stays: aimnet2 + orb, unlicensed, in "all".
    default = installer.find("orca-mlips")
    assert not default.licensed and "orca_mlips" in installer.profile("all")


def test_installing_a_licensed_plugin_states_its_licence_first(monkeypatch, tmp_path):
    calls, said = [], []
    monkeypatch.setattr(installer, "_stage", lambda group: tmp_path / group)
    monkeypatch.setattr(installer, "present", lambda tool: True)

    def run(command, *, cwd, env, on_line, timeout):
        calls.append(env)
        said.append("<installer ran>")
        return True, []

    monkeypatch.setattr(installer, "_run", run)
    outcome = installer.install(["orca-mlips-mace"], on_line=said.append)
    assert outcome["ok"]
    assert said.index("<installer ran>") > 0
    assert "Academic Software License" in said[0]
    env = calls[0]
    assert env["INSTALL_ORCA_MLIPS_MACE"] == "1" and env["INSTALL_ORCA_MLIPS_UMA"] == "0"
    said.clear()
    installer.install(["orca-mlips-uma"], on_line=said.append)
    assert "huggingface-cli login" in said[0] and calls[-1]["INSTALL_ORCA_MLIPS_UMA"] == "1"


def test_the_script_installs_the_extras_pinned_opt_in_and_with_their_terms():
    text = SCRIPT.read_text()
    # Opt-in: never switched on by INSTALL_ALL.
    assert 'INSTALL_ORCA_MLIPS_MACE="${INSTALL_ORCA_MLIPS_MACE:-0}"' in text
    assert 'INSTALL_ORCA_MLIPS_UMA="${INSTALL_ORCA_MLIPS_UMA:-0}"' in text
    mace = next(l for l in text.splitlines() if l.startswith("ORCA_MLIPS_MACE_PIP_DEPS="))
    uma = next(l for l in text.splitlines() if l.startswith("ORCA_MLIPS_UMA_PIP_DEPS="))
    # Exact pins; MACE keeps the default environment's torch and numpy.
    assert "mace-torch==0.3.17" in mace and "torch==2.15.0" in mace and "numpy==2.4.6" in mace
    assert "fairchem-core==2.25.0" in uma and "torch==2.13.0" in uma
    # MACE goes into the orca-mlips environment, which is built first.
    body = text[text.index("install_orca_mlips() {"):text.index("install_orca_mlips_mace() {")]
    assert 'if [ "${INSTALL_ORCA_MLIPS_MACE}" = "1" ]; then' in body
    assert body.index("INSTALL_ORCA_MLIPS=1") < body.index("install_own_env INSTALL_ORCA_MLIPS ")
    mace_fn = text[text.index("install_orca_mlips_mace() {"):text.index("install_orca_mlips_uma() {")]
    assert "Academic Software License" in mace_fn
    assert mace_fn.index("LICENCE") < mace_fn.index("pip install")
    uma_fn = text[text.index("install_orca_mlips_uma() {"):]
    assert "huggingface-cli login" in uma_fn and "auth login" in uma_fn
    assert "install_own_env INSTALL_ORCA_MLIPS_UMA orca-mlips-uma orca_mlips_uma" in uma_fn
    # The default environment's own pins are unchanged.
    deps = next(l for l in text.splitlines() if l.startswith("ORCA_MLIPS_PIP_DEPS="))
    assert "mace" not in deps and "fairchem" not in deps


# ---- the Submit tab --------------------------------------------------------------

def _walk(widget):
    yield widget
    for child in getattr(widget, "children", ()) or ():
        yield from _walk(child)


@pytest.fixture()
def submit_tab(tmp_path):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.default_control = TEMPLATE
    ctx.run_js = lambda _script: None
    widget, refs = tab_submit.create_tab(ctx)
    return widget, refs


def test_the_goat_method_is_only_the_control_text(submit_tab):
    """No selector of its own: global_opt_method is a CONTROL line, and the tab
    shows no second copy of it."""
    widget, refs = submit_tab
    for gone in ("goat_method_widget", "goat_model_widget", "goat_method_label"):
        assert gone not in refs
    shown = list(_walk(widget))
    assert not any(getattr(w, "value", None) == "GOAT method:" for w in shown)
    assert any(w is refs["goat_method_status"] for w in shown)


def test_the_status_line_is_empty_unless_something_needs_doing(submit_tab, monkeypatch):
    from delfin.dashboard import tool_install

    _widget, refs = submit_tab
    control, status = refs["control_widget"], refs["goat_method_status"]
    installed = {"orca_mlips"}
    monkeypatch.setattr(tool_install, "is_present", lambda name: name in installed)
    # The suite switches automatic installs off; this line is about them.
    monkeypatch.setenv("DELFIN_AUTO_INSTALL_QM_TOOLS", "1")
    control.value = _with_method(control.value, "")
    assert status.value == ""
    control.value = _with_method(control.value, "mlip:orb")
    assert status.value == ""
    installed.clear()
    control.value = control.value + "\n"
    assert "not installed, SUBMIT installs it first" in status.value
    control.value = _with_method(control.value, "mlip:mace")
    assert "licensed" in status.value and "--install orca_mlips_mace" in status.value


def test_an_unknown_value_in_the_text_is_named_and_kept(submit_tab):
    _widget, refs = submit_tab
    control = refs["control_widget"]
    text = _with_method(control.value, "mlip:schnet")
    control.value = text
    assert "mlip:schnet" in refs["goat_method_status"].value
    assert control.value == text


# ---- where an MLIP GOAT is sent ----------------------------------------------------

def test_an_mlip_goat_is_never_sent_to_an_amd_gpu_partition():
    """Measured: routed to an MI300 partition, the CUDA build of the MLIP saw no
    /dev/nvidia* and GOAT stopped after 30 s."""
    from delfin.mlp_tools.goat_gpu_submit import cuda_partitions, gpu_partitions_for

    kept, dropped = cuda_partitions(["gpu_h100", "gpu_mi300", "gpu_a100_il", "gpu_mi250x"])
    assert kept == ("gpu_h100", "gpu_a100_il") and dropped == ("gpu_mi300", "gpu_mi250x")
    partitions, reason = gpu_partitions_for(["gpu_mi300"], "00:30:00")
    assert partitions == "" and "AMD" in reason and "NVIDIA" in reason


# ---- the check of a finished MLIP GOAT ------------------------------------------------

def _finished_goat(tmp_path: Path, extra: str) -> Path:
    run = tmp_path / "run"
    run.mkdir()
    (run / "extopt.out").write_text(
        extra + "TOTAL RUN TIME: 0 days 0 hours 26 minutes 24 seconds 146 msec\n"
        "****ORCA TERMINATED NORMALLY****\n")
    (run / "extopt.finalensemble.xyz").write_text(
        "3\n-155.0 converged=true\nC 0 0 0\nO 0 0 1.4\nH 0 1 0\n"
        "3\n-154.99 converged=true\nC 0 0 0\nO 0 0 1.4\nH 1 0 0\n")
    (run / "extopt.globalminimum.xyz").write_text("3\nmin\nC 0 0 0\nO 0 0 1.4\nH 0 1 0\n")
    return run


def test_a_finished_mlip_goat_is_not_failed_by_its_harmless_lines(tmp_path):
    """Measured in normally terminated ORB and MACE GOATs: ORCA's RFO notice and
    orca-mlips' server start race carry failure words and are no failure."""
    from delfin.mlp_tools.goat_e2e_check import check_goat_e2e

    run = _finished_goat(tmp_path, (
        "The lambda equations have not converged!\n"
        "[ERROR] [Errno 98] Address already in use[ERROR] [Errno 98] Address already in use\n"))
    report = check_goat_e2e(run)
    assert report["ok"] is True and report["terminated_normally"] is True
    assert any(f["level"] == "info" and "Errno 98" in f["message"] for f in report["findings"])


def test_a_real_failure_line_still_fails_the_check(tmp_path):
    from delfin.mlp_tools.goat_e2e_check import check_goat_e2e

    run = _finished_goat(tmp_path, (
        "The lambda equations have not converged!\nSCF NOT CONVERGED AFTER 50 CYCLES\n"))
    report = check_goat_e2e(run)
    assert report["ok"] is False and report["terminated_normally"] is False


def test_the_shipped_template_lists_the_choices_and_reads_as_xtb():
    from delfin.define import OLD_TEMPLATE

    # The shipped head (23.12.2026) and the head shipped before it.
    assert "global_opt_method=[XTB2|GXTB|XTB1|XTB0|XTBFF|mlip:aimnet2|mlip:orb|mlip:mace|mlip:uma]" in _SHIPPED
    assert "global_opt_method=[xtb|mlip:aimnet2|mlip:orb|mlip:mace|mlip:uma]" in OLD_TEMPLATE
    for head in (_SHIPPED, OLD_TEMPLATE):
        assert "global_optimizer=[none|GOAT|CREST]" in head
        assert gm.read_method(head)[0] == gm.XTB
        assert gm.read_method(_with_method(head, "mlip:orb"))[0] == "mlip:orb"
