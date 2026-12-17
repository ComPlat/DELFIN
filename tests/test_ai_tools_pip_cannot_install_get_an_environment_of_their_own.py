"""The AI tools pip cannot put beside DELFIN: an environment of their own, or a plain no.

An ``install.sh --all`` on HAICORE ended with eight AI tools "not installed":

* REINVENT4 and CDVAE are not on PyPI, MatterGen pins a CUDA 11.8 torch and
  numpy<2, AiZynthFinder Python < 3.13 and numpy<2. They are built now the way
  rxembed is, each in an environment of its own (micromamba) with exact pins,
  and DELFIN finds them there.
* GeoMol, torsional-diffusion and LocalRetro are repositories of scripts with
  no package, and ADMETlab 3.0 is a web service. pip was asked for names no
  index has, which could only fail. They are in no profile now, and naming one
  says why instead of running an installer.
"""

from __future__ import annotations

import os
import re
import subprocess
import tarfile
from pathlib import Path

import pytest

from delfin import installer
from delfin.common import external_builders as eb

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "delfin" / "ai_tools" / "install_ai_tools.sh"

OWN_ENV = ("reinvent", "mattergen", "cdvae", "aizynthfinder")
UNPACKAGED = ("geomol", "torsional_diffusion", "localretro", "admetlab")


def _function(name: str) -> str:
    text = SCRIPT.read_text(encoding="utf-8")
    return name + "() {" + text.split("\n" + name + "() {", 1)[1].split("\n}\n", 1)[0] + "\n}\n"


def _assignment(name: str) -> str:
    line = next(line for line in SCRIPT.read_text(encoding="utf-8").splitlines()
                if line.startswith(f"{name}="))
    return line.split(":-", 1)[1].rsplit("}", 1)[0]


# -- the catalog -----------------------------------------------------------------

@pytest.mark.parametrize("name", OWN_ENV)
def test_each_has_an_environment_of_its_own_delfin_knows(name):
    tool = installer.find(name)
    assert tool.own_env == name and not tool.unpackaged
    info = eb.PROGRAMS[name]
    assert info["managed_env"] == f".mamba_env/{name}"
    assert info["install"] == f"python -m delfin.installer --install {name}"
    assert info["python_env"] == f"DELFIN_{name.upper()}_PYTHON"
    assert info["dist"] == tool.modules[0]
    # not a structure builder: build_frames does not know it
    assert name not in eb.TOOLS


@pytest.mark.parametrize("name", UNPACKAGED)
def test_a_tool_with_no_package_is_in_no_profile(name):
    tool = installer.find(name)
    assert tool.unpackaged
    for profile in installer.PROFILES:
        assert name not in installer.profile(profile)
    assert not any(spec["tool"] == name for spec in installer.packages().values())


def test_the_all_profile_still_has_every_other_ai_tool():
    wanted = set(installer.profile("all"))
    for tool in installer.TOOLS:
        if tool.group == "ai" and not tool.licensed and not tool.unpackaged:
            assert tool.name in wanted, tool.name
    assert set(OWN_ENV) <= wanted


def test_naming_one_says_why_and_runs_no_installer(monkeypatch):
    runs = []
    monkeypatch.setattr(installer, "_install_family",
                        lambda *a, **k: runs.append(a) or (True, []))
    monkeypatch.setattr(installer, "present", lambda tool: False)
    said = []

    outcome = installer.install(["geomol", "admetlab"], on_line=said.append)

    assert runs == []
    assert outcome["ok"] is False
    assert [r["missing"] for r in outcome["results"]] == [["geomol"], ["admetlab"]]
    assert any("GeoMol cannot be installed" in line and "PattanaikL/GeoMol" in line for line in said)
    assert any("ADMETlab cannot be installed" in line and "web service" in line for line in said)


def test_the_rest_of_the_family_is_still_installed(monkeypatch):
    runs = []

    def family(group, tools, **kwargs):
        runs.append((group, [tool.name for tool in tools]))
        return True, []

    monkeypatch.setattr(installer, "_install_family", family)
    monkeypatch.setattr(installer, "present", lambda tool: tool.name != "localretro")

    outcome = installer.install(["localretro", "rxnmapper", "reinvent"])

    assert runs == [("ai", ["reinvent", "rxnmapper"])]
    assert [r["missing"] for r in outcome["results"]] == [["localretro"], []]


def test_one_already_there_is_left_alone(monkeypatch):
    """Somebody put GeoMol's scripts into a package of their own: it is there, nothing to say."""
    monkeypatch.setattr(installer, "_install_family", lambda *a, **k: pytest.fail("ran an installer"))
    monkeypatch.setattr(installer, "present", lambda tool: True)

    outcome = installer.install(["geomol"])

    assert outcome == {"ok": True, "results": []}


# -- the installer script --------------------------------------------------------

@pytest.mark.parametrize("name", OWN_ENV)
def test_every_dependency_is_pinned_exactly(name):
    deps = _assignment(f"{name.upper()}_PIP_DEPS").split()
    options = {"-f", "--extra-index-url"}
    packages = [d for i, d in enumerate(deps) if d not in options and deps[i - 1] not in options]
    assert packages
    for spec in packages:
        assert re.fullmatch(r"[A-Za-z0-9_.\-]+==[A-Za-z0-9_.+\-]+", spec), (name, spec)
    specs = _assignment(f"{name.upper()}_CONDA_SPECS").split()
    assert re.fullmatch(r"python=3\.\d+\.\d+", specs[0]) and specs[1:] == ["pip"]


@pytest.mark.parametrize("name", ("reinvent", "mattergen", "cdvae"))
def test_an_archive_is_pinned_and_held_to_its_sha256(name):
    assert re.fullmatch(r"[0-9a-f]{64}", _assignment(f"{name.upper()}_SHA256"))
    assert _assignment(f"{name.upper()}_URL").startswith("https://github.com/")


def test_aizynthfinder_is_the_pypi_release():
    assert _assignment("AIZYNTHFINDER_SPEC") == "aizynthfinder==4.4.1"


def test_the_gaps_in_the_tools_own_metadata_are_pinned():
    """Each found by running the tool, not by pip: pip resolved all four without complaint."""
    assert "scipy==" in _assignment("REINVENT_PIP_DEPS")
    assert "pyarrow==19." in _assignment("AIZYNTHFINDER_PIP_DEPS")
    setuptools = re.search(r"setuptools==(\d+)", _assignment("MATTERGEN_PIP_DEPS"))
    assert setuptools and int(setuptools.group(1)) < 81, "pkg_resources is gone from 81 on"
    cdvae = _assignment("CDVAE_PIP_DEPS")
    for pin in ("torchmetrics==0.5.1", "monty==2021.8.17", "ruamel.yaml==0.17.21",
                "numpy==1.23.5", "wandb==0.10.33", "protobuf==3.20.3"):
        assert pin in cdvae


def test_mattergen_and_cdvae_are_installed_beside_their_configs():
    text = SCRIPT.read_text(encoding="utf-8")
    calls = text[text.index("install_generative_tools() {"):]
    calls = calls[:calls.index("\n}\n")]
    assert '"${MATTERGEN_URL}" "${MATTERGEN_SHA256}" project' in calls
    assert '"${CDVAE_URL}" "${CDVAE_SHA256}" project' in calls
    assert "cdvae_dotenv" in calls
    # REINVENT4 and AiZynthFinder are installed as every other own environment is
    assert '"${REINVENT_URL}" "${REINVENT_SHA256}"\n' in calls
    assert calls.rstrip().endswith('"${AIZYNTHFINDER_SPEC}" ""')


@pytest.mark.parametrize("name", UNPACKAGED)
def test_the_script_asks_pip_for_none_of_them(name):
    text = SCRIPT.read_text(encoding="utf-8")
    switch = f"INSTALL_{name.upper()}"
    assert f'{switch}="${{{switch}:-${{INSTALL_ALL}}}}"' in text
    assert f"not_packaged {switch} " in text
    assert not re.search(rf'pip_install "\${{python_bin}}" {switch}\b', text)


def _bash(script: str, env: dict) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", "-c", script], capture_output=True, text=True,
                          timeout=60, env={"PATH": os.environ["PATH"], **env})


def test_not_packaged_says_so_only_when_asked_for():
    script = ('log() { printf "[ai_tools] %s\\n" "$*"; }\n'
              + _function("not_packaged") + "not_packaged INSTALL_GEOMOL GeoMol 'somewhere: scripts only'\n")
    asked = _bash(script, {"INSTALL_GEOMOL": "1"})
    assert asked.returncode == 0
    assert "GeoMol: no package exists to install (somewhere: scripts only); skipped" in asked.stdout
    not_asked = _bash(script, {"INSTALL_GEOMOL": "0"})
    assert "INSTALL_GEOMOL: skipped" in not_asked.stdout


def _archive(tmp_path: Path) -> Path:
    src = tmp_path / "tool-1.0"
    (src / "tool").mkdir(parents=True)
    (src / "tool" / "__init__.py").write_text("")
    (src / "conf").mkdir()
    (src / "conf" / "default.yaml").write_text("a: 1\n")
    archive = tmp_path / "tool.tar.gz"
    with tarfile.open(archive, "w:gz") as tar:
        tar.add(src, arcname="tool-1.0")
    return archive


def _own_env_run(tmp_path: Path, layout: str) -> tuple[subprocess.CompletedProcess, Path, str]:
    """install_own_env with a micromamba, a download and a python that only record."""
    root = tmp_path / "ai_tools"
    archive = _archive(tmp_path)
    record = tmp_path / "calls.log"
    stubs = f'''
log()  {{ printf "[ai_tools] %s\\n" "$*"; }}
warn() {{ printf "[ai_tools] WARNING: %s\\n" "$*" >&2; }}
find_micromamba() {{ echo /bin/true; }}
fetch_checked() {{ cp "{archive}" "$3"; }}
epic_mace_python() {{
  case "$*" in *"-c import"*) [ -f "{tmp_path}/installed" ];; *)
    echo "$*" >> "{record}"
    case "$*" in *"pip install"*"--no-deps"*) touch "{tmp_path}/installed";; esac;; esac
}}
'''
    env_dir = root / ".mamba_env" / "tool"
    (env_dir / "bin").mkdir(parents=True)
    (env_dir / "bin" / "python").write_text("#!/bin/sh\n")
    (env_dir / "bin" / "python").chmod(0o755)
    # install_own_env with the functions it locks, builds and swaps environments with
    helpers = ("have", "env_lock_held", "with_env_lock", "env_link_target", "env_link_refused",
               "env_recover", "env_sweep", "env_build_dir", "replace_path", "env_swap",
               "env_failed", "env_done", "mamba_create")
    script = (stubs + "".join(_function(name) for name in helpers) + _function("install_own_env")
              + f"install_own_env INSTALL_TOOL Tool tool tool 'python=3.12.16 pip' "
                f"'dep==1' https://example.invalid/tool.tar.gz {'0' * 64} {layout}\n")
    (tmp_path / "logs").mkdir()
    done = _bash(script, {"ROOT": str(root), "LOG_DIR": str(tmp_path / "logs"),
                          "INSTALL_TOOL": "1", "FORCE_REINSTALL": "0"})
    return done, env_dir, record.read_text() if record.exists() else ""


def test_a_project_tool_is_unpacked_and_installed_editable_from_there(tmp_path):
    done, env_dir, calls = _own_env_run(tmp_path, "project")

    assert done.returncode == 0, done.stderr
    assert (env_dir / "project" / "conf" / "default.yaml").is_file()
    assert f"--no-deps --use-pep517 -e {env_dir / 'project'}" in calls
    assert "Tool installed" in done.stdout


def test_without_project_the_archive_is_installed_as_before(tmp_path):
    done, env_dir, calls = _own_env_run(tmp_path, "")

    assert done.returncode == 0, done.stderr
    assert not (env_dir / "project").exists()
    assert re.search(r"--no-deps \S+/tool-0{12}\.tar\.gz", calls)
    assert "-e " not in calls


def test_cdvae_finds_its_project_through_a_dotenv_at_the_environment(tmp_path):
    root = tmp_path / "ai_tools"
    env_dir = root / ".mamba_env" / "cdvae"
    (env_dir / "project" / "conf").mkdir(parents=True)
    script = 'log() { printf "[ai_tools] %s\\n" "$*"; }\n' + _function("cdvae_dotenv") + "cdvae_dotenv\n"

    done = _bash(script, {"ROOT": str(root), "INSTALL_CDVAE": "1"})

    assert done.returncode == 0, done.stderr
    dotenv = dict(line.split("=", 1) for line in (env_dir / ".env").read_text().splitlines())
    assert dotenv == {"PROJECT_ROOT": str(env_dir / "project"),
                      "HYDRA_JOBS": str(env_dir / "runs" / "hydra"),
                      "WABDB_DIR": str(env_dir / "runs" / "wandb")}
    assert (env_dir / "runs" / "hydra").is_dir() and (env_dir / "runs" / "wandb").is_dir()


# -- what DELFIN reports ---------------------------------------------------------

def _fake_env(root: Path, name: str, version: str) -> None:
    prefix = root / ".mamba_env" / name
    (prefix / "bin").mkdir(parents=True)
    (prefix / "bin" / "python").write_text("#!/bin/sh\n")
    (prefix / "bin" / "python").chmod(0o755)
    meta = prefix / "lib" / "python3.12" / "site-packages" / f"{name}-{version}.dist-info"
    meta.mkdir(parents=True)
    meta.joinpath("METADATA").write_text(f"Metadata-Version: 2.1\nName: {name}\nVersion: {version}\n")


@pytest.mark.parametrize("name,version", (("reinvent", "4.9.34"), ("mattergen", "1.0.3"),
                                          ("cdvae", "0.0.1"), ("aizynthfinder", "4.4.1")))
def test_the_ai_summary_finds_it_in_its_environment(tmp_path, monkeypatch, name, version):
    from delfin import ai_tools

    root = tmp_path / "ai_tools"
    monkeypatch.setenv("DELFIN_AI_TOOLS_ROOT", str(root))
    monkeypatch.delenv(f"DELFIN_{name.upper()}_PYTHON", raising=False)
    monkeypatch.setattr(ai_tools, "_has_spec", lambda module: False)
    available = getattr(ai_tools, f"{name}_available")
    version_of = getattr(ai_tools, f"get_{name}_version")

    assert not available() and version_of() is None
    _fake_env(root, name, version)
    assert available() and version_of() == version
    assert installer.present(installer.find(name))


def test_the_ai_summary_hints_are_commands_that_work():
    from delfin import ai_tools

    hints = {label: hint for label, _, _, _, _, hint in ai_tools._TOOL_REGISTRY}
    for label, name in (("REINVENT4", "reinvent"), ("MatterGen", "mattergen"),
                        ("CDVAE", "cdvae"), ("AiZynthFinder", "aizynthfinder")):
        assert hints[label] == f"python -m delfin.installer --install {name}"
    for label in ("GeoMol", "torsional-diffusion", "LocalRetro", "ADMETlab"):
        assert not hints[label].startswith("pip install"), label
