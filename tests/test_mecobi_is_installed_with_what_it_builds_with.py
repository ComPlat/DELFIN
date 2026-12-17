"""MeCoBi is installed with the packages a build imports, and only then counted as installed.

A headless press of the Submit tab's BUILD button found MeCoBi "installed" while
every build failed with ``ModuleNotFoundError: No module named 'stk'``. The
installer put MeCoBi in with ``--no-deps`` and named no dependency at all
(``MECOBI_PIP_DEPS`` was empty), and both presence checks asked only for
``import mecobi``, which needs none of them.

Now its dependencies are the exact versions of MeCoBi's own lock
(``constraints.txt`` of the pinned commit), the environment's Python and xtb
are pinned like every other environment of its own, and both checks ask for
what a build imports: ``mecobi.pipeline`` and, beside it, stk and the rest.
"""

from __future__ import annotations

import hashlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

from delfin import installer
from delfin.common import external_builders as eb

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "delfin" / "ai_tools" / "install_ai_tools.sh"


def _assignment(name: str) -> str:
    line = next(line for line in SCRIPT.read_text(encoding="utf-8").splitlines()
                if line.startswith(f"{name}="))
    return line.split(":-", 1)[1].rsplit("}", 1)[0]


def _env(tmp_path: Path, monkeypatch) -> Path:
    """An environment of MeCoBi's own where DELFIN looks; its site-packages."""
    monkeypatch.setenv("DELFIN_AI_TOOLS_ROOT", str(tmp_path))
    monkeypatch.delenv(eb.TOOLS["mecobi"]["python_env"], raising=False)
    prefix = tmp_path / ".mamba_env" / "mecobi"
    (prefix / "bin").mkdir(parents=True)
    (prefix / "bin" / "python").write_text("#!/bin/sh\n")
    (prefix / "bin" / "python").chmod(0o755)
    site = prefix / "lib" / "python3.12" / "site-packages"
    site.mkdir(parents=True)
    return site


def _package(site: Path, dotted: str) -> None:
    path = site.joinpath(*dotted.split("."))
    path.mkdir(parents=True, exist_ok=True)
    (path / "__init__.py").write_text("")


# -- the presence check ------------------------------------------------------------

def test_mecobi_without_stk_is_not_installed(tmp_path, monkeypatch):
    """The environment the BUILD button met: mecobi importable, stk nowhere."""
    site = _env(tmp_path, monkeypatch)
    tool = installer.find("mecobi")
    (site / "mecobi").mkdir()
    (site / "mecobi" / "__init__.py").write_text("")
    (site / "mecobi" / "pipeline.py").write_text("import stk\n")
    assert not installer.present(tool)
    assert "mecobi" not in installer.installed()

    for module in tool.modules[1:]:
        _package(site, module)
    assert installer.present(tool)


def test_each_package_a_build_imports_is_asked_for(tmp_path, monkeypatch):
    site = _env(tmp_path, monkeypatch)
    tool = installer.find("mecobi")
    assert tool.modules[0] == "mecobi.pipeline"
    assert {"stk", "mchammer"} <= set(tool.modules)
    (site / "mecobi").mkdir()
    (site / "mecobi" / "__init__.py").write_text("")
    (site / "mecobi" / "pipeline.py").write_text("")
    for module in tool.modules[1:]:
        _package(site, module)
    assert installer.present(tool)
    for missing in tool.modules[1:]:
        shutil.rmtree(site / missing)
        assert not installer.present(tool), missing
        _package(site, missing)
    (site / "mecobi" / "pipeline.py").unlink()
    assert not installer.present(tool)


def test_a_repair_imports_what_a_build_imports(tmp_path, monkeypatch):
    """There, but a build cannot import it: reinstalled, not "checked"."""
    _env(tmp_path, monkeypatch)
    asked, installs = [], []

    def imports(module, timeout=300.0, python=None):
        asked.append((module, python))
        return False, "ModuleNotFoundError: No module named 'stk'"

    monkeypatch.setattr(installer, "_own_env_has", lambda tool, python: True)
    monkeypatch.setattr(installer, "_imports", imports)
    monkeypatch.setattr(installer, "install",
                        lambda names, **kw: installs.append(list(names)) or {"ok": True, "results": []})

    outcome = installer.repair(["mecobi"])

    assert [module for module, _python in asked] == ["mecobi.pipeline"]
    assert installs == [["mecobi"]]
    assert outcome["results"][0]["action"] == "reinstalled"
    assert "No module named 'stk'" in outcome["results"][0]["status"]


def test_every_other_environment_of_its_own_is_found_as_before(tmp_path, monkeypatch):
    """One module each: found by its files, as it always was."""
    monkeypatch.setenv("DELFIN_AI_TOOLS_ROOT", str(tmp_path))
    for name in ("rxembed", "molassembler", "metallogen"):
        tool = installer.find(name)
        assert len(tool.modules) == 1
        monkeypatch.delenv(eb.TOOLS[name]["python_env"], raising=False)
        prefix = tmp_path / ".mamba_env" / name
        (prefix / "bin").mkdir(parents=True)
        (prefix / "bin" / "python").write_text("#!/bin/sh\n")
        (prefix / "bin" / "python").chmod(0o755)
        site = prefix / "lib" / "python3.11" / "site-packages"
        site.mkdir(parents=True)
        assert not installer.present(tool)
        (site / f"{tool.modules[0]}.py").write_text("")
        assert installer.present(tool)


# -- the installer script ----------------------------------------------------------

def test_the_dependencies_are_named_and_pinned_exactly():
    deps = _assignment("MECOBI_PIP_DEPS").split()
    options = {"--extra-index-url"}
    packages = [d for i, d in enumerate(deps) if d not in options and deps[i - 1] not in options]
    assert packages, "MeCoBi goes in with --no-deps: its dependencies have to be named"
    for spec in packages:
        assert re.fullmatch(r"[A-Za-z0-9_.\-]+==[A-Za-z0-9_.+\-]+", spec), spec
    names = {spec.split("==")[0].lower() for spec in packages}
    # everything MeCoBi 0.1.1 requires (its pyproject.toml)
    assert {"numpy", "pandas", "rdkit", "stk", "stko", "mchammer", "torch", "tqdm"} <= names
    # PyTorch as MeCoBi's CI takes it: the CPU build, from the PyTorch index
    assert "torch==2.12.1+cpu" in packages
    assert deps[deps.index("--extra-index-url") + 1] == "https://download.pytorch.org/whl/cpu"


def test_the_environment_and_the_archive_are_pinned():
    specs = _assignment("MECOBI_CONDA_SPECS").split()
    assert re.fullmatch(r"python=3\.\d+\.\d+", specs[0]) and specs[-1] == "pip"
    for spec in specs[1:-1]:
        assert re.fullmatch(r"[a-z0-9_\-]+=[0-9][0-9.]*", spec), spec
    assert any(spec.startswith("xtb=") for spec in specs), "its GFN2 relaxation needs xtb"
    assert re.fullmatch(r"[0-9a-f]{64}", _assignment("MECOBI_SHA256"))


def test_both_checks_of_the_script_ask_for_what_a_build_imports():
    text = SCRIPT.read_text(encoding="utf-8")
    assert _assignment("MECOBI_MODULE") == installer.find("mecobi").modules[0]
    assert 'install_own_env INSTALL_MECOBI MeCoBi mecobi "${MECOBI_MODULE}"' in text
    assert '"mecobi:${MECOBI_MODULE}:MeCoBi"' in text
    assert '"mecobi:mecobi:MeCoBi"' not in text


def test_the_script_installs_the_pins_then_mecobi_and_checks_the_build_import(tmp_path):
    """With a fake micromamba and curl: the calls, in order, where DELFIN looks."""
    fake = tmp_path / "fakebin"
    fake.mkdir()
    (fake / "micromamba").write_text(
        '#!/bin/sh\n'
        'echo "micromamba $*" >> "$LOGDIR/calls.log"\n'
        # every package asked for is recorded in conda-meta, as micromamba does
        'metas=""; for a in "$@"; do case "$a" in -*|*/*|create|conda-forge) ;; *) metas="$metas ${a%%=*}" ;; esac; done\n'
        'prefix=""; while [ $# -gt 0 ]; do [ "$1" = "-p" ] && prefix="$2"; shift; done\n'
        'mkdir -p "$prefix/bin" "$prefix/conda-meta"\n'
        'for m in $metas; do : > "$prefix/conda-meta/$m-1.0-0.json"; done\n'
        'cat > "$prefix/bin/python" <<EOS\n'
        '#!/bin/sh\n'
        'echo "python \\$*" >> "$LOGDIR/calls.log"\n'
        'case "\\$*" in *"--no-deps"*) touch "$prefix/installed" ;; esac\n'
        'case "\\$*" in *"import "*) [ -e "$prefix/installed" ] || exit 1 ;; esac\n'
        'exit 0\n'
        'EOS\n'
        'chmod 755 "$prefix/bin/python"\n')
    (fake / "micromamba").chmod(0o755)
    (fake / "curl").write_text(
        '#!/bin/sh\n'
        'echo "curl $*" >> "$LOGDIR/calls.log"\n'
        'while [ $# -gt 0 ]; do [ "$1" = "-o" ] && dest="$2"; shift; done\n'
        'printf "fake-archive" > "$dest"\n')
    (fake / "curl").chmod(0o755)
    root = tmp_path / "ai_tools"
    root.mkdir()
    done = subprocess.run(
        ["bash", str(SCRIPT)], capture_output=True, text=True, timeout=120,
        env={"PATH": os.pathsep.join([str(fake), "/usr/bin", "/bin"]), "HOME": str(tmp_path),
             "LOGDIR": str(tmp_path), "DELFIN_PYTHON": sys.executable,
             "DELFIN_AI_TOOLS_ROOT": str(root), "INSTALL_MECOBI": "1",
             "MECOBI_SHA256": hashlib.sha256(b"fake-archive").hexdigest()})
    said = done.stdout + done.stderr
    calls = (tmp_path / "calls.log").read_text().splitlines()
    env_dir = root / ".mamba_env" / "mecobi"

    create = next(i for i, c in enumerate(calls) if c.startswith("micromamba create"))
    assert calls[create].endswith(f"-p {env_dir} -c conda-forge --override-channels "
                                  + _assignment("MECOBI_CONDA_SPECS"))
    deps = next(i for i, c in enumerate(calls)
                if c.startswith("python -m pip install --no-cache-dir --extra-index-url"))
    assert calls[deps].endswith(_assignment("MECOBI_PIP_DEPS"))
    tool = next(i for i, c in enumerate(calls) if "--no-deps" in c)
    assert f"--no-deps {env_dir}/mecobi-" in calls[tool]
    assert create < deps < tool
    imports = [c for c in calls if "-c import" in c]
    assert imports and all(c.endswith("-c import mecobi.pipeline") for c in imports), imports
    assert f"MeCoBi installed: {env_dir / 'bin' / 'python'}" in said, said[-2000:]
