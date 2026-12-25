"""No program DELFIN starts gets an empty or relative PATH/LD_LIBRARY_PATH entry.

``prefix + ":" + os.environ.get("LD_LIBRARY_PATH", "")`` ends in ``:`` when
the variable is unset or empty; the loader and the shell read an empty entry
as the working directory, where ORCA, xtb and CREST run. Every place that
puts a tool folder in front of these variables goes through
``delfin.common.paths.search_path``. Input: each such place with the
variables unset, empty or holding ``.``/relative entries. Output: the value
the started program would see.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _unsafe(value: str) -> list[str]:
    return [e for e in value.split(os.pathsep) if not e or not os.path.isabs(e)]


@pytest.fixture(params=["unset", "empty", "relative"])
def inherited(request, monkeypatch):
    """PATH keeps the system folders (the probes need /bin/sh); what is
    added is the case under test."""
    base = "/usr/bin:/bin"
    if request.param == "unset":
        monkeypatch.setenv("PATH", base)
        monkeypatch.delenv("LD_LIBRARY_PATH", raising=False)
    elif request.param == "empty":
        monkeypatch.setenv("PATH", base + ":")
        monkeypatch.setenv("LD_LIBRARY_PATH", "")
    else:
        monkeypatch.setenv("PATH", ".:" + base + ":bin")
        monkeypatch.setenv("LD_LIBRARY_PATH", "lib::.")
    return request.param


def test_the_qm_tool_environment(inherited, tmp_path, monkeypatch):
    from delfin import qm_runtime

    (tmp_path / "bin").mkdir()
    monkeypatch.setattr(qm_runtime, "get_qm_tools_root", lambda: tmp_path)
    monkeypatch.setattr(qm_runtime, "iter_qm_tools_bin_dirs", lambda: [tmp_path / "bin"])
    monkeypatch.setattr(qm_runtime, "iter_csp_tools_bin_dirs", lambda: [])
    monkeypatch.setattr(qm_runtime, "iter_mlp_tools_bin_dirs", lambda: [])
    env = qm_runtime._prepare_tool_environment()
    assert env["PATH"].split(os.pathsep)[0] == str(tmp_path / "bin")
    assert _unsafe(env["PATH"]) == []


def test_the_parallel_orca_environment_of_the_saddle_search(inherited, tmp_path):
    from delfin.dashboard import saddle

    env = saddle._child_environment(str(tmp_path / "orca"), 1)
    assert env["PATH"].split(os.pathsep)[0] == str(tmp_path)
    assert _unsafe(env["PATH"]) == []


def test_the_openmpi_build_environment(inherited, tmp_path, monkeypatch):
    from delfin import installer

    ompi = tmp_path / "ompi"
    (ompi / "bin").mkdir(parents=True)
    (ompi / "bin" / "mpicc").write_text("#!/bin/sh\n")
    (ompi / "bin" / "mpicc").chmod(0o755)
    monkeypatch.setattr(installer, "_has_foreign_toolchain", lambda env: True)
    env = dict(os.environ, OPENMPI_PREFIX=str(ompi))
    out, _ = installer.gnu_build_env(env)
    assert out["LD_LIBRARY_PATH"] == str(ompi / "lib")
    assert out["PATH"].split(os.pathsep)[0] == str(ompi / "bin")
    assert _unsafe(out["PATH"]) == []


def test_a_tool_folder_put_on_the_process_path(inherited, tmp_path):
    from delfin import runtime_setup

    runtime_setup._prepend_path_env_once(str(tmp_path))
    assert os.environ["PATH"].split(os.pathsep)[0] == str(tmp_path)
    assert _unsafe(os.environ["PATH"]) == []


def test_a_relative_orca_base_reaches_the_path_as_its_absolute_form(inherited, tmp_path,
                                                                   monkeypatch):
    """DELFIN's own folders are made absolute; only inherited relative
    entries are dropped."""
    from delfin import runtime_setup

    (tmp_path / "orca").mkdir()
    monkeypatch.chdir(tmp_path)
    for name in ("DELFIN_ORCA_BASE", "ORCA_PATH", "ORCA_PLOT"):
        # setenv first: delenv of an unset name records nothing to undo,
        # and the call below sets these.
        monkeypatch.setenv(name, "")
        monkeypatch.delenv(name)
    runtime_setup.apply_runtime_environment(orca_base="orca")
    assert os.environ["PATH"].split(os.pathsep)[0] == str(tmp_path / "orca")
    assert _unsafe(os.environ["PATH"]) == []


def test_the_folder_of_a_relative_orca_is_kept_absolute(inherited, tmp_path, monkeypatch):
    from delfin.dashboard import saddle

    monkeypatch.chdir(tmp_path)
    env = saddle._child_environment("bin/orca", 1)
    assert env["PATH"].split(os.pathsep)[0] == str(tmp_path / "bin")
    assert _unsafe(env["PATH"]) == []


def test_the_written_env_file_adds_no_empty_entry(inherited, tmp_path):
    from delfin import runtime_setup

    orca = tmp_path / "orca"
    orca.mkdir()
    (orca / "orca").write_text("#!/bin/sh\n")
    (orca / "orca").chmod(0o755)
    script = runtime_setup.write_delfin_env_file(orca_base=str(orca),
                                                 env_path=tmp_path / "env.sh")
    if inherited == "unset":
        prelude = "unset LD_LIBRARY_PATH; "
    elif inherited == "empty":
        prelude = "export PATH=\"/usr/bin:/bin\"; export LD_LIBRARY_PATH=; "
    else:
        pytest.skip("the env file prepends; it does not clean an inherited value")
    out = subprocess.run(
        ["/bin/sh", "-c", f'{prelude}PATH=/usr/bin:/bin; . "$1" >/dev/null 2>&1; '
                          'printf "%s\\n%s" "$PATH" "$LD_LIBRARY_PATH"', "sh", str(script)],
        capture_output=True, text=True, check=True, env={"PATH": "/usr/bin:/bin"}).stdout
    path, _, lib = out.partition("\n")
    assert str(orca) in path.split(os.pathsep)
    assert _unsafe(path) == [] and _unsafe(lib) == []


@pytest.mark.parametrize("script", [
    "submit_templates/submit_delfin.sh", "installers/install_delfin.sh",
    "qm_tools/env.sh", "csp_tools/env.sh", "mlp_tools/env.sh",
])
def test_a_shell_script_prepends_with_the_guarded_form(script):
    """``dir:$VAR`` is written ``dir${VAR:+:$VAR}``: no separator is added
    when VAR is unset or empty."""
    text = (ROOT / "delfin" / script).read_text()
    for name in ("PATH", "LD_LIBRARY_PATH"):
        for bad in (f":${name}\"", f":${{{name}}}\""):
            for line in text.splitlines():
                if f"export {name}=" in line:
                    assert bad not in line, f"{script}: {line.strip()}"
