"""A compiler module loaded by the login shell does not reach what the installer builds.

HAICORE loads Intel oneAPI into every login shell: CC=icx, FC=ifx and
CFLAGS/FFLAGS=-O2 -xCORE-AVX2. The installer built OpenMPI with icx, so libmpi
needed libimf/libsvml/libirng and the module's libhwloc, and ORCA's MPI ran only
while that module was loaded. The std2 build calls gcc by name and stopped on the
inherited flag ("gcc: error: language CORE-AVX2 not recognized").
"""

import os
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
INSTALLER = REPO / "delfin" / "installers" / "install_delfin.sh"

INTEL_SHELL = {
    "CC": "/opt/intel/oneapi/compiler/bin/icx",
    "CXX": "/opt/intel/oneapi/compiler/bin/icpx",
    "FC": "/opt/intel/oneapi/compiler/bin/ifx",
    "F77": "/opt/intel/oneapi/compiler/bin/ifx",
    "CFLAGS": "-O2 -xCORE-AVX2",
    "CXXFLAGS": "-O2 -xCORE-AVX2",
    "FFLAGS": "-O2 -xCORE-AVX2",
    "FCFLAGS": "-O2 -xCORE-AVX2",
}
REPORTED = ("CC", "CXX", "FC", "F77", "F90", "CFLAGS", "CXXFLAGS", "FFLAGS", "FCFLAGS")


def _function(path: Path, name: str) -> str:
    text = path.read_text(encoding="utf-8")
    return name + "() {" + text.split("\n" + name + "() {", 1)[1].split("\n}\n", 1)[0] + "\n}\n"


def _gnu_bin(tmp_path: Path, *names: str) -> Path:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    for name in names:
        tool = bin_dir / name
        tool.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
        tool.chmod(0o755)
    return bin_dir


def _after_toolchain(env: dict) -> tuple[dict, str]:
    script = ("set -euo pipefail\n"
              "log() { printf '[delfin-install] %s\\n' \"$*\"; }\n"
              "have() { command -v \"$1\" >/dev/null 2>&1; }\n"
              + _function(INSTALLER, "use_gnu_toolchain")
              + "use_gnu_toolchain\n"
              + "".join(f'printf "%s=%s\\n" {v} "${{{v}-<unset>}}"\n' for v in REPORTED))
    out = subprocess.run(["bash", "-c", script], capture_output=True, text=True, timeout=30,
                         check=True, env=env).stdout
    values = dict(line.split("=", 1) for line in out.splitlines() if "=" in line
                  and not line.startswith("[delfin-install]"))
    return values, out


def test_intel_compilers_and_flags_are_set_aside_for_the_gnu_ones(tmp_path):
    bin_dir = _gnu_bin(tmp_path, "gcc", "g++", "gfortran")
    values, out = _after_toolchain({"PATH": f"{bin_dir}:/usr/bin:/bin", **INTEL_SHELL})
    assert values["CC"] == "gcc"
    assert values["CXX"] == "g++"
    assert values["FC"] == values["F77"] == values["F90"] == "gfortran"
    for flags in ("CFLAGS", "CXXFLAGS", "FFLAGS", "FCFLAGS"):
        assert values[flags] == "<unset>"
    assert "set aside from this shell" in out and "CFLAGS" in out and "DELFIN_KEEP_COMPILER_ENV=1" in out


def test_a_shell_without_a_module_is_left_quiet(tmp_path):
    bin_dir = _gnu_bin(tmp_path, "gcc", "g++", "gfortran")
    values, out = _after_toolchain({"PATH": f"{bin_dir}:/usr/bin:/bin"})
    assert values["CC"] == "gcc"
    assert "set aside" not in out


def test_without_gfortran_an_intel_fortran_is_not_left_behind(tmp_path):
    bin_dir = _gnu_bin(tmp_path, "gcc", "g++")
    values, _ = _after_toolchain({"PATH": f"{bin_dir}:/usr/bin:/bin", **INTEL_SHELL})
    if not any(Path(d, "gfortran").exists() for d in ("/usr/bin", "/bin")):
        assert values["FC"] == "<unset>"
    assert "ifx" not in values["FC"]


def test_keep_compiler_env_keeps_the_shells_choice(tmp_path):
    bin_dir = _gnu_bin(tmp_path, "gcc", "g++", "gfortran")
    values, _ = _after_toolchain({"PATH": f"{bin_dir}:/usr/bin:/bin", **INTEL_SHELL,
                                  "DELFIN_KEEP_COMPILER_ENV": "1"})
    assert values["CC"] == INTEL_SHELL["CC"]
    assert values["CFLAGS"] == INTEL_SHELL["CFLAGS"]


def test_the_toolchain_is_settled_before_anything_is_built():
    main = _function(INSTALLER, "main")
    assert "use_gnu_toolchain" in main
    assert main.index("use_gnu_toolchain") < main.index("ensure_venv")


def test_openmpi_brings_its_own_hwloc_and_libevent():
    build = _function(INSTALLER, "build_openmpi")
    assert "--with-hwloc=internal" in build
    assert "--with-libevent=internal" in build


def test_mpi_builds_use_the_installers_openmpi_not_the_modules(tmp_path):
    ompi = tmp_path / "openmpi-4.1.8"
    (ompi / "bin").mkdir(parents=True)
    for name in ("mpicc", "mpicxx", "mpifort", "mpirun"):
        (ompi / "bin" / name).write_text("#!/bin/sh\n", encoding="utf-8")
        (ompi / "bin" / name).chmod(0o755)
    script = ("set -euo pipefail\nlog() { printf '%s\\n' \"$*\"; }\n"
              + _function(INSTALLER, "use_own_openmpi")
              + f'OMPI_FOUND="{ompi}"\nuse_own_openmpi\n'
              + 'printf "%s\\n" "$MPICC" "$MPIRUN" "$MPI_ROOT" "${PATH%%:*}"\n')
    env = {"PATH": "/usr/bin:/bin", "MPICC": "/opt/module/openmpi-5.0/bin/mpicc",
           "MPI_ROOT": "/opt/module/openmpi-5.0"}
    lines = subprocess.run(["bash", "-c", script], capture_output=True, text=True, timeout=30,
                           check=True, env=env).stdout.splitlines()
    assert lines[-4:] == [f"{ompi}/bin/mpicc", f"{ompi}/bin/mpirun", str(ompi), f"{ompi}/bin"]
    assert any("not /opt/module/openmpi-5.0/bin/mpicc" in line for line in lines)


def test_mpi_is_settled_after_openmpi_and_before_the_tools():
    main = _function(INSTALLER, "main")
    assert main.index("ensure_openmpi") < main.index("use_own_openmpi") < main.index("run_tools")


def test_an_openmpi_that_loads_only_with_the_module_is_not_reused(tmp_path):
    prefix = tmp_path / "openmpi-4.1.8"
    (prefix / "bin").mkdir(parents=True)
    (prefix / "lib").mkdir()
    # Stands in for an icx build: it starts only while the module's lib dir is on the path.
    (prefix / "bin" / "ompi_info").write_text(
        '#!/bin/sh\ncase ":$LD_LIBRARY_PATH:" in *:/opt/intel/compiler/lib:*) exit 0 ;; esac\nexit 127\n',
        encoding="utf-8")
    (prefix / "bin" / "ompi_info").chmod(0o755)
    script = _function(INSTALLER, "openmpi_works") + f'openmpi_works "{prefix}"\n'
    env = {"PATH": "/usr/bin:/bin", "LD_LIBRARY_PATH": "/opt/intel/compiler/lib"}
    assert subprocess.run(["bash", "-c", script], env=env, timeout=30).returncode != 0
