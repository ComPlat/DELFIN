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


def _intel_shell(tmp_path: Path) -> dict:
    """INTEL_SHELL with compilers that answer --version as icx/icpx/ifx do."""
    intel = tmp_path / "intel"
    intel.mkdir()
    env = dict(INTEL_SHELL)
    for var, name in (("CC", "icx"), ("CXX", "icpx"), ("FC", "ifx"), ("F77", "ifx")):
        tool = intel / name
        tool.write_text("#!/bin/sh\necho 'Intel(R) oneAPI DPC++/C++ Compiler 2025.1.0'\n", encoding="utf-8")
        tool.chmod(0o755)
        env[var] = str(tool)
    return env


def _after_toolchain(env: dict) -> tuple[dict, str]:
    script = ("set -euo pipefail\n"
              "log() { printf '[delfin-install] %s\\n' \"$*\"; }\n"
              "have() { command -v \"$1\" >/dev/null 2>&1; }\n"
              + "FOREIGN_TOOLCHAIN=0\n"
              + "".join(_function(INSTALLER, n) for n in
                        ("compiler_is_gnu", "shell_has_foreign_toolchain", "use_gnu_toolchain"))
              + "use_gnu_toolchain\n"
              + "".join(f'printf "%s=%s\\n" {v} "${{{v}-<unset>}}"\n' for v in REPORTED))
    out = subprocess.run(["bash", "-c", script], capture_output=True, text=True, timeout=30,
                         check=True, env=env).stdout
    values = dict(line.split("=", 1) for line in out.splitlines() if "=" in line
                  and not line.startswith("[delfin-install]"))
    return values, out


def test_intel_compilers_and_flags_are_set_aside_for_the_gnu_ones(tmp_path):
    bin_dir = _gnu_bin(tmp_path, "gcc", "g++", "gfortran")
    values, out = _after_toolchain({"PATH": f"{bin_dir}:/usr/bin:/bin", **_intel_shell(tmp_path)})
    assert values["CC"] == "gcc"
    assert values["CXX"] == "g++"
    assert values["FC"] == values["F77"] == values["F90"] == "gfortran"
    for flags in ("CFLAGS", "CXXFLAGS", "FFLAGS", "FCFLAGS"):
        assert values[flags] == "<unset>"
    assert "set aside from this shell" in out and "CFLAGS" in out and "DELFIN_KEEP_COMPILER_ENV=1" in out


def test_a_shell_without_a_module_is_left_as_it_is(tmp_path):
    bin_dir = _gnu_bin(tmp_path, "gcc", "g++", "gfortran")
    values, out = _after_toolchain({"PATH": f"{bin_dir}:/usr/bin:/bin"})
    assert all(values[v] == "<unset>" for v in REPORTED)
    assert "set aside" not in out


def test_a_gnu_module_shell_keeps_its_compilers_and_flags(tmp_path):
    # Other clusters: a gcc module with its own flags is not touched.
    gnu = tmp_path / "gcc-13" / "bin"
    gnu.mkdir(parents=True)
    for name in ("gcc", "g++", "gfortran"):
        (gnu / name).write_text(f"#!/bin/sh\necho '{name} (GCC) 13.2.0'\n", encoding="utf-8")
        (gnu / name).chmod(0o755)
    shell = {"PATH": f"{gnu}:/usr/bin:/bin", "CC": str(gnu / "gcc"), "CXX": str(gnu / "g++"),
             "FC": str(gnu / "gfortran"), "CFLAGS": "-O3 -march=native", "FFLAGS": "-O3"}
    values, out = _after_toolchain(shell)
    assert values["CC"] == shell["CC"] and values["FC"] == shell["FC"]
    assert values["CFLAGS"] == "-O3 -march=native" and values["FFLAGS"] == "-O3"
    assert values["F77"] == "<unset>"
    assert "set aside" not in out


def test_an_intel_flag_alone_is_enough_to_step_in(tmp_path):
    bin_dir = _gnu_bin(tmp_path, "gcc", "g++", "gfortran")
    values, out = _after_toolchain({"PATH": f"{bin_dir}:/usr/bin:/bin", "CFLAGS": "-O2 -xCORE-AVX2"})
    assert values["CFLAGS"] == "<unset>" and "set aside" in out


def test_without_gfortran_an_intel_fortran_is_not_left_behind(tmp_path):
    bin_dir = _gnu_bin(tmp_path, "gcc", "g++")
    values, _ = _after_toolchain({"PATH": f"{bin_dir}:/usr/bin:/bin", **_intel_shell(tmp_path)})
    if not any(Path(d, "gfortran").exists() for d in ("/usr/bin", "/bin")):
        assert values["FC"] == "<unset>"
    assert "ifx" not in values["FC"]


def test_keep_compiler_env_keeps_the_shells_choice(tmp_path):
    bin_dir = _gnu_bin(tmp_path, "gcc", "g++", "gfortran")
    intel = _intel_shell(tmp_path)
    values, _ = _after_toolchain({"PATH": f"{bin_dir}:/usr/bin:/bin", **intel,
                                  "DELFIN_KEEP_COMPILER_ENV": "1"})
    assert values["CC"] == intel["CC"]
    assert values["CFLAGS"] == INTEL_SHELL["CFLAGS"]


def test_the_toolchain_is_settled_before_anything_is_built():
    main = _function(INSTALLER, "main")
    assert "use_gnu_toolchain" in main
    assert main.index("use_gnu_toolchain") < main.index("ensure_venv")


def test_openmpi_brings_its_own_hwloc_and_libevent_only_beside_a_foreign_module():
    build = _function(INSTALLER, "build_openmpi")
    assert 'if [ "$FOREIGN_TOOLCHAIN" = 1 ]; then own_libs="--with-hwloc=internal --with-libevent=internal"; fi' in build
    assert "${own_libs:+$own_libs}" in build


def test_mpi_builds_use_the_installers_openmpi_not_the_modules(tmp_path):
    ompi = tmp_path / "openmpi-4.1.8"
    (ompi / "bin").mkdir(parents=True)
    for name in ("mpicc", "mpicxx", "mpifort", "mpirun"):
        (ompi / "bin" / name).write_text("#!/bin/sh\n", encoding="utf-8")
        (ompi / "bin" / name).chmod(0o755)
    script = ("set -euo pipefail\nlog() { printf '%s\\n' \"$*\"; }\n"
              + _function(INSTALLER, "use_own_openmpi")
              + f'FOREIGN_TOOLCHAIN=1\nOMPI_FOUND="{ompi}"\nuse_own_openmpi\n'
              + 'printf "%s\\n" "$MPICC" "$MPIRUN" "$MPI_ROOT" "${PATH%%:*}" "$LD_LIBRARY_PATH"\n')
    env = {"PATH": "/usr/bin:/bin", "MPICC": "/opt/module/openmpi-5.0/bin/mpicc",
           "MPI_ROOT": "/opt/module/openmpi-5.0", "LD_LIBRARY_PATH": "/opt/module/openmpi-5.0/lib"}
    lines = subprocess.run(["bash", "-c", script], capture_output=True, text=True, timeout=30,
                           check=True, env=env).stdout.splitlines()
    assert lines[-5:] == [f"{ompi}/bin/mpicc", f"{ompi}/bin/mpirun", str(ompi), f"{ompi}/bin",
                          f"{ompi}/lib:/opt/module/openmpi-5.0/lib"]
    assert any("not /opt/module/openmpi-5.0/bin/mpicc" in line for line in lines)


def test_without_a_foreign_module_the_shells_mpi_is_left_alone(tmp_path):
    ompi = tmp_path / "openmpi-4.1.8"
    (ompi / "bin").mkdir(parents=True)
    (ompi / "bin" / "mpicc").write_text("#!/bin/sh\n", encoding="utf-8")
    (ompi / "bin" / "mpicc").chmod(0o755)
    script = ("set -euo pipefail\nlog() { :; }\n" + _function(INSTALLER, "use_own_openmpi")
              + f'FOREIGN_TOOLCHAIN=0\nOMPI_FOUND="{ompi}"\nuse_own_openmpi\necho "$MPICC"\n')
    out = subprocess.run(["bash", "-c", script], capture_output=True, text=True, timeout=30, check=True,
                         env={"PATH": "/usr/bin:/bin", "MPICC": "/opt/site/openmpi/bin/mpicc"}).stdout
    assert out.strip() == "/opt/site/openmpi/bin/mpicc"


def test_mpi_is_settled_after_openmpi_and_before_the_tools():
    main = _function(INSTALLER, "main")
    assert main.index("ensure_openmpi") < main.index("use_own_openmpi") < main.index("run_tools")



def _icx_like_openmpi(root: Path) -> Path:
    """An OpenMPI prefix whose ompi_info starts only while the module's lib dir is on the path."""
    prefix = root / "openmpi-4.1.8"
    (prefix / "bin").mkdir(parents=True)
    (prefix / "lib").mkdir()
    (prefix / "bin" / "ompi_info").write_text(
        '#!/bin/sh\ncase ":$LD_LIBRARY_PATH:" in *:/opt/intel/compiler/lib:*) exit 0 ;; esac\nexit 127\n',
        encoding="utf-8")
    (prefix / "bin" / "ompi_info").chmod(0o755)
    (prefix / "bin" / "mpirun").write_text("#!/bin/sh\necho 'mpirun (Open MPI) 4.1.8'\n", encoding="utf-8")
    (prefix / "bin" / "mpirun").chmod(0o755)
    return prefix


MODULE_SHELL = {"PATH": "/usr/bin:/bin", "LD_LIBRARY_PATH": "/opt/intel/compiler/lib"}


def _shell_without_a_matching_system_mpi(root: Path) -> dict:
    """A host's own /usr/bin/mpirun of the same series would be taken instead of a rebuild."""
    shadow = root / "shadow-bin"
    shadow.mkdir(parents=True, exist_ok=True)
    (shadow / "mpirun").write_text("#!/bin/sh\necho 'mpirun (Open MPI) 5.0.0'\n", encoding="utf-8")
    (shadow / "mpirun").chmod(0o755)
    return {**MODULE_SHELL, "PATH": f"{shadow}:{MODULE_SHELL['PATH']}"}


def _ensure_openmpi(prefix_root: Path, env_extra: dict) -> subprocess.CompletedProcess:
    script = ("set -uo pipefail\n"
              "log() { printf 'LOG %s\\n' \"$*\"; }\nwarn() { printf 'WARN %s\\n' \"$*\"; }\n"
              + "".join(_function(INSTALLER, n) for n in
                        ("openmpi_works", "own_openmpi_works", "mpirun_version", "ensure_openmpi"))
              + 'build_openmpi() { echo "BUILD $1"; OMPI_FOUND="$PREFIX/openmpi-$1"; }\n'
              + f'PREFIX="{prefix_root}"\nWANT_OPENMPI=1\nORCA_FOUND=""\nDEFAULT_OPENMPI=4.1.8\n'
              + 'OPENMPI_PREFIX="${OPENMPI_PREFIX:-}"\nensure_openmpi\necho "FOUND=$OMPI_FOUND"\n')
    return subprocess.run(["bash", "-c", script], capture_output=True, text=True, timeout=30,
                          env={**_shell_without_a_matching_system_mpi(prefix_root), **env_extra})


def test_the_installers_own_icx_openmpi_is_set_aside_and_built_again(tmp_path):
    prefix = _icx_like_openmpi(tmp_path)
    out = _ensure_openmpi(tmp_path, {}).stdout
    assert "BUILD 4.1.8" in out
    assert "loads only with this shell's modules" in out
    assert (tmp_path / "openmpi-4.1.8.unusable" / "bin" / "ompi_info").exists()
    assert not prefix.exists()


def test_an_openmpi_named_by_the_site_keeps_leaning_on_its_module(tmp_path):
    # Another cluster's OpenMPI module may need that module's libraries: it is used as before.
    site = _icx_like_openmpi(tmp_path / "site")
    out = _ensure_openmpi(tmp_path / "prefix", {"OPENMPI_PREFIX": str(site)}).stdout
    assert f"FOUND={site}" in out
    assert "BUILD" not in out
    assert site.exists()


# --- the Settings buttons and the install a calculation starts (delfin/installer.py) ---

def _compilers(tmp_path: Path, banner: str, *names: str) -> Path:
    bin_dir = tmp_path / banner.split()[0].lower()
    bin_dir.mkdir(parents=True, exist_ok=True)
    for name in names:
        tool = bin_dir / name
        tool.write_text(f"#!/bin/sh\necho '{banner}'\n", encoding="utf-8")
        tool.chmod(0o755)
    return bin_dir


def test_installer_routes_set_an_intel_module_aside_too(tmp_path):
    from delfin.installer import gnu_build_env

    gnu = _compilers(tmp_path, "gcc (GCC) 11.5.0", "gcc", "g++", "gfortran")
    intel = _compilers(tmp_path, "Intel(R) oneAPI DPC++/C++ Compiler 2025.1.0", "icx", "icpx", "ifx")
    ompi = tmp_path / "openmpi-4.1.8"
    (ompi / "bin").mkdir(parents=True)
    (ompi / "bin" / "mpicc").write_text("#!/bin/sh\n", encoding="utf-8")
    (ompi / "bin" / "mpicc").chmod(0o755)
    shell = {"PATH": f"{gnu}{os.pathsep}/usr/bin", "CC": str(intel / "icx"), "FC": str(intel / "ifx"),
             "CFLAGS": "-O2 -xCORE-AVX2", "MPICC": "/opt/module/openmpi-5.0/bin/mpicc",
             "LD_LIBRARY_PATH": "/opt/module/openmpi-5.0/lib", "OPENMPI_PREFIX": str(ompi)}
    env, note = gnu_build_env(shell)
    assert env["CC"] == "gcc" and env["FC"] == "gfortran" and "CFLAGS" not in env
    assert env["MPICC"] == str(ompi / "bin" / "mpicc")
    assert env["LD_LIBRARY_PATH"].split(os.pathsep)[0] == str(ompi / "lib")
    assert "set aside from this shell" in note and "CFLAGS" in note
    assert shell["CC"] == str(intel / "icx")  # the caller's mapping is not changed


def test_installer_routes_leave_a_gnu_or_clean_shell_exactly_as_it_is(tmp_path):
    from delfin.installer import gnu_build_env

    gnu = _compilers(tmp_path, "gcc (GCC) 13.2.0", "gcc", "g++", "gfortran")
    for shell in ({"PATH": f"{gnu}{os.pathsep}/usr/bin"},
                  {"PATH": f"{gnu}{os.pathsep}/usr/bin", "CC": str(gnu / "gcc"),
                   "CFLAGS": "-O3 -march=native", "MPICC": "/opt/site/mpicc"}):
        env, note = gnu_build_env(shell)
        assert env is shell and note == ""


def test_installer_routes_honour_keep_compiler_env(tmp_path):
    from delfin.installer import gnu_build_env

    intel = _compilers(tmp_path, "Intel(R) oneAPI DPC++/C++ Compiler 2025.1.0", "icx")
    shell = {"PATH": "/usr/bin", "CC": str(intel / "icx"), "DELFIN_KEEP_COMPILER_ENV": "1"}
    assert gnu_build_env(shell) == (shell, "")


def test_every_family_install_goes_through_the_toolchain_rule():
    source = (REPO / "delfin" / "installer.py").read_text(encoding="utf-8")
    family = source.split("def _install_family(", 1)[1].split("\ndef ", 1)[0]
    assert "gnu_build_env(run_env)" in family
    assert family.index("gnu_build_env(run_env)") < family.index("return _run(")


def test_a_debian_style_gcc_is_gnu_in_both_routes(tmp_path):
    # Debian and Ubuntu print "gcc (Ubuntu 13.3.0-...) 13.3.0": no "GCC" or "GNU" in it.
    from delfin.installer import gnu_build_env

    gnu = tmp_path / "gcc-13" / "bin"
    gnu.mkdir(parents=True)
    for name, line in (("gcc", "gcc (Ubuntu 13.3.0-6ubuntu2) 13.3.0"), ("g++", "g++ (Debian 12.2.0-14) 12.2.0"),
                       ("gfortran", "GNU Fortran (Ubuntu 13.3.0-6ubuntu2) 13.3.0")):
        (gnu / name).write_text(f"#!/bin/sh\necho '{line}'\n", encoding="utf-8")
        (gnu / name).chmod(0o755)
    shell = {"PATH": f"{gnu}:/usr/bin:/bin", "CC": str(gnu / "gcc"), "CXX": str(gnu / "g++"),
             "FC": str(gnu / "gfortran"), "CFLAGS": "-O3 -march=native", "FFLAGS": "-O3"}
    values, out = _after_toolchain(shell)
    assert values["CC"] == shell["CC"] and values["CFLAGS"] == "-O3 -march=native"
    assert "set aside" not in out
    env, note = gnu_build_env(shell)
    assert env is shell and note == ""


def test_every_installer_function_is_defined_once():
    # The tests above read the first definition of a function; bash runs the
    # last. A block left twice by a merge made bash run a stale copy while
    # every test still read the corrected one.
    import re
    for script in sorted((REPO / "delfin" / "installers").glob("*.sh")):
        names = re.findall(r"^([A-Za-z_][A-Za-z0-9_]*)\(\) \{", script.read_text(encoding="utf-8"), re.M)
        twice = sorted({n for n in names if names.count(n) > 1})
        assert not twice, f"{script.name} defines {twice} more than once"
