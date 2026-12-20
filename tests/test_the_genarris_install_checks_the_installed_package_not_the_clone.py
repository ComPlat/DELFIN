"""The Genarris installer's Python checks look at the installed package.

It works inside its Genarris clone, and ``python -c`` puts the current
directory first on sys.path, so ``import gnrs`` found the clone's ``gnrs/``:
the SWIG wrapper ``pygenarris_mpi.py`` was "added" to the clone (where it
already was) instead of site-packages, and the load check imported the clone,
which has no compiled extension -- "C extension verification failed" on a
build that was fine (seen on HAICORE, 2026-12-08).
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
CSP = REPO / "delfin" / "csp_tools" / "install_csp_tools.sh"


def _function(path: Path, name: str) -> str:
    text = path.read_text(encoding="utf-8")
    return name + "() {" + text.split("\n" + name + "() {", 1)[1].split("\n}\n", 1)[0] + "\n}\n"


def _package(root: Path, marker: str) -> Path:
    pkg = root / "gnrs" / "cgenarris" / "src"
    pkg.mkdir(parents=True)
    (root / "gnrs" / "__init__.py").write_text(f"WHERE = {marker!r}\n", encoding="utf-8")
    (root / "gnrs" / "cgenarris" / "__init__.py").write_text("", encoding="utf-8")
    (pkg / "__init__.py").write_text("", encoding="utf-8")
    return root / "gnrs"


def _run(script: str, cwd: Path, site: Path) -> str:
    return subprocess.run(["bash", "-c", script], cwd=cwd, capture_output=True, text=True,
                          timeout=60, env={"PATH": "/usr/bin:/bin", "PYTHONPATH": str(site)}).stdout


def test_inside_the_clone_the_installed_package_is_found(tmp_path):
    installed = _package(tmp_path / "site", "installed")
    clone = tmp_path / "clone"
    _package(clone, "clone")
    script = (_function(CSP, "py_probe")
              + f'py_probe "{sys.executable}" -c "import gnrs, os; print(os.path.dirname(gnrs.__file__))"\n')
    assert _run(script, clone, tmp_path / "site").strip() == str(installed)


def test_the_wrapper_is_copied_into_the_installed_package(tmp_path):
    installed = _package(tmp_path / "site", "installed")
    clone = tmp_path / "clone"
    src = _package(clone, "clone") / "cgenarris" / "src"
    (src / "pygenarris_mpi_wrap.c").write_text("/* swig */\n", encoding="utf-8")
    (src / "pygenarris_mpi.py").write_text("from . import _pygenarris_mpi\n", encoding="utf-8")
    script = ("log() { printf '%s\\n' \"$*\"; }\n"
              + _function(CSP, "py_probe") + _function(CSP, "copy_swig_wrappers")
              + f'installed_pkg="$(py_probe "{sys.executable}" -c '
              + '"import gnrs, os; print(os.path.dirname(gnrs.__file__))")"\n'
              + f'copy_swig_wrappers "{clone}" "$installed_pkg"\n')
    out = _run(script, clone, tmp_path / "site")
    assert (installed / "cgenarris" / "src" / "pygenarris_mpi.py").is_file()
    assert "added the SWIG wrapper" in out


def test_a_module_only_in_the_clone_is_not_taken_for_installed(tmp_path):
    (tmp_path / "site").mkdir()
    clone = tmp_path / "clone"
    _package(clone, "clone")
    script = (_function(CSP, "py_probe") + _function(CSP, "python_has_module")
              + f'python_has_module "{sys.executable}" gnrs && echo yes || echo no\n')
    assert _run(script, clone, tmp_path / "site").strip() == "no"


def test_a_relative_python_path_still_runs(tmp_path):
    bin_dir = tmp_path / "venv" / "bin"
    bin_dir.mkdir(parents=True)
    (bin_dir / "python").symlink_to(sys.executable)
    script = _function(CSP, "py_probe") + 'py_probe venv/bin/python -c "print(42)"\n'
    assert _run(script, tmp_path, tmp_path).strip() == "42"


def test_every_python_check_goes_through_py_probe():
    text = CSP.read_text(encoding="utf-8")
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith("#") or " -m pip " in stripped:
            continue
        if '" -c "' in stripped and ('"${python_bin}" -c' in stripped or '"$1" -c' in stripped):
            assert "py_probe" in stripped, stripped
