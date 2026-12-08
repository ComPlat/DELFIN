"""dftb+ is installed as a build the system's glibc can load.

conda-forge's dftbplus 26.1 needs libmvec from glibc 2.35 but declares no
__glibc constraint, so on RHEL 9 (glibc 2.34; HAICORE, 2026-12-08) micromamba
installed it and it stopped at load: "/lib64/libmvec.so.1: version
`GLIBC_2.35' not found". The installer still reported dftb+ as installed.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
QM = REPO / "delfin" / "qm_tools" / "install_qm_tools.sh"


def _function(path: Path, name: str) -> str:
    text = path.read_text(encoding="utf-8")
    return name + "() {" + text.split("\n" + name + "() {", 1)[1].split("\n}\n", 1)[0] + "\n}\n"


def _with_glibc(tmp_path: Path, version: str, call: str) -> str:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    getconf = bin_dir / "getconf"
    getconf.write_text(f"#!/bin/sh\necho glibc {version}\n", encoding="utf-8")
    getconf.chmod(0o755)
    script = "".join(_function(QM, n) for n in ("host_glibc_below", "dftbplus_spec")) + call
    return subprocess.run(["bash", "-c", script], capture_output=True, text=True, timeout=30, check=True,
                          env={"PATH": f"{bin_dir}{os.pathsep}/usr/bin:/bin"}).stdout.strip()


@pytest.mark.parametrize("glibc, spec", [
    ("2.34", "dftbplus<26"),
    ("2.28", "dftbplus<26"),
    ("2.35", "dftbplus"),
    ("2.39", "dftbplus"),
])
def test_the_spec_follows_the_hosts_glibc(tmp_path, glibc, spec):
    assert _with_glibc(tmp_path, glibc, "dftbplus_spec\n") == spec


def test_a_newer_glibc_gets_the_newest_dftbplus_as_before(tmp_path):
    assert _with_glibc(tmp_path, "2.40", "dftbplus_spec\n") == "dftbplus"


def _fake_binary(tmp_path: Path, output: str) -> Path:
    said = tmp_path / "said.txt"
    said.write_text(output + "\n", encoding="utf-8")
    binary = tmp_path / "dftb+"
    binary.write_text(f"#!/bin/sh\ncat '{said}' >&2\nexit 1\n", encoding="utf-8")
    binary.chmod(0o755)
    return binary


def _fails_to_load(binary: Path) -> bool:
    # The installer runs under set -euo pipefail; so does the check here.
    script = ("set -euo pipefail\n" + _function(QM, "binary_fails_to_load")
              + f'if binary_fails_to_load "{binary}"; then exit 0; else exit 3; fi\n')
    return subprocess.run(["bash", "-c", script], timeout=30).returncode == 0


def test_a_binary_the_loader_refuses_is_recognised(tmp_path):
    binary = _fake_binary(tmp_path, "/lib64/libmvec.so.1: version `GLIBC_2.35' not found "
                                    "(required by .../libdftbplus.so)")
    assert _fails_to_load(binary)


def test_a_binary_that_loads_but_exits_non_zero_is_kept(tmp_path):
    # dftb+ --version exits 1 on a good build too (it looks for dftb_in.hsd).
    binary = _fake_binary(tmp_path, "ERROR! -> No input file found")
    assert not _fails_to_load(binary)


def test_an_unloadable_environment_is_replaced_and_every_route_uses_the_spec():
    body = _function(QM, "install_dftbplus")
    assert 'binary_fails_to_load "${env_dir}/bin/dftb+"' in body
    assert 'rm -rf "${env_dir}"' in body
    assert 'install_managed_or_adopt dftb+ "$(dftbplus_spec)" dftbplus' in body
    assert 'install_conda_tool dftb+ "$(dftbplus_spec)" dftbplus "dftb+"' in QM.read_text(encoding="utf-8")
