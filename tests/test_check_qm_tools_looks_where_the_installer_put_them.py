"""check_qm_tools.sh checks the tools where install.sh put them.

install.sh installs into ~/.delfin/qm_tools and ~/.delfin_env.sh names that
root (DELFIN_QM_ROOT / DELFIN_QM_TOOLS_ROOT). The checker looked only beside
itself in the checkout, so after an install every program read MISSING -- the
check the README names right after the install (seen on HAICORE, 2026-12-08).
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
CHECK = REPO / "delfin" / "qm_tools" / "check_qm_tools.sh"


def _installed_root(tmp_path: Path) -> Path:
    root = tmp_path / "qm_tools"
    (root / "bin").mkdir(parents=True)
    xtb = root / "bin" / "xtb"
    xtb.write_text("#!/bin/sh\necho 'xtb version 6.8.0'\n", encoding="utf-8")
    xtb.chmod(0o755)
    return root


def _xtb_line(env: dict) -> str:
    out = subprocess.run(["bash", str(CHECK)], capture_output=True, text=True, timeout=60,
                         env={"PATH": "/usr/bin:/bin", "HOME": env.get("HOME", "/tmp"), **env}).stdout
    return next(line for line in out.splitlines() if line.startswith("xtb "))


def test_the_root_from_the_delfin_env_is_checked(tmp_path):
    root = _installed_root(tmp_path)
    assert _xtb_line({"DELFIN_QM_ROOT": str(root)}).split()[1] == "OK"


def test_the_installers_root_variable_is_checked_too(tmp_path):
    root = _installed_root(tmp_path)
    assert _xtb_line({"DELFIN_QM_TOOLS_ROOT": str(root)}).split()[1] == "OK"


def test_without_a_named_root_the_checker_looks_beside_itself_as_before(tmp_path):
    line = _xtb_line({})
    expected = "OK" if os.access(CHECK.parent / "bin" / "xtb", os.X_OK) else "MISSING"
    assert line.split()[1] == expected


def test_the_activation_hint_still_names_the_env_sh_beside_the_checker(tmp_path):
    root = _installed_root(tmp_path)
    out = subprocess.run(["bash", str(CHECK)], capture_output=True, text=True, timeout=60,
                         env={"PATH": "/usr/bin:/bin", "HOME": str(tmp_path),
                              "DELFIN_QM_ROOT": str(root)}).stdout
    assert f"source {CHECK.parent}/env.sh" in out
