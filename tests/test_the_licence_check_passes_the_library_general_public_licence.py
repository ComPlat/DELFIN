"""The historical LGPL name passes without review, per the script's policy.

``GNU Library General Public License v2`` is LGPL-2.0 under its pre-2.1
name.  ``_NEEDS_REVIEW``'s lookbehind excluded only ``Lesser `` (and
``_PERMISSIVE`` named only ``LGPL`` and ``Lesser General Public License``),
so the Library spelling was classified ``review`` and CI failed a package
whose licence the policy says passes (``scripts/check_dependency_licences.py``
docstring: "a licence string that is permissive ... or LGPL passes").

Input: a pip-licenses JSON report under ``tmp_path``, driven through
``scripts/check_dependency_licences.py``'s real CLI entry point as a
subprocess — the same ``python scripts/check_dependency_licences.py`` route
CI runs (``.github/workflows/packaging.yml`` "Check the licences").  Output:
the process exit code.  Controls: a GPL, an AGPL and ``UNKNOWN`` still fail.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "check_dependency_licences.py"

EMPTY_ALLOWLIST = ""


def _report(tmp_path: Path, licence: str) -> Path:
    path = tmp_path / "deps.json"
    path.write_text(json.dumps([{"Name": "pkg", "Version": "1",
                                 "License": licence}]), encoding="utf-8")
    return path


def _allowlist(tmp_path: Path) -> Path:
    path = tmp_path / "allow.toml"
    path.write_text(EMPTY_ALLOWLIST, encoding="utf-8")
    return path


def _run(tmp_path: Path, licence: str) -> int:
    """Drive the script's own ``__main__`` (``sys.exit(main())``), not a
    copy or an aliased import: the subprocess is the caller CI uses."""
    return subprocess.run(
        [sys.executable, str(SCRIPT),
         str(_report(tmp_path, licence)),
         "--allowlist", str(_allowlist(tmp_path))],
        capture_output=True, text=True, check=False,
    ).returncode


def test_the_historical_library_general_public_licence_passes(tmp_path):
    assert _run(tmp_path, "GNU Library General Public License v2 (LGPLv2)") == 0


def test_the_library_or_lesser_spelling_still_passes(tmp_path):
    assert _run(tmp_path, "GNU Library or Lesser General Public License (LGPL)") == 0


def test_a_gpl_agpl_or_unknown_still_needs_review(tmp_path):
    for licence in ("GNU General Public License v3 (GPLv3)", "AGPL-3.0-only",
                    "UNKNOWN",
                    "GNU Library General Public License v2 (LGPLv2) or "
                    "GNU General Public License v2 (GPLv2)"):
        assert _run(tmp_path, licence) == 1, licence
