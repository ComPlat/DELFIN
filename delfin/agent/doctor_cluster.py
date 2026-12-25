"""Doctor rows for a cluster install (SLURM login node).

The cluster check used to be the Settings tab's "Verify install" button. It
built a table nobody saw and printed a log; a person who never pressed it
never learned that OpenMPI or ORCA was missing. As doctor rows it is part of
the one health report, in the Settings tab's "Run diagnosis" and in
``delfin-agent doctor``.

The probe is ``runtime_setup.collect_bwunicluster_verification`` (read-only,
file checks only). On a host without SLURM there is nothing to check, which
is a pass, not a missing row.
"""

from __future__ import annotations

import shutil
from pathlib import Path

#: What ``collect_bwunicluster_verification`` names "ok" or "module"
#: (loadable as an environment module) counts as present.
_PRESENT = ("ok", "module")

_FIX = ("Settings > Runtime Backend > Full install, or run "
        "install_delfin_bwu.sh on the cluster")


def _user_settings() -> dict:
    try:
        from delfin.user_settings import load_settings
        return load_settings()
    except Exception:                                   # noqa: BLE001
        return {}


def _repo_dir():
    """The checkout this DELFIN runs from, if it is one."""
    root = Path(__file__).resolve().parents[2]
    return root if (root / "pyproject.toml").is_file() else None


def check_cluster_install(ctx: dict) -> list[dict]:
    """One row per item of the cluster install, or one pass off-cluster."""
    settings = _user_settings()
    runtime = settings.get("runtime") or {}
    if not (shutil.which("sbatch") or runtime.get("backend") == "slurm"):
        return [{"check": "cluster install", "status": "PASS",
                 "detail": "no SLURM on this host: nothing to check"}]
    from delfin.runtime_setup import collect_bwunicluster_verification

    paths = settings.get("paths") or {}
    items = collect_bwunicluster_verification(
        repo_dir=_repo_dir(),
        orca_base=(runtime.get("slurm") or {}).get("orca_base")
        or runtime.get("orca_base", ""),
        calc_dir=paths.get("calculations_dir") or None,
        archive_dir=paths.get("archive_dir") or None,
    )
    rows = []
    for item in items:
        status = str(item.get("status", "missing"))
        present = status in _PRESENT
        detail = str(item.get("detail", ""))
        if status == "module":
            detail += " (environment module)"
        rows.append({"check": f"cluster: {item.get('name', '?')}",
                     "status": "PASS" if present else "WARN",
                     "detail": detail, "fix": "" if present else _FIX})
    return rows
