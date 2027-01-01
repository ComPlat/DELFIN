"""The results are in the job folder before Slurm is told the job ended.

``Cluster.ended()`` used to write Slurm's COMPLETED (and clear squeue) first
and the job's result files after.  A watcher tick landing in that gap saw an
ended job with an empty (or missing) folder, took the fetch as failed and
backed off 60 s (``watch._retry_after(1)``) -- which is exactly the caller's
deadline, so the result came back "never" (run 50300815975, shard 2).

Checked at the instant ``sacct`` is written: by then every KEEP file must be
readable in the remote folder.
"""

from __future__ import annotations

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tests"))

from test_the_agent_service_brings_a_cluster_jobs_results_back import (  # noqa: E402
    DONE,
    REMOTE,
    Cluster,
)
from tui_service import ServiceProcess  # noqa: E402


def test_slurm_is_told_only_once_the_results_are_in_the_folder(tmp_path, monkeypatch):
    svc = ServiceProcess(tmp_path, start=False)
    cluster = Cluster(svc)
    cluster.running()
    seen = []
    real_write = Path.write_text

    def write(self, data, *args, **kwargs):
        if self == cluster.state / "sacct" and data:
            seen.append(all((svc.home / REMOTE / name).is_file() for name in DONE))
        return real_write(self, data, *args, **kwargs)

    monkeypatch.setattr(Path, "write_text", write)
    cluster.ended()
    assert seen == [True], (
        "Slurm said COMPLETED while the job's results were not in its folder "
        "yet: a watcher tick in that gap backs off 60 s")
