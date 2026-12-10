"""HAICORE@KIT is recognised and its jobs name partitions it has.

HAICORE has one partition for everybody, ``normal``, no default partition and
none named cpu or highmem. Without a profile every dashboard job went out with
the template's ``--partition=cpu`` (bwUniCluster's) and was refused. The other
sites' profiles are pinned here too: HAICORE is added beside them, nothing of
theirs moves.
"""

from __future__ import annotations

import pytest

from delfin import slurm_submit
from delfin.dashboard.backend_slurm import SlurmJobBackend


def _detect(monkeypatch, *, fqdn: str, hostname: str, cluster: str | None = None) -> str:
    monkeypatch.setattr(slurm_submit.socket, "getfqdn", lambda: fqdn)
    monkeypatch.setenv("HOSTNAME", hostname)
    if cluster is None:
        monkeypatch.delenv("SLURM_CLUSTER_NAME", raising=False)
    else:
        monkeypatch.setenv("SLURM_CLUSTER_NAME", cluster)
    return slurm_submit.detect_site_profile()


@pytest.mark.parametrize("hostname", ["haicn1992.localdomain", "haicn1991", "haicn1705.localdomain"])
def test_a_haicore_login_or_compute_node_is_haicore(monkeypatch, hostname):
    assert _detect(monkeypatch, fqdn=hostname, hostname=hostname) == "haicore"


def test_inside_a_haicore_job_the_cluster_name_says_so(monkeypatch):
    assert _detect(monkeypatch, fqdn="node.example.org", hostname="node", cluster="haic") == "haicore"


def test_a_haicore_node_under_an_scc_domain_is_not_taken_for_bwunicluster(monkeypatch):
    assert _detect(monkeypatch, fqdn="haicn1992.scc.kit.edu", hostname="haicn1992") == "haicore"


@pytest.mark.parametrize("fqdn, hostname, expected", [
    ("login1.scc.kit.edu", "login1", "bwunicluster3"),
    ("x.example.org", "uc3-login01", "bwunicluster3"),
    ("host.example.org", "workstation", ""),
    ("node.example.org", "node", ""),
])
def test_other_hosts_are_placed_as_before(monkeypatch, fqdn, hostname, expected):
    assert _detect(monkeypatch, fqdn=fqdn, hostname=hostname, cluster="othercluster") == expected


def test_bwunicluster_keeps_its_partitions_and_job_env():
    assert slurm_submit.PROFILE_PARTITIONS["bwunicluster3"] == ("cpu", "cpu_il")
    assert slurm_submit.PROFILE_GPU_PARTITIONS["bwunicluster3"] == (
        "gpu_h100", "gpu_a100_il", "gpu_h100_il", "gpu_h100_short", "gpu_a100_short")
    assert SlurmJobBackend._PROFILE_ENV["bwunicluster3"] == {
        "DELFIN_MODULES": "devel/python/3.11.7-gnu-14.2",
        "DELFIN_STAGE_ORCA": "1",
        "DELFIN_STAGE_VENV": "1",
        "DELFIN_NODE_CORES": "96",
        "DELFIN_NODE_MEM_MB": str(384 * 1024),
        "DELFIN_HIGHMEM_MB": str(2304 * 1024),
    }


def test_haicore_jobs_go_to_normal():
    assert slurm_submit.PROFILE_PARTITIONS["haicore"] == ("normal",)
    assert slurm_submit.PROFILE_GPU_PARTITIONS["haicore"] == ("normal",)


def test_haicore_jobs_are_sized_for_its_nodes_and_never_sent_to_highmem():
    env = SlurmJobBackend._PROFILE_ENV["haicore"]
    assert env["DELFIN_PARTITION"] == "normal"
    assert env["DELFIN_HIGHMEM_PARTITION"] == "normal"
    assert env["DELFIN_NODE_CORES"] == "76"
    assert env["DELFIN_NODE_MEM_MB"] == env["DELFIN_HIGHMEM_MB"] == "501600"
    assert "DELFIN_MODULES" not in env


def test_the_dashboard_on_haicore_submits_to_normal(monkeypatch, tmp_path):
    monkeypatch.delenv("DELFIN_SLURM_PARTITIONS", raising=False)
    backend = SlurmJobBackend(tmp_path, tool_binaries={"xtb": "/bin/true"}, slurm_profile="haicore")
    assert backend.partitions == ("normal",)
    assert backend._partitions_for(tmp_path, tmp_path / "submit.sh", "01:00:00", 4, 4000, {}) == "normal"


def test_a_partition_from_the_settings_still_wins_on_haicore(monkeypatch, tmp_path):
    monkeypatch.delenv("DELFIN_SLURM_PARTITIONS", raising=False)
    backend = SlurmJobBackend(tmp_path, tool_binaries={"xtb": "/bin/true"}, slurm_profile="haicore",
                              partitions="advanced")
    assert backend.partitions == ("advanced",)
