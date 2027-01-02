"""DELFIN workflows and ORCA runs as Slurm jobs on a cluster: checked, then submitted.

Input: job folders in a workspace under ``tmp_path``; a cluster reached through
a fake ``ssh`` that runs every remote command line in a local home, where a
fake ``sbatch`` records its working directory, its options and the DELFIN
variables of its environment, and prints a job id; DELFIN's install of a
commit marked complete there; the budget and the job list replaced.
Output: ``delfin.remote.jobs.plan``'s batches, what ``submit`` did on the
"cluster" and recorded, and what ``cancel`` refuses.

Semantics pinned here: a folder outside the workspace, a link, a secret, a
missing input, a partition the cluster does not allow, a batch over the
budget or the managed ceiling, a commit that is neither installed nor
published -- each refuses the batch before anyone is asked. Resources
follow the dashboard: PAL and maxcore from CONTROL.txt or the input, the
time limit from job_timeout_hours or the default. sbatch runs in the job's
folder with --export=ALL, DELFIN's variables in its environment, the
commit's own job script and --comment naming the commit; each job is
recorded for the watcher. A cancel touches only the user's active jobs.
"""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import pytest

from cluster_tunnel.api import Decision
from delfin.remote import connection, install, jobs
from delfin.remote.errors import RemoteError

SHA = "c0ffee" * 6 + "abcd"

_FAKE_SSH = """\
#!{python}
import os, subprocess, sys
WITH_VALUE = set("bcDEeFIiJLlmOoPpQRSWw")
args, i = sys.argv[1:], 0
while i < len(args) and args[i].startswith("-"):
    if args[i] == "-O" and args[i + 1] == "check":
        sys.exit(0)
    i += 2 if len(args[i]) == 2 and args[i][1] in WITH_VALUE else 1
sys.exit(subprocess.run(["sh", "-c", " ".join(args[i + 1:])], cwd=os.environ["HOME"]).returncode)
"""

_FAKE_SBATCH = """\
#!{python}
import json, os, sys
keep = ("DELFIN_MODE", "DELFIN_JOB_NAME", "DELFIN_INP_FILE", "DELFIN_REPO", "DELFIN_VENV",
        "DELFIN_OMPI_HOME", "DELFIN_ORCA_BASE", "DELFIN_STAGE_VENV", "DELFIN_TMP_FALLBACK",
        "TMPDIR", "DELFIN_APPROVED_SHA256")
state = os.environ["FAKE_STATE"]
with open(os.path.join(state, "sbatch.jsonl"), "a") as log:
    log.write(json.dumps({{"cwd": os.getcwd(), "args": sys.argv[1:],
                          "env": {{k: os.environ.get(k) for k in keep}}}}) + "\\n")
calls = sum(1 for _ in open(os.path.join(state, "sbatch.jsonl")))
after = os.path.join(state, "refuse_after")
if os.path.exists(after) and calls > int(open(after).read()):
    print("sbatch: error: QOSMaxSubmitJobPerUserLimit", file=sys.stderr)
    sys.exit(1)
if os.path.exists(os.path.join(os.environ["FAKE_STATE"], "refuse")):
    print("sbatch: error: Invalid partition name specified", file=sys.stderr)
    sys.exit(1)
if not os.path.exists(os.path.join(os.environ["FAKE_STATE"], "silent")):
    print("4242")
"""

_FAKE_SCANCEL = """\
#!/bin/sh
echo "$@" >> "$FAKE_STATE/scancel.log"
"""


@dataclass
class Job:
    jobid: str
    source: str = "active"


class Cluster:
    def __init__(self, tmp: Path):
        self.home = tmp / "home"
        self.state = tmp / "state"
        self.workspace = tmp / "ws"

    def connect(self, monkeypatch, *, used=2.5, limit=100.0, unit="jobh", jobs_=()):
        conn = connection.connect("kcist", settings={"remote": {"clusters": {"kcist": {
            "default_partition": "small", "allowed_partitions": ["small", "batch"]}}}})
        monkeypatch.setattr(conn, "budget", lambda: Decision(
            allowed=True, reason="", used=used, limit=limit, unit=unit))
        monkeypatch.setattr(conn, "jobs", lambda: list(jobs_))
        return conn

    def folder(self, name: str, files: dict[str, str]) -> Path:
        path = self.workspace / name
        path.mkdir(parents=True)
        for rel, text in files.items():
            (path / rel).parent.mkdir(parents=True, exist_ok=True)
            (path / rel).write_text(text, encoding="utf-8")
        return path

    def sbatch_calls(self) -> list[dict]:
        log = self.state / "sbatch.jsonl"
        return [json.loads(x) for x in log.read_text().splitlines()] if log.exists() else []


@pytest.fixture
def cluster(tmp_path, monkeypatch):
    c = Cluster(tmp_path)
    for d in (c.home, c.state, c.workspace):
        d.mkdir()
    ctun_dir = c.home / ".config" / "cluster-tunnel"
    ctun_dir.mkdir(parents=True)
    (ctun_dir / "config.yaml").write_text(
        "clusters:\n  kcist:\n    host: login.example\n    user: me\n"
        "    strict_host_key_checking: 'yes'\n"
        f"    known_hosts_file: {ctun_dir / 'known_hosts'}\n", encoding="utf-8")
    installed = c.home / "delfin" / "installs" / SHA
    installed.mkdir(parents=True)
    (installed / ".delfin-commit").write_text("{}", encoding="utf-8")
    (installed / ".delfin-install-complete").write_text("now", encoding="utf-8")
    (c.home / ".delfin_env.sh").write_text(
        "export ORCA_BASE=/opt/orca\nexport OPENMPI_PREFIX=/opt/ompi\n", encoding="utf-8")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    for name, text in (("ssh", _FAKE_SSH.format(python=sys.executable)),
                       ("sbatch", _FAKE_SBATCH.format(python=sys.executable)),
                       ("scancel", _FAKE_SCANCEL)):
        (bin_dir / name).write_text(text, encoding="utf-8")
        (bin_dir / name).chmod(0o755)
    for key, value in (("HOME", c.home), ("XDG_CONFIG_HOME", c.home / ".config"),
                       ("XDG_CACHE_HOME", c.home / ".cache"), ("FAKE_STATE", c.state),
                       ("PATH", f"{bin_dir}:/usr/bin:/bin")):
        monkeypatch.setenv(key, str(value))
    for key in ("CTUN_CONFIG", "DELFIN_AGENT_SESSION", "TMPDIR"):
        monkeypatch.delenv(key, raising=False)
    return c


COMMIT = install.Commit(sha=SHA, checkout=Path("."), dirty=False)
WORKFLOW = {"input.txt": "[Fe(H2O)6]2+\n",
            "CONTROL.txt": "PAL=8\nmaxcore=3000\njob_timeout_hours=6\n"}


def _plan(cluster, conn, requests, **kw):
    kw.setdefault("commit", COMMIT)
    return jobs.plan(conn, cluster.workspace, requests, **kw)


def test_a_workflow_takes_its_resources_from_control(cluster, monkeypatch):
    cluster.folder("fe", WORKFLOW)
    batch = _plan(cluster, cluster.connect(monkeypatch), [{"folder": "fe"}])
    assert batch.ok, batch.problems
    (job,) = batch.jobs
    # 8 x maxcore 3000, and a third above it: a small job (slurm_submit.job_memory_mb).
    assert (job.kind, job.cores, job.mem_mb, job.time, job.hours) == ("delfin", 8, 32000,
                                                                     "06:00:00", 6.0)
    assert (batch.partition, batch.install, batch.core_hours, batch.requested) == (
        "small", "complete", 48.0, 6.0)
    text = batch.preview()
    assert "submit 1 job to kcist (me@login.example)" in text
    assert "fe: DELFIN workflow in fe/ -- 8 cores, 31.2 GB, 06:00:00" in text
    assert "budget: 2.5 of 100 jobh used, 97.5 left" in text


def test_an_orca_run_takes_its_resources_from_the_input(cluster, monkeypatch):
    cluster.folder("h2o", {"h2o.inp": "! HF def2-SVP PAL4\n%maxcore 1000\n* xyz 0 1\nO 0 0 0\n*\n"})
    batch = _plan(cluster, cluster.connect(monkeypatch),
                  [{"folder": "h2o", "input": "h2o.inp", "time": "30min"}])
    assert batch.ok, batch.problems
    (job,) = batch.jobs
    # 4 x maxcore 1000 = 4000, and a third above it (slurm_submit.job_memory_mb).
    assert (job.kind, job.input, job.cores, job.mem_mb, job.time) == ("orca", "h2o.inp", 4,
                                                                      5334, "00:30:00")
    assert "h2o: ORCA h2o.inp in h2o/ -- 4 cores, 5334 MB, 00:30:00" in batch.preview()


@pytest.mark.parametrize("request_, files, needle", [
    ({"folder": "../outside"}, None, "not a folder inside the workspace"),
    ({"folder": "/etc"}, None, "not a folder inside the workspace"),
    ({"folder": "fe"}, {"input.txt": "x"}, "needs CONTROL.txt"),
    ({"folder": "fe", "kind": "xtb"}, WORKFLOW, "kind is delfin or orca"),
    ({"folder": "fe", "input": "../h2o.inp"}, WORKFLOW, "names its .inp"),
    ({"folder": "fe", "partition": "large"}, WORKFLOW, "not one of ['small', 'batch']"),
    ({"folder": "fe", "time": "UNLIMITED"}, WORKFLOW, "a time limit is needed"),
    ({"folder": "fe", "cores": 4}, WORKFLOW, "the run uses 8 processes, as CONTROL.txt says"),
    ({"folder": "fe", "mem_gb": 1}, WORKFLOW, "less than the run needs: 8 processes x maxcore "
                                             "3000 MB = 24000 MB"),
    ({"folder": "fe"}, {"input.txt": "x\n", "CONTROL.txt": "PAL=4096\n"}, "out of range"),
])
def test_what_is_wrong_with_a_job_refuses_the_batch(cluster, monkeypatch, request_, files,
                                                     needle):
    (cluster.workspace.parent / "outside").mkdir()
    if files:
        cluster.folder("fe", files)
    batch = _plan(cluster, cluster.connect(monkeypatch), [request_])
    assert not batch.ok and any(needle in p for p in batch.problems), batch.problems


def test_a_link_or_a_secret_in_the_folder_refuses_it(cluster, monkeypatch):
    folder = cluster.folder("fe", WORKFLOW)
    (folder / "key").symlink_to(Path.home() / ".ssh" / "id_rsa")
    batch = _plan(cluster, cluster.connect(monkeypatch), [{"folder": "fe"}])
    assert any("is a link" in p for p in batch.problems)
    (folder / "key").unlink()
    (folder / "id_rsa").write_text("-----BEGIN", encoding="utf-8")
    batch = _plan(cluster, cluster.connect(monkeypatch), [{"folder": "fe"}],
                  refuse=lambda p: "a secret" if p.name == "id_rsa" else None)
    assert batch.problems == ["job 1: id_rsa: a secret"]


def test_two_partitions_or_too_many_jobs_are_refused(cluster, monkeypatch):
    cluster.folder("a", WORKFLOW)
    cluster.folder("b", WORKFLOW)
    conn = cluster.connect(monkeypatch)
    batch = _plan(cluster, conn, [{"folder": "a"}, {"folder": "b", "partition": "batch"}])
    assert any("one partition per batch" in p for p in batch.problems)
    batch = _plan(cluster, conn, [{"folder": "a"}] * (jobs.MAX_JOBS + 1))
    assert any(f"at most {jobs.MAX_JOBS}" in p for p in batch.problems)


def test_a_batch_over_the_budget_is_refused_with_the_numbers(cluster, monkeypatch):
    for n in range(3):
        cluster.folder(f"j{n}", WORKFLOW)
    conn = cluster.connect(monkeypatch, used=90.0, limit=100.0)
    batch = _plan(cluster, conn, [{"folder": f"j{n}"} for n in range(3)])
    (problem,) = batch.problems
    assert "may use 18 jobh, but the session has 10 of 100 left" in problem


def test_a_core_hour_budget_counts_cores(cluster, monkeypatch):
    cluster.folder("fe", WORKFLOW)
    batch = _plan(cluster, cluster.connect(monkeypatch, used=0.0, limit=40.0, unit="core-h"),
                  [{"folder": "fe"}])
    assert batch.requested == 48.0 and not batch.ok


def test_the_managed_ceiling_on_core_hours_holds(cluster, monkeypatch):
    cluster.folder("fe", WORKFLOW)
    batch = _plan(cluster, cluster.connect(monkeypatch), [{"folder": "fe"}],
                  max_core_hours=10)
    assert any("exceed the managed limit of 10" in p for p in batch.problems)


def test_an_install_is_needed_only_for_a_published_commit(cluster, monkeypatch):
    cluster.folder("fe", WORKFLOW)
    conn = cluster.connect(monkeypatch)
    other = install.Commit(sha="b" * 40, checkout=Path("."), dirty=False)
    monkeypatch.setattr(install, "published_source", lambda commit, sources: "")
    batch = _plan(cluster, conn, [{"folder": "fe"}], commit=other)
    assert any("push it there first" in p for p in batch.problems)
    monkeypatch.setattr(install, "published_source", lambda commit, sources: "https://x")
    batch = _plan(cluster, conn, [{"folder": "fe"}], commit=other)
    assert batch.ok and batch.install == "needed"
    assert "first installs DELFIN bbbbbbbbbbbb on kcist" in batch.preview()
    batch = _plan(cluster, conn, [{"folder": "fe"}], commit=other, auto_install=False)
    assert any("turned automatic installs off" in p for p in batch.problems)


def test_an_approved_batch_runs_the_commits_job_script_in_the_jobs_folder(cluster, monkeypatch):
    cluster.folder("fe", WORKFLOW)
    conn = cluster.connect(monkeypatch)
    batch = _plan(cluster, conn, [{"folder": "fe", "name": "fe hexaaqua"}])
    (done,) = jobs.submit(conn, batch, session_id="s1", workspace=cluster.workspace)
    assert done["job_id"] == "4242" and done["name"] == "fe-hexaaqua"
    (call,) = cluster.sbatch_calls()
    remote = cluster.home / done["remote_dir"][2:]
    assert call["cwd"] == str(remote)
    assert (remote / "CONTROL.txt").read_text() == WORKFLOW["CONTROL.txt"]
    install_dir = cluster.home / "delfin" / "installs" / SHA
    assert call["args"][:2] == ["--parsable", "--export=ALL"]
    assert call["args"][-1] == str(install_dir / "delfin" / "submit_templates" / "submit_delfin.sh")
    for option in ("--job-name=fe-hexaaqua", "--partition=small", "--ntasks=1",
                   "--cpus-per-task=8", "--mem=32000M", "--time=06:00:00",
                   f"--comment=delfin-commit={SHA}"):
        assert option in call["args"], option
    assert call["env"] == {"DELFIN_MODE": "delfin", "DELFIN_JOB_NAME": "fe-hexaaqua",
                           "DELFIN_INP_FILE": "", "DELFIN_REPO": str(install_dir),
                           "DELFIN_VENV": str(install_dir / ".venv"),
                           "DELFIN_OMPI_HOME": "/opt/ompi", "DELFIN_ORCA_BASE": "/opt/orca",
                           "DELFIN_STAGE_VENV": "0", "DELFIN_TMP_FALLBACK": "/tmp",
                           "TMPDIR": None, "DELFIN_APPROVED_SHA256": hashlib.sha256(
                               (remote / jobs.APPROVED_MANIFEST).read_bytes()).hexdigest()}
    (record,) = jobs.records(cluster="kcist")
    assert {k: record[k] for k in ("job_id", "session_id", "commit", "kind")} == {
        "job_id": "4242", "session_id": "s1", "commit": SHA, "kind": "delfin"}


def test_the_login_nodes_tmpdir_does_not_go_into_the_job(cluster, monkeypatch):
    """--export=ALL exports sbatch's environment: a TMPDIR of the login node
    need not exist on a compute node, where the job script then fell back
    to the network /scratch. The node's own TMPDIR (or SLURM_TMPDIR) wins,
    then DELFIN_TMP_FALLBACK."""
    monkeypatch.setenv("TMPDIR", "/tmp/login03-me")
    cluster.folder("fe", WORKFLOW)
    conn = cluster.connect(monkeypatch)
    jobs.submit(conn, _plan(cluster, conn, [{"folder": "fe"}]))
    (call,) = cluster.sbatch_calls()
    assert call["env"]["TMPDIR"] is None and call["env"]["DELFIN_TMP_FALLBACK"] == "/tmp"


def test_a_control_without_pal_is_allocated_what_delfin_runs(cluster, monkeypatch):
    from delfin.config import _load_template_defaults
    defaults = _load_template_defaults()
    cluster.folder("fe", {"input.txt": "x\n", "CONTROL.txt": "job_timeout_hours=2\n"})
    (job,) = _plan(cluster, cluster.connect(monkeypatch), [{"folder": "fe"}]).jobs
    assert job.cores == int(defaults["PAL"])
    assert job.mem_mb == int(defaults["PAL"]) * int(defaults["maxcore"])


def test_more_memory_than_the_run_needs_may_be_asked_for(cluster, monkeypatch):
    cluster.folder("fe", WORKFLOW)
    batch = _plan(cluster, cluster.connect(monkeypatch), [{"folder": "fe", "mem_gb": 40}])
    (job,) = batch.jobs
    assert job.mem_mb == 40960 and "8 cores, 40.0 GB" in batch.preview()


def test_results_brought_back_into_a_folder_are_not_uploaded_again(cluster, monkeypatch):
    folder = cluster.folder("fe", {**WORKFLOW, "kcist-123/initial.out": "o" * 5000,
                                   "kcist-123/.delfin-results": "{}"})
    conn = cluster.connect(monkeypatch)
    batch = _plan(cluster, conn, [{"folder": "fe"}])
    (job,) = batch.jobs
    assert job.paths == ("CONTROL.txt", "input.txt") and job.files == 2
    (done,) = jobs.submit(conn, batch)
    remote = cluster.home / done["remote_dir"][2:]
    assert sorted(p.name for p in remote.iterdir()) == [jobs.APPROVED_MANIFEST, "CONTROL.txt",
                                                         "input.txt"]
    assert (folder / "kcist-123" / "initial.out").exists()


def test_a_folder_that_changed_after_the_dialog_is_not_submitted(cluster, monkeypatch):
    folder = cluster.folder("fe", WORKFLOW)
    conn = cluster.connect(monkeypatch)
    batch = _plan(cluster, conn, [{"folder": "fe"}])
    (folder / ".env").write_text("TOKEN=1\n", encoding="utf-8")   # while the dialog waited
    with pytest.raises(RemoteError, match=r"changed after the batch was approved \(new: \.env\)"):
        jobs.submit(conn, batch)
    assert cluster.sbatch_calls() == [] and jobs.records() == []


def test_a_budget_spent_meanwhile_stops_the_batch(cluster, monkeypatch):
    cluster.folder("fe", WORKFLOW)
    conn = cluster.connect(monkeypatch)
    batch = _plan(cluster, conn, [{"folder": "fe"}])
    monkeypatch.setattr(conn, "budget", lambda: Decision(            # another session's jobs
        allowed=True, reason="", used=97.0, limit=100.0, unit="jobh"))
    with pytest.raises(RemoteError, match="the budget changed since the dialog"):
        jobs.submit(conn, batch)
    assert cluster.sbatch_calls() == []


def test_a_batch_that_fails_partway_says_what_was_submitted(cluster, monkeypatch):
    cluster.folder("fe", WORKFLOW)
    cluster.folder("co", WORKFLOW)
    (cluster.state / "refuse_after").write_text("1")
    conn = cluster.connect(monkeypatch)
    batch = _plan(cluster, conn, [{"folder": "fe"}, {"folder": "co"}])
    with pytest.raises(jobs.PartialSubmit, match=r"job\(s\) 4242 were submitted") as raised:
        jobs.submit(conn, batch)
    assert [d["name"] for d in raised.value.done] == ["fe"]
    assert raised.value.code == "partly_submitted"
    assert [r["name"] for r in jobs.records()] == ["fe"]


def test_a_refusal_by_sbatch_is_said(cluster, monkeypatch):
    cluster.folder("fe", WORKFLOW)
    (cluster.state / "refuse").touch()
    conn = cluster.connect(monkeypatch)
    with pytest.raises(RemoteError, match="Invalid partition name"):
        jobs.submit(conn, _plan(cluster, conn, [{"folder": "fe"}]))
    assert jobs.records() == []
    (cluster.state / "refuse").unlink()
    (cluster.state / "silent").touch()
    with pytest.raises(RemoteError, match="sbatch did not take"):
        jobs.submit(conn, _plan(cluster, conn, [{"folder": "fe"}]))
    assert jobs.records() == []


def test_a_cancel_touches_only_the_users_active_jobs(cluster, monkeypatch):
    conn = cluster.connect(monkeypatch, jobs_=[Job("51901"), Job("51902"),
                                               Job("40000", source="finished")])
    assert jobs.cancel(conn, ["51901"]) == ["51901"]
    assert (cluster.state / "scancel.log").read_text().split() == ["51901"]
    for ids in (["40000"], ["99"], ["51902; rm -rf ~"], []):
        with pytest.raises(jobs.JobRefused):
            jobs.cancel(conn, ids)
    assert (cluster.state / "scancel.log").read_text().split() == ["51901"]


# --- the approval is bound to the files' contents ---------------------------------

ORCA = "! HF def2-SVP PAL4\n%maxcore 1000\n* xyz 0 1\nO 0 0 0\n*\n"


def _orca_batch(cluster, monkeypatch):
    folder = cluster.folder("h2o", {"h2o.inp": ORCA, "h2o.xyz": "1\n\nO 0 0 0\n"})
    conn = cluster.connect(monkeypatch)
    batch = _plan(cluster, conn, [{"folder": "h2o", "input": "h2o.inp", "time": "30min"}])
    assert batch.ok, batch.problems
    return folder, conn, batch


def _same_length_same_time(path: Path, old: str, new: str) -> None:
    """The replay: a rewrite of the same byte length, the time stamp set back."""
    st = path.stat()
    text = path.read_text(encoding="utf-8")
    assert len(old) == len(new) and old in text
    path.write_text(text.replace(old, new), encoding="utf-8")
    import os
    os.utime(path, ns=(st.st_atime_ns, st.st_mtime_ns))
    assert (path.stat().st_size, path.stat().st_mtime_ns) == (st.st_size, st.st_mtime_ns)


def test_a_same_length_rewrite_with_its_old_time_is_not_submitted(cluster, monkeypatch):
    folder, conn, batch = _orca_batch(cluster, monkeypatch)
    _same_length_same_time(folder / "h2o.inp", "%maxcore 1000", "%maxcore 9000")
    with pytest.raises(RemoteError, match=r"approved \(changed: h2o\.inp\)"):
        jobs.submit(conn, batch)
    assert cluster.sbatch_calls() == [] and jobs.records() == []


def test_an_edit_is_named_and_an_unchanged_folder_goes(cluster, monkeypatch):
    folder, conn, batch = _orca_batch(cluster, monkeypatch)
    (folder / "h2o.xyz").write_text("1\nmoved\nO 0 0 1\n", encoding="utf-8")
    with pytest.raises(RemoteError, match=r"changed: h2o\.xyz\)"):
        jobs.submit(conn, batch)
    batch = _plan(cluster, conn, [{"folder": "h2o", "input": "h2o.inp", "time": "30min"}])
    (done,) = jobs.submit(conn, batch)
    remote = cluster.home / done["remote_dir"][2:]
    manifest = (remote / jobs.APPROVED_MANIFEST).read_bytes()
    assert manifest == jobs.approved_manifest(batch.jobs[0])
    assert subprocess.run(["sha256sum", "--quiet", "--strict", "-c", jobs.APPROVED_MANIFEST],
                          cwd=remote).returncode == 0
    (call,) = cluster.sbatch_calls()
    assert call["env"]["DELFIN_APPROVED_SHA256"] == hashlib.sha256(manifest).hexdigest()


def test_a_file_swapped_between_the_check_and_the_upload_is_not_submitted(cluster,
                                                                         monkeypatch):
    folder, conn, batch = _orca_batch(cluster, monkeypatch)
    upload = conn.upload

    def swap_then_upload(src, dest, **kw):        # after the local check, before rsync
        if "--from0" in kw.get("extra", ()):
            _same_length_same_time(folder / "h2o.inp", "%maxcore 1000", "%maxcore 9000")
        return upload(src, dest, **kw)
    monkeypatch.setattr(conn, "upload", swap_then_upload)
    with pytest.raises(RemoteError, match="not the approved ones"):
        jobs.submit(conn, batch)
    assert cluster.sbatch_calls() == []


TEMPLATE = Path(jobs.__file__).resolve().parents[1] / "submit_templates" / "submit_delfin.sh"


def test_the_job_does_not_start_on_inputs_changed_in_the_queue(tmp_path):
    (tmp_path / "h2o.inp").write_text(ORCA, encoding="utf-8")
    digest = hashlib.sha256(ORCA.encode()).hexdigest()
    manifest = f"{digest}  h2o.inp\n".encode()
    (tmp_path / jobs.APPROVED_MANIFEST).write_bytes(manifest)
    (tmp_path / "h2o.inp").write_text(ORCA.replace("1000", "9000"), encoding="utf-8")
    env = {"PATH": "/usr/bin:/bin", "HOME": str(tmp_path), "SLURM_JOB_ID": "7",
           "SLURM_SUBMIT_DIR": str(tmp_path),
           "DELFIN_APPROVED_SHA256": hashlib.sha256(manifest).hexdigest()}
    ran = subprocess.run(["bash", str(TEMPLATE)], cwd=tmp_path, env=env, capture_output=True,
                         text=True, timeout=60)
    assert ran.returncode == 3 and "not the approved ones" in ran.stderr
    # A manifest rewritten to fit the new input does not match the digest sbatch kept.
    new = hashlib.sha256(ORCA.replace("1000", "9000").encode()).hexdigest()
    (tmp_path / jobs.APPROVED_MANIFEST).write_bytes(f"{new}  h2o.inp\n".encode())
    ran = subprocess.run(["bash", str(TEMPLATE)], cwd=tmp_path, env=env, capture_output=True,
                         text=True, timeout=60)
    assert ran.returncode == 3 and "not the approved ones" in ran.stderr


def test_a_kept_batch_carries_the_sums_and_an_old_one_is_asked_again(cluster, monkeypatch):
    folder, conn, batch = _orca_batch(cluster, monkeypatch)
    kept = jobs.batch_from_dict(json.loads(json.dumps(jobs.batch_to_dict(batch))))
    assert kept.jobs[0].fingerprint == batch.jobs[0].fingerprint
    assert all(len(d) == 64 for _p, _s, d in kept.jobs[0].fingerprint)
    old = jobs.batch_to_dict(batch)
    for entry in old["jobs"][0]["fingerprint"]:       # kept before sums: a time stamp
        entry[2] = (folder / entry[0]).stat().st_mtime_ns
    with pytest.raises(RemoteError, match="changed after the batch was approved"):
        jobs.submit(conn, jobs.batch_from_dict(old))
    assert cluster.sbatch_calls() == []


def test_a_file_with_delfins_manifest_name_is_refused(cluster, monkeypatch):
    cluster.folder("fe", {**WORKFLOW, jobs.APPROVED_MANIFEST: "x"})
    batch = _plan(cluster, cluster.connect(monkeypatch), [{"folder": "fe"}])
    assert not batch.ok and "DELFIN's own" in " ".join(batch.problems)


def test_sums_rewritten_to_fit_a_swapped_file_are_not_the_approved_ones(cluster, monkeypatch):
    folder, conn, batch = _orca_batch(cluster, monkeypatch)
    upload = conn.upload

    def swap_both(src, dest, **kw):               # the file and its sum, made to agree
        if "--from0" in kw.get("extra", ()):
            _same_length_same_time(folder / "h2o.inp", "%maxcore 1000", "%maxcore 9000")
        else:
            held = Path(str(src)) / jobs.APPROVED_MANIFEST
            new = hashlib.sha256((folder / "h2o.inp").read_bytes()).hexdigest()
            held.write_text("".join(
                f"{new if rel == 'h2o.inp' else digest}  {rel}\n"
                for rel, _s, digest in batch.jobs[0].fingerprint), encoding="utf-8")
        return upload(src, dest, **kw)
    monkeypatch.setattr(conn, "upload", swap_both)
    with pytest.raises(RemoteError, match="not the approved ones"):
        jobs.submit(conn, batch)
    assert cluster.sbatch_calls() == []


def test_a_named_pipe_in_a_folder_is_refused_not_waited_on(cluster, monkeypatch):
    import os
    import threading
    folder, conn, batch = _orca_batch(cluster, monkeypatch)
    os.mkfifo(folder / "pipe.xyz")                 # planted after the approval
    out: dict = {}

    def go():
        try:
            jobs.submit(conn, batch)
        except RemoteError as exc:
            out["why"] = str(exc)
    worker = threading.Thread(target=go, daemon=True)
    worker.start()
    worker.join(20)
    assert not worker.is_alive(), "reading a named pipe hung the submit"
    assert "not a regular file" in out["why"] and cluster.sbatch_calls() == []
    planned = _plan(cluster, conn, [{"folder": "h2o", "input": "h2o.inp", "time": "30min"}])
    assert not planned.ok and "not a regular file" in " ".join(planned.problems)


def test_names_rsync_would_read_as_comments_are_uploaded(cluster, monkeypatch):
    folder = cluster.folder("h2o", {"h2o.inp": ORCA, "#guess.xyz": "1\n\nO 0 0 0\n",
                                    ";notes.txt": "x\n"})
    conn = cluster.connect(monkeypatch)
    batch = _plan(cluster, conn, [{"folder": "h2o", "input": "h2o.inp", "time": "30min"}])
    assert batch.ok, batch.problems
    (done,) = jobs.submit(conn, batch)
    remote = cluster.home / done["remote_dir"][2:]
    assert (remote / "#guess.xyz").read_bytes() == (folder / "#guess.xyz").read_bytes()
    assert (remote / ";notes.txt").is_file()


def test_a_login_node_without_sha256sum_says_so(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    for tool in ("cut", "cat", "dirname", "basename"):      # everything but sha256sum
        found = subprocess.run(["sh", "-c", f"command -v {tool}"], capture_output=True,
                               text=True).stdout.strip()
        if found:
            (bin_dir / tool).symlink_to(found)
    (tmp_path / jobs.APPROVED_MANIFEST).write_bytes(b"")
    env = {"PATH": str(bin_dir), "HOME": str(tmp_path)}
    bash = subprocess.run(["sh", "-c", "command -v bash"], capture_output=True,
                          text=True).stdout.strip()
    ran = subprocess.run([bash, "-c", jobs._SUBMIT, "delfin-submit", str(tmp_path), "/x",
                          "orca", "h2o.inp", "h2o", "0" * 64], env=env, capture_output=True,
                         text=True, timeout=60)
    assert ran.returncode == 3 and "sha256sum" in ran.stderr and "not on" in ran.stderr
    ran = subprocess.run([bash, str(TEMPLATE)], cwd=tmp_path, capture_output=True, text=True,
                         timeout=60, env={**env, "SLURM_JOB_ID": "7",
                                          "SLURM_SUBMIT_DIR": str(tmp_path),
                                          "DELFIN_APPROVED_SHA256": "0" * 64})
    assert ran.returncode == 3 and "sha256sum" in ran.stderr and "not on" in ran.stderr


# -- files beside the approved ones ------------------------------------------------
#
# ``sha256sum -c`` reads only the files the manifest names. A file placed next
# to them in the job's folder -- a CONTROL.txt the workflow reads, a second
# input -- passed both checks and was read by the job unchecked. The folder
# must hold the approved files and nothing else (the manifest itself and, at
# the job's start, the job's own Slurm log files excepted).

@pytest.mark.parametrize("planted", ["CONTROL.txt", "sub/extra.inp"])
def test_a_file_placed_beside_the_approved_ones_is_not_submitted(cluster, monkeypatch,
                                                                 planted):
    folder, conn, batch = _orca_batch(cluster, monkeypatch)
    upload = conn.upload

    def upload_then_plant(src, dest, **kw):       # after the approved files arrive
        sent = upload(src, dest, **kw)
        if "--from0" in kw.get("extra", ()):
            target = cluster.home / str(dest).rstrip("/") / planted
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text("PAL=64\n", encoding="utf-8")
        return sent
    monkeypatch.setattr(conn, "upload", upload_then_plant)
    with pytest.raises(RemoteError, match=rf"not approved \({re.escape(planted)}\)"):
        jobs.submit(conn, batch)
    assert cluster.sbatch_calls() == []


def test_a_link_placed_beside_the_approved_ones_is_not_submitted(cluster, monkeypatch):
    folder, conn, batch = _orca_batch(cluster, monkeypatch)
    upload = conn.upload

    def upload_then_link(src, dest, **kw):
        sent = upload(src, dest, **kw)
        if "--from0" in kw.get("extra", ()):
            (cluster.home / str(dest).rstrip("/") / "elsewhere").symlink_to("/etc")
        return sent
    monkeypatch.setattr(conn, "upload", upload_then_link)
    with pytest.raises(RemoteError, match=r"not approved \(elsewhere\)"):
        jobs.submit(conn, batch)
    assert cluster.sbatch_calls() == []


def _approved_folder(tmp_path: Path) -> dict:
    """A job folder as the upload leaves it, and the job's environment."""
    (tmp_path / "h2o.inp").write_text(ORCA, encoding="utf-8")
    digest = hashlib.sha256(ORCA.encode()).hexdigest()
    manifest = f"{digest}  h2o.inp\n".encode()
    (tmp_path / jobs.APPROVED_MANIFEST).write_bytes(manifest)
    return {"PATH": "/usr/bin:/bin", "HOME": str(tmp_path), "SLURM_JOB_ID": "7",
            "SLURM_SUBMIT_DIR": str(tmp_path),
            "DELFIN_APPROVED_SHA256": hashlib.sha256(manifest).hexdigest()}


def test_the_job_does_not_start_beside_a_file_added_in_the_queue(tmp_path):
    env = _approved_folder(tmp_path)
    (tmp_path / "CONTROL.txt").write_text("PAL=64\n", encoding="utf-8")
    ran = subprocess.run(["bash", str(TEMPLATE)], cwd=tmp_path, env=env, capture_output=True,
                         text=True, timeout=60)
    assert ran.returncode == 3 and "not approved (CONTROL.txt)" in ran.stderr, ran.stderr


def test_the_jobs_own_slurm_logs_are_not_extra_files(tmp_path):
    """Slurm creates the job's log files before the script runs: those, and
    only this job's, pass the start check (control)."""
    env = _approved_folder(tmp_path)
    for name in ("delfin_7.out", "delfin_7.err", "slurm-7.out"):
        (tmp_path / name).write_text("", encoding="utf-8")
    ran = subprocess.run(["bash", str(TEMPLATE)], cwd=tmp_path, env=env, capture_output=True,
                         text=True, timeout=60)
    assert "not approved" not in ran.stderr and "not the approved" not in ran.stderr, ran.stderr
    (tmp_path / "delfin_8.out").write_text("", encoding="utf-8")
    ran = subprocess.run(["bash", str(TEMPLATE)], cwd=tmp_path, env=env, capture_output=True,
                         text=True, timeout=60)
    assert ran.returncode == 3 and "not approved (delfin_8.out)" in ran.stderr, ran.stderr
