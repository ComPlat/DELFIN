"""An MLIP GOAT holds a GPU only while GOAT runs; the workflow after it runs on CPUs.

Seen 2026-12-08 on a cluster: two CONTROL workflows with
``global_opt_method=mlip:<backend>`` (GOAT, then OCCUPIER for the initial
state and one oxidation, IMAG) waited more than three hours in the GPU queue,
each for one job that would have held a GPU node through all of the DFT; the
same workflow with an xTB GOAT ran in 38 minutes on a CPU node. GOAT is the
only step that uses the GPU.

``submit_delfin`` now sends such a run as two jobs: GOAT alone on a GPU,
then the workflow on the CPU partitions with ``--dependency=afterok``
(delfin/workflows/gpu_stage.py). These tests drive the submission with a
stand-in sbatch, and the workflow phases with a stand-in GOAT that writes
what ORCA's GOAT writes.
"""

from __future__ import annotations

import json
import subprocess
from types import SimpleNamespace

import pytest

from delfin.dashboard.backend_slurm import SlurmJobBackend
from delfin.workflows import gpu_stage
from delfin.workflows import pipeline

CONTROL = ("input_file=input.txt\ncharge=0\nmethod=OCCUPIER\nPAL=8\nmaxcore=2000\n"
           "xTB_method=XTB2\nglobal_optimizer=GOAT\nglobal_opt_method=mlip:aimnet2\n"
           "functional=PBE0\n")
LIMITS = {"gpu_short": "00:30:00", "gpu_long": "2-00:00:00", "cpu": "3-00:00:00"}
GOAT_DIR = "XTB2_GOAT"
MINIMUM = "3\n\nO 0 0 0\nH 0 0 0.96\nH 0.93 0 -0.24\n"


def _answer(stdout="", stderr="", returncode=0):
    return subprocess.CompletedProcess(args=[], returncode=returncode, stdout=stdout, stderr=stderr)


@pytest.fixture()
def backend(monkeypatch):
    """A backend with a stand-in sbatch (ids 101, 102, ...) and scontrol.

    Returns (make_backend, submitted sbatch commands, scancel commands, state)."""
    import delfin.mlp_tools.extopt_submit as es

    for var in ("DELFIN_SLURM_PARTITIONS", "DELFIN_SLURM_GPU_PARTITIONS",
                "DELFIN_MLP_CLUSTER_GPU_PARTITIONS"):
        monkeypatch.delenv(var, raising=False)
    submitted, cancelled = [], []
    state = {"next": 101, "refuse_cpu": False}

    def fake_run(cmd, *args, **kw):
        cmd = list(cmd)
        if cmd[0] == "scancel":
            cancelled.append(cmd)
            return _answer()
        if "--test-only" in cmd:
            part = next(c.split("=", 1)[1] for c in cmd if c.startswith("--partition="))
            return _answer(stderr=f"sbatch: Job 1 to start at 2026-12-08T16:00:00 using 8 "
                                  f"processors on nodes n1 in partition {part}")
        submitted.append((cmd, dict(kw.get("env") or {})))
        if state["refuse_cpu"] and not any(c.startswith("--gres=") for c in cmd):
            return _answer(stderr="sbatch: error: Batch job submission failed", returncode=1)
        job = state["next"]
        state["next"] += 1
        return _answer(f"Submitted batch job {job}\n")

    monkeypatch.setattr("delfin.dashboard.backend_slurm.subprocess.run", fake_run)
    monkeypatch.setattr(SlurmJobBackend, "_release_env_hold", lambda self, out: None)
    monkeypatch.setattr(es, "_ask_scheduler", lambda argv: "\n".join(
        f"PartitionName={n} MaxTime={t} State=UP" for n, t in LIMITS.items()))

    def make():
        return SlurmJobBackend("/tmp", tool_binaries={"orca": "/opt/orca"},
                               slurm_profile="custom-cluster", partitions="cpu",
                               gpu_partitions="gpu_short,gpu_long")
    return make, submitted, cancelled, state


def _folder(tmp_path, control=CONTROL):
    (tmp_path / "CONTROL.txt").write_text(control)
    (tmp_path / "input.txt").write_text("CCO\n")
    return tmp_path


def _flag(cmd, name):
    return next((c.split("=", 1)[1] for c in cmd if c.startswith(f"--{name}=")), None)


# --------------------------------------------------------------- the submission

def test_the_run_is_sent_as_a_gpu_job_for_goat_and_a_cpu_job_after_it(backend, tmp_path):
    make, submitted, _, _ = backend
    result = make().submit_delfin(str(_folder(tmp_path)), "fc", mode="delfin",
                                  time_limit="12:00:00", pal=8, maxcore=2000)

    assert result.returncode == 0, result.stderr
    (gpu_cmd, gpu_env), (cpu_cmd, cpu_env) = submitted
    assert _flag(gpu_cmd, "gres") == "gpu:1"
    # Without global_opt_time_limit: 30 min, which the short partition takes.
    assert _flag(gpu_cmd, "time") == "00:30:00"
    assert _flag(gpu_cmd, "partition") == "gpu_short,gpu_long"
    assert gpu_env[gpu_stage.STAGE_ENV] == gpu_stage.GLOBAL_OPT
    assert _flag(gpu_cmd, "job-name") == "fc_goat"

    assert _flag(cpu_cmd, "gres") is None
    assert _flag(cpu_cmd, "partition") == "cpu"
    assert _flag(cpu_cmd, "dependency") == "afterok:101"
    assert "--kill-on-invalid-dep=yes" in cpu_cmd
    assert cpu_env[gpu_stage.STAGE_ENV] == gpu_stage.AFTER_GLOBAL_OPT
    # PAL and maxcore are the run's own in both jobs, the time limit in the CPU job.
    for cmd in (gpu_cmd, cpu_cmd):
        assert _flag(cmd, "cpus-per-task") == "8"
        assert _flag(cmd, "mem") == "21334M"
    assert _flag(cpu_cmd, "time") == "12:00:00"
    # Every caller reads the job id from the last token or the first
    # "Submitted batch job" line: both are the CPU job, the workflow's.
    assert result.stdout.split()[-1] == "102"
    assert result.stdout.count("Submitted batch job") == 1
    assert "job 101 runs GOAT (mlip:aimnet2) on a GPU" in result.stdout
    assert "00:30:00 is the default GPU time" in result.stdout
    assert "global_opt_time_limit" in result.stdout


def test_the_agents_submit_names_the_workflow_job_not_the_gpu_job(backend, tmp_path, monkeypatch):
    """delfin.api.submit_calculation (the agent's and the API's submit) took
    the first long number in the output, which was the GPU job's id."""
    import delfin.api as api

    make, _, _, state = backend
    state["next"] = 4000001
    monkeypatch.setattr(api, "_resolve_backend", make)
    outcome = api.submit_calculation(str(_folder(tmp_path)), job_name="fc",
                                     time_limit="12:00:00", allow_mutate=True)

    assert outcome.submitted, outcome.error
    assert outcome.job_id == "4000002"
    assert "4000001" in outcome.message, "the GPU job stays named for the person"


@pytest.mark.parametrize("gpu_name, cancels_both", [
    ("fc_goat", True),       # the run's own GOAT stage
    ("other_job", False),    # a dependency the person set up themselves
])
def test_cancelling_the_workflow_job_cancels_the_gpu_job_it_waits_for(
        monkeypatch, gpu_name, cancels_both):
    jobs = {"102": "JobId=102 JobName=fc\n   JobState=PENDING Reason=Dependency "
                   "Dependency=afterok:101(unfulfilled)\n",
            "101": f"JobId=101 JobName={gpu_name}\n   JobState=PENDING\n"}
    scancels = []

    def fake_run(cmd, *args, **kw):
        if cmd[:3] == ["scontrol", "show", "job"]:
            return _answer(jobs.get(cmd[3], ""))
        scancels.append(list(cmd))
        return _answer()

    monkeypatch.setattr("delfin.dashboard.backend_slurm.subprocess.run", fake_run)
    backend = SlurmJobBackend("/tmp", tool_binaries={"orca": "/opt/orca"},
                              slurm_profile="custom-cluster", partitions="cpu")
    ok, message = backend.cancel_job("102")

    assert ok
    assert scancels == [["scancel", "102", "101"] if cancels_both else ["scancel", "102"]]
    assert ("101" in message) is cancels_both


def test_a_short_goat_time_limit_reaches_the_short_gpu_partition(backend, tmp_path):
    make, submitted, _, _ = backend
    folder = _folder(tmp_path, CONTROL + "global_opt_time_limit=25min\n")
    make().submit_delfin(str(folder), "fc", mode="delfin", time_limit="12:00:00")

    (gpu_cmd, _), (cpu_cmd, _) = submitted
    assert _flag(gpu_cmd, "time") == "00:25:00"
    assert _flag(gpu_cmd, "partition") == "gpu_short,gpu_long"
    assert _flag(cpu_cmd, "time") == "12:00:00"


def test_a_long_goat_time_limit_leaves_the_short_partition_out(backend, tmp_path):
    make, submitted, _, _ = backend
    folder = _folder(tmp_path, CONTROL + "global_opt_time_limit=2h\n")
    result = make().submit_delfin(str(folder), "fc", mode="delfin", time_limit="12:00:00")

    (gpu_cmd, _), _cpu = submitted
    assert _flag(gpu_cmd, "time") == "02:00:00"
    assert _flag(gpu_cmd, "partition") == "gpu_long"
    assert "default GPU time" not in result.stdout


@pytest.mark.parametrize("workflow, expected", [
    ("12:00:00", "00:30:00"),
    ("2-00:00:00", "00:30:00"),
    ("00:20:00", "00:20:00"),     # a workflow limit shorter than the default stays
    ("20", "20"),                 # SLURM's bare minutes
    ("UNLIMITED", "00:30:00"),
])
def test_the_default_gpu_time(workflow, expected):
    assert gpu_stage.stage_time_limit(CONTROL, workflow) == expected


def test_a_set_gpu_time_is_kept_as_written():
    assert gpu_stage.stage_time_limit(CONTROL + "global_opt_time_limit=3h\n", "00:20:00") == "3h"


@pytest.mark.parametrize("extra, why", [
    ("global_opt_gpu_stage=no\n", "switched off"),
    ("stability_constant=yes\n", "later GOATs of its own"),
])
def test_runs_that_keep_one_gpu_job(backend, tmp_path, extra, why):
    make, submitted, _, _ = backend
    make().submit_delfin(str(_folder(tmp_path, CONTROL + extra)), "fc",
                         mode="delfin", time_limit="12:00:00")
    assert len(submitted) == 1, why
    cmd, env = submitted[0]
    assert _flag(cmd, "gres") == "gpu:1" and gpu_stage.STAGE_ENV not in env


def test_an_xtb_goat_is_one_cpu_job_as_before(backend, tmp_path):
    make, submitted, _, _ = backend
    control = CONTROL.replace("global_opt_method=mlip:aimnet2\n", "")
    make().submit_delfin(str(_folder(tmp_path, control)), "x", mode="delfin", time_limit="12:00:00")
    assert len(submitted) == 1
    cmd, env = submitted[0]
    assert _flag(cmd, "gres") is None and gpu_stage.STAGE_ENV not in env


def test_a_cpu_job_that_cannot_be_submitted_cancels_the_gpu_job(backend, tmp_path):
    make, submitted, cancelled, state = backend
    state["refuse_cpu"] = True
    result = make().submit_delfin(str(_folder(tmp_path)), "fc", mode="delfin",
                                  time_limit="12:00:00")
    assert result.returncode != 0
    assert cancelled == [["scancel", "101"]]
    assert "101" in result.stderr and "cancelled" in result.stderr


def test_a_recalc_after_the_gpu_job_runs_on_cpus_only(backend, tmp_path):
    make, submitted, _, _ = backend
    folder = _folder(tmp_path)
    _finished_gpu_job(folder)
    result = make().submit_delfin(str(folder), "fc", mode="delfin-recalc", time_limit="12:00:00")

    assert result.returncode == 0
    (cmd, env), = submitted
    assert _flag(cmd, "gres") is None and _flag(cmd, "dependency") is None
    assert env[gpu_stage.STAGE_ENV] == gpu_stage.AFTER_GLOBAL_OPT
    assert result.stdout.split()[-1] == "101"


def test_a_recalc_with_a_changed_goat_key_runs_goat_again(backend, tmp_path):
    make, submitted, _, _ = backend
    folder = _folder(tmp_path)
    _finished_gpu_job(folder)
    (folder / "CONTROL.txt").write_text(CONTROL.replace("mlip:aimnet2", "mlip:orb"))
    make().submit_delfin(str(folder), "fc", mode="delfin-recalc", time_limit="12:00:00")
    assert len(submitted) == 2
    assert _flag(submitted[0][0], "gres") == "gpu:1"


# ------------------------------------------------------------------ the workflow

def _goat_writes_its_result(folder, finished=True):
    """What ORCA's GOAT leaves, and the copy XTB_GOAT makes into start.txt."""
    def fake_goat(multiplicity, charge, config):
        goat = folder / GOAT_DIR
        goat.mkdir(exist_ok=True)
        (goat / "output_XTB_GOAT.out").write_text(
            "...\n****ORCA TERMINATED NORMALLY****\n" if finished else "...\naborting the run\n")
        (goat / "XTB_GOAT.globalminimum.xyz").write_text(MINIMUM)
        (folder / "start.txt").write_text("O 0 0 0\nH 0 0 0.96\nH 0.93 0 -0.24\n")
    return fake_goat


def _ctx(folder):
    config = {"XTB_OPT": "no", "XTB_GOAT": "yes", "CREST": "no", "XTB_SOLVATOR": "no",
              "xTB_method": "XTB2", "calc_initial": "yes", "multiplicity_0": 1}
    return SimpleNamespace(config=config, multiplicity=1, charge=0,
                           control_file_path=folder / "CONTROL.txt", PAL=8, solvent="")


def _finished_gpu_job(folder):
    """The folder as the GPU job leaves it: GOAT's files, start.txt and the marker."""
    _goat_writes_its_result(folder)(1, 0, {})
    with pytest.raises(gpu_stage.GlobalOptStageDone):
        gpu_stage.stop_after_global_opt(folder / "CONTROL.txt", _ctx(folder).config,
                                        env={gpu_stage.STAGE_ENV: gpu_stage.GLOBAL_OPT})


@pytest.mark.parametrize("phase", ["run_occuper_phase", "run_classic_phase", "run_manual_phase"])
def test_the_gpu_job_ends_after_goat_in_every_workflow(phase, tmp_path, monkeypatch):
    folder = _folder(tmp_path)
    monkeypatch.setenv(gpu_stage.STAGE_ENV, gpu_stage.GLOBAL_OPT)
    monkeypatch.setattr(pipeline, "XTB_GOAT", _goat_writes_its_result(folder))
    monkeypatch.setattr(pipeline, "_keep_built_structure", lambda config, workdir: "")

    with pytest.raises(gpu_stage.GlobalOptStageDone):
        getattr(pipeline, phase)(_ctx(folder))

    record = json.loads((folder / gpu_stage.MARKER).read_text())
    assert record["global_opt_method"] == "mlip:aimnet2"
    assert gpu_stage.reusable(CONTROL, folder)


def test_a_goat_that_did_not_finish_fails_the_gpu_job(tmp_path, monkeypatch):
    folder = _folder(tmp_path)
    monkeypatch.setenv(gpu_stage.STAGE_ENV, gpu_stage.GLOBAL_OPT)
    monkeypatch.setattr(pipeline, "XTB_GOAT", _goat_writes_its_result(folder, finished=False))
    monkeypatch.setattr(pipeline, "_keep_built_structure", lambda config, workdir: "")

    with pytest.raises(RuntimeError, match="GOAT did not finish"):
        pipeline.run_classic_phase(_ctx(folder))
    assert not (folder / gpu_stage.MARKER).exists()


def test_outside_the_gpu_job_the_workflow_goes_on_after_goat(tmp_path, monkeypatch):
    folder = _folder(tmp_path)
    monkeypatch.delenv(gpu_stage.STAGE_ENV, raising=False)
    gpu_stage.stop_after_global_opt(folder / "CONTROL.txt", _ctx(folder).config)
    assert not (folder / gpu_stage.MARKER).exists()


def test_the_cpu_job_keeps_goats_structure_and_builds_nothing(tmp_path, monkeypatch):
    folder = _folder(tmp_path)
    _finished_gpu_job(folder)
    monkeypatch.setenv(gpu_stage.STAGE_ENV, gpu_stage.AFTER_GLOBAL_OPT)
    config = {}
    reason = pipeline._structure_kept_by_recalc(config, folder, "CCO")
    assert "GOAT ran in the GPU job" in reason
    assert config["_global_opt_stage_kept"] is True


def test_a_dft_key_edited_between_the_jobs_is_fine(tmp_path, monkeypatch):
    folder = _folder(tmp_path)
    _finished_gpu_job(folder)
    (folder / "CONTROL.txt").write_text(CONTROL.replace("functional=PBE0", "functional=TPSSh"))
    assert gpu_stage.kept_structure((folder / "CONTROL.txt").read_text(), folder,
                                    env={gpu_stage.STAGE_ENV: gpu_stage.AFTER_GLOBAL_OPT})


@pytest.mark.parametrize("edit, why", [
    (lambda f: (f / "CONTROL.txt").write_text(CONTROL.replace("charge=0", "charge=1")),
     "a CONTROL key that reaches GOAT changed"),
    (lambda f: (f / "input.txt").write_text("CCCO\n"), "the input file changed"),
    (lambda f: (f / "start.txt").write_text("O 0 0 0\n"), "start.txt is not GOAT's"),
    (lambda f: (f / gpu_stage.MARKER).unlink(), "no marker"),
])
def test_the_cpu_job_refuses_a_structure_the_marker_does_not_vouch_for(tmp_path, edit, why):
    folder = _folder(tmp_path)
    _finished_gpu_job(folder)
    edit(folder)
    with pytest.raises(RuntimeError, match="Submit the calculation again"):
        gpu_stage.kept_structure((folder / "CONTROL.txt").read_text(), folder,
                                 env={gpu_stage.STAGE_ENV: gpu_stage.AFTER_GLOBAL_OPT})


def test_the_control_keys_are_checked():
    from delfin.common.control_validator import (
        _as_global_opt_gpu_stage,
        _as_global_opt_time_limit,
    )

    assert _as_global_opt_gpu_stage("") == "yes" and _as_global_opt_gpu_stage("off") == "no"
    with pytest.raises(ValueError):
        _as_global_opt_gpu_stage("maybe")
    assert _as_global_opt_time_limit("") == "" and _as_global_opt_time_limit("45min") == "00:45:00"
    with pytest.raises(ValueError):
        _as_global_opt_time_limit("soon")


# ------------------------------------------------- the GPU job's log at its time limit

def _report_function() -> str:
    import re
    from pathlib import Path as _P

    text = (_P(gpu_stage.__file__).resolve().parents[1] / "submit_templates"
            / "submit_delfin.sh").read_text(encoding="utf-8")
    match = re.search(r"^report_unfinished_global_opt\(\) \{\n.*?^\}\n", text, re.S | re.M)
    assert match, "report_unfinished_global_opt not in the job script"
    assert "report_unfinished_global_opt" in text[text.index("cleanup() {"):], \
        "the signal cleanup calls it"
    return match.group(0)


@pytest.mark.parametrize("stage, marker, says", [
    ("global-opt", False, True),         # GOAT ran out of time
    ("global-opt", True, False),         # GOAT finished, the signal came later
    ("after-global-opt", False, False),  # the CPU job
    ("", False, False),                  # a run in one job
])
def test_the_gpu_job_says_when_goat_ran_out_of_time(tmp_path, stage, marker, says):
    if marker:
        (tmp_path / gpu_stage.MARKER).write_text("{}\n")
    script = (f'RUN_DIR="{tmp_path}"; DELFIN_WORKFLOW_STAGE="{stage}"; SLURM_JOB_ID=7\n'
              'scontrol() { echo "JobId=7 TimeLimit=00:30:00 RunTime=00:30:04"; }\n'
              + _report_function() + "report_unfinished_global_opt; echo rc=$?\n")
    out = subprocess.run(["bash", "-c", script], capture_output=True, text=True, timeout=30)
    assert out.stdout.rstrip().endswith("rc=0"), out.stdout + out.stderr
    assert ("GOAT did not finish in this GPU job (time limit 00:30:00)" in out.stdout) is says
    assert ("global_opt_time_limit" in out.stdout) is says
