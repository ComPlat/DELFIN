"""Which partition each pre-gxtb-sp stage submits into.

``delfin/analysis_tools/pre_gxtb_sp_workflow/prescreen.py`` must place its
three stages exactly like normal DELFIN jobs do: the partition candidates
are probed with ``sbatch --test-only`` by ``delfin.slurm_submit``'s own
``choose_partitions``, not reimplemented here; ``--partition`` overrides
without a probe; an unusable probe falls back to ``cpu`` with a WARNING.

The fake ``sbatch`` answers ``--test-only`` per partition (cpu_il fits,
cpu is rejected) and logs every real submit, so a test can read both the
probe answers and the ``-p`` each submission carried.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env

SCRIPT = (Path(__file__).resolve().parents[1] / "delfin" / "analysis_tools"
          / "pre_gxtb_sp_workflow" / "prescreen.py")

ENVELOPE = """3
-40.123456789 frame zero
O 0.000000 0.000000 0.000000
H 0.957000 0.000000 0.000000
H -0.240000 0.927000 0.000000
3
-40.120000000 frame one
O 0.000000 0.000000 0.100000
H 0.950000 0.000000 0.100000
H -0.230000 0.930000 0.100000
"""

# The fake answers sbatch --test-only per candidate: the probe passes
# '--partition=<name>' (slurm_submit.partition_accepts), so the partition
# is parsed from that arg; cpu_il fits, cpu is rejected with the
# allocation-failure wording. Probe calls go to probe.log; real
# submissions to sbatch.log, numbered from there.
SBATCH_BODY = (
    "import sys, pathlib\n"
    "args = sys.argv[1:]\n"
    "here = pathlib.Path(__file__).resolve().parent\n"
    "if '--test-only' in args:\n"
    "    p = next((a.split('=', 1)[1] for a in args if a.startswith('--partition=')), '')\n"
    "    with (here / 'probe.log').open('a') as pf:\n"
    "        pf.write(' '.join(args) + '\\n')\n"
    "    if p == 'cpu_il':\n"
    "        print('sbatch: Job 1 to start at 2026-01-01T00:00:00 using 4 "
    "processors on nodes n1 in partition ' + p)\n"
    "        sys.exit(0)\n"
    "    print('sbatch: error: Batch job submission failed: Requested node "
    "configuration is not available')\n"
    "    sys.exit(1)\n"
    "log = here / 'sbatch.log'\n"
    "n = len(log.read_text().splitlines()) if log.exists() else 0\n"
    "with log.open('a') as f:\n"
    "    f.write(' '.join(args) + '\\n')\n"
    "print(f'{1000 + n};cluster')\n"
)

REJECT_ALL_BODY = (
    "import sys, pathlib\n"
    "args = sys.argv[1:]\n"
    "here = pathlib.Path(__file__).resolve().parent\n"
    "if '--test-only' in args:\n"
    "    with (here / 'probe.log').open('a') as pf:\n"
    "        pf.write(' '.join(args) + '\\n')\n"
    "    print('sbatch: error: Batch job submission failed: Requested node "
    "configuration is not available')\n"
    "    sys.exit(1)\n"
    "log = here / 'sbatch.log'\n"
    "n = len(log.read_text().splitlines()) if log.exists() else 0\n"
    "with log.open('a') as f:\n"
    "    f.write(' '.join(args) + '\\n')\n"
    "print(f'{1000 + n};cluster')\n"
)

# Every candidate fits: choose_partitions joins them, and SLURM starts a
# multi-partition job wherever it can start first.
ACCEPT_ALL_BODY = (
    "import sys, pathlib\n"
    "args = sys.argv[1:]\n"
    "here = pathlib.Path(__file__).resolve().parent\n"
    "if '--test-only' in args:\n"
    "    p = next((a.split('=', 1)[1] for a in args if a.startswith('--partition=')), '')\n"
    "    with (here / 'probe.log').open('a') as pf:\n"
    "        pf.write(' '.join(args) + '\\n')\n"
    "    print('sbatch: Job 1 to start at 2026-01-01T00:00:00 using 4 "
    "processors on nodes n1 in partition ' + p)\n"
    "    sys.exit(0)\n"
    "log = here / 'sbatch.log'\n"
    "n = len(log.read_text().splitlines()) if log.exists() else 0\n"
    "with log.open('a') as f:\n"
    "    f.write(' '.join(args) + '\\n')\n"
    "print(f'{1000 + n};cluster')\n"
)


def _program(folder: Path, name: str, body: str) -> Path:
    exe = folder / name
    exe.write_text("#!" + sys.executable + "\n" + body)
    exe.chmod(0o755)
    return exe


def _make_cluster(tmp_path, monkeypatch, body=SBATCH_BODY):
    if os.name == "nt":
        # The workflow is a Slurm/bash one; Windows has neither.
        return None
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    _program(bin_dir, "sbatch", body)
    _program(bin_dir, "xtb", "import sys\nprint('usage: xtb --gxtb ...')\n")
    _program(bin_dir, "orca", "print('orca')\n")
    monkeypatch.setenv("PATH",
                       f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")
    monkeypatch.delenv("SBATCH_ACCOUNT", raising=False)
    monkeypatch.delenv("DELFIN_SLURM_PARTITIONS", raising=False)
    # configured_partitions asks the user settings file under Path.home()
    # before the env var: point HOME at tmp so no real one leaks in.
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("DELFIN_SLURM_PARTITIONS", "cpu,cpu_il")
    return {"bin": bin_dir, "log": bin_dir / "sbatch.log",
            "probe": bin_dir / "probe.log"}


@pytest.fixture
def cluster(tmp_path, monkeypatch):
    return _make_cluster(tmp_path, monkeypatch, SBATCH_BODY)


def _run(*args, cwd: Path) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args], cwd=cwd,
                          capture_output=True, text=True, timeout=120)


def _ensemble(tmp_path: Path) -> Path:
    src = tmp_path / "goat" / "molecule.finalensemble.xyz"
    src.parent.mkdir()
    src.write_text(ENVELOPE)
    # The GOAT input the ensemble came from: prepare reads the single-point
    # solvent from it, so every case needs one beside the ensemble.
    (src.parent / "molecule.inp").write_text("! XTB2 GOAT\n")
    return src


def _prepare(tmp_path, cluster, extra=()):
    src = _ensemble(tmp_path)
    run = tmp_path / "run"
    out = _run("prepare", "--ensemble", str(src), "--run-dir", str(run),
               "--gxtb", str(cluster["bin"] / "xtb"),
               "--orca", str(cluster["bin"] / "orca"),
               "--charge", "0", "--multiplicity", "1", "--submit", *extra,
               cwd=tmp_path)
    return out, run


def test_probe_fits_cpu_il_and_records_auto(tmp_path, cluster):
    if cluster is None:
        pytest.skip("Slurm/bash workflow needs a POSIX host")
    out, run = _prepare(tmp_path, cluster)
    assert out.returncode == 0, out.stdout + out.stderr
    calls = cluster["log"].read_text().splitlines()
    assert len(calls) == 3
    for line in calls:
        assert "-p cpu_il" in line
    assert "--parsable" in calls[0] and "--array=0-1" in calls[0]
    assert "--dependency=afterok:1000" in calls[1]
    assert "--dependency=afterany:1001" in calls[2]
    sub = json.loads((run / "submission.json").read_text())
    for stage in ("gxtb", "sp", "collect"):
        assert sub[stage]["partition"] == "cpu_il"
        assert sub[stage]["partition_source"] == "auto"
        assert sub[stage]["partition_note"] == ""


def test_shipped_scripts_name_no_partition(tmp_path, cluster):
    if cluster is None:
        pytest.skip("Slurm/bash workflow needs a POSIX host")
    # The shipped scripts, read straight from the repo: the same files a
    # prepare copies into the run dir. No submit is needed to see that
    # neither a '#SBATCH -p/--partition' line nor a '-p' token is set;
    # script_sets_partition is the same matcher slurm_submit itself uses,
    # so a bare '-p' substring cannot fire on '--ntasks-per-node=8'.
    from delfin.slurm_submit import script_sets_partition
    for name in ("run_gxtb.sbatch", "run_sp.sbatch", "collect.sbatch"):
        text = (SCRIPT.parent / name).read_text()
        assert not script_sets_partition(text), f"{name} sets a partition"


def test_manual_partition_skips_the_probe(tmp_path, cluster):
    if cluster is None:
        pytest.skip("Slurm/bash workflow needs a POSIX host")
    out, run = _prepare(tmp_path, cluster, extra=["--partition", "cpu_il"])
    assert out.returncode == 0, out.stdout + out.stderr
    calls = cluster["log"].read_text().splitlines()
    # No probe calls: --partition decides without sbatch --test-only.
    assert len(calls) == 3
    for line in calls:
        assert "-p cpu_il" in line
    sub = json.loads((run / "submission.json").read_text())
    for stage in ("gxtb", "sp", "collect"):
        assert sub[stage]["partition"] == "cpu_il"
        assert sub[stage]["partition_source"] == "manual"
        assert sub[stage]["partition_note"] == ""


def test_unimportable_delfin_falls_back_to_cpu(tmp_path, cluster):
    if cluster is None:
        pytest.skip("Slurm/bash workflow needs a POSIX host")
    # A copy of the standalone script outside the repo, run with -I -S:
    # no site-packages, no user site, no PYTHONPATH. prepare now reads the
    # GOAT solvent from delfin, so it must refuse; submit/report stay
    # stdlib-only: the probe's 'from delfin ... import' really fails, the
    # submit falls back to 'cpu' and each stage says why once on stderr.
    lone = tmp_path / "lone"
    lone.mkdir()
    staged = lone / "prescreen.py"
    staged.write_text(SCRIPT.read_text())
    # prepare reads the workflow templates beside the script it runs from:
    # stage the shipped .sbatch files next to the lone copy.
    for name in ("run_gxtb.sbatch", "run_sp.sbatch", "collect.sbatch"):
        (lone / name).write_text((SCRIPT.parent / name).read_text())
    src = _ensemble(tmp_path)
    run = tmp_path / "run"
    # child_env is the suite's one sanctioned base for a child start:
    # private HOME/scratch instead of the real one, no credentials. The
    # -I -S flags keep site and PYTHONPATH out so the import really fails.
    env = child_env(tmp_path)
    env.pop("PYTHONPATH", None)
    out = subprocess.run([sys.executable, "-I", "-S", str(staged), "prepare",
                          "--ensemble", str(src),
                          "--run-dir", str(run),
                          "--gxtb", str(cluster["bin"] / "xtb"),
                          "--orca", str(cluster["bin"] / "orca"),
                          "--submit"], cwd=tmp_path,
                         capture_output=True, text=True, timeout=120,
                         env=env)
    assert out.returncode != 0, out.stdout + out.stderr
    assert "goat_solvent" in out.stdout + out.stderr
    assert not run.exists()
    assert not cluster["log"].exists()
    # prepare runs with this checkout importable; it copies prescreen.py
    # into the run dir, and the submit there runs without delfin again.
    prep = _run("prepare", "--ensemble", str(src), "--run-dir", str(run),
                "--gxtb", str(cluster["bin"] / "xtb"),
                "--orca", str(cluster["bin"] / "orca"),
                "--charge", "0", "--multiplicity", "1", cwd=tmp_path)
    assert prep.returncode == 0, prep.stdout + prep.stderr
    out = subprocess.run([sys.executable, "-I", "-S", str(run / "prescreen.py"),
                          "submit", "--run-dir", str(run)], cwd=tmp_path,
                         capture_output=True, text=True, timeout=120,
                         env=env)
    assert out.returncode == 0, out.stdout + out.stderr
    calls = cluster["log"].read_text().splitlines()
    assert len(calls) == 3
    for line in calls:
        assert "-p cpu" in line
    warnings = [ln for ln in out.stderr.splitlines() if "WARNING" in ln]
    assert len(warnings) == 3
    assert all("delfin not importable" in w for w in warnings)
    sub = json.loads((run / "submission.json").read_text())
    for stage in ("gxtb", "sp", "collect"):
        assert sub[stage]["partition"] == "cpu"
        assert sub[stage]["partition_source"] == "fallback"
        assert "delfin not importable" in sub[stage]["partition_note"]


def test_probe_rejects_every_candidate_falls_back(tmp_path, monkeypatch):
    if os.name == "nt":
        pytest.skip("Slurm/bash workflow needs a POSIX host")
    # delfin importable, but the fake sbatch rejects every --test-only:
    # choose_partitions answers '', the stage falls back to 'cpu' and the
    # note records that no candidate was usable.
    c = _make_cluster(tmp_path, monkeypatch, REJECT_ALL_BODY)
    out, run = _prepare(tmp_path, c)
    assert out.returncode == 0, out.stdout + out.stderr
    calls = c["log"].read_text().splitlines()
    assert len(calls) == 3
    for line in calls:
        assert "-p cpu" in line
    warnings = [ln for ln in out.stderr.splitlines() if "WARNING" in ln]
    assert len(warnings) == 3
    assert all("every candidate rejected by sbatch --test-only: cpu, cpu_il"
               in w for w in warnings)
    sub = json.loads((run / "submission.json").read_text())
    for stage in ("gxtb", "sp", "collect"):
        assert sub[stage]["partition"] == "cpu"
        assert sub[stage]["partition_source"] == "fallback"
        assert sub[stage]["partition_note"] == ("every candidate rejected by "
                                                "sbatch --test-only: "
                                                "cpu, cpu_il")


def test_both_candidates_fit_submits_cpu_cpu_il(tmp_path, monkeypatch):
    if os.name == "nt":
        pytest.skip("Slurm/bash workflow needs a POSIX host")
    # cpu and cpu_il both fit: choose_partitions joins them, the submit
    # carries '-p cpu,cpu_il' and SLURM starts the job wherever it can
    # start first. That is the real-cluster answer this workflow saw.
    c = _make_cluster(tmp_path, monkeypatch, ACCEPT_ALL_BODY)
    out, run = _prepare(tmp_path, c)
    assert out.returncode == 0, out.stdout + out.stderr
    calls = c["log"].read_text().splitlines()
    assert len(calls) == 3
    for line in calls:
        assert "-p cpu,cpu_il" in line
    sub = json.loads((run / "submission.json").read_text())
    for stage in ("gxtb", "sp", "collect"):
        assert sub[stage]["partition"] == "cpu,cpu_il"
        assert sub[stage]["partition_source"] == "auto"
        assert sub[stage]["partition_note"] == ""


def test_probe_leaves_sys_path_alone_without_checkout(tmp_path, monkeypatch):
    if os.name == "nt":
        pytest.skip("Slurm/bash workflow needs a POSIX host")
    # _probe_choice inserts the repo root only when delfin/slurm_submit.py
    # really sits three levels up. A copy of the script alone in a tmp dir
    # has no checkout around it: the helper must go straight to the
    # 'delfin not importable' fallback and leave sys.path as it was.
    lone = tmp_path / "lone"
    lone.mkdir()
    staged = lone / "prescreen.py"
    staged.write_text(SCRIPT.read_text())
    # A child process so the probe cannot reach the real sbatch, and -I -S
    # so delfin is genuinely unimportable in it.
    code = (
        "import importlib.util, sys, json\n"
        "spec = importlib.util.spec_from_file_location(\n"
        "    'prescreen_lone', r" + repr(str(staged)) + ")\n"
        "mod = importlib.util.module_from_spec(spec)\n"
        "spec.loader.exec_module(mod)\n"
        "before = list(sys.path)\n"
        "choice, reason = mod._probe_choice(\n"
        "    r" + repr(str(lone / 'run_gxtb.sbatch')) + ", r" + repr(str(lone)) + ")\n"
        "print(json.dumps({'choice': choice, 'reason': reason,\n"
        "                  'same_path': sys.path == before}))\n"
    )
    env = dict(child_env(tmp_path))
    env.pop("PYTHONPATH", None)
    out = subprocess.run([sys.executable, "-I", "-S", "-c", code],
                         capture_output=True, text=True, timeout=120, env=env)
    assert out.returncode == 0, out.stdout + out.stderr
    result = json.loads(out.stdout)
    assert result["choice"] == ""
    assert "no delfin/slurm_submit.py next to" in result["reason"]
    assert result["same_path"] is True


def test_probe_carries_the_submit_account(tmp_path, monkeypatch):
    if os.name == "nt":
        pytest.skip("Slurm/bash workflow needs a POSIX host")
    # The probe must judge the allocation the real submit will run under:
    # with --account set, every --test-only call carries --account=acct_x.
    c = _make_cluster(tmp_path, monkeypatch, ACCEPT_ALL_BODY)
    out, run = _prepare(tmp_path, c, extra=["--account", "acct_x"])
    assert out.returncode == 0, out.stdout + out.stderr
    probes = c["probe"].read_text().splitlines()
    assert probes, "the probe ran, so probe.log has lines"
    for line in probes:
        assert "--account=acct_x" in line
