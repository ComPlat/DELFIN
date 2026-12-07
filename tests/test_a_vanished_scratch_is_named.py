"""The job script says so when the node removed the run's scratch.

Seen 2026-12-06 on several compute nodes: a running job's node-local scratch
(its run directory, the staged environment, ORCA's temporary files) vanished
between fifteen seconds and a few minutes into the run. The run then failed
with errors that point at DELFIN or ORCA -- "No module named delfin", a
missing library, getcwd failing -- and nothing in the job log named the
cause. The job script removes its scratch only after the run has ended.

Input: the job script's own lines -- the check, the periodic copy loop and
the job end -- with stand-ins for the copy helpers. Output: the job log.
Ordered by events, never by fixed sleeps.
"""

from __future__ import annotations

import re
import subprocess
import time
from pathlib import Path

TEMPLATE = (Path(__file__).resolve().parents[1]
            / "delfin" / "submit_templates" / "submit_delfin.sh")
GONE = "The job's scratch directory is gone"


def _text() -> str:
    return TEMPLATE.read_text(encoding="utf-8")


def _function(text: str, name: str) -> str:
    match = re.search(rf"^{name}\(\) \{{\n.*?^\}}\n", text, re.S | re.M)
    assert match, f"{name} not found in the job script"
    return match.group(0)


def _check(text: str) -> str:
    return "_SCRATCH_LOST_SAID=0\n" + _function(text, "report_lost_scratch")


def _dirs(tmp_path: Path) -> tuple[Path, Path]:
    run_dir = tmp_path / "scratch" / "run"
    origin = tmp_path / "origin"
    run_dir.mkdir(parents=True)
    origin.mkdir()
    return run_dir, origin


def _bash(script: str, **kwargs) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", "-c", script], capture_output=True,
                          text=True, timeout=60, **kwargs)


def test_a_run_dir_that_is_there_says_nothing(tmp_path):
    run_dir, origin = _dirs(tmp_path)
    out = _bash(f'RUN_DIR="{run_dir}"; ORIGIN_DIR="{origin}"\n'
                + _check(_text()) + "report_lost_scratch; echo rc=$?\n")
    assert out.stdout == "rc=0\n", out.stdout + out.stderr


def test_a_vanished_run_dir_is_named_once_with_its_node(tmp_path):
    run_dir, origin = _dirs(tmp_path)
    run_dir.rmdir()
    out = _bash(f'RUN_DIR="{run_dir}"; ORIGIN_DIR="{origin}"; '
                'SLURMD_NODENAME=node-x\n'
                + _check(_text())
                + "report_lost_scratch; echo rc=$?\nreport_lost_scratch; echo rc=$?\n")
    assert out.stdout.count(GONE) == 1, out.stdout
    assert str(run_dir) in out.stdout
    assert "node-x" in out.stdout
    assert "Resubmit" in out.stdout
    assert out.stdout.count("rc=0") == 2, "the check never fails the job script"


def test_a_run_in_the_origin_dir_has_no_scratch_to_lose(tmp_path):
    _, origin = _dirs(tmp_path)
    gone = tmp_path / "removed-by-the-user"
    out = _bash(f'RUN_DIR="{gone}"; ORIGIN_DIR="{gone}"\n'
                + _check(_text()) + "report_lost_scratch\n")
    assert GONE not in out.stdout


def test_the_periodic_copy_notices_it_during_the_run(tmp_path):
    run_dir, origin = _dirs(tmp_path)
    text = _text()
    beats = tmp_path / "beats"
    log = tmp_path / "job.log"
    script = tmp_path / "loop.sh"
    script.write_text(
        "set -euo pipefail\n"
        f'RUN_DIR="{run_dir}"; ORIGIN_DIR="{origin}"; SYNC_INTERVAL=1\n'
        "sleep() { command sleep 0.02; }\n"
        "rescue_iso_files() { :; }\n"
        "sync_results_back() { :; }\n"
        f"progress_heartbeat() {{ echo beat >> {beats}; }}\n"
        + _check(text) + _function(text, "periodic_copy")
        + "periodic_copy\n")
    proc = subprocess.Popen(["bash", str(script)], stdout=log.open("w"),
                            stderr=subprocess.STDOUT)
    try:
        deadline = time.monotonic() + 30
        while not beats.exists() and time.monotonic() < deadline:
            time.sleep(0.02)
        assert beats.exists(), "the loop never ran"
        assert GONE not in log.read_text()
        run_dir.rmdir()
        while GONE not in log.read_text() and time.monotonic() < deadline:
            assert proc.poll() is None, log.read_text()
            time.sleep(0.02)
        assert GONE in log.read_text(), "the loop did not notice"
        assert proc.poll() is None, "the loop goes on after saying it"
    finally:
        proc.kill()
        proc.wait()
    assert log.read_text().count(GONE) == 1


def _job_end(text: str) -> str:
    start = text.index('if [ "$EXIT_CODE" -ne 0 ]; then')
    end = text.index("\nexit $EXIT_CODE\n", start)   # the script's last line
    return text[start:end + 1]


def _run_job_end(tmp_path: Path, remove: bool) -> str:
    run_dir, origin = _dirs(tmp_path)
    if remove:
        run_dir.rmdir()
    text = _text()
    out = _bash(
        f'RUN_DIR="{run_dir}"; ORIGIN_DIR="{origin}"; '
        f'DELFIN_SCRATCH="{run_dir.parent}"; ORCA_TMPDIR="{tmp_path}/orca"\n'
        "EXIT_CODE=1; _JOB_START_EPOCH=$(date +%s)\n"
        "_postprocess_nmr_if_needed() { :; }\n"
        "sync_results_back() { echo SYNC; }\n"
        + _check(text) + _job_end(text))
    assert out.returncode == 0, out.stderr
    return out.stdout


def test_the_job_end_names_it_before_the_final_copy(tmp_path):
    out = _run_job_end(tmp_path, remove=True)
    assert GONE in out
    assert out.index(GONE) < out.index("SYNC") < out.index("DELFIN WRAPPER COMPLETED")


def test_an_ordinary_job_end_says_nothing_of_it(tmp_path):
    out = _run_job_end(tmp_path, remove=False)
    assert GONE not in out
    assert "SYNC" in out and "DELFIN WRAPPER COMPLETED" in out
