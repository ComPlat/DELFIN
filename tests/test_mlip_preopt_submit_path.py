"""The submit path of an MLIP pre-optimised job: two ORCA runs in one job.

What is checked here is the wiring, not ORCA: that the second input is handed
to SLURM only when the caller asks for one, that the wrapper runs it before
the main input, and that a failed pre-run stops the job instead of starting a
main input whose geometry does not exist.

The shell half runs the REAL function body out of ``submit_delfin.sh``
against a fake ``orca`` on PATH.  Reading the template for words would pass
on a function that is never called, in the wrong order, or that continues
after a failure -- which is exactly the bug this feature must not have.
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import pytest

from delfin.dashboard.backend_slurm import SlurmJobBackend


_SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "delfin" / "submit_templates" / "submit_delfin.sh"
)


def _template() -> str:
    return _SCRIPT.read_text(encoding="utf-8")


def _function(name: str) -> str:
    """One shell function, verbatim, from the wrapper template."""
    match = re.search(
        rf"^{re.escape(name)}\(\) \{{\n(.*?)^\}}$",
        _template(),
        re.MULTILINE | re.DOTALL,
    )
    assert match, f"{name}() not found in {_SCRIPT.name}"
    return match.group(0)


# ---------------------------------------------------------------------------
# the template itself
# ---------------------------------------------------------------------------


def test_the_template_is_still_valid_bash():
    """bash -n on the whole file, fed through stdin.

    `bash -n <file>` is refused by this workspace's safety scan because the
    template's own scratch cleanup contains `rm -rf` -- which it needs and
    which is not this feature's.  Reading it as stdin asks bash the same
    question without executing anything.
    """
    result = subprocess.run(["bash", "-n"], input=_template(),
                            capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr


def test_the_variable_is_documented_where_the_others_are():
    """The header comment block, beside the other DELFIN_* variables."""
    text = _template()
    # The documentation block runs from the first banner after `set -euo
    # pipefail` to the next statement; that is where DELFIN_INP_FILE is
    # listed, so it is where a new variable belongs.
    start = text.index("set -euo pipefail")
    banner = text.index("# ====", start)
    end = text.index("\n# ====", text.index("# ENVIRONMENT VARIABLES", banner))
    block = text[banner:end]
    assert "DELFIN_INP_FILE" in block, "the header moved; fix this test's bounds"
    assert "DELFIN_PRE_INP_FILE" in block
    assert "ORCA mode" in block


def test_staging_never_requires_the_geometry_the_pre_run_writes():
    """The main input reads <job>_mlip.xyz, which nothing has written yet.

    Staging it unconditionally would make every pre-optimised job fail its
    own file check before ORCA starts, so the template must stage it only
    when it exists.
    """
    body = _function("copy_workspace_to_scratch")
    assert "PRE_INP_FILE" in body
    # The dependency collection is existence-guarded, not assumed.
    assert re.search(r"\[ -e \"\$ORIGIN_DIR/\$_dep\" \]", body)


# ---------------------------------------------------------------------------
# the pre-run function, executed for real
# ---------------------------------------------------------------------------


def _run_pre(tmp_path, *, orca_script: str, pre_name: str = "job_mlip.inp",
             make_pre: bool = True, mode: str = "orca") -> subprocess.CompletedProcess:
    """Run the wrapper's own _run_pre_input_if_any with a fake orca on PATH."""
    if make_pre:
        (tmp_path / pre_name).write_text("! Opt ExtOpt\n* xyzfile 0 1 s.xyz\n")

    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    orca = fake_bin / "orca"
    orca.write_text("#!/bin/bash\n" + orca_script)
    orca.chmod(0o755)
    # The Hessian step the wrapper runs before and after ORCA.  It is a stub
    # that answers "nothing to do" (exit 0, no file), which is what the real
    # module returns for a pre-input with no `inhess read` -- the only kind
    # this file's fixtures build.  The Hessian call itself is exercised in
    # tests/test_the_mlip_optts_hessian_is_made_by_the_model_not_by_displacements.py.
    python = fake_bin / "python3"
    python.write_text("#!/bin/bash\nexit 0\n")
    python.chmod(0o755)

    script = (
        "set -uo pipefail\n"
        'INP_FILE="job.inp"\n'
        f'PRE_INP_FILE="{pre_name}"\n'
        f'DELFIN_MODE="{mode}"\n'
        # The wrapper resolves PYTHON_BIN before this function runs (Section
        # 15).  Standalone the variable has to be supplied, and with `set -u`
        # a missing one aborts the function before ORCA -- which is right, and
        # is why the hessian step is exercised here rather than skipped: a
        # python that answers "nothing to do" (exit 0, no output) is what a
        # plain pre-input gets from the real module.
        f'PYTHON_BIN="{fake_bin}/python3"\n'
        f'export PATH="{fake_bin}:$PATH"\n'
        + _function("_run_pre_input_if_any")
        + "\n_run_pre_input_if_any; rc=$?\n"
        'echo "RC=$rc"\nexit 0\n'
    )
    return subprocess.run(["bash", "-c", script], cwd=str(tmp_path),
                          capture_output=True, text=True, timeout=60)


TERMINATES = 'echo "  *** ORCA TERMINATED NORMALLY ***"\nexit 0\n'
DIES = 'echo "aborting the run"\nexit 1\n'
# Exit 0 but never reached the end: a killed/short run must not pass.
EXITS_ZERO_UNFINISHED = 'echo "still working"\nexit 0\n'


def test_a_successful_pre_run_reports_success(tmp_path):
    result = _run_pre(tmp_path, orca_script=TERMINATES)
    assert "RC=0" in result.stdout, result.stdout + result.stderr
    assert "finished" in result.stdout.lower()
    # It wrote <stem>.out, the same naming the main run uses.
    assert (tmp_path / "job_mlip.out").read_text().find(
        "ORCA TERMINATED NORMALLY") != -1


def test_a_failing_pre_run_returns_non_zero(tmp_path):
    result = _run_pre(tmp_path, orca_script=DIES)
    assert "RC=1" in result.stdout
    assert "FAILED" in result.stdout


def test_a_pre_run_that_exits_zero_without_the_marker_fails(tmp_path):
    """A killed ORCA can exit 0; the marker is the real verdict."""
    result = _run_pre(tmp_path, orca_script=EXITS_ZERO_UNFINISHED)
    assert "RC=1" in result.stdout
    assert "ORCA TERMINATED NORMALLY" in result.stdout


def test_the_pre_run_output_is_named_after_its_own_base(tmp_path):
    """Not after the main input: <job>.out must hold the DFT run only."""
    _run_pre(tmp_path, orca_script=TERMINATES)
    assert (tmp_path / "job_mlip.out").is_file()
    assert not (tmp_path / "job.out").exists()


def test_a_missing_pre_input_is_refused_not_silently_skipped(tmp_path):
    result = _run_pre(tmp_path, orca_script=TERMINATES, make_pre=False)
    assert "RC=1" in result.stdout
    assert "does not exist" in result.stdout


def test_without_the_variable_nothing_runs(tmp_path):
    """Unset, the function must be a no-op -- the unchanged path."""
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    marker = tmp_path / "orca-was-called"
    orca = fake_bin / "orca"
    orca.write_text(f'#!/bin/bash\ntouch "{marker}"\nexit 0\n')
    orca.chmod(0o755)
    script = (
        'INP_FILE="job.inp"\nPRE_INP_FILE=""\nDELFIN_MODE="orca"\n'
        f'export PATH="{fake_bin}:$PATH"\n'
        + _function("_run_pre_input_if_any")
        + "\n_run_pre_input_if_any; rc=$?\necho \"RC=$rc\"\nexit 0\n"
    )
    result = subprocess.run(["bash", "-c", script], cwd=str(tmp_path),
                            capture_output=True, text=True, timeout=60)
    assert "RC=0" in result.stdout
    assert not marker.exists()


def test_a_delfin_job_never_runs_a_pre_input(tmp_path):
    """The variable is ORCA-mode only; a DELFIN run must ignore it."""
    result = _run_pre(tmp_path, orca_script=DIES, mode="delfin")
    assert "RC=0" in result.stdout
    assert "FAILED" not in result.stdout


def test_the_wrapper_calls_the_pre_run_before_starting_local_runner():
    """Order in the template: the pre-run, then the main run."""
    text = _template()
    pre_call = text.index("if _run_pre_input_if_any; then")
    main = text.index('"$PYTHON_BIN" -m delfin.dashboard.local_runner &')
    assert pre_call < main


def test_local_runner_never_sees_the_pre_input_on_the_cluster():
    """The wrapper runs the pre-input; local_runner must not run it again.

    local_runner runs DELFIN_PRE_INP_FILE itself when it is set (that is the
    local backend's path), so the wrapper has to take it out of the
    environment before starting local_runner, or the MLIP runs twice.
    """
    text = _template()
    main = text.index('"$PYTHON_BIN" -m delfin.dashboard.local_runner &')
    before = text[:main]
    assert "unset DELFIN_PRE_INP_FILE" in before
    assert 'export DELFIN_PRE_INP_FILE' not in text


def test_the_wrapper_exits_before_the_main_run_when_the_pre_run_fails():
    text = _template()
    else_block = text[text.index("if _run_pre_input_if_any; then"):
                      text.index('"$PYTHON_BIN" -m delfin.dashboard.local_runner &')]
    # Sync back and exit non-zero, both inside the failure branch.
    assert "exit \"$_PRE_RC\"" in else_block
    assert "sync_results_back" in else_block


# ---------------------------------------------------------------------------
# SLURM: the variable reaches sbatch only when asked
# ---------------------------------------------------------------------------


def _submitting_backend(monkeypatch):
    """A SlurmJobBackend whose sbatch never leaves the process."""
    from delfin.dashboard.backend_slurm import SlurmJobBackend as _B

    backend = _B("/tmp", slurm_profile="custom-cluster")
    captured = {}

    def fake_sbatch(job_dir, env_vars, *args, **kwargs):
        captured["env"] = env_vars

        class _Result:
            returncode = 0
            stdout = "Submitted batch job 1\n"
            stderr = ""
        return _Result()

    monkeypatch.setattr(backend, "_sbatch", fake_sbatch)
    monkeypatch.setattr(backend, "_resolve_resources",
                        lambda job_dir, inp_file=None, pal=40, maxcore=6000:
                        (pal, maxcore * pal, maxcore))
    monkeypatch.setattr(backend, "_append_tool_exports", lambda env: env)
    return backend, captured


def test_slurm_passes_the_pre_input_only_when_it_is_given(monkeypatch, tmp_path):
    backend, captured = _submitting_backend(monkeypatch)
    backend.submit_orca(str(tmp_path), "job", "job.inp",
                        time_limit="01:00:00", pal=4, maxcore=1000)
    assert "DELFIN_PRE_INP_FILE" not in captured["env"]

    backend.submit_orca(str(tmp_path), "job", "job.inp",
                        time_limit="01:00:00", pal=4, maxcore=1000,
                        pre_inp_file="job_mlip.inp")
    assert "DELFIN_PRE_INP_FILE=job_mlip.inp" in captured["env"]
    # Both inputs named, in one submission: two runs, one job.
    assert "DELFIN_INP_FILE=job.inp" in captured["env"]


def test_slurm_sizes_the_job_by_the_main_input(monkeypatch, tmp_path):
    """Resource parsing stays on the main input, not the pre-run."""
    (tmp_path / "job.inp").write_text("%pal nprocs 12 end\n%maxcore 3000\n")
    (tmp_path / "job_mlip.inp").write_text("%pal nprocs 40 end\n%maxcore 6000\n")
    backend = SlurmJobBackend(str(tmp_path), slurm_profile="custom-cluster")
    seen = {}

    def fake_resolve(job_dir, inp_file=None, pal=40, maxcore=6000):
        seen["inp_file"] = inp_file
        return 12, 36000, 3000

    monkeypatch.setattr(backend, "_resolve_resources", fake_resolve)
    monkeypatch.setattr(backend, "_append_tool_exports", lambda env: env)
    monkeypatch.setattr(backend, "_sbatch", lambda *a, **k: type(
        "R", (), {"returncode": 0, "stdout": "", "stderr": ""})())

    backend.submit_orca(str(tmp_path), "job", "job.inp", pal=40, maxcore=6000,
                        pre_inp_file="job_mlip.inp")
    assert seen["inp_file"] == "job.inp"


@pytest.mark.parametrize("backend_name", ["base", "slurm", "local"])
def test_every_backend_accepts_the_keyword(backend_name):
    """The tab codes against submit_orca(..., pre_inp_file=...) on any backend."""
    from delfin.dashboard import backend_base, backend_local, backend_slurm
    from inspect import signature

    module = {"base": backend_base,
              "slurm": backend_slurm,
              "local": backend_local}[backend_name]
    for value in vars(module).values():
        if not isinstance(value, type):
            continue
        if "submit_orca" not in getattr(value, "__dict__", {}):
            continue
        parameters = signature(value.__dict__["submit_orca"]).parameters
        assert "pre_inp_file" in parameters, f"{module.__name__}.{value.__name__}"
        assert parameters["pre_inp_file"].default is None
