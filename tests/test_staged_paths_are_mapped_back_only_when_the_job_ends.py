"""N3: the unmap walk over ORIGIN_DIR runs at the job-ending syncs only.

A periodic sync copies results; running the full find over the whole job
dir after each one costs a walk per sync for files that are not final yet.
The job-ending syncs are where the job's inputs are final and get mapped
back -- the same rule the HOME path already follows (RUN_DIR == ORIGIN_DIR
returns early for every label but the job-ending ones).
"""

from test_mlip_review_shell_half import (  # noqa: F401  (harness reuse)
    _inp_text,
    _origin_and_run,
    _staged_map,
    _stub_python,
    run_bash,
    shquote,
)


def _job_dirs(tmp_path):
    origin, run = _origin_and_run(tmp_path)
    scratch = tmp_path / "scratch"
    scratch.mkdir(exist_ok=True)
    return origin, run, scratch


def test_periodic_sync_does_not_walk_origin_job_end_does(tmp_path):
    origin, run, scratch = _job_dirs(tmp_path)
    src_venv, src_xtb, dst_venv, dst_xtb, map_text = _staged_map(tmp_path)

    # An input in ORIGIN_DIR naming this job's staged trees -- written by the
    # job itself, not named in the exclude manifest. It is what the periodic
    # walk used to pick up as collateral.
    (origin / "XTB_GOAT.inp").write_text(_inp_text(dst_venv, dst_xtb))
    (run / "result.out").write_text("runlog\n")
    manifest = scratch / ".sync_exclude.txt"
    manifest.write_text("")

    stub = _stub_python(tmp_path, 'printf "%s\\n" "$@" > "$STUB_LOG"')
    log = tmp_path / "calls.log"
    common_env = {
        "PYTHON_BIN": stub,
        "STUB_LOG": log,
    }
    common_body = (
        f'ORIGIN_DIR={shquote(origin)}\nRUN_DIR={shquote(run)}\n'
        f'DELFIN_SCRATCH={shquote(scratch)}\n'
        f'SYNC_EXCLUDE_MANIFEST={shquote(manifest)}\n'
        f'SYNC_STAMP_MINIMAL={shquote(scratch / ".minimal")}\n'
        f'STAGED_MAP_TEXT={shquote(map_text)}\n'
        f'MLIPS_VENV_LOCAL={shquote(dst_venv)}\nXTB_ENV_LOCAL={shquote(dst_xtb)}\n'
        f'_SAY_LAST=""; _SAY_REPEATS=0\n'
    )

    periodic = run_bash(
        tmp_path,
        common_body + 'sync_results_back "periodic" "full"\n',
        common_env,
    )
    assert periodic.returncode == 0, periodic.stderr
    periodic_calls = log.read_text().splitlines() if log.exists() else []
    assert str(origin / "XTB_GOAT.inp") not in periodic_calls, (
        "the periodic sync walked ORIGIN_DIR and unmapped the job's input"
    )

    # The same sync at the job-ending label runs the unmap: the job's inputs
    # are final and get mapped back.
    job_end = run_bash(
        tmp_path,
        common_body + 'sync_results_back "job-end" "full"\n',
        common_env,
    )
    assert job_end.returncode == 0, job_end.stderr
    job_end_calls = log.read_text().splitlines()
    assert "--unmap" in job_end_calls, job_end_calls
    assert str(origin / "XTB_GOAT.inp") in job_end_calls, (
        "the job-ending sync did not map the job's input back"
    )
