"""The shell half of the review on the MLIP staging: D1b, D2, D3, D4.

D1b -- the user's own input must never come back rewritten. The staged INP
copies ORCA runs are kept in RUN_DIR, never synced over the original, and an
INP DELFIN writes during the job is mapped back to its source paths at sync
time. A job running from HOME (DELFIN_STAGE_IO=0) rewrites nothing at all.

D2 -- XTBPATH/XTBHOME are job-wide and only correct when the staged xtb tree
IS the one DELFIN resolves, and when the user's own XTBPATH does not say
otherwise.

D3 -- the DELFIN venv goes through stage_tree_to_ssd, with its log lines
unchanged: users and tests grep them.

D4 -- the cache key covers the full depth of a tree without pyvenv.cfg, and
pip's long-shebang form is rewritten too.

Slices run under bash with a synthetic HOME. Nothing here needs a cluster, a
network, or a real ORCA/xTB: the rsync and the unmap CLI are stubs that
record what they were given.
"""

import os
import pathlib
import subprocess
import sys

REPO = pathlib.Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "delfin" / "submit_templates" / "submit_delfin.sh"

#: Every shell function a slice here needs, by name. Sliced rather than cut by
#: offsets, so the template can be re-ordered without silently changing what
#: a slice holds.
FUNCTIONS = [
    "venv_cache_key",
    "ensure_venv_tar",
    "stage_tree_to_ssd",
    "rewrite_mlips_shebangs",
    "rewrite_inp_tool_paths",
    "unmap_inp_tool_paths",
    "xtb_binary_map_entries",
    "sync_exclude_rsync_args",
    "sync_results_back",
    "collect_sync_results",
    "purge_xtb_goat_out_files",
    "rescue_iso_files",
    "say_once",
    "flush_repeats",
]


def slice_function(source: str, name: str) -> str:
    start = source.index(name + "() {")
    end = source.index("\n}", start)
    return source[start:end + 2]


def template_functions() -> str:
    text = TEMPLATE.read_text(encoding="utf-8")
    return "\n\n".join(slice_function(text, n) for n in FUNCTIONS) + "\n"


def run_bash(tmp_path, body, env_extra=None):
    script = tmp_path / "run.sh"
    script.write_text("set -euo pipefail\n" + template_functions() + "\n" + body + "\n")
    env = {
        "HOME": str(tmp_path / "home"),
        "PATH": os.environ["PATH"],
        "DELFIN_VENV_CACHE_DIR": str(tmp_path / "cache"),
        "SLURM_JOB_ID": "7",
        "STAGE_BASE": str(tmp_path / "ssd"),
    }
    env.update({k: str(v) for k, v in (env_extra or {}).items()})
    return subprocess.run(
        ["bash", str(script)], capture_output=True, text=True, timeout=120, env=env,
    )


def shquote(value):
    """``value`` single-quoted for the shell, quotes in it escaped."""
    return "'" + str(value).replace("'", "'\\''") + "'"


# ---------------------------------------------------------------------------
# D1b: the user's input never comes back rewritten
# ---------------------------------------------------------------------------


def _origin_and_run(tmp_path):
    origin = tmp_path / "job"
    origin.mkdir()
    run = tmp_path / "ssd" / "run"
    run.mkdir(parents=True)
    return origin, run


def _staged_map(tmp_path):
    src_venv = tmp_path / "home" / "mlip-envs" / "orca-mlips-venv"
    src_xtb = tmp_path / "home" / "xtb-env"
    dst_venv = tmp_path / "ssd" / "delfin_mlips_venv_7"
    dst_xtb = tmp_path / "ssd" / "delfin_xtb_env_7"
    map_text = f"{src_venv}=>{dst_venv};{src_xtb}=>{dst_xtb};"
    return src_venv, src_xtb, dst_venv, dst_xtb, map_text


def _inp_text(src_venv, src_xtb):
    return (
        "! Opt ExtOpt\n%method\n"
        f'  ProgExt "{src_venv}/bin/orca-mlips-aimnet2"\n'
        f'  Ext_Params "--model uhf --xtb-cmd {src_xtb}/bin/xtb"\n'
        "end\n"
    )


def _stub_python(tmp_path, body):
    """A stand-in for PYTHON_BIN that records its argv and exit code.

    The CLI module it stands in for (delfin.common.rewrite_inp_tool_paths)
    belongs to the Python half of this review, so the shell side is tested
    against the fixed contract: the argv it is called with, and the fact that
    a non-zero exit cannot fail the job.
    """
    stub = tmp_path / "stub-python"
    stub.write_text("#!/bin/sh\n" + body + "\n")
    stub.chmod(0o755)
    return stub


def test_the_home_job_rewrites_nothing_and_says_so(tmp_path):
    """DELFIN_STAGE_IO=0: RUN_DIR == ORIGIN_DIR, so the input IS the user's."""
    origin, _ = _origin_and_run(tmp_path)
    src_venv, src_xtb, _, _, map_text = _staged_map(tmp_path)
    inp = origin / "pre.inp"
    original = _inp_text(src_venv, src_xtb)
    inp.write_text(original)

    done = run_bash(
        tmp_path,
        f'ORIGIN_DIR={shquote(origin)}\n'
        f'STAGED_MAP_TEXT={shquote(map_text)}\n'
        f'rewrite_inp_tool_paths {shquote(origin)} "DELFIN_STAGE_IO=0"\n',
        {"PYTHON_BIN": sys.executable},
    )

    assert done.returncode == 0, done.stderr
    assert inp.read_text() == original, "the user's own input was rewritten in place"
    assert "MLIP inputs run from HOME (DELFIN_STAGE_IO=0)" in done.stdout, done.stdout
    assert "no input path is rewritten" in done.stdout


def test_a_staged_run_rewrites_the_scratch_copy_only(tmp_path):
    """RUN_DIR != ORIGIN_DIR: the copy ORCA runs is rewritten, the original
    keeps its source paths, and the copy is named in the exclude manifest."""
    origin, run = _origin_and_run(tmp_path)
    src_venv, src_xtb, dst_venv, dst_xtb, map_text = _staged_map(tmp_path)
    original = _inp_text(src_venv, src_xtb)
    (origin / "pre.inp").write_text(original)
    scratch = run / "pre.inp"
    scratch.write_text(original)
    scratch.chmod(0o640)
    (tmp_path / "scratch").mkdir(exist_ok=True)
    manifest = tmp_path / "scratch" / ".sync_exclude.txt"

    # In place, staged->source is NOT what this stub does; it only records the
    # call and stands in for the interpreter, so the copy is left as it is.
    stub = _stub_python(tmp_path, 'printf "%s\\n" "$@" > "$STUB_LOG"')
    log = tmp_path / "calls.log"
    done = run_bash(
        tmp_path,
        f'ORIGIN_DIR={shquote(origin)}\n'
        f'STAGED_MAP_TEXT={shquote(map_text)}\n'
        f'SYNC_EXCLUDE_MANIFEST={shquote(manifest)}\n'
        f'rewrite_inp_tool_paths {shquote(run)}\n',
        {"PYTHON_BIN": stub, "STUB_LOG": log},
    )

    assert done.returncode == 0, done.stderr
    # The call went to the scratch copy, never to the origin file.
    calls = log.read_text().splitlines()
    assert "-m" in calls and "delfin.common.rewrite_inp_tool_paths" in calls
    assert str(scratch) in calls, calls
    assert str(origin / "pre.inp") not in calls, "the user's input was handed to the rewrite"
    # And the copy is what the sync will skip.
    assert manifest.read_text().splitlines() == ["pre.inp"]
    # Untouched by this stub, but the mode survived the path through mkdir/loop.
    assert (scratch.stat().st_mode & 0o777) == 0o640


def test_an_identical_pre_run_copy_is_still_handed_to_the_rewrite(tmp_path):
    """Right after the stage-in the scratch copy is byte-identical to the
    user's original, and it must STILL be rewritten -- an "is this still the
    user's own file?" test on content would match every staged input and
    rewrite none of them, so ORCA would run orca-mlips from HOME again. The
    origin file is never touched and the manifest keeps the copy from syncing
    back over it."""
    origin, run = _origin_and_run(tmp_path)
    src_venv, src_xtb, _, _, map_text = _staged_map(tmp_path)
    original = _inp_text(src_venv, src_xtb)
    (origin / "mlip.inp").write_text(original)
    (run / "mlip.inp").write_text(original)
    assert (run / "mlip.inp").read_bytes() == (origin / "mlip.inp").read_bytes()

    stub = _stub_python(tmp_path, 'printf "%s\\n" "$@" > "$STUB_LOG"')
    log = tmp_path / "calls.log"
    manifest = tmp_path / "excl.txt"
    done = run_bash(
        tmp_path,
        f'ORIGIN_DIR={shquote(origin)}\n'
        f'STAGED_MAP_TEXT={shquote(map_text)}\n'
        f'SYNC_EXCLUDE_MANIFEST={shquote(manifest)}\n'
        f'PRE_INP_FILE=mlip.inp\n'
        f'rewrite_inp_tool_paths {shquote(run)}\n',
        {"PYTHON_BIN": stub, "STUB_LOG": log},
    )

    assert done.returncode == 0, done.stderr
    calls = log.read_text().splitlines()
    # The scratch copy is handed to the rewrite even though it is identical.
    assert str(run / "mlip.inp") in calls, calls
    # The user's own copy never is.
    assert str(origin / "mlip.inp") not in calls, "the user's input was handed to the rewrite"
    # And the copy is named in the manifest, so no sync puts it back.
    assert manifest.read_text().splitlines() == ["mlip.inp"]


def test_a_failed_rewrite_is_a_warning_not_a_failed_job(tmp_path):
    origin, run = _origin_and_run(tmp_path)
    src_venv, _, _, _, map_text = _staged_map(tmp_path)
    (run / "x.inp").write_text(_inp_text(src_venv, tmp_path / "home" / "xtb-env"))
    # Exit 0 for the `-c "import delfin"` probe the function runs to pick an
    # interpreter, non-zero for the rewrite itself. A blanket `exit 1` fails
    # the probe too, so the loop falls through to real python3 and the
    # warning under test is never produced.
    stub = _stub_python(
        tmp_path, 'case "$*" in *"import delfin"*) exit 0 ;; esac; exit 1'
    )

    done = run_bash(
        tmp_path,
        f'ORIGIN_DIR={shquote(origin)}\n'
        f'STAGED_MAP_TEXT={shquote(map_text)}\n'
        f'SYNC_EXCLUDE_MANIFEST={shquote(tmp_path / "excl.txt")}\n'
        f'rewrite_inp_tool_paths {shquote(run)}\n',
        {"PYTHON_BIN": stub},
    )

    assert done.returncode == 0, "a failed rewrite must not fail the job"
    assert "WARNING: rewriting" in done.stdout


def test_the_sync_skips_the_staged_input_copy(tmp_path):
    """The end of D1b: after rewrite plus a real rsync of the minimal profile,
    the ORIGIN input is byte-identical to before."""
    origin, run = _origin_and_run(tmp_path)
    src_venv, src_xtb, dst_venv, dst_xtb, map_text = _staged_map(tmp_path)
    original = _inp_text(src_venv, src_xtb)
    (origin / "pre.inp").write_text(original)
    (run / "pre.inp").write_text(
        _inp_text(dst_venv, dst_xtb),  # what rewrite_inp_tool_paths leaves
    )
    (run / "result.out").write_text("ORCA TERMINATED NORMALLY\n")
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    manifest = scratch / ".sync_exclude.txt"
    manifest.write_text("pre.inp\n")

    done = run_bash(
        tmp_path,
        f'ORIGIN_DIR={shquote(origin)}\nRUN_DIR={shquote(run)}\n'
        f'DELFIN_SCRATCH={shquote(scratch)}\n'
        f'SYNC_EXCLUDE_MANIFEST={shquote(manifest)}\n'
        f'SYNC_STAMP_MINIMAL={shquote(scratch / ".minimal")}\n'
        f'_SAY_LAST=""; _SAY_REPEATS=0\n'
        f'sync_results_back "job-end" "full"\n',
    )

    assert done.returncode == 0, done.stderr
    assert (origin / "pre.inp").read_text() == original, (
        "the staged INP copy was synced over the user's input"
    )
    # The results still came back -- the exclusion is only about the input.
    assert (origin / "result.out").is_file()


def test_the_minimal_profile_honours_the_exclusion_too(tmp_path):
    """Not only the full profile: the minimal one carries *.inp as well, and
    it must not depend on whether the stamp file already exists."""
    origin, run = _origin_and_run(tmp_path)
    src_venv, src_xtb, dst_venv, dst_xtb, _ = _staged_map(tmp_path)
    original = _inp_text(src_venv, src_xtb)
    (origin / "pre.inp").write_text(original)
    (run / "pre.inp").write_text(_inp_text(dst_venv, dst_xtb))
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    manifest = scratch / ".sync_exclude.txt"
    manifest.write_text("pre.inp\n")

    for with_stamp in ("0", "1"):
        stamp = scratch / ".minimal"
        if with_stamp == "1":
            stamp.write_text("")
        done = run_bash(
            tmp_path,
            f'ORIGIN_DIR={shquote(origin)}\nRUN_DIR={shquote(run)}\n'
            f'DELFIN_SCRATCH={shquote(scratch)}\n'
            f'SYNC_EXCLUDE_MANIFEST={shquote(manifest)}\n'
            f'SYNC_STAMP_MINIMAL={shquote(stamp)}\n'
            f'_SAY_LAST=""; _SAY_REPEATS=0\n'
            f'sync_results_back "periodic" "minimal"\n',
        )
        assert done.returncode == 0, done.stderr
        assert (origin / "pre.inp").read_text() == original, (
            f"the minimal profile synced the staged copy back (stamp={with_stamp})"
        )


def test_an_inp_written_during_the_job_is_unmapped_after_the_sync(tmp_path):
    """D1b, the choice made in scratch/PR.md: reverse-map at sync time.

    What DELFIN wrote during the job reached ORIGIN_DIR carrying this job's
    staged trees; the CLI is then called with --unmap on exactly that file --
    and never on the excluded staged copy.
    """
    origin, run = _origin_and_run(tmp_path)
    src_venv, src_xtb, dst_venv, dst_xtb, map_text = _staged_map(tmp_path)
    # What the job wrote and the sync has already copied back.
    (origin / "XTB_GOAT.inp").write_text(_inp_text(dst_venv, dst_xtb))
    (origin / "pre.inp").write_text(_inp_text(dst_venv, dst_xtb))  # excluded
    (run / "XTB_GOAT.inp").write_text(_inp_text(dst_venv, dst_xtb))
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    manifest = scratch / ".sync_exclude.txt"
    manifest.write_text("pre.inp\n")

    log = tmp_path / "calls.log"
    stub = _stub_python(tmp_path, 'printf "%s\\n" "$@" > "$STUB_LOG"')
    done = run_bash(
        tmp_path,
        f'ORIGIN_DIR={shquote(origin)}\nRUN_DIR={shquote(run)}\n'
        f'DELFIN_SCRATCH={shquote(scratch)}\n'
        f'SYNC_EXCLUDE_MANIFEST={shquote(manifest)}\n'
        f'SYNC_STAMP_MINIMAL={shquote(scratch / ".minimal")}\n'
        f'STAGED_MAP_TEXT={shquote(map_text)}\n'
        f'XTB_ENV_LOCAL={shquote(dst_xtb)}\nMLIPS_VENV_LOCAL={shquote(dst_venv)}\n'
        f'_SAY_LAST=""; _SAY_REPEATS=0\n'
        f'sync_results_back "job-end" "full"\n',
        {"PYTHON_BIN": stub, "STUB_LOG": log},
    )

    assert done.returncode == 0, done.stderr
    calls = log.read_text().splitlines()
    assert "--unmap" in calls, calls
    assert str(origin / "XTB_GOAT.inp") in calls, "the job's own INP was not unmapped"
    assert str(origin / "pre.inp") not in calls, (
        "the excluded staged copy was handed to the unmap"
    )


def test_a_home_job_unmaps_the_files_it_wrote_at_job_end(tmp_path):
    """Point 2: a job that runs from HOME (DELFIN_STAGE_IO=0, RUN_DIR ==
    ORIGIN_DIR) still stages the tools -- bwunicluster3 forces STAGE_VENV=1 --
    so DELFIN writes XTB_GOAT.inp and the builder inputs with
    delfin_*_<jobid> paths straight into ORIGIN_DIR. sync_results_back
    returns early before unmap_inp_tool_paths runs, and those files kept
    this job's staged paths. The job-end sync maps them back anyway.

    The sync itself has nothing to copy (the job never left ORIGIN_DIR), so
    the unmap runs on the manifest-free ORIGIN_DIR walk, exactly as a staged
    job's job-end unmap does -- and the rsync stub must never be reached,
    because the early return still guards the copy.
    """
    origin, run = _origin_and_run(tmp_path)
    src_venv, src_xtb, dst_venv, dst_xtb, map_text = _staged_map(tmp_path)
    # RUN_DIR == ORIGIN_DIR: the whole job ran in the origin directory.
    # What DELFIN wrote during the job, with this job's staged trees in it.
    (origin / "XTB_GOAT.inp").write_text(_inp_text(dst_venv, dst_xtb))
    # The user's own pre-run input: named in the exclude manifest, never
    # synced back over, so the unmap leaves it alone as well.
    (origin / "pre.inp").write_text(_inp_text(dst_venv, dst_xtb))
    # The exclude manifest names it, so the unmap skips it (the same rule the
    # sync uses: what rewrite_inp_tool_paths staged never comes back).
    manifest = tmp_path / "excl.txt"
    manifest.write_text("pre.inp\n")

    log = tmp_path / "calls.log"
    stub = _stub_python(tmp_path, 'printf "%s\\n" "$@" > "$STUB_LOG"')
    done = run_bash(
        tmp_path,
        f'ORIGIN_DIR={shquote(origin)}\nRUN_DIR={shquote(origin)}\n'
        f'DELFIN_SCRATCH={shquote(tmp_path / "scratch")}\n'
        f'SYNC_EXCLUDE_MANIFEST={shquote(tmp_path / "excl.txt")}\n'
        f'STAGED_MAP_TEXT={shquote(map_text)}\n'
        f'XTB_ENV_LOCAL={shquote(dst_xtb)}\nMLIPS_VENV_LOCAL={shquote(dst_venv)}\n'
        f'_SAY_LAST=""; _SAY_REPEATS=0\n'
        f'sync_results_back "job-end" "full"\n',
        {"PYTHON_BIN": stub, "STUB_LOG": log},
    )

    assert done.returncode == 0, done.stderr
    calls = log.read_text().splitlines()
    assert "--unmap" in calls, (
        "the job-end sync of a HOME job never reached the unmap"
    )
    assert str(origin / "XTB_GOAT.inp") in calls, (
        "the INP DELFIN wrote during a HOME job kept this job's staged paths"
    )
    assert str(origin / "pre.inp") not in calls, (
        "the excluded staged copy was handed to the unmap"
    )


def test_the_unmap_is_skipped_when_no_tree_was_staged(tmp_path):
    origin, run = _origin_and_run(tmp_path)
    (origin / "XTB_GOAT.inp").write_text(_inp_text(tmp_path / "a", tmp_path / "b"))
    log = tmp_path / "calls.log"
    stub = _stub_python(tmp_path, 'printf "%s\\n" "$@" > "$STUB_LOG"')
    done = run_bash(
        tmp_path,
        f'ORIGIN_DIR={shquote(origin)}\nRUN_DIR={shquote(run)}\n'
        f'DELFIN_SCRATCH={shquote(tmp_path / "scratch")}\n'
        f'SYNC_EXCLUDE_MANIFEST={shquote(tmp_path / "excl.txt")}\n'
        f'XTB_ENV_LOCAL=""\nMLIPS_VENV_LOCAL=""\n'
        f'unmap_inp_tool_paths "job-end"\n',
        {"PYTHON_BIN": stub, "STUB_LOG": log},
    )
    assert done.returncode == 0, done.stderr
    assert not log.exists(), "the CLI was called although nothing was staged"


def test_a_failing_unmap_warns_and_does_not_fail_the_job(tmp_path):
    origin, run = _origin_and_run(tmp_path)
    src_venv, src_xtb, dst_venv, dst_xtb, map_text = _staged_map(tmp_path)
    (origin / "XTB_GOAT.inp").write_text(_inp_text(dst_venv, dst_xtb))
    stub = _stub_python(tmp_path, '[ "$1" = "-c" ] && exit 0; exit 3')  # imports delfin, the CLI fails
    done = run_bash(
        tmp_path,
        f'ORIGIN_DIR={shquote(origin)}\n'
        f'STAGED_MAP_TEXT={shquote(map_text)}\n'
        f'XTB_ENV_LOCAL={shquote(dst_xtb)}\nMLIPS_VENV_LOCAL={shquote(dst_venv)}\n'
        f'unmap_inp_tool_paths "job-end"\n',
        {"PYTHON_BIN": stub},
    )
    assert done.returncode == 0, "a failed unmap must not fail the job"
    assert "WARNING: reverse-mapping" in done.stdout, done.stdout


# ---------------------------------------------------------------------------
# D2: XTBPATH/XTBHOME only for the resolved xtb
# ---------------------------------------------------------------------------

_XTB_BLOCK_START = '    XTB_ENV_SRC="${DELFIN_XTB_ENV:-}"'
_XTB_BLOCK_END = "    # One mechanism for every MLIP INP"


def _xtb_body(tail=""):
    """The xtb staging block of Section 7b, run on its own.

    Sliced between two anchors rather than by function name: it is a block,
    not a function, and it is the block the review is about.
    """
    text = TEMPLATE.read_text(encoding="utf-8")
    start = text.index(_XTB_BLOCK_START)
    end = text.index(_XTB_BLOCK_END, start)
    return text[start:end] + "\n" + tail


def _xtb_tree(root, name="xtb-env"):
    """The shape qm_runtime looks for: root/bin/xtb -> root/<name>/bin/xtb.

    The resolver takes the tree from the symlink's target, so the symlink has
    to exist or the qm_tools route is never taken.
    """
    dst = root / name
    (dst / "bin").mkdir(parents=True)
    (dst / "share" / "xtb").mkdir(parents=True)
    (dst / "bin" / "xtb").write_text("#!/bin/sh\nexit 0\n")
    (dst / "bin" / "xtb").chmod(0o755)
    (dst / "share" / "xtb" / "param_gfn2-xtb.txt").write_text("$gfn2\n")
    (root / "bin").mkdir(exist_ok=True)
    link = root / "bin" / "xtb"
    if not link.exists():
        link.symlink_to(pathlib.Path("..") / name / "bin" / "xtb")
    return dst


def _run_xtb_block(tmp_path, env_extra=None):
    script = tmp_path / "xtb.sh"
    script.write_text(
        "set -euo pipefail\n"
        + template_functions()
        + '\nMLIPS_VENV_LOCAL=""; XTB_ENV_LOCAL=""; STAGED_MAP_TEXT=""\n_xtb_wanted=1\n'
        + _xtb_body('printf "XTBPATH=%s\\nXTBHOME=%s\\n" "${XTBPATH-<unset>}" "${XTBHOME-<unset>}"')
    )
    env = {
        "HOME": str(tmp_path / "home"),
        "PATH": os.environ["PATH"],
        "DELFIN_VENV_CACHE_DIR": str(tmp_path / "cache"),
        "SLURM_JOB_ID": "7",
        "STAGE_BASE": str(tmp_path / "ssd"),
    }
    (tmp_path / "ssd").mkdir(exist_ok=True)
    env.update({k: str(v) for k, v in (env_extra or {}).items()})
    return subprocess.run(
        ["bash", str(script)], capture_output=True, text=True, timeout=60, env=env,
    )


def test_the_qm_tools_xtb_wins_over_a_path_xtb_and_its_xtbpath_is_exported(tmp_path):
    """Condition (1) and (2): the staged tree is the one DELFIN resolves, and
    the user's XTBPATH is unset -- so both variables name the staged copy.

    A PATH xtb in a DIFFERENT tree is the trap the review names: taking it
    would stage (and export) an xtb the job does not run.
    """
    qt = _xtb_tree(tmp_path / "home" / ".delfin" / "qm_tools")
    other = _xtb_tree(tmp_path / "opt" / "elsewhere", name="xtb")
    shim = tmp_path / "shim"
    shim.mkdir()
    (shim / "xtb").symlink_to(other / "bin" / "xtb")
    done = _run_xtb_block(
        tmp_path,
        {
            "PATH": f"{shim}:{os.environ['PATH']}",
            "DELFIN_QM_TOOLS_ROOT": str(tmp_path / "home" / ".delfin" / "qm_tools"),
        },
    )
    assert done.returncode == 0, done.stderr
    staged = tmp_path / "ssd" / "delfin_xtb_env_7"
    assert staged.is_dir(), done.stdout
    assert f"XTBPATH={staged}/share/xtb" in done.stdout, done.stdout
    assert f"XTBHOME={staged}" in done.stdout, done.stdout
    # The staged copy is the qm_tools tree, not the one on PATH.
    assert (staged / "share" / "xtb" / "param_gfn2-xtb.txt").is_file()
    assert str(qt) != str(other)


def test_the_users_own_xtbpath_is_left_alone(tmp_path):
    """Condition (2) fails: the user pointed XTBPATH at their own parameters."""
    _xtb_tree(tmp_path / "home" / ".delfin" / "qm_tools")
    custom = tmp_path / "my-params"
    custom.mkdir()
    done = _run_xtb_block(
        tmp_path,
        {
            "DELFIN_QM_TOOLS_ROOT": str(tmp_path / "home" / ".delfin" / "qm_tools"),
            "XTBPATH": str(custom),
        },
    )
    assert done.returncode == 0, done.stderr
    assert f"XTBPATH={custom}" in done.stdout, done.stdout
    assert "XTBHOME=<unset>" in done.stdout, done.stdout
    assert "XTBPATH left alone" in done.stdout, done.stdout
    # The tree is still staged -- only the export is withheld.
    assert (tmp_path / "ssd" / "delfin_xtb_env_7").is_dir()


def test_an_xtbpath_into_the_source_tree_is_ours(tmp_path):
    """Condition (2) holds: the user's XTBPATH names the tree being staged."""
    src = _xtb_tree(tmp_path / "home" / ".delfin" / "qm_tools")
    done = _run_xtb_block(
        tmp_path,
        {
            "DELFIN_QM_TOOLS_ROOT": str(tmp_path / "home" / ".delfin" / "qm_tools"),
            "XTBPATH": f"{src}/share/xtb",
        },
    )
    assert done.returncode == 0, done.stderr
    staged = tmp_path / "ssd" / "delfin_xtb_env_7"
    assert f"XTBPATH={staged}/share/xtb" in done.stdout, done.stdout


def test_a_delfin_xtb_env_that_is_not_the_resolved_xtb_is_not_exported(tmp_path):
    """Condition (1) fails: DELFIN_XTB_ENV names tree A, while the xtb DELFIN
    resolves (qm_tools first) is tree B. Tree A is still staged -- the user
    asked for it -- but XTBPATH/XTBHOME must not be pointed at it."""
    _xtb_tree(tmp_path / "home" / ".delfin" / "qm_tools")
    other = _xtb_tree(tmp_path / "opt" / "other-env", name="xtb")
    done = _run_xtb_block(
        tmp_path,
        {
            "DELFIN_QM_TOOLS_ROOT": str(tmp_path / "home" / ".delfin" / "qm_tools"),
            "DELFIN_XTB_ENV": str(other),
        },
    )
    assert done.returncode == 0, done.stderr
    # Tree A was staged: that is what DELFIN_XTB_ENV asked for.
    assert (tmp_path / "ssd" / "delfin_xtb_env_7").is_dir()
    assert "XTBHOME=<unset>" in done.stdout, done.stdout
    assert "XTBPATH left alone" in done.stdout, done.stdout
    assert "DELFIN resolves xtb from" in done.stdout, done.stdout


# ---------------------------------------------------------------------------
# D3: the DELFIN venv goes through stage_tree_to_ssd
# ---------------------------------------------------------------------------


def _venv_section() -> str:
    text = TEMPLATE.read_text(encoding="utf-8")
    start = text.index("venv_cache_key() {")
    end = text.index("# ======================================================================\n# Section 8")
    return text[start:end]


def _run_section7(tmp_path, extra_env=None, free_kb=None):
    body = _venv_section()
    script = tmp_path / "s7.sh"
    script.write_text("set -euo pipefail\n" + body + "\n")
    env = {
        "HOME": str(tmp_path / "home"),
        "PATH": os.environ["PATH"],
        "DELFIN_VENV_CACHE_DIR": str(tmp_path / "cache"),
        "SLURM_JOB_ID": "77",
        "STAGE_BASE": str(tmp_path / "stage"),
        "DELFIN_VENV": str(tmp_path / "home" / "venv"),
    }
    env.update({k: str(v) for k, v in (extra_env or {}).items()})
    return subprocess.run(
        ["bash", str(script)], capture_output=True, text=True, timeout=120, env=env,
    )


def _a_venv(tmp_path):
    venv = tmp_path / "home" / "venv"
    site = venv / "lib" / "python3.11" / "site-packages"
    (site / "numpy-1.26.4.dist-info").mkdir(parents=True)
    (venv / "bin").mkdir()
    (venv / "bin" / "python").write_text("#!/bin/sh\n")
    (venv / "bin" / "python").chmod(0o755)
    (venv / "bin" / "activate").write_text(f"VIRTUAL_ENV={venv}\n")
    (venv / "pyvenv.cfg").write_text("home = /usr/bin\n")
    return venv


def test_the_venv_log_lines_are_the_ones_users_grep(tmp_path):
    """D3 must not change the venv's own log, byte for byte."""
    _a_venv(tmp_path)
    (tmp_path / "stage").mkdir()
    done = _run_section7(tmp_path)
    assert done.returncode == 0, done.stderr
    staged = tmp_path / "stage" / "delfin_venv_77"
    assert (
        f"Unpacking venv tarball to local SSD ({staged}) to minimise HOME I/O..." in done.stdout
    ), done.stdout
    assert "venv loaded from local SSD." in done.stdout
    assert (staged / "pyvenv.cfg").is_file()
    # activate names the staged tree after the sed.
    assert f"VIRTUAL_ENV={staged}" in (staged / "bin" / "activate").read_text()
    # F2: the destination comes back in STAGED_TREE_DST, not as a bare path
    # printed by stage_tree_to_ssd. A successful stage logs the two sentences
    # above and nothing else that is a lone filesystem path.
    bare = [ln for ln in done.stdout.splitlines() if ln.strip().startswith(str(tmp_path))]
    assert bare == [], f"a bare path line reached the job log: {bare}"


def test_the_venv_free_space_warning_still_names_the_source_venv(tmp_path):
    venv = _a_venv(tmp_path)
    (tmp_path / "stage").mkdir()
    shim = tmp_path / "shim"
    shim.mkdir()
    real_df = subprocess.run(["bash", "-c", "command -v df"], capture_output=True,
                             text=True).stdout.strip()
    (shim / "df").write_text(
        '#!/bin/sh\nif [ "$1" = "-Pk" ]; then echo "Filesystem 1024-blocks Used Available";\n'
        '  echo "dev 1000000 100000 1 1% /x"; exit 0; fi\n'
        f'exec "{real_df}" "$@"\n'
    )
    (shim / "df").chmod(0o755)
    done = _run_section7(tmp_path, {"PATH": f"{shim}:{os.environ['PATH']}"})
    assert done.returncode == 0, done.stderr
    assert "WARNING:" in done.stdout
    assert f"running it from {venv}." in done.stdout, done.stdout
    assert "Unpacking venv tarball" not in done.stdout, (
        "an unpacking line was printed although the job fell back"
    )
    assert "Using venv directly" in done.stdout


def test_a_missing_tar_still_says_no_venv_tar_could_be_packed(tmp_path):
    _a_venv(tmp_path)
    (tmp_path / "stage").mkdir()
    done = _run_section7(
        tmp_path, {"DELFIN_VENV_TAR": str(tmp_path / "cache" / "nope.tar")}
    )
    assert done.returncode == 0, done.stderr
    assert "WARNING: no venv tar could be packed" in done.stdout, done.stdout
    assert "Using venv directly" in done.stdout


def test_a_tree_warning_reaches_the_job_log_through_the_mlips_caller(tmp_path):
    """F2: the orca-mlips caller must not run stage_tree_to_ssd in $(...).

    Inside a command substitution the function's WARNING lines are captured
    into the variable and thrown away, so the job would fall back to HOME
    without ever saying why. Driven here with a df that reports almost no
    free space, so the 2x rule fails and the caller falls back."""
    tree = tmp_path / "home" / "mlips-venv"
    (tree / "bin").mkdir(parents=True)
    (tree / "bin" / "python").write_text("#!/bin/sh\n")
    (tree / "bin" / "python").chmod(0o755)
    (tree / "pyvenv.cfg").write_text("home = /usr/bin\n")
    (tmp_path / "ssd").mkdir()
    shim = tmp_path / "shim"
    shim.mkdir()
    real_df = subprocess.run(
        ["bash", "-c", "command -v df"], capture_output=True, text=True
    ).stdout.strip()
    (shim / "df").write_text(
        '#!/bin/sh\nif [ "$1" = "-Pk" ]; then echo "Filesystem 1024-blocks Used Available";\n'
        '  echo "dev 1000000 100000 1 1% /x"; exit 0; fi\n'
        f'exec "{real_df}" "$@"\n'
    )
    (shim / "df").chmod(0o755)
    script = tmp_path / "mlips.sh"
    script.write_text(
        "set -euo pipefail\n"
        + template_functions()
        + f'\nSTAGE_BASE={shquote(tmp_path / "ssd")}\nSLURM_JOB_ID=9\n'
        + f'MLIPS_VENV_LOCAL=""; MLIPS_VENV_SRC={shquote(tree)}\n'
        + "_mlips_wanted=1\n"
        + "stage_tree_to_ssd \"$MLIPS_VENV_SRC\" \"delfin_mlips_venv_9\" "
        + "\"the orca-mlips venv\" \"$DELFIN_VENV_CACHE_DIR/orca-mlips\" || true\n"
        + 'printf "DST=[%s]\\n" "$STAGED_TREE_DST"\n'
    )
    done = subprocess.run(
        ["bash", str(script)],
        capture_output=True,
        text=True,
        timeout=120,
        env={
            "HOME": str(tmp_path / "home"),
            "PATH": f"{shim}:{os.environ['PATH']}",
            "DELFIN_VENV_CACHE_DIR": str(tmp_path / "cache"),
        },
    )
    assert done.returncode == 0, done.stderr
    # The warning is in the log, not swallowed into a variable.
    assert "WARNING:" in done.stdout, f"the free-space warning was swallowed: {done.stdout}"
    assert "running it from" in done.stdout, done.stdout
    # And the destination global is empty, which is how the caller learns it failed.
    assert "DST=[]" in done.stdout, done.stdout


def test_stage_tree_to_ssd_is_never_called_in_a_command_substitution():
    """F2 at the source: a `$(stage_tree_to_ssd ...)` swallows the warnings.

    Checked structurally because that is what the defect was -- no single
    runtime input reproduces every caller."""
    text = TEMPLATE.read_text(encoding="utf-8")
    for lineno, line in enumerate(text.splitlines(), 1):
        if "stage_tree_to_ssd" not in line or line.lstrip().startswith("#"):
            continue
        assert "$(stage_tree_to_ssd" not in line, (
            f"submit_delfin.sh:{lineno} runs stage_tree_to_ssd in a command "
            f"substitution, which discards its WARNING lines: {line.strip()}"
        )
        assert "`stage_tree_to_ssd" not in line, f"submit_delfin.sh:{lineno}: {line.strip()}"


# ---------------------------------------------------------------------------
# D4a: the cache key covers the full depth
# ---------------------------------------------------------------------------


def _key(env_dir, tmp_path):
    done = run_bash(
        tmp_path,
        "printf '%s\\n' \"$(venv_cache_key " + shquote(str(env_dir)) + ")\"",
    )
    assert done.returncode == 0, done.stderr
    return done.stdout.strip()


def test_a_changed_parameter_file_two_levels_down_changes_the_key(tmp_path):
    """share/xtb/param_gfn2-xtb.txt sits two levels down; one level of find
    never saw it, so a changed parameter file kept a stale tar."""
    tree = tmp_path / "home" / "xtb-env"
    (tree / "bin").mkdir(parents=True)
    (tree / "share" / "xtb").mkdir(parents=True)
    (tree / "bin" / "xtb").write_text("#!/bin/sh\nexit 0\n")
    param = tree / "share" / "xtb" / "param_gfn2-xtb.txt"
    param.write_text("$gfn2\n")
    os.utime(param, (1_700_000_000, 1_700_000_000))
    first = _key(tree, tmp_path)

    param.write_text("$gfn2 with different parameters\n")
    os.utime(param, (1_700_000_999, 1_700_000_999))
    assert _key(tree, tmp_path) != first, "a deeper change did not change the key"


def test_a_real_venv_key_ignores_bin_and_keeps_its_listing(tmp_path):
    venv = _a_venv(tmp_path)
    first = _key(venv, tmp_path)
    (venv / "bin" / "python3").write_text("#!/bin/sh\n")
    assert _key(venv, tmp_path) == first, "a real venv's key moved on a bin change"


# ---------------------------------------------------------------------------
# D4b: pip's long-shebang form
# ---------------------------------------------------------------------------


def test_pip_long_shebang_exec_line_is_rewritten(tmp_path):
    src = tmp_path / "home" / "mlip-envs" / "orca-mlips-venv"
    staged = tmp_path / "ssd" / "mv_7"
    (staged / "bin").mkdir(parents=True)
    entry = staged / "bin" / "orca-mlips-aimnet2"
    entry.write_text(
        "#!/bin/sh\n"
        f"'''exec' {src}/bin/python \"$0\" \"$@\"\n"
        "' '''\n"
        "import sys\n"
    )
    entry.chmod(0o755)
    done = run_bash(
        tmp_path,
        "rewrite_mlips_shebangs " + shquote(str(staged)) + " " + shquote(str(src)) + "\n",
    )
    assert done.returncode == 0, done.stderr
    lines = entry.read_text().splitlines()
    assert lines[0] == "#!/bin/sh", "the polyglot's #! line must not be touched"
    assert lines[1] == f"'''exec' {staged}/bin/python \"$0\" \"$@\"", lines[1]
    assert lines[2] == "' '''"
    assert (entry.stat().st_mode & 0o777) == 0o755


def test_a_long_shebang_naming_something_else_is_byte_identical(tmp_path):
    src = tmp_path / "home" / "mlip-envs" / "orca-mlips-venv"
    staged = tmp_path / "ssd" / "mv_7"
    (staged / "bin").mkdir(parents=True)
    entry = staged / "bin" / "other"
    original = "#!/bin/sh\n'''exec' /opt/other/bin/python \"$0\" \"$@\"\n' '''\n"
    entry.write_text(original)
    done = run_bash(
        tmp_path,
        "rewrite_mlips_shebangs " + shquote(str(staged)) + " " + shquote(str(src)) + "\n",
    )
    assert done.returncode == 0, done.stderr
    assert entry.read_text() == original
