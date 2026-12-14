"""The ``--unmap`` CLI the job script calls on the way back.

The shell member calls

    "$PYTHON_BIN" -m delfin.common.rewrite_inp_tool_paths --unmap FILE...

on files that were synced out of a job, so the user's copy names the source
trees again.  That contract is fixed: these tests pin exactly it, because the
caller cannot see inside and a silent change of behaviour is a user's input
coming back rewritten.
"""
import pathlib
import subprocess
import sys

from conftest import child_env

MAP_A = (
    "/src/mlip-envs/orca-mlips-venv=>/ssd/delfin_mlips_venv_111;"
    "/src/qm_tools/.mamba_env/xtb=>/ssd/delfin_xtb_env_111"
)

STAGED_INP = (
    "! Opt ExtOpt\n"
    "%method\n"
    '  ProgExt "/ssd/delfin_mlips_venv_111/bin/orca-mlips-aimnet2"\n'
    '  Ext_Params "--model x --xtb-cmd /ssd/delfin_xtb_env_111/bin/xtb --solvent water"\n'
    "end\n"
    "*xyz 0 1\nO 0 0 0\n*\n"
)

SOURCE_INP = (
    "! Opt ExtOpt\n"
    "%method\n"
    '  ProgExt "/src/mlip-envs/orca-mlips-venv/bin/orca-mlips-aimnet2"\n'
    '  Ext_Params "--model x --xtb-cmd /src/qm_tools/.mamba_env/xtb/bin/xtb --solvent water"\n'
    "end\n"
    "*xyz 0 1\nO 0 0 0\n*\n"
)


def _env(tmp_path):
    """The child's environment: ``child_env``'s private HOME plus the repo.

    The child is ``python -m delfin.common.rewrite_inp_tool_paths``, so it
    imports delfin and resolves the ``~/.delfin`` sinks at import time --
    outside the suite's in-memory redirect, which stops at the process
    boundary (see ``conftest.child_env``). Its own map is set by the caller.
    """
    env = child_env(tmp_path)
    env["PYTHONPATH"] = str(pathlib.Path(__file__).resolve().parents[1])
    return env


def _run(files, map_value, tmp_path):
    env = _env(tmp_path)
    env.pop("DELFIN_STAGED_PATH_MAP", None)
    if map_value is not None:
        env["DELFIN_STAGED_PATH_MAP"] = map_value
    return subprocess.run(
        [sys.executable, "-m", "delfin.common.rewrite_inp_tool_paths",
         "--unmap", *[str(f) for f in files]],
        capture_output=True, text=True, env=env, cwd=str(tmp_path),
    )


def test_a_staged_input_comes_back_as_its_source(tmp_path):
    inp = tmp_path / "water.inp"
    inp.write_text(STAGED_INP)

    result = _run([inp], MAP_A, tmp_path)

    assert result.returncode == 0, result.stderr
    assert inp.read_text() == SOURCE_INP, (
        "the user's input came back with a staged path in it; resubmitting it "
        "fails because the next job's map only knows the source tree"
    )


def test_several_files_and_one_missing_one(tmp_path):
    """The caller passes a glob's worth of candidates; a gap is not fatal."""
    first = tmp_path / "a.inp"
    first.write_text(STAGED_INP)
    second = tmp_path / "b.inp"
    second.write_text(STAGED_INP)
    gone = tmp_path / "gone.inp"

    result = _run([first, gone, second], MAP_A, tmp_path)

    assert result.returncode == 0, result.stderr
    assert first.read_text() == SOURCE_INP
    assert second.read_text() == SOURCE_INP
    assert result.stderr.count("gone.inp") == 1, (
        "the missing file must be named once on stderr, not silently dropped"
    )


def test_a_file_without_a_staged_path_is_not_written(tmp_path):
    """Byte-identical AND mtime-identical: a pointless write reruns a job."""
    inp = tmp_path / "plain.inp"
    inp.write_text(SOURCE_INP)
    before_bytes = inp.read_bytes()
    before_mtime = inp.stat().st_mtime_ns

    result = _run([inp], MAP_A, tmp_path)

    assert result.returncode == 0, result.stderr
    assert inp.read_bytes() == before_bytes
    assert inp.stat().st_mtime_ns == before_mtime, (
        "the file was rewritten even though it named no staged path"
    )


def test_an_unset_map_is_a_no_op(tmp_path):
    inp = tmp_path / "staged.inp"
    inp.write_text(STAGED_INP)
    before = inp.read_bytes()
    before_mtime = inp.stat().st_mtime_ns

    result = _run([inp], None, tmp_path)

    assert result.returncode == 0, result.stderr
    assert inp.read_bytes() == before, (
        "with no map the staged path stays: this process cannot know its source"
    )
    assert inp.stat().st_mtime_ns == before_mtime


def test_line_endings_survive_the_rewrite(tmp_path):
    """A CRLF input must not come back as LF: that is a diff the user sees."""
    inp = tmp_path / "crlf.inp"
    inp.write_bytes(STAGED_INP.replace("\n", "\r\n").encode())

    result = _run([inp], MAP_A, tmp_path)

    assert result.returncode == 0, result.stderr
    assert inp.read_bytes() == SOURCE_INP.replace("\n", "\r\n").encode()


def test_the_forward_direction_still_works_without_the_flag(tmp_path):
    """The flag is opt-in; the pre-run rewrite must keep its meaning."""
    inp = tmp_path / "source.inp"
    inp.write_text(SOURCE_INP)
    env = _env(tmp_path)
    env["DELFIN_STAGED_PATH_MAP"] = MAP_A

    result = subprocess.run(
        [sys.executable, "-m", "delfin.common.rewrite_inp_tool_paths", str(inp)],
        capture_output=True, text=True, env=env, cwd=str(tmp_path),
    )

    assert result.returncode == 0, result.stderr
    assert inp.read_text() == STAGED_INP


def test_no_file_named_is_a_usage_error(tmp_path):
    result = _run([], MAP_A, tmp_path)

    assert result.returncode == 2
    assert "usage" in result.stderr.lower()
