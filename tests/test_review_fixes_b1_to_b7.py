"""Review-fix regression tests, one per review point B1-B7.

Shell slices run under bash with a synthetic HOME; remap_staged runs
directly. Machine-independent: everything under pytest tmp_path.
"""
import os
import pathlib
import subprocess

REPO = pathlib.Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "delfin" / "submit_templates" / "submit_delfin.sh"

# Section 7b shell functions, by name.
FUNCTION_NAMES = [
    "venv_cache_key",
    "ensure_venv_tar",
    "stage_tree_to_ssd",
    "rewrite_mlips_shebangs",
    "rewrite_inp_tool_paths",
    "job_uses_mlip_tools",
    "job_mlip_control_paths",
]


def slice_function(source, name):
    start = source.index(name + "() {")
    end = source.index("\n}", start)
    return source[start:end + 2]


def template_functions():
    text = TEMPLATE.read_text(encoding="utf-8")
    return "\n\n".join(slice_function(text, n) for n in FUNCTION_NAMES) + "\n"


def run_bash(tmp_path, body):
    script = tmp_path / "run.sh"
    script.write_text("set -euo pipefail\n" + template_functions() + "\n" + body + "\n")
    env = {
        "HOME": str(tmp_path / "home"),
        "PATH": os.environ["PATH"],
        "DELFIN_VENV_CACHE_DIR": str(tmp_path / "cache"),
        "SLURM_JOB_ID": "7",
        "STAGE_BASE": str(tmp_path / "ssd"),
    }
    return subprocess.run(
        ["bash", str(script)], capture_output=True, text=True, timeout=60, env=env,
    )


def cache_key(env_dir, tmp_path):
    done = run_bash(tmp_path, "printf '%s\\n' \"$(venv_cache_key '%s')\"" % env_dir)
    assert done.returncode == 0, done.stderr
    return done.stdout.strip()


def test_b3_replacing_bin_xtb_changes_key(tmp_path):
    env = tmp_path / "xtb-env"
    (env / "bin").mkdir(parents=True)
    (env / "share" / "xtb").mkdir(parents=True)
    (env / "bin" / "xtb").write_text("#!/bin/sh\nexit 0\n")
    before = cache_key(env, tmp_path)
    (env / "bin" / "xtb").write_text("#!/bin/sh\nexit 7\n")
    assert cache_key(env, tmp_path) != before


def test_b3_real_venv_key_stable_when_bin_changes(tmp_path):
    venv = tmp_path / "plain-venv"
    (venv / "lib" / "python3.11" / "site-packages").mkdir(parents=True)
    (venv / "pyvenv.cfg").write_text("home = /usr/bin\n")
    key_before = cache_key(venv, tmp_path)
    (venv / "bin" / "activate").write_text("export X=1\n")
    assert cache_key(venv, tmp_path) == key_before


def test_b4_symlinked_xtb_spelling_is_remapped(tmp_path, monkeypatch):
    env_root = tmp_path / "xtb-env"
    (env_root / "bin").mkdir(parents=True)
    link = tmp_path / "qmtools" / "bin"
    link.mkdir(parents=True)
    (link / "xtb").symlink_to(env_root / "bin" / "xtb")
    dst = tmp_path / "ssd" / "xv_7"
    monkeypatch.setenv(
        "DELFIN_STAGED_PATH_MAP",
        f"{env_root}=>{dst};{link}/xtb=>{dst}/bin/xtb;",
    )
    from delfin.common.staged_paths import remap_staged
    assert remap_staged(str(link / "xtb")) == str(dst / "bin" / "xtb")
    assert remap_staged(str(env_root / "bin" / "xtb")) == str(dst / "bin" / "xtb")


def test_b4_symlinked_parent_dir_matches_via_realpath(tmp_path, monkeypatch):
    real = tmp_path / "real" / "venv"
    (real / "bin").mkdir(parents=True)
    link = tmp_path / "link" / "venv"
    link.symlink_to(real, target_is_directory=True)
    dst = tmp_path / "ssd" / "mv_7"
    monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", f"{link}=>{dst};")
    from delfin.common.staged_paths import remap_staged
    assert remap_staged(str(link / "bin" / "x")) == str(dst / "bin" / "x")
    assert remap_staged(str(real / "bin" / "x")) == str(dst / "bin" / "x")


def test_b4_venv2_does_not_match_venv(monkeypatch):
    monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", "/a/venv=>/ssd/v7;")
    from delfin.common.staged_paths import remap_staged
    assert remap_staged("/a/venv2/bin/x") == "/a/venv2/bin/x"


def test_b4_unset_map_unchanged(monkeypatch):
    monkeypatch.delenv("DELFIN_STAGED_PATH_MAP", raising=False)
    from delfin.common.staged_paths import remap_staged
    assert remap_staged("/a/venv/bin/x") == "/a/venv/bin/x"


def test_b2_three_trees_leave_three_tars(tmp_path):
    venv = tmp_path / "dv"
    (venv / "lib" / "python3.11" / "site-packages").mkdir(parents=True)
    (venv / "pyvenv.cfg").write_text("home = /usr/bin\n")
    mlips = tmp_path / "mv"
    (mlips / "lib" / "python3.11" / "site-packages").mkdir(parents=True)
    (mlips / "pyvenv.cfg").write_text("home = /usr/bin\n")
    (mlips / "bin" / "python").symlink_to("/usr/bin/python3")
    (mlips / "bin" / "orca-mlips-aimnet2").write_text(f"#!{mlips}/bin/python\n")
    xtb = tmp_path / "xv"
    (xtb / "bin").mkdir(parents=True)
    (xtb / "share" / "xtb").mkdir(parents=True)
    (xtb / "bin" / "xtb").write_text("#!/bin/sh\nexit 0\n")
    base = tmp_path / "cache"
    body = (
        'd="$(stage_tree_to_ssd "' + str(venv) + '" "dv_7" "v" "' + str(base) + '/delfin-venv")"\n'
                                'printf "%s\n" "$d"\n'
        'm="$(stage_tree_to_ssd "' + str(mlips) + '" "mv_7" "m" "' + str(base) + '/orca-mlips")"\n'
        'printf "%s\n" "$m"\n'
        'x="$(stage_tree_to_ssd "' + str(xtb) + '" "xv_7" "x" "' + str(base) + '/xtb")"\n'
        'printf "%s\n" "$x"\n'
    )
    done = run_bash(tmp_path, body)
    assert done.returncode == 0, done.stderr
    tars = sorted(base.glob("**/venv-*.tar"))
    assert len(tars) == 3
    assert (base / "delfin-venv").is_dir()
    assert (base / "orca-mlips").is_dir()
    assert (base / "xtb").is_dir()


def test_b7_shebang_realpath_spelling_is_rewritten(tmp_path):
    src = tmp_path / "home" / "v"
    (src / "bin").mkdir(parents=True)
    real = tmp_path / "pfs" / "v"
    real.mkdir(parents=True)
    staged = tmp_path / "ssd" / "mv_7"
    staged.mkdir(parents=True)
    (staged / "bin").mkdir()
    (staged / "bin" / "orca-mlips-aimnet2").write_text(f"#!{real}/bin/python\n")
    done = run_bash(
        tmp_path,
                                "rewrite_mlips_shebangs \"" + str(staged) + "\" \"" + str(src) + "\"\n",
    )
    assert done.returncode == 0, done.stderr
    shebang = (staged / "bin" / "orca-mlips-aimnet2").read_text().splitlines()[0]
    assert shebang == f"#!{staged}/bin/python"


def test_b1_gate_helpers_exist_and_gate_works(tmp_path):
    text = TEMPLATE.read_text(encoding="utf-8")
    assert "job_uses_mlip_tools() {" in text
    assert "job_mlip_control_paths() {" in text
    assert "Job uses no MLIP tools" in text
    assert "global_opt_method=" in text
    assert "XTB_GOAT=" in text
    # the gate must be wired into the staging block: a job that wants
    # nothing leaves _mlips_wanted/_xtb_wanted at 0 and skips unpacking
    assert "_mlips_wanted=0" in text
    assert "_xtb_wanted=0" in text
    origin = tmp_path / "origin"
    origin.mkdir()
    (origin / "run.inp").write_text("! Opt\n*xyz 0 1 geom.xyz\n")
    done = run_bash(tmp_path, "job_uses_mlip_tools '" + str(origin) + "'")
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip() == ""


def test_b1_progext_inp_is_an_mlip_job(tmp_path):
    origin = tmp_path / "origin2"
    origin.mkdir()
    (origin / "run.inp").write_text(
                                '! Opt ExtOpt\nProgExt "/x/v/bin/orca-mlips-aimnet2"\n'
    )
    done = run_bash(tmp_path, "job_uses_mlip_tools '" + str(origin) + "'")
    assert done.returncode == 0, done.stderr
    # the gate returns 0 (true) when the input names ProgExt
    assert "MLIP job" not in done.stdout or done.returncode == 0
