"""The MLIP staging cache, its gate, and the INP path mapping.

What Section 7b of ``submit_delfin.sh`` rests on:

* the cache key, so a changed tree gets a new tar and an unchanged one is not
  packed again;
* the gate that decides which trees a job needs, and only those;
* the INP path mapping -- ``remap_staged`` when an input is written, and the
  reverse for what DELFIN wrote during the job;
* the xtb binary's symlink spellings, which an input may name either way.

Shell slices run under bash with a synthetic HOME; remap_staged runs
directly. Machine-independent: everything under pytest tmp_path.

The gate tests are the ones that failed the first round of this work: they
only asked whether the helper functions *existed*, so a staging block that
computed `_mlips_wanted` and then never read it passed. They now run the real
gate with a SLURM_SUBMIT_DIR and no ORIGIN_DIR in the environment (the job's
own situation) and assert which trees come back.
"""
import os
import pathlib
import re
import subprocess
import sys

REPO = pathlib.Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "delfin" / "submit_templates" / "submit_delfin.sh"

# Section 7b shell functions, by name. Every shell slice this file runs
# carries all of them, so a function that calls another one (the gate calls
# control_value and job_inp_mentions) works in a slice.
FUNCTION_NAMES = [
    "venv_cache_key",
    "ensure_venv_tar",
    "stage_tree_to_ssd",
    "rewrite_mlips_shebangs",
    "rewrite_inp_tool_paths",
    "control_value",
    "job_inp_mentions",
    "job_has_mlip_control",
    "job_mlip_staged_trees",
    "mlip_staging_decision",
    "xtb_binary_map_entries",
]

#: What the slice needs for the gate: the ORIGIN_DIR assignment (R2), then
#: the functions.
GATE_PROLOGUE = 'ORIGIN_DIR="${SLURM_SUBMIT_DIR:-$PWD}"\n'


def slice_function(source, name):
    start = source.index(name + "() {")
    end = source.index("\n}", start)
    return source[start:end + 2]


def shquote(value):
    """``value`` single-quoted for the shell, quotes in it escaped."""
    return "'" + str(value).replace("'", "'\\''") + "'"


def template_functions():
    text = TEMPLATE.read_text(encoding="utf-8")
    return "\n\n".join(slice_function(text, n) for n in FUNCTION_NAMES) + "\n"


def run_bash(tmp_path, body, env_extra=None):
    script = tmp_path / "run.sh"
    script.write_text(
        "set -euo pipefail\n" + GATE_PROLOGUE + template_functions() + "\n" + body + "\n"
    )
    env = {
        "HOME": str(tmp_path / "home"),
        "PATH": os.environ["PATH"],
        "DELFIN_VENV_CACHE_DIR": str(tmp_path / "cache"),
        "SLURM_JOB_ID": "7",
        "STAGE_BASE": str(tmp_path / "ssd"),
    }
    env.update({k: str(v) for k, v in (env_extra or {}).items()})
    # No ORIGIN_DIR: the gate has to establish it itself (R2).
    env.pop("ORIGIN_DIR", None)
    return subprocess.run(
        ["bash", str(script)], capture_output=True, text=True, timeout=60, env=env,
    )


def gate_trees(tmp_path, job_dir, **env_extra):
    """The trees the gate asks for the job in ``job_dir``."""
    done = run_bash(
        tmp_path,
        'job_mlip_staged_trees "$ORIGIN_DIR"',
        {"SLURM_SUBMIT_DIR": job_dir, **env_extra},
    )
    assert done.returncode == 0, done.stderr
    return done.stdout.split()


def gate_decision(tmp_path, job_dir, **env_extra):
    """``(mlips_wanted, xtb_wanted, stdout)`` from the real decision code.

    Runs ``mlip_staging_decision`` -- the function the job itself calls --
    rather than re-implementing the caller's matching, so a defect there
    cannot pass the tests. The wanted flags are read back after the call,
    which is exactly how the staging block consumes them.
    """
    done = run_bash(
        tmp_path,
        'mlip_staging_decision "$ORIGIN_DIR"\n'
        'printf "wanted mlips=%s xtb=%s\\n" "$_mlips_wanted" "$_xtb_wanted"',
        {"SLURM_SUBMIT_DIR": job_dir, **env_extra},
    )
    assert done.returncode == 0, done.stderr
    match = re.search(r"wanted mlips=(\d) xtb=(\d)", done.stdout)
    assert match, done.stdout
    return match.group(1), match.group(2), done.stdout


def cache_key(env_dir, tmp_path):
    # Concatenated, not %-formatted: the sliced shell text itself holds
    # printf directives (find -printf '%P %s %T@' in venv_cache_key), and
    # Python's % would try to consume them ("not enough arguments").
    done = run_bash(
        tmp_path,
        "printf '%s\\n' \"$(venv_cache_key " + shquote(str(env_dir)) + ")\"",
    )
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
    (venv / "bin").mkdir()
    (venv / "pyvenv.cfg").write_text("home = /usr/bin\n")
    key_before = cache_key(venv, tmp_path)
    (venv / "bin" / "activate").write_text("export X=1\n")
    assert cache_key(venv, tmp_path) == key_before


def test_b3_pyvenv_cfg_less_tree_key_follows_a_bin_replacement(tmp_path):
    """The xtb env has no pyvenv.cfg, so its executables define its contents."""
    tree = tmp_path / "xtb-env-nocfg"
    (tree / "bin").mkdir(parents=True)
    (tree / "bin" / "xtb").write_text("#!/bin/sh\nexit 0\n")
    before = cache_key(tree, tmp_path)
    (tree / "bin" / "xtb").write_text("#!/bin/sh\nexit 9\n")
    assert cache_key(tree, tmp_path) != before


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
    # The parent must exist: symlink_to does not create it, and without it
    # the fixture died on FileNotFoundError instead of testing anything.
    link.parent.mkdir(parents=True, exist_ok=True)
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
    # A stand-in for the interpreter, not /usr/bin/python3: the compute node
    # that runs this test need not have that path (it did not, and the
    # symlink failed before a single assertion ran). bin/ is created first:
    # symlink_to does not make the directory, and this fixture never did.
    (mlips / "bin").mkdir()
    (mlips / "bin" / "python").symlink_to(sys.executable)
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
    # src is a symlink to real, as ~/mlip-envs/orca-mlips-venv is on this
    # cluster: readlink -f "$src" then names `real`, which is the spelling
    # the entry point's shebang carries. With src a plain directory the
    # realpath branch could never fire and the test proved nothing.
    real = tmp_path / "pfs" / "v"
    (real / "bin").mkdir(parents=True)
    src = tmp_path / "home" / "v"
    src.parent.mkdir(parents=True, exist_ok=True)
    src.symlink_to(real, target_is_directory=True)
    assert src.resolve() == real.resolve()
    staged = tmp_path / "ssd" / "mv_7"
    staged.mkdir(parents=True)
    (staged / "bin").mkdir()
    (staged / "bin" / "orca-mlips-aimnet2").write_text(f"#!{src.resolve()}/bin/python\n")
    done = run_bash(
        tmp_path,
        "rewrite_mlips_shebangs "
        + shquote(str(staged)) + " " + shquote(str(src)) + "\n",
    )
    assert done.returncode == 0, done.stderr
    shebang = (staged / "bin" / "orca-mlips-aimnet2").read_text().splitlines()[0]
    assert shebang == f"#!{staged}/bin/python"


# ---------------------------------------------------------------------------
# B1: the gate, run the way the job runs it
# ---------------------------------------------------------------------------

def test_b1_the_gate_functions_exist_and_are_one_gate(tmp_path):
    text = TEMPLATE.read_text(encoding="utf-8")
    for name in (
        "job_mlip_staged_trees() {",
        "job_has_mlip_control() {",
        "job_inp_mentions() {",
        "control_value() {",
        "mlip_staging_decision() {",
        "xtb_binary_map_entries() {",
    ):
        assert name in text, name
    # One gate: the inline duplicate loop that decided the same question a
    # second time is gone, so the two can no longer disagree.
    assert "job_mlip_control_paths" not in text
    # R1: the orca-mlips staging is guarded by the gate.
    assert 'if [ "$_mlips_wanted" = "1" ] && [ -n "$MLIPS_VENV_SRC" ]' in text
    assert 'if [ "$_xtb_wanted" = "1" ] && [ -n "$XTB_ENV_SRC" ]' in text
    # R3: the CONTROL keys are read through the one helper.
    assert 'method="$(control_value "$control" global_opt_method)"' in text
    assert 'backend="$(control_value "$control" mlp_preopt)"' in text


def test_b1_a_plain_dft_job_stages_nothing(tmp_path):
    job = tmp_path / "origin"
    job.mkdir()
    (job / "run.inp").write_text("! Opt\n*xyz 0 1\nC 0 0 0\n*\n")
    assert gate_trees(tmp_path, job) == []


def test_b1_a_job_needing_both_trees_wants_both(tmp_path):
    """The real-run regression (job 9403825).

    ``job_mlip_staged_trees`` prints one tree per line, so a job needing both
    yielded " mlips<NL>xtb " and the caller's ``*" mlips "*`` / ``*" xtb "*``
    patterns matched neither: the gate reported "no MLIP tools" for exactly
    the job it exists for and staged nothing. Twice as long as a single tree
    and still invisible to the patterns, so every single-tree test passed.
    """
    job = tmp_path / "both"
    job.mkdir()
    (job / "water_mlip.inp").write_text(
        '! Opt ExtOpt\n%method\n'
        '  ProgExt "' + str(tmp_path / "v" / "bin" / "orca-mlips-aimnet2") + '"\n'
        '  Ext_Params "--model x --xtb-cmd '
        + str(tmp_path / "x" / "bin" / "xtb") + ' --solvent water"\n'
        'end\n'
    )
    mlips, xtb, out = gate_decision(
        tmp_path, job, PRE_INP_FILE="water_mlip.inp"
    )
    assert (mlips, xtb) == ("1", "1"), out
    # And the listing really does arrive on one line: that is what the caller
    # matches against.
    assert "Job uses no MLIP tools" not in out, out


def test_b1_each_single_tree_still_decides_alone(tmp_path):
    """The one-tree cases, through the same decision code."""
    only_mlips = tmp_path / "only-mlips"
    only_mlips.mkdir()
    (only_mlips / "run.inp").write_text('! Opt ExtOpt\nProgExt "/x/v/bin/orca-mlips"\n')
    mlips, xtb, out = gate_decision(tmp_path, only_mlips)
    assert (mlips, xtb) == ("1", "0"), out

    only_xtb = tmp_path / "only-xtb"
    only_xtb.mkdir()
    (only_xtb / "run.inp").write_text('! Opt ExtOpt\nExt_Params "--xtb-cmd /x/bin/xtb"\n')
    mlips, xtb, out = gate_decision(tmp_path, only_xtb)
    assert (mlips, xtb) == ("0", "1"), out


def test_b1_the_gate_says_which_trees_and_why(tmp_path):
    """A real run's log names the choice, so the next one can be read."""
    job = tmp_path / "logged"
    job.mkdir()
    (job / "water_mlip.inp").write_text(
        '! Opt ExtOpt\n%method\n  ProgExt "/x/v/bin/orca-mlips-aimnet2"\n'
        '  Ext_Params "--model x --xtb-cmd /x/bin/xtb --solvent water"\nend\n'
    )
    _mlips, _xtb, out = gate_decision(tmp_path, job, PRE_INP_FILE="water_mlip.inp")
    assert "MLIP staging gate: mlips xtb (inputs: water_mlip.inp)" in out, out

    # A job with nothing to stage keeps its own wording.
    plain = tmp_path / "plain"
    plain.mkdir()
    (plain / "run.inp").write_text("! Opt\n*xyz 0 1\nC 0 0 0\n*\n")
    _mlips, _xtb, out = gate_decision(tmp_path, plain)
    assert "Job uses no MLIP tools; no MLIP staging." in out, out
    assert "MLIP staging gate:" not in out, out


def test_b1_progext_inp_is_an_mlip_job(tmp_path):
    job = tmp_path / "origin2"
    job.mkdir()
    (job / "run.inp").write_text(
        '! Opt ExtOpt\n%method\n  ProgExt "/x/v/bin/orca-mlips-aimnet2"\nend\n'
    )
    assert gate_trees(tmp_path, job) == ["mlips"]


def test_b1_xtb_cmd_inp_asks_for_the_xtb_env(tmp_path):
    job = tmp_path / "origin3"
    job.mkdir()
    (job / "run.inp").write_text(
        '! Opt ExtOpt\n%method\n  Ext_Params "--model x --xtb-cmd /x/bin/xtb"\nend\n'
    )
    assert gate_trees(tmp_path, job) == ["xtb"]


# ---------------------------------------------------------------------------
# R2: the gate finds the job directory with no ORIGIN_DIR in the environment
# ---------------------------------------------------------------------------

def test_r2_the_gate_works_with_only_slurm_submit_dir(tmp_path):
    job = tmp_path / "submitted-job"
    job.mkdir()
    (job / "run.inp").write_text('! Opt ExtOpt\nProgExt "/x/v/bin/orca-mlips"\n')
    # gate_trees sets SLURM_SUBMIT_DIR and never ORIGIN_DIR: the glob must be
    # "<job>/*.inp", not "/*.inp".
    assert gate_trees(tmp_path, job) == ["mlips"]


def test_r2_origin_dir_is_assigned_before_the_gate_reads_it():
    """R2: the gate must not read an ORIGIN_DIR that Section 11 has not set yet."""
    text = TEMPLATE.read_text(encoding="utf-8")
    section = text.index("# Section 7b: MLIP tool staging to SSD")
    assignment = text.index('ORIGIN_DIR="${SLURM_SUBMIT_DIR:-$PWD}"', section)
    gate = text.index("job_inp_mentions() {", section)
    first_read = text.index('"$origin"/*.inp', gate)
    # inside Section 7b, and before the gate that reads it
    assert section < assignment < gate < first_read
    # the old position, after Section 7b, is what made the glob "/*.inp"
    later = text.index("# Section 11: Scratch directory setup")
    assert text.index('ORIGIN_DIR=', later) > first_read


# ---------------------------------------------------------------------------
# R3: the CONTROL keys, read the way the running code reads them
# ---------------------------------------------------------------------------

def _gate_control(tmp_path, control_text, inp='! Opt\n*xyz 0 1\n', name="gate-job"):
    # A fresh job dir per call: a CONTROL.txt left by an earlier call in the
    # same tmp_path would be read as this job's.
    job = tmp_path / name
    job.mkdir(exist_ok=True)
    (job / "run.inp").write_text(inp)
    (job / "CONTROL.txt").write_text(control_text)
    return gate_trees(tmp_path, job)


def test_r3_mlip_goat_starts_both_trees(tmp_path):
    """global_optimizer=GOAT + global_opt_method=mlip:* runs the MLIP GOAT."""
    assert _gate_control(
        tmp_path, "global_optimizer=GOAT\nglobal_opt_method=mlip:aimnet2\n"
    ) == ["mlips", "xtb"]


def test_r3_spaces_around_the_equals_still_parse(tmp_path):
    """delfin/config.py:511-514 strips both sides, so `key = value` is a key."""
    assert _gate_control(
        tmp_path, "global_optimizer = GOAT\nglobal_opt_method = mlip:aimnet2\n"
    ) == ["mlips", "xtb"]


def test_r3_legacy_xtb_goat_yes_still_counts(tmp_path):
    """Without global_optimizer, the older XTB_GOAT=yes is the GOAT switch."""
    assert _gate_control(
        tmp_path, "global_opt_method=mlip:aimnet2\nXTB_GOAT=yes\n"
    ) == ["mlips", "xtb"]


def test_r3_mlip_method_without_goat_is_not_an_mlip_job(tmp_path):
    """_global_opt_mlip_choice alone starts nothing; XTB_GOAT() is the caller."""
    assert _gate_control(
        tmp_path, "global_opt_method=mlip:aimnet2\nXTB_GOAT=no\n"
    ) == []


def test_r3_mlp_preopt_alone_asks_for_both_trees(tmp_path):
    """pipeline.py:1495-1497 runs the pre-opt for every backend but none/no."""
    assert _gate_control(tmp_path, "mlp_preopt=ani2x\n", name="preopt-on") == ["mlips", "xtb"]
    assert _gate_control(tmp_path, "mlp_preopt=none\n", name="preopt-off") == []


def test_r3_the_pre_run_inp_in_a_subdirectory_is_seen(tmp_path):
    """PRE_INP_FILE may name a subdirectory ($RUN_DIR/$PRE_INP_FILE)."""
    job = tmp_path / "preinp-job"
    (job / "pre").mkdir(parents=True)
    (job / "run.inp").write_text("! Opt\n*xyz 0 1\n")
    (job / "pre" / "mlip.inp").write_text('ProgExt "/x/v/bin/orca-mlips"\n')
    assert gate_trees(tmp_path, job, PRE_INP_FILE="pre/mlip.inp") == ["mlips"]


# ---------------------------------------------------------------------------
# R6: the xtb symlink an input names is in the staged map
# ---------------------------------------------------------------------------

def test_r6_the_xtb_symlink_is_mapped_in_both_spellings(tmp_path):
    # What `~/.delfin/qm_tools/bin/xtb` looks like: qm_tools/bin is itself a
    # symlink into the mamba env, and bin/xtb inside it is a symlink to the
    # real binary. Both spellings then differ -- the path as given, and the
    # same path with its parent realpath'd -- which is what R6 asks to map.
    # The tree has to be built this way: with xtb a *regular* file reached
    # through a symlinked directory, `-L` is false and the entry is rightly
    # not emitted.
    actual = tmp_path / "actual" / "xtb"
    actual.parent.mkdir(parents=True)
    actual.write_text("#!/bin/sh\nexit 0\n")
    real_dir = tmp_path / "mamba_env" / "xtb" / "bin"
    real_dir.mkdir(parents=True)
    (real_dir / "xtb").symlink_to(actual)
    qm_bin = tmp_path / "home" / ".delfin" / "qm_tools" / "bin"
    qm_bin.parent.mkdir(parents=True)
    qm_bin.symlink_to(real_dir, target_is_directory=True)
    link = qm_bin / "xtb"
    assert link.is_symlink(), "the fixture must present the binary as a symlink"
    dst = tmp_path / "ssd" / "xv_7"
    done = run_bash(
        tmp_path,
        # Concatenated, not %-formatted: the sliced shell text holds printf
        # directives of its own (venv_cache_key's find -printf), so Python's %
        # consumed them and raised "not enough arguments" before anything ran.
        "xtb_binary_map_entries " + shquote(str(link)) + " " + shquote(str(dst)) + "\n",
    )
    assert done.returncode == 0, done.stderr
    entries = [e for e in done.stdout.split(";") if e]
    assert f"{link}=>{dst}/bin/xtb" in entries
    # The parent realpath'd: qm_tools/bin -> mamba_env/xtb/bin
    assert f"{real_dir}/xtb=>{dst}/bin/xtb" in entries


def test_r6_a_plain_binary_adds_no_entry(tmp_path):
    plain = tmp_path / "bin" / "xtb"
    plain.parent.mkdir(parents=True)
    plain.write_text("#!/bin/sh\nexit 0\n")
    done = run_bash(
        tmp_path,
        'printf "[%s]" "$(xtb_binary_map_entries ' + shquote(str(plain)) + ' "/ssd/xv")"',
    )
    assert done.returncode == 0, done.stderr
    assert done.stdout == "[]"
