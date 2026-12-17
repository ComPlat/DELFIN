"""The MLIP tools run from the node-local SSD, not from HOME.

Every ExtOpt gradient starts ``orca-mlips`` from ``~/mlip-envs/orca-mlips-venv``
(6.1 GB, 36k files) and ``xtb`` from ``~/.delfin/qm_tools/.mamba_env/xtb`` --
about 31 M opens over network HOME per job. ``submit_delfin.sh`` unpacks both
into ``$STAGE_BASE`` with the cache and free-space logic the DELFIN venv
already uses, fixes the ``#!<HOME venv>/bin/python`` shebangs of the staged
entry points, and exports ``DELFIN_STAGED_PATH_MAP`` so the paths written
into an ORCA input name the staged copies: ``ProgExt`` and ``--xtb-cmd``.

An input that names neither, and a job that stages nothing, must stay as
they were.
"""

import os
import pathlib
import re
import subprocess
import sys

REPO = pathlib.Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "delfin" / "submit_templates" / "submit_delfin.sh"


#: The Section 7b functions a slice needs, by name. stage_tree_to_ssd calls
#: ensure_venv_tar and rewrite_mlips_shebangs is standalone, so slicing the
#: text from stage_tree_to_ssd to the staging block left ensure_venv_tar (and
#: venv_cache_key under it) out and every slice died on "command not found".
_STAGING_FUNCTIONS = [
    "venv_cache_key",
    "ensure_venv_tar",
    "stage_tree_to_ssd",
    "rewrite_mlips_shebangs",
    "rewrite_inp_tool_paths",
    "control_value",
    "job_inp_mentions",
    "job_has_mlip_control",
    "job_mlip_staged_trees",
    "xtb_binary_map_entries",
]


def _slice_function(text: str, name: str) -> str:
    start = text.index(f"{name}() {{")
    end = text.index("\n}", start)
    return text[start:end + 2]


def _staging_functions() -> str:
    """The Section 7b shell functions, by name.

    Sliced by name rather than by offsets: between venv_cache_key and
    stage_tree_to_ssd the template also holds the DELFIN-venv staging block,
    which must not run in a slice.
    """
    text = TEMPLATE.read_text(encoding="utf-8")
    return "\n\n".join(_slice_function(text, n) for n in _STAGING_FUNCTIONS) + "\n"


def _bash(tmp_path, body, env_extra=None):
    script = tmp_path / "run.sh"
    script.write_text("set -euo pipefail\n" + _staging_functions() + "\n" + body + "\n")
    env = {
        "HOME": str(tmp_path / "home"),
        "PATH": os.environ["PATH"],
        "DELFIN_VENV_CACHE_DIR": str(tmp_path / "cache"),
        "SLURM_JOB_ID": "7",
        "STAGE_BASE": str(tmp_path / "ssd"),
        # The job resolves this in Section 9, before the rewrite runs; a
        # slice without it would fall back to a node python3 that may not
        # even be 3.10.
        "PYTHON_BIN": sys.executable,
    }
    env.update(env_extra or {})
    return subprocess.run(
        ["bash", str(script)], capture_output=True, text=True, timeout=60, env=env,
    )


def _mlips_venv(tmp_path):
    """A fake orca-mlips venv: bin/python symlink and one entry point whose
    shebang names the venv -- the shape the real one has on HOME."""
    src = tmp_path / "home" / "mlip-envs" / "orca-mlips-venv"
    (src / "lib" / "python3.11" / "site-packages").mkdir(parents=True)
    (src / "bin").mkdir()
    (src / "pyvenv.cfg").write_text("home = /usr/bin\n")
    (src / "bin" / "python").symlink_to("/usr/bin/python3")
    (src / "bin" / "orca-mlips-aimnet2").write_text(
        f"#!{src}/bin/python\nimport mlp\nmlp.run()\n"
    )
    return src


def _xtb_env(tmp_path):
    src = tmp_path / "home" / ".delfin" / "qm_tools" / "xtb-env"
    (src / "bin").mkdir(parents=True)
    (src / "share" / "xtb" / ".param_stash").mkdir(parents=True)
    (src / "bin" / "xtb").write_text("#!/bin/sh\nexit 0\n")
    (src / "share" / "xtb" / ".param_stash" / "xcontrol").write_text("$xtb\n")
    return src


def _python_venv_for_tar(src):
    """ensure_venv_tar hashes a venv via its site-packages; a python-less
    tree still packs, but the tar needs the layout it expects."""
    (src / "lib" / "python3.11" / "site-packages").mkdir(parents=True, exist_ok=True)
    (src / "pyvenv.cfg").write_text("home = /usr/bin\n")
    (src / "bin").mkdir(exist_ok=True)


class TestMLipsVenvIsStaged:
    def test_staged_venv_exists_and_shebang_names_staged_path(self, tmp_path):
        src = _mlips_venv(tmp_path)
        done = _bash(
            tmp_path,
            'stage_tree_to_ssd "$HOME/mlip-envs/orca-mlips-venv"'
            ' "delfin_mlips_venv_7" "the orca-mlips venv" || true\ndst="$STAGED_TREE_DST"\n'
            'rewrite_mlips_shebangs "$dst" "$HOME/mlip-envs/orca-mlips-venv"\n'
            'printf "%s\\n" "$dst"',
        )
        assert done.returncode == 0, done.stderr
        dst = pathlib.Path(done.stdout.strip())
        assert dst.is_dir()
        assert dst.name == "delfin_mlips_venv_7"
        # bin/python is a symlink to the cluster Python, not HOME -- it does
        # not need staging, but it must exist in the copy.
        assert (dst / "bin" / "python").is_symlink()
        shebang = (dst / "bin" / "orca-mlips-aimnet2").read_text().splitlines()[0]
        assert shebang == f"#!{dst}/bin/python", (
            "the staged entry point still names the HOME venv"
        )


class TestInpRewrite:
    def test_progext_and_xtb_cmd_move_to_staged_copy(self, tmp_path):
        src_venv = tmp_path / "home" / "mlip-envs" / "orca-mlips-venv"
        src_xtb = tmp_path / "home" / ".delfin" / "qm_tools" / "xtb-env"
        run_dir = tmp_path / "run"
        run_dir.mkdir()
        inp = run_dir / "pre.inp"
        inp.write_text(
            "! Opt ExtOpt\n%method\n"
            f'  ProgExt "{src_venv}/bin/orca-mlips-aimnet2"\n'
            f'  Ext_Params "--model uhf --xtb-cmd {src_xtb}/bin/xtb"\n'
            "end\n"
        )
        map_text = (
            f"{src_venv}=>{tmp_path}/ssd/delfin_mlips_venv_7;"
            f"{src_xtb}=>{tmp_path}/ssd/delfin_xtb_env_7;"
        )
        done = _bash(
            tmp_path,
            f'STAGED_MAP_TEXT=\'{map_text}\'\nrewrite_inp_tool_paths "{run_dir}"',
        )
        assert done.returncode == 0, done.stderr
        rewritten = inp.read_text()
        assert f"ProgExt \"{tmp_path}/ssd/delfin_mlips_venv_7/bin/orca-mlips-aimnet2\"" in rewritten
        assert f"--xtb-cmd {tmp_path}/ssd/delfin_xtb_env_7/bin/xtb" in rewritten
        # Nothing else moved: keywords and block names are untouched.
        assert "! Opt ExtOpt" in rewritten
        assert "%method" in rewritten

    def test_only_the_path_tokens_change(self, tmp_path):
        """R5: the path is taken out of the line, remapped, and put back.

        A whole-line remap never matched -- the line starts with spaces and
        `ProgExt "`, not with the path -- so this asserts the rest of the
        file is byte-identical, not merely "still contains the keywords".
        """
        src_venv = tmp_path / "home" / "mlip-envs" / "orca-mlips-venv"
        src_xtb = tmp_path / "home" / ".delfin" / "qm_tools" / ".mamba_env" / "xtb"
        run_dir = tmp_path / "run"
        run_dir.mkdir()
        inp = run_dir / "pre.inp"
        original = (
            "! Opt ExtOpt\n"
            "%pal nprocs 8 end\n"
            "%method\n"
            f'  ProgExt "{src_venv}/bin/orca-mlips-aimnet2"\n'
            f'  Ext_Params "--model x --xtb-cmd {src_xtb}/bin/xtb --solvent water"\n'
            "end\n"
            "\n"
            "*xyz 0 1\n"
            "O 0.0 0.0 0.0\n"
            "*\n"
        )
        inp.write_text(original)
        inp.chmod(0o640)
        map_text = (
            f"{src_venv}=>{tmp_path}/ssd/mlips;"
            f"{src_xtb}=>{tmp_path}/ssd/xtb;"
        )
        done = _bash(
            tmp_path,
            f'STAGED_MAP_TEXT=\'{map_text}\'\nrewrite_inp_tool_paths "{run_dir}"',
        )
        assert done.returncode == 0, done.stderr
        rewritten = inp.read_text()
        assert rewritten == (
            "! Opt ExtOpt\n"
            "%pal nprocs 8 end\n"
            "%method\n"
            f'  ProgExt "{tmp_path}/ssd/mlips/bin/orca-mlips-aimnet2"\n'
            f'  Ext_Params "--model x --xtb-cmd {tmp_path}/ssd/xtb/bin/xtb --solvent water"\n'
            "end\n"
            "\n"
            "*xyz 0 1\n"
            "O 0.0 0.0 0.0\n"
            "*\n"
        )
        # The rewrite kept the input's mode (a temp file would otherwise 0600 it).
        assert (inp.stat().st_mode & 0o777) == 0o640

    def test_a_pre_inp_in_a_subdirectory_is_rewritten(self, tmp_path):
        """R5: PRE_INP_FILE may name a subdirectory ($RUN_DIR/$PRE_INP_FILE)."""
        src_venv = tmp_path / "home" / "mlip-envs" / "orca-mlips-venv"
        run_dir = tmp_path / "run"
        (run_dir / "pre").mkdir(parents=True)
        inp = run_dir / "pre" / "mlip.inp"
        inp.write_text(
            f'! Opt ExtOpt\n%method\n  ProgExt "{src_venv}/bin/orca-mlips"\nend\n'
        )
        map_text = f"{src_venv}=>{tmp_path}/ssd/mlips;"
        done = _bash(
            tmp_path,
            f'STAGED_MAP_TEXT=\'{map_text}\'\n'
            f'PRE_INP_FILE=pre/mlip.inp\nrewrite_inp_tool_paths "{run_dir}"',
        )
        assert done.returncode == 0, done.stderr
        assert f'ProgExt "{tmp_path}/ssd/mlips/bin/orca-mlips"' in inp.read_text()

    def test_inp_without_progext_is_byte_unchanged(self, tmp_path):
        run_dir = tmp_path / "run"
        run_dir.mkdir()
        inp = run_dir / "plain.inp"
        original = "! Opt\n*xyz 0 1 geometry.xyz\n"
        inp.write_text(original)
        map_text = (
            f"{tmp_path}/src/mlip-envs/orca-mlips-venv=>{tmp_path}/ssd/delfin_mlips_venv_7;"
        )
        done = _bash(
            tmp_path,
            f'STAGED_MAP_TEXT=\'{map_text}\'\nrewrite_inp_tool_paths "{run_dir}"',
        )
        assert done.returncode == 0, done.stderr
        assert inp.read_text() == original, "a plain INP was modified"

    def test_empty_map_leaves_inp_alone(self, tmp_path):
        run_dir = tmp_path / "run"
        run_dir.mkdir()
        inp = run_dir / "x.inp"
        inp.write_text('ProgExt "/some/venv/bin/orca-mlips"\n')
        done = _bash(tmp_path, f'rewrite_inp_tool_paths "{run_dir}"')
        assert done.returncode == 0, done.stderr
        assert inp.read_text() == 'ProgExt "/some/venv/bin/orca-mlips"\n'


class TestFreeSpaceFallback:
    def test_low_free_space_prints_warning_and_inp_is_unchanged(self, tmp_path):
        """df says the SSD is full: WARNING, and the job runs from HOME."""
        src = _mlips_venv(tmp_path)
        _python_venv_for_tar(src)
        # A stub `df` that reports 4 KB free: below any tar size.
        stub = tmp_path / "stub"
        stub.mkdir()
        real_df = subprocess.run(
            ["bash", "-c", "command -v df"], capture_output=True, text=True
        ).stdout.strip()
        (stub / "df").write_text(
            f'#!/bin/sh\nprintf "df: warning: low space\\n" >&2\n'
            f'exec "{real_df}" -k "$@"\n'
        )
        (stub / "df").chmod(0o755)
        df_stub = (
            f'df() {{ echo "Filesystem 1K-blocks Used Available Use% Mounted on"; '
            f'echo "none 2 1 1 99% /ssd"; }}\n'
            f'export -f df\n'
        )
        done = _bash(
            tmp_path,
            df_stub
            # Called directly, not in $(...): stage_tree_to_ssd returns 1
            # here by design (the SSD is full) and its WARNING goes to
            # stdout, so a command substitution folded the warning text into
            # $dst and hid whether a path had been printed.
            + 'if stage_tree_to_ssd "$HOME/mlip-envs/orca-mlips-venv"'
            ' "delfin_mlips_venv_7" "the orca-mlips venv"; then\n'
            '  echo "STAGED"\n'
            'else\n'
            '  echo "FROM_HOME"\n'
            'fi',
        )
        assert done.returncode == 0, done.stderr
        assert "WARNING:" in done.stdout, "the free-space warning is missing"
        assert "running it from HOME" in done.stdout
        assert "FROM_HOME" in done.stdout, "a path was staged anyway"
        assert "STAGED" not in done.stdout
        assert not (tmp_path / "ssd" / "delfin_mlips_venv_7").exists()


class TestRemapStaged:
    def test_unset_map_is_unchanged(self, tmp_path, monkeypatch):
        monkeypatch.delenv("DELFIN_STAGED_PATH_MAP", raising=False)
        from delfin.common.staged_paths import remap_staged

        path = str(tmp_path / "venv" / "bin" / "orca-mlips-aimnet2")
        assert remap_staged(path) == path

    def test_prefix_match_on_whole_components(self, monkeypatch):
        from delfin.common.staged_paths import remap_staged

        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", "/a/venv=>/ssd/venv")
        assert remap_staged("/a/venv/bin/x") == "/ssd/venv/bin/x"
        # "/a/venv2" is NOT under "/a/venv": a string prefix would rewrite it.
        assert remap_staged("/a/venv2/bin/x") == "/a/venv2/bin/x"
        assert remap_staged("/a/venv") == "/ssd/venv"

    def test_no_match_and_empty_path(self, monkeypatch):
        from delfin.common.staged_paths import remap_staged

        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", "/a/venv=>/ssd/venv")
        assert remap_staged("/other/path") == "/other/path"
        assert remap_staged("") == ""

    def test_two_pairs_both_remap(self, monkeypatch):
        from delfin.common.staged_paths import remap_staged

        monkeypatch.setenv(
            "DELFIN_STAGED_PATH_MAP",
            "/src/v=>/ssd/v;/src/x=>/ssd/x",
        )
        assert remap_staged("/src/v/bin/y") == "/ssd/v/bin/y"
        assert remap_staged("/src/x/bin/z") == "/ssd/x/bin/z"


class TestBuilderWritesStagedPaths:
    def test_build_orca_mlips_input_uses_staged_progext_and_xtb(self, tmp_path, monkeypatch):
        """With the map set, the INP the builder writes names the staged
        trees -- this is the point of the whole mechanism."""
        from delfin.common import staged_paths
        from delfin.mlp_tools import orca_mlips

        src_venv = str(tmp_path / "home" / "mlip-envs" / "orca-mlips-venv")
        src_xtb = str(tmp_path / "home" / "xtb-env")
        dst_venv = str(tmp_path / "ssd" / "delfin_mlips_venv_7")
        dst_xtb = str(tmp_path / "ssd" / "delfin_xtb_env_7")
        monkeypatch.setenv(
            "DELFIN_STAGED_PATH_MAP", f"{src_venv}=>{dst_venv};{src_xtb}=>{dst_xtb}"
        )
        monkeypatch.setattr(orca_mlips, "configured_progext",
                            lambda name, environ=None: f"{src_venv}/bin/orca-mlips-aimnet2")
        monkeypatch.setattr(orca_mlips, "xtb_command", lambda: f"{src_xtb}/bin/xtb")
        monkeypatch.setattr(orca_mlips, "mlips_backend_status", lambda *a, **k: {})
        monkeypatch.setattr(orca_mlips, "detect_orca_mlips",
                            lambda *a, **k: {"progext_paths": {}})
        monkeypatch.setattr(orca_mlips.shutil, "which", lambda *a, **k: None)

        inp = orca_mlips.build_orca_mlips_input(
            "opt", elements=["H", "O"], coordinates=[[0, 0, 0], [0, 0, 0.9]],
            backend="aimnet2", solvent="water", work_dir=tmp_path,
        )
        text = inp.read_text()
        progext_line = re.search(r'ProgExt "(.+)"', text)
        assert progext_line, "no ProgExt line written"
        assert progext_line.group(1) == f"{dst_venv}/bin/orca-mlips-aimnet2", (
            "ProgExt still names the HOME venv"
        )
        xtb_line = re.search(r"--xtb-cmd ([^\s\"]+)", text)
        assert xtb_line, "no --xtb-cmd written (solvent=water must add one)"
        # [^\s"]+, not (\S+): the token sits inside Ext_Params "..." and \S
        # would swallow the closing quote, failing on a path that is right.
        assert xtb_line.group(1) == f"{dst_xtb}/bin/xtb"
        assert "home" not in progext_line.group(1)

    def test_builder_without_map_writes_home_paths(self, tmp_path, monkeypatch):
        from delfin.mlp_tools import orca_mlips

        src_venv = str(tmp_path / "home" / "mlip-envs" / "orca-mlips-venv")
        monkeypatch.delenv("DELFIN_STAGED_PATH_MAP", raising=False)
        monkeypatch.setattr(orca_mlips, "configured_progext",
                            lambda name, environ=None: f"{src_venv}/bin/orca-mlips-aimnet2")
        monkeypatch.setattr(orca_mlips, "mlips_backend_status", lambda *a, **k: {})
        monkeypatch.setattr(orca_mlips, "detect_orca_mlips",
                            lambda *a, **k: {"progext_paths": {}})
        monkeypatch.setattr(orca_mlips.shutil, "which", lambda *a, **k: None)
        inp = orca_mlips.build_orca_mlips_input(
            "opt", elements=["H"], coordinates=[[0, 0, 0]],
            backend="aimnet2", work_dir=tmp_path,
        )
        assert f'ProgExt "{src_venv}/bin/orca-mlips-aimnet2"' in inp.read_text()
