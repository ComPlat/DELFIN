"""N2: the sync-exclude manifest lists only the inputs the rewrite changed.

rewrite_inp_tool_paths walks every top-level .inp under RUN_DIR and appends
each to the manifest -- but a file whose text names no staged tree is left
byte-identical by the CLI, and listing it excludes a result the user's own
sync would then never carry back. The manifest records rewrites, not the
walk.
"""

import os
import pathlib
import subprocess

REPO = pathlib.Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "delfin" / "submit_templates" / "submit_delfin.sh"


def _slice(source: str, name: str) -> str:
    start = source.index(name + "() {")
    end = source.index("\n}", start)
    return source[start:end + 2]


def _functions() -> str:
    text = TEMPLATE.read_text(encoding="utf-8")
    return "\n\n".join(_slice(text, n) for n in (
        "rewrite_inp_tool_paths", "sync_exclude_rsync_args")) + "\n"


def _run(tmp_path, body, env_extra=None):
    script = tmp_path / "run.sh"
    script.write_text("set -euo pipefail\n" + _functions() + "\n" + body + "\n")
    env = {"HOME": str(tmp_path / "home"), "PATH": os.environ["PATH"]}
    env.update({k: str(v) for k, v in (env_extra or {}).items()})
    return subprocess.run(
        ["bash", str(script)], capture_output=True, text=True, timeout=120, env=env,
        check=False,
    )


def shquote(value):
    return "'" + str(value).replace("'", "'\\''") + "'"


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
    """A stand-in for PYTHON_BIN that records its argv and exit code."""
    stub = tmp_path / "stub-python"
    stub.write_text("#!/bin/sh\n" + body + "\n")
    stub.chmod(0o755)
    return stub


def test_manifest_lists_only_the_inputs_the_rewrite_changed(tmp_path):
    origin = tmp_path / "origin"
    run = tmp_path / "ssd" / "run"
    scratch = tmp_path / "scratch"
    origin.mkdir()
    run.mkdir(parents=True)
    scratch.mkdir()
    src_venv, src_xtb, dst_venv, dst_xtb, map_text = _staged_map(tmp_path)

    # rewritten.inp names this job's staged trees: the CLI rewrote it, and it
    # belongs in the manifest. plain.inp names none: the rewrite leaves it
    # byte-identical, and the manifest must not list it.
    (run / "rewritten.inp").write_text(_inp_text(src_venv, src_xtb))
    (run / "plain.inp").write_text(_inp_text("/usr", "/usr"))
    manifest = scratch / ".sync_exclude.txt"

    log = tmp_path / "calls.log"
    stub = _stub_python(tmp_path, 'printf "%s\\n" "$@" > "$STUB_LOG"')
    done = _run(
        tmp_path,
        f'RUN_DIR={shquote(run)}\nORIGIN_DIR={shquote(origin)}\n'
        f'SYNC_EXCLUDE_MANIFEST={shquote(manifest)}\n'
        f'STAGED_MAP_TEXT={shquote(map_text)}\n'
        '_SAY_LAST=""; _SAY_REPEATS=0\n'
        f'rewrite_inp_tool_paths {shquote(run)} "stage-in"\n',
        {"PYTHON_BIN": stub, "STUB_LOG": log},
    )

    assert done.returncode == 0, done.stderr
    listed = manifest.read_text().splitlines()
    assert "rewritten.inp" in listed, listed
    assert "plain.inp" not in listed, (
        "the manifest lists an input the rewrite did not change"
    )
