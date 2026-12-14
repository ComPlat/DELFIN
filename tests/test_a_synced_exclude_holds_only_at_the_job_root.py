"""N1: the exclude manifest anchors patterns at the transfer root.

A manifest entry names one top-level file. rsync's --exclude without a
leading / matches at ANY depth, so a same-named result deeper in the tree
was dropped from the sync as well. The anchored form --exclude=/NAME holds
only at the transfer root, and the nested result is transferred.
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
    return "\n\n" + _slice(text, "sync_exclude_rsync_args") + "\n"


def _run(tmp_path, body):
    script = tmp_path / "run.sh"
    script.write_text("set -euo pipefail\n" + _functions() + "\n" + body + "\n")
    env = {"HOME": str(tmp_path / "home"), "PATH": os.environ["PATH"]}
    return subprocess.run(
        ["bash", str(script)], capture_output=True, text=True, timeout=120, env=env,
        check=False,
    )


def shquote(value):
    return "'" + str(value).replace("'", "'\\''") + "'"


def test_anchored_exclude_leaves_a_nested_same_name_file_alone(tmp_path):
    origin = tmp_path / "origin"
    run = tmp_path / "run"
    scratch = tmp_path / "scratch"
    for d in (origin, run, scratch):
        d.mkdir()
    manifest = scratch / ".sync_exclude.txt"
    manifest.write_text("pre.inp\n")
    (run / "nested").mkdir()
    (run / "nested" / "pre.inp").write_text("nested\n")
    (run / "pre.inp").write_text("staged\n")
    list_file = scratch / ".sync_files.txt"
    list_file.write_text("pre.inp\nnested/pre.inp\n")

    done = _run(
        tmp_path,
        f'ORIGIN_DIR={shquote(origin)}\nRUN_DIR={shquote(run)}\n'
        f'DELFIN_SCRATCH={shquote(scratch)}\n'
        f'SYNC_EXCLUDE_MANIFEST={shquote(manifest)}\n'
        '_excludes=()\n'
        'while IFS= read -r _a; do _excludes+=("$_a"); done < <(sync_exclude_rsync_args)\n'
        'rsync -a "${_excludes[@]}" --files-from=' + shquote(str(list_file))
        + ' ' + shquote(str(run) + "/") + ' ' + shquote(str(origin) + "/") + '\n',
    )

    assert done.returncode == 0, done.stderr
    # The manifest names the top-level staged copy: it stays out of the sync.
    assert not (origin / "pre.inp").exists(), "the excluded staged copy was synced back"
    # The nested same-named file is a real result: an unanchored pattern
    # excludes it too and the sync loses it (point N1).
    nested = origin / "nested" / "pre.inp"
    assert nested.exists(), (
        "nested/pre.inp was excluded -- the manifest pattern is not anchored"
    )
    assert nested.read_text() == "nested\n"
