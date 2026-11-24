"""The copy of Weddell knows when it is stale, and the identity check samples deterministically.

Every logic change of Weddell is made in the development tree and reaches
``delfin/weddell`` only through ``tools/weddell_sync.py``.  ``source_status``
reports when commits after the recorded ``SOURCE_COMMIT`` touch the source
folder (tested here on a stand-in development tree; the real copy is checked with
``weddell_sync.py --check`` at the freeze, never from a test that depends on the machine).
"""
from __future__ import annotations

import os
import subprocess

from delfin.weddell.tools import identity_check as IC
from delfin.weddell.tools import weddell_sync as WS


def _git(cwd, *args):
    subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True,
                   env={**os.environ, "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
                        "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t"})


def _dev_tree_commit(cwd):
    return subprocess.run(["git", "rev-parse", "HEAD"], cwd=cwd, capture_output=True, text=True).stdout.strip()


def test_source_status_flags_commits_after_the_recorded_source(tmp_path):
    src = tmp_path / "dev" / "weddell"
    src.mkdir(parents=True)
    _git(tmp_path / "dev", "init", "-q")
    (src / "eye.py").write_text("x = 1\n")
    _git(tmp_path / "dev", "add", ".")
    _git(tmp_path / "dev", "commit", "-q", "-m", "one")
    dest = tmp_path / "copy"
    dest.mkdir()
    (dest / "SOURCE_COMMIT").write_text(f"# c\ncommit {_dev_tree_commit(tmp_path / 'dev')}\n")
    assert WS.source_status(str(src), str(dest))["up_to_date"]

    (tmp_path / "dev" / "other.txt").write_text("not weddell\n")       # outside the folder: still current
    _git(tmp_path / "dev", "add", ".")
    _git(tmp_path / "dev", "commit", "-q", "-m", "elsewhere")
    assert WS.source_status(str(src), str(dest))["up_to_date"]

    (src / "eye.py").write_text("x = 2\n")                              # uncommitted change in the folder
    st = WS.source_status(str(src), str(dest))
    assert not st["up_to_date"] and st["dirty"] and not st["behind"]
    _git(tmp_path / "dev", "commit", "-q", "-am", "logic change")
    st = WS.source_status(str(src), str(dest))
    assert not st["up_to_date"] and len(st["behind"]) == 1


def test_stratified_sample_is_deterministic_and_covers_every_stratum():
    rows = {}
    for i in range(300):
        rid = f"S{i:04d}"
        if i % 50 == 0:
            rows[rid] = {"refcode": rid}                                  # unscored row
        else:
            rows[rid] = {"refcode": rid, "n_frames": 1 + i % 37, "n_hard_frames": i % 3,
                         "ccdc_isomer_realized": (True, False, None)[i % 3]}
    ids = sorted(rows)
    a = IC.stratified_sample(ids, rows, 40, "seed")
    b = IC.stratified_sample(list(reversed(ids)), rows, 40, "seed")
    assert a == b and len(a) == 40
    assert {IC.stratum(rows[r]) for r in a} == {IC.stratum(r) for r in rows.values()}
    assert IC.stratified_sample(ids, rows, 0, "seed") == ids


def test_queue_line_switches_are_parsed(tmp_path):
    q = tmp_path / "QUEUE_DONE.txt"
    q.write_text("2026-01-01 00:00:00 | LBL | - | --revalidate x --label LBL | 16 | "
                 "LOOP_X=1 DELFIN_EYE_A=1 WEDDELL_ML_COLLAPSE=1 EYE_CCDC_DIR=/x\n")
    env = IC.env_from_queue(str(q), "LBL")
    assert env["DELFIN_EYE_A"] == "1" and env["LOOP_X"] == "1"
