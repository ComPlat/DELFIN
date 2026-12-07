"""The honeytoken sweep finishes on a real-sized history, and an incomplete
or failed scan holds every start until a scan completes.

Second review of #1057 (2026-12-05), each measured:
* two `security` subparsers made every delfin-agent command fail;
* `git cat-file --batch` deadlocked once a batch held ~1600 SHAs (all
  stdin written before any stdout read), holding the tick's lock forever;
* a scan that raised let the same tick start members; an incomplete scan
  held for one tick only;
* a git hit was recorded as seen before the alarm ran, so it was found once;
* the chunk overlap (102 bytes) was shorter than the escaped-separator
  forms of the token init plants.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

from delfin.agent import cli, honeytoken as ht
from delfin.agent.swarm import guard


def test_the_security_verbs_share_one_parser():
    p = cli.build_parser()
    assert p.parse_args(["security", "posture"]).func.__name__ == "cmd_security_posture"
    a = p.parse_args(["security", "honeytoken", "scan"])
    assert (a.func.__name__, a.sec_action, a.sec_verb) == ("cmd_security", "honeytoken", "scan")
    assert p.parse_args(["security", "credflow"]).sec_action == "credflow"


def _repo_with_blobs(root: Path, n: int, token: str = "") -> list[str]:
    env = {**os.environ, "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t"}
    subprocess.run(["git", "init", "-q", "-b", "main", str(root)], check=True)
    for i in range(n):
        (root / f"f{i}.txt").write_text(f"blob {i}\n" + (token if i == n // 2 else ""))
    subprocess.run(["git", "-C", str(root), "add", "."], check=True, env=env)
    subprocess.run(["git", "-C", str(root), "commit", "-q", "-m", "x"], check=True, env=env)
    subprocess.run(["git", "-C", str(root), "branch", "wave/r/a"], check=True, env=env)
    return []


def test_a_sweep_of_two_thousand_blobs_finishes_and_a_hit_stays_unseen(tmp_path):
    """Red before: the cat-file batch of ~2000 SHAs never returned."""
    token = ht.TOKEN_PREFIX + "Q" * (ht.TOKEN_LENGTH + 12)
    _repo_with_blobs(tmp_path, 2000, token)
    seen: set = set()
    out = ht._git_object_hits(tmp_path, ["wave/r/a"], token, seen)
    assert not out["error"], out["error"]
    assert out["blobs"] >= 2000, out["blobs"]
    hit_refs = {h["ref"] for h in out["hits"]}
    assert hit_refs, "the planted blob was not found"
    assert not (hit_refs & seen), "a hit was recorded as seen and would be found once"


def test_the_chunk_overlap_covers_every_form_of_a_planted_token():
    token = ht.TOKEN_PREFIX + "Q" * (ht.TOKEN_LENGTH + 12)   # what init plants
    assert ht._OVERLAP >= max(len(n) for _, n in ht.needles(token))


def test_a_scan_that_raises_holds_the_tick(monkeypatch):
    marked = []
    monkeypatch.setattr(ht, "due", lambda **k: True)
    monkeypatch.setattr(ht, "scan", lambda **k: (_ for _ in ()).throw(OSError("disk")))
    monkeypatch.setattr(ht, "mark_run", lambda **k: marked.append(1))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    out = guard._honeytoken()
    assert out.get("held") is True, out
    assert marked == [], "a scan that did not run was marked as the hour's scan"


def test_an_incomplete_scan_holds_until_a_scan_completes(monkeypatch):
    marked = []
    monkeypatch.setattr(ht, "due", lambda **k: True)
    monkeypatch.setattr(ht, "scan", lambda **k: {"hits": [], "errors": {"wave-branch": "cat-file stopped"}})
    monkeypatch.setattr(ht, "alarm", lambda result, **k: {"held": False, "why": ""})
    monkeypatch.setattr(ht, "mark_run", lambda **k: marked.append(1))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    out = guard._honeytoken()
    assert out["held"] is True and marked == [], (out, marked)
