"""E1: a frame the judge could not carry gets NO why-summary.

compact_record returns {"error": ...} when the per-frame judge child raises;
the hook in judge_xyz must not attach the clean line ("no finding: every
checked bond ...") to such a frame -- a broken frame is not a clean frame.
"""
import json
import os
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
PY = sys.executable

# A frame that cannot be judged: the xyz carries no parseable atom rows.
BAD = ("not an xyz frame\n")

_CHILD = r'''
import json, os, sys
os.environ["WEDDELL2_EXPLAIN"] = sys.argv[2]
from delfin.common.weddell_judge import judge_xyz
rec = judge_xyz(sys.argv[1], None, mode="full", frames="all")
print(json.dumps(rec))
'''


def _judge(xyz, switch):
    env = dict(os.environ)
    env["WEDDELL2_EXPLAIN"] = switch
    proc = subprocess.run([PY, "-c", _CHILD, xyz, switch],
                          capture_output=True, text=True, timeout=600,
                          env=env, cwd=ROOT)
    assert proc.returncode == 0, proc.stderr
    lines = [ln for ln in proc.stdout.splitlines()
             if ln.strip().startswith("{")]
    return json.loads(lines[-1])


def test_error_frame_gets_no_why_summary():
    rec = _judge(BAD, "1")
    # a malformed frame errors at the TOP level: judge_xyz returns the error
    # record itself, no frames, and no why anywhere in it
    if "error" in rec:
        assert "why" not in rec, sorted(rec.keys())
        assert not rec.get("frames"), rec.get("n_frames")
        return
    for frame in rec.get("frames") or []:
        if "error" in frame:
            assert "why" not in frame, frame
        else:
            # a frame that DID judge carries why as usual
            assert "why" in frame
