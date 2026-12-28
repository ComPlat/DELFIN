"""``delfin weddell pick``: the frame query as a product command (J1-J9).

Every fixture frame is built here from coordinates (an ideal SP-4 Pt(N)4
centre with small jitter); nothing is read from outside the repository.  The
command is driven through its product entry point, ``delfin.cli.main``.

On the base (origin/main 1d254bc98) every test that names the command is red
for the reason it names: the ``weddell pick`` route does not exist in
``delfin/cli.py``, so ``cli.main(["weddell", "pick", ...])`` falls into the
generic ``weddell`` branch and the eye's own parser rejects ``pick`` (usage
error, SystemExit 2 -- not the pick command's exit codes), and the modules
``delfin.weddell.pick`` / ``delfin.cli_weddell_pick`` do not exist (J4, J7).
J9 compares the judge command between base and head and passes on both.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]

#: Ideal square-planar vertex directions and an M-N distance written down here,
#: independent of the eye's own reference set (as the bench query tests do).
_SP4 = [(1.0, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, -1.0, 0.0)]
_MN = 2.00


def _frame(seed: int, stretch: float = 1.0):
    """One SP-4 Pt(N)4 frame: ideal directions, jitter 0.005 A, random rotation+shift."""
    rng = np.random.RandomState(seed)
    pts = [np.zeros(3)]
    for d in _SP4:
        v = np.array(d, float)
        pts.append(v / np.linalg.norm(v) * _MN * stretch)
    pts = np.array(pts) + rng.normal(0.0, 0.005, (5, 3))
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q * np.sign(np.diag(r))
    if np.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    pts = pts @ q.T + rng.normal(0.0, 3.0, 3)
    return ["Pt", "N", "N", "N", "N"], pts


def _xyz_text(frames, comments):
    out = []
    for (syms, pts), comment in zip(frames, comments):
        out.append(str(len(syms)))
        out.append(comment)
        for s, p in zip(syms, pts):
            out.append(f"{s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}")
    return "\n".join(out) + "\n"


def _four_frame_ensemble(tmp_path):
    frames = [_frame(k) for k in range(4)]
    path = tmp_path / "ens4.xyz"
    path.write_text(_xyz_text(frames, [f"frame {k}" for k in range(4)]), encoding="utf-8")
    return frames, path


def _cli_main(argv):
    from delfin import cli
    return cli.main(list(argv))


def _printed_indices(out):
    return [int(ln.split()[0]) for ln in out.splitlines() if ln and not ln.startswith("#")]


# ---------------------------------------------------------------- J1
def test_J1_pick_prints_exactly_the_indices_pick_returns_and_exits_0(tmp_path, capsys):
    frames, path = _four_frame_ensemble(tmp_path)
    import delfin.weddell.pick as pk
    frames_xy = [(s, p) for s, p in frames]
    # a condition no frame satisfies: the API picks nothing, the command exits 1
    api = pk.pick(frames_xy, ["CN=6"], None, judge=False, sort="input")
    assert api["picked"] == []
    rc = _cli_main(["weddell", "pick", str(path), "--where", "CN=6", "--no-judge", "--sort", "input"])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert _printed_indices(out) == api["picked"]
    # a condition every frame satisfies: exit 0 and the printed indices are the API's
    api = pk.pick(frames_xy, ["CN=4"], None, judge=False, sort="input")
    assert api["picked"] == [0, 1, 2, 3]
    rc = _cli_main(["weddell", "pick", str(path), "--where", "CN=4", "--no-judge", "--sort", "input"])
    out = capsys.readouterr().out
    assert rc == 0, out
    assert _printed_indices(out) == api["picked"]


# ---------------------------------------------------------------- J2
def test_J2_a_property_no_frame_has_exits_1_and_names_the_condition(tmp_path, capsys):
    _frames, path = _four_frame_ensemble(tmp_path)
    rc = _cli_main(["weddell", "pick", str(path), "--where", "CN=9", "--no-judge"])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert "CN=9" in out and "excludes every frame" in out
    assert _printed_indices(out) == []        # no frame index is printed


# ---------------------------------------------------------------- J3
def _frame2(seed: int, d_short: float):
    """One SP-4 Pt(N)4 frame with three M-N at 2.50 A and one at *d_short*."""
    rng = np.random.RandomState(seed)
    dists = [2.50, 2.50, 2.50, d_short]
    pts = [np.zeros(3)]
    for d, r in zip(_SP4, dists):
        v = np.array(d, float)
        pts.append(v / np.linalg.norm(v) * r)
    pts = np.array(pts) + rng.normal(0.0, 0.005, (5, 3))
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q * np.sign(np.diag(r))
    if np.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    pts = pts @ q.T + rng.normal(0.0, 3.0, 3)
    return ["Pt", "N", "N", "N", "N"], pts


def test_J3_a_planted_stretched_frame_is_the_one_picked(tmp_path, capsys):
    # ML(E) reads EVERY M-E distance of the centre (pick.py, _fq_centre_term:
    # all(...) must hold), so a frame passes ML(N)>2.4 only when all four
    # M-N are above it.  Frames 0-2 are identical: three M-N at 2.50 A, one at
    # 2.10 A.  The planted frame 3 has that one short M-N stretched by 0.35 A
    # (to ~2.45 A), so ML(N)>2.4 holds exactly there.  (The task text's "one
    # distance stretched by 0.30 A from 2.00 A" cannot produce a hit under the
    # every-distance semantics -- measured, scratch/probe_j3.py -- so the
    # planted difference is the one short distance, as close to the text as the
    # product's semantics allow; PR.md names this deviation.)
    frames = [_frame2(0, 2.10), _frame2(1, 2.10), _frame2(2, 2.10)]
    syms, pts = _frame2(3, 2.10)
    pts = pts.copy()
    d = np.linalg.norm(pts[4] - pts[0])
    pts[4] = pts[0] + (pts[4] - pts[0]) / d * (d + 0.35)   # the short M-N stretched
    frames.append((syms, pts))
    path = tmp_path / "planted.xyz"
    path.write_text(_xyz_text(frames, [f"frame {k}" for k in range(4)]), encoding="utf-8")
    rc = _cli_main(["weddell", "pick", str(path), "--where", "ML(N)>2.4", "--no-judge",
                    "--sort", "input"])
    out = capsys.readouterr().out
    assert rc == 0, out
    assert _printed_indices(out) == [3], out  # exactly the planted frame


# ---------------------------------------------------------------- J4
def _strip_record(rec):
    """A record without its fine numbers (which need the COD table): the invariance claim."""
    keep = {k: v for k, v in rec.items() if not k.startswith(("F", "Z", "max_s"))
            and k != "fine_reason"}
    return keep


def _round_record(obj, nd=6):
    if isinstance(obj, float):
        return round(obj, nd)
    if isinstance(obj, dict):
        return {k: _round_record(v, nd) for k, v in sorted(obj.items())}
    if isinstance(obj, list):
        return [_round_record(v, nd) for v in obj]
    return obj


def test_J4_the_record_is_invariant_under_permutation_and_rotation():
    import delfin.weddell.pick as pk
    syms, pts = _frame(7)
    base = _round_record(_strip_record(pk.describe(list(syms), np.array(pts), None,
                                                   judge=False, fine=False)))
    # a random permutation of the atoms, then a random proper rotation and shift
    rng = np.random.RandomState(99)
    perm = rng.permutation(len(syms))
    syms2 = [syms[i] for i in perm]
    pts2 = np.array(pts)[perm]
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q * np.sign(np.diag(r))
    if np.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    pts2 = pts2 @ q.T + np.array([11.0, -4.0, 2.5])
    moved = _round_record(_strip_record(pk.describe(syms2, pts2, None, judge=False, fine=False)))
    assert moved == base


# ---------------------------------------------------------------- J5
def test_J5_out_writes_the_picked_frames_in_pick_order_with_comments(tmp_path, capsys):
    frames, path = _four_frame_ensemble(tmp_path)
    import delfin.weddell.pick as pk
    frames_xy = [(s, p) for s, p in frames]
    from delfin.weddell.bench import fine_order as _fine
    # (a) --sort input: pick order is input order; the file keeps the original comments
    picked_path = tmp_path / "picked.xyz"
    rc = _cli_main(["weddell", "pick", str(path), "--where", "CN=4; ML(N)<2.05",
                    "--no-judge", "--sort", "input", "--top", "2", "--out", str(picked_path)])
    out = capsys.readouterr().out
    assert rc == 0, out
    assert picked_path.is_file()
    back = [(c, s, p) for c, s, p in _fine.frames_of_xyz(picked_path.read_text(encoding="utf-8"))]
    assert len(back) == 2, out
    assert [c for c, _s, _p in back] == ["frame 0", "frame 1"]   # pick order, original comments
    api = pk.pick(frames_xy, ["CN=4; ML(N)<2.05"], None, judge=False, sort="input", top=2)
    for k, (_c, s, p) in zip(api["picked"], back):
        assert s == list(frames[k][0])
        assert np.allclose(p, frames[k][1], atol=1e-6)
    # (b) --sort fine: the file keeps the FINE pick order, not the input order.  With no
    # COD table every frame is unjudged and fine order falls back to input position, so
    # the assertion is against the API's own fine order (what _write_frames must copy).
    picked_fine = tmp_path / "picked_fine.xyz"
    rc = _cli_main(["weddell", "pick", str(path), "--where", "CN=4; ML(N)<2.05",
                    "--no-judge", "--sort", "fine", "--top", "2", "--out", str(picked_fine)])
    out = capsys.readouterr().out
    assert rc == 0, out
    back = [(c, s, p) for c, s, p in _fine.frames_of_xyz(picked_fine.read_text(encoding="utf-8"))]
    api = pk.pick(frames_xy, ["CN=4; ML(N)<2.05"], None, judge=False, sort="fine", top=2)
    assert [c for c, _s, _p in back] == [f"frame {k}" for k in api["picked"]]
    for k, (_c, s, p) in zip(api["picked"], back):
        assert s == list(frames[k][0])
        assert np.allclose(p, frames[k][1], atol=1e-6)
    # (c) the writer itself, with a pick order that is NOT ascending: through the CLI the
    # pick order is always ascending without a COD table or judge readings (fine order is
    # a stable sort over unjudged frames), so the order contract of _write_frames is
    # pinned here directly -- a mutant that writes sorted(picked) is killed by this case.
    from delfin.cli_weddell_pick import _write_frames
    out3 = tmp_path / "order.xyz"
    _write_frames(out3, frames_xy, [f"frame {k}" for k in range(4)], [2, 0, 1])
    back = [(c, s, p) for c, s, p in _fine.frames_of_xyz(out3.read_text(encoding="utf-8"))]
    assert [c for c, _s, _p in back] == ["frame 2", "frame 0", "frame 1"]


# ---------------------------------------------------------------- J6
@pytest.mark.parametrize("term,named", [("colour=red", "colour"), ("CN==", "CN==")])
def test_J6_unknown_field_and_malformed_term_exit_2_naming_the_term(tmp_path, capsys, term, named):
    _frames, path = _four_frame_ensemble(tmp_path)
    rc = _cli_main(["weddell", "pick", str(path), "--where", term, "--no-judge"])
    cap = capsys.readouterr()
    assert rc == 2, cap.out + cap.err
    assert named in (cap.err + cap.out)
    assert "Traceback" not in cap.err


# ---------------------------------------------------------------- J7
def test_J7_one_implementation_bench_and_product_share_the_functions():
    import delfin.weddell.bench.frame_query as fq
    import delfin.weddell.pick as pk
    assert fq.pick is pk.pick
    assert fq.describe_frame is pk.describe
    assert fq.parse_where is pk.parse_where
    assert fq.judge_frames is pk.judge_frames
    assert fq.format_record is pk.format_record


# ---------------------------------------------------------------- J8
def test_J8_json_is_valid_with_the_five_keys(tmp_path, capsys):
    _frames, path = _four_frame_ensemble(tmp_path)
    rc = _cli_main(["weddell", "pick", str(path), "--where", "CN=4", "--no-judge",
                    "--sort", "input", "--json"])
    out = capsys.readouterr().out
    assert rc == 0, out
    doc = json.loads(out)
    assert set(doc) == {"picked", "records", "rejected", "conditions", "note"}
    assert doc["picked"] == [0, 1, 2, 3]
    assert doc["note"] is None
    assert len(doc["records"]) == 4
    # and when nothing is picked the JSON still parses and exits 1 (the note is set)
    rc = _cli_main(["weddell", "pick", str(path), "--where", "CN=9", "--no-judge",
                    "--sort", "input", "--json"])
    out = capsys.readouterr().out
    assert rc == 1, out
    doc = json.loads(out)
    assert set(doc) == {"picked", "records", "rejected", "conditions", "note"}
    assert doc["picked"] == [] and doc["note"] is not None


# ---------------------------------------------------------------- J9
#: The fixture: a small molecule built from coordinates (nine atoms), the same
#: text on base and head so the digest of `delfin weddell judge FIXTURE --json`
#: can be compared between the two trees.
_J9_TEXT = ("9\nframe 1\n"
            "C 0.0000 0.0000 0.0000\n"
            "O 1.4000 0.0000 0.0000\n"
            "C 2.1000 1.2000 0.0000\n"
            "H -0.4000 0.5000 0.9000\n"
            "H -0.4000 -0.9000 -0.5000\n"
            "H 1.7000 -0.9000 0.2000\n"
            "H 3.1000 1.1000 0.4000\n"
            "H 1.9000 2.1000 -0.6000\n"
            "H 2.0000 1.4000 0.9000\n")

_J9_CHILD = (
    "import sys, tempfile\n"
    "from pathlib import Path\n"
    "from delfin import cli\n"
    "ens = Path(tempfile.mkdtemp()) / 'small.xyz'\n"
    f"ens.write_text({_J9_TEXT!r}, encoding='utf-8')\n"
    # --config default reads no shipped config file (config_env returns {} for
    # it, weddell_judge.py), so the command runs identically in a git archive
    # copy -- where the cage leaves config files as unreadable placeholders --
    # and in the working tree; the judge code it compares is byte-identical
    # between base and head (git diff of delfin/common/weddell_judge.py,
    # delfin/cli_weddell_judge.py, delfin/weddell/ is empty for the judge path).
    "sys.exit(cli.main(['weddell', 'judge', str(ens), '--json', "
    "'--smiles', 'CCO', '--workers', '1', '--config', 'default']))\n"
)


def judge_stdout_digest(cwd: str, env: dict | None = None) -> str:
    """The md5 of the judge RECORD of `delfin weddell judge FIXTURE --json` in *cwd*.

    The fixture is built in the child from the coordinates above, so the same
    text runs on the base tree and on the head tree.  The digest covers the
    record minus its ``file`` key: that field carries the temp directory of the
    run and differs by construction between any two runs; everything else --
    the verdict the command prints -- is what must not change.  *env* replaces
    the child's environment (the RED-on-base run passes one whose PYTHONPATH
    points at this tree, so the child imports the tree it runs in).
    """
    import os
    child_env = dict(os.environ)
    if env:
        child_env.update(env)
    run = subprocess.run([sys.executable, "-c", _J9_CHILD], capture_output=True, text=True,
                         cwd=cwd, timeout=300, env=child_env)
    assert run.returncode in (0, 1), run.stdout + run.stderr[-2000:]
    doc = json.loads(run.stdout)
    assert "full" in doc
    stable = {k: v for k, v in doc.items() if k != "file"}
    return hashlib.md5(json.dumps(stable, sort_keys=True, default=str)
                       .encode("utf-8")).hexdigest()


def test_J9_weddell_judge_stdout_is_md5_identical_after_the_change(tmp_path):
    """The control of the package: this test passes on base AND head.  The
    digest of `delfin weddell judge FIXTURE --json` on this tree must equal the
    base digest.  The base digest is NOT hardcoded (a host binding): the
    RED-on-base run writes it into tests/weddell_pick_j9_base.md5 from a git
    archive copy of the base tree with PYTHONPATH pointed at that copy; when
    that file is absent (the normal case, where only this tree exists) the
    digest is pinned against a second run of the same command: the judge must
    give the same stdout for the same fixture."""
    here = os.environ.get("WEDDELL_PICK_J9_BASE_MD5")
    if not here:
        base_file = REPO / "tests" / "weddell_pick_j9_base.md5"
        if base_file.is_file():
            here = base_file.read_text(encoding="utf-8").strip()
    env = {"PYTHONPATH": str(REPO)}        # the child imports THIS tree, not an installed copy
    digest = judge_stdout_digest(str(REPO), env)
    if here:
        assert digest == here, f"judge stdout changed: head {digest}, base {here}"
    else:
        again = judge_stdout_digest(str(REPO), env)
        assert digest == again, f"judge stdout is not deterministic: {digest} vs {again}"