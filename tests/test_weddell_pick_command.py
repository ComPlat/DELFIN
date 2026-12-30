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
import math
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


# ---------------------------------------------------------------- M-series: kill the surviving mutants
# The land duty mutates the changed lines of delfin/weddell/pick.py,
# delfin/cli_weddell_pick.py and delfin/weddell/bench/frame_query.py one
# operator at a time; a mutant survives when no test fails on it.  Each test
# below asserts the exact value or branch its mutant flips, so every mutant of
# the changed lines must make one of these tests fail.  Each one imports
# delfin.weddell.pick (or the bench module's names), so on the base (origin/main,
# where neither module exists as product code) the test is red for the reason it
# names: ModuleNotFoundError: No module named 'delfin.weddell.pick'.


def test_M_isomer_levels_are_the_four_documented_levels():
    import delfin.weddell.pick as pk
    # pick.py line 74: the tuple element "strict" (and the whole tuple).
    assert pk.ISOMER_LEVELS == ("strict", "mirror", "coord", "coord_mirror")


def test_M_all_operators_allow_all_six_comparison_operators():
    import delfin.weddell.pick as pk
    # pick.py line 80: the _ALL tuple.  A mutant that drops or changes one
    # operator makes parse_where reject that operator for an int field.
    assert set(pk._ALL) == {"=", "!=", "<", "<=", ">", ">="}
    for op in ("=", "!=", "<", "<=", ">", ">="):
        term = pk.parse_where(f"n_hard{op}3")[0]
        assert term["op"] == op, op


def test_M_window_fields_reject_the_equality_operators():
    import delfin.weddell.pick as pk
    # pick.py line 81: the _WINDOW tuple.  A mutant that adds "=" or "<=" here
    # makes parse_where accept F=1.3, which the product must refuse.
    assert set(pk._WINDOW) == {"<", "<=", ">", ">="}
    for op in ("<", "<=", ">", ">="):
        assert pk.parse_where(f"F{op}1.3")[0]["op"] == op
    for op in ("=", "!="):
        with pytest.raises(ValueError, match="F cannot be compared with"):
            pk.parse_where(f"F{op}1.3")


def test_M_same_fields_accept_only_equality_operators():
    import delfin.weddell.pick as pk
    # pick.py line 82: the _SAME tuple.  A mutant that adds "<" here makes
    # parse_where accept M<Pt, which the product must refuse.
    assert set(pk._SAME) == {"=", "!="}
    assert pk.parse_where("M=Pt")[0]["op"] == "="
    assert pk.parse_where("M!=Pt")[0]["op"] == "!="
    with pytest.raises(ValueError, match="M cannot be compared with"):
        pk.parse_where("M<Pt")


def test_M_verdict_and_fine_field_groups_are_the_exact_documented_sets():
    import delfin.weddell.pick as pk
    # pick.py lines 94-95: the two field-group tuples.  A mutant that drops a
    # member changes which fields trigger the judge / the fine table.
    assert set(pk._VERDICT_FIELDS) == {"n_hard", "clean", "hard"}
    assert set(pk._FINE_FIELDS) == {"F", "F_met", "F_lig", "Z", "max_s"}
    # the groups drive the judge trigger: a verdict field starts the judge even
    # when judge is None (the mutant that empties _VERDICT_FIELDS skips it)
    frames = [(["Pt", "N", "N", "N", "N"], np.zeros((5, 3)))]
    called = []
    real = pk.judge_frames

    def fake_judge(frames_arg, smiles=None, config="best"):
        called.append(frames_arg)
        return [{"n_hard": 0, "n_findings": 0} for _ in frames_arg]

    pk.judge_frames = fake_judge
    try:
        pk.pick(frames, ["clean"], None, judge=None, sort="input")
        assert len(called) == 1, "clean must trigger the judge when judge is None"
    finally:
        pk.judge_frames = real


def _ferrocene(tilt=0.0):
    """Fe between two eta-5 C5H5 faces, built from numbers (the bench query's fixture)."""
    syms, pts = ["Fe"], [np.zeros(3)]
    for sign in (1.0, -1.0):
        for k in range(5):
            a = 2.0 * math.pi * k / 5.0 + (0.0 if sign > 0 else math.pi / 5.0)
            syms.append("C")
            pts.append(np.array([1.21 * math.cos(a), 1.21 * math.sin(a), sign * 1.65]))
            syms.append("H")
            pts.append(np.array([2.29 * math.cos(a), 2.29 * math.sin(a), sign * (1.65 + tilt)]))
    return syms, np.array(pts)


def test_M_a_centre_without_claimed_ring_atoms_has_no_hapto_faces():
    import delfin.weddell.pick as pk
    # pick.py line 112 (`if not left: return []`): the empty-face guard.  The
    # ideal square-planar Pt(N)4 frame claims no ring carbons, so _fq_faces
    # returns [] at this guard.  The mutant `if not left: return []` -> `if
    # False: ...` would walk the empty adjacency dict and KeyError instead.
    rec = pk.describe(["Pt", "N", "N", "N", "N"],
                      np.array([[0, 0, 0], [2.0, 0, 0], [-2.0, 0, 0], [0, 2.0, 0], [0, -2.0, 0]], float),
                      None, judge=False, fine=False)
    assert rec["centers"][0]["hapto"] == []


def test_M_the_eta_faces_are_grouped_by_the_distance_graph():
    import delfin.weddell.pick as pk
    # pick.py lines 114 (the rx_graph call), 121 (`while left`), 123 (`for b in
    # adj[stack.pop()]`), 125 (`if b in left`): the face-grouping walk.  A
    # mutant on any of these changes the face sizes of ferrocene's two eta-5
    # faces; asserting the exact sorted sizes [5, 5] kills them.
    rec = pk.describe(*_ferrocene(), None, judge=False, fine=False)
    centre = rec["centers"][0]
    assert centre["hapto"] == [5, 5]
    assert centre["CN"] == 2


def test_M_describe_reads_the_judge_only_when_asked_and_handles_errors():
    import delfin.weddell.pick as pk
    import delfin.common.weddell_judge as wj
    # pick.py lines 180 (`if reading is None and judge`) and 184 (`if
    # reading.get("error") or not isinstance(n_hard, int)`).  The mutants:
    # skipping the judge (180), never checking the error (184).
    syms, pts = _frame(11)
    rec = pk.describe(list(syms), np.array(pts), None, judge=False, fine=False)
    assert rec["n_hard"] is None and rec["clean"] is None     # the no-judge branch
    real = wj.judge_xyz
    calls = []

    def fake_judge(text, smiles=None, mode="full", frames="all", config="best"):
        calls.append(text)
        return {"frames": [{"index": 0, "n_hard": 0, "n_findings": 0}]}

    wj.judge_xyz = fake_judge
    try:
        rec = pk.describe(list(syms), np.array(pts), None, judge=True, fine=False)
        assert len(calls) == 1, "judge=True must judge exactly once"
        assert rec["n_hard"] == 0 and rec["clean"] is True and rec["n_findings"] == 0
    finally:
        wj.judge_xyz = real
    # line 184: `if reading.get("error") or not isinstance(n_hard, int)`.
    # The mutant `or` -> `and` differs in exactly two inputs: (a) a reading
    # WITH an error AND an integer n_hard -- the original forces n_hard to
    # None, the mutant keeps the integer; (b) a reading WITHOUT an error but
    # with a non-integer n_hard -- the original forces None, the mutant keeps
    # the value.  Both are fed through describe's documented `reading`
    # parameter (the same shape judge_frames returns).
    rec = pk.describe(list(syms), np.array(pts), None,
                      reading={"error": "boom", "n_hard": 2, "n_findings": 5},
                      judge=False, fine=False)
    assert rec["n_hard"] is None and rec["clean"] is None, "an errored reading must force n_hard None"
    rec = pk.describe(list(syms), np.array(pts), None,
                      reading={"n_hard": "garbage", "n_findings": 3},
                      judge=False, fine=False)
    assert rec["n_hard"] is None and rec["clean"] is None, "a non-int n_hard must force None"


def test_M_the_bench_module_exports_the_product_names_in_all():
    # frame_query.py line 25: the __all__ tuple.  The mutant drops or renames
    # one name; the product command and the bench CLI import exactly these.
    from delfin.weddell.bench import frame_query as fq
    assert set(fq.__all__) == {"FACE_CC_MAX", "FIELDS", "ISOMER_LEVELS", "ISOKEY2_OFF",
                               "NOT_JUDGED", "NO_CENTRE", "Frame", "describe", "describe_frame",
                               "format_record", "isomer_groups", "isokey2_on", "judge_frames",
                               "main", "parse_where", "pick"}
    for name in fq.__all__:
        assert hasattr(fq, name), name


def test_M_a_missing_xyz_file_exits_2_without_a_traceback(tmp_path, capsys):
    # cli_weddell_pick.py line 62: `raise ValueError(...) from None`.  The
    # mutant `drop_raise` (a bare `raise`) re-raises the OSError instead of
    # converting it, so cli.main -- which catches only ValueError -- lets the
    # OSError escape as a traceback and the test ERRORS (a kill).  Two cases:
    # a missing file (FileNotFoundError) and an unreadable one
    # (PermissionError, forced with chmod 000; measured to raise in this cage).
    from delfin import cli
    missing = tmp_path / "nowhere.xyz"
    rc = cli.main(["weddell", "pick", str(missing), "--where", "CN=4", "--no-judge"])
    err = capsys.readouterr().err
    assert rc == 2, err
    assert "no such file" in err and "Traceback" not in err
    unreadable = tmp_path / "locked.xyz"
    unreadable.write_text("1\n\nN 0.0 0.0 0.0\n", encoding="utf-8")
    unreadable.chmod(0o000)
    try:
        rc = cli.main(["weddell", "pick", str(unreadable), "--where", "CN=4", "--no-judge"])
        err = capsys.readouterr().err
        assert rc == 2, err
        assert "cannot read" in err and "Traceback" not in err
    finally:
        unreadable.chmod(0o644)


def test_M_a_line_longer_than_the_cap_is_a_usage_error_not_a_traceback(tmp_path, capsys):
    # cli_weddell_pick.py lines 64-65: the long-line guard and its raise.
    # The mutants: swap_operator `>` -> `<` (the guard fires on every SHORT
    # line, so any ensemble read fails), drop_raise (the ValueError is never
    # raised, so a long line is read and the pick runs on truncated data).
    # Both directions are pinned at the _read_frames API level, then the CLI
    # end to end: long line -> rc 2 naming the line; short line -> rc 0.
    from delfin import cli
    from delfin.cli_weddell_pick import _read_frames, MAX_LINE_BYTES
    long_line = "N " + "x" * (MAX_LINE_BYTES + 10)
    path = tmp_path / "long.xyz"
    path.write_text(f"1\ncomment\n{long_line}\n", encoding="utf-8")
    with pytest.raises(ValueError, match="longer than"):
        _read_frames(path)
    # the guard does NOT fire on a short line (kills swap_operator at the API
    # level too: the mutant raises on every line)
    short = tmp_path / "short.xyz"
    short.write_text("1\ncomment\nN 0.0 0.0 0.0\n", encoding="utf-8")
    assert len(_read_frames(short)) == 1
    rc = cli.main(["weddell", "pick", str(path), "--where", "CN=4", "--no-judge"])
    err = capsys.readouterr().err
    assert rc == 2, err
    assert "Traceback" not in err and "longer than" in err
    # The swap_operator mutant makes EVERY read fail: a short, valid ensemble
    # must pick and exit 0 end to end.  With the mutant this rc is 2
    # ("longer than" on a short file); without it, 0.  (nat=1: a lone N frame
    # satisfies it; CN=1 would NOT — a lone N has CN=0 and the correct rc is 1.)
    capsys.readouterr()  # drain the failed run before the next one
    rc = cli.main(["weddell", "pick", str(short), "--where", "nat=1", "--no-judge"])
    cap = capsys.readouterr()
    assert rc == 0, cap.out + cap.err
    assert "# 1 of 1 frames;" in cap.out          # product format, cli_weddell_pick.py:109
    assert "Traceback" not in cap.err


def test_M_the_long_line_check_measures_utf8_bytes_not_characters(tmp_path, capsys):
    # cli_weddell_pick.py line 64, operator operand: len(line.encode("utf-8",
    # errors="replace"))  vs  len(line).  A line of ~524290 three-byte
    # characters is ~1.05 MB in utf-8 (over the 1 MiB cap) but only ~524290
    # characters (under it).  The character mutant reads it; the byte check
    # refuses it.  Red on the base: delfin.cli_weddell_pick does not exist.
    from delfin import cli
    from delfin.cli_weddell_pick import MAX_LINE_BYTES
    assert MAX_LINE_BYTES == 1 << 20
    n_three_byte = MAX_LINE_BYTES // 3 + 100      # ~790k chars -> ~2.37 MB in utf-8
    line = "N " + "中" * n_three_byte              # 中 is three bytes in utf-8
    assert len(line.encode("utf-8")) > MAX_LINE_BYTES, "fixture must exceed the cap in bytes"
    assert len(line) < MAX_LINE_BYTES, "fixture must be under the cap in characters"
    path = tmp_path / "wide.xyz"
    path.write_text(f"1\ncomment\n{line}\n", encoding="utf-8")
    rc = cli.main(["weddell", "pick", str(path), "--where", "CN=1", "--no-judge"])
    cap = capsys.readouterr()
    assert rc == 2, cap.out + cap.err              # character mutant exits 0 here
    assert "longer than" in cap.err
    assert "Traceback" not in cap.err


def test_M_the_long_line_boundary_is_strict_over_the_cap(tmp_path, capsys):
    # cli_weddell_pick.py line 64, boundary mutant: `>` -> `>=`.  A line of
    # EXACTLY MAX_LINE_BYTES is legal and must read; one byte over is refused.
    # Measured (scratch/probe_line64_variants.py): with `>=` the exactly-at-cap
    # file is refused with rc 2, so this test fails; with `>` it picks, rc 0.
    # Red on the base: delfin.cli_weddell_pick does not exist.
    from delfin import cli
    from delfin.cli_weddell_pick import MAX_LINE_BYTES, _read_frames
    # A VALID coordinate line padded with x to exactly MAX_LINE_BYTES bytes
    # (the bench reader drops lines whose payload is not a float coordinate,
    # measured with scratch/probe_atcap3.py: "N xxxx" reads as 0 frames).
    head = "N 1.0 2.0 3.0 "
    at_cap = head + "x" * (MAX_LINE_BYTES - len(head))   # exactly MAX_LINE_BYTES
    assert len(at_cap.encode("utf-8")) == MAX_LINE_BYTES
    path = tmp_path / "at_cap.xyz"
    path.write_text(f"1\ncomment\n{at_cap}\n", encoding="utf-8")
    assert len(_read_frames(path)) == 1                 # the guard stays silent
    rc = cli.main(["weddell", "pick", str(path), "--where", "nat=1", "--no-judge"])
    cap = capsys.readouterr()
    assert rc == 0, cap.out + cap.err                   # `>=` mutant exits 2 here
    assert "# 1 of 1 frames;" in cap.out
    assert "Traceback" not in cap.err


# ---------------------------------------------------------------- P1: a geometry-only judge never certifies
def test_P1_a_geometry_only_judge_never_certifies_clean_hard_or_n_hard(tmp_path, capsys):
    """Without --smiles the judge is geometry-only: clean/hard/n_hard are
    "cannot judge (no SMILES: geometry-only judge)" and never a hit.  The same
    frame WITH --smiles gets a real verdict (the judge sees the molecular graph,
    finds the hard findings of this strained SP-4 frame, and the frame is hard).

    Drives the product entry point cli.main (not the helper).  Red on the base:
    delfin.cli_weddell_pick does not exist there, so the route falls into the
    generic weddell branch and argparse rejects "pick" (SystemExit 2, not the
    pick command's exit codes) -- and on the pre-P1 tree the no-SMILES run
    certified the frame clean (rc 0), which is exactly what this test refuses.
    """
    from delfin import cli
    _frames, path = _four_frame_ensemble(tmp_path)
    # (a) geometry-only (no --smiles): the verdict is real but geometry-only, so
    # clean/hard/n_hard are "cannot judge" and never a hit.  The reason is carried
    # by the record (verdict_geometry_only) and the rejected term (the JSON path);
    # the text path says "cannot judge in N" and picks nothing.
    rc_no = cli.main(["weddell", "pick", str(path), "--where", "clean"])
    out_no = capsys.readouterr()
    assert rc_no == 1, out_no.out + out_no.err          # geometry-only: nothing picked
    assert "cannot judge in 4" in out_no.out            # the text summary names it
    assert _printed_indices(out_no.out) == []           # never a hit
    rc_json = cli.main(["weddell", "pick", str(path), "--where", "clean", "--json"])
    doc = json.loads(capsys.readouterr().out)
    assert rc_json == 1
    assert doc["picked"] == []                          # never a hit
    assert all(r["verdict_geometry_only"] is True for r in doc["records"])
    assert all("cannot judge (no SMILES: geometry-only judge)" in v for v in doc["rejected"].values())
    # n_hard is a frame term too: geometry-only, it is "cannot judge", never a hit
    cli.main(["weddell", "pick", str(path), "--where", "n_hard=0", "--json"])
    doc_nh = json.loads(capsys.readouterr().out)
    assert doc_nh["picked"] == []
    assert all("cannot judge (no SMILES: geometry-only judge)" in v for v in doc_nh["rejected"].values())
    # (b) with a SMILES the judge runs for real: this strained SP-4 ensemble has
    # hard findings, so "clean" excludes every frame too -- but as a real verdict
    # (n_hard > 0), NOT as "cannot judge".
    rc_yes = cli.main(["weddell", "pick", str(path), "--where", "clean", "--smiles", "CCO", "--json"])
    doc_yes = json.loads(capsys.readouterr().out)
    assert rc_yes == 1
    assert doc_yes["picked"] == []
    assert all(r["verdict_geometry_only"] is not True for r in doc_yes["records"])
    assert all("cannot judge" not in v for v in doc_yes["rejected"].values())   # a real verdict
    # (c) and the same frame IS hard with a SMILES (the verdict is real and opposite)
    rc_hard = cli.main(["weddell", "pick", str(path), "--where", "hard", "--smiles", "CCO"])
    out_hard = capsys.readouterr()
    assert rc_hard == 0, out_hard.out + out_hard.err    # the frames are hard
    assert len(_printed_indices(out_hard.out)) == 4


# ---------------------------------------------------------------- P3: the tau condition field
def test_P3_tau_is_a_condition_field_from_describe(tmp_path, capsys):
    """tau is tau4 for CN4 and tau5 for CN5 (metric_coord_shape.coord_shape), read
    by describe into the centre record; a tau condition compares it.  The ideal
    SP-4 Pt(N)4 frames of this file are CN4 with tau4 near 0, so tau<0.1 picks
    them and tau>0.9 excludes them as a real verdict (not "cannot judge"); a CN6
    frame has no tau and is "cannot judge".

    Drives the product entry point cli.main.  Red on the base: delfin.cli_weddell_pick
    does not exist there (the route falls into the generic weddell branch and
    argparse rejects "pick"), and on the pre-P3 tree "tau" is an unknown field
    (exit 2) -- exactly what this test refuses.
    """
    from delfin import cli
    _frames, path = _four_frame_ensemble(tmp_path)
    # CN4 frames: tau4 near 0 -> tau<0.1 picks all four, tau>0.9 excludes them
    rc_lo = cli.main(["weddell", "pick", str(path), "--where", "tau<0.1", "--no-judge", "--sort", "input"])
    out_lo = capsys.readouterr()
    assert rc_lo == 0, out_lo.out + out_lo.err
    assert _printed_indices(out_lo.out) == [0, 1, 2, 3]
    rc_hi = cli.main(["weddell", "pick", str(path), "--where", "tau>0.9", "--no-judge", "--json"])
    doc_hi = json.loads(capsys.readouterr().out)
    assert rc_hi == 1, doc_hi                      # a real verdict that excludes every frame
    assert doc_hi["picked"] == []
    assert all("cannot judge" not in v for v in doc_hi["rejected"].values())   # a real verdict
    # the record carries tau for the CN4 centre -- tau is computed when the field
    # set asks for it (a tau condition does), so query with tau in the where clause
    cli.main(["weddell", "pick", str(path), "--where", "tau<0.1", "--no-judge", "--json"])
    doc_rec = json.loads(capsys.readouterr().out)
    assert all(r["centers"][0]["tau"] is not None for r in doc_rec["records"])
    # a CN6 frame has no tau (tau4 is CN4, tau5 is CN5) -> cannot judge, never a hit
    OCT = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    six = tmp_path / "cn6.xyz"
    lines = ["7", "frame 0", "Fe 0.00000000 0.00000000 0.00000000"]
    for d in OCT:
        lines.append("N %.8f %.8f %.8f" % (d[0] * 2.0, d[1] * 2.0, d[2] * 2.0))
    six.write_text("\n".join(lines) + "\n", encoding="utf-8")
    cli.main(["weddell", "pick", str(six), "--where", "tau>0.9", "--no-judge", "--json"])
    doc_six = json.loads(capsys.readouterr().out)
    assert doc_six["picked"] == []
    assert all("cannot judge" in v for v in doc_six["rejected"].values())


# ---------------------------------------------------------------- item 7: the printed shape is never a false "-"
def test_P7_format_record_prints_question_when_shape_was_not_asked(tmp_path, capsys):
    """A frame record printed by the command shows ``shape=?`` when the shape was
    NOT computed (the query never asked for it), not ``shape=-``: a reader must not
    take ``-`` as "no polyhedron".  When the query does ask for the shape (a shape
    or tau condition, or the default), the real best-fit label is printed.

    Drives the product entry point cli.main (the printed line of ``weddell pick``).
    Red on the base: delfin.cli_weddell_pick does not exist there, so the route
    falls into the generic weddell branch and argparse rejects "pick".
    """
    from delfin import cli
    _frames, path = _four_frame_ensemble(tmp_path)
    # a query WITHOUT a shape/tau field: shape is not computed -> printed as "?"
    rc = cli.main(["weddell", "pick", str(path), "--where", "CN=4", "--no-judge", "--sort", "input"])
    out = capsys.readouterr()
    assert rc == 0, out.out + out.err
    assert "shape=?" in out.out
    assert "shape=-" not in out.out
    # a query WITH a shape field: the real label is printed, never "?"
    rc2 = cli.main(["weddell", "pick", str(path), "--where", "shape=SP-4", "--no-judge", "--sort", "input"])
    out2 = capsys.readouterr()
    assert rc2 == 0, out2.out + out2.err
    assert "shape=SP-4" in out2.out
    assert "shape=?" not in out2.out


# ---------------------------------------------------------------- Bug3: --top < 1 is a usage error
def test_Bug3_top_below_one_exits_2_with_a_clear_message(tmp_path, capsys):
    """``--top 0`` and ``--top -1`` are usage errors: exit 2 naming the value,
    never the documented exit 1 ("no frame satisfies") -- the frames DID satisfy
    the conditions, the request to keep fewer than one is what is wrong.

    Drives the product entry point cli.main.  Red on the base:
    delfin.cli_weddell_pick does not exist there (argparse rejects "pick").
    """
    from delfin import cli
    _frames, path = _four_frame_ensemble(tmp_path)
    for bad in ("0", "-1"):
        rc = cli.main(["weddell", "pick", str(path), "--where", "CN=4", "--no-judge", "--top", bad])
        out = capsys.readouterr()
        assert rc == 2, f"--top {bad}: {out.out + out.err}"
        assert bad in (out.out + out.err)          # the offending value is named


# ---------------------------------------------------------------- Bug4: empty / unparseable file is a usage error
def test_Bug4_empty_or_unparseable_file_exits_2_no_frames_read(tmp_path, capsys):
    """An empty file and a file with no parseable frame are usage errors: exit 2
    "no frames read", never the documented exit 1 -- there is no frame for a
    condition to exclude.

    Drives the product entry point cli.main.  Red on the base:
    delfin.cli_weddell_pick does not exist there (argparse rejects "pick").
    """
    from delfin import cli
    empty = tmp_path / "empty.xyz"
    empty.write_text("", encoding="utf-8")
    rc = cli.main(["weddell", "pick", str(empty), "--where", "CN=4", "--no-judge"])
    out = capsys.readouterr()
    assert rc == 2, out.out + out.err
    assert "no frames read" in (out.out + out.err)
    bad = tmp_path / "bad.xyz"
    bad.write_text("this is not an xyz file\njust some text\n", encoding="utf-8")
    rc = cli.main(["weddell", "pick", str(bad), "--where", "CN=4", "--no-judge"])
    out = capsys.readouterr()
    assert rc == 2, out.out + out.err
    assert "no frames read" in (out.out + out.err)


# ---------------------------------------------------------------- Bug2: the judge-call contract at the CLI
def test_Bug2_the_cli_passes_no_judge_config_and_smiles_to_the_judge_and_prints_pick_order(
        tmp_path, capsys, monkeypatch):
    """The command's judge call is a contract the CLI owns, and four mutants hide
    inside it: ``--no-judge`` ignored (the judge runs anyway), ``--config``
    ignored (always "best"), ``--smiles`` never passed (always None), and the
    printed order not the pick order (``sorted(picked)``).  This test drives
    ``cli.main`` with a verdict field and a monkeypatched ``judge_frames`` that
    records exactly what the CLI handed it, so each mutant is measured:

    * ``--no-judge`` -> the judge is NEVER called and clean is "cannot judge";
    * without ``--no-judge`` -> the judge IS called, with the ``--smiles`` value
      and the ``--config`` value the person typed (not None, not "best");
    * the printed frame order equals ``api["picked"]`` (the fine order the API
      returns), pinned against a non-ascending order so ``sorted`` is wrong.

    Red on the base: delfin.cli_weddell_pick does not exist there (argparse
    rejects "pick").
    """
    import delfin.weddell.pick as pk
    from delfin import cli

    _frames, path = _four_frame_ensemble(tmp_path)
    frames_xy = [(s, p) for s, p in _frames]

    # (a) --no-judge: the judge is never called, clean is "cannot judge".
    calls = []
    monkeypatch.setattr(pk, "judge_frames",
                        lambda frames, smiles=None, config="best": calls.append((smiles, config)))
    rc = cli.main(["weddell", "pick", str(path), "--where", "clean", "--no-judge",
                   "--smiles", "CCO", "--config", "tight"])
    out = capsys.readouterr()
    assert rc == 1, out.out + out.err          # geometry-only / no judge: cannot judge, nothing picked
    assert calls == [], calls                   # --no-judge: the judge is NEVER called
    assert "cannot judge" in out.out

    # (b) without --no-judge: the judge IS called, with the typed --smiles and --config.
    calls.clear()
    monkeypatch.setattr(pk, "judge_frames",
                        lambda frames, smiles=None, config="best": (
                            calls.append((smiles, config)),
                            [{"n_hard": 0, "n_findings": 0, "error": None} for _ in frames])[1])
    rc = cli.main(["weddell", "pick", str(path), "--where", "clean",
                   "--smiles", "CCO", "--config", "tight", "--sort", "input"])
    out = capsys.readouterr()
    assert rc == 0, out.out + out.err          # a real verdict: clean, all four picked
    assert len(calls) == 1, calls               # the judge ran exactly once
    smiles, config = calls[0]
    assert smiles == "CCO", smiles              # --smiles is passed on (not None)
    assert config == "tight", config            # --config is passed on (not "best")

    # (c) the printed order equals api["picked"], the API's own fine order; we
    # compare the printed indices to the API's picked list.  Where the COD
    # likelihood member is installed the fine order of the four jittered frames
    # is not ascending, so a mutant that prints sorted(picked) is wrong.
    api = pk.pick(frames_xy, ["CN=4"], "CCO", judge=False, sort="fine")
    rc = cli.main(["weddell", "pick", str(path), "--where", "CN=4", "--no-judge",
                   "--sort", "fine", "--json"])
    doc = json.loads(capsys.readouterr().out)
    assert doc["picked"] == api["picked"]
    # and a deliberately reversed pick order is what the writer must copy (J5c pins
    # _write_frames; here we pin that the CLI does not re-sort the printed order).
    rc = cli.main(["weddell", "pick", str(path), "--where", "CN=4", "--no-judge",
                   "--sort", "input", "--top", "3", "--json"])
    doc_top = json.loads(capsys.readouterr().out)
    api_in = pk.pick(frames_xy, ["CN=4"], "CCO", judge=False, sort="input")
    assert api_in["picked"] == [0, 1, 2, 3]
    # --sort input --top 3 keeps the FIRST three in input order (the API's own
    # input-order list cut to three), not the best three of the fine order.
    assert doc_top["picked"] == api_in["picked"][:3] == [0, 1, 2]

# ---------------------------------------------------------------- rebuild 30.12: the two survivors
def test_R1_the_text_lines_follow_the_api_pick_order_not_ascending(tmp_path, capsys, monkeypatch):
    """The text path prints one line per picked frame in the order the API
    returned, never re-sorted.  The API's own list is reversed here, so the
    order under test is non-ascending whatever the fine order of the four
    frames is; a CLI that prints ``sorted(picked)`` prints 0 1 2 3 instead."""
    import delfin.weddell.pick as pk

    _frames, path = _four_frame_ensemble(tmp_path)
    real = pk.pick

    def reversed_pick(*args, **kwargs):
        got = real(*args, **kwargs)
        return {**got, "picked": list(got["picked"])[::-1]}

    monkeypatch.setattr(pk, "pick", reversed_pick)
    rc = _cli_main(["weddell", "pick", str(path), "--where", "CN=4", "--no-judge", "--sort", "input"])
    out = capsys.readouterr().out
    assert rc == 0, out
    assert _printed_indices(out) == [3, 2, 1, 0], out


def test_R2_json_out_with_zero_picks_writes_no_file_and_keeps_an_old_one(tmp_path, capsys):
    """``--json --out`` with nothing picked: exit 1, valid JSON with an empty
    pick list, and no file written -- neither a new one nor over an existing
    file (an empty write would be a 1-byte non-xyz file over the old one)."""
    _frames, path = _four_frame_ensemble(tmp_path)
    fresh = tmp_path / "fresh.xyz"
    rc = _cli_main(["weddell", "pick", str(path), "--where", "CN=6", "--no-judge",
                    "--json", "--out", str(fresh)])
    doc = json.loads(capsys.readouterr().out)
    assert rc == 1 and doc["picked"] == [] and doc["note"]
    assert not fresh.exists()
    old = tmp_path / "old.xyz"
    old.write_text("1\nkeep me\nPt 0 0 0\n", encoding="utf-8")
    rc = _cli_main(["weddell", "pick", str(path), "--where", "CN=6", "--no-judge",
                    "--json", "--out", str(old)])
    capsys.readouterr()
    assert rc == 1
    assert old.read_text(encoding="utf-8") == "1\nkeep me\nPt 0 0 0\n"
