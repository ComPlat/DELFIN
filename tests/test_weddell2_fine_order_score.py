"""WEDDELL fine order (bench): a continuous, non-saturating number per frame.

F is the mean of s = -ln q over every internal coordinate the COD coordinate
likelihood reads (ML, LML, MDX, B, A, T).  It orders frames; it never judges:
no finding, no n_hard.  The always-on tests use a small table built from the
two CC0 COD frames in tests/data/cod_coord_golden/ (see
_weddell2_fine_support.py); the tests on the full COD table are skipped when
the shared folder is not mounted.
"""
from __future__ import annotations

import math
import os
import subprocess
import sys

import numpy as np
import pytest

import _weddell2_fine_support as sup
from conftest import child_env

try:                                   # the member is not on every branch yet (see the support module)
    from delfin.weddell.detectors.cod_coord_likelihood import CodCoordTable, score_frame
except ImportError:
    CodCoordTable = score_frame = None

CHANNELS = ("ML", "LML", "MDX", "B", "A", "T")
needs_local = pytest.mark.skipif(not sup.HAVE_LOCAL, reason=sup.NO_LOCAL_REASON)


@pytest.fixture(scope="module")
def small_table_path(tmp_path_factory):
    if not sup.HAVE_SMALL_TABLE:
        pytest.skip(sup.NO_TABLE_REASON)
    return sup.build_small_table(str(tmp_path_factory.mktemp("fine_table")))


@pytest.fixture(scope="module")
def small_table(small_table_path):
    return CodCoordTable(small_table_path)


def _fo_mod():
    import delfin.weddell.bench.fine_order as fo
    return fo


def test_the_record_carries_every_promised_field(small_table):
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    rec = _fo_mod().fine_score(syms, pts, small_table)
    assert rec["judged"] is True
    for key in ("F", "F_met", "F_lig", "Z", "max", "n", "unjudged", "channels"):
        assert key in rec, key
    assert set(rec["channels"]) == set(CHANNELS)
    assert rec["n"] > 20
    assert rec["n"] == sum(c["n"] for c in rec["channels"].values())
    assert rec["max"]["s"] >= rec["F"]
    assert rec["max"]["type"] in CHANNELS and len(rec["max"]["atoms"]) >= 2


def test_F_is_the_mean_of_the_likelihood_members_own_surprises(small_table):
    # The number is an aggregation of score_frame, not a second reading.
    for name in sup.LOCAL_FRAMES:
        syms, pts = sup.read_frame(name)
        rows, unjudged = score_frame(small_table, syms, pts)
        s = [r[3] for r in rows]
        rec = _fo_mod().fine_score(syms, pts, small_table)
        assert rec["n"] == len(s) and rec["unjudged"] == unjudged
        assert rec["F"] == pytest.approx(sum(s) / len(s), abs=1e-12)
        met = [r[3] for r in rows if r[0] in ("ML", "LML", "MDX")]
        lig = [r[3] for r in rows if r[0] in ("B", "A", "T")]
        assert rec["F_met"] == pytest.approx(sum(met) / len(met), abs=1e-12)
        assert rec["F_lig"] == pytest.approx(sum(lig) / len(lig), abs=1e-12)
        assert rec["Z"] == pytest.approx((sum(s) - len(s)) / math.sqrt(len(s)), abs=1e-12)
        assert rec["max"]["s"] == pytest.approx(max(s), abs=1e-12)
        total = sum(c["n"] * c["mean"] for c in rec["channels"].values() if c["n"])
        assert total == pytest.approx(sum(s), abs=1e-9)


@pytest.mark.parametrize("name", sup.LOCAL_FRAMES)
def test_F_is_invariant_to_atom_order_rotation_translation_and_mirror(small_table, name):
    syms, pts = sup.read_frame(name)
    ref = _fo_mod().fine_score(syms, pts, small_table)
    for label, (s2, p2) in sup.variants(syms, pts).items():
        got = _fo_mod().fine_score(s2, p2, small_table)
        assert got["n"] == ref["n"] and got["unjudged"] == ref["unjudged"], label
        for key in ("F", "F_met", "F_lig", "Z"):
            assert abs(got[key] - ref[key]) < 1e-9, (label, key)
        assert abs(got["max"]["s"] - ref["max"]["s"]) < 1e-9, label
        for ch in CHANNELS:
            assert got["channels"][ch]["n"] == ref["channels"][ch]["n"], (label, ch)


def _fo_pull_bond(pts, i, j, delta):
    """Move atom j away from atom i by delta along the bond."""
    out = pts.copy()
    u = pts[j] - pts[i]
    out[j] = pts[j] + u * (delta / np.linalg.norm(u))
    return out


def test_a_stretched_bond_raises_F_and_more_stretch_raises_it_more(small_table):
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    rows, _ = score_frame(small_table, syms, pts)
    base = _fo_mod().fine_score(syms, pts, small_table)["F"]
    tried = {"ML": 0, "B": 0}
    for typ in ("ML", "B"):
        for r in [r for r in rows if r[0] == typ][:3]:
            i, j = r[1]
            f1 = _fo_mod().fine_score(syms, _fo_pull_bond(pts, i, j, 0.10), small_table)["F"]
            f2 = _fo_mod().fine_score(syms, _fo_pull_bond(pts, i, j, 0.25), small_table)["F"]
            assert f1 > base + 1e-6, (typ, r[1])
            assert f2 > f1, (typ, r[1])
            tried[typ] += 1
    assert tried["ML"] >= 2 and tried["B"] == 3, tried


def test_F_does_not_saturate_between_two_clean_looking_frames(small_table):
    # The reason the number exists: a small and a smaller distortion get different values.
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    rng = np.random.RandomState(3)
    noise = rng.normal(0.0, 1.0, pts.shape)
    vals = [_fo_mod().fine_score(syms, pts + a * noise, small_table)["F"] for a in (0.0, 0.01, 0.03, 0.06)]
    assert vals == sorted(vals) and len(set(round(v, 3) for v in vals)) == 4


def _fo_ensemble(seed=5):
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    rng = np.random.RandomState(seed)
    frames = [(syms, pts)]
    for a in (0.01, 0.02, 0.04, 0.07, 0.11, 0.16):
        frames.append((syms, pts + a * rng.normal(0.0, 1.0, pts.shape)))
    return frames


def test_the_order_does_not_depend_on_the_order_the_frames_arrive_in(small_table):
    fo = _fo_mod()
    frames = _fo_ensemble()
    order = fo.order_frames_fine(frames, table=small_table)
    assert sorted(order) == list(range(len(frames)))
    assert order[0] == 0                       # the undistorted crystal frame is first
    best_first = [frames[k][1].tobytes() for k in order]
    for seed in (1, 2, 3):
        perm = list(np.random.RandomState(seed).permutation(len(frames)))
        shuffled = [frames[k] for k in perm]
        got = fo.order_frames_fine(shuffled, table=small_table)
        assert [shuffled[k][1].tobytes() for k in got] == best_first, seed


def test_hard_findings_of_a_reading_stay_the_first_key(small_table):
    # F only orders inside the verdict the judge already gave; it never overrules it.
    fo = _fo_mod()
    frames = _fo_ensemble()
    readings = [{"n_hard": 1}] + [{"n_hard": 0} for _ in frames[1:]]
    order = fo.order_frames_fine(frames, table=small_table, readings=readings)
    assert order[-1] == 0
    readings[3] = {"error": "not judged"}
    order = fo.order_frames_fine(frames, table=small_table, readings=readings)
    assert order[-1] == 3 and order[-2] == 0


@needs_local
def test_without_a_table_the_score_cannot_judge_and_nothing_breaks(monkeypatch, tmp_path):
    sup.no_table(monkeypatch, tmp_path)
    fo = _fo_mod()
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    rec = fo.fine_score(syms, pts)
    assert rec["judged"] is False and rec["F"] is None and rec["Z"] is None
    assert "cannot judge" in rec["reason"]
    assert rec["n"] == 0 and "findings" not in rec
    frames = _fo_ensemble()
    assert fo.order_frames_fine(frames) == list(range(len(frames)))   # nothing to order by


def test_without_the_member_or_a_table_every_frame_cannot_judge(monkeypatch, tmp_path):
    # Runs on every branch: with the member missing the reason names the member, with the member
    # present and no table it names the table; either way nothing is ordered and nothing breaks.
    sup.no_table(monkeypatch, tmp_path)
    fo = _fo_mod()
    syms = ["Cu", "N", "N", "N", "N"]
    pts = np.array([[0, 0, 0], [2.0, 0, 0], [-2.0, 0, 0], [0, 2.0, 0], [0, -2.0, 0]], float)
    rec = fo.fine_score(syms, pts)
    assert rec["judged"] is False and rec["F"] is None and rec["reason"].startswith("cannot judge")
    assert rec["reason"] == (fo.NO_TABLE if sup.HAVE_MEMBER else fo.NO_MEMBER)
    assert fo.order_frames_fine([(syms, pts * 1.05), (syms, pts)]) == [0, 1]


def test_a_frame_without_any_coordinate_cannot_be_judged(small_table):
    rec = _fo_mod().fine_score(["He"], np.zeros((1, 3)), small_table)
    assert rec["judged"] is False and rec["F"] is None and "cannot judge" in rec["reason"]
    rec = _fo_mod().fine_score([], np.zeros((0, 3)), small_table)
    assert rec["judged"] is False


def test_the_score_never_appears_in_findings_and_never_changes_a_verdict(small_table):
    import delfin.weddell.detectors.full_verdict as fv
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[1])
    registry_before = [row[0] for row in fv._REGISTRY]
    before = fv.run_full(list(syms), pts.copy())
    fo = _fo_mod()
    rec = fo.fine_score(syms, pts, small_table)
    fo.order_frames_fine([(syms, pts), (syms, pts + 0.01)], table=small_table)
    after = fv.run_full(list(syms), pts.copy())
    assert [row[0] for row in fv._REGISTRY] == registry_before
    assert after["n_hard"] == before["n_hard"] and after["n_findings"] == before["n_findings"]
    assert [f["type"] for f in after["findings"]] == [f["type"] for f in before["findings"]]
    assert not any("fine" in str(f.get("type", "")).lower() for f in after["findings"])
    for banned in ("findings", "n_hard", "hard", "severity", "verdict"):
        assert banned not in rec, banned


def test_the_bench_module_is_not_wired_into_any_shipped_path():
    # Step A adds an instrument only: no selection, no SORT FRAMES, no detector reads it.
    # Other bench modules may have their own switched readers (bench/explain is read by
    # common/weddell_judge.py behind WEDDELL2_EXPLAIN); this test names the modules of
    # this step, so it pins exactly what step A promises.
    # The frame query is a PRODUCT command since wf-pick-cli: delfin/weddell/pick.py
    # holds the implementation and delfin/cli_weddell_pick.py the command; both are
    # named here.  No selection, SORT FRAMES or detector path reads any bench module.
    root = os.path.dirname(sup.HERE)
    step_a = ("fine_order", "frame_query", "isomer_key2", "crystal_decoys", "stereo_extra")
    allowed = {os.path.join(root, "delfin", "weddell", "pick.py"),
               os.path.join(root, "delfin", "cli_weddell_pick.py")}
    hits = []
    for base, _dirs, files in os.walk(os.path.join(root, "delfin")):
        if os.path.join("weddell", "bench") in base:
            continue
        for f in files:
            if f.endswith(".py"):
                with open(os.path.join(base, f), encoding="utf-8", errors="replace") as fh:
                    text = fh.read()
                if any(name in text for name in step_a):
                    path = os.path.join(base, f)
                    if path not in allowed:
                        hits.append(path)
    assert hits == []


def test_the_command_line_prints_one_line_per_frame(small_table_path, tmp_path):
    frames = _fo_ensemble()
    ens = tmp_path / "ens.xyz"
    ens.write_text("".join(sup.xyz_text(s, p, f"frame {k}") for k, (s, p) in enumerate(frames)))
    run = subprocess.run([sys.executable, "-m", "delfin.weddell.bench.fine_order", str(ens),
                          "--table", small_table_path],
                         capture_output=True, text=True, env=child_env(tmp_path), cwd=os.path.dirname(sup.HERE))
    assert run.returncode == 0, run.stderr
    lines = [ln for ln in run.stdout.splitlines() if ln and not ln.startswith("#")]
    assert len(lines) == len(frames)
    assert lines[0].split()[0] == "0" and lines[0].split()[1] == "1"     # frame 0, rank 1
    assert all("F=" in ln for ln in lines)


def test_the_command_line_says_cannot_judge_without_a_table(tmp_path):
    syms = ["Cu", "N", "N", "N", "N"]
    pts = np.array([[0, 0, 0], [2.0, 0, 0], [-2.0, 0, 0], [0, 2.0, 0], [0, -2.0, 0]], float)
    ens = tmp_path / "ens.xyz"
    ens.write_text(sup.xyz_text(syms, pts) + sup.xyz_text(syms, pts * 1.05))
    env = {k: v for k, v in child_env(tmp_path).items()
           if k not in ("WEDDELL2_COD_COORD_TABLE", "DELFIN_CRYSTAL_TABLES_DIR")}
    env["WEDDELL2_COD_COORD_TABLE"] = "none"         # the shipped COD table off too
    run = subprocess.run([sys.executable, "-m", "delfin.weddell.bench.fine_order", str(ens)],
                         capture_output=True, text=True, env=env, cwd=os.path.dirname(sup.HERE))
    assert run.returncode == 0, run.stderr
    lines = [ln for ln in run.stdout.splitlines() if ln and not ln.startswith("#")]
    assert len(lines) == 2 and all("cannot judge" in ln for ln in lines)


# ------------------------------------------------------------------ full COD table (shared folder)
needs_shared = pytest.mark.skipif(
    not (sup.HAVE_MEMBER and os.path.exists(sup.SHARED_TABLE) and os.path.isdir(sup.GOLDEN_DIR)),
    reason="likelihood member, shared COD table or golden frames not present")


def _fo_golden_originals():
    return sorted(f for f in os.listdir(sup.GOLDEN_DIR) if f.endswith(".xyz") and "_" not in f)


@needs_shared
def test_F_is_of_order_one_on_the_cod_golden_crystals():
    # s = -ln q of a crystal coordinate is Exp(1) distributed: its mean is about 1.
    table = CodCoordTable(sup.SHARED_TABLE)
    vals = []
    for name in _fo_golden_originals():
        syms, pts = sup.read_frame(os.path.join(sup.GOLDEN_DIR, name))
        rec = _fo_mod().fine_score(syms, pts, table)
        assert rec["judged"], name
        vals.append(rec["F"])
    assert len(vals) == 24
    assert 0.5 < float(np.median(vals)) < 1.6
    assert all(0.2 < v < 4.0 for v in vals), sorted(vals)


@needs_shared
def test_every_planted_golden_copy_scores_worse_than_its_crystal():
    table = CodCoordTable(sup.SHARED_TABLE)
    n = 0
    for name in _fo_golden_originals():
        syms, pts = sup.read_frame(os.path.join(sup.GOLDEN_DIR, name))
        base = _fo_mod().fine_score(syms, pts, table)["F"]
        for tag in ("_sc112", "_ccm025"):
            s2, p2 = sup.read_frame(os.path.join(sup.GOLDEN_DIR, name[:-4] + tag + ".xyz"))
            assert _fo_mod().fine_score(s2, p2, table)["F"] > base, (name, tag)
            n += 1
    assert n == 48


@needs_shared
def test_invariance_holds_on_the_full_table_too():
    table = CodCoordTable(sup.SHARED_TABLE)
    for name in _fo_golden_originals()[:6]:
        syms, pts = sup.read_frame(os.path.join(sup.GOLDEN_DIR, name))
        ref = _fo_mod().fine_score(syms, pts, table)["F"]
        for label, (s2, p2) in sup.variants(syms, pts).items():
            assert abs(_fo_mod().fine_score(s2, p2, table)["F"] - ref) < 1e-9, (name, label)


# ------------------------------------------------------------------ torsion over a linear fragment
def _fo_nitrile():
    """Cu-N#C-C-C with an exactly linear N-C-C: the torsion N-C-C-C has no defined value."""
    syms = ["Cu", "N", "C", "C", "C", "O"]
    pts = np.array([[0.0, 0.0, 0.0], [1.95, 0.0, 0.0], [3.10, 0.0, 0.0], [4.56, 0.0, 0.0],
                    [5.08, 1.44, 0.0], [6.45, 1.60, 0.35]])
    return syms, pts


def test_a_torsion_over_a_linear_fragment_is_not_counted(small_table):
    # Found by the COD dev measurement (1 of 2000 crystals): a torsion whose inner angle is
    # 180 degrees has a rounding-noise value that changed F under a rotation.  The member leaves
    # it out of its rows (and its table) and counts it; F reads that count through the member's
    # stable reading score_frame_detail.
    from delfin.weddell.detectors.cod_coord_likelihood import _ang, rx_coords, score_frame_detail
    syms, pts = _fo_nitrile()
    seen = []
    every = [c for c in rx_coords(syms, pts, ill_defined=seen) if c[0] == "T"]
    assert len(every) == 1 and len(seen) == 1
    assert max(_ang(pts, *seen[0][:3]), _ang(pts, *seen[0][1:])) > 179.0
    rows, _ = score_frame(small_table, syms, pts)
    assert len([r for r in rows if r[0] == "T"]) == 1
    assert score_frame_detail(small_table, syms, pts)["ill_defined"] == 1
    rec = _fo_mod().fine_score(syms, pts, small_table)
    assert rec["ill_defined"] == 1
    assert rec["n"] == len(rows) and rec["channels"]["T"]["n"] == 1
    kept = [r[3] for r in rows]
    assert rec["F"] == pytest.approx(sum(kept) / len(kept), abs=1e-12)
    for label, (s2, p2) in sup.variants(syms, pts).items():
        got = _fo_mod().fine_score(s2, p2, small_table)
        assert got["n"] == rec["n"] and got["ill_defined"] == 1, label
        assert abs(got["F"] - rec["F"]) < 1e-9, label
