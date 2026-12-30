"""WEDDELL frame query (bench): pick the frames of an ensemble that have asked-for properties.

Scope of this step: geometric windows only -- coordination number, polyhedron
label of the eye, donor set, metal-ligand distances, hapticity, the judge's
hard-finding flag and the fine-order number F.  Isomer labels (cis/trans,
fac/mer, Delta/Lambda) are not offered here.

The four checks the plan asks for:
  P1  constructed truth: frames built with a known label, precision and recall
      per property with the denominator in the assertion;
  P2  crystals: the reading agrees with a second, independent reading (the
      distance graph of the COD likelihood) on COD frames;
  P3  invariance: the record is the same after permutation, rotation,
      translation and mirror (this step has no chirality field);
  P4  counter-check: a property no frame has gives nothing and says which
      condition excluded everything; a planted frame gives exactly that frame.
"""
from __future__ import annotations

import math
import os
import re
import subprocess
import sys

import numpy as np
import pytest

import _weddell2_fine_support as sup
from conftest import child_env

try:                                   # the member is not on every branch yet (see the support module)
    from delfin.weddell.detectors.cod_coord_likelihood import CodCoordTable, rx_coords
except ImportError:
    CodCoordTable = rx_coords = None

needs_member = pytest.mark.skipif(not (sup.HAVE_MEMBER and sup.HAVE_LOCAL),
                                  reason=sup.NO_MEMBER_REASON + " / " + sup.NO_LOCAL_REASON)
needs_local = pytest.mark.skipif(not sup.HAVE_LOCAL, reason=sup.NO_LOCAL_REASON)


def _fq_mod():
    import delfin.weddell.bench.frame_query as fq
    return fq


@pytest.fixture(scope="module")
def small_table_path(tmp_path_factory):
    if not sup.HAVE_SMALL_TABLE:
        pytest.skip(sup.NO_TABLE_REASON)
    return sup.build_small_table(str(tmp_path_factory.mktemp("query_table")))


@pytest.fixture(scope="module")
def small_table(small_table_path):
    return CodCoordTable(small_table_path)


# ------------------------------------------------------------------ constructed truth (P1)
_S3 = math.sqrt(3.0) / 2.0
_T = 1.0 / math.sqrt(3.0)
#: Ideal vertex directions written down here, independent of the eye's own reference set.
IDEAL = {
    "L-2": [(0, 0, 1), (0, 0, -1)],
    "TP-3": [(1, 0, 0), (-0.5, _S3, 0), (-0.5, -_S3, 0)],
    "T-4": [(_T, _T, _T), (_T, -_T, -_T), (-_T, _T, -_T), (-_T, -_T, _T)],
    "SP-4": [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)],
    "TBP-5": [(0, 0, 1), (0, 0, -1), (1, 0, 0), (-0.5, _S3, 0), (-0.5, -_S3, 0)],
    "SPY-5": [(0, 0, 1), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)],
    "OC-6": [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)],
}
DIST = {"N": 2.00, "O": 2.05, "Cl": 2.30, "P": 2.28}
DONOR_PATTERNS = ("N", "NO", "NCl", "NOP")
METALS = ("Fe", "Cu", "Pd")


def _fq_constructed():
    """[(label dict, symbols, coords)]: bare ML_n centres of known shape, donors and distances."""
    out = []
    rng = np.random.RandomState(11)
    for shape, dirs in IDEAL.items():
        for pat_i, pattern in enumerate(DONOR_PATTERNS):
            for rep, metal in enumerate(METALS):
                # the pattern is read element by element ("NCl" = N, Cl alternating over the vertices)
                tokens = sorted((t for t in ("Cl", "N", "O", "P") if t in pattern), key=pattern.index)
                donors = [tokens[k % len(tokens)] for k in range(len(dirs))]
                stretch = 1.0 + 0.05 * rep                      # three known distance sets
                pts = [np.zeros(3)]
                for d, e in zip(dirs, donors):
                    v = np.array(d, float)
                    pts.append(v / np.linalg.norm(v) * DIST[e] * stretch)
                pts = np.array(pts) + rng.normal(0.0, 0.005, (len(dirs) + 1, 3))
                rot = sup.rotation(100 * pat_i + 10 * rep + len(dirs))
                pts = pts @ rot.T + rng.normal(0.0, 3.0, 3)
                syms = [metal] + donors
                perm = rng.permutation(len(syms))
                label = {"shape": shape, "CN": len(dirs), "M": metal,
                         "donors": {e: donors.count(e) for e in set(donors)},
                         "ML": {e: DIST[e] * stretch for e in set(donors)}}
                out.append((label, [syms[i] for i in perm], pts[perm]))
    return out


def _fq_precision_recall(truth, picked):
    truth, picked = set(truth), set(picked)
    hit = len(truth & picked)
    return hit, len(picked), len(truth)


def test_P1_constructed_frames_are_picked_by_cn_shape_donors_and_distance():
    fq = _fq_mod()
    built = _fq_constructed()
    frames = [(s, p) for _l, s, p in built]
    assert len(frames) == 84
    checked = 0
    queries = []
    for cn in (2, 3, 4, 5, 6):
        queries.append((f"CN={cn}", [k for k, (lab, _s, _p) in enumerate(built) if lab["CN"] == cn]))
    for shape in IDEAL:
        queries.append((f"shape={shape}", [k for k, (lab, _s, _p) in enumerate(built) if lab["shape"] == shape]))
    for metal in METALS:
        queries.append((f"M={metal}", [k for k, (lab, _s, _p) in enumerate(built) if lab["M"] == metal]))
    queries.append(("n(Cl)>=2", [k for k, (lab, _s, _p) in enumerate(built) if lab["donors"].get("Cl", 0) >= 2]))
    queries.append(("n(P)=0; CN=6", [k for k, (lab, _s, _p) in enumerate(built)
                                    if lab["donors"].get("P", 0) == 0 and lab["CN"] == 6]))
    queries.append(("donors=N2O2", [k for k, (lab, _s, _p) in enumerate(built) if lab["donors"] == {"N": 2, "O": 2}]))
    queries.append(("donors=O2N2; shape=SP-4", [k for k, (lab, _s, _p) in enumerate(built)
                                               if lab["donors"] == {"N": 2, "O": 2} and lab["shape"] == "SP-4"]))
    # distance window: the constructed N distances are 2.00, 2.10, 2.20 (jitter 0.005 per coordinate)
    queries.append(("ML(N)<2.05", [k for k, (lab, _s, _p) in enumerate(built) if lab["ML"]["N"] < 2.05]))
    queries.append(("ML(N)>2.15", [k for k, (lab, _s, _p) in enumerate(built) if lab["ML"]["N"] > 2.15]))
    queries.append(("ML(P)>2.2; ML(P)<2.34", [k for k, (lab, _s, _p) in enumerate(built)
                                             if "P" in lab["ML"] and lab["ML"]["P"] < 2.34]))
    for where, truth in queries:
        got = fq.pick(frames, where)
        hit, n_picked, n_truth = _fq_precision_recall(truth, got["picked"])
        assert n_truth > 0, where
        assert hit / max(1, n_picked) >= 0.99, (where, "precision", hit, n_picked)
        assert hit / n_truth >= 0.99, (where, "recall", hit, n_truth)
        checked += 1
    assert checked == 22


def _fq_ferrocene(tilt=0.0):
    """Fe between two C5H5 rings (eta-5 faces), built from numbers."""
    syms, pts = ["Fe"], [np.zeros(3)]
    for sign in (1.0, -1.0):
        for k in range(5):
            a = 2.0 * math.pi * k / 5.0 + (0.0 if sign > 0 else math.pi / 5.0)
            syms.append("C")
            pts.append(np.array([1.21 * math.cos(a), 1.21 * math.sin(a), sign * 1.65]))
            syms.append("H")
            pts.append(np.array([2.29 * math.cos(a), 2.29 * math.sin(a), sign * (1.65 + tilt)]))
    return syms, np.array(pts)


def test_P1_hapticity_is_read_from_the_eta_faces():
    fq = _fq_mod()
    syms, pts = _fq_ferrocene()
    rec = fq.describe_frame(syms, pts)
    centre = rec["centers"][0]
    assert centre["M"] == "Fe" and centre["hapto"] == [5, 5] and centre["CN"] == 2
    octa = _fq_constructed()[-1]
    frames = [(syms, pts), (octa[1], octa[2])]
    assert fq.pick(frames, "hapto=5")["picked"] == [0]
    assert fq.pick(frames, "hapto=0")["picked"] == [1]
    assert fq.pick(frames, "hapto=6")["picked"] == []


# ------------------------------------------------------------------ crystals (P2)
def _fq_graph_reading(syms, pts):
    """Second instrument: CN and donor elements per metal from the likelihood member's distance graph."""
    out = {}
    for typ, keys, _val, atoms in rx_coords(list(syms), np.asarray(pts, float)):
        if typ == "ML":
            m, d = atoms
            out.setdefault(m, []).append(syms[d])
    return sorted((syms[m], len(v), "".join(sorted(v))) for m, v in out.items())


def _fq_eye_reading(rec):
    return sorted((c["M"], c["CN"], "".join(sorted(e for e, n in c["donor_counts"].items() for _ in range(n))))
                  for c in rec["centers"])


@pytest.mark.parametrize("name", sup.LOCAL_FRAMES)
@needs_member
def test_P2_the_reading_agrees_with_the_distance_graph_on_a_cod_crystal(name):
    syms, pts = sup.read_frame(name)
    rec = _fq_mod().describe_frame(syms, pts)
    assert rec["n_centers"] >= 1
    assert _fq_eye_reading(rec) == _fq_graph_reading(syms, pts)


def _fq_hetero(reading):
    """The reading without carbon donors: [(metal, number of non-carbon donors, their elements)]."""
    out = []
    for metal, _cn, donors in reading:
        kept = sorted(e for e in re.findall(r"[A-Z][a-z]?", donors) if e != "C")
        out.append((metal, len(kept), "".join(kept)))
    return sorted(out)


@pytest.mark.skipif(not (sup.HAVE_MEMBER and os.path.isdir(sup.GOLDEN_DIR)),
                    reason="likelihood member or shared COD golden frames not present")
def test_P2_agreement_with_the_distance_graph_on_the_cod_golden_crystals():
    # Measured 23.12.2026 on the 24 golden crystals: 23 without an eta face; the two readings agree
    # fully in 19 of them.  In the other 4 the distance graph counts a backbone carbon of a chelate
    # (a carboxylate C within 1.25 x the radii sum) as a donor and the eye does not.  On the donors
    # that are not carbon the two agree in 23 of 23.
    names = sorted(f for f in os.listdir(sup.GOLDEN_DIR) if f.endswith(".xyz") and "_" not in f)
    agree, hetero, sigma = 0, 0, 0
    for name in names:
        syms, pts = sup.read_frame(os.path.join(sup.GOLDEN_DIR, name))
        rec = _fq_mod().describe_frame(syms, pts)
        if any(c["hapto"] for c in rec["centers"]):
            continue                 # an eta face is one donor for the eye, n atoms for the graph
        sigma += 1
        eye, graph = _fq_eye_reading(rec), _fq_graph_reading(syms, pts)
        agree += eye == graph
        hetero += _fq_hetero(eye) == _fq_hetero(graph)
    assert len(names) == 24 and sigma == 23
    assert hetero == sigma, (hetero, sigma)
    assert agree >= 19, (agree, sigma)


# ------------------------------------------------------------------ invariance (P3)
def _fq_same(a, b, tol=1e-6):
    if isinstance(a, dict):
        return isinstance(b, dict) and set(a) == set(b) and all(_fq_same(a[k], b[k], 2e-3 if k == "cshm" else tol)
                                                                 for k in a)
    if isinstance(a, (list, tuple)):
        return isinstance(b, (list, tuple)) and len(a) == len(b) and all(_fq_same(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, float) or isinstance(b, float):
        return a is not None and b is not None and abs(a - b) <= tol
    return a == b


@pytest.mark.parametrize("name", sup.LOCAL_FRAMES)
def test_P3_the_record_is_invariant_to_order_rotation_translation_and_mirror(small_table, name):
    fq = _fq_mod()
    syms, pts = sup.read_frame(name)
    ref = fq.describe_frame(syms, pts, table=small_table)
    assert ref["F"] is not None and ref["centers"]
    for label, (s2, p2) in sup.variants(syms, pts).items():
        got = fq.describe_frame(s2, p2, table=small_table)
        assert _fq_same(ref, got), (label, ref, got)


def test_P3_constructed_centres_keep_their_record_under_every_variant():
    fq = _fq_mod()
    for label, syms, pts in _fq_constructed()[::7]:
        ref = fq.describe_frame(syms, pts)
        for name, (s2, p2) in sup.variants(syms, pts, seed=3).items():
            assert _fq_same(ref, fq.describe_frame(s2, p2)), (label, name)


# ------------------------------------------------------------------ counter-check (P4)
def test_P4_a_property_no_frame_has_gives_nothing_and_names_the_condition():
    fq = _fq_mod()
    built = _fq_constructed()
    frames = [(s, p) for _l, s, p in built]
    got = fq.pick(frames, "CN=6; n(S)>=1")
    assert got["picked"] == []
    assert "n(S)>=1" in got["note"] and "CN=6" not in got["note"].split("excludes")[0]
    assert len(got["rejected"]) == len(frames)
    assert all(reason for reason in got["rejected"].values())
    got = fq.pick(frames, "CN=7")
    assert got["picked"] == [] and "CN=7" in got["note"]


def test_P4_a_planted_frame_is_the_only_one_picked():
    fq = _fq_mod()
    built = _fq_constructed()
    frames = [(s, p) for _l, s, p in built]
    planted_s = ["Ni", "S", "S", "S", "S"]
    planted_p = np.array([[0, 0, 0], [2.2, 0, 0], [-2.2, 0, 0], [0, 2.2, 0], [0, -2.2, 0]], float)
    for at in (0, 41, len(frames)):
        ens = frames[:at] + [(planted_s, planted_p)] + frames[at:]
        got = fq.pick(ens, "n(S)=4; shape=SP-4; M=Ni; ML(S)<2.25")
        assert got["picked"] == [at], at
        assert got["note"] is None
        assert got["records"][at]["centers"][0]["donors"] == "S4"


def test_two_centre_conditions_must_hold_at_the_same_centre():
    fq = _fq_mod()
    # two centres far apart: an octahedral FeN6 and a square planar PdCl4
    octa = [np.array(v, float) * 2.0 for v in IDEAL["OC-6"]]
    sq = [np.array(v, float) * 2.3 + np.array([30.0, 0, 0]) for v in IDEAL["SP-4"]]
    syms = ["Fe"] + ["N"] * 6 + ["Pd"] + ["Cl"] * 4
    pts = np.array([np.zeros(3)] + octa + [np.array([30.0, 0, 0])] + sq)
    rec = fq.describe_frame(syms, pts)
    assert rec["n_centers"] == 2
    assert fq.pick([(syms, pts)], "M=Fe; CN=6")["picked"] == [0]
    assert fq.pick([(syms, pts)], "M=Pd; shape=SP-4; n(Cl)=4")["picked"] == [0]
    assert fq.pick([(syms, pts)], "M=Fe; CN=4")["picked"] == []        # CN 4 is the other centre
    assert fq.pick([(syms, pts)], "M=Pd; n(N)=6")["picked"] == []


# ------------------------------------------------------------------ cannot judge, verdict, syntax
def test_a_condition_that_cannot_be_judged_is_never_a_silent_hit(monkeypatch, tmp_path):
    sup.no_table(monkeypatch, tmp_path)
    fq = _fq_mod()
    frames = [(s, p) for _l, s, p in _fq_constructed()[:6]]
    got = fq.pick(frames, "F<5")
    assert got["picked"] == []
    assert all("cannot judge" in r for r in got["rejected"].values())
    assert "cannot judge" in got["note"]
    # the verdict is not known unless a reading is given or the judge is asked
    got = fq.pick(frames, "clean", judge=False)
    assert got["picked"] == [] and "cannot judge" in got["note"]
    # a frame without a metal has no centre to ask
    got = fq.pick([(["C", "O"], np.array([[0, 0, 0], [1.13, 0, 0]], float))], "CN=2")
    assert got["picked"] == [] and "cannot judge" in list(got["rejected"].values())[0]


def test_clean_and_F_conditions_read_the_judge_and_the_fine_number(small_table):
    fq = _fq_mod()
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    rng = np.random.RandomState(2)
    frames = [(syms, pts), (syms, pts + 0.05 * rng.normal(size=pts.shape)), (syms, pts)]
    readings = [{"n_hard": 0, "n_findings": 0}, {"n_hard": 0, "n_findings": 2}, {"n_hard": 2, "n_findings": 3}]
    f = [fq.describe_frame(s, p, table=small_table)["F"] for s, p in frames]
    assert f[1] > f[0]
    cut = (f[0] + f[1]) / 2.0
    assert fq.pick(frames, "clean", readings=readings, table=small_table)["picked"] == [0, 1]
    assert fq.pick(frames, "hard", readings=readings, table=small_table)["picked"] == [2]
    assert fq.pick(frames, f"clean; F<{cut:.4f}", readings=readings, table=small_table)["picked"] == [0]
    assert fq.pick(frames, f"F>{cut:.4f}", readings=readings, table=small_table)["picked"] == [1]
    # sorted by the fine order, best first, and cut to the top n
    assert fq.pick(frames[:2][::-1], "CN>=1", table=small_table)["picked"] == [1, 0]
    assert fq.pick(frames[:2][::-1], "CN>=1", table=small_table, top=1)["picked"] == [1]
    assert fq.pick(frames[:2][::-1], "CN>=1", table=small_table, sort="input")["picked"] == [0, 1]


@needs_local
def test_the_judge_itself_supplies_the_hard_flag_when_asked():
    fq = _fq_mod()
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    crushed = pts.copy()
    heavy = [k for k, s in enumerate(syms) if s not in ("H", "Cu")]
    crushed[heavy[1]] = crushed[heavy[0]] + np.array([0.45, 0.0, 0.0])      # two atoms on top of each other
    # No SMILES is known for this COD frame (a SMILES that is not the frame's own
    # graph makes the intact frame hard too), so the judge runs geometry-only: it
    # still supplies the hard flag of every record, but the clean condition reads
    # "cannot judge" and certifies no frame (P1).  The verdict path with a SMILES
    # is pinned by test_P1_* in test_weddell_pick_command.py; picking by a supplied
    # hard flag by the readings test above.
    got = fq.pick([(syms, pts), (syms, crushed)], "clean", judge=True, config="default")
    assert got["records"][0]["n_hard"] == 0 and got["records"][1]["n_hard"] >= 1
    assert all(r["verdict_geometry_only"] for r in got["records"])
    assert got["picked"] == []
    assert all(got["rejected"][k].startswith("cannot judge: clean (")
               and "no SMILES: geometry-only judge" in got["rejected"][k] for k in (0, 1)), got["rejected"]


@pytest.mark.parametrize("bad", ["CN", "CN=six", "isomer=fac", "ML(N)~2.0", "shape<OC-6", "", "trans(N,N)=1",
                                 "delta", "n()=2"])
def test_a_condition_outside_the_documented_syntax_is_refused(bad):
    fq = _fq_mod()
    with pytest.raises(ValueError):
        fq.parse_where(bad)


def test_the_documented_examples_parse():
    fq = _fq_mod()
    terms = fq.parse_where("CN=6; ML(N)<2.10; clean; F<1.3")
    assert [t["text"] for t in terms] == ["CN=6", "ML(N)<2.10", "clean", "F<1.3"]
    assert fq.parse_where(["CN=6", "shape=OC-6; donors=N4Cl2"])[2]["text"] == "donors=N4Cl2"


def test_the_command_line_prints_the_picked_frames(small_table_path, tmp_path):
    built = _fq_constructed()
    ens = tmp_path / "ens.xyz"
    ens.write_text("".join(sup.xyz_text(s, p, f"frame {k}") for k, (_l, s, p) in enumerate(built[:12])))
    run = subprocess.run([sys.executable, "-m", "delfin.weddell.bench.frame_query", str(ens),
                          "--where", "CN=2; M=Cu", "--sort", "input", "--table", small_table_path],
                         capture_output=True, text=True, env=child_env(tmp_path), cwd=os.path.dirname(sup.HERE))
    assert run.returncode == 0, run.stderr
    lines = [ln for ln in run.stdout.splitlines() if ln and not ln.startswith("#")]
    truth = [k for k, (lab, _s, _p) in enumerate(built[:12]) if lab["CN"] == 2 and lab["M"] == "Cu"]
    assert truth and [int(ln.split()[0]) for ln in lines] == truth
    run = subprocess.run([sys.executable, "-m", "delfin.weddell.bench.frame_query", str(ens),
                          "--where", "CN=9", "--table", small_table_path],
                         capture_output=True, text=True, env=child_env(tmp_path), cwd=os.path.dirname(sup.HERE))
    assert run.returncode == 1
    assert "CN=9" in run.stdout and not [ln for ln in run.stdout.splitlines() if ln and not ln.startswith("#")]
