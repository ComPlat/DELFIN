"""WEDDELL bench instruments measure what their docstrings say.

Bench tools only (delfin/weddell/bench/; full_verdict is not touched);
no shipped verdict changes. Each test names the earlier reading it
corrects:

* invariance: the ensemble transforms judged frame 0 of the base against
  frame 0 of the reordered ensemble (a different frame), the per-detector
  table printed them as 0 changed of 0 frames, and --smiles read a whole
  file of SMILES as ONE string;
* crystal_decoys: an xyz with an empty comment line lost its first atom,
  and golden_verdicts handed judge_xyz a PATH where it reads xyz TEXT (and
  read a "full" key the record does not have), so every verdict was None;
* stereo_extra: the E/Z decoy was an unmodified copy of the reference, and
  _nbr recorded every atom as a neighbour of every higher-index atom;
* isomer_key2: a C stereocentre read without its H (a crystal without H
  positions) lost its parity, against the docstring;
* explain: the M-L sentence read 'kind' and 'source', which _dedup did not
  carry, so every band was called a crystal band of a "bond"; 'source' is
  now read only when it is a band source the detector writes (the battery
  puts its detector key there), otherwise from the detail text.
All structures are constructed here; no crystal data is read.
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from delfin.weddell.bench import crystal_decoys as CD
from delfin.weddell.bench import invariance as INV
from delfin.weddell.bench import stereo_extra as SX


# --- invariance ------------------------------------------------------------------

def _xyz_block_xv5(dx: float, label: str) -> str:
    rows = [f"C {0.0 + dx:.3f} 0.000 0.000", f"O {1.2 + dx:.3f} 0.000 0.000",
            f"H {-0.5 + dx:.3f} 0.900 0.000"]
    return f"3\n{label}\n" + "\n".join(rows) + "\n"


def _comment_keyed_judge_xv5(calls):
    """judge_xyz stand-in: frame k (by its comment) gets k hard findings."""
    def comment_keyed(text, smiles=None, mode="full", frames="first", **_kw):
        calls.append({"frames": frames, "smiles": smiles})
        fr = INV.xyz_frames(text)
        chosen = fr if frames == "all" else fr[:1]
        return {"frames": [{"n_hard": int(c.split()[-1]),
                            "findings": [{"type": f"t{c.split()[-1]}"}]}
                           for c, _rows in chosen]}
    return comment_keyed


def test_an_ensemble_transform_is_judged_frame_by_frame(monkeypatch):
    import delfin.common.weddell_judge as WJ
    calls: list = []
    monkeypatch.setattr(WJ, "judge_xyz", _comment_keyed_judge_xv5(calls))
    text = (_xyz_block_xv5(0.0, "frame 0") + _xyz_block_xv5(5.0, "frame 1")
            + _xyz_block_xv5(9.0, "frame 2"))
    out = INV.run_probe(text)
    for name in ("frame_reverse", "frame_shuffle", "duplicate_frame"):
        assert out[name]["invariant"] is True, (name, out[name])
    assert any(c["frames"] == "all" for c in calls)


def test_an_ensemble_transform_that_changes_a_frame_verdict_is_caught(monkeypatch):
    import delfin.common.weddell_judge as WJ

    def position_keyed(text, smiles=None, mode="full", frames="first", **_kw):
        fr = INV.xyz_frames(text)
        chosen = fr if frames == "all" else fr[:1]
        # a judge that depends on the position in the ensemble
        return {"frames": [{"n_hard": k, "findings": []} for k, _ in enumerate(chosen)]}
    monkeypatch.setattr(WJ, "judge_xyz", position_keyed)
    text = _xyz_block_xv5(0.0, "frame 0") + _xyz_block_xv5(5.0, "frame 1")
    assert INV.run_probe(text)["frame_reverse"]["invariant"] is False


def test_the_per_detector_table_does_not_report_ensemble_transforms_as_clean():
    text = _xyz_block_xv5(0.0, "frame 0")
    table = INV.per_detector_table([text], smiles=None)
    for name in ("frame_reverse", "frame_shuffle", "duplicate_frame"):
        assert table[name]["share"] is None and table[name]["changed"] is None, name


def test_smiles_file_one_per_line_goes_to_its_own_frame(tmp_path, monkeypatch):
    frames = tmp_path / "frames"
    frames.mkdir()
    (frames / "a.xyz").write_text(_xyz_block_xv5(0.0, "frame 0"))
    (frames / "b.xyz").write_text(_xyz_block_xv5(0.0, "frame 1"))
    (tmp_path / "smiles.txt").write_text("C=O\nCO\n")
    seen = []

    def recording_probe(texts, smiles=None, seed=0, workers=1):
        seen.append(smiles)
        return {"runs": [], "per_detector": {}}
    monkeypatch.setattr(INV, "probe", recording_probe)
    rc = INV.main(["--frames", str(frames), "--smiles", str(tmp_path / "smiles.txt"),
                   "--out", str(tmp_path / "out")])
    assert rc == 0
    assert seen == [["C=O", "CO"]]


def test_an_empty_smiles_line_keeps_its_frame_and_shifts_nothing(tmp_path, monkeypatch):
    frames = tmp_path / "frames"
    frames.mkdir()
    for k in range(3):
        (frames / f"{k}.xyz").write_text(_xyz_block_xv5(0.0, f"frame {k}"))
    # frame 1 has no SMILES; the trailing empty line is not a frame
    (tmp_path / "smiles.txt").write_text("C=O\n\nCO\n\n")
    seen = []

    def recording_probe(texts, smiles=None, seed=0, workers=1):
        seen.append(smiles)
        return {"runs": [], "per_detector": {}}
    monkeypatch.setattr(INV, "probe", recording_probe)
    rc = INV.main(["--frames", str(frames), "--smiles", str(tmp_path / "smiles.txt"),
                   "--out", str(tmp_path / "out")])
    assert rc == 0
    assert seen == [["C=O", None, "CO"]]


def test_a_smiles_file_that_does_not_match_the_frames_is_refused(tmp_path):
    frames = tmp_path / "frames"
    frames.mkdir()
    for k in range(3):
        (frames / f"{k}.xyz").write_text(_xyz_block_xv5(0.0, f"frame {k}"))
    (tmp_path / "smiles.txt").write_text("C=O\nCO\n")
    with pytest.raises(SystemExit):
        INV.main(["--frames", str(frames), "--smiles", str(tmp_path / "smiles.txt"),
                  "--out", str(tmp_path / "out")])


# --- crystal_decoys --------------------------------------------------------------

def test_an_empty_comment_line_does_not_eat_the_first_atom():
    text = "3\n\nC 0.0 0.0 0.0\nO 1.2 0.0 0.0\nH -0.5 0.9 0.0\n"
    syms, P = CD._parse(text)
    assert syms == ["C", "O", "H"] and P.shape == (3, 3)
    again, _ = CD._parse(CD._write(syms, P))
    assert again == syms


def test_golden_verdicts_hands_the_judge_xyz_text(tmp_path, monkeypatch):
    import delfin.common.weddell_judge as WJ
    monkeypatch.delenv(CD.SWITCH, raising=False)
    text = "3\nx\nC 0.0 0.0 0.0\nO 1.2 0.0 0.0\nH -0.5 0.9 0.0\n"
    (tmp_path / "a.xyz").write_text(text)
    got = []

    def text_recording(xyz_text, smiles=None, **_kw):
        got.append(xyz_text)
        return {"frames": [{"n_hard": 0, "gate_score": 1.0, "findings": []}]}
    monkeypatch.setattr(WJ, "judge_xyz", text_recording)
    out = CD.golden_verdicts(tmp_path)
    assert got and all(g == text for g in got)
    assert out["a.xyz"]["shipped"] is not None
    assert out["a.xyz"]["shipped"] == out["a.xyz"]["rerun"]


# --- stereo_extra ----------------------------------------------------------------

def _but2ene_xv5():
    """(E)-but-2-ene, heavy atoms and the two vinyl H: C1=C2 with a methyl each."""
    syms = ["C", "C", "C", "C", "H", "H"]
    s = math.sqrt(3) / 2
    P = np.array([[-0.67, 0.0, 0.0], [0.67, 0.0, 0.0],
                  [-0.67 - 0.75, 1.50 * s, 0.0], [0.67 + 0.75, -1.50 * s, 0.0],
                  [-0.67 - 0.54, -1.08 * s, 0.0], [0.67 + 0.54, 1.08 * s, 0.0]])
    return syms, P


def _dihedral_deg_xv5(X, a, b, c, d):
    b0, b1, b2 = X[b] - X[a], X[c] - X[b], X[d] - X[c]
    n1, n2 = np.cross(b0, b1), np.cross(b1, b2)
    return math.degrees(math.atan2(np.dot(np.cross(n1, n2), b1 / np.linalg.norm(b1)),
                                   np.dot(n1, n2)))


def test_nbr_records_only_atoms_within_the_cutoff():
    P = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [10.0, 0.0, 0.0]])
    assert SX._nbr(P) == [[1], [0], []]


def test_the_ez_decoy_is_a_real_ez_flip():
    syms, P = _but2ene_xv5()
    out = dict(SX.frames("", syms, P, SX._nbr(P)))
    assert "stereo/ez_flip" in out
    Q = out["stereo/ez_flip"]
    assert not np.allclose(Q, P)
    # the methyl carbons go from trans to cis about C1=C2; the C=C stays
    assert abs(_dihedral_deg_xv5(P, 2, 0, 1, 3)) > 150.0
    assert abs(_dihedral_deg_xv5(Q, 2, 0, 1, 3)) < 30.0
    assert np.linalg.norm(Q[0] - Q[1]) == pytest.approx(np.linalg.norm(P[0] - P[1]))


def test_no_ez_decoy_without_a_double_bond():
    syms = ["C", "C", "H", "H", "H", "H", "H", "H"]
    P = np.array([[0, 0, 0], [1.53, 0, 0], [-0.36, 1.03, 0], [-0.36, -0.51, 0.89],
                  [-0.36, -0.51, -0.89], [1.89, -1.03, 0], [1.89, 0.51, 0.89],
                  [1.89, 0.51, -0.89]], float)
    assert "stereo/ez_flip" not in dict(SX.frames("", syms, P, SX._nbr(P)))


# --- isomer_key2 -------------------------------------------------------------------

def test_a_stereocentre_reads_the_same_without_its_hydrogen():
    from delfin.weddell.bench import isomer_key2 as K
    from tests.test_weddell2_isokey2_levels import _with_stereocentre
    wet, dry = K.read_frame(*_with_stereocentre()), K.read_frame(*_with_stereocentre(with_h=False))
    assert wet["n_stereo"] == dry["n_stereo"] == 1
    assert wet["strict"] == dry["strict"]
    flip = K.read_frame(*_with_stereocentre(flip=True, with_h=False))
    assert flip["strict"] != dry["strict"] and flip["mirror"] == dry["mirror"]


# --- explain -------------------------------------------------------------------------

def test_the_explain_sentence_names_the_band_the_detector_used(monkeypatch):
    from delfin.weddell.bench.explain import explain_finding
    from delfin.weddell.detectors.full_verdict import _dedup
    monkeypatch.setenv("WEDDELL2_EXPLAIN", "1")
    # the detector's own detail wording (find_ml_bond_length), prior path;
    # the battery renames 'source' to the detector key before the merge
    detail = ("Ni-N sigma bond 2.65A vs prior 2.05A (delta +0.61A, pair) -- "
              "M-L donor built too long (near-decoordinated)")
    raw = {"type": "ml-too-long", "where": "Ni0-N1", "detail": detail, "severity": 1.2,
           "atoms": [0, 1], "build": 2.65, "expected": 2.045, "delta": 0.605,
           "kind": "sigma", "source": "ml_bond_length", "band_lo": 1.639, "band_hi": 2.495}
    (merged,) = _dedup([raw])
    ex = explain_finding(merged, ["Ni", "N"])
    assert "prior band" in ex["basis"] and "sigma" in ex["basis"]
    assert "sigma bonds" in ex["sentence"] and "in crystals" not in ex["sentence"]
    crystal = dict(raw, detail=detail.replace("vs prior", "vs crystal"))
    (merged,) = _dedup([crystal])
    assert "crystal band" in explain_finding(merged, ["Ni", "N"])["basis"]


def test_explain_reads_source_only_when_it_is_a_band_source(monkeypatch):
    from delfin.weddell.bench.explain import explain_finding
    monkeypatch.setenv("WEDDELL2_EXPLAIN", "1")
    detail = ("Ni-N sigma bond 2.65A vs crystal 2.05A (delta +0.61A, crystal) -- "
              "M-L donor built too long (near-decoordinated)")
    raw = {"type": "ml-too-long", "where": "Ni0-N1", "detail": detail, "severity": 1.2,
           "atoms": [0, 1], "build": 2.65, "expected": 2.045, "delta": 0.605,
           "kind": "sigma", "band_lo": 1.639, "band_hi": 2.495}
    # a detector key in 'source' is no band source: the detail decides
    keyed = explain_finding(dict(raw, source="ml_bond_length"), ["Ni", "N"])
    assert "crystal band" in keyed["basis"]
    # a real band source in 'source' is read as such
    row = explain_finding(dict(raw, source="row"), ["Ni", "N"])
    assert "prior band" in row["basis"] and "source row" in row["basis"]
