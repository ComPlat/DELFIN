"""WEDDELL2_COD_LIKELIHOOD in the verdict: a score and gated notes, never a hard finding.

The registry entry is appended at import, so each switch state runs in a fresh child
(tests/_codlik_child.py).  Off: the registry, the findings and the record are today's (no
cod_coord_score key anywhere).  On: n_hard and the gate score are those of the switch-off reading;
the verdict gains only gated cod_coord_unusual notes and the frame's cod_coord_score, which the
judge's compact record carries on.  The line is set low through its crystal-tables override file
(the slot of cod_coord_likelihood.P999), so a small table built from the two CC0 COD frames can
reach it; with the table switched off (WEDDELL2_COD_COORD_TABLE=none) the score is None (cannot
judge) and nothing else moves.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import numpy as np
import pytest

import _weddell2_fine_support as sup
from conftest import child_env

pytest.importorskip("rdkit")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


@pytest.fixture(scope="module")
def setup(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("codlik_verdict")
    table = sup.build_small_table(str(tmp))
    from delfin.weddell.detectors.cod_coord_likelihood import rx_graph, METALS
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    adj, _ = rx_graph(syms, pts)
    m = next(i for i, e in enumerate(syms) if e in METALS)
    d = sorted(adj[m])[0]
    moved = pts.copy()
    moved[d] = pts[m] + (pts[d] - pts[m]) * 1.25            # one M-L bond 25 % too long
    frame = tmp / "planted.xyz"
    frame.write_text(sup.xyz_text(syms, moved, "planted"))
    line = tmp / "line.tsv"
    line.write_text("# source: test\nvalue\t2.0\n")
    return {"tmp": tmp, "table": table, "frame": str(frame), "line": str(line)}


def _cl_read(setup, **env_extra):
    env = child_env(setup["tmp"])
    for k in [k for k in env if k.startswith(("WEDDELL2_", "DELFIN_TABLE_", "DELFIN_CRYSTAL_TABLES"))]:
        del env[k]
    env.update({"PYTHONPATH": ROOT, "OMP_NUM_THREADS": "1", "DELFIN_CRYSTAL_TABLES_DIR": "none"})
    env.update(env_extra)
    out = subprocess.run([sys.executable, os.path.join(HERE, "_codlik_child.py"), setup["frame"]],
                         env=env, cwd=ROOT, capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stderr[-2000:]
    return json.loads(out.stdout.strip().splitlines()[-1])


def test_off_is_todays_verdict(setup):
    off = _cl_read(setup, WEDDELL2_COD_COORD_TABLE=setup["table"],
                   DELFIN_TABLE_COD_COORD_LIKELIHOOD_P999=setup["line"])
    assert "cod_coord_likelihood" not in off["registry"]
    assert not off["has_score"] and not off["record_has_score"]
    assert not any(t.startswith("cod_coord") for t, _h, _a in off["findings"])


def test_on_adds_gated_notes_and_a_score_never_a_hard_finding(setup):
    common = dict(WEDDELL2_COD_COORD_TABLE=setup["table"], DELFIN_TABLE_COD_COORD_LIKELIHOOD_P999=setup["line"])
    off = _cl_read(setup, **common)
    on = _cl_read(setup, WEDDELL2_COD_LIKELIHOOD="1", **common)
    assert "cod_coord_likelihood" in on["registry"]
    assert on["n_hard"] == off["n_hard"] and on["gate"] == off["gate"] and on["realism"] == off["realism"]
    notes = [f for f in on["findings"] if f[0] == "cod_coord_unusual"]
    assert notes and not any(h for _t, h, _a in notes)
    assert [f for f in on["findings"] if f[0] != "cod_coord_unusual"] == off["findings"]
    assert on["has_score"] and on["record_has_score"] and on["score"] > 0.0


def test_on_without_a_table_cannot_judge_and_moves_nothing(setup):
    off = _cl_read(setup, WEDDELL2_COD_COORD_TABLE="none")
    on = _cl_read(setup, WEDDELL2_COD_LIKELIHOOD="1", WEDDELL2_COD_COORD_TABLE="none")
    assert on["has_score"] and on["score"] is None
    assert on["findings"] == off["findings"] and on["n_hard"] == off["n_hard"]


def test_the_notes_stay_out_of_the_merge_of_the_other_findings(setup):
    """Each note is its own entry (source cod_coord_likelihood only): it never merges into, renames
    or re-sources a finding of another detector."""
    common = dict(WEDDELL2_COD_COORD_TABLE=setup["table"], DELFIN_TABLE_COD_COORD_LIKELIHOOD_P999=setup["line"])
    off = _cl_read(setup, **common)
    on = _cl_read(setup, WEDDELL2_COD_LIKELIHOOD="1", **common)
    mine = [s for s in on["sources"] if "cod_coord_likelihood" in s[1]]
    assert mine and all(s == ["cod_coord_unusual", ["cod_coord_likelihood"]] for s in mine)
    assert len(mine) == on["notes_emitted"]
    assert [s for s in on["sources"] if "cod_coord_likelihood" not in s[1]] == off["sources"]


@pytest.mark.parametrize("bad", ["nan", "inf"])
def test_a_nan_or_inf_coordinate_leaves_the_frame_unjudged_never_an_error(setup, bad):
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    q = pts.copy()
    q[3, 1] = float(bad)
    frame = setup["tmp"] / f"{bad}.xyz"
    frame.write_text(sup.xyz_text(syms, q, bad))
    common = dict(WEDDELL2_COD_COORD_TABLE=setup["table"], DELFIN_TABLE_COD_COORD_LIKELIHOOD_P999=setup["line"])
    off = _cl_read(dict(setup, frame=str(frame)), **common)
    on = _cl_read(dict(setup, frame=str(frame)), WEDDELL2_COD_LIKELIHOOD="1", **common)
    assert on["has_score"] and on["score"] is None
    assert on["findings"] == off["findings"] and on["n_hard"] == off["n_hard"]
    from delfin.weddell.detectors import cod_coord_likelihood as L
    assert L.frame_score(syms, q, L.CodCoordTable(setup["table"])) is None


def test_the_line_is_a_crystal_table_slot_with_a_generator():
    from delfin.crystaltables import SLOTS, all_slots
    from delfin.weddell.detectors import cod_coord_likelihood as L
    rels = {s.rel: s for s in all_slots()}
    slot = rels["embedded/cod_coord_likelihood.P999.tsv"]
    assert slot.generator and "cod_coord_threshold" in slot.generator["cod"] and slot.generator["csd"]
    tab = {s.name: s for s in SLOTS}[L.TABLE_FILENAME]
    assert tab.env == L.TABLE_ENV_VAR and tab.shipped == L.shipped_table_path() and tab.generator["csd"]
    assert isinstance(L.P999, float) and 8.0 < L.P999 < 20.0


def test_the_threshold_generator_writes_a_line_the_slot_reads(tmp_path):
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    rng = np.random.RandomState(1)
    for name in sup.LOCAL_FRAMES:
        syms, pts = sup.read_frame(name)
        for k in range(60):
            # two formula families per source frame (an extra H changes nothing heavy, so
            # vary the heavy part by dropping the last heavy atom on half the copies)
            keep = len(syms) if k % 2 else max(i for i, e in enumerate(syms) if e != "H")
            s2, p2 = syms[:keep], pts[:keep] + rng.normal(0, 0.02, (keep, 3))
            (corpus / f"{name[:-4]}_{k:02d}.xyz").write_text(sup.xyz_text(s2, p2))
    from delfin.crystaltables.cod_coord_build import heavy_formula
    from delfin.weddell.tools.calibration.cod_coord_threshold import held_out
    fams = {heavy_formula(sup.read_frame(str(p))[0]) for p in corpus.iterdir()}
    salt = next(f"t{i}" for i in range(200)
                if 0 < sum(held_out(f, 0.5, f"t{i}") for f in fams) < len(fams))
    tsv = tmp_path / "cod_coord_likelihood.P999.tsv"
    env = child_env(tmp_path)
    env.update({"PYTHONPATH": ROOT, "OMP_NUM_THREADS": "1"})
    out = subprocess.run([sys.executable, "-m", "delfin.weddell.tools.calibration.cod_coord_threshold",
                          str(corpus), "--share", "0.5", "--salt", salt, "--workers", "1", "--tsv-out", str(tsv)],
                         env=env, cwd=ROOT, capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stderr[-2000:]
    assert "p99.9 of the per-crystal max s" in out.stdout
    from delfin.crystaltables import _read_override
    line = _read_override("cod_coord_likelihood.P999", 10.0, str(tsv), "replace")
    assert isinstance(line, float) and line > 0.0


def test_the_best_judge_turns_the_switch_on_the_paper_judge_does_not():
    """The best judge runs the score (measured better: part B 19 -> 25 of 297, no crystal newly
    hard, no planted defect lost, the real-run starts unchanged, 3 of 8 GUPPY shortlists changed, the first
    half of each kept);
    the paper's judge stays as it was."""
    from delfin.common import weddell_judge as wj
    assert wj.config_env("best").get("WEDDELL2_COD_LIKELIHOOD") == "1"
    assert "WEDDELL2_COD_LIKELIHOOD" not in wj.config_env("paper_2026")
