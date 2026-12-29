"""The CN4 seesaw reference must be a SEESAW: one nearly linear axial pair, one bent pair.

The reference this module shipped before had its two largest L-M-L angles at 168.6 and
160.4 deg: TWO nearly linear pairs, a folded square, not a seesaw.  The measured cost is
J2 here -- a square plane folded along one diagonal (both trans angles 170 deg) fits that
reference better (CShM 0.249) than SP-4 (0.760), so a detector expecting SP-4 for a d8
centre fires on real Pd and Pt crystals.

A seesaw (C2v) has ONE nearly linear axial pair and a clearly bent equatorial pair: SF4 is
173.1 and 101.6 deg (Tolles and Gwinn, J. Chem. Phys. 1962, 36, 1119, DOI 10.1063/1.1732702);
the continuous-shape-measure reference for four-coordinate transition metals is the
cis-divacant octahedron, 180 and 90 deg (Cirera, Alemany, Alvarez, Chem. Eur. J. 2004, 10,
190, DOI 10.1002/chem.200305074).

Every test here runs on the switch state it names; the switch is OFF by default and OFF must
stay byte-identical to the array shipped before (J4).  The switch must be in the environment
BEFORE the import for ``_REFS`` (the module builds it at import); a test that needs the other
state asks ``_ref_polyhedra(state)`` for it, which is why the reference function takes the
state.
"""
from __future__ import annotations

import json
import math
import multiprocessing
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import numpy as np
import pytest

from conftest import child_env
from delfin.weddell.detectors import metric_coord_shape as MCS

REPO = Path(__file__).resolve().parents[1]

SS4 = ("CN4", "SS-4 seesaw")
SP4 = ("CN4", "SP-4 square planar")
T4 = ("CN4", "T-4 tetrahedron")

#: the array shipped before this change, measured from origin/main (J4 pins it bit for bit)
BASE_SS4 = [[0.0, 0.17007442384421062, 0.9854312205091027],
            [0.0, 0.17007442384421062, -0.9854312205091027],
            [0.9950371902099893, 0.0, 0.09950371902099893],
            [-0.9950371902099893, 0.0, 0.09950371902099893]]


def _seesaw_vectors(axial_deg, equatorial_deg):
    """Four unit vectors of a C2v seesaw: the axial pair at ``axial_deg``, the equatorial pair
    at ``equatorial_deg``, the two pairs in PERPENDICULAR planes."""
    a, e = math.radians(axial_deg), math.radians(equatorial_deg)
    return MCS._norm_rows(np.array(
        [[math.sin(a / 2), 0.0, math.cos(a / 2)], [-math.sin(a / 2), 0.0, math.cos(a / 2)],
         [0.0, math.sin(e / 2), -math.cos(e / 2)], [0.0, -math.sin(e / 2), -math.cos(e / 2)]],
        float))


def _cn4_measurements(refs, Vn):
    """CShM of one donor set against every CN4 reference."""
    return {k[1]: MCS.cshm(Vn, refs[k]) for k in refs if k[0] == "CN4"}


def _pair_angles(Vn):
    """The six L-M-L angles of a four-point donor set in degrees, largest first (a >= b)."""
    return sorted((math.degrees(math.acos(float(np.clip(
        np.dot(np.asarray(Vn)[i], np.asarray(Vn)[j]), -1.0, 1.0))))
        for i in range(4) for j in range(i + 1, 4)), reverse=True)


def _write_seesaw_crystal(path, axial_deg=173.1, equatorial_deg=101.6):
    """A minimal five-atom seesaw centre (one metal, four donors) as an xyz file."""
    axial, equatorial = math.radians(axial_deg), math.radians(equatorial_deg)
    pts = [(0.0, 0.0, 0.0)]
    for vx, vy, vz in ((math.sin(axial / 2), 0.0, math.cos(axial / 2)),
                       (-math.sin(axial / 2), 0.0, math.cos(axial / 2)),
                       (0.0, math.sin(equatorial / 2), -math.cos(equatorial / 2)),
                       (0.0, -math.sin(equatorial / 2), -math.cos(equatorial / 2))):
        pts.append((2.3 * vx, 2.3 * vy, 2.3 * vz))
    path.write_text(
        "5\ntitle\n" + "".join(f"Pd {x:.5f} {y:.5f} {z:.5f}\n" if i == 0
                               else f"Cl {x:.5f} {y:.5f} {z:.5f}\n"
                               for i, (x, y, z) in enumerate(pts)), encoding="utf-8")


# --- J1: an SF4-like set is SS-4 ------------------------------------------------------------

def test_j1_an_sf4_like_set_is_labelled_ss4_and_beats_sp4_and_t4():
    """OFF the shipped reference calls this set T-4; ON, SS-4 is the best fit and its shape
    measure is smaller than against SP-4 and T-4."""
    rng = np.random.default_rng(0)
    ideal = _seesaw_vectors(173.1, 101.6)          # SF4: Tolles and Gwinn 1962
    Vn = MCS._norm_rows(ideal + rng.normal(0.0, 0.01, ideal.shape))

    off = _cn4_measurements(MCS._ref_polyhedra(False), Vn)
    on = _cn4_measurements(MCS._ref_polyhedra(True), Vn)

    assert min(on, key=on.get) == "SS-4 seesaw", on
    assert on["SS-4 seesaw"] < on["SP-4 square planar"], on
    assert on["SS-4 seesaw"] < on["T-4 tetrahedron"], on
    # and the defect this fixes: OFF, the same set is NOT SS-4
    assert min(off, key=off.get) != "SS-4 seesaw", off


def test_j1_the_reference_itself_is_the_two_angles_it_was_built_from():
    """The ON reference carries ONE nearly linear axial pair and a clearly bent equatorial pair.

    This is the shape the switch promises; the shipped OFF reference fails it (168.6 and
    160.4 deg: two nearly linear pairs).
    """
    on = MCS._ref_polyhedra(True)[SS4]
    angs = sorted((math.degrees(math.acos(float(np.clip(np.dot(on[i], on[j]), -1.0, 1.0))))
                   for i in range(4) for j in range(i + 1, 4)), reverse=True)
    a, b = angs[0], angs[1]
    assert a >= 160.0, angs          # one nearly linear axial pair
    assert 80.0 <= b <= 135.0, angs  # and a clearly bent equatorial pair
    # the two pairs are in perpendicular planes: each pair's bisector is orthogonal to the other's
    ax = on[0] + on[1]
    eq = on[2] + on[3]
    assert abs(float(np.dot(ax, eq))) < 1e-9, (ax, eq)


# --- J2: a folded square plane is SP-4, not SS-4 ---------------------------------------------

def test_j2_a_square_plane_folded_to_170_deg_is_labelled_sp4():
    """Both trans angles 170 deg: ON this is SP-4.

    RECORDED BASE BEHAVIOUR (the defect this test pins): with the reference shipped before, the
    same vertex set is labelled SS-4 -- CShM 0.249 against SS-4 versus 0.760 against SP-4 --
    because that reference holds two nearly linear pairs.  A d8 centre with this small a
    sawhorse distortion therefore reached a detector expecting SP-4.
    """
    folded = _seesaw_vectors(170.0, 170.0)        # both trans angles 170 deg
    angs = sorted((math.degrees(math.acos(float(np.clip(
        np.dot(folded[i], folded[j]), -1.0, 1.0)))) for i in range(4) for j in range(i + 1, 4)),
        reverse=True)
    assert abs(angs[0] - 170.0) < 1e-6 and abs(angs[1] - 170.0) < 1e-6, angs

    on = _cn4_measurements(MCS._ref_polyhedra(True), folded)
    assert min(on, key=on.get) == "SP-4 square planar", on

    off = _cn4_measurements(MCS._ref_polyhedra(False), folded)
    assert min(off, key=off.get) == "SS-4 seesaw", (
        "the base no longer mislabels a folded square plane as SS-4: "
        f"{off} -- the defect this test pins is gone, so the test no longer pins it")


# --- J3: ideal SP-4 and ideal T-4 do not move ------------------------------------------------

def test_j3_ideal_sp4_and_t4_are_unchanged_by_the_switch():
    """Both ideal references keep their label and their shape measure to 1e-12."""
    off_refs, on_refs = MCS._ref_polyhedra(False), MCS._ref_polyhedra(True)
    for key, name in ((SP4, "SP-4 square planar"), (T4, "T-4 tetrahedron")):
        assert np.array_equal(off_refs[key], on_refs[key]), key
        for state in (False, True):
            refs = off_refs if not state else on_refs
            m = _cn4_measurements(refs, refs[key])
            assert m[name] == pytest.approx(0.0, abs=1e-12), (state, m)
            assert min(m, key=m.get) == name, (state, m)


def test_j3_no_reference_other_than_ss4_changes():
    """The switch touches the SS-4 entry and nothing else."""
    off_refs, on_refs = MCS._ref_polyhedra(False), MCS._ref_polyhedra(True)
    assert set(off_refs) == set(on_refs)
    changed = {k for k in off_refs
               if not np.array_equal(np.ascontiguousarray(off_refs[k]),
                                     np.ascontiguousarray(on_refs[k]))}
    assert changed == {SS4}, changed


# --- J4: switch off is bit-identical to the shipped array ------------------------------------

def test_j4_switch_off_is_bit_identical_to_the_array_shipped_before():
    """The pinned base array, byte for byte, with the switch off -- and so is ``_REFS``."""
    off = MCS._ref_polyhedra(False)[SS4]
    assert off.dtype == np.array(BASE_SS4).dtype
    assert np.array_equal(np.ascontiguousarray(off), np.ascontiguousarray(np.array(BASE_SS4)))
    assert off.tobytes() == np.ascontiguousarray(np.array(BASE_SS4)).tobytes()
    # the module-level set, built at import with the switch off, is the same array
    assert MCS.ss4_cod_on({}) is False
    assert np.array_equal(np.ascontiguousarray(MCS._REFS[SS4]),
                          np.ascontiguousarray(np.array(BASE_SS4)))


def test_j4_the_shipped_reference_held_two_nearly_linear_pairs_and_the_switch_replaces_them():
    """The OFF reference is what shipped before: 168.6 and 160.4 deg, TWO nearly linear pairs
    -- the defect, recorded here so a reader sees what the switch repairs.  The ON reference is
    a true seesaw.  On the base the reference function takes no state, so this test is red there
    for the reason it names: the switch does not exist."""
    off = MCS._ref_polyhedra(False)[SS4]
    assert np.array_equal(np.ascontiguousarray(off), np.ascontiguousarray(np.array(BASE_SS4)))
    off_angs = _pair_angles(off)
    assert off_angs[0] == pytest.approx(168.6, abs=0.05), off_angs
    assert off_angs[1] == pytest.approx(160.4, abs=0.05), off_angs
    on_angs = _pair_angles(MCS._ref_polyhedra(True)[SS4])
    assert on_angs[0] >= 160.0, on_angs           # one nearly linear axial pair
    assert 80.0 <= on_angs[1] <= 135.0, on_angs   # and a clearly bent equatorial pair


def test_j4_the_switch_is_off_by_default_in_a_fresh_process(tmp_path):
    """A process with no WEDDELL2_SS4_COD set builds the shipped reference."""
    code = textwrap.dedent("""
        from delfin.weddell.detectors import metric_coord_shape as MCS
        import numpy as np
        base = np.array(%r)
        print("ON" if MCS.ss4_cod_on() else "OFF",
              np.array_equal(MCS._REFS[('CN4','SS-4 seesaw')], base))
        """ % (BASE_SS4,))
    env = child_env(tmp_path)
    env.pop(MCS.SS4_SWITCH, None)
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                       timeout=300, env=env, cwd=str(REPO))
    assert r.returncode == 0, r.stderr[-2000:]
    assert r.stdout.split() == ["OFF", "True"], r.stdout


# --- J5: the slot is replaceable, and a malformed file is refused ----------------------------

def test_j5_an_override_file_changes_the_reference(tmp_path):
    """The two angles are an embedded crystal-table constant: a file replaces them."""
    slot = tmp_path / "embedded"
    slot.mkdir()
    (slot / "metric_coord_shape.SS4_ANGLES.tsv").write_text(
        "# source: COD\nvalue\t173.1 101.6\n", encoding="utf-8")
    env = child_env(tmp_path)
    for k in [k for k in env if k.startswith("DELFIN_TABLE_METRIC_COORD_SHAPE")]:
        del env[k]
    env["DELFIN_CRYSTAL_TABLES_DIR"] = str(tmp_path)
    code = textwrap.dedent("""
        from delfin.weddell.detectors import metric_coord_shape as MCS
        import math
        ang = MCS.SS4_ANGLES
        ref = MCS._ref_polyhedra(True)[('CN4','SS-4 seesaw')]
        a = math.degrees(math.acos(float(np.dot(ref[0], ref[1]))))
        print("%.4f" % a, "%.1f" % ang[0], "%.1f" % ang[1])
        import numpy as np
        """ .replace("import numpy as np", "import numpy as np"))
    r = subprocess.run([sys.executable, "-c", "import numpy as np\n" + code],
                       capture_output=True, text=True, timeout=300, env=env, cwd=str(REPO))
    assert r.returncode == 0, r.stderr[-2000:]
    axial_read, a0, a1 = r.stdout.split()
    assert (a0, a1) == ("173.1", "101.6"), r.stdout
    assert float(axial_read) == pytest.approx(173.1, abs=0.05), r.stdout


def test_j5_a_malformed_override_file_is_refused_naming_slot_and_file(tmp_path):
    """A truncated tuple is refused, never half-read; the refusal names the file."""
    slot = tmp_path / "embedded"
    slot.mkdir()
    bad = slot / "metric_coord_shape.SS4_ANGLES.tsv"
    bad.write_text("# source: COD\nvalue\t173.1\n", encoding="utf-8")
    env = child_env(tmp_path)
    for k in [k for k in env if k.startswith("DELFIN_TABLE_METRIC_COORD_SHAPE")]:
        del env[k]
    env["DELFIN_CRYSTAL_TABLES_DIR"] = str(tmp_path)
    code = ("from delfin.weddell.detectors import metric_coord_shape\n"
            "print(metric_coord_shape.SS4_ANGLES)\n")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                       timeout=300, env=env, cwd=str(REPO))
    assert r.returncode != 0, r.stdout
    assert "TableOverrideError" in r.stderr, r.stderr[-2000:]
    assert "SS4_ANGLES" in r.stderr and bad.name in r.stderr, r.stderr[-2000:]


# --- J6: the generator's arithmetic ----------------------------------------------------------

def test_j6_the_generator_returns_the_medians_of_known_angle_pairs(tmp_path, monkeypatch):
    """20 fixture centres built in this test (known angles): the generator returns their medians.

    20 centres is below the shipped ``MIN_N`` of 200, so the measurement runs with the minimum
    lowered to 20 -- the median arithmetic is the product path either way, and lowering it here
    is what lets 20 fixtures reach it.  The fallback at the shipped minimum is its own test
    below, and the window and the medians are asserted separately so a wrong median cannot hide
    behind a correct fallback.
    """
    from delfin.crystaltables.generators import ss4_angles as G
    monkeypatch.setattr(G, "MIN_N", 20)
    # 20 centres with known angles: a spread whose medians are known by construction
    a_vals = [165.0, 166.0, 167.0, 168.0, 169.0, 170.0, 170.0, 171.0, 172.0, 173.0,
              174.0, 175.0, 169.5, 170.5, 171.5, 166.5, 167.5, 168.5, 172.5, 173.5]
    b_vals = [95.0, 96.0, 97.0, 98.0, 99.0, 100.0, 100.0, 101.0, 102.0, 103.0,
              104.0, 105.0, 99.5, 100.5, 101.5, 96.5, 97.5, 98.5, 102.5, 103.5]
    pairs = list(zip(a_vals, b_vals))
    assert len(pairs) == 20
    assert all(G.is_seesaw_like(a, b) for a, b in pairs), "the fixtures must be in the window"
    exp_a = round(float(np.median(a_vals)), 1)
    exp_b = round(float(np.median(b_vals)), 1)
    angles, source, n = G.ss4_angles_from_centres(pairs)
    assert angles == (exp_a, exp_b), (angles, exp_a, exp_b)
    assert n == 20
    assert source == G.COD_SOURCE, source

    # and the same measurement through the file path the product reads: a real seesaw centre.
    # A square plane is NOT one (both trans angles are 180, so its second pair is outside the
    # window) -- that is the window working, and J2 above pins the square plane's own label.
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    _write_seesaw_crystal(corpus / "9000001.xyz")
    ids = corpus / "ids.txt"
    ids.write_text("9000001\n", encoding="utf-8")
    got, n_cn4, n_struct = G.measure(str(corpus), str(ids))
    assert n_struct == 1 and n_cn4 == 1, (n_struct, n_cn4)
    assert len(got) == 1, got                       # the centre is inside the window
    a_got, b_got = got[0]
    assert a_got == pytest.approx(173.1, abs=1e-3), got   # the axial pair, as built
    assert b_got == pytest.approx(101.6, abs=1e-3), got   # the equatorial pair, as built
    # One centre is below MIN_N, so the fallback answers -- which is the documented rule, not a
    # median.  The medians of the 20 fixtures are asserted above, with the minimum lowered.
    angles, source, _n = G.ss4_angles_from_centres(got)
    assert (angles, source) == (G.LITERATURE_ANGLES, G.LITERATURE_SOURCE), (angles, source)


def test_j6_the_generator_falls_back_to_the_octahedron_below_its_minimum():
    """Fewer than 200 centres is not a measurement: the literature shape, and it says so."""
    from delfin.crystaltables.generators import ss4_angles as G
    angles, source, n = G.ss4_angles_from_centres([(173.1, 101.6)] * (G.MIN_N - 1))
    assert angles == G.LITERATURE_ANGLES == (180.0, 90.0)
    assert source == G.LITERATURE_SOURCE
    assert n == G.MIN_N - 1


def test_j6_the_window_selects_on_angles_alone():
    """The window is a>=%g and %g<=%g<=%g -- the tau4 sense.  Out of window is out."""
    from delfin.crystaltables.generators import ss4_angles as G
    assert G.is_seesaw_like(180.0, 90.0) is True      # the cis-divacant octahedron
    assert G.is_seesaw_like(173.1, 101.6) is True     # SF4
    assert G.is_seesaw_like(159.9, 100.0) is False    # a too-narrow axial pair
    assert G.is_seesaw_like(170.0, 135.1) is False    # an equatorial pair too wide
    assert G.is_seesaw_like(170.0, 79.9) is False     # an equatorial pair too narrow


# --- J6b: the generator's corpus handling and its command line ---------------------------------
# Each test here drives one branch of the generator through its product entry point
# (corpus_ids / measure / main).  Every one is red on the base for the reason it names: the
# generator does not exist there.

def test_j6_corpus_ids_intersects_the_id_list(tmp_path):
    """With an ids file, only the listed structures are measured: two crystals on disk, one
    named -- one measured.  The intersection, not the folder."""
    from delfin.crystaltables.generators import ss4_angles as G
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    _write_seesaw_crystal(corpus / "9000001.xyz")
    _write_seesaw_crystal(corpus / "9000002.xyz", axial_deg=170.0, equatorial_deg=110.0)
    ids = corpus / "ids.txt"
    ids.write_text("9000001\n", encoding="utf-8")
    assert G.corpus_ids(str(corpus), str(ids)) == ["9000001"]
    pairs, n_cn4, n_struct = G.measure(str(corpus), str(ids))
    assert (n_struct, n_cn4) == (1, 1), (n_struct, n_cn4, pairs)


def test_j6_corpus_ids_never_returns_a_lockbox_id(tmp_path):
    """An id ending in the lockbox suffix is never returned, so it is never read.  The corpus
    holds one normal and one lockbox-named crystal (a synthetic fixture built here, not COD
    data); the returned list -- and what measure reads -- holds only the normal one."""
    from delfin.crystaltables.generators import ss4_angles as G
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    _write_seesaw_crystal(corpus / "9000001.xyz")
    _write_seesaw_crystal(corpus / "9000000.xyz")   # synthetic, ends in 0: the lockbox suffix
    assert G.corpus_ids(str(corpus)) == ["9000001"]
    pairs, n_cn4, n_struct = G.measure(str(corpus))
    assert (n_struct, n_cn4) == (1, 1), (n_struct, n_cn4, pairs)


def test_j6_measure_limit_caps_the_structures_it_reads(tmp_path):
    """--limit caps the structures measured even when the folder holds more, and the cap counts
    FROM THE FRONT: with two crystals and limit=1 exactly one is read -- the first id, and its
    centre is the one measured.  The second crystal holds a DIFFERENT angle pair, so reading
    from the back instead of the front would report that pair, and reading both would report
    two centres."""
    from delfin.crystaltables.generators import ss4_angles as G
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    _write_seesaw_crystal(corpus / "9000001.xyz")                              # (173.1, 101.6)
    _write_seesaw_crystal(corpus / "9000002.xyz", axial_deg=170.0, equatorial_deg=110.0)
    pairs, n_cn4, n_struct = G.measure(str(corpus), limit=1)
    assert (n_struct, n_cn4) == (1, 1), (n_struct, n_cn4, pairs)
    assert len(pairs) == 1, pairs
    a_got, b_got = pairs[0]
    assert a_got == pytest.approx(173.1, abs=1e-3), pairs   # the FIRST crystal, not the second
    assert b_got == pytest.approx(101.6, abs=1e-3), pairs
    pairs, n_cn4, n_struct = G.measure(str(corpus))
    assert (n_struct, n_cn4) == (2, 2), (n_struct, n_cn4, pairs)


def test_j6_measure_uses_the_pool_only_when_asked_and_possible(tmp_path, monkeypatch):
    """The worker pool is used exactly when workers > 1 AND more than one structure remains:
    never for a single structure, and never when the caller asked for serial."""
    from delfin.crystaltables.generators import ss4_angles as G
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    _write_seesaw_crystal(corpus / "9000001.xyz")
    _write_seesaw_crystal(corpus / "9000002.xyz", axial_deg=170.0, equatorial_deg=110.0)
    one = tmp_path / "one"
    one.mkdir()
    _write_seesaw_crystal(one / "9000003.xyz")
    calls = []

    class _RecordingPool:
        def __init__(self, *a, **k):
            calls.append(a)

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def map(self, fn, paths, chunksize=1):
            return [fn(p) for p in paths]

    monkeypatch.setattr(multiprocessing, "Pool", _RecordingPool)
    pairs, n_cn4, n_struct = G.measure(str(corpus), workers=2)
    assert (n_struct, n_cn4, len(pairs)) == (2, 2, 2), (n_struct, n_cn4, pairs)
    assert len(calls) == 1, calls                      # the pool WAS used
    calls.clear()
    pairs, n_cn4, n_struct = G.measure(str(corpus), workers=1)
    assert (n_struct, len(pairs)) == (2, 2), (n_struct, pairs)
    assert calls == [], calls                          # serial: no pool
    pairs, n_cn4, n_struct = G.measure(str(one), workers=2)
    assert (n_struct, len(pairs)) == (1, 1), (n_struct, pairs)
    assert calls == [], calls                          # one structure: no pool


def test_j6_main_reports_the_measurement_as_json(tmp_path, capsys):
    """--json prints the measurement as JSON: the angles, the source, n and the window used."""
    from delfin.crystaltables.generators import ss4_angles as G
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    _write_seesaw_crystal(corpus / "9000001.xyz")
    rc = G.main(["--corpus", str(corpus), "--json"])
    out = capsys.readouterr().out
    assert rc == 0
    rec = json.loads(out)
    assert rec["source"] == G.LITERATURE_SOURCE        # one centre is below the minimum
    assert rec["angles"] == list(G.LITERATURE_ANGLES)
    assert rec["n"] == 1 and rec["n_cn4_centres"] == 1
    assert rec["window"] == {"a_min": G.A_MIN_DEG, "b_lo": G.B_LO_DEG, "b_hi": G.B_HI_DEG}
    assert rec["min_n"] == G.MIN_N


def test_j6_main_says_so_when_it_falls_back_to_the_octahedron(tmp_path, capsys, monkeypatch):
    """Below the minimum the command says so out loud; at or above it, it does not."""
    from delfin.crystaltables.generators import ss4_angles as G
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    _write_seesaw_crystal(corpus / "9000001.xyz")
    rc = G.main(["--corpus", str(corpus)])
    out = capsys.readouterr().out
    assert rc == 0
    assert "fewer than" in out and G.LITERATURE_SOURCE in out, out   # the fallback, said out loud
    # at or above the minimum the note is gone: one centre, minimum lowered to one
    monkeypatch.setattr(G, "MIN_N", 1)
    rc = G.main(["--corpus", str(corpus)])
    out = capsys.readouterr().out
    assert rc == 0
    assert "fewer than" not in out, out
    assert f"source={G.COD_SOURCE}" in out, out


def test_j6_main_writes_the_slot_file_only_when_asked(tmp_path, capsys):
    """--out writes the slot's override file in the slot's own format; without it, nothing is
    written and the command still succeeds."""
    from delfin.crystaltables.generators import ss4_angles as G
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    _write_seesaw_crystal(corpus / "9000001.xyz")
    slot = tmp_path / "slot" / "metric_coord_shape.SS4_ANGLES.tsv"
    rc = G.main(["--corpus", str(corpus), "--out", str(slot)])
    capsys.readouterr()
    assert rc == 0
    text = slot.read_text(encoding="utf-8")
    assert text.startswith("# source: "), text
    assert f"value\t{G.LITERATURE_ANGLES[0]} {G.LITERATURE_ANGLES[1]}\n" in text, text
    # and a run without --out writes no file and still succeeds
    rc = G.main(["--corpus", str(corpus)])
    capsys.readouterr()
    assert rc == 0
    assert sorted(p.name for p in tmp_path.rglob("*.tsv")) == [slot.name]


# --- control: the instrument itself, asked for in both switch states ----------------------------
# The assertions below are the ones that must hold whatever the switch does -- a break here is a
# break of the change, not of the feature.  They ask the reference function for both states, so
# on the base -- where it takes no state -- they are red for the reason the change names.

def test_control_the_reference_set_is_complete_unit_and_reproducible():
    """``_REFS`` holds every CN4 shape as unit vectors, and the shape measure of each against
    itself is 0; the OFF state is the shipped array and the ON state keeps the same keys."""
    refs = MCS._REFS
    cn4 = sorted(name for (cn, name) in refs if cn == "CN4")
    assert "SS-4 seesaw" in cn4 and "SP-4 square planar" in cn4 and "T-4 tetrahedron" in cn4
    for key in refs:
        assert np.allclose(np.linalg.norm(refs[key], axis=1), 1.0), key
    for key in (("CN4", "SS-4 seesaw"), ("CN4", "SP-4 square planar"), ("CN4", "T-4 tetrahedron")):
        assert MCS.cshm(refs[key].copy(), refs[key]) == pytest.approx(0.0, abs=1e-9), key
    # both states exist, differ in the SS-4 entry alone, and the OFF state is the shipped array
    off_refs, on_refs = MCS._ref_polyhedra(False), MCS._ref_polyhedra(True)
    assert set(off_refs) == set(on_refs)
    changed = {k for k in off_refs
               if not np.array_equal(np.ascontiguousarray(off_refs[k]),
                                     np.ascontiguousarray(on_refs[k]))}
    assert changed == {SS4}, changed
    assert np.array_equal(np.ascontiguousarray(off_refs[SS4]),
                          np.ascontiguousarray(np.array(BASE_SS4)))


def test_control_cshm_separates_the_three_cn4_shapes_on_both_trees():
    """``cshm`` still tells the three CN4 references apart -- the instrument the switch changes
    is the same instrument before and after, so a break here is a break of the change.  Each
    ideal shape is closest to itself in BOTH switch states."""
    refs = MCS._REFS
    ideal = {name: refs[("CN4", name)]
             for name in ("SS-4 seesaw", "SP-4 square planar", "T-4 tetrahedron")}
    for name, ref in ideal.items():
        best = min(ideal, key=lambda o: MCS.cshm(ref.copy(), ideal[o]))
        assert best == name, (name, best)
    for state in (False, True):
        refs_s = MCS._ref_polyhedra(state)
        for name in ("SS-4 seesaw", "SP-4 square planar", "T-4 tetrahedron"):
            key = ("CN4", name)
            ref = refs_s[key]
            best = min((k for k in refs_s if k[0] == "CN4"),
                       key=lambda k: MCS.cshm(ref.copy(), refs_s[k]))
            assert best == key, (state, name, best)