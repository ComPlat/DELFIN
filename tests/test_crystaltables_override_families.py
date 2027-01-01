"""An override file changes the value the detector/builder actually uses.

One test per family (fffree, manta assemble, cod_ideals, wedell detectors).
The constants bind at module import, so each test runs the interpreter as a
child process with the override variable in its environment (conftest
child_env keeps the parent's environment out) and reads the constant the
module actually bound. monkeypatch only; no home path, nothing survives.

The test writes its probe module into tmp_path and runs
``python -c "from delfin... import X; print(X)"`` — proving the value the
detector uses, not a stand-in.
"""
import subprocess
import sys

import pytest

from conftest import child_env

PUBLISHED = {
    "aromatic": "from delfin.fffree.aromatic_bond_targets import AROMATIC_BOND_TARGETS, aromatic_target; print(aromatic_target('C', 'N'))",
    "beta_band": "from delfin.manta.assemble_donor_plane import _BETA_BAND; print(_BETA_BAND)",
    "cod_p50": "from delfin.manta.cod_ideals import cod_ideal_bond; print(cod_ideal_bond('C', 'N'))",
    "angle_tol_deg": "from delfin.weddell.detectors.metric_angles import ANGLE_TOL_DEG; print(ANGLE_TOL_DEG)",
    "coord_geom_tol_deg": "from delfin.weddell.detectors.metric_coord_geom import TOL_DEG; print(TOL_DEG)",
    "pucker_q_planar_max": "from delfin.weddell.detectors.metric_pucker import Q_PLANAR_MAX; print(Q_PLANAR_MAX)",
    "md_face_tol_deg": "from delfin.weddell.detectors.metric_md_direction import FACE_TOL_DEG; print(FACE_TOL_DEG)",
    "donor_collapse_floor_deg": "from delfin.weddell.detectors.metric_donor_collapse import DONOR_COLLAPSE_FLOOR_DEG; print(DONOR_COLLAPSE_FLOOR_DEG)",
}


def run_probe(tmp_path, name, rows, probe):
    """Write the override file, run the probe with the variable set, return stdout."""
    var = f"DELFIN_TABLE_{name.upper()}"
    p = tmp_path / f"{name}.tsv"
    p.write_text(rows)
    env = child_env(tmp_path)
    env[f"{var}"] = str(p)
    r = subprocess.run([sys.executable, "-c", probe], env=env,
                       capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stderr
    return r.stdout.strip()


def test_fffree_aromatic_override(tmp_path):
    out = run_probe(tmp_path, "aromatic_bond_targets",
                    "C-C\t1.5\nC-N\t1.5\nC-O\t1.5\nC-S\t1.5\nN-N\t1.5\n",
                    PUBLISHED["aromatic"])
    assert out == "1.5"


def test_manta_beta_band_override(tmp_path):
    out = run_probe(tmp_path, "beta_band", "value\t4.0\n", PUBLISHED["beta_band"])
    assert out == "4.0"


def test_cod_ideals_override(tmp_path):
    """cod_p50 is a dict: the override must carry every key (a partial file is refused)."""
    from delfin.manta.cod_ideals import _COD_P50
    rows = "".join(f"{k}\t{1.4 if k == 'C-N' else v}\n" for k, v in _COD_P50.items())
    out = run_probe(tmp_path, "cod_p50", rows, PUBLISHED["cod_p50"])
    assert out == "1.4"


def test_weddell_tolerances_override(tmp_path):
    cases = [
        ("angle_tol_deg", "value\t40.0\n", "40.0"),
        ("coord_geom_tol_deg", "value\t30.0\n", "30.0"),
        ("pucker_q_planar_max", "value\t0.25\n", "0.25"),
        ("md_face_tol_deg", "value\t30.0\n", "30.0"),
        ("donor_collapse_floor_deg", "value\t45.0\n", "45.0"),
    ]
    for name, rows, want in cases:
        out = run_probe(tmp_path, name, rows, PUBLISHED[name])
        assert out == want, name


def test_identity_without_override(tmp_path):
    """No override anywhere: every wired constant carries its published value.

    The child runs with conftest's ``child_env`` (its own HOME), so a real
    ~/.delfin/crystal_tables on the host cannot leak an override into the
    identity check — the values asserted here must be the shipped ones.
    """
    checks = [
        ("from delfin.fffree.aromatic_bond_targets import AROMATIC_BOND_TARGETS; print(AROMATIC_BOND_TARGETS['C','C'])", "1.387"),
        ("from delfin.manta.assemble_donor_plane import _BETA_BAND; print(_BETA_BAND)", "5.2"),
        ("from delfin.manta.cod_ideals import _COD_P50; print(_COD_P50['C-C'])", "1.396"),
        ("from delfin.weddell.detectors.metric_angles import ANGLE_TOL_DEG; print(ANGLE_TOL_DEG)", "45.0"),
        ("from delfin.weddell.detectors.metric_pucker import Q_SP3_MIN; print(Q_SP3_MIN)", "0.05"),
        ("from delfin.weddell.detectors.metric_md_direction import LINEAR_TOL_DEG; print(LINEAR_TOL_DEG)", "168.0"),
        ("from delfin.weddell.detectors.metric_donor_collapse import DONOR_COLLAPSE_FLOOR_DEG; print(DONOR_COLLAPSE_FLOOR_DEG)", "50.0"),
    ]
    env = child_env(tmp_path)
    for probe, want in checks:
        r = subprocess.run([sys.executable, "-c", probe], env=env,
                           capture_output=True, text=True, timeout=120)
        assert r.returncode == 0, r.stderr
        assert r.stdout.strip() == want, probe
