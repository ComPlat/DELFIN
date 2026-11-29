"""DELFIN_MANTA_ML_DISTANCE_EDGES (29.11.2026): the XYZ-side heavy-atom component count of MANTA's post-xTB topology
check joins a metal and a heavy atom within 1.30 x MANTA's own M-D check length, instead of relying on Open Babel's
bond perception for the metal-donor bonds.  Real-run defect: [Fe(OH2)6] converged to a correct octahedron, Open Babel
perceived no Fe-O bond, the XYZ read as 7 components against 1 and every GUPPY run was rejected."""
import math

import pytest

from delfin.manta import topology_checks as TC

pytestmark = pytest.mark.skipif(not TC.OPENBABEL_AVAILABLE, reason="Open Babel not installed")

FE_AQ = "[OH2+][Fe-3]([OH2+])([OH2+])([OH2+])([OH2+])[OH2+]"
CISPLATIN = "N[Pt](N)(Cl)Cl"
AXES = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]


def _mlde_test_frame(e):
    """two unit vectors perpendicular to the axis e and to each other (test geometry only)."""
    u = (0.0, 0.0, 1.0) if abs(e[2]) < 0.9 else (1.0, 0.0, 0.0)
    p = (e[1] * u[2] - e[2] * u[1], e[2] * u[0] - e[0] * u[2], e[0] * u[1] - e[1] * u[0])
    n = math.sqrt(sum(c * c for c in p))
    p = tuple(c / n for c in p)
    w = (e[1] * p[2] - e[2] * p[1], e[2] * p[0] - e[0] * p[2], e[0] * p[1] - e[1] * p[0])
    return p, w


def _mlde_fe_aqua_xyz(far=None):
    """ideal [Fe(OH2)6]: Fe-O 2.05 A, O-H 0.97 A, H-O-H 104.5 deg, H pointing away; `far` = index of an aqua put at
    4.5 A (a ligand that really left)."""
    lines = ["Fe 0.000000 0.000000 0.000000"]
    a = math.radians(104.5 / 2)
    for k, e in enumerate(AXES):
        r = 4.5 if k == far else 2.05
        o = tuple(r * c for c in e)
        p, _ = _mlde_test_frame(e)
        lines.append("O %.6f %.6f %.6f" % o)
        for s in (1, -1):
            h = tuple(o[i] + 0.97 * (math.cos(a) * e[i] + s * math.sin(a) * p[i]) for i in range(3))
            lines.append("H %.6f %.6f %.6f" % h)
    return "\n".join(lines)


def _mlde_cisplatin_xyz():
    lines = ["Pt 0.000000 0.000000 0.000000", "Cl 2.310000 0.000000 0.000000", "Cl 0.000000 2.310000 0.000000"]
    for e in ((-1, 0, 0), (0, -1, 0)):
        n = tuple(2.05 * c for c in e)
        lines.append("N %.6f %.6f %.6f" % n)
        p, w = _mlde_test_frame(e)
        for k in range(3):
            f = 2 * math.pi * k / 3
            d = [0.334 * e[i] + 0.943 * (math.cos(f) * p[i] + math.sin(f) * w[i]) for i in range(3)]
            lines.append("H %.6f %.6f %.6f" % tuple(n[i] + 1.01 * d[i] for i in range(3)))
    return "\n".join(lines)


def test_fe_aqua_rejected_without_switch(monkeypatch):
    monkeypatch.delenv("DELFIN_MANTA_ML_DISTANCE_EDGES", raising=False)
    x = TC._heavy_component_stats_xyz(_mlde_fe_aqua_xyz())
    assert TC._heavy_component_stats_smiles(FE_AQ) == (1, 7, 7)
    if x[0] == 1:
        pytest.skip("this Open Babel perceives the Fe-O bonds; the defect does not reproduce here")
    assert not TC._fragment_topology_ok(_mlde_fe_aqua_xyz(), FE_AQ)


def test_fe_aqua_one_component_with_switch(monkeypatch):
    monkeypatch.setenv("DELFIN_MANTA_ML_DISTANCE_EDGES", "1")
    assert TC._heavy_component_stats_xyz(_mlde_fe_aqua_xyz()) == (1, 7, 7)
    assert TC._global_heavy_connectivity_ok(_mlde_fe_aqua_xyz(), FE_AQ)
    assert TC._fragment_topology_ok(_mlde_fe_aqua_xyz(), FE_AQ)


def test_detached_aqua_stays_a_fragment(monkeypatch):
    monkeypatch.setenv("DELFIN_MANTA_ML_DISTANCE_EDGES", "1")
    assert TC._heavy_component_stats_xyz(_mlde_fe_aqua_xyz(far=0)) == (2, 6, 7)


def test_cisplatin_unchanged(monkeypatch):
    monkeypatch.delenv("DELFIN_MANTA_ML_DISTANCE_EDGES", raising=False)
    xyz = _mlde_cisplatin_xyz()
    off = (TC._heavy_component_stats_xyz(xyz), TC._fragment_topology_ok(xyz, CISPLATIN))
    monkeypatch.setenv("DELFIN_MANTA_ML_DISTANCE_EDGES", "1")
    on = (TC._heavy_component_stats_xyz(xyz), TC._fragment_topology_ok(xyz, CISPLATIN))
    assert off == on
    assert on == ((1, 5, 5), True)


def test_guppy_scope_only_in_the_post_xtb_check(monkeypatch):
    """switch 'guppy': GUPPY's post-xTB check accepts the converged Fe(aq); the constructor-side calls (no keyword)
    keep the old verdict, so MANTA's own frames are unchanged."""
    from delfin import guppy_sampling as GS
    monkeypatch.setenv("DELFIN_MANTA_ML_DISTANCE_EDGES", "guppy")
    xyz = _mlde_fe_aqua_xyz()
    ok, why = GS._topology_checks_pass(xyz_delfin=xyz, smiles=FE_AQ, mol_template=None, stage="xtb")
    assert ok, why
    if TC._heavy_component_stats_xyz(xyz)[0] != 1:      # Open Babel misses Fe-O here: constructor side unchanged
        assert not TC._fragment_topology_ok(xyz, FE_AQ)
    monkeypatch.delenv("DELFIN_MANTA_ML_DISTANCE_EDGES", raising=False)
    if TC._heavy_component_stats_xyz(xyz)[0] != 1:
        assert not GS._topology_checks_pass(xyz_delfin=xyz, smiles=FE_AQ, mol_template=None, stage="xtb")[0]


# --- the shipped default: 'guppy' rides with the champion construction env to every entry point ------------------


def test_the_switch_ships_with_the_champion_construction():
    from delfin import cli_manta
    assert cli_manta.construction_env("champion", environ={})["DELFIN_MANTA_ML_DISTANCE_EDGES"] == "guppy"
    # the lean presets carry no extra env, as for every other non-FFFREE champion setting
    assert "DELFIN_MANTA_ML_DISTANCE_EDGES" not in cli_manta.construction_env("builder", environ={})
    assert "DELFIN_MANTA_ML_DISTANCE_EDGES" not in cli_manta.construction_env("default", environ={})


def test_off_from_the_environment_overrides_the_shipped_value():
    from delfin import cli_manta
    env = cli_manta.construction_env("champion", environ={"DELFIN_MANTA_ML_DISTANCE_EDGES": "off"})
    assert env["DELFIN_MANTA_ML_DISTANCE_EDGES"] == "off"


def test_a_control_run_gets_the_shipped_value_and_can_switch_it_off():
    from delfin.common import manta_settings
    shipped = {}
    manta_settings.apply_construction_env({}, shipped)
    assert shipped["DELFIN_MANTA_ML_DISTANCE_EDGES"] == "guppy"
    off = {}
    manta_settings.apply_construction_env({"MANTA_ENV": "DELFIN_MANTA_ML_DISTANCE_EDGES=off"}, off)
    assert off["DELFIN_MANTA_ML_DISTANCE_EDGES"] == "off"


def test_the_dashboard_gets_the_shipped_value():
    from delfin.dashboard import structure_editor as se
    assert se._manta_best_env(3, construction="champion", method="gfn2", rank=True)[
        "DELFIN_MANTA_ML_DISTANCE_EDGES"] == "guppy"


def test_fe_aqua_passes_under_the_shipped_champion_env(monkeypatch):
    from delfin import cli_manta
    from delfin import guppy_sampling as GS
    monkeypatch.delenv("DELFIN_MANTA_ML_DISTANCE_EDGES", raising=False)
    for key, value in cli_manta.construction_env("champion", environ={}).items():
        monkeypatch.setenv(key, value)
    ok, why = GS._topology_checks_pass(xyz_delfin=_mlde_fe_aqua_xyz(), smiles=FE_AQ, mol_template=None, stage="xtb")
    assert ok, why


@pytest.mark.parametrize("value", ["off", "0", ""])
def test_off_is_the_old_call_exactly(monkeypatch, value):
    """'off' (or 0, or empty) calls the fragment check exactly as before the fix: no keyword, so the old code path;
    and the verdicts on Fe(aq), the detached aqua and cisplatin equal those with the switch unset."""
    from delfin import guppy_sampling as GS
    calls = []
    real = GS._fragment_topology_ok

    def _spy(*args, **kwargs):
        calls.append(kwargs)
        return real(*args, **kwargs)

    cases = ((_mlde_fe_aqua_xyz(), FE_AQ), (_mlde_fe_aqua_xyz(far=0), FE_AQ), (_mlde_cisplatin_xyz(), CISPLATIN))
    monkeypatch.setattr(GS, "_fragment_topology_ok", _spy)
    monkeypatch.setenv("DELFIN_MANTA_ML_DISTANCE_EDGES", value)
    got = [GS._topology_checks_pass(xyz_delfin=x, smiles=s, mol_template=None, stage="xtb") for x, s in cases]
    assert calls and all(kw == {} for kw in calls)
    monkeypatch.delenv("DELFIN_MANTA_ML_DISTANCE_EDGES", raising=False)
    calls.clear()
    assert [GS._topology_checks_pass(xyz_delfin=x, smiles=s, mol_template=None, stage="xtb") for x, s in cases] == got
    assert all(kw == {} for kw in calls)
    assert got[2][0], got[2]                                  # cisplatin passes either way


def test_guppy_keeps_the_detached_aqua_a_fragment(monkeypatch):
    monkeypatch.setenv("DELFIN_MANTA_ML_DISTANCE_EDGES", "guppy")
    assert TC._heavy_component_stats_xyz(_mlde_fe_aqua_xyz(far=0), ml_distance_edges=True) == (2, 6, 7)
