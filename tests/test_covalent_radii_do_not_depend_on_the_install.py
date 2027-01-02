"""Bond cut-offs must not depend on whether the optional ``mendeleev``
package (a [chem] extra) is installed.

The loader ``delfin.xyz_io._load_covalent_radii`` reads Pyykko-2009 radii
from mendeleev when it is importable; every caller that receives ``None``
fell back to ``xyz_io._COVALENT_RADII_FALLBACK``, a hand-kept compact table:
the two branches disagreed (Fe 1.25 vs 1.16) and the fallback lacked the
whole 6th row (Pt, Ir, Au, W, Hf..Bi), so ``topology_hard_gate`` and
``build_up_complex`` saw different bond graphs depending on the install.
Their bond cut-offs now resolve through ``xyz_io._covalent_radii_table``,
which falls back to ``_COVALENT_RADII_PYYKKO_2009``, the same static content
mendeleev serves. The compact table stays the built-in table of the
first-sphere writers (a different convention; the inputs DELFIN writes are
pinned by tests/test_the_inputs_delfin_writes_stay_what_they_were.py).

What each test measures (each RED on the base for the reason named there):

``fallback_table_matches_mendeleev``      the static table equals the values
    mendeleev serves for all 118 elements (exact: mendeleev stores integer
    pm, so the Å values are exact to 2 decimals). Red on the base: Fe 1.25
    vs 1.16, Pt missing.
``gate_table_without_mendeleev_is_pyykko``
    ``topology_hard_gate._radii_table()`` with the mendeleev import blocked
    answers Fe 1.16 and Pt 1.23 -- the same numbers the gate uses with the
    install. Red on the base: 1.25 and KeyError.
``bond_graph_identical_with_or_without_mendeleev``
    The product bond-graph path (``_xyz_bond_graph``, the function
    ``validate_topology_invariant`` builds its bond set with) gives the
    same bond list in a child process whose mendeleev import fails as in
    this process. The probe pair (Pt-P at 3.00 A, Fe-O at 2.40 A) straddles
    the old fallback's cut-offs, so the base's two branches disagree.
``owner_fallback_feeds_the_product_path_when_the_loader_says_none``
    With the loader reporting None, ``topology_hard_gate._radii_table()``
    must answer with the Pyykko numbers, keep the probe's phantom Fe-O
    bond away, and still bond water's O-H (the control lives inside this
    test). Red on the base: the product's fallback is the old table.
``owner_resolver_prefers_the_loader_table_when_present``
    The owner's resolver returns the installed source's table when one is
    served. Red on the base: the owner has no resolver — each consumer
    spelled the loader-or-table choice out itself.
``occupier_uses_the_owner_loader``         ``delfin.occupier``'s radii names
    are the owner's objects, not copies (module-level AND inside
    ``run_OCCUPIER`` -- checked by source scan of the function). Red on the
    base: byte-copy table and a private nested loader with its own cache.
"""
from __future__ import annotations

import ast
import json
import subprocess
import sys
from pathlib import Path

import pytest

import delfin.occupier as occupier
import delfin.xyz_io as xyz_io
from delfin.topology_hard_gate import _radii_table, _parse_xyz, _xyz_bond_graph

REPO = Path(__file__).resolve().parent.parent

# The static fallback must equal Pyykko-2009 exactly; these spot values come
# from mendeleev's own table (measured on mendeleev 0.20.1, integer pm).
PYYKKO_SPOT = {"H": 0.32, "Fe": 1.16, "Ni": 1.10, "Cu": 1.12, "Zn": 1.18,
               "Pt": 1.23, "Ir": 1.22, "Au": 1.24, "W": 1.37, "Hf": 1.52,
               "Bi": 1.51, "Tc": 1.28}

_CHILD_BLOCK = """
import sys, json
from pathlib import Path

class _BlockMendeleev:
    def find_spec(self, name, path=None, target=None):
        if name == "mendeleev" or name.startswith("mendeleev."):
            raise ModuleNotFoundError("No module named 'mendeleev'", name=name)
        return None

sys.meta_path.insert(0, _BlockMendeleev())
sys.path.insert(0, {repo!r})

from delfin.topology_hard_gate import _radii_table, _parse_xyz, _xyz_bond_graph
from delfin import build_up_complex as _BU
radii = _radii_table()
_uphill = None
if {uphill!r}:
    _up_dir = Path({probe_dir!r})
    _up_dir.mkdir(parents=True, exist_ok=True)
    (_up_dir / "input.xyz").write_text({ptp!r})
    _uphill = _BU._compute_uphill_atoms(_up_dir / "input.xyz", include_metals=True)
print(json.dumps({{
    "fe": radii.get("Fe"),
    "pt": radii.get("Pt"),
    "bonds": _xyz_bond_graph(_parse_xyz({xyz!r}), radii),
    "ptp_uphill": _uphill,
}}))
"""


def _child_without_mendeleev(xyz: str, uphill: bool = False,
                             probe_dir: Path | None = None) -> dict:
    """Run the product radii/bond-graph path in a child whose mendeleev
    import fails the way a [chem]-less install presents it. The uphill
    probe writes its input under *probe_dir* (a test's tmp_path)."""
    code = _CHILD_BLOCK.format(repo=str(REPO), xyz=xyz, uphill=uphill,
                               probe_dir=str(probe_dir or ""), ptp=PTP_XYZ)
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True,
                          text=True, timeout=180, cwd=str(REPO))
    assert proc.returncode == 0, proc.stderr[-2000:]
    return json.loads(proc.stdout.strip().splitlines()[-1])


def _parent_bonds(xyz: str) -> list:
    return _xyz_bond_graph(_parse_xyz(xyz), _radii_table())


# Pt-P at 3.00 A: old fallback cut-off (1.20 default + 1.07) * 1.3 = 2.95
# (no bond) vs Pyykko (1.23 + 1.11) * 1.3 = 3.04 (bond).
# Fe-O at 2.40 A: old fallback (1.25 + 0.66) * 1.3 = 2.48 (bond) vs Pyykko
# (1.16 + 0.63) * 1.3 = 2.33 (no bond). The base's two branches disagree.
PROBE_XYZ = """4 probe straddling the old fallback cut-offs
Pt 0.000 0.000 0.000
P  3.000 0.000 0.000
Fe 0.000 6.000 0.000
O  0.000 8.400 0.000
"""

WATER_XYZ = """3 control: a bond every table agrees on
O 0.000 0.000 0.000
H 0.960 0.000 0.000
H 0.000 0.960 0.000
"""

# build_up_complex's product probe (from arm a2): a Pt-P pair the uphill
# selector must pick as first sphere when metals are included.
PTP_XYZ = "2\nPt-P probe\nPt 0.000 0.000 0.000\nP  3.000 0.000 0.000\n"


def test_fallback_table_matches_mendeleev():
    """The static table is what mendeleev serves: all 118 elements, exact."""
    table = xyz_io._COVALENT_RADII_PYYKKO_2009
    assert len(table) == 118, f"expected H..Og, got {len(table)} entries"
    for sym, expected in PYYKKO_SPOT.items():
        assert sym in table, f"{sym} missing from the static table"
        assert table[sym] == pytest.approx(expected, abs=1e-9), (
            f"{sym}: fallback {table[sym]} != Pyykko-2009 {expected}")
    try:
        from mendeleev import element
    except Exception:
        element = None
    if element is None:
        # No mendeleev here: the spot values above are the pin.
        return
    for Z in range(1, 119):
        el = element(Z)
        pm = getattr(el, "covalent_radius_pyykko", None)
        assert pm is not None, f"mendeleev lost pyykko for {el.symbol}"
        assert table[el.symbol] == pytest.approx(float(pm) / 100.0, abs=1e-9), (
            f"{el.symbol}: fallback {table[el.symbol]} vs mendeleev {float(pm)/100.0}")


def test_gate_table_without_mendeleev_is_pyykko():
    """With the import blocked, the gate still sees the Pyykko numbers."""
    child = _child_without_mendeleev(PROBE_XYZ)
    assert child["fe"] == pytest.approx(1.16, abs=1e-9), (
        f"blocked-install gate table Fe={child['fe']}, mendeleev gives 1.16")
    assert child["pt"] == pytest.approx(1.23, abs=1e-9), (
        f"blocked-install gate table Pt={child['pt']}, mendeleev gives 1.23")


def test_bond_graph_identical_with_or_without_mendeleev():
    """The product bond path answers the same bond list on both installs.

    Control-first inside this test: WATER's bond graph must be identical
    across the two installs on EVERY table (its O-H cut-off is above
    0.96 A both for the old fallback and for Pyykko), so the control
    runs and passes on the base and the branch; the PROBE assertion that
    follows is what makes this test red on the base."""
    water_parent = _parent_bonds(WATER_XYZ)
    water_child = _child_without_mendeleev(WATER_XYZ)
    assert [list(b) for b in water_child["bonds"]] == \
        [list(b) for b in water_parent] == [[0, 1], [0, 2]], (
        "control broke: even water's bonds depend on the install — the "
        "bond detector or tables are unusable")
    parent = _parent_bonds(PROBE_XYZ)
    child = _child_without_mendeleev(PROBE_XYZ)
    assert [list(b) for b in child["bonds"]] == [list(b) for b in parent], (
        f"bond graph depends on the install: with mendeleev {parent}, "
        f"without {child['bonds']}")


def test_owner_fallback_feeds_the_product_path_when_the_loader_says_none():
    """When the loader reports None (no mendeleev), the table the PRODUCT
    path uses must be the Pyykko one — and water, the bond every table
    agrees on, must still bond through that table. On the base the
    fallback the product falls back to is the old table: Fe 1.25, no Pt,
    and the Fe-O probe bond at 2.40 A appears that should not."""
    import delfin.topology_hard_gate as thg

    seen_sources = []

    def _none_loader(source="pyykko2009"):
        seen_sources.append(str(source))
        return None

    # Patch every binding the product path can reach, in either layout:
    # the base's module-level import in topology_hard_gate, and the
    # owner's own global the branch's resolver reads.
    monkey_save = []
    for mod in (thg, xyz_io):
        old = getattr(mod, "_load_covalent_radii", None)
        monkey_save.append((mod, "_load_covalent_radii", old))
        setattr(mod, "_load_covalent_radii", _none_loader)
    try:
        radii = thg._radii_table()
        assert radii.get("Fe") == pytest.approx(1.16, abs=1e-9), (
            "with the loader reporting None the product table must be the "
            f"Pyykko one, got Fe={radii.get('Fe')}")
        assert radii.get("Pt") == pytest.approx(1.23, abs=1e-9), (
            f"Pyykko table must carry Pt, got {radii.get('Pt')}")
        # The probe: Fe-O at 2.40 A must NOT bond at Pyykko radii
        # ((1.16+0.63)*1.3 = 2.33); the old table bonded it (2.48).
        probe_bonds = thg._xyz_bond_graph(thg._parse_xyz(PROBE_XYZ), radii)
        assert [2, 3] not in [list(b) for b in probe_bonds], (
            "old fallback's Fe-O bond is back: the product's fallback is "
            "not the Pyykko table")
        # Control inside the same red test: water O-H bonds under BOTH
        # tables (cut-off (0.31/0.32 + 0.63/0.66) * 1.3 > 0.96 either way).
        water = thg._xyz_bond_graph(thg._parse_xyz(WATER_XYZ), radii)
        assert sorted(map(list, water)) == [[0, 1], [0, 2]], (
            "even the control broke — the fallback table is not usable")
        # The product must ask for the Pyykko convention, not another one.
        assert seen_sources and all(s == "pyykko2009" for s in seen_sources), (
            f"product path requested radii source {seen_sources}")
        # Copy semantics: the returned table is the caller's to keep —
        # mutating it must not corrupt the owner's static table.
        owner_fe = xyz_io._COVALENT_RADII_PYYKKO_2009["Fe"]
        try:
            radii["Fe"] = 9.99
            assert xyz_io._COVALENT_RADII_PYYKKO_2009["Fe"] == pytest.approx(
                1.16, abs=1e-9), (
                "resolver handed out the owner's table itself; one caller's "
                "mutation would poison every later bond cut-off")
        finally:
            xyz_io._COVALENT_RADII_PYYKKO_2009["Fe"] = owner_fe
    finally:
        for mod, name, old in monkey_save:
            if old is None:
                delattr(mod, name)
            else:
                setattr(mod, name, old)


def test_owner_resolver_prefers_the_loader_table_when_present():
    """The resolver's other branch: when a (simulated) install serves a
    table, that table — not the static one — is what the product path
    gets. Red on the base: the owner has no resolver to call."""
    resolver = getattr(xyz_io, "_covalent_radii_table", None)
    assert resolver is not None, (
        "delfin.xyz_io._covalent_radii_table missing: the fallback "
        "decision has no owner and every consumer spells it out again")
    served = {"H": 0.99, "Fe": 0.98, "Pt": 0.97}  # unlike Pyykko on purpose

    def _stub_loader(source="pyykko2009"):
        return dict(served)

    old = xyz_io._load_covalent_radii
    xyz_io._load_covalent_radii = _stub_loader
    try:
        got = resolver("pyykko2009")
    finally:
        xyz_io._load_covalent_radii = old
    assert got == served, (
        f"resolver must return the installed source's table, got {got}")


def test_archived_structure_bond_graph_identical_with_or_without_mendeleev():
    """A real stored structure (results_overview fixture with an Fe centre,
    27 atoms) yields the same bond list through the product path with and
    without mendeleev after the change. The stored Fe-O contact sits at
    2.468 A: INSIDE the old fallback's cut-off ((1.25+0.66)*1.3 = 2.483)
    and OUTSIDE the Pyykko one ((1.16+0.63)*1.3 = 2.327), so on the base
    the two installs disagree on this exact bond, and the last assertion
    proves the comparison could have failed."""
    xyz = (REPO / "tests" / "fixtures" / "results_overview"
           / "bond_orders" / "nitro" / "initial.xyz").read_text()
    parent = _parent_bonds(xyz)
    child = _child_without_mendeleev(xyz)
    assert [list(b) for b in child["bonds"]] == [list(b) for b in parent], (
        "archived structure's bond graph depends on the install")
    # The comparison must mean something: the graph has bonds, and it is
    # one the OLD fallback actually changed (checked against the old table
    # here in the test process — no install dependence in this assertion).
    assert parent, "fixture must yield bonds for the comparison to mean anything"
    old_fallback = {
        "H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "Fe": 1.25, "Cl": 1.02,
    }
    from delfin.topology_hard_gate import BOND_TOL
    old_bonds = _xyz_bond_graph(_parse_xyz(xyz), old_fallback, tol=BOND_TOL)
    assert [list(b) for b in old_bonds] != [list(b) for b in parent], (
        "this fixture must straddle the old fallback's cut-offs, or it "
        "proves nothing about the install dependence")


def test_uphill_atoms_same_with_or_without_mendeleev(tmp_path):
    """build_up_complex._compute_uphill_atoms (the product path that reads
    the radii table through the owner's resolver) answers the same with and
    without mendeleev. Red on the base: the uphill selector saw the old
    compact fallback without the install."""
    from delfin import build_up_complex as BU
    probe = tmp_path / "uphill.xyz"
    probe.write_text(PTP_XYZ)
    parent = BU._compute_uphill_atoms(probe, include_metals=True)
    child = _child_without_mendeleev(PROBE_XYZ, uphill=True,
                                     probe_dir=tmp_path / "child")
    assert child["ptp_uphill"] == parent, (
        "uphill atom selection depends on whether mendeleev is installed")
    # Enough atoms selected to make the comparison meaningful.
    assert len(parent) >= 2, (
        f"uphill selection too small to pin the product path: {parent}")


def test_occupier_uses_the_owner_loader_and_table():
    """occupier's radii names ARE the owner's objects (module level), and
    run_OCCUPIER defines no private loader/fallback/cache of its own."""
    assert occupier.load_covalent_radii is xyz_io._load_covalent_radii
    assert occupier.COVALENT_RADII_FALLBACK is xyz_io._COVALENT_RADII_FALLBACK
    assert occupier.COVALENT_RADII_CACHE is xyz_io._RADII_CACHE
    tree = ast.parse((REPO / "delfin" / "occupier.py").read_text())
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name == "run_OCCUPIER":
            nested = {n.name for n in ast.walk(node)
                      if isinstance(n, ast.FunctionDef)} - {"run_OCCUPIER"}
            assert "load_covalent_radii" not in nested, (
                "run_OCCUPIER re-defines its own loader -> private cache")
            assigned = set()
            for n in ast.walk(node):
                if isinstance(n, (ast.Assign, ast.AnnAssign)):
                    targets = n.targets if isinstance(n, ast.Assign) else [n.target]
                    for t in targets:
                        if isinstance(t, ast.Name):
                            assigned.add(t.id)
            for name in ("COVALENT_RADII_FALLBACK", "COVALENT_RADII_CACHE"):
                assert name not in assigned, (
                    f"run_OCCUPIER re-binds {name} -> a copy outside the owner")
