"""The audit's unit forks (finding 14) come from ``delfin.common.units``.

``delfin/common/units.py`` states the CODATA 2018 factors once. Duplication
audit 2026-12-20 finding 14 counted the forks left in the dashboard:
``energy_labels.py`` held ``627.509474``, ``helpers.py`` held its own
``0.529177210903`` literal, and ``molecule_viewer.py`` held ``0.529177249`` --
a value matching NEITHER CODATA 2018 (a_0 = 0.529177210903 A, units.py:51) NOR
ORCA 6.1.1's printed table (manual sec. 10.3, ``1 a0 = 0.5291772083 A``),
wrong in the 8th significant digit.

This file pins three things:

* every routed site holds THE units.py OBJECT, not merely an equal number --
  ``==`` would pass on the base, where each fork carried its own literal with
  a coincidentally close value; ``is`` cannot (the identity pattern of
  ``tests/test_one_source_for_energy_factors.py::test_the_migrated_constants_
  are_the_shared_objects_and_not_copies``);
* the conversion the PRODUCT performs (``format_xyz_comment_label``,
  ``parse_neb_final_interp``, ``coord_to_xyz``) is the CODATA conversion,
  digit for digit -- driven through the public function, not the constant;
* no float literal that IS the Bohr radius (to 1e-12) is open-coded anywhere
  under ``delfin/dashboard/``, and ``units.py`` itself states which source its
  a_0 is from, so a reader can check it against CODATA or ORCA without asking
  the code.

``structure_editor.py`` and ``gfn_optimize.py`` hold two further forks; both
files belong to the delfin-viewer session (ops/claims) and are handed to its
viewer PR. Their pins below are ``xfail(strict=True)`` naming that handoff:
they FAIL now (the fork is still there), and the viewer PR turning them XPASS
is what retires the xfail.

Which value is right is a documented question, not a taste: CODATA 2018 is
the source of record (a_0 = 0.529 177 210 903 A; 1 E_h = 627.509 474 063
kcal/mol with the 4.184 J thermochemical calorie), and ORCA 6.1.1's own units
table (manual sec. 10.3) prints coarser, older display values -- it is a
cross-check, not a rival definition. The literal below is written out, not
imported: importing would only compare the module with itself.
"""

from __future__ import annotations

import ast
import importlib
import re
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.common import units

ROOT = Path(__file__).resolve().parents[1]

#: CODATA 2018 Bohr radius in Angstrom, written out, not imported from the
#: module under test. Source: CODATA 2018, 0.529 177 210 903(80) x 1e-10 m --
#: a measured constant with a standard uncertainty, not fixed by the 2019 SI;
#: ORCA 6.1.1 manual sec. 10.3 prints the CODATA 1998 0.5291772083 for display.
CODATA_BOHR_ANGSTROM = 0.529177210903

#: The Bohr forks still open in the CLAIMED viewer files, and who owns them.
VIEWER_HANDOFF = ("handoff to delfin-viewer session (ops/claims): its viewer "
                  "PR routes this constant through delfin.common.units")


# ---------------------------------------------------------------------------
# the source itself states where its value comes from (RED on the base:
# units.py:43 named CODATA only, without the a_0 digits or the ORCA sec. 10.3
# cross-check this package was asked to make checkable)
# ---------------------------------------------------------------------------

def test_units_module_states_its_bohr_radius_source_with_digits():
    """Named input that makes it fail on origin/main: units.py:43-47 there
    reads ``#: Bohr -> Angstrom.  CODATA 2018 (a_0 = 0.529 177 210 903 A).``
    with no ORCA cross-check -- the ORCA-sec sentence is absent, so the
    second assert fails on the base and passes once the comment names both
    sources. The value itself must not have moved.
    """
    text = (ROOT / "delfin" / "common" / "units.py").read_text(encoding="utf-8")
    assert "0.529 177 210 903" in text, "units.py must state the a_0 digits"
    assert "10.3" in text, (
        "units.py must name the ORCA units table (manual sec. 10.3) it was "
        "cross-checked against, so a reader can settle 'CODATA or ORCA' "
        "without asking the code")
    assert units.BOHR_TO_ANGSTROM == CODATA_BOHR_ANGSTROM, (
        "the cross-check is not permission to move the value")


# ---------------------------------------------------------------------------
# identity: the routed sites hold THE units.py object, not an equal copy
# (RED on the base for energy_labels and the molecule_viewer local: there
#  each was its own float object)
# ---------------------------------------------------------------------------

def _units_objects() -> tuple:
    return (units.HARTREE_TO_KJ_MOL, units.HARTREE_TO_KCAL_MOL, units.KCAL_TO_KJ,
            units.HARTREE_TO_EV, units.BOHR_TO_ANGSTROM,
            units.GAS_CONSTANT_KCAL_MOL_K)


def test_the_routed_dashboard_constants_are_the_units_objects():
    """``==`` would pass on the base -- a second copy that happens to carry a
    close value today is exactly the defect. Identity cannot be satisfied by
    a re-typed literal.
    """
    shared = _units_objects()
    named = [
        ("delfin.dashboard.energy_labels", "HARTREE_TO_KCAL_PER_MOL"),
        ("delfin.dashboard.helpers", "_HARTREE_TO_KCAL_MOL"),
        ("delfin.dashboard.helpers", "_BOHR_TO_ANGSTROM"),
    ]
    failures = []
    for module_name, constant in named:
        got = getattr(importlib.import_module(module_name), constant)
        if not any(got is value for value in shared):
            failures.append(f"{module_name}.{constant} = {got!r} is its own "
                            "number, not an object from delfin.common.units")
    assert not failures, "\n".join(failures)


def test_coord_to_xyz_converts_with_the_codata_bohr_radius():
    """The wrong-value fork, pinned where the AUDIT cannot re-form: the
    function no longer holds a literal to inspect, so the conversion is
    checked digit for digit at an amplitude that separates 0.529177249 from
    CODATA in the 6th decimal the printed coordinate carries.

    ``coord_to_xyz`` is the product path the dashboard tabs call when a user
    opens a TURBOMOLE ``coord`` file (tab_calculations_browser.py:12251,
    tab_remote_archive.py:1979, tab_turbomole_builder.py:359).
    """
    from delfin.dashboard.molecule_viewer import coord_to_xyz

    coord = ("$coord\n"
             "   0.00000000000000    0.00000000000000    0.00000000000000    O\n"
             " 100.00000000000000    0.00000000000000    0.00000000000000    H\n")
    xyz = coord_to_xyz(coord)
    expected = 100.0 * CODATA_BOHR_ANGSTROM
    assert f"{expected:12.6f}" in xyz, (
        f"coord_to_xyz printed {xyz!r}: a 100-bohr axis does not come out at "
        f"the CODATA {expected:.6f} A")
    # The base value fails the line above by 3.8e-6 A (52.917725 printed).
    # And the conversion is EXACTLY the module's, not 'close to' it:
    parsed = [ln.split() for ln in xyz.splitlines()[2:] if ln.strip()]
    h = [r for r in parsed if r[0] == "H"][0]
    assert float(h[1]) == round(100.0 * units.BOHR_TO_ANGSTROM, 6)


def test_coord_to_xyz_does_not_take_an_older_codata_bohr_radius():
    """A 100-bohr axis separates the 1986 value (0.529177249) but not
    ORCA's printed 1998 value (0.5291772083): 100 x 2.6e-9 A sits below
    the 6th decimal. A 1000-bohr axis prints 529.177211 with CODATA 2018
    and 529.177208 with the 1998 value, so a fork back to either fails
    here. The 2014 value (0.52917721067) differs by 4.4e-10 relative and
    prints the same digits at any plausible coordinate; that one is held
    by test_coord_to_xyz_reads_the_units_object_at_call_time below.
    """
    from delfin.dashboard.molecule_viewer import coord_to_xyz

    xyz = coord_to_xyz("$coord\n 1000.0 0.0 0.0 h\n$end\n")
    x = xyz.splitlines()[2].split()[1]
    assert x == f"{1000.0 * CODATA_BOHR_ANGSTROM:.6f}" == "529.177211", xyz


def test_coord_to_xyz_still_loads_and_runs_by_path_with_no_package():
    """The routed import must not break the by-path loader invariant
    (tests/test_molecule_viewer_loads_without_a_package.py): the call-time
    import runs in a fresh interpreter with no package registered.
    """
    script = (
        "import importlib.util\n"
        "spec = importlib.util.spec_from_file_location('mv', "
        f"{str(ROOT / 'delfin' / 'dashboard' / 'molecule_viewer.py')!r})\n"
        "module = importlib.util.module_from_spec(spec)\n"
        "spec.loader.exec_module(module)\n"
        "out = module.coord_to_xyz('$coord\\n 1.0 0.0 0.0 H\\n')\n"
        "print(out.splitlines()[2].split()[1])\n"
    )
    result = subprocess.run([sys.executable, "-c", script], cwd=str(ROOT),
                            capture_output=True, text=True, timeout=180)
    assert result.returncode == 0, result.stderr[-2000:]
    assert float(result.stdout) == round(CODATA_BOHR_ANGSTROM, 6), result.stdout


# ---------------------------------------------------------------------------
# the product conversions, driven (the numbers the user sees)
# ---------------------------------------------------------------------------

def test_the_comment_label_kcal_is_the_codata_conversion_of_the_energy():
    """``format_xyz_comment_label`` is the frame label the calculations
    browser renders (tab_calculations_browser.py:7271). Its kcal number must be
    the shared factor's product, to the last printed digit -- a re-introduced
    coarse copy (627.5095) moves the 2-decimal number here.
    """
    from delfin.dashboard import energy_labels

    energy = -76.409101220  # the archived water PBE0 Gibbs energy, below
    rendered = energy_labels.format_xyz_comment_label(
        f"opt {energy} water", frames=[(f"a {energy}", "O 0 0 0", 1)])
    assert f"{energy * units.HARTREE_TO_KCAL_MOL:.2f} kcal/mol" in rendered
    # And the constant is the object: see the identity test; here the name
    # must stay the units object so the line above is not an accident.
    assert energy_labels.HARTREE_TO_KCAL_PER_MOL is units.HARTREE_TO_KCAL_MOL


def test_the_neb_trajectory_table_converts_with_the_units_objects():
    """``parse_neb_final_interp`` (helpers.py) turns a NEB ``*.final.interp``
    into the table the dashboard plots. Both conversions in one row must
    equal the units.py products exactly -- the bohr one is the object this
    package routed; a re-typed literal is a different float object and the
    multiplication would then not be a ``is``-backed product... but ``*``
    loses object identity, so the pin is: the module's constant IS the units
    object, and the row equals that object's product.
    """
    from delfin.dashboard import helpers

    assert helpers._BOHR_TO_ANGSTROM is units.BOHR_TO_ANGSTROM
    text = ("Images:\n"
            "  0.0   1.5000000000D+02   -76.4091012200D+00\n")
    rows = helpers.parse_neb_final_interp(text)["Images"]
    assert len(rows) == 1
    row = rows[0]
    assert row["distance_angstrom"] == 150.0 * units.BOHR_TO_ANGSTROM
    assert row["energy_kcal_mol"] == -76.409101220 * units.HARTREE_TO_KCAL_MOL


# ---------------------------------------------------------------------------
# archived calculation: the migration moved no displayed number
# ---------------------------------------------------------------------------

#: Read from tests/fixtures/method_reviewer/water_pbe0/water.out:
#:   Final Gibbs free energy  ...  -76.409101220 Eh
WATER_PBE0_GIBBS_EH = -76.409101220

#: What the OLD coarse fork printed for it (measured on origin/main's
#: 627.509474: -47947.43491537495 -> "-47947.43").
WATER_PBE0_KCAL_BEFORE = "-47947.43"


def test_the_archived_water_label_did_not_move_display_digits():
    """Workflows must give identical results: on the archived water PBE0 run
    the fork's shift is 4.8e-6 kcal/mol -- about 2,000 times below the last
    displayed digit (0.01 kcal/mol). This test drives the REAL label with the archived energy
    and requires the same printed number the base printed, so a migration
    that silently moved a displayed value cannot pass.
    """
    from delfin.dashboard import energy_labels

    rendered = energy_labels.format_xyz_comment_label(
        f"water {WATER_PBE0_GIBBS_EH}", frames=[("x", "O 0 0 0", 1)])
    assert f"{WATER_PBE0_KCAL_BEFORE} kcal/mol" in rendered, rendered
    raw = WATER_PBE0_GIBBS_EH * units.HARTREE_TO_KCAL_MOL
    assert raw == pytest.approx(WATER_PBE0_GIBBS_EH * 627.509474, abs=1e-4), (
        "the full-precision shift must stay under 1e-4 kcal/mol on this run "
        f"(measured here: {raw - WATER_PBE0_GIBBS_EH * 627.509474:.3e})")


# ---------------------------------------------------------------------------
# the ratchet: no dashboard module re-forks the Bohr radius
# (RED on the base: helpers.py and molecule_viewer.py hold literals there)
# ---------------------------------------------------------------------------

BOHR_TOLERANCE = 1e-12  # a float that IS the factor; coarse copies are the
                        # ratchet test's business, this one catches re-typed
                        # exact values which 'is' pins miss in functions


def _bohr_literals_in(path: Path) -> list[tuple[int, str]]:
    tree = ast.parse(path.read_text(encoding="utf-8-sig"))
    hits = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value) is float:
            if abs(node.value - CODATA_BOHR_ANGSTROM) <= BOHR_TOLERANCE:
                hits.append((node.lineno, repr(node.value)))
    return hits


def test_no_dashboard_module_open_codes_the_bohr_radius():
    """Named input that makes it fail on origin/main: helpers.py:21
    ``_BOHR_TO_ANGSTROM = 0.529177210903`` -- an exact, numerically inert
    copy that no energy-factor ratchet can see, because none of them scans
    the Bohr radius. The scan covers every file under delfin/dashboard/, so
    a fork re-introduced in ANY dashboard module fails here. The one
    allowlisted file is the CLAIMED gfn_optimize.py, whose two exact copies
    the delfin-viewer session's PR removes; that entry dies with its
    handoff, exactly as a ledger line does.

    Coarse Bohr copies (gfn_optimize's 627.5095-derived factor; the third
    value in gxtb_engrad.py, outside this package's named sites) move the
    number and are the energy ratchet's / the integrator's business; this
    scan catches the ones that look identical and therefore migrate silently.
    """
    allowlisted = {"delfin/dashboard/gfn_optimize.py": VIEWER_HANDOFF}
    offenders = []
    for path in sorted((ROOT / "delfin" / "dashboard").rglob("*.py")):
        rel = str(path.relative_to(ROOT))
        if rel in allowlisted:
            continue
        for lineno, literal in _bohr_literals_in(path):
            offenders.append(f"{rel}:{lineno}: {literal} "
                             "is the CODATA Bohr radius written out again -- "
                             "import delfin.common.units.BOHR_TO_ANGSTROM")
    assert not offenders, "\n".join(offenders)


# ---------------------------------------------------------------------------
# the claimed-file forks, listed as known with the handoff named
# (xfail(strict=True): FAIL today -- that IS the state the audit found; the
#  delfin-viewer PR that routes them turns these XPASS, which is the signal
#  to delete the xfail)
# ---------------------------------------------------------------------------

# The viewer PR (#1363) routes this constant. The marker applies only while
# structure_editor.py still writes its own value, so it stays strict on both
# sides of that merge; once the routing is on main the marker can go.
_SE_ROUTED = re.search(
    r"^_HARTREE_TO_KCAL\s*=\s*(?:units\.)?HARTREE_TO_KCAL_MOL\b",
    (ROOT / "delfin" / "dashboard" / "structure_editor.py").read_text(encoding="utf-8"),
    re.MULTILINE) is not None


@pytest.mark.xfail(not _SE_ROUTED, reason=VIEWER_HANDOFF, strict=True)
def test_structure_editor_kcal_constant_is_the_units_object():
    """delfin/dashboard/structure_editor.py:118 (CLAIMED, ops/claims)."""
    se = importlib.import_module("delfin.dashboard.structure_editor")
    assert se._HARTREE_TO_KCAL is units.HARTREE_TO_KCAL_MOL


@pytest.mark.xfail(reason=VIEWER_HANDOFF, strict=True)
def test_gfn_optimize_stiffness_factor_is_derived_from_the_units_objects():
    """delfin/dashboard/gfn_optimize.py:1080 (CLAIMED, ops/claims):
    ``EH_PER_BOHR2_IN_KCAL`` is derived from a coarse 627.5095 literal, not
    from the units objects."""
    go = importlib.import_module("delfin.dashboard.gfn_optimize")
    # Its value must be built from the units.py objects; on the base it is
    # 627.5095 / (0.529177210903 ** 2) -- a fresh float, a copy's product.
    value = go.EH_PER_BOHR2_IN_KCAL
    assert value == units.HARTREE_TO_KCAL_MOL / units.BOHR_TO_ANGSTROM ** 2, (
        f"gfn_optimize.EH_PER_BOHR2_IN_KCAL = {value!r}; the CODATA product "
        f"is {units.HARTREE_TO_KCAL_MOL / units.BOHR_TO_ANGSTROM ** 2!r} -- "
        "the coarse 627.5095 is still in it")


# ---------------------------------------------------------------------------
# the Turbomole builder writes coords with the factor coord_to_xyz reads with
# (RED on the base: _xyz_to_coord multiplied by 1.8897259886, which is
#  1 / 0.529177249 -- once the reader moved to CODATA 2018, a pasted
#  geometry previewed back 1e-6 A off in 24 of 468 coordinates)
# ---------------------------------------------------------------------------

#: A real 70-atom geometry (COD 1501781), as a person pastes it.
BUILDER_FIXTURE = ROOT / "tests" / "fixtures" / "weddell_cod" / "1501781.xyz"


def test_the_turbomole_builder_writes_coords_in_the_codata_bohr():
    """``_xyz_to_coord`` is the Turbomole tab's paste path; every written
    value must be the pasted Angstrom value over the units.py a_0, to the
    8 decimals the coord file carries."""
    from delfin.dashboard.tab_turbomole_builder import _xyz_to_coord

    lines = BUILDER_FIXTURE.read_text(encoding="utf-8").splitlines()
    atoms = [ln.split() for ln in lines[2:2 + int(lines[0])]]
    coord, _note = _xyz_to_coord("\n".join(" ".join(a) for a in atoms), {})
    written = [ln.split()[:3] for ln in coord.splitlines()[1:-1]]
    assert len(written) == len(atoms)
    to_bohr = 1.0 / units.BOHR_TO_ANGSTROM
    wrong = [(a[0], a[1:4], w) for a, w in zip(atoms, written)
             if w != [f"{float(v) * to_bohr:.8f}" for v in a[1:4]]]
    assert not wrong, f"{len(wrong)} atoms written with another factor: {wrong[:2]}"


def test_a_pasted_geometry_previews_back_as_pasted():
    """Write with ``_xyz_to_coord``, read with ``coord_to_xyz``: every
    coordinate returns to the pasted value at the 6 printed decimals (all
    210 here, as on the base, where both ends used 0.529177249)."""
    from delfin.dashboard.molecule_viewer import coord_to_xyz
    from delfin.dashboard.tab_turbomole_builder import _xyz_to_coord

    lines = BUILDER_FIXTURE.read_text(encoding="utf-8").splitlines()
    atoms = [ln.split() for ln in lines[2:2 + int(lines[0])]]
    coord, _note = _xyz_to_coord("\n".join(" ".join(a) for a in atoms), {})
    back = [ln.split()[1:] for ln in coord_to_xyz(coord).splitlines()[2:]]
    moved = [(a[1:4], b) for a, b in zip(atoms, back)
             if b != [f"{float(v):.6f}" for v in a[1:4]]]
    assert not moved, f"{len(moved)} atoms preview elsewhere: {moved[:3]}"


def test_coord_to_xyz_reads_the_units_object_at_call_time(monkeypatch):
    """No printed digit separates CODATA 2014 from 2018, so the pin is on
    the source: with ``units.BOHR_TO_ANGSTROM`` set to 1.0 the converter
    must print the bohr value unchanged. Any literal in coord_to_xyz --
    0.52917721067 included -- ignores the patch and fails here."""
    from delfin.dashboard.molecule_viewer import coord_to_xyz

    monkeypatch.setattr(units, "BOHR_TO_ANGSTROM", 1.0)
    xyz = coord_to_xyz("$coord\n 12.5 -3.25 0.0 c\n$end\n")
    assert xyz.splitlines()[2].split()[1:] == ["12.500000", "-3.250000",
                                              "0.000000"], xyz


# ---------------------------------------------------------------------------
# every DELFIN coord writer uses the one bohr scale
# (RED on the base: ensemble_nmr.xyz_body_to_coord_text and the TURBOMOLE
#  adapter multiplied by 1.8897259886 = 1 / 0.529177249)
# ---------------------------------------------------------------------------

WEDDELL_FIXTURES = [ROOT / "tests" / "fixtures" / "weddell_cod" / name
                    for name in ("1501781.xyz", "4070168.xyz")]


def _atoms(path: Path) -> list[list[str]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    return [ln.split() for ln in lines[2:2 + int(lines[0])]]


def test_the_coord_writers_hold_the_units_object():
    """Identity, as for the dashboard constants: a re-typed literal with
    the same value is the defect."""
    from delfin import ensemble_nmr
    from delfin.dashboard import tab_turbomole_builder
    from delfin.tools.adapters import turbomole

    for module in (ensemble_nmr, tab_turbomole_builder, turbomole):
        assert module.BOHR_TO_ANGSTROM is units.BOHR_TO_ANGSTROM, module


def test_the_nmr_workflow_coord_previews_back_as_written():
    """``xyz_body_to_coord_text`` writes the coord of the dashboard's
    TURBOMOLE/NMR workflows (browser_workflows.py); the calculations
    browser reads it back with ``coord_to_xyz``. Over the two COD
    geometries (381 coordinates) every one must return to the source
    value at 6 decimals, as on the base, where both ends used 0.529177249.
    """
    from delfin.dashboard.molecule_viewer import coord_to_xyz
    from delfin.ensemble_nmr import xyz_body_to_coord_text

    moved, total = [], 0
    for path in WEDDELL_FIXTURES:
        atoms = _atoms(path)
        coord = xyz_body_to_coord_text([" ".join(a) for a in atoms])
        back = [ln.split()[1:] for ln in coord_to_xyz(coord).splitlines()[2:]]
        assert len(back) == len(atoms), path
        for a, b in zip(atoms, back):
            for src, got in zip(a[1:4], b):
                total += 1
                if got != f"{float(src):.6f}":
                    moved.append((path.name, a[0], src, got))
    assert total == 381
    assert not moved, f"{len(moved)}/{total} coordinates moved: {moved[:3]}"


def test_the_adapter_fallback_coord_round_trips(tmp_path, monkeypatch):
    """The TURBOMOLE adapter's own writer (``_setup_coord`` without x2t)
    and reader (``_coord_to_xyz``) use the one factor: every coordinate of
    a COD geometry comes back to the source value at 8 decimals, and the
    written values are the Angstrom values over the units.py a_0."""
    from delfin.tools.adapters import turbomole

    monkeypatch.setattr(turbomole.shutil, "which", lambda _name: None)
    src = WEDDELL_FIXTURES[0]
    atoms = _atoms(src)
    work = tmp_path / "tm"
    work.mkdir()
    coord = turbomole._setup_coord(src, work).read_text().splitlines()[1:-1]
    to_bohr = 1.0 / units.BOHR_TO_ANGSTROM
    assert [ln.split()[:3] for ln in coord] == [
        [f"{float(v) * to_bohr:.14f}" for v in a[1:4]] for a in atoms]
    out = turbomole._coord_to_xyz(work).read_text().splitlines()[2:]
    assert [ln.split()[1:] for ln in out] == [
        [f"{float(v):.8f}" for v in a[1:4]] for a in atoms]
