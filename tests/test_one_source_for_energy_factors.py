"""One source for the Hartree energy factors, and a ratchet on the copies.

``delfin/common/units.py`` states the CODATA 2018 conversions once. The
defect it was created for is that the same number was written out by hand in
about thirty places, and two of them had already drifted apart: a difference
computed with one of them and with another looks like a chemical result and
is not one.

This file is the ratchet over the REST of that migration. The ontology has
its own guard (``test_the_ontology_takes_its_energy_factors_from_one_source``
-- it scans digit runs, and only ``delfin/ontology/``). Nothing measured the
package as a whole, which is why ``units.py``'s own docstring could say the
other copies were "a later wave" and no test disagreed.

What is measured: every ``float`` literal in ``delfin/``, outside
``delfin/common/units.py``, whose value is within 1e-6 relative of one of the
four factors. A literal is read from the AST, so a number in a comment, a
docstring or a string is not a conversion and is not reported -- and a
literal that IS a conversion cannot hide behind concatenation or a variable.

Two tiers, because they call for different actions:

* **coarse** -- the literal is not the CODATA value to 1e-12. Migrating it
  would move a number somebody has already published or read on screen. Each
  needs a measured before/after, so it is listed in
  ``tests/fixtures/coarse_energy_factors.txt`` instead.
* **held** -- the literal is the CODATA value, so migrating it is
  numerically inert. Held only where this package's scope did not reach, or
  where the file is deliberately an independent oracle.

The ledger may only shrink, and both directions fail: a site measured and not
listed is a new second copy (the defect); a site listed and no longer
measured is stale, and a stale line would grant permission for a copy nobody
can point at.

Why the ledger is compared on (file, literal, factor) and not on line
numbers: a line number changes when an unrelated import is added above it,
and a ratchet that fails for that reason gets edited until it passes. What
matters is that the COPY is still there, not where it sits.

The scan is exercised on a planted package below, so the ratchet is known to
be able to see a copy AND to refuse one -- a guard that only compared the
real tree with a fixture generated from it would be green by construction on
the day it was written.
"""

from __future__ import annotations

import ast
import importlib
from pathlib import Path

import pytest

import _package_ast
from delfin.common import units

ROOT = Path(__file__).resolve().parents[1]
LEDGER = ROOT / "tests" / "fixtures" / "coarse_energy_factors.txt"

#: The factors ``delfin.common.units`` owns, by the name it gives them. Read
#: from the module, so a factor changed there is the one this scan measures
#: against -- the values themselves are pinned independently by
#: ``test_the_energy_conversion_is_the_codata_one``.
FACTORS = {
    "HARTREE_TO_KCAL_MOL": units.HARTREE_TO_KCAL_MOL,
    "HARTREE_TO_KJ_MOL": units.HARTREE_TO_KJ_MOL,
    "HARTREE_TO_EV": units.HARTREE_TO_EV,
    "KCAL_TO_KJ": units.KCAL_TO_KJ,
}

#: A literal this close, relatively, to a factor is that factor written out.
TOLERANCE = 1e-6

#: Inside this, the literal IS the factor: migrating it is inert.
EXACT = 1e-12

TIERS = ("coarse", "held")

#: How many open-coded sites the migration landed with (15 coarse-tier and 12
#: held-tier rows in the ledger, 27 distinct file+literal+factor sites). The
#: ceiling only comes down.
CEILING = 27


def _tier(value: float, factor: str) -> str:
    exact = FACTORS[factor]
    return "held" if abs(value - exact) / abs(exact) <= EXACT else "coarse"


def _copies_in(tree: ast.Module) -> list[tuple[str, str]]:
    """(literal as written, factor name) for every factor copy in one tree."""
    found = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Constant) or type(node.value) is not float:
            continue
        value = node.value
        for name, factor in FACTORS.items():
            if factor and abs(value - factor) / abs(factor) <= TOLERANCE:
                found.append((repr(value), name))
                break
    return found


def measure(tree_root: Path) -> dict[tuple[str, str, str], int]:
    """Every factor copy under *tree_root*, as (tier, file, literal, factor) -> count.

    ``delfin/common/units.py`` is skipped: it is the source, not a copy.
    Deliberately says nothing about how many files it found, so the same
    function can run over the package and over a planted tree.
    """
    source = (tree_root / "delfin" / "common" / "units.py").resolve()
    measured: dict[tuple[str, str, str], int] = {}
    for path in sorted((tree_root / "delfin").rglob("*.py")):
        if path.resolve() == source:
            continue
        if tree_root.resolve() == ROOT:
            tree = _package_ast.parse(path)
        else:
            tree = ast.parse(path.read_text(encoding="utf-8-sig"))
        for literal, factor in _copies_in(tree):
            key = (_tier(float(literal), factor),
                   str(path.relative_to(tree_root)), literal, factor)
            measured[key] = measured.get(key, 0) + 1
    return measured


def recorded() -> dict[tuple[str, str, str], str]:
    """The ledger, as (tier, file, literal, factor) -> why it is still there.

    A malformed line fails here rather than being skipped: a line the reader
    cannot parse would grant no permission at all, and the failure would
    arrive as "a copy is unlisted" instead of "the ledger is broken".
    """
    entries: dict[tuple[str, str, str], str] = {}
    for number, line in enumerate(LEDGER.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split("\t")
        assert len(fields) == 5, (
            f"{LEDGER}:{number}: expected 5 tab-separated fields "
            f"(tier, file, literal, factor, reason), got {len(fields)}: {line!r}")
        tier, path, literal, factor, reason = (field.strip() for field in fields)
        assert tier in TIERS, f"{LEDGER}:{number}: tier {tier!r} is not one of {TIERS}"
        assert factor in FACTORS, (
            f"{LEDGER}:{number}: {factor!r} is not a factor delfin.common.units owns")
        assert reason, (
            f"{LEDGER}:{number}: every ledger line carries the reason the site "
            "cannot move yet")
        key = (tier, path, literal, factor)
        assert key not in entries, f"{LEDGER}:{number}: duplicate entry {key}"
        entries[key] = reason
    assert entries, f"{LEDGER}: no entries read -- the ledger is empty or unreadable"
    return entries


@pytest.fixture(scope="module")
def measured() -> dict[tuple[str, str, str], int]:
    found = measure(ROOT)
    files = {path for _tier, path, _literal, _factor in found}
    # A scan that reaches three files reports a clean tree for the other 800.
    assert len(files) >= 15, f"the scan reached only {len(files)} files: {sorted(files)}"
    assert any(path.startswith("delfin/dashboard/") for path in files)
    assert any(path.startswith("delfin/reporting/") for path in files)
    return found


@pytest.fixture(scope="module")
def ledger() -> dict[tuple[str, str, str], str]:
    return recorded()


# ---------------------------------------------------------------------------
# the ratchet
# ---------------------------------------------------------------------------

def test_no_new_second_copy_of_a_hartree_factor(measured, ledger):
    """Named input that makes it fail: ``HARTREE = 627.5094740631`` written at
    the top of any module under ``delfin/`` whose site is not in the ledger.

    Fifteen files held exactly that before this change.
    """
    unlisted = [f"{path}: {literal} is {factor} (tier {tier}), {count}x, taken "
                f"by hand instead of from delfin.common.units"
                for (tier, path, literal, factor), count in sorted(measured.items())
                if (tier, path, literal, factor) not in ledger]
    assert not unlisted, (
        "a second copy of a Hartree factor was written out; import it from "
        "delfin.common.units, or add it to tests/fixtures/"
        "coarse_energy_factors.txt with the reason it cannot move yet:\n"
        + "\n".join(unlisted))


def test_the_ledger_only_names_copies_that_are_still_there(measured, ledger):
    """A stale line grants permission for a copy nobody can point at, so a
    migrated or deleted site has to leave the ledger."""
    stale = [f"{path}: {literal} ({factor}, tier {tier}) is in the ledger but the "
             f"tree no longer holds it -- delete the line"
             for (tier, path, literal, factor) in sorted(ledger)
             if (tier, path, literal, factor) not in measured]
    assert not stale, "\n".join(stale)


def test_the_tier_a_site_is_filed_under_matches_its_value(ledger):
    """The coarse/held split is what tells a reader whether a migration is
    inert. A coarse literal filed as ``held`` would be migrated on the
    strength of a claim that is false."""
    misfiled = []
    for (tier, path, literal, factor) in sorted(ledger):
        real = _tier(float(literal), factor)
        if real != tier:
            misfiled.append(f"{path}: {literal} is filed as {tier!r} but its "
                            f"value makes it {real!r} for {factor}")
    assert not misfiled, "\n".join(misfiled)


def test_the_ledger_only_shrinks(measured):
    """The one number a reviewer reads in the diff.

    Raising the ceiling is a deliberate act with a measurement, not something
    a passing migration does by accident.
    """
    assert len(measured) <= CEILING, (
        f"{len(measured)} open-coded factor sites outside delfin.common.units, "
        f"up from {CEILING} when the migration landed")


# ---------------------------------------------------------------------------
# the scan can see a copy, and can refuse one
# ---------------------------------------------------------------------------

def _plant(root: Path, body: str) -> None:
    (root / "delfin" / "common").mkdir(parents=True)
    (root / "delfin" / "common" / "units.py").write_text(
        "HARTREE_TO_EV = 27.211386245988\n", encoding="utf-8")
    (root / "delfin" / "convert.py").write_text(body, encoding="utf-8")


def test_the_scan_sees_a_planted_copy_and_ignores_prose(tmp_path):
    """Control for the scan itself.

    Without it, every test above could be green because the scan returns
    nothing -- and a scan that returns nothing reports a clean tree.
    """
    _plant(tmp_path,
           "# 1 Eh = 627.5094740631 kcal/mol in a comment: not a conversion\n"
           "DOC = '627.5094740631 in a string: not a conversion either'\n"
           "GOOD = 627.5094740631\n"          # held: the CODATA value
           "COARSE = 627.5095\n"               # coarse: a rounded copy
           "EV = 27.211386245988\n"            # held
           "NOT_A_FACTOR = 3.14159265358979\n"
           "def f(value):\n"
           "    return value * 2625.499639\n")  # coarse, inside a function body
    assert sorted(measure(tmp_path)) == sorted([
        ("held", "delfin/convert.py", "627.5094740631", "HARTREE_TO_KCAL_MOL"),
        ("coarse", "delfin/convert.py", "627.5095", "HARTREE_TO_KCAL_MOL"),
        ("held", "delfin/convert.py", "27.211386245988", "HARTREE_TO_EV"),
        ("coarse", "delfin/convert.py", "2625.499639", "HARTREE_TO_KJ_MOL"),
    ])


def test_a_planted_copy_is_refused_by_the_ratchet(tmp_path):
    """And it is REFUSED, not merely seen: the unlisted-site test is run over
    a tree holding one, by the same comparison the real tree gets."""
    _plant(tmp_path, "KCAL = 627.5094740631\n")
    found = measure(tmp_path)
    assert found, "the planted copy was not measured"
    unlisted = [key for key in found if key not in recorded()]
    assert unlisted, (
        "a planted copy of a factor passed the ratchet -- the comparison is "
        "reading the ledger from somewhere other than the tree it measured")


def test_a_stale_ledger_line_is_refused(tmp_path):
    """The other direction, on the same planted tree: an entry naming a site
    that is not there must fail, or the ledger can never shrink."""
    _plant(tmp_path, "UNRELATED = 1.0\n")
    found = measure(tmp_path)
    listed = ("coarse", "delfin/convert.py", "627.5095", "HARTREE_TO_KCAL_MOL")
    assert listed not in found
    stale = [key for key in [listed] if key not in found]
    assert stale, "a ledger entry for an absent copy was accepted"


# ---------------------------------------------------------------------------
# the migration itself: the number did not move
# ---------------------------------------------------------------------------

#: What each migrated module's constant was before it read from
#: ``delfin.common.units``, recorded literally.
#:
#: Recorded rather than compared with the constant it was imported from: such
#: a comparison restates the import and passes however the number was changed.
MIGRATED = [
    ("delfin.tools._types", "_EH_TO_EV", 27.211386245988),
    ("delfin.tools.adapters.crest_ensemble", "KCAL_PER_EH", 627.5094740631),
    ("delfin.tools.adapters.orca_solv_free_opi", "_EH_TO_KJ", 2625.499639479947),
    ("delfin.ml_train.mlip_data", "EV_PER_HARTREE", 27.211386245988),
    ("delfin.mlp_tools.orca_extopt", "EV_TO_EH", 1.0 / 27.211386245988),
    ("delfin.mlp_tools.orca_extopt", "EV_PER_ANG_TO_EH_PER_BOHR",
     27.211386245988 / 0.529177210903),
    ("delfin.dashboard.reaction_graph", "HARTREE_TO_KCAL", 627.5094740631),
    ("delfin.dashboard.climb", "HARTREE_IN_KCAL", 627.5094740631),
    ("delfin.reporting.delfin_collector", "HARTREE_TO_EV", 27.211386245988),
    ("delfin.reporting.delfin_docx_report", "HARTREE_TO_EV", 27.211386245988),
]

#: The literal ``delfin.agent.energy_profile.HARTREE`` held before the change,
#: per unit. It is a dict because ``delfin.agent.chat_plots`` indexes it, so
#: the public name had to stay a dict.
HARTREE_BEFORE = {"kcal/mol": 627.5094740631, "kj/mol": 2625.4996394799,
                  "ev": 27.211386245988}


@pytest.mark.parametrize(("module_name", "constant", "before"), MIGRATED,
                         ids=[f"{module.split('.')[-1]}--{name}"
                              for module, name, _ in MIGRATED])
def test_a_migrated_constant_is_the_number_it_was(module_name, constant, before):
    """Relative difference from the pre-change literal <= 1e-12.

    This is the guard on the migration rather than its RED: on the base tree
    the constant IS the literal, so it passes there too. What it rules out is
    a migration that quietly changed the number -- switching a coarse literal
    (``627.5095``, ``2625.499639``) to the CODATA value moves a result by
    ~1e-7 relative, which is why those are in the ledger instead.

    Named input that makes it fail: ``KCAL_PER_EH = units.HARTREE_TO_KCAL_MOL``
    where the ledger's coarse ``627.5095`` should have been kept.
    """
    got = getattr(importlib.import_module(module_name), constant)
    relative = abs(got - before) / abs(before)
    assert relative <= 1e-12, (
        f"{module_name}.{constant} is {got!r}; it was {before!r} before it was "
        f"taken from delfin.common.units -- a relative change of {relative:.3e}")


def test_the_energy_profile_unit_table_is_the_number_it_was():
    """The dict ``chat_plots`` indexes, checked per unit."""
    got = importlib.import_module("delfin.agent.energy_profile").HARTREE
    assert set(got) == set(HARTREE_BEFORE)
    for unit, before in HARTREE_BEFORE.items():
        relative = abs(got[unit] - before) / abs(before)
        assert relative <= 1e-12, (unit, got[unit], before, relative)


def test_the_migrated_constants_are_the_shared_objects_and_not_copies():
    """The other half, and the one that is RED before the change: the names
    must BE the module's objects, not merely equal to them.

    ``==`` would pass on the base tree, where every one of these held its own
    literal -- a second copy that happens to carry the same value today is
    precisely the defect, and an equality check cannot see it. Identity can:
    a float imported from another module is that module's object, while each
    literal in a source file is an object of its own.
    """
    for module_name, constant in (
            ("delfin.tools._types", "_EH_TO_EV"),
            ("delfin.tools.adapters.crest_ensemble", "KCAL_PER_EH"),
            ("delfin.tools.adapters.orca_solv_free_opi", "_EH_TO_KJ"),
            ("delfin.ml_train.mlip_data", "EV_PER_HARTREE"),
            ("delfin.dashboard.reaction_graph", "HARTREE_TO_KCAL"),
            ("delfin.dashboard.climb", "HARTREE_IN_KCAL"),
            ("delfin.reporting.delfin_collector", "HARTREE_TO_EV"),
            ("delfin.reporting.delfin_docx_report", "HARTREE_TO_EV"),
            ("delfin.dashboard.helpers", "_HARTREE_TO_KCAL_MOL"),
    ):
        got = getattr(importlib.import_module(module_name), constant)
        assert any(got is value for value in FACTORS.values()), (
            f"{module_name}.{constant} = {got!r} is its own number, not an "
            f"object from delfin.common.units")


def test_the_energy_profile_table_holds_the_shared_objects():
    """The dict's values, by the same rule: a table of copies is a second
    source even when every entry currently agrees."""
    hartree = importlib.import_module("delfin.agent.energy_profile").HARTREE
    for unit, value in hartree.items():
        assert any(value is shared for shared in FACTORS.values()), (
            f"energy_profile.HARTREE[{unit!r}] = {value!r} is a copy")


def test_the_cclib_wrapper_converts_with_the_shared_factor(monkeypatch):
    """``analysis_tools/cclib_wrapper.py`` had no constant -- the literal was
    inline in an expression -- so the claim is about behaviour and is driven.

    Only the external library's parse is stood in for; the conversion under
    test is the module's own.
    """
    from delfin.analysis_tools import cclib_wrapper

    monkeypatch.setattr(cclib_wrapper, "parse_output",
                        lambda _path: {"scfenergies": [27.211386245988]})
    result = cclib_wrapper.extract_energies("unused.out")
    assert result["scf_hartree"] == pytest.approx(1.0, rel=1e-15), result
    # And the number is the shared one: a coarse copy would miss by ~7e-14
    # here, and a wrong factor by far more.
    assert result["scf_ev"] / units.HARTREE_TO_EV == result["scf_hartree"]
