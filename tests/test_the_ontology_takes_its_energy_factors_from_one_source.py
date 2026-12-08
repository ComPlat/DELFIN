"""The ontology states no Hartree factor of its own: it reads delfin.common.units.

``delfin/common/units.py`` is the one place the Hartree conversions are
written (CODATA 2018). The ontology's unit table is the MECHANISM on top of
them -- codes, dimensions, the refusal of a cross-dimension conversion -- and
takes its numbers from that module, so a conversion through the ontology and
the same conversion through ``delfin.common.units`` are one number and
cannot drift apart.

RED before this change: the chemistry pack wrote the Hartree energy as its
own literal (``HARTREE_J = 4.3597447222071e-18``) and the core held the
thermochemical calorie (``CALORIE_J = 4.184``) and the Bohr radius -- a
second and third copy of numbers ``delfin.common.units`` already states.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
ONTOLOGY = ROOT / "delfin" / "ontology"

#: Digit runs of the conversions ``delfin.common.units`` owns. A source that
#: spells one of them is a second copy of that number.
_OWNED_DIGITS = {
    "the Hartree energy in J": "43597447222",
    "Hartree -> kJ/mol": "2625499639",
    "Hartree -> kcal/mol": "627509474",
    "Hartree -> eV": "2721138624",
    "the thermochemical calorie": "4184",
    "the Bohr radius": "529177210",
}


def _ontology_sources() -> list[Path]:
    files = sorted(ONTOLOGY.rglob("*.py"))
    assert len(files) >= 10, files          # the scan reaches the package
    return files


def test_no_ontology_source_spells_a_factor_common_units_owns():
    """Named input that makes it fail: ``HARTREE_J = 4.3597447222071e-18`` in
    ``domains/chemistry/units.py`` -- the literal this change removed."""
    found = []
    for path in _ontology_sources():
        code = "\n".join(line for line in path.read_text(encoding="utf-8")
                         .splitlines()
                         if not line.lstrip().startswith(("#", '"', "'"))
                         and "=" in line)
        digits = re.sub(r"[_ .]", "", code)
        for what, run in _OWNED_DIGITS.items():
            if run in digits:
                found.append(f"{path.relative_to(ROOT)}: {what}")
    assert not found, found


def test_the_scan_sees_a_planted_copy():
    """Control: the same scan, over a planted assignment, finds it."""
    planted = "HARTREE_J = 4.3597447222071e-18\n"
    digits = re.sub(r"[_ .]", "", planted)
    assert _OWNED_DIGITS["the Hartree energy in J"] in digits


@pytest.mark.parametrize(
    ("code", "name"),
    [("kJ/mol", "HARTREE_TO_KJ_MOL"),
     ("kcal/mol", "HARTREE_TO_KCAL_MOL"),
     ("eV", "HARTREE_TO_EV")],
    ids=["kJ-mol", "kcal-mol", "eV"],
)
def test_an_ontology_conversion_is_the_common_units_number(code, name):
    """1 Eh through the ontology equals the ``delfin.common.units`` constant
    to the last bits a product of two floats can keep."""
    from delfin.common import units as common_units
    from delfin.ontology.core import units

    import delfin.ontology.domains.chemistry  # noqa: F401  (registers the codes)

    expected = getattr(common_units, name)
    got = units.convert(1.0, "[Eh]", code)
    assert got == pytest.approx(expected, rel=1e-15, abs=0.0), (got, expected)


def test_the_chemistry_pack_imports_the_numbers_from_common_units():
    """The pack names its source in code, not only in prose."""
    text = (ONTOLOGY / "domains" / "chemistry" / "units.py").read_text(
        encoding="utf-8")
    assert re.search(r"^from delfin\.common\.units import", text, re.M), (
        "domains/chemistry/units.py must take its Hartree factors from "
        "delfin.common.units")
