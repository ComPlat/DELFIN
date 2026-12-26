"""The OPI names that moved between orca-pi 2.x and 3.x (delfin.opi_compat).

Keyword groups in OPI 3 inherit their keywords from subgroups, so a lookup
that reads only the group's own ``vars()`` misses ``TIGHTSCF``; OPI 3
refuses every ORCA 6.1.1 output unless its check is off, and DELFIN keeps
OPI 2's 6.1.1 floor itself; OPI 3 getters fall back to the ``.out`` text,
which DELFIN's readers must not use.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from delfin import opi_compat
from delfin.orca_read import _opi_s2_deviation

SYN = Path(__file__).parent / "fixtures" / "orca611" / "synth_h2o"


def test_a_keyword_a_subgroup_holds_is_found():
    pytest.importorskip("opi")
    from opi.input.simple_keywords.opt import Opt
    from opi.input.simple_keywords.scf import Scf

    scf = {str(k) for k in opi_compat.keyword_members(Scf)}
    opt = {str(k) for k in opi_compat.keyword_members(Opt)}
    assert "tightscf" in scf and "tightopt" in opt
    assert all(opi_compat.is_keyword(k) for k in opi_compat.keyword_members(Scf))


def test_a_raw_keyword_renders_as_orca_reads_it():
    pytest.importorskip("opi")
    assert str(opi_compat.make_keyword("TightSCF")) == "tightscf"


def test_the_neb_group_and_the_block_base_are_found():
    pytest.importorskip("opi")
    from opi.input.blocks.block_scf import BlockScf

    assert "neb" in {str(k) for k in opi_compat.keyword_members(opi_compat.neb_keywords())}
    assert issubclass(BlockScf, opi_compat.block_base())


def test_an_orca_611_output_is_read_and_an_older_one_refused(tmp_path):
    pytest.importorskip("opi")
    work = tmp_path / "synth_h2o"
    shutil.copytree(SYN, work)
    out = opi_compat.output_reader("synth_h2o", work)
    out.parse(read_gbw_json=False, do_create_property_json=False)
    assert out.get_final_energy() is not None

    old = work / "synth_h2o.out"
    old.write_text(old.read_text().replace("Program Version 6.1.1", "Program Version 6.1.0"))
    with pytest.raises(RuntimeError, match="6.1.0"):
        opi_compat.output_reader("synth_h2o", work)


def test_the_reader_never_takes_a_value_from_the_out_text(tmp_path):
    """Without the property JSON, OPI 3's own getter would read the final
    energy from the .out; DELFIN's reader answers None, as OPI 2 did."""
    pytest.importorskip("opi")
    from opi.output.core import Output

    work = tmp_path / "synth_h2o"
    shutil.copytree(SYN, work)
    (work / "synth_h2o.property.json").unlink()
    if not opi_compat._fallback_getters(Output):
        pytest.skip("this OPI has no .out fallback")
    loose = Output(basename="synth_h2o", working_dir=work, version_check=False)
    loose.parse(read_prop_json=False, read_gbw_json=False)
    assert loose.get_final_energy() is not None  # OPI 3's text fallback
    strict = opi_compat.output_reader("synth_h2o", work)
    strict.parse(read_prop_json=False, read_gbw_json=False)
    for getter in ("get_final_energy", "get_free_energy", "get_structure", "get_charge"):
        assert getter in opi_compat._fallback_getters(Output)
        try:
            value = getattr(strict, getter)()
        except Exception:  # OPI 3: nothing parsed and no fallback allowed
            value = None
        assert value is None, getter


def test_no_s2_reads_as_no_deviation_in_both_shapes():
    assert _opi_s2_deviation(None) is None
    assert _opi_s2_deviation((None, None)) is None
    assert _opi_s2_deviation((2.007206, 2.0)) == pytest.approx(0.007206)


def test_two_per_element_basis_blocks_are_both_written(tmp_path):
    """OPI 2 dropped the second %basis block, OPI 3 merges it into the first
    (the last NewGTO wins); both elements' NewGTO must reach the input."""
    pytest.importorskip("opi")
    from opi.core import Calculator
    from opi.input.structures import Atom, Structure

    from delfin.tools.orca_basis_solv_opi import assemble_opi_input, build_basis_blocks

    blocks, errors, _, _ = build_basis_blocks(
        elements=["Sm", "H"], coordinates=[(0, 0, 0), (0, 0, 1.9)],
        basis="ZORA-def2-TZVP", rel_hamiltonian="ZORA",
        per_element={"Sm": "SARC2-ZORA-QZVP", "H": "ZORA-def2-TZVP"})
    assert errors == []
    inp = assemble_opi_input(tmp_path, elements=["Sm", "H"],
                             coordinates=[[0, 0, 0], [0, 0, 1.9]], charge=0, mult=2,
                             functional="PBE0", basis="ZORA-def2-TZVP",
                             basis_blocks=blocks)
    calc = Calculator("x", working_dir=tmp_path, version_check=False)
    calc.input = inp
    calc.structure = Structure([Atom("Sm", coordinates=(0, 0, 0)),
                                Atom("H", coordinates=(0, 0, 1.9))], multiplicity=2)
    calc.write_input()
    newgto = [line.split()[1] for line in (tmp_path / "x.inp").read_text().splitlines()
              if line.strip().lower().startswith("newgto")]
    assert sorted(newgto) == ["H", "Sm"]


class _FakeOutput:
    def __init__(self, s2, hftype=None, raises=False):
        self._s2, self._hftype, self._raises = s2, hftype, raises
        if hftype is not None:
            self.get_hftype = lambda: self._hftype

    def get_s2(self):
        if self._raises:
            raise RuntimeError("not parsed")
        return self._s2


class _Hftyp:
    def __init__(self, name):
        self.name = name


@pytest.mark.parametrize("out, expected", [
    (_FakeOutput(None), None),                                  # OPI 2, closed shell
    (_FakeOutput((0.752415, 0.75)), (0.752415, 0.75)),          # OPI 2, UHF
    (_FakeOutput((None, None), _Hftyp("UHF")), None),           # OPI 3, unknown
    (_FakeOutput((0.0, 0.0), _Hftyp("RHF")), None),             # OPI 3, RHF ideal
    (_FakeOutput((2.0, 2.0), _Hftyp("ROHF")), None),            # OPI 3, ROHF ideal
    (_FakeOutput((0.752415, 0.75), _Hftyp("UHF")), (0.752415, 0.75)),
    (_FakeOutput(None, raises=True), None),
])
def test_s2_reads_as_opi_2_did(out, expected):
    from delfin.opi_compat import s2

    assert s2(out) == expected
