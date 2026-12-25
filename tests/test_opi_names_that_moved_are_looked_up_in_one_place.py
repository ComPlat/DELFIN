"""The OPI names that moved between orca-pi 2.x and 3.x (delfin.opi_compat).

Keyword groups in OPI 3 inherit their keywords from subgroups, so a lookup
that reads only the group's own ``vars()`` misses ``TIGHTSCF``; OPI 3
refuses every ORCA 6.1.1 output unless its check is off, and DELFIN keeps
OPI 2's 6.1.1 floor itself; OPI 3 getters fall back to the ``.out`` text,
which DELFIN's second witness must not use.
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


def test_json_only_switches_the_text_fallback_off():
    seen = {}

    def opi3_getter(*, index=-1, fallback=True):
        seen["fallback"] = fallback
        return 1.0

    def opi2_getter():
        return 2.0

    assert opi_compat.json_only(opi3_getter) == 1.0 and seen["fallback"] is False
    assert opi_compat.json_only(opi2_getter) == 2.0


def test_no_s2_reads_as_no_deviation_in_both_shapes():
    assert _opi_s2_deviation(None) is None
    assert _opi_s2_deviation((None, None)) is None
    assert _opi_s2_deviation((2.007206, 2.0)) == pytest.approx(0.007206)
