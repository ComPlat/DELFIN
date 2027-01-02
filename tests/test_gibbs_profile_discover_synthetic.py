"""Discover reads finished outputs into SpeciesRecords.

Synthetic CI fixtures carry the marker the licence guard requires (first
line exactly ``# SYNTHETIC test fixture written for DELFIN`` -- no real
ORCA output is committed, LICENSE_GUARD.md rule family 2). They are written
by :func:`delfin.gibbs_profile.orca_text.orca_output`, which lays the
sections out in ORCA 6's own form (``|  1> ! ...`` echo, ``Total Charge ....
0``, ``THE OPTIMIZATION HAS CONVERGED``, thermochemistry blocks, NORMAL
MODES columns) -- the layouts the readers are for. Nothing here skips: every
fixture is in the repository or built in ``tmp_path``.

The real xtb fixtures ``tests/fixtures/energy_profile/*.out.gz`` are LGPL
output and live in the tree.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path
from typing import Optional

import pytest

from delfin.gibbs_profile.discover import (
    DEFAULT_EXCLUDE,
    discover,
    discover_with_report,
    classify,
    imaginary_frequencies,
    read_record,
)
from delfin.gibbs_profile.orca_text import orca_output as _orca6
from delfin.gibbs_profile.types import Kind, SMALL_IMAG_CM

#: First line of every synthetic ORCA-format fixture (licence guard).
SYNTHETIC = ("# SYNTHETIC test fixture written for DELFIN "
             "-- not ORCA output")

#: The real xtb fixtures, committed (LGPL output).
XTB_FIXTURES = Path(__file__).parent / "fixtures" / "energy_profile"


def _block(gibbs: float, *, temperature_k: float = 298.15,
           e_el: Optional[float] = None) -> dict:
    """One thermochemistry block, as the shared writer takes it.

    The enthalpy/entropy pair is invented to be consistent with G
    (H = G + T*S); nothing here is a measured value.
    """
    entropy_term = 0.0030
    return dict(temperature_k=temperature_k,
                e_el=gibbs if e_el is None else e_el,
                zpe=0.0047,
                enthalpy=gibbs + entropy_term,
                entropy_term=entropy_term,
                gibbs=gibbs,
                entropy_line=(
                    "Vibrational entropy computed according to the QRRHO of "
                    "S. Grimme (The Journal of Chemical Physics, 2012, 136, "
                    "9955)"))


def orca_output(*, input_line="! wB97X-D4 def2-TZVP CPCM(dichloromethane) "
                              "Opt Freq",
                charge=0,
                multiplicity=1,
                coords=(("N", 0.0, 0.0, 0.0),
                        ("H", 0.9, 0.0, 0.0),
                        ("H", -0.5, 0.8, 0.0),
                        ("H", -0.5, -0.8, 0.0)),
                freqs=(1651.43, 897.90, 512.19),
                modes_block=None,
                imag_mode=None,
                gibbs="-155.961890",
                spe="-155.961890",
                blocks=None,
                converged="THE OPTIMIZATION HAS CONVERGED",
                terminated=True,
                no_freq_table=False) -> str:
    """A minimal ORCA 6 output, hand-written, synthetic.

    ``freqs`` is the last VIBRATIONAL FREQUENCIES table: a negative entry is
    an imaginary mode and gets its NORMAL MODES column when ``imag_mode`` is
    given. ``gibbs``/``spe`` are the one thermochemistry block's Gibbs and
    electronic energies unless ``blocks`` replaces that block with its own
    list. ``converged`` is the optimiser's banner (``False`` writes ORCA's
    gave-up line, ``None`` writes no banner at all); ``terminated=False``
    writes an output that stopped mid-run.
    """
    if blocks is None and gibbs is not None:
        blocks = [_block(float(gibbs), e_el=float(spe) if spe else None)]
    imaginary_index = next((i for i, nu in enumerate(freqs) if nu < 0), None)
    return _orca6(
        name="job.inp", command=input_line,
        charge=charge, multiplicity=multiplicity,
        atoms=tuple(coords),
        frequencies=() if no_freq_table else tuple(freqs),
        imaginary_index=imaginary_index,
        imag_mode=imag_mode or (),
        thermochemistry=tuple(blocks or ()),
        spe=None if spe is None else float(spe),
        no_freq_table=no_freq_table,
        converged=(None if converged is None else bool(converged)),
        terminated=terminated)


# ---------------------------------------------------------------- classify


def test_classify_zero_modes_is_minimum():
    # a frequency table of only positive modes reads as a minimum
    assert classify((1651.43, 897.90)) == (Kind.MINIMUM, ())
    # no frequency block at all is None: unknown, warned
    kind, warnings = classify(None)
    assert kind == Kind.UNKNOWN
    assert "no frequency block" in warnings[0]


def test_classify_one_significant_mode_is_ts():
    kind, warnings = classify((-320.5,))
    assert kind == Kind.TS
    assert warnings == ()


def test_classify_two_significant_modes_is_unknown():
    kind, warnings = classify((-320.5, -180.2))
    assert kind == Kind.UNKNOWN
    assert len(warnings) == 1
    assert "2" in warnings[0]


def test_classify_small_mode_on_a_minimum_warns_not_saddles():
    # the measured Rh2 carbene case: one mode at -22 cm^-1
    kind, warnings = classify((-22.0,))
    assert kind == Kind.MINIMUM
    assert len(warnings) == 1
    assert "-22" in warnings[0]


def test_classify_no_frequency_block_is_unknown():
    kind, warnings = classify(None)
    assert kind == Kind.UNKNOWN
    assert "no frequency block" in warnings[0]


def test_classify_small_below_threshold_only_warns():
    kind, warnings = classify((-49.9, -22.0))
    assert kind == Kind.MINIMUM
    assert len(warnings) == 1


# ---------------------------------------------- imaginary_frequencies


def test_imaginary_frequencies_reads_last_block_only():
    # two frequency tables (a restart appended); the LAST one counts.
    text = orca_output(freqs=(1651.43, 897.90, 512.19))
    assert imaginary_frequencies(text) == ()
    ts_text = orca_output(freqs=(320.5,)) + (
        "VIBRATIONAL FREQUENCIES\n  1:  -320.50 cm**-1\n\n")
    assert imaginary_frequencies(ts_text) == (-320.5,)


def test_imaginary_frequencies_empty_without_block():
    assert imaginary_frequencies("nothing here") == ()
    assert imaginary_frequencies("") == ()

# ------------------------------------------------ discover on a folder

# zero IMAGINARY modes: a real table of positive modes only (a table with
# no mode line at all is not a closed frequency list, and reads unknown)
TS_ZERO_MODES = orca_output(
    input_line="! wB97X-D4 def2-TZVP Opt",
    freqs=(512.19,), gibbs="-155.961890")

MIN_TWO_SIGNIFICANT = orca_output(
    input_line="! wB97X-D4 def2-TZVP Opt Freq",
    freqs=(-320.5, -180.2, 512.19),
    gibbs="-155.961890")

UNCONVERGED = orca_output(converged=False)

NO_FREQ_BLOCK = orca_output(
    input_line="! wB97X-D4 def2-TZVP Opt",
    freqs=(), gibbs="-155.961890", no_freq_table=True)

SP_ONLY = orca_output(
    input_line="! wB97X-D4 def2-TZVP SP",
    freqs=(), gibbs=None, blocks=[], converged=None)


def test_discover_missing_root_refused(tmp_path):
    with pytest.raises(Exception, match="discovery root"):
        discover(tmp_path / "absent")


def test_discover_ts_with_zero_modes_is_unknown_min(tmp_path):
    (tmp_path / "TS0.out").write_text(TS_ZERO_MODES)
    records = discover(tmp_path)
    assert len(records) == 1
    rec = records[0]
    # 0 imaginary modes read as a minimum; a TS *name* never decides.
    assert rec.kind == Kind.MINIMUM
    assert rec.imag_cm == ()
    # the route stage offers opt/optts records with frequencies only.


def test_discover_minimum_with_two_significant_modes(tmp_path):
    (tmp_path / "odd.out").write_text(MIN_TWO_SIGNIFICANT)
    (record,) = discover(tmp_path)
    assert record.kind == Kind.UNKNOWN
    assert record.imag_cm == (-320.5, -180.2)
    assert any("2 significant" in w for w in record.warnings)


def test_discover_unconverged_is_kept_without_a_gibbs_energy(tmp_path):
    """Not converged: the record exists, its G does not.

    The thermochemistry block prices the geometry the optimiser gave up on,
    so a dG built from it would be a barrier between two structures nobody
    finished -- ``read_record``'s contract: kept, ``g_eh=None``, warned.
    """
    (tmp_path / "unconv.out").write_text(UNCONVERGED)
    (record,) = discover(tmp_path)
    assert record.converged is False
    assert record.g_eh is None
    assert any("not converge" in w for w in record.warnings)
    assert any("g_eh=None" in w for w in record.warnings)


def test_discover_an_output_cut_off_before_the_banner_keeps_no_gibbs(
        tmp_path):
    """No 'ORCA TERMINATED NORMALLY': the run did not finish, so G is dropped.

    A killed job still leaves a thermochemistry block behind; the number in
    it belongs to a pass the optimiser never accepted.
    """
    out = orca_output(terminated=False)
    assert "ORCA TERMINATED NORMALLY" not in out
    (tmp_path / "cut.out").write_text(out)
    (record,) = discover(tmp_path)
    assert record.g_eh is None
    assert any("did not terminate normally" in w for w in record.warnings)


def test_discover_no_frequency_block_warns_and_unknown(tmp_path):
    (tmp_path / "nofreq.out").write_text(NO_FREQ_BLOCK)
    (record,) = discover(tmp_path)
    assert record.kind == Kind.UNKNOWN
    assert record.imag_cm == ()
    assert any("no frequency block" in w for w in record.warnings)


def test_discover_sp_kept_without_gibbs_warning(tmp_path):
    (tmp_path / "sp.out").write_text(SP_ONLY)
    (record,) = discover(tmp_path)
    assert record.calc == "sp"
    # an SP record exists for composite energies; g_eh stays None and
    # the warning names that, per the contract.
    assert record.g_eh is None
    assert any("composite" in w for w in record.warnings)


def test_discover_irc_skipped_and_reported(tmp_path):
    # an IRC output is never a state; it is skipped with its reason.
    (tmp_path / "irc_1").write_text(
        orca_output(input_line="! wB97X-D4 def2-TZVP IRC",
                    freqs=(), gibbs="-155.961890"))
    (tmp_path / "keep.out").write_text(orca_output())
    records, skipped = discover_with_report(tmp_path)
    assert len(records) == 1
    assert records[0].key == "keep"
    assert any("irc" in p for p, _ in skipped), skipped


def test_discover_duplicate_in_final_marked(tmp_path):
    sm = tmp_path / "SM"
    sm.mkdir()
    (sm / "indolizine.out").write_text(orca_output())
    final = sm / "final"
    final.mkdir()
    (final / "final_indolizine.out").write_text(orca_output())
    records = discover(tmp_path)
    assert len(records) == 2
    keys = {r.key for r in records}
    dupes = [r for r in records if r.duplicate_of]
    assert len(dupes) == 1
    assert dupes[0].duplicate_of in keys
    assert any("duplicate" in w for w in dupes[0].warnings)


def test_discover_key_final_level_and_prefix_removed(tmp_path):
    sm_final = tmp_path / "SM" / "final"
    sm_final.mkdir(parents=True)
    (sm_final / "Opt_indolizine.out").write_text(orca_output())
    (record,) = discover(tmp_path)
    # 'final/' level and the Opt_ prefix removed: 'SM/indolizine'
    assert record.key == "SM/indolizine"


def test_discover_record_fields_read(tmp_path):
    (tmp_path / "one.out").write_text(orca_output())
    (record,) = discover(tmp_path)
    assert record.program == "ORCA"
    assert record.method == "wB97X-D4"
    assert record.basis == "def2-TZVP"
    assert record.solvation == "CPCM(dichloromethane)"
    assert record.g_eh == pytest.approx(-155.961890)
    # Hill order without carbon: alphabetical, H3 N1 (energy_profile.formula)
    assert record.formula == "H3 N1"
    assert record.charge == 0
    assert record.multiplicity == 1
    assert record.xyz.startswith("4")
    assert len(record.sha256) == 64
    assert record.calc == "opt"
    assert record.converged is True
    assert record.temperature_k == pytest.approx(298.15)
    assert record.entropy_model == "qRRHO"


def test_discover_xyz_and_sha256_non_empty(tmp_path):
    (tmp_path / "one.out").write_text(orca_output())
    (record,) = discover(tmp_path)
    assert record.xyz
    assert record.sha256


# --------------------------------- real xtb fixtures (LGPL, committed)
# BH3's TOTAL FREE ENERGY reads -2.731781942554 Eh, NH3's -4.410717961645
# Eh, and all three frequency runs say ``# imaginary freq. 0``.

XTB = Path(__file__).parent / "fixtures" / "energy_profile"


def gzip_decompress(path: Path) -> bytes:
    """One xtb fixture, decompressed (the store keeps them gzipped)."""
    return gzip.open(path, "rb").read()


def test_xtb_bh3_record(tmp_path):
    (tmp_path / "BH3.out").write_bytes(
        gzip_decompress(XTB / "xtb_BH3.out.gz"))
    (record,) = discover(tmp_path)
    assert record.program == "xtb"
    assert record.g_eh == pytest.approx(-2.731781942554, abs=1e-8)
    assert record.kind == Kind.MINIMUM
    assert record.imag_cm == ()
    assert record.sha256


def test_xtb_nh3_record(tmp_path):
    (tmp_path / "NH3.out").write_bytes(
        gzip_decompress(XTB / "xtb_NH3.out.gz"))
    (record,) = discover(tmp_path)
    assert record.g_eh == pytest.approx(-4.410717961645, abs=1e-8)
    assert record.kind == Kind.MINIMUM
    assert record.xyz


def test_xtb_h3nbh3_product(tmp_path):
    (tmp_path / "H3NBH3.out").write_bytes(
        gzip_decompress(XTB / "xtb_H3NBH3.out.gz"))
    (record,) = discover(tmp_path)
    assert record.program == "xtb"
    assert record.kind == Kind.MINIMUM
    assert record.imag_cm == ()
    # H3N-BH3: N1 B1 -- the adduct the two fragments form.
    assert "N1" in record.formula and "B1" in record.formula


def test_xtb_bimolecular_discovery(tmp_path):
    for name in ("xtb_BH3.out.gz", "xtb_NH3.out.gz",
                 "xtb_H3NBH3.out.gz"):
        stem = name.removesuffix(".out.gz").replace("xtb_", "")
        (tmp_path / f"{stem}.out").write_bytes(
            gzip_decompress(XTB / name))
    records = discover(tmp_path)
    assert len(records) == 3
    # one level of theory (xtb): the method carries so a profile can
    # refuse a mixed-level route.
    assert {r.program for r in records} == {"xtb"}
    keys = {r.key for r in records}
    assert keys == {"BH3", "NH3", "H3NBH3"}
    assert not any(r.duplicate_of for r in records)
    # no duplicates: three distinct structures, none marked.


def read_record_xtb(path, root):
    return read_record(path, root)


# ------------------------------------- duplicates: same structure, not same atoms
#
# The element column alone does not make two records one structure. A real
# reaction folder holds an intermediate and the saddle after it, two conformers
# and several isomers -- all with the same atoms in the same order. Marking the
# later one ``duplicate_of`` makes ``propose_route`` skip it (``candidates``),
# and the state vanishes from the profile with no message. A duplicate is
# narrower: a job output and its copy.

#: The element column every one of these runs shares: an intermediate and a
#: saddle of one step are C, C, O, Rh in the same order.
SAME_ORDER = (("C", -2.30, 0.00, 0.20), ("C", 1.00, 0.00, 0.25),
              ("O", 2.10, 0.00, 0.30), ("Rh", -1.20, 0.00, 0.35))

#: The same atoms moved: a saddle's geometry is not its intermediate's.
MOVED = (("C", -2.05, 0.00, 0.20), ("C", 1.00, 0.00, 0.25),
         ("O", 2.10, 0.00, 0.30), ("Rh", -1.05, 0.00, 0.35))


def _step_output(*, coords, gibbs, freqs=(-320.5,), spe=None) -> str:
    """A frequency run at one geometry, with the elements in a fixed order."""
    return orca_output(
        input_line="! wB97X-D4 def2-TZVP OptTS Freq",
        coords=coords,
        freqs=freqs,
        gibbs=gibbs,
        spe=spe or gibbs)


def test_an_intermediate_and_its_saddle_are_two_records_not_a_duplicate(
        tmp_path):
    """Same atom order, different geometry and energy: two states, none a copy.

    This is the ordinary shape of a reaction folder -- ``Int-1`` and ``TS-2``
    are the same atoms rearranged -- and it is the case the element-column rule
    got wrong: the saddle was marked a duplicate of the intermediate, so
    ``propose_route`` skipped it and the profile lost a state silently.
    """
    (tmp_path / "Int-1").mkdir()
    (tmp_path / "TS-2").mkdir()
    (tmp_path / "Int-1" / "int.out").write_text(_step_output(
        coords=SAME_ORDER, gibbs="-100.700000", freqs=()))
    (tmp_path / "TS-2" / "ts.out").write_text(_step_output(
        coords=MOVED, gibbs="-100.630000"))
    records = discover(tmp_path)
    assert len(records) == 2
    by_key = {record.key: record for record in records}
    assert set(by_key) == {"Int-1/int", "TS-2/ts"}
    for key, record in by_key.items():
        assert record.duplicate_of == "", (
            f"{key} was called a copy of {record.duplicate_of!r}, but it is a "
            f"different geometry at a different energy")

    # ... and propose_route keeps both states: the bug is only visible in what
    # the proposal does with them.
    from delfin.gibbs_profile import route as gp_route
    route = gp_route.propose_route(records)
    names = [state.name for state in route.states]
    assert "Int-1" in names and "TS-2" in names, names


def test_an_output_and_its_byte_copy_in_final_are_still_a_duplicate(tmp_path):
    """The case the rule exists for: one output, copied under ``final/``.

    The two files are byte-identical, so nothing distinguishes them but their
    paths -- and one of them is not a second calculation.
    """
    job = tmp_path / "Int-1"
    final = job / "final"
    final.mkdir(parents=True)
    text = _step_output(coords=SAME_ORDER, gibbs="-100.700000", freqs=())
    (job / "int.out").write_text(text)
    (final / "final_int.out").write_text(text)
    records = discover(tmp_path)
    assert len(records) == 2, "both files stay records; nothing is merged"
    duplicates = [record for record in records if record.duplicate_of]
    assert len(duplicates) == 1
    assert duplicates[0].key == "Int-1/int"
    assert duplicates[0].duplicate_of == "Int-1/int"
    assert any("duplicate" in w for w in duplicates[0].warnings)


def test_the_same_geometry_at_another_level_of_theory_is_not_a_duplicate(
        tmp_path):
    """A single point on a copy's geometry is a new record, not a copy.

    Same atoms, same coordinates, another method: this is what a composite
    route is built from (a high-level SP paired with the frequency run), and
    marking it a duplicate threw the high-level number away.
    """
    (tmp_path / "Int-1").mkdir()
    (tmp_path / "Int-1-sp").mkdir()
    (tmp_path / "Int-1" / "int.out").write_text(_step_output(
        coords=SAME_ORDER, gibbs="-100.700000", freqs=()))
    (tmp_path / "Int-1-sp" / "int_sp.out").write_text(orca_output(
        input_line="! DLPNO-CCSD(T) def2-TZVPP SP",
        coords=SAME_ORDER, freqs=(), gibbs=None, spe="-100.750000"))
    records = discover(tmp_path)
    assert len(records) == 2
    for record in records:
        assert record.duplicate_of == "", (
            f"{record.key} was called a copy of {record.duplicate_of!r}, but "
            f"its energy is a different level's")
    by_key = {record.key: record for record in records}
    assert by_key["Int-1/int"].g_eh == pytest.approx(-100.700000)
    assert by_key["Int-1-sp/int_sp"].e_eh == pytest.approx(-100.750000)
