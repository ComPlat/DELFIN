"""Discover reads finished outputs into SpeciesRecords.

Synthetic CI fixtures carry the marker the licence guard requires (first
line exactly ``# SYNTHETIC test fixture written for DELFIN`` -- no real
ORCA output is committed, LICENSE_GUARD.md rule family 2). The real xtb
fixtures ``tests/fixtures/energy_profile/*.out.gz`` are LGPL output and
live in the tree. The private indolizine store is read through
``delfin.fixtures_store.private_fixtures_path`` and skips when the store
is absent.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest

from delfin.gibbs_profile.discover import (
    DEFAULT_EXCLUDE,
    discover,
    discover_with_report,
    classify,
    imaginary_frequencies,
    read_record,
)
from delfin.gibbs_profile.types import Kind, SMALL_IMAG_CM

#: First line of every synthetic ORCA-format fixture (licence guard).
SYNTHETIC = "# SYNTHETIC test fixture written for DELFIN -- not ORCA output"

#: The real xtb fixtures, committed (LGPL output).
XTB_FIXTURES = Path(__file__).parent / "fixtures" / "energy_profile"


def orca_output(*, input_line="! wB97X-D4 def2-TZVP CPCM(dichloromethane) Opt Freq",
                charge=0,
                coords=(("N", 0.0, 0.0, 0.0),
                        ("H", 0.9, 0.0, 0.0),
                        ("H", -0.5, 0.8, 0.0),
                        ("H", -0.5, -0.8, 0.0)),
                freqs=(1651.43, 897.90, 512.19),
                modes_block=None,
                gibbs="-155.961890",
                spe="-155.961890",
                converged="OPTIMIZATION CONVERGED",
                terminated=True,
                no_freq_table=False) -> str:
    """A minimal ORCA-format output, hand-written, synthetic.

    ``freqs`` are the last VIBRATIONAL FREQUENCIES table; ``modes_block``
    replaces the NORMAL MODES block (a TS's displacement); ``gibbs`` the
    Final Gibbs free energy line; ``terminated=False`` writes an output
    that stopped mid-run.
    """
    lines = [SYNTHETIC,
             "O   R   C   A",
             input_line,
             f"CHARGE             {charge}",
             "MULTIPLICITY        1",
             "CARTESIAN COORDINATES (ANGSTROEM)",
             "  atom              x             y             z"]
    for element, x, y, z in coords:
        lines.append(f"  {element}  {x:.6f}  {y:.6f}  {z:.6f}")
    lines.append(converged)
    if not no_freq_table:
        lines.append("VIBRATIONAL FREQUENCIES")
        for i, nu in enumerate(freqs, 1):
            lines.append(f"  {i}:  {nu:.2f} cm**-1")
    if modes_block:
        lines.append("NORMAL MODES")
        lines.extend(modes_block)
    if gibbs is not None:
        lines.append(f"Final Gibbs free energy        {gibbs} Eh")
    lines.append(f"FINAL SINGLE POINT ENERGY      {spe} Eh")
    if terminated:
        lines.append("ORCA TERMINATED NORMALLY")
    return "\n".join(lines) + "\n"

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
        "VIBRATIONAL FREQUENCIES\n  1:  -320.50 cm**-1\n")
    assert imaginary_frequencies(ts_text) == (-320.5,)


def test_imaginary_frequencies_empty_without_block():
    assert imaginary_frequencies("nothing here") == ()
    assert imaginary_frequencies("") == ()

# ------------------------------------------------ discover on a folder

TS_ZERO_MODES = orca_output(
    input_line="! wB97X-D4 def2-TZVP Opt",
    freqs=(), gibbs="-155.961890")

MIN_TWO_SIGNIFICANT = orca_output(
    input_line="! wB97X-D4 def2-TZVP Opt Freq",
    freqs=(-320.5, -180.2, 512.19),
    gibbs="-155.961890")

UNCONVERGED = orca_output(converged="OPTIMIZATION NOT CONVERGED")

NO_FREQ_BLOCK = orca_output(
    input_line="! wB97X-D4 def2-TZVP Opt",
    freqs=(), gibbs="-155.961890", no_freq_table=True)

SP_ONLY = orca_output(
    input_line="! wB97X-D4 def2-TZVP SP",
    freqs=(), gibbs=None)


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


def test_discover_unconverged_kept_with_gibbs_and_warning(tmp_path):
    out = UNCONVERGED.replace("OPTIMIZATION NOT CONVERGED",
                              "OPTIMIZATION NOT CONVERGED")
    (tmp_path / "unconv.out").write_text(out)
    (record,) = discover(tmp_path)
    assert record.converged is False
    assert record.g_eh is not None       # the Gibbs line still there
    assert any("not converge" in w for w in record.warnings)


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
    assert record.xyz.startswith("4")
    assert len(record.sha256) == 64
    assert record.calc == "opt"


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
    import gzip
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
