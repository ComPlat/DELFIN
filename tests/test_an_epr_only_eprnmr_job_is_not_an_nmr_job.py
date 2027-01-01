"""An EPR-only ``%eprnmr`` job is not an NMR job.

``run_orca`` ends every successful run with the automatic NMR report, and
that report fails when the output holds no H shieldings.  It used to count
every input containing ``EPRNMR`` as an NMR job, so a g-tensor or hyperfine
run that terminated normally came back as failed (and ``run_eprnmr`` with
it).  The report now starts only when NMR shieldings are requested, in the
four ways the ORCA manual gives (7.0: 5.22.1, 5.22.11 and the %eprnmr
keyword list 5.22.12): the simple keyword ``! NMR``, ``NMRShielding 1|2`` in
the block, or the ``shift`` or ``srot`` flag on a ``Nuclei`` line (spin-
rotation constants make ORCA compute the shieldings as well).  NMR jobs
behave as before.

The ORCA output snippets below are hand-written in the format ORCA prints
(ORCA 7.0 manual 5.23.1.2 / 5.23.2.3); the numbers are made up, nothing comes from
an archive run or a crystal structure.
"""

from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from _skip_reasons import absent_reason  # noqa: E402

from delfin import orca  # noqa: E402
from delfin.dashboard.tab_calculations_browser import build_calc_nmr_input  # noqa: E402

_EPR_ONLY_INPUT = """\
! PBE0 def2-SVP SOMF(1X) TightSCF
%maxcore 1000
* xyz 0 2
O 0.0 0.0 0.1173
H 0.0 0.7572 -0.4692
*
%eprnmr
  gtensor true
  Nuclei = all H { aiso, adip }
end
"""

_MIXED_INPUT = """\
! PBE0 def2-SVP SOMF(1X)
* xyz 0 2
O 0.0 0.0 0.1173
H 0.0 0.7572 -0.4692
*
%eprnmr
  gtensor true
  Nuclei = all H { aiso, adip }
  Nuclei = all C { shift }
end
"""

# Hand-written in ORCA's print format; the values are invented.
_EPR_ONLY_OUTPUT = """\
                                 * O   R   C   A *
               Program Version 6.1.1 -  RELEASE  -
SCF CONVERGED AFTER  12 CYCLES
FINAL SINGLE POINT ENERGY       -75.000000000000
-------------------
ELECTRONIC G-MATRIX
-------------------
g(tot)      2.0020000    2.0060000    2.0090000 iso=  2.0056667
 Nucleus   1H :
 A(Tot)        10.0000        11.0000        12.0000 A(iso)=11.0000
                             ****ORCA TERMINATED NORMALLY****
"""


@pytest.mark.parametrize(
    "text, expected",
    [
        pytest.param(_EPR_ONLY_INPUT, False, id="g_and_hyperfine_only"),
        pytest.param("%eprnmr\n  DTensor ssandso\n  DSOC cp\nend\n", False,
                     id="zfs_only"),
        pytest.param("! PBE0 def2-SVP # NMR later\n%eprnmr gtensor true end\n",
                     False, id="nmr_only_in_a_comment"),
        pytest.param('%eprnmr\n  NMRShieldingFile = "x_nmr"\nend\n', False,
                     id="nmrshieldingfile_is_not_nmrshielding"),
        pytest.param("! NMR\n%EPRNMR\nEND\n", True, id="simple_keyword_nmr"),
        pytest.param("!TPSS pcSseg-1 NMR CPCM(chloroform)\n%eprnmr\nend\n",
                     True, id="simple_keyword_nmr_glued_bang"),
        pytest.param("%eprnmr\n  NMRShielding 2\nend\n", True,
                     id="nmrshielding_2"),
        pytest.param("%eprnmr\n  nmrshielding 1\n  nuclei = all H { shift }\nend\n",
                     True, id="nmrshielding_1_with_shift"),
        pytest.param("%eprnmr\n  Nuclei = all C { shift }\n  Nuclei = all H { shift }\nend\n",
                     True, id="manual_shift_example"),
        pytest.param("%eprnmr\n  Nuclei = all H { ssall }\nend\n", False,
                     id="j_coupling_only"),
        pytest.param("%eprnmr\n  Nuclei = all O {srot, ist=17}\nend\n", True,
                     id="spin_rotation_computes_shieldings"),
        pytest.param("! PBE0 #hybrid# NMR\n%eprnmr\nend\n", True,
                     id="closed_comment_on_simple_line"),
        pytest.param("%eprnmr\n  Nuclei = all H #protons# { shift }\nend\n",
                     True, id="closed_comment_before_flags"),
        pytest.param("%eprnmr\n  Nuclei = all H\n    { shift }\nend\n", True,
                     id="flags_brace_on_next_line"),
        pytest.param(_MIXED_INPUT, True, id="mixed_epr_and_shift"),
        pytest.param("! RHF SVP Bohrs NMR\n* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n",
                     False, id="no_eprnmr_block_unchanged"),
    ],
)
def test_nmr_job_detection(tmp_path, text, expected):
    inp = tmp_path / "job.inp"
    inp.write_text(text, encoding="utf-8")
    assert orca._is_nmr_input_file(inp) is expected


def test_the_dashboard_nmr_template_is_still_an_nmr_job(tmp_path):
    inp = tmp_path / "nmr.inp"
    inp.write_text(
        build_calc_nmr_input(["H 0 0 0", "H 0 0 0.74"], pal=4, maxcore=1000,
                             solvent="chloroform"),
        encoding="utf-8",
    )
    assert orca._is_nmr_input_file(inp) is True


def _stub_orca_launch(monkeypatch, *, out_text: str | None, succeed: bool = True):
    """run_orca without ORCA: the subprocess writes ``out_text`` and returns."""
    monkeypatch.setattr(orca, "find_orca_executable", lambda: "/opt/orca/orca")
    monkeypatch.setattr(orca, "_apply_control_overrides_to_input", lambda *a, **k: None)
    monkeypatch.setattr(orca, "_check_input_before_start", lambda *a, **k: None)
    monkeypatch.setattr(orca.smart_recalc, "should_skip", lambda *a, **k: False)
    monkeypatch.setattr(orca.smart_recalc, "recalc_enabled", lambda: False)
    monkeypatch.setattr(orca.smart_recalc, "smart_mode_enabled", lambda: False)
    monkeypatch.setattr(orca.smart_recalc, "store_fingerprint", lambda *a, **k: None)

    def _fake_subprocess(_exe, _inp, out, *args, **kwargs):
        if out_text is not None:
            Path(out).write_text(out_text, encoding="utf-8")
        return succeed

    monkeypatch.setattr(orca, "_run_orca_subprocess", _fake_subprocess)


def _record_nmr_parse(monkeypatch, *, h_shieldings):
    """Count calls of the NMR report's parser; the report writes its PNG."""
    import delfin.nmr_spectrum as nmr_spectrum
    import delfin.reporting.nmr_report as nmr_report

    calls: list[Path] = []

    def _parse(path, *a, **k):
        calls.append(Path(path))
        return SimpleNamespace(h_shieldings=list(h_shieldings), shieldings=[],
                               j_couplings={})

    def _report(result, *, output_png, title):
        Path(output_png).write_bytes(b"png")

    monkeypatch.setattr(nmr_spectrum, "parse_nmr_orca", _parse)
    monkeypatch.setattr(nmr_report, "create_nmr_report", _report)
    return calls


def test_an_epr_only_run_that_terminated_normally_is_a_success(monkeypatch, tmp_path):
    inp = tmp_path / "epr.inp"
    out = tmp_path / "epr.out"
    inp.write_text(_EPR_ONLY_INPUT, encoding="utf-8")
    _stub_orca_launch(monkeypatch, out_text=_EPR_ONLY_OUTPUT)
    calls = _record_nmr_parse(monkeypatch, h_shieldings=())

    assert orca.run_orca(str(inp), str(out)) is True
    assert calls == []
    assert not (tmp_path / "NMR_epr.png").exists()


def test_a_failed_epr_only_run_is_still_a_failure(monkeypatch, tmp_path):
    inp = tmp_path / "epr.inp"
    out = tmp_path / "epr.out"
    inp.write_text(_EPR_ONLY_INPUT, encoding="utf-8")
    _stub_orca_launch(monkeypatch, out_text="SCF NOT CONVERGED\n", succeed=False)
    calls = _record_nmr_parse(monkeypatch, h_shieldings=())

    assert orca.run_orca(str(inp), str(out)) is False
    assert calls == []


def test_an_nmr_run_still_gets_its_report(monkeypatch, tmp_path):
    inp = tmp_path / "nmr.inp"
    out = tmp_path / "nmr.out"
    inp.write_text(
        build_calc_nmr_input(["H 0 0 0", "H 0 0 0.74"], pal=4, maxcore=1000,
                             solvent="chloroform"),
        encoding="utf-8",
    )
    _stub_orca_launch(monkeypatch, out_text="****ORCA TERMINATED NORMALLY****\n")
    calls = _record_nmr_parse(monkeypatch, h_shieldings=(1,))

    assert orca.run_orca(str(inp), str(out)) is True
    assert calls == [out.resolve()]
    assert (tmp_path / "NMR_nmr.png").is_file()


def test_an_nmr_run_without_h_shieldings_still_fails_its_report(monkeypatch, tmp_path):
    inp = tmp_path / "nmr.inp"
    out = tmp_path / "nmr.out"
    inp.write_text("! NMR\n%EPRNMR\nEND\n", encoding="utf-8")
    _stub_orca_launch(monkeypatch, out_text="****ORCA TERMINATED NORMALLY****\n")
    calls = _record_nmr_parse(monkeypatch, h_shieldings=())

    assert orca.run_orca(str(inp), str(out)) is False
    assert calls == [out.resolve()]


def test_a_mixed_epr_and_shielding_run_gets_the_nmr_report(monkeypatch, tmp_path):
    inp = tmp_path / "mixed.inp"
    out = tmp_path / "mixed.out"
    inp.write_text(_MIXED_INPUT, encoding="utf-8")
    _stub_orca_launch(monkeypatch, out_text=_EPR_ONLY_OUTPUT)
    calls = _record_nmr_parse(monkeypatch, h_shieldings=(1,))

    assert orca.run_orca(str(inp), str(out)) is True
    assert calls == [out.resolve()]


def test_run_eprnmr_reports_a_g_and_hyperfine_run_as_a_success(monkeypatch, tmp_path):
    reason = absent_reason("opi")
    if reason:
        pytest.skip(reason)
    from delfin.tools.adapters.orca_eprnmr_opi import NucleusSelection, run_eprnmr

    _stub_orca_launch(monkeypatch, out_text=_EPR_ONLY_OUTPUT)
    calls = _record_nmr_parse(monkeypatch, h_shieldings=())

    result = run_eprnmr(
        elements=["O", "H"],
        coordinates=[(0.0, 0.0, 0.1173), (0.0, 0.7572, -0.4692)],
        charge=0,
        mult=2,
        gtensor=True,
        nuclei=NucleusSelection(element="H", aiso=True, adip=True),
        work_dir=tmp_path,
    )

    assert result.ok is True, result.error
    assert result.g_tensor is not None
    assert result.g_tensor.iso == pytest.approx(2.0056667)
    assert [a.iso_MHz for a in result.a_tensors] == [pytest.approx(11.0)]
    # the EPR reader parses the output once for shieldings; the NMR report
    # (a second parse in run_orca) is not started
    assert len(calls) == 1
