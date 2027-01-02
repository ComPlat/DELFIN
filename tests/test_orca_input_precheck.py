"""DELFIN reads every ORCA input before ORCA starts: warn, never block, never change it.

delfin/common/orca_input_precheck.py, hooked into delfin/orca.py run_orca.
No real ORCA anywhere: the start itself is a stand-in.
"""
from __future__ import annotations

import logging
import time
from pathlib import Path

import pytest

from delfin import orca, smart_recalc
from delfin.common import orca_input_precheck as pre
from delfin.common.orca_input_checks import check_all
import delfin.user_settings as _user_settings

_REAL_DECLARED_SETTINGS = _user_settings.load_declared_settings

FIXTURES = Path(__file__).parent / "fixtures" / "orca_inputs"

WATER = (
    "! PBE0 def2-SVP D4 RIJCOSX def2/J OPT\n"
    "%pal nprocs 4 end\n"
    "%maxcore 2000\n"
    "* xyz 0 1\n"
    "O 0.000000 0.000000 0.000000\n"
    "H 0.960000 0.000000 0.000000\n"
    "H -0.240000 0.930000 0.000000\n"
    "*\n"
)


@pytest.fixture(autouse=True)
def _no_developer_settings(monkeypatch):
    """No developer settings file: the default ("warn") unless a test says otherwise."""
    import delfin.user_settings as us

    monkeypatch.setattr(us, "load_declared_settings", lambda *a, **k: {})


#: Wall-clock room for a check whose verdict a test asserts. The production
#: limit (pre.TIME_LIMIT_SECONDS) is wall time: on a loaded CI runner the
#: worker thread was held past it for a check of 0.03 s of work (run
#: 53132636503: this file took 15.6 s against 2.7 s in a green shard, and
#: the run_orca test found no report), so a verdict asked for under the
#: production limit is a guess about the runner, not about the check.
_WALL_ROOM = 30 * pre.TIME_LIMIT_SECONDS


@pytest.fixture(autouse=True)
def _checks_get_room_on_the_wall_clock(monkeypatch):
    """Every check in this file, direct or through orca.run_orca (which looks
    check_before_start up at call time), runs with ``room`` as its default
    limit. A test that passes time_limit keeps its own; a test of the
    timeout itself narrows ``room``."""
    real = pre.check_before_start

    def with_room(input_path, *, time_limit=None, **kwargs):
        limit = with_room.room if time_limit is None else time_limit
        return real(input_path, time_limit=limit, **kwargs)

    with_room.real = real
    with_room.room = _WALL_ROOM
    monkeypatch.setattr(pre, "check_before_start", with_room)
    return with_room


def _precheck_codes(findings):
    return {f.code for f in findings}


# ----------------------------------------------------------------- catalog

@pytest.mark.parametrize("name", sorted(p.relative_to(FIXTURES).as_posix()
                                        for p in FIXTURES.rglob("*.inp")))
def test_blocks_delfin_writes_are_known(name):
    """%base, %moinp, %ESD, %tddft dosoc/sroot/... were false 'unknown' (OPI writer audit)."""
    text = (FIXTURES / name).read_text(encoding="utf-8")
    noise = [i for i in check_all(text) if i.code in ("unknown_block", "unknown_block_option")]
    assert noise == [], [i.message for i in noise]


def test_esd_tddft_plots_options_are_known():
    text = (
        WATER.replace("! PBE0", "! PBE0 ESD(ISC)")
        + '%base "S1_T1_ISC"\n%moinp "S1.gbw"\n'
        "%tddft\n  nroots 10\n  dosoc true\n  sroot 1\n  troot 1\n  trootssl 0\n"
        "  followiroot true\n  nacme true\n  etf true\n  irootlist 1,2\nend\n"
        '%ESD\n  ISCISHESS "S1.hess"\n  ISCFSHESS "T1.hess"\n  USEJ TRUE\n  DOHT TRUE\n'
        "  DELE 11548\n  NPOINTS 131072\n  MAXTIME 12000\nEND\n"
        '%plots\n  Format Gaussian_Cube\n  dim1 40\n  dim2 40\n  dim3 40\n  ElDens("x.cube");\nend\n'
    )
    assert check_all(text) == []


def test_unknown_options_of_gap_blocks_still_warn():
    text = WATER + "%esd\n  NOSUCHOPTION 1\nend\n%tddft\n  nosuchoption 1\nend\n"
    msgs = [i.message for i in check_all(text) if i.code == "unknown_block_option"]
    assert len(msgs) == 2, msgs


# Classes measured as false alarms on archived inputs ORCA ran to a normal end.
@pytest.mark.parametrize("extra", [
    "%output\n  print[p_mos] 1\n  print[p_basis] 2\nend\n",
    "%elprop\n  Dipole true\n  Polar true\n  Hyperpol true\nend\n",
    "%scf\n  MaxIter 500\n  ConvForced true\nend\n",
    "%geom\n  MaxIter 400\n  Scan\n    B  15  66 = 4.00, 1.6, 25\n  end\nend\n",
    "%geom\n  Constraints\n    { B 0 1 C }\n  end\n  MaxIter 100\nend\n",
])
def test_options_orca_runs_are_known(extra):
    assert check_all(WATER + extra) == []


@pytest.mark.parametrize("word", ["LibXC(M062X)", "CPCM(1,2-dichloroethane)", "SMD(n,n-dimethylformamide)"])
def test_keyword_forms_of_the_manual_are_known(word):
    assert check_all(WATER.replace("OPT", f"OPT {word}")) == []


def test_compound_script_is_left_to_orca():
    text = ('%Compound\n  Variable method = "PBE0";\n  New_Step\n    ! &{method} def2-SVP\n'
            "  Step_End\nend\n" + WATER)
    assert check_all(text) == []


def test_a_scan_sub_block_still_checks_the_options_after_it():
    text = WATER + "%geom\n  Scan\n    B 0 1 = 1.0, 2.0, 5\n  end\n  NoSuchOption 3\nend\n"
    assert [i.message for i in check_all(text)] == ["`NoSuchOption` is not a known option of `%geom`."]


def test_xtb_jobs_are_not_judged_on_parity(tmp_path):
    """ORCA's xTB runs an odd electron count at multiplicity 1 (archived runs ended normally)."""
    text = WATER.replace("! PBE0 def2-SVP D4 RIJCOSX def2/J OPT", "!XTB2 OPT").replace("* xyz 0 1", "* xyz 1 1")
    assert pre.check_text(text, base_dir=tmp_path) == []


COORDS_BLOCK = ("! PBE0 def2-SVP SP\n%coords\n  CTyp xyz\n  Charge 0\n  Mult 1\n  Units Angs\n"
                "  coords\n    H 0 0 0\n    H 0 0 0.74\n  end\nend\n")


def test_coords_block_counts_as_coordinates(tmp_path):
    """%coords is the manual's other coordinate form (2.2.1): coordinates, and a known block."""
    found = pre.check_text(COORDS_BLOCK, base_dir=tmp_path)
    assert "no_coordinates" not in _precheck_codes(found)
    assert "unknown_block" not in _precheck_codes(found)
    assert found == []


def test_an_unknown_coords_option_still_warns():
    text = COORDS_BLOCK.replace("  Units Angs\n", "  Unitz Angs\n")
    assert [i.message for i in check_all(text)] == ["`Unitz` is not a known option of `%coords`."]


@pytest.mark.parametrize("block", ["chelpg", "nbo", "sym", "mrci", "numgrad"])
def test_table_2_1_blocks_the_catalog_lacks_are_not_unknown(block):
    """Table 2.1 of the manual names them; the OPI catalog has no model for them."""
    assert "unknown_block" not in {i.code for i in check_all(WATER + f"%{block}\nend\n")}


def test_method_runtyp_is_known():
    """%method RunTyp: manual 6.1.1, section 2.3.1 and Table 2.5."""
    assert check_all(WATER + "%method\n  RunTyp Opt\nend\n") == []


@pytest.mark.parametrize("line", [
    "! PBE0 def2-SVP D4 RIJCOSX def2/J OPT # tight optimisation",
    "! PBE0 def2-SVP D4 RIJCOSX def2/J OPT #NumFreq Freq",
    "! PBE0 def2-SVP D4 RIJCOSX def2/J OPT # RI only",
    "! PBE0 def2-SVP D4 RIJCOSX def2/J OPT #",
])
def test_a_comment_on_the_keyword_line_is_not_read(tmp_path, line):
    """'#' starts a comment (manual 2.1), on the '!' line as everywhere else."""
    text = WATER.replace("! PBE0 def2-SVP D4 RIJCOSX def2/J OPT", line)
    assert check_all(text) == []
    assert pre.check_text(text, base_dir=tmp_path) == []


def test_a_comment_after_a_block_name_is_not_read():
    """'%scf # until the end' is a multi-line block; the 'end' in the comment closes nothing."""
    text = WATER + "%scf # until the end\n  MaxItre 100\nend\n"
    assert [i.message for i in check_all(text)] == ["`MaxItre` is not a known option of `%scf`."]


def test_end_on_an_option_line_is_named_precisely(tmp_path):
    """No 6.1.1 manual example closes a multi-line block on an option line; say exactly that."""
    text = WATER.replace("%maxcore 2000\n", "%maxcore 2000\n%scf\n  MaxIter 100 end\n")
    found = pre.check_text(text, base_dir=tmp_path)
    assert [f.code for f in found] == ["end_on_option_line"]
    assert found[0].severity == "warning"
    assert "MaxIter 100 end" in found[0].message and "%scf" in found[0].message
    assert "own line" in found[0].suggestion


@pytest.mark.parametrize("block", [
    '%basis\n  NewGTO Fe "def2-TZVP" end\n',
    "%geom\n  Scan B 0 1 = 0.9, 1.2, 4 end\n",
    "%geom\n  Constraints {B 0 1 C} end\n",
    "%scf\n  Damp fac 0.98 end\n",
    "%frag\n  1 {0 2 3} end\n",
])
def test_a_sub_block_closed_on_its_line_leaves_the_block_unclosed(tmp_path, block):
    """That `end` closes the sub-block (manual: NewGTO ... end, Scan ... end); the block's own is missing."""
    text = WATER.replace("%maxcore 2000\n", "%maxcore 2000\n" + block)
    found = pre.check_text(text, base_dir=tmp_path)
    assert ("error", "structure") in [(f.severity, f.code) for f in found]
    assert "end_on_option_line" not in _precheck_codes(found)


def test_a_block_without_any_end_is_still_not_closed(tmp_path):
    text = WATER.replace("%maxcore 2000\n", "%maxcore 2000\n%scf\n  MaxIter 100\n")
    assert _precheck_codes(pre.check_text(text, base_dir=tmp_path)) == {"structure"}


# ------------------------------------------------------------------- cost

def _spy_suggestions(monkeypatch):
    import delfin.common.orca_input_checks as checks

    asked = []
    monkeypatch.setattr(checks, "_closest", lambda words, word: asked.append(word) or "")
    return asked


def test_suggestions_are_bounded_per_input(monkeypatch):
    """A suggestion costs a fuzzy match over the whole catalog: a few per input, every word still reported."""
    asked = _spy_suggestions(monkeypatch)
    words = [f"Junkword{i}x" for i in range(25)]
    text = WATER.replace("OPT", "OPT " + " ".join(words))
    found = [i for i in check_all(text) if i.code == "unknown_keyword"]
    assert len(found) == 25
    assert len(asked) <= 5


def test_a_long_token_is_not_compared_nor_quoted_whole(monkeypatch):
    asked = _spy_suggestions(monkeypatch)
    text = WATER.replace("OPT", "OPT " + "A" * 100_000)
    found = [i for i in check_all(text) if i.code == "unknown_keyword"]
    assert len(found) == 1
    assert all(len(w) <= 64 for w in asked)
    assert len(found[0].message) < 200


def test_the_size_limit_keeps_the_check_inside_its_time_limit(tmp_path):
    """The largest input the check reads, made of the costliest content, still gets a verdict.

    One long token, then distinct unknown words up to the limit: at the old
    limit (2 MB) this ran past the 10 s limit and the thread kept running.
    """
    filler = "".join(f" Junk{i}" for i in range(400_000))
    head = "! PBE0 " + "A" * (pre.MAX_INPUT_BYTES // 2)
    tail = "\n* xyz 0 1\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n*\n"
    text = head + filler[:pre.MAX_INPUT_BYTES - len(head) - len(tail)] + tail
    assert len(text.encode()) <= pre.MAX_INPUT_BYTES
    inp = tmp_path / "big.inp"
    inp.write_text(text, encoding="utf-8")
    # The cost is CPU time: a loaded CI runner stretches wall time (three
    # false reds on 2027-01-01, one at 9.6 s wall for 0.4 s of work), so the
    # budget is measured with process_time and the verdict is asked for with
    # room on the wall clock.
    started = time.process_time()
    found = pre.check_before_start(inp, base_dir=tmp_path,
                                   time_limit=30 * pre.TIME_LIMIT_SECONDS)
    spent = time.process_time() - started
    assert found, "no verdict: the check ran out of time"
    assert spent < pre.TIME_LIMIT_SECONDS / 2, f"{spent:.1f} s of CPU"


# ------------------------------------------------------------------ checks

def test_clean_input_has_no_findings(tmp_path):
    assert pre.check_text(WATER, base_dir=tmp_path) == []


def test_clean_xyzfile_input_has_no_findings(tmp_path):
    (tmp_path / "start.xyz").write_text("3\n\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n", encoding="utf-8")
    text = WATER.split("* xyz")[0] + "* xyzfile 0 1 start.xyz\n"
    assert pre.check_text(text, base_dir=tmp_path) == []


@pytest.mark.parametrize("text, code", [
    (WATER.replace("OPT", "OptTigth"), "unknown_keyword"),
    (WATER + "%scff\n  maxiter 100\nend\n", "unknown_block"),
    (WATER.replace("%maxcore 2000\n", "%scf\n  maxiter 100\n%maxcore 2000\n"), "structure"),
    (WATER.replace("* xyz 0 1", "* xyz 0 2"), "charge_multiplicity_parity"),
    (WATER.replace("* xyz 0 1", "* xyz 1 1"), "charge_multiplicity_parity"),
    (WATER.replace("* xyz 0 1", "* xyz 0 0"), "bad_multiplicity"),
    (WATER.split("* xyz")[0] + "* xyzfile 0 1 missing.xyz\n", "xyzfile_missing"),
    (WATER.replace("*\n", ""), "structure"),
])
def test_broken_inputs_are_found(tmp_path, text, code):
    assert code in _precheck_codes(pre.check_text(text, base_dir=tmp_path))


def test_parity_of_an_xyz_file(tmp_path):
    (tmp_path / "start.xyz").write_text("3\n\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n", encoding="utf-8")
    text = WATER.split("* xyz")[0] + "* xyzfile 0 2 start.xyz\n"
    assert _precheck_codes(pre.check_text(text, base_dir=tmp_path)) == {"charge_multiplicity_parity"}


def test_ecp_metal_and_newgto_parity(tmp_path):
    text = ("! PBE0 def2-SVP OPT\n* xyz 2 3\n"
            'Ni 0 0 0 NewGTO "def2-TZVP" end\nO 2.0 0 0\nH 2.5 0.8 0\nH 2.5 -0.8 0\n*\n')
    assert pre.check_text(text, base_dir=tmp_path) == []  # 28+10-2 = 36 electrons, triplet


def test_later_job_may_read_a_file_the_first_writes(tmp_path):
    text = WATER + '$new_job\n! PBE0 def2-SVP SP\n%base "second"\n* xyzfile 0 1 first.xyz\n'
    assert pre.check_text(text, base_dir=tmp_path) == []


@pytest.mark.parametrize("coords", [
    "O 0 0 0\nH : 0.96 0 0\nH -0.24 0.93 0\n",     # ghost atom
    "O 0 0 0\nH 0.96 0 0\nQ 0.5 1 1 1\n",          # point charge
])
def test_unknown_composition_is_not_judged(tmp_path, coords):
    text = "! PBE0 def2-SVP SP\n* xyz 0 2\n" + coords + "*\n"
    assert "charge_multiplicity_parity" not in _precheck_codes(pre.check_text(text, base_dir=tmp_path))


def test_qmmm_region_is_not_judged(tmp_path):
    text = "! QM/XTB PBE0 def2-SVP\n%qmmm QMAtoms {0} end end\n* xyz 0 2\nO 0 0 0\nH 0.96 0 0\nH 0 0.96 0\n*\n"
    assert "charge_multiplicity_parity" not in _precheck_codes(pre.check_text(text, base_dir=tmp_path))


def test_new_job_findings_name_the_job(tmp_path):
    text = WATER + "$new_job\n" + WATER.replace("* xyz 0 1", "* xyz 0 2")
    parity = [f for f in pre.check_text(text, base_dir=tmp_path) if f.code == "charge_multiplicity_parity"]
    assert [f.job for f in parity] == [2]


# ------------------------------------------------------- before the start

def _write_job_inp(tmp_path, text, name="job.inp"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def test_clean_input_no_warning_no_file(tmp_path, caplog):
    inp = _write_job_inp(tmp_path, WATER)
    with caplog.at_level(logging.WARNING):
        assert pre.check_before_start(inp, base_dir=tmp_path) == []
    assert not pre.sidecar_path(inp).exists()
    assert not [r for r in caplog.records if "input_check" in r.getMessage()]


def test_broken_input_warns_once_and_writes_the_file(tmp_path, caplog):
    inp = _write_job_inp(tmp_path, WATER.replace("OPT", "OptTigth").replace("* xyz 0 1", "* xyz 0 2"))
    with caplog.at_level(logging.WARNING):
        found = pre.check_before_start(inp, base_dir=tmp_path)
    assert {"unknown_keyword", "charge_multiplicity_parity"} <= _precheck_codes(found)
    warnings = [r for r in caplog.records if r.levelno == logging.WARNING and "input_check" in r.getMessage()]
    assert len(warnings) == 1 and "job.input_check.txt" in warnings[0].getMessage()
    report = (tmp_path / "job.input_check.txt").read_text(encoding="utf-8")
    assert "OptTigth" in report and "charge_multiplicity_parity" in report


def test_stale_report_goes_when_the_input_is_clean_again(tmp_path):
    inp = _write_job_inp(tmp_path, WATER.replace("* xyz 0 1", "* xyz 0 2"))
    pre.check_before_start(inp, base_dir=tmp_path)
    assert pre.sidecar_path(inp).exists()
    inp.write_text(WATER, encoding="utf-8")
    pre.check_before_start(inp, base_dir=tmp_path)
    assert not pre.sidecar_path(inp).exists()


def test_off_does_nothing(tmp_path, monkeypatch, caplog):
    import delfin.user_settings as us

    monkeypatch.setattr(us, "load_declared_settings", lambda *a, **k: {"orca": {"input_check": "off"}})
    assert pre.check_mode() == "off"
    inp = _write_job_inp(tmp_path, WATER.replace("OPT", "OptTigth"))
    with caplog.at_level(logging.INFO):
        assert pre.check_before_start(inp, base_dir=tmp_path) == []
    assert not pre.sidecar_path(inp).exists()
    assert not [r for r in caplog.records if "input_check" in r.getMessage()]


@pytest.mark.parametrize("value, mode", [(None, "warn"), ("WARN", "warn"), ("bogus", "warn"), ("off", "off")])
def test_mode_values(monkeypatch, value, mode):
    import delfin.user_settings as us

    monkeypatch.setattr(us, "load_declared_settings", lambda *a, **k: {"orca": {"input_check": value}})
    assert pre.check_mode() == mode


def test_the_switch_is_read_without_writing_the_settings_file(tmp_path, monkeypatch):
    """The check leaves nothing behind but its report -- the settings file included."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv(_user_settings.SETTINGS_DEFAULTS_ENV, raising=False)
    monkeypatch.setattr(_user_settings, "load_declared_settings", _REAL_DECLARED_SETTINGS)
    settings = home / ".delfin_settings.json"
    settings.write_text('{"orca": {"input_check": "warn"}}', encoding="utf-8")
    # load_settings would fill in the defaults and rewrite this very file
    probe = tmp_path / "probe.json"
    probe.write_bytes(settings.read_bytes())
    _user_settings.load_settings(probe)
    assert probe.read_bytes() != settings.read_bytes()

    work = tmp_path / "work"
    work.mkdir()
    inp = _write_job_inp(work, WATER.replace("* xyz 0 1", "* xyz 0 2"))
    before = settings.read_bytes(), settings.stat().st_mtime_ns
    assert pre.check_mode() == "warn"
    assert pre.check_before_start(inp, base_dir=work)
    assert (settings.read_bytes(), settings.stat().st_mtime_ns) == before
    assert sorted(p.name for p in home.iterdir()) == [".delfin_settings.json"]
    assert sorted(p.name for p in work.iterdir()) == sorted(["job.input_check.txt", "job.inp"])

    settings.write_text('{"orca": {"input_check": "off"}}', encoding="utf-8")
    assert pre.check_mode() == "off"


def test_a_crashing_check_is_one_line_and_returns(tmp_path, monkeypatch, caplog):
    def boom(*a, **k):
        raise RuntimeError("parser exploded")

    monkeypatch.setattr(pre, "check_text", boom)
    inp = _write_job_inp(tmp_path, WATER)
    with caplog.at_level(logging.INFO):
        assert pre.check_before_start(inp, base_dir=tmp_path) == []
    lines = [r.getMessage() for r in caplog.records if "input_check" in r.getMessage()]
    assert len(lines) == 1 and "parser exploded" in lines[0]


def test_a_slow_check_is_left_behind(tmp_path, monkeypatch):
    monkeypatch.setattr(pre, "check_text", lambda *a, **k: time.sleep(5) or [])
    inp = _write_job_inp(tmp_path, WATER)
    t0 = time.monotonic()
    assert pre.check_before_start(inp, base_dir=tmp_path, time_limit=0.2) == []
    assert time.monotonic() - t0 < 2


def test_the_production_limit_is_the_default_the_tests_widen():
    import inspect

    real = pre.check_before_start.real
    assert inspect.signature(real).parameters["time_limit"].default == pre.TIME_LIMIT_SECONDS == 10.0


def test_a_slow_check_through_run_orca_is_still_not_checked(tmp_path, stand_in_orca, monkeypatch,
                                                           caplog, _checks_get_room_on_the_wall_clock):
    """The room hides no real timeout: narrowed, a slow check is left behind and ORCA starts."""
    monkeypatch.setattr(_checks_get_room_on_the_wall_clock, "room", 0.2)
    monkeypatch.setattr(pre, "check_text", lambda *a, **k: time.sleep(5) or [])
    inp = _write_job_inp(tmp_path, WATER.replace("OPT", "OptTigth"))
    t0 = time.monotonic()
    with caplog.at_level(logging.INFO):
        assert orca.run_orca(str(inp), str(tmp_path / "job.out")) is True
    assert time.monotonic() - t0 < 2
    assert len(stand_in_orca) == 1
    assert not pre.sidecar_path(inp).exists()
    assert any("not checked" in r.getMessage() and "not finished within 0.2 s" in r.getMessage()
               for r in caplog.records)


def test_a_large_input_is_not_read(tmp_path, monkeypatch):
    monkeypatch.setattr(pre, "check_text", lambda *a, **k: pytest.fail("read a large input"))
    inp = _write_job_inp(tmp_path, WATER)
    assert pre.check_before_start(inp, base_dir=tmp_path, max_bytes=10) == []


# ------------------------------------------------------------- run_orca hook

@pytest.fixture
def stand_in_orca(monkeypatch):
    started = []
    monkeypatch.setattr(orca, "find_orca_executable", lambda: "/opt/orca/orca")
    monkeypatch.setattr(orca, "_apply_control_overrides_to_input", lambda *a, **k: None)
    monkeypatch.setattr(orca.smart_recalc, "should_skip", lambda *a, **k: False)
    monkeypatch.setattr(orca.smart_recalc, "recalc_enabled", lambda: False)
    monkeypatch.setattr(orca.smart_recalc, "smart_mode_enabled", lambda: False)
    monkeypatch.setattr(orca.smart_recalc, "store_fingerprint", lambda *a, **k: None)
    monkeypatch.setattr(orca, "_auto_generate_nmr_report", lambda *a, **k: True)
    monkeypatch.setattr(orca, "_run_orca_subprocess",
                        lambda orca_path, inp, out, *a, **k: started.append(Path(inp).read_bytes()) or True)
    return started


@pytest.mark.parametrize("text", [WATER, WATER.replace("OPT", "OptTigth").replace("* xyz 0 1", "* xyz 0 2")])
def test_run_orca_starts_with_the_input_unchanged(tmp_path, stand_in_orca, text):
    inp = _write_job_inp(tmp_path, text)
    before = inp.read_bytes()
    assert orca.run_orca(str(inp), str(tmp_path / "job.out")) is True
    assert stand_in_orca == [before]
    assert inp.read_bytes() == before
    assert pre.sidecar_path(inp).exists() == (text != WATER)


def test_run_orca_starts_when_the_check_crashes(tmp_path, stand_in_orca, monkeypatch):
    def boom(*a, **k):
        raise RuntimeError("broken checker")

    monkeypatch.setattr(pre, "check_before_start", boom)
    inp = _write_job_inp(tmp_path, WATER)
    assert orca.run_orca(str(inp), str(tmp_path / "job.out")) is True
    assert len(stand_in_orca) == 1


def test_run_orca_skipped_by_smart_recalc_is_not_checked(tmp_path, stand_in_orca, monkeypatch):
    monkeypatch.setattr(orca.smart_recalc, "should_skip", lambda *a, **k: True)
    monkeypatch.setattr(pre, "check_before_start", lambda *a, **k: pytest.fail("checked a skipped job"))
    inp = _write_job_inp(tmp_path, WATER)
    assert orca.run_orca(str(inp), str(tmp_path / "job.out")) is True
    assert stand_in_orca == []


def test_isolated_run_looks_for_files_next_to_the_input(tmp_path, monkeypatch):
    seen = {}
    monkeypatch.setattr(pre, "check_before_start", lambda path, base_dir=None, **k: seen.update(base=base_dir) or [])
    inp = _write_job_inp(tmp_path, WATER)
    orca._check_input_before_start(inp, working_dir=None, isolate=True)
    assert seen["base"] == tmp_path
    orca._check_input_before_start(inp, working_dir=tmp_path / "w", isolate=False)
    assert seen["base"] == tmp_path / "w"


def _set_input_check_mode(monkeypatch, mode):
    import delfin.user_settings as us

    monkeypatch.setattr(us, "load_declared_settings", lambda *a, **k: {"orca": {"input_check": mode}})


def _spy_check_text(monkeypatch):
    seen = []
    real = pre.check_text
    monkeypatch.setattr(pre, "check_text", lambda text, **k: seen.append(text) or real(text, **k))
    return seen


@pytest.mark.parametrize("text", [WATER, WATER.replace("OPT", "OptTigth").replace("* xyz 0 1", "* xyz 0 2")])
def test_isolated_run_end_to_end_checks_what_orca_reads(tmp_path, stand_in_orca, monkeypatch, text):
    """run_orca(isolate=True) through the real isolated runner, only the ORCA process mocked.

    The check reads the very text ORCA is handed, and ORCA's command, files
    and environment are the same with the check on and off.
    """
    import uuid as _uuid

    monkeypatch.delenv("DELFIN_SCRATCH", raising=False)
    monkeypatch.delenv("ORCA_SCRDIR", raising=False)
    monkeypatch.setattr(orca.uuid, "uuid4", lambda: _uuid.UUID(int=7))
    calls = []

    def fake_subprocess(orca_path, inp, out, timeout=None, **kwargs):
        calls.append(((orca_path, inp, out, timeout), kwargs, Path(inp).read_bytes()))
        return True

    monkeypatch.setattr(orca, "_run_orca_subprocess", fake_subprocess)
    seen = _spy_check_text(monkeypatch)
    runs = {}
    for mode in ("warn", "off"):
        _set_input_check_mode(monkeypatch, mode)
        work = tmp_path / mode
        work.mkdir()
        inp = _write_job_inp(work, text)
        calls.clear()
        assert orca.run_orca(str(inp), str(work / "job.out"), isolate=True) is True
        assert len(calls) == 1
        (args, kwargs, orca_got) = calls[0]
        runs[mode] = (str(args).replace(str(work), "<work>"), str(kwargs).replace(str(work), "<work>"))
        if mode == "warn":
            assert [s.encode("utf-8") for s in seen] == [orca_got] == [text.encode("utf-8")]
        assert inp.read_bytes() == text.encode("utf-8")
    assert len(seen) == 1  # "off" did not read it
    assert runs["warn"] == runs["off"]


def test_the_isolated_runner_gets_the_same_arguments_with_the_check_on_and_off(tmp_path, stand_in_orca,
                                                                               monkeypatch):
    calls = []
    monkeypatch.setattr(orca, "_run_orca_isolated", lambda *a, **k: calls.append((a, k)) or True)
    seen = _spy_check_text(monkeypatch)
    inp = _write_job_inp(tmp_path, WATER.replace("* xyz 0 1", "* xyz 0 2"))
    for mode in ("warn", "off"):
        _set_input_check_mode(monkeypatch, mode)
        assert orca.run_orca(str(inp), str(tmp_path / "job.out"), isolate=True, copy_files=["a.gbw"],
                             timeout=99, extra_env={"X": "1"}) is True
    assert len(seen) == 1 and calls[0] == calls[1]
    assert calls[0][0][1] == inp and calls[0][1]["copy_files"] == ["a.gbw"]


def test_the_direct_start_gets_the_same_arguments_with_the_check_on_and_off(tmp_path, stand_in_orca,
                                                                            monkeypatch):
    calls = []
    monkeypatch.setattr(orca, "_run_orca_subprocess",
                        lambda *a, **k: calls.append((a, k, Path(a[1]).read_bytes())) or True)
    seen = _spy_check_text(monkeypatch)
    inp = _write_job_inp(tmp_path, WATER.replace("OPT", "OptTigth"))
    for mode in ("warn", "off"):
        _set_input_check_mode(monkeypatch, mode)
        assert orca.run_orca(str(inp), str(tmp_path / "job.out"), timeout=5, working_dir=tmp_path) is True
    assert len(seen) == 1 and len(calls) == 2
    assert calls[0] == calls[1]
    assert calls[0][2] == seen[0].encode("utf-8")


def test_fingerprint_does_not_see_the_check(tmp_path):
    inp = _write_job_inp(tmp_path, WATER.replace("* xyz 0 1", "* xyz 0 2"))
    before = smart_recalc.compute_fingerprint(inp)
    pre.check_before_start(inp, base_dir=tmp_path)
    assert pre.sidecar_path(inp).exists()
    assert smart_recalc.compute_fingerprint(inp) == before


def test_the_manual_keywords_the_catalog_lacks_are_not_called_unknown():
    """D30, NOVDW and RIJDX are in the ORCA 6.1.1 manual but not in the OPI catalog, and ORCA runs them."""
    from delfin.common.orca_input_checks import check_keyword_line
    issues = check_keyword_line("! B3LYP def2-SVP D30 NOVDW RIJDX")
    assert [i for i in issues if i.code == "unknown_keyword"] == []
    # NoSplitRIJK stands in the manual's table, but ORCA 6.1.1 stops on it: still reported
    issues = check_keyword_line("! B3LYP def2-SVP RIJK NoSplitRIJK")
    assert [i.code for i in issues] == ["unknown_keyword"]
    # a real typo next to them is still reported
    issues = check_keyword_line("! B3LYP def2-SVP D30 RIJCOXS")
    assert [i.code for i in issues] == ["unknown_keyword"]
