"""orca_plot finds the densities of a job that ran in an isolated folder.

ORCA records the densities base name with the private ``.orca_iso_*`` folder
DELFIN ran it in; DELFIN removes that folder once the results are copied out.
orca_plot then stopped with "CANNOT OPEN FILE", so reports had no ESP picture
(ORCA 6 and 7 alike). The helper puts the densities back under the recorded
name for one orca_plot call and removes them afterwards.
"""

from __future__ import annotations

import stat
import sys
from pathlib import Path

import pytest

from delfin.orca_plot_densities import recorded_densities_available, recorded_density_base


def _job(tmp_path: Path) -> tuple[Path, Path]:
    run = tmp_path / "run"
    run.mkdir()
    base = run / ".orca_iso_initial_123_abc" / "initial"
    gbw = run / "initial.gbw"
    gbw.write_bytes(
        b"\x07\x00\x01junk/" + b"\x00" + str(base).encode() + b"\x00\x13\x37"
        + str(base).encode() + b".gbw\x00tail"
    )
    (run / "initial.densitiesinfo").write_bytes(b"info")
    (run / "initial.densities").write_bytes(b"dens")
    return gbw, base


def test_the_recorded_base_is_read_from_the_gbw(tmp_path):
    gbw, base = _job(tmp_path)
    assert recorded_density_base(gbw) == base


def test_a_gbw_without_an_isolated_folder_records_nothing(tmp_path):
    gbw = tmp_path / "plain.gbw"
    gbw.write_bytes(b"\x00/somewhere/else/plain\x00")
    assert recorded_density_base(gbw) is None


def test_the_densities_are_there_during_the_call_and_gone_after(tmp_path):
    gbw, base = _job(tmp_path)
    with recorded_densities_available(gbw):
        assert base.with_name("initial.densitiesinfo").read_bytes() == b"info"
        assert base.with_name("initial.densities").read_bytes() == b"dens"
    assert not base.parent.exists()
    assert (gbw.parent / "initial.densitiesinfo").exists()


def test_an_existing_isolated_folder_is_left_as_it_is(tmp_path):
    gbw, base = _job(tmp_path)
    base.parent.mkdir()
    (base.parent / "keep.txt").write_text("x")
    with recorded_densities_available(gbw):
        pass
    assert sorted(p.name for p in base.parent.iterdir()) == ["keep.txt"]


def test_nothing_is_created_when_the_run_folder_is_gone(tmp_path):
    gbw, base = _job(tmp_path)
    moved = tmp_path / "copied_home"
    gbw.parent.rename(moved)
    with recorded_densities_available(moved / "initial.gbw"):
        assert not base.parent.parent.exists()
    assert not base.parent.parent.exists()


def test_the_esp_request_reaches_the_recorded_densities(tmp_path, monkeypatch):
    from delfin import orca_plot_menu
    from delfin.reporting import esp_report

    gbw, base = _job(tmp_path)
    exe = tmp_path / "bin" / "orca_plot"
    exe.parent.mkdir()
    info = base.with_name("initial.densitiesinfo")
    exe.write_text(
        f"#!{sys.executable}\n"
        "import os, sys\n"
        f"if not os.path.exists({str(info)!r}):\n"
        "    sys.stderr.write('CANNOT OPEN FILE')\n"
        "    sys.exit(64)\n"
        "sys.stdout.write('      12 - Generate the plot\\n      13 - exit this program\\nEnter a number: ')\n"
        "sys.stdout.flush()\n"
        "sys.stdin.read()\n",
        encoding="utf-8",
    )
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    orca_plot_menu._finish_by_binary.clear()
    monkeypatch.setattr(esp_report, "_orca_plot_binary", lambda: str(exe))
    try:
        assert esp_report._orca_plot_generate_esp_cube(gbw) is True
    finally:
        orca_plot_menu._finish_by_binary.clear()
    assert not base.parent.exists()


def test_two_plots_of_one_gbw_share_the_densities_until_the_last_leaves(tmp_path):
    gbw, base = _job(tmp_path)
    info = base.with_name("initial.densitiesinfo")
    first, second = recorded_densities_available(gbw), recorded_densities_available(gbw)
    first.__enter__()
    second.__enter__()
    first.__exit__(None, None, None)  # the plot that started first ends first
    assert info.read_bytes() == b"info"
    second.__exit__(None, None, None)
    assert not base.parent.exists()


def _crafted(tmp_path: Path, recorded: str) -> Path:
    run = tmp_path / "run"
    run.mkdir(exist_ok=True)
    gbw = run / "initial.gbw"
    gbw.write_bytes(b"\x00" + recorded.encode() + b"\x00")
    (run / "initial.densitiesinfo").write_bytes(b"info")
    (run / "initial.densities").write_bytes(b"dens")
    return gbw


@pytest.mark.parametrize("recorded", [
    "{run}/../outside/.orca_iso_x/initial",
    "{run}/sub/../../.orca_iso_x/initial",
    "{tmp}/elsewhere/.orca_iso_x/initial",
])
def test_a_recorded_path_outside_the_run_folder_is_left_alone(tmp_path, recorded):
    (tmp_path / "outside").mkdir()
    (tmp_path / "elsewhere").mkdir()
    gbw = _crafted(tmp_path, recorded.format(run=tmp_path / "run", tmp=tmp_path))
    assert recorded_density_base(gbw) is None
    before = sorted(str(p) for p in tmp_path.rglob("*"))
    with recorded_densities_available(gbw):
        assert sorted(str(p) for p in tmp_path.rglob("*")) == before


def test_the_dashboard_plots_reach_the_recorded_densities(tmp_path):
    """The calculations browser's MO and spin-density buttons run through
    ``orca_plot_menu.run_plot``, as the report does."""
    from delfin import orca_plot_menu

    gbw, base = _job(tmp_path)
    exe = tmp_path / "bin" / "orca_plot"
    exe.parent.mkdir()
    info = base.with_name("initial.densitiesinfo")
    exe.write_text(
        f"#!{sys.executable}\n"
        "import os, sys\n"
        f"if not os.path.exists({str(info)!r}):\n"
        "    sys.exit(64)\n"
        "sys.stdout.write('      11 - Generate the plot\\n      12 - exit this program\\nEnter a number: ')\n"
        "sys.stdout.flush()\n"
        "sys.stdin.read()\n",
        encoding="utf-8",
    )
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    orca_plot_menu._finish_by_binary.clear()
    try:
        for settings in (orca_plot_menu.mo_plot_settings(5, 0),
                         orca_plot_menu.spin_density_settings(3, 80)):
            assert orca_plot_menu.run_plot(str(exe), gbw, settings, timeout=60).returncode == 0
    finally:
        orca_plot_menu._finish_by_binary.clear()
    assert not base.parent.exists()
