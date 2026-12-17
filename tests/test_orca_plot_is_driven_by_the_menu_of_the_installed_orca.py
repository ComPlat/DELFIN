"""orca_plot is told to generate and exit with the numbers its own menu shows.

ORCA 7 added "Enter grid boundaries" as main-menu entry 5, so "Generate the
plot" and "exit this program" moved from 11/12 (ORCA 6) to 12/13. DELFIN used
to send 11/12 to every version; under ORCA 7 that starts density algebra and
then loops on an empty stdin until the caller's timeout, so reports lost their
MO and ESP pictures. These tests drive a stand-in orca_plot that prints either
layout and records what it is sent.
"""

from __future__ import annotations

import os
import re
import stat
import sys
from pathlib import Path

import pytest

from delfin import orca_plot_menu
from delfin.orca_plot_menu import ORCA6_FINISH, ORCA7_FINISH, finish_entries, parse_finish_entries

REPO = Path(__file__).resolve().parents[1]

_COMMON = [
    "Enter type of plot",
    "Enter no of orbital to plot",
    "Enter operator of orbital (0=alpha,1=beta)",
    "Enter number of grid intervals",
]
_TAIL = [
    "Select output file format",
    "Plot CIS/TD-DFT difference densities",
    "Plot CIS/TD-DFT transition densities",
    "Set AO(=1) vs MO(=0) to plot",
    "List all available densities",
    "Perform Density Algebraic Operations",
    "Generate the plot",
    "exit this program",
]


def _menu(layout: int) -> str:
    entries = _COMMON + (["Enter grid boundaries"] if layout == 7 else []) + _TAIL
    return "\n".join(f"      {i:2d} - {text}" for i, text in enumerate(entries, start=1)) + "\nEnter a number: "


@pytest.fixture(autouse=True)
def _fresh_cache():
    orca_plot_menu._finish_by_binary.clear()
    yield
    orca_plot_menu._finish_by_binary.clear()


def _fake_orca_plot(folder: Path, layout: int) -> Path:
    """A stand-in orca_plot: prints the menu, writes an .xyz in its working
    folder (as the real one does), appends its stdin to $FAKE_PLOT_LOG and
    counts its starts in $FAKE_PLOT_STARTS."""
    folder.mkdir(parents=True, exist_ok=True)
    exe = folder / "orca_plot"
    menu = _menu(layout)
    exe.write_text(
        f"#!{sys.executable}\n"
        "import os, sys\n"
        "starts = os.environ.get('FAKE_PLOT_STARTS')\n"
        "if starts:\n"
        "    open(starts, 'a').write('x')\n"
        "open(os.path.splitext(sys.argv[1])[0] + '.xyz', 'w').write('1\\n\\nH 0 0 0\\n')\n"
        f"sys.stdout.write({menu!r})\n"
        "sys.stdout.flush()\n"
        "data = sys.stdin.read()\n"
        "log = os.environ.get('FAKE_PLOT_LOG')\n"
        "if log:\n"
        "    open(log, 'a').write(data + '|')\n",
        encoding="utf-8",
    )
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return exe


def _gbw(folder: Path) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    gbw = folder / "initial.gbw"
    gbw.write_bytes(b"\0" * 16)
    return gbw


def test_the_two_layouts_are_read_from_the_menu_text():
    assert parse_finish_entries(_menu(6)) == ORCA6_FINISH == ("11", "12")
    assert parse_finish_entries(_menu(7)) == ORCA7_FINISH == ("12", "13")
    assert parse_finish_entries("no menu here") is None


@pytest.mark.parametrize("layout, expected", [(6, ("11", "12")), (7, ("12", "13"))])
def test_the_entries_come_from_the_binary_that_runs(tmp_path, layout, expected):
    exe = _fake_orca_plot(tmp_path / "bin", layout)
    assert finish_entries(str(exe), _gbw(tmp_path / "calc")) == expected


def test_the_menu_is_read_once_per_binary(tmp_path, monkeypatch):
    exe = _fake_orca_plot(tmp_path / "bin", 7)
    starts = tmp_path / "starts"
    monkeypatch.setenv("FAKE_PLOT_STARTS", str(starts))
    gbw = _gbw(tmp_path / "calc")
    for _ in range(3):
        assert finish_entries(str(exe), gbw) == ORCA7_FINISH
    assert starts.read_text() == "x"


def test_reading_the_menu_leaves_the_calculation_folder_alone(tmp_path):
    exe = _fake_orca_plot(tmp_path / "bin", 7)
    gbw = _gbw(tmp_path / "calc")
    finish_entries(str(exe), gbw)
    assert sorted(p.name for p in gbw.parent.iterdir()) == ["initial.gbw"]


def test_without_a_readable_menu_the_version_in_the_path_decides(tmp_path):
    for name, expected in (("orca_7_0_0_linux", ORCA7_FINISH), ("orca_6_1_1_linux", ORCA6_FINISH)):
        folder = tmp_path / name
        folder.mkdir()
        exe = folder / "orca_plot"
        exe.write_text("#!/bin/sh\nexit 1\n", encoding="utf-8")
        exe.chmod(0o755)
        assert finish_entries(str(exe), _gbw(tmp_path / "calc")) == expected


def test_a_missing_binary_falls_back_to_the_orca_6_entries(tmp_path):
    assert finish_entries(str(tmp_path / "nowhere" / "orca_plot"), tmp_path / "x.gbw") == ORCA6_FINISH


@pytest.mark.parametrize("layout", [6, 7])
def test_the_esp_cube_request_ends_with_the_menu_entries_of_that_binary(tmp_path, monkeypatch, layout):
    from delfin.reporting import esp_report

    exe = _fake_orca_plot(tmp_path / "bin", layout)
    log = tmp_path / "stdin.log"
    monkeypatch.setenv("FAKE_PLOT_LOG", str(log))
    monkeypatch.setattr(esp_report, "_orca_plot_binary", lambda: str(exe))
    assert esp_report._orca_plot_generate_esp_cube(_gbw(tmp_path / "calc")) is True
    sent = log.read_text().rstrip("|").split("\n")
    generate, leave = ORCA7_FINISH if layout == 7 else ORCA6_FINISH
    assert sent[:3] == ["1", "43", "0"]
    assert sent[3:5] == [generate, leave]


def test_no_caller_hardcodes_the_generate_and_exit_entries():
    callers = [
        "delfin/reporting/delfin_docx_report.py",
        "delfin/reporting/esp_report.py",
        "delfin/cli_fukui.py",
        "delfin/dashboard/tab_calculations_browser.py",
        "delfin/orca.py",
    ]
    pattern = re.compile(r"\\n1[0-3]\\n1[1-3]\\n")
    offenders = [c for c in callers if pattern.search((REPO / c).read_text(encoding="utf-8"))]
    assert offenders == []
    # cli_fukui goes through esp_report._orca_plot_run, which appends them; the
    # calculations browser takes its whole scripts from delfin.orca_plot_menu.
    indirect = {
        "delfin/cli_fukui.py": ("_orca_plot_run",),
        "delfin/dashboard/tab_calculations_browser.py": ("mo_plot_script(", "spin_density_script("),
    }
    for caller in callers:
        text = (REPO / caller).read_text(encoding="utf-8")
        for name in indirect.get(caller, ("finish_script",)):
            assert name in text, (caller, name)


@pytest.mark.skipif(os.name == "nt", reason="POSIX stand-in binary")
@pytest.mark.parametrize("layout", [6, 7])
def test_the_browser_scripts_end_with_the_menu_entries_of_that_binary(tmp_path, layout):
    exe = str(_fake_orca_plot(tmp_path / "bin", layout))
    gbw = _gbw(tmp_path / "calc")
    generate, leave = ORCA7_FINISH if layout == 7 else ORCA6_FINISH
    assert orca_plot_menu.mo_plot_script(42, 1, exe, gbw) == f"1\n1\n2\n42\n3\n1\n4\n70\n{generate}\n{leave}\n"
    assert orca_plot_menu.spin_density_script(3, 80, exe, gbw) == f"1\n3\ny\n4\n80\n{generate}\n{leave}\n"


@pytest.mark.skipif(os.name == "nt", reason="POSIX stand-in binary")
def test_the_report_mo_request_ends_with_the_menu_entries_of_that_binary(tmp_path, monkeypatch):
    from delfin.orca import _prepare_orca_plot_input

    exe = _fake_orca_plot(tmp_path / "bin", 7)
    monkeypatch.chdir(_gbw(tmp_path / "calc").parent)
    (tmp_path / "calc" / "input.gbw").write_bytes(b"\0" * 16)
    script = _prepare_orca_plot_input(42, str(exe)).decode().split("\n")
    assert script[:6] == ["1", "1", "4", "70", "2", "42"]
    assert script[6:8] == list(ORCA7_FINISH)
