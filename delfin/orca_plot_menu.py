"""The two closing entries of orca_plot's interactive main menu.

DELFIN drives ``orca_plot <name>.gbw -i`` by writing the menu entries to its
stdin. Entries 1-4 (plot type, orbital, operator, grid intervals) are the same
in every ORCA DELFIN supports, but the entries behind them are not: ORCA 7
added "Enter grid boundaries" as entry 5, so "Generate the plot" moved from 11
to 12 and "exit this program" from 12 to 13. A script written for one version
asks the other for density algebra and then loops on an empty stdin until the
caller's timeout kills it.

``finish_entries`` therefore reads the main menu of the binary that is about to
run, once per binary, and returns the numbers it prints. When the menu cannot be
read it falls back to the version in the install path, and else to the ORCA 6
numbering, which is what DELFIN sent before.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
import threading
import time
from pathlib import Path
from typing import Optional

from delfin.common.logging import get_logger
from delfin.orca_plot_densities import recorded_densities_available

logger = get_logger(__name__)

# (generate, exit) per menu layout.
ORCA6_FINISH = ("11", "12")
ORCA7_FINISH = ("12", "13")

_GENERATE_RE = re.compile(r"^\s*(\d+)\s*-\s*Generate the plot", re.MULTILINE)
_EXIT_RE = re.compile(r"^\s*(\d+)\s*-\s*exit this program", re.MULTILINE)
_PROMPT = "Enter a number:"
_PROBE_SECONDS = 20.0


def parse_finish_entries(menu_text: str) -> Optional[tuple[str, str]]:
    """Return (generate, exit) from the text of orca_plot's main menu, or None."""
    generate = _GENERATE_RE.findall(menu_text)
    leave = _EXIT_RE.findall(menu_text)
    if not generate or not leave:
        return None
    return generate[0], leave[0]


def _finish_from_path(exe: str) -> Optional[tuple[str, str]]:
    from delfin.orca_knowledge.versions import feature, install_name_version

    for part in reversed(Path(exe).resolve().parts):
        named = install_name_version(part)
        if named:
            major = int(named.split(".")[0])
            return ORCA7_FINISH if feature("orca_plot_menu_7", (major,)) else ORCA6_FINISH
    return None


def _read_menu(exe: str, gbw_path: Path, env: Optional[dict]) -> str:
    """Start orca_plot on a link to ``gbw_path`` and return what it prints up
    to its first prompt. It runs in a temporary folder, so the .xyz it writes
    on start does not land next to the user's files."""
    with tempfile.TemporaryDirectory(prefix="delfin_orca_plot_menu_") as tmp:
        target = Path(tmp) / gbw_path.name
        try:
            target.symlink_to(gbw_path.resolve())
        except OSError:
            shutil.copy2(gbw_path, target)
        proc = subprocess.Popen(
            [exe, target.name, "-i"],
            cwd=tmp,
            env=env,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        chunks: list[bytes] = []
        seen = threading.Event()

        def _reader() -> None:
            assert proc.stdout is not None
            while True:
                chunk = proc.stdout.read1(65536) if hasattr(proc.stdout, "read1") else proc.stdout.read(4096)
                if not chunk:
                    break
                chunks.append(chunk)
                text = b"".join(chunks).decode(errors="replace")
                if "exit this program" in text and _PROMPT in text.split("exit this program", 1)[1]:
                    seen.set()
                    break

        reader = threading.Thread(target=_reader, daemon=True)
        reader.start()
        deadline = time.monotonic() + _PROBE_SECONDS
        while not seen.is_set() and reader.is_alive() and time.monotonic() < deadline:
            seen.wait(0.1)
        proc.kill()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:  # pragma: no cover - kill always lands
            pass
        reader.join(timeout=1)
        return b"".join(chunks).decode(errors="replace")


def _probe(exe: str, gbw_path: Path, env: Optional[dict]) -> tuple[str, str]:
    try:
        menu = _read_menu(exe, gbw_path, env)
    except Exception as exc:  # noqa: BLE001 - any failure falls back below
        menu = ""
        logger.debug("Reading the orca_plot menu of %s failed: %s", exe, exc)
    found = parse_finish_entries(menu)
    if found:
        return found
    guessed = _finish_from_path(exe)
    if guessed:
        logger.warning(
            "Could not read the orca_plot menu of %s; using entries %s/%s from the version in its path.",
            exe, *guessed,
        )
        return guessed
    logger.warning(
        "Could not read the orca_plot menu of %s; using the ORCA 6 entries %s/%s.",
        exe, *ORCA6_FINISH,
    )
    return ORCA6_FINISH


# The menu belongs to the program, not to the gbw: one entry per binary.
_finish_by_binary: dict[tuple[str, float], tuple[str, str]] = {}


def finish_entries(exe: str, gbw_path: Path, env: Optional[dict] = None) -> tuple[str, str]:
    """Return the ("Generate the plot", "exit this program") entries of ``exe``.

    The answer is kept per binary (path and modification time), so one report
    reads the menu once however many plots it makes.
    """
    try:
        key = (exe, os.stat(exe).st_mtime)
    except OSError:
        return _finish_from_path(exe) or ORCA6_FINISH
    if key not in _finish_by_binary:
        _finish_by_binary[key] = _probe(exe, Path(gbw_path), env)
    return _finish_by_binary[key]


def finish_script(exe: str, gbw_path: Path, env: Optional[dict] = None) -> str:
    """The stdin lines that generate the plot and leave orca_plot."""
    generate, leave = finish_entries(exe, gbw_path, env)
    return f"{generate}\n{leave}\n"


def mo_plot_settings(mo_index: int, spin_operator: int) -> str:
    """The settings that plot one molecular orbital with 70 grid intervals.

    1 = type of plot -> 1 (MO), 2 = orbital -> ``mo_index``, 3 = operator ->
    ``spin_operator`` (0 alpha, 1 beta), 4 = grid intervals -> 70.
    """
    return f"1\n1\n2\n{mo_index}\n3\n{spin_operator}\n4\n70\n"


def spin_density_settings(plot_type: int, grid_intervals: int) -> str:
    """The settings that plot a density of the plot-type submenu.

    1 = type of plot -> ``plot_type`` (3 is "(scf) spin density", 2 the total
    electron density scfp), y = accept the default density file orca_plot
    offers ("Is this the one you want (y/n)?", <base>.scfr for the spin
    density; verified against ORCA 6.1.1), 4 = grid intervals ->
    ``grid_intervals``.
    """
    return f"1\n{plot_type}\ny\n4\n{grid_intervals}\n"


def run_plot(exe: str, gbw_path: Path, settings: str, *, env: Optional[dict] = None,
             timeout: Optional[float] = None) -> subprocess.CompletedProcess:
    """Run ``exe <gbw> -i`` in the folder of ``gbw_path``: ``settings``, then
    the closing entries of that binary, while the densities recorded in the
    .gbw are readable (``delfin.orca_plot_densities``). stdout and stderr
    are returned as bytes; ``subprocess.TimeoutExpired`` is raised."""
    gbw_path = Path(gbw_path)
    script = settings + finish_script(exe, gbw_path, env)
    with recorded_densities_available(gbw_path):
        return subprocess.run(
            [exe, gbw_path.name, "-i"],
            input=script.encode(),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            cwd=str(gbw_path.parent),
            env=env,
            timeout=timeout,
            check=False,
        )
