"""The g-xTB build the funnel runs: found once, verified once, parsed once.

g-xTB ships as its own statically linked xtb build.  An ordinary ``xtb``
accepts ``--gxtb`` and silently runs GFN2, so a flag alone never reaches
the method: this module is the one place the funnel reaches the real
build.  The screen, the optimisation stage and ``global_opt_method``
discover the binary here, verify it here and parse its output here --
never by re-implementing the call at each site.

Its probe mirrors ``_probe_energy`` in ``delfin/manta/_gfnff_rank.py``
rather than importing it: that copy is the ranker's own, and
``delfin/manta`` is not a dependency the new call sites should take on.
Same arithmetic, same two-flag question -- asked here so the shared
helper stays self-contained.

Discovery never silently falls back: when the g-xTB build is absent,
``require()`` raises ``GxtbNotFoundError`` naming ``DELFIN_GXTB_BINARY``
instead of quietly serving GFN2 answers from the ``xtb`` beside it.
``verify_binary()`` asks the same binary both ``--gxtb`` and ``--gfn 2``
and refuses it when the two answers match, because the real build gives
two different energies on the two-atom probe.  ``parse_energy_gradient()``
reads the energy and gradient out of what ``xtb --grad`` leaves behind
(the Turbomole-style engrad file), counting the body rather than
trusting the header.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

GXTB_FLAGS = ["--gxtb"]
GFN2_FLAGS = ["--gfn", "2"]
ENV_OVERRIDE = "DELFIN_GXTB_BINARY"


class GxtbNotFoundError(RuntimeError):
    """The g-xTB build is not here, so the method cannot run."""


def discover() -> Optional[str]:
    """The g-xTB build on this machine, or ``None``.

    The same three places ``delfin/dashboard/gfn_optimize.find_gxtb``
    looks: the ``DELFIN_GXTB_BINARY`` override, ``xtb-gxtb`` in DELFIN's
    tools directory, and ``xtb-gxtb`` on the ``PATH``.  An ordinary
    ``xtb`` is never a match: only ``xtb-gxtb`` names are accepted.
    """
    override = os.environ.get(ENV_OVERRIDE)
    if override and Path(override).is_file():
        return override
    try:
        from delfin.qm_runtime import get_qm_tools_bin_dir
        candidate = Path(get_qm_tools_bin_dir()) / "xtb-gxtb"
        if candidate.is_file():
            return str(candidate)
    except (ImportError, OSError):
        pass
    found = shutil.which("xtb-gxtb")
    if found:
        return found
    return None


_VERIFIED: Dict[str, bool] = {}


def require() -> str:
    """The g-xTB build, verified, or ``GxtbNotFoundError`` naming the override.

    A missing build is an error, not a GFN2 answer in disguise: an
    ordinary ``xtb`` accepts ``--gxtb`` and silently runs GFN2, so the
    ``xtb`` beside it is never a fallback.  Found binaries are verified
    with ``verify_binary()`` before being handed on -- an ordinary ``xtb``
    fails that probe and is refused here, at the one place every call
    site goes through.
    """
    found = discover()
    if not found:
        raise GxtbNotFoundError(
            "The g-xTB build was not found on this machine.  "
            "g-xTB ships as its own statically linked xtb build; an "
            "ordinary xtb accepts --gxtb and silently runs GFN2, so "
            "DELFIN does not fall back to it.  Point DELFIN at the "
            "g-xTB binary with the " + ENV_OVERRIDE + " environment "
            "variable."
        )
    if _VERIFIED.get(found):
        return found
    if not verify_binary(found):
        raise GxtbNotFoundError(
            "The binary at " + found + " answered --gxtb and --gfn 2 "
            "with the same energy on the probe molecule, which means "
            "one program answered twice: it is an ordinary xtb that "
            "silently runs GFN2 under --gxtb, not the g-xTB build.  "
            "DELFIN does not fall back to GFN2.  Point "
            + ENV_OVERRIDE + " at the real g-xTB binary."
        )
    _VERIFIED[found] = True
    return found


def binary_version(binary: str, timeout: float = 60.0) -> str:
    """The build's own ``--version`` line, or "" when it says nothing.

    Recorded so the run report names which g-xTB build produced the
    energies -- an ordinary ``xtb`` and the real build carry different
    version strings.
    """
    try:
        done = subprocess.run(
            [binary, "--version"], capture_output=True, text=True,
            timeout=timeout,
            env={**os.environ, "OMP_NUM_THREADS": "1"})
    except (OSError, subprocess.TimeoutExpired):
        return ""
    out = (done.stdout or "").strip()
    return out.splitlines()[0] if out else ""


def _probe_energy(binary: str, flags: List[str], timeout: float) -> Optional[float]:
    """The last ``TOTAL ENERGY`` the binary prints on a two-atom probe.

    The probe is a minimal H2 xyz run, gas phase, in a temporary folder --
    the same arithmetic ``_probe_energy`` in ``delfin/manta/_gfnff_rank.py``
    applies.  Any failure -- a binary that will not run, a timeout, an
    output without an energy -- is ``None``, never an exception.
    """
    try:
        with tempfile.TemporaryDirectory() as folder:
            probe = Path(folder) / "probe.xyz"
            probe.write_text("2\n\nH 0 0 0\nH 0 0 0.74\n", encoding="utf-8")
            done = subprocess.run(
                [binary, str(probe), *flags, "--norestart"],
                cwd=folder, capture_output=True, text=True, timeout=timeout,
                env={**os.environ, "OMP_NUM_THREADS": "1"})
            for line in reversed((done.stdout or "").splitlines()):
                if "TOTAL ENERGY" in line:
                    for token in line.split():
                        try:
                            return float(token)
                        except ValueError:
                            continue
    except Exception:
        return None
    return None


def verify_binary(binary: str, timeout: float = 60.0) -> bool:
    """Whether ``binary`` really runs g-xTB, or quietly runs GFN2.

    The two flags are asked of the same binary and the energies compared:
    a real build disagrees with GFN2 on any molecule, so the same number
    twice means one program answered twice.
    """
    a = _probe_energy(binary, GXTB_FLAGS, timeout)
    b = _probe_energy(binary, GFN2_FLAGS, timeout)
    return a is not None and b is not None and abs(a - b) > 1e-8


def run(binary: str, xyz_path: str, *, grad: bool = False,
        timeout: float = 3600.0,
        extra_flags: Optional[List[str]] = None,
        charge: int = 0, uhf: int = 0) -> Tuple[float, Optional[str]]:
    """One g-xTB call on ``xyz_path``, gas phase; energy and engrad path."""
    flags = list(GXTB_FLAGS) + list(extra_flags or [])
    if grad:
        flags.append("--grad")
    flags += ["--chrg", str(int(charge)), "--uhf", str(int(uhf))]
    folder = str(Path(xyz_path).parent)
    done = subprocess.run(
        [binary, xyz_path, *flags],
        cwd=folder, capture_output=True, text=True, timeout=timeout,
        env={**os.environ, "OMP_NUM_THREADS": "1"})
    if done.returncode != 0:
        raise RuntimeError(
            "g-xTB failed on " + xyz_path + ": " +
            (done.stderr or done.stdout or "")[-2000:])
    energy = None
    for line in reversed((done.stdout or "").splitlines()):
        if "TOTAL ENERGY" in line:
            for token in line.split():
                try:
                    energy = float(token)
                    break
                except ValueError:
                    continue
            if energy is not None:
                break
    if energy is None:
                                raise RuntimeError(
                                                "g-xTB printed no TOTAL ENERGY on " + xyz_path)
    engrad = folder + "/gradient" if grad else None
    return energy, engrad


def parse_energy_gradient(path, natoms: int) -> Tuple[float, List[List[float]]]:
    """Energy and gradient out of what ``xtb --grad`` leaves behind."""
    rows = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    energy = None
    for row in rows:
        if "energy =" in row:
            try:
                energy = float(row.split("energy =")[1].split()[0])
            except (IndexError, ValueError):
                pass
    body = [row for row in rows if row.strip() and not row.startswith("$")]
    wanted = body[1 + natoms:1 + 2 * natoms]
    grad = []
    for row in wanted:
        grad.append([float(w.replace("D", "E").replace("d", "E")) for w in row.split()])
    if energy is None or len(grad) != natoms:
        raise RuntimeError("g-xTB wrote no gradient")
    return energy, grad
