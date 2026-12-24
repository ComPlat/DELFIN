"""SURFF, ORCA 7's force field, as a method of the structure editor.

SURFF (Simple, Universal and Robust Force Field; de Souza, Bursch, Neugebauer,
Plett, Oezdemir, Riplinger, ChemRxiv 2026, doi 10.26434/chemrxiv.15013545/v1)
covers all 118 elements and builds its parameters from the structure and the
total charge alone.  It is ``! SURFF`` in ORCA 7.0 and does not exist in 6.1.1,
so it is offered only where an ORCA 7 is found -- beside, never instead of, the
ORCA every other workflow uses.

What was measured before it was offered (ORCA 7.0.0, one OpenMP thread,
molecules from SMILES; the bench and its pre-registration are kept outside the
repository):

* the analytic gradient agrees with central differences of SURFF's own energy
  to at most 6e-5 Eh/bohr on water, ethanol, butane, benzene, ibuprofen and
  cholesterol (gradients of 0.03-0.06 Eh/bohr RMS);
* optimised bond lengths sit 0.009-0.013 A RMS from GFN2-xTB, against
  0.003-0.012 for GFN-FF -- a force field of the same kind, slightly further
  from GFN2 on the small organics and level with it on cholesterol;
* in 2 ps of NVE dynamics (velocity Verlet, 0.5 fs) on the same six
  molecules the total energy drifts by at most 3.5e-4 kcal/mol per ps per
  atom (cholesterol), against at most 2.2e-5 for GFN-FF: both far inside
  what an integrator needs;
* one energy and gradient costs 0.42-0.66 s wall from ethanol to a 338-atom
  peptide, of which SURFF itself is 1-14 ms: the rest is ORCA starting.  A
  five-cycle optimisation costs the same 0.47 s on ibuprofen, and a full one
  1.0 s on ibuprofen and 1.6 s on cholesterol.  So Optimise and the
  drag-follow (two answers a second) are offered; a per-step process is far
  past the 0.05 s an interactive MD step may take.  ORCA 7 has no resident
  mode, and the server in its Python interface (OPI 3.0) is the other
  direction -- ORCA calling an external method -- so nothing removes the
  start.  ORCA's own MD runs SURFF at 8-11 ms per step in one process.

Under Dynamik Opt that makes SURFF what MOPAC is: the placing hand follows a
drag (0.36-0.42 s an answer on ibuprofen, through the editor), a release
settles to the minimum, Optimise, Undo/Redo and Stop work as for every other
server method.  The pull, the live and drive hands and the thermal budget need
a force on an internal coordinate, which ORCA's hard constraints cannot give,
and the scan, the climb and the saddle searches are hidden because the topology
cannot change.

The topology is fixed by SURFF's design: it is read from the geometry the first
run is handed and written to ``<base>.surff.tmp``, which later runs read.  So
a structure keeps the topology it was perceived with across a whole drag (see
:func:`seed_topology`), and the reaction tools are refused under it, the way
they are under GFN-FF where a bond would form.

MOPAC and SURFF are the two server engines that take no held internal
coordinate, only atoms held where they stand -- which is what :func:`placing`
answers for the editor, so it asks one question rather than naming engines.
"""

from __future__ import annotations

import os
import re
import shutil
import signal
import subprocess
import tempfile
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

from . import gfn_optimize as _gfn
from . import mopac_optimize as _mopac
from . import solvents as _solvents

__all__ = ['find_orca7', 'orca_version', 'offered', 'is_surff', 'placing',
           'engine', 'server_binary', 'server_label', 'needs',
           'reaction_refusal', 'seed_topology', 'optimize_with_surff',
           'optimize_placing']

#: The environment variable naming an ORCA 7 binary, read before the PATH.
ENV_VAR = 'DELFIN_ORCA7'
#: The name an ORCA 7 goes by on the PATH, beside the system ``orca``.
PATH_NAME = 'orca7'
LABEL = 'SURFF'
#: What the method is called in the editor's dropdown and everywhere else.
METHOD = 'surff'
#: The banner line ORCA prints before it reads its input.
_BANNER = re.compile(r'Program Version (\d+)\.(\d+)\.(\d+)')
#: A run nobody stops ends here; the 338-atom peptide took 31 s in full.
DEFAULT_TIMEOUT = 600.0
#: Upper bound on optimisation cycles when none is given: ORCA's own default
#: stopped ibuprofen at 99 cycles short of convergence, and the peptide needed
#: 1120 gradient calls.
MAX_CYCLES = 2000
#: Where the perceived topology is kept inside a topology folder.
TOPOLOGY_FILE = 'surff.tmp'
_BASE = 's'

_versions: dict[tuple, tuple] = {}


def orca_version(binary: Any) -> tuple:
    """The (major, minor, patch) an ORCA binary says it is, or () if none.

    Read off the banner, which ORCA prints before it looks at its arguments:
    ``orca --version`` prints it and then fails to open an input of that name,
    in 35 ms.  Remembered per path and modification time.
    """
    path = str(binary or '')
    try:
        stamp = os.stat(path).st_mtime
    except OSError:
        return ()
    key = (path, stamp)
    if key not in _versions:
        try:
            said = subprocess.run([path, '--version'], capture_output=True,
                                  text=True, timeout=20,
                                  stdin=subprocess.DEVNULL).stdout
        except (OSError, subprocess.SubprocessError):
            said = ''
        found = _BANNER.search(said or '')
        _versions[key] = tuple(int(x) for x in found.groups()) if found else ()
    return _versions[key]


def find_orca7() -> str | None:
    """An ORCA of version 7 or later, from DELFIN_ORCA7 or ``orca7`` on the PATH.

    A unified registry (``find_tool('orca', min_version=(7,))``) will replace
    this; every caller asks only this function, so that is a one-line switch.
    No directory is scanned: the system ``orca`` stays whatever it is, and an
    ORCA 7 is used only where it was named.
    """
    for named in (os.environ.get(ENV_VAR), shutil.which(PATH_NAME)):
        if named and os.path.isfile(named) and orca_version(named) >= (7,):
            return named
    return None


def offered() -> list:
    """The dropdown entry, present only where an ORCA 7 is found."""
    return [(LABEL, METHOD)] if find_orca7() else []


def is_surff(method: Any) -> bool:
    return str(method or '').strip().lower() == METHOD


def placing(method: Any) -> bool:
    """Whether *method* runs on an engine that holds atoms, not internals."""
    return _mopac.is_mopac_method(method) or is_surff(method)


def engine(method: Any) -> str:
    """The engine's name for the notes on held values."""
    return LABEL if is_surff(method) else 'MOPAC'


def server_binary(value: Any) -> str | None:
    """The program a server method needs, whichever engine it belongs to."""
    if is_surff(value):
        return find_orca7()
    if _mopac.is_mopac_method(value):
        return _mopac.find_mopac()
    return _gfn.find_binary(value)


def server_label(value: Any) -> str:
    if is_surff(value):
        return LABEL
    if _gfn.is_gfn_method(value):
        return _gfn.GFN_METHODS[value]['label']
    if _mopac.is_mopac_method(value):
        return _mopac.MOPAC_METHODS[value]['label']
    return str(value).upper()


def needs(value: Any) -> str:
    """The program to name when a server method's binary is missing."""
    if is_surff(value):
        return 'ORCA 7'
    return ('MOPAC' if _mopac.is_mopac_method(value)
            else 'g-xTB' if str(value) == 'gxtb' else 'xtb')


def reaction_refusal(method: Any) -> str:
    """One sentence for a reaction tool asked under SURFF, or ''."""
    if not is_surff(method):
        return ''
    return ('SURFF keeps the bonds it was built with, so it cannot make or '
            'break one; use GFN2-xTB.')


def _topology_folder(topology: Any, xyz_text: str) -> Path | None:
    if topology is None:
        return None
    folder = topology(xyz_text) if callable(topology) else topology
    return Path(folder) if folder else None


def seed_topology(xyz_text: str, folder: Any, charge: int = 0, uhf: int = 0,
                  method: Any = METHOD) -> bool:
    """Perceive SURFF's topology from *xyz_text* into *folder*, once.

    Called with the structure as it stood before a hand was laid on it, for
    the same reason GFN-FF's perception is: perceived from a pulled-about
    geometry, a stretched bond is not seen and the kept topology lacks it.
    Does nothing for another method or when the folder already has one.
    """
    if not is_surff(method) or folder is None or not xyz_text:
        return False
    if (Path(folder) / TOPOLOGY_FILE).is_file():
        return True
    done = optimize_with_surff(xyz_text, charge=charge, uhf=uhf, max_steps=0,
                               topology=Path(folder))
    return bool(done.get('ok'))


def _input(charge: int, uhf: int, cycles: int, wet: str, frozen: set) -> str:
    words = ['SURFF', 'L-Opt' if cycles else 'EnGrad']
    if wet:
        words.append(_solvents.orca_keyword(wet))
    block = ''
    if cycles:
        held = ''.join(f'  {{C {i} C}}\n' for i in sorted(frozen))
        block = (f'%geom\n MaxIter {int(cycles)}\n'
                 + (f' Constraints\n{held} end\n' if held else '') + 'end\n')
    return (f'! {" ".join(words)}\n%pal nprocs 1 end\n{block}'
            f'* xyzfile {int(charge)} {max(0, int(uhf)) + 1} {_BASE}.xyz0\n')


def _failed(xyz_text: str, status: str, seconds: float = 0.0) -> dict[str, Any]:
    return {'ok': False, 'xyz': xyz_text, 'energy': None, 'method': METHOD,
            'seconds': seconds, 'frames': [], 'engine': 'orca7-surff',
            'status': status}


def _stop(running: subprocess.Popen) -> None:
    """ORCA starts helpers of its own, so its whole session goes."""
    try:
        os.killpg(running.pid, signal.SIGKILL)
    except OSError:
        running.kill()
    running.wait(timeout=30)


def optimize_with_surff(
    xyz_text: str,
    method: str = METHOD,
    *,
    charge: int = 0,
    uhf: int = 0,
    max_steps: int | None = None,
    timeout: float | None = DEFAULT_TIMEOUT,
    should_stop: Callable[[], bool] | None = None,
    on_frames: Callable[[list], None] | None = None,
    solvent: str | None = None,
    constraints: Any = (),
    topology: Any = None,
) -> dict[str, Any]:
    """Relax *xyz_text* with SURFF through ORCA 7, in MOPAC's answer shape.

    ``max_steps=0`` is a single energy and gradient.  Held values are met the
    way MOPAC meets them -- the atoms they name are fixed where they stand
    (ORCA's Cartesian constraints, which L-Opt honours: a fixed carbon moved
    3e-11 A) -- and read by the same :func:`mopac_optimize.freeze_flags`.
    *topology* is a folder, or a callable giving one for the structure, where
    the perceived topology is kept between runs.  The energy is ORCA's total
    in hartree, read through :mod:`delfin.orca_read`.
    """
    from delfin import orca_read

    rows = _mopac._atom_rows(xyz_text)
    if not rows:
        return _failed(xyz_text, 'There are no coordinates to optimise.')
    binary = find_orca7()
    if binary is None:
        return _failed(xyz_text, 'SURFF needs ORCA 7, which was not found '
                       f'(set {ENV_VAR} or put {PATH_NAME} on the PATH).')
    wet = str(solvent or '').strip().lower()
    no = _solvents.refusal('alpb', wet, METHOD) if wet else ''
    if no:
        return _failed(xyz_text, f'SURFF: {no}')
    symbols = [row[0] for row in rows]
    holding = _mopac.freeze_flags(constraints, atoms=len(rows))
    cycles = MAX_CYCLES if max_steps is None else max(0, int(max_steps))
    kept = _topology_folder(topology, xyz_text)
    started = time.perf_counter()
    folder = Path(tempfile.mkdtemp(prefix='delfin-surff-'))
    try:
        if kept is not None and (kept / TOPOLOGY_FILE).is_file():
            shutil.copy(kept / TOPOLOGY_FILE, folder / f'{_BASE}.surff.tmp')
        (folder / f'{_BASE}.xyz0').write_text(
            _mopac.frame_as_xyz([v for row in rows for v in row[1:]],
                                symbols, 'DELFIN viewer'), encoding='utf-8')
        (folder / f'{_BASE}.inp').write_text(
            _input(charge, uhf, cycles, wet, holding['frozen']),
            encoding='utf-8')
        environment = dict(os.environ, OMP_NUM_THREADS='1')
        trajectory = f'{_BASE}_trj.xyz'
        sent, stopped = 0, ''
        with open(folder / f'{_BASE}.out', 'w', encoding='utf-8') as out:
            running = subprocess.Popen(
                [binary, f'{_BASE}.inp'], cwd=str(folder), env=environment,
                stdout=out, stderr=subprocess.STDOUT,
                stdin=subprocess.DEVNULL, start_new_session=True)
            while running.poll() is None:
                if should_stop is not None and should_stop():
                    stopped = 'stopped'
                elif timeout and time.perf_counter() - started > timeout:
                    stopped = f'was still going after {timeout:.0f} s'
                if stopped:
                    _stop(running)
                    break
                if on_frames is not None:
                    walking = _gfn.read_trajectory(folder, trajectory)
                    if len(walking) > sent:
                        sent = len(walking)
                        on_frames(walking)
                time.sleep(_mopac.FRAME_READ_INTERVAL)
        seconds = time.perf_counter() - started
        if stopped:
            return _failed(xyz_text, f'SURFF {stopped}; the structure was '
                           'left as it was.', seconds)
        frames = _gfn.read_trajectory(folder, trajectory)
        if on_frames is not None and len(frames) > sent:
            on_frames(frames)

        def read(quantity):
            return orca_read.read(folder, _BASE, quantity).value

        if not read(orca_read.Quantity.TERMINATED_NORMALLY):
            text = (folder / f'{_BASE}.out').read_text(errors='replace')
            reason = next((line.strip() for line in reversed(text.splitlines())
                           if 'ERROR' in line.upper()),
                          'ORCA did not terminate normally')
            return _failed(xyz_text, f'SURFF: {reason}. The structure was '
                           'left as it was.', seconds)
        if kept is not None and not (kept / TOPOLOGY_FILE).is_file():
            kept.mkdir(parents=True, exist_ok=True)
            shutil.copy(folder / f'{_BASE}.surff.tmp', kept / TOPOLOGY_FILE)
        energy = read(orca_read.Quantity.FINAL_SINGLE_POINT_ENERGY)
        final = folder / f'{_BASE}.xyz'
        relaxed = (final.read_text(encoding='utf-8')
                   if cycles and final.is_file() else xyz_text)
        converged = (bool(read(orca_read.Quantity.GEOMETRY_CONVERGED))
                     if cycles else None)
        version = '.'.join(str(v) for v in orca_version(binary))
        said = (f'SURFF finished in {seconds:.1f} s' if converged is not False
                else f'SURFF stopped after {len(frames)} cycles; the geometry '
                'it reached is shown')
        if energy is not None:
            said += f'; energy {energy:.6f} Eh'
        return {
            'ok': True, 'xyz': relaxed, 'energy': energy, 'held': holding,
            'energy_unit': 'Eh', 'method': METHOD, 'label': LABEL,
            'seconds': seconds, 'charges': None, 'bonds': None,
            'engine': 'orca7-surff', 'version': version, 'frames': frames,
            'converged': converged, 'solvent': wet,
            'solvation_model': 'alpb' if wet else '',
            'status': (said + f'. (ORCA {version})'
                       + _solvents.note('alpb', wet)
                       + _mopac.freeze_note(holding, LABEL)),
        }
    finally:
        shutil.rmtree(folder, ignore_errors=True)


def optimize_placing(xyz_text: str, method: str, *, topology: Any = None,
                     **kwargs: Any) -> dict[str, Any]:
    """Optimise under whichever placing engine *method* names.

    *topology* is SURFF's alone -- MOPAC perceives nothing to keep -- so it is
    taken as a callable and asked only when SURFF runs.
    """
    if is_surff(method):
        return optimize_with_surff(xyz_text, method, topology=topology,
                                   **kwargs)
    return _mopac.optimize_with_mopac(xyz_text, method, **kwargs)
