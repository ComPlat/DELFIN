"""The OptTS initial Hessian, computed once by the model and not by ORCA.

An MLIP pre-step for a saddle search needs one thing ORCA cannot make for an
external gradient: a second derivative at the starting geometry.  Asking ORCA
for one (``%geom Calc_Hess true NumHess true``) is a *numerical* Hessian --
3N displacement gradients -- and it killed a real job (SLURM 9409533):
``%pal nprocs 8`` ran eight displacements at once, each one started its own
orca-mlips server on the same socket (orca-mlips has no lock), the servers
collided and fell back to loading torch per process, and the job was
OOM-killed 88 times.

So the Hessian is made here instead, standalone: no ORCA, no MPI, one
process, one call that starts no server (``--no-server``, mandatory -- the
server path is the race).  The measured cost is 14-89 s for the first call
(torch import) and 23 s for a 43-atom system with ALPB, peaking at 1.34 GB
(SLURM 9413941, ORCA 6.1.1, AIMNet2 on cpu).

Two call sites, one job, so local and SLURM behave identically:

``before``
    at the geometry the MLIP input starts from, writing
    ``<pre stem>_init.hess`` -- the file ORCA's OptTS reads through
    ``%geom inhess read``.  Without it ORCA aborts with "Hessian file is
    required as input", which is why the caller must fail before ORCA starts.

``after``
    at the geometry ORCA wrote when the MLIP optimisation ended
    (``<pre stem>.xyz``), writing ``<pre stem>_dump.hess`` -- the file the
    DFT job's own ``inhess read`` asks for.  The DFT saddle search therefore
    starts from the model's Hessian at the point it actually starts from.

Neither file is a DFT quantity and neither is ever compared with one: this is
the model's second derivative, handed over as a starting point.  Every energy
the calculation reports is the DFT job's.

Nothing here imports ``orca_mlips_plugins`` or torch.  The plugin is an
external command, like ORCA is, and is called the way ORCA calls it -- the
five-line ``<name>_EXT.extinp.tmp`` described in ORCA manual 4.1.10.
"""

from __future__ import annotations

import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
import traceback
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Sequence

__all__ = ['HessianCall', 'HessianError', 'plan', 'run', 'main']

#: Suffix of the file ORCA writes for an external program (manual 4.1.10).
_EXTINP_SUFFIX = '_EXT.extinp.tmp'

#: The geometry is copied under this suffix rather than used where it lies:
#: the plugin writes its ``.engrad``/``.hostnames`` beside the extinp *and*
#: beside the xyz's own base name, and the job directory belongs to ORCA.
_HGEOM_TAG = '_hgeom'

#: Relative tolerance of the symmetry check, and the same for the finite check.
_SYMMETRY_RTOL = 1e-6

#: Stages this module knows, in the order a job runs them.
STAGES = ('before', 'after')

#: Seconds one call may take before it is given up on.  The measured cost is
#: 14-89 s for the first call (torch import) and 4:39 min for a 43-atom system
#: on cpu_il (SLURM 9413941); an hour is far above that.  Without a bound a
#: wedged plugin holds the SLURM job until the walltime kills it, and the log
#: says nothing about which step hung.
DEFAULT_TIMEOUT_S = 3600.0


class HessianError(RuntimeError):
    """A Hessian that was asked for and could not be produced or trusted.

    Raised by :func:`run` and by :func:`plan`, and by nothing else in this
    module.  The callers turn it into a failed job *before* ORCA is started:
    an OptTS whose ``InHessName`` file is missing aborts inside ORCA after the
    queue wait, with a message that says nothing about how it got there.
    """


@dataclass(frozen=True)
class HessianCall:
    """One standalone Hessian: what to evaluate, with which program, where.

    Every field is read from the MLIP input the builder wrote, so the call
    cannot drift from the job it belongs to: ``progext``/``ext_params`` are
    the ones ORCA would have used, and ``charge``/``multiplicity`` are the
    ones the input gives its own coordinates.
    """

    #: The orca-mlips entry point named by the input's ``ProgExt``.
    progext: str
    #: The input's ``Ext_Params`` tokens, minus any ``--dump-hessian``.
    ext_params: tuple
    charge: int
    multiplicity: int
    #: The geometry to differentiate, absolute.
    geometry: Path
    #: The ``.hess`` this call writes, absolute.
    output: Path
    #: The directory the call runs in -- the job directory, so the files it
    #: names are the ones ORCA and the DFT job look for.
    workdir: Path
    #: 'before' | 'after', for the one-line report.
    stage: str = 'before'
    #: The pre-input this plan came from, for the report.
    pre_inp: Path = field(default_factory=lambda: Path('.'))
    #: Files :func:`plan` had to create to describe the geometry (an inline
    #: ``* xyz`` block written out for the plugin), removed again by
    #: :func:`run` on success.  Empty when the geometry was already a file.
    temporaries: tuple = ()

    @property
    def _staged_stem(self) -> str:
        """The base name of this call's working files, from the pre-input.

        Named after the pre-input rather than after the geometry, so the
        ``before`` and ``after`` calls of one job write visibly different
        files even though their geometries come from different places.  The
        plugin derives its ``.engrad``/``.hostnames`` from this base too.
        """
        return f'{self.pre_inp.stem}{_HGEOM_TAG}'

    @property
    def extinp(self) -> Path:
        """The five-line file ORCA would have written for this geometry."""
        return self.workdir / f'{self._staged_stem}{_EXTINP_SUFFIX}'

    @property
    def staged_geometry(self) -> Path:
        """Where :func:`run` copies the geometry to."""
        return self.workdir / f'{self._staged_stem}.xyz'

    def argv(self, extinp_name: str) -> list:
        """The command this call runs, as the plugin expects it.

        ``--no-server`` is not a performance knob: without it the plugin tries
        to start or join a model server on a socket, and under a parallel
        caller that is precisely the race that OOM-killed 9409533.  Exactly
        one ``--dump-hessian``: the plugin writes the file the *last* one
        names, so a second would make the output name depend on order.
        """
        return ([self.progext, extinp_name]
                + list(self.ext_params)
                + ['--no-server', '--dump-hessian', self.output.name])


# ---------------------------------------------------------------------------
# planning: what this pre-input needs, read out of the input itself
# ---------------------------------------------------------------------------


def _block_body(text: str, name: str) -> list:
    """The lines inside the ``%name`` block, the one-line form included."""
    from delfin.dashboard.mlip_preopt import _block_bounds

    lines = text.split('\n')
    bounds = _block_bounds(lines, name)
    if bounds is None:
        return []
    start, end = bounds
    if start == end:
        # ``%geom inhess read InHessName "x" end`` on one line: the body is
        # what is left in the middle of that line.
        parts = lines[start].strip().split()
        return [' '.join(parts[1:-1])]
    return lines[start + 1:end]


def _geom_setting(body: Sequence[str], keyword: str) -> Optional[str]:
    """The value of ``keyword`` in a ``%geom`` body, else None.

    ``inhess read`` is a flag while ``InHessName "x"`` carries a value, so
    the first token is compared without its case and the rest is joined back
    up with quotes removed.
    """
    wanted = keyword.lower()
    for raw in body:
        words = raw.strip().replace('=', ' ').split()
        if words and words[0].lower() == wanted:
            value = ' '.join(words[1:]).strip().strip('"\'')
            return value
    return None


def _progext_and_params(text: str) -> tuple:
    """``(ProgExt, Ext_Params tokens)`` from the input's ``%method`` block."""
    body = _block_body(text, 'method')
    progext = _geom_setting(body, 'ProgExt')
    params = _geom_setting(body, 'Ext_Params')
    if not progext:
        raise HessianError(
            'the pre-input names no ProgExt, so there is no model to compute '
            'the Hessian with')
    return progext, shlex.split(params or '')


def _strip_dump_hessian(tokens: Sequence[str]) -> tuple:
    """``tokens`` without any ``--dump-hessian X``.

    An input written before this change still carries the dump, naming the
    file the DFT job reads.  That file is now the ``after`` call's output, so
    passing the argument through would hand the plugin two of them and let
    argument order decide which name wins.
    """
    kept: list = []
    skip_next = False
    for token in tokens:
        if skip_next:
            skip_next = False
            continue
        if token == '--dump-hessian':
            skip_next = True
            continue
        if token.startswith('--dump-hessian='):
            continue
        kept.append(token)
    return tuple(kept)


def _inline_geometry(parsed, stem: str, workdir: Path) -> Path:
    """``* xyz c m ... *`` written out as an xyz file the model can read.

    ORCA needs nothing like this -- it reads the block itself -- but the
    plugin takes a file name, so the block has to become one.  The geometry
    lines are the ones between the specifier and the closing ``*``, kept
    exactly as the user wrote them.
    """
    lines = parsed.inline_coords.split('\n')
    rows = [raw for raw in lines[1:] if raw.strip() and raw.strip() != '*']
    if not rows:
        raise HessianError(f'{stem}: the inline coordinate block is empty')
    path = workdir / f'{stem}_start.xyz'
    path.write_text(f'{len(rows)}\nfrom {stem}.inp\n' + '\n'.join(rows) + '\n',
                    encoding='utf-8')
    return path


def plan(pre_inp: Path, stage: str) -> Optional[HessianCall]:
    """What this pre-input needs, or None when it is not a saddle pre-step.

    None is the whole answer for a plain Opt: its input has no
    ``inhess read``, so ORCA is not being handed a Hessian and there is
    nothing to make.  The callers therefore need no second condition and an
    Opt job behaves exactly as it did before this feature.
    """
    from delfin.dashboard.mlip_preopt import read_final_input

    if stage not in STAGES:
        raise HessianError(f'unknown stage {stage!r}: expected one of {STAGES}')
    pre_inp = Path(pre_inp).resolve()
    if not pre_inp.is_file():
        raise HessianError(f'the pre-input {pre_inp} does not exist')
    text = pre_inp.read_text(encoding='utf-8', errors='ignore')
    body = _block_body(text, 'geom')
    hess_name = _geom_setting(body, 'InHessName')
    reads_one = _geom_setting(body, 'inhess') not in (None, '')
    if not hess_name or not reads_one:
        return None                      # not a saddle pre-step: nothing to do

    workdir = pre_inp.parent
    stem = pre_inp.stem
    progext, params = _progext_and_params(text)
    parsed = read_final_input(text)
    if parsed.charge is None or parsed.mult is None:
        raise HessianError(
            f'{pre_inp.name}: the coordinate line gives no charge/multiplicity, '
            'and the model needs both')

    if stage == 'before':
        # The Hessian has to be of the geometry the run starts from.
        if parsed.coord_file:
            geometry = workdir / parsed.coord_file
            if not geometry.is_file():
                raise HessianError(
                    f'{pre_inp.name} reads {parsed.coord_file}, which does not exist')
        elif parsed.inline_coords:
            geometry = _inline_geometry(parsed, stem, workdir)
        else:
            raise HessianError(f'{pre_inp.name}: no coordinate block to differentiate')
        output = workdir / hess_name
    else:
        # What ORCA wrote at the end of the Opt, and the file the DFT job reads.
        geometry = workdir / f'{stem}.xyz'
        if not geometry.is_file():
            raise HessianError(
                f'{geometry.name} does not exist: the MLIP run did not finish '
                'an optimisation, so there is no geometry to differentiate')
        output = workdir / f'{stem}_dump.hess'

    # Only a 'before' geometry extracted from an inline ``* xyz`` block is
    # this module's own file.  Every other geometry belongs to the job: the
    # user's ``* xyzfile`` input, or the <stem>.xyz ORCA wrote -- deleting
    # that one on success would leave the DFT job reading a file that is gone.
    extracted = stage == 'before' and not parsed.coord_file
    return HessianCall(
        progext=progext, ext_params=_strip_dump_hessian(params),
        charge=int(parsed.charge), multiplicity=int(parsed.mult),
        geometry=geometry, output=output, workdir=workdir, stage=stage,
        pre_inp=pre_inp,
        temporaries=(geometry,) if extracted else (),
    )


# ---------------------------------------------------------------------------
# running: the plugin called the way ORCA calls it, and its output checked
# ---------------------------------------------------------------------------


def _write_extinp(call: 'HessianCall') -> Path:
    """The five fields orca-mlips reads (``orca_mlips_plugins/orca_extio.py``).

    ``xyz, charge, multiplicity, ncores, do_gradient``.  One core because a
    single process is the entire point; ``1`` for the gradient because a
    Hessian of the energy is what was asked for -- the plugin computes it
    analytically (``hessian_mode="Analytical"``) and needs no displacement
    forces for it.
    """
    path = call.extinp
    path.write_text(
        f'{call.staged_geometry.name}\n{call.charge}\n{call.multiplicity}\n1\n1\n',
        encoding='utf-8')
    return path


def _geometry_symbols(path: Path) -> list:
    """The element symbols of the geometry, in order.

    ``delfin.agent.calc_policy.geometry_symbols`` already reads a geometry
    file's elements (xyz, molfile, Turbomole coord) for exactly this purpose,
    so it is reused rather than parsed again here; the error is this module's
    because a geometry whose elements cannot be read cannot be checked
    against the Hessian at all.
    """
    from delfin.agent.calc_policy import geometry_symbols

    symbols = geometry_symbols(Path(path))
    if not symbols:
        raise HessianError(f'{path}: its element symbols could not be read')
    return list(symbols)


def check_hessian(path: Path, geometry: Path) -> None:
    """Refuse a Hessian ORCA would read without complaining.

    ORCA says nothing about the *content* of an ``InHessName`` file: a
    truncated, asymmetric or misnumbered matrix makes the saddle search start
    from a nonsymmetric surface and converge to something that is not a
    saddle, with a normal-looking output.  So every one of these is an error
    here, where it can still stop the job before it starts:

    * the file is missing or has no ``$hessian`` block;
    * its dimension is not 3N for the geometry it is supposed to describe;
    * an entry is not finite;
    * it is not symmetric -- the saddle search and ORCA's own normal-mode
      analysis both assume a symmetric matrix;
    * its ``$atoms`` are a different element sequence than the geometry's,
      which means it belongs to another structure.
    """
    from delfin.imag import hessian_matrix

    path = Path(path)
    if not path.is_file():
        raise HessianError(
            f'the model wrote no Hessian: {path.name} does not exist')
    try:
        matrix = hessian_matrix(path)
    except ValueError as exc:
        raise HessianError(f'{path.name}: {exc}') from exc

    symbols = _geometry_symbols(geometry)
    size = len(matrix)
    expected = 3 * len(symbols)
    if size != expected:
        raise HessianError(
            f'{path.name}: {size}x{size}, but {len(symbols)} atoms need {expected}')

    largest = max((abs(value) for row in matrix for value in row), default=0.0)
    for r, row in enumerate(matrix):
        for c, value in enumerate(row):
            if not math.isfinite(value):
                raise HessianError(
                    f'{path.name}: H[{r}][{c}] is {value}, not a finite number')
            mirror = abs(matrix[c][r])
            scale = max(abs(value), mirror, largest)
            if abs(value - matrix[c][r]) > _SYMMETRY_RTOL * scale:
                raise HessianError(
                    f'{path.name}: not symmetric at [{r}][{c}]: '
                    f'{value!r} against {matrix[c][r]!r}')

    written = _atoms_symbols(path)
    if written != symbols:
        raise HessianError(
            f'{path.name}: its $atoms are a different structure than '
            f'{Path(geometry).name} ({"".join(written)} against {"".join(symbols)})')


def _atoms_symbols(path: Path) -> list:
    """The element symbols of a .hess file's ``$atoms`` block."""
    lines = Path(path).read_text(encoding='utf-8', errors='ignore').splitlines()
    for index, raw in enumerate(lines):
        if raw.strip().lower() != '$atoms':
            continue
        try:
            count = int(lines[index + 1].split()[0])
        except (IndexError, ValueError) as exc:
            raise HessianError(f'{path}: $atoms is not followed by a count') from exc
        rows = lines[index + 2:index + 2 + count]
        if len(rows) != count:
            raise HessianError(f'{path}: $atoms declares {count} atoms, has {len(rows)}')
        return [row.split()[0] for row in rows]
    raise HessianError(f'{path}: no $atoms block')


#: Side files the plugin leaves next to the extinp (runner_orca.py):
#: ``<base>.engrad`` and ``<base>.hostnames``, both named after the xyz base.
_SIDE_SUFFIXES = ('.engrad', '.hostnames')


def _cleanup(call: 'HessianCall', extinp: Path) -> None:
    """Remove this call's own working files, after it has succeeded.

    The Hessian file stays -- it is the result.  What goes is the copy of the
    geometry, the extinp and the plugin's two side files: in the job
    directory they would be debris for every later run to trip over, and
    ORCA's own ``<base>.hostnames`` naming is not ours to leave behind.  On a
    FAILURE they are kept, because then they are the evidence.
    """
    base = call.staged_geometry.with_suffix('')
    for path in [call.staged_geometry, extinp] + [
            base.with_name(base.name + suffix) for suffix in _SIDE_SUFFIXES
            ] + [Path(p) for p in call.temporaries]:
        try:
            path.unlink()
        except OSError:
            pass


def run(call: 'HessianCall', runner=subprocess.run,
        *, timeout: Optional[float] = DEFAULT_TIMEOUT_S) -> Path:
    """Run one standalone Hessian call and return the validated result.

    ``runner`` is injectable so a test can see the call without a model.
    Everything else runs for real: the geometry is copied beside the extinp,
    the extinp is written in the plugin's five-field format, the plugin is
    called with ``--no-server``, and its output is checked by
    :func:`check_hessian`.

    Raises :class:`HessianError` -- never a bare ``subprocess`` error -- so
    the wrapper and local_runner have one thing to catch and one message to
    print.
    """
    if not Path(call.geometry).is_file():
        raise HessianError(f'the geometry {call.geometry} does not exist')
    staged = call.staged_geometry
    shutil.copyfile(call.geometry, staged)
    extinp = _write_extinp(call)

    argv = call.argv(extinp.name)
    try:
        completed = runner(argv, cwd=str(call.workdir), capture_output=True,
                           text=True, timeout=timeout)
    except FileNotFoundError as exc:
        raise HessianError(
            f'the model program {call.progext!r} was not found: {exc}') from exc
    except subprocess.TimeoutExpired as exc:
        raise HessianError(
            f'{call.progext} did not finish within {timeout:.0f} s for '
            f'{Path(call.geometry).name}') from exc
    except OSError as exc:
        raise HessianError(f'{call.progext!r} could not be started: {exc}') from exc

    rc = getattr(completed, 'returncode', 0)
    if rc not in (0, None):
        tail = (getattr(completed, 'stderr', '') or '').strip().splitlines()[-6:]
        raise HessianError(
            f'{call.progext} exited {rc} for {Path(call.geometry).name}'
            + (': ' + ' | '.join(tail) if tail else ''))

    check_hessian(call.output, staged)
    _cleanup(call, extinp)
    return call.output


# ---------------------------------------------------------------------------
# command line: one stage, one pre-input, one line of report
# ---------------------------------------------------------------------------


def main(argv: Optional[Sequence[str]] = None) -> int:
    """``python -m delfin.mlp_tools.mlip_hessian {before|after} <pre_inp>``.

    Exit 0 when there was nothing to do (a plain Opt pre-input) and when the
    Hessian was made and checked; exit 1 with one ``[pre-hess] ERROR:`` line
    otherwise.  The caller is a job wrapper: it needs a verdict and one line
    for the job log, not a traceback.

    Nothing here prints the environment: the argv contains paths, and the
    plugin's own output is only quoted on failure.
    """
    import argparse

    parser = argparse.ArgumentParser(
        prog='python -m delfin.mlp_tools.mlip_hessian',
        description='Compute the MLIP initial Hessian for an OptTS pre-step.')
    parser.add_argument('stage', choices=STAGES)
    parser.add_argument('pre_inp', help='the generated <stem>_mlip.inp')
    arguments = parser.parse_args(argv)

    started = time.monotonic()
    try:
        call = plan(Path(arguments.pre_inp), arguments.stage)
        if call is None:
            print(f'[pre-hess] {Path(arguments.pre_inp).name}: no inhess read, '
                  f'nothing to do ({time.monotonic() - started:.1f}s)')
            return 0
        output = run(call)
    except HessianError as exc:
        print(f'[pre-hess] ERROR: {exc}', file=sys.stderr)
        return 1
    except Exception as exc:  # noqa: BLE001 - the wrapper needs a verdict
        # Fail closed -- ORCA must not start without this file -- but never
        # hide why.  An unexpected exception is a bug in this module, and the
        # traceback is the only thing that can name it; the exit code still
        # says "no Hessian", while stderr carries the cause.
        print(f'[pre-hess] ERROR: {type(exc).__name__}: {exc}', file=sys.stderr)
        traceback.print_exc(file=sys.stderr)
        return 1
    print(f'[pre-hess] {arguments.stage}: wrote {output.name} from '
          f'{call.geometry.name} ({time.monotonic() - started:.1f}s)')
    return 0


if __name__ == '__main__':  # pragma: no cover - a job wrapper's command
    raise SystemExit(main())
