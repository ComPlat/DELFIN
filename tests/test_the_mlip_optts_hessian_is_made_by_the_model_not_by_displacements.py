"""The saddle search gets its initial Hessian from the model, not from ORCA.

A real job died on this (SLURM 9409533).  The MLIP pre-step for an OptTS
asked ORCA for ``%geom Calc_Hess true NumHess true``, which is a *numerical*
Hessian: ORCA runs 3N displacement gradients, ``%pal nprocs 8`` ran eight of
them at once, each displacement started its own orca-mlips AIMNet2 server on
the same socket (orca-mlips has no lock), the servers collided and fell back
to loading torch per process, and the job was OOM-killed 88 times.  The same
configuration also passed ``--dump-hessian`` in ``Ext_Params``, which makes
orca-mlips compute an analytic Hessian on *every* optimiser step.

The design that replaces it, measured with a standalone probe (SLURM
9413941, ORCA 6.1.1, AIMNet2 on cpu):

* the model computes the Hessian once, analytically, standalone and in a
  single process (:mod:`delfin.mlp_tools.mlip_hessian`);
* that file is handed to ORCA's OptTS through ``%geom inhess read``, so ORCA
  starts exactly one server and calls the plugin once per optimiser step;
* after the MLIP run, the same standalone call is repeated at the optimised
  geometry and that file is what the DFT job reads.

What these tests protect, and what each one would have caught:

* the builder no longer writes any numerical-Hessian setting -- the 9409533
  configuration itself;
* the standalone call has the shape the probe proved works: five-line extinp,
  ``--no-server``, exactly one ``--dump-hessian``;
* ``before`` uses the input's own coordinates and ``after`` the ``.xyz``
  ORCA wrote -- the two geometries are the whole point of the two calls;
* a broken Hessian (missing, truncated, asymmetric, wrong atom order) is
  refused, because a silently wrong Hessian produces a saddle search that
  converges to something that is not a saddle;
* the wrapper and local_runner run the Hessian step *before* ORCA and refuse
  to start ORCA when it fails -- ORCA aborts with "Hessian file is required
  as input" otherwise, after the queue wait.

Every path here is synthetic and every fixture is a stub: no real ORCA
output, no real model, no dependence on what the host has installed.
"""

from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

import pytest

BASE = 'job'
PROGEXT = '/opt/x/bin/orca-mlips-aimnet2'
XTB = '/opt/x/bin/xtb'

#: A saddle search with the core count the real job ran under, in water.
OPTTS_WATER = """! PBE0 def2-SVP OptTS CPCM(water)
%pal
  nprocs 8
end
%maxcore 2000
%geom
  Recalc_Hess 5
end
* xyz 0 1
O  0.000000  0.000000  0.000000
H  0.757000  0.586000  0.000000
H -0.757000  0.586000  0.000000
*
"""

#: A plain optimisation: no Hessian anywhere, in either input.
OPT_GAS = """! PBE0 def2-SVP Opt
%pal nprocs 4 end
* xyzfile 0 1 start.xyz
"""


def _build(text: str, **overrides):
    from delfin.dashboard import mlip_preopt

    kwargs = {'basename': BASE, 'progext': PROGEXT, 'xtb_cmd': XTB}
    kwargs.update(overrides)
    return mlip_preopt.build_inputs(text, **kwargs)


def _geom_body(job: str) -> str:
    match = re.search(r'^%geom\s*$([\s\S]*?)^end\s*$', job, flags=re.MULTILINE)
    return match.group(1) if match else ''


def _settings(job: str) -> list:
    """The first word of every non-empty ``%geom`` line, lowercased."""
    return [
        line.strip().split()[0].lower().replace('=', '')
        for line in _geom_body(job).split('\n') if line.strip()
    ]


def _ext_params(job: str) -> str:
    match = re.search(r'^\s*Ext_Params\s+"([^"]*)"', job, flags=re.MULTILINE)
    assert match is not None, 'the MLIP run has no Ext_Params line'
    return match.group(1)


# ---------------------------------------------------------------------------
# the builder: no numerical Hessian anywhere, projection into the DFT job kept
# ---------------------------------------------------------------------------


def test_the_mlip_optts_job_never_asks_orca_for_a_hessian():
    """The exact 9409533 configuration: Calc_Hess/NumHess in the MLIP job."""
    inputs = _build(OPTTS_WATER)
    mlip = inputs.mlip_text
    lowered = mlip.lower()
    assert 'calc_hess' not in lowered, mlip
    assert 'numhess' not in lowered, mlip
    assert '--dump-hessian' not in lowered, mlip
    assert 'numfreq' not in lowered, mlip


def test_the_mlip_optts_job_reads_the_hessian_the_model_computed():
    inputs = _build(OPTTS_WATER)
    mlip = inputs.mlip_text
    body = _geom_body(mlip)
    assert 'inhess read' in body.lower()
    assert f'InHessName "{BASE}_mlip_init.hess"' in body
    assert inputs.init_hessian_file == f'{BASE}_mlip_init.hess'
    # One %geom in the MLIP input: two would be one silently dropped.
    assert len(re.findall(r'^%geom', mlip, flags=re.MULTILINE)) == 1
    # The core count and the memory stay as the user wrote them: with no
    # numerical Hessian ORCA calls the plugin once per step, so nprocs is
    # harmless and must not be rewritten behind the user's back.
    assert 'nprocs 8' in mlip
    assert '%maxcore 2000' in mlip


def test_the_mlip_optts_job_carries_no_dump_hessian_argument():
    params = _ext_params(_build(OPTTS_WATER).mlip_text)
    assert '--dump-hessian' not in params
    # The solvent correction is still the MLIP's, as before.
    assert '--solvent water' in params
    assert '--solvent-model alpb' in params


def test_the_dft_job_still_reads_the_hessian_at_the_optimised_geometry():
    inputs = _build(OPTTS_WATER)
    dft = inputs.dft_text
    body = _geom_body(dft)
    assert 'inhess read' in body.lower()
    assert f'InHessName "{BASE}_mlip_dump.hess"' in body
    assert inputs.hessian_file == f'{BASE}_mlip_dump.hess'
    assert 'Recalc_Hess 5' in body
    settings = _settings(dft)
    assert 'calc_hess' not in settings
    assert 'numhess' not in settings
    # The DFT run is still a plain DFT run: no ProgExt, no ExtOpt.
    for leaked in ('ProgExt', 'Ext_Params', 'ExtOpt', 'orca-mlips', '%method'):
        assert leaked not in dft, leaked


def test_a_plain_opt_has_no_hessian_on_either_side():
    inputs = _build(OPT_GAS)
    assert inputs.hessian_file is None
    assert inputs.init_hessian_file is None
    for job in (inputs.mlip_text, inputs.dft_text):
        assert 'inhess' not in job.lower()
        assert 'InHessName' not in job




# ---------------------------------------------------------------------------
# the standalone Hessian call, against a stub plugin
# ---------------------------------------------------------------------------
#
# The stub is a small Python program standing in for an orca-mlips entry
# point.  It records its argv, the extinp it was handed and the geometry it
# was pointed at (all of which ``run()`` deletes again on success, so the
# record is the only way to see them), then writes a deterministic ORCA
# Hessian file in the plugin's own layout.  Nothing here imports torch or
# orca_mlips_plugins: what is checked is the CALL and the file it leaves.
#
# Its mode comes from ``MLIP_HESSIAN_STUB_MODE`` so that one script can also
# play the failing plugin: no output at all, a truncated ``$hessian``, an
# asymmetric matrix, the wrong atoms.

#: Where the stub writes what it saw.  A path from the environment, so that
#: ``run()``'s own cleanup of the workdir cannot take the evidence with it.
_RECORD_ENV = 'MLIP_HESSIAN_STUB_RECORD'
_MODE_ENV = 'MLIP_HESSIAN_STUB_MODE'

_STUB = r'''#!/usr/bin/env python3
"""Stand-in for an orca-mlips entry point: record the call, write a .hess."""
import json
import os
import sys


def wrote(matrix, symbols, ndim, path):
    with open(path, "w") as handle:
        handle.write("$orca_hessian_file\n\n$act_energy\n-76.400000000000\n\n")
        handle.write("$hessian\n%d\n" % ndim)
        for start in range(0, ndim, 5):
            cols = list(range(start, min(start + 5, ndim)))
            handle.write("".join("%12d" % c for c in cols) + "\n")
            for row in range(ndim):
                handle.write("%5d" % row)
                for col in cols:
                    handle.write("  %16.10f" % matrix[row][col])
                handle.write("\n")
            handle.write("\n")
        handle.write("$atoms\n%d\n" % len(symbols))
        for symbol in symbols:
            handle.write(" %-4s %10.4f %16.10f %16.10f %16.10f\n"
                         % (symbol, 1.0, 0.0, 0.0, 0.0))
        handle.write("\n")


def main():
    argv = sys.argv[1:]
    extinp = argv[0]
    raw = [line.split("#", 1)[0].strip() for line in open(extinp)]
    entries = [line for line in raw if line]
    xyz = entries[0]
    rows = open(xyz).read().splitlines()
    natoms = int(rows[0].split()[0])
    symbols = [row.split()[0] for row in rows[2:2 + natoms]]
    ndim = 3 * natoms
    mode = os.environ.get("{mode_env}", "ok")
    matrix = [[(0.5 if row == col else 0.0) for col in range(ndim)]
              for row in range(ndim)]

    record = {
        "argv": argv,
        "extinp": entries,
        "xyz": xyz,
        # The staged geometry is removed on success, so its content has to be
        # captured now -- a test that re-read the path would read a deleted
        # file and prove the cleanup, not the geometry that was handed over.
        "xyz_text": open(xyz).read(),
        "symbols": symbols,
        "mode": mode,
    }
    with open(os.environ["{record_env}"], "w") as handle:
        json.dump(record, handle)

    if mode == "no_output":
        return 0
    dump = argv[argv.index("--dump-hessian") + 1]
    if mode == "asymmetric" and ndim > 1:
        matrix[0][ndim - 1] = 1.0        # H[0][last] set, its mirror left at 0
    if mode == "wrong_atoms":
        symbols = list(reversed(symbols))
    wrote(matrix, symbols, ndim, dump)
    if mode == "truncated":
        text = open(dump).read()
        open(dump, "w").write(text[:len(text) // 2])
    return 0


if __name__ == "__main__":
    sys.exit(main())
'''


def _stub_plugin(tmp_path: Path) -> Path:
    """The stub executable, driven by ``{mode_env}``/``{record_env}``."""
    path = tmp_path / 'orca-mlips-stub'
    path.write_text(
        _STUB.replace('{mode_env}', _MODE_ENV).replace('{record_env}', _RECORD_ENV),
        encoding='utf-8')
    path.chmod(0o755)
    return path


#: The generated MLIP input's stem: ``<job>_mlip`` in the real job, and the
#: name every hand-over file is derived from.
STEM = 'job_mlip'


def _pre_input(tmp_path: Path, *, progext: str, geom: str = 'inhess',
               coords: str = 'inline', solvent: bool = True,
               dump: str = '') -> Path:
    """A generated MLIP input, as ``_mlip_job`` writes it for an OptTS."""
    params = '--device cpu'
    if solvent:
        params += ' --solvent water --solvent-model alpb --xtb-cmd /opt/x/bin/xtb'
    if dump:
        params += f' --dump-hessian {dump}'
    geom_lines = ['%geom']
    if geom == 'inhess':
        geom_lines += ['  inhess read', f'  InHessName "{STEM}_init.hess"']
    geom_lines += ['end']
    if coords == 'inline':
        block = (
            '* xyz 0 1\n'
            'O  0.000000  0.000000  0.000000\n'
            'H  0.757000  0.586000  0.000000\n'
            'H -0.757000  0.586000  0.000000\n'
            '*\n'
        )
    else:
        (tmp_path / 'start.xyz').write_text(
            '3\nstart\nO 0.0 0.0 0.0\nH 0.9 0.6 0.0\nH -0.9 0.6 0.0\n',
            encoding='utf-8')
        block = '* xyzfile 0 1 start.xyz\n'
    path = tmp_path / f'{STEM}.inp'
    path.write_text(
        '! OptTS ExtOpt\n'
        '%pal nprocs 8 end\n'
        '%maxcore 2000\n'
        '%method\n'
        f'  ProgExt "{progext}"\n'
        f'  Ext_Params "{params}"\n'
        'end\n'
        + '\n'.join(geom_lines) + '\n'
        + block,
        encoding='utf-8')
    return path


RECORD = 'record.json'


def _record(tmp_path: Path) -> dict:
    """What the stub saw on its last call."""
    return json.loads((tmp_path / RECORD).read_text(encoding='utf-8'))


def _plan(tmp_path: Path, stage: str = 'before', **kwargs):
    """``plan()`` on a generated OptTS input whose ProgExt is the stub."""
    from delfin.mlp_tools import mlip_hessian

    plugin = _stub_plugin(tmp_path)
    return mlip_hessian.plan(
        _pre_input(tmp_path, progext=str(plugin), **kwargs), stage)


def _run(tmp_path: Path, call, monkeypatch, mode: str = 'ok'):
    """``run()`` against the stub, with the stub's record beside the work."""
    from delfin.mlp_tools import mlip_hessian

    monkeypatch.setenv(_MODE_ENV, mode)
    monkeypatch.setenv(_RECORD_ENV, str(tmp_path / RECORD))
    return mlip_hessian.run(call)


def test_the_call_asks_for_one_hessian_and_no_parallel_server(tmp_path, monkeypatch):
    """The shape the standalone probe (9413941) proved works.

    ``--no-server`` is not a tuning knob: without it every call tries to
    start (or join) a model server on a socket, which is exactly what the
    eight displacement processes did in 9409533.  And one ``--dump-hessian``
    only -- the plugin writes the file named by the last one, so a second
    would make the output name depend on argument order.
    """
    call = _plan(tmp_path, 'before')
    assert call is not None
    output = _run(tmp_path, call, monkeypatch)

    record = _record(tmp_path)
    argv = record['argv']
    assert '--no-server' in argv, argv
    assert argv.count('--no-server') == 1, argv
    assert argv.count('--dump-hessian') == 1, argv
    assert argv[argv.index('--dump-hessian') + 1] == Path(output).name
    assert Path(output).name == f'{STEM}_init.hess'
    assert Path(output).is_file()


def test_the_extinp_is_the_five_line_format_orca_mlips_reads(tmp_path, monkeypatch):
    """Four to six fields; the stub proves the plugin can read what we write."""
    call = _plan(tmp_path, 'before')
    _run(tmp_path, call, monkeypatch)

    entries = _record(tmp_path)['extinp']
    assert len(entries) == 5, entries
    assert entries[0].endswith('.xyz')
    assert int(entries[1]) == 0        # the input's charge
    assert int(entries[2]) == 1        # the input's multiplicity
    # One core and a gradient: a Hessian of the energy needs no forces, and
    # a single process is the point.
    assert int(entries[3]) == 1
    assert int(entries[4]) == 1


def test_the_solvent_correction_is_passed_through_but_the_dump_is_not(
        tmp_path, monkeypatch):
    """orca-mlips sees the same Ext_Params, minus the dump this module owns.

    The MLIP's potential is the ALPB-corrected one, so the Hessian has to be
    of the corrected surface too -- otherwise the DFT step starts from the
    second derivative of a different surface than the geometry came from.
    """
    call = _plan(tmp_path, 'before')
    _run(tmp_path, call, monkeypatch)

    argv = _record(tmp_path)['argv']
    assert '--solvent' in argv
    assert argv[argv.index('--solvent') + 1] == 'water'
    assert '--solvent-model' in argv
    assert argv[argv.index('--solvent-model') + 1] == 'alpb'
    assert '--device' in argv


def test_without_a_solvent_no_solvent_argument_is_invented(tmp_path, monkeypatch):
    call = _plan(tmp_path, 'before', solvent=False)
    _run(tmp_path, call, monkeypatch)
    argv = _record(tmp_path)['argv']
    assert '--solvent' not in argv
    assert '--xtb-cmd' not in argv


def test_before_takes_the_inline_geometry_the_input_carries(tmp_path, monkeypatch):
    """The Hessian is of the START geometry, so it must come from the input."""
    call = _plan(tmp_path, 'before', coords='inline')
    _run(tmp_path, call, monkeypatch)

    record = _record(tmp_path)
    lines = record['xyz_text'].splitlines()
    assert int(lines[0]) == 3
    assert [row.split()[0] for row in lines[2:5]] == ['O', 'H', 'H']
    assert float(lines[2].split()[1]) == 0.0


def test_before_reads_an_xyzfile_geometry_too(tmp_path, monkeypatch):
    """``* xyzfile`` is the other form ORCA's geometry arrives in."""
    call = _plan(tmp_path, 'before', coords='xyzfile')
    _run(tmp_path, call, monkeypatch)

    lines = _record(tmp_path)['xyz_text'].splitlines()
    # The xyzfile's own coordinates, not a copy of nothing: the second H is
    # at -0.9 in start.xyz and at -0.757 in the inline form.
    assert float(lines[4].split()[1]) == -0.9


def test_after_takes_the_geometry_orca_wrote_at_the_end_of_the_mlip_run(
        tmp_path, monkeypatch):
    """ORCA writes ``<base>.xyz`` at the end of an Opt; that is the geometry.

    Reading anything else -- the input's start geometry, say -- would put the
    DFT Hessian at the wrong point, and the saddle search would begin from a
    second derivative of a structure it is not sitting on.  The file has to
    exist first: ``plan()`` refuses an 'after' call without it, which is the
    next test.
    """
    optimised = tmp_path / f'{STEM}.xyz'
    optimised.write_text(
        '3\nCoordinates from ORCA-job job_mlip E -76.4\n'
        'O 0.0 0.0 0.1\nH 0.8 0.5 0.1\nH -0.8 0.5 0.1\n', encoding='utf-8')
    call = _plan(tmp_path, 'after')
    assert call is not None
    output = _run(tmp_path, call, monkeypatch)

    record = _record(tmp_path)
    assert Path(record['xyz']).name == f'{STEM}_hgeom.xyz'
    assert Path(output).name == f'{STEM}_dump.hess'
    assert float(record['xyz_text'].splitlines()[2].split()[3]) == 0.1
    assert output.is_file()


def test_before_and_after_name_different_files(tmp_path):
    """The two calls must never overwrite each other's result."""
    before = _plan(tmp_path, 'before')
    (tmp_path / f'{STEM}.xyz').write_text(
        '3\nopt\nO 0 0 0\nH 0 0 1\nH 0 0 -1\n', encoding='utf-8')
    after = _plan(tmp_path, 'after')
    assert Path(before.output).name == f'{STEM}_init.hess'
    assert Path(after.output).name == f'{STEM}_dump.hess'
    assert Path(before.output) != Path(after.output)


def test_a_pre_input_without_a_read_hessian_is_not_a_saddle_pre_step(tmp_path):
    """A plain Opt has no Hessian to make, so ``plan()`` does nothing at all."""
    assert _plan(tmp_path, 'before', geom='none') is None
    assert _plan(tmp_path, 'after', geom='none') is None


def test_an_old_style_pre_input_s_dump_argument_is_not_doubled(tmp_path):
    """A pre-input written before this change still carries --dump-hessian.

    Its dump names the file the DFT job reads, which is now the *after* call's
    output.  Passing it through as well would hand ``--dump-hessian`` to the
    plugin twice: the second wins, and which one that is depends on argument
    order rather than on anything this module decided.
    """
    call = _plan(tmp_path, 'before', dump=f'{STEM}_mlip_dump.hess')
    assert call is not None
    assert '--dump-hessian' not in call.ext_params
    assert f'{STEM}_mlip_dump.hess' not in call.ext_params


# ---------------------------------------------------------------------------
# a wrong Hessian is refused, not handed to ORCA
# ---------------------------------------------------------------------------
#
# ORCA reads the file ORCA wrote and says nothing about its content: a
# truncated or asymmetric matrix makes the saddle search start from a
# nonsymmetric surface and converge to something that is not a saddle.  The
# probe's real number -- one imaginary mode, -290.86 cm-1 -- exists only
# because the Hessian was right, so being wrong has to be loud.

#: ``(mode, what the error must mention)``.  Every one of these leaves a file
#: behind; the difference is what is in it.
BAD_OUTPUTS = [
    ('no_output', 'hess'),
    ('truncated', 'hessian'),
    ('asymmetric', 'symmetr'),
    ('wrong_atoms', 'atom'),
]


@pytest.mark.parametrize('mode, expected', BAD_OUTPUTS)
def test_a_bad_hessian_stops_before_orca_sees_it(tmp_path, monkeypatch, mode, expected):
    from delfin.mlp_tools import mlip_hessian

    call = _plan(tmp_path, 'before')
    with pytest.raises(mlip_hessian.HessianError) as excinfo:
        _run(tmp_path, call, monkeypatch, mode=mode)
    assert expected in str(excinfo.value).lower(), str(excinfo.value)


def test_an_after_call_without_the_mlip_geometry_is_refused(tmp_path):
    """No <stem>.xyz means the MLIP run did not finish: say so, do not guess.

    Falling back to the input's start geometry here would produce a Hessian
    of a structure the DFT run is not at -- the exact wrong-but-plausible
    result this module exists to prevent.
    """
    from delfin.mlp_tools import mlip_hessian

    with pytest.raises(mlip_hessian.HessianError) as excinfo:
        _plan(tmp_path, 'after')
    assert f'{STEM}.xyz' in str(excinfo.value)


def test_the_file_is_kept_for_debugging_when_the_call_fails(tmp_path, monkeypatch):
    """A failure has to be inspectable: the extinp is what was actually asked."""
    from delfin.mlp_tools import mlip_hessian

    call = _plan(tmp_path, 'before')
    extinp = call.extinp
    geometry = call.staged_geometry
    with pytest.raises(mlip_hessian.HessianError):
        _run(tmp_path, call, monkeypatch, mode='asymmetric')
    # The extinp the plugin was handed, and the geometry it was asked about.
    assert extinp.is_file(), extinp
    assert geometry.is_file(), geometry


def test_a_successful_call_leaves_only_the_hessian_behind(tmp_path, monkeypatch):
    """The probe saw .engrad and .hostnames from the plugin; they are litter."""
    call = _plan(tmp_path, 'before')
    _run(tmp_path, call, monkeypatch)
    workdir = Path(call.workdir)
    leftovers = sorted(p.name for p in workdir.iterdir()
                       if p.name.startswith(f'{STEM}_hgeom'))
    assert leftovers == [], leftovers
    assert (workdir / f'{STEM}_init.hess').is_file()


def test_the_geometry_orca_wrote_is_never_cleaned_up(tmp_path, monkeypatch):
    """``after`` must not delete <pre stem>.xyz: the DFT job reads it.

    This was a real defect during development.  The cleanup was written to
    remove "the geometry if plan() had to create it", and the 'after' stage
    reads <pre stem>.xyz -- which ORCA wrote and the main input's
    ``* xyzfile ... <stem>_mlip.xyz`` line points at.  Removing it on success
    would have handed the DFT run a missing geometry, after everything else
    had worked.
    """
    optimised = tmp_path / f'{STEM}.xyz'
    optimised.write_text(
        '3\nopt\nO 0.0 0.0 0.1\nH 0.8 0.5 0.1\nH -0.8 0.5 0.1\n', encoding='utf-8')
    call = _plan(tmp_path, 'after')
    _run(tmp_path, call, monkeypatch)
    assert optimised.is_file(), 'the MLIP geometry the DFT job reads was deleted'


def test_an_inline_start_geometry_is_cleaned_up_after_the_before_call(
        tmp_path, monkeypatch):
    """The extracted file is this module's own, so it must not stay behind."""
    call = _plan(tmp_path, 'before', coords='inline')
    extracted = Path(call.geometry)
    assert extracted.is_file()
    _run(tmp_path, call, monkeypatch)
    assert not extracted.exists(), extracted


# ---------------------------------------------------------------------------
# a model plugin that hangs must not hold the job until walltime
# ---------------------------------------------------------------------------
#
# The call is one analytic Hessian in one process; a plugin that wedges --
# a socket wait, a torch that never returns -- holds the SLURM job until the
# scheduler kills it, and the job log then says nothing about which step it
# was.  Both tests inject the runner: no model, no clock, no host.


def test_a_hung_plugin_is_a_hessian_error_naming_the_timeout(tmp_path):
    from delfin.mlp_tools import mlip_hessian

    call = _plan(tmp_path, 'before')

    def hung(argv, **kwargs):
        raise subprocess.TimeoutExpired(argv, kwargs.get('timeout'))

    with pytest.raises(mlip_hessian.HessianError) as excinfo:
        mlip_hessian.run(call, runner=hung)
    message = str(excinfo.value)
    assert 'did not finish' in message, message
    assert f'{mlip_hessian.DEFAULT_TIMEOUT_S:.0f} s' in message, message


def test_the_runner_is_always_given_a_finite_timeout(tmp_path):
    """None is what lets a wedged plugin run until the walltime kills the job."""
    from delfin.mlp_tools import mlip_hessian

    call = _plan(tmp_path, 'before')
    seen = {}

    def recording(argv, **kwargs):
        seen.update(kwargs)
        raise subprocess.TimeoutExpired(argv, kwargs.get('timeout'))

    with pytest.raises(mlip_hessian.HessianError):
        mlip_hessian.run(call, runner=recording)
    assert seen.get('timeout') is not None, seen
    assert seen['timeout'] == mlip_hessian.DEFAULT_TIMEOUT_S, seen
    assert 0 < float(seen['timeout']) < 24 * 3600, seen


# ---------------------------------------------------------------------------
# the shell wrapper: the Hessian step runs before ORCA, and stops it
# ---------------------------------------------------------------------------
#
# The real function body out of submit_delfin.sh, run against a fake `orca`
# and a fake `python` on PATH -- the same harness style as
# tests/test_mlip_preopt_submit_path.py, which reads the template for words
# and would pass on a function that is never called.

_WRAPPER = (
    Path(__file__).resolve().parents[1]
    / 'delfin' / 'submit_templates' / 'submit_delfin.sh'
)


def _function(name: str) -> str:
    match = re.search(
        rf'^{re.escape(name)}\(\) \{{\n(.*?)^\}}$',
        _WRAPPER.read_text(encoding='utf-8'),
        re.MULTILINE | re.DOTALL,
    )
    assert match, f'{name}() not found in {_WRAPPER.name}'
    return match.group(0)


SADDLE_PRE = (
    '! OptTS ExtOpt\n%geom\n  inhess read\n'
    '  InHessName "job_mlip_init.hess"\nend\n%pal nprocs 8 end\n'
    '* xyz 0 1\nO 0 0 0\nH 0 0 1\n*\n'
)
PLAIN_PRE = '! Opt ExtOpt\n%pal nprocs 8 end\n* xyz 0 1\nO 0 0 0\nH 0 0 1\n*\n'


def _run_wrapper_pre(tmp_path: Path, *, hessian: str = 'ok',
                     orca: str = 'ok',
                     pre_text: str = SADDLE_PRE) -> subprocess.CompletedProcess:
    """Run ``_run_pre_input_if_any`` with fake ``python`` and ``orca``.

    Both fakes append what they were asked to a log, so the order of the
    three steps is read from the log rather than inferred from the output.
    The fake python stands in for ``python -m delfin.mlp_tools.mlip_hessian
    <stage> <pre_inp>``: it logs the stage, and plays the module's own
    "nothing to do" path (exit 0, no output file) when the pre-input being
    processed carries no ``inhess read``.
    """
    (tmp_path / 'job_mlip.inp').write_text(pre_text, encoding='utf-8')
    fake_bin = tmp_path / 'bin'
    fake_bin.mkdir()

    python_fake = fake_bin / 'python3'
    python_fake.write_text(
        '#!/bin/bash\n'
        # The real call is `python -m delfin.mlp_tools.mlip_hessian <stage>
        # <pre_inp>`: argv is -m / module / stage / pre-input, so the stage is
        # $3.  Reading it from the wrong position would make this harness log
        # the module name twice and "pass" an order test by accident.
        'stage="$3"\n'
        f'echo "hessian:$stage" >> "{tmp_path}/calls.log"\n'
        f'[ "{hessian}" = ok ] || {{ echo "[pre-hess] ERROR: stub"; exit 1; }}\n'
        'exit 0\n', encoding='utf-8')
    python_fake.chmod(0o755)

    orca_fake = fake_bin / 'orca'
    orca_fake.write_text(
        '#!/bin/bash\n'
        f'echo "orca" >> "{tmp_path}/calls.log"\n'
        f'[ "{orca}" = ok ] || exit 1\n'
        'echo "  *** ORCA TERMINATED NORMALLY ***"\n'
        'exit 0\n', encoding='utf-8')
    orca_fake.chmod(0o755)

    script = (
        'set -uo pipefail\n'
        'INP_FILE="job.inp"\n'
        'PRE_INP_FILE="job_mlip.inp"\n'
        'DELFIN_MODE="orca"\n'
        f'PYTHON_BIN="{python_fake}"\n'
        f'export PATH="{fake_bin}:$PATH"\n'
        + _function('_run_pre_input_if_any')
        + '\n_run_pre_input_if_any; rc=$?\necho "RC=$rc"\nexit 0\n'
    )
    return subprocess.run(['bash', '-c', script], cwd=str(tmp_path),
                          capture_output=True, text=True, timeout=120)


def _calls(tmp_path: Path) -> list:
    log = tmp_path / 'calls.log'
    return log.read_text().split() if log.is_file() else []


def test_the_wrapper_runs_the_hessian_steps_around_the_pre_run(tmp_path):
    """before -> ORCA(pre) -> after: the three steps, in that order.

    The 'before' file is what ORCA reads, so it has to exist first, and the
    'after' file is what the main input reads, so it has to exist last.
    """
    result = _run_wrapper_pre(tmp_path)
    assert 'RC=0' in result.stdout, result.stdout + result.stderr
    assert _calls(tmp_path) == ['hessian:before', 'orca', 'hessian:after'], \
        _calls(tmp_path)


def test_a_failing_hessian_step_never_starts_orca(tmp_path):
    """ORCA would abort with 'Hessian file is required as input' -- later."""
    result = _run_wrapper_pre(tmp_path, hessian='fail')
    assert 'RC=1' in result.stdout, result.stdout + result.stderr
    assert 'orca' not in _calls(tmp_path), _calls(tmp_path)
    assert '[pre] ERROR' in result.stdout


def test_a_plain_opt_pre_input_runs_no_hessian_step(tmp_path):
    """A plain Opt has no Hessian to make, so the wrapper does not start Python.

    Whether there is one is decided by the module from the input itself (no
    ``inhess read`` means this is not a saddle pre-step), but starting a
    Python interpreter to be told so costs a torch import per stage.  The
    template greps first; the module's verdict is still the authority for
    anything that does read a Hessian.
    """
    result = _run_wrapper_pre(tmp_path, pre_text=PLAIN_PRE)
    assert 'RC=0' in result.stdout, result.stdout + result.stderr
    assert _calls(tmp_path) == ['orca'], _calls(tmp_path)


def test_the_guard_still_reads_a_one_line_geom_block(tmp_path):
    """The block may be written on one line; the grep must not miss it.

    ``%geom inhess read InHessName "x" end`` is the form the builder can
    write, and skipping the Hessian step on it would send ORCA to an OptTS
    without the file it reads -- the very abort the step exists to prevent.
    """
    pre_text = (
        '! OptTS ExtOpt\n%geom inhess read InHessName "job_mlip_init.hess" end\n'
        '%pal nprocs 8 end\n* xyz 0 1\nO 0 0 0\nH 0 0 1\n*\n'
    )
    result = _run_wrapper_pre(tmp_path, pre_text=pre_text)
    assert 'RC=0' in result.stdout, result.stdout + result.stderr
    assert _calls(tmp_path) == ['hessian:before', 'orca', 'hessian:after'], \
        _calls(tmp_path)


# ---------------------------------------------------------------------------
# local_runner: the same two steps, in process
# ---------------------------------------------------------------------------


def _run_local(tmp_path: Path, monkeypatch, *, hess: str = 'ok',
               orca: str = 'ok'):
    """``local_runner._run_mode('orca')`` with every external call stubbed."""
    from types import SimpleNamespace

    from delfin.dashboard import local_runner
    from delfin.mlp_tools import mlip_hessian

    (tmp_path / 'job_mlip.inp').write_text(
        '! OptTS ExtOpt\n%geom\n  inhess read\n'
        f'  InHessName "job_mlip_init.hess"\nend\n* xyz 0 1\nO 0 0 0\n*\n',
        encoding='utf-8')
    (tmp_path / 'job.inp').write_text('! PBE0 OptTS\n* xyz 0 1\nO 0 0 0\n*\n',
                                      encoding='utf-8')
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv('DELFIN_INP_FILE', 'job.inp')
    monkeypatch.setenv('DELFIN_PRE_INP_FILE', 'job_mlip.inp')
    monkeypatch.setattr(local_runner, '_resolve_orca_bin', lambda: '/opt/orca')

    calls = []
    monkeypatch.setattr(
        'delfin.orca.run_orca',
        lambda inp, out: calls.append(('orca', inp)) or (orca == 'ok'))

    def fake_plan(pre_inp, stage):
        # A stand-in with the two attributes _run_pre_hessian reads for its
        # one-line report.  A bare tuple is what this test's first draft
        # returned, and it crashed the report with AttributeError -- the fake
        # has to have the shape of the real HessianCall, not a convenient one.
        return SimpleNamespace(
            geometry=Path(f'job_mlip_{stage}.xyz'),
            output=Path(f'job_mlip_{stage}.hess'),
            stage=stage)

    def fake_run(call, **kwargs):
        calls.append(('hessian', call.stage))
        if hess != 'ok':
            raise mlip_hessian.HessianError('stub hessian failure')
        return call.output

    monkeypatch.setattr(mlip_hessian, 'plan', fake_plan)
    monkeypatch.setattr(mlip_hessian, 'run', fake_run)
    return local_runner._run_mode('orca'), calls


def test_local_runner_runs_the_hessian_steps_around_the_pre_run(tmp_path, monkeypatch):
    rc, calls = _run_local(tmp_path, monkeypatch)
    assert rc == 0
    # before, the MLIP run, after, and then the main input -- the DFT job
    # starts only because both Hessian steps and the pre-run succeeded.
    assert calls == [('hessian', 'before'), ('orca', 'job_mlip.inp'),
                     ('hessian', 'after'),
                     ('orca', 'job.inp')], calls


def test_local_runner_does_not_start_orca_when_the_hessian_fails(tmp_path, monkeypatch):
    rc, calls = _run_local(tmp_path, monkeypatch, hess='fail')
    assert rc == 1
    assert [kind for kind, _ in calls] == ['hessian'], calls


def test_local_runner_does_not_make_the_after_hessian_when_the_mlip_failed(
        tmp_path, monkeypatch):
    """A failed MLIP run wrote no .xyz, so there is nothing to differentiate."""
    rc, calls = _run_local(tmp_path, monkeypatch, orca='fail')
    assert rc == 1
    assert [kind for kind, _ in calls] == ['hessian', 'orca'], calls


def test_an_unexpected_failure_fails_closed_and_names_itself(monkeypatch):
    """A bug in the module must not become a silent "no Hessian".

    Both call sites catch broadly on purpose: ORCA must never start without
    the file it is about to read, so *any* failure has to become "no".  The
    risk of a bare ``except`` is the opposite -- a ``RuntimeError`` deep in
    the module reported as a one-line string with no type and no place, which
    is a debugging round lost.  The verdict stays closed; the cause has to
    survive it, in the CLI's stderr and in the runner's message alike.
    """
    from types import SimpleNamespace

    from delfin.dashboard import local_runner
    from delfin.mlp_tools import mlip_hessian

    def boom(call, **kwargs):
        raise RuntimeError('an unforeseen bug')

    fake_call = SimpleNamespace(geometry=Path('g.xyz'), output=Path('o.hess'))
    monkeypatch.setattr(mlip_hessian, 'plan', lambda pre_inp, stage: fake_call)
    monkeypatch.setattr(mlip_hessian, 'run', boom)

    assert mlip_hessian.main(['before', 'x_mlip.inp']) == 1
    ok, note = local_runner._run_pre_hessian('x_mlip.inp', 'before')
    assert ok is False, 'a bug in the module must not report success'
    assert 'RuntimeError' in note and 'an unforeseen bug' in note, note
