"""The ORCA builder's "MLIP as method": one ORCA job that runs on a model.

The builder offers a Level choice: ``DFT`` -- a functional, a basis set and the
usual input -- or ``MLIP``, where ORCA drives an orca-mlips plugin through
``! ExtOpt`` and ``%method ProgExt`` for the *whole* job. Energies, gradients,
the Hessian and therefore the geometry and the frequencies all come from the
model, and no DFT calculation happens at all.

That last point is what this module exists to keep straight: an all-MLIP job
produces numbers that look exactly like the DFT ones and are not, so the input
has to be built and the result has to be labelled deliberately.

This module only builds strings and decides what to refuse. It runs nothing,
finds no paths -- the caller resolves ``ProgExt`` with
:func:`delfin.mlp_tools.orca_mlips.resolve_progext` and passes it in -- and
imports no widgets, so the tab can call it and a test can read it.

The job table is measured, not derived. Real ORCA 6.1.1 runs with AIMNet2 on
``--device cpu`` (SLURM 9383659) terminated normally with exactly these
keyword combinations. Two of them are not what one would guess:

* a bare ``Freq`` beside ``ExtOpt`` silently computes NO frequencies; the job
  has to ask for ``NumFreq``;
* ``OptTS`` needs ``Calc_Hess true`` *together with* ``NumHess true`` -- with
  ``Calc_Hess`` alone the job dies inside ``orca_propint``.

GOAT is covered as a whole on the MLIP (``! GOAT ExtOpt`` plus a ``%goat``
block) and is the one job type that produces an *ensemble*: every conformer
energy in it is an MLIP energy, which is why :func:`provenance` says so in
words.  NEB stays absent (too slow on a CPU); :data:`MLIP_JOB_TYPES` is a dict
so a further type can be added without touching a caller.

A job's ``!`` words live in exactly one place, :data:`MLIP_JOB_TYPES`, and
:func:`keyword_line` is the one way to get them as a line: composing the string
anywhere else would let the measured table and the written input drift apart,
and the difference between ``Freq`` and ``NumFreq`` here is the difference
between a job that has frequencies and one that silently has none.
"""
from dataclasses import dataclass
from typing import Optional

from delfin.mlp_tools.mlip_goat import ORCA_MLIPS_MAX_WORKERS
from delfin.mlp_tools.orca_mlips import ext_params_for, goat_block_text

from .mlip_preopt import (
    MlipSolvent,
    element_message,
    mlip_solvent_for,
    uncovered_elements,
)

#: What the builder's Level dropdown offers.
LEVELS = ('DFT', 'MLIP')

#: Builder model label -> the orca-mlips backend that runs it.
#: The label is what the user picks and what :func:`provenance` records; the
#: backend is the command name the plugin is installed under.
MLIP_MODELS = {'AIMNet2': 'aimnet2'}

#: The labels :data:`MLIP_MODELS` offers, for a refusal to name them.
_KNOWN_MODELS = ', '.join(MLIP_MODELS)


@dataclass(frozen=True)
class JobSpec:
    """What one builder job type adds to an all-MLIP input.

    Frozen so the measured table cannot be edited at run time by whoever holds
    a reference to it, and so two equal specs compare equal.

    ``numhess`` means "a saddle search, which must be told to compute and use a
    numerical Hessian" -- a plain ``NumFreq`` job computes one too, but needs
    no ``%geom`` setting.
    """

    keywords: tuple
    numhess: bool = False


#: Builder job type -> its ``!`` words and whether the ``%geom`` block has to
#: carry the Hessian lines.  The words are measured (see the module docstring);
#: :func:`keyword_line` is the only supported way to turn them into a line.
MLIP_JOB_TYPES = {
    'SP': JobSpec(('ExtOpt',)),
    'OPT': JobSpec(('Opt', 'ExtOpt')),
    'FREQ': JobSpec(('NumFreq', 'ExtOpt')),
    'OPT FREQ': JobSpec(('Opt', 'NumFreq', 'ExtOpt')),
    'OPTTS': JobSpec(('OptTS', 'ExtOpt'), numhess=True),
    'OPTTS FREQ': JobSpec(('OptTS', 'NumFreq', 'ExtOpt'), numhess=True),
    'GOAT': JobSpec(('GOAT', 'ExtOpt')),
}

#: The ``%geom`` lines a saddle search needs, in order.  Both are required:
#: ``Calc_Hess`` alone aborts in ``orca_propint`` (measured, SLURM 9383659).
_TS_GEOM_LINES = ('Calc_Hess true', 'NumHess true')


def _normalise(job_type: str) -> str:
    """A builder job type as it is keyed: upper case, single blanks."""
    return ' '.join(str(job_type or '').split()).upper()


def _spec(job_type: str) -> JobSpec:
    """The :class:`JobSpec` of *job_type*.

    Raises:
        ValueError: for a job type this method does not cover, naming the
            ones it does.
    """
    key = _normalise(job_type)
    try:
        return MLIP_JOB_TYPES[key]
    except KeyError:
        allowed = ', '.join(MLIP_JOB_TYPES)
        raise ValueError(
            f'job type {job_type!r} is not covered by MLIP as method; use one '
            f'of {allowed}'
        ) from None


def keyword_line(job_type: str) -> str:
    """The ``!`` line for *job_type*, e.g. ``'! Opt NumFreq ExtOpt'``.

    Raises:
        ValueError: for a job type this method does not cover.
    """
    return '! ' + ' '.join(_spec(job_type).keywords)


def written_keyword_line(text: str) -> str:
    """The ``!`` lines of an input *text*, joined, when they ask for ``ExtOpt``.

    Without ``ExtOpt`` ORCA ignores ``%method ProgExt`` and runs whatever
    method the ``!`` line names, so an input saved at Level MLIP whose line
    the user wrote by hand would be a DFT job recorded as an MLIP one.

    Raises:
        ValueError: when no ``!`` line of *text* carries ``ExtOpt``.
    """
    lines = [line.strip() for line in str(text or '').splitlines()
             if line.lstrip().startswith('!')]
    words = {word.lower() for line in lines for word in line[1:].split()}
    if 'extopt' not in words:
        raise ValueError(
            'the keyword line has no ExtOpt, so ORCA would run the method '
            'it names and not the model. Write the line the Level writes '
            '(e.g. "! Opt ExtOpt") or choose Level DFT.'
        )
    return ' '.join(lines)


def geom_lines(job_type: str) -> list:
    """The extra ``%geom`` body lines *job_type* needs, else ``[]``.

    The caller owns its ``%geom`` block (it may carry constraints or a
    ``Calc_Hess`` of its own) and merges these in.
    """
    return list(_TS_GEOM_LINES) if _spec(job_type).numhess else []


def method_block(progext: str, ext_params: str) -> str:
    """The ``%method`` block that puts the job on an orca-mlips plugin.

    ``ProgExt`` must be absolute.  ORCA starts it as a child of its own
    working process, and a bare name would have to be found on a ``PATH``
    that is the compute node's, not the one DELFIN resolved it from -- a job
    that then fails, or worse runs another build.  ``ext_params`` is inserted
    verbatim (it is one shell-style argument string, see
    :func:`delfin.mlp_tools.orca_mlips.ext_params_for`).

    Raises:
        ValueError: when *progext* is not an absolute path.
    """
    path = str(progext or '').strip()
    if not path.startswith('/') or path == '/':
        raise ValueError(
            f'ProgExt must be an absolute path to the orca-mlips command, not '
            f'{progext!r}: ORCA starts it from its own working directory, so a '
            f'bare name depends on the compute node\'s PATH. Resolve it with '
            f'delfin.mlp_tools.orca_mlips.resolve_progext and pass that in.'
        )
    params = ' '.join(str(ext_params or '').split())
    return (
        '%method\n'
        f'  ProgExt "{path}"\n'
        f'  Ext_Params "{params}"\n'
        'end'
    )


#: The orca-mlips worker cap the builder plans with: the CPU cap, 8.
#: The builder submits a ``--device cpu`` job (it has no GPU of its own), so
#: the cap is the plugin's fixed
#: :data:`~delfin.mlp_tools.mlip_goat.ORCA_MLIPS_MAX_WORKERS` and not a
#: measurement of a GPU the login node may or may not have.
MLIP_CPU_WORKER_CAP = ORCA_MLIPS_MAX_WORKERS


def goat_workers(nprocs: int, cap: int = MLIP_CPU_WORKER_CAP) -> int:
    """The GOAT worker count an all-MLIP job at ``%pal nprocs nprocs`` plans.

    One GOAT worker is one orca-mlips model process, so the number of workers
    is the number of cores the job may use -- measured, 40 workers ran a card
    out of memory while 8 finished (:func:`delfin.mlp_tools.mlip_goat.plan_goat`,
    docs/MLIP_GOAT_GPU.md:306).  PAL is what the user asked for, truncated to
    *cap*.

    ORCA's rule for the value is a positive multiple of 4 ("give any number
    multiple of 4 (number of temperatures)", manual Table 4.9), and
    ``normalize_goat_options`` refuses anything else, so a PAL below 4 becomes
    4 rather than an ``nworkers`` ORCA would reject.  That is one worker per
    temperature and the smallest request GOAT accepts; it costs nothing on a
    PAL-1 job, because the workers run one at a time.

    *cap* is a parameter so that the caller -- never the machine -- decides
    it: the builder passes its CPU cap, and the pure tests pass their own.

    Raises:
        ValueError: when *nprocs* is not a number.
    """
    try:
        asked = int(nprocs)
    except (TypeError, ValueError):
        raise ValueError(
            f'nprocs {nprocs!r} is not a number of cores') from None
    workers = min(max(asked, 0), int(cap))
    return max(4, workers - workers % 4)


def goat_plan(nprocs: int, cap: int = MLIP_CPU_WORKER_CAP) -> tuple:
    """``(nprocs, workers)`` written for an all-MLIP GOAT at PAL *nprocs*.

    The two are one number, as on the CONTROL path: ``plan_goat`` returns
    ``nprocs == nworkers`` for orca-mlips, because ``%pal nprocs 40`` over 8
    workers did not finish in 25 min while ``nprocs 8`` finished in 9.5 min
    (docs/MLIP_GOAT_GPU.md:306).
    """
    workers = goat_workers(nprocs, cap)
    return workers, workers


def goat_block(nprocs: int, cap: int = MLIP_CPU_WORKER_CAP) -> str:
    """The ``%goat`` block for an all-MLIP GOAT, with its planned workers.

    The worker count is :func:`goat_workers`, the ``%pal nprocs`` the same --
    :func:`goat_plan` gives both.  The block's text is
    :func:`delfin.mlp_tools.orca_mlips.goat_block_text`, the same writer the
    CONTROL-workflow GOAT input uses -- not a second block builder.

    Returns:
        The block, ending in ``end``; never empty -- GOAT's own default worker
        count is not this module's choice to make silently.
    """
    return goat_block_text({'nworkers': goat_workers(nprocs, cap)})


@dataclass(frozen=True)
class MethodCheck:
    """Whether an all-MLIP job can be built, and what to say about it.

    ``ok`` is false exactly when ``errors`` is non-empty; every refusal is
    also an error text, so a caller can show the list and disable the button
    from one field.  ``warnings`` never block.
    """

    ok: bool
    errors: tuple
    warnings: tuple


#: Multiplicities above this are not something AIMNet2's closed-shell training
#: set prepares it for; the job still runs, but the user is told.
_CLOSED_SHELL = 1


def _open_shell_warning(mult: Optional[int], model_label: str) -> Optional[str]:
    """What to say about a multiplicity above one on *model_label*, or None."""
    if mult is None or mult <= _CLOSED_SHELL:
        return None
    return (
        f'open shell (multiplicity {mult}): {model_label} is trained mostly on '
        f'closed-shell molecules, so its energy and gradients for this system '
        f'are an extrapolation. The thermochemistry of a FREQ job is an MLIP '
        f'one either way.'
    )


def check_method(model_label: str, job_type: str, elements,
                 charge: Optional[int], mult: Optional[int]) -> MethodCheck:
    """Whether *job_type* can run on *model_label* for these *elements*.

    Refused when the model does not cover an element in the molecule (an
    all-MLIP job cannot compute anything for such a system -- there is no
    second method behind it), when no geometry was read at all, and when the job
    type is not covered.  An open shell is only a warning: the user may know
    their system is fine, and the job still runs.

    Args:
        model_label: a key of :data:`MLIP_MODELS`.
        job_type: a key of :data:`MLIP_JOB_TYPES`.
        elements: the molecule's element symbols, any case.  Empty or ``None``
            is an error: with no geometry the element coverage is unknown, and
            letting that through would mean claiming a check that did not
            happen.
        charge: accepted for the caller's convenience only.  It is neither
            checked nor recorded: orca-mlips has no ``--charge`` option, so this
            module has nothing to put it in.
        mult: the multiplicity the user set.
    """
    errors: list = []
    warnings: list = []

    backend = _model_backend(model_label)
    if backend is None:
        errors.append(
            f'model {model_label!r} is not one the builder knows; use one of '
            f'{_KNOWN_MODELS}'
        )

    try:
        _spec(job_type)
    except ValueError as exc:
        errors.append(str(exc))

    given = [str(e).strip() for e in (elements or []) if str(e).strip()]
    if not given:
        errors.append(
            'no geometry read, so the element coverage cannot be checked: draw '
            'or paste a structure first'
        )

    if backend is not None and given:
        uncovered = uncovered_elements(given, backend)
        if uncovered:
            errors.append(
                element_message(backend, uncovered, whole_job=True))

    if backend is not None:
        text = _open_shell_warning(mult, model_label)
        if text:
            warnings.append(text)

    return MethodCheck(
        ok=not errors, errors=tuple(errors), warnings=tuple(warnings))


def _model_backend(model_label: str) -> Optional[str]:
    """The orca-mlips backend behind a builder model label, or None."""
    return MLIP_MODELS.get(str(model_label or '').strip())


def _backend_or_raise(model_label: str) -> str:
    """The backend for *model_label*, refusing an unknown label.

    Raises:
        ValueError: when the label is not in :data:`MLIP_MODELS`.
    """
    backend = _model_backend(model_label)
    if backend is None:
        raise ValueError(
            f'model {model_label!r} is not one the builder knows; '
            f'{_KNOWN_MODELS}'
        )
    return backend


def solvent_params(orca_solvent: Optional[str],
                   xtb_cmd: Optional[str]) -> MlipSolvent:
    """The ALPB solvent the whole MLIP job runs with.

    ALPB is xtb's model and orca-mlips drives xtb for it, so a solvent needs
    an xtb.  ``None`` (no solvent named) is the gas phase and costs nothing;
    a named solvent without xtb also becomes the gas phase, with a warning
    -- the job still runs, it just runs without solvent, and every energy in
    it is then a gas-phase one.  A liquid ALPB lacks runs as its stand-in and
    says so.

    The warnings are worded for a job that is *entirely* MLIP: nothing else
    keeps the solvent.  Reuses :func:`delfin.dashboard.mlip_preopt.mlip_solvent_for`.
    """
    return mlip_solvent_for(orca_solvent, xtb_cmd, whole_job=True)


def ext_params(model_label: str, solvent_info: MlipSolvent,
               xtb_cmd: Optional[str], device: str = 'cpu') -> str:
    """The ``Ext_Params`` string for *model_label* at *device*.

    Only ``--device`` and, when the plan has one, ``--solvent``/``--solvent-model``
    (plus ``--xtb-cmd``) are set: the command itself already is the backend,
    so ``--backend`` would be refused by the plugin.  Delegates to
    :func:`delfin.mlp_tools.orca_mlips.ext_params_for` and adds no option of
    its own.

    Raises:
        ValueError: for an unknown model label.
    """
    backend = _backend_or_raise(model_label)
    return ext_params_for(
        backend, device=device, solvent=solvent_info.alpb, xtb_cmd=xtb_cmd)


def _solvent_record(solvent_info: MlipSolvent) -> dict:
    """The solvent part of a provenance record."""
    if solvent_info.alpb:
        ran = f'ALPB({solvent_info.alpb})'
    elif solvent_info.xtb_missing:
        ran = f'gas phase: xtb was not found, ALPB({solvent_info.wanted}) needs it'
    elif solvent_info.orca_solvent:
        ran = ('gas phase: ALPB has no equivalent for '
               f'{solvent_info.orca_solvent}')
    else:
        ran = 'gas phase: no solvent was named'
    return {
        'orca': solvent_info.orca_solvent,
        'model': 'ALPB (xTB)' if solvent_info.alpb else 'none',
        'xtb_solvent': solvent_info.alpb,
        'xtb_used': bool(solvent_info.alpb) and not solvent_info.xtb_missing,
        'xtb_solvent_wanted': solvent_info.wanted,
        'stand_in': solvent_info.stand_in,
        'ran': ran,
        'warnings': list(solvent_info.warnings),
    }


def _note(model_label: str, job_type: str, solvent_info: MlipSolvent) -> str:
    """What the record has to say about the numbers this job produces."""
    text = (
        f'The energy ORCA reports in the SCF slot is an electronic MLIP energy '
        f'of {model_label} (Eh), not DFT and not a free energy.'
    )
    try:
        wants_freq = 'NumFreq' in _spec(job_type).keywords
    except ValueError:
        wants_freq = False
    if wants_freq:
        text += (
            ' The thermochemistry ORCA prints here (298.15 K and 1 atm unless '
            'the input changed them, with the quasi-RRHO entropy treatment '
            'ORCA uses by default) rests on the MLIP Hessian, so it is an MLIP '
            'thermochemistry and never to be reported as a DFT one.'
        )
    if not solvent_info.alpb:
        text += f' Solvation: {_solvent_record(solvent_info)["ran"]}.'
    if _normalise(job_type) == 'GOAT':
        text += (
            f' This is a GOAT conformer search on {model_label}: the conformer '
            f'ranking is the MLIP\'s and every ensemble energy ORCA prints is '
            f'an MLIP energy of the model (Eh; the ensemble table\'s relative '
            f'values in kcal/mol, when ORCA prints them), not DFT. Any DFT '
            f're-ranking of the conformers is a separate step the user starts '
            f'himself; this job does not run one.'
        )
    return text


def provenance(model_label: str, job_type: str, progext: str, version,
               device: str, solvent_info: MlipSolvent,
               licence: Optional[dict] = None,
               xtb_cmd: Optional[str] = None) -> dict:
    """A JSON-able record of what an all-MLIP job was built with and means.

    Written beside the calculation, because the ``.out`` cannot say it: an
    MLIP energy sits where a DFT energy would and looks the same.  Every
    value is one the caller passed or this module built, so the record
    describes the job that was written, not the defaults it was meant to
    have.  ``version`` and ``licence`` are the caller's business -- the
    weights are identified by the checkpoint the installed package reports
    (:func:`delfin.mlp_tools.orca_mlips.mlips_weight_licence`) and this
    module does not read it.

    ``ext_params`` is the string actually written, ``--xtb-cmd`` included, so
    the record can rebuild the input rather than nearly rebuild it; the path
    itself is also kept on its own in ``xtb_cmd``, because an ALPB job that
    loses its xtb is a different calculation.

    Raises:
        ValueError: for an unknown model label or job type.
    """
    spec = _spec(job_type)
    return {
        'method': 'MLIP',
        'model': model_label,
        'backend': _backend_or_raise(model_label),
        'orca_mlips_version': version,
        'progext': progext,
        'device': device,
        'job_type': _normalise(job_type),
        'keyword_line': keyword_line(job_type),
        'geom_lines': list(geom_lines(job_type)),
        'numhess': spec.numhess,
        'ext_params': ext_params(model_label, solvent_info, xtb_cmd, device),
        'xtb_cmd': xtb_cmd if solvent_info.alpb else None,
        'solvent': _solvent_record(solvent_info),
        'licence': licence,
        'note': _note(model_label, job_type, solvent_info),
    }
