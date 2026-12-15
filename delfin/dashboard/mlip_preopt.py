"""MLIP pre-optimisation for the ORCA builder: strings in, strings out.

The user writes an ordinary ORCA input in the builder's INP field and ticks
"MLIP pre-optimisation".  This module reads that *final text* -- not the
dropdowns -- and writes TWO inputs: an MLIP optimisation through ORCA's
``ExtOpt`` (manual 4.1.10, "Optimizing with External Methods"), and the
user's own job reading the geometry the first one produced.  They are two
ORCA runs in one queue job, the first one followed by the second, not two
jobs inside one input.

Why not one input with ``$new_job``.  Measured with ORCA 6.1.1 on the
cluster (SLURM 9322606, 9322613, 9323106):

* With ``$new_job``, ORCA carries ``%method ProgExt`` over into the second
  job.  The DFT job -- ``! r2SCAN-3c Opt CPCM(water)``, no ExtOpt anywhere --
  called orca-mlips again and reported the *MLIP* energy.  Blanking it
  (``ProgExt ""``) is refused at the input check with ``File "" not found``.
* A separate ORCA run has none of that: the second input never mentions
  ProgExt, ExtOpt or orca-mlips, so the reported file ``<basename>.out``
  holds the DFT run and nothing else.

The hand-over is two files ORCA itself writes:

* ``<basename>_mlip.xyz`` -- ORCA writes ``<base>.xyz`` at the end of an
  Opt, and the MLIP run's base is ``<basename>_mlip``.  The user's job reads
  it with ``* xyzfile <charge> <mult> <basename>_mlip.xyz``.
* for a saddle search, ``<basename>_mlip_init.hess`` -- the Hessian the
  model computed at the starting geometry, before ORCA starts.  ORCA's
  OptTS reads it through ``%geom inhess read``; without it ORCA aborts with
  "Hessian file is required as input".  ORCA is *not* asked for a numerical
  Hessian: that is 3N displacement gradients, and under ``%pal nprocs`` they
  each start their own model server (SLURM 9409533, OOM-killed 88 times).
* for a saddle search, ``<basename>_mlip_dump.hess`` -- the same analytic
  Hessian, computed again at the geometry the MLIP optimisation ended on,
  which is what the user's own ``%geom inhess read`` asks for.

Nothing here touches a widget, a file or a path lookup: the ProgExt and xtb
paths arrive as arguments, so the caller decides where the tools live and
the tests can pass placeholders.  What comes out is text the caller writes
into the job directory -- this module never writes a file and cannot check
that one exists.

Charge and multiplicity in the user's job are rewritten together with the
coordinate block it rewrites them for: one ``*`` block, one charge, one
multiplicity.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Optional, Sequence

from delfin.dashboard import solvents
from delfin.common.staged_paths import is_staged, unmap_staged
from delfin.mlp_tools import registry
from delfin.mlp_tools.orca_mlips import ext_params_for

__all__ = [
    'GEOMETRY_KINDS', 'ISSUE_METALS', 'FinalInput', 'PreoptInputs',
    'MlipSolvent', 'Verdict', 'alpb_stand_in', 'build_inputs', 'check',
    'element_message', 'mlip_solvent', 'mlip_solvent_for', 'preview_text',
    'provenance', 'read_final_input', 'uncovered_elements', 'xtb_solvent',
]

#: Where the uncovered-metal limitation is tracked, quoted in the reason a
#: metal complex is refused rather than implemented twice here.
ISSUE_METALS = 'https://github.com/ComPlat/DELFIN/issues/1143'

#: Job kind -> the MLIP job's simple keywords, verbatim, ExtOpt added by the
#: writer.  This is the dispatch table the second step extends: the keys are
#: job kinds, so ``neb``, ``neb-ts``, ``goat`` and ``solvator`` are new rows
#: here and a branch in the placement of their keywords elsewhere -- NEB and
#: GOAT read further blocks (``%neb``, ``%goat``) and return a structure
#: rather than a geometry file, so each will need its own writer beside this
#: one rather than only a row.
#:
#: No ``Freq`` on the saddle row: a frequency is a property of the DFT run,
#: and asking the MLIP job for one put a second Hessian where the point is
#: that the model already made the only ones this job reads.  The saddle
#: search's initial Hessian comes from :mod:`delfin.mlp_tools.mlip_hessian`
#: and reaches ORCA through ``%geom inhess read`` -- never from ORCA's own
#: numerical ``Calc_Hess``/``NumHess``, which is 3N displacement gradients and
#: a model server per displacement under ``%pal nprocs`` (9409533).
GEOMETRY_KINDS: dict[str, tuple[str, ...]] = {
    'opt': ('Opt',),
    'optts': ('OptTS',),
}

#: ``!`` tokens that mean an optimisation, by kind.  Case-insensitive.
_OPT_KINDS: dict[str, str] = {
    'opt': 'opt',
    'tightopt': 'opt',
    'looseopt': 'opt',
    'verytightopt': 'opt',
    'normalopt': 'opt',
    'copt': 'opt',
    'zopt': 'opt',
    'optts': 'optts',
}

#: ORCA spellings xtb does not know, mapped to the xtb ALPB name.  The xtb
#: names themselves, and the long names in ``solvents.SOLVENTS[...]['label']``,
#: are matched directly -- this table is only what neither covers.
_ORCA_SOLVENT_ALIASES: dict[str, str] = {
    'dcm': 'ch2cl2',
    'methylenechloride': 'ch2cl2',
    'chloroform': 'chcl3',
    'dimethylsulfoxide': 'dmso',
    'nndimethylformamide': 'dmf',
    'tetrahydrofurane': 'thf',
    'tetrahydrofuran': 'thf',
    'diethylether': 'ether',
    'diethylethercomplexant': 'ether',
    'ethylacetatecomplexant': 'ethylacetate',
    'carbon disulfide': 'cs2',
    'carbondisulfide': 'cs2',
    'dimethylformamide': 'dmf',
    'furane': 'furane',
}

#: ORCA liquids ALPB has no parameters for, run with a similar liquid
#: ALPB does have.  Unlike the table above these change the liquid, not
#: only its spelling, so every use is reported: a warning in the builder
#: and an entry in the provenance.  Values: (the liquid, the xtb stand-in).
_ALPB_STAND_INS: dict[str, tuple[str, str]] = {
    'dce': ('1,2-dichloroethane', 'ch2cl2'),
    'dichloroethane': ('1,2-dichloroethane', 'ch2cl2'),
    '1,2-dichloroethane': ('1,2-dichloroethane', 'ch2cl2'),
    'ethylenedichloride': ('1,2-dichloroethane', 'ch2cl2'),
}

#: A coordinate specifier line, the moment ORCA's geometry input starts.
_COORD_LINE_RE = re.compile(r'^\s*\*\s*(xyzfile|xyz)\b', re.IGNORECASE)
#: ``%block-end`` keywords whose body this parser has to understand.
_BLOCK_RE = re.compile(r'^%(\w+)\b')
_SOLVENT_KEYWORD_RE = re.compile(r'^(CPCM|SMD)\s*\(([^()]*)\)$', re.IGNORECASE)
_SMD_TRUE_RE = re.compile(r'^smd\s+true\b', re.IGNORECASE)
_SMD_SOLVENT_RE = re.compile(r'^SMDsolvent\s+"?([^"]+?)"?$', re.IGNORECASE)


@dataclass(frozen=True)
class FinalInput:
    """What the builder's final INP text says, as far as this module reads it.

    Every field is something the two inputs are built from, and nothing
    else in the user's text is interpreted -- the rest is copied through.
    """

    #: 'opt' | 'optts', or None when the ``!`` lines hold no geometry step.
    kind: Optional[str]
    #: Every ``!`` line's tokens, in order, with the ``!`` dropped.
    keywords: tuple[str, ...]
    #: Charge from the ``*`` line, None when there was no ``*`` line.
    charge: Optional[int]
    mult: Optional[int]
    #: The coordinate specifier line exactly as written.
    coord_line: str
    #: The file named by ``* xyzfile``, else None.
    coord_file: Optional[str]
    #: The whole ``* xyz ... *`` block as written, else None.
    inline_coords: Optional[str]
    #: 'CPCM' | 'SMD' | None.
    solvation: Optional[str]
    #: The liquid's name as ORCA was given it, else None.
    orca_solvent: Optional[str]


@dataclass(frozen=True)
class PreoptInputs:
    """The two files an MLIP pre-optimised job consists of.

    Each name is what the caller writes into the job directory and what the
    next file refers to, so the three are one decision rather than three:
    the MLIP input's base is the geometry file the user's input reads, and
    the dumped Hessian has the name the user's ``%geom`` asks for.

    The MLIP run goes first.  When it succeeds ORCA has written
    :attr:`geometry_file` (and, for a saddle search,
    :attr:`hessian_file`), and only then does :attr:`dft_name` -- which
    reads that geometry -- make sense to start.
    """

    #: The MLIP input's file name, e.g. ``job_mlip.inp``.
    mlip_name: str
    #: The MLIP input as text.
    mlip_text: str
    #: The user's own input, e.g. ``job.inp`` -- the one whose ``.out`` is
    #: the calculation that gets reported.
    dft_name: str
    #: The user's input as text, reading the MLIP geometry.
    dft_text: str
    #: The geometry file the MLIP run writes and the DFT run reads.
    geometry_file: str
    #: The Hessian dumped at the MLIP-optimised geometry (what the DFT job
    #: reads), or None when the job is not a saddle search.
    hessian_file: Optional[str]
    #: The Hessian at the START geometry, made before ORCA starts and read by
    #: the MLIP job's own ``%geom inhess read``, or None for a plain Opt.
    #: Declared last, and with a default, so a caller that built the tuple
    #: positionally before this field existed keeps working.
    init_hessian_file: Optional[str] = None


@dataclass
class _Scanned:
    """A first pass over the text: line indices and the ``%base``-like facts."""

    lines: list
    keywords: list
    coord_index: Optional[int]
    coord_line: str
    charge: Optional[int]
    mult: Optional[int]
    coord_file: Optional[str]
    inline_end: Optional[int]
    block_names: list


def _coord_numbers(rest: str) -> tuple[Optional[int], Optional[int]]:
    """Charge and multiplicity from the text after the coordinate specifier."""
    parts = rest.split()
    try:
        return int(parts[0]), int(parts[1])
    except (IndexError, ValueError):
        return None, None


def _scan(lines: Sequence[str]) -> _Scanned:
    """First pass: keyword line, coordinate block, and the ``%`` blocks seen."""
    keywords: list = []
    block_names: list = []
    coord_index = None
    coord_line = ''
    charge = mult = None
    coord_file: Optional[str] = None
    inline_end: Optional[int] = None

    for index, raw in enumerate(lines):
        text = raw.strip()
        if not text:
            continue
        if text.startswith('(') or text.startswith('#'):
            continue          # ORCA comments, and not ours to rewrite
        if text.startswith('!'):
            keywords.extend(word for word in text.lstrip('!').split())
            continue
        if text.startswith('$'):
            continue          # $new_job, %base in $ form, print directives
        match = _BLOCK_RE.match(text)
        if match:
            block_names.append(match.group(1).lower())
            continue
        match = _COORD_LINE_RE.match(raw)
        if match is not None and coord_index is None:
            coord_index = index
            coord_line = raw.rstrip()
            charge, mult = _coord_numbers(raw[match.end():])
            if match.group(1).lower() == 'xyzfile':
                rest = raw[match.end():].split()
                if len(rest) >= 3:
                    coord_file = rest[2].strip('"\'')
            else:
                for later in range(index + 1, len(lines)):
                    if lines[later].strip() == '*':
                        inline_end = later
                        break

    return _Scanned(
        lines=list(lines), keywords=keywords, coord_index=coord_index,
        coord_line=coord_line, charge=charge, mult=mult,
        coord_file=coord_file, inline_end=inline_end, block_names=block_names,
    )


def _solvent_from_keywords(keywords: Sequence[str]) -> tuple[Optional[str], Optional[str]]:
    """``(model, orca_name)`` from a ``CPCM(x)``/``SMD(x)`` keyword."""
    for token in keywords:
        match = _SOLVENT_KEYWORD_RE.match(token)
        if match is not None:
            name = match.group(2).strip().strip('"\'')
            if name:
                return match.group(1).upper(), name
    return None, None


def _solvent_from_cpcm_block(lines: Sequence[str]) -> tuple[Optional[str], Optional[str]]:
    """``(model, orca_name)`` from a ``%cpcm ... smd true ... end`` block."""
    model: Optional[str] = None
    name: Optional[str] = None
    inside = False
    for raw in lines:
        text = raw.strip()
        if not inside:
            inside = text.lower().startswith('%cpcm')
            continue
        if text.lower() == 'end':
            inside = False
            continue
        if _SMD_TRUE_RE.match(text):
            model = 'SMD'
            continue
        match = _SMD_SOLVENT_RE.match(text)
        if match is not None:
            name = match.group(1).strip()
    if model and not name:
        # smd true without SMDsolvent: ORCA then takes the solvent from
        # whatever else names one, and if nothing does there is no liquid.
        return None, None
    return model, name


def read_final_input(text: str) -> FinalInput:
    """Read the builder's final INP text.

    Only what the two inputs are built from is interpreted: the ``!``
    lines, the coordinate specifier, and the solvation.  Everything else in
    the text is copied through untouched by :func:`build_inputs`.
    """
    lines = (text or '').replace('\r\n', '\n').replace('\r', '\n').split('\n')
    found = _scan(lines)

    kind: Optional[str] = None
    for token in found.keywords:
        name = _OPT_KINDS.get(token.strip().lower())
        if name == 'optts':
            kind = 'optts'          # OptTS wins over any Opt spelling
            break
        if name is not None and kind is None:
            kind = 'opt'

    model, name = _solvent_from_keywords(found.keywords)
    if model is None:
        model, name = _solvent_from_cpcm_block(lines)

    inline = None
    if found.coord_index is not None and found.inline_end is not None:
        inline = '\n'.join(lines[found.coord_index:found.inline_end + 1])

    return FinalInput(
        kind=kind,
        keywords=tuple(found.keywords),
        charge=found.charge,
        mult=found.mult,
        coord_line=found.coord_line,
        coord_file=found.coord_file,
        inline_coords=inline,
        solvation=model,
        orca_solvent=name,
    )


#: Solvent name -> xtb ALPB name, built from the one table the dashboard
#: already shows the user (``solvents.SOLVENTS``: keys are xtb's names, the
#: labels are the long names a chemist writes).
_SOLVENT_INDEX: dict[str, str] = {}


def _index_solvents() -> dict[str, str]:
    """Map every name :mod:`delfin.dashboard.solvents` knows onto the xtb one."""
    if not _SOLVENT_INDEX:
        for xtb_name, entry in solvents.SOLVENTS.items():
            _SOLVENT_INDEX.setdefault(xtb_name.strip().lower(), xtb_name)
            label = str(entry.get('label') or '').strip().lower()
            if label:
                _SOLVENT_INDEX.setdefault(label, xtb_name)
        for orca_name, xtb_name in _ORCA_SOLVENT_ALIASES.items():
            _SOLVENT_INDEX.setdefault(orca_name.strip().lower(), xtb_name)
        for orca_name, (_liquid, xtb_name) in _ALPB_STAND_INS.items():
            _SOLVENT_INDEX.setdefault(orca_name.strip().lower(), xtb_name)
    return _SOLVENT_INDEX


def alpb_stand_in(orca_name: Optional[str]) -> Optional[tuple[str, str]]:
    """``(liquid, xtb name)`` when ALPB runs *orca_name* as another liquid, else None.

    None for every name ALPB has itself, in whatever spelling, and for names
    it has nothing for at all (those run without solvent, see
    :func:`xtb_solvent`).
    """
    squashed = _squash(orca_name or '')
    if not squashed:
        return None
    for name, pair in _ALPB_STAND_INS.items():
        if _squash(name) == squashed:
            return pair
    return None


def _xtb_label(xtb_name: str) -> str:
    """How the builder names an xtb liquid: ``CH2Cl2``, ``water``."""
    return {'ch2cl2': 'CH2Cl2', 'chcl3': 'CHCl3', 'cs2': 'CS2'}.get(
        xtb_name, xtb_name)


def _xtb_usable(xtb_cmd: Optional[str]) -> bool:
    """Whether *xtb_cmd* names a program, not nothing or the string 'none'."""
    return bool(xtb_cmd) and str(xtb_cmd).strip().lower() != 'none'


@dataclass(frozen=True)
class MlipSolvent:
    """Which solvent the MLIP step runs with, and what the user must be told.

    ``alpb`` is what the MLIP job gets as ``--solvent`` (None: gas phase).
    ``wanted`` is what ALPB would run with if xtb were there.  ``warnings``
    are the texts the builder shows and the provenance records.
    """

    orca_solvent: Optional[str]
    wanted: Optional[str]
    alpb: Optional[str]
    stand_in: Optional[str]
    xtb_missing: bool
    warnings: tuple


def mlip_solvent(parsed: 'FinalInput', xtb_cmd: Optional[str] = None,
                 *, xtb_known: bool = True) -> MlipSolvent:
    """The MLIP step's solvent for *parsed*, with *xtb_cmd* as the xtb found.

    ``xtb_known=False`` means nobody has looked for xtb yet: the solvent is
    then planned as if xtb were there and no warning about it is given.
    Without xtb the MLIP step runs in the gas phase rather than being
    refused: the DFT job keeps its solvent either way, and the MLIP geometry
    is only a starting point.
    """
    return mlip_solvent_for(
        parsed.orca_solvent, xtb_cmd, xtb_known=xtb_known,
        solvation=parsed.solvation,
    )


def mlip_solvent_for(orca_solvent: Optional[str],
                     xtb_cmd: Optional[str] = None, *, xtb_known: bool = True,
                     solvation: Optional[str] = None,
                     whole_job: bool = False) -> MlipSolvent:
    """The MLIP solvent for one ORCA solvent name, with *xtb_cmd* as the xtb found.

    The name-based form of :func:`mlip_solvent`, for a caller that holds a
    solvent name but no parsed input: a job that runs *entirely* on the MLIP
    (`!ExtOpt` with a `%method ProgExt`) has no DFT part left, so its
    warnings must not promise that "the DFT job keeps" the solvent.
    ``whole_job=True`` words them for that case and changes nothing else;
    ``solvation`` is only read to spell the ORCA solvent in a warning.
    """
    orca = orca_solvent or None
    wanted = xtb_solvent(orca) if orca else None
    warnings: list = []
    stand_in_text = None
    dft = f'{solvation}({orca})' if solvation and orca else orca
    if orca and wanted is None:
        if whole_job:
            warnings.append(
                f'ORCA solvent {orca!r} has no xtb ALPB equivalent, so the '
                f'MLIP job runs without solvent. Every energy and gradient '
                f'in it is then from the gas phase.'
            )
        else:
            warnings.append(
                f'ORCA solvent {orca!r} has no xtb ALPB equivalent, so the MLIP '
                f'part runs without solvent while the DFT job keeps {dft}. The '
                f'geometry is then from the gas phase.'
            )
    missing = bool(wanted) and xtb_known and not _xtb_usable(xtb_cmd)
    # A stand-in only where ALPB actually runs: in the gas phase there is
    # no liquid to substitute.
    pair = alpb_stand_in(orca) if wanted and not missing else None
    if pair:
        liquid, xtb_name = pair
        stand_in_text = (
            f'ALPB has no {orca} ({liquid}); the MLIP runs with '
            f'{_xtb_label(xtb_name)} as an approximation.'
        )
        if not whole_job:
            stand_in_text = f'{stand_in_text} The DFT job keeps {dft}.'
        warnings.append(stand_in_text)
    if missing:
        if whole_job:
            warnings.append(
                f'xtb not found: solvent {orca} needs ALPB('
                f'{_xtb_label(wanted)}) from xtb, so the MLIP job runs in the '
                f'GAS PHASE. To run the MLIP in solvent: Settings \u2192 '
                f'qm_tools \u2192 install xtb, then choose the MLIP level again.'
            )
        else:
            warnings.append(
                f'xtb not found: the input\'s solvent {orca} needs ALPB('
                f'{_xtb_label(wanted)}) from xtb, so the MLIP pre-optimisation '
                f'runs in the GAS PHASE. The DFT job keeps {dft}. To run the MLIP '
                f'in solvent: Settings \u2192 qm_tools \u2192 install xtb, then '
                f'tick the box again.'
            )
    return MlipSolvent(
        orca_solvent=orca, wanted=wanted,
        alpb=None if missing else wanted,
        stand_in=stand_in_text, xtb_missing=missing,
        warnings=tuple(warnings),
    )


def _squash(name: str) -> str:
    """A solvent name with everything but letters and digits removed."""
    return ''.join(ch for ch in str(name or '').lower() if ch.isalnum())


def xtb_solvent(orca_name: Optional[str]) -> Optional[str]:
    """The xtb ALPB name for an ORCA solvent name, or None if xtb has no such liquid.

    Matched case-insensitively against the xtb names and the long names in
    :data:`delfin.dashboard.solvents.SOLVENTS`, then against a small alias
    table for the ORCA spellings neither holds.  A name that matches nothing
    returns None: xtb's ALPB is parametrised for a fixed set of liquids, and
    handing it a name it does not know fails the job instead of running it
    without solvent.

    A ``None`` here is not an error.  ORCA's continuum has far more solvents
    than xtb's, so the honest answer for e.g. ORCA's ``SMD(benzonitrile)``
    is that the MLIP half runs in the gas phase -- which is a warning the
    caller shows, not a refusal.
    """
    wanted = str(orca_name or '').strip()
    if not wanted:
        return None
    index = _index_solvents()
    hit = index.get(wanted.lower())
    if hit:
        return hit
    squashed = _squash(wanted)
    if not squashed:
        return None
    for name, xtb_name in index.items():
        if _squash(name) == squashed:
            return xtb_name
    return None


@dataclass
class Verdict:
    """Whether the MLIP pre-optimisation can be built, and what to say about it."""

    allowed: bool
    #: Why it is refused.  Empty when allowed.
    reasons: list
    #: What is allowed but the user should know before it runs.
    warnings: list


def _elements_of(text: str) -> list:
    """The element symbols of an inline ``* xyz`` block, in order."""
    found: list = []
    for raw in str(text or '').split('\n'):
        parts = raw.split()
        if parts and re.fullmatch(r'[A-Za-z]{1,2}', parts[0]):
            found.append(parts[0])
    return found


def uncovered_elements(elements: Optional[Sequence[str]],
                       backend: str = 'aimnet2') -> list:
    """The elements of *elements* that *backend* was never trained on, in order.

    Compared case-insensitively after normalising each symbol to ``Cl``-form,
    so ``'cl'`` and ``'CL'`` are both chlorine.  An empty list when the
    backend publishes no element list (it then claims no scope) or when
    nothing was given.
    """
    covered = registry.get_backend(backend).elements
    given = [e for e in (elements or []) if e]
    if covered is None or not given:
        return []
    allowed_up = {e.upper() for e in covered}
    uncovered: list = []
    for element in given:
        symbol = str(element).strip()
        normalised = symbol[:1].upper() + symbol[1:].lower()
        if normalised.upper() not in allowed_up and symbol not in uncovered:
            uncovered.append(symbol)
    return uncovered


def element_message(backend: str, uncovered: Sequence[str], *,
                    whole_job: bool = False) -> str:
    """Why a molecule holding *uncovered* cannot run on *backend*.

    ``whole_job=True`` words it for a job that runs *entirely* on the MLIP:
    a pre-optimisation merely loses its starting geometry, an all-MLIP job
    has no other method left to fall back on.
    """
    metals = f'Metal complexes need UMA, see {ISSUE_METALS}'
    names = ', '.join(uncovered)
    if whole_job:
        return (
            f'{backend} is not trained on {names}, so an all-MLIP job has no '
            f'energy or gradient for '
            f'{"them" if len(uncovered) > 1 else "it"} at all. {metals}'
        )
    return (
        f'{backend} is not trained on {names}; the '
        f'MLIP step has no energy for {"them" if len(uncovered) > 1 else "it"}. '
        f'{metals}'
    )


def check(
    parsed: FinalInput,
    elements: Optional[Sequence[str]] = None,
    backend: str = 'aimnet2',
    *,
    xtb_cmd: Optional[str] = None,
    xtb_known: bool = False,
) -> Verdict:
    """Whether this input can be pre-optimised with *backend*.

    Refused when the ``!`` line names no geometry step (there is nothing to
    pre-optimise) or when the molecule holds an element the model was never
    trained on.  Everything else is a warning, because it is the user's
    judgement: an open-shell system, a liquid xtb does not have, a liquid
    ALPB runs as another one, xtb not found (only when ``xtb_known``: the
    caller looked for it and passes what it found as ``xtb_cmd``), a missing
    charge or multiplicity.
    """
    reasons: list = []
    warnings: list = []

    if parsed.kind is None:
        reasons.append(
            'the ! line names no geometry step (Opt, OptTS and the Opt '
            'variants): an MLIP pre-optimisation needs a structure to '
            'pre-optimise. A single point, a bare Freq or a TD-DFT run has '
            'none.'
        )
    elif parsed.kind not in GEOMETRY_KINDS:
        reasons.append(
            f'job kind {parsed.kind!r} has no MLIP pre-optimisation yet; '
            f'this step covers {", ".join(sorted(GEOMETRY_KINDS))}.'
        )

    uncovered = uncovered_elements(elements, backend)
    if uncovered:
        reasons.append(element_message(backend, uncovered))

    if parsed.mult is not None and parsed.mult > 1:
        warnings.append(
            f'open shell (multiplicity {parsed.mult}): the MLIP optimises '
            f'the geometry only, and the electronic structure is the DFT '
            f"job's."
        )
    warnings.extend(
        mlip_solvent(parsed, xtb_cmd, xtb_known=xtb_known).warnings)
    if parsed.charge is None or parsed.mult is None:
        warnings.append(
            'no charge/multiplicity read from the coordinate line; the MLIP '
            'job gets none and ORCA will take its defaults.'
        )
    if parsed.coord_line and parsed.coord_file is None and parsed.inline_coords is None:
        warnings.append(
            'the coordinate block is not closed with a "*" line, so its '
            'extent could not be read; the MLIP job keeps it as written.'
        )

    return Verdict(allowed=not reasons, reasons=reasons, warnings=warnings)


def _coord_start(lines: Sequence[str]) -> int:
    """Index of the first line ORCA reads as a coordinate specifier, else len()."""
    for index, raw in enumerate(lines):
        text = raw.strip()
        if text.startswith('!') or text.startswith('(') or text.startswith('#'):
            continue
        if _COORD_LINE_RE.match(raw) is not None:
            return index
    return len(lines)


def _coord_end(lines: Sequence[str], index: int) -> int:
    """Index one past the user's coordinate block, which starts at ``index``.

    Two forms.  ``* xyzfile ...`` is complete on its own line, so the block
    ends there.  ``* xyz ... *`` runs until the closing ``*`` -- and when
    there is none the block is taken to run to the end, which is the only
    reading that does not drop lines the user wrote.
    """
    if index >= len(lines):
        return len(lines)
    match = _COORD_LINE_RE.match(lines[index])
    if match is not None and match.group(1).lower() == 'xyzfile':
        return index + 1
    for later in range(index + 1, len(lines)):
        if lines[later].strip() == '*':
            return later + 1
    return len(lines)


def _split_at_coords(text: str) -> tuple:
    """``(head, coordinates, tail)`` around ORCA's geometry input.

    ``head`` is every line before it -- the ``!`` line, the ``%`` blocks and
    the ``$`` directives, joined back up exactly as written.  ``coordinates``
    is the block itself, untouched.  ``tail`` is whatever the user wrote
    after it (an ``%eprnmr``, a ``$`` directive), which their own input keeps
    and the MLIP input does not get.

    The tail is what keeps the rewritten coordinate block from being
    duplicated: replacing only the block leaves the rest of the user's input
    in the order they wrote it.
    """
    lines = str(text or '').replace('\r\n', '\n').replace('\r', '\n').split('\n')
    index = _coord_start(lines)
    end = _coord_end(lines, index)
    return (
        '\n'.join(lines[:index]),
        '\n'.join(lines[index:end]),
        '\n'.join(lines[end:]),
    )


def _block_bounds(lines: Sequence[str], name: str) -> Optional[tuple]:
    """``(start, end)`` of the ``%name`` ... ``end`` block, both inclusive.

    Three forms count as one block, because ORCA takes all three:
    ``%pal`` / ``nprocs 4`` / ``end``; ``%pal nprocs 4 end`` on one line; and
    ``%maxcore 2000`` on one line with no ``end`` at all.  The last one is how
    the builder writes maxcore, so reading only the first two would drop the
    value the user is actually given.

    A block may hold a nested section -- ``%geom`` with ``Constraints`` /
    ``end`` inside it -- so its closing ``end`` is the one that matches by
    depth.  Stopping at the first ``end`` cut ``%geom`` short: the user's
    ``Constraints`` body was dropped and the lines after it were read as if
    they stood outside the block.
    """
    wanted = f'%{str(name).lower()}'
    start = None
    depth = 0
    for index, raw in enumerate(lines):
        text = raw.strip().lower()
        if start is None:
            if text == wanted:
                start = index
                depth = 0
                continue
            if not text.startswith(wanted + ' '):
                continue
            if text.endswith(' end'):
                return index, index
            if not _OPENS_A_BLOCK.match(text):
                return index, index
            start = index
            depth = 0
            continue
        if _opens_a_section(text):
            depth += 1
            continue
        if text == 'end':
            if depth == 0:
                return start, index
            depth -= 1
    return None


def _opens_a_section(text: str) -> bool:
    """Whether a line inside a block opens a nested section of its own.

    ORCA's ``%geom`` takes subsections (``Constraints``, ``Scan``,
    ``Restart``) that each close with their own ``end``.  The names are the
    ones ``delfin/tools/orca_opt_opi.py:280-283`` lists for ``BlockGeom``, so a
    section is recognised from the same vocabulary the rest of the code uses
    rather than from a guess about capitalisation.
    """
    head = text.split()[0] if text.split() else ''
    return head in _GEOM_SECTIONS


#: The nested sections of ``%geom``: a line whose first word is one of these
#: opens a section that closes with its own ``end``.  Names per
#: ``delfin/tools/orca_opt_opi.py:280-283`` (``BlockGeom``, ``Constraints``,
#: ``Scan``); ``%freq``/``%neb``/``%irc`` are separate blocks, not subsections.
_GEOM_SECTIONS = frozenset({'constraints', 'scan', 'restart', 'coords'})


def _block_lines(head: str, name: str) -> list:
    """One ``%name`` block as its own lines, or [] when the text has none."""
    lines = str(head or '').split('\n')
    bounds = _block_bounds(lines, name)
    if bounds is None:
        return []
    return lines[bounds[0]:bounds[1] + 1]


def _block_inner(head: str, name: str) -> list:
    """What is inside one ``%name`` block, the one-line form included."""
    lines = str(head or '').split('\n')
    bounds = _block_bounds(lines, name)
    if bounds is None:
        return []
    start, end = bounds
    if start != end:
        return lines[start + 1:end]
    body = lines[start].strip()[len(f'%{name}'):].strip()
    if body.lower().endswith('end'):
        body = body[:-len('end')].strip()
    return [body] if body else []


#: A ``%block value`` line whose value is a bare number is complete on its
#: own (``%maxcore 2000``); anything else opens a block that an ``end`` closes
#: (``%geom`` with following lines, or ``%pal nprocs 4 end``).
_OPENS_A_BLOCK = re.compile(r'^%\w+\s+(?!\d+\s*$)\S')

#: A complete block, as (the line that opens it, the line that closes it).  A
#: ``%block`` is the only form ORCA reads per job: the keyword line is one
#: ``!`` line per job, and these are copied verbatim from what the user wrote.
_RESOURCE_BLOCKS: tuple = (
    ('pal', ('%pal', 'end')),
    ('maxcore', ('%maxcore', '')),
)

#: Blocks the MLIP job does not get.  It writes its own ``%method`` (ProgExt)
#: and ``%geom``, and ORCA's plotting settings and ``%output`` block belong
#: to the job whose numbers are reported -- a second job writing the same
#: ``plots`` or ``json`` files overwrites the first one's.
_NOT_IN_MLIP_JOB = frozenset({'method', 'geom', 'output', 'plots'})


def _carried(head: str, *, for_mlip: bool) -> list:
    """The user's own settings, copied into one of the two jobs.

    The ``$`` directives (``%base`` and the like) and every ``%`` block the
    user wrote are copied through as they are, with one exception per input:
    the MLIP job leaves out what it writes for itself and what belongs to the
    reported job, and neither input repeats the user's ``%geom``, which
    :func:`_dft_job` writes in its Hessian-reading form.

    The resource settings are *not* copied here.  :func:`_resource_blocks`
    writes each input its own, because the two runs must be able to carry the
    user's core count independently.
    """
    # The MLIP job writes its own %method and %geom and leaves the reported
    # job's output settings to it; the user's own job keeps the %method it
    # wrote, and only %geom is replaced (Hessian read instead of Calc_Hess).
    own = _NOT_IN_MLIP_JOB if for_mlip else frozenset({'geom'})
    resources = {name for name, _ in _RESOURCE_BLOCKS}
    lines = str(head or '').split('\n')
    carried: list = []
    index = 0
    while index < len(lines):
        text = lines[index].strip()
        if not text or text.startswith('(') or text.startswith('#'):
            index += 1
            continue
        if text.startswith('!'):
            # The keyword line is written from the parse, token for token.
            index += 1
            continue
        if text.startswith('$'):
            carried.append(lines[index].rstrip())
            index += 1
            continue
        words = text.split()
        if (len(words) > 1 and words[0].startswith('%')
                and words[0][1:].lower() in resources):
            # A one-line %maxcore 2000 or %pal nprocs 4 end: _resource_blocks
            # writes it, and copying it here as well gave each job two.
            index += 1
            continue
        match = _BLOCK_RE.match(text)
        if match is not None and match.group(0).strip().lower() == text.lower():
            name = match.group(1).lower()
            bounds = _block_bounds(lines, name)
            if bounds is None:
                index += 1
                continue
            if name in resources:
                # _resource_blocks writes it into each job.
                index = bounds[1] + 1
                continue
            if name in own:
                index = bounds[1] + 1
                continue
            carried.extend(raw.rstrip() for raw in lines[bounds[0]:bounds[1] + 1])
            carried.append('')
            index = bounds[1] + 1
            continue
        carried.append(lines[index].rstrip())
        index += 1
    while carried and not carried[-1].strip():
        carried.pop()
    return carried


def _constraints_section(head: str) -> list:
    """The ``Constraints ... end`` section of the user's ``%geom``, or [].

    Held distances, angles and dihedrals describe the structure the whole
    calculation is about, so the MLIP job is given the same ones -- otherwise
    the first step optimises away what the second step is meant to hold.
    """
    body = _block_inner(head, 'geom')
    start = None
    for index, raw in enumerate(body):
        if raw.strip().lower().startswith('constraints'):
            start = index
            break
    if start is None:
        return []
    section = [body[start].rstrip()]
    for raw in body[start + 1:]:
        section.append(raw.rstrip())
        if raw.strip().lower() == 'end':
            return section
    return section


def _strip_calc_hess(body: Sequence[str]) -> list:
    """The user's ``%geom`` body with ``Calc_Hess true`` taken out of it.

    The saddle search reads the MLIP's Hessian instead, so ORCA must not also
    ask for an analytic one; ORCA would then start a second, DFT Hessian
    where the whole point is that the MLIP already made one.
    """
    kept: list = []
    for raw in body:
        words = raw.strip().lower().replace('=', ' ').split()
        if len(words) >= 2 and words[0] == 'calc_hess' and words[1] in ('true', 'on', 'yes'):
            continue
        kept.append(raw.rstrip())
    return kept


def _keyword_line(tokens: Sequence[str]) -> str:
    """A job's ``!`` line, without repeating a token already there."""
    seen: list = []
    for token in tokens:
        for word in str(token).split():
            if word.lower() not in {w.lower() for w in seen}:
                seen.append(word)
    return f'! {" ".join(seen)}'


def _resource_blocks(head: str) -> list:
    """The user's ``%pal`` and ``%maxcore``, as blocks, for one job.

    Copied as the user wrote them rather than moved onto the keyword line.
    ORCA reads one ``!`` line per input, while a ``%`` block is written into
    the run it belongs to -- which is what makes it safe to give the MLIP run
    its own core count and the DFT run the user's, the difference
    ``delfin/mlp_tools/mlip_goat.py`` had to make for GOAT after measuring
    that a PAL of 40 started 40 model servers.

    A ``%pal``/``%maxcore`` the user wrote in neither form leaves the job
    without one, which is ORCA's own default rather than a number invented
    here.
    """
    found: list = []
    for name, default in _RESOURCE_BLOCKS:
        lines = _block_lines(head, name)
        if lines:
            found.extend([raw.rstrip() for raw in lines] + [''])
            continue
        value = _simple_keyword_value_from(head, name)
        if value:
            found.extend([default[0] + ' ' + value] + ([default[1]] if default[1] else []))
            found.append('')
    while found and not found[-1].strip():
        found.pop()
    return found


def _simple_keyword_value_from(head: str, keyword: str) -> str:
    """``x`` from a ``keyword(x)`` token in the head's ``!`` lines, else ''."""
    for raw in str(head or '').split('\n'):
        text = raw.strip()
        if not text.startswith('!'):
            continue
        match = re.search(rf'\b{keyword}\(([^()]*)\)', text, flags=re.IGNORECASE)
        if match is not None:
            return match.group(1).strip()
    return ''


def _mlip_job(
    parsed: FinalInput,
    head: str,
    *,
    coords: str,
    init_hessian_file: Optional[str],
    progext: str,
    xtb_cmd: str,
    device: str,
    backend: str,
) -> str:
    """The ExtOpt job: the MLIP optimises the user's own starting structure.

    No ``%base`` is written: ORCA takes the input's own name as the base, so
    ``<basename>_mlip.inp`` makes it write ``<basename>_mlip.xyz`` -- the file
    the user's job reads.

    A saddle search additionally reads ``<init_hessian_file>`` through
    ``%geom inhess read``.  That Hessian is made standalone by
    :mod:`delfin.mlp_tools.mlip_hessian` *before* this input is started, so
    ORCA never has to compute one: a numerical one is 3N displacement
    gradients and, under ``%pal nprocs``, one model server per displacement
    (SLURM 9409533).
    """
    kind = parsed.kind or 'opt'
    if kind not in GEOMETRY_KINDS:
        raise ValueError(f'no MLIP pre-optimisation for job kind {kind!r}')
    # The MLIP's own run type first and ExtOpt last, which is the order the
    # working input used (manual 4.1.10: ExtOpt "must be combined with other
    # keywords like !Opt" to select the run type).  The user's own ``!`` tokens
    # are NOT copied: they name a DFT functional, a basis and a CPCM solvation
    # the ExtOpt job never uses (its solvent arrives through Ext_Params and its
    # gradient from ProgExt), and copying them duplicated the run type
    # (``! Opt ExtOpt PBE0 def2-SVP Opt``) -- two run-type keywords in one job
    # is at best untidy and at worst refused.
    keywords = list(GEOMETRY_KINDS[kind]) + ['ExtOpt']
    lines = [_keyword_line(keywords), '']
    lines.extend(_resource_blocks(head))
    if lines[-1].strip():
        lines.append('')
    lines.extend(_carried(head, for_mlip=True))

    extra: list = []
    # No xtb -> no --solvent: the MLIP runs in the gas phase (check() says
    # so in the builder, provenance() in the record).  An input saying
    # "--xtb-cmd None" would fail inside ORCA after the queue wait.
    solvent = mlip_solvent(parsed, xtb_cmd).alpb
    if solvent:
        # --xtb-cmd only where a solvent is: --solvent is what makes
        # orca-mlips start xtb at all, and passing the command without one
        # would name a program the run never uses.
        extra.append(f'--xtb-cmd {xtb_cmd}')
    ext_params = ext_params_for(
        backend, device=device,
        # None, not 'none': a solvent the ALPB table does not hold means no
        # --solvent at all.  Passing 'none' would make orca-mlips start xtb for
        # an explicit implicit-none run and still name a program the job needs
        # no solvent for; the caller only wants --xtb-cmd where a solvent is
        # actually used.
        solvent=solvent,
        solvent_model='alpb', extra=extra,
    )

    lines.extend([
        '%method',
        f'  ProgExt "{progext}"',
        f'  Ext_Params "{ext_params}"',
        'end',
        '',
    ])

    geom: list = []
    if kind == 'optts':
        # ``inhess read`` instead of ``Calc_Hess``/``NumHess``: the Hessian
        # was computed before this run started, standalone and in one process
        # (delfin.mlp_tools.mlip_hessian), and ORCA is given it rather than
        # asked for one.  ``Calc_Hess true`` died in orca_propint (SHARK) --
        # there is no analytic second derivative of an external gradient --
        # and ``NumHess true`` is 3N displacement gradients: under
        # ``%pal nprocs 8`` eight of them ran at once, each started its own
        # model server on the same socket without a lock, and the job was
        # OOM-killed 88 times (SLURM 9409533).  With no numerical Hessian
        # ORCA calls ProgExt once per optimiser step, so %pal stays harmless.
        #
        # No ``Freq`` on the keyword line: the frequency belongs to the DFT
        # run, and asking the MLIP job for one put a second Hessian where
        # this one is the only one the DFT job reads.
        geom.extend(['  inhess read', f'  InHessName "{init_hessian_file}"'])
    constraints = _constraints_section(head)
    if constraints:
        geom.extend(constraints)
    if geom:
        lines.extend(['%geom'] + geom + ['end', ''])

    # The user's own block, unchanged: the MLIP optimises the very structure
    # the user drew, at the charge and multiplicity it was drawn for.
    lines.append(coords)
    return '\n'.join(lines).rstrip() + '\n'


def _dft_job(
    parsed: FinalInput,
    head: str,
    tail: str,
    *,
    geometry_file: str,
    hessian_file: Optional[str],
) -> str:
    """The user's own job, reading the geometry the MLIP run produced.

    The user's own text, with two substitutions: the coordinate block names
    ``<geometry_file>``, and for a saddle search ``%geom`` reads the MLIP's
    dumped Hessian instead of computing an analytic one.

    Two files make the hand-over, and neither is written by this run:
    ``<geometry_file>`` is what ORCA writes as ``<base>.xyz`` at the end of
    the MLIP Opt, and ``<hessian_file>`` is what
    :mod:`delfin.mlp_tools.mlip_hessian` computed standalone at that same
    optimised geometry, after the MLIP run and before this one.
    This input must stay a plain DFT input otherwise -- no ProgExt, no
    ExtOpt -- because that is what keeps the MLIP out of this run: ORCA
    carried ``%method ProgExt`` across ``$new_job`` into the DFT job and
    reported the MLIP's energy for it.
    """
    first = _keyword_line(parsed.keywords) if parsed.keywords else '!'
    lines = [first, '']
    lines.extend(_resource_blocks(head))
    if lines[-1].strip():
        lines.append('')
    lines.extend(_carried(head, for_mlip=False))

    block = _block_lines(head, 'geom')
    geom: list = []
    if parsed.kind == 'optts':
        # The DFT saddle search starts from the MLIP's Hessian rather than
        # making an analytic one: that Hessian is the whole reason the MLIP
        # handed one over, and a second one at the starting geometry would
        # cost the DFT run a Hessian per recalculation.
        if block:
            body = _strip_calc_hess(block[1:-1])
            # The two Hessian lines go INSIDE the block, before its closing
            # ``end``: appending them after it put them outside %geom, where
            # ORCA reads them as the start of the next block.  The body keeps
            # the user's Constraints, nested ``end`` included.
            geom = [block[0].rstrip()] + body
            geom.extend(['  inhess read', f'  InHessName "{hessian_file}"', 'end'])
        else:
            geom = ['%geom', '  inhess read', f'  InHessName "{hessian_file}"', 'end']
    elif block:
        geom = [raw.rstrip() for raw in block]

    if geom:
        lines.extend(geom)
        lines.append('')

    lines.append(f'* xyzfile {parsed.charge} {parsed.mult} {geometry_file}')
    if tail.strip():
        # Whatever followed the user's coordinate block -- a ``%eprnmr``, a
        # second ``$`` directive -- is theirs and is copied as written.  It is
        # put back after the coordinates because that is where they had it.
        lines.append('')
        lines.append(tail.rstrip())
    return '\n'.join(lines).rstrip() + '\n'


def build_inputs(
    user_text: str,
    *,
    basename: str,
    progext: str,
    xtb_cmd: str,
    device: str = 'cpu',
    backend: str = 'aimnet2',
) -> PreoptInputs:
    """The two inputs an MLIP pre-optimised job runs, in order.

    ``progext`` and ``xtb_cmd`` are arguments because this module owns no
    paths: the caller resolves them (``delfin.mlp_tools.orca_mlips`` detects
    the orca-mlips entry points, ``delfin.qm_runtime`` finds xtb) and passes
    what it found.  A relative name works as well as an absolute one.

    Raises ValueError when :func:`check` refuses the input, with the reasons
    themselves as the message -- a caller that shows the message shows the
    user why.  Nothing is written here: the caller writes the three files
    beside the user's job and starts the first one before the second.
    """
    stem = str(basename or '').strip()
    if not stem:
        raise ValueError('basename is the name of the geometry file both inputs share')

    parsed = read_final_input(user_text)
    verdict = check(parsed, _elements_of(parsed.inline_coords or ''), backend=backend)
    if not verdict.allowed:
        raise ValueError(
            'MLIP pre-optimisation is not possible for this input: '
            + ' '.join(verdict.reasons)
        )

    geometry_file = f'{stem}_mlip.xyz'
    # Two Hessians, two names, both made by delfin.mlp_tools.mlip_hessian:
    # the start one ORCA's OptTS reads, and the one at the optimised geometry
    # the user's own job reads.  Neither is <stem>_mlip.hess, which is the
    # name ORCA would give a Hessian of its own -- there is none any more.
    if parsed.kind == 'optts':
        hessian_file: Optional[str] = f'{stem}_mlip_dump.hess'
        init_hessian_file: Optional[str] = f'{stem}_mlip_init.hess'
    else:
        hessian_file = init_hessian_file = None

    head, coords, tail = _split_at_coords(user_text)
    return PreoptInputs(
        mlip_name=f'{stem}_mlip.inp',
        mlip_text=_mlip_job(
            parsed, head, coords=coords, progext=progext, xtb_cmd=xtb_cmd,
            init_hessian_file=init_hessian_file, device=device, backend=backend,
        ),
        dft_name=f'{stem}.inp',
        dft_text=_dft_job(
            parsed, head, tail,
            geometry_file=geometry_file, hessian_file=hessian_file,
        ),
        geometry_file=geometry_file,
        hessian_file=hessian_file,
        init_hessian_file=init_hessian_file,
    )


def preview_text(inputs: PreoptInputs) -> str:
    """Both inputs, one after the other, for the builder's read-only box.

    The ``#`` separator lines say which file each part is and in which order
    they run.  The box is for reading: pasted into one file, the text would
    be one input, not the two runs the job makes.
    """
    return (
        f'# ---- {inputs.mlip_name}: MLIP pre-optimisation (runs first) ----\n'
        + inputs.mlip_text.rstrip() + '\n'
        + '\n'
        + f'# ---- {inputs.dft_name}: your job (runs after it, on its geometry) ----\n'
        + inputs.dft_text.rstrip() + '\n'
    )


def provenance(
    parsed: FinalInput,
    *,
    backend: str,
    model_version: Optional[str],
    progext: str,
    xtb_cmd: str,
    device: str,
    delfin_commit: Optional[str],
) -> dict:
    """What produced the MLIP geometry, recorded beside the calculation.

    Every value here is either read from the input or passed in, so the record
    says what actually ran rather than what the defaults were meant to be.
    ``model_version`` is the caller's business: the weights are identified by
    the checkpoint the installed package reports, and this module does not
    read it.

    The ``note`` is not decoration.  A pre-optimised geometry is a starting
    point, and the only energies the calculation reports are the DFT job's --
    the MLIP's own energy is never written out and never compared with them.

    ``hessian`` says where a saddle search's two second derivatives come from,
    which is a measurement and not a default: they are the model's analytic
    AIMNet2 Hessian (orca-mlips ``--dump-hessian``), computed standalone in a
    single process, once at the start geometry and once at the optimised one.
    ORCA computed neither.  It also states the surface: the same ALPB solvent
    term the MLIP potential carried (``--solvent``), or none.

    ``progext`` and ``xtb_cmd`` are recorded as the trees they were staged
    from, whatever spelling the caller passed: a staged tree carries the job
    id and does not outlive the job, and this record does.  Whether a staged
    copy actually ran is its own field, ``staged_from_ssd``.
    """
    plan = mlip_solvent(parsed, xtb_cmd)
    solvent = plan.alpb
    if solvent:
        start = 'the MLIP step ran with ALPB'
    elif plan.xtb_missing:
        start = (f'xtb was not found, so the MLIP step ran in the gas phase '
                 f'instead of ALPB({plan.wanted})')
    elif parsed.orca_solvent:
        start = (f'no xtb equivalent for {parsed.orca_solvent}, so the MLIP '
                 f'step ran without solvent')
    else:
        start = 'the input names no solvent, so the MLIP step ran without one'
    return {
        'model': backend,
        'version': model_version,
        'device': device,
        'solvent_model': 'ALPB (xTB)' if solvent else 'none',
        'xtb_solvent': solvent,
        'orca_solvation': (
            f'{parsed.solvation}({parsed.orca_solvent})'
            if parsed.solvation and parsed.orca_solvent else None
        ),
        # Source paths, and a field that says whether a staged copy ran.  A
        # staged tree is named after the job (delfin_mlips_venv_9403825) and
        # is deleted with it, so a record that stored that spelling would name
        # a directory nobody can look at afterwards; the staged paths still
        # reach ORCA, which is where they are needed.
        'progext': unmap_staged(progext),
        'xtb_cmd': unmap_staged(xtb_cmd) if solvent else None,
        'staged_from_ssd': is_staged(progext) or is_staged(xtb_cmd),
        'xtb_found': _xtb_usable(xtb_cmd),
        'xtb_solvent_wanted': plan.wanted,
        'solvent_stand_in': plan.stand_in,
        'warnings': list(plan.warnings),
        'kind': parsed.kind,
        'charge': parsed.charge,
        'mult': parsed.mult,
        'delfin_commit': delfin_commit,
        'hessian': _hessian_provenance(parsed, solvent),
        'note': (
            'The MLIP geometry is a starting point for the DFT job and nothing '
            'more: every reported energy is the DFT job\'s. The MLIP energy is '
            'not reported, not stored and not comparable with it -- it is a '
            'different method on a different surface. Solvation: '
            + start + '.'
            + ('' if parsed.kind != 'optts' else
               ' Hessian: the model\'s analytic AIMNet2 Hessian (orca-mlips '
               '--dump-hessian, standalone, single process) at the start '
               'geometry, and the same at the MLIP-optimised geometry for the '
               'DFT job. Neither is a DFT Hessian.')
        ),
    }


def _hessian_provenance(parsed: FinalInput, alpb: Optional[str]) -> dict:
    """Where a saddle search's two Hessians came from, or {} for a plain Opt.

    Stated as the call that made them rather than as 'a Hessian', because
    what a reader has to be able to tell apart is this Hessian from a DFT one
    -- and from the numerical Hessian ORCA would have made from 3N
    displacement gradients, which is what killed SLURM 9409533.
    """
    if parsed.kind != 'optts':
        return {}
    surface = (f'with the xTB ALPB {alpb} solvent term included'
               if alpb else 'in the gas phase (no solvent term)')
    return {
        'method': 'analytic AIMNet2 Hessian (orca-mlips --dump-hessian)',
        'computed_by': 'delfin.mlp_tools.mlip_hessian, standalone, single process',
        'orca_computed_a_hessian': False,
        'surface': surface,
        'initial': 'at the start geometry, read by the MLIP job (inhess read)',
        'handed_to_dft': 'at the MLIP-optimised geometry, read by the DFT job',
        'comparable_with_dft': False,
    }
