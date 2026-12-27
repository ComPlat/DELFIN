"""The shared contract of the Gibbs-profile package: what one output, one
state, one route and one profile are.

A Gibbs profile is built from finished calculations in four steps, each
owned by one module, and these types are what passes between them:

    discover.py   folder(s) of outputs  -> [SpeciesRecord]
    route.py      [SpeciesRecord]       -> Route   (proposed, then edited
                                                    by a person as YAML)
    energies.py   Route + records       -> Profile (dG per state)
    analysis.py   Profile               -> energetic span, selectivities
    export.py     Profile               -> JSON / CSV / PNG / SVG / SI table

Rules every module keeps, because each one guards against a number that
looks right and is wrong:

* **Nothing is guessed.** A state whose energy cannot be read is missing
  and named, never interpolated or filled with a neighbour's value.
* **A state is a sum of fragments.** "SM = indolizine + Rh carbene" is one
  state with two fragments; its G is the sum. Every state of one route has
  the same composition (formula and charge) as the reference state, or the
  route is refused -- a profile that silently loses a molecule is a
  profile of two different reactions.
* **One level of theory per profile.** Mixing levels is the commonest quiet
  error in this kind of figure; records carry their method so it can be
  checked.
* **Minimum or saddle is read, not named.** The number of imaginary modes
  decides the kind; a folder called ``TS-2`` with no imaginary mode is a
  finding, not a transition state. A small imaginary mode on a minimum
  (|nu| below :data:`SMALL_IMAG_CM`, typically a soft rotor) is a warning,
  not a refusal.

Everything here is plain data: frozen dataclasses with ``to_dict`` /
``from_dict`` so a profile can be written as JSON and read back unchanged.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field
from enum import Enum
from typing import Any, Callable, Dict, Optional, Sequence, Tuple

from delfin.common import units as _units

#: Written into every route and profile file and checked on every read.
SCHEMA = "delfin-gibbs-profile/1"

#: Hartree -> kcal/mol, from DELFIN's one table of conversion factors.
HARTREE_TO_KCAL = _units.HARTREE_TO_KCAL_MOL

#: Molar gas constant in kcal/(mol K), from DELFIN's one table of constants.
R_KCAL = _units.GAS_CONSTANT_KCAL_MOL_K

#: Below this magnitude (cm^-1) an imaginary mode on a minimum is a warning,
#: not a refusal. Measured case: an Rh2 carbene optimised as a minimum
#: carries one mode at -22 cm^-1 (soft acetate rotation).
SMALL_IMAG_CM = 50.0

#: Standard-state conventions a route can ask for.
STANDARD_STATES = ("1atm", "1M")

#: How a standard state is written for a reader: the machine token in
#: :data:`STANDARD_STATES`, the text in a summary or an axis label.
_STANDARD_LABELS = {"1atm": "1 atm", "1M": "1 M"}

#: Energy units a profile can be reported in.
UNITS = ("kcal/mol", "kJ/mol")
KCAL_TO_KJ = _units.KCAL_TO_KJ

#: What a calculation was, as its input line says. Only OPT and OPTTS with
#: frequencies are offered as states; SP records exist to be combined with
#: a frequency record (composite energies, see :attr:`Route.single_points`).
CALC_KINDS = ("opt", "optts", "sp", "freq", "other")


def concentration_shift_kcal(temperature_k: float, molar: float) -> float:
    """``RT ln(c / 1 M)`` for a fragment present at *molar* mol/L (e.g. a
    solvent molecule as reactant: water 55.5 M), in kcal/mol. Applied on
    top of the 1 M standard state."""
    return R_KCAL * float(temperature_k) * math.log(float(molar))


def standard_state_shift_kcal(temperature_k: float) -> float:
    """Free-energy shift per molecule from 1 atm to 1 mol/L, in kcal/mol.

    ``RT ln(V_m / 1 L)`` with ``V_m = RT/p`` at 1 atm: 1.894 kcal/mol at
    298.15 K. Applied once per fragment, so it changes a profile only where
    the number of molecules changes (a bimolecular step).
    """
    t = float(temperature_k)
    v_m_litre = 0.082057366080960 * t     # L atm/(mol K) * K
    return R_KCAL * t * math.log(v_m_litre)


class Kind(str, Enum):
    """What a stationary point is, as its frequencies say."""
    MINIMUM = "minimum"      # 0 imaginary modes (or only small ones)
    TS = "ts"                # exactly 1 imaginary mode, not small
    UNKNOWN = "unknown"      # no frequencies, or 2+ significant modes


class GibbsProfileError(ValueError):
    """A route or profile that cannot be built; the message names the file
    or state and what is wrong with it."""


@dataclass(frozen=True)
class SpeciesRecord:
    """One finished calculation: one molecule (or complex) at one geometry.

    ``key`` is stable and human-readable, derived from the path relative to
    the discovery root (``SM/indolizine``), and is what a route refers to.
    ``path`` is relative to that root too, never absolute, so a route file
    travels with its folder.
    """
    key: str
    path: str
    program: str = "ORCA"
    calc: str = "other"                    # one of CALC_KINDS
    method: str = ""                       # functional/method, e.g. "wB97X-D4"
    basis: str = ""                        # e.g. "def2-TZVP"
    solvation: str = ""                    # e.g. "CPCM(dichloromethane)", "" gas
    g_eh: Optional[float] = None           # Final Gibbs free energy, Eh
    e_eh: Optional[float] = None           # final electronic energy, Eh
    imag_cm: Tuple[float, ...] = ()        # imaginary modes, negative cm^-1
    formula: str = ""                      # Hill order, e.g. "C8 H7 N1"
    charge: Optional[int] = None
    multiplicity: Optional[int] = None
    temperature_k: Optional[float] = None
    #: Which entropy treatment the thermal correction of ``g_eh`` used:
    #: ``"qRRHO"`` (quasi-RRHO of S. Grimme, ORCA's default) or ``"RRHO"``
    #: (rigid rotor / harmonic oscillator); ``None`` when the output does
    #: not say, which is a finding and not a reason to guess. Read from the
    #: thermochemistry block by :mod:`delfin.orca_read`, never re-derived.
    entropy_model: Optional[str] = None
    converged: Optional[bool] = None       # geometry optimisation converged
    kind: Kind = Kind.UNKNOWN
    xyz: str = ""                          # final geometry, XYZ file text
    #: Cartesian displacement of the largest imaginary mode, flat
    #: (dx1, dy1, dz1, dx2, ...), 3 * n_atoms values in the order of
    #: ``xyz``; empty when there is no imaginary mode. Read from the
    #: output's NORMAL MODES block; drives the TS animation in the viewer.
    imag_mode: Tuple[float, ...] = ()
    sha256: str = ""                       # of the output file read
    duplicate_of: str = ""                 # key of an identical structure
    warnings: Tuple[str, ...] = ()

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["kind"] = self.kind.value
        d["imag_cm"] = list(self.imag_cm)
        d["imag_mode"] = list(self.imag_mode)
        d["warnings"] = list(self.warnings)
        return d

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "SpeciesRecord":
        d = dict(d)
        d["kind"] = Kind(d.get("kind", Kind.UNKNOWN.value))
        d["imag_cm"] = tuple(d.get("imag_cm") or ())
        d["imag_mode"] = tuple(d.get("imag_mode") or ())
        d["warnings"] = tuple(d.get("warnings") or ())
        return cls(**d)


@dataclass(frozen=True)
class State:
    """One point of the profile: the sum of its fragments.

    ``fragments`` are :attr:`SpeciesRecord.key` values. An empty tuple is a
    transition state that was not computed: drawn as a hump between its
    neighbours, with no energy and no column of its own.
    """
    name: str
    fragments: Tuple[str, ...]
    kind: Kind = Kind.MINIMUM
    label: str = ""

    @property
    def computed(self) -> bool:
        return bool(self.fragments)

    def to_dict(self) -> Dict[str, Any]:
        return {"name": self.name, "fragments": list(self.fragments),
                "kind": self.kind.value, "label": self.label}

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "State":
        return cls(name=str(d["name"]),
                   fragments=tuple(d.get("fragments") or ()),
                   kind=Kind(d.get("kind", Kind.MINIMUM.value)),
                   label=str(d.get("label") or ""))


@dataclass(frozen=True)
class Pathway:
    """One line through the profile: state names in reading order.

    A state named in two pathways is one column, so a branch lines up by its
    names (the convention of :mod:`delfin.agent.energy_profile`).
    """
    label: str
    states: Tuple[str, ...]

    def to_dict(self) -> Dict[str, Any]:
        return {"label": self.label, "states": list(self.states)}

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "Pathway":
        return cls(label=str(d.get("label") or ""),
                   states=tuple(d["states"]))


def ends_on_a_closing_repeat(names: Sequence[str], kind_of: Callable[[str], Kind],
                             reference: str) -> bool:
    """Whether the last state of a closed pathway is the reference repeated
    as the start of the next turnover -- the one rule for cutting it.

    True only when the pathway starts on *reference*, ends on it, and the
    state before that end is a minimum: that minimum is the catalyst +
    product state at ``dG_r`` and the repeated reference after it would read
    0, a step no reaction makes. A reference right after a saddle is kept:
    the step through that saddle makes the reference itself, so it *is* the
    catalyst + product state, at ``dG_r = 0`` (a degenerate or thermoneutral
    cycle written without a product state of its own).
    """
    return (len(names) > 2 and names[0] == reference
            and names[-1] == reference
            and kind_of(names[-2]) is not Kind.TS)


@dataclass(frozen=True)
class Route:
    """What ``route.yaml`` holds: which states, which pathways, measured
    from which reference, under which convention.

    ``root`` is the discovery root the fragment keys are relative to; in the
    file it is stored relative to the route file's own folder.
    """
    title: str
    root: str
    reference: str                              # a State.name
    states: Tuple[State, ...]
    pathways: Tuple[Pathway, ...]
    temperature_k: float = 298.15
    standard_state: str = "1M"                  # one of STANDARD_STATES
    energy: str = "gibbs"                       # "gibbs" | "electronic" | "composite"
    units: str = "kcal/mol"                     # one of UNITS
    #: composite energies: freq record key -> single-point record key;
    #: G = E(sp) + (G - E)(freq). Required for every fragment when
    #: ``energy == "composite"``.
    single_points: Dict[str, str] = field(default_factory=dict)
    #: fragment key -> concentration in mol/L when not 1 M (solvent as
    #: reactant). Only with ``standard_state == "1M"``.
    concentrations: Dict[str, float] = field(default_factory=dict)
    #: catalytic cycle: each pathway is one turnover and ends on the
    #: catalyst + product state at dG_r (the reaction free energy of the
    #: cycle); the energetic span closes the cycle through dG_r. A reference
    #: repeated after a minimum is not drawn (it would read 0, not dG_r);
    #: right after a saddle it is the catalyst + product state at dG_r = 0
    #: (see ends_on_a_closing_repeat).
    close_cycle: bool = False
    schema: str = SCHEMA

    def state(self, name: str) -> State:
        for s in self.states:
            if s.name == name:
                return s
        raise GibbsProfileError(f"route names no state {name!r}")

    def to_dict(self) -> Dict[str, Any]:
        return {"schema": self.schema, "title": self.title,
                "root": self.root, "reference": self.reference,
                "temperature_k": self.temperature_k,
                "standard_state": self.standard_state,
                "energy": self.energy, "units": self.units,
                "single_points": dict(self.single_points),
                "concentrations": dict(self.concentrations),
                "close_cycle": self.close_cycle,
                "states": [s.to_dict() for s in self.states],
                "pathways": [p.to_dict() for p in self.pathways]}

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "Route":
        if d.get("schema") != SCHEMA:
            raise GibbsProfileError(
                f"route schema {d.get('schema')!r}, expected {SCHEMA!r}")
        # 1 M is the default for free energies; an electronic route carries
        # no standard-state term, so its default is 1atm (nothing applied).
        default_standard = "1atm" if d.get("energy") == "electronic" else "1M"
        if d.get("standard_state", default_standard) not in STANDARD_STATES:
            raise GibbsProfileError(
                f"standard_state must be one of {STANDARD_STATES}, got "
                f"{d.get('standard_state')!r}")
        if d.get("units", "kcal/mol") not in UNITS:
            raise GibbsProfileError(
                f"units must be one of {UNITS}, got {d.get('units')!r}")
        return cls(title=str(d.get("title") or ""), root=str(d["root"]),
                   reference=str(d["reference"]),
                   states=tuple(State.from_dict(s) for s in d["states"]),
                   pathways=tuple(Pathway.from_dict(p)
                                  for p in d["pathways"]),
                   temperature_k=float(d.get("temperature_k", 298.15)),
                   standard_state=str(d.get("standard_state",
                                            default_standard)),
                   energy=str(d.get("energy", "gibbs")),
                   units=str(d.get("units", "kcal/mol")),
                   single_points={str(k): str(v) for k, v in
                                  (d.get("single_points") or {}).items()},
                   concentrations={str(k): float(v) for k, v in
                                   (d.get("concentrations") or {}).items()},
                   close_cycle=bool(d.get("close_cycle", False)))


@dataclass(frozen=True)
class ProfilePoint:
    """One state's place on the profile. ``dg_kcal`` is None for an
    uncomputed transition state (drawn as a hump) and for a state whose
    energy could not be read (named in :attr:`Profile.missing`)."""
    state: str
    kind: Kind
    dg_kcal: Optional[float]
    g_total_eh: Optional[float]
    fragments: Tuple[str, ...]
    warnings: Tuple[str, ...] = ()

    def to_dict(self) -> Dict[str, Any]:
        return {"state": self.state, "kind": self.kind.value,
                "dg_kcal": self.dg_kcal, "g_total_eh": self.g_total_eh,
                "fragments": list(self.fragments),
                "warnings": list(self.warnings)}

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "ProfilePoint":
        return cls(state=str(d["state"]), kind=Kind(d["kind"]),
                   dg_kcal=d.get("dg_kcal"), g_total_eh=d.get("g_total_eh"),
                   fragments=tuple(d.get("fragments") or ()),
                   warnings=tuple(d.get("warnings") or ()))


@dataclass(frozen=True)
class Span:
    """Energetic span of one pathway (Kozuch & Shaik, Acc. Chem. Res. 2011,
    44, 101): the TOF-determining transition state and intermediate and the
    effective barrier, in kcal/mol. ``dg_r`` is the reaction free energy of
    the pathway (last minimum minus first state; for a closed cycle the
    catalyst + product state of one turnover); for a pathway that is not a
    cycle ``delta_e`` is the largest TS-after-intermediate rise."""
    pathway: str
    tdts: str
    tdi: str
    delta_e: float
    dg_r: float

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "Span":
        return cls(**d)


@dataclass(frozen=True)
class Selectivity:
    """Competing transition states of one branch point: ddG between the
    lowest and each other, and the Boltzmann share at the route's T."""
    branch_point: str                       # the state the branches leave
    states: Tuple[str, ...]                 # competing TS names
    ddg: Tuple[float, ...]                  # kcal/mol vs the lowest
    share: Tuple[float, ...]                # fractions, sum to 1

    def to_dict(self) -> Dict[str, Any]:
        return {"branch_point": self.branch_point,
                "states": list(self.states), "ddg": list(self.ddg),
                "share": list(self.share)}

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "Selectivity":
        return cls(branch_point=str(d["branch_point"]),
                   states=tuple(d["states"]), ddg=tuple(d["ddg"]),
                   share=tuple(d["share"]))


@dataclass(frozen=True)
class Profile:
    """The answer: every state's dG against the reference, plus everything
    a reader must know to trust it (warnings, missing points, records)."""
    route: Route
    points: Tuple[ProfilePoint, ...]
    records: Tuple[SpeciesRecord, ...]
    missing: Tuple[str, ...] = ()
    warnings: Tuple[str, ...] = ()
    spans: Tuple[Span, ...] = ()                # filled by analysis.py
    selectivities: Tuple[Selectivity, ...] = ()  # filled by analysis.py
    delfin_version: str = ""
    schema: str = SCHEMA

    def point(self, state: str) -> ProfilePoint:
        for p in self.points:
            if p.state == state:
                return p
        raise GibbsProfileError(f"profile has no state {state!r}")

    def to_dict(self) -> Dict[str, Any]:
        return {"schema": self.schema, "route": self.route.to_dict(),
                "points": [p.to_dict() for p in self.points],
                "records": [r.to_dict() for r in self.records],
                "missing": list(self.missing),
                "warnings": list(self.warnings),
                "spans": [x.to_dict() for x in self.spans],
                "selectivities": [x.to_dict() for x in self.selectivities],
                "delfin_version": self.delfin_version}

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "Profile":
        if d.get("schema") != SCHEMA:
            raise GibbsProfileError(
                f"profile schema {d.get('schema')!r}, expected {SCHEMA!r}")
        return cls(route=Route.from_dict(d["route"]),
                   points=tuple(ProfilePoint.from_dict(p)
                                for p in d["points"]),
                   records=tuple(SpeciesRecord.from_dict(r)
                                 for r in d["records"]),
                   missing=tuple(d.get("missing") or ()),
                   warnings=tuple(d.get("warnings") or ()),
                   spans=tuple(Span.from_dict(x)
                               for x in d.get("spans") or ()),
                   selectivities=tuple(Selectivity.from_dict(x)
                                       for x in d.get("selectivities") or ()),
                   delfin_version=str(d.get("delfin_version") or ""))


    def summary(self) -> str:
        """One line naming everything a dG has to state to mean anything.

        ``dG`` carries thermochemistry, temperature, standard state and the
        quasi-harmonic correction, in that order: a free energy whose
        entropy treatment is unknown is not comparable with one whose is,
        and the number alone hides that. The entropy model is reported as
        the single treatment the profile used, ``"mixed"`` when the records
        disagree (a profile-level warning says which), or ``"not stated"``
        when no record says -- never a guess in between.
        """
        standard = _STANDARD_LABELS.get(self.route.standard_state,
                                        self.route.standard_state)
        models = {r.entropy_model for r in self.records
                  if r.entropy_model is not None}
        if len(models) == 1:
            entropy = f"entropy {next(iter(models))}"
        elif len(models) > 1:
            entropy = "entropy mixed (" + ", ".join(sorted(models)) + ")"
        else:
            entropy = "entropy model not stated"
        temperatures = sorted({r.temperature_k for r in self.records
                               if r.temperature_k is not None})
        if len(temperatures) == 1:
            temperature = f"{temperatures[0]:g} K"
        elif temperatures:
            temperature = ("temperatures "
                           + ", ".join(f"{t:g}" for t in temperatures) + " K")
        else:
            temperature = f"{self.route.temperature_k:g} K (route)"
        unit = self.route.units
        return (f"dG ({unit}, {standard}, {temperature}, {entropy}) "
                f"-- {len(self.points)} states, {len(self.records)} records")


__all__ = [
    "SCHEMA", "HARTREE_TO_KCAL", "R_KCAL", "SMALL_IMAG_CM",
    "STANDARD_STATES", "UNITS", "KCAL_TO_KJ", "CALC_KINDS",
    "standard_state_shift_kcal", "concentration_shift_kcal", "Kind",
    "GibbsProfileError", "SpeciesRecord", "State", "Pathway", "Route",
    "ProfilePoint", "Span", "Selectivity", "Profile",
    "ends_on_a_closing_repeat",
]
