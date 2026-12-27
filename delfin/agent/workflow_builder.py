"""Workflow builder — request text to a checked, savable workflow spec.

The agent-side path from "build me a workflow for X" to a draft spec that
has PASSED the mandatory checks, in this order, before anything is
submitted or saved:

1. resolve_spec   — fill contract defaults, show auto-wiring
2. validate_spec  — static wiring/contract validation
3. scientific_lint— physics plausibility (an ``error`` blocks)
4. dry run        — Pipeline.validate with the geometry flag

NOTE (R1, reviewer): the "dry run" stage is NOT an execution —
``Pipeline.dry_run`` (delfin/tools/pipeline.py:1648) is an alias of
``Pipeline.validate`` (:1629). Stage 4 therefore re-validates with the
geometry flag satisfied; the chain's distinct checks are
resolve -> validate -> lint -> cost. It is kept as an explicit stage so
a geometry-flagged validation always happens before submit, but it adds
no execution. The skill and docs say the same.

5. cost estimate  — cluster_efficiency.advise per step (DELFIN's own sizing)

A failed check returns the findings verbatim (the fix is named, never
applied silently); the result never claims a submit happened.

Sources: a built-in template by name (``delfin.tools.templates``), a
contributed workflow spec, a provided spec dict, or — with none given —
a small request-driven draft from the catalog. Extend/modify always
returns a NEW spec (see ``user_workflows.extend_template``); the source
is never mutated.
"""

from __future__ import annotations

import re
from typing import Any, Dict, List, Optional

# ---------------------------------------------------------------------
# Request vocabulary: which template a request maps to. The names come
# from delfin/tools/templates/__init__.py, never invented here.
# ---------------------------------------------------------------------

_SMILES_RE = re.compile(r"SMILES\s+([^\s()]+)", re.IGNORECASE)


def _known_templates() -> Dict[str, str]:
    from delfin.tools import templates

    names = list(getattr(templates, "__all__", []))
    hints = {
        "classic_opt_freq": "opt+freq",
        "imag_elimination": "imag",
        "redox_potential": "redox",
        "conformer_screening": "conformer",
        "multi_level_opt": "multi-level",
        "esd_states": "esd excited",
        "opi_opt_freq_dlpno": "dlpno",
    }
    return {n: hints.get(n, n.replace("_", " ")) for n in names}


def _pick_template(request: str) -> Optional[str]:
    text = request.lower()
    best = None
    # The rightmost matching hint wins: the head of a request names the
    # generic task ("opt+freq" -> classic), the tail names the
    # distinguishing step ("...then DLPNO" -> the OPI chain).
    for name, hint in _known_templates().items():
        pos = text.rfind(hint)
        if pos >= 0 and (best is None or pos > best[1]):
            best = (name, pos)
    return best[0] if best else None


def _smiles_of(request: str) -> Optional[str]:
    m = _SMILES_RE.search(request)
    return m.group(1).strip(",.;") if m else None


# ---------------------------------------------------------------------
# Step reasons: one line per step, grounded in what the step does.
# ---------------------------------------------------------------------

_STEP_REASONS: Dict[str, str] = {
    "smiles_to_xyz": "3D geometry from SMILES (RDKit embed + xTB clean-up)",
    "xtb_opt": "fast xTB pre-optimization brings the structure near the minimum",
    "orca_opt": "DFT geometry optimization to the converged minimum",
    "orca_freq": "frequencies verify the minimum and give thermochemistry",
    "orca_sp": "single-point energy at the final geometry",
    "orca_tddft": "excited states / absorption spectrum at the ground-state geometry",
    "xtb_sp": "fast xTB single point for a first energy estimate",
    "orca_opt_opi": "OPI-built DFT optimization; leaves the optimized geometry and .gbw for the next step",
    "orca_freq_opi": "OPI-built frequencies verify the minimum and give the thermal correction",
    "orca_dlpno_opi": "DLPNO-CCSD(T) single point on the chain's geometry, started from its orbitals",
    "orca_opt_freq_opi": "OPI-built combined optimization + frequency",
    "orca_qmmm_opi": (
        "OPI-built additive QM/MM single point: solute region by atom indices "
        "in an explicit-solvent cluster, force field by reference"
    ),
}


def _steps_reasons(spec: Dict[str, Any]) -> List[Dict[str, str]]:
    out = []
    for s in spec.get("steps", []):
        name = s.get("step", "?")
        out.append({
            "step": name,
            "label": s.get("label", name),
            "reason": _STEP_REASONS.get(
                name, f"step '{name}' from the DELFIN catalog (see describe_capability)"),
        })
    return out


def _spin_state_proposal(request: str) -> Optional[Dict[str, Any]]:
    """Spin-state proposal for a request that names a metal centre.

    ADDITIVE and beside the spec, never inside it: returns ``None`` for
    every request that does not state BOTH a metal and its oxidation
    state, so a closed-shell organic -- or a request that names a metal
    without a charge -- keeps exactly the spec and sequence it got before
    this function existed. The parity rule in :mod:`delfin.occupier_auto`
    remains the fallback, and a caller's own sequence is never overridden:
    this key informs the CONTROL the agent proposes, it does not rewrite
    steps.
    """
    from delfin.occupier_auto import propose_sequence_for_request

    return propose_sequence_for_request(request)


# ---------------------------------------------------------------------
# The mandatory check chain.
# ---------------------------------------------------------------------

_CHECK_ORDER = ["resolve", "validate", "lint", "dry_run", "cost"]


def run_checks(spec: Dict[str, Any], *, system_size: Optional[int] = None,
               geometry: bool = True) -> Dict[str, Any]:
    """Run the five mandatory checks over a draft spec, in order.

    Returns ``{"ok", "order", "errors", "lint", "report", "cost"}``.
    ``ok`` is False if ANY check fails; nothing is executed — a dry run is
    static validation, and the cost estimate is DELFIN's own
    :func:`cluster_efficiency.advise` (no submission of any kind).
    """
    from delfin.tools import platform
    from delfin.tools import user_workflows as uw
    from delfin.agent import cluster_efficiency

    errors: List[str] = []
    lint: List[Dict[str, Any]] = []
    report = None
    resolved = None

    resolved = platform.resolve_spec(spec)
    report = platform.validate_spec(spec, geometry=geometry)
    if report is not None and not report.ok:
        errors.extend(report.errors)
    lint = platform.scientific_lint(spec)
    if not uw.lint_ok(lint):
        errors.extend(f"[lint:{f['rule']}] {f['step']}: {f['message']}"
                      for f in lint if f.get("level") == "error")

    # Check 4: a real dry run — re-build the pipeline from the spec and
    # validate it with the geometry flag (Pipeline.dry_run IS validate,
    # pipeline.py:1648; it executes nothing). Distinct from check 2 only
    # in that it goes through the pipeline object, catching spec shapes
    # validate_spec's application path may accept but the pipeline cannot.
    from delfin.tools._serialize import from_dict as _from_dict
    dry_run = _from_dict(spec).validate(geometry=geometry)
    if not dry_run.ok:
        errors.extend(f"[dry_run] {e}" for e in dry_run.errors)

    # Check 5: cost estimate. Provenance: without a caller-given size,
    # DELFIN's default (10 atoms) is ASSUMED and each entry says so —
    # a number without provenance is marked as an estimate.
    assumed = system_size is None
    cost: List[Dict[str, Any]] = []
    for entry in spec.get("steps", []):
        size = system_size if system_size else 10
        suggestion = cluster_efficiency.advise(entry.get("step", "?"), size)
        if assumed:
            suggestion["assumed_size"] = True
            suggestion["note"] = (
                "system_size not given; a default of 10 atoms was "
                "ASSUMED for sizing — give system_size for a measured "
                "estimate")
        cost.append(suggestion)

    return {
        "ok": not errors,
        "order": list(_CHECK_ORDER),
        "errors": errors,
        "lint": lint,
        "report": report,
        "resolved": resolved,
        "dry_run": dry_run,
        "cost": cost,
    }


# ---------------------------------------------------------------------
# CONTROL.txt from a request.
#
# The specialist that sets up a calculation does not hand the chemist a
# pipeline spec whose kwargs are the placeholders ``{charge}``/``{method}``/
# ``{basis}`` — it hands over a CONTROL.txt. Before this existed the builder
# produced no CONTROL at all, so what the specialist wrote came from memory:
# `delfin --define`'s template (whose ``[CHARGE]``/``[METHOD]``/``[SOLVENT]``
# placeholders stop the run) or a key the validator does not know
# (``solvation_model``, ``multiplicity`` — accepted with no error, read by
# nothing). Both defects were measured; this is the path that closes them.
#
# Every value below is DELFIN's own: the defaults are the ones the shipped
# template writes (``define.py:183-198``), the vocabulary is the validator's
# (``ControlKeySpec``, ``delfin/tools/workflows.py:276``), and build_workflow
# checks the text with the pipeline's own reader before it is handed over.
# ---------------------------------------------------------------------

#: Template values the shipped CONTROL carries, so a draft that leaves a key
#: out still says what DELFIN would have said (``delfin/define.py``).
_CONTROL_DEFAULTS: Dict[str, Any] = {
    "input_file": "input.txt",
    "charge": 0,
    "method": "classic",
    "functional": "PBE0",           # define.py:183
    "disp_corr": "D4",              # define.py:184
    "ri_jkx": "RIJCOSX",            # define.py:185
    "aux_jk": "def2/J",             # define.py:187
    "main_basisset": "def2-SVP",    # define.py:189
    "metal_basisset": "def2-TZVP",  # define.py:191
    "geom_opt": "OPT",              # define.py:195
    "freq_type": "FREQ",            # define.py:196
    "initial_guess": "PModel",      # define.py:197
    "temperature": 298.15,          # define.py:198
    "implicit_solvation_model": "CPCM",   # define.py:18
    "solvent": "",
}

_SOLVENTS = (
    "acetonitrile", "water", "dichloromethane", "dcm", "chloroform",
    "tetrahydrofuran", "thf", "toluene", "benzene", "chlorobenzene",
    "dimethylformamide", "dmf", "dmso", "dimethyl sulfoxide", "acetone",
    "methanol", "ethanol", "cyclohexane", "hexane", "diethyl ether",
    "dioxane", "nitromethane", "propionitrile", "pyridine",
)

# A level of theory the request can name. The vocabulary is DELFIN's own
# validated list (``delfin.common.control_validator.ORCA_FUNCTIONALS`` /
# ``ORCA_BASIS_SETS``) and the spelling is resolved by DELFIN's own
# ``_resolve_functional_name``, never by a pattern written here: a
# hand-written alternation missed every spelling it did not happen to list
# ("at B3LYP in water", "with CAM-B3LYP", "at PBEH-3c" all fell through to
# the default functional), and a name DELFIN accepts but this file does not
# know is a level of theory the specialist cannot honour.
#
# Matching is token-wise on whole words, deliberately: a substring search over
# the functional list would read "Optimise the molecule" as the functional
# "PBE"-family names it merely contains, and a wrong functional in a CONTROL
# that validates is exactly the defect this path exists to prevent.
_WORD_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9()\-+*,/_]*")


def _level_of_theory(request: str) -> tuple[Optional[str], Optional[str]]:
    """(functional, main_basisset) exactly as the request states them.

    A name is only returned when the request names it as a whole word AND
    DELFIN's own validator accepts it, so the drafted CONTROL can carry it
    without a later error. Nothing is guessed: a request that names no level
    of theory returns ``(None, None)`` and the caller keeps DELFIN's default.
    """
    from delfin.common.control_validator import (
        _resolve_functional_name,
        ORCA_BASIS_SETS,
    )

    # CANONICAL spelling -> the name, so "PBEH-3c" and "PBEh-3c" are one entry.
    funct_of: Dict[str, str] = {}
    for name in _functional_vocabulary():
        canonical = _resolve_functional_name(name)
        if canonical:
            funct_of.setdefault(canonical.lower(), canonical)
    # Auxiliary-basis names ("def2/J", "def2-TZVP/C") are never a main basis;
    # ORCA_BASIS_SETS carries both families, the slash tells them apart.
    basis_of = {b.lower(): b for b in ORCA_BASIS_SETS if "/" not in b}

    functional: Optional[str] = None
    basis: Optional[str] = None
    for token in _WORD_RE.findall(request):
        # "B3LYP/def2-TZVP" is one token: the slash separates the two halves.
        for piece in [token, *token.split("/")]:
            low = piece.lower().rstrip(",;")
            if functional is None and low in funct_of:
                functional = funct_of[low]
            if basis is None and low in basis_of:
                basis = basis_of[low]
    return functional, basis


def _functional_vocabulary() -> tuple:
    """DELFIN's curated ORCA functional list (imported, never copied)."""
    from delfin.common.control_validator import ORCA_FUNCTIONALS

    return ORCA_FUNCTIONALS


def _is_composite(functional: str) -> bool:
    """Whether DELFIN treats *functional* as a composite that defines its own
    basis and dispersion (``delfin/tools/_science.py:_COMPOSITE_METHODS``)."""
    from delfin.tools._science import _COMPOSITE_METHODS

    return str(functional or "").strip().lower() in _COMPOSITE_METHODS

_TM = r"(?:Fe|Mn|Co|Ni|Cu|Zn|Ru|Rh|Pd|Ir|Pt|Os|Au|Mo|W|Cr|V|Ti|Re|U)"
_TADF_MARKERS = ("tadf", "delta e_st", "delta e st", "δe_st", "δest", "s1-t1")
_IMAG_MARKERS = ("imaginary", "saddle")
_SPIN_QUESTION = ("which spin", "spin state", "spin states", "ground state",
                  "high spin", "low spin", "multiplicit")
_EXCITED_MARKERS = ("excited state", "absorption", "emission", "fluorescence",
                    "phosphorescence", "td-dft", "tddft", " intersystem",
                    "isc")


def _stated_multiplicity(text: str) -> Optional[int]:
    """The multiplicity a request states in words, or None."""
    words = {
        "singlet": 1, "doublet": 2, "triplet": 3, "quartet": 4, "quintet": 5,
        "sextet": 6, "septet": 7, "octet": 8,
    }
    for w, m in words.items():
        if re.search(rf"\b{w}\b", text):
            return m
    return None


def _stated_states(text: str) -> Optional[str]:
    """The states a request lists (``S1, T1`` -> ``S1,T1``), or None."""
    found = re.findall(r"\b([ST]\d)\b", text, re.IGNORECASE)
    if not found:
        return None
    seen, out = set(), []
    for s in found:
        s = s.upper()
        if s not in seen:
            seen.add(s)
            out.append(s)
    return ",".join(out)


def _control_values(request: str, spec: Dict[str, Any]) -> Dict[str, Any]:
    """The CONTROL values a request asks for, over DELFIN's defaults.

    A stated value wins (the chemist meant it); an unstated one keeps the
    template's documented value. What is deliberately NOT guessed: a basis or
    functional the request does not name (DELFIN's default is used and the
    draft does not pretend the chemist chose it).
    """
    text = request.lower()
    values: Dict[str, Any] = {}

    # Charge: the signed number the request gives for the system.
    m = re.search(r"charge\s*(?:of\s*|=\s*)?([+-]?\d+)", text) or \
        re.search(r"\bcharge\s*([+-]\d+)\b", text)
    if m:
        values["charge"] = int(m.group(1))

    # Solvent.
    for name in sorted(_SOLVENTS, key=len, reverse=True):
        if re.search(rf"\b{re.escape(name)}\b", text):
            values["solvent"] = name
            break
    m = re.search(r"\bgas phase\b|\bin vacuo\b|\bgas-phase\b", text)
    if m and "solvent" not in values:
        values["solvent"] = ""      # the documented way to say gas phase

    # Level of theory, only when the request names one.
    functional, basis = _level_of_theory(request)
    if functional:
        values["functional"] = functional
    if basis:
        values["main_basisset"] = basis

    # A composite (-3c) defines its own basis AND its own dispersion, fitted to
    # that one method (delfin/tools/_science.py:_COMPOSITE_METHODS,
    # docs/physical_realism.md:19-20). DELFIN's validator already says so
    # (control_validator.py:1707) but only as a log warning, so a draft that
    # adds D4 on top of one validates cleanly and silently double-corrects.
    # Only the value the DRAFT would have contributed is dropped: a dispersion
    # the chemist wrote is theirs, and stays.
    if functional and _is_composite(functional) and "D4" not in request.upper().split():
        values["disp_corr"] = ""

    # Workflow engine: the spin question is OCCUPIER's; a redox series is
    # OCCUPIER's when a transition metal carries the spin, classic otherwise.
    # A metal named as a word or as a bracket atom ([Fe+2]); a charged
    # main-group atom ([O-], [N+]) or a value in volts ("1.5 V") is not one.
    has_tm = bool(re.search(rf"(?<![\d.])(?<![\d.] )\b{_TM}\b|\[{_TM}[^\]]*\]",
                            request))
    # A spin the chemist STATES is an answer, not a question: "the doublet
    # ground state" means classic with that multiplicity, while "which spin"
    # is the question OCCUPIER answers. Treating the stated case as a
    # question was measured as a defect: it turned a one-state run into a
    # spin scan over states the chemist had already ruled out.
    stated_spin = _stated_multiplicity(text)
    asks_which_spin = any(w in text for w in _SPIN_QUESTION) and not (
        stated_spin is not None and "which" not in text)
    if asks_which_spin:
        values["method"] = "OCCUPIER"
    elif "redox" in text or "potential" in text:
        values["method"] = "OCCUPIER" if has_tm else "classic"
    else:
        values["method"] = "classic"

    # A stated spin reaches the run through multiplicity_global_opt — the key
    # cli.py reads (cli.py:2056). multiplicity_0 is read only by the manuals
    # phase (pipeline.py:690) and `multiplicity` is not a CONTROL key at all.
    if values["method"] == "classic" and stated_spin is not None:
        values["multiplicity_global_opt"] = stated_spin

    # Redox steps: "one step each" / "oxidation and reduction potential".
    if values["method"] in ("classic", "OCCUPIER") and (
            "redox" in text or "potential" in text):
        values["calc_initial"] = "yes"
        if re.search(r"oxidation|oxidise|oxidize|ox\b", text):
            values["oxidation_steps"] = "1"
        if re.search(r"reduction|reduce|red\b", text):
            values["reduction_steps"] = "1"

    if values["method"] == "OCCUPIER":
        values["OCCUPIER_method"] = "auto"
        values["OCCUPIER_compare"] = "FSPE"
        if has_tm:
            values["first_coordination_sphere_metal_basisset"] = "yes"

    # TADF: the screen is tadf_xTB, not ESD (USER_MANUAL.md:483-489).
    if any(w in text for w in _TADF_MARKERS):
        values["tadf_xTB"] = "yes"
        values["tadf_xTB_excited_method"] = "stda"
        values["tadf_xTB_run_t1_opt"] = "yes"

    # Excited states / spectra: ESD. Refused by DELFIN with OCCUPIER or
    # manually (USER_MANUAL.md:451), so the engine is classic here.
    elif any(w in text for w in _EXCITED_MARKERS):
        values["method"] = "classic"
        values["ESD_modul"] = "yes"
        values["ESD_modus"] = "TDDFT"
        states = _stated_states(request) or "S1,T1,S2,T2"
        values["states"] = states
        # "a few above the highest state of interest" (notes TDDFT_nroots);
        # +4 rather than +2 because a root can be missed when the ordering
        # shifts between the ground- and excited-state geometries.
        nroots = max([int(s[1:]) for s in states.split(",")] + [0]) + 4
        values["TDDFT_nroots"] = nroots
        # TDA moves every reported excitation energy: state it, never inherit.
        values["TDDFT_TDA"] = "TRUE"
        if "emission" in text or "fluorescence" in text or "phosphorescence" in text:
            values["emission_rates"] = "f,p"
        if "intersystem" in text or "isc" in text:
            values["ISCs"] = "S1>T1,T1>S1"
        if "absorption" in text or "internal conversion" in text:
            values["ICs"] = "S1>S0"

    # IMAG: an imaginary mode the chemist wants removed.
    if any(w in text for w in _IMAG_MARKERS):
        values["IMAG"] = "yes"
        values["IMAG_scope"] = "initial"
        values["allow_imaginary_freq"] = "-50"   # measured noise floor

    # A SMILES run needs its converter named (USER_MANUAL.md:371); MANTA is
    # the one that searches binding modes for a metal complex.
    if _smiles_of(request):
        values["SMILES"] = _smiles_of(request)
        values["smiles_converter"] = "MANTA" if has_tm else "QUICK"

    # The pipeline spec's own labels the CONTROL should carry: nothing here
    # rewrites the spec, it records the geometry source the spec starts from.
    for step in spec.get("steps", []):
        if step.get("step") == "smiles_to_xyz":
            kwargs = step.get("kwargs") or {}
            smiles = kwargs.get("smiles")
            if isinstance(smiles, str) and smiles and "{" not in smiles:
                values.setdefault("SMILES", smiles)
                values.setdefault("smiles_converter", "QUICK")
    return values


def _control_text_for(request: str, spec: Dict[str, Any]) -> str:
    """The CONTROL.txt an expert would write for ``request``.

    Deterministic and DELFIN-only: values from the request where it states
    them, DELFIN's documented defaults elsewhere, ``key=value`` lines in the
    template's own order, and no placeholder left behind. ``build_workflow``
    validates it and reports errors in ``checks["control_errors"]``.
    """
    values = dict(_CONTROL_DEFAULTS)
    # The template ships metal_basisset=def2-TZVP; leave it out unless the
    # system has a metal, so a light-element draft does not imply a per-atom
    # override DELFIN would not apply.
    values.pop("metal_basisset", None)
    values.update(_control_values(request, spec))

    order = [
        "input_file", "NAME", "SMILES", "charge", "smiles_converter",
        "implicit_solvation_model", "solvent",
        "xTB_method", "XTB_preOPT", "global_optimizer",
        "multiplicity_global_opt",
        "IMAG", "IMAG_scope", "allow_imaginary_freq", "IMAG_max_rounds",
        "method", "calc_initial", "oxidation_steps", "reduction_steps",
        "calc_potential_method",
        "OCCUPIER_method", "OCCUPIER_compare",
        "functional", "disp_corr", "ri_jkx", "aux_jk",
        "main_basisset", "metal_basisset",
        "first_coordination_sphere_metal_basisset",
        "geom_opt", "freq_type", "initial_guess", "temperature",
        "ESD_modul", "ESD_modus", "states", "ISCs", "ICs", "emission_rates",
        "TDDFT_nroots", "TDDFT_TDA",
        "tadf_xTB", "tadf_xTB_excited_method", "tadf_xTB_energy_window",
        "tadf_xTB_run_t1_opt",
    ]
    lines: List[str] = []
    for key in order:
        if key not in values:
            continue
        value = values[key]
        if value is None or value == "":
            lines.append(f"{key}=")
        else:
            lines.append(f"{key}={value}")
    # Anything the request stated that the order does not list, so a value
    # can never be dropped silently.
    for key in sorted(set(values) - set(order)):
        value = values[key]
        lines.append(f"{key}=" if value in (None, "") else f"{key}={value}")

    # build_workflow reads it the way the pipeline will and reports any
    # error in checks["control_errors"]; it is never shipped as clean.
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------
# Draft construction.
# ---------------------------------------------------------------------


def _draft_spec(request: str) -> Dict[str, Any]:
    import delfin.tools.templates as templates

    name = _pick_template(request) or "classic_opt_freq"
    tpl = getattr(templates, name, None)
    if tpl is None or not hasattr(tpl, "to_dict"):
        raise ValueError(
            f"unknown template {name!r}: pick one of "
            f"{sorted(getattr(templates, '__all__', []))}")
    spec = tpl.to_dict()
    spec.pop("delfin_pipeline_spec", None)
    spec = dict(spec)
    spec["name"] = f"draft_{name}"
    smiles = _smiles_of(request)
    if smiles and spec.get("steps"):
        first = dict(spec["steps"][0])
        if first.get("step") == "smiles_to_xyz":
            first["kwargs"] = dict(first.get("kwargs", {}), smiles=smiles)
            spec["steps"] = [first] + list(spec["steps"][1:])
    return spec


def build_workflow(request: str, *, base_template: Optional[str] = None,
                   base_spec: Optional[Dict[str, Any]] = None,
                   edits: Optional[Dict[str, Any]] = None,
                   system_size: Optional[int] = None,
                   geometry: bool = True) -> Dict[str, Any]:
    """Request text -> draft spec + mandatory checks + cost estimate.

    Precedence: ``base_spec`` (a provided spec dict) > ``base_template``
    (a named built-in template) > a request-driven draft from DELFIN's
    templates. ``edits`` (add/remove/replace/overrides) go through
    :func:`delfin.tools.user_workflows.extend_template`, which returns a
    NEW spec and leaves the source untouched.

    The result carries ``source`` (where the spec came from), ``spec``,
    ``steps_reasons`` (one line per step), ``checks`` and ``submitted``
    — always False here: submitting is a separate, explicit act that the
    caller only does after ``checks["ok"]`` is True.
    """
    from delfin.tools import user_workflows as uw

    if base_spec is not None:
        source = "provided spec"
        spec = dict(base_spec)
    elif base_template is not None:
        source = f"template:{base_template}"
        spec = uw.extend_template(base_template, new_name=f"draft_{base_template}",
                                  **(edits or {}))
    else:
        # A request that names a template maps to it explicitly; the
        # draft source records which template the request picked.
        picked = _pick_template(request)
        source = f"template:{picked}" if picked else "request draft"
        spec = _draft_spec(request)

    spec.setdefault("description", request.strip()[:200])
    control_text = _control_text_for(request, spec)
    checks = run_checks(spec, system_size=system_size, geometry=geometry)
    # Grade the draft with the full grader (physics rules, coverage,
    # lint justification, cost-vs-budget): the five mandatory checks gate
    # the build; the grade is the advisory audit layer on top, carried in
    # the result so every product caller of build_workflow gets it.
    from delfin.agent.workflow_grader import grade as _grade
    try:
        checks["grade"] = _grade(spec, request)
    except ValueError as exc:
        # grade refuses a spec without a name the same way validate_spec
        # does; the mandatory checks already refused it too, so the grade
        # verdict is recorded as the refusal, never swallowed.
        checks["grade"] = {"status": "fail", "reasons": [str(exc)],
                           "findings": {}}
    # The CONTROL the specialist writes is checked by the same chain: an
    # error here is a finding returned verbatim, never a silently shipped
    # input (the same rule the spec's own checks follow).
    from delfin.config import validate_control_text
    control_errors = validate_control_text(control_text)
    checks["control_errors"] = control_errors
    checks["control_ok"] = not control_errors
    if control_errors:
        checks["ok"] = False
        checks["errors"] = list(checks["errors"]) + [
            f"[control] {e}" for e in control_errors]
    return {
        "request": request,
        "source": source,
        "spec": spec,
        "control_text": control_text,
        "steps_reasons": _steps_reasons(spec),
        "checks": checks,
        "cost": checks["cost"],
        "spin_states": _spin_state_proposal(request),
        "submitted": False,
    }


__all__ = ["build_workflow", "run_checks"]
