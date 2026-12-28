"""One science-rule entry point for every path into DELFIN (audit row 9).

``scientific_lint`` used to be reachable only from agent-built workflow
specs (``delfin/tools/platform.py``).  Every other path into a calculation
— a CONTROL.txt file read by the CLI, the dashboard's Submit/Recalc tabs,
the agent's own CONTROL policy (``agent/calc_policy.check_delfin_control``),
and ``api.orca_check_input`` for hand-written ORCA inputs — checked
structure and vocabulary but never asked the physics rules.  A CONTROL with
``multiplicity_0=0`` therefore validated clean and only failed after queue
time, with ORCA's own refusal.

This module is an ADAPTER layer only.  It translates each input shape into
the one shape the rules already speak — a serialized pipeline spec — and
calls the one entry point, :func:`delfin.tools._science.scientific_lint`.
It adds no rules and duplicates no physics: the 19 rules in
``delfin/tools/_science_rules/`` remain the single owners.

Fail-closed: if the rule engine cannot be imported or raises, the gate
reports an error rather than an empty findings list.
"""

from __future__ import annotations

from typing import Any, Dict, List, Mapping, Optional

__all__ = [
    "control_config_to_spec",
    "calc_description_to_spec",
    "science_gate",
    "format_finding",
]

# ---------------------------------------------------------------------------
# small coercion helpers (local, so the gate never depends on caller hygiene)
# ---------------------------------------------------------------------------


def _text(value: Any) -> str:
    if value is None:
        return ""
    return str(value).strip()


def _as_int_or_none(value: Any) -> Optional[int]:
    if isinstance(value, bool):
        return None
    if isinstance(value, int):
        return value
    text = _text(value)
    if not text:
        return None
    try:
        return int(text)
    except ValueError:
        return None


def _is_placeholder(value: Any) -> bool:
    """Same rule the lint itself uses (``_science._is_placeholder``)."""
    try:
        from delfin.tools._science import _is_placeholder as _ph
        return _ph(value)
    except Exception:  # pragma: no cover - defensive, _science is importable
        return isinstance(value, str) and "{" in value and "}" in value


# Parent/hydrogen electron bookkeeping for the parity rule. Reused from
# DELFIN's own table, never duplicated.
def _neutral_electrons(smiles: Any) -> "tuple[Optional[int], Optional[str]]":
    """Neutral-system electron count of a SMILES, implicit Hs included.

    The sum of the atomic numbers and the hydrogens, as
    ``delfin.utils._sum_atomic_numbers_from_smiles`` counts it: formal
    charges in the SMILES do not enter, because the adapter subtracts the
    CONTROL's ``charge`` (counting both took the charge twice: ``[NH4+]``
    at charge 1 had 9 electrons, not 10).

    Returns ``(count, None)`` on success and ``(None, reason)`` when the
    SMILES cannot be read. The reason is NOT swallowed: the adapter
    turns it into a lint warning, so an unreadable SMILES is visible
    rather than a silently skipped parity check.
    """
    text = _text(smiles)
    if not text:
        return None, "SMILES is empty"
    if _is_placeholder(text):
        return None, f"SMILES {text!r} is still a template placeholder"
    try:
        from rdkit import Chem
    except Exception as exc:  # pragma: no cover - rdkit is a core dependency
        return None, f"RDKit unavailable ({type(exc).__name__}: {exc})"
    try:
        params = Chem.SmilesParserParams()
        params.removeHs = False
        mol = Chem.MolFromSmiles(text, params)
    except Exception as exc:
        return None, f"RDKit could not parse SMILES ({type(exc).__name__}: {exc})"
    if mol is None:
        return None, f"RDKit could not parse SMILES {text!r}"
    total = sum(
        int(a.GetAtomicNum()) + int(a.GetTotalNumHs())
        for a in mol.GetAtoms()
    )
    if total <= 0:
        return None, f"electron count {total} is not positive"
    return total, None


# ---------------------------------------------------------------------------
# CONTROL.txt (dashboard Submit/Recalc, CLI, SLURM wrapper) -> spec
# ---------------------------------------------------------------------------


def _input_transition_metals(text: Optional[str]) -> Optional[List[str]]:
    """Transition metals of a run's input file text, None when there is none.

    Coordinate lines (an element symbol and three numbers) are read the way
    ``utils.search_transition_metals`` reads the input file the run starts
    from; a text without one is a SMILES and is read by
    ``utils.smiles_transition_metals``. Only lines with three numbers count,
    so a SMILES such as ``OS(=O)(=O)O`` is never taken for osmium.
    """
    if not _text(text):
        return None
    from delfin.utils import _ELEM_FROM_TOKEN, _TM_LIST, smiles_transition_metals

    found: List[str] = []
    coordinates = False
    for line in str(text).splitlines():
        parts = line.split()
        match = _ELEM_FROM_TOKEN.match(parts[0]) if len(parts) >= 4 else None
        if not match:
            continue
        try:
            tuple(map(float, parts[1:4]))
        except ValueError:
            continue
        coordinates = True
        sym = match.group(1)
        sym = sym[0].upper() + sym[1:].lower()
        if sym in _TM_LIST and sym not in found:
            found.append(sym)
    return found if coordinates else smiles_transition_metals(str(text))


def control_config_to_spec(config: Mapping[str, Any], *,
                           input_text: Optional[str] = None) -> Dict[str, Any]:
    """Adapt a parsed CONTROL configuration to a pipeline-spec-shaped dict.

    The mapping is deliberately conservative: a CONTROL file states ONE
    level of theory and one spin/charge family, so the adapter emits one
    pseudo-step per workflow stage the CONTROL actually switches on, each
    carrying the kwargs the step-level rules read (method, basis,
    dispersion, relativity, solvent, solvent_model, charge, mult,
    electrons, metals, tda).

    *input_text* is the run's input file (``input_file``, input.txt by
    default) when the caller has one: without a SMILES in the CONTROL it is
    where the metals come from.

    Chain-level rules (level consistency, freq-after-opt, TS/IRC) describe
    multi-step structure, so a classic run is emitted as the SEQUENCE of
    blocks it performs (``orca_opt`` then ``orca_freq``), named as
    ``_science_rules/chain.py`` names them -- otherwise ``freq-after-opt-
    missing`` could never fire on a CONTROL.txt, and a single collapsed step
    reaches no chain rule at all. The ESD module IS a TD-DFT consumer and is
    named ``esd``, the vocabulary ``_science_rules/excited.py`` keys on.
    """
    cfg: Dict[str, Any] = dict(config or {})
    from delfin.utils import (
        _rel_method_token,
        _should_use_rel,
        set_main_basisset,
        smiles_transition_metals,
    )

    smiles = _text(cfg.get("SMILES"))
    adapter_notes: List[str] = []
    if smiles and not _is_placeholder(smiles):
        metals = smiles_transition_metals(smiles)
        neutral_electrons, reason = _neutral_electrons(smiles)
        if reason:
            adapter_notes.append(f"spin-parity rule not evaluated: {reason}")
        # The rules of the CONTROL's own parity check (delfin.common.spin_parity):
        # a SMILES that names a metal gives RDKit's hydrogens, which the built
        # structure can lack, and a multiplicity_0 the run does not read stops
        # nothing (the run builds from this SMILES, so the build reads it when
        # multiplicity_global_opt is empty); the run start judges both on the
        # built structure.
        from delfin.common.spin_parity import (redox_keys_the_run_reads,
                                               smiles_count_is_exact)
        if neutral_electrons is not None and not smiles_count_is_exact(smiles):
            neutral_electrons = None
            adapter_notes.append(
                "spin-parity rule not evaluated: the SMILES names a metal, so RDKit's "
                "hydrogens can differ from the built structure (the CONTROL check warns, "
                "the run start counts the built structure)")
        elif (neutral_electrons is not None
              and "multiplicity_0" not in redox_keys_the_run_reads(cfg, converts_smiles=True)):
            neutral_electrons = None
    else:
        neutral_electrons = None
        if smiles:
            adapter_notes.append(
                "spin-parity rule not evaluated: SMILES is still a template "
                "placeholder")
        # No SMILES in the CONTROL: the structure is the run's input file
        # (XYZ coordinates, or a SMILES there). Its metals decide relativity
        # exactly as they do for a SMILES; without it they are unknown, and
        # an unchecked relativity rule is said, never passed in silence.
        metals = _input_transition_metals(input_text)
        if metals is None:
            metals = []
            if _rel_method_token(cfg):
                adapter_notes.append(
                    "relativity rule not evaluated: no SMILES and no input "
                    "file, metals unknown")

    # The basis the run will ACTUALLY use, decided by DELFIN's own policy
    # (utils.set_main_basisset) — reused, not re-implemented.
    main_basis, _metal_basis = set_main_basisset(metals, cfg, log_note=False)
    # Relativity as the run applies it: DELFIN uses the CONTROL's relativity
    # only for 4d/5d/4f/5f metals (utils._should_use_rel, the same rule that
    # picks main_basisset_rel above). For a light-element or 3d system the run
    # has no ZORA at all, and judging "relativity=ZORA" against the
    # non-relativistic basis it then uses was a false alarm on every template.
    relativity = (_rel_method_token(cfg).lower()
                  if _should_use_rel(metals) else "")

    charge = _as_int_or_none(cfg.get("charge"))
    mult = _as_int_or_none(cfg.get("multiplicity_0"))
    electrons: Optional[int] = None
    if neutral_electrons is not None and charge is not None:
        electrons = int(neutral_electrons) - charge

    kwargs: Dict[str, Any] = {
        "method": _text(cfg.get("functional")),
        "basis": main_basis,
        "dispersion": _text(cfg.get("disp_corr")),
        "solvent": _text(cfg.get("solvent")),
        "solvent_model": _text(cfg.get("implicit_solvation_model")),
    }
    if relativity:
        kwargs["relativity"] = relativity
    if charge is not None:
        kwargs["charge"] = charge
    if mult is not None:
        kwargs["mult"] = mult
    if electrons is not None:
        kwargs["electrons"] = electrons
    if metals:
        kwargs["metals"] = metals
    # TDDFT_TDA is a real, explicitly set CONTROL key: stating it closes the
    # "tda-not-stated" rung the same way the spec kwarg does.
    if _text(cfg.get("TDDFT_TDA")):
        kwargs["tda"] = _text(cfg.get("TDDFT_TDA")).lower() == "true"

    steps: List[Dict[str, Any]] = []
    method = _text(cfg.get("method")).lower()
    if method in ("classic", "manually"):
        # A classic/manually run is ONE ORCA input that always optimises and
        # always frequency-checks: CONTROL validates ``geom_opt`` to an OPT
        # family keyword (control_validator._as_geom_opt) and ``freq_type`` to
        # FREQ/numFREQ (_as_freq_type, default FREQ), and ``xyz_io`` writes
        # both into the same input. Emit it as the SEQUENCE the chain rules
        # key on (``orca_opt`` then ``orca_freq``) -- one joined step would
        # reach no chain rule, and the rules are about that order.
        steps.append({"step": "orca_opt", "label": f"CONTROL/{method}",
                      "kwargs": kwargs})
        # The conditions the frequency step runs at: xyz_io._build_freq_block
        # writes "%freq Temp <temperature>" from CONTROL into every input, and
        # DELFIN sets no pressure, so ORCA's 1 atm applies -- stated here, not
        # left for the rule to call implicit.
        freq_kwargs = dict(kwargs)
        freq_kwargs["freq_temp"] = _text(cfg.get("temperature")) or "298.15"
        freq_kwargs["freq_pressure"] = "1.0"
        steps.append({"step": "orca_freq", "label": "CONTROL/freq",
                      "kwargs": freq_kwargs})
    elif method == "occupier":
        steps.append({"step": "occupier", "label": "CONTROL/OCCUPIER",
                      "kwargs": kwargs})
    if _text(cfg.get("ESD_modul")).lower() == "yes":
        steps.append({"step": "esd", "label": "CONTROL/ESD", "kwargs": dict(kwargs)})
    if not steps:
        # xTB-only or module-only runs still carry a level of theory worth
        # checking; one anonymous step keeps the rules reachable.
        steps.append({"step": "control", "label": "CONTROL", "kwargs": kwargs})
    spec: Dict[str, Any] = {"steps": steps}
    if adapter_notes:
        # Surfaced by science_gate() as warnings; an unchecked rule must be
        # visible, never silent.
        spec["_adapter_notes"] = adapter_notes
    return spec


# ---------------------------------------------------------------------------
# calc_description (api.orca_check_input) -> spec
# ---------------------------------------------------------------------------

_REL_WORDS = frozenset({"zora", "dkh", "dkh2", "x2c"})
_DISP_WORDS = frozenset({"d2", "d3", "d3bj", "d3zero", "d4", "d30", "d3tz",
                         "abc", "atm", "novdw"})
# A single described job is one step of a chain the description does not
# see. The chain/sequencing rules (freq-after-opt, TS→IRC, one level per
# energy difference) encode multi-step structure a one-job description
# cannot express, and firing them on a description would be noise. They key
# on exact step names, so a description is deliberately mapped to
# non-sequenced names; the step-LEVEL rules (parity, relativity, diffuse
# basis, composite method, solvation) and the excited-state rungs all still
# fire, because they read kwargs, not names — except TD-DFT, whose rungs
# are about one decision on one job and are therefore kept.
_JOB_TO_STEP = {
    "opt": "described_opt", "sp": "described_sp", "energy": "described_sp",
    "freq": "described_freq", "ts": "described_ts", "irc": "described_irc",
    "tddft": "orca_tddft", "neb": "described_ts", "md": "described_opt",
}


def _squash(text: str) -> str:
    import re

    return re.sub(r"[-_\s]", "", (text or "").lower())


def _match_from_keywords(keywords: List[str], kind: str) -> Optional[str]:
    """The first described keyword that names a functional (``kind='functional'``)
    or a basis set (``kind='basis'``).

    Squash-normalised for functionals — the same normalisation
    ``control_validator._FUNCTIONALS_NOSEP`` uses — so ``wB97X-D4``,
    ``b97x_d4`` and ``WB97X D4`` all resolve. Bases match case-insensitively
    on the curated list.
    """
    try:
        from delfin.common.control_validator import (
            ORCA_BASIS_SETS,
            ORCA_FUNCTIONALS,
        )
    except Exception:  # pragma: no cover - curated lists always importable
        return None
    if kind == "functional":
        pool = {_squash(f): f for f in ORCA_FUNCTIONALS}
    elif kind == "basis":
        pool = {str(b).lower(): b for b in ORCA_BASIS_SETS}
    else:  # pragma: no cover - internal caller
        return None
    for raw in keywords or []:
        word = _text(raw)
        if not word:
            continue
        key = _squash(word) if kind == "functional" else word.lower()
        if key in pool:
            return pool[key]
    return None


def calc_description_to_spec(calc: Mapping[str, Any]) -> Dict[str, Any]:
    """Adapt an ``orca_check_input`` calc_description to a spec.

    ``elements`` may be partial, so no electron count is synthesised here:
    the parity rule needs a number the description does not guarantee.
    The multiplicity, charge, method, basis, dispersion, relativity and
    solvation facts it does guarantee are all mapped.
    """
    c: Dict[str, Any] = dict(calc or {})
    keywords = [str(k) for k in (c.get("keywords") or [])]

    method = _match_from_keywords(keywords, "functional")
    basis = _match_from_keywords(keywords, "basis")
    relativity = next((k for k in keywords if _text(k).lower() in _REL_WORDS), "")
    dispersion = next((k for k in keywords if _text(k).lower() in _DISP_WORDS), "")

    solvent = model = ""
    for word in keywords:
        bare = _text(word)
        head = bare.split("(", 1)[0].strip().upper()
        if head in {"CPCM", "SMD", "CPCMC", "ALPB", "GBSA", "DDCOSMO", "COSMORS"}:
            model = head
            if "(" in bare:
                solvent = bare.split("(", 1)[1].rstrip(")").strip()
            break

    kwargs: Dict[str, Any] = {}
    if method:
        kwargs["method"] = str(method)
    if basis:
        kwargs["basis"] = str(basis)
    if _text(dispersion):
        kwargs["dispersion"] = str(dispersion)
    if _text(relativity):
        kwargs["relativity"] = _text(relativity).lower()
    if solvent:
        kwargs["solvent"] = solvent
    if model:
        kwargs["solvent_model"] = model
    charge = _as_int_or_none(c.get("charge"))
    mult = _as_int_or_none(c.get("mult"))
    if charge is not None:
        kwargs["charge"] = charge
    if mult is not None:
        kwargs["mult"] = mult
    elements = [str(e) for e in (c.get("elements") or []) if str(e).strip()]
    if elements:
        # _should_use_rel ignores non-transition-metals, so passing the full
        # element list is safe and reuses DELFIN's own classification.
        kwargs["metals"] = elements
    tddft_block = (c.get("blocks") or {}).get("tddft")
    if isinstance(tddft_block, Mapping) and "tda" in tddft_block:
        kwargs["tda"] = bool(tddft_block.get("tda"))
    elif any(_text(k).upper() == "TDA" for k in keywords):
        kwargs["tda"] = True

    job = _text(c.get("job")).lower()
    step = _JOB_TO_STEP.get(job, "orca_sp")
    return {"steps": [{"step": step, "label": f"description/{job or 'sp'}",
                       "kwargs": kwargs}]}


# ---------------------------------------------------------------------------
# the gate
# ---------------------------------------------------------------------------


def format_finding(finding: Dict[str, Any]) -> str:
    """One line per finding, prefixed by its rule id for greppability."""
    return "science[{0}] ({1}, step {2}): {3}".format(
        finding.get("rule"), finding.get("level"),
        finding.get("step"), finding.get("message"))


def _gate_unavailable(reason: str) -> Dict[str, Any]:
    """The refusal shape for a gate that could not examine its input.

    One definition, used by every fail-closed branch: an input the rules
    never read is refused with ``gate_error`` set, never reported clean.
    """
    detail = f"science rules could not run ({reason}); refusing to pass the " \
             "input unexamined"
    return {"findings": [], "errors": [], "warnings": [],
            "gate_error": reason, "error_messages": [detail],
            "warning_messages": []}


def science_gate(spec: Dict[str, Any]) -> Dict[str, Any]:
    """Run the single science-rule entry point over *spec*; fail closed.

    Returns ``{"findings": [...], "errors": [...], "warnings": [...],
    "gate_error": str | None}``.  ``errors`` holds level-``error`` findings
    (and, on failure of the engine itself, the refusal reason); any engine
    failure is reported as an error, never as a clean pass.
    """
    if not isinstance(spec, dict):
        return _gate_unavailable(
            f"a spec must be a dict, got {type(spec).__name__}")
    steps = spec.get("steps")
    if not isinstance(steps, list) or not steps:
        # An unexamined spec is not a clean one: _science.scientific_lint
        # walks ``spec["steps"]`` and returns [] for anything else, and every
        # caller reads [] as "no findings". Passing that on would report an
        # input clean because it was never looked at.
        return _gate_unavailable(
            "no steps to examine (an empty or step-less spec lints clean "
            "only because nothing was read)")
    try:
        from delfin.tools._science import scientific_lint

        source = spec
        findings = [
            {"step": f.step, "level": f.level, "rule": f.rule,
             "message": f.message}
            for f in scientific_lint(source)
        ]
        for note in source.get("_adapter_notes") or []:
            findings.append({"step": "adapter", "level": "warning",
                             "rule": "adapter-incomplete",
                             "message": str(note)})
    except Exception as exc:  # noqa: BLE001 - the gate fails closed
        return _gate_unavailable(f"{type(exc).__name__}: {exc}")

    errors = [f for f in findings if str(f.get("level")) == "error"]
    warnings = [f for f in findings if str(f.get("level")) != "error"]
    return {
        "findings": findings,
        "errors": errors,
        "warnings": warnings,
        "gate_error": None,
        "error_messages": [format_finding(f) for f in errors],
        "warning_messages": [format_finding(f) for f in warnings],
    }
