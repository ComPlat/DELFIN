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

from delfin.common import relativity_table

__all__ = [
    "control_config_to_spec",
    "calc_description_to_spec",
    "science_gate",
    "format_finding",
    "chain_strict",
    "control_chain_findings",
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


_GRID_RE = None  # compiled lazily, like _squash's re import


def _declared_grid(cfg: Mapping[str, Any], input_text: str = "") -> str:
    """The integration-grid scheme this CONTROL's ORCA jobs run at.

    CONTROL has no grid key. A DefGridN token reaches a run through a
    keyword line: the geom_opt line ("OPT TIGHTSCF defgrid3" — shape
    already in tests/test_orca_workflow_contracts.py) or, when the run's
    input file states one, right there in the input text (``! ... DEFGRID3``).
    Where neither states a scheme, ORCA's own default applies — DefGrid2
    (shipped dictionary grid.defgrid2) — and the default is STATED, not
    left blank: the chain rule compares only entries both steps state
    concretely, so a blank here would make a mid-chain
    ``keyword:<job>=DefGrid3`` override invisible again. The input text is
    scanned BEFORE the default applies: the input file is where the run's
    real base grid is set, and skipping it made the adapter name a grid
    change (defgrid2 -> defgrid3) that the run never makes.
    """
    import re

    global _GRID_RE
    if _GRID_RE is None:
        _GRID_RE = re.compile(r"\bdefgrid[123]\b", re.IGNORECASE)
    for tok in _GRID_RE.findall(_text(cfg.get("geom_opt"))):
        return tok.lower()
    for tok in _GRID_RE.findall(input_text or ""):
        return tok.lower()
    return "defgrid2"


def _override_level_kwargs(cfg: Mapping[str, Any]) -> List[Dict[str, Any]]:
    """Per-job level changes CONTROL's ``keyword:<job>=`` / ``additions:
    <job>=`` entries declare, one dict per entry that names a level
    parameter (functional, orbital basis, dispersion, grid, solvation).

    The run applies these through delfin.orca's override merge (read from
    the same CONTROL text by delfin.common.orca_overrides.parse_override_
    text — reused, not re-parsed here); the chain rules cannot see a level
    change until it appears as a step, so each entry becomes one
    kwargs-delta here. A token that names no level family (Opt, RIJCOSX,
    a %block line) contributes nothing: it changes no level.
    """
    from delfin.common.orca_input import keyword_family

    fam_to_kw = {"functional": "method", "orbital basis": "basis",
                 "dispersion": "dispersion", "integration grid": "grid",
                 "implicit solvation": "solvent"}
    out: List[Dict[str, Any]] = []
    try:
        cfg_keys = list(cfg)
    except TypeError:
        return out
    for key in cfg_keys:
        text = _text(key)
        if ":" not in text:
            continue
        head, _, target = text.partition(":")
        if head.strip().lower() not in ("keyword", "addition", "additions"):
            continue
        value = cfg.get(key)
        tokens: List[str] = []
        if isinstance(value, (list, tuple)):
            for item in value:
                tokens.extend(str(item).split())
        elif value is not None:
            tokens = _text(value).split()
        delta: Dict[str, Any] = {"_target": target.strip().lower()}
        for tok in tokens:
            fam = keyword_family(tok)
            if fam in fam_to_kw:
                mapped = fam_to_kw[fam]
                if mapped == "solvent":
                    # CPCM(water): the solvent name inside the token
                    inner = tok.partition("(")[2].rstrip(")")
                    delta["solvent"] = inner.lower()
                else:
                    delta[mapped] = tok.lower()
        if len(delta) > 1:
            out.append(delta)
    # Pattern targets ("all", "S*", "*_ISC*") move EVERY matching job at
    # once; the adapter models one base level for them, so treating a
    # pattern as a mid-chain change would be a false positive. is_pattern
    # is the run's own classifier — reused, not re-guessed.
    from delfin.common.orca_overrides import is_pattern

    return [d for d in out if not is_pattern(d["_target"])]


def control_config_to_spec(config: Mapping[str, Any], *,
                           input_text: Optional[str] = None,
                           job_lines: Optional[Mapping[str, str]] = None) -> Dict[str, Any]:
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
        # The rule of the CONTROL's own parity check (delfin.common.spin_parity):
        # a SMILES that names a metal gives RDKit's hydrogens, which the built
        # structure can lack; the run start judges it on the built structure.
        # multiplicity_0 is judged whether or not the run reads it (the
        # gate's own rule; the CONTROL check only warns for an unread key).
        from delfin.common.spin_parity import smiles_count_is_exact
        if neutral_electrons is not None and not smiles_count_is_exact(smiles):
            neutral_electrons = None
            adapter_notes.append(
                "spin-parity rule not evaluated: the SMILES names a metal, so RDKit's "
                "hydrogens can differ from the built structure (the CONTROL check warns, "
                "the run start counts the built structure)")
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
        # The integration grid the run actually applies: CONTROL has no
        # grid key; a DefGridN token in the geom_opt line or in the run's
        # input file replaces ORCA's default scheme, which is DefGrid2
        # (dictionary grid.defgrid2, "defaults": "default since ORCA 5.0").
        # Stating it makes a grid change by a keyword:<job> override
        # comparable against it instead of invisible.
        "grid": _declared_grid(cfg, input_text or ""),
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
    # A keyword:<job>= override that names a level parameter changes the
    # level of THAT job only -- a mid-chain change the chain rules must
    # see. Each one becomes a step at the base level plus its own delta,
    # of the kind the job is (delfin/tools/_override_jobs.py): a redox
    # step, OCCUPIER candidate or ESD state job is an optimised energy
    # term (a warning against CONTROL/freq or ESD's S0), an ESD rate job
    # pairs with the states whose Hessians it reads, and only a vertical
    # TD-DFT check is an info. ``job_lines`` holds the jobs' own simple
    # lines where the run folder has their inputs already. The delta is
    # never carried into other steps: delfin.orca merges a named override
    # into the job of that name only (orca_overrides.override_groups), so
    # the ESD jobs and any other named job keep the base level. The steps
    # come after the base sequence, ESD included, so the base steps are
    # compared with each other at the level they really run at.
    from delfin.tools._override_jobs import override_steps

    over_freq_kwargs = dict(kwargs)
    over_freq_kwargs["freq_temp"] = _text(cfg.get("temperature")) or "298.15"
    over_freq_kwargs["freq_pressure"] = "1.0"
    steps.extend(override_steps(cfg, kwargs, over_freq_kwargs,
                                _override_level_kwargs(cfg), job_lines))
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

_REL_WORDS = frozenset(kw.lower() for kw in relativity_table.HAMILTONIAN_KEYWORDS)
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


def chain_strict() -> bool:
    """Did the person switch chain findings from warning to refusal?

    The escape hatch is theirs alone: ``DELFIN_CHAIN_STRICT`` in the
    environment, or ``chain_strict`` under ``agent`` in their own settings
    file (the same reading ``api_client._session_budget_verdict_args``
    uses for the budget). Any value outside the truthy words — including a
    plain ``0`` — keeps the default warn: a switch that fired on its own
    PRESENCE could not be turned off. FAIL-CLOSED NOTE: an unreadable
    settings file yields warn, not a refusal — this switch only ever
    tightens, so falling back to the default cannot pass anything the
    person refused.
    """
    import os

    raw = str(os.environ.get("DELFIN_CHAIN_STRICT", "")).strip().lower()
    if not raw:
        try:
            from delfin import user_settings
            raw = str(((user_settings.load_settings().get("agent") or {})
                       .get("chain_strict") or "")).strip().lower()
        except Exception:  # noqa: BLE001 - an unreadable setting is unset
            raw = ""
    return raw in ("1", "true", "yes", "on")


def chain_verdict_lines(text: str, base_dir=None,
                        geometry_text: Optional[str] = None) -> List[str]:
    """The chain findings of a CONTROL text as submit-verdict lines.

    The submit verdict is where a level/solvent/grid change in the middle
    of the chain becomes visible to the person who submits (gap
    c1-chain-findings-visible): the same findings
    ``delfin.config._science_rule_problems`` logs at validation, named per
    rule with the step and both values. ``base_dir`` and ``geometry_text``
    are what ``calc_policy.check_delfin_control`` already resolved — the
    Submit tab's geometry, else the CONTROL's ``input_file`` under
    ``base_dir`` — because the integration grid the run applies is
    declared in the input file too, and without it a base grid the input
    states is invisible to the comparison (an override would be compared
    against a guessed default: a grid change the run never makes).

    [] when the gate could not run: every submit path that lands here has
    ALREADY failed closed on the same gate one call earlier, so the
    decoration never blocks on its own account.
    """
    try:
        from delfin.config import parse_control_text
        from pathlib import Path
        input_text = ""
        if geometry_text is not None:
            input_text = geometry_text
        elif base_dir is not None:
            try:
                input_file = str(
                    parse_control_text(text).get("input_file")
                    or "input.txt").strip()
                input_text = Path(base_dir, input_file).read_text(
                    encoding="utf-8", errors="replace")
            except OSError:
                input_text = ""
        cfg = parse_control_text(text)
        from delfin.tools._override_jobs import job_simple_lines
        targets = [d["_target"] for d in _override_level_kwargs(cfg)]
        job_lines = job_simple_lines(
            Path(base_dir) if base_dir is not None else None, targets)
        return list(control_chain_findings(cfg, input_text=input_text,
                                           job_lines=job_lines))
    except Exception:  # noqa: BLE001 - verdict decoration never blocks
        return []


def control_chain_findings(config: Mapping[str, Any],
                           input_text: str = "",
                           job_lines: Optional[Mapping[str, str]] = None) -> List[str]:
    """Verdict lines naming the CHAIN findings of a parsed CONTROL config.

    One line per finding, in ``format_finding``'s shape (rule, level, the
    step it fires on, and the values that changed), filtered to the rule
    ids ``_science_rules/chain.py`` owns — that module's ``CHAIN_RULES``,
    so this never keeps a second list that can drift.

    ``input_text`` is the run's input file when the caller has read one
    (the same resolution order ``check_delfin_control`` uses); the grid
    the run applies is declared there too, and without it the adapter
    would compare an override against a guessed default.

    Where the gate itself could not run, this returns []: every submit
    path that lands here has ALREADY failed closed on the same gate one
    call earlier (``delfin.config._science_rule_problems`` through
    ``validate_control_text`` inside ``check_delfin_control``), so a
    second refusal here would mask that one's clearer message.
    """
    from delfin.tools._science_rules.chain import CHAIN_RULES

    try:
        gate = science_gate(control_config_to_spec(config or {},
                                                  input_text=input_text,
                                                  job_lines=job_lines))
    except Exception:  # noqa: BLE001 - see the fail-closed note above
        return []
    if gate.get("gate_error"):
        return []
    return [format_finding(f) for f in gate.get("warnings") or []
            if f.get("rule") in CHAIN_RULES]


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
    # ``info`` names an intended deviation (the composite protocol): it is
    # reported, never counted as a warning.
    infos = [f for f in findings if str(f.get("level")) == "info"]
    warnings = [f for f in findings
                if str(f.get("level")) not in ("error", "info")]
    return {
        "findings": findings,
        "errors": errors,
        "warnings": warnings,
        "infos": infos,
        "gate_error": None,
        "error_messages": [format_finding(f) for f in errors],
        "warning_messages": [format_finding(f) for f in warnings],
        "info_messages": [format_finding(f) for f in infos],
    }
