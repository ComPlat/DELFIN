"""P2 chain-consistency realism rules for the scientific lint.

Called from delfin.tools._science.scientific_lint — the single entry
point. These rules are SPEC-LEVEL: they need the sequence of steps
(level consistency, freq after opt, one solvent through the chain), so
they run over the walked step list, not on one step's kwargs.

Sources:
- Same level of theory per energy difference: DELFIN wave-20 rule
  "compare methods, not programs" (a total energy compares only within
  one functional/basis/dispersion/solvent); ZPE/thermal corrections
  valid on a strongly converged geometry at the optimisation level —
  J. Chem. Theory Comput. 2021, 17, DOI 10.1021/acs.jctc.1c00474.
- Rule 1 and Rule 8 keep to what the physics requires, not to one level
  for the whole chain. The composite protocol -- geometry and frequencies
  at a cheap level, the electronic energy from a single point at a higher
  one, G = E_SP(high) + G_corr(low) -- is established practice:
  M. Bursch, J.-M. Mewes, A. Hansen, S. Grimme, "Best-Practice DFT
  Protocols for Basic Molecular Computational Chemistry", Angew. Chem.
  Int. Ed. 2022, 61, e202205735, DOI 10.1002/anie.202205735. The same
  paper uses an implicit-solvation single point on a gas-phase geometry.
  Its limits, which these rules do not check: the low level must give a
  reasonable geometry (the single point cannot repair a wrong structure),
  and the thermal correction assumes the two levels share one potential
  energy surface shape near the minimum; for floppy systems, weak
  interactions or strong solvent effects on the geometry the paper
  recommends optimising at the higher level or in solvent. A level or
  solvent difference between a single point (or a TD-DFT step) and the
  geometry it uses is therefore an ``info``, never a warning.
- Thermochemistry at explicit T/P: ORCA 6.1.1 manual §4.7 (ideal-gas
  statistical mechanics; defaults 298.15 K, 1 atm).
- TS needs a frequency check and an IRC to both minima: DELFIN's own TS
  adapters delfin/tools/adapters/orca_ts_adapters.py — orca_ts_opt,
  orca_ts_freq_check, orca_ts_irc; the IRC fails closed with
  irc_endpoints=None when no endpoints are reached (:294-298).
"""

from __future__ import annotations

from typing import Any, Dict, List

from delfin.tools._science import ScienceFinding, _is_placeholder

# Rule 1 (a): a step that uses the geometry of an earlier step must run at
# that step's level -- frequencies (ZPE, thermal corrections) at the level
# of the optimisation they sit on, a TS check and an IRC at the level of
# the TS optimisation.
_GEOMETRY_OF = {"orca_freq": frozenset({"orca_opt", "orca_opt_freq"}),
                "orca_ts_freq_check": frozenset({"orca_ts_opt"}),
                "orca_ts_irc": frozenset({"orca_ts_opt"})}
# Rule 1 (b): the terms of ONE energy difference share one level -- every
# single point with every other, every thermal correction (a Gibbs energy
# from a frequency run) with every other.
_ENERGY_TERM = {"orca_sp": "single point", "orca_freq": "thermal correction",
                "orca_opt_freq": "thermal correction",
                "orca_ts_freq_check": "thermal correction"}
# Steps that produce a geometry the later steps use.
_GEOMETRY_STEPS = frozenset({"orca_opt", "orca_opt_freq", "orca_ts_opt"})
# Steps that may run at another level than their geometry by design (the
# composite protocol, a TD-DFT functional on a ground-state geometry): a
# difference is an info, not a warning.
_ON_A_GEOMETRY = frozenset({"orca_sp", "orca_tddft"})
# Optimisations that owe a frequency calculation (Rule 2).
_OPT_STEP_NAMES = frozenset({"orca_opt", "orca_opt_freq"})
_FREQ_STEP_NAMES = frozenset({"orca_freq", "orca_opt_freq"})
#: Solvent values that state the gas phase explicitly. An EMPTY solvent is
#: inherited at runtime and compares with nothing.
_GAS = frozenset({"gas", "gas phase", "gas-phase", "vacuum", "none"})
_TS_OPT = "orca_ts_opt"
_TS_CHECK = "orca_ts_freq_check"
_TS_IRC = "orca_ts_irc"


def _norm(v: Any) -> str:
    # Control bytes never reach a finding message: the value comes from the
    # person's own CONTROL text, and the message rides into the submit
    # verdict (calc_policy summary/reason) and the security-event log. The
    # same C0/CSI/OSC strip the REPL renders apply — reused, not a second
    # regex (delfin/agent/repl_render.strip_control).
    from delfin.agent.repl_render import strip_control
    stripped = strip_control(str(v))
    return stripped.strip().lower() if v is not None and not _is_placeholder(v) else ""


#: The parameters that identify one level of theory. The integration grid
#: belongs here: ORCA energies computed at different DefGrid schemes
#: differ (DefGrid2 is the shipped default — dictionary grid.defgrid2,
#: "defaults": "default since ORCA 5.0", manual §2.10), so a chain that
#: switches the grid mid-way does not yield comparable energy
#: differences.
_LEVEL_KEYS = ("method", "basis", "dispersion", "solvent",
               "solvent_model", "grid")


def _level(kwargs: Dict[str, Any]) -> tuple:
    """The :data:`_LEVEL_KEYS` tuple that identifies one level of theory;
    empty entries mean 'inherited at runtime', i.e. not comparable."""
    return tuple(_norm(kwargs.get(k)) for k in _LEVEL_KEYS)


def _differing(a: tuple, b: tuple) -> List[tuple]:
    """``(key, a, b)`` for the level entries BOTH steps state concretely."""
    return [(k, x, y) for k, x, y in zip(_LEVEL_KEYS, a, b) if x and y and x != y]


def _solvent(kw: Dict[str, Any]) -> str:
    s = _norm(kw.get("solvent"))
    return "gas phase" if s in _GAS else s


def _references(name: str, last: Dict[str, tuple],
                term_seen: Dict[str, tuple], st: Dict[str, Any],
                by_label: Dict[str, tuple]) -> List[tuple]:
    """``(severity, why, label, kwargs)`` of every earlier step this one
    must be compared with (Rules 1 and 8 share the pairing).

    A step that names its partners (``pairs_with``: the adapter knows an
    ESD state job pairs with ESD's S0, a rate job with the states whose
    Hessians it reads) is compared with those instead of its group."""
    refs: List[tuple] = []
    named = [by_label[lab] for lab in st.get("pairs_with") or () if lab in by_label]
    if named:
        why = str(st.get("pairs_why") or "depends on")
        return [("warning", why, e[1], e[2]) for e in named]
    wanted = _GEOMETRY_OF.get(name)
    if wanted:
        geo = max((last[k] for k in wanted if k in last),
                  key=lambda r: r[0], default=None)
        if geo:
            refs.append(("warning", "uses the geometry of", geo[1], geo[2]))
    group = _ENERGY_TERM.get(name)
    if group and group in term_seen:
        refs.append(("warning", f"enters one energy difference ({group}s) "
                     "with", term_seen[group][1], term_seen[group][2]))
    if name in _ON_A_GEOMETRY:
        geo = max((last[k] for k in _GEOMETRY_STEPS if k in last),
                  key=lambda r: r[0], default=None)
        if geo:
            refs.append(("info", "runs on the geometry of", geo[1], geo[2]))
    return refs


_COMPOSITE_NOTE = (
    "a single point or TD-DFT step at another level than its geometry is "
    "the composite protocol, G = E_SP(high) + G_corr(low) (Bursch et al., "
    "Angew. Chem. Int. Ed. 2022, DOI 10.1002/anie.202205735) -- intended "
    "when the cheap level gives the right structure")


def lint_chain(steps: List[Dict[str, Any]]) -> List[ScienceFinding]:
    """Rules 1, 2, 8, 9 over one walked step sequence (trunk or branch)."""
    out: List[ScienceFinding] = []
    last: Dict[str, tuple] = {}       # step name -> (index, label, kwargs)
    term_seen: Dict[str, tuple] = {}  # energy-term group -> (index, label, kwargs)
    by_label: Dict[str, tuple] = {}   # label -> (index, label, kwargs)
    opt_pending: List[str] = []       # labels of orca_opt without a freq yet
    ts_pending: List[str] = []        # labels of orca_ts_opt
    await_irc: List[str] = []         # TS labels frequency-checked, IRC owed
    ts_check_seen = False

    for index, st in enumerate(steps):
        if not isinstance(st, dict):
            continue
        name = _norm(st.get("step") or st.get("name") or "")
        label = str(st.get("label") or name or "?")
        kw = st.get("kwargs", {}) or {}
        refs = _references(name, last, term_seen, st, by_label)

        # ── Rule 1: one level of theory where the physics needs one ──
        # (a) a step at the level of the geometry it uses, (b) the terms of
        # one energy difference at one level; a single point / TD-DFT step
        # at another level than its geometry is an info (composite protocol).
        lv = _level(kw)
        warned = False
        for severity, why, ref_label, ref_kw in refs:
            if severity == "info" and warned:
                continue
            differing = _differing(_level(ref_kw), lv) if any(lv) else []
            if not differing:
                continue
            changes = "; ".join(f"{k} {a} -> {b}" for k, a, b in differing)
            if severity == "warning":
                warned = True
                tail = ("the terms of one energy difference share one "
                        "level, and ZPE/thermal corrections belong to the "
                        "level the geometry was optimised at")
            else:
                tail = _COMPOSITE_NOTE
            out.append(ScienceFinding(
                label, severity, "level-consistency",
                f"step {why} {ref_label} at another level of theory "
                f"({changes}); {tail}"))

        # ── Rule 8: one solvent where the physics needs one ──
        # Same pairing as Rule 1: a gas-phase geometry with an implicit-
        # solvent single point is the composite protocol too (info).
        solvent, model = _solvent(kw), _norm(kw.get("solvent_model"))
        warned = False
        for severity, why, ref_label, ref_kw in refs:
            if severity == "info" and warned:
                continue
            ref_solvent = _solvent(ref_kw)
            ref_model = _norm(ref_kw.get("solvent_model"))
            said = []
            if solvent and ref_solvent and solvent != ref_solvent:
                said.append(f"solvent {ref_solvent} -> {solvent}")
            if model and ref_model and model != ref_model:
                said.append(f"solvent model {ref_model} -> {model}; CPCM "
                            "and SMD free energies are not comparable")
            if not said:
                continue
            warned = warned or severity == "warning"
            out.append(ScienceFinding(
                label, severity, "solvent-inconsistent",
                f"solvent changes: step {why} {ref_label} "
                f"({'; '.join(said)}); "
                + ("keep solvent and solvent model consistent where one "
                   "energy difference or one geometry is shared"
                   if severity == "warning" else _COMPOSITE_NOTE)))

        if any(lv) or _solvent(kw) or _norm(kw.get("solvent_model")):
            entry = (index, label, kw)
            by_label[label] = entry
            if name in _GEOMETRY_STEPS:
                last[name] = entry
            group = _ENERGY_TERM.get(name)
            if group:
                term_seen[group] = entry

        # ── Rule 2: frequencies after every optimisation ──
        if name in _FREQ_STEP_NAMES:
            opt_pending.clear()
        elif name in _OPT_STEP_NAMES:
            # orca_opt_freq IS its own frequency calculation — nothing pending
            opt_pending.append(label)
        if name in _FREQ_STEP_NAMES:
            # ── Rule 9: explicit conditions for thermochemistry ──
            # ORCA computes ZPE/thermal corrections at explicit T AND P
            # (defaults 298.15 K / 1 atm); both must be stated, and the
            # combined orca_opt_freq carries the same obligation (F5).
            # With neither set the whole statement is implicit; with only
            # T set, P stays implicit (F4).
            if not _norm(kw.get("freq_temp")) or not _norm(kw.get("freq_pressure")):
                out.append(ScienceFinding(
                    label, "warning", "thermochemistry-conditions-missing",
                    "thermochemistry (ZPE, thermal corrections) runs at "
                    "ORCA's default 298.15 K / 1 atm unless both are "
                    "stated — set freq_temp AND freq_pressure explicitly "
                    "so the conditions of the reported Gibbs energy are "
                    "unambiguous"))
        if name in _TS_OPT:
            ts_pending.append(label)
            ts_check_seen = False
        if name in _TS_CHECK:
            # the frequency check CLOSES its preceding TS optimisation
            # (the finding only fires if the chain ends without a check);
            # the chain still owes it an IRC to both minima
            await_irc.extend(ts_pending)
            ts_pending.clear()
            ts_check_seen = True
        if name in _TS_IRC:
            for plabel in ts_pending:
                out.append(ScienceFinding(
                    plabel, "warning", "ts-freq-missing",
                    f"TS optimisation '{plabel}' has no frequency check "
                    "before its IRC — a TS must show exactly 1 imaginary "
                    "mode before following the reaction path"))
            ts_pending.clear()
            await_irc.clear()
            if not ts_check_seen:
                out.append(ScienceFinding(
                    label, "warning", "ts-irc-missing",
                    "IRC without a prior TS frequency check — confirm the "
                    "stationary point is a TS (exactly 1 imaginary mode) "
                    "before following the reaction path to both minima"))
            ts_check_seen = False

    # End of chain: pending optimisations without a frequency calculation.
    for plabel in opt_pending:
        out.append(ScienceFinding(
            plabel, "warning", "freq-after-opt-missing",
            f"geometry optimisation '{plabel}' has no frequency calculation "
            "after it — a minimum has 0 imaginary modes; run orca_freq "
            "on the optimised geometry"))
    for plabel in ts_pending:
        out.append(ScienceFinding(
            plabel, "warning", "ts-freq-missing",
            f"TS optimisation '{plabel}' has no frequency check and no IRC — "
            "a TS must show exactly 1 imaginary mode plus an IRC to both "
            "minima"))
        out.append(ScienceFinding(
            plabel, "warning", "ts-irc-missing",
            f"TS optimisation '{plabel}' has no IRC — a TS must be followed "
            "to both minima (orca_ts_irc) to confirm the reaction path"))
    for plabel in await_irc:
        out.append(ScienceFinding(
            plabel, "warning", "ts-irc-missing",
            f"TS optimisation '{plabel}' was frequency-checked but has no "
            "IRC — a TS must be followed to both minima (orca_ts_irc) to "
            "confirm the reaction path"))
    return out


#: The rule ids this module emits. A consumer that must name CHAIN
#: findings specifically (the submit verdict: calc_policy.judge_delfin_job
#: via science_gate.chain_verdict_lines) filters on this set -- the owner
#: of the rules lists them here so no consumer keeps a second copy that
#: can drift.
CHAIN_RULES = frozenset({
    "level-consistency", "solvent-inconsistent",
    "freq-after-opt-missing", "ts-freq-missing", "ts-irc-missing",
    "thermochemistry-conditions-missing",
})


__all__ = ["lint_chain", "CHAIN_RULES"]
