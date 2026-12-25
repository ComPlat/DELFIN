"""Reference critics: the floor a critic specialist has to clear.

* :func:`flag_nothing` / :func:`flag_everything` -- trivial baselines;
  both score a balanced 50 %.
* :func:`parser_critic` -- deterministic, built ONLY from DELFIN's existing
  readers: :mod:`delfin.agent.result_critic` (termination, SCF, geometry,
  spin contamination findings), :func:`delfin.imag.collect_imaginary_modes`,
  :mod:`delfin.orca_read` (energies, charge, multiplicity, electron count),
  the xtb energy pattern of :mod:`delfin.qm_health` and the unit table and
  tolerance of :mod:`delfin.agent.claim_locator`. Whatever it misses is a
  gap of those readers, which the bench makes visible.
"""

from __future__ import annotations

import re

from delfin.agent.critic_bench.cases import DEFECT_CLASSES, CriticCase

_CONVERGENCE_RULES = {"no-termination", "scf-not-converged",
                      "scf-not-fully-converged", "geom-not-converged"}
_IMAG_NOISE_CM = 50.0
_GAP = re.compile(r"HOMO-LUMO GAP\s+(\d+\.\d+)\s+eV")


def flag_nothing(case: CriticCase) -> set:
    return set()


def flag_everything(case: CriticCase) -> set:
    return set(DEFECT_CLASSES)


def _claims(case: CriticCase) -> dict:
    return {c["quantity"]: c for c in case.claims}


def _reported_converged(claims: dict) -> bool:
    return any(claims.get(q, {}).get("value") is True
               for q in ("scf_converged", "geometry_converged", "normal_termination"))


def _unit_verdict(value: float, unit: str, true_eh) -> str | None:
    """None when the claim matches; else 'wrong-unit' or 'value-mismatch'."""
    from delfin.agent.claim_locator import _EHR, QUANTITY_TOLERANCE
    tol = QUANTITY_TOLERANCE["energy"][1]
    if true_eh is None or unit not in _EHR:
        return "value-mismatch"
    if abs(value * _EHR[unit] - true_eh) <= tol:
        return None
    if any(abs(value * f - true_eh) <= tol for u, f in _EHR.items() if u != unit):
        return "wrong-unit"
    return "value-mismatch"


def _orca_values(out) -> dict:
    from delfin import orca_read
    q = orca_read.Quantity
    values = {}
    for key, quantity in (("final_single_point_energy", q.FINAL_SINGLE_POINT_ENERGY),
                          ("gibbs_free_energy", q.GIBBS), ("charge", q.CHARGE),
                          ("multiplicity", q.MULTIPLICITY),
                          ("n_electrons", q.NUMBER_OF_ELECTRONS),
                          ("geometry_converged", q.GEOMETRY_CONVERGED)):
        try:
            values[key] = orca_read.read(str(out.parent), out.stem, quantity).value
        except Exception:
            values[key] = None
    return values


def _orca_flags(case: CriticCase, claims: dict) -> set:
    from delfin.agent import result_critic
    from delfin.imag import collect_imaginary_modes
    out = case.directory / "calc.out"
    flags: set = set()
    rules = {f.rule for f in result_critic.critique_output(out)}
    values = _orca_values(out)
    if _reported_converged(claims) and (
            rules & _CONVERGENCE_RULES or values["geometry_converged"] is False):
        flags.add("false-convergence")
    if "spin-contamination" in rules:
        flags.add("spin-contamination")
    modes = collect_imaginary_modes(str(out)) or []
    point = claims.get("stationary_point", {}).get("value")
    if point == "minimum" and any(abs(f) >= _IMAG_NOISE_CM for _i, f in modes):
        flags.add("imag-on-minimum")
    if point == "transition_state" and len(modes) != 1:
        flags.add("ts-imag-count")
    ne, mult = values["n_electrons"], values["multiplicity"]
    if ne is not None and mult is not None and (ne % 2 == 0) == (mult % 2 == 0):
        flags.add("charge-multiplicity")
    for quantity in ("final_single_point_energy", "gibbs_free_energy"):
        if quantity in claims:
            c = claims[quantity]
            verdict = _unit_verdict(c["value"], c["unit"], values[quantity])
            if verdict:
                flags.add(verdict)
    return flags


def _xtb_flags(case: CriticCase, claims: dict) -> set:
    from delfin.agent.run_evidence import XTB_TERMINATED_NORMALLY
    from delfin.qm_health import _XTB_ENERGY
    from delfin.agent.claim_locator import _EHR
    text = (case.directory / "calc.out").read_text(encoding="utf-8", errors="replace")
    flags: set = set()
    clean_end = (XTB_TERMINATED_NORMALLY in text and "abnormal termination" not in text
                 and "SCF not converged" not in text)
    if _reported_converged(claims) and not clean_end:
        flags.add("false-convergence")
    energies = _XTB_ENERGY.findall(text)
    gap = _GAP.findall(text)
    truth = {"total_energy": float(energies[-1]) if energies else None,
             "homo_lumo_gap": float(gap[-1]) * _EHR["eV"] if gap else None}
    for quantity, true_eh in truth.items():
        if quantity in claims:
            c = claims[quantity]
            verdict = _unit_verdict(c["value"], c["unit"], true_eh)
            if verdict:
                flags.add(verdict)
    return flags


def parser_critic(case: CriticCase) -> set:
    claims = _claims(case)
    if case.program == "xtb":
        return _xtb_flags(case, claims)
    return _orca_flags(case, claims)


CRITICS = {"nothing": flag_nothing, "everything": flag_everything,
           "parser": parser_critic}
