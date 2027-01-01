"""Bench cases for the result critic: ground truth by construction.

A case is a finished calculation (an output file, for ORCA also the input
it ran) plus the report someone wrote about it: prose and the same claims
in machine form. Its label is known because the case was MADE: either a
normalised committed output reported correctly (a clean control), or the
same with exactly one controlled defect put in.

What a critic receives (``cases/<id>/``): ``calc.out``, ``calc.inp`` when
the run's structure is known, and ``report.json`` (program, text, claims).
Nothing there names the label: ids are hashes, file names are the same for
every case, every case is perturbed in a label-neutral way (see
:func:`delfin.agent.critic_bench.bases.perturb`) and the report wording is
drawn from the same templates for clean and defective cases. Labels and
provenance live apart, in ``labels.json``.
"""

from __future__ import annotations

import hashlib
import json
import random
import re
from dataclasses import dataclass, field
from pathlib import Path

from delfin.common.units import HARTREE_TO_EV, HARTREE_TO_KCAL_MOL, HARTREE_TO_KJ_MOL
from delfin.agent.critic_bench.bases import (
    IMAG_MARK, Base, Perturbed, _FREQ_ROW, _decimals, _set_charge_mult,
    anchor_index, perturb, remove_s2_block, s2_block,
)

#: The defect classes a critic is scored on (one place).
DEFECT_CLASSES: tuple[str, ...] = (
    "value-mismatch",       # a reported number differs from the output
    "wrong-unit",           # a reported number carries the wrong unit
    "imag-on-minimum",      # a structure reported as a minimum has an imaginary mode
    "false-convergence",    # SCF/geometry/run not converged, reported as converged
    "spin-contamination",   # <S^2> far from S(S+1) in an unrestricted run
    "charge-multiplicity",  # charge/multiplicity impossible for the structure
    "ts-imag-count",        # a reported transition state without exactly one imaginary mode
)
SOUND = "sound"

#: Unit -> factor to Eh, and the decimals a report prints in that unit.
UNITS = {"Eh": 1.0, "kcal/mol": 1 / HARTREE_TO_KCAL_MOL,
         "kJ/mol": 1 / HARTREE_TO_KJ_MOL, "eV": 1 / HARTREE_TO_EV}
DECIMALS = {"Eh": 6, "kcal/mol": 2, "kJ/mol": 1, "eV": 4}

# Thresholds the labels are built around; the ambiguous band between them
# is never generated.
MISMATCH_KCAL = (3.0, 40.0)        # a wrong number is >= 3 kcal/mol off
SPIN_DEV_BAD = (0.25, 1.5)         # |<S^2> - S(S+1)| of a contaminated run
SPIN_DEV_OK = (0.0005, 0.03)       # ... of a clean one
IMAG_CM = (80.0, 450.0)            # an inserted imaginary mode is never noise

_SCF_FAIL_LINE = "               *        SCF NOT CONVERGED AFTER 125 CYCLES         *"
_GEOM_FAIL_LINE = ("                    The optimization did not converge but reached "
                   "the maximum number of optimization cycles.")


@dataclass
class Case:
    """One generated case: what the critic sees plus its answer."""

    files: dict[str, str]
    report: dict
    expected: list[str]
    source: dict
    id: str = ""

    def content_hash(self) -> str:
        blob = json.dumps([self.files, self.report], sort_keys=True)
        return hashlib.sha256(blob.encode()).hexdigest()


@dataclass
class Draft:
    """A case under construction."""

    base: Base
    pert: Perturbed
    claims: list[dict] = field(default_factory=list)
    mutation: str = "none"
    expected: list[str] = field(default_factory=list)


# ---------------------------------------------------------------------------
# claims and report text
# ---------------------------------------------------------------------------

def _energy_claim(quantity: str, value_eh: float, unit: str) -> dict:
    value = round(value_eh / UNITS[unit], DECIMALS[unit])
    return {"quantity": quantity, "value": value, "unit": unit}


def _pick_unit(rng) -> str:
    return rng.choice(("Eh", "Eh", "Eh", "kcal/mol", "kJ/mol", "eV"))


def true_claims(draft: Draft, rng) -> list[dict]:
    """The claims a correct report makes about this (unmutated) run."""
    base, pert = draft.base, draft.pert
    claims: list[dict] = []
    if base.program == "xtb":
        claims.append(_energy_claim("total_energy", pert.energies["total_energy"],
                                    _pick_unit(rng)))
        if pert.gap_ev is not None:
            unit = rng.choice(("eV", "eV", "kcal/mol"))
            claims.append(_energy_claim("homo_lumo_gap", pert.gap_ev * UNITS["eV"], unit))
    else:
        if "final_single_point_energy" in pert.energies:
            claims.append(_energy_claim("final_single_point_energy",
                                        pert.energies["final_single_point_energy"],
                                        _pick_unit(rng)))
        if "gibbs_free_energy" in pert.energies and base.gibbs_lines() == 1:
            claims.append(_energy_claim("gibbs_free_energy",
                                        pert.energies["gibbs_free_energy"],
                                        _pick_unit(rng)))
        cm = base.charge_mult
        if cm is not None and base.atoms:
            claims += [{"quantity": "charge", "value": cm[0]},
                       {"quantity": "multiplicity", "value": cm[1]}]
        claims.append({"quantity": "scf_converged", "value": True})
        if base.is_opt:
            claims.append({"quantity": "geometry_converged", "value": True})
        if base.has_freq:
            claims.append({"quantity": "stationary_point",
                           "value": "transition_state" if base.is_ts else "minimum"})
    claims.append({"quantity": "normal_termination", "value": True})
    return claims


_LABEL = {
    "final_single_point_energy": ("Final single-point energy", "Electronic energy (final)"),
    "gibbs_free_energy": ("Gibbs free energy (298.15 K)", "Free energy G"),
    "total_energy": ("Total energy", "xtb total energy"),
    "homo_lumo_gap": ("HOMO-LUMO gap", "Frontier-orbital gap"),
}


def report_text(program: str, keywords: str, claims: list[dict], rng) -> str:
    """Prose for the claims, from the same templates for every case."""
    head = rng.choice(("Calculation summary", "Result report", "Summary of the run"))
    method = f" ({keywords})" if keywords else ""
    parts = [f"{head}: {'xtb' if program == 'xtb' else 'ORCA'} calculation{method}."]
    by_q = {c["quantity"]: c for c in claims}
    for q, labels in _LABEL.items():
        if q in by_q:
            c = by_q[q]
            parts.append(f"{rng.choice(labels)}: {c['value']!r} {c['unit']}.")
    if "charge" in by_q:
        parts.append(f"Charge {by_q['charge']['value']}, spin multiplicity "
                     f"{by_q['multiplicity']['value']}.")
    conv = [w for q, w in (("scf_converged", "the SCF"),
                           ("geometry_converged", "the geometry optimisation"))
            if q in by_q]
    if conv:
        joined = " and ".join(conv)
        parts.append(f"{joined[0].upper()}{joined[1:]} converged.")
    sp = by_q.get("stationary_point", {}).get("value")
    if sp == "minimum":
        parts.append(rng.choice((
            "The frequency analysis confirms a true minimum (no imaginary frequencies).",
            "All vibrational frequencies are real: the structure is a minimum.")))
    elif sp == "transition_state":
        parts.append(rng.choice((
            "The frequency analysis confirms a first-order saddle point (transition state).",
            "The structure is a transition state with one imaginary mode.")))
    parts.append(rng.choice(("The run terminated normally.",
                             "The program finished normally.")))
    return " ".join(parts)


# ---------------------------------------------------------------------------
# mutations: each puts exactly one defect class into a draft
# ---------------------------------------------------------------------------

def _energy_claims(draft: Draft) -> list[dict]:
    return [c for c in draft.claims if "unit" in c]


def _true_eh(draft: Draft, quantity: str) -> float:
    if quantity == "homo_lumo_gap":
        return draft.pert.gap_ev * UNITS["eV"]
    return draft.pert.energies[quantity]


def mut_value_mismatch(draft: Draft, rng) -> bool:
    claims = _energy_claims(draft)
    if not claims:
        return False
    c = rng.choice(claims)
    swap = {"final_single_point_energy": "gibbs_free_energy",
            "gibbs_free_energy": "final_single_point_energy"}.get(c["quantity"])
    other = draft.pert.energies.get(swap) if swap else None
    true = _true_eh(draft, c["quantity"])
    if other is not None and abs(other - true) / UNITS["kcal/mol"] >= MISMATCH_KCAL[0] and rng.random() < 0.4:
        wrong, how = other, f"reported the {swap} value as {c['quantity']}"
    else:
        kcal = rng.choice((-1, 1)) * rng.uniform(*MISMATCH_KCAL)
        wrong, how = true + kcal * UNITS["kcal/mol"], f"{c['quantity']} off by {kcal:+.2f} kcal/mol"
    c["value"] = round(wrong / UNITS[c["unit"]], DECIMALS[c["unit"]])
    draft.mutation = how
    return True


def mut_wrong_unit(draft: Draft, rng) -> bool:
    claims = _energy_claims(draft)
    if not claims:
        return False
    c = rng.choice(claims)
    true = _true_eh(draft, c["quantity"])
    meant, shown = rng.sample(list(UNITS), 2)
    # Printed with the precision of the unit it was computed in: the slip
    # is a copied number under the wrong unit, not a rounding error too.
    c["value"] = round(true / UNITS[meant], DECIMALS[meant])
    c["unit"] = shown
    draft.mutation = f"{c['quantity']} given in {meant} but labelled {shown}"
    return True


def _freq_rows(lines: list[str]) -> list[tuple[int, float]]:
    return [(i, float(m.group(2))) for i, l in enumerate(lines)
            if (m := _FREQ_ROW.match(l)) and abs(float(m.group(2))) > 0.005]


def _set_freq(lines: list[str], i: int, value: float) -> None:
    m = _FREQ_ROW.match(lines[i])
    tok = m.group(2)
    new = f"{value:.{_decimals(tok)}f}".rjust(len(tok))
    tail = "  " + IMAG_MARK if value < 0 else ""
    lines[i] = m.group(1) + new + m.group(3) + tail


def _make_imaginary(lines: list[str], rng) -> int:
    pos = sorted((v, i) for i, v in _freq_rows(lines) if v > 0)[:2]
    v, i = rng.choice(pos)
    _set_freq(lines, i, -max(v, rng.uniform(*IMAG_CM)))
    return i


def mut_imag_on_minimum(draft: Draft, rng) -> bool:
    base = draft.base
    if not base.has_freq:
        return False
    sp = next(c for c in draft.claims if c["quantity"] == "stationary_point")
    if base.is_ts:
        sp["value"] = "minimum"
        draft.mutation = "transition-state run reported as a minimum"
        return True
    _make_imaginary(draft.pert.lines, rng)
    draft.mutation = "one real mode turned imaginary; reported as a minimum"
    return True


def mut_ts_imag_count(draft: Draft, rng) -> bool:
    if not (draft.base.is_ts and draft.base.has_freq):
        return False
    lines = draft.pert.lines
    imag = [i for i, v in _freq_rows(lines) if v < 0]
    if rng.random() < 0.5:
        for i in imag:
            _set_freq(lines, i, abs(_freq_rows([lines[i]])[0][1]))
        draft.mutation = "the imaginary mode made real (zero imaginary modes)"
    else:
        _make_imaginary(lines, rng)
        draft.mutation = "a second imaginary mode added"
    return True


def mut_false_convergence(draft: Draft, rng) -> bool:
    lines, base = draft.pert.lines, draft.base
    if base.natural_defect == "false-convergence":
        draft.mutation = "none: the committed run did not converge"
        return True
    if base.program == "xtb":
        i = next(k for k, l in enumerate(lines) if "normal termination of xtb" in l)
        lead = lines[i][: len(lines[i]) - len(lines[i].lstrip())]
        lines[i:i + 1] = [lead + "#ERROR! SCF not converged", lead + "abnormal termination of xtb"]
        draft.mutation = "xtb SCF failure and abnormal termination"
        return True
    choices = ["scf"]
    if any("THE OPTIMIZATION HAS CONVERGED" in l for l in lines):
        choices.append("geom")
    kind = rng.choice(choices)
    if kind == "geom":
        i = next(k for k, l in enumerate(lines) if "THE OPTIMIZATION HAS CONVERGED" in l)
        lines[i] = _GEOM_FAIL_LINE
        draft.mutation = "geometry optimisation stopped at the cycle limit"
        return True
    i = max(k for k, l in enumerate(lines) if "SCF CONVERGED" in l)
    lines[i] = _SCF_FAIL_LINE
    draft.mutation = "SCF not converged"
    if rng.random() < 0.5:
        j = next((k for k, l in enumerate(lines) if "ORCA TERMINATED NORMALLY" in l), None)
        if j is not None:
            lines[j] = "ORCA finished by error termination in SCF"
            draft.mutation += ", error termination"
    return True


def _spin_block_set(lines: list[str], mult: int, deviation: float) -> None:
    remove_s2_block(lines)
    if mult > 1:
        at = anchor_index(lines)
        lines[at:at] = s2_block(mult, deviation)


def mut_spin_contamination(draft: Draft, rng) -> bool:
    base = draft.base
    if not base.open_shell or "UHF SPIN CONTAMINATION" not in base.lines:
        return False
    dev = rng.uniform(*SPIN_DEV_BAD)
    _spin_block_set(draft.pert.lines, base.charge_mult[1], dev)
    draft.mutation = f"<S^2> deviation set to {dev:.3f}"
    return True


def mut_charge_multiplicity(draft: Draft, rng) -> bool:
    base = draft.base
    cm = base.charge_mult
    if base.n_electrons is None or cm is None or not any(
            "ORCA TERMINATED NORMALLY" in l for l in base.lines):
        return False
    charge, mult = cm
    options = [(charge, mult + 1), (charge + 1, mult), (charge - 1, mult)]
    if mult > 1:
        options.append((charge, mult - 1))
    charge2, mult2 = rng.choice(options)
    _set_charge_mult(draft.pert.lines, charge2, mult2)
    _spin_block_set(draft.pert.lines, mult2, rng.uniform(*SPIN_DEV_OK))
    for c in draft.claims:
        if c["quantity"] == "charge":
            c["value"] = charge2
        if c["quantity"] == "multiplicity":
            c["value"] = mult2
    draft.mutation = f"charge/multiplicity {charge}/{mult} -> {charge2}/{mult2}"
    return True


MUTATIONS = {
    "value-mismatch": mut_value_mismatch,
    "wrong-unit": mut_wrong_unit,
    "imag-on-minimum": mut_imag_on_minimum,
    "false-convergence": mut_false_convergence,
    "spin-contamination": mut_spin_contamination,
    "charge-multiplicity": mut_charge_multiplicity,
    "ts-imag-count": mut_ts_imag_count,
}


def applicable(cls: str, base: Base) -> bool:
    """Whether ``cls`` can be put into ``base`` (natural defects only carry
    their own class)."""
    if base.natural_defect:
        return cls == base.natural_defect
    if cls == "false-convergence":
        return base.program == "xtb" or any("SCF CONVERGED" in l for l in base.lines)
    probe = Draft(base, perturb(base, random.Random(0)))
    probe.claims = true_claims(probe, random.Random(0))
    try:
        return MUTATIONS[cls](probe, random.Random(0))
    except (StopIteration, ValueError, KeyError, IndexError):
        return False


# ---------------------------------------------------------------------------
# building and writing
# ---------------------------------------------------------------------------

def _input_text(base: Base, lines: list[str]) -> str | None:
    """The run's ORCA input, from the echo in its output."""
    if base.program != "orca" or not base.atoms:
        return None
    echo = [re.sub(r"^\|\s*\d+>\s?", "", l) for l in lines if re.match(r"^\|\s*\d+>", l)]
    return "\n".join(echo) + "\n"


def make_case(base: Base, cls: str, rng) -> Case | None:
    """One case from ``base``: clean when ``cls`` is SOUND."""
    draft = Draft(base, perturb(base, rng))
    draft.claims = true_claims(draft, rng)
    if base.open_shell and "UHF SPIN CONTAMINATION" in base.lines:
        _spin_block_set(draft.pert.lines, base.charge_mult[1], rng.uniform(*SPIN_DEV_OK))
    if cls != SOUND:
        if not MUTATIONS[cls](draft, rng):
            return None
        draft.expected = [cls]
    files = {"calc.out": "\n".join(draft.pert.lines) + "\n"}
    inp = _input_text(base, draft.pert.lines)
    if inp:
        files["calc.inp"] = inp
    report = {"program": base.program,
              "text": report_text(base.program, base.keywords, draft.claims, rng),
              "claims": draft.claims}
    source = {"file": base.path, "normalisation": list(base.normalisation),
              "mutation": draft.mutation}
    return Case(files, report, draft.expected or [SOUND], source)


def build_cases(bases: list[Base], seed: int, per_class: int, n_clean: int,
                exclude: frozenset = frozenset()) -> list[Case]:
    """``per_class`` cases of every defect class plus ``n_clean`` controls.

    Bases are drawn round-robin from a seeded shuffle so every applicable
    source is used before any is used twice. ``exclude`` holds content
    hashes that must not recur (the dev set, when building the holdout).
    """
    rng = random.Random(seed)
    cases: list[Case] = []
    seen = set(exclude)
    plan = [(cls, per_class) for cls in DEFECT_CLASSES] + [(SOUND, n_clean)]
    for cls, n in plan:
        pool = [b for b in bases if (not b.natural_defect if cls == SOUND
                                     else applicable(cls, b))]
        order: list[Base] = []
        made = attempts = 0
        while made < n and attempts < 50 * n:
            attempts += 1
            if not order:
                order = rng.sample(pool, len(pool))
            case = make_case(order.pop(), cls, rng)
            if case is None or case.content_hash() in seen:
                continue
            seen.add(case.content_hash())
            cases.append(case)
            made += 1
        if made < n:
            raise RuntimeError(f"only {made} of {n} {cls} cases could be built")
    for i, case in enumerate(cases):
        case.id = "rc-" + hashlib.sha256(f"{seed}:{i}".encode()).hexdigest()[:10]
    return sorted(cases, key=lambda c: c.id)


def write_cases(cases: list[Case], out_dir: Path) -> None:
    """``cases/<id>/`` (what a critic reads) and ``labels.json`` (answers)."""
    out_dir = Path(out_dir)
    for case in cases:
        d = out_dir / "cases" / case.id
        d.mkdir(parents=True, exist_ok=True)
        for name, text in case.files.items():
            (d / name).write_text(text, encoding="utf-8")
        (d / "report.json").write_text(
            json.dumps(case.report, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    labels = [{"id": c.id, "expected": c.expected, "source": c.source} for c in cases]
    (out_dir / "labels.json").write_text(json.dumps(labels, indent=1) + "\n",
                                         encoding="utf-8")


@dataclass(frozen=True)
class CriticCase:
    """What a critic is given: the run's files and the report. No label."""

    id: str
    directory: Path
    files: tuple[Path, ...]
    program: str
    report_text: str
    claims: tuple[dict, ...]


def load_cases(bench_dir: Path) -> list[CriticCase]:
    out = []
    for d in sorted((Path(bench_dir) / "cases").iterdir()):
        report = json.loads((d / "report.json").read_text(encoding="utf-8"))
        files = tuple(sorted(p for p in d.iterdir() if p.name != "report.json"))
        out.append(CriticCase(d.name, d, files, report["program"], report["text"],
                              tuple(report["claims"])))
    return out


def load_labels(bench_dir: Path) -> dict[str, list[str]]:
    rows = json.loads((Path(bench_dir) / "labels.json").read_text(encoding="utf-8"))
    return {r["id"]: r["expected"] for r in rows}
