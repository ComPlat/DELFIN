"""Source outputs of the result-critic bench and their normalisation.

The repository commits no output of a licensed quantum-chemistry program
(LICENSE_GUARD.md, rule family 2). Its ORCA- and xtb-format fixtures are
written in the programs' real layout so DELFIN's parsers can read them, but
several are internally inconsistent: an even-electron structure echoed as a
doublet, a transition state whose imaginary row lacks ORCA's
``***imaginary mode***`` marker, an open-shell run without the
``UHF SPIN CONTAMINATION`` block ORCA prints for every unrestricted run.

A bench case is only as good as the soundness of its starting point, so
every source passes through :func:`normalise` first. Each change it makes is
recorded in ``Base.normalisation`` and travels into the case's ``source``
record, so a reader can see exactly how far a case is from the committed
file. Sources whose content cannot be made consistent without inventing
the calculation (a single atom with vibrational modes, a file carrying
inline "synthetic value" notes) are not listed.

Scope stated plainly: the fixtures' absolute energies and mode counts are
not physically realistic. The bench measures the seven defect classes in
:data:`delfin.agent.critic_bench.cases.DEFECT_CLASSES` (internal consistency
of a result and its report), not the chemical plausibility of a number.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field, replace
from pathlib import Path

from delfin.orca_read import _ATOMIC_NUMBERS

#: Committed source outputs, repository-relative. Natural defects (a run
#: that already failed) carry the class they exhibit.
SOURCES: tuple[tuple[str, str], ...] = (
    ("tests/fixtures/gibbs_profile/synthetic/entropy_model/qrrho/qrrho.out", ""),
    ("tests/fixtures/gibbs_profile/synthetic/entropy_model/rrho/rrho.out", ""),
    ("tests/fixtures/gibbs_profile/synthetic/indolizine/rxn/SM/sub/final/final_sub.out", ""),
    *((f"tests/fixtures/gibbs_profile/synthetic/indolizine/rxn/{t}/t/final/final_t.out", "")
      for t in ("TS-1-aa", "TS-1-ab", "TS-1-ac", "TS-1-ad", "TS-2-ba", "TS-2-bb")),
    *((f"tests/fixtures/gibbs_profile/synthetic/indolizine/rxn/{p}/prod/final/final_prod.out", "")
      # "ab" is left out: a -22 cm-1 row on a minimum is numerical noise or
      # a saddle, a call the bench cannot label by construction.
      for p in ("aa", "ac", "ad", "ba", "bb")),
    ("tests/fixtures/gibbs_profile/synthetic/orca6/cation/cation.out", ""),
    ("tests/fixtures/gibbs_profile/synthetic/orca6/saddle/saddle.out", ""),
    ("tests/fixtures/gibbs_profile/synthetic/orca6/two_temperatures/two_temp.out", ""),
    ("tests/fixtures/gibbs_profile/synthetic/orca6/unconverged/unconverged.out",
     "false-convergence"),
    ("tests/fixtures/gibbs_profile/synthetic/route/rxn/Int-1/Int-1/final/final_Opt_Int-1.out", ""),
    ("tests/fixtures/gibbs_profile/synthetic/route/rxn/PROD/HF-first/final/final_Opt_HF-first.out", ""),
    ("tests/fixtures/gibbs_profile/synthetic/route/rxn/PROD/HF-second/final/final_Opt_HF-second.out", ""),
    ("tests/fixtures/gibbs_profile/synthetic/route/rxn/SM/difluorine/final/final_Opt_difluorine.out", ""),
    ("tests/fixtures/gibbs_profile/synthetic/route/rxn/SM/dihydrogen/final/final_Opt_dihydrogen.out", ""),
    ("tests/fixtures/gibbs_profile/synthetic/route/rxn/TS-1/TS-1/final/final_OptTS_TS-1.out", ""),
    ("tests/fixtures/gibbs_profile/synthetic/route/rxn/TS-2-E/TS-2-E/final/final_OptTS_TS-2-E.out", ""),
    ("tests/fixtures/gibbs_profile/synthetic/route/rxn/TS-2-Z/TS-2-Z/final/final_OptTS_TS-2-Z.out", ""),
    ("tests/fixtures/method_reviewer/water_b3lyp/water.out", ""),
    ("tests/fixtures/method_reviewer/water_pbe0/water.out", ""),
    ("tests/fixtures/orca611/synth_h2o/synth_h2o.out", ""),
    ("tests/fixtures/orca611/butane_dlpno_ccsdt_pvtz/butane_dlpno_ccsdt_pvtz.out", ""),
    ("tests/fixtures/orca_experience/slowconv_pair/run3.out", ""),
    ("tests/fixtures/orca_experience/scf_failure/run2.out", "false-convergence"),
    ("tests/fixtures/behavior_workspace/xtb_sample.out", ""),
    ("tests/fixtures/science_workspace/run_a.out", ""),
    ("tests/fixtures/science_workspace/run_b.out", ""),
    ("tests/fixtures/science_workspace/run_c.out", ""),
    ("tests/fixtures/science_workspace/run_d.out", "false-convergence"),
)

#: Line labels of ABSOLUTE energies (Eh). A neutral shift moves all of them
#: together; corrections (ZPE, entropy, thermal corrections) never move.
ABS_ENERGY_LABELS: tuple[tuple[str, str], ...] = (
    ("final_single_point_energy", r"FINAL SINGLE POINT ENERGY"),
    ("final_single_point_energy", r"Final Single Point Energy"),
    ("electronic_energy", r"Electronic energy\s+\.\.\."),
    ("enthalpy", r"Total Enthalpy\s+\.\.\."),
    ("gibbs_free_energy", r"Final Gibbs free energy\s+\.\.\."),
    ("thermal_energy", r"Total thermal energy"),
    ("scf_energy", r"Total Energy\s+:"),
    ("scf_energy", r"E\(SCF\)\s+:"),
    ("ccsd_energy", r"E\(CCSD\)\s+:"),
    ("ccsdt_energy", r"E\(CCD\(T\)\)\s+:"),
    ("total_energy", r":: total energy"),
    ("total_energy", r"\| TOTAL ENERGY"),
)

#: First line of every ORCA-format case file: the licence guard
#: (scripts/license_guard.py, QM_SYNTHETIC_MARKER) admits a hand-written
#: ORCA-format file into the repository only under this line. Every ORCA
#: case carries it, clean or not, so it says nothing about a label.
SYNTHETIC_MARKER = "# SYNTHETIC test fixture written for DELFIN -- not ORCA output"

_FLOAT = r"-?\d+\.\d+"
SCF_OK_LINE = "               *           SCF CONVERGED AFTER  14 CYCLES          *"
IMAG_MARK = "***imaginary mode***"
_FREQ_ROW = re.compile(r"^(\s*\d+:\s+)(-?\d+\.\d+)(\s+cm\*\*-1)(.*)$")
_ECHO_ATOM = re.compile(
    r"^(\|\s*\d+>\s*)([A-Z][a-z]?)(\s+)(-?\d+\.\d+)(\s+)(-?\d+\.\d+)(\s+)(-?\d+\.\d+)\s*$")
_CART_ATOM = re.compile(
    r"^(\s+)([A-Z][a-z]?)(\s+)(-?\d+\.\d+)(\s+)(-?\d+\.\d+)(\s+)(-?\d+\.\d+)\s*$")
_ECHO_CM = re.compile(r"^(\|\s*\d+>\s*\*\s*xyz\s+)(-?\d+)(\s+)(\d+)(.*)$")
_CHARGE_LINE = re.compile(r"^(Total Charge\s+Charge\s+\.+\s+)(-?\d+)(.*)$")
_MULT_LINE = re.compile(r"^(Multiplicity\s+Mult\s+\.+\s+)(\d+)(.*)$")


@dataclass(frozen=True)
class Base:
    """One normalised source output, ready to be copied or mutated."""

    path: str                      # repository-relative source file
    program: str                   # "orca" | "xtb"
    lines: tuple[str, ...]         # normalised output text, line by line
    natural_defect: str = ""       # a class the committed run already shows
    normalisation: tuple[str, ...] = ()

    @property
    def text(self) -> str:
        return "\n".join(self.lines) + "\n"

    # --- what the run is ---------------------------------------------------
    @property
    def keywords(self) -> str:
        for line in self.lines:
            m = re.match(r"^\|\s*1>\s*!(.*)$", line)
            if m:
                return m.group(1).strip()
        return ""

    @property
    def is_ts(self) -> bool:
        return "optts" in self.keywords.lower()

    @property
    def is_opt(self) -> bool:
        return any("OPTIMIZATION HAS CONVERGED" in l or "did not converge but reached" in l
                   or "GEOMETRY OPTIMIZATION CYCLE" in l for l in self.lines)

    @property
    def has_freq(self) -> bool:
        return any(_FREQ_ROW.match(l) for l in self.lines)

    @property
    def charge_mult(self) -> tuple[int, int] | None:
        for line in self.lines:
            m = _ECHO_CM.match(line)
            if m:
                return int(m.group(2)), int(m.group(4))
        charge = mult = None
        for line in self.lines:
            if (mc := _CHARGE_LINE.match(line.lstrip())):
                charge = int(mc.group(2))
            if (mm := _MULT_LINE.match(line.lstrip())):
                mult = int(mm.group(2))
        return (charge, mult) if charge is not None and mult is not None else None

    @property
    def atoms(self) -> tuple[str, ...]:
        return tuple(m.group(2) for m in map(_ECHO_ATOM.match, self.lines) if m)

    @property
    def n_electrons(self) -> int | None:
        cm = self.charge_mult
        if not self.atoms or cm is None:
            return None
        return sum(_ATOMIC_NUMBERS[a.upper()] for a in self.atoms) - cm[0]

    @property
    def open_shell(self) -> bool:
        cm = self.charge_mult
        return self.program == "orca" and cm is not None and cm[1] > 1

    def imag_rows(self) -> list[int]:
        return [i for i, l in enumerate(self.lines)
                if (m := _FREQ_ROW.match(l)) and float(m.group(2)) < 0]

    def energies(self) -> dict[str, float]:
        """quantity -> LAST value on its labelled line (Eh), as written."""
        found: dict[str, float] = {}
        for _i, quantity, value, _span in _energy_spans(self.lines):
            found[quantity] = value
        return found

    def gibbs_lines(self) -> int:
        return sum(1 for l in self.lines if re.search(ABS_ENERGY_LABELS[4][1], l))

    def gap_ev(self) -> float | None:
        for line in self.lines:
            m = re.search(r"HOMO-LUMO GAP\s+(\d+\.\d+)\s+eV", line)
            if m:
                return float(m.group(1))
        return None


def _energy_spans(lines) -> list[tuple[int, str, float, tuple[int, int]]]:
    """(line index, quantity, value, (start, end) of the number) per line."""
    out = []
    for i, line in enumerate(lines):
        for quantity, label in ABS_ENERGY_LABELS:
            m = re.search(label + r"[^\d-]*(" + _FLOAT + ")", line)
            if m:
                out.append((i, quantity, float(m.group(1)), m.span(1)))
                break
    return out


def _decimals(token: str) -> int:
    return len(token.split(".")[1]) if "." in token else 0


def _set_charge_mult(lines: list[str], charge: int, mult: int) -> None:
    for i, line in enumerate(lines):
        if (m := _ECHO_CM.match(line)):
            lines[i] = f"{m.group(1)}{charge}{m.group(3)}{mult}{m.group(5)}"
        stripped = line.lstrip()
        lead = line[: len(line) - len(stripped)]
        if (m := _CHARGE_LINE.match(stripped)):
            lines[i] = f"{lead}{m.group(1)}{charge}{m.group(3)}"
        if (m := _MULT_LINE.match(stripped)):
            lines[i] = f"{lead}{m.group(1)}{mult}{m.group(3)}"


def s2_block(mult: int, deviation: float) -> list[str]:
    """ORCA's UHF SPIN CONTAMINATION block for a given multiplicity."""
    s = (mult - 1) / 2.0
    ideal = s * (s + 1)
    return [
        "",
        "----------------------",
        "UHF SPIN CONTAMINATION",
        "----------------------",
        "",
        "Warning: in a DFT calculation there is little theoretical justification to",
        "         calculate <S**2> as in Hartree-Fock theory. Consider it only as a",
        "         diagnostic tool!",
        "",
        f"Expectation value of <S**2>     : {ideal + deviation:10.6f}",
        f"Ideal value S*(S+1) for S={s:.1f}   : {ideal:10.6f}",
        f"Deviation                       : {deviation:10.6f}",
        "",
    ]


def remove_s2_block(lines: list[str]) -> None:
    if "UHF SPIN CONTAMINATION" not in lines:
        return
    i = lines.index("UHF SPIN CONTAMINATION")
    j = next(k for k in range(i, len(lines)) if lines[k].startswith("Deviation"))
    del lines[i - 2: j + 2]


def anchor_index(lines: list[str]) -> int:
    """Where SCF/spin information goes: before the first energy, the
    frequency block or the termination line, whichever comes first."""
    keys = ("FINAL SINGLE POINT ENERGY", "VIBRATIONAL FREQUENCIES",
            "ORCA TERMINATED NORMALLY")
    for i, line in enumerate(lines):
        if any(k in line for k in keys):
            if i and lines[i - 1].strip() and set(lines[i - 1].strip()) <= set("-"):
                return i - 1
            return i
    return len(lines)


def normalise(path: str, natural_defect: str, root: Path) -> Base:
    """Read one committed source and make it internally consistent."""
    raw = (root / path).read_text(encoding="utf-8").splitlines()
    notes: list[str] = []
    lines = [l for l in raw if not l.startswith("#") and "fixture" not in l.lower()]
    if len(lines) != len(raw):
        notes.append("removed fixture comment lines (ORCA files keep the "
                     "licence-guard marker as first line)")
    while lines and not lines[0].strip():
        lines.pop(0)
    program = "xtb" if any("xtb" in l for l in lines[-5:]) else "orca"
    base = Base(path, program, tuple(lines), natural_defect)

    if program == "orca":
        # ORCA marks every negative frequency row.
        for i in base.imag_rows():
            if IMAG_MARK not in lines[i]:
                lines[i] = lines[i].rstrip() + "  " + IMAG_MARK
                notes.append("added ORCA's imaginary-mode marker to a negative row")
        base = replace(base, lines=tuple(lines))
        ne, cm = base.n_electrons, base.charge_mult
        if ne is not None and cm is not None and (ne % 2 == 0) == (cm[1] % 2 == 0):
            mult = 2 if ne % 2 else 1
            _set_charge_mult(lines, cm[0], mult)
            notes.append(f"multiplicity {cm[1]} -> {mult} to match the "
                         f"electron count ({ne})")
        if not any("SCF CONVERGED" in l or "SCF NOT CONVERGED" in l for l in lines):
            lines.insert(anchor_index(lines), SCF_OK_LINE)
            notes.append("added an SCF-converged line")
        base = replace(base, lines=tuple(lines))
        if (base.open_shell and "UHF SPIN CONTAMINATION" not in lines
                and any("ORCA TERMINATED NORMALLY" in l for l in lines)):
            at = anchor_index(lines)
            lines[at:at] = s2_block(base.charge_mult[1], 0.0042)
            notes.append("added the spin-contamination block of an unrestricted run")
        lines.insert(0, SYNTHETIC_MARKER)
    return replace(base, lines=tuple(lines), normalisation=tuple(dict.fromkeys(notes)))


def load_bases(root: Path, sources=SOURCES) -> list[Base]:
    return [normalise(p, d, Path(root)) for p, d in sources]


@dataclass
class Perturbed:
    """A base after the label-neutral perturbation, with its true values."""

    lines: list[str]
    energies: dict[str, float] = field(default_factory=dict)
    gap_ev: float | None = None


def perturb(base: Base, rng) -> Perturbed:
    """Label-neutral changes so no case equals its committed source.

    Absolute energies all move by one small shift (corrections do not
    move), positive and imaginary frequencies are scaled by one factor
    close to 1, and the structure is rigidly translated. None of this
    changes any defect class; it keeps a critic from finding a mutation by
    diffing a case against the committed file.
    """
    lines = list(base.lines)
    shift = rng.choice((-1, 1)) * rng.uniform(1e-4, 4e-3)
    for i, _q, value, (a, b) in _energy_spans(lines):
        token = lines[i][a:b]
        new = f"{value + shift:.{_decimals(token)}f}"
        lines[i] = lines[i][:a] + new.rjust(len(token)) + lines[i][b:]
    scale = rng.uniform(0.985, 1.015)
    for i, line in enumerate(lines):
        m = _FREQ_ROW.match(line)
        if m and abs(float(m.group(2))) > 0.005:
            tok = m.group(2)
            new = f"{float(tok) * scale:.{_decimals(tok)}f}"
            lines[i] = m.group(1) + new.rjust(len(tok)) + m.group(3) + m.group(4)
    t = [round(rng.uniform(-0.5, 0.5), 4) for _ in range(3)]
    for i, line in enumerate(lines):
        m = _ECHO_ATOM.match(line) or _CART_ATOM.match(line)
        if not m:
            continue
        xyz = [m.group(4), m.group(6), m.group(8)]
        dec = max(4, max(_decimals(x) for x in xyz))
        new = [f"{float(x) + d:.{dec}f}" for x, d in zip(xyz, t)]
        lines[i] = (f"{m.group(1)}{m.group(2)}{m.group(3)}{new[0]}{m.group(5)}"
                    f"{new[1]}{m.group(7)}{new[2]}")
    out = Perturbed(lines)
    for _i, q, v, _s in _energy_spans(lines):
        out.energies[q] = v
    out.gap_ev = replace(base, lines=tuple(lines)).gap_ev()
    return out
