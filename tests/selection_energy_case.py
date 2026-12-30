"""A constructed selection case for the SELECTION_ENERGY tests (no crystal data).

Six frames of one octahedral FeN4Cl2 complex, two isomers (Cl trans, Cl cis),
judged by a stub: four clean frames, one with a hard finding and one the judge
could not read.  WEDDELL's CLEAN order is 0, 1, 5, 2, 3 (hard), 4 (unjudged):
every judged frame goes before every frame without a reading (PR 1584);
the stub energies reverse the clean frames (5 < 2 < 1 < 0) and give the hard
and the unjudged frame the lowest energies of all, so an energy head that let
them through would show it.

``tests/fixtures/selection_energy_head_golden.json`` holds what origin/main
(94d273f77) wrote for this case, with the one change PR 1584 makes (the judged
hard frame 3 listed before the unjudged frame 4): the default-off report must
stay that, byte for byte (regenerate only from a main tree, never from this branch).
"""
from __future__ import annotations

from typing import Dict, List, Tuple

SMILES = "Cl[Fe]Cl"     # only the charge is read off it (0)

_AXES = [(2.0, 0, 0), (-2.0, 0, 0), (0, 2.0, 0), (0, -2.0, 0), (0, 0, 2.0), (0, 0, -2.0)]


def _energy_case_frame(cl_slots: Tuple[int, int], shift: float) -> List[str]:
    rows = ["Fe 0.000000 0.000000 0.000000"]
    for slot, (x, y, z) in enumerate(_AXES):
        sym = "Cl" if slot in cl_slots else "N"
        scale = 1.15 if sym == "Cl" else 1.0
        rows.append(f"{sym} {x * scale + shift:.6f} {y * scale:.6f} {z * scale - shift:.6f}")
    return rows


TRANS, CIS = (0, 1), (0, 2)
#: index -> (tool, tool_rank, emitted, isomer, shift)
FRAMES = {
    0: ("manta2", 0, 0, TRANS, 0.00),
    1: ("manta2", 0, 1, CIS, 0.00),
    2: ("molassembler", 1, 0, TRANS, 0.03),
    3: ("molassembler", 1, 1, CIS, 0.05),
    4: ("molassembler", 1, 2, TRANS, 0.07),
    5: ("manta2", 0, 2, CIS, 0.02),
}
JUDGE: Dict[int, dict] = {
    0: {"n_hard": 0, "n_findings": 1, "gate_score": 0.5, "realism_score": 0.5, "hard_types": []},
    1: {"n_hard": 0, "n_findings": 2, "gate_score": 1.0, "realism_score": 1.0, "hard_types": []},
    2: {"n_hard": 0, "n_findings": 1, "gate_score": 0.8, "realism_score": 0.8, "hard_types": []},
    3: {"n_hard": 1, "n_findings": 3, "gate_score": 2.5, "realism_score": 2.5,
        "hard_types": ["severe_overlap"]},
    4: {"error": "the frame could not be read as xyz coordinates"},
    5: {"n_hard": 0, "n_findings": 1, "gate_score": 0.7, "realism_score": 0.7, "hard_types": []},
}
#: kcal/mol at M=1; M=3 orders the clean frames differently (0 < 1 < 2 < 5).
ENERGY_M1 = {0: -100.0, 1: -101.0, 2: -102.0, 3: -150.0, 4: -140.0, 5: -103.0}
ENERGY_M3 = {0: -120.0, 1: -110.0, 2: -105.0, 3: -170.0, 4: -160.0, 5: -104.0}
#: WEDDELL's CLEAN order of the case, and the M=1 energy order of its clean frames.
WEDDELL_ORDER = [0, 1, 5, 2, 3, 4]
ENERGY_ORDER_M1 = [5, 2, 1, 0, 3, 4]


def energy_case_candidates():
    from delfin.workflows.selection import Candidate
    return [Candidate(index=i, coords=_energy_case_frame(iso, shift), label=f"{tool}-{emitted}",
                      tool=tool, tool_rank=rank, emitted=emitted)
            for i, (tool, rank, emitted, iso, shift) in sorted(FRAMES.items())]


def energy_case_judge(cands, _smiles):
    for cand in cands:
        cand.judge = dict(JUDGE[cand.index])


def energy_case_coords(index: int) -> List[str]:
    _tool, _rank, _emitted, iso, shift = FRAMES[index]
    return _energy_case_frame(iso, shift)


def energy_case_index(coords) -> int:
    for i in FRAMES:
        if list(coords) == energy_case_coords(i):
            return i
    raise KeyError("not a frame of the case")


def energy_case_stub(calls=None, by_mult=None):
    """A stand-in for selection_energy.selection_frame_energy (kcal/mol)."""
    table = by_mult or {1: ENERGY_M1, 3: ENERGY_M3}

    def _energy_case_frame_energy(coords, *, method, mode, charge, multiplicity, solvent="",
                                  spin_key=False, timeout=None):
        if calls is not None:
            calls.append({"index": energy_case_index(coords), "method": method, "mode": mode,
                          "charge": charge, "multiplicity": multiplicity, "spin_key": spin_key,
                          "timeout": timeout})
        return table[multiplicity][energy_case_index(coords)]
    return _energy_case_frame_energy


def energy_case_settings(**energy):
    from delfin.workflows.selection import SelectionSettings
    return SelectionSettings(mode="WEDDELL", ranking="CLEAN", top_k=10,
                             conformers_per_isomer=2, **energy)


def energy_case_run_off(workdir):
    """The default-off selection of the case (what main writes)."""
    from delfin.workflows.selection import run_selection
    return run_selection(energy_case_candidates(), smiles=SMILES,
                         settings=energy_case_settings(), workdir=workdir,
                         judge=energy_case_judge, notes=["constructed case"])
