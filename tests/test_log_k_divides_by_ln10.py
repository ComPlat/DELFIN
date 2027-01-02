"""log K divides by ln 10, held once in ``delfin.common.units.LN10``.

``log10 K = -dG / (ln 10 * R * T)``. The four log K sites of
``delfin/stability_constant.py`` (cycle mode and reaction mode, each at 1 atm
and at the solution standard state) divided by the rounded ``2.303``, which
is 1.8e-4 relative away from ln 10 = 2.302585093: every reported log K was
1.8e-4 of itself too small in magnitude (0.04 at log K = 230). pKa and the
GFN optimiser's barrier threshold computed ``math.log(10.0)`` inline; all of
them now read the one constant.

Part 1 drives the real product functions with fixed energies and pins the
log K against the formula and against hand-computed numbers (red on the
2.303 code). Part 2 walks delfin/ with ``ast``: no rounded ln 10 literal, no
inline ``math.log(10)`` outside the owner, each scan with a seeded control.
"""
from __future__ import annotations

import ast
import math
from pathlib import Path

import pytest

pytest.importorskip("rdkit")

from delfin.common import units  # noqa: E402
from delfin.stability_constant import (  # noqa: E402
    R_KCAL,
    ReactionParticipant,
    ReactionSpeciesSpec,
    ReactionStabilityAnalysis,
    SpeciesEnergy,
    _compute_reaction_delta_g,
    analyze_complex,
    compute_stability_constant,
)

REPO = Path(__file__).resolve().parent.parent
OWNER = "delfin/common/units.py"
T = 298.15


def _species(label, g):
    return SpeciesEnergy(label=label, folder=label, charge=0, multiplicity=1,
                         e_el=g, g_rrho=0.0, g_total=g)


def _log_k(delta_g_kcal: float) -> float:
    return -delta_g_kcal / (math.log(10.0) * R_KCAL * T)


# -- part 1: the numbers -----------------------------------------------------

def test_the_constant_is_exact_ln10():
    assert units.LN10 == math.log(10.0)
    assert units.LN10 == pytest.approx(2.302585092994046, abs=1e-15)


def test_cycle_mode_log_k_at_both_standard_states():
    # Cu2+ + 4 NH3 -> [Cu(NH3)4]2+ in toluene: dG(1 atm) = -0.5 Eh
    a = analyze_complex("[Cu+2]([NH3])([NH3])([NH3])[NH3]", "toluene", 6)
    ligands = {lig.smiles: _species(lig.label, -56.5) for lig in a.unique_ligands}
    result = compute_stability_constant(
        a, _species("complex", -1866.0), _species("ion", -1639.5), ligands, None)
    assert result.log_k_1atm == pytest.approx(_log_k(result.delta_g_kcal_1atm), rel=1e-12)
    assert result.log_k == pytest.approx(_log_k(result.delta_g_kcal), rel=1e-12)
    # by hand: 0.5 * 627.5095 / (2.302585093 * 0.001987204 * 298.15);
    # the rounded 2.303 gave 229.9424
    assert result.log_k_1atm == pytest.approx(229.98386, abs=1e-4)


def _reaction():
    def part(coef, key, smiles):
        return ReactionParticipant(coefficient=coef, token=key, smiles=smiles,
                                   species_key=key, label=key)

    specs = [
        ReactionSpeciesSpec(key=k, smiles=s, label=k, charge=0, has_metal=False, folder_name=k)
        for k, s in (("aqua", "[Cu+2]"), ("en", "NCCN"), ("complex", "[Cu+2]"), ("water", "O"))
    ]
    return ReactionStabilityAnalysis(
        raw_reaction="r", expanded_reaction="r",
        reactants=[part(1, "aqua", "[Cu+2]"), part(2, "en", "NCCN")],
        products=[part(1, "complex", "[Cu+2]"), part(4, "water", "O")],
        unique_species=specs,
    )


def test_reaction_mode_log_k_at_both_standard_states():
    energies = {"aqua": -1000.0, "en": -190.0, "complex": -1075.0, "water": -76.4}
    species = {k: _species(k, g) for k, g in energies.items()}
    energy = _compute_reaction_delta_g(_reaction(), species, temperature=T, solvent="water")
    assert energy.log_k_1atm == pytest.approx(_log_k(energy.delta_g_kcal_1atm), rel=1e-12)
    assert energy.log_k == pytest.approx(_log_k(energy.delta_g_kcal), rel=1e-12)
    # by hand: dG(1 atm) = -0.6 Eh; the rounded 2.303 gave 275.9309
    assert energy.log_k_1atm == pytest.approx(275.98063, abs=1e-4)


def test_the_pka_unit_and_the_gfn_threshold_read_the_same_constant():
    # both were exact math.log(10.0) before: the same numbers, one source
    from delfin.dashboard.gfn_optimize import GAS_CONSTANT_KCAL, a_rate_apart
    from delfin.pka import R_KCAL_PER_MOL_K, pka_kcal_per_pk_unit
    assert pka_kcal_per_pk_unit(T) == math.log(10.0) * R_KCAL_PER_MOL_K * T
    assert a_rate_apart(T) == GAS_CONSTANT_KCAL * T * math.log(10.0)


# -- part 2: one place -------------------------------------------------------

ROUNDED = (2.3025, 2.3035)   # a literal here is a rounded ln 10


def _is_ln10_call(node: ast.AST) -> bool:
    if not isinstance(node, ast.Call) or len(node.args) != 1:
        return False
    fn = node.func
    name = fn.attr if isinstance(fn, ast.Attribute) else getattr(fn, "id", "")
    arg = node.args[0]
    return (name == "log" and isinstance(arg, ast.Constant)
            and type(arg.value) in (int, float) and arg.value == 10)


def scan(root: Path) -> list[str]:
    """``rel:line kind`` for each rounded literal or inline ln 10 under root/delfin."""
    hits: list[str] = []
    for path in sorted((root / "delfin").rglob("*.py")):
        rel = path.relative_to(root).as_posix()
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (OSError, SyntaxError, UnicodeDecodeError) as exc:
            hits.append(f"{rel}:0 unscanned ({type(exc).__name__})")
            continue
        for node in ast.walk(tree):
            if (isinstance(node, ast.Constant) and type(node.value) in (int, float)
                    and ROUNDED[0] <= node.value <= ROUNDED[1]):
                hits.append(f"{rel}:{node.lineno} rounded {node.value!r}")
            elif _is_ln10_call(node) and rel != OWNER:
                hits.append(f"{rel}:{node.lineno} inline log(10)")
    return hits


def test_no_rounded_or_inline_ln10_in_delfin():
    hits = scan(REPO)
    assert not hits, "use delfin.common.units.LN10:\n" + "\n".join(hits)


def test_the_owner_binds_ln10_once():
    tree = ast.parse((REPO / OWNER).read_text(encoding="utf-8"))
    binds = [n for n in tree.body if isinstance(n, ast.Assign)
             and any(isinstance(t, ast.Name) and t.id == "LN10" for t in n.targets)]
    assert len(binds) == 1
    assert any(_is_ln10_call(sub) for sub in ast.walk(binds[0].value))


@pytest.mark.parametrize("source, kind", [
    ("X = 2.303\n", "rounded"),
    ("import math\ndef f(t):\n    return math.log(10.0) * t\n", "inline log(10)"),
    ("def oops(:\n", "unscanned"),
])
def test_the_scan_sees_a_seeded_copy(tmp_path, source, kind):
    (tmp_path / "delfin").mkdir()
    (tmp_path / "delfin" / "other.py").write_text(source, encoding="utf-8")
    hits = scan(tmp_path)
    assert any(kind in h for h in hits), hits


def test_every_log_k_site_reads_the_constant():
    tree = ast.parse((REPO / "delfin" / "stability_constant.py").read_text(encoding="utf-8"))
    sites = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            names = [t.id for t in node.targets if isinstance(t, ast.Name)]
            value = node.value
        elif isinstance(node, ast.keyword):
            names, value = [node.arg], node.value
        else:
            continue
        if {"log_k", "log_k_1atm"} & set(names) and isinstance(value, ast.BinOp):
            sites.append((node, {n.id for n in ast.walk(value) if isinstance(n, ast.Name)}))
    assert len(sites) == 4, [ast.unparse(s[0]) for s in sites]
    assert all("LN10" in used for _, used in sites)
