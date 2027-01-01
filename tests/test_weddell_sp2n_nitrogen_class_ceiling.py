"""WEDDELL2_SP2N: a nitrogen's pyramidality ceiling comes from its chemical environment class.

Whether a three-coordinate N is planar or pyramidal is decided by what its lone pair is conjugated
with.  ``n_environment`` reads the class from the bond graph (never from a SMILES string or the
atom order) and the ceiling of the class from COD crystals; ``full_verdict.adapt_pyramidalization``
(``pyramidal_sp2``) reads it under the switch.

* the classes on constructed molecules, including the precedence (an aryl sulfonamide N is a
  sulfonamide, an N-acyl sulfonamide N an amide) and the same molecule in two atom orders;
* the class does not move under permutation, rotation, translation or reflection;
* the parent chain ``x.MH -> x.M -> x -> @family``, and a key without a chain keeps the old reading;
* the reader test, through the public ``run_full`` in a fresh process per switch state: the SAME
  neighbour-list signature (N bound to one conjugated C and two methyls) is judged differently for
  an amide and an aniline N at the same Walsh angle, and an N-phosphino pyrrole N inside its class
  ceiling stops being flagged; with the switch off both read as before;
* the generator's upper confidence bound (order statistic of the binomial);
* the table goes through the crystal-tables register and an override file replaces it.

No crystal data; molecules are embedded with RDKit (fixed seed).
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import textwrap

import numpy as np
import pytest

pytest.importorskip("rdkit")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
PY = sys.executable


def _sp2n_embed(smiles):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(m, randomSeed=7) == 0
    AllChem.MMFFOptimizeMolecule(m)
    return [a.GetSymbol() for a in m.GetAtoms()], np.array(m.GetConformer().GetPositions())


def _n_classes(smiles):
    from delfin.weddell.detectors import n_environment as NE
    syms, P = _sp2n_embed(smiles)
    return sorted(NE.classify_n(syms, P).values())


@pytest.mark.parametrize("smiles,expected", [
    ("CC(=O)N(C)C", ["amide"]),
    ("CC(=O)N", ["amide.H"]),
    ("NC(=O)N", ["amide.H", "amide.H"]),
    ("Cn1cccc1", ["aromatic"]),
    ("CN(C)c1ccccc1", ["aniline"]),
    ("CS(=O)(=O)N(C)c1ccccc1", ["sulfonamide"]),          # aryl sulfonamide: not an aniline
    ("CC(=O)N(C)S(=O)(=O)C", ["amide"]),                    # acyl sulfonamide: the amide wins
    ("Cc1ccc(cc1)S(=O)(=O)n1ccc2ccccc21", ["sulfonamide"]),  # N-sulfonyl indole: the acceptor wins
    ("O=[N+]([O-])c1ccccc1", ["nitro"]),
    ("CN(C)C", ["amine"]),
    ("NN", ["hetero.H", "hetero.H"]),
    ("C1CN1", ["ring3.H"]),
    ("C[Si](C)(C)N(C)[Si](C)(C)C", ["heavy"]),
    ("C1CN1C", ["ring3"]),
    ("CN(C)C=C", ["enamine"]),
])
def test_the_class_comes_from_the_bond_graph(smiles, expected):
    assert _n_classes(smiles) == expected


def _stretched(syms, P, n, j, to):
    """P with the fragment on j's side of the N-j bond moved rigidly along it to the length ``to``."""
    from delfin.weddell.detectors import n_environment as NE
    g = NE.sigma_graph(syms, P)
    seen, todo = {j}, [j]
    while todo:
        k = todo.pop()
        for m in g[k]:
            if m != n and m not in seen:
                seen.add(m)
                todo.append(m)
    u = P[j] - P[n]
    Q = P.copy()
    Q[sorted(seen)] += (to - np.linalg.norm(u)) * u / np.linalg.norm(u)
    return Q


def test_a_conjugation_partner_at_single_bond_length_does_not_make_the_class():
    from delfin.weddell.detectors import n_environment as NE
    # an aniline whose N-aryl bond is single-length: the lone pair is not conjugated -> twisted
    syms, P = _sp2n_embed("CN(C)c1ccccc1")
    n = [i for i, k in NE.classify_n(syms, P).items()][0]
    ar = [j for j in NE.sigma_graph(syms, P)[n] if syms[j] == "C" and len(NE.sigma_graph(syms, P)[j]) == 3][0]
    assert NE.classify_n(syms, _stretched(syms, P, n, ar, 1.50))[n] == "twisted"
    # an N-aryl amide whose amide C-N is single-length but whose N-aryl bond is conjugated -> aniline
    syms, P = _sp2n_embed("CC(=O)N(C)c1ccccc1")
    n = [i for i, k in NE.classify_n(syms, P).items()][0]
    g = NE.sigma_graph(syms, P)
    acyl = [j for j in g[n] if any(syms[k] == "O" for k in g[j])][0]
    ar = [j for j in g[n] if syms[j] == "C" and j != acyl and len(g[j]) == 3][0]
    Q = _stretched(syms, P, n, acyl, 1.50)
    Q = _stretched(syms, Q, n, ar, 1.38)
    assert NE.classify_n(syms, Q)[n] == "aniline"


def test_two_spellings_of_one_molecule_give_one_class():
    assert _n_classes("CN(C)c1ccccc1") == _n_classes("c1ccc(cc1)N(C)C")
    assert _n_classes("CS(=O)(=O)N(C)c1ccccc1") == _n_classes("c1ccccc1N(C)S(C)(=O)=O")


def test_the_class_follows_the_atom_under_permutation_rotation_and_reflection():
    from delfin.weddell.detectors import n_environment as NE
    syms, P = _sp2n_embed("CC(=O)N(C)c1ccc(N(C)C)cc1S(=O)(=O)N(C)C")
    ref = NE.classify_n(syms, P)
    assert sorted(ref.values()) == ["amide", "aniline", "sulfonamide"]
    rng = np.random.default_rng(3)
    perm = rng.permutation(len(syms))                  # new position j holds old atom perm[j]
    got = NE.classify_n([syms[j] for j in perm], P[perm])
    assert {int(perm[j]): k for j, k in got.items()} == ref
    q = rng.normal(size=4)
    a, b, c, d = q / np.linalg.norm(q)
    R = np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
                  [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                  [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])
    assert NE.classify_n(syms, P @ R.T + np.array([100.0, -50.0, 7.0])) == ref
    M = P.copy()
    M[:, 0] = -M[:, 0]
    assert NE.classify_n(syms, M) == ref


def test_a_missing_key_reads_its_parent_and_never_a_global_default():
    from delfin.weddell.detectors import n_environment as NE
    assert NE.parents("amide.MH") == ["amide.MH", "amide.M", "amide", "@planar"]
    assert NE.parents("aniline.H") == ["aniline.H", "aniline", "@partial"]
    assert NE.parents("amine") == ["amine", "@pyramidal"]
    tb = {"amide": 17.0, "@planar": 14.0}
    assert NE.ceiling_for("amide.MH", tb) == ("amide", 17.0)
    assert NE.ceiling_for("nitro", tb) == ("@planar", 14.0)
    assert NE.ceiling_for("amine", tb) is None
    for k in NE.CLASSES:
        assert k in NE.FAMILY
    # a key without any ceiling on its chain keeps the reading without the switch
    keep = dict(NE.N_ENV_CEILING)
    try:
        NE.N_ENV_CEILING.clear()
        assert NE.n_ceiling("amide", 19.5, "env[x] p99.9 ceiling") == (19.5, "env[x] p99.9 ceiling")
    finally:
        NE.N_ENV_CEILING.update(keep)


def test_the_upper_bound_of_the_p999_is_the_binomial_order_statistic():
    from scipy.stats import binom
    from delfin.weddell.tools.calibration.n_env_bands import ucb_rank
    for n in (3000, 6400, 10000, 50000, 137345):
        k = ucb_rank(n, 0.999, 0.95, top=1)
        assert k is not None
        assert binom.cdf(k - 1, n, 0.999) >= 0.95 > binom.cdf(k - 2, n, 0.999)
    assert ucb_rank(2994, 0.999, 0.95, top=1) is None          # even the maximum is not a 95 % bound
    assert ucb_rank(2995, 0.999, 0.95, top=1) == 2995
    assert ucb_rank(5000, 0.999, 0.95, top=3) is None          # the bound would rest on the top two
    assert ucb_rank(10000, 0.999, 0.95, top=3) <= 10000 - 2


def test_the_sample_is_one_value_per_crystal_its_largest_nitrogen_of_the_key():
    from delfin.weddell.tools.calibration.n_env_bands import n_env_per_crystal
    structures = [[["amide.H", 3.0, 359.0], ["amide", 9.0, 352.0], ["aniline", 5.0, 357.0]],
                  [["amide.M", 4.0, 358.0]],
                  []]
    rows, n_n = n_env_per_crystal(structures)
    assert sorted(rows["amide"]) == [[4.0, 358.0], [9.0, 352.0]]     # two crystals, each its largest amide N
    assert rows["amide.H"] == [[3.0, 359.0]] and rows["amide.M"] == [[4.0, 358.0]]
    assert sorted(rows["@planar"]) == [[4.0, 358.0], [9.0, 352.0]]
    assert rows["@partial"] == [[5.0, 357.0]]
    assert n_n["amide"] == 3 and n_n["@planar"] == 3 and n_n["aniline"] == 1


def test_a_small_key_reads_its_parent_unless_its_crystals_refute_it():
    from delfin.weddell.tools.calibration.n_env_bands import binom_tail, n_env_ceiling_rows
    rng = np.random.default_rng(5)
    big = [[["aniline", float(w), 359.0]] for w in rng.uniform(0.0, 15.0, 30000)]   # carries its own bound
    # heavy: 300 crystals, 3 of them above the parent's ceiling (one in a thousand expects 0.3)
    wide = [[["heavy", float(w), 355.0]] for w in list(np.linspace(0.0, 5.0, 297)) + [24.0] * 3]
    # enamine: 300 crystals, ONE above the parent: a single tail crystal refutes nothing
    lone = [[["enamine", float(w), 359.0]] for w in list(np.linspace(0.0, 5.0, 299)) + [23.0]]
    tb, stats = n_env_ceiling_rows(big + wide + lone)
    assert "aniline" in tb and tb["@partial"] < 24.0
    assert stats["heavy"]["above_parent"] == 3 and tb["heavy"] == 24.0               # refuted: its own bound (max)
    assert stats["enamine"]["above_parent"] == 1 and "enamine" not in tb             # reads the parent
    assert math.isclose(binom_tail(1000, 1, 0.001), 1.0 - 0.999 ** 1000)


def test_a_raised_key_gets_an_upper_bound_never_below_its_parent_and_chained_raises_are_counted():
    from delfin.weddell.tools.calibration.n_env_bands import n_env_ceiling_rows, n_env_testable_keys, ucb_rank
    rng = np.random.default_rng(11)
    big = [[["aniline", float(w), 359.0]] for w in rng.uniform(0.0, 15.0, 30000)]
    # 5000 heavy crystals with a wide tail: refuted, and large enough for an order statistic at top=1;
    # the raised ceiling is that upper bound (the second largest here), not the point p99.9
    hw = list(rng.uniform(0.0, 5.0, 4970)) + list(np.linspace(20.0, 30.0, 30))
    tb, stats = n_env_ceiling_rows(big + [[["heavy", float(w), 355.0]] for w in hw])
    w = np.sort(np.asarray(hw))
    k = ucb_rank(len(w), top=1)
    assert k is not None and k < len(w)
    assert stats["heavy"].get("raised") and tb["heavy"] == round(float(w[k - 1]), 1)
    assert tb["heavy"] > round(stats["heavy"]["p999"], 1) > tb["@partial"]
    # the Bonferroni count holds every key that can come to read a ceiling, below a raised key too
    keys = ["@partial", "@pyramidal", "heavy", "heavy.M", "heavy.MH", "amine", "amine.H"]
    assert n_env_testable_keys(keys, {"@partial": 19.0}) == {"heavy", "heavy.M", "heavy.MH"}
    assert n_env_testable_keys(keys, {"@partial": 19.0, "heavy": 24.0}) == {"heavy.M", "heavy.MH"}


def test_a_key_without_a_bound_in_a_replace_mode_licensee_table_reads_its_parent(tmp_path):
    from delfin.weddell.detectors import n_environment as NE
    from delfin.weddell.tools.calibration.n_env_bands import n_env_emit_tsv
    # a licensee corpus that bounds only @planar, amide and @partial: the generator writes every
    # key of the shipped default (the register refuses a replace file that lacks one), unbounded as nan
    tsv = n_env_emit_tsv({"@planar": 13.0, "amide": 16.0, "@partial": 18.0}, "test table", None)
    assert "aromatic.M\tnan" in tsv and "# mode: replace" in tsv
    f = tmp_path / "n_env.tsv"
    f.write_text(tsv, encoding="utf-8")
    script = tmp_path / "swap.py"
    script.write_text(_SWAP.replace('"nitro": NE.ceiling_for("nitro")',
                                    '"nitro": NE.ceiling_for("nitro"), "aromatic.M": NE.ceiling_for("aromatic.M"), '
                                    '"amide.MH": NE.ceiling_for("amide.MH"), "aniline": NE.ceiling_for("aniline"), '
                                    '"amine": NE.ceiling_for("amine")'),
                      encoding="utf-8")
    env = dict(os.environ)
    env["PYTHONPATH"] = ROOT
    env["DELFIN_CRYSTAL_TABLES_DIR"] = "none"
    env["DELFIN_TABLE_N_ENVIRONMENT.N_ENV_CEILING"] = str(f)
    res = subprocess.run([PY, str(script)], env=env, cwd=ROOT, capture_output=True, text=True, timeout=300)
    assert res.returncode == 0, res.stderr[-3000:]
    got = json.loads([ln for ln in res.stdout.splitlines() if ln.startswith("SP2N_SWAP ")][-1][10:])
    assert got["aromatic.M"] == ["@planar", 13.0] and got["nitro"] == ["@planar", 13.0]
    assert got["amide.MH"] == ["amide", 16.0] and got["aniline"] == ["@partial", 18.0]
    assert got["amine"] is None              # nothing on its chain: the reading without the switch
    assert NE.ceiling_for("aromatic.M", {"aromatic.M": float("nan"), "aromatic": 15.0}) == ("aromatic", 15.0)


def test_a_class_only_tightens_the_base_ceiling_never_loosens_it():
    from delfin.weddell.detectors import n_environment as NE
    keep = dict(NE.N_ENV_CEILING)
    try:
        NE.N_ENV_CEILING.clear()
        NE.N_ENV_CEILING.update({"aromatic": 15.0, "@planar": 16.0, "@partial": 19.0})
        base = "env[x] p99.9 ceiling"
        assert NE.n_ceiling("aromatic.M", 8.0, base) == (8.0, base)       # base stricter: kept, its label too
        assert NE.n_ceiling("aromatic", 15.0, base) == (15.0, base)       # a tie keeps the base
        thr, lab = NE.n_ceiling("aromatic", 21.0, base)                   # base wider: the class tightens
        assert thr == 15.0 and lab.startswith("N class[aromatic]")
        thr, lab = NE.n_ceiling("nitro", 25.0, base)
        assert thr == 16.0 and "-> @planar" in lab
        for key in ("aniline.M", "amidine", "enamine.H", "heavy"):          # partial family: the same rule
            assert NE.n_ceiling(key, 8.0, base) == (8.0, base)
        thr, lab = NE.n_ceiling("heavy", 28.0, base)
        assert thr == 19.0 and "-> @partial" in lab
    finally:
        NE.N_ENV_CEILING.clear()
        NE.N_ENV_CEILING.update(keep)


def test_a_raised_key_never_falls_below_its_parent(monkeypatch):
    # the clamp max(own bound, parent): force the own bound to the sample's SMALLEST value -- the raised
    # ceiling must still be the parent's, never below it
    from delfin.weddell.tools.calibration import n_env_bands as NB
    rng = np.random.default_rng(3)
    big = [[["aniline", float(w), 359.0]] for w in rng.uniform(0.0, 15.0, 30000)]
    wide = [[["heavy", float(w), 355.0]] for w in list(np.linspace(0.0, 5.0, 297)) + [24.0] * 3]
    real = NB.ucb_rank
    monkeypatch.setattr(NB, "ucb_rank", lambda n, quantile=NB.QUANTILE, confidence=NB.CONFIDENCE, top=NB.TOP:
                        1 if top == 1 else real(n, quantile, confidence, top))
    tb, stats = NB.n_env_ceiling_rows(big + wide)
    assert stats["heavy"].get("raised")
    assert tb["heavy"] == tb["@partial"]


def _sp2n_folded_silylamine():
    """N(SiMe3)3 folded so that two Si come within 1.30 x but beyond 1.15 x the Si-Si radii."""
    from delfin.weddell.detectors import n_environment as NE
    syms, P = _sp2n_embed("C[Si](C)(C)N([Si](C)(C)C)[Si](C)(C)C")
    n = syms.index("N")
    si = [i for i, s in enumerate(syms) if s == "Si"]
    P = P - P[n]
    a, b = si[0], si[1]
    # rotate Si(b) with its methyls about N towards Si(a) until Si...Si = 1.25 x (2 r_Si)
    target = 1.25 * 2.0 * NE._cov("Si")
    va, vb = P[a] / np.linalg.norm(P[a]), P[b] / np.linalg.norm(P[b])
    axis = np.cross(vb, va)
    axis /= np.linalg.norm(axis)
    r = np.linalg.norm(P[b])
    want = 2.0 * math.asin(min(1.0, target / (2.0 * r)))
    have = math.acos(float(np.clip(np.dot(va, vb), -1.0, 1.0)))
    t = have - want
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    R = np.eye(3) + math.sin(t) * K + (1 - math.cos(t)) * K @ K
    g = NE._Graph(syms, P)
    group = {b} | {j for j in g.nb[b] if j != n} | {h for j in g.nb[b] if j != n for h in g.nb[j] if h != b}
    for i in group:
        P[i] = R @ P[i]
    return syms, P, n, a, b


def test_a_folded_silylamine_stays_heavy_and_an_aziridine_stays_ring3():
    from delfin.weddell.detectors import n_environment as NE
    syms, P, n, a, b = _sp2n_folded_silylamine()
    d = float(np.linalg.norm(P[a] - P[b]))
    rr = 2.0 * NE._cov("Si")
    assert 1.15 * rr < d <= 1.30 * rr                    # a sigma-graph contact, no Si-Si bond
    g = NE._Graph(syms, P)
    assert b in g.nb[a] and not g.in_ring3(n)
    assert NE.classify_n(syms, P)[n] == "heavy"
    assert _n_classes("C1CN1C") == ["ring3"]


_CHILD = r'''
import json, sys
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from delfin.weddell.detectors import full_verdict as FV
from delfin.weddell.detectors import find_pyramidalization as PYR
from delfin.weddell.detectors import n_environment as NE

def sp2n_case_frame(smiles, walsh):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(m, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(m)
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    P = np.array(m.GetConformer().GetPositions())
    n = [i for i, k in NE.classify_n(syms, P).items() if not k.startswith(("amine", "hetero"))][0]
    g = NE.sigma_graph(syms, P)
    nb = g[n]
    a, b, c = P[nb[0]], P[nb[1]], P[nb[2]]
    nrm = np.cross(b - a, c - a); nrm /= np.linalg.norm(nrm)
    # each substituent as a rigid fragment (the atoms reached from it without passing the N); a ring
    # through the N has none, then the N alone moves along the normal (a small move keeps it planar-ish)
    frags = []
    for j in nb:
        seen, todo = {j}, [j]
        while todo:
            k = todo.pop()
            for m2 in g[k]:
                if m2 != n and m2 not in seen:
                    seen.add(m2); todo.append(m2)
        frags.append((j, sorted(seen)))
    rigid = all(not (set(f1) & set(f2)) for i1, (_, f1) in enumerate(frags) for _, f2 in frags[i1 + 1:])

    def bent(t):
        Q = P.copy()
        if not rigid:
            foot = P[n] - np.dot(P[n] - a, nrm) * nrm
            Q[n] = foot + t * nrm
            return Q
        for j, fr in frags:              # tilt every N-j bond away from +normal by t rad, about N
            u = P[j] - P[n]; ax = np.cross(nrm, u); ax /= np.linalg.norm(ax)
            K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
            R = np.eye(3) + np.sin(-t) * K + (1 - np.cos(-t)) * K @ K
            Q[fr] = (P[fr] - P[n]) @ R.T + P[n]
        return Q

    lo, hi = 0.0, (0.6 if rigid else 1.5)
    for _ in range(60):
        h = 0.5 * (lo + hi)
        if NE.walsh_and_sum(bent(h), n, nb)[0] < walsh: lo = h
        else: hi = h
    return syms, bent(0.5 * (lo + hi)), n

def sp2n_case_ceilings(syms, P, n):
    r = PYR.analyze_pyramidalization([(s, *p) for s, p in zip(syms, P.tolist())])
    sp = [x for x in r["sp2_centers"] if x["atom_idx"] == n][0]
    return FV._PYR_ENV.get(sp["env_sig"]), sp["env_sig"], NE.ceiling_for(NE.classify_n(syms, P)[n])

out = {}
for name, smi, walsh in json.loads(sys.argv[1]):
    syms, P, n = sp2n_case_frame(smi, walsh)
    env_thr, env, cls = sp2n_case_ceilings(syms, P, n)
    v = FV.run_full(syms, P, smi)
    fires = [f["detail"] for f in v["findings"] if f["type"] == "pyramidal_sp2" and n in f.get("atoms", [])]
    out[name] = {"env": env, "env_thr": env_thr, "class": cls, "fires": fires, "n_hard": v["n_hard"]}
print("SP2N_CHILD_JSON " + json.dumps(out, sort_keys=True))
'''

#: name, SMILES, the Walsh angle the N is moved to (between the two ceilings the child reports)
_CASES = [("amide", "CC(=O)N(C)C", 18.6), ("aniline", "CN(C)c1ccccc1", 18.6),
          ("phosphino_pyrrole", "CP(C)n1cccc1", 10.5)]


def _run(switch_on, tmp_path):
    script = tmp_path / "sp2n_child.py"
    script.write_text(textwrap.dedent(_CHILD), encoding="utf-8")
    env = dict(os.environ)
    env["PYTHONPATH"] = ROOT
    env["WEDDELL_CALIBRATION_DIR"] = str(tmp_path / "no_tables")
    env["WEDDELL_CRYSTAL_DIR"] = str(tmp_path / "no_crystals")
    env["DELFIN_CRYSTAL_TABLES_DIR"] = "none"
    env["DELFIN_EYE_PYRAMID_TABLE_REBUILT"] = "1"         # the best judge's COD signature table
    for k in ("EYE_CCDC_DIR", "EYE_SMILES_POOL", "WEDDELL_SMILES_POOL", "WEDDELL2_SP2N"):
        env.pop(k, None)
    if switch_on:
        env["WEDDELL2_SP2N"] = "1"
    res = subprocess.run([PY, str(script), json.dumps(_CASES)], env=env, cwd=ROOT,
                         capture_output=True, text=True, timeout=600)
    assert res.returncode == 0, res.stderr[-3000:]
    line = [ln for ln in res.stdout.splitlines() if ln.startswith("SP2N_CHILD_JSON ")][-1]
    return json.loads(line[len("SP2N_CHILD_JSON "):])


def test_reader_the_class_decides_through_run_full(tmp_path):
    off, on = _run(False, tmp_path), _run(True, tmp_path)
    am, an, pp = off["amide"], off["aniline"], off["phosphino_pyrrole"]
    # one neighbour-list signature for the amide N and the aniline N: the old reading cannot tell them apart
    assert am["env"] == an["env"] and am["env_thr"] == an["env_thr"]
    assert am["class"][1] < 18.6 < am["env_thr"] and an["class"][1] > 18.6
    assert pp["env_thr"] < 10.5 < pp["class"][1]
    # switch off: today's reading
    assert am["fires"] == [] and an["fires"] == []
    assert len(pp["fires"]) == 1 and "env[" in pp["fires"][0]
    # switch on: the pyramidal amide is caught, the aniline at the same angle is not; the pyrrole N (planar
    # family) keeps the stricter neighbour-list ceiling and its label: the class never loosens a planar N
    assert len(on["amide"]["fires"]) == 1 and "N class[amide]" in on["amide"]["fires"][0]
    assert on["aniline"]["fires"] == []
    assert on["phosphino_pyrrole"]["fires"] == pp["fires"]


def test_the_switch_is_off_in_the_package_and_the_table_is_registered():
    from delfin.weddell.detectors import n_environment as NE
    from delfin.crystaltables import _embedded_slots as ES
    if os.environ.get("WEDDELL2_SP2N") is None:
        assert NE.sp2n_on() is False
    assert ("n_environment.N_ENV_CEILING", "COD") in ES.EMBEDDED_SLOTS
    assert "delfin.weddell.detectors.n_environment" in ES.EMBEDDED_MODULES
    assert NE.N_ENV_CEILING and all(isinstance(v, float) for v in NE.N_ENV_CEILING.values())


_SWAP = r'''
import json
from delfin.weddell.detectors import n_environment as NE
print("SP2N_SWAP " + json.dumps({"amide": NE.ceiling_for("amide"), "nitro": NE.ceiling_for("nitro")}))
'''


def test_a_licensee_table_replaces_the_cod_ceilings(tmp_path):
    from delfin.weddell.detectors import n_environment as NE
    rows = dict(NE.N_ENV_CEILING)
    rows["amide"] = 12.5
    rows["nitro"] = 11.0
    f = tmp_path / "n_env.tsv"
    f.write_text("# source: test table\n# mode: replace\n" + "".join(f"{k}\t{v}\n" for k, v in sorted(rows.items())),
                 encoding="utf-8")
    script = tmp_path / "swap.py"
    script.write_text(_SWAP, encoding="utf-8")
    env = dict(os.environ)
    env["PYTHONPATH"] = ROOT
    env["DELFIN_CRYSTAL_TABLES_DIR"] = "none"
    env["DELFIN_TABLE_N_ENVIRONMENT.N_ENV_CEILING"] = str(f)
    res = subprocess.run([PY, str(script)], env=env, cwd=ROOT, capture_output=True, text=True, timeout=300)
    assert res.returncode == 0, res.stderr[-3000:]
    got = json.loads([ln for ln in res.stdout.splitlines() if ln.startswith("SP2N_SWAP ")][-1][10:])
    assert got["amide"] == ["amide", 12.5] and got["nitro"] == ["nitro", 11.0]
    assert math.isclose(NE.ceiling_for("amide")[1], NE.N_ENV_CEILING["amide"])
