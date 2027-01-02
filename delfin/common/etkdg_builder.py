"""ETKDG ensemble builder: RDKit ETKDGv3 + MMFF94s for metal-free SMILES.

AUTO's organic route builds with this for a metal-free SMILES (``AUTO_ORGANIC_ROUTE``,
on by default since 31.12.2026, ``no`` in the CONTROL switches it off;
delfin/common/auto_builder.py reads the switch); the funnel reaches it as
``etkdg`` through :func:`delfin.common.external_builders.build_frames`, the
same registry every constructor answers through.

Determinism: one fixed seed, results independent of the input SMILES's atom
order (the molecule is canonicalised before embedding).  Conformers are
embedded in small chunks with sequential seeds (conformer *i* has seed
``seed + i``), which gives exactly the conformers of one batched call, so a
build stopped by its time limit holds a prefix of the full build's work.
Every constant lives in :data:`ETKDG_DEFAULTS`, one place.

Stereo: every stereo element the SMILES specifies is enforced in the embed
and checked again after the optimisation (a frame that changed is dropped and
counted).  A stereo element the SMILES leaves unspecified is sampled freely,
so an ensemble of ``CC(N)C(=O)O`` holds both enantiomers.  Enhanced stereo
(CXSMILES AND/OR groups) is refused: build each stereoisomer as a SMILES of
its own.

Salts and other multi-fragment SMILES: each fragment is embedded and
optimised on its own; the largest fragment carries the ensemble, every other
fragment adds its lowest-energy conformer.  A charged fragment (a counter-ion)
goes next to an opposite formal charge of the fragments already placed, one
not yet paired, at van der Waals contact: of a fixed set of directions from
that charged atom, the one with the shortest charge-charge distance at which
every atom pair between fragments is at least the sum of the two van der
Waals radii.  A charged fragment with no such partner yet waits for one (a
2:1 salt whose cations are the larger fragments places the anion first),
and each charged atom pairs once, so a sulfate pairs its two O- with two
cations.  A neutral
fragment (a solvate, or a salt written without charges such as ``.Cl``) is
moved along +x until every such pair is at least the radii sum plus
``fragment_gap`` apart.  The energy of such a frame is the sum of the
fragments' own energies (no interaction term).
"""

from __future__ import annotations

import time

__all__ = ["ETKDG_DEFAULTS", "ETKDG_CONFORMERS_MAX", "etkdg_conformer_count",
           "etkdg_rotatable_bonds", "run_etkdg", "NotExpressible", "BuildStopped",
           "can_run"]


def can_run() -> bool:
    """Whether this interpreter can build an ETKDG ensemble: RDKit importable.

    The build runs in this process and nowhere else, so this is the whole of
    what decides whether an ETKDG button can do anything.  Looked up, not
    imported: RDKit costs seconds of a dashboard's start.
    """
    import importlib.util
    try:
        return importlib.util.find_spec("rdkit") is not None
    except (ImportError, ValueError):
        return False

#: The largest ensemble ETKDG_CONFORMERS may ask for: the validator refuses
#: more, and a larger value in the environment is capped at it.
ETKDG_CONFORMERS_MAX = 2000

#: Every constant of the builder, one place.  ``n_conformers`` is the cap of
#: the size rule ``min(300, 10 + 20 * rotatable bonds)``; the
#: ``ETKDG_CONFORMERS`` CONTROL key overrides it: the funnel hands it in as
#: the ``conformers`` option, the dashboard and a bare call may set it in the
#: runner environment (unset = the rule).  ``wall_s`` is the time limit of
#: the whole build (``None`` = none): build_frames hands in the tool's
#: timeout, and a build that reaches it keeps what it finished (marked
#: partial).  ``rmsd_prune`` is the heavy-atom RMSD (Angstrom, after the
#: force-field optimisation) under which the higher-energy frame of a pair is
#: a duplicate.
ETKDG_DEFAULTS = {
    "n_conformers": 300,                  # the cap of the size rule
    "n_conformers_floor": 10,             # + 0 rotatable bonds
    "n_conformers_per_rotatable": 20,
    "conformers": None,                   # ETKDG_CONFORMERS, None = the rule
    "seed": 20260704,                     # fixed: the same seed, the same frames
    "embed_chunk": 5,                     # conformers per embed call
    "rmsd_prune": 0.1,                    # heavy-atom RMSD, Angstrom
    "max_iterations": 200,                # ETKDG embed
    "opt_iterations": 2000,               # force-field refinement
    "uff_fallback": True,                 # MMFF94s absent -> UFF, recorded
    "fragment_gap": 0.5,                  # Angstrom beyond the vdW contact
    "wall_s": None,                       # time limit in seconds, None = none
}


class NotExpressible(ValueError):
    """The SMILES this builder cannot take (the runner contract's refusal)."""


class BuildStopped(RuntimeError):
    """The build was cancelled (a new build in the same editor)."""


def _positive_conformer_count(raw) -> int | None:
    """*raw* as a positive integer (at most :data:`ETKDG_CONFORMERS_MAX`),
    else ``None`` (the rule)."""
    text = str(raw if raw is not None else "").strip()
    if not text:
        return None
    try:
        value = int(text)
    except ValueError:
        return None
    return min(value, ETKDG_CONFORMERS_MAX) if value > 0 else None


def _etkdg_env_override(environ) -> int | None:
    """The ``ETKDG_CONFORMERS`` override, read through the runner environment
    (unset or unreadable = the rule)."""
    return _positive_conformer_count((environ or {}).get("ETKDG_CONFORMERS"))


def conformer_override(options=None, environ=None) -> int | None:
    """The ``ETKDG_CONFORMERS`` override in force: the ``conformers`` option
    (the CONTROL key, as the funnel hands it in) before the environment's."""
    explicit = _positive_conformer_count((options or {}).get("conformers"))
    return explicit if explicit is not None else _etkdg_env_override(environ)


def etkdg_conformer_count(smiles: str, options=None, environ=None) -> int:
    """N = min(300, 10 + 20 * rotatable bonds); ``ETKDG_CONFORMERS`` wins."""
    opts = dict(ETKDG_DEFAULTS, **(options or {}))
    override = conformer_override(options, environ)
    if override is not None:
        return override
    n_rot = etkdg_rotatable_bonds(smiles)
    return min(int(opts["n_conformers"]),
               int(opts["n_conformers_floor"]) + int(opts["n_conformers_per_rotatable"]) * n_rot)


def etkdg_rotatable_bonds(smiles: str) -> int:
    """Rotatable bonds of *smiles* (RDKit's default strict count)."""
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdMolDescriptors
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return 0
    return int(rdMolDescriptors.CalcNumRotatableBonds(mol))


#: The largest steric number (neighbours + lone pairs, VSEPR) ETKDG builds:
#: its distance bounds and MMFF94s/UFF know tetrahedral, trigonal and linear
#: centres, not the octahedral, trigonal-bipyramidal, square-planar or
#: see-saw ones of hypervalent main-group atoms (PF6-, SF6, PCl5, XeF4,
#: TeCl4, I(III)).  Measured on #1799: F-P-F from 30 to 177 degrees in PF6-.
_ETKDG_MAX_STERIC_NUMBER = 4


def _etkdg_steric_number(atom, table) -> int:
    """Neighbours plus lone pairs of *atom* (sanitised, implicit H counted).

    A donor's dative bond (``P->B``) is drawn from one of its lone pairs,
    so that pair is not counted a second time."""
    electrons = (table.GetNOuterElecs(atom.GetAtomicNum()) - atom.GetFormalCharge()
                 - atom.GetTotalValence() - atom.GetNumRadicalElectrons())
    donated = sum(1 for b in atom.GetBonds()
                  if str(b.GetBondType()) == "DATIVE"
                  and b.GetBeginAtomIdx() == atom.GetIdx())
    return atom.GetTotalDegree() + max(0, max(0, electrons) // 2 - donated)


def etkdg_refusal(smiles: str) -> str | None:
    """Why ETKDG cannot build *smiles* as written, or ``None`` when it can.

    The one list of what the builder refuses before it embeds, read by the
    build (:func:`_canonical_mol` raises it as :class:`NotExpressible`) and
    by AUTO's route (auto_builder.route_constructors plans no ETKDG for it,
    so the rest of the route builds): a SMILES RDKit cannot read; enhanced
    stereo (the canonical SMILES would make it absolute); an atropisomer
    axis or the stereo of cumulated double bonds (allene axis, butatriene
    cis/trans), which the canonical round trip drops so both forms would be
    built; and a centre with a steric number above
    :data:`_ETKDG_MAX_STERIC_NUMBER`."""
    from rdkit import Chem
    mol = Chem.MolFromSmiles(str(smiles or "").strip())
    if mol is None or mol.GetNumAtoms() < 1:
        return "ETKDG cannot read the SMILES: %r" % str(smiles)[:200]
    if any(g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE
           for g in mol.GetStereoGroups()):
        return ("ETKDG does not build enhanced stereo (CXSMILES AND/OR groups): "
                "build each stereoisomer as a SMILES of its own, or leave the "
                "centre unspecified to sample both")
    if any(str(b.GetStereo()).startswith("STEREOATROP") for b in mol.GetBonds()):
        return ("ETKDG does not keep an atropisomer axis the SMILES sets "
                "(the canonical SMILES drops it, so both atropisomers would "
                "be built)")
    if any(mark in str(smiles) for mark in "@/\\"):
        from delfin.common.stereo_gate import _stereo_gate_cumulenes
        if any(_stereo_gate_cumulenes(mol)):
            return ("ETKDG does not keep the stereo of cumulated double bonds "
                    "(allene axis, butatriene cis/trans): RDKit drops it when "
                    "it reads the SMILES, so both forms would be built")
    # A SMILES with a metal is refused by the build itself, with its own
    # message (and RDKit's valence of a donor atom leaves the M-L bond out).
    from delfin.common.external_builders import _NON_METALS
    if any(a.GetSymbol() not in _NON_METALS for a in mol.GetAtoms()):
        return None
    table = Chem.GetPeriodicTable()
    crowded = sorted({a.GetSymbol() for a in mol.GetAtoms()
                      if _etkdg_steric_number(a, table) > _ETKDG_MAX_STERIC_NUMBER})
    if crowded:
        return ("ETKDG builds no centre with more than %d electron domains "
                "(hypervalent %s: octahedral, trigonal-bipyramidal, square-"
                "planar or see-saw); its bounds and force fields have no such "
                "shape" % (_ETKDG_MAX_STERIC_NUMBER, ", ".join(crowded)))
    # No force field (aromatic Se, a bare noble-gas atom): the build would
    # hand on raw distance-geometry coordinates, so the route plans none.
    from rdkit.Chem import AllChem
    with_h = Chem.AddHs(mol)
    if not (AllChem.MMFFHasAllMoleculeParams(with_h)
            or AllChem.UFFHasAllMoleculeParams(with_h)):
        return ("ETKDG has no force field for this SMILES (neither MMFF94s "
                "nor UFF parameters), so it would hand on unrelaxed "
                "distance-geometry coordinates")
    return None


def _canonical_mol(smiles: str):
    """The molecule from *smiles*, canonicalised so the input spelling's atom
    order never reaches the embed (two spellings -> one ensemble).  What
    :func:`etkdg_refusal` names is refused."""
    from rdkit import Chem
    refusal = etkdg_refusal(smiles)
    if refusal is not None:
        raise NotExpressible(refusal)
    mol = Chem.MolFromSmiles(smiles)
    canonical = Chem.MolToSmiles(mol)
    mol = Chem.MolFromSmiles(canonical)
    if mol is None or mol.GetNumAtoms() < 1:
        raise NotExpressible("ETKDG cannot re-read the canonical SMILES: %r" % smiles[:200])
    return mol


class _EtkdgBudget:
    """The whole build's time limit and its cancel flag, asked between steps.

    Embedding and optimising stop at :data:`GENERATION_SHARE` of the limit,
    so the stereo check and the pruning of what was built still fit in it."""

    GENERATION_SHARE = 0.8

    def __init__(self, wall_s, stop=None):
        now = time.monotonic()
        self.wall_s = None if wall_s is None else float(wall_s)
        self.deadline = None if wall_s is None else now + float(wall_s)
        self.generation_deadline = (None if wall_s is None
                                    else now + self.GENERATION_SHARE * float(wall_s))
        self.stop = stop
        self.timed_out = False

    def _etkdg_deadline_passed(self, deadline) -> bool:
        if self.stop is not None and self.stop():
            raise BuildStopped("the ETKDG build was stopped")
        if deadline is not None and time.monotonic() >= deadline:
            self.timed_out = True
            return True
        return False

    def generation_spent(self) -> bool:
        return self._etkdg_deadline_passed(self.generation_deadline)

    def budget_spent(self) -> bool:
        return self._etkdg_deadline_passed(self.deadline)


def run_etkdg(smiles: str, work: str, options=None, environ=None, stop=None) -> tuple:
    """The ensemble of *smiles*: ``([{'label', 'symbols', 'coords',
    'energy'}, ...], extra)`` — the runner shape every builder answers with
    (delfin/cluster_bench/tool_workers/smiles_tools.py: ``frames`` a list of
    ``{'label', 'symbols', 'coords', 'energy'}``).

    ETKDGv3 with a fixed seed, explicit hydrogens, ``enforceChirality`` on;
    MMFF94s optimisation when parameters exist (else UFF, recorded); frames
    whose stereochemistry changed over the optimisation are dropped and
    counted; frames are ordered by force-field energy (kcal/mol) and pruned
    by heavy-atom RMSD, the lower-energy frame of a near-duplicate pair
    staying.  *stop* (a callable) cancels the build when it answers true.
    RDKit's log is silenced for this build only.
    """
    from rdkit import rdBase
    with rdBase.BlockLogs():
        return _run_etkdg(smiles, options, environ, stop)


def _run_etkdg(smiles, options, environ, stop) -> tuple:
    import numpy as np
    from rdkit import Chem

    # The builder's contract is the metal-free organic route: with a metal,
    # AUTO's route does not change (auto_builder.route, AUTO_ORGANIC_ROUTE).
    # The metal test reuses auto_builder's own _NON_METALS list so both sides
    # answer the same question the same way.
    from delfin.common.external_builders import _NON_METALS
    mol = _canonical_mol(smiles)
    metals = sorted({a.GetSymbol() for a in mol.GetAtoms()
                     if a.GetSymbol() not in _NON_METALS})
    if metals:
        raise NotExpressible(
            "ETKDG builds metal-free molecules only, and this SMILES contains "
            "a metal (%s). For a metal complex choose AUTO or a complex "
            "builder; for a salt with a metal counter-ion, remove the "
            "counter-ion or choose AUTO." % ", ".join(metals))

    opts = dict(ETKDG_DEFAULTS, **(options or {}))
    budget = _EtkdgBudget(opts.get("wall_s"), stop)
    n_confs = etkdg_conformer_count(smiles, options, environ)
    rot_bonds = etkdg_rotatable_bonds(smiles)

    mol = Chem.AddHs(mol)          # explicit H: AddHs returns a NEW molecule
    mapping: list = []
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True,
                             fragsMolAtomMapping=mapping)
    # The largest fragment (most heavy atoms, then the first) carries the
    # ensemble; every other fragment adds its lowest-energy conformer.
    order = sorted(range(len(frags)),
                   key=lambda k: (-frags[k].GetNumHeavyAtoms(), mapping[k][0]))
    main = order[0]
    built = {}
    for k in order:
        n_k = n_confs if k == main else min(
            n_confs, etkdg_conformer_count(Chem.MolToSmiles(frags[k]), environ={}))
        built[k] = _etkdg_fragment_ensemble(frags[k], n_k, opts, budget)
        if not built[k]["ids"]:
            break
    head = built[main]
    extra = {"n_confs": head["n_embedded"], "n_optimised": head["n_optimised"],
             "rotatable_bonds": rot_bonds,
             "optimiser": "/".join(sorted({b["optimiser"] for b in built.values()})),
             "stereo_dropped": sum(b["stereo_dropped"] for b in built.values()),
             "n_conformers_requested": n_confs, "fragments": len(frags),
             "energy_min": head["energy_min"]}
    if budget.timed_out:
        extra["timed_out"] = True
        extra["wall_s"] = budget.wall_s
    if any(not built.get(k, {}).get("ids") for k in order):
        extra["n_kept"] = 0
        if budget.timed_out:
            extra["error"] = ("ETKDG reached its time limit of %g s before a "
                              "conformer was finished" % budget.wall_s)
        elif extra["stereo_dropped"]:
            extra["error"] = ("every ETKDG conformer changed its specified "
                              "stereochemistry over the optimisation (%d dropped)"
                              % extra["stereo_dropped"])
        else:
            extra["error"] = "ETKDG embedded nothing"
        return [], extra

    symbols = [atom.GetSymbol() for atom in mol.GetAtoms()]
    others = [(k, built[k]["ids"][0]) for k in order[1:]]
    frames = []
    for conf_id in head["ids"]:
        coords = np.zeros((mol.GetNumAtoms(), 3))
        xyz = frags[main].GetConformer(conf_id).GetPositions()
        coords[list(mapping[main])] = xyz
        energy = head["energies"][conf_id]
        for k, moved in _etkdg_assemble_fragments(
                frags, main, xyz, [(k, frags[k].GetConformer(cid).GetPositions())
                                   for k, cid in others],
                float(opts["fragment_gap"])):
            coords[list(mapping[k])] = moved
        for k, cid in others:
            e_k = built[k]["energies"][cid]
            energy = None if energy is None or e_k is None else energy + e_k
        frames.append({"label": "etkdg-conf%d" % conf_id, "symbols": symbols,
                       "coords": coords.tolist(),
                       "energy": None if energy is None else float(energy)})
    extra["n_kept"] = len(frames)
    return frames, extra


def _etkdg_fragment_ensemble(frag, n_confs: int, opts, budget) -> dict:
    """Embed, optimise, stereo-check, order and prune one fragment's
    conformers in place; ``ids`` are the kept ones, lowest energy first."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    reference = Chem.Mol(frag)                  # stereo as the SMILES wrote it
    out = {"ids": [], "energies": {}, "n_embedded": 0, "n_optimised": 0,
           "stereo_dropped": 0, "optimiser": "none", "energy_min": None}
    # Embed a chunk, optimise it, then the next chunk: a build that reaches
    # its time limit holds optimised conformers, a prefix of the full build's.
    setup = _etkdg_force_field_setup(frag, opts)
    if setup["name"] == "none":
        # Raw distance-geometry coordinates are bounds, not a structure: the
        # rest of the route builds a SMILES no force field can relax.
        raise NotExpressible(
            "ETKDG has no force field for %s (neither MMFF94s nor UFF "
            "parameters), so it would hand on unrelaxed distance-geometry "
            "coordinates" % Chem.MolToSmiles(Chem.RemoveHs(frag)))
    out["optimiser"] = setup["name"]
    chunk = max(1, int(opts["embed_chunk"]))
    n_embedded = 0
    optimised: list = []
    for start in range(0, n_confs, chunk):
        if budget.generation_spent():
            break
        params = AllChem.ETKDGv3()
        params.randomSeed = int(opts["seed"]) + start
        params.enableSequentialRandomSeeds = True
        params.clearConfs = False
        params.enforceChirality = True
        params.useSmallRingTorsions = True
        params.maxIterations = int(opts["max_iterations"])
        new = list(AllChem.EmbedMultipleConfs(
            frag, numConfs=min(chunk, n_confs - start), params=params))
        n_embedded += len(new)
        for conf_id in new:
            if optimised and budget.generation_spent():
                break
            out["energies"][conf_id] = _relax_etkdg_conformer(frag, conf_id, setup)
            optimised.append(conf_id)
    # conformers embedded but not optimised before the limit are not kept
    for conf in list(frag.GetConformers()):
        if conf.GetId() not in out["energies"]:
            frag.RemoveConformer(conf.GetId())
    out["n_embedded"] = n_embedded
    out["n_optimised"] = len(optimised)

    # Stereo after optimisation: a frame whose stereochemistry changed over
    # the relaxation is dropped, never ranked (E/Z check; chirality too).
    checked, dropped = _drop_changed_stereo(frag, optimised, reference, budget)
    out["stereo_dropped"] = len(dropped)
    kept = [i for i in checked if i not in dropped]
    kept.sort(key=lambda i: (out["energies"][i] is None, out["energies"][i] or 0.0, i))
    if kept:
        out["energy_min"] = out["energies"][kept[0]]
    # Heavy-atom RMSD pruning in energy order: the lower-energy frame of a
    # near-duplicate pair stays.
    out["ids"] = _prune_rmsd(frag, kept, float(opts["rmsd_prune"]), budget)
    return out


def _etkdg_force_field_setup(mol, opts) -> dict:
    """MMFF94s when parameters exist for the molecule (asked for by name:
    RDKit's default variant is MMFF94), else UFF (recorded), else none."""
    from rdkit.Chem import AllChem
    max_iters = int(opts["opt_iterations"])
    if AllChem.MMFFHasAllMoleculeParams(mol):
        props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
        return {"name": "MMFF94s", "props": props, "max_iters": max_iters}
    if opts.get("uff_fallback") and AllChem.UFFHasAllMoleculeParams(mol):
        return {"name": "UFF", "props": None, "max_iters": max_iters}
    return {"name": "none", "props": None, "max_iters": max_iters}


def _relax_etkdg_conformer(mol, conf_id: int, setup) -> float | None:
    """Optimise conformer *conf_id* in place; its force-field energy
    (kcal/mol), ``None`` without a force field."""
    from rdkit.Chem import AllChem
    if setup["name"] == "MMFF94s":
        ff = AllChem.MMFFGetMoleculeForceField(mol, setup["props"], confId=conf_id)
    elif setup["name"] == "UFF":
        ff = AllChem.UFFGetMoleculeForceField(mol, confId=conf_id)
    else:
        return None
    ff.Minimize(maxIts=setup["max_iters"])
    return float(ff.CalcEnergy())


def _drop_changed_stereo(mol, ids, reference, budget=None) -> tuple:
    """``(checked, dropped)``: the conformer ids judged before the time limit
    ran out, and those whose stereochemistry no longer matches *reference*.

    Only the stereo elements the SMILES specifies are judged: every double
    bond the reference marks E/Z, and every chiral centre.  Each frame's
    stereochemistry is re-perceived from its 3D coordinates and compared
    against the reference's; a changed E/Z bond or a flipped centre drops
    the frame (counted by the caller).  Ring double bonds the SMILES never
    marked E/Z cannot drop a frame: the embed may fold them, but that is
    not stereo the input asked for.  A frame not judged (time limit) is not
    kept: its stereo is not known; the first frame is always judged."""
    from rdkit import Chem
    ez_bonds = {b.GetIdx(): b.GetStereo() for b in reference.GetBonds()
                if b.GetStereo() in (Chem.BondStereo.STEREOE,
                                     Chem.BondStereo.STEREOZ)}
    chiral_atoms = {a.GetIdx(): a.GetChiralTag() for a in reference.GetAtoms()
                    if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    if not ez_bonds and not chiral_atoms:
        return list(ids), []
    checked, dropped = [], []
    for conf_id in ids:
        if checked and budget is not None and budget.budget_spent():
            break
        probe = Chem.Mol(mol, False, conf_id)       # this conformer only
        Chem.AssignStereochemistryFrom3D(probe, confId=conf_id)
        flipped = False
        for idx, ref_stereo in ez_bonds.items():
            if probe.GetBondWithIdx(idx).GetStereo() != ref_stereo:
                flipped = True
                break
        if not flipped:
            for idx, tag in chiral_atoms.items():
                if probe.GetAtomWithIdx(idx).GetChiralTag() != tag:
                    flipped = True
                    break
        checked.append(conf_id)
        if flipped:
            dropped.append(conf_id)
    return checked, dropped


def _prune_rmsd(mol, ids, threshold: float, budget=None) -> list:
    """Heavy-atom RMSD prune over *ids* in the order given (energy order): a
    frame within *threshold* of one already kept is a duplicate and goes.
    The first frame is always kept; when the time limit runs out, the frames
    not yet compared are left out (the build is marked partial)."""
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign
    heavy = Chem.RemoveHs(Chem.Mol(mol))       # heavy-atom RMSD: Hs out
    kept = []
    for conf_id in ids:
        if kept and budget is not None and budget.budget_spent():
            break
        if any(rdMolAlign.GetBestRMS(heavy, heavy, conf_id, other) < threshold
               for other in kept):
            continue
        kept.append(conf_id)
    return kept


def _etkdg_fibonacci_directions(n: int = 120):
    """*n* unit vectors spread evenly over the sphere (a Fibonacci lattice):
    a fixed set, so the placement is deterministic."""
    import numpy as np
    i = np.arange(n) + 0.5
    z = 1.0 - 2.0 * i / n
    r = np.sqrt(1.0 - z * z)
    phi = np.pi * (3.0 - np.sqrt(5.0)) * i
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], axis=1)


def _etkdg_rotate_onto(vectors, v_from, v_to):
    """*vectors* rotated by the smallest rotation taking *v_from* onto *v_to*
    (both unit vectors); Rodrigues' formula."""
    import numpy as np
    axis = np.cross(v_from, v_to)
    s = float(np.linalg.norm(axis))
    c = float(np.dot(v_from, v_to))
    if s < 1e-9:
        if c > 0:
            return vectors
        # antiparallel: a half turn about any axis normal to v_from
        normal = np.cross(v_from, [1.0, 0.0, 0.0])
        if np.linalg.norm(normal) < 1e-6:
            normal = np.cross(v_from, [0.0, 1.0, 0.0])
        axis, s, c = normal / np.linalg.norm(normal), 0.0, -1.0
        k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
        rot = np.eye(3) + 2.0 * k @ k
        return vectors @ rot.T
    axis = axis / s
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    rot = np.eye(3) + s * k + (1.0 - c) * k @ k
    return vectors @ rot.T


#: Below this |tail| (Angstrom, the fragment's centroid seen from its charged
#: atom) an ion counts as centred on its charge (NH4+, TMA+, Cl-): it is not
#: turned, since a tail that short has no direction above the float noise.
ION_TAIL_MIN = 0.1
#: Two directions whose contact distances differ by less than this
#: (Angstrom) are a tie, which the lower Fibonacci index wins: far below any
#: chemical difference, far above float noise.
ION_TIE_TOL = 1e-4


def _etkdg_assemble_fragments(frags, main, main_xyz, others, gap: float):
    """``[(k, xyz), ...]``: every fragment of *others* (``(k, own xyz)``)
    placed around the main fragment, in two kinds of pass.

    A charged fragment waits until an opposite charge not yet paired has been
    placed, then pairs with it (each charged atom pairs with one partner, so
    a sulfate pairs its two O- with two cations); a neutral fragment is
    placed at once.  When a pass places nothing, what is left pairs with an
    opposite charge already paired, else follows the neutral rule."""
    placed = [(frags[main], main_xyz)]
    # the placed charged atoms: [position, sign, paired]
    charges = [[main_xyz[a.GetIdx()], 1 if a.GetFormalCharge() > 0 else -1, False]
               for a in frags[main].GetAtoms() if a.GetFormalCharge()]
    out = []
    pending = list(others)
    strict = True
    while pending:
        progress = False
        for item in list(pending):
            k, own = item
            frag = frags[k]
            charged = any(a.GetFormalCharge() for a in frag.GetAtoms())
            got = _place_etkdg_ion_pair(placed, charges, frag, own, unpaired_only=strict)
            if got is None and charged and strict:
                continue                                  # wait for a partner
            if got is None:
                moved, b_idx = _place_etkdg_fragment_apart(placed, frag, own, gap), None
            else:
                moved, b_idx = got
            charges.extend([moved[a.GetIdx()], 1 if a.GetFormalCharge() > 0 else -1,
                            a.GetIdx() == b_idx]
                           for a in frag.GetAtoms() if a.GetFormalCharge())
            placed.append((frag, moved))
            out.append((k, moved))
            pending.remove(item)
            progress = True
        if not progress:
            strict = False
    return out


def _place_etkdg_ion_pair(placed, charges, frag, xyz, unpaired_only=True):
    """``(xyz placed as a contact ion pair, index of its paired atom)``, or
    ``None`` when it has no partner (no formal charge on it, or no opposite
    one placed -- not yet paired, with *unpaired_only*): the module docstring
    says how.

    The partner is the first opposite charge not yet paired (else, without
    *unpaired_only*, the first opposite one).  For every direction ``u`` of a
    fixed set, the fragment's charged atom B sits at ``A + t u`` (A the
    partner), the fragment turned so that its centroid lies beyond B along
    ``u`` (an ion centred on its charge is not turned, :data:`ION_TAIL_MIN`);
    ``t`` is the smallest value at which every atom pair between fragments is
    at least the sum of the two van der Waals radii (solved pair by pair, no
    step search).  The shortest ``t`` wins; ties within :data:`ION_TIE_TOL`
    go to the first direction."""
    import numpy as np
    from rdkit import Chem
    pick = None
    for a in frag.GetAtoms():
        if not a.GetFormalCharge():
            continue
        sign = 1 if a.GetFormalCharge() > 0 else -1
        partner = next((c for c in charges if c[1] == -sign and not c[2]), None)
        if partner is None and not unpaired_only:
            partner = next((c for c in charges if c[1] == -sign), None)
        if partner is not None:
            pick = (a.GetIdx(), partner)
            break
    if pick is None:
        return None
    b_idx, partner = pick
    table = Chem.GetPeriodicTable()
    have = np.vstack([c for _f, c in placed])
    have_r = np.concatenate([[table.GetRvdw(a.GetAtomicNum()) for a in f.GetAtoms()]
                             for f, _c in placed])
    own_r = np.array([table.GetRvdw(a.GetAtomicNum()) for a in frag.GetAtoms()])
    need = (have_r[:, None] + own_r[None, :]).ravel()             # (P,)
    xyz = np.asarray(xyz, dtype=float)
    offsets = xyz - xyz[b_idx]                                    # B at the origin
    tail = offsets.mean(axis=0)
    tail_n = float(np.linalg.norm(tail))
    a_pos = np.asarray(partner[0], dtype=float)
    best_t, best_xyz = None, None
    for u in _etkdg_fibonacci_directions():
        r = offsets if tail_n < ION_TAIL_MIN else _etkdg_rotate_onto(offsets, tail / tail_n, u)
        # atom j of the fragment at A + t u + r_j; pair (i, j) needs
        # |w + t u| >= R with w = A + r_j - p_i: t outside (t1, t2)
        w = (a_pos[None, None, :] + r[None, :, :] - have[:, None, :]).reshape(-1, 3)
        b = w @ u
        disc = b * b - (np.einsum("ij,ij->i", w, w) - need * need)
        hit = disc > 0
        root = np.sqrt(np.where(hit, disc, 0.0))
        t1, t2 = -b - root, -b + root + 1e-9
        t = 0.0
        for _ in range(len(t1) + 1):
            blocked = hit & (t1 < t) & (t < t2)
            if not blocked.any():
                break
            t = float(t2[blocked].max())
        if best_t is None or t < best_t - ION_TIE_TOL:
            best_t, best_xyz = t, a_pos + t * u + r
    partner[2] = True
    return best_xyz, b_idx


def _place_etkdg_fragment_apart(placed, frag, xyz, gap: float):
    """*xyz* (one fragment) moved along +x from the placed fragments until
    every atom pair between it and them is at least the sum of the two van
    der Waals radii plus *gap* apart.  Deterministic: the fragment's own
    centroid starts at the placed atoms' centroid and moves in 0.05 Angstrom
    steps."""
    import numpy as np
    from rdkit import Chem
    table = Chem.GetPeriodicTable()
    have = np.vstack([c for _f, c in placed])
    have_r = np.concatenate([[table.GetRvdw(a.GetAtomicNum()) for a in f.GetAtoms()]
                             for f, _c in placed])
    own_r = np.array([table.GetRvdw(a.GetAtomicNum()) for a in frag.GetAtoms()])
    need = have_r[:, None] + own_r[None, :] + gap
    xyz = np.asarray(xyz, dtype=float)
    start = xyz - xyz.mean(axis=0) + have.mean(axis=0)
    span = float(np.ptp(have, axis=0).max() + np.ptp(xyz, axis=0).max() + need.max())
    for i in range(int(span / 0.05) + 2):
        moved = start + np.array([0.05 * i, 0.0, 0.0])
        d = np.linalg.norm(have[:, None, :] - moved[None, :, :], axis=-1)
        if (d >= need).all():
            return moved
    raise NotExpressible("ETKDG could not place the fragments of the SMILES apart")
