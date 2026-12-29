"""rxembed, Molassembler and MetalloGen: one build per tool, run in the tool's own interpreter.

Shared by the dashboard / CONTROL build (``delfin.common.external_builders``, which imports this
module in the worker it starts) and by the cluster batch worker (``smiles_worker.py``, which
imports it as a sibling file).  Standard library only at import time, so it loads in each tool's
environment whatever else that environment has (Molassembler's has no RDKit), and it imports
nothing else from DELFIN.

Each ``run_<tool>`` returns ``(frames, extra)``: ``frames`` a list of
``{'label', 'symbols', 'coords' (Angstrom), 'energy' (or None)}`` in the tool's order, ``extra`` a
dict with what the run reports about itself.  A SMILES the tool cannot take raises
:class:`NotExpressible`; nothing ever falls back to another builder.

rxembed (github.com/aligfellow/rxembed, MIT; pinned commit 9c0ba5a6, version 0.2.0)
    ``rx.embed(rx.isomers(smiles))`` exactly as its README's "Metal Complexes" section: every
    stereoisomer and every coordination arrangement on rxembed's default polyhedron of the
    coordination number, its default conformer count and seed.  Python >= 3.12, RDKit >= 2026.9.1.
    With ``geometries='all'`` (what the dashboard and CONTROL ask for) every polyhedron of
    rxembed's register for the site count is one ``rx.embed(rx.isomers(smiles, geometry=code))``;
    ``'default'`` (the default here and the cluster batch's mode) is the single call above.

Molassembler (Sobez & Reiher, JCIM 2020, 60, 3884; scine-molassembler 3.0.1, BSD-3)
    ``io.experimental.from_smiles_multiple``; the component that holds a metal (else the largest)
    is taken.  Its SMILES reader does not parse dative bonds (``->``), so such a SMILES is not
    expressible; write the complex charge-separated.  Every stereoisomer is enumerated by assigning
    each unassigned atom and bond stereopermutator in turn (the molecule is copied after each
    assignment because ranking can change), iteratively and with the ranking feedback detected
    (:func:`masm_enumerate`, the enumeration of the paper benchmark's v3 runner); each isomer is
    canonicalised and kept only when no earlier one compares equal (meso forms once), at most
    ``max_isomers`` (1000) distinct ones.  Isomers without an unassigned stereopermutator are
    embedded first, feedback leaves last.  Each isomer gets
    ``dg.generate_ensemble(isomer, num_confs, seed + i, Configuration())``; coordinates come in Bohr
    and are converted to Angstrom.  With ``shapes='default'`` (the default here and the cluster
    batch's mode) Molassembler picks one polyhedron per centre from its graph model (Pt(II)/Pd(II)
    with four donors: tetrahedral); ``shapes='all'`` (what the dashboard and CONTROL ask for) runs
    every shape combination per metal centre, the inferred one first, each in a child process of
    its own with an equal share of the time left (the paper benchmark's v3 runner).

MetalloGen (Lee, Park, Park & Kim, JCIM 2025, 65, 11878; github.com/kyunghoonlee777/MetalloGen,
BSD-3; pinned commit fa26e2ad)
    Its default calculator is xTB through Gaussian (``xtb-gaussian``); DELFIN uses only its ORCA
    calculator (``-c orca``: ORCA's ``! XTB2``, GFN2-xTB through ORCA's ``otool_xtb``), which needs
    no Gaussian.  MetalloGen builds the one arrangement its m-SMILES writes (donor -> numbered
    site of a named geometry); the m-SMILES are written here from DELFIN's split of the SMILES,
    one per distinct arrangement of the donor sites on each geometry (proper rotations of the
    polyhedron, automorphisms of each ligand and swaps of identical ligands identify
    arrangements, mirror images are kept; donors of one ligand at most four bonds apart never sit
    more than 135 degrees apart; at most ``max_arrangements`` per geometry, ``truncated`` says
    when that cut).  Each m-SMILES is built as MetalloGen's command line builds it (``run.main``:
    its embedding scales, ``TMCGenerator.sample_conformer``, Butina clustering at 0.5 A, final
    relaxation with the calculator, ``num_conformer`` cap), with ``random`` and ``numpy.random``
    seeded to ``seed + index`` first; energies are the calculator's (Hartree, GFN2-xTB).  Paths
    with blanks or shell characters are refused: MetalloGen hands them to the shell unquoted.
"""

from __future__ import annotations

import copy
import itertools
import math
import os
import shutil
import sys
import tempfile

BOHR_TO_ANGSTROM = 0.529177210903

#: Defaults, the same for the dashboard, CONTROL and the cluster batch.
RXEMBED_DEFAULTS = {"n": None, "seed": None, "geometries": "default", "as_drawn": None}
MOLASSEMBLER_DEFAULTS = {"num_confs": 10, "max_isomers": 1000, "seed": 42, "shapes": "default",
                         "wall_s": None}
METALLOGEN_DEFAULTS = {"geometries": "common", "num_conformer": 10, "final_relax": 1,
                       "max_arrangements": 48, "calculator": "orca", "seed": 42}

#: MetalloGen geometries (its globalvars names, typos included) per number of donor sites.
#: ``common``: the polyhedra the other constructors build; ``all``: every one MetalloGen knows.
METALLOGEN_GEOMS = {
    "common": {2: ["2_linear"], 3: ["3_trigonal_planar"],
               4: ["4_square_planar", "4_tetrahedral"],
               5: ["5_trigonal_bipyramidal", "5_square_pyramidal"],
               6: ["6_octahedral"], 7: ["7_pentagonal_bipyramidal"],
               8: ["8_squre_antiprismatic"]},
    "all": None,  # MetalloGen's own CN_known_geometries_dict, read in its environment
}

#: Donors of one ligand this many bonds apart or closer must not sit trans (> 135 degrees).
CHELATE_TRANS_MAX_BONDS = 4

_ST_METALS = {
    "Li", "Be", "Na", "Mg", "Al", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu",
    "Zn", "Ga", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "Fr", "Ra",
    "Ac", "Th", "Pa", "U", "Np", "Pu", "Am",
}


class NotExpressible(ValueError):
    """A SMILES the tool cannot take, with the reason."""


def st_read_xyz_frames(path):
    """``[(comment, symbols, coords)]`` of a multi-frame xyz file."""
    out = []
    with open(path) as fh:
        lines = fh.read().splitlines()
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i].split()[0])
        syms, xyz = [], []
        for row in lines[i + 2:i + 2 + n]:
            p = row.split()
            syms.append(p[0])
            xyz.append([float(p[1]), float(p[2]), float(p[3])])
        out.append((lines[i + 1] if i + 1 < len(lines) else "", syms, xyz))
        i += 2 + n
    return out


# ---------------------------------------------------------------------------
# rxembed
# ---------------------------------------------------------------------------

def rx_sites(smi):
    """Per metal centre the coordination sites rxembed itself counts.

    Port of ``rx_v3_lib.rx_sites``: rxembed's canonical metal graph, donor bonds,
    haptic faces collapsed to one centroid site.  -> list of ``{'metal', 'sym',
    'q', 'sites', 'faces', 'geoms'}``; ``geoms`` is rxembed's own polyhedron
    register for the site count, default first.
    """
    from rxembed import api
    from rxembed.graph import metal_indices
    from rxembed.metal.centres import chemical_graph, collapse_haptic
    from rxembed.metal.polyhedra import geometries_for_cn
    from rxembed.metal.sphere import LigandFacts

    mol = api._mol_from_source(smi, "rx.isomers")
    facts = LigandFacts(chemical_graph(mol))
    out = []
    for m in metal_indices(mol):
        donors = [d for d, mm in facts.donor_bonds if mm == m]
        col = collapse_haptic(facts.mol, donors)
        n = len(col.sites)
        atom = mol.GetAtomWithIdx(m)
        out.append({"metal": m, "sym": atom.GetSymbol(),
                    "q": atom.GetFormalCharge(), "sites": n,
                    "faces": len(col.haptic),
                    "geoms": [p.code for p in geometries_for_cn(n)]})
    return out


def geometry_choice(sites):
    """The ``geometry=`` list for one system, or ``None`` for rxembed's default.

    Port of ``rx_v3_lib.geometry_choice``: every polyhedron of rxembed's
    register for the site count of its one metal centre; ``None`` when it is
    not determinable (no metal, several metals, no register entry).
    """
    if not sites:
        return None, "default:no_metal_read"
    if len(sites) > 1:
        return None, "default:multimetal(%d)" % len(sites)
    s = sites[0]
    if not s["geoms"]:
        return None, "default:no_register_for_%d_sites" % s["sites"]
    return list(s["geoms"]), "all_cn%d" % s["sites"]


def _rx_frames(res, d, tag, geom=None):
    """The frames of one ``rx.embed`` result (``EnsembleSet.dump``: one multi-frame xyz per species,
    named ``sp_<index>_<species name>``); *geom* is added to the label when several polyhedra were
    built."""
    paths = res.dump(os.path.join(d, "%s.xyz" % tag))
    frames = []
    for p in (paths if isinstance(paths, (list, tuple)) else [paths]):
        if not os.path.exists(p) or not os.path.getsize(p):
            continue
        label = os.path.basename(p)[:-4]
        label = label[len(tag) + 1:] if label.startswith(tag + "_") else label
        if geom is not None:
            label = "%s-%s" % (geom, label)
        for j, (_c, syms, xyz) in enumerate(st_read_xyz_frames(p)):
            frames.append({"label": "%s-conf%d" % (label, j), "symbols": syms, "coords": xyz,
                           "energy": None})
    return frames


def run_rxembed(smiles, work, options=None):
    """rxembed's build of *smiles*.

    ``geometries``: ``'default'`` (the default here, and the cluster batch's mode) is
    ``rx.embed(rx.isomers(smiles))`` exactly as before, rxembed's own polyhedron; ``'all'`` is every
    polyhedron of rxembed's register for the site count it reads (rx_sites / geometry_choice), each
    one its own ``rx.embed(rx.isomers(smiles, geometry=code))`` so that a polyhedron rxembed refuses
    does not take the others with it (the paper benchmark's v3 runner); a list names the codes.
    Where the polyhedra are not determinable (no metal, several metals) ``'all'`` is the default.
    ``as_drawn``: the SMILES as the user wrote it, built instead when rxembed cannot read
    *smiles* (the dative form DELFIN wrote for it) -- the benchmark's input rule.
    """
    import rxembed as rx

    opts = dict(RXEMBED_DEFAULTS, **(options or {}))
    kw = {k: opts[k] for k in ("n", "seed") if opts.get(k) is not None}
    used = "given"
    try:
        rx.isomers(smiles)
    except (ValueError, RuntimeError) as exc:
        if not opts.get("as_drawn") or opts["as_drawn"] == smiles:
            raise NotExpressible("rxembed cannot read the SMILES: %s" % str(exc)[:300])
        smiles, used = opts["as_drawn"], "as_drawn (rxembed cannot read the dative form: %s)" % str(exc)[:160]
    wanted = opts.get("geometries") or "default"
    geoms, note = None, "default"
    if wanted != "default":
        if isinstance(wanted, str):
            geoms, note = geometry_choice(rx_sites(smiles))
        else:
            geoms, note = [str(g) for g in wanted], "given"
    d = tempfile.mkdtemp(prefix="rxembed_", dir=work)
    if not geoms:
        try:
            species = rx.isomers(smiles)
        except (ValueError, RuntimeError) as exc:
            raise NotExpressible("rxembed cannot read the SMILES: %s" % str(exc)[:300])
        res = rx.embed(species, **kw)
        errors = [str(e)[:200] for e in (getattr(res, "errors", ()) or ())]
        return _rx_frames(res, d, "sp"), {"n_species": len(species), "n_species_failed": len(errors),
                                          "species_errors": errors[:20], "input": used,
                                          "geometries": note}
    frames, per, errors, n_species = [], {}, [], 0
    for i, code in enumerate(geoms):
        try:
            species = rx.isomers(smiles, geometry=code)
            res = rx.embed(species, **kw)
        except Exception as exc:  # noqa: BLE001 - each refused polyhedron is a result, named
            per[code] = "%s: %s" % (type(exc).__name__, str(exc)[:160])
            continue
        got = _rx_frames(res, d, "g%d" % i, code)
        n_species += len(species)
        errors += [str(e)[:200] for e in (getattr(res, "errors", ()) or ())]
        per[code] = "%d frames" % len(got)
        frames.extend(got)
        if opts.get("partial_xyz") and got:
            _mg_append_partial(opts["partial_xyz"], got)
    return frames, {"n_species": n_species, "n_species_failed": len(errors),
                    "species_errors": errors[:20], "input": used, "geometries": note,
                    "per_geometry": per}


# ---------------------------------------------------------------------------
# Molassembler
# ---------------------------------------------------------------------------

def _masm_element(m, i):
    return str(m.graph.element_type(i)).split(".")[-1]


def _masm_unassigned(m):
    """Placements of the unassigned stereopermutators with more than one assignment, atoms
    first, in Molassembler's order."""
    out = [p.placement for p in m.stereopermutators.atom_stereopermutators()
           if p.assigned is None and p.num_assignments > 1]
    out += [p.placement for p in m.stereopermutators.bond_stereopermutators()
            if p.assigned is None and p.num_assignments > 1]
    return out


def _masm_num_assignments(m, placement):
    return m.stereopermutators.option(placement).num_assignments


def _masm_state_key(m):
    """``(canonical copy, signature)`` of an enumeration state.

    The signature is ``Molecule.hash()`` of the canonical copy plus the number of assignments of
    every unassigned stereopermutator, mapped through ``canonicalize()``'s index map: ``==``
    treats two states as equal when an unassigned stereopermutator differs only in its latent
    ranking (8 against 16 assignments at a chelating metal), and such states have different
    completions.
    """
    key = copy.copy(m)
    index = key.canonicalize()
    latent = []
    for u in _masm_unassigned(m):
        if isinstance(u, int):
            where = ("a", index[u])
        else:
            where = ("b",) + tuple(sorted((index[u.first], index[u.second])))
        latent.append((where, _masm_num_assignments(m, u)))
    return key, (key.hash(), frozenset(latent))


class _MasmSeen:
    """Distinct states: bucketed by signature, then ``==`` on the canonical copies."""

    def __init__(self):
        self.buckets = {}

    def add(self, key, sig):
        bucket = self.buckets.setdefault(sig, [])
        if any(key == s for s in bucket):
            return False
        bucket.append(key)
        return True


class _MasmNode:
    """A state on the current depth-first path (canonical copy, signature, parent)."""

    __slots__ = ("key", "sig", "parent")

    def __init__(self, key, sig, parent):
        self.key, self.sig, self.parent = key, sig, parent

    def on_path(self, key, sig):
        node = self
        while node is not None:
            if node.sig == sig and node.key == key:
                return True
            node = node.parent
        return False


def masm_enumerate(m, cap):
    """Every distinct stereoisomer of *m*, at most *cap*; ``(isomers, stats)``.

    The paper benchmark's v3 enumeration (``mas_one_v3.mas3_enumerate``), iterative, depth
    first: the first unassigned stereopermutator (atoms first) is branched on, every assignment
    a child, in order.  Molassembler's ranking can depend on a descriptor being set (a chelating
    metal whose ring branches rank through the metal itself), so an assignment can hand the
    molecule back with that stereopermutator unassigned again, or assigning one un-assigns
    another.  A recursive enumeration re-assigns them for ever (RecursionError, or the time
    limit).  Here a child equal to a state on its own path closes such a feedback loop and is
    dropped (its completions are that ancestor's); a state whose every assignment closes a loop
    is a feedback leaf, kept as it is (distance geometry assigns the rest at random per
    conformer).  A child equal to a state seen on another path is dropped (same completions),
    and every isomer is canonicalised so a meso form counts once.  ``stats['capped']`` is true
    when the cap cut the enumeration short; the isomers are the first *cap* in enumeration order.
    """
    seen, leaves = _MasmSeen(), _MasmSeen()
    k0, s0 = _masm_state_key(m)
    seen.add(k0, s0)
    stack, isomers = [(m, _MasmNode(k0, s0, None))], []
    stats = {"n_states": 1, "loop_children": 0, "feedback_leaves": 0, "capped": False}
    while stack:
        state, node = stack.pop()
        open_ = _masm_unassigned(state)
        branch = None
        for u in open_:
            kids, n_nonloop = [], 0
            for k in range(_masm_num_assignments(state, u)):
                child = copy.copy(state)
                child.assign_stereopermutator(u, k)
                kc, sc = _masm_state_key(child)
                if node.on_path(kc, sc):
                    stats["loop_children"] += 1
                    continue
                n_nonloop += 1
                if seen.add(kc, sc):
                    kids.append((child, _MasmNode(kc, sc, node)))
            if n_nonloop:
                branch = kids
                break
        if branch is None:  # fully assigned, or every assignment closes a feedback loop
            if not leaves.add(node.key, node.sig):
                continue
            if open_:
                stats["feedback_leaves"] += 1
            isomers.append(state)
            if len(isomers) >= cap:
                stats["capped"] = bool(stack)
                break
            continue
        stats["n_states"] += len(branch)
        stack.extend(reversed(branch))
    return isomers, stats


def _masm_embedding_order(isomers):
    """Isomers without an unassigned stereopermutator first (enumeration order), feedback leaves
    last: distance geometry can run without end on a feedback leaf."""
    return ([iso for iso in isomers if not _masm_unassigned(iso)]
            + [iso for iso in isomers if _masm_unassigned(iso)])


#: Atoms whose shape is varied with ``shapes='all'``: the transition metals, lanthanides and
#: actinides (the paper benchmark's v3 runner, mas_one_v3 CENTRE_METALS).
MOLASSEMBLER_CENTRE_METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Y", "Zr", "Nb", "Mo", "Tc", "Ru",
    "Rh", "Pd", "Ag", "Cd", "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Ce", "Pr",
    "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Ac", "Th", "Pa", "U",
    "Np", "Pu", "Am", "Rf", "Db", "Sg", "Bh", "Hs",
}


def masm_shape_combos(masm, m, mode):
    """``[(label, {atom: shape})]``: the shape settings one build runs through.

    Port of ``mas_one_v3.mas3_shape_combos``: for each metal centre Molassembler's own shapes of
    its site count (a haptic group is one site), the inferred one first, then the others in
    Molassembler's order; several centres: every combination, the inferred one first.  The
    setting names only the centres whose shape differs from the inferred one.  ``mode='default'``
    is the inferred shapes alone.
    """
    by_size = {}
    for s in masm.shapes.Shape.__members__.values():
        by_size.setdefault(masm.shapes.size(s), []).append(s)
    centres = []
    for i in range(m.graph.V):
        if _masm_element(m, i) not in MOLASSEMBLER_CENTRE_METALS:
            continue
        p = m.stereopermutators.option(i)
        if p is None:
            continue
        shapes = [p.shape] + [s for s in by_size.get(masm.shapes.size(p.shape), []) if s != p.shape]
        centres.append((i, shapes if mode == "all" else [p.shape]))
    if not centres:
        return [("none", {})]
    combos = []
    for pick in itertools.product(*[o for _a, o in centres]):
        label = "+".join(str(s).split(".")[-1] for s in pick).replace(" ", "_")
        combos.append((label, {a: s for (a, o), s in zip(centres, pick) if s != o[0]}))
    return combos


def _masm_embed_one(masm, iso, k, opts, label, cfg):
    """Frames of isomer number *k* (seed ``seed + k``) and its number of failed conformers."""
    els = [_masm_element(iso, a) for a in range(iso.graph.V)]
    frames, n_err = [], 0
    ens = masm.dg.generate_ensemble(iso, int(opts["num_confs"]), int(opts["seed"]) + k, cfg)
    for j, pos in enumerate(ens):
        if isinstance(pos, masm.dg.Error):
            n_err += 1
            continue
        frames.append({"label": "%siso%d-conf%d" % (label, k, j), "symbols": els,
                       "coords": [[x * BOHR_TO_ANGSTROM, y * BOHR_TO_ANGSTROM,
                                   z * BOHR_TO_ANGSTROM] for x, y, z in pos],
                       "energy": None})
    return frames, n_err


def _masm_one_shape(masm, mol, setting, prefix, iso0, opts, out_path):
    """In a forked child: one shape combination, enumerated and embedded; frame labels
    ``<prefix>iso<k>-conf<j>``.

    Written as it goes: ``out_path + '.jsonl'`` gets the enumeration's result as its first line,
    then one line per embedded isomer, each flushed; *out_path* (JSON) is written at the end,
    ``{"done": true}`` or ``{"error": ...}``.  A child KILLED by its time share (or one that
    died without writing *out_path*) keeps the isomers it had finished; a child that raised
    keeps nothing of its shape -- both as the paper benchmark's v3 runner does.
    """
    import json

    res = {"done": True}
    try:
        m = copy.copy(mol)
        for a, s in setting.items():
            m.set_shape_at_atom(a, s)
        isomers, stats = masm_enumerate(m, int(opts["max_isomers"]))
        cfg = masm.dg.Configuration()
        with open(out_path + ".jsonl", "w") as log:
            log.write(json.dumps(dict(stats, isomers=len(isomers))) + "\n")
            log.flush()
            for i, iso in enumerate(_masm_embedding_order(isomers)):
                frames, n_err = _masm_embed_one(masm, iso, iso0 + i, opts, prefix, cfg)
                log.write(json.dumps({"frames": frames, "n_dg_errors": n_err}) + "\n")
                log.flush()
    except Exception as exc:  # noqa: BLE001 - a failing shape is a result, never the others' end
        res = {"error": "%s: %s" % (type(exc).__name__, str(exc)[:200])}
    with open(out_path + ".part", "w") as fh:
        json.dump(res, fh)
    os.replace(out_path + ".part", out_path)


def _masm_shape_result(out_path):
    """``(result, error)`` of a shape child that finished, failed or was stopped.

    ``result``: ``frames``, ``n_isomers``, ``capped``, ``n_dg_errors``, ``embedded`` (isomers
    with their frames) and ``complete``; the complete lines of the progress file count, a line
    cut by the kill does not.  ``(None, error)`` when the child reported an error, and
    ``(None, '')`` when it was stopped before its enumeration ended.
    """
    import json

    try:
        with open(out_path) as fh:
            final = json.load(fh)
    except (OSError, ValueError):
        final = None
    if final and "error" in final:
        return None, final["error"]
    lines = []
    try:
        with open(out_path + ".jsonl") as fh:
            for line in fh:
                if not line.endswith("\n"):
                    break
                lines.append(json.loads(line))
    except (OSError, ValueError):
        pass
    if not lines:
        return None, ""
    head, done = lines[0], lines[1:]
    return {"frames": [f for d in done for f in d["frames"]], "n_isomers": head["isomers"],
            "capped": head["capped"], "n_dg_errors": sum(d["n_dg_errors"] for d in done),
            "embedded": len(done), "complete": bool(final)}, None


def _masm_all_shapes(masm, mol, combos, work, opts):
    """Every shape combination -- one with ``shapes='default'`` or a site count with one shape --
    each in a forked child with an equal share of the time left (``wall_s``; unused time carries
    over), as the benchmark's v3 runner does: Molassembler's distance geometry can run without end
    on some shapes (a feedback leaf), and one such shape must not cost the others their frames.  A
    shape killed at its share keeps the isomers it had finished.  Labels are
    ``<shape>-iso<k>-conf<j>`` with several combinations, ``iso<k>-conf<j>`` with one."""
    import signal
    import time

    wall = opts.get("wall_s")
    deadline = opts.get("deadline") or (time.time() + float(wall) if wall else None)
    frames, per, n_iso, n_err = [], {}, 0, 0
    # What the time shares cut: the isomers each stopped shape had enumerated
    # and embedded, and the stopped shapes that left no result at all.
    cut = {"shapes": 0, "enumerated": 0, "embedded": 0, "no_result": 0, "share": 0.0}
    for idx, (label, setting) in enumerate(combos):
        out_path = os.path.join(work, "masm_shape%d.json" % idx)
        share = (deadline - time.time()) / (len(combos) - idx) if deadline else None
        prefix = label + "-" if len(combos) > 1 else ""
        pid = os.fork()
        if pid == 0:
            try:
                _masm_one_shape(masm, mol, setting, prefix, n_iso, opts, out_path)
            finally:
                os._exit(0)
        t_end = time.time() + share if share is not None else None
        stopped = False
        while True:
            done, _status = os.waitpid(pid, os.WNOHANG)
            if done:
                break
            if t_end is not None and time.time() > t_end:
                os.kill(pid, signal.SIGKILL)
                os.waitpid(pid, 0)
                stopped = True
                break
            time.sleep(0.05)
        why = ("time share of %.0f s exceeded" % share if stopped
               else "the shape process ended without a result")
        res, error = _masm_shape_result(out_path)
        if res is None:
            per[label] = error or why
            if stopped and not error:
                cut["shapes"] += 1
                cut["no_result"] += 1
                cut["share"] = max(cut["share"], share)
            continue
        frames.extend(res["frames"])
        n_iso += res["n_isomers"]
        n_err += res["n_dg_errors"]
        per[label] = "%d isomers%s, %d frames" % (res["n_isomers"], " (capped)" if res["capped"] else "",
                                                 len(res["frames"]))
        if not res["complete"]:
            per[label] += "; %s (embedded %d of %d isomers)" % (why, res["embedded"], res["n_isomers"])
            if stopped:
                cut["shapes"] += 1
                cut["enumerated"] += res["n_isomers"]
                cut["embedded"] += res["embedded"]
                cut["share"] = max(cut["share"], share)
        if opts.get("partial_xyz") and res["frames"]:
            _mg_append_partial(opts["partial_xyz"], res["frames"])
    extra = {"n_isomers": n_iso, "n_dg_errors": n_err, "per_geometry": per,
             "shapes": [label for label, _s in combos]}
    if cut["shapes"]:
        # Only a cut run carries this key: a run every shape finished writes
        # exactly what it wrote before.
        extra["deadline_cut"] = {
            "unit": "isomers",
            "cut_by": "time share of the build deadline (shape stopped)",
            # The limit that stopped a shape: its share, not the whole deadline.
            "share_deadline_s": round(cut["share"], 1),
            "shape_combinations_cut": cut["shapes"],
            "shape_combinations_total": len(combos),
            "shape_combinations_without_result": cut["no_result"],
            "isomers_embedded_in_cut_shapes": cut["embedded"],
            "isomers_enumerated_in_cut_shapes": cut["enumerated"],
            "frames_returned": len(frames),
        }
    return frames, extra


def run_molassembler(smiles, work, options=None):
    """Molassembler's build of *smiles*.

    ``shapes``: ``'default'`` (the default here, and the cluster batch's mode) is the shape
    Molassembler infers per centre; ``'all'`` is every shape combination per metal centre
    (:func:`masm_shape_combos`).  Either way each combination is enumerated and embedded on its
    own (:func:`_masm_all_shapes`), at most ``max_isomers`` isomers per shape: the first ones in
    enumeration order, the shape marked capped, as the paper benchmark's v3 runner keeps them.
    """
    if "->" in smiles or "<-" in smiles:
        raise NotExpressible("Molassembler's SMILES reader does not parse dative bonds (->); "
                             "write the complex charge-separated, e.g. [NH3+][Pt-2]([NH3+])(Cl)Cl")
    import scine_molassembler as masm

    opts = dict(MOLASSEMBLER_DEFAULTS, **(options or {}))
    try:
        mols = masm.io.experimental.from_smiles_multiple(smiles)
    except RuntimeError as exc:
        raise NotExpressible("Molassembler cannot read the SMILES: %s"
                             % (str(exc).strip()[:200] or "parsing failure"))
    with_metal = [m for m in mols
                  if any(_masm_element(m, i) in _ST_METALS for i in range(m.graph.V))]
    mol = max(with_metal or mols, key=lambda x: x.graph.V)
    mode = "all" if opts.get("shapes", "default") == "all" else "default"
    frames, extra = _masm_all_shapes(masm, mol, masm_shape_combos(masm, mol, mode), work, opts)
    extra["n_components"] = len(mols)
    return frames, extra


# ---------------------------------------------------------------------------
# MetalloGen: DELFIN's split -> m-SMILES, one per arrangement
# ---------------------------------------------------------------------------

def _st_unit(v):
    n = math.sqrt(sum(c * c for c in v))
    return [c / n for c in v]


def _st_dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _st_orthonormal(a, b):
    """Orthonormal frame (rows) from two non-collinear unit vectors."""
    e1 = _st_unit(a)
    e2 = _st_unit([b[i] - _st_dot(b, e1) * e1[i] for i in range(3)])
    e3 = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
          e1[0] * e2[1] - e1[1] * e2[0]]
    return [e1, e2, e3]


def site_rotations(vectors, tol=1e-3):
    """Every permutation of the sites a proper rotation of the polyhedron makes.

    ``P[i] = j``: the rotation takes site i onto site j.  Mirror images are not identified.
    """
    v = [_st_unit(x) for x in vectors]
    n = len(v)
    if n == 1:
        return [(0,)]
    j0 = next((j for j in range(1, n) if abs(abs(_st_dot(v[0], v[j])) - 1.0) > 1e-6), None)
    if j0 is None:                     # every site on one line (linear): identity and the flip
        return sorted({tuple(range(n)), tuple(reversed(range(n)))})
    cos0 = _st_dot(v[0], v[j0])
    f1 = _st_orthonormal(v[0], v[j0])
    perms = set()
    for a in range(n):
        for b in range(n):
            if a == b or abs(_st_dot(v[a], v[b]) - cos0) > tol:
                continue
            f2 = _st_orthonormal(v[a], v[b])
            # R = F2^T F1 takes the frame of (v0, vj0) onto that of (va, vb).
            R = [[sum(f2[k][r] * f1[k][c] for k in range(3)) for c in range(3)] for r in range(3)]
            perm = []
            for i in range(n):
                w = [sum(R[r][c] * v[i][c] for c in range(3)) for r in range(3)]
                hit = [j for j in range(n) if sum((w[k] - v[j][k]) ** 2 for k in range(3)) < 1e-4]
                if len(hit) != 1:
                    break
                perm.append(hit[0])
            if len(perm) == n and len(set(perm)) == n:
                perms.add(tuple(perm))
    return sorted(perms)


def _mg_group_perms(m, groups):
    """The permutations of a ligand's donor sites that an automorphism of the ligand makes.

    From ``GetSubstructMatches(mol, mol, uniquify=False, useChirality=False)``: each match maps
    atom i onto match[i]; it is a symmetry of the bound ligand only when it maps every donor site
    onto a donor site.  ``p[g]`` = the site group g goes to.  The identity is always among them.
    """
    index = {tuple(g): k for k, g in enumerate(groups)}
    perms = {tuple(range(len(groups)))}
    for match in m.GetSubstructMatches(m, uniquify=False, useChirality=False, maxMatches=100000):
        p = []
        for g in groups:
            k = index.get(tuple(sorted(match[a] for a in g)))
            if k is None:
                break
            p.append(k)
        if len(p) == len(groups):
            perms.add(tuple(p))
    return sorted(perms)


def metallogen_ligands(spec):
    """The donor sites of the split: ``[(ligand index, [donor atoms], group index), ...]`` -- a
    hapto group (donors of one ligand bonded to each other) is one site -- and per-ligand RDKit
    data, with the donor-site permutations its automorphisms make (``gperms``)."""
    from rdkit import Chem

    sites, ligs = [], []
    for li, lig in enumerate(spec["ligands"]):
        m = Chem.MolFromSmiles(lig["smiles"])
        if m is None:
            raise NotExpressible("ligand %s cannot be read by the RDKit of MetalloGen" % lig["smiles"])
        cs = set(lig["coordList"])
        seen, groups = set(), []
        for d in sorted(cs):
            if d in seen:
                continue
            comp, stack = [], [d]
            seen.add(d)
            while stack:
                a = stack.pop()
                comp.append(a)
                for nb in m.GetAtomWithIdx(a).GetNeighbors():
                    if nb.GetIdx() in cs and nb.GetIdx() not in seen:
                        seen.add(nb.GetIdx())
                        stack.append(nb.GetIdx())
            groups.append(sorted(comp))
        ligs.append({"mol": m, "smiles": Chem.MolToSmiles(m), "groups": groups,
                     "gperms": _mg_group_perms(m, groups), "dist": Chem.GetDistanceMatrix(m)})
        for gi, g in enumerate(groups):
            sites.append((li, g, gi))
    return sites, ligs


def _mg_canonical_key(assign, sites, ligs, perm, gchoice):
    """One donor-site -> polyhedron-site assignment, as seen after one rotation and one
    automorphism per ligand.

    ``assign[k]`` = polyhedron site of donor site k; ``gchoice[li]`` = the donor-site permutation
    of ligand li applied.  A polyhedron site is named by its ligand, the (permuted) donor site of
    that ligand and the ligand instance; identical instances are interchangeable, so an instance
    is numbered by where its first donor appears.
    """
    n = len(assign)
    at_site = [None] * n
    for k, s in enumerate(assign):
        at_site[perm[s]] = k
    inst, key = {}, []
    for s in range(n):
        li, _g, gi = sites[at_site[s]]
        name = ligs[li]["smiles"]
        if li not in inst:
            inst[li] = sum(1 for x in inst if ligs[x]["smiles"] == name)
        key.append((name, gchoice[li][gi], inst[li]))
    return tuple(key)


def metallogen_arrangements(spec, vectors, cap=None):
    """Distinct assignments of the donor sites to the sites of one polyhedron.

    ``([assign, ...], sites, ligs, truncated)`` with ``assign[k]`` = 0-based polyhedron site of
    donor site k (order of :func:`metallogen_ligands`).  Two assignments are one arrangement when
    a proper rotation of the polyhedron, an automorphism of each ligand and a swap of identical
    ligands turn one into the other (mirror images stay apart).  Donors of one ligand at most
    ``CHELATE_TRANS_MAX_BONDS`` bonds apart never sit more than 135 degrees apart.
    ``truncated`` is True when *cap* stopped the enumeration before a further distinct one.
    """
    sites, ligs = metallogen_ligands(spec)
    n = len(sites)
    if n != len(vectors):
        raise ValueError("%d donor sites for a %d-site polyhedron" % (n, len(vectors)))
    v = [_st_unit(x) for x in vectors]
    close = []
    for a in range(n):
        for b in range(a + 1, n):
            if sites[a][0] != sites[b][0]:
                continue
            d = ligs[sites[a][0]]["dist"]
            if min(d[i][j] for i in sites[a][1] for j in sites[b][1]) <= CHELATE_TRANS_MAX_BONDS:
                close.append((a, b))
    rots = site_rotations(v)
    choices = list(itertools.product(*[lig["gperms"] for lig in ligs]))
    limit = math.cos(math.radians(135.0))
    seen, out, truncated = set(), [], False
    for assign in itertools.permutations(range(n)):
        if any(_st_dot(v[assign[a]], v[assign[b]]) < limit for a, b in close):
            continue
        key = min(_mg_canonical_key(assign, sites, ligs, p, c) for p in rots for c in choices)
        if key in seen:
            continue
        if cap and len(out) >= cap:
            truncated = True
            break
        seen.add(key)
        out.append(list(assign))
    return out, sites, ligs, truncated


def metallogen_msmiles(spec, geometry, assign, sites, ligs):
    """The m-SMILES of one arrangement: ``[M+ox]|ligand|...|geometry``; sites are 1-based."""
    from rdkit import Chem

    per_lig = {}
    for k, (li, g, _gi) in enumerate(sites):
        for a in g:
            per_lig.setdefault(li, {})[a] = assign[k] + 1
    ox = int(spec.get("metal_ox") or 0)
    parts = ["[%s+%d]" % (spec["metal"], ox) if ox > 0 else "[%s]" % spec["metal"]]
    for li, lig in enumerate(ligs):
        m = Chem.Mol(lig["mol"])
        for a, site in per_lig.get(li, {}).items():
            m.GetAtomWithIdx(a).SetAtomMapNum(site)
        parts.append(Chem.MolToSmiles(m, canonical=False))
    parts.append(geometry)
    return "|".join(parts)


def metallogen_jobs(spec, options=None, known=None, vectors=None, report=None):
    """``[(geometry, arrangement index, m-SMILES), ...]`` for every geometry that fits.

    *known* / *vectors*: MetalloGen's ``CN_known_geometries_dict`` and
    ``known_geometries_vector_dict`` (read from it in its environment).  *report*, a dict, gets
    ``truncated`` (whether ``max_arrangements`` cut any geometry short) and
    ``truncated_geometries``.
    """
    opts = dict(METALLOGEN_DEFAULTS, **(options or {}))
    if opts["geometries"] not in METALLOGEN_GEOMS:
        raise ValueError("unknown MetalloGen geometry set %r (known: %s)"
                         % (opts["geometries"], ", ".join(sorted(METALLOGEN_GEOMS))))
    sites, _ligs = metallogen_ligands(spec)
    n = len(sites)
    table = METALLOGEN_GEOMS[opts["geometries"]]
    geoms = list((known or {}).get(n, [])) if table is None else list(table.get(n, []))
    geoms = [g for g in geoms if g in (vectors or {}) and len(vectors[g]) == n]
    if not geoms:
        raise NotExpressible("MetalloGen has no geometry for %d donor sites (a hapto ligand is "
                             "one site)" % n)
    jobs, cut = [], []
    for geom in geoms:
        arrs, sites, ligs, truncated = metallogen_arrangements(
            spec, vectors[geom], cap=int(opts["max_arrangements"]))
        if truncated:
            cut.append(geom)
        for k, assign in enumerate(arrs):
            jobs.append((geom, k, metallogen_msmiles(spec, geom, assign, sites, ligs)))
    if report is not None:
        report["truncated"] = bool(cut)
        report["truncated_geometries"] = cut
    if not jobs:
        raise NotExpressible("no arrangement of the donors fits %s (a chelate cannot span "
                             "trans positions)" % ", ".join(geoms))
    return jobs


def _metallogen_one(msmiles, work, opts, orca):
    """One m-SMILES through MetalloGen as its command line builds it (run.main)."""
    import numpy as np
    from MetalloGen import om
    from MetalloGen.Calculator import orca as mg_orca
    from MetalloGen.run import TMCGenerator, clean_working_directory
    from MetalloGen.utils import clustering

    os.makedirs(work, exist_ok=True)
    complex_ = om.get_om_from_modified_smiles(msmiles)
    calc = mg_orca.Orca(command=orca)
    calc.change_working_directory(work)
    nc = int(opts["num_conformer"])
    if nc < 10:
        scales = [0.70, 0.80, 0.90, 1.00, 1.10]
    else:
        scales = [0.7 + ((0.8 + 0.1 * (nc - 10)) / (nc - 2)) * k for k in range(int(nc / 2))]
    mols = []
    for scale in scales:
        mols.extend(TMCGenerator(calc, scale, True).sample_conformer(complex_))
    if not mols:
        return []
    symbols = [a.get_element() for a in complex_.get_atom_list()]
    clusters, _D = clustering.cluster_conformers_butina(
        [m.get_coordinate_list() for m in mols], symbols, cutoff=0.5, exclude_H=True)
    out = []
    for i, mol in enumerate(mols[c[0]] for c in clusters):
        if mol.energy == 1e6:
            continue
        if int(opts["final_relax"]):
            calc.optimize_geometry(mol, file_name="final_relax_%d" % i, initial_hessian=None,
                                   save_directory=None)
            clean_working_directory(work)
        syms, xyz = [], []
        for atom in mol.atom_list:
            p = atom.get_content().split()
            syms.append(p[0])
            xyz.append([float(p[1]), float(p[2]), float(p[3])])
        e = mol.energy
        out.append((syms, xyz, None if e is None or not np.isfinite(e) else float(e)))
        if len(out) >= nc:
            break
    return out


#: Characters MetalloGen's os.system() calls (``mkdir``, ``mv``, ``orca x.com > x.log``) would
#: read as shell syntax; a path with one of them is refused instead of run.
_SHELL_UNSAFE = set(" \t\n\r;&|$`'\"<>()*?![]{}#~\\")


def _mg_check_path(what, path):
    bad = sorted(set(str(path)) & _SHELL_UNSAFE)
    if bad:
        raise NotExpressible("MetalloGen passes the %s to the shell unquoted, and %r contains %s; "
                             "use a path without blanks or shell characters"
                             % (what, str(path), " ".join(repr(c) for c in bad)))


def _mg_append_partial(path, frames):
    """Append frames to a multi-frame xyz as soon as an arrangement is done (kept on a time-out)."""
    with open(path, "a") as fh:
        for f in frames:
            fh.write("%d\n%s E=%s\n" % (len(f["symbols"]), f["label"],
                                        "na" if f["energy"] is None else "%.6f" % f["energy"]))
            for s, (x, y, z) in zip(f["symbols"], f["coords"]):
                fh.write("%-2s %14.6f %14.6f %14.6f\n" % (s, x, y, z))


def run_metallogen(spec, work, options=None):
    opts = dict(METALLOGEN_DEFAULTS, **(options or {}))
    if opts.get("calculator", "orca") != "orca":
        raise NotExpressible("DELFIN runs MetalloGen only with its ORCA calculator (GFN2-xTB "
                             "through ORCA); its default xtb_gaussian route needs Gaussian")
    orca = opts.get("orca") or shutil.which("orca")
    if not orca or not os.access(orca, os.X_OK):
        raise NotExpressible("MetalloGen's Gaussian-free route needs ORCA (orca and its "
                             "otool_xtb); no ORCA executable was found")
    orca = os.path.abspath(orca)
    _mg_check_path("ORCA path", orca)
    _mg_check_path("working directory", os.path.abspath(work))
    from delfin.common.paths import search_path

    os.environ["PATH"] = search_path(os.path.dirname(orca), inherited=os.environ.get("PATH"))
    import random

    import numpy as np
    from MetalloGen import globalvars as gv

    report = {}
    jobs = metallogen_jobs(spec, opts, gv.CN_known_geometries_dict,
                           gv.known_geometries_vector_dict, report)
    frames, per = [], {}
    for idx, (geom, k, msmiles) in enumerate(jobs):
        tag = "%s-arr%d" % (geom, k)
        # MetalloGen draws its embeddings from random and numpy.random; one seed per m-SMILES
        # makes the embeddings repeat (the xTB/ORCA relaxations can still differ in the last
        # digits, so a frame count can change when a near-duplicate falls either side of the
        # 0.5 A clustering cut-off).
        random.seed(int(opts["seed"]) + idx)
        np.random.seed(int(opts["seed"]) + idx)
        try:
            got = _metallogen_one(msmiles, os.path.join(work, tag), opts, orca)
        except (Exception, SystemExit) as exc:   # MetalloGen also exit()s
            per[tag] = "%s: %s" % (type(exc).__name__, str(exc)[:160])
            continue
        per[tag] = "%d conformers (%s)" % (len(got), msmiles)
        done = [{"label": "%s-conf%d" % (tag, j), "symbols": syms, "coords": xyz, "energy": e}
                for j, (syms, xyz, e) in enumerate(got)]
        frames.extend(done)
        if opts.get("partial_xyz") and done:
            _mg_append_partial(opts["partial_xyz"], done)
    return frames, {"per_geometry": per, "m_smiles": [j[2] for j in jobs],
                    "truncated": report.get("truncated", False),
                    "truncated_geometries": report.get("truncated_geometries", [])}


# ---------------------------------------------------------------------------
# MeCoBi
# ---------------------------------------------------------------------------

#: ``relax=True`` is MeCoBi as shipped (its own GFN2-xTB relaxation); ``relax=False`` is the construction-only comparison.
#: Every other build_complex argument stays at MeCoBi's shipped default (600 s xtb per structure,
#: its isomer cap), as its CLI calls it.
MECOBI_DEFAULTS = {"relax": True}


def mecobi_notation(spec):
    """DELFIN's split -> MeCoBi's donor notation ``ligIdx(donorAtoms);...``.

    ``ligIdx`` is the ligand's index in ``spec['ligands']`` (0-based, the order
    MeCoBi reads); ``donorAtoms`` is that ligand's ``coordList``, joined with
    commas.  The ``[geometry|]`` prefix is left off: it is ``build_complex``'s
    argument, written per geometry by :func:`run_mecobi`, never part of the
    notation itself.
    """
    parts = []
    for i, lig in enumerate(spec["ligands"]):
        donors = ",".join(str(c) for c in lig["coordList"])
        parts.append("%d(%s)" % (i, donors))
    return ";".join(parts)


def mecobi_complex(spec):
    """A ``mecobi.model.Complex`` from DELFIN's split spec.

    The ligands are built exactly as ``inputs._make_ligand`` builds them, so a
    ligand that looks like a counter-ion stays (``parse_csv`` would drop it and
    shift the ``ligIdx`` of the notation).  Each built ligand is paired with its
    entry in ``spec['ligands']`` and its ``donor_override`` set to that entry's
    ``coordList``, so MeCoBi perceives the donors DELFIN's split found.
    """
    from mecobi import inputs
    from mecobi.model import Complex, Metal
    ligs = [inputs._make_ligand(l["smiles"]) for l in spec["ligands"]]
    for lig, entry in zip(ligs, spec["ligands"]):
        lig.donor_override = list(entry["coordList"])
    metal = Metal(spec["metal"], int(spec["metal_ox"]))
    return Complex(metal=metal, ligands=ligs, name=spec.get("name") or "delfin")


def run_mecobi(spec, work, options=None):
    """MeCoBi builds, exactly as its CLI ``mecobi build --all-isomers`` builds.

    ``build_complex`` runs once per geometry (``relax`` from
    ``MECOBI_DEFAULTS``, ``xtb_bin`` beside MeCoBi's interpreter, every other
    argument at its shipped default); a geometry that returns no structure is
    retried with ``all_isomers=False``, MeCoBi's default-isomer call (the CLI
    without ``--all-isomers``).  Returns ``(frames, extra)`` like
    :func:`run_metallogen`; ``extra`` carries the notation, the CN, ``relax``
    and one ``per_geometry`` status per geometry.
    """
    opts = dict(MECOBI_DEFAULTS, **(options or {}))
    from mecobi import geometry, inputs, pipeline, spin

    relax = bool(opts.get("relax", True))
    xtb_bin = os.path.join(os.path.dirname(sys.executable), "xtb")
    if relax and not os.path.isfile(xtb_bin):
        raise NotExpressible("MeCoBi's GFN2 relaxation needs xtb beside its interpreter (%s is "
                              "missing); install its environment or set DELFIN_MECOBI_PYTHON" % xtb_bin)
    spec = dict(spec, metal=inputs._resolve_symbol(spec["metal"]))
    probe = mecobi_complex(spec)
    notation = mecobi_notation(spec)
    # MeCoBi's own coordination number: sites after its hapto collapse, perceived with the
    # donors pinned to DELFIN's split (a Cp face is one site, as in the benchmark runner).
    pipeline.resolve_perception(probe)
    cn = probe.coordination_number
    caps = sum(1 for l in probe.ligands for s in (l.pi_sites or []) if len(s) >= 3)
    if caps == 2:
        # Two eta caps: build_complex itself chooses the linear or bent metallocene, so
        # this is one build without a geometry (mc_one_v3b).
        geoms = [None]
    else:
        if not 2 <= cn <= 9:
            raise NotExpressible("MeCoBi builds coordination numbers 2..9; it reads CN %d (%s)"
                                 % (cn, notation))
        try:
            geoms = [g.value for g in geometry.geometries_for_cn(cn)]
        except geometry.DenticityMismatchError as exc:
            raise NotExpressible("MeCoBi has no geometry for CN %d: %s" % (cn, str(exc)[:160]))
        # MeCoBi's own default geometry first, then its register in register order.
        try:
            d = geometry.propose_geometry(
                cn, spin.d_count_or_none(probe.metal.symbol, probe.metal.oxidation_state),
                denticities=[l.denticity for l in probe.ligands],
                lone_pair=spin.has_stereo_active_lone_pair(
                    probe.metal.symbol, probe.metal.oxidation_state)).value
        except Exception:  # noqa: BLE001  (no default for this CN: keep the register)
            d = None
        if d and d in geoms:
            geoms = [d] + [g for g in geoms if g != d]

    frames, per = [], {}
    for i, g in enumerate(geoms):
        gname = str(g) if g is not None else "auto_metallocene"
        tag = "%s-geom%d" % (gname, i)
        complex_g = mecobi_complex(spec)
        complex_g.isomer_spec = "%s|%s" % (g, notation) if g is not None else notation
        try:
            results = pipeline.build_complex(
                complex_g, os.path.join(work, tag), all_isomers=True, relax=relax,
                xtb_bin=xtb_bin, formats=("xyz",))
            fallback = ""
            if not results:
                # MeCoBi's default-isomer call for this geometry (the CLI
                # without --all-isomers): v0.1.1 returns no structure for some
                # geometries; the fallback builds their default isomer.
                complex_g = mecobi_complex(spec)
                complex_g.isomer_spec = "%s|%s" % (g, notation) if g is not None else notation
                results = pipeline.build_complex(
                    complex_g, os.path.join(work, tag + "-default"), all_isomers=False,
                    relax=relax, xtb_bin=xtb_bin, formats=("xyz",))
                fallback = " fallback=default_isomer"
            done = []
            for r in results:
                if not r.xyz_path or not os.path.isfile(r.xyz_path):
                    continue
                lines = open(r.xyz_path).read().splitlines()
                n = int(lines[0])
                symbols, coords = [], []
                for row in lines[2:2 + n]:
                    p = row.split()
                    symbols.append(p[0])
                    coords.append([float(p[1]), float(p[2]), float(p[3])])
                label = (r.isomer_label or "default").replace(" ", "_")
                done.append({"label": "%s-%s%s" % (tag, label, fallback.replace(" ", "-")),
                             "symbols": symbols, "coords": coords, "energy": r.total_energy})
            per[tag] = "%d frames%s" % (len(done), fallback)
        except Exception as exc:  # noqa: BLE001  (each failed geometry is a result)
            per[tag] = "%s: %s" % (type(exc).__name__, str(exc)[:160])
            continue
        frames.extend(done)
        if opts.get("partial_xyz") and done:
            # Each finished geometry is kept at once; a build stopped at its time limit keeps it.
            _mg_append_partial(opts["partial_xyz"], done)

    return frames, {"notation": notation, "cn": cn, "caps": caps, "relax": relax,
                    "geometries": [g or "auto_metallocene" for g in geoms], "per_geometry": per}


#: Which runner takes the SMILES as written and which takes DELFIN's split (a spec).
RUNNERS = {"rxembed": run_rxembed, "molassembler": run_molassembler,
           "metallogen": run_metallogen, "mecobi": run_mecobi}
TAKES_SPEC = {"metallogen", "mecobi"}
