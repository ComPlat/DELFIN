#!/usr/bin/env python3
"""per_molecule.py -- one input molecule, one vote.

The pool (and the full input set) contains repeat entries: different CSD entries of the SAME
molecule (polymorphs, redeterminations, solvates) carry the same SMILES.  The build of identical
inputs is identical (the loop even serves the repeats from its build cache), so a per-entry
number counts the same built manifold several times.  The paper therefore reports every headline
number per distinct molecule, with the per-entry number as a secondary figure.

Molecule identity = RDKit canonical SMILES of the input (sanitised where RDKit can, otherwise the
canonical form of the unsanitised graph, otherwise the stripped input string).

Weighting.  Every molecule has weight 1, split evenly over its entries present in the table
(w = 1/|group|).  Build-side quantities are identical inside a group (checked below), so the
weighted sums are exact integers.  Crystal-anchored quantities (was the crystal's own isomer
built? how far is an M-L distance from the crystal?) may legitimately differ between the
crystals of one molecule; for them the molecule contributes the mean over its entries.

Licence: the molecule -> refcode map is CCDC-derived and is written ONLY to the private
directory (never into this repository).

Standalone check (reports duplicate groups and whether their per-entry results agree):

    python data/per_molecule.py --rows .../rows_RV12_pcmbid6k_off.json --pool .../pool_6000.txt
"""
from __future__ import annotations

import argparse
import csv
import json
import os
from collections import Counter, defaultdict

# Fields that depend only on the build (identical inputs -> identical values expected), fields of
# the eye's frame reading, and fields read against the entry's own crystal (may differ in a group).
BUILD_FIELDS = ("status", "n_frames", "frame_keys_digest", "n_isomers_theory", "n_isomers_realized_distinct")
EYE_FIELDS = ("n_hard_frames", "fv_types", "topo_correct_frame", "n_isomers_built", "isomer_coverage_pct")
CRYSTAL_FIELDS = ("ccdc_isomer_realized", "ccdc_isomer_in_expected", "ml_len_realized")


def canonical_smiles(smi):
    """(canonical SMILES, method) with method in sanitised | unsanitised | raw."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    s = (smi or "").strip()
    try:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            return Chem.MolToSmiles(m, canonical=True), "sanitised"
    except Exception:
        pass
    try:
        m = Chem.MolFromSmiles(s, sanitize=False)
        if m is not None:
            return Chem.MolToSmiles(m, canonical=True), "unsanitised"
    except Exception:
        pass
    return s, "raw"


def molecule_map(pool):
    """pool {refcode: SMILES} -> (mol_of {refcode: molecule id}, groups {id: [refcodes]}, methods,
    canon {refcode: canonical SMILES}).  Ids M00001... follow the sorted canonical SMILES."""
    canon, methods = {}, Counter()
    for rc, smi in pool.items():
        c, how = canonical_smiles(smi)
        canon[rc] = c
        methods[how] += 1
    ids = {c: f"M{i + 1:05d}" for i, c in enumerate(sorted(set(canon.values())))}
    mol_of = {rc: ids[c] for rc, c in canon.items()}
    groups = defaultdict(list)
    for rc in sorted(mol_of):
        groups[mol_of[rc]].append(rc)
    return mol_of, dict(groups), methods, canon


def molecule_weights(refcodes, mol_of):
    """w[rc] = 1 / (entries of the same molecule among `refcodes`); unknown refcodes weigh 1."""
    n = Counter(mol_of.get(rc, rc) for rc in refcodes)
    return {rc: 1.0 / n[mol_of.get(rc, rc)] for rc in refcodes}


def _as_comparable(v):
    return json.dumps(v, sort_keys=True) if isinstance(v, (dict, list)) else v


def frame_body(path):
    """Atom lines of a multi-frame xyz (comment lines carry the entry name and are dropped)."""
    lines = open(path, errors="replace").read().splitlines()
    i, body = 0, []
    while i < len(lines):
        try:
            k = int(lines[i].strip())
        except ValueError:
            i += 1
            continue
        body.extend(lines[i + 2:i + 2 + k])
        i += 2 + k
    return "\n".join(body)


def group_consistency(rows_by_rc, groups, archive=None):
    """Per field: how many duplicate groups (>= 2 entries with a row) disagree.  With `archive`,
    also compares the emitted coordinates (comment lines excluded).  Returns (summary dict,
    private list of disagreeing groups with refcodes)."""
    dup = {g: [rc for rc in m if rc in rows_by_rc] for g, m in groups.items()}
    dup = {g: m for g, m in dup.items() if len(m) >= 2}
    summ = dict(n_groups=len(dup), n_entries=sum(len(m) for m in dup.values()),
                n_repeat_entries=sum(len(m) - 1 for m in dup.values()),
                largest_group=max((len(m) for m in dup.values()), default=0))
    fields = BUILD_FIELDS + EYE_FIELDS + CRYSTAL_FIELDS
    bad = Counter()
    detail = []
    n_arch_cmp = n_arch_diff = 0
    for g, m in sorted(dup.items()):
        diff = []
        for f in fields:
            vals = {_as_comparable(rows_by_rc[rc].get(f)) for rc in m}
            if len(vals) > 1:
                bad[f] += 1
                diff.append(f)
        if archive:
            blobs = []
            for rc in m:
                p = os.path.join(archive, rc + ".xyz")
                if os.path.exists(p):
                    blobs.append(frame_body(p))
            if len(blobs) >= 2:
                n_arch_cmp += 1
                if len(set(blobs)) > 1:
                    n_arch_diff += 1
                    diff.append("archive_bytes")
        if diff:
            detail.append(dict(molecule=g, n_entries=len(m), refcodes=m, fields=diff,
                               status=sorted({str(rows_by_rc[rc].get("status")) for rc in m}),
                               n_hard=[rows_by_rc[rc].get("n_hard_frames") for rc in m]))
    summ["fields_disagreeing_groups"] = {f: bad.get(f, 0) for f in fields}
    summ["n_groups_build_field_differs"] = sum(1 for d in detail if set(d["fields"]) & set(BUILD_FIELDS))
    summ["n_groups_eye_field_differs"] = sum(1 for d in detail if set(d["fields"]) & set(EYE_FIELDS))
    summ["n_groups_crystal_field_differs"] = sum(1 for d in detail if set(d["fields"]) & set(CRYSTAL_FIELDS))
    summ["status_combinations"] = dict(Counter("+".join(d["status"]) for d in detail
                                               if "status" in d["fields"]))
    # entries without an eye reading (e.g. formula_mismatch: the crystal's formula differs from the
    # input) make the eye fields differ although the build is the same; count groups that differ
    # among their READ entries only
    n_read_diff = 0
    for d in detail:
        rd = [rc for rc in d["refcodes"] if "n_frames" in rows_by_rc[rc]]
        if len(rd) >= 2 and len({_as_comparable(rows_by_rc[rc].get("n_hard_frames")) for rc in rd}
                                | set()) > 1:
            n_read_diff += 1
    summ["n_groups_hard_frames_differ_among_read_entries"] = n_read_diff
    if archive:
        summ.update(n_groups_archive_compared=n_arch_cmp, n_groups_archive_differs=n_arch_diff)
    return summ, detail


def write_private_map(path, groups, canon):
    """molecule id, canonical SMILES, n entries, all refcodes (PRIVATE: CCDC-derived)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["molecule", "canonical_smiles", "n_entries", "refcodes"])
        for g, m in sorted(groups.items()):
            w.writerow([g, canon[m[0]], len(m), " ".join(m)])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", required=True)
    ap.add_argument("--pool", required=True)
    ap.add_argument("--archive", default=None, help="archive dir of the same run (byte comparison of repeats)")
    ap.add_argument("--private-out", default=None, help="write the disagreeing groups (with refcodes) here")
    a = ap.parse_args()
    pool = {}
    for line in open(a.pool):
        if "|" in line:
            rc, smi = line.strip().split("|", 1)
            pool[rc.strip()] = smi.strip()
    rows = json.load(open(a.rows))
    rows = list(rows.values()) if isinstance(rows, dict) else rows
    by = {r.get("refcode"): r for r in rows}
    mol_of, groups, methods, canon = molecule_map(pool)
    summ, detail = group_consistency(by, groups, a.archive)
    print(f"pool entries {len(pool)}, distinct molecules {len(groups)}, canonicalisation {dict(methods)}")
    print(json.dumps(summ, indent=1))
    if a.private_out:
        json.dump(detail, open(a.private_out, "w"), indent=1)
        print(f"disagreeing groups -> {a.private_out} (private)")


if __name__ == "__main__":
    main()
