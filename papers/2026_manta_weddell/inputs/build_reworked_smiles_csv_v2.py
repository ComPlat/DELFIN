#!/usr/bin/env python3
"""v2 of build_reworked_smiles_csv.py: dative -> charge-separated single bonds,
without losing hydrogens on pi-bound (and other) carbon donors.

Why v2
------
v1 turns every dative bond D->A into a single bond with D+1 / A-1 and then lets
SanitizeMol recompute implicit hydrogens.  For N, O, P, S the +1 charge raises the
allowed valence by one and exactly absorbs the new bond, so the H count is kept.
For carbon it is the other way round: C+ is isoelectronic with B (valence 3), so a
bracket-free donor carbon loses hydrogens (arene/Cp/=CH- loses 1 H, =CH2 loses 2 H).
In the CSD fixing SMILES the metal is dative-bound to every pi-bound carbon, so 94 %
of all hapto systems lost 1-16 H.  v1 also fell back silently to the raw CSD API
column whenever the fixing column failed (4 560 Batch rows); raw hapto SMILES carry
the same H deficit.

What v2 does
------------
1. transform_smiles_v2: convert every dative bond as v1 does, then compare the
   total H count of every atom before and after sanitisation.  Every dative bond
   whose donor changed its H count is kept dative (->) instead (its charge transfer
   is undone); repeat until stable.  If sanitisation fails, the dative bonds of the
   atoms RDKit reports as problematic are kept dative as well, and the conversion is
   retried.  Rows where no dative bond needs to stay are byte-identical with v1.
   (Freezing H counts with SetNumExplicitHs/NoImplicit was tried as the alternative:
   a pi-bound C+ would carry five bonds and fails sanitisation, so it is not usable.)
2. No silent fallback.  Every row gets an explicit source tag and every failure is
   written with its reason to a separate log.
3. Validation of every candidate against formula_heaviest_fragment (heavy atoms, H,
   and total charge).  Selection order per row ("matches" = heavy atoms + H):
     v1 (the old output) if it matches the CSD formula     -> "unchanged"
     v2(fixing SMILES) if it matches incl. charge          -> "v2_fixed"
     v2(raw CSD API SMILES) if it matches incl. charge     -> "v2_raw"
       (raw is tried only when the old row is H-poor or missing)
     v2(fixing), then v2(raw), if heavy atoms + H match    -> "v2_fixed" / "v2_raw"
     otherwise v1 is kept and the row is logged ("unchanged_unvalidated").
   This keeps the non-hapto rows where the fixing SMILES are over-protonated in
   their old (correct) form.
"""

from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import argparse
import csv
import re
import sys
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

_BAD = {"", "nan", "none", "api_smiles_missing", "smiles_csd_api", "smiles_csd_api_fixed"}
NONMETALS = set("H He B C N O F Ne Si P S Cl Ar Ge As Se Br Kr Sb Te I Xe At Rn".split())


# --------------------------------------------------------------------------- v1
def transform_smiles_v1(smiles):
    """Unchanged v1 transformation (reference; reproduces Batch.txt)."""
    if smiles is None:
        return None
    text = str(smiles).strip()
    if text.lower() in _BAD:
        return None
    mol = Chem.MolFromSmiles(text)
    if mol is None:
        return None
    rw = Chem.RWMol(mol)
    edges = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()
             if b.GetBondType() == Chem.BondType.DATIVE]
    for d, a in edges:
        rw.GetAtomWithIdx(d).SetFormalCharge(rw.GetAtomWithIdx(d).GetFormalCharge() + 1)
        rw.GetAtomWithIdx(a).SetFormalCharge(rw.GetAtomWithIdx(a).GetFormalCharge() - 1)
        bond = rw.GetBondBetweenAtoms(d, a)
        if bond is not None:
            bond.SetBondType(Chem.BondType.SINGLE)
            bond.SetIsAromatic(False)
    try:
        out = rw.GetMol()
        Chem.SanitizeMol(out)
        Chem.Kekulize(out, clearAromaticFlags=True)
        return Chem.MolToSmiles(out, kekuleSmiles=True)
    except Exception:
        return None


# --------------------------------------------------------------------------- v2
def _convert_datives(mol, edges, keep):
    """Convert all dative edges except those in `keep`; return the unsanitised mol."""
    rw = Chem.RWMol(mol)
    for d, a in edges:
        if (d, a) in keep:
            continue
        rw.GetAtomWithIdx(d).SetFormalCharge(rw.GetAtomWithIdx(d).GetFormalCharge() + 1)
        rw.GetAtomWithIdx(a).SetFormalCharge(rw.GetAtomWithIdx(a).GetFormalCharge() - 1)
        bond = rw.GetBondBetweenAtoms(d, a)
        if bond is not None:
            bond.SetBondType(Chem.BondType.SINGLE)
            bond.SetIsAromatic(False)
    return rw.GetMol()


def transform_smiles_v2(smiles):
    """Return (smiles_or_None, info).  info: reason, n_dative, kept (Counter of donor
    elements kept dative), kept_why (Counter)."""
    info = {"reason": "", "n_dative": 0, "kept": Counter(), "kept_why": Counter()}
    if smiles is None:
        info["reason"] = "empty"
        return None, info
    text = str(smiles).strip()
    if text.lower() in _BAD:
        info["reason"] = "empty_or_placeholder"
        return None, info
    mol = Chem.MolFromSmiles(text)
    if mol is None:
        info["reason"] = "input_unparsable"
        return None, info
    h_before = [a.GetTotalNumHs() for a in mol.GetAtoms()]
    edges = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()
             if b.GetBondType() == Chem.BondType.DATIVE]
    info["n_dative"] = len(edges)
    # pi-bound carbon donors (a C donor bonded to another C donor of the same
    # acceptor, i.e. an eta^n block) stay dative as a whole block, so the pi system
    # keeps its bond orders; H-free ring carbons (ipso C) are included.
    donors_of = {}
    for d, a in edges:
        donors_of.setdefault(a, set()).add(d)
    keep: set = set()
    for d, a in edges:
        if mol.GetAtomWithIdx(d).GetSymbol() != "C":
            continue
        if any(n.GetIdx() in donors_of[a] and n.GetSymbol() == "C"
               for n in mol.GetAtomWithIdx(d).GetNeighbors()):
            keep.add((d, a))
    info["kept_why"]["pi_block"] = len(keep)
    for _ in range(len(edges) + 2):
        out = _convert_datives(mol, edges, keep)
        try:
            Chem.SanitizeMol(out)
        except Exception as exc:  # valence / kekulisation problem
            last_err = str(exc).splitlines()[0][:160] if str(exc) else type(exc).__name__
            probs = Chem.DetectChemistryProblems(_convert_datives(mol, edges, keep))
            bad_atoms = set()
            for p in probs:
                if hasattr(p, "GetAtomIdx"):
                    bad_atoms.add(p.GetAtomIdx())
                elif hasattr(p, "GetAtomIndices"):
                    bad_atoms.update(p.GetAtomIndices())
            new = {e for e in edges if e not in keep and (e[0] in bad_atoms or e[1] in bad_atoms)}
            if not new:
                # kekulisation failures often list only the ring atoms next to an
                # aromatic donor (e.g. lowercase p/n in a heteroaromatic ring):
                # keep the aromatic donors bordering the failing atoms dative
                near = set(bad_atoms)
                for i in bad_atoms:
                    near.update(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors())
                new = {e for e in edges if e not in keep and e[0] in near
                       and mol.GetAtomWithIdx(e[0]).GetIsAromatic()}
            if not new:
                new = {e for e in edges if e not in keep
                       and mol.GetAtomWithIdx(e[0]).GetIsAromatic()}
            if not new:
                info["reason"] = "sanitize_failed: " + last_err
                return None, info
            info["kept_why"]["invalid_after_conversion"] += len(new)
            keep |= new
            continue
        changed = {i for i, a in enumerate(out.GetAtoms()) if a.GetTotalNumHs() != h_before[i]}
        new = {e for e in edges if e not in keep and e[0] in changed}
        if not new:
            if changed:
                info["reason"] = "h_changed_on_non_donor"
                return None, info
            try:
                Chem.Kekulize(out, clearAromaticFlags=True)
                res = Chem.MolToSmiles(out, kekuleSmiles=True)
            except Exception as exc:
                info["reason"] = "kekulize_failed: " + str(exc).splitlines()[0][:160]
                return None, info
            for d, _a in keep:
                info["kept"][mol.GetAtomWithIdx(d).GetSymbol()] += 1
            return res, info
        info["kept_why"]["donor_h_changed"] += len(new)
        keep |= new
    info["reason"] = "no_convergence"
    return None, info


# --------------------------------------------------------------------- checks
def csd_formula_elements(text):
    """'C9 H6 Cr1 O3 1+' -> ({'C':9,'H':6,...}, charge); (None, None) if empty."""
    if not text or not str(text).strip():
        return None, None
    elems, charge = {}, 0
    for tok in str(text).split():
        m = re.fullmatch(r"([A-Z][a-z]?)(\d+)", tok)
        if m:
            elems[m.group(1)] = elems.get(m.group(1), 0) + int(m.group(2))
            continue
        m = re.fullmatch(r"(\d*)([+-])", tok)
        if m:
            charge = int(m.group(1) or 1) * (1 if m.group(2) == "+" else -1)
    return elems, charge


def smiles_composition(smiles):
    """(elements incl. H, total charge, strict_parse_ok) or (None, None, False)."""
    if not smiles:
        return None, None, False
    m = Chem.MolFromSmiles(smiles)
    strict = m is not None
    if m is None:
        m = Chem.MolFromSmiles(smiles, sanitize=False)
        if m is None:
            return None, None, False
        try:
            m.UpdatePropertyCache(strict=False)
        except Exception:
            return None, None, False
    c = Counter()
    q = 0
    for a in m.GetAtoms():
        c[a.GetSymbol()] += 1
        c["H"] += a.GetTotalNumHs()
        q += a.GetFormalCharge()
    return {k: v for k, v in c.items() if v}, q, strict


def validate_against_formula(smiles, formula):
    """Return (status, dH).  status: ok / H_low / H_high / heavy_differs /
    charge_differs / unparsable / no_formula."""
    comp, q, _strict = smiles_composition(smiles)
    if comp is None:
        return "unparsable", ""
    felems, fq = formula
    if felems is None:
        return "no_formula", ""
    heavy = {k: v for k, v in comp.items() if k != "H"}
    fheavy = {k: v for k, v in felems.items() if k != "H"}
    if heavy != fheavy:
        return "heavy_differs", ""
    dh = comp.get("H", 0) - felems.get("H", 0)
    if dh < 0:
        return "H_low", str(dh)
    if dh > 0:
        return "H_high", str(dh)
    if q != fq:
        return "charge_differs", ""
    return "ok", "0"


def is_hapto_graph(smiles):
    """Metal bound to >= 2 mutually bonded carbons (same definition as the forensic)."""
    if not smiles or str(smiles).strip().lower() in _BAD:
        return None
    m = Chem.MolFromSmiles(smiles, sanitize=False)
    if m is None:
        return None
    for a in m.GetAtoms():
        if a.GetSymbol() in NONMETALS:
            continue
        cs = {n.GetIdx() for n in a.GetNeighbors() if n.GetSymbol() == "C"}
        for i in cs:
            for n in m.GetAtomWithIdx(i).GetNeighbors():
                if n.GetIdx() in cs:
                    return True
    return False


VALID = {"ok"}
HEAVY_H_OK = {"ok", "charge_differs"}


def rework_row(job):
    ref, raw, fixed, formula_text, v1_given = job
    formula = csd_formula_elements(formula_text)
    hap = is_hapto_graph(fixed)
    if hap is None:
        hap = is_hapto_graph(raw)
    # v1 = old output: taken from the reference Batch if given, else recomputed
    if v1_given is not None:
        v1, v1_src = v1_given, "batch"
    else:
        v1 = transform_smiles_v1(fixed)
        v1_src = "v1_fixed"
        if v1 is None:
            v1 = transform_smiles_v1(raw)
            v1_src = "v1_raw_fallback" if v1 is not None else "v1_failed"
    st_v1 = validate_against_formula(v1, formula) if v1 else ("missing", "")
    a, a_info = transform_smiles_v2(fixed)
    st_a = validate_against_formula(a, formula) if a else ("failed", "")
    log = []
    if a is None:
        log.append(("v2_fixed_failed", a_info["reason"]))
    # acceptance = heavy atoms and H agree with the CSD formula; an agreeing total
    # charge is preferred but not required (v1 rows with only a charge mismatch are
    # left untouched, so no row changes for a charge convention alone)
    if st_v1[0] in HEAVY_H_OK:
        choice, src = v1, "unchanged"
    elif st_a[0] in VALID:
        choice, src = a, "v2_fixed"
    else:
        # the raw CSD API column is only a repair candidate for an H deficit (the
        # bug this script fixes) or a missing old row; an old row with too many H
        # or wrong heavy atoms is a different problem and stays as it was (logged)
        if st_v1[0] in ("H_low", "missing"):
            r, r_info = transform_smiles_v2(raw)
            st_r = validate_against_formula(r, formula) if r else ("failed", "")
        else:
            r, r_info, st_r = None, {"reason": "not_tried (old row not H-poor)", "kept": Counter()}, ("not_tried", "")
        if r is None and st_r[0] != "not_tried":
            log.append(("v2_raw_failed", r_info["reason"]))
        if st_r[0] in VALID:
            choice, src = r, "v2_raw"
            a_info = r_info
        elif st_a[0] in HEAVY_H_OK:
            choice, src = a, "v2_fixed"
        elif st_r[0] in HEAVY_H_OK:
            choice, src = r, "v2_raw"
            a_info = r_info
        else:
            choice, src = v1, "unchanged_unvalidated"
            log.append(("no_valid_candidate",
                        f"v1={st_v1[0]}{st_v1[1]} v2_fixed={st_a[0]}{st_a[1]} v2_raw={st_r[0]}{st_r[1]}"))
    st_c = validate_against_formula(choice, formula) if choice else ("missing", "")
    strict = smiles_composition(choice)[2] if choice else False
    kept = ";".join(f"{k}{v}" for k, v in sorted(a_info["kept"].items())) if src.startswith("v2") else ""
    return {
        "ref": ref, "raw": raw, "v1": v1 or "", "v1_src": v1_src, "choice": choice or "",
        "source": src, "hapto": "1" if hap else "0",
        "v1_check": st_v1[0], "v1_dH": st_v1[1], "v2fixed_check": st_a[0], "v2fixed_dH": st_a[1],
        "check": st_c[0], "dH": st_c[1], "strict_parse": "1" if strict else "0",
        "kept_dative": kept, "log": log,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    here = Path(__file__).resolve().parent
    ap.add_argument("--input", default=_paper_path("MANTA2/harness/xyz2mol_tm/SMILES_csvs/csd_smiles.csv", workspace=True))
    ap.add_argument("--reference-batch", default=str(here / "Batch.txt"),
                    help="old Batch (REFCODE;SMILES); its SMILES are the v1 candidate for its refcodes")
    ap.add_argument("--output", default=str(here / "SMILES2xyz_reworked_v2.csv"))
    ap.add_argument("--batch-output", default=str(here / "Batch_v2.txt"))
    ap.add_argument("--fail-log", default=str(here / "SMILES2xyz_reworked_v2_failures.tsv"))
    ap.add_argument("--workers", type=int, default=64)
    args = ap.parse_args()

    protected = {Path(args.input).resolve(), Path(args.reference_batch).resolve(),
                 (here / "Batch.txt").resolve(), (here / "SMILES2xyz_reworked.csv").resolve()}
    for p in (args.output, args.batch_output, args.fail_log):
        if Path(p).resolve() in protected:
            sys.exit(f"refusing to overwrite an input: {p}")

    batch_order, batch = [], {}
    if args.reference_batch and Path(args.reference_batch).exists():
        with open(args.reference_batch) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line:
                    continue
                ref, smi = line.split(";", 1)
                batch_order.append(ref)
                batch[ref] = smi

    jobs = []
    with open(args.input, newline="") as fh:
        for r in csv.DictReader(fh):
            ref = r["IDs"]
            jobs.append((ref, r["smiles_csd_api"], r["smiles_csd_api_fixed"],
                         r["formula_heaviest_fragment"], batch.get(ref)))

    results = {}
    with Pool(args.workers) as pool:
        for res in pool.imap(rework_row, jobs, chunksize=100):
            results[res["ref"]] = res

    cols = ["Column1", "Column2", "Column3_reworked_smiles", "source", "hapto", "check", "dH",
            "strict_parse", "kept_dative", "v1_smiles", "v1_src", "v1_check", "v1_dH",
            "v2fixed_check", "v2fixed_dH"]
    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for ref, *_ in jobs:
            r = results[ref]
            w.writerow([ref, r["raw"], r["choice"], r["source"], r["hapto"], r["check"], r["dH"],
                        r["strict_parse"], r["kept_dative"], r["v1"], r["v1_src"], r["v1_check"],
                        r["v1_dH"], r["v2fixed_check"], r["v2fixed_dH"]])
    with open(args.fail_log, "w") as fh:
        fh.write("refcode\tin_batch\thapto\tkind\treason\n")
        for ref, *_ in jobs:
            r = results[ref]
            for kind, reason in r["log"]:
                fh.write(f"{ref}\t{int(ref in batch)}\t{r['hapto']}\t{kind}\t{reason}\n")
    missing = 0
    with open(args.batch_output, "w") as fh:
        for ref in batch_order:
            r = results.get(ref)
            if r is None or not r["choice"]:
                missing += 1
                fh.write(f"{ref};{batch[ref]}\n")  # not in input csv: kept, counted below
                continue
            fh.write(f"{ref};{r['choice']}\n")

    def table(keys):
        c = Counter()
        for k in keys:
            r = results[k]
            c[("hapto" if r["hapto"] == "1" else "non-hapto", r["source"], r["check"])] += 1
        for k in sorted(c):
            print("  ", k, c[k])

    print(f"input rows: {len(jobs)}  batch rows: {len(batch_order)}  batch refs without input row: {missing}")
    print("all input rows (class, source, check vs CSD formula):")
    table([j[0] for j in jobs])
    print("Batch rows:")
    table([k for k in batch_order if k in results])


if __name__ == "__main__":
    main()
