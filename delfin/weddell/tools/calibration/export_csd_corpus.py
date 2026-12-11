#!/usr/bin/env python
"""Export the CSD metal-complex corpus that Weddell's CSD-calibrated tables are derived from.

BRING YOUR OWN LICENCE.  This script reads YOUR local Cambridge Structural Database through the
CSD Python API and must be run with the interpreter that ships with it:

    <CSD install>/ccdc-software/csd-python-api/run_csd_python_api \\
        -m delfin.weddell.tools.calibration.export_csd_corpus --out-dir CSD_CORPUS/ [--verify]

Nothing of the database is part of DELFIN, and Weddell never imports this file.  The xyz files and the id list it
writes are licensed data: keep them out of any public repository.  The project's corpus is not shipped either;
calibration/CHECKSUMS records the sha256 of its sorted id list, its size and the CSD release, so that an export
can be checked against it (--verify) without distributing a single identifier.

The filter (unchanged from the project's run; when in doubt it rejects, it never repairs), applied to every entry of
the database in reading order:
  1. entry.has_disorder                         -> skip (disorder / partial occupancy)
  2. no component with a d- or f-block metal    -> skip
  3. keep ONLY the largest metal-containing connected component (no counter-ions, solvent, second complexes)
  4. the component must contain carbon          -> skip pure-inorganic
  5. 5 <= atoms <= 500                          -> skip too small / too large
  6. any atom pair < 0.70 A                     -> skip (hard clash)
  7. same-element heavy pair < 1.10 A or H-H < 1.45 A -> skip (residual disorder)
  an exception while reading an entry           -> skip
Output in --out-dir:
  <REFCODE>.xyz   heavy atoms then H, each group sorted, coordinates in A with 6 decimals (not with --ids-only)
  corpus.ids      the accepted refcodes, sorted, one per line, LF, trailing newline
  MANIFEST.json   counts per rejection rule
Resume-safe: an entry whose <REFCODE>.xyz already exists is not read again and counts as accepted.
At the end the sha256 and the count of corpus.ids are printed; --verify compares them with calibration/CHECKSUMS
(line 'corpus/corpus.ids').  The project's run (CSD 2026.1, see CHECKSUMS) gave 307 370 refcodes.
(Helper names carry the prefix ecc_ to stay unique in the code base.)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

D_BLOCK = {"Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
           "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
           "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg"}
F_BLOCK = {"La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
           "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf"}
TM_SET = D_BLOCK | F_BLOCK
MIN_ATOMS = 5
MAX_ATOMS = 500
_FF = "{:>14.6f}"
CHECKSUMS = Path(__file__).resolve().parents[2] / "calibration" / "CHECKSUMS"
CHECKSUM_NAME = "corpus/corpus.ids"


def ecc_write_xyz(path: Path, atoms, comment: str) -> None:
    heavy = sorted(a for a in atoms if a[0].upper() != "H")
    hyds = sorted(a for a in atoms if a[0].upper() == "H")
    lines = [str(len(heavy) + len(hyds)), comment]
    for sym, x, y, z in heavy + hyds:
        lines.append(f"{sym:<3s} {_FF.format(x)} {_FF.format(y)} {_FF.format(z)}")
    path.write_text("\n".join(lines) + "\n")


def ecc_dist(a, b) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 + (a[3] - b[3]) ** 2)


def ecc_has_clash(atoms) -> bool:
    """Hard clash (< 0.70 A) or residual same-element disorder (< 1.10 A, H-H < 1.45 A); O(n^2), n <= 500."""
    n = len(atoms)
    for i in range(n):
        si = atoms[i][0]
        for j in range(i + 1, n):
            d = ecc_dist(atoms[i], atoms[j])
            if d < 0.70:
                return True
            if si == atoms[j][0] and d < (1.45 if si.upper() == "H" else 1.10):
                return True
    return False


def ecc_classify(entry):
    """('ok', atoms) or (reason, None) for one CSD entry, by the rules of the module docstring."""
    if entry.has_disorder:
        return "disorder", None
    mol = entry.molecule
    if mol is None:
        return "err", None
    comps = mol.components if mol.components else [mol]
    metal = [(len(c.atoms), c) for c in comps if {a.atomic_symbol for a in c.atoms} & TM_SET]
    if not metal:
        return "no_metal", None
    metal.sort(key=lambda t: t[0], reverse=True)
    atoms, syms = [], set()
    for a in metal[0][1].atoms:
        co = a.coordinates
        if co is None:
            return "err", None
        sym = a.atomic_symbol
        if not sym or sym == "Du":
            continue
        try:
            atoms.append((sym, float(co.x), float(co.y), float(co.z)))
            syms.add(sym)
        except (AttributeError, TypeError):
            return "err", None
    if not atoms:
        return "err", None
    if "C" not in syms:
        return "no_carbon", None
    if len(atoms) < MIN_ATOMS or len(atoms) > MAX_ATOMS:
        return "size", None
    if ecc_has_clash(atoms):
        return "clash", None
    return "ok", atoms


def ecc_recorded_checksum():
    """(sha256, count) of the project's corpus from calibration/CHECKSUMS, or (None, None)."""
    sha = count = None
    if CHECKSUMS.is_file():
        for ln in CHECKSUMS.read_text().splitlines():
            s = ln.strip()
            if s.endswith(CHECKSUM_NAME) and not s.startswith("#"):
                sha = s.split()[0]
            if s.startswith("# corpus.ids count:"):
                count = int(s.split(":", 1)[1].split()[0])
    return sha, count


def ecc_main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", required=True, help="folder for the xyz files, corpus.ids and MANIFEST.json")
    ap.add_argument("--ids-only", action="store_true", help="write corpus.ids and MANIFEST.json, no xyz files")
    ap.add_argument("--verify", action="store_true", help="compare corpus.ids with the checksum in calibration/CHECKSUMS")
    a = ap.parse_args(argv)
    os.environ.setdefault("PYTHONHASHSEED", "0")
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    from ccdc.io import EntryReader  # license-guard: allow  (bring-your-own-licence exporter, never imported by DELFIN)

    tally = {k: 0 for k in ("scanned", "accepted", "resumed", "disorder", "no_metal", "no_carbon", "size", "clash", "err")}
    accepted = []
    t0 = time.time()
    with EntryReader("CSD") as reader:
        for entry in reader:
            tally["scanned"] += 1
            try:
                refcode = entry.identifier
                xyz = out / f"{refcode}.xyz"
                if xyz.exists():
                    tally["resumed"] += 1
                    accepted.append(refcode)
                    continue
                why, atoms = ecc_classify(entry)
            except Exception:
                tally["err"] += 1
                continue
            if why != "ok":
                tally[why] += 1
                continue
            tally["accepted"] += 1
            accepted.append(refcode)
            if not a.ids_only:
                ecc_write_xyz(xyz, atoms, f"CCDC {refcode} weddell corpus, largest metal component")
            if tally["scanned"] % 50000 == 0:
                print(f"  scanned {tally['scanned']}, accepted {tally['accepted'] + tally['resumed']}, "
                      f"{time.time() - t0:.0f} s", file=sys.stderr)
    text = "".join(f"{r}\n" for r in sorted(set(accepted)))
    (out / "corpus.ids").write_text(text)
    sha = hashlib.sha256(text.encode()).hexdigest()
    n = text.count("\n")
    tally.update(elapsed_s=round(time.time() - t0, 1), corpus_ids_sha256=sha, corpus_ids_count=n)
    (out / "MANIFEST.json").write_text(json.dumps(tally, indent=2) + "\n")
    print(f"corpus.ids: {n} refcodes, sha256 {sha}")
    if a.verify:
        rec_sha, rec_n = ecc_recorded_checksum()
        if rec_sha is None:
            print(f"no '{CHECKSUM_NAME}' line in {CHECKSUMS}")
            return 2
        ok = sha == rec_sha
        print(f"{'OK      ' if ok else 'MISMATCH'}  corpus.ids  {n} refcodes (recorded {rec_n}), "
              f"sha256 {sha[:16]}{'' if ok else ' != ' + rec_sha[:16]}")
        return 0 if ok else 1
    return 0


if __name__ == "__main__":
    sys.exit(ecc_main())
