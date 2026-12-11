#!/usr/bin/env python3
"""Generate ``_ml_multiple_bond_bands.tsv`` from ``_ml_prior.json``: terminal
M=E multiple-bond lengths per (metal, donor element).

The metal-ligand prior keys every bond as ``Metal|Donor|kind`` with
``kind = me`` for a terminal donor (no non-metal heavy neighbour: oxo, nitrido,
carbyne, actinyl ...) and ``kind = sigma`` otherwise.  This table lists the
``me`` keys with at least MIN_N observations together with
``ratio = mu(me) / mu(sigma)``, the MEASURED shortening of the terminal bond
against the sigma bond of the same pair -- which is pair-specific (uranyl
0.74, Re/Tc/Os/W oxo 0.81-0.85, V/Mo oxo 0.89-0.90, most pairs 0.98-1.02, a
few carbynes above 1).  A uniform textbook factor would be wrong for most of
them, which is why the table exists.

Rows are sorted by the ratio (3 decimals), then by the prior key Metal|Donor.  The threshold MIN_N = 50
keeps a handful of crystals from fixing an ideal.

Usage
-----
    ml_multiple_bond_bands.py --prior _ml_prior.json --out _ml_multiple_bond_bands.tsv
                              [--min-n 50] [--source-label "COD ..."]
"""
from __future__ import annotations

import argparse
import json
import sys

from delfin.weddell.tools.calibration import _common

MIN_N = 50
GENERATOR = "delfin/weddell/tools/calibration/ml_multiple_bond_bands.py"


def rows_from_prior(prior: dict, min_n: int = MIN_N) -> list[tuple]:
    """[(metal, donor, mu, lo, hi, n, ratio)] for every ``me`` pair with n >= min_n
    whose ``sigma`` counterpart exists."""
    pair = prior.get("pair", {})
    out = []
    for key, val in pair.items():
        parts = key.split("|")
        if len(parts) != 3 or parts[2] != "me":
            continue
        mu, lo, hi, n = float(val[0]), float(val[1]), float(val[2]), int(val[3])
        if n < min_n:
            continue
        sig = pair.get(f"{parts[0]}|{parts[1]}|sigma")
        if not sig or float(sig[0]) <= 0:
            continue
        ratio = mu / float(sig[0])
        out.append((parts[0], parts[1], mu, lo, hi, n, ratio))
    out.sort(key=lambda r: (round(r[6], 3), f"{r[0]}|{r[1]}"))   # ratio, then the prior key
    return out


def table_text(rows, source_label, generator_args, prior_name="_ml_prior.json"):
    L = _common.source_lines(source_label, GENERATOR, generator_args)
    L += [
        "# _ml_multiple_bond_bands.tsv -- terminal M=E multiple-bond lengths (Angstrom).",
        "#",
        f"# Derived from {prior_name} (keys Metal|Donor|me), MIN_N = {MIN_N}: below that a handful of",
        "# crystals would fix an ideal.",
        "#",
        "# ratio = mu(me) / mu(sigma) = the MEASURED shortening of the terminal bond against the sigma",
        "# bond of the same pair.  It is PAIR-SPECIFIC; a uniform factor would be wrong for most pairs.",
        "#",
        "metal\tdonor\tmu\tlo\thi\tn\tratio",
    ]
    for m, d, mu, lo, hi, n, ratio in rows:
        L.append(f"{m}\t{d}\t{mu:.3f}\t{lo:.3f}\t{hi:.3f}\t{n}\t{ratio:.3f}")
    return "\n".join(L) + "\n"


def run(prior_path, out_path, min_n=MIN_N, source_label="unknown corpus"):
    with open(prior_path, encoding="utf-8") as fh:
        prior = json.load(fh)
    rows = rows_from_prior(prior, min_n)
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(table_text(rows, source_label, f"--min-n {min_n}"))
    print(f"[me-bands] {len(rows)} pairs -> {out_path}")
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prior", required=True, help="the _ml_prior.json to derive from")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-n", type=int, default=MIN_N)
    ap.add_argument("--source-label", default="unknown corpus")
    a = ap.parse_args(argv)
    run(a.prior, a.out, a.min_n, a.source_label)
    return 0


if __name__ == "__main__":
    sys.exit(main())
