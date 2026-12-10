#!/usr/bin/env python3
"""make_sample.py -- stratified sample of common-set molecules whose Batch.txt SMILES differs from the built
(Batch_v2) SMILES, plus per-tool eye packages that link the SAME files the paper readings read.

Strata (common set, category h_diff = graph-different): Cp/arene, other hapto, non-hapto (all of the latter).
For each tool the package entry <RC>_ON.xyz / <RC>_CCDC.xyz is a symlink to the file of the paper reading's
own eye package: the re-read package (_nl6) when the system is there (its nt6 row comes from the re-read),
otherwise the main reading's package.  Nothing is copied, nothing outside OUT is written.

Usage: make_sample.py OUT_DIR N_CP N_HAPTO_OTHER [SEED]
Writes OUT/sample.tsv, OUT/pool_v2_sample.txt (RC|SMILES of stage1_v2), OUT/pkg_src.tsv,
       OUT/pkg/<tool>/<RC>_{ON,CCDC}.xyz.
"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import csv
import os
import random
import sys

AW = _paper_path("", workspace=True)
R = f"{AW}/MANTA2/results"
STAGE1 = f"{AW}/justus_batch/competitors/stages_v2/stage1_v2.txt"
TOOLS = {   # tool -> (main eye packages in priority order, re-read package)
    "manta": ([f"{R}/eyepkg_RVF_canon_manta_freeze2", f"{R}/eyepkg_RVF_canon_manta_freeze2_srv"],
              f"{R}/eyepkg_RVF_canon_manta_freeze2_all_nl6"),
    "rxembed": ([f"{R}/eyepkg_RVF_canon_cmp_rxembed_s1_v3b"], f"{R}/eyepkg_RVF_canon_cmp_rxembed_s1_v3b_nl6"),
    "molassembler": ([f"{R}/eyepkg_RVF_canon_cmp_molassembler_s1_v3"],
                     f"{R}/eyepkg_RVF_canon_cmp_molassembler_s1_v3_nl6"),
    "mecobi": ([f"{R}/eyepkg_RVF_canon_cmp_mecobi_s1_merged_fix1c"],
               f"{R}/eyepkg_RVF_canon_cmp_mecobi_s1_merged_fix1c_nl6"),
}


def pick_src(rc, mains, nl6):
    if os.path.exists(os.path.join(nl6, f"{rc}_ON.xyz")):
        on = os.path.join(nl6, f"{rc}_ON.xyz")
        cc = os.path.join(nl6, f"{rc}_CCDC.xyz")
        if not os.path.exists(cc):
            cc = next((os.path.join(m, f"{rc}_CCDC.xyz") for m in mains
                       if os.path.exists(os.path.join(m, f"{rc}_CCDC.xyz"))), None)
        return "nl6", on, cc
    for m in mains:
        on = os.path.join(m, f"{rc}_ON.xyz")
        if os.path.exists(on):
            cc = os.path.join(m, f"{rc}_CCDC.xyz")
            return os.path.basename(m), on, (cc if os.path.exists(cc) else None)
    return None, None, None


def run_sample():
    out, n_cp, n_ho = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 20261126
    here = os.path.dirname(os.path.abspath(__file__))
    per = list(csv.DictReader(open(os.path.join(here, "out_compare", "per_id.tsv")), delimiter="\t"))
    aff = [r for r in per if r["in_common"] == "True" and r["category"] == "h_diff"]
    cp = sorted(r["refcode"] for r in aff if r["cp_arene"] == "True")
    ho = sorted(r["refcode"] for r in aff if r["cp_arene"] != "True" and r["hapto"] == "True")
    nh = sorted(r["refcode"] for r in aff if r["cp_arene"] != "True" and r["hapto"] != "True")
    rng = random.Random(seed)
    pick = [("cp_arene", x) for x in sorted(rng.sample(cp, min(n_cp, len(cp))))] + \
           [("hapto_other", x) for x in sorted(rng.sample(ho, min(n_ho, len(ho))))] + \
           [("nonhapto", x) for x in nh]
    st1 = {}
    for ln in open(STAGE1):
        s = ln.strip()
        if s:
            k, _, v = s.partition(";")
            st1[k] = v
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "sample.tsv"), "w") as fh:
        fh.write("stratum\trefcode\n")
        for s, rc in pick:
            fh.write(f"{s}\t{rc}\n")
    with open(os.path.join(out, "pool_v2_sample.txt"), "w") as fh:
        for _, rc in pick:
            fh.write(f"{rc}|{st1[rc]}\n")
    with open(os.path.join(out, "pkg_src.tsv"), "w") as fh:
        fh.write("tool\trefcode\tsrc\ton\tccdc\n")
        for t, (mains, nl6) in TOOLS.items():
            d = os.path.join(out, "pkg", t)
            os.makedirs(d, exist_ok=True)
            for _, rc in pick:
                src, on, cc = pick_src(rc, mains, nl6)
                fh.write(f"{t}\t{rc}\t{src}\t{on}\t{cc}\n")
                if on and cc:
                    for suf, p in (("_ON.xyz", on), ("_CCDC.xyz", cc)):
                        lk = os.path.join(d, rc + suf)
                        if not os.path.lexists(lk):
                            os.symlink(os.path.realpath(p), lk)
    print(f"sample {len(pick)}: cp_arene {sum(1 for s, _ in pick if s == 'cp_arene')}, hapto_other "
          f"{sum(1 for s, _ in pick if s == 'hapto_other')}, nonhapto {len(nh)}")


if __name__ == "__main__":
    run_sample()
