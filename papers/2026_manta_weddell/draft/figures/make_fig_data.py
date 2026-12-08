#!/usr/bin/env python3
"""Recompute figures/fig_data.json for the MANTA preprint FROM THE REAL DATA.

Every number consumed by gen_fig{2,3,4}_*.py is derived here, in one place, from
the raw MANTA2 result files, so the data figures are fully reproducible and
traceable and never carry hand-edited constants.

Sources (read-only):
  results/rmsd_A0.csv        MANTA construction  (champion head), best-frame min-RMSD
  results/rmsd_A0_quick.csv  CONVERT-SMILES+UFF baseline
  results/rmsd_A0_union.csv  additive MANTA+UFF union
  results/A0_classbalanced.txt   region-balanced sample, 40 refcodes per class in order
  docs/champion_best_hist_common.tsv  best-of-references envelope (per refcode)
  docs/champion_common_summary.tsv    per prior-build median on the common set

Usage:  python3 make_fig_data.py        # writes fig_data.json next to this file
        python3 make_fig_data.py --check # compare to existing fig_data.json, no write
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

import csv, json, sys, statistics as st
from pathlib import Path

HERE = Path(__file__).resolve().parent
MANTA2 = Path(_paper_path("MANTA2", workspace=True))
R = MANTA2 / "results"
D = MANTA2 / "docs"

CLASSES = ["borane-cluster", "hapto", "heavy-mg-donor", "multi-metal", "sigma"]
PER = 40  # A0 sample: 40 refcodes per class, class-blocked, in CLASSES order


def refcode_to_class():
    lines = [l.strip() for l in (R / "A0_classbalanced.txt").read_text().splitlines() if l.strip()]
    return {l.split("|", 1)[0]: CLASSES[min(i // PER, len(CLASSES) - 1)] for i, l in enumerate(lines)}


def load_best(csvf):
    """refcode -> best-frame heavy-atom min-RMSD (column rmsd_heavy)."""
    per = {}
    with open(csvf) as fh:
        body = [x for x in fh if not x.startswith("#")]
    for row in csv.DictReader(body):
        try:
            per[row["refcode"]] = float(row["rmsd_heavy"])
        except (TypeError, ValueError):
            pass
    return per


def med(vals):
    return round(st.median(vals), 3)


def rec2(vals):
    return round(sum(v < 2.0 for v in vals) / len(vals), 3)


def build():
    rid2cls = refcode_to_class()
    champ = load_best(R / "rmsd_A0.csv")
    quick = load_best(R / "rmsd_A0_quick.csv")
    union = load_best(R / "rmsd_A0_union.csv")
    common = set(champ) & set(quick) & set(union)

    # per-class medians on the common (matched-by-all-three) refcode set
    percls = {}
    for cls in CLASSES:
        rc = [r for r in common if rid2cls.get(r) == cls]
        percls[cls] = {
            "n": len(rc),
            "champ": med([champ[r] for r in rc]),
            "quick": med([quick[r] for r in rc]),
            "union": med([union[r] for r in rc]),
        }

    # pooled: each method's own matched set (matches the CSV-header medians)
    pooled = {
        "champ": round(st.median(list(champ.values())), 4),
        "quick": round(st.median(list(quick.values())), 4),
        "union": round(st.median(list(union.values())), 4),
        "n_champ": len(champ), "n_quick": len(quick), "n_union": len(union),
    }

    # never-worse gate (tol 0.1 A) against the UFF baseline
    cq = set(champ) & set(quick)
    uq = set(union) & set(quick)
    gate = {
        "champ_worse_than_quick": sum(1 for r in cq if champ[r] - quick[r] > 0.1),
        "n_cq": len(cq),
        "union_worse_than_quick": sum(1 for r in uq if union[r] - quick[r] > 0.1),
        "n_uq": len(uq),
    }

    # per-refcode split champion vs UFF (tol 0.1 A)
    cb = ti = qb = 0
    for r in cq:
        d = champ[r] - quick[r]
        if d < -0.1:
            cb += 1
        elif d > 0.1:
            qb += 1
        else:
            ti += 1
    split = {"champ_better": cb, "tie": ti, "quick_better": qb, "n": len(cq)}

    recall2 = {"champ": rec2(list(champ.values())),
               "quick": rec2(list(quick.values())),
               "union": rec2(list(union.values()))}

    # prior-build envelope: per-build median on the common set + best-of-references
    env_builds = []
    with open(D / "champion_common_summary.tsv") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for row in rd:
            env_builds.append({"archive": row["archive"],
                               "n": int(row["n_on_common"]),
                               "p50": float(row["p50"])})
    bh = [float(l.split("\t")[1]) for l in
          (D / "champion_best_hist_common.tsv").read_text().splitlines()[1:] if l.strip()]

    data = {
        "percls_common": percls,
        "pooled": pooled,
        "gate": gate,
        "recall2": recall2,
        "split": split,
        "envelope_builds": env_builds,
        "best_hist_p50": round(st.median(bh), 3),
        "best_hist_recall2": round(sum(v < 2.0 for v in bh) / len(bh), 3),
        "union_common_p50": pooled["union"],
    }
    return data


def main():
    data = build()
    out = HERE / "fig_data.json"
    if "--check" in sys.argv:
        old = json.loads(out.read_text()) if out.exists() else {}
        same = json.dumps(old, sort_keys=True) == json.dumps(data, sort_keys=True)
        print("MATCH" if same else "DIFFERS")
        if not same:
            print("--- recomputed ---")
            print(json.dumps(data, indent=2))
        return
    out.write_text(json.dumps(data, indent=2) + "\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
