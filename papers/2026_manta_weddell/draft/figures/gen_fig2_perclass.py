"""Figure 2 - per-class best-frame min-RMSD vs the CCDC crystal reference:
construction (champion head) vs CONVERT-SMILES+UFF vs the additive union.
Medians on the common (all-three-matched) refcode set per class.
Data: figures/fig_data.json (from results/rmsd_A0*.csv)."""
import numpy as np
import matplotlib.pyplot as plt
from _style import apply_style, load_data, save, C

apply_style()
d = load_data()
pc = d["percls_common"]
order = ["borane-cluster", "hapto", "heavy-mg-donor", "multi-metal", "sigma"]
ns    = [pc[k]["n"] for k in order]
labels = [f"borane\ncluster\n(n={ns[0]})", f"hapto-$\\pi$\n\n(n={ns[1]})",
          f"heavy\nmain-group\n(n={ns[2]})", f"multi-\nnuclear\n(n={ns[3]})",
          f"classical\n$\\sigma$-donor\n(n={ns[4]})"]

champ = [pc[k]["champ"] for k in order]
quick = [pc[k]["quick"] for k in order]
union = [pc[k]["union"] for k in order]

x = np.arange(len(order))
w = 0.26
fig, ax = plt.subplots(figsize=(5.6, 3.2))
b1 = ax.bar(x - w, quick, w, label="CONVERT-SMILES + UFF", color=C["uff"])
b2 = ax.bar(x,      champ, w, label="MANTA construction",   color=C["manta"])
b3 = ax.bar(x + w,  union, w, label="MANTA + UFF union (additive)", color=C["union"])

for bars in (b1, b2, b3):
    for r in bars:
        ax.text(r.get_x()+r.get_width()/2, r.get_height()+0.02,
                f"{r.get_height():.2f}", ha="center", va="bottom", fontsize=5.3)

ax.set_xticks(x); ax.set_xticklabels(labels)
ax.set_ylabel("best-frame heavy-atom RMSD vs crystal (Å)\nclass median (lower = closer)")
ax.set_ylim(0, 2.15)
ax.legend(loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.14),
          columnspacing=1.2, handlelength=1.3)
ax.set_title("Class-median best-frame agreement with X-ray geometry",
             fontsize=8, pad=22)
fig.subplots_adjust(bottom=0.17, left=0.12, right=0.98, top=0.84)
save(fig, "fig2_perclass_rmsd")
print("wrote fig2_perclass_rmsd")
