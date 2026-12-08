"""Figure 3 - additive, never-worse construction. Two panels:
(a) per-refcode count where the UFF baseline is closer than the construction,
    before (champion head) and after the additive union: 33 -> 0.
(b) pooled best-frame median RMSD: UFF baseline, champion head, union.
Data: figures/fig_data.json (from results/rmsd_A0*.csv)."""
import matplotlib.pyplot as plt
from _style import apply_style, load_data, save, C

apply_style()
d = load_data()
gate = d["gate"]; pooled = d["pooled"]

fig, (axA, axB) = plt.subplots(1, 2, figsize=(6.2, 2.7))

# (a) gate closure
xa = [0, 1]
ya = [gate["champ_worse_than_quick"], gate["union_worse_than_quick"]]
bars = axA.bar(xa, ya, width=0.55, color=[C["manta"], C["union"]])
for r, v in zip(bars, ya):
    axA.text(r.get_x()+r.get_width()/2, r.get_height()+0.6, str(v),
             ha="center", va="bottom", fontsize=8, fontweight="bold")
axA.set_xticks(xa)
axA.set_xticklabels(["MANTA\nconstruction", "MANTA + UFF\nunion"])
axA.set_ylabel(f"systems where UFF is closer\n(of n={gate['n_cq']}, tol 0.1 Å)")
axA.set_ylim(0, max(ya)+6)
axA.set_title("(a) Never-worse gate closes", fontsize=7.5)
axA.annotate("", xy=(1, 3), xytext=(0, gate["champ_worse_than_quick"]-2),
             arrowprops=dict(arrowstyle="-|>", color="#666666", lw=0.8,
                             connectionstyle="arc3,rad=-0.25"))

# (b) pooled medians
xb = [0, 1, 2]
yb = [pooled["quick"], pooled["champ"], pooled["union"]]
cols = [C["uff"], C["manta"], C["union"]]
bars = axB.bar(xb, yb, width=0.6, color=cols)
for r, v in zip(bars, yb):
    axB.text(r.get_x()+r.get_width()/2, r.get_height()+0.015, f"{v:.2f}",
             ha="center", va="bottom", fontsize=7)
axB.set_xticks(xb)
axB.set_xticklabels(["UFF\nbaseline", "MANTA\nconstruction", "MANTA + UFF\nunion"])
axB.set_ylabel("pooled best-frame\nmedian RMSD (Å)")
axB.set_ylim(0, 1.7)
axB.set_title("(b) Pooled median falls monotonically", fontsize=7.5)

fig.subplots_adjust(bottom=0.22, left=0.11, right=0.98, top=0.88, wspace=0.42)
save(fig, "fig3_additive")
print("wrote fig3_additive")
