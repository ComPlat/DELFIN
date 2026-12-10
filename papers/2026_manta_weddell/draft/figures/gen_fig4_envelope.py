"""Figure 4 - PRELIMINARY champion-envelope comparison. Prior internal 50K
reference builds rescored on a common ~3,000-refcode set with the single
scorer: per-build median best-frame RMSD, the best-of-references envelope
(best value any prior build achieves per refcode), and the current head's
additive union. Cross-sample / preliminary (see caption + text).
Data: figures/fig_data.json (from docs/champion_common_summary.tsv)."""
import matplotlib.pyplot as plt
from _style import apply_style, load_data, save, C

apply_style()
d = load_data()
builds = sorted(d["envelope_builds"], key=lambda b: b["p50"], reverse=True)
# keep the trustworthy higher-overlap builds visible; annotate overlap n
names, p50s, ns = [], [], []
short = {
    "SHIP-DECOLL-LIGRIGID-50K-2026-06-24": "SHIP-DECOLL",
    "SHIP-CAND-50K-2026-06-19": "SHIP-CAND",
    "V2R-50K-2026-06-23": "V2R",
    "FULLSTACK-DENSECLEAN-f333bcc9-BEST50K-2026-06-18": "FULLSTACK-DC",
    "FULLSTACK-6835621-BEST50K-2026-06-16": "FULLSTACK",
    "HEAD-b25c8b4-loop2-VOLLPOOL50K-2026-06-14": "HEAD-b25c8b4",
    "MOGUL-PRIMARY-STABLE-VOLLPOOL50K-bac9070-2026-06-08": "MOGUL-PRIMARY",
    "golden-6f552e1-fffree-VOLLPOOL50K-2026-06-12": "golden-fffree",
    "19821fb-champion-vollpool": "19821fb",
    "smokes_123a130": "smokes_123a130",
}
for b in builds:
    names.append(short.get(b["archive"], b["archive"]))
    p50s.append(b["p50"]); ns.append(b["n"])

fig, ax = plt.subplots(figsize=(5.6, 3.0))
y = range(len(names))
# grey bars, low-overlap builds hatched to flag noise
colors = [C["prior"] for _ in names]
bars = ax.barh(list(y), p50s, color=colors, height=0.62)
for r, p, n in zip(bars, p50s, ns):
    lo = n < 1000
    if lo:
        r.set_alpha(0.45)
    ax.text(p+0.01, r.get_y()+r.get_height()/2, f"{p:.2f}  (n={n}{', low' if lo else ''})",
            va="center", ha="left", fontsize=5.4, color="#555555")

# reference lines: best-of-references envelope and current union
ax.axvline(d["best_hist_p50"], color=C["hist"], lw=1.1, ls="--",
           label=f"best-of-references envelope ({d['best_hist_p50']:.2f} Å)")
ax.axvline(d["union_common_p50"], color=C["union"], lw=1.1,
           label=f"MANTA + UFF union, A0 sample ({d['union_common_p50']:.2f} Å, cross-sample)")

ax.set_yticks(list(y)); ax.set_yticklabels(names)
ax.invert_yaxis()
ax.set_xlabel("median best-frame RMSD vs crystal on common set (Å)")
ax.set_xlim(1.0, 1.75)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=1,
          handlelength=1.6)
ax.set_title("Prior 50K builds rescored on a common set (preliminary)", fontsize=8)
fig.subplots_adjust(left=0.26, right=0.98, top=0.91, bottom=0.30)
save(fig, "fig4_envelope")
print("wrote fig4_envelope")
