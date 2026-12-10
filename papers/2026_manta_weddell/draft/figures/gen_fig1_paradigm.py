"""Figure 1 - schematic: stochastic global search vs deterministic construction
of the complete coordination-isomer x conformer manifold. Pure schematic
(no data); drawn with matplotlib for a consistent, reproducible house style."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
from _style import apply_style, save, C

apply_style()
fig, (axL, axR) = plt.subplots(1, 2, figsize=(7.2, 3.1))

def box(ax, x, y, w, h, text, fc="white", ec=C["ink"], fs=6.6, lw=0.7):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
                 boxstyle="round,pad=0.012,rounding_size=0.02",
                 fc=fc, ec=ec, lw=lw, zorder=3))
    ax.text(x + w/2, y + h/2, text, ha="center", va="center",
            fontsize=fs, zorder=4)

def arrow(ax, p0, p1, ec=C["ink"], lw=0.9, style="-|>"):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=8,
                 lw=lw, color=ec, zorder=2, shrinkA=1, shrinkB=1))

for ax in (axL, axR):
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

# ---------------- LEFT: stochastic global search ----------------
axL.set_title("Stochastic global search", fontsize=8, color=C["uff"], pad=6)
box(axL, 0.34, 0.88, 0.32, 0.09, "SMILES / Lewis formula", fc="#f2f2f2")
# three random seeds -> one energy landscape each -> one minimum
seeds = [0.16, 0.50, 0.84]
for sx in seeds:
    arrow(axL, (0.5, 0.88), (sx, 0.70))
    box(axL, sx-0.085, 0.60, 0.17, 0.09, "random\nseed", fc="#fdeecf", fs=6.0)
# a wiggly PES with a marked local minimum found
xs = np.linspace(0, 1, 200)
for k, sx in enumerate(seeds):
    ax_h = 0.30
    base = 0.30
    pes = base + 0.10*np.sin(6*np.pi*xs + k) * np.exp(-2*(xs-0.5)**2) + 0.05*np.cos(11*xs+k)
    axL.plot(sx-0.10 + 0.20*xs, pes, color="#bbbbbb", lw=0.7, zorder=1)
    mi = int(np.argmin(pes))
    axL.plot(sx-0.10 + 0.20*xs[mi], pes[mi], "o", ms=3.2, color=C["uff"], zorder=3)
    arrow(axL, (sx, 0.60), (sx, 0.44))
axL.text(0.5, 0.14, "one local minimum per run\nno coverage guarantee · seed-dependent\ncoordination isomers not enumerated",
         ha="center", va="center", fontsize=6.3, color=C["ink"])

# ---------------- RIGHT: deterministic construction ----------------
axR.set_title("Deterministic construction (this work)", fontsize=8, color=C["manta"], pad=6)
box(axR, 0.34, 0.88, 0.32, 0.09, "SMILES / Lewis formula", fc="#f2f2f2")
arrow(axR, (0.5, 0.88), (0.5, 0.79))
box(axR, 0.20, 0.70, 0.60, 0.09,
    "enumerate complete discrete set\n(Burnside–Pólya × Cremer–Pople × binding mode)",
    fc="#e2eef7", fs=5.9)
# a grid of enumerated members (isomer x conformer)
nx, ny = 5, 3
x0, y0, gw, gh = 0.16, 0.40, 0.68, 0.24
for i in range(nx):
    for j in range(ny):
        cx = x0 + gw*(i+0.5)/nx
        cy = y0 + gh*(j+0.5)/ny
        axR.add_patch(Circle((cx, cy), 0.018, fc=C["manta"], ec="none", zorder=3))
axR.add_patch(FancyBboxPatch((x0-0.01, y0-0.01), gw+0.02, gh+0.02,
             boxstyle="round,pad=0.005", fc="none", ec=C["manta"], lw=0.7, ls=(0,(3,2))))
axR.text(x0+gw+0.03, y0+gh/2, "isomers\n×\nconformers", ha="left", va="center", fontsize=5.6, color=C["manta"])
arrow(axR, (0.5, 0.79-0.0), (0.5, 0.65))
arrow(axR, (0.5, 0.40), (0.5, 0.30))
box(axR, 0.20, 0.20, 0.60, 0.09,
    "constrained embedding per member\n→ GFN2-xTB energy rank", fc="#e2eef7", fs=5.9)
axR.text(0.5, 0.075, "complete manifold · byte-identical across machines\ncoordination isomers enumerated deterministically",
         ha="center", va="center", fontsize=6.3, color=C["ink"])

fig.subplots_adjust(left=0.01, right=0.99, top=0.90, bottom=0.02, wspace=0.06)
# faint divider
fig.add_artist(plt.Line2D([0.5, 0.5], [0.04, 0.90], color="#dddddd", lw=0.6, transform=fig.transFigure))
save(fig, "fig1_paradigm")
print("wrote fig1_paradigm")
