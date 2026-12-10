"""Shared Nature-style matplotlib settings for the MANTA preprint figures.
Sans-serif, ~7 pt, minimal chartjunk. Every data figure reads fig_data.json,
which is produced from the real RMSD CSVs (see PREPRINT_OVERHAUL_SUMMARY.md)."""
import json
from pathlib import Path
import matplotlib as mpl

HERE = Path(__file__).resolve().parent

def load_data():
    return json.loads((HERE / "fig_data.json").read_text())

def apply_style():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 7,
        "axes.titlesize": 7.5,
        "axes.labelsize": 7,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "legend.fontsize": 6.5,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

# Colour-blind-safe palette (Wong 2011)
C = {
    "manta":   "#0072B2",   # blue   - construction / champion head
    "uff":     "#E69F00",   # orange - CONVERT-SMILES+UFF baseline
    "union":   "#009E73",   # green  - additive union layer
    "prior":   "#999999",   # grey   - prior internal builds
    "hist":    "#D55E00",   # vermillion - best-of-references envelope
    "accent":  "#CC79A7",
    "ink":     "#222222",
}

def save(fig, stem):
    fig.savefig(HERE / f"{stem}.pdf")
    fig.savefig(HERE / f"{stem}.png")
