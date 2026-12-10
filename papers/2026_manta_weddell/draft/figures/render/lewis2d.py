"""Vector Lewis-structure depiction drawn with matplotlib from RDKit 2D coordinates.

Drawing directly in matplotlib (instead of embedding an RDKit bitmap) keeps the Lewis
structure as real vector paths and live text in the figure's own font, so it scales and
can be restyled in a vector editor.  Metal-ligand bonds are drawn as thin grey lines
(dative, no bond order), double bonds of rings as an inner parallel line, other double
and triple bonds as centred parallel lines.  Carbon labels are omitted except for charged
or isolated carbons; hetero atoms carry their implicit hydrogens (NH3, OH).
"""
from __future__ import annotations

import numpy as np

from .molrender import METALS


def _mol_2d(smiles):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdDepictor
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smiles, sanitize=False)
    if m is None:
        raise ValueError("unparsable SMILES")
    m.UpdatePropertyCache(strict=False)
    try:
        Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_FINDRADICALS | Chem.SanitizeFlags.SANITIZE_SETAROMATICITY
                         | Chem.SanitizeFlags.SANITIZE_SETCONJUGATION | Chem.SanitizeFlags.SANITIZE_SETHYBRIDIZATION
                         | Chem.SanitizeFlags.SANITIZE_SYMMRINGS, catchErrors=True)
    except Exception:
        pass
    try:
        Chem.Kekulize(m, clearAromaticFlags=True)
    except Exception:
        pass
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(m)
    return m


def _radial_layout(m, gap=1.45):
    """Mononuclear complex: lay every ligand out on its own (RDKit 2D, metal bonds cut) and place
    the ligands around the metal like spokes, each turned so that its donor atoms face the metal.
    Coordinated ligands then never overlap, which a whole-complex 2D layout of a tris-chelate
    cannot avoid.  The odd-one-out ligand (unique formula) goes to the bottom, the others follow
    at equal angles.  Returns False (coordinates untouched) if the rule does not apply."""
    from collections import Counter
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Geometry import Point3D
    mets = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() in METALS]
    if len(mets) != 1:
        return False
    mi = mets[0]
    donors = {n.GetIdx() for n in m.GetAtomWithIdx(mi).GetNeighbors()}
    rw = Chem.RWMol(m)
    for nb in donors:
        rw.RemoveBond(mi, nb)
    frags = [f for f in Chem.GetMolFrags(rw, asMols=False, sanitizeFrags=False) if mi not in f]
    if len(frags) < 2:
        return False
    lig = rw.GetMol()
    rdDepictor.Compute2DCoords(lig)
    C = lig.GetConformer()
    P = np.array([[C.GetAtomPosition(i).x, C.GetAtomPosition(i).y] for i in range(lig.GetNumAtoms())])
    sig = [tuple(sorted(Counter(m.GetAtomWithIdx(i).GetSymbol() for i in f).items())) for f in frags]
    cnt = Counter(sig)
    order = sorted(range(len(frags)), key=lambda k: (cnt[sig[k]] != 1, min(frags[k])))
    conf = m.GetConformer()
    conf.SetAtomPosition(mi, Point3D(0.0, 0.0, 0.0))
    for rank, k in enumerate(order):
        f = list(frags[k])
        d = [i for i in f if i in donors] or f
        Q = P[f]
        dm = P[d].mean(0)
        v = dm - Q.mean(0)
        if np.linalg.norm(v) < 1e-6:
            v = np.array([0.0, 1.0])
        th = np.radians(-90.0 + 360.0 * rank / len(order))
        u = np.array([np.cos(th), np.sin(th)])                   # spoke direction (metal -> ligand)
        a = np.arctan2(-u[1], -u[0]) - np.arctan2(v[1], v[0])   # donors face the metal (-u)
        R = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
        Q = (Q - dm) @ R.T + u * gap * 1.5
        for i, (x, y) in zip(f, Q):
            conf.SetAtomPosition(i, Point3D(float(x), float(y), 0.0))
    return True


def _dative_form(m):
    """Turn the charge-separated SMILES form of a complex into the textbook drawing (in place).

    Each metal-donor bond is classified by what the donor is once that bond is cut:
      L-type  the donor is neutral after the cut (formal charge +1 now, only because of the metal
              bond, or an RDKit dative bond): drawn as an arrow donor -> metal, the +1 is removed;
      X-type  the donor is anionic after the cut (formal charge 0 now): drawn as a plain line.
    The metal's formal charge only balances the donors' and is removed.  Charges inside the
    ligands that do not come from the metal bond (e.g. a nitro group) stay.  Returns the set of
    (donor, metal) pairs to draw as arrows."""
    from rdkit import Chem
    arrows = set()
    for a in m.GetAtoms():
        if a.GetSymbol() not in METALS:
            continue
        mi = a.GetIdx()
        for b in a.GetBonds():
            d = b.GetOtherAtom(a)
            if d.GetSymbol() in METALS:
                continue
            if b.GetBondType() == Chem.BondType.DATIVE or d.GetFormalCharge() > 0:
                if b.GetBondType() != Chem.BondType.DATIVE:
                    d.SetFormalCharge(d.GetFormalCharge() - 1)
                arrows.add((d.GetIdx(), mi))
        a.SetFormalCharge(0)
    return arrows


def draw_lewis(ax, smiles, *, center=(0.0, 0.0), scale=1.0, rotate_deg=0.0, fontsize=6.0, lw=0.7,
               colour="#222222", metal_colour="#0072B2", dative_colour="#9A9A9A", hetero_colours=None,
               show_charges=True, fit=None, max_scale=None, hydrogens_explicit=False, layout="radial",
               dative=False):
    """Draw the Lewis structure of ``smiles`` into data coordinates of ``ax``; returns the
    (xmin, xmax, ymin, ymax) extent.  One bond length = ``scale`` data units, or, with
    ``fit=(x, y, w, h)``, the largest scale (<= ``max_scale``) that fits the box, centred.
    ``layout='radial'`` places the ligands of a mononuclear complex around the metal (see
    ``_radial_layout``); 'coordgen' keeps RDKit's whole-molecule layout.  ``dative=True`` draws the
    coordination-chemistry form instead of the charge-separated SMILES (see ``_dative_form``)."""
    m = _mol_2d(smiles)
    if not hydrogens_explicit:
        from rdkit import Chem
        try:
            m = Chem.RemoveHs(m, sanitize=False)
        except Exception:
            pass
    if layout == "radial":
        _radial_layout(m)
    arrows = _dative_form(m) if dative else set()
    conf = m.GetConformer()
    P = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(m.GetNumAtoms())])
    t = np.radians(rotate_deg)
    R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    mi = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() in METALS]
    c0 = P[mi[0]] if mi else P.mean(0)
    P = (P - c0) @ R.T / 1.5                      # 1 unit = 1 bond length
    if fit is not None:
        fx, fy, fw, fh = fit
        ext = np.ptp(P, axis=0) + 1.0             # + label room
        scale = min(fw / ext[0], fh / ext[1], max_scale or 1e9)
        mid = (P.max(0) + P.min(0)) / 2
        P = (P - mid) * scale + np.array([fx + fw / 2, fy + fh / 2])
    else:
        P = P * scale + np.asarray(center)
    hetero_colours = hetero_colours or {}
    from rdkit import Chem as _C
    try:
        m.GetRingInfo().NumRings()
    except Exception:
        _C.FastFindRings(m)
    ri = m.GetRingInfo()
    labelled = set()
    for a in m.GetAtoms():
        s = a.GetSymbol()
        if s != "C" or a.GetFormalCharge() != 0 or a.GetDegree() == 0:
            labelled.add(a.GetIdx())
    gap = 0.34 * scale
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        p, q = P[i].copy(), P[j].copy()
        v = q - p
        L = np.linalg.norm(v)
        if L == 0:
            continue
        u = v / L
        # bonds stop short of atom labels; the (larger, bold) metal label needs a wider clearance
        if i in labelled:
            p = p + u * gap * (0.95 if m.GetAtomWithIdx(i).GetSymbol() in METALS else 0.55)
        if j in labelled:
            q = q - u * gap * (0.95 if m.GetAtomWithIdx(j).GetSymbol() in METALS else 0.55)
        is_m = m.GetAtomWithIdx(i).GetSymbol() in METALS or m.GetAtomWithIdx(j).GetSymbol() in METALS
        if is_m:
            if (i, j) in arrows or (j, i) in arrows:          # L-type: arrow donor -> metal
                s_, e_ = (p, q) if (i, j) in arrows else (q, p)
                from matplotlib.patches import ArrowStyle, FancyArrowPatch
                pt = 72 / 25.4                         # data unit = mm in the figure canvases -> points
                ax.add_patch(FancyArrowPatch(tuple(s_), tuple(e_), mutation_scale=1.0, shrinkA=0, shrinkB=0,
                                             lw=lw, color=colour, zorder=2,
                                             arrowstyle=ArrowStyle("-|>", head_length=0.26 * scale * pt,
                                                                   head_width=0.10 * scale * pt)))
            elif dative:                                       # X-type: ordinary covalent bond
                ax.plot([p[0], q[0]], [p[1], q[1]], color=colour, lw=lw, solid_capstyle="round", zorder=2)
            else:
                ax.plot([p[0], q[0]], [p[1], q[1]], color=dative_colour, lw=lw * 0.8, solid_capstyle="round",
                        zorder=1)
            continue
        order = b.GetBondTypeAsDouble()
        ax.plot([p[0], q[0]], [p[1], q[1]], color=colour, lw=lw, solid_capstyle="round", zorder=2)
        nvec = np.array([-u[1], u[0]])
        off = 0.16 * scale
        if order >= 2.9:
            for sgn in (1, -1):
                ax.plot([p[0] + sgn * nvec[0] * off, q[0] + sgn * nvec[0] * off],
                        [p[1] + sgn * nvec[1] * off, q[1] + sgn * nvec[1] * off], color=colour, lw=lw, zorder=2)
        elif order >= 1.9:
            rings = [r for r in ri.AtomRings() if i in r and j in r]
            if rings:
                cen = P[list(rings[0])].mean(0)
                sgn = 1 if np.dot(cen - p, nvec) > 0 else -1
                sh = u * L * 0.13
                pp, qq = p + sh + sgn * nvec * off, q - sh + sgn * nvec * off
            else:
                pp, qq = p + nvec * off, q + nvec * off
            ax.plot([pp[0], qq[0]], [pp[1], qq[1]], color=colour, lw=lw, solid_capstyle="round", zorder=2)
    for idx in sorted(labelled):
        a = m.GetAtomWithIdx(idx)
        s = a.GetSymbol()
        nH = a.GetTotalNumHs()
        txt = s + ("H" if nH == 1 else (f"H$_{nH}$" if nH > 1 else ""))
        ch = a.GetFormalCharge()
        if show_charges and ch:
            txt += "$^{" + (str(abs(ch)) if abs(ch) > 1 else "") + ("+" if ch > 0 else "−") + "}$"   # 4−, not −4
        col = metal_colour if s in METALS else hetero_colours.get(s, colour)
        ax.text(P[idx, 0], P[idx, 1], txt, ha="center", va="center", fontsize=fontsize * (1.1 if s in METALS else 1),
                color=col, fontweight="bold" if s in METALS else "normal", zorder=3)
    return (P[:, 0].min(), P[:, 0].max(), P[:, 1].min(), P[:, 1].max())
