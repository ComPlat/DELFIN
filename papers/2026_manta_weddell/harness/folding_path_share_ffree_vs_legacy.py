#!/usr/bin/env python3
"""folding_path_share_ffree_vs_legacy.py -- carries the folding of the FF-free or the legacy path?

QUESTION (26.08.2026).  `_ring_pucker.generate` has several live call sites.  All eight
switches built today (PUCKER_MC/SPACE/FULL/BUDGET/MMAX/TFD_LOCAL, DEDUP_FOLD_FP(_MC))
sit on the FF-FREE path.  If the LEGACY path is the larger one, the reach estimate
of this work is wrong.

THE LABEL FORM IS THE DISCRIMINATOR -- and it is UNAMBIGUOUS, evidenced in the code
(~/DELFIN_dev, Zweig work/2026-08-18-gate-family):

  _ring_pucker.generate:1524      label = "pucker " + "+".join(f"r{i}:{...}")
      is the ONLY place that produces "pucker r...".  Two consumers:

  A) converter_backend._append_ffree_ring_puckers:538
         results.append((_xyz(...), f"{base_label}-{_plab}"))
     -> the label carries the PREFIX of the FF-free frame  =>  contains "-pucker r"

  B) smiles_converter._emit_ring_puckers_rp:29963
         results.append((_px, _plabel))
     -> RAW, no prefix                                        =>  begins with "pucker r"

  C) smiles_converter._append_ring_puckers:29684 issues "conf-N" (organic pool)
     -> carries no "pucker" at all and cannot be counted here.

  D) _emit_chelate_pucker_variants -> "pucker-<number> <type>"   (old legacy emitter)
     _emit_nonmetal_ring_pucker_variants -> "pucker-global-*"/"pucker-*-r<n>-*"

CROSS-CHECK WITHOUT LABEL (house rule "ONE instrument without a second says nothing"):
The FF-free builder puts the METAL AT INDEX 0 BY CONSTRUCTION
(`_config_template_mol`: "metal at 0, then AddHs(ligand) blocks"); the legacy path
carries RDKit's own ordering.  Both classifications are held against each other.

READ ONLY.  No building, no eye, no writing into the archive.

   /opt/delfin311/bin/python harness/folding_path_share_ffree_vs_legacy.py [ARCHIVE] [POOL]
"""
from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import os
import re
import sys
from collections import Counter, defaultdict

ARCHIV = sys.argv[1] if len(sys.argv) > 1 else (
    _paper_path("MANTA2/results/archive_gkfam6kb_on", workspace=True))
POOL = sys.argv[2] if len(sys.argv) > 2 else (
    _paper_path("MANTA2/results/pool_6000.txt", workspace=True))

# Comment line of an archive xyz: "<REFCODE> frame<N> <LABEL>"
_KOPF = re.compile(r"^(\S+)\s+frame(\d+)\s*(.*)$")

# Polyhedron prefix of the FF-free label (converter_backend builds f"{geom_tag}-{k+1}"
# or f"{geom_tag}-chelate-{k+1}").  Second, folding-independent builder evidence.
# ⚠ THE LABEL LIST IS DRAWN FROM THE CODE, NOT TYPED.  The first draft had
# "TBPY-5" instead of "TBP-5" and thereby pushed 12 FF-free systems into the legacy
# bucket -- exactly the sort of silent misclassification this tool is meant to clear up.
try:
    import sys as _sys
    _sys.path.insert(0, _paper_path("DELFIN_dev"))
    from delfin.manta import converter_backend as _CB
    _TAGS = sorted({k.split()[0] for k in _CB._GEOM_TO_POLYA}, key=len, reverse=True)
except Exception:                                    # pragma: no cover
    _TAGS = ["OC-6", "SP-4", "SPY-5", "T-4", "TBP-5", "TPR-6", "L-2", "SP-3",
             "T-3", "PB-7", "SQAP-8", "TTP-9"]
# ⚠ SECOND CORRECTION: the FF-free label can prepend a STEREODESCRIPTOR
# (converter_backend.py:241-272 builds cis/trans/fac/mer/all-trans/<El>trans from the
# antipode structure of the polyhedron).  "trans-OC-6-1" is FF-free, not legacy -- the
# cross-check "metal at index 0" had flagged exactly these 131 systems.
_POLY = re.compile(r"^(?:[A-Za-z][A-Za-z-]{0,14}-)?(" +
                   "|".join(re.escape(t) for t in _TAGS) + r")[-\s]")

FORMEN = ("A_ffree_pucker_r", "B_legacy_pucker_r", "D_legacy_pucker_groesse",
          "D_legacy_pucker_global", "X_unbekannt_pucker")


def _falt_form(etikett: str):
    """Which EMITTER wrote this label?  See the module docstring."""
    if "pucker" not in etikett:
        return None
    if "-pucker r" in etikett:
        return "A_ffree_pucker_r"
    if etikett.startswith("pucker r"):
        return "B_legacy_pucker_r"
    if re.match(r"^pucker-\d+\s", etikett):
        return "D_legacy_pucker_groesse"
    if etikett.startswith("pucker-global") or re.match(r"^pucker-(chair|boat|twist)", etikett):
        return "D_legacy_pucker_global"
    return "X_unbekannt_pucker"


def _lies_archivdatei(pfad):
    """(first_label, n_frames, Counter(form), metal_at_index0) for ONE system."""
    formen = Counter()
    erstes = None
    n = 0
    metall0 = None
    try:
        with open(pfad, "r", errors="replace") as fh:
            zeilen = fh.read().splitlines()
    except Exception:
        return (None, 0, formen, None)
    i = 0
    while i < len(zeilen):
        s = zeilen[i].strip()
        if not s:
            i += 1
            continue
        try:
            k = int(s)
        except ValueError:
            i += 1
            continue
        kopf = zeilen[i + 1] if i + 1 < len(zeilen) else ""
        m = _KOPF.match(kopf.strip())
        etikett = m.group(3).strip() if m else kopf.strip()
        n += 1
        if erstes is None:
            erstes = etikett
            if i + 2 < len(zeilen):
                t = zeilen[i + 2].split()
                if t:
                    metall0 = t[0]
        f = _falt_form(etikett)
        if f:
            formen[f] += 1
        i += 2 + k
    return (erstes, n, formen, metall0)


def main() -> int:
    try:
        from delfin.manta import _elements as _EL
        _ist_metall = _EL.is_metal
    except Exception:
        _METALLE = set("Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Rb Sr Y Zr Nb "
                       "Mo Tc Ru Rh Pd Ag Cd In Sn Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho "
                       "Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Th U".split())

        def _ist_metall(sym):
            return sym in _METALLE

    pool_rc = set()
    try:
        for ln in open(POOL):
            ln = ln.strip()
            if ln and "|" in ln:
                pool_rc.add(ln.partition("|")[0])
    except Exception:
        pass

    dateien = sorted(f for f in os.listdir(ARCHIV) if f.endswith(".xyz"))
    N_POOL = len(pool_rc) or len(dateien)

    frames_gesamt = 0
    form_frames = Counter()
    form_systeme = defaultdict(set)
    bauer_von = {}
    metall0_von = {}
    erst_von = {}
    leer = 0

    for fn in dateien:
        rc = fn[:-4]
        erstes, n, formen, m0 = _lies_archivdatei(os.path.join(ARCHIV, fn))
        if not n:
            leer += 1
            continue
        frames_gesamt += n
        bauer_von[rc] = "FFFREI" if (erstes and _POLY.match(erstes)) else "LEGACY"
        metall0_von[rc] = bool(m0 and _ist_metall(m0))
        erst_von[rc] = erstes
        for f, c in formen.items():
            form_frames[f] += c
            form_systeme[f].add(rc)

    n_sys = len(bauer_von)
    print(f"ARCHIVE : {ARCHIV}")
    print(f"POOL     : {POOL}   ({N_POOL} systems = DENOMINATOR)")
    print(f"Files in the archive: {len(dateien)}   empty among them: {leer}   usable: {n_sys}")
    print(f"Frames total: {frames_gesamt}")
    print()

    print("=== FOLDING FRAMES BY EMITTER (label form) ===")
    print(f"{'Emitter':<26}{'Frames':>9}{'% Frames':>10}{'Systems':>10}{'% Pool':>9}")
    for f in FORMEN:
        nf, ns = form_frames[f], len(form_systeme[f])
        print(f"{f:<26}{nf:>9}{100.0*nf/max(1,frames_gesamt):>9.2f}%"
              f"{ns:>10}{100.0*ns/max(1,N_POOL):>8.2f}%")
    print()

    A = form_systeme["A_ffree_pucker_r"]
    B = form_systeme["B_legacy_pucker_r"]
    D = form_systeme["D_legacy_pucker_groesse"] | form_systeme["D_legacy_pucker_global"]
    print("=== OVERLAP OF THE TWO 'pucker r' EMITTERS ===")
    print(f"  only A (FF-free)         : {len(A - B):>6}")
    print(f"  only B (legacy raw)      : {len(B - A):>6}")
    print(f"  BOTH forms in one system : {len(A & B):>6}   "
          f"<- must be 0 when the FF-free return path short-circuits")
    print(f"  old legacy emitters D    : {len(D):>6}   of which also A: {len(A & D)}")
    print()

    ff = {r for r, b in bauer_von.items() if b == "FFFREI"}
    lg = {r for r, b in bauer_von.items() if b == "LEGACY"}
    print("=== WHO BUILT (first frame label carries a polyhedron code?) ===")
    print(f"  FF-free built  : {len(ff):>6}  ({100.0*len(ff)/max(1,N_POOL):.2f} % of {N_POOL})")
    print(f"  Legacy built   : {len(lg):>6}  ({100.0*len(lg)/max(1,N_POOL):.2f} % of {N_POOL})")
    print(f"  without archive file/empty: {N_POOL - n_sys:>6}")
    print()
    print("  -- CROSS-CHECK WITHOUT LABEL: metal at atom index 0? --")
    for name, menge in (("FF-frei", ff), ("Legacy", lg)):
        ja = sum(1 for r in menge if metall0_von.get(r))
        print(f"    {name:<8} metall0 yes={ja:<6} no={len(menge)-ja:<6}"
              f"  ({100.0*ja/max(1,len(menge)):.1f} % yes)")
    print("  -- the CONTRADICTION set written out: legacy label, but metal at 0 --")
    wid = Counter(re.sub(r"\d+", "N", (erst_von.get(r) or ""))[:40]
                  for r in lg if metall0_von.get(r))
    for lab, k in wid.most_common(10):
        print(f"     {k:>5}x  {lab}")
    print("  -- the most frequent LEGACY first labels (form control) --")
    for lab, k in Counter(re.sub(r"\d+", "N", (erst_von.get(r) or "")) [:40]
                          for r in lg).most_common(8):
        print(f"     {k:>5}x  {lab}")
    print()

    print("=== CROSS-CHECK  builder x folding emitter (denominator = usable systems) ===")
    zeilen = (("FF-frei gebaut", ff), ("Legacy gebaut", lg))
    for name, menge in zeilen:
        print(f"  {name:<16} n={len(menge):<6} "
              f"A={len(menge & A):<6} B={len(menge & B):<6} D={len(menge & D):<6} "
              f"without folding={len(menge - A - B - D):<6}")
    print()

    # Frame yield: how many folding frames does one affected system bring?
    print("=== FRAME YIELD PER AFFECTED SYSTEM ===")
    for f in ("A_ffree_pucker_r", "B_legacy_pucker_r"):
        ns = len(form_systeme[f])
        print(f"  {f:<26} {form_frames[f]}/{ns} = "
              f"{form_frames[f]/max(1,ns):.2f} frames per system")

    aus = _paper_path("MANTA2/harness/_faltung_pfadanteil_listen.txt", workspace=True)
    with open(aus, "w") as fh:
        for name, menge in (("A_ffree_pucker_r", A), ("B_legacy_pucker_r", B),
                            ("D_legacy_alt", D), ("bauer_FFFREI", ff),
                            ("bauer_LEGACY", lg)):
            fh.write(f"# {name}  n={len(menge)}\n")
            fh.writelines(f"{x}\n" for x in sorted(menge))
    print(f"\nSystem lists -> {aus}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
