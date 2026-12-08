#!/usr/bin/env python3
"""faltung_pfadanteil_ffree_gegen_legacy.py -- traegt die Faltung der FF-freie oder der Legacy-Pfad?

FRAGE (26.08.2026).  `_ring_pucker.generate` hat mehrere lebende Aufrufstellen.  Alle acht
heute gebauten Schalter (PUCKER_MC/SPACE/FULL/BUDGET/MMAX/TFD_LOCAL, DEDUP_FOLD_FP(_MC))
liegen auf dem FF-FREIEN Pfad.  Wenn der LEGACY-Pfad der groessere ist, ist die
Reichweitenschaetzung dieser Arbeit falsch.

DIE ETIKETTFORM IST DER DISKRIMINATOR -- und sie ist EINDEUTIG, belegt im Code
(~/DELFIN_dev, Zweig work/2026-08-18-gate-family):

  _ring_pucker.generate:1524      label = "pucker " + "+".join(f"r{i}:{...}")
      ist die EINZIGE Stelle, die "pucker r..." erzeugt.  Zwei Verbraucher:

  A) converter_backend._append_ffree_ring_puckers:538
         results.append((_xyz(...), f"{base_label}-{_plab}"))
     -> das Etikett traegt das PRAEFIX des FF-freien Frames  =>  enthaelt "-pucker r"

  B) smiles_converter._emit_ring_puckers_rp:29963
         results.append((_px, _plabel))
     -> ROH, ohne Praefix                                     =>  beginnt mit "pucker r"

  C) smiles_converter._append_ring_puckers:29684 vergibt "conf-N" (organischer Pool)
     -> traegt gar kein "pucker" und kann hier nicht mitzaehlen.

  D) _emit_chelate_pucker_variants -> "pucker-<zahl> <typ>"   (alter Legacy-Emitter)
     _emit_nonmetal_ring_pucker_variants -> "pucker-global-*"/"pucker-*-r<n>-*"

GEGENPROBE OHNE ETIKETT (Hausregel "EIN Instrument ohne zweites sagt nichts"):
Der FF-freie Bauer legt das METALL PER KONSTRUKTION auf Atomindex 0
(`_config_template_mol`: "metal at 0, then AddHs(ligand) blocks"); der Legacy-Pfad
traegt RDKits eigene Reihenfolge.  Beide Klassifikationen werden gegeneinander gehalten.

NUR LESEN.  Kein Bau, kein Auge, kein Schreiben ins Archiv.

    /opt/delfin311/bin/python harness/faltung_pfadanteil_ffree_gegen_legacy.py [ARCHIV] [POOL]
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

# Kommentarzeile einer Archiv-xyz: "<REFCODE> frame<N> <ETIKETT>"
_KOPF = re.compile(r"^(\S+)\s+frame(\d+)\s*(.*)$")

# Polyeder-Praefix des FF-freien Etiketts (converter_backend baut f"{geom_tag}-{k+1}"
# bzw. f"{geom_tag}-chelate-{k+1}").  Zweiter, faltungsunabhaengiger Bauer-Nachweis.
# ⚠ DIE MARKENLISTE WIRD AUS DEM CODE GEZOGEN, NICHT GETIPPT.  Erster Entwurf hatte
# "TBPY-5" statt "TBP-5" und schob dadurch 12 FF-freie Systeme in den Legacy-Eimer --
# genau die Sorte stiller Fehlklassifikation, die dieses Werkzeug aufklaeren soll.
try:
    import sys as _sys
    _sys.path.insert(0, _paper_path("DELFIN_dev"))
    from delfin.manta import converter_backend as _CB
    _TAGS = sorted({k.split()[0] for k in _CB._GEOM_TO_POLYA}, key=len, reverse=True)
except Exception:                                    # pragma: no cover
    _TAGS = ["OC-6", "SP-4", "SPY-5", "T-4", "TBP-5", "TPR-6", "L-2", "SP-3",
             "T-3", "PB-7", "SQAP-8", "TTP-9"]
# ⚠ ZWEITE KORREKTUR: das FF-freie Etikett kann einen STEREODESKRIPTOR voranstellen
# (converter_backend.py:241-272 baut cis/trans/fac/mer/all-trans/<El>trans aus der
# Antipodenstruktur des Polyeders).  "trans-OC-6-1" ist FF-frei, nicht Legacy -- die
# Gegenprobe "Metall auf Index 0" hatte genau diese 131 Systeme angezeigt.
_POLY = re.compile(r"^(?:[A-Za-z][A-Za-z-]{0,14}-)?(" +
                   "|".join(re.escape(t) for t in _TAGS) + r")[-\s]")

FORMEN = ("A_ffree_pucker_r", "B_legacy_pucker_r", "D_legacy_pucker_groesse",
          "D_legacy_pucker_global", "X_unbekannt_pucker")


def _falt_form(etikett: str):
    """Welcher EMITTER hat dieses Etikett geschrieben?  Siehe Modul-Docstring."""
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
    """(erstes_etikett, n_frames, Counter(form), metall_auf_index0) fuer EIN System."""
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
    print(f"ARCHIV : {ARCHIV}")
    print(f"POOL   : {POOL}   ({N_POOL} Systeme = NENNER)")
    print(f"Dateien im Archiv: {len(dateien)}   davon leer: {leer}   auswertbar: {n_sys}")
    print(f"Frames gesamt: {frames_gesamt}")
    print()

    print("=== FALTUNGSFRAMES NACH EMITTER (Etikettform) ===")
    print(f"{'Emitter':<26}{'Frames':>9}{'% Frames':>10}{'Systeme':>10}{'% Pool':>9}")
    for f in FORMEN:
        nf, ns = form_frames[f], len(form_systeme[f])
        print(f"{f:<26}{nf:>9}{100.0*nf/max(1,frames_gesamt):>9.2f}%"
              f"{ns:>10}{100.0*ns/max(1,N_POOL):>8.2f}%")
    print()

    A = form_systeme["A_ffree_pucker_r"]
    B = form_systeme["B_legacy_pucker_r"]
    D = form_systeme["D_legacy_pucker_groesse"] | form_systeme["D_legacy_pucker_global"]
    print("=== UEBERSCHNEIDUNG DER BEIDEN 'pucker r'-EMITTER ===")
    print(f"  nur A (FF-frei)          : {len(A - B):>6}")
    print(f"  nur B (Legacy roh)       : {len(B - A):>6}")
    print(f"  BEIDE Formen im System   : {len(A & B):>6}   "
          f"<- muss 0 sein, wenn der FF-freie Rueckgabepfad kurzschliesst")
    print(f"  alte Legacy-Emitter D    : {len(D):>6}   davon auch A: {len(A & D)}")
    print()

    ff = {r for r, b in bauer_von.items() if b == "FFFREI"}
    lg = {r for r, b in bauer_von.items() if b == "LEGACY"}
    print("=== WER HAT GEBAUT (erstes Frame-Etikett traegt Polyeder-Code?) ===")
    print(f"  FF-frei gebaut : {len(ff):>6}  ({100.0*len(ff)/max(1,N_POOL):.2f} % von {N_POOL})")
    print(f"  Legacy gebaut  : {len(lg):>6}  ({100.0*len(lg)/max(1,N_POOL):.2f} % von {N_POOL})")
    print(f"  ohne Archivdatei/leer: {N_POOL - n_sys:>6}")
    print()
    print("  -- GEGENPROBE OHNE ETIKETT: Metall auf Atomindex 0? --")
    for name, menge in (("FF-frei", ff), ("Legacy", lg)):
        ja = sum(1 for r in menge if metall0_von.get(r))
        print(f"    {name:<8} metall0 ja={ja:<6} nein={len(menge)-ja:<6}"
              f"  ({100.0*ja/max(1,len(menge)):.1f} % ja)")
    print("  -- die WIDERSPRUCHSMENGE ausgeschrieben: Legacy-Etikett, aber Metall auf 0 --")
    wid = Counter(re.sub(r"\d+", "N", (erst_von.get(r) or ""))[:40]
                  for r in lg if metall0_von.get(r))
    for lab, k in wid.most_common(10):
        print(f"     {k:>5}x  {lab}")
    print("  -- die haeufigsten LEGACY-Erstetiketten (Formkontrolle) --")
    for lab, k in Counter(re.sub(r"\d+", "N", (erst_von.get(r) or "")) [:40]
                          for r in lg).most_common(8):
        print(f"     {k:>5}x  {lab}")
    print()

    print("=== KREUZPROBE  Bauer x Faltungsemitter (Nenner = auswertbare Systeme) ===")
    zeilen = (("FF-frei gebaut", ff), ("Legacy gebaut", lg))
    for name, menge in zeilen:
        print(f"  {name:<16} n={len(menge):<6} "
              f"A={len(menge & A):<6} B={len(menge & B):<6} D={len(menge & D):<6} "
              f"ohne Faltung={len(menge - A - B - D):<6}")
    print()

    # Frame-Ertrag: wieviele Faltungsframes bringt ein betroffenes System?
    print("=== FRAME-ERTRAG JE BETROFFENEM SYSTEM ===")
    for f in ("A_ffree_pucker_r", "B_legacy_pucker_r"):
        ns = len(form_systeme[f])
        print(f"  {f:<26} {form_frames[f]}/{ns} = "
              f"{form_frames[f]/max(1,ns):.2f} Frames je System")

    aus = _paper_path("MANTA2/harness/_faltung_pfadanteil_listen.txt", workspace=True)
    with open(aus, "w") as fh:
        for name, menge in (("A_ffree_pucker_r", A), ("B_legacy_pucker_r", B),
                            ("D_legacy_alt", D), ("bauer_FFFREI", ff),
                            ("bauer_LEGACY", lg)):
            fh.write(f"# {name}  n={len(menge)}\n")
            fh.writelines(f"{x}\n" for x in sorted(menge))
    print(f"\nSystemlisten -> {aus}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
