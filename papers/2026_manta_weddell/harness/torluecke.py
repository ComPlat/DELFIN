"""WARUM VERFEHLT DAS PAARTOR 163 VON 194 SCHADENSSYSTEMEN?

Gemessen 03.09.2026: `DELFIN_FFFREE_INTERLIG_PAIR_GATE` feuert bedingt auf
steigendem `broken_frac` in 31 von 194 Systemen (16,0 %) gegen 1,9 % sonst --
richtig gerichtet, aber 163 bleiben unangetastet.  Diese Datei rechnet das
Torkriterium PAAR FUER PAAR nach und sagt, WELCHES Loch die 163 durchlaesst.

DAS KRITERIUM (converter_backend.py:1014-1035, woertlich):

    if syms[i] == "H" or _is_metal(syms[i]):        continue   # (1) H und Metall
    if d_new < 1.30 * _ideal_bond(si, sj):          continue   # (2) "gebunden"
    tgt = 0.65 * (vdw_i + vdw_j)
    if d_new >= tgt:                                continue   # (3) Schwelle
    if d_base >= tgt:                               return True

Daraus folgen drei Loecher, und sie sind VOR der Messung benennbar:

    A  d_new < 1.30*ideal        -> als BINDUNG abgetan.  Das trifft die
                                    SCHWERSTEN Kollisionen: zwei Schweratome,
                                    die auf Bindungsabstand zusammenfallen,
                                    sehen fuer ein graphfreies Kriterium wie
                                    eine Bindung aus.
    B  1.30*ideal <= d < 0.65*vdw -> hier MUESSTE das Tor feuern.
    C  0.65*vdw <= d < 0.70*vdw  -> SCHWELLENLUECKE.  Das Tor spiegelt
                                    `metric_inter_ligand_clash.py:26` (0,65),
                                    aber `full_verdict.py:1732` nennt diese
                                    Datei eine DUBLETTE des verdrahteten
                                    `find_inter_ligand_clash`, und verdrahtet
                                    ist laut `full_verdict.py:1531` 0,70.
    H  dasselbe mit Wasserstoff  -> vom Tor per (1) nie geurteilt, waehrend die
                                    vdW-Tabelle des Auges H mit 1,20 fuehrt.

⚠️ Fuer manche Elementpaare ist Fenster B LEER, weil 1.30*ideal >= 0.65*vdw.
   Dort kann das Tor GRUNDSAETZLICH nicht feuern, egal wie eng es wird.  Die
   Tabelle dazu wird mitgedruckt -- sie ist reine Arithmetik und braucht keine
   Stichprobe.

ℹ️ Gerechnet wird mit den Funktionen DES TORES (`_ideal_bond`, `_is_metal`,
   `_il_vdw` aus dem Baum des Laufs), nicht mit nachgebauten.  Frames kommen
   ueber `parse_multiframe_xyz`; die Zuordnung angehaengt -> Basis steht im
   Frame-ETIKETT (`...-reembed3` stammt von `...`), sie wird nicht geraten.

    python3 harness/torluecke.py bbre6k pairgate6k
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

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flagisolation import R, _arm, _netto  # noqa: E402

sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
from find_isomer_coverage import parse_multiframe_xyz  # noqa: E402

# Der Baum DES LAUFS -- aus der Warteschlangenzeile belegt, nicht die Vorgabe.
_TREE = _paper_path("DELFIN_dev")
sys.path.insert(0, _TREE)
import delfin.manta._bond_decollapse as _bd            # noqa: E402
from delfin.manta.converter_backend import (           # noqa: E402
    _IL_CLASH_FACTOR, _il_vdw)

AUGE_FAKTOR = 0.70      # full_verdict.py:1531, der VERDRAHTETE Detektor
GEBUNDEN = 1.30         # converter_backend.py:1017


def _fenster_tabelle():
    """Fuer welche Elementpaare ist das Verwerfensfenster des Tores leer?"""
    el = ["C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B", "Si", "Se"]
    print("=== DAS FENSTER DES TORES JE ELEMENTPAAR (reine Arithmetik) ===")
    print("%-7s %8s %8s %8s   %s" % ("Paar", "1.30*id", "0.65vdW", "0.70vdW",
                                     "Torfenster"))
    leer = []
    for a in range(len(el)):
        for b in range(a, len(el)):
            si, sj = el[a], el[b]
            unten = GEBUNDEN * _bd._ideal_bond(si, sj)
            tor = _IL_CLASH_FACTOR * (_il_vdw(si) + _il_vdw(sj))
            auge = AUGE_FAKTOR * (_il_vdw(si) + _il_vdw(sj))
            if unten >= tor:
                leer.append("%s-%s" % (si, sj))
            if (si, sj) in [("C", "C"), ("C", "N"), ("C", "O"), ("S", "S"),
                            ("C", "S"), ("N", "O"), ("I", "I"), ("C", "Br")]:
                print("%-7s %8.2f %8.2f %8.2f   %s"
                      % ("%s-%s" % (si, sj), unten, tor, auge,
                         "LEER" if unten >= tor else "%.2f A breit" % (tor - unten)))
    print("\nFenster LEER (Tor kann NIE feuern) fuer %d von %d Elementpaaren:"
          % (len(leer), len(el) * (len(el) + 1) // 2))
    print("   " + "  ".join(leer))
    print()


def _matrizen(syms):
    n = len(syms)
    ist_h = np.array([s == "H" for s in syms])
    ist_m = np.array([_bd._is_metal(s) for s in syms])
    v = np.array([_il_vdw(s) for s in syms], dtype=float)
    VDW = v[:, None] + v[None, :]
    ID = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            ID[i, j] = ID[j, i] = _bd._ideal_bond(syms[i], syms[j])
    return ist_h, ist_m, VDW, ID


def _klassen_eines_frames(P, B, ist_h, ist_m, VDW, ID):
    """Welche Loecher lassen in DIESEM Frame eine neue Enge durch?"""
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    DB = np.linalg.norm(B[:, None, :] - B[None, :, :], axis=-1)
    oben = np.triu(np.ones_like(D, dtype=bool), 1)
    kein_m = ~(ist_m[:, None] | ist_m[None, :])
    kein_h = ~(ist_h[:, None] | ist_h[None, :])

    # NEUE Enge im Sinne des AUGES: jetzt unter 0,70 vdW, vorher darueber.
    neu_eng = (D < AUGE_FAKTOR * VDW) & (DB >= AUGE_FAKTOR * VDW) & oben & kein_m
    if not neu_eng.any():
        return set()
    aus = set()
    tor_tgt = _IL_CLASH_FACTOR * VDW
    # H-Paare: vom Tor per Konstruktion nie beurteilt.
    if (neu_eng & ~kein_h).any():
        aus.add("H")
    s = neu_eng & kein_h
    if s.any():
        if (s & (D < GEBUNDEN * ID)).any():
            aus.add("A")                       # als Bindung abgetan
        if (s & (D >= GEBUNDEN * ID) & (D < tor_tgt)).any():
            aus.add("B")                       # Tor muesste feuern
        if (s & (D >= tor_tgt)).any():
            aus.add("C")                       # Schwellenluecke 0,65..0,70
    return aus


def _system_klassen(pfad_off, pfad_on):
    """Loecher ueber alle ANGEHAENGTEN Frames eines Systems."""
    basis, neu = {}, []
    for kopf, at in parse_multiframe_xyz(pfad_off):
        basis[kopf.split()[-1] if kopf.split() else ""] = at
    for kopf, at in parse_multiframe_xyz(pfad_on):
        lab = kopf.split()[-1] if kopf.split() else ""
        if lab not in basis:
            neu.append((lab, at))
    if not neu:
        return set(), 0
    aus, n_ohne_basis = set(), 0
    for lab, at in neu:
        # Etikett `X-reembedN` stammt von `X`.  Kein Raten: ist der Stamm nicht
        # im off-Arm, wird das Frame NICHT gewertet und gezaehlt.
        stamm = lab.rsplit("-reembed", 1)[0] if "-reembed" in lab else None
        if stamm is None or stamm not in basis:
            n_ohne_basis += 1
            continue
        b = basis[stamm]
        if len(b) != len(at):
            n_ohne_basis += 1
            continue
        syms = [a[0] for a in at]
        P = np.array([[a[1], a[2], a[3]] for a in at], dtype=float)
        B = np.array([[a[1], a[2], a[3]] for a in b], dtype=float)
        ist_h, ist_m, VDW, ID = _matrizen(syms)
        aus |= _klassen_eines_frames(P, B, ist_h, ist_m, VDW, ID)
    return aus, n_ohne_basis


if __name__ == "__main__":
    la, lb = sys.argv[1], sys.argv[2]
    _fenster_tabelle()

    Z = {}
    for arm in ("off", "on"):
        p = R / ("rows_%s_%s.json" % (la, arm))
        Z[arm] = {r["refcode"]: r for r in json.loads(p.read_text())
                  if r.get("refcode")}
    schaden = set()
    for rc in set(Z["off"]) & set(Z["on"]):
        a, b = Z["off"][rc].get("broken_frac"), Z["on"][rc].get("broken_frac")
        if a is not None and b is not None and float(b) > float(a) + 1e-9:
            schaden.add(rc)
    print("Schadenssysteme (broken_frac steigt) laut %s-Zeilen: %d" % (la, len(schaden)))

    kl = _netto(la, lb, nur=schaden)
    tor = {z[0]: k for k, v in kl.items() for z in v}
    feuert = {rc for rc, k in tor.items()
              if k in ("Vollkassierung", "selektive Heilung")}
    still = {rc for rc, k in tor.items() if k == "Tor still"}
    print("\nim Teilbau klassifiziert: %d   davon feuert %d, still %d"
          % (len(tor), len(feuert), len(still)))

    Aoff, Aon = _arm(la, "off"), _arm(la, "on")
    stat, ohne = {"feuert": Counter(), "still": Counter()}, 0
    n_ok = {"feuert": 0, "still": 0}
    for name, menge in (("feuert", feuert), ("still", still)):
        for rc in sorted(menge):
            if rc not in Aoff or rc not in Aon:
                continue
            try:
                aus, nb = _system_klassen(Aoff[rc], Aon[rc])
            except Exception:
                continue
            ohne += nb
            n_ok[name] += 1
            if not aus:
                stat[name]["(keine neue Enge messbar)"] += 1
            for k in aus:
                stat[name][k] += 1

    print("\n=== WELCHES LOCH LAESST DIE NEUE ENGE DURCH ===")
    print("%-34s %14s %14s" % ("Loch", "Tor feuert", "Tor still"))
    schl = {"A": "A  als BINDUNG abgetan (d<1.30*ideal)",
            "B": "B  Tor muesste feuern",
            "C": "C  Schwellenluecke 0.65..0.70",
            "H": "H  Wasserstoff, Tor urteilt nie",
            "(keine neue Enge messbar)": "(keine neue Enge messbar)"}
    for k in ("A", "B", "C", "H", "(keine neue Enge messbar)"):
        f, s = stat["feuert"][k], stat["still"][k]
        print("%-34s %6d (%4.1f %%) %6d (%4.1f %%)"
              % (schl[k], f, 100.0 * f / max(1, n_ok["feuert"]),
                 s, 100.0 * s / max(1, n_ok["still"])))
    print("\ngewertete Systeme: feuert %d, still %d   "
          "angehaengte Frames ohne zuordenbare Basis: %d"
          % (n_ok["feuert"], n_ok["still"], ohne))
    # ⚠️ H IST KEIN TORLOCH gegenueber `intclash_pair`: der verdrahtete Detektor
    #    schliesst Wasserstoff SELBST aus (find_inter_ligand_clash.py:296,
    #    `heavy_idx = [i for i ... if syms[i] != "H"]`).  H-Kontakte urteilt eine
    #    ANDERE Achse (`xh_collision`, `core_hhclash`), die dieses Tor nie
    #    erreichen wollte.  Die H-Zeile oben zaehlt, sie erklaert nichts.
    print("\n=== UEBERSCHNEIDEN SICH DIE ZWEI ECHTEN LOECHER? (nur Schweratome) ===")
    print("Davon haengt ab, ob die Fixes ADDITIV sind oder denselben Systemen gelten.")
    komb = Counter()
    for rc in sorted(still):
        if rc not in Aoff or rc not in Aon:
            continue
        try:
            aus, _ = _system_klassen(Aoff[rc], Aon[rc])
        except Exception:
            continue
        s = tuple(sorted(aus & {"A", "C"}))
        komb[s or ("keins",)] += 1
    for k, v in komb.most_common():
        name = {("A", "C"): "A UND C (beide Loecher)",
                ("A",): "nur A  (als Bindung abgetan)",
                ("C",): "nur C  (Schwellenluecke 0.65..0.70)",
                ("keins",): "keins von beiden -- andere Achse"}[k]
        print("  %-42s %4d von %d (%4.1f %%)"
              % (name, v, len(still), 100.0 * v / max(1, len(still))))
