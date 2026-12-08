#!/usr/bin/env python
"""Haelt die Achsenerkennung des BAUERS gegen die des AUGES -- auf denselben Frames.

WARUM (23.08.2026, gemessen): `atrop10k` haengte in acht `wrong_sign`-Faellen je ein Frame
an, und `atropisomer_sign_missing` blieb in allen acht bei 1.  Bei TMC189759 erzeugte der
angehaengte Frame einen NEUEN Signatur-Eimer, statt den bestehenden zu fuellen.  Vier
Divergenzen sind im Quelltext sichtbar; welche davon WIRKLICH beisst, sagt nur diese
Messung:

  (1) Verdrillungsband   Bauer 10-80 Grad   gegen   Auge 20-88 Grad
  (2) Elementzahl        `_ATROP_Z` (16 Elemente, unbekannt -> 0)
                         gegen `_znum` = `_Z` (16 andere) mit Kovalenzradius-Rueckfall
  (3) Ringwahl           kleinster BFS-Ring <= 8   gegen   aromatische/konjugierte Ringe
  (4) Achsenbedingung    planar-sp2 / mesomeres Amid
                         gegen sp2-Zentrum + Doppelbindungs-Schulter + Laengenmarge

Ein Frame zu viel kostet wenig, ein FEHLENDES kostet die ganze Achse -- aber ein Frame im
FALSCHEN Eimer kostet genauso viel wie ein fehlendes.  Darum wird hier nicht die Zahl der
Achsen verglichen, sondern die SIGNATUR: nur wenn beide dieselbe fuehren, fuellt eine
Spiegelung des Bauers den Eimer, den das Auge liest.

Kein Bau, keine Aenderung -- reine Lesemessung auf vorhandenen Archiven.
(Der Frameleser ist bewusst der des AUGES, nicht der eigene aus `spiegel_isometrie.py`:
dort werden Koordinaten gegen Koordinaten gehalten, hier zwei Achsenerkenner gegeneinander
-- eine Abweichung darf nicht vom Parser kommen koennen.)

    python atrop_schluessel_vergleich.py <archiv-verzeichnis> [--max N] [--zeige N]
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
import sys
from collections import Counter

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_MANTA2 = os.path.dirname(_HERE)

# 🔴 DER BAUER MUSS ZUERST GELADEN WERDEN -- REIHENFOLGE IST HIER KEINE STILFRAGE (23.08.2026).
# Mehrere Augendetektoren schieben `~/ComPlat/DELFIN` -- den OEFFENTLICHEN
# Stand -- mit `sys.path.insert(0, ...)` an den ANFANG des Suchpfads (`metric_stereo`,
# `metric_h_axis`, `metric_ring_conformation`, `metric_md_direction`,
# `find_isomer_completeness`, ...).  Wer das Auge zuerst importiert, hat `delfin` danach
# bereits an das oeffentliche Verzeichnis gebunden -- und ein spaeteres `sys.path`-Ruecken
# hilft nicht mehr, weil Untermodule ueber `delfin.__path__` aufgeloest werden.
# Beim ersten Lauf nach der Umstellung meldete dieses Werkzeug darum ZEICHENGLEICH dieselben
# Zahlen wie davor -- 112 Achsen, 103 von 103 verschieden.  **Eine Aenderung ohne Wirkung und
# eine Messung am falschen Stand sehen von aussen identisch aus.**
# (Der BAUWEG ist davon nicht betroffen: `results/_one.py` setzt den Anker als erstes und
# importiert `delfin`, bevor irgendein Augenmodul geladen wird.)
_DEV = _paper_path("DELFIN_dev")
sys.path.insert(0, _DEV)

from delfin.manta import _atropisomer_enum as BAU                 # noqa: E402
from delfin.manta._coord_angle_corrector import (                 # noqa: E402
    _build_geometric_adjacency,
)

if not os.path.abspath(BAU.__file__).startswith(_DEV + os.sep):
    raise SystemExit(
        f"ABBRUCH: `_atropisomer_enum` kam aus {BAU.__file__}, erwartet {_DEV}.\n"
        f"         Der Vergleich haette den falschen Stand gemessen und 'keine Wirkung'\n"
        f"         gemeldet.  sys.path[0:4] = {sys.path[0:4]}")

sys.path.insert(0, os.path.join(_MANTA2, "weddell", "detectors"))
sys.path.insert(0, os.path.join(_MANTA2, "weddell"))

import atropisomer_sign as EYE                                    # noqa: E402


def _bau_axes(syms, P):
    nbrs, _bd = _build_geometric_adjacency(list(syms), np.asarray(P, float))
    return BAU._atrop_find_axes(list(syms), np.asarray(P, float), nbrs)


def _eye_axes(syms, P):
    return EYE._axes(list(syms), np.asarray(P, float))


def vergleiche(path):
    """Ein System -> Zaehler.  Verglichen wird je BINDUNG (i,j), denn nur dort ist
    ueberhaupt entscheidbar, ob beide Seiten dasselbe meinen."""
    c = Counter()
    frames = EYE._read_frames(path)
    if not frames:
        c["system_ohne_frames"] += 1
        return c, []
    beispiele = []
    for fi, (syms, P) in enumerate(frames):
        try:
            ba = {(a["i"], a["j"]): a for a in _bau_axes(syms, P)}
            ea = {(a["atoms"][0], a["atoms"][1]): a for a in _eye_axes(syms, P)}
        except Exception as exc:
            c["frame_fehler"] += 1
            c["frame_fehler_" + type(exc).__name__] += 1
            continue
        c["frames"] += 1
        c["achsen_bauer"] += len(ba)
        c["achsen_auge"] += len(ea)
        nur_bau = set(ba) - set(ea)
        nur_auge = set(ea) - set(ba)
        c["bindung_nur_bauer"] += len(nur_bau)
        c["bindung_nur_auge"] += len(nur_auge)
        # WARUM sieht das Auge eine Bindung, die der Bauer nicht sieht?  Das Band ist die
        # einzige Ursache, die sich hier ohne Nachbau pruefen laesst -- alles andere faellt
        # in einen ehrlichen Sammeltopf, statt eine Ursache zu behaupten.
        for k in nur_auge:
            fold = ea[k]["twist"]
            if fold > BAU._ATROP_TWIST_MAX_DEG:
                c["nur_auge_ueber_bauerband"] += 1
            elif fold < BAU._ATROP_TWIST_MIN_DEG:
                c["nur_auge_unter_bauerband"] += 1
            else:
                c["nur_auge_im_band_also_andere_ursache"] += 1
        for k in nur_bau:
            fold = ba[k]["fold"]
            if fold < EYE._SIGN_MIN_TWIST:
                c["nur_bauer_unter_augenband"] += 1
            elif fold > EYE._SIGN_MAX_TWIST:
                c["nur_bauer_ueber_augenband"] += 1
            else:
                c["nur_bauer_im_band_also_andere_ursache"] += 1
        for k in set(ba) & set(ea):
            c["bindung_beide"] += 1
            b, e = ba[k], ea[k]
            sig_gleich = b["sig"] == e["axis_sig"]
            c["sig_gleich" if sig_gleich else "SIG_VERSCHIEDEN"] += 1
            if abs(b["fold"] - e["twist"]) > 0.6:
                c["FOLD_VERSCHIEDEN"] += 1
            # Vorzeichen: nur wenn BEIDE dieselbe Hochrangflanke als Bezug waehlen, bedeutet
            # "Vorzeichen kippen" auf beiden Seiten dasselbe.
            b_sign = 1 if b["sign"] == "P" else -1
            if e["reliable"] and b_sign != e["sign"]:
                c["VORZEICHEN_VERSCHIEDEN"] += 1
            if not sig_gleich and len(beispiele) < 6:
                beispiele.append({
                    "datei": os.path.basename(path), "frame": fi, "bindung": k,
                    "achse": e["axis"], "fold_bau": round(b["fold"], 1),
                    "fold_auge": e["twist"],
                    "sig_bau": repr(b["sig"])[:160], "sig_auge": repr(e["axis_sig"])[:160],
                })
    return c, beispiele


def main() -> int:
    args = sys.argv[1:]
    if not args:
        print(__doc__)
        return 1
    d = args[0]
    nmax = 400
    nzeig = 4
    if "--max" in args:
        nmax = int(args[args.index("--max") + 1])
    if "--zeige" in args:
        nzeig = int(args[args.index("--zeige") + 1])
    dateien = sorted(f for f in os.listdir(d) if f.endswith(".xyz"))[:nmax]
    total = Counter()
    alle_beispiele = []
    for k, f in enumerate(dateien):
        c, bsp = vergleiche(os.path.join(d, f))
        total.update(c)
        alle_beispiele.extend(bsp)
        if (k + 1) % 50 == 0:
            print(f"  ... {k + 1}/{len(dateien)}", flush=True)
    print(f"\n=== {d}  ({len(dateien)} Systeme) ===")
    for key in ("frames", "achsen_bauer", "achsen_auge", "bindung_beide",
                "bindung_nur_bauer", "bindung_nur_auge",
                "nur_auge_ueber_bauerband", "nur_auge_unter_bauerband",
                "nur_auge_im_band_also_andere_ursache",
                "nur_bauer_unter_augenband", "nur_bauer_ueber_augenband",
                "nur_bauer_im_band_also_andere_ursache",
                "sig_gleich", "SIG_VERSCHIEDEN", "FOLD_VERSCHIEDEN",
                "VORZEICHEN_VERSCHIEDEN", "frame_fehler", "system_ohne_frames"):
        if key in total:
            print(f"  {key:<42} {total[key]}")
    for key in sorted(total):
        if key.startswith("frame_fehler_"):
            print(f"  {key:<42} {total[key]}")
    if total.get("bindung_beide"):
        q = total.get("SIG_VERSCHIEDEN", 0) / total["bindung_beide"] * 100.0
        print(f"\n  ANTEIL VERSCHIEDENER SIGNATUR AUF GEMEINSAMEN BINDUNGEN: {q:.1f} %")
    print()
    for b in alle_beispiele[:nzeig]:
        print(f"  [{b['datei']} frame{b['frame']}] {b['achse']}  "
              f"fold Bauer {b['fold_bau']} / Auge {b['fold_auge']}")
        print(f"      sig Bauer: {b['sig_bau']}")
        print(f"      sig Auge : {b['sig_auge']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
