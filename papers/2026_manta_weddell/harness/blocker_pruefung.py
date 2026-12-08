#!/usr/bin/env python
"""Ist der Blocker BERECHTIGT?  Jedes blockierende System einzeln nachrechnen.

WOZU (25.08.2026, User).  `sp3veto6k` verbessert 269 Systeme spuerbar -- harte
Frames 80,4 % -> 74,4 %, also -6,14 pp -- und scheitert an 28 Systemen, das sind
0,48 % der Stichprobe.  Das Tor ist ABSOLUT (`len(...) == 0`): ein Term mit Wert 1
blockiert genauso hart wie einer mit Wert 500.

Die Frage ist damit nicht "wie viele Blocker", sondern: **ist an diesen 28 Systemen
wirklich etwas schlechter geworden?**  Ein Blocker, der auf Rauschen, auf einem
Zeitlimit oder auf einer Maximum-Ablesung ueber ein zusaetzlich ANGEHAENGTES Frame
steht, ist kein Schaden -- er ist ein Messartefakt.

WIE HIER GEURTEILT WIRD, und was das Werkzeug NICHT kann:
  * Es liest die Augenzeilen BEIDER Arme und stellt je System die Felder gegenueber,
    auf denen der Term steht.  Das ist die Zahl, an der das Tor entschieden hat.
  * Es urteilt NICHT ueber Chemie.  Es sagt, ob die Verschlechterung GROSS oder
    KLEIN ist, ob sie mit einer Framezahl-Aenderung einhergeht (dann kann es ein
    ANGEHAENGTES Frame sein, kein verschlechtertes) und ob der Kandidat trotzdem
    mehr Kristallmerkmale enthaelt.
  * Wo es "verdaechtig" sagt, gehoert der Fall ins Auge des Menschen --
    `bash ANSCHAUEN/<lauf>/anschauen.sh <RID>`.

⚠ KEIN NACHBAU DER TERME.  Gelesen werden dieselben Felder, aus denen `loop.py` die
Listen baut.  Ein nachgerechneter Term waere meine Meinung, nicht das Urteil.

    python blocker_pruefung.py <label>            (erwartet rows_<label>_off/on.json
                                                   und verdict_<label>.json)
"""
from __future__ import annotations

import json
import os
import sys

_R = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")

# Term -> die Augenfelder, auf denen er steht.  Quelle: loop.py, dieselben Namen.
_BP_FELD = {
    "root_defects_increased":  ["n_root_defects", "n_root_defects_best"],
    "torn_ligand_regressed":   ["n_torn_ligand_frames", "torn_ligand_worst_sev"],
    "smiles_ccdc_regressed":   ["smiles_ccdc_bv_sev", "smiles_ccdc_realized"],
    "pyramid_frame_regressed": ["n_frames_pyramid_over", "pyramid_over_max"],
    "ccdc_backbone_lost":      ["ccdc_backbone_frac"],
    "broken_regressed":        ["n_broken_frames"],
    "hard_frames_regressed":   ["n_hard_frames"],
    "tier2_regressed":         ["quality_agg"],
    "poly_lost":               ["poly_match"],
    "poly_type_lost":          ["poly_type_match"],
    "poly_cshm_regressed":     ["poly_cshm_vs_ccdc"],
    "hapto_modes_lost":        ["hapto_modes_realized"],
    "ccdc_biaryl_lost":        ["ccdc_biaryl_realized"],
    "ccdc_atropisomer_lost":   ["ccdc_atropisomer_realized"],
    "build_lost":              [],          # gebaut / nicht gebaut -- Sonderfall
    "capability_lost":         ["best_valid"],
}

# Merkmale des Kristalls: enthaelt der Kandidat MEHR davon als die Grundlinie?
_BP_ZIEL = ["ccdc_isomer_realized", "ccdc_pucker_realized", "ccdc_arrangement_realized",
            "stereo_config_realized", "ccdc_pyramid_realized"]


def _bp_lade(pfad):
    with open(pfad) as fh:
        d = json.load(fh)
    return {r.get("refcode"): r for r in d if isinstance(r, dict) and r.get("refcode")}


def _bp_rc(x):
    """Manche `_refs`-Listen tragen Woerterbuecher statt Kennungen."""
    if isinstance(x, dict):
        return x.get("rc") or x.get("refcode") or ""
    return x if isinstance(x, str) else ""


def _bp_ziel_bilanz(b, c):
    """Wieviele Kristallmerkmale gewinnt / verliert dieses System?"""
    g = v = 0
    for f in _BP_ZIEL:
        bb, cc = b.get(f), c.get(f)
        if bb is not True and cc is True:
            g += 1
        elif bb is True and cc is not True:
            v += 1
    return g, v


def main() -> int:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        print(__doc__)
        return 1
    lbl = args[0]
    try:
        B = _bp_lade(os.path.join(_R, f"rows_{lbl}_off.json"))
        C = _bp_lade(os.path.join(_R, f"rows_{lbl}_on.json"))
        with open(os.path.join(_R, f"verdict_{lbl}.json")) as fh:
            V = json.load(fh)
    except Exception as exc:
        print(f"ABBRUCH: {exc}")
        return 1

    nw = V.get("never_worse") or {}
    blocked = (V.get("landing_gate") or {}).get("blocked_by") or []
    terme = sorted({t.split("[")[0] for t in blocked})

    print(f"\n=== {lbl}: jedes blockierende System einzeln ===")
    print(f"  Stichprobe {(V.get('landing_gate') or {}).get('sample', {}).get('n_compared')}"
          f"  betroffen {(V.get('landing_gate') or {}).get('sample', {}).get('n_affected')}"
          f"  harte Frames delta {(V.get('landing_gate') or {}).get('hard_frame_frac_delta')}")

    urteil = {"ECHT": [], "ARTEFAKT": [], "ZENSUR": [], "UNKLAR": []}
    gesehen = {}

    for t in terme:
        refs = nw.get(t + "_refs")
        if not isinstance(refs, list) or not refs:
            continue
        print(f"\n── {t}  (Wert {nw.get(t, '?')}) ──")
        for x in refs:
            rc = _bp_rc(x)
            if not rc:
                continue
            b, c = B.get(rc, {}), C.get(rc, {})
            nfb, nfc = b.get("n_frames"), c.get("n_frames")
            dF = (nfc - nfb) if isinstance(nfb, int) and isinstance(nfc, int) else None
            g, v = _bp_ziel_bilanz(b, c)

            # ---- Sonderfall build_lost: gebaut oder nicht ------------------------
            if t == "build_lost":
                marke = "ZENSUR?"
                note = ("im OFF-Arm gebaut, im ON-Arm nicht -- ohne Zeitlimit-Vermerk "
                        "im Log ist das ein echter Faehigkeitsverlust")
                print(f"  {rc:<11} {marke:<9} Frames {nfb} -> {nfc}   {note}")
                urteil["ZENSUR"].append((rc, t))
                gesehen[rc] = 1
                continue

            werte = []
            for f in _BP_FELD.get(t, []):
                vb, vc = b.get(f), c.get(f)
                if vb is None and vc is None:
                    continue
                werte.append(f"{f} {vb}->{vc}")

            # ---- Urteil ---------------------------------------------------------
            if dF is not None and dF > 0 and t in ("broken_regressed", "hard_frames_regressed",
                                                   "root_defects_increased",
                                                   "pyramid_frame_regressed",
                                                   "torn_ligand_regressed"):
                marke, k = "ARTEFAKT?", "ARTEFAKT"
                note = (f"+{dF} Frames ANGEHAENGT -- ein Maximum-Ableser sieht das neue "
                        f"Frame und meldet 'schlechter', obwohl kein altes beruehrt wurde")
            elif g > v:
                marke, k = "ARTEFAKT?", "ARTEFAKT"
                note = f"gewinnt {g} Kristallmerkmal(e), verliert {v} -- netto NAEHER am Kristall"
            elif not werte:
                marke, k = "UNKLAR", "UNKLAR"
                note = "kein Feld in den Augenzeilen -- von Hand ansehen"
            else:
                marke, k = "ECHT", "ECHT"
                note = "kein neues Frame, kein Zielgewinn -- die Verschlechterung steht"
            urteil[k].append((rc, t))
            gesehen[rc] = 1
            f_txt = f"Frames {nfb}->{nfc}" + (f" ({dF:+d})" if dF is not None else "")
            print(f"  {rc:<11} {marke:<9} {f_txt:<22} {'; '.join(werte)[:70]}")
            print(f"              {note}")

    print(f"\n=== BILANZ ueber {len(gesehen)} verschiedene Systeme ===")
    for k in ("ECHT", "ARTEFAKT", "ZENSUR", "UNKLAR"):
        rcs = sorted({r for r, _ in urteil[k]})
        print(f"  {k:<9} {len(urteil[k]):>3} Befunde auf {len(rcs):>3} Systemen"
              f"   {', '.join(rcs[:10])}")
    print("\n  ⚠ 'ARTEFAKT?' ist ein VERDACHT, kein Freispruch.  Die Regel dahinter:")
    print("    ein Term, der ein MAXIMUM ueber alle Frames liest, meldet jedes ZUSAETZLICHE")
    print("    Frame als Verschlechterung -- auch wenn kein bestehendes angefasst wurde.")
    print("    Genau dagegen rechnen `broken_regressed` und `hard_frames_regressed` die")
    print("    angehaengten Frames heraus (loop.py:1830-1832); die uebrigen tun es NICHT.")
    print("    Jeder Verdacht gehoert vor das menschliche Auge:")
    print(f"      bash ANSCHAUEN/{lbl}/anschauen.sh <RID>")
    return 0


if __name__ == "__main__":
    sys.exit(main())
