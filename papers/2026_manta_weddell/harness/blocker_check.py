#!/usr/bin/env python
"""Is the blocker JUSTIFIED?  Re-check every blocked system individually.

WHY (25.08.2026, user).  `sp3veto6k` measurably improves 269 systems -- hard
frames 80.4 % -> 74.4 %, i.e. -6.14 pp -- and fails on 28 systems, which is
0.48 % of the sample.  The gate is ABSOLUTE (`len(...) == 0`): a term with value 1
blocks exactly as hard as one with value 500.

The question is thus not "how many blockers", but: **did anything really get
worse on these 28 systems?**  A blocker that rests on noise, on a time limit or
on a maximum reading over an additionally APPENDED frame is no damage -- it is a
measurement artefact.

HOW THIS TOOL JUDGES, and what it CANNOT do:
  * It reads the eye lines of BOTH arms and compares, per system, the fields the
    term rests on.  That is the number the gate decided on.
  * It does NOT judge chemistry.  It states whether the degradation is LARGE or
    SMALL, whether it comes with a frame-count change (then it can be an
    APPENDED frame, not a degraded one) and whether the candidate nonetheless
    holds more crystal features.
  * Where it says "suspicious", the case belongs before the human eye --
    `bash ANSCHAUEN/<run>/anschauen.sh <RID>`.

⚠ NO REBUILDING OF THE TERMS.  The same fields `loop.py` builds its lists from
are read.  A re-computed term would be my opinion, not the verdict.

    python blocker_check.py <label>            (expects rows_<label>_off/on.json
                                                   and verdict_<label>.json)
"""
from __future__ import annotations

import json
import os
import sys

_R = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")

# Term -> the eye fields it rests on.  Source: loop.py, the same names.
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
    "build_lost":              [],          # built / not built -- special case
    "capability_lost":         ["best_valid"],
}

# Features of the crystal: does the candidate hold MORE of them than the baseline?
_BP_ZIEL = ["ccdc_isomer_realized", "ccdc_pucker_realized", "ccdc_arrangement_realized",
            "stereo_config_realized", "ccdc_pyramid_realized"]


def _bp_lade(pfad):
    with open(pfad) as fh:
        d = json.load(fh)
    return {r.get("refcode"): r for r in d if isinstance(r, dict) and r.get("refcode")}


def _bp_rc(x):
    """Some `_refs` lists carry dictionaries instead of identifiers."""
    if isinstance(x, dict):
        return x.get("rc") or x.get("refcode") or ""
    return x if isinstance(x, str) else ""


def _bp_ziel_bilanz(b, c):
    """How many crystal features does this system win / lose?"""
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
        print(f"ABORT: {exc}")
        return 1

    nw = V.get("never_worse") or {}
    blocked = (V.get("landing_gate") or {}).get("blocked_by") or []
    terme = sorted({t.split("[")[0] for t in blocked})

    print(f"\n=== {lbl}: every blocking system individually ===")
    print(f"  sample {(V.get('landing_gate') or {}).get('sample', {}).get('n_compared')}"
          f"  affected {(V.get('landing_gate') or {}).get('sample', {}).get('n_affected')}"
          f"  hard frames delta {(V.get('landing_gate') or {}).get('hard_frame_frac_delta')}")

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

            # ---- special case build_lost: built or not ----------------------------
            if t == "build_lost":
                marke = "ZENSUR?"
                note = ("im OFF-Arm gebaut, im ON-Arm nicht -- ohne Zeitlimit-Vermerk "
                        "im Log ist das ein echter Faehigkeitsverlust")
                print(f"  {rc:<11} {marke:<9} frames {nfb} -> {nfc}   {note}")
                urteil["ZENSUR"].append((rc, t))
                gesehen[rc] = 1
                continue

            werte = []
            for f in _BP_FELD.get(t, []):
                vb, vc = b.get(f), c.get(f)
                if vb is None and vc is None:
                    continue
                werte.append(f"{f} {vb}->{vc}")

            # ---- Verdict ---------------------------------------------------------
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

    print(f"\n=== BALANCE over {len(gesehen)} different systems ===")
    for k in ("ECHT", "ARTEFAKT", "ZENSUR", "UNKLAR"):
        rcs = sorted({r for r, _ in urteil[k]})
        print(f"  {k:<9} {len(urteil[k]):>3} findings on {len(rcs):>3} systems"
              f"   {', '.join(rcs[:10])}")
    print("\n  ⚠ 'ARTEFAKT?' is a SUSPICION, not an acquittal.  The rule behind it:")
    print("    a term that reads a MAXIMUM over all frames reports every ADDITIONAL")
    print("    frame as a degradation -- even if no existing one was touched.")
    print("    `broken_regressed` and `hard_frames_regressed` compute exactly against")
    print("    this, subtracting the appended frames (loop.py:1830-1832); the rest do NOT.")
    print("    Every suspicion belongs before the human eye:")
    print(f"      bash ANSCHAUEN/{lbl}/anschauen.sh <RID>")
    return 0


if __name__ == "__main__":
    sys.exit(main())
