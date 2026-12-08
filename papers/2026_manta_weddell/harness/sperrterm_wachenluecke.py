#!/usr/bin/env python
"""WIE OFT FEUERN `poly_type_lost` UND `torn_ligand_regressed` ZU RECHT?

ANLASS (29.08.2026).  Beide Terme sind als Instrumentendefekt verdaechtig:

  * `poly_type_lost` (`loop.py`) vergleicht `poly_build` -- den Polyedertyp des
    BESTEN GUELTIGEN Frames -- als String.  Sein unmittelbarer Nachbar
    `poly_cshm_regressed` liest dieselbe Frame-Auswahl und traegt seit dem 08.08.
    die Rahmenwechsel-Wache `not _frame_switched(rc)`, mit der Begruendung, sonst
    wuerden ZWEI VERSCHIEDENE FRAMES verglichen.  `poly_type_lost` hat sie nicht.

  * `_torn_fires` Zweig (0) vergleicht `torn_ligand_worst_sev` -- laut `eye.py:2519`
    das PER-FRAME MAXIMUM (`worst_max_sev`).  Ein Maximum ueber eine wachsende
    Menge kann nur steigen.  Die additiv-bewusste Regel steht als Zweig (2)
    darunter (`(_cn-_bn) > max(0, _nfr(_c)-_nfr(_b))`), wird aber nur erreicht,
    wenn die Schwere-Spalten FEHLEN.

⚠️ EIN VERDACHT IST KEINE ERLAUBNIS, DAS TOR ZU LOCKERN.  Bevor eine Wache
   eingebaut wird, muss feststehen, WIE VIEL sie wegnimmt -- und ob etwas uebrig
   bleibt.  Nimmt sie ALLES weg, ist der Term danach blind, und ein blinder
   Sperrterm ist schlimmer als ein zu strenger.

WAS GEMESSEN WIRD, je Term und ueber alle Armpaare:
   (a) wie oft er feuert
   (b) wie oft dabei die Wachbedingung zutraefe (Rahmenwechsel / Manifoldwachstum)
       -> diese Faelle wuerde der Fix ENTSCHULDIGEN
   (c) wie oft nicht -> diese bleiben, und sie sind die NEGATIVKONTROLLE

Bleibt (c) bei null, wird NICHT gebaut: dann ist der Fix keine Wache, sondern eine
Abschaltung.

🔁 `_zeilen` wird aus `bauervergleich_paarweise` importiert, Schwellen aus `loop.py`
   uebernommen: `_t2_bvrmsd_eps = 1e-3` (:2146), `LOOP_TORN_SEV_BAND = 0.20` (:2771).

Gebrauch:  python harness/sperrterm_wachenluecke.py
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

import os
import sys

sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))
from bauervergleich_paarweise import _zeilen                 # noqa: E402

ERG = _paper_path("MANTA2/results", workspace=True)
EPS = 1e-3          # loop.py:2146  _t2_bvrmsd_eps
TORN_BAND = 0.20    # loop.py:2771  LOOP_TORN_SEV_BAND


def _z(v):
    return v if isinstance(v, (int, float)) and not isinstance(v, bool) else None


def main() -> int:
    labels = sorted({f[len("rows_"):-len("_off.json")]
                     for f in os.listdir(ERG)
                     if f.startswith("rows_") and f.endswith("_off.json")})
    labels = [l for l in labels if os.path.exists(os.path.join(ERG, "rows_%s_on.json" % l))]

    poly = {"feuert": [], "wechsel": [], "kein_wechsel": []}
    torn = {"feuert": [], "wachstum": [], "kein_wachstum": []}

    for l in labels:
        B, C = _zeilen("%s_off" % l), _zeilen("%s_on" % l)
        if not B or not C:
            continue
        for rc in sorted(set(B) & set(C)):
            b, c = B[rc], C[rc]
            if not b.get("topo_correct_frame"):
                continue
            rb, rk = _z(b.get("best_valid_rmsd")), _z(c.get("best_valid_rmsd"))
            gewechselt = (rb is not None and rk is not None and rk < rb - EPS)
            nfb, nfc = _z(b.get("n_frames")), _z(c.get("n_frames"))
            gewachsen = (nfb is not None and nfc is not None and nfc > nfb)

            # ---- poly_type_lost, exakt wie loop.py es bildet -------------------
            if (b.get("poly_build") and b.get("poly_ccdc")
                    and c.get("poly_build") and c.get("poly_ccdc")
                    and b["poly_build"] == b["poly_ccdc"]
                    and c["poly_build"] != c["poly_ccdc"]):
                poly["feuert"].append((l, rc))
                (poly["wechsel"] if gewechselt else poly["kein_wechsel"]).append((l, rc))

            # ---- _torn_fires Zweig (0) ---------------------------------------
            bs, cs = _z(b.get("torn_ligand_worst_sev")), _z(c.get("torn_ligand_worst_sev"))
            if bs is not None and cs is not None and (cs - bs) > TORN_BAND:
                torn["feuert"].append((l, rc))
                (torn["wachstum"] if gewachsen else torn["kein_wachstum"]).append((l, rc))

    L = ["=" * 78,
         "WIE OFT FEUERN DIE ZWEI VERDAECHTIGEN SPERRTERME ZU RECHT?",
         "   ueber %d Armpaare" % len(labels),
         "=" * 78, ""]

    for name, d, wk, ok in (("poly_type_lost", poly, "wechsel", "kein_wechsel"),
                            ("torn (Zweig 0)", torn, "wachstum", "kein_wachstum")):
        f, w, k = len(d["feuert"]), len(d[wk]), len(d[ok])
        L += ["  %s" % name,
              "    feuert insgesamt              %5d" % f,
              "    davon %-22s %5d   %5.1f %%   <== der Fix wuerde sie entschuldigen"
              % (("mit Rahmenwechsel" if wk == "wechsel" else "mit Manifoldwachstum"), w,
                 w * 100.0 / max(f, 1)),
              "    davon %-22s %5d   %5.1f %%   <== NEGATIVKONTROLLE, bleibt sperren"
              % (("OHNE Rahmenwechsel" if wk == "wechsel" else "OHNE Wachstum"), k,
                 k * 100.0 / max(f, 1)), ""]
        if k == 0 and f > 0:
            L += ["    ⛔ NEGATIVKONTROLLE LEER: der Fix wuerde JEDEN Fall entschuldigen.",
                  "       Das ist keine Wache, das ist eine Abschaltung -- NICHT BAUEN.", ""]
        elif f == 0:
            L += ["    ⚠ Der Term feuert nirgends -- nichts zu entscheiden.", ""]
        else:
            L += ["    ✅ Es bleibt etwas uebrig: der Term sieht danach immer noch %d Faelle." % k, ""]

    L += ["=" * 78, "DIE FAELLE OHNE WACHE (Negativkontrolle, erste 12 je Term)", "=" * 78]
    for name, d, ok in (("poly_type_lost", poly, "kein_wechsel"), ("torn", torn, "kein_wachstum")):
        L.append("  %s:" % name)
        for l, rc in d[ok][:12]:
            L.append("     %-26s %s" % (l, rc))
        if not d[ok]:
            L.append("     (keine)")
    text = "\n".join(L)
    print(text)
    try:
        open(os.path.join(ERG, "sperrterm_wachenluecke.txt"), "w").write(text + "\n")
    except Exception as exc:
        print("[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
