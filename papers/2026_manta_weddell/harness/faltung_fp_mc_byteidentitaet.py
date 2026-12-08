#!/usr/bin/env python3
"""faltung_fp_mc_byteidentitaet.py -- IST DIE METALLACYCLUS-ERWEITERUNG BEI
VORGABE AUS BYTE-IDENTISCH, UND FEUERT SIE UEBERHAUPT?

Zwei Fragen, die man NICHT zusammen beantworten darf und die genau deshalb
zusammen gestellt werden muessen:

  (1) Vorgabe AUS -> aendert sich kein Byte.  Gemessen, nicht behauptet: dieselbe
      Batterie laeuft gegen ZWEI Baeume, die sich in GENAU EINER Datei
      unterscheiden, und die Ausgaben werden byte- und md5-weise verglichen.
  (2) Schalter AN -> aendert sich etwas UND der Mechanismus feuert wirklich.
      Ohne (2) waere (1) wertlos: ein Schalter, der nichts tut, ist auch
      byte-identisch.  Das ist der Fehler, den diese Kampagne seit dem 10.08.
      wiederholt gefunden hat ("lief und scheiterte" != "lief nie"), und die
      Antwort darauf ist ein ZENSUS mit NENNER, kein Gefuehl.

⚠ DIE VORGAENGER-BATTERIE WIRD IMPORTIERT, NICHT KOPIERT.
  ``faltung_fp_byteidentitaet.batterie`` deckt alle drei Entdopplungsstellen ab
  (A heteroleptisch, B Konfiguration, C/D/E ``_dedup_builds``).  Sie laeuft hier
  unveraendert VORWEG -- damit derselbe Lauf auch beweist, dass die organische
  Achse nicht angefasst wurde.

⚠ SIE REICHT ABER NICHT.  Ihre Fall-B-Auswahl filtert auf "nicht-aromatischer
  Ring im Ligandblock" -- ein ORGANISCHES Kriterium.  Ein Bipyridin-Chelat hat
  keinen solchen Ring und spannt trotzdem einen Fuenfring-Metallacyclus auf.  Die
  Erweiterung unten waehlt darum nach dem Kriterium, um das es geht: mindestens
  ein Ligand mit ZAHNIGKEIT >= 2.

DIESES SKRIPT BAUT KLEINE EINZELKOMPLEXE.  Es startet keinen Bau- oder Augenlauf.

Aufruf (ein Baum):
    faltung_fp_mc_byteidentitaet.py --root /pfad/zum/baum --out /pfad/dump.txt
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


import argparse
import json
import os
import sys
from collections import Counter
from pathlib import Path

_HIER = Path(__file__).resolve().parent
sys.path.insert(0, str(_HIER))

import faltung_fp_byteidentitaet as FB            # noqa: E402

MC_ZENSUS: dict = {}
_auswahl_pfad = ""


def _zensiere_mc(AC) -> None:
    """Zaehlt die Aufrufe der NEUEN Funktionen -- mit Nenner.

    Drei Zahlen entscheiden, ob ein "kein Unterschied" etwas heisst:
      * ``arme_None``   -- der Ligand spannt gar keinen Chelatring auf
      * ``mcringe_None``-- Arme da, aber kein gueltiger Ring (Versatz, Element,
                           Aromat, Minimalitaet)
      * ``mcringe_ok`` / ``mcringe_gesamt`` -- so viele Metallacyclen sind
                           tatsaechlich in den Fingerabdruck gegangen
    Steht ueberall 0, ist der Schalter DUNKEL und kein Byte-Vergleich sagt etwas.
    """
    Z = Counter()
    MC_ZENSUS["z"] = Z
    if not hasattr(AC, "_fold_mc_rings"):
        Z["funktionen_fehlen"] = 1
        return

    _arms0, _mc0, _with0 = AC._fold_mc_arms, AC._fold_mc_rings, AC._fold_rings_with_mc

    def arms(lg):
        r = _arms0(lg)
        Z["arme_aufrufe"] += 1
        if r is None:
            Z["arme_None"] += 1
        else:
            Z["arme_ok"] += 1
            Z["arme_donoren_gesamt"] += len(r)
        return r

    def mcr(blocks, syms, metal_idx=0):
        r = _mc0(blocks, syms, metal_idx)
        Z["mcringe_aufrufe"] += 1
        if r is None:
            Z["mcringe_None"] += 1
        else:
            Z["mcringe_ok"] += 1
            Z["mcringe_gesamt"] += len(r)
            for g in r:
                Z["mcring_groesse_%d" % len(g)] += 1
        return r

    def wit(blocks, syms, metal_idx=0):
        r = _with0(blocks, syms, metal_idx)
        Z["ringmenge_aufrufe"] += 1
        Z["ringmenge_None" if r is None else "ringmenge_ok"] += 1
        if r is not None:
            Z["ringe_gesamt"] += len(r)
        return r

    AC._fold_mc_arms = arms
    AC._fold_mc_rings = mcr
    AC._fold_rings_with_mc = wit


def _chelat_auswahl(n_chel: int, n_hapto: int):
    """Die ersten Batch-Systeme mit einem MEHRZAEHNIGEN Liganden.  Deterministisch
    (Reihenfolge der Datei), und gemerkt, damit beide Baeume DIESELBE Menge bauen
    -- sonst vergliche man zwei verschiedene Eingaben."""
    if _auswahl_pfad and Path(_auswahl_pfad).exists():
        s = json.loads(Path(_auswahl_pfad).read_text())
        return s["chel"], s["hapto"]
    from delfin.manta.decompose import decompose
    batch = Path(_paper_path("MANTA2/Batch.txt", workspace=True))
    chel, hapto = [], []
    if batch.exists():
        for zeile in batch.read_text(errors="replace").splitlines()[:400]:
            if len(chel) >= n_chel and len(hapto) >= n_hapto:
                break
            smi = zeile.split(";")[-1].strip()
            if not smi:
                continue
            try:
                d = decompose(smi)
            except Exception:
                continue
            if not d or not d.get("ligands"):
                continue
            mehrzaehnig = any((not lg.get("is_eta"))
                              and int(lg.get("denticity") or 0) >= 2
                              for lg in d["ligands"])
            if not mehrzaehnig:
                continue
            if any(lg.get("is_eta") for lg in d["ligands"]):
                if len(hapto) < n_hapto:
                    hapto.append(smi)             # eta + Chelat-Coligand
            elif len(chel) < n_chel:
                chel.append(smi)
    if _auswahl_pfad:
        Path(_auswahl_pfad).write_text(json.dumps({"chel": chel, "hapto": hapto}))
    return chel, hapto


def mc_batterie(schreib, zensus: bool = False, n_chel: int = 4, n_hapto: int = 2) -> None:
    from rdkit import Chem
    from delfin.manta import assemble_complex as AC

    if zensus:
        _zensiere_mc(AC)
    schreib("# MC-Erweiterung: DELFIN_FFFREE_DEDUP_FOLD_FP_MC=%s\n"
            % os.environ.get("DELFIN_FFFREE_DEDUP_FOLD_FP_MC", "<unset>"))
    schreib("# hat_fold_mc_rings=%d\n" % int(hasattr(AC, "_fold_mc_rings")))

    # ---- die VOLLE Vorgaenger-Batterie zuerst (organische Achse, alle 3 Stellen)
    FB.batterie(schreib, zensus=zensus)

    # ---- CHELATE: assemble_from_config, die Stelle mit den Metallacyclen --------
    from delfin.manta.decompose import decompose
    from delfin.manta import polya_isomer_count as PIC
    from delfin.manta.converter_backend import _GEOM_TO_POLYA

    chel, hapto = _chelat_auswahl(n_chel, n_hapto)
    schreib(f"# MC-Auswahl chel={len(chel)} hapto={len(hapto)}\n")

    for smi in chel:
        d = decompose(smi)
        if not d:
            schreib(f"# M {smi} NICHT ZERLEGBAR\n")
            continue
        ligs = d["ligands"]
        specs = [{"type": Chem.MolToSmiles(lg["mol"]),
                  "denticity": lg["denticity"],
                  "asym": len(set(lg.get("donor_elems", []))) > 1,
                  "rigid_planar": bool(lg.get("rigid_planar"))} for lg in ligs]
        geom_key = _GEOM_TO_POLYA.get(d["geometry"])
        try:
            cfgs = PIC.enumerate_chelate_configs(geom_key, specs)
        except Exception as e:
            schreib(f"# M {smi} CONFIG-AUSNAHME {type(e).__name__}\n")
            continue
        if not cfgs:
            schreib(f"# M {smi} KEINE CONFIG\n")
            continue
        try:
            out = AC.assemble_from_config(d["metal"], d["geometry"], cfgs[0], ligs,
                                          n_frames=6)
        except Exception as e:
            schreib(f"# M {smi} AUSNAHME {type(e).__name__}\n")
            continue
        if not out:
            schreib(f"# M {smi} KEIN BAU\n")
            continue
        if not isinstance(out, list):
            out = [out]
        schreib(f"# M {smi} n_frames={len(out)}\n")
        for k, tup in enumerate(out):
            FB._dump_frame(schreib, f"M/{smi}/{k}", tup[0], tup[1])

    # ---- HAPTO MIT CHELAT-COLIGAND: `_dedup_builds` ueber `_hapto_fold_rings` ---
    for smi in hapto:
        d = decompose(smi)
        if not d:
            schreib(f"# H {smi} NICHT ZERLEGBAR\n")
            continue
        for fn, kw in (("assemble_hapto_ensemble", {"max_builds": 12}),
                       ("assemble_hapto_axis_rotants", {"n_axis": 6, "max_builds": 12})):
            try:
                bl = getattr(AC, fn)(d["metal"], d["geometry"], d, **kw)
            except Exception as e:
                schreib(f"# H {smi} {fn} AUSNAHME {type(e).__name__}\n")
                continue
            if not bl:
                schreib(f"# H {smi} {fn} KEINE BAUTEN\n")
                continue
            schreib(f"# H {smi} {fn} n_builds={len(bl)}\n")
            for k, b in enumerate(bl):
                FB._dump_frame(schreib, f"H/{smi}/{fn}/{k}", b[0], b[1])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True, help="Baum, aus dem delfin importiert wird")
    ap.add_argument("--out", required=True)
    ap.add_argument("--auswahl", default="", help="Zwischenspeicher der MC-Auswahl")
    ap.add_argument("--fb-auswahl", default="", help="Zwischenspeicher der FB-Auswahl")
    ap.add_argument("--zensus", action="store_true")
    args = ap.parse_args()
    global _auswahl_pfad
    _auswahl_pfad = args.auswahl
    FB.args_auswahl = args.fb_auswahl
    sys.path.insert(0, str(Path(args.root).resolve()))
    buf: list = []
    mc_batterie(buf.append, zensus=args.zensus)
    Path(args.out).write_text("".join(buf))
    print(f"{args.out}: {len(buf)} Bloecke")
    if args.zensus:
        print("MCZENSUS " + json.dumps(dict(sorted(MC_ZENSUS.get("z", {}).items())),
                                       ensure_ascii=False))
        if "z" in FB.ZENSUS:
            print("FBZENSUS " + json.dumps(dict(sorted(FB.ZENSUS["z"].items())),
                                           ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
