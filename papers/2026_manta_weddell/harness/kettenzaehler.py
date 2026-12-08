#!/usr/bin/env python
"""WELCHE STUFE DER KETTE NIMMT DEN FRAME?  Zaehlen statt lesen.

ANLASS (01.09.2026).  Auf `TMC000003` (58 -> 59) und `TMC226271` (89 -> 90) verliert der
Manifold je EINEN Inhalts-Schluessel, obwohl `_mirror_enum.expand_results` per
Konstruktion additiv ist.  Vier Kandidaten sind durch REINES LESEN gefallen:

    _mirror_enum          `:370 return list(results) + added`, entfernt nie
    Reihenfolge/`present` alle drei Spiegelstellen liegen NACH _stereocenter_enum
    _permute_dedup        `DELFIN_FFFREE_PERMUTE_DEDUP` nicht im Champion
    _rotamer_diversity    `DELFIN_5L_T6_ROTAMER_DIVERSITY` nicht im Champion

⚠️ UND EINE FUENFTE ANNAHME WAR MEINE EIGENE: ich hatte `DELFIN_FFFREE_GFNFF_RANK`
   als "im Champion an" notiert.  Das war FALSCH -- der Treffer stammte aus
   Kommentartext neben der Definition, nicht aus `_CHAMPION_FLAGS`.  Die Liste hat
   20 Eintraege, GFNFF_RANK ist keiner davon.  Genau deshalb dieses Werkzeug:
   Lesen liefert plausible Verdaechtige, Zaehlen liefert den Taeter.

WIE.  Die Frames eines Systems werden aus dem FERTIGEN Basisarchiv geladen (der
Bau wird NICHT wiederholt), der Spiegel wird mit dem echten `expand_results`
angehaengt, und danach laeuft Stufe fuer Stufe die AEUSSERE Kette aus
`smiles_to_xyz_isomers` (smiles_converter.py:32504).  Nach jeder Stufe steht die
Framezahl.  Wo sie faellt, sitzt der Taeter.

🔁 DIE UMGEBUNG KOMMT AUS `cli_manta._apply_construction_env`, nicht aus einer
   Liste in dieser Datei -- eine zweite Champion-Definition waere eine zweite
   Wahrheit, und genau daran ist meine GFNFF-Annahme gescheitert.

⚠️ WAS DIESE MESSUNG NICHT IST.  Sie rekonstruiert die aeussere Kette auf einem
   BEREITS GEBAUTEN Archiv; die inneren Paesse (Setzung, Konformere) sind darin
   schon enthalten und laufen hier nicht erneut.  Faellt die Zahl NIRGENDS, ist der
   Verlust nicht in der aeusseren Kette, und das ist dann der Befund -- kein
   Fehlschlag der Messung.

Gebrauch:  python harness/kettenzaehler.py ARCHIV REFCODE [REFCODE ...]
   z. B.   python harness/kettenzaehler.py archive_mirrleg6k_off TMC000003 TMC226271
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

import argparse
import os
import sys
from pathlib import Path

DEV = _paper_path("DELFIN_dev")
ERG = _paper_path("MANTA2/results", workspace=True)
sys.path.insert(0, DEV)
sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/weddell", workspace=True))


def _frames_aus_archiv(pfad: Path):
    """(xyz, etikett) je Frame aus einer Mehrframe-XYZ des Archivs.

    ⚠️ NICHT verwandt mit `donorschnitt_selbsttest._lade`, das MODULE nachlaedt --
       der `check_exists_first`-Hook hat auf die Namensgleichheit hingewiesen, und
       der richtige Schluss war ein eindeutiger Name, nicht eine Ausnahme.

    Der Leser ist der KANONISCHE des Auges (`parse_multiframe_xyz`); ein zweiter
    XYZ-Zerleger waere eine zweite Wahrheit, und genau den hat derselbe Hook am
    31.08. schon einmal verhindert.
    """
    from find_isomer_coverage import parse_multiframe_xyz   # noqa: E402
    aus = []
    for kopf, atome in parse_multiframe_xyz(pfad):
        text = "%d\n%s\n" % (len(atome), kopf) + "\n".join(
            "%s %.6f %.6f %.6f" % (s, x, y, z) for (s, x, y, z) in atome)
        aus.append((text, str(kopf)))
    return aus


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archiv")
    ap.add_argument("refcodes", nargs="+")
    ap.add_argument("--schwanz", action="store_true",
                    help="zuerst die Stufen INNERHALB von _ffree_shared_tail zaehlen "
                         "(:32570-32614) plus die H-Setzung -- das Fenster, das nach "
                         "dem Ausschluss der aeusseren Kette uebrig ist")
    args = ap.parse_args()

    from delfin.cli_manta import _apply_construction_env
    _apply_construction_env("champion")
    os.environ["DELFIN_MIRROR_ENUM"] = "1"

    import delfin.smiles_converter as SC
    from delfin.manta._mirror_enum import expand_results as _spiegel

    # Die Stufen der AEUSSEREN Kette in AUSFUEHRUNGSREIHENFOLGE (innen -> aussen),
    # abgelesen an smiles_converter.py:32504.  Namen wie dort.
    stufen = [
        ("_filter_nonfinite_isomers", "_filter_nonfinite_isomers"),
        ("_coord_integrity_filter", "_coord_integrity_filter"),
        ("_conf (conformer_complete)", "_conformer_complete_filter"),
        ("_apply_pi_inplane_final", "_apply_pi_inplane_final"),
        ("_apply_pi_coplanar_final", "_apply_pi_coplanar_final"),
        ("_topology_gate_filter", "_topology_gate_filter"),
        ("_clean_gate_filter", "_clean_gate_filter"),
        ("_permute_dedup_filter", "_permute_dedup_filter"),
        ("_gfnff_ensemble_rank_filter", "_gfnff_ensemble_rank_filter"),
        ("_hapto_declash_filter", "_hapto_declash_filter"),
        ("_sigma_declash_filter", "_sigma_declash_filter"),
        ("_carbonyl_fix_filter", "_carbonyl_fix_filter"),
        ("_coord_integrity_filter (spaet)", "_coord_integrity_filter"),
        ("_rank_emitted_isomers", "_rank_emitted_isomers"),
    ]

    L = ["=" * 78, "WELCHE STUFE NIMMT DEN FRAME?  Archiv: %s" % args.archiv,
         "=" * 78, ""]
    for rc in args.refcodes:
        p = Path(ERG) / args.archiv / (rc + ".xyz")
        if not p.is_file():
            L.append("  %-9s ARCHIVDATEI FEHLT (%s)" % (rc, p))
            continue
        frames = _frames_aus_archiv(p)
        L.append("  -- %s --" % rc)
        L.append("     %-34s %5d" % ("Basis (Archiv)", len(frames)))
        cur = frames
        if args.schwanz:
            # DAS FENSTER, das nach dem Ausschluss der aeusseren Kette uebrig ist:
            # die Geometrie-Paesse INNERHALB von `_ffree_shared_tail` VOR dem Spiegel
            # (:32570-32614) und die H-Setzung (:32884).  Sie sollten die ANZAHL gar
            # nicht anfassen -- genau deshalb werden sie gezaehlt.
            #
            # ⚠️ `mol` IST HIER None.  Der echte Pfad reicht `_tail_mol` durch; ein
            #    Pass, der ohne Molekuel frueh zurueckkehrt, sieht hier wie ein No-op
            #    aus, OHNE einer zu sein.  Bleibt die Zahl also stehen, ist das KEIN
            #    Freispruch -- nur ein "hier nicht reproduziert".  Faellt sie, ist es
            #    ein Befund.
            for name, attr, mit_mol in (
                    ("_apply_isolated_reseat", "_apply_isolated_reseat_if_enabled", True),
                    ("_apply_arom_planarize", "_apply_arom_planarize_if_enabled", True),
                    ("_apply_fixer_sp2n_planarize", "_apply_fixer_sp2n_planarize_if_enabled", True),
                    ("_apply_fixer_sp2c_planarize", "_apply_fixer_sp2c_planarize_if_enabled", True),
                    ("_apply_me_bond_snap", "_apply_me_bond_snap_if_enabled", False),
                    ("_apply_h_placement", "_apply_h_placement_if_enabled", False)):
                fn = getattr(SC, attr, None)
                if fn is None:
                    L.append("     %-34s     -   NICHT GEFUNDEN" % name)
                    continue
                try:
                    neu = fn(None, cur, False) if mit_mol else fn(cur)
                except Exception as exc:
                    L.append("     %-34s     ?   FEHLER %s" % (name, type(exc).__name__))
                    continue
                if not isinstance(neu, list):
                    L.append("     %-34s     ?   liefert %s" % (name, type(neu).__name__))
                    continue
                d = len(neu) - len(cur)
                marke = ("   <== NIMMT %d" % (-d)) if d < 0 else (("   +%d" % d) if d else "")
                L.append("     %-34s %5d%s" % (name, len(neu), marke))
                cur = neu
        cur = _spiegel(cur)
        L.append("     %-34s %5d   %+d" % ("nach _mirror_enum", len(cur),
                                           len(cur) - len(frames)))
        letzte = len(cur)
        for name, attr in stufen:
            fn = getattr(SC, attr, None)
            if fn is None:
                L.append("     %-34s     -   NICHT GEFUNDEN (%s)" % (name, attr))
                continue
            try:
                neu = fn(cur)
            except Exception as exc:
                L.append("     %-34s     ?   FEHLER %s" % (name, type(exc).__name__))
                continue
            if not isinstance(neu, list):
                L.append("     %-34s     ?   liefert %s" % (name, type(neu).__name__))
                continue
            d = len(neu) - letzte
            marke = ("   <== NIMMT %d" % (-d)) if d < 0 else (("   +%d" % d) if d else "")
            L.append("     %-34s %5d%s" % (name, len(neu), marke))
            cur, letzte = neu, len(neu)
        L.append("")

    L += ["=" * 78,
          "  ⚠️ Faellt die Zahl NIRGENDS, sitzt der Verlust NICHT in der aeusseren",
          "     Kette.  Das ist dann der Befund, nicht ein Fehlschlag der Messung.",
          "  ⚠️ Die inneren Paesse stecken im Archiv schon drin und laufen hier nicht",
          "     erneut -- diese Messung sieht nur, was NACH dem Bau kommt."]
    text = "\n".join(L)
    print(text)
    try:
        open(os.path.join(ERG, "kettenzaehler_%s.txt" % args.archiv), "w").write(text + "\n")
    except Exception as exc:
        print("[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
