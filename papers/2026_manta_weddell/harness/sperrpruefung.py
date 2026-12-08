"""SPERREN DIE EINZELNEN SYSTEME ZU RECHT?

Nutzerfrage 04.09.2026.  Die drei naechsten Landekandidaten scheitern an
zusammen einer Handvoll Systeme.  Fuer jedes wird gefragt: ist der Sperrterm
ein Befund ueber ZERSTOERTE CHEMIE oder ueber eine GEWACHSENE MENGE?

DER SCHARFE TEST.  Gilt `Frames(off) ⊆ Frames(on)` als MULTIMENGE und EXAKT,
dann ist jedes bestehende Frame byteweise unveraendert.  Das Auge urteilt je
Frame deterministisch -- also ist auch sein Urteil ueber jedes dieser Frames
unveraendert.  Dann KANN keine bestehende Struktur schlechter geworden sein,
und der Term feuert ausschliesslich ueber die AGGREGATION (Bruch, Mehrheit,
Minimum) ueber eine groessere Menge.

    BESTAND VERAENDERT   Frames entfernt oder ersetzt
                         -> der Term meint echte Chemie, er sperrt ZU RECHT
    NUR AGGREGATION      Bestand exakt enthalten, nur angehaengt
                         -> keine bestehende Struktur ist schlechter; ob das
                            sperren SOLL, ist eine Doktrinfrage, keine Messung

⚠️ "Nur Aggregation" ist KEIN Freispruch.  Steigt `broken_frac` bei
   unangetastetem Bestand, sind die ANGEHAENGTEN Frames schmutziger als der
   Bestand -- eine echte Information ueber den Zuwachs, nur eben kein Schaden
   an etwas Bestehendem.  Deshalb wird die Kaputt-Rate im ZUWACHS gegen die im
   BESTAND gestellt und nicht verschwiegen.

⚠️ Die Diagnose im Verdikt ist bei 6 Eintraegen je Term GEKAPPT.  Das Werkzeug
   nennt die Zahl der SICHTBAREN Systeme gegen den Termwert, damit niemand
   "alle geprueft" liest, wo "sechs von acht" steht.

ℹ️ Sperrterme kommen aus `landing_gate.blocked_by_diagnose`, nie aus
   Druckzeilen.  Frames exakt und als Multimenge (`flagisolation._strukturen`).

    python3 harness/sperrpruefung.py symmfold6k bbre6k unionhapto10k
"""
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bauervergleich_paarweise import _zeilen  # noqa: E402
from flagisolation import R, _arm, _strukturen  # noqa: E402


def _sperrer(label):
    """(term -> [refcode]), Termwerte und blocked_by -- alles aus dem VERDIKT."""
    p = R / ("verdict_%s.json" % label)
    if not p.is_file():
        return {}, {}, []
    lg = (json.loads(p.read_text()).get("landing_gate") or {})
    diag = lg.get("blocked_by_diagnose") or {}
    aus = {t: [e.get("refcode") for e in v if isinstance(e, dict)]
           for t, v in diag.items() if isinstance(v, list)}
    return aus, (lg.get("blocked_by_values") or {}), (lg.get("blocked_by") or [])


def _system_urteil(label, rc, Zoff, Zon):
    """Bestand veraendert oder nur gewachsen -- und wie schmutzig der Zuwachs ist."""
    Aoff, Aon = _arm(label, "off"), _arm(label, "on")
    if rc not in Aoff or rc not in Aon:
        return None
    c0, c1 = Counter(_strukturen(Aoff[rc])), Counter(_strukturen(Aon[rc]))
    n0, n1 = sum(c0.values()), sum(c1.values())
    weg, dazu = sum((c0 - c1).values()), sum((c1 - c0).values())
    a, b = Zoff.get(rc) or {}, Zon.get(rc) or {}

    def _bf(d):
        v = d.get("broken_frac")
        return float(v) if isinstance(v, (int, float)) else None
    bf0, bf1 = _bf(a), _bf(b)
    # Die Zeile fuehrt keinen Kaputt-ZAEHLER, nur den Bruch -- also zurueckrechnen.
    k0 = round(bf0 * n0) if bf0 is not None else None
    k1 = round(bf1 * n1) if bf1 is not None else None
    return {"n0": n0, "n1": n1, "weg": weg, "dazu": dazu, "enthalten": weg == 0,
            "bf0": bf0, "bf1": bf1, "k0": k0, "k1": k1,
            "rate_bestand": (k0 / n0) if (k0 is not None and n0) else None,
            "rate_zuwachs": ((k1 - k0) / dazu) if (weg == 0 and k0 is not None
                                                   and k1 is not None and dazu) else None}


if __name__ == "__main__":
    bilanz = {"BESTAND VERAENDERT": 0, "nur AGGREGATION": 0, "ungeprueft": 0}
    for label in sys.argv[1:]:
        terme, werte, blocked = _sperrer(label)
        Zoff, Zon = _zeilen(label + "_off"), _zeilen(label + "_on")
        print("\n" + "=" * 78)
        print("%s -- blocked_by: %s" % (label, ", ".join(blocked) or "(keine)"))
        if not terme:
            print("  keine Diagnose im Verdikt (Term ohne Systemliste)")
            continue
        gesehen = {}
        for term, rcs in terme.items():
            wert = werte.get(term)
            kap = ("  ⚠️ GEKAPPT, %d unbenannt" % (wert - len(rcs))
                   if isinstance(wert, int) and wert > len(rcs) else "")
            print("\n  %s = %s   sichtbare Systeme: %d%s"
                  % (term, wert, len(rcs), kap))
            for rc in rcs:
                if rc in gesehen:
                    print("    %-8s schon unter %s beurteilt" % (rc, gesehen[rc]))
                    continue
                gesehen[rc] = term
                d = _system_urteil(label, rc, Zoff, Zon)
                if d is None:
                    print("    %-8s Archiv fehlt -- UNGEPRUEFT" % rc)
                    bilanz["ungeprueft"] += 1
                    continue
                u = ("BESTAND VERAENDERT -- sperrt ZU RECHT" if not d["enthalten"]
                     else "nur AGGREGATION")
                bilanz["BESTAND VERAENDERT" if not d["enthalten"]
                       else "nur AGGREGATION"] += 1
                print("    %-8s Frames %3d -> %-3d  dazu %3d  weg %2d   %s"
                      % (rc, d["n0"], d["n1"], d["dazu"], d["weg"], u))
                # WORAUS besteht der Toranstieg?  `manifold_gate` ist laut
                # eye.py:1921-1925 + :3339 die SUMME
                #     min(reals) + 3*broken_frac + 2*n_missing_iso + 2*_caq
                # Faellt `broken_frac` und steigt das Tor trotzdem, kann der
                # Schaden es nicht sein -- dann ist es der NENNER.
                za, zb = Zoff.get(rc) or {}, Zon.get(rc) or {}
                teile = []
                for f in ("manifold_gate", "n_isomers_theory", "n_isomers_built",
                          "n_isomers_missing", "best_valid_rmsd"):
                    x, y = za.get(f), zb.get(f)
                    if isinstance(x, (int, float)) and isinstance(y, (int, float)) \
                            and x != y:
                        teile.append("%s %g->%g" % (f.replace("n_isomers_", "iso_"), x, y))
                if teile:
                    print("             %s" % "  ".join(teile))
                if d["bf0"] is not None and d["bf1"] is not None:
                    zus = ("   Kaputt-Rate  Bestand %.2f  Zuwachs %.2f"
                           % (d["rate_bestand"], d["rate_zuwachs"])
                           if d["rate_bestand"] is not None
                           and d["rate_zuwachs"] is not None else "")
                    print("             broken_frac %.3f -> %.3f  (kaputt %s -> %s)%s"
                          % (d["bf0"], d["bf1"], d["k0"], d["k1"], zus))
    print("\n" + "=" * 78)
    print("BILANZ ueber alle geprueften Sperrsysteme:")
    for k, v in bilanz.items():
        print("   %-38s %d" % (k, v))
