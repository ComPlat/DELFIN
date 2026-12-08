#!/usr/bin/env python
"""SELBSTTEST: erreichen die drei neuen Isomerfelder die Zeile -- und stimmen sie?

ANLASS (28.08.2026).  `n_isomers_built` heisst nicht *„wie viele Isomere gebaut"*,
sondern `n_realized_in_expected` = |gebaut ∩ erwartet| (`eye.py:1684`).  Bewegt
sich der ERWARTETE Satz zwischen zwei Armen, vergleicht das Tor zwei verschiedene
Groessen.  Der Detektor rechnet `n_realized_distinct` und `n_extra_realized`
laengst (`find_isomer_coverage.py:1510`/`:1514`) -- sie erreichten die Augenzeile
NIE.  Heute nachgetragen; dieser Test prueft, dass sie ankommen UND das Erwartete
sagen.

⚠️ WARUM ES DEN TEST BRAUCHT.  Genau dieselbe Verdrahtung wurde bei
   `cn_vote_source` unterlassen, und ihre Abwesenheit sah drei Wochen lang aus wie
   *„der Schalter war aus"*.  Ein nachgetragenes Feld ohne Test ist dasselbe
   Versprechen, nur neuer.

DIE ZWEI RICHTUNGEN, ohne die ein Test nichts wert ist:
  VORWAERTS  `TMC003722`/`TMC146793`/`TMC040568` -- die Zeilen sagen `built 1..2 -> 0`.
             Wenn die Zaehlung nur UMSORTIERT, darf `n_realized_distinct` im
             ON-Arm NICHT kleiner sein als im OFF-Arm.  Faellt es MIT, waere
             wirklich etwas verschwunden und meine Lesart waere falsch.
  GEGENPROBE Ein System, dessen `in_expected` sich NICHT bewegt: dort muessen
             beide Arme dieselben Zahlen liefern.  Ohne diesen Fall wuerde ein
             Feld, das immer nur waechst, den Test auch bestehen.  Es wird
             AUTOMATISCH gezogen, nicht handverlesen -- eine gewaehlte Gegenprobe
             waere meine Meinung, keine Stichprobe.

⛔ KEIN NACHBAU DES DETEKTORS.  Gerufen wird `find_isomer_coverage.analyse_complex`,
   dieselbe Funktion wie im Auge -- eine zweite Fassung waere eine zweite Wahrheit.
   Die SMILES kommt aus derselben Batch-Datei, ueber `eye.BATCH` statt ueber einen
   eigenen Pfad.
🔁 Die Helfer heissen `_befund`/`_detektor_auf` und nicht `_pruefe`/`_lies`: unter
   diesen Namen gibt es in `wertachse_selbsttest.py` bzw. `stand_der_schwellen.py`
   bereits ANDERE Funktionen (der `check_exists_first`-Hook hat darauf gezeigt).
   Gleicher Name fuer andere Arbeit ist die teuerste Art von Doppelung.

Gebrauch:  python harness/isomer_erwartungsfilter_selbsttest.py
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

import glob
import os
import sys

M2 = _paper_path("MANTA2", workspace=True)
sys.path.insert(0, os.path.join(M2, "weddell"))
sys.path.insert(0, os.path.join(M2, "weddell", "detectors"))

ERG = os.path.join(M2, "results")
ARM_A = "archive_unioniso10k_off"
ARM_B = "archive_unioniso10k_on"
VORWAERTS = ["TMC003722", "TMC146793", "TMC040568"]
# IMMER da: die zwei Zaehlfelder.  `n_expected_raw` NICHT -- es wird nur
# geschrieben, wenn die Ueberzaehlungs-Deckelung wirklich greift
# (`find_isomer_coverage.py:1424`, Bedingung `0 < _mono_max < n_expected`).
# ⚠️ Der Test behauptete zuerst, alle drei muessten da sein, und meldete 4/4
#    "gescheitert".  Nicht der Einbau war falsch, sondern meine Erwartung --
#    die Abwesenheit von `n_expected_raw` IST die Aussage "nicht gedeckelt".
NEUE_FELDER = ("n_realized_distinct", "n_extra_realized")
FELD_WENN_GEDECKELT = "n_expected_raw"


def _batchpfad():
    """Dieselbe Batch-Datei, die das Auge liest -- ueber sein eigenes BATCH."""
    try:
        import eye as EYE
        return getattr(EYE, "BATCH", None)
    except Exception:
        return None


def _smiles(rc, batch):
    if not batch:
        return None
    try:
        with open(batch) as fh:
            for ln in fh:
                if ln.startswith(rc + ";"):
                    return ln.rstrip().split(";", 1)[1]
    except Exception:
        pass
    return None


def _detektor_auf(rc, archiv, smi, ISO, Path):
    """analyse_complex auf EIN Archiv-System.  None, wenn nicht auswertbar."""
    p = os.path.join(ERG, archiv, rc + ".xyz")
    if not os.path.exists(p) or not smi:
        return None
    try:
        return ISO.analyse_complex(Path(p), smi)
    except Exception as exc:
        return {"status": "EXC:%s" % type(exc).__name__}


def main() -> int:
    from pathlib import Path
    try:
        import find_isomer_coverage as ISO
    except Exception as exc:
        print("KEIN IMPORT des Detektors: %s" % exc, file=sys.stderr)
        return 2
    batch = _batchpfad()

    gegen = None
    for p in sorted(glob.glob(os.path.join(ERG, ARM_A, "*.xyz")))[:250]:
        rc = os.path.basename(p)[:-4]
        if rc in VORWAERTS:
            continue
        smi = _smiles(rc, batch)
        a = _detektor_auf(rc, ARM_A, smi, ISO, Path)
        b = _detektor_auf(rc, ARM_B, smi, ISO, Path)
        if not a or not b or a.get("status") != "ok" or b.get("status") != "ok":
            continue
        ra, rb = a.get("n_realized_in_expected"), b.get("n_realized_in_expected")
        if ra is not None and ra == rb:
            gegen = rc
            break

    L = ["=" * 78,
         "SELBSTTEST: der Bau OHNE Erwartungsfilter erreicht die Zeile",
         "=" * 78, "",
         "  Batch: %s" % (batch or "NICHT GEFUNDEN"),
         "  Gegenprobe (automatisch gezogen): %s" % (gegen or "KEINE gefunden"), ""]
    zaehler = {"ok": 0, "fehl": 0}

    def _befund(name, ok, detail):
        zaehler["ok" if ok else "fehl"] += 1
        L.append("  %s %-44s %s" % ("✅" if ok else "⛔", name, detail))

    for rc in VORWAERTS + ([gegen] if gegen else []):
        smi = _smiles(rc, batch)
        a = _detektor_auf(rc, ARM_A, smi, ISO, Path)
        b = _detektor_auf(rc, ARM_B, smi, ISO, Path)
        if not a or not b:
            _befund("%s lesbar" % rc, False, "Archiv oder SMILES fehlt")
            continue
        fehlend = [k for k in NEUE_FELDER if k not in a or k not in b]
        _gedeckelt = [arm for arm, d in (("OFF", a), ("ON", b)) if FELD_WENN_GEDECKELT in d]
        _befund("%s: beide Zaehlfelder vorhanden" % rc, not fehlend,
                ("fehlt: %s" % fehlend) if fehlend
                else "distinct/extra  ·  gedeckelt in: %s" % (_gedeckelt or "keinem Arm"))
        if fehlend:
            continue
        ra, rb = a.get("n_realized_in_expected"), b.get("n_realized_in_expected")
        da, db = a.get("n_realized_distinct"), b.get("n_realized_distinct")
        L.append("       OFF  in_expected=%s distinct=%s extra=%s expected=%s/%s"
                 % (ra, da, a.get("n_extra_realized"), a.get("n_expected"), a.get("n_expected_raw")))
        L.append("       ON   in_expected=%s distinct=%s extra=%s expected=%s/%s"
                 % (rb, db, b.get("n_extra_realized"), b.get("n_expected"), b.get("n_expected_raw")))
        if rc == gegen:
            _befund("%s GEGENPROBE: unveraendert bleibt unveraendert" % rc,
                    da == db, "distinct %s == %s" % (da, db))
        elif isinstance(ra, int) and isinstance(rb, int) and rb < ra:
            _befund("%s: Zaehlung faellt, aber der BAU nicht" % rc,
                    isinstance(da, int) and isinstance(db, int) and db >= da,
                    "in_expected %s->%s waehrend distinct %s->%s" % (ra, rb, da, db))
        else:
            L.append("       (kein Rueckgang von in_expected -- der Fall traegt hier nicht)")

    L += ["", "=" * 78,
          "ERGEBNIS: %d bestanden, %d gescheitert" % (zaehler["ok"], zaehler["fehl"]),
          "=" * 78]
    if zaehler["fehl"]:
        L += ["", "  ⚠️ Ein gescheiterter VORWAERTS-Fall heisst NICHT automatisch, dass der",
              "     Einbau kaputt ist -- er kann auch heissen, dass dort WIRKLICH etwas",
              "     verlorenging.  Genau dafuer ist die Unterscheidung gebaut."]
    print("\n".join(L))
    return 0 if zaehler["fehl"] == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
