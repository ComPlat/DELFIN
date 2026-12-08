#!/usr/bin/env python
"""WIE OFT SPERRT DAS TOR EIN SYSTEM, DAS DEM KRISTALL NAEHER GEKOMMEN IST?

ANLASS (28./29.08.2026).  `mirrleg6k` ist unter dem gueltigen Auge gescheitert --
`good_regressions=2`, `tier2_regressed=1`, bei `cap_LOST=0`.  Die Konstruktion war
dabei streng additiv: `ccdc_isomer_realized` 11x gewonnen und 0x verloren,
`n_frames` bei 574 Systemen hoeher und bei KEINEM niedriger.

Der Torstieg ist arithmetisch geschlossen und sitzt vollstaendig in `2*_caq`
(`loop.py:1877-1879`, `_caq` in `eye.py:3275-3290`).  `_caq` summiert zehn
`_bv_sev`-Achsen -- alle vom BESTEN GUELTIGEN FRAME, und das ist der
min-RMSD-Frame.  Waechst der Manifold, kann ein ANDERES Frame gewinnen:

    TMC212719   best_valid_rmsd 0,737 -> 0,591   graph_geom 0,0 -> 8,03   Tor +6,03
    TMC022675   best_valid_rmsd 0,772 -> 0,746   coord+donor              Tor +5,27

BEIDE sind dem Kristall NAEHER gekommen und wurden dafuer bestraft.

⚠️ DAS IST KEINE NEUE EINSICHT -- SIE WAR NUR AM FALSCHEN TERM ANGEBRACHT.
   `loop.py:2148` hat seit dem 25.08. `_frame_switched`, und ihr Kommentar
   beschreibt genau diesen Kategorienfehler ("vergleicht die Achsenschwere ZWEIER
   VERSCHIEDENER FRAMES und nennt die Differenz eine Regression").  Der Schutz
   haengt aber NUR an `tier2_regressed` (`:2810`).  `good_regressions` (`:2899`)
   ist eine nackte Liste ohne jeden Frame-Wechsel-Schutz -- und laut dem eigenen
   Kommentar bei `:2961` blockiert genau dieser Term "45 von 85 Verdikten".

WAS DIESER ZENSUS MISST.  Ueber jedes Armpaar, zu dem beide `rows_`-Dateien noch
existieren: unter den `good_regressions` (Torstieg > 5,0 bei gueltiger Grundlinie)
der Anteil, dessen `best_valid_rmsd` sich VERBESSERT hat.  Das ist die Haeufigkeit
des Kategorienfehlers, nicht seine Bewertung.

⚠️ EIN NAEHERER ANKER IST KEIN FREIBRIEF.  Ein Mechanismus kann gleichzeitig den
   Anker verbessern UND echte Qualitaet zerstoeren.  Dieser Zensus TRIAGIERT.
   Entschieden wird je Lauf mit dem Schalter `DELFIN_EYE_BV_MANIFOLD_MIN=1`, der
   die Achsen ueber den ganzen Manifold minimiert statt ueber ein Frame.

✅ POSITIVKONTROLLE, UND SIE ENTSCHEIDET.  Fuer `mirror1326` ist der Befund von
   Hand nachgerechnet: TMC212719 und TMC022675, beide mit besserem RMSD, Tor +6,03 und
   +5,27.  Findet der Zensus dort nicht GENAU diese beiden, ist er falsch gebaut
   und gibt nichts aus, statt eine Liste zu zeigen, der man nicht trauen kann.

🔁 NICHTS NEU GEBAUT, WAS ES SCHON GIBT.  `_zeilen` wird aus
   `bauervergleich_paarweise` IMPORTIERT (der `check_exists_first`-Hook hat den
   Nachbau abgefangen).  Schwellen ebenfalls uebernommen statt erfunden:
   `severe=5.0` (`loop.py:1900`), Frame-Wechsel-Epsilon `1e-3` (`loop.py:2146`),
   `_valid` = `topo_correct_frame` (`loop.py:2876`).

Gebrauch:  python harness/ankerwanderung_zensus.py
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
SEVERE = 5.0        # loop.py:1900
EPS = 1e-3          # loop.py:2146
KONTROLLE = "mirror1326"
KONTROLLE_ERWARTET = {"TMC212719", "TMC022675"}


def _z(v):
    return v if isinstance(v, (int, float)) and not isinstance(v, bool) else None


def _paar(label):
    """Ein Armpaar auswerten -> (naeher, gleich, weiter) als Kennungslisten."""
    B = _zeilen("%s_off" % label)
    C = _zeilen("%s_on" % label)
    if not B or not C:
        return None
    naeher, gleich, weiter, grenzfall = [], [], [], []
    for rc in sorted(set(B) & set(C)):
        if not B[rc].get("topo_correct_frame"):        # _valid, loop.py:2876
            continue
        gb, gc = _z(B[rc].get("manifold_gate")), _z(C[rc].get("manifold_gate"))
        if gb is None or gc is None or (gc - gb) <= SEVERE:
            continue
        # ===== DER ENTSCHEIDENDE SCHNITT: WUCHS DER MANIFOLD UEBERHAUPT? =============
        # (29.08.2026, nach der Widerlegung der ersten Fassung.)  Der erste Zensus warf
        # VERFEINERER und ENUMERATOREN in einen Topf.  Ein Verfeinerer aendert die Frames
        # selbst -- wird sein bestes Frame schlechter, ist das ECHTER Schaden, und genau
        # das kam heraus: bei unveraendertem Anker stammen 84,2 % der Torsteigerung aus
        # `best_frame_gate`, und nur 8 % dieser Systeme hatten ueberhaupt mehr Frames.
        # Der Kategorienfehler kann per Konstruktion NUR auftreten, wo der Manifold
        # WAECHST -- nur dann kann ein anderes Frame den Anker uebernehmen.  Alles andere
        # zu zaehlen verwaessert die Zahl bis zur Bedeutungslosigkeit.
        nfb, nfc = _z(B[rc].get("n_frames")), _z(C[rc].get("n_frames"))
        gewachsen = (nfb is not None and nfc is not None and nfc > nfb)
        if not gewachsen:
            continue
        rb, rk = _z(B[rc].get("best_valid_rmsd")), _z(C[rc].get("best_valid_rmsd"))
        if rb is None or rk is None:
            gleich.append(rc)                          # ohne RMSD nicht entscheidbar
        elif rk < rb - EPS:
            naeher.append(rc)
        elif rk > rb + EPS:
            weiter.append(rc)
        else:
            gleich.append(rc)
            # ⚠ DIE AUFLOESUNG IST DIE SCHWAECHE DIESER MESSUNG (29.08.2026).
            #   `best_valid_rmsd` steht auf DREI Nachkommastellen in den Zeilen (gemessen:
            #   nur 10 von 1318 tragen mehr), und EPS ist ebenfalls 1e-3.  Eine Verbesserung
            #   um genau eine Speicherstelle faellt damit in "gleich" statt in "naeher" --
            #   TMC020043 ist exakt dieser Fall (1,748 -> 1,747) und wird hier FALSCH einsortiert.
            #   Derselbe Grund, aus dem `_frame_switched` (loop.py:2154, `<  _bb - 1e-3`) die
            #   kleinste darstellbare Verbesserung per Konstruktion nie annehmen kann.
            #   Der Eimer "gleich" ist deshalb eine OBERGRENZE, kein Befund; wie viele davon
            #   auf der Grenze sitzen, steht unten.
            if rb != rk:
                grenzfall.append(rc)
    return naeher, gleich, weiter, grenzfall


def main() -> int:
    labels = sorted({f[len("rows_"):-len("_off.json")]
                     for f in os.listdir(ERG)
                     if f.startswith("rows_") and f.endswith("_off.json")})
    labels = [l for l in labels if os.path.exists(os.path.join(ERG, "rows_%s_on.json" % l))]

    ergebnisse = {}
    for l in labels:
        r = _paar(l)
        if r and (r[0] or r[1] or r[2]):
            ergebnisse[l] = r

    L = ["=" * 78,
         "WIE OFT SPERRT DAS TOR EIN SYSTEM, DAS DEM KRISTALL NAEHER GEKOMMEN IST?",
         "   NUR Systeme mit GEWACHSENEM Manifold -- nur dort kann der Anker wandern",
         "   good_regressions = Torstieg > %.1f bei gueltiger Grundlinie (loop.py:1900)" % SEVERE,
         "=" * 78, "",
         "  Armpaare mit beiden rows-Dateien   %4d" % len(labels),
         "  davon mit mindestens einer Sperre  %4d" % len(ergebnisse), "",
         "=" * 78, "SELBSTTEST: findet der Zensus den von Hand nachgerechneten Fall?", "=" * 78]

    if KONTROLLE not in ergebnisse:
        L += ["  ⛔ '%s' liefert keine Sperre -- der Zensus greift NICHT." % KONTROLLE,
              "     Ohne bestandene Kontrolle wird keine Rangfolge ausgegeben."]
        print("\n".join(L))
        return 1
    gefunden = set(ergebnisse[KONTROLLE][0])
    if gefunden != KONTROLLE_ERWARTET:
        L += ["  ⛔ '%s': erwartet %s, gefunden %s"
              % (KONTROLLE, sorted(KONTROLLE_ERWARTET), sorted(gefunden)),
              "     Der Zensus misst etwas anderes als die Handrechnung.",
              "     Keine Rangfolge -- eine Liste, der man nicht trauen kann, ist schaedlicher als keine."]
        print("\n".join(L))
        return 1
    L += ["  ✅ %s: %s -- genau die handgerechneten Systeme." % (KONTROLLE, sorted(gefunden)), ""]

    gb = sum(len(v[0]) for v in ergebnisse.values())
    gg = sum(len(v[1]) for v in ergebnisse.values())
    gs = sum(len(v[2]) for v in ergebnisse.values())
    gz = sum(len(v[3]) for v in ergebnisse.values())
    ges = gb + gg + gs
    L += ["=" * 78, "DAS ERGEBNIS UEBER ALLE PAARE", "=" * 78,
          "  gesperrte Systeme insgesamt        %5d" % ges,
          "  davon Anker NAEHER am Kristall     %5d   %5.1f %%   <== Kategorienfehler-Verdacht"
          % (gb, gb * 100.0 / max(ges, 1)),
          "  davon Anker unveraendert           %5d   %5.1f %%" % (gg, gg * 100.0 / max(ges, 1)),
          "  davon Anker WEITER weg             %5d   %5.1f %%   <== echte Verschlechterung"
          % (gs, gs * 100.0 / max(ges, 1)), "",
          "  ⚠ AUFLOESUNGSGRENZE geprueft, nicht behauptet: `best_valid_rmsd` steht auf DREI",
          "    Nachkommastellen und EPS ist ebenfalls 1e-3, eine Verbesserung um genau eine",
          "    Speicherstelle faellt also in 'unveraendert'.  Gemessen sitzen %d der %d dort" % (gz, gg),
          "    auf der Grenze -- der Eimer ist echt und nicht verdeckt.",
          "    (TMC020043, 1,748 -> 1,747, ist genau dieser Randfall, taucht hier aber NICHT auf:",
          "     sein Tor stieg nicht schwer, er blockierte ueber `tier2_regressed`.  Dort",
          "     verfehlte `_frame_switched` (loop.py:2154) ihn aus demselben Grund.)", "",
          "=" * 78, "JE LAUF (nur Paare mit mindestens einem naeheren Anker)", "=" * 78,
          "  %-30s %6s %6s %6s" % ("LAUF", "naeher", "gleich", "weiter")]
    for l, (b, g, s, _gz) in sorted(ergebnisse.items(), key=lambda kv: -len(kv[1][0])):
        if b:
            L.append("  %-30s %6d %6d %6d" % (l, len(b), len(g), len(s)))

    # ===== WAS TREIBT DIE SYSTEME MIT UNVERAENDERTEM ANKER? ==========================
    # Bei identischem besten Frame kann `_caq` nicht steigen -- es liest genau dieses
    # Frame.  Der Rest des Tors ist `best_frame_gate + 3*broken_frac + 2*n_missing_iso`
    # (loop.py:1877-1879).  Die beiden hinteren sind ZAEHLUNGEN UEBER DEN MANIFOLD: waechst
    # er, koennen beide steigen, ohne dass ein einziges Frame schlechter geworden waere.
    # Genau das beschreibt loop.py bei den `sev_cosmetic` selbst (TMC203427: best_frame
    # 4,0 -> 0,0, aber n_isomers_missing 0 -> 37 und damit Tor 7 -> 74) -- dort aber nur
    # fuer Systeme OHNE gueltige Grundlinie.  Hier wird gemessen, wie oft dasselbe die
    # Systeme MIT gueltiger Grundlinie trifft, die also blockieren.
    _anteil = {"best_frame": 0.0, "broken": 0.0, "missing_iso": 0.0, "rest_caq": 0.0}
    _n_zerlegt = 0
    _wachstum = 0
    for l, (b, g, s, _gz) in ergebnisse.items():
        B = _zeilen("%s_off" % l)
        C = _zeilen("%s_on" % l)
        if not B or not C:
            continue
        for rc in g:
            if rc not in B or rc not in C:
                continue
            def _d(k, f=1.0):
                a, z = _z(B[rc].get(k)), _z(C[rc].get(k))
                return (z - a) * f if (a is not None and z is not None) else 0.0

            def _frac():
                out = []
                for R in (B[rc], C[rc]):
                    nf, nb = _z(R.get("n_frames")), _z(R.get("n_broken_frames"))
                    out.append((nb / nf) if (nf and nb is not None) else None)
                return (out[1] - out[0]) if None not in out else 0.0
            gd = _d("manifold_gate")
            if gd <= 0:
                continue
            bfg, brk = _d("best_frame_gate"), 3.0 * _frac()
            mis = 2.0 * _d("n_isomers_missing")
            _anteil["best_frame"] += max(0.0, bfg)
            _anteil["broken"] += max(0.0, brk)
            _anteil["missing_iso"] += max(0.0, mis)
            _anteil["rest_caq"] += max(0.0, gd - bfg - brk - mis)
            _n_zerlegt += 1
            if (_z(C[rc].get("n_frames")) or 0) > (_z(B[rc].get("n_frames")) or 0):
                _wachstum += 1
    _sum = sum(_anteil.values()) or 1.0
    L += ["", "=" * 78,
          "WORAN LIEGT ES BEI DEN %d MIT UNVERAENDERTEM ANKER?" % gg,
          "   Tor = best_frame_gate + 3*broken_frac + 2*n_missing_iso + 2*caq",
          "=" * 78,
          "  zerlegte Systeme                   %5d" % _n_zerlegt,
          "  davon mit GEWACHSENEM Manifold     %5d   %5.1f %%"
          % (_wachstum, _wachstum * 100.0 / max(_n_zerlegt, 1)), ""]
    for k, name in (("missing_iso", "2 * n_isomers_missing"), ("broken", "3 * broken_frac"),
                    ("best_frame", "best_frame_gate"), ("rest_caq", "Rest (= 2 * caq)")):
        L.append("  %-24s %8.1f Torpunkte  %5.1f %% der Steigerung"
                 % (name, _anteil[k], _anteil[k] * 100.0 / _sum))
    L += ["",
          "  ⚠ `n_isomers_missing` und `broken_frac` sind ZAEHLUNGEN UEBER DEN MANIFOLD.",
          "    Waechst er, koennen beide steigen, OHNE dass ein Frame schlechter wurde --",
          "    loop.py nennt genau das bei den `sev_cosmetic` selbst eine Luecke, die",
          "    SICHTBAR wird, keine Regression (TMC203427, n_isomers_missing 0 -> 37).",
          "    Dort gilt die Nachsicht aber nur fuer Systeme OHNE gueltige Grundlinie."]

    L += ["", "=" * 78, "WIE DAMIT UMZUGEHEN IST", "=" * 78,
          "  ⚠️ EIN NAEHERER ANKER IST KEIN FREIBRIEF.  Ein Mechanismus kann den Anker",
          "     verbessern UND echte Qualitaet zerstoeren.  Diese Liste TRIAGIERT.",
          "  ✅ ENTSCHIEDEN wird je Lauf mit DELFIN_EYE_BV_MANIFOLD_MIN=1: minimiert die",
          "     Achsen ueber den MANIFOLD statt ueber ein Frame.  Bleibt die Sperre stehen,",
          "     ist sie echt.",
          "  📌 Der Schutz EXISTIERT bereits -- `_frame_switched` (loop.py:2148), aber nur",
          "     an `tier2_regressed` (:2810).  `good_regressions` (:2899) hat ihn nicht."]

    text = "\n".join(L)
    print(text)
    ziel = os.path.join(ERG, "ankerwanderung_zensus.txt")
    try:
        open(ziel, "w").write(text + "\n")
        print("\n[geschrieben] %s" % ziel)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
