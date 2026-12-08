"""WIRD DAS TOR AUF TMC211423 UND TMC085227 FEUERN?  Vorhersage, 30 h vor den Daten.

Die Vorregistrierung von `pairgate6k` verlangt, dass das Tor TMC211423 und TMC085227
repariert -- die zwei Systeme, an denen `bbre6k` haengt.  Beide liegen auf
Poolzeile 5750 und 4670 und sind noch nicht gebaut.

Warten muss man darauf nicht.  Das Torkriterium `_neues_paar_zu_eng(syms, P,
base_P)` ist eine REINE FUNKTION, und die angehaengten Frames von `bbre6k`
liegen vollstaendig auf der Platte.  Also wird die Funktion des Tores auf genau
diese Frames angewandt -- nicht nachgebaut, sondern importiert.

    Tor feuert auf System X  <=>  mindestens ein von REEMBED angehaengtes Frame
                                  laesst `_neues_paar_zu_eng` True zurueckgeben

ZUERST VALIDIEREN, DANN VORHERSAGEN.  Auf den 194 Schadenssystemen ist die
Antwort schon bekannt (`pairgate6k` hat sie im Teilbau gebaut: 31 feuern, 163
nicht).  Reproduziert der Vorhersager diese Aufteilung, ist er brauchbar; tut
er es nicht, ist die Vorhersage fuer TMC211423 und TMC085227 wertlos und das ist der
Befund.

⚠️ DIE GRENZE DER METHODE, vorab benannt: das Tor wirkt im BAU auf die Frames,
   die derselbe Lauf erzeugt.  Der Bau ist nicht deterministisch -- gemessen
   12,7 % der Reichweitensysteme unterscheiden sich zwischen zwei Laeufen
   (Register #298).  Der Vorhersager rechnet auf den Frames von `bbre6k`;
   `pairgate6k` baut eigene.  Er sagt also voraus, was das Tor GETAN HAETTE,
   nicht mit Sicherheit, was es TUN WIRD.

    python3 harness/torvorhersage.py bbre6k pairgate6k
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

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bauervergleich_paarweise import _zeilen  # noqa: E402
from flagisolation import R, _arm, _netto  # noqa: E402

sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
from find_isomer_coverage import parse_multiframe_xyz  # noqa: E402

# Der Baum DES LAUFS, aus der Warteschlangenzeile belegt.
sys.path.insert(0, _paper_path("DELFIN_dev"))
from delfin.manta.converter_backend import _neues_paar_zu_eng  # noqa: E402


def _frames_mit_etikett(pfad):
    aus = []
    for kopf, at in parse_multiframe_xyz(pfad):
        teile = kopf.split()
        aus.append((teile[-1] if teile else "", at))
    return aus

def _warum(la):
    """WARUM verwirft das Tor?  Die ausloesenden Paare, klassifiziert.

    ANLASS (05.09.2026).  Die Schwellensimulation zeigt: wenn das Tor feuert,
    verwirft es im MEDIAN den GANZEN Zuwachs des Systems -- bei jeder Schwelle.
    Es ist damit kein Filter, sondern ein Umschalter zurueck auf den Champion.
    Bevor man an der Schwelle dreht, muss die Frage beantwortet sein, WELCHE
    Paare es ausloesen.

    DIE HYPOTHESE, vor der Messung benannt: das Auge nimmt zwei Ausnahmen, die
    der Bauer NICHT hat -- `_is_hbond` und `_is_cis_donor` (zwei Donoren am
    SELBEN Metall stehen cis und sind legitim nah, `find_inter_ligand_clash.py:486`).
    Der Bauer ueberspringt H ganz, also ist die H-Bruecke fuer ihn gegenstandslos;
    die cis-Donoren aber nicht.  Ist ein grosser Teil der ausloesenden Paare
    cis-Donor, dann verwirft das Tor legitime Geometrie, und der Fix ist nicht
    eine andere Schwelle, sondern DIESELBE Ausnahme wie beim Schiedsrichter.

    ⚠️ Faellt die Hypothese (wenige cis-Donoren), ist das ein Befund gegen mich:
       dann sind die Anhaengungen wirklich so eng wie gemessen, und die
       Vollkassierung ist inhaltlich richtig.
    """
    import collections
    import delfin.manta.converter_backend as _cb
    _COORD_MAX = 2.95                  # Wortgleich aus find_inter_ligand_clash.py:471
    Aoff, Aon = _arm(la, "off"), _arm(la, "on")
    Zoff, Zon = _zeilen(la + "_off"), _zeilen(la + "_on")
    schaden = [rc for rc in sorted(set(Zoff) & set(Zon))
               if Zoff[rc].get("broken_frac") is not None
               and Zon[rc].get("broken_frac") is not None
               and float(Zon[rc]["broken_frac"]) > float(Zoff[rc]["broken_frac"]) + 1e-9]
    klasse = collections.Counter()
    paare = collections.Counter()
    n_frames = 0
    for rc in schaden:
        if rc not in Aoff or rc not in Aon:
            continue
        basis = dict(_frames_mit_etikett(Aoff[rc]))
        for lab, at in _frames_mit_etikett(Aon[rc]):
            if lab in basis or "-reembed" not in lab:
                continue
            stamm = lab.rsplit("-reembed", 1)[0]
            if stamm not in basis or len(basis[stamm]) != len(at):
                continue
            syms = [a[0] for a in at]
            P = np.array([[a[1], a[2], a[3]] for a in at], dtype=float)
            BP = np.array([[a[1], a[2], a[3]] for a in basis[stamm]], dtype=float)
            paar = _neues_paar_zu_eng(syms, P, BP, bericht=True)
            if not paar:
                continue
            n_frames += 1
            i, j = paar
            met = [k for k, s in enumerate(syms) if _cb._bd._is_metal(s)]
            ci = {m for m in met if np.linalg.norm(P[i] - P[m]) < _COORD_MAX}
            cj = {m for m in met if np.linalg.norm(P[j] - P[m]) < _COORD_MAX}
            klasse["cis-Donor (gemeinsames Metall)" if (ci & cj)
                   else "einer am Metall" if (ci or cj)
                   else "keiner am Metall"] += 1
            paare["-".join(sorted((syms[i], syms[j])))] += 1
    print("\n=== WARUM DAS TOR VERWIRFT -- %d verworfene Frames auf %d Schadenssystemen ==="
          % (n_frames, len(schaden)))
    for k, n in klasse.most_common():
        print("   %-34s %5d  (%.1f %%)" % (k, n, 100.0 * n / max(1, n_frames)))
    print("\n   haeufigste Elementpaare:")
    for k, n in paare.most_common(12):
        print("     %-10s %5d" % (k, n))



def _tor_wuerde_feuern(pfad_off, pfad_on):
    """(feuert, n_angehaengt, n_verworfen) -- die Torfunktion selbst befragt."""
    basis = dict(_frames_mit_etikett(pfad_off))
    n_neu = n_weg = 0
    for lab, at in _frames_mit_etikett(pfad_on):
        if lab in basis or "-reembed" not in lab:
            continue
        stamm = lab.rsplit("-reembed", 1)[0]
        if stamm not in basis:
            continue                      # ohne Basis wird NICHT geurteilt
        b = basis[stamm]
        if len(b) != len(at):
            continue
        n_neu += 1
        syms = [a[0] for a in at]
        P = np.array([[a[1], a[2], a[3]] for a in at], dtype=float)
        BP = np.array([[a[1], a[2], a[3]] for a in b], dtype=float)
        if _neues_paar_zu_eng(syms, P, BP):
            n_weg += 1
    return (n_weg > 0), n_neu, n_weg


def _breite(la):
    """IST DAS TOR ZU BREIT?  Die zweite Haelfte der Vorregistrierung.

    Vorregistriert ist: "faellt capability, ccdc_backbone oder
    ccdc_arrangement, ist das Tor zu breit und die Zeile faellt."  Mit einem
    Vorhersager, der 197 von 197 trifft, ist das VOR dem Verdikt pruefbar:
    fuer jedes System, auf dem REEMBED etwas GEWONNEN hat, sagt die Torfunktion,
    ob sie genau die Frames wieder wegnimmt.

    Gemessen werden die drei vorregistrierten Groessen plus die Isomerzahl:
        ccdc_backbone_realized     false -> true    = Gewinn
        ccdc_arrangement_realized  false -> true    = Gewinn
        n_isomers_built            steigt           = Gewinn
        best_valid_rmsd            faellt um > 1e-3 = Gewinn

    ⚠️ Ein Gewinn auf einem System, dessen angehaengte Frames das Tor
       VOLLSTAENDIG verwirft, ist zurueckgegeben -- dort ist das Tor zu breit.
       Verwirft es nur einen Teil, ist die Aussage offen: der Gewinn kann auf
       einem ueberlebenden Frame sitzen.  Beides wird GETRENNT gezaehlt, nicht
       zu einer Zahl verschmolzen.
    """
    Aoff, Aon = _arm(la, "off"), _arm(la, "on")
    Zoff, Zon = _zeilen(la + "_off"), _zeilen(la + "_on")

    def _gewinne(rc):
        a, b = Zoff.get(rc), Zon.get(rc)
        if not a or not b:
            return []
        g = []
        for f in ("ccdc_backbone_realized", "ccdc_arrangement_realized"):
            if a.get(f) is False and b.get(f) is True:
                g.append(f)
        ia, ib = a.get("n_isomers_built"), b.get("n_isomers_built")
        if isinstance(ia, (int, float)) and isinstance(ib, (int, float)) and ib > ia:
            g.append("n_isomers_built %d->%d" % (ia, ib))
        ra, rb = a.get("best_valid_rmsd"), b.get("best_valid_rmsd")
        if isinstance(ra, (int, float)) and isinstance(rb, (int, float)) and rb < ra - 1e-3:
            g.append("best_valid_rmsd %.3f->%.3f" % (ra, rb))
        return g

    kandidaten = [rc for rc in sorted(set(Zoff) & set(Zon))
                  if rc in Aoff and rc in Aon and _gewinne(rc)]
    print("\n=== IST DAS TOR ZU BREIT?  (Systeme mit GEWINN unter %s: %d) ==="
          % (la, len(kandidaten)))
    voll, teil, still, kein_anhang = [], [], [], 0
    for rc in kandidaten:
        try:
            feuert, n_neu, n_weg = _tor_wuerde_feuern(Aoff[rc], Aon[rc])
        except Exception:
            continue
        if not n_neu:
            kein_anhang += 1
        elif not feuert:
            still.append(rc)
        elif n_weg == n_neu:
            voll.append((rc, n_neu, _gewinne(rc)))
        else:
            teil.append((rc, n_neu, n_weg, _gewinne(rc)))
    n = len(voll) + len(teil) + len(still)
    print("  Tor still, Gewinn bleibt                     %4d (%.1f %%)"
          % (len(still), 100.0 * len(still) / max(1, n)))
    print("  Tor verwirft NUR EINEN TEIL, Aussage offen   %4d (%.1f %%)"
          % (len(teil), 100.0 * len(teil) / max(1, n)))
    print("  Tor verwirft ALLES -> GEWINN ZURUECKGEGEBEN  %4d (%.1f %%)"
          % (len(voll), 100.0 * len(voll) / max(1, n)))
    if kein_anhang:
        print("  (ohne angehaengte Frames, nicht gewertet: %d)" % kein_anhang)
    for rc, n_neu, g in voll[:15]:
        print("    ZURUECKGEGEBEN %-8s %2d Frames weg   %s" % (rc, n_neu, "; ".join(g)))
    for rc, n_neu, n_weg, g in teil[:8]:
        print("    teilweise      %-8s %2d von %2d weg   %s" % (rc, n_weg, n_neu, "; ".join(g)))


def _frames_einzeln(la, rc):
    """JE ANGEHAENGTES FRAME: verwirft das Tor es, und ist es ueberhaupt eng?

    Fuer TMC211423 gebraucht, den einzigen der drei Sperrer mit einer TEIL-
    verwerfung (12 von 14 vorhergesagt).  Die Frage hinter der Frage: tragen
    die UEBERLEBENDEN Frames noch eine neue Enge?  Wenn nein, ist die Chance
    gross, dass der Sperrterm verschwindet; wenn ja, bleibt er wahrscheinlich.

    ⚠️ "Eng" wird hier an der AUGENSCHWELLE 0,70 gemessen (der verdrahtete
       Detektor, full_verdict.py:1531), nicht an der Torschwelle 0,65 -- sonst
       misst man das Tor mit seinem eigenen Massstab und lernt nichts.
    ⚠️ Das ersetzt KEIN Augenurteil.  `broken` ist eine Augengroesse ueber viele
       Detektoren; hier wird EIN Kanal nachgerechnet, der bei diesem Mechanismus
       der dominante ist (`intclash_pair`).
    """
    from torluecke import _matrizen, AUGE_FAKTOR  # noqa: E402
    Aoff, Aon = _arm(la, "off"), _arm(la, "on")
    if rc not in Aoff or rc not in Aon:
        print("%s fehlt in %s" % (rc, la))
        return
    basis = dict(_frames_mit_etikett(Aoff[rc]))
    print("\n=== %s in %s: jedes angehaengte Frame einzeln ===" % (rc, la))
    print("%-28s %-14s %s" % ("Frame", "Tor", "neue Enge unter 0,70 vdW"))
    ueber = []
    for lab, at in _frames_mit_etikett(Aon[rc]):
        if lab in basis or "-reembed" not in lab:
            continue
        stamm = lab.rsplit("-reembed", 1)[0]
        if stamm not in basis or len(basis[stamm]) != len(at):
            print("%-28s %-14s (keine Basis, wird nicht geurteilt)" % (lab, "-"))
            continue
        syms = [a[0] for a in at]
        P = np.array([[a[1], a[2], a[3]] for a in at], float)
        B = np.array([[a[1], a[2], a[3]] for a in basis[stamm]], float)
        verworfen = _neues_paar_zu_eng(syms, P, B)
        ist_h, ist_m, VDW, ID = _matrizen(syms)
        D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
        DB = np.linalg.norm(B[:, None, :] - B[None, :, :], axis=-1)
        oben = np.triu(np.ones_like(D, bool), 1)
        schwer = ~(ist_m[:, None] | ist_m[None, :]) & ~(ist_h[:, None] | ist_h[None, :])
        neu = (D < AUGE_FAKTOR * VDW) & (DB >= AUGE_FAKTOR * VDW) & oben & schwer
        n_eng = int(neu.sum())
        # DURCH WELCHES LOCH?  A = unter 1,30*ideal, als Bindung abgetan.
        # C = zwischen Torschwelle 0,65 und Augenschwelle 0,70.
        from torluecke import GEBUNDEN as _GEB
        from delfin.manta.converter_backend import _IL_CLASH_FACTOR
        _tor_tgt = _IL_CLASH_FACTOR * VDW
        n_A = int((neu & (D < _GEB * ID)).sum())
        n_C = int((neu & (D >= _tor_tgt)).sum())
        n_B = n_eng - n_A - n_C
        loch = " ".join(x for x in
                        ("A%d" % n_A if n_A else "", "B%d" % n_B if n_B else "",
                         "C%d" % n_C if n_C else "") if x)
        print("%-28s %-14s %s"
              % (lab, "VERWIRFT" if verworfen else "laesst durch",
                 ("%d neue enge Paare  [%s]" % (n_eng, loch)) if n_eng else "keine"))
        if not verworfen:
            ueber.append((lab, n_eng))
    if ueber:
        print("\nUEBERLEBENDE Frames: %d" % len(ueber))
        rein = [l for l, n in ueber if n == 0]
        print("  davon OHNE neue Enge: %d von %d" % (len(rein), len(ueber)))
        if len(rein) == len(ueber):
            print("  ⇒ kein ueberlebendes Frame traegt eine neue Enge im "
                  "dominanten Kanal.")
        else:
            print("  ⇒ mindestens ein ueberlebendes Frame traegt eine neue "
                  "Enge -- der Sperrterm kann bleiben.")


def _simuliere(la, lb, faktor):
    """WAS KOSTET UND WAS BRINGT DIE SCHWELLE 0,65 -> 0,70?

    `_neues_paar_zu_eng` liest `_IL_CLASH_FACTOR` als Modulglobale.  Hier wird
    sie IM EIGENEN PROZESS umgesetzt -- die Datei im Baum bleibt unangetastet,
    es wird nichts geschrieben und nichts eingereiht.  Das ist eine Simulation,
    kein Eingriff.

    Gemessen wird gegen beide Haelften der Vorregistrierung zugleich:
      NUTZEN  wie viele der 194 Schadenssysteme (broken_frac steigt) heilt das
              Tor bei diesem Faktor?
      PREIS   wie viele der 151 Gewinnsysteme verlieren ihren Gewinn ganz?
    """
    import delfin.manta.converter_backend as _cb
    alt = _cb._IL_CLASH_FACTOR
    Aoff, Aon = _arm(la, "off"), _arm(la, "on")
    Zoff, Zon = _zeilen(la + "_off"), _zeilen(la + "_on")

    schaden = set()
    for rc in set(Zoff) & set(Zon):
        a, b = Zoff[rc].get("broken_frac"), Zon[rc].get("broken_frac")
        if a is not None and b is not None and float(b) > float(a) + 1e-9:
            schaden.add(rc)
    gewinn = []
    for rc in sorted(set(Zoff) & set(Zon)):
        a, b = Zoff[rc], Zon[rc]
        g = any(a.get(f) is False and b.get(f) is True
                for f in ("ccdc_backbone_realized", "ccdc_arrangement_realized"))
        ia, ib = a.get("n_isomers_built"), b.get("n_isomers_built")
        g = g or (isinstance(ia, (int, float)) and isinstance(ib, (int, float)) and ib > ia)
        ra, rb = a.get("best_valid_rmsd"), b.get("best_valid_rmsd")
        g = g or (isinstance(ra, (int, float)) and isinstance(rb, (int, float))
                  and rb < ra - 1e-3)
        if g and rc in Aoff and rc in Aon:
            gewinn.append(rc)

    print("\n=== SIMULATION der Torschwelle (Datei UNVERAENDERT) ===")
    print("%-8s %-34s %-34s %s" % ("Faktor", "Tor FEUERT auf Schadenssystemen",
                                   "nimmt Gewinn ganz zurueck", "TMC211423"))
    try:
        for f in faktor:
            _cb._IL_CLASH_FACTOR = f
            n_heil = 0
            # ⚠️ "FEUERT" IST NICHT "HEILT" (05.09.2026).  Die Spaltenueberschrift
            #    dieser Tabelle hiess bis heute "heilt", gezaehlt wurde aber nur, OB
            #    das Tor auf dem System anschlaegt.  Ein Tor, das 1 von 14 kaputten
            #    Anhaengungen verwirft, stand damit in derselben Spalte wie eines,
            #    das 12 von 14 verwirft.  Das ist genau die Sorte Zahl, die groesser
            #    aussieht als die Messung -- also wird jetzt die VERWORFENE ANTEIL
            #    mitgezaehlt und ihre Verteilung ausgewiesen.
            _anteile = []
            for rc in sorted(schaden):
                if rc in Aoff and rc in Aon:
                    try:
                        feuert, n_neu, n_weg = _tor_wuerde_feuern(Aoff[rc], Aon[rc])
                    except Exception:
                        continue
                    if feuert and n_neu:
                        _anteile.append(n_weg / float(n_neu))
            _anteile.sort()
            def _q(p):
                return _anteile[min(len(_anteile) - 1, int(p * len(_anteile)))] if _anteile else 0.0
            _voll_schaden = sum(1 for a in _anteile if a >= 0.999)
            for rc in sorted(schaden):
                if rc in Aoff and rc in Aon:
                    try:
                        feuert, _, _ = _tor_wuerde_feuern(Aoff[rc], Aon[rc])
                    except Exception:
                        continue
                    n_heil += 1 if feuert else 0
            n_voll = 0
            for rc in gewinn:
                try:
                    feuert, n_neu, n_weg = _tor_wuerde_feuern(Aoff[rc], Aon[rc])
                except Exception:
                    continue
                if feuert and n_neu and n_weg == n_neu:
                    n_voll += 1
            gb = ""
            if "TMC211423" in Aoff and "TMC211423" in Aon:
                _f, _n, _w = _tor_wuerde_feuern(Aoff["TMC211423"], Aon["TMC211423"])
                gb = "%d von %d verworfen%s" % (_w, _n,
                                                "  VOLLKASSIERUNG" if _w == _n else "")
            print("%-8.2f %-34s %-34s %s"
                  % (f, "%d von %d (%.1f %%)" % (n_heil, len(schaden),
                                                 100.0 * n_heil / max(1, len(schaden))),
                     "%d von %d (%.1f %%)" % (n_voll, len(gewinn),
                                              100.0 * n_voll / max(1, len(gewinn))),
                     gb))
            # Die Verteilung des VERWORFENEN ANTEILS -- die Zahl, die "feuert"
            # von "heilt" trennt.  Median und Viertelwerte, plus wie oft der
            # ganze Zuwachs eines Schadenssystems faellt.
            print("           verworfener Anteil auf den feuernden Schadenssystemen: "
                  "p25 %.2f  MEDIAN %.2f  p75 %.2f  |  ganz kassiert %d von %d"
                  % (_q(0.25), _q(0.50), _q(0.75), _voll_schaden, len(_anteile)))
    finally:
        _cb._IL_CLASH_FACTOR = alt
    print("\n(zurueckgesetzt auf %.2f -- der Baum wurde nicht angefasst)" % alt)


if __name__ == "__main__":
    la, lb = sys.argv[1], sys.argv[2]
    if "--simuliere" in sys.argv:
        _simuliere(la, lb, [0.65, 0.68, 0.70, 0.72])
        sys.exit(0)
    if "--frames" in sys.argv:
        for _rc in [a for a in sys.argv[2:] if a.isupper() and len(a) >= 6]:
            _frames_einzeln(la, _rc)
        sys.exit(0)
    if "--warum" in sys.argv:
        _warum(la)
        raise SystemExit(0)
    if "--breite" in sys.argv:
        _breite(la)
        sys.exit(0)
    Aoff, Aon = _arm(la, "off"), _arm(la, "on")

    Zoff, Zon = _zeilen(la + "_off"), _zeilen(la + "_on")
    schaden = set()
    for rc in set(Zoff) & set(Zon):
        a, b = Zoff[rc].get("broken_frac"), Zon[rc].get("broken_frac")
        if a is not None and b is not None and float(b) > float(a) + 1e-9:
            schaden.add(rc)

    kl = _netto(la, lb, nur=schaden)
    tor = {z[0]: k for k, v in kl.items() for z in v}
    beobachtet = {rc: (k in ("Vollkassierung", "selektive Heilung"))
                  for rc, k in tor.items() if k != "Mechanismus haengt nichts an"}

    print("\n=== VALIDIERUNG: sagt die Torfunktion die beobachtete Aufteilung vorher? ===")
    tp = fp = tn = fn = 0
    fehler = []
    for rc, ist in sorted(beobachtet.items()):
        if rc not in Aoff or rc not in Aon:
            continue
        try:
            soll, n_neu, n_weg = _tor_wuerde_feuern(Aoff[rc], Aon[rc])
        except Exception:
            continue
        if soll and ist:
            tp += 1
        elif soll and not ist:
            fp += 1
            fehler.append((rc, "vorhergesagt FEUERT, beobachtet still", n_neu, n_weg))
        elif not soll and ist:
            fn += 1
            fehler.append((rc, "vorhergesagt still, beobachtet FEUERT", n_neu, n_weg))
        else:
            tn += 1
    n = tp + fp + tn + fn
    print("  richtig FEUERT %4d    falsch FEUERT %4d" % (tp, fp))
    print("  richtig still  %4d    falsch still  %4d" % (tn, fn))
    print("  Trefferquote: %d von %d = %.1f %%" % (tp + tn, n, 100.0 * (tp + tn) / max(1, n)))
    for f in fehler[:12]:
        print("    %-8s %-42s angehaengt %3d, Tor wuerde verwerfen %3d" % f)

    print("\n=== VORHERSAGE fuer die vorregistrierten Systeme ===")
    for rc in ("TMC211423", "TMC085227", "TMC044209"):
        if rc not in Aoff or rc not in Aon:
            print("%-8s nicht in %s" % (rc, la))
            continue
        soll, n_neu, n_weg = _tor_wuerde_feuern(Aoff[rc], Aon[rc])
        gebaut = (R / ("archive_%s_on" % lb) / (rc + ".xyz")).exists()
        print("%-8s angehaengt %3d   Tor verwirft %3d   -> %s   (in %s schon gebaut: %s)"
              % (rc, n_neu, n_weg,
                 "TOR FEUERT" if soll else "TOR BLEIBT STILL", lb,
                 "ja" if gebaut else "nein"))
