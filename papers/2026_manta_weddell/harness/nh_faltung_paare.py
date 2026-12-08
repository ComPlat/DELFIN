#!/usr/bin/env python
"""NHR2-FALTUNG: traegt der Bau BEIDE relativen Konfigurationen oder nur EINE?

ANLASS (Nutzer 27.08.2026, TMC090322): *"hier O-M-O trans aber die NHR2 da fehlen
wieder die entsprechenden Faltungen und prochiralen Koordinaten, die Hs der
beiden muessen trans stehen, es gibt nur cis."*

WAS HIER GEFRAGT WIRD.  Ein koordinierter sekundaerer Amin-Stickstoff (N mit
genau EINEM H, zwei Kohlenstoffen und dem Metall) ist ein Stereozentrum, das es
OHNE das Metall nicht gibt.  Bei ZWEI solchen Donoren gibt es zwei
DIASTEREOMERE, nicht zwei Enantiomere:

    (R,R) / (S,S)  ->  gleiche Vorzeichen  ->  "syn"    die H zeigen gleichsinnig
    (R,S) / (S,R)  ->  verschiedene         ->  "anti"   die H zeigen gegensinnig

⚠️ DER SPIEGEL HILFT HIER NICHT.  Eine Gesamtspiegelung bildet (R,R) auf (S,S)
   ab -- also syn auf syn.  Sie erreicht anti NIE.  Genau das steht im Modulkopf
   von `_mirror_enum`: "verbindet RR<->SS, nicht RR<->RS".  Gebraucht wird ein
   PRODUKT je Zentrum, keine globale Zweierwahl.

⚠️ ABGRENZUNG ZU `prochiral_zensus.py`.  Jener zaehlt aus dem SMILES-GRAPHEN,
   wieviele Systeme ueberhaupt ein solches Zentrum tragen -- der NENNER.  Dieser
   hier liest die GEBAUTE GEOMETRIE und fragt, welche Faltung tatsaechlich
   realisiert wurde.  Zwei Instrumente, verschiedene Fragen; deshalb heissen die
   Funktionen hier anders (`_faltzentren_geom`), damit niemand sie verwechselt.

GEMESSEN MIT DEM AUGE SELBST.  `_stereo_kind` und `_nh_sign` sind die Detektoren,
die `find_isomer_coverage` fuer den realisierten Fingerabdruck benutzt (im
Champion: loop.py:1356 setzt DELFIN_EYE_NH_STEREO=1, :1357 STEREO_G15=1).  Ein
nachgebauter Vorzeichenrechner wuerde eine ANDERE Faltung messen als die, um die
es geht.  Der Frameleser wird aus `spiegel_isometrie` IMPORTIERT.

DREI TEILE
  A  ein System (Vorgabe TMC090322): alle Bau-Frames, Vorzeichenmuster je Frame
  B  derselbe Test auf dem KRISTALL (csd_fetched) -- welches Muster ist echt?
  C  REICHWEITE ueber das ganze Archiv: wie viele Systeme haben >=2 solcher
     Zentren, und auf wie vielen traegt der Bau nur EIN Muster?

⚠️ Teil C liest je System NUR das erste Frame fuer die ZAEHLUNG der Zentren und
   ALLE Frames nur fuer die Stichprobe -- sonst laeuft es Stunden.  Beide Zahlen
   werden getrennt ausgewiesen, nie vermischt.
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

import collections
import math
import os
import sys

import numpy as np

sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/weddell", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))

# Das Auge urteilt im Champion mit diesen beiden Schaltern -- also messen wir
# auch so.  Ohne sie misst man eine andere Faltung als die, die das Auge sieht.
os.environ.setdefault("DELFIN_EYE_NH_STEREO", "1")
os.environ.setdefault("DELFIN_EYE_STEREO_G15", "1")
os.environ.setdefault("DELFIN_EYE_COVALENT_BONDS", "1")

try:
    from find_isomer_coverage import (_find_metal, _find_donors,
                                      _nonmetal_graph, _stereo_kind, _nh_sign,
                                      _STEREO_G15)
except Exception as exc:                                   # pragma: no cover
    print("Import des Augendetektors scheitert: %s" % exc)
    sys.exit(2)

try:
    from spiegel_isometrie import _frames
except Exception as exc:                                   # pragma: no cover
    print("Import des Frameleser scheitert: %s" % exc)
    sys.exit(2)

RES = _paper_path("MANTA2/results", workspace=True)
ARCHIV = os.path.join(RES, "archive_mclen6k_on")
# ⚠️ Die Kristalle liegen unter ccdc/csd_fetched (25 243 Dateien), NICHT unter
# results/csd_fetched -- dort gibt es kein einziges xyz.  Der erste Lauf meldete
# deshalb "DATEI FEHLT" und haette wie ein fehlender Kristall ausgesehen.
KRISTALL = _paper_path("MANTA2/ccdc/csd_fetched", workspace=True)
AUS = os.path.join(RES, "nh_faltung_paare.txt")
STICHPROBE = 400          # Systeme fuer den teuren Alle-Frames-Test


def _faltzentren_geom(atome):
    """[(donorindex, art)] der koordinationserzeugten Stereozentren EINES FRAMES.

    Dieselbe Vorauswahl wie das Auge: Metall -> Donoren -> `_stereo_kind` mit
    der G15-Elementzeile.  Arbeitet auf KOORDINATEN, nicht auf dem SMILES-Graph
    (das ist `prochiral_zensus._zentren`)."""
    mi = _find_metal(atome)
    if mi is None:
        return None, None, None
    donors = _find_donors(atome, mi)
    nb = _nonmetal_graph(atome)
    zs = []
    for d in donors:
        k = _stereo_kind(atome, d, nb, _STEREO_G15)
        if k is not None:
            zs.append((d, k[0]))
    return mi, nb, zs


def _muster(atome, mi, nb, donorliste):
    """Vorzeichenkette ueber die FESTE Donorliste -- vergleichbar ueber Frames."""
    return "".join(_nh_sign(atome, mi, d, nb) or "0" for d in donorliste)


def _art(muster):
    """syn = alle Vorzeichen gleich, anti = gemischt."""
    kern = muster.replace("0", "")
    if len(kern) < 2:
        return "unbestimmt"
    return "syn" if len(set(kern)) == 1 else "anti"


def _hh_torsion(atome, nb, d1, d2):
    """ZWEITES INSTRUMENT: der Diederwinkel H-N...N-H um die N...N-Achse.

    ⚠️ WARUM UEBERHAUPT EIN ZWEITES.  `_nh_sign` liefert einen
    CHIRALITAETSDESKRIPTOR (R/S), keine Lagebeschreibung.  Zwei durch eine C2
    verbundene Zentren tragen DASSELBE Vorzeichen -- ob die beiden H dabei
    geometrisch "cis" oder "trans" stehen, sagt das Vorzeichen NICHT.  Der
    Nutzer fragt aber genau in dieser Sprache ("die Hs muessen trans stehen").
    Der Diederwinkel ist die Groesse, die er meint: nahe 0 Grad = H auf
    derselben Seite (cis), nahe 180 Grad = gegenueber (trans).

    Beide Instrumente werden NEBENEINANDER ausgewiesen, nie gegeneinander
    aufgerechnet -- widersprechen sie sich, IST das der Befund."""
    h1 = [x for x in nb.get(d1, ()) if atome[x][0] == "H"]
    h2 = [x for x in nb.get(d2, ()) if atome[x][0] == "H"]
    if not h1 or not h2:
        return None
    P = np.array([[atome[i][1], atome[i][2], atome[i][3]]
                  for i in (h1[0], d1, d2, h2[0])], float)
    b1, b2, b3 = P[1] - P[0], P[2] - P[1], P[3] - P[2]
    l2 = float(np.linalg.norm(b2))
    if l2 < 1e-9:
        return None
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    x = float(np.dot(n1, n2))
    y = float(np.dot(np.cross(n1, b2), n2)) / l2
    if abs(x) < 1e-12 and abs(y) < 1e-12:
        return None
    return abs(math.degrees(math.atan2(y, x)))


def _faltmuster_datei(pfad, kopf, L, alle=True):
    """Teil A/B: Vorzeichenmuster ueber alle Frames einer Datei."""
    if not os.path.isfile(pfad):
        L.append("  %s: DATEI FEHLT (%s)" % (kopf, pfad))
        return None
    fr = _frames(pfad)
    if not fr:
        L.append("  %s: keine Frames lesbar" % kopf)
        return None
    mi, nb, zs = _faltzentren_geom(fr[0][1])
    if mi is None:
        L.append("  %s: kein Metall gefunden" % kopf)
        return None
    L.append("  %s: %d Frames, Metall %s, %d Stereozentren %s"
             % (kopf, len(fr), fr[0][1][mi][0], len(zs),
                [(d, a) for d, a in zs] or "--"))
    if len(zs) < 2:
        L.append("     -> weniger als zwei Zentren: kein Diastereomerenpaar")
        return None
    dl = [d for d, _ in zs]
    zaehler = collections.Counter()
    beisp = {}
    for lab, at in (fr if alle else fr[:1]):
        # Die Donorindizes sind ueber Frames desselben Systems stabil (gleiche
        # Atomreihenfolge) -- deshalb wird die Liste aus Frame 0 wiederverwendet
        # und NICHT je Frame neu bestimmt.
        m = _muster(at, mi, nb, dl)
        zaehler[(m, _art(m))] += 1
        beisp.setdefault((m, _art(m)), lab)
    for (m, a), n in sorted(zaehler.items(), key=lambda t: -t[1]):
        L.append("     %-8s %-6s %5d Frames   z.B. %s" % (m, a, n, beisp[(m, a)]))
    arten = {a for (_, a) in zaehler}
    L.append("     ==> vorhandene Arten: %s" % (", ".join(sorted(arten))))

    # ---- ZWEITES INSTRUMENT: der H-N...N-H-Diederwinkel ---------------------
    tors = [(_hh_torsion(at, nb, dl[0], dl[1]), lab) for lab, at in fr]
    tors = [(t, lab) for t, lab in tors if t is not None]
    if tors:
        werte = sorted(t for t, _ in tors)
        n_cis = sum(1 for t, _ in tors if t < 90.0)
        L.append("")
        L.append("     ---- H-N...N-H-Diederwinkel (0 = H cis, 180 = H trans) ----")
        L.append("     Spanne %.1f bis %.1f Grad, Median %.1f"
                 % (werte[0], werte[-1], werte[len(werte) // 2]))
        L.append("     unter 90 Grad (H cis)  %4d von %d" % (n_cis, len(tors)))
        L.append("     ueber 90 Grad (H trans) %4d von %d"
                 % (len(tors) - n_cis, len(tors)))
        gr = max(tors, key=lambda t: t[0])
        L.append("     groesster: %.1f Grad bei %s" % (gr[0], gr[1][:60]))
        # ⚠️ DIE REIHENFOLGE IST TEIL DES BEFUNDES.  Wer die Datei oeffnet,
        # sieht die ERSTEN Frames.  Traegt der Manifold das richtige Mitglied
        # erst auf Platz 40, sieht ein Blick in den Viewer aus wie ein
        # fehlendes Isomer -- obwohl es gebaut wurde.
        L.append("     die ersten fuenf Frames: %s"
                 % "  ".join("%.0f" % t for t, _ in tors[:5]))

    # ---- JE ANORDNUNGSFAMILIE ----------------------------------------------
    # ⚠️ DIE GESAMTZAHL KANN LUEGEN.  Der Nutzer nennt eine BESTIMMTE Anordnung
    # ("O-M-O trans").  Ein Bau, der syn nur im trigonalen Prisma und anti nur
    # in O-trans traegt, hat "beide Arten" -- und trotzdem fehlt in JEDER
    # Familie die Haelfte.  Erst diese Aufschluesselung beantwortet die Frage.
    if len(fr) > 1:
        fam = collections.defaultdict(collections.Counter)
        for lab, at in fr:
            k = _familie(lab)
            fam[k][_art(_muster(at, mi, nb, dl))] += 1
        L.append("")
        L.append("     ---- je ANORDNUNGSFAMILIE ----")
        L.append("     %-46s %6s %6s" % ("Familie", "syn", "anti"))
        n_halb = 0
        for k in sorted(fam, key=lambda x: -sum(fam[x].values())):
            s, a = fam[k].get("syn", 0), fam[k].get("anti", 0)
            fehlt = " 🔴 nur EINE Faltung" if (s == 0) != (a == 0) else ""
            if (s == 0) != (a == 0):
                n_halb += 1
            L.append("     %-46s %6d %6d%s" % (k[:46], s, a, fehlt))
        L.append("     ==> %d von %d Familien tragen nur EINE Faltung"
                 % (n_halb, len(fam)))
    return arten


def _familie(lab):
    """Anordnungsname ohne Konformer-/Faltungssuffix.

    Etiketten sehen aus wie 'REF frameN O-trans-Λ-conf6' oder
    'REF frameN pucker-17 twist'.  Geschnitten wird am ersten '-conf' bzw. am
    ersten Leerzeichen nach der Framenummer -- rein textlich, denn die
    Anordnung steht IM Etikett und muss nicht neu berechnet werden."""
    teile = lab.split()
    rest = " ".join(teile[2:]) if len(teile) > 2 else (teile[-1] if teile else "?")
    for schnitt in ("-conf", " conf"):
        if schnitt in rest:
            rest = rest.split(schnitt)[0]
    return rest or "?"


def main() -> int:
    ref = sys.argv[1] if len(sys.argv) > 1 else "TMC090322"
    L = []
    L.append("=" * 74)
    L.append("NHR2-FALTUNG -- traegt der Bau syn UND anti?")
    L.append("=" * 74)
    L.append("")
    L.append("A) BAU  %s" % ARCHIV.split("/")[-1])
    a_arten = _faltmuster_datei(os.path.join(ARCHIV, ref + ".xyz"), ref, L)
    L.append("")
    L.append("B) KRISTALL  csd_fetched")
    b_arten = _faltmuster_datei(os.path.join(KRISTALL, ref + ".xyz"), ref, L)
    L.append("")
    if a_arten and b_arten:
        fehlt = b_arten - a_arten
        L.append("  ---- GEGENUEBERSTELLUNG ----")
        L.append("  Kristall traegt: %s" % ", ".join(sorted(b_arten)))
        L.append("  Bau traegt:      %s" % ", ".join(sorted(a_arten)))
        if fehlt:
            L.append("  🔴 IM BAU FEHLT: %s" % ", ".join(sorted(fehlt)))
        else:
            L.append("  ✅ der Bau enthaelt die Art des Kristalls")
    L.append("")

    L.append("=" * 74)
    L.append("C) REICHWEITE ueber %s" % ARCHIV.split("/")[-1])
    L.append("=" * 74)
    if not os.path.isdir(ARCHIV):
        L.append("  Archiv fehlt")
    else:
        dateien = sorted(f for f in os.listdir(ARCHIV) if f.endswith(".xyz"))
        n_les = n_1 = n_2 = 0
        verteilung = collections.Counter()
        mit2 = []
        for f in dateien:
            try:
                fr = _frames(os.path.join(ARCHIV, f))
            except Exception:
                continue
            if not fr:
                continue
            n_les += 1
            mi, nb, zs = _faltzentren_geom(fr[0][1])
            if mi is None:
                continue
            verteilung[len(zs)] += 1
            if len(zs) >= 1:
                n_1 += 1
            if len(zs) >= 2:
                n_2 += 1
                mit2.append(f)

        def _pz(a, b):
            return "%5.2f %%" % (100.0 * a / b) if b else "  n/a"

        L.append("  lesbare Archivdateien        %5d" % n_les)
        L.append("  mit >=1 Stereozentrum        %5d   %s" % (n_1, _pz(n_1, n_les)))
        L.append("  MIT >=2 STEREOZENTREN        %5d   %s   <- erst hier"
                 " existiert ein Diastereomerenpaar" % (n_2, _pz(n_2, n_les)))
        L.append("")
        L.append("  Verteilung der Zentrenzahl: %s"
                 % "  ".join("%d:%d" % (k, verteilung[k])
                             for k in sorted(verteilung) if k))
        L.append("")

        # ---- teurer Teil: traegt der Bau BEIDE Arten? Stichprobe ----
        stich = mit2[:STICHPROBE]
        nur_syn = nur_anti = beide = unbest = 0
        for f in stich:
            fr = _frames(os.path.join(ARCHIV, f))
            mi, nb, zs = _faltzentren_geom(fr[0][1])
            if mi is None or len(zs) < 2:
                continue
            dl = [d for d, _ in zs]
            arten = {_art(_muster(at, mi, nb, dl)) for _, at in fr}
            arten.discard("unbestimmt")
            if not arten:
                unbest += 1
            elif arten == {"syn", "anti"}:
                beide += 1
            elif arten == {"syn"}:
                nur_syn += 1
            else:
                nur_anti += 1
        ns = len(stich)
        L.append("  ---- DIE ZAHL: traegt der Bau BEIDE Diastereomere? ----")
        L.append("  Stichprobe (Systeme mit >=2 Zentren)   %5d" % ns)
        L.append("     beide Arten vorhanden               %5d   %s"
                 % (beide, _pz(beide, ns)))
        L.append("     NUR syn                             %5d   %s" % (nur_syn, _pz(nur_syn, ns)))
        L.append("     NUR anti                            %5d   %s" % (nur_anti, _pz(nur_anti, ns)))
        L.append("     unbestimmt                          %5d   %s" % (unbest, _pz(unbest, ns)))
        einseitig = nur_syn + nur_anti
        L.append("")
        L.append("  EINSEITIG GEBAUT: %d von %d = %s der Systeme mit Paar"
                 % (einseitig, ns, _pz(einseitig, ns)))
        if n_les and ns:
            hoch = int(round(n_2 / n_les * 6000 * einseitig / ns))
            L.append("  Hochgerechnet auf 6000: ~%d Systeme, denen ein"
                     " Diastereomer fehlt" % hoch)
            L.append("")
            if hoch >= 100:
                L.append("  ✅ ueber der Schranke -- die Achse traegt.")
            else:
                L.append("  🔴 unter der Schranke -- NICHT einreihen.")

    L.append("")
    L.append("=" * 74)
    L.append("WAS DIESE ZAHL NICHT SAGT")
    L.append("=" * 74)
    L.append("  Sie sagt NICHT, dass der fehlende Partner der richtige ist.")
    L.append("  Dafuer braucht es Teil B je System -- und der Vergleich gegen")
    L.append("  den Kristall ist genau das, was DELFIN_EYE_THEORY_FOLD=0")
    L.append("  heute UNSICHTBAR macht (loop.py:1382): der realisierte")
    L.append("  Fingerabdruck traegt das Faltungsvorzeichen, der theoretische")
    L.append("  NICHT.  Ein Manifold mit EINEM Diastereomer bewertet damit")
    L.append("  exakt so vollstaendig wie einer mit BEIDEN.")

    text = "\n".join(L)
    print(text)
    try:
        with open(AUS, "w") as fh:
            fh.write(text + "\n")
        print("\n[geschrieben] %s" % AUS)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
