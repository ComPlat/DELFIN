"""nr3_teilspiegel_messung.py -- Frame-Messung fuer die TEILSPIEGELUNG (TMC001133-Klasse).

WOZU.  Der Nutzer behauptet, dem Manifold fehle eine GEMISCHTE Konfiguration: ein
koordinierendes NR3 in der einen Konfiguration, das zweite in der anderen.  Belegt war
bisher nur, dass jedes ETIKETT eine GLOBALE Helizitaet traegt (`-L`/`-D`).  Ein Etikett
ist keine Messung (19.08.) -- die Helizitaet im Etikett beschreibt das POLYEDER, nicht die
Stickstoffe.  Dieses Skript misst die Stickstoffe selbst.

WAS WIEDERVERWENDET WIRD (kein Nachbau):
  * der Mehrframe-Leser `spiegel_isometrie._frames` (21.08.) -- gleiche Archive,
    gleiche Zerlegung;
  * `_coord_angle_corrector._build_geometric_adjacency` / `_is_metal_sym` -- derselbe
    Bindungsgraph, den `_stereocenter_enum` benutzt;
  * `_stereocenter_enum._find_centers`, `._reaches_metal`, `._subtree` -- die ECHTEN
    Funktionen des Bauers.  Nur so misst diese Zeile den Bau und nicht sich selbst.

WAS GEMESSEN WIRD, je Frame:

  DONORTYPEN   Nachbarn des Metalls, klassifiziert ueber den Bindungsgraphen:
               O · N_imin (N, 2 schwere Nichtmetall-Nachbarn, 0 H) ·
               N_amin (N, 3 schwere Nichtmetall-Nachbarn, 0 H = NR3) · sonstige.
               Damit ist beantwortbar, welcher Stickstofftyp im Etikett "N0" heisst.

  ANORDNUNG    paarweise Donor-M-Donor-Winkel je Typenpaar, cis (<120 deg) / trans.

  NR3-VORZEICHEN  je koordinierendem NR3 das Vorzeichen des Spatprodukts
               sign( (M-N) . [(a1-N) x (a2-N)] ).  ⚠ Die Reihenfolge a1,a2 MUSS
               zwischen den beiden Zentren chemisch gleich gewaehlt sein, sonst
               vergleicht man zwei Konventionen und nicht zwei Molekuelhaelften.
               Darum werden die drei Arme danach geordnet, WOHIN sie fuehren
               (`_arm_rang`): zum anderen NR3 · zu einem koordinierenden Donor ·
               ins Freie.  Das ist eine chemische Ordnung, keine Indexordnung.
               Ergebnis je Frame: "gleich" (RR/SS) oder "GEMISCHT" (RS/meso).
               Eine GESAMTSPIEGELUNG kippt beide Vorzeichen -- sie wechselt innerhalb
               der Klasse, nie zwischen ihnen.  Genau darum trennt diese Zahl die
               Diastereomere und nicht die Enantiomere.

  BAUERSICHT   `_stereocenter_enum._find_centers` auf demselben Frame: wieviele Zentren
               sieht der Enumerator, und wenn er das NR3 verwirft -- an welcher seiner
               drei Bedingungen (:202 pkey · :204 reaches_metal · :208 subtree).

  ARMEBENE     Planaritaet je Ligandarm: die Donoren EINER Ligandkomponente plus das
               Metall.  Berichtet wird die groesste Abweichung von der Ausgleichsebene
               dieser Punkte (Angstroem).  Fuer einen konjugierten, planar erzwungenen
               Salicylaldimin-Arm muss diese Zahl klein sein.

GEBRAUCH
    /opt/delfin311/bin/python harness/nr3_teilspiegel_messung.py <archiv.xyz> \
        [--crystal <pfad>] [--frames]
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
import os
from collections import Counter, defaultdict

import numpy as np

sys.path.insert(0, _paper_path("ComPlat/DELFIN"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from spiegel_isometrie import _frames as _lies_frames   # noqa: E402
from delfin.manta._coord_angle_corrector import (       # noqa: E402
    _build_geometric_adjacency, _is_metal_sym,
)
from delfin.manta import _stereocenter_enum as _SC      # noqa: E402


def _syms_pts(atome):
    return [a[0] for a in atome], np.array([[a[1], a[2], a[3]] for a in atome], float)


def _donor_typ(syms, nbrs, metal_set, d):
    """Chemischer Donortyp aus dem Bindungsgraphen -- keine SMILES, keine Refcodes."""
    sym = syms[d]
    if sym != "N":
        return sym
    h = sum(1 for x in nbrs[d] if syms[x] == "H")
    heavy = [x for x in nbrs[d] if x not in metal_set and syms[x] != "H"]
    if h == 0 and len(heavy) == 3:
        return "N_amin"          # NR3 -- drei Reste + Metall
    if h == 0 and len(heavy) == 2:
        return "N_imin"          # R-N=CR2, sp2
    return "N_h%d_s%d" % (h, len(heavy))


def _ligandkomponente(nbrs, metal_set, start):
    """Atome, die von `start` aus OHNE das Metall erreichbar sind."""
    seen, stack = {start}, [start]
    while stack:
        x = stack.pop()
        for y in nbrs[x]:
            if y in metal_set or y in seen:
                continue
            seen.add(y)
            stack.append(y)
    return seen


def _ligandabstand(nbrs, metal_set, start, ziele):
    """Bindungsabstand im LIGANDEN (ohne das Metall) von `start` zu jedem Ziel.
    ⚠ Ohne diesen Umweg ist jeder Donor von jedem anderen 2 Bindungen entfernt --
    ueber das Metall.  Dann ist der ganze Komplex ein einziger 'Arm', und genau
    diesen Fehler hat die erste Fassung gemacht (sie mass die Ebene durch ALLE
    sechs Donoren statt durch die drei EINES Arms)."""
    dist = {start: 0}
    rand = [start]
    ziel = set(ziele)
    out = {}
    while rand:
        neu = []
        for x in rand:
            for y in nbrs[x]:
                if y in metal_set or y in dist:
                    continue
                dist[y] = dist[x] + 1
                if y in ziel:
                    out[y] = dist[y]
                neu.append(y)
        rand = neu
    return out


def _arm_rang(nbrs, metal_set, d, arm, andere_nr3, donor_set):
    """Wohin fuehrt dieser Arm?  CHEMISCHE Ordnung, damit beide Zentren vergleichbare
    Vorzeichen bekommen.  0 = zum anderen NR3 · 1 = zu einem anderen KOORDINIERENDEN
    Donor · 2 = ins Freie."""
    seen, stack = {d, arm}, [arm]
    trifft_nr3 = trifft_donor = False
    while stack:
        x = stack.pop()
        if x in andere_nr3:
            trifft_nr3 = True
        if x in donor_set and x != d:
            trifft_donor = True
        for y in nbrs[x]:
            if y in metal_set or y in seen:
                continue
            seen.add(y)
            stack.append(y)
    return 0 if trifft_nr3 else (1 if trifft_donor else 2)


def _nr3_vorzeichen(pts, m, d, arme):
    """arme = drei Atomindizes in FESTER chemischer Reihenfolge."""
    D = pts[d]
    v = float(np.dot(pts[m] - D, np.cross(pts[arme[0]] - D, pts[arme[1]] - D)))
    return "+" if v > 1e-6 else ("-" if v < -1e-6 else "0")


def _ebenen_abweichung(P):
    """Max. Abstand der Punkte von ihrer Ausgleichsebene (Angstroem)."""
    P = np.asarray(P, float)
    c = P - P.mean(axis=0)
    _u, _s, vt = np.linalg.svd(c)
    return float(np.max(np.abs(c @ vt[2])))


def _verwurfsgrund(syms, nbrs, metal_set, d):
    """WARUM verwirft `_find_centers` dieses NR3?  Spiegelt :202-209 Bedingung fuer
    Bedingung -- die AUTORITATIVE Zahl kommt aus der echten Funktion, dies erklaert sie."""
    def _r1_kennung(x):
        return (syms[x], tuple(sorted(syms[y] for y in nbrs[x] if y not in metal_set)))
    heavy = [x for x in nbrs[d] if x not in metal_set and syms[x] != "H"]
    if len(heavy) != 3:
        return "kein_XR"
    g = []
    if len({_r1_kennung(x) for x in heavy}) != 3:
        g.append("pkey_r1_nicht_3_verschieden")
    if any(_SC._reaches_metal(nbrs, x, d, metal_set) for x in heavy):
        g.append("arm_erreicht_metall")
    blocked = {d} | metal_set
    subs = [_SC._subtree(nbrs, x, blocked) for x in heavy]
    if len(subs[0] | subs[1] | subs[2]) != sum(len(s) for s in subs):
        g.append("arme_verbunden_ring")
    return "+".join(g) if g else "AKZEPTIERT"


def _messe_frame(lab, atome):
    syms, pts = _syms_pts(atome)
    if len(syms) < 4:
        return None
    nbrs, _bd = _build_geometric_adjacency(syms, pts)
    metal_set = {i for i, s in enumerate(syms) if _is_metal_sym(s)}
    if not metal_set:
        return None
    m = sorted(metal_set)[0]
    donors = sorted(x for x in nbrs[m] if x not in metal_set)
    typen = {d: _donor_typ(syms, nbrs, metal_set, d) for d in donors}
    donor_set = set(donors)

    nr3 = [d for d in donors if typen[d] == "N_amin"]
    signs = []
    for d in nr3:
        andere = set(nr3) - {d}
        arme = [x for x in nbrs[d] if x not in metal_set and syms[x] != "H"]
        if len(arme) != 3:
            signs.append("?")
            continue
        rang = {a: _arm_rang(nbrs, metal_set, d, a, andere, donor_set) for a in arme}
        arme.sort(key=lambda a: (rang[a], a))
        signs.append(_nr3_vorzeichen(pts, m, d, arme))
    konf = "".join(signs)
    if len(signs) >= 2 and all(s in "+-" for s in signs):
        klasse = "gleich" if len(set(signs)) == 1 else "GEMISCHT"
        # FEINERE, ORDNUNGSUNABHAENGIGE UND SPIEGELINVARIANTE KLASSE.
        # ⚠ Die Atomreihenfolge im Kristall ist eine ANDERE als im Bau, ein
        # Vorzeichen-VEKTOR ist also nicht direkt vergleichbar.  Vergleichbar ist,
        # wieviele Zentren die Minderheitsrichtung tragen -- und weil die
        # Gesamtspiegelung alle Vorzeichen kippt, muss das Minimum genommen werden.
        # Fuer k=2 faellt das mit gleich/GEMISCHT zusammen, ab k=3 ist es schaerfer.
        np_plus = signs.count("+")
        feink = "%d/%d" % (min(np_plus, len(signs) - np_plus), len(signs))
    else:
        klasse = "n/a"
        feink = "n/a"

    zentren = _SC._find_centers(syms, pts, nbrs, metal_set)
    gruende = [_verwurfsgrund(syms, nbrs, metal_set, d) for d in nr3]

    def _ang(a, b):
        v1, v2 = pts[a] - pts[m], pts[b] - pts[m]
        return float(np.degrees(np.arccos(np.clip(
            np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)), -1, 1))))
    paare = {}
    for i in range(len(donors)):
        for j in range(i + 1, len(donors)):
            a, b = donors[i], donors[j]
            paare.setdefault(tuple(sorted((typen[a], typen[b]))), []).append(_ang(a, b))

    # --- ARME: Donortripel, die ueber den LIGANDEN eine Kette aus zwei Chelatringen
    #     bilden (Mitteldonor d2 verbindet d1 und d3, je <= 4 Bindungen = 5-/6-Ring).
    ldist = {d: _ligandabstand(nbrs, metal_set, d, donor_set - {d}) for d in donors}
    arme = []
    for d2 in donors:
        nah = sorted(x for x, v in ldist[d2].items() if v <= 4)
        for i in range(len(nah)):
            for j in range(i + 1, len(nah)):
                d1, d3 = nah[i], nah[j]
                aussen = ldist[d1].get(d3)
                if aussen is None or aussen <= max(ldist[d2][d1], ldist[d2][d3]):
                    continue                      # d2 ist nicht wirklich die Mitte
                u = {}
                for d in (d1, d2, d3):
                    v = pts[d] - pts[m]
                    nv = float(np.linalg.norm(v))
                    if nv < 1e-9:
                        u = None
                        break
                    u[d] = v / nv
                if u is None:
                    continue
                det = abs(float(np.dot(u[d1], np.cross(u[d2], u[d3]))))
                cr = np.cross(u[d1], u[d3])
                ncr = float(np.linalg.norm(cr))
                oop = float(np.degrees(np.arcsin(min(1.0, det / ncr)))) if ncr > 1e-9 else 0.0

                def _w(a, b):
                    return float(np.degrees(np.arccos(np.clip(np.dot(u[a], u[b]), -1, 1))))
                mer = _w(d1, d2) + _w(d2, d3) - _w(d1, d3)
                sig = "-".join([typen[d1], typen[d2], typen[d3]])
                arme.append((sig, det, oop, mer))

    return {"lab": lab, "cn": len(donors), "typen": Counter(typen.values()),
            "nr3": len(nr3), "konf": konf, "klasse": klasse, "feink": feink,
            "zentren": len(zentren), "gruende": gruende,
            "paare": paare, "arme": arme, "formel": Counter(syms)}


_KRISTALLORTE = (_paper_path("MANTA2/ccdc/clean_v2", workspace=True),
                 _paper_path("quality_framework/CCDC_all/csd_fetched", workspace=True),
                 _paper_path("quality_framework/CCDC_all/clean", workspace=True))


def _kristall(rid):
    """Aufloesungsreihenfolge wie loop.py:1418 / ensure_crystals.crystal_path."""
    for d in _KRISTALLORTE:
        p = os.path.join(d, rid + ".xyz")
        if os.path.exists(p):
            return p
    return None


def _sammelmodus(ordner, refs):
    """VOLLSTAENDIGKEIT DER KONFIGURATION UEBER EINE GANZE KLASSE.

    Fuer TMC001133 steht die Antwort: beide Konfigurationsklassen sind gebaut.  Ein
    einzelnes System ist aber kein Nenner.  Diese Schleife fragt dieselbe Frage fuer
    jeden Refcode einer Liste: kommen in SEINEM Manifold BEIDE Klassen vor, oder nur
    eine?  Nur wo genau eine vorkommt, fehlt ueberhaupt etwas."""
    z = Counter()
    fehlt = []
    for rid in refs:
        p = os.path.join(ordner, rid + ".xyz")
        if not os.path.exists(p):
            z["ohne_archiv"] += 1
            continue
        try:
            fr = _lies_frames(p)
        except Exception:
            z["unlesbar"] += 1
            continue
        kl, fk = Counter(), Counter()
        for lab, at in fr:
            r = _messe_frame(lab, at)
            if r:
                kl[r["klasse"]] += 1
                fk[r["feink"]] += 1
        z["gemessen"] += 1

        # --- HAT DER BAU DIE KLASSE DES KRISTALLS? ------------------------------
        cp = _kristall(rid)
        if cp is None:
            z["kristall_fehlt"] += 1
        else:
            try:
                cfr = _lies_frames(cp)
                cr = _messe_frame(*cfr[0]) if cfr else None
            except Exception:
                cr = None
            if cr is None or cr["feink"] == "n/a":
                z["kristall_unlesbar"] += 1
            elif cr["feink"] in fk:
                z["KRISTALLKLASSE_GEBAUT"] += 1
            else:
                z["KRISTALLKLASSE_FEHLT"] += 1
                fehlt.append((rid, "Kristall %s (%s) nicht gebaut; gebaut: %s"
                              % (cr["feink"], cr["konf"], dict(fk))))

        hat_g = kl.get("gleich", 0) > 0
        hat_m = kl.get("GEMISCHT", 0) > 0
        if hat_g and hat_m:
            z["BEIDE_klassen"] += 1
        elif hat_g:
            z["nur_gleich"] += 1
        elif hat_m:
            z["nur_GEMISCHT"] += 1
        else:
            z["keine_klasse"] += 1
    n = z["gemessen"] or 1
    print("=== SAMMELMODUS  %s  (%d Refcodes) ===" % (ordner, len(refs)))
    for k in ("gemessen", "ohne_archiv", "unlesbar"):
        print("      %-22s %5d" % (k, z.get(k, 0)))
    print("\n    Nenner = %d gemessene Systeme -- GROBE Klasse (gleich/GEMISCHT):" % n)
    for k in ("BEIDE_klassen", "nur_gleich", "nur_GEMISCHT", "keine_klasse"):
        v = z.get(k, 0)
        print("      %-22s %5d von %d = %6.2f %%" % (k, v, n, 100.0 * v / n))
    print("\n    FEINE, spiegelinvariante Klasse min(n+, k-n+)/k gegen den KRISTALL:")
    for k in ("KRISTALLKLASSE_GEBAUT", "KRISTALLKLASSE_FEHLT",
              "kristall_fehlt", "kristall_unlesbar"):
        v = z.get(k, 0)
        print("      %-22s %5d von %d = %6.2f %%" % (k, v, n, 100.0 * v / n))
    if fehlt:
        print("\n    Systeme, deren KRISTALLKLASSE nicht gebaut ist:")
        for f in fehlt[:60]:
            print("      %s  %s" % f)
    return 0


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    pfad = argv[1]
    if os.path.isdir(pfad):
        if "--refs" not in argv:
            sys.exit("Sammelmodus braucht --refs <datei mit refcodes>")
        with open(argv[argv.index("--refs") + 1]) as fh:
            refs = [x.strip() for x in fh if x.strip()]
        return _sammelmodus(pfad, refs)
    ausf = "--frames" in argv
    crystal = argv[argv.index("--crystal") + 1] if "--crystal" in argv else None

    frames = _lies_frames(pfad)
    print("=== NR3-TEILSPIEGELUNG  %s ===" % pfad)
    print("    Frames %d" % len(frames))
    recs = [r for r in (_messe_frame(lab, at) for lab, at in frames) if r]
    if not recs:
        sys.exit("    keine Frames mit Metall")
    n = len(recs)

    print("\n  DONORTYPEN (Zahl je Frame -> in wievielen Frames):")
    tc = Counter()
    for r in recs:
        for k, v in r["typen"].items():
            tc[(k, v)] += 1
    for (k, v), c in sorted(tc.items(), key=lambda x: -x[1]):
        print("      %-10s x%d   in %d von %d Frames" % (k, v, c, n))

    print("\n  ANORDNUNG je Typenpaar (cis < 120 deg <= trans):")
    agg = defaultdict(list)
    for r in recs:
        for k, v in r["paare"].items():
            agg[k].extend(v)
    for k in sorted(agg):
        v = sorted(agg[k])
        ncis = sum(1 for x in v if x < 120.0)
        print("      %-22s n=%4d  median %6.1f deg   cis %d / trans %d"
              % ("/".join(k), len(v), v[len(v) // 2], ncis, len(v) - ncis))

    print("\n  NR3-KONFIGURATION je Frame (Spatprodukt, chemisch geordnete Arme):")
    kc = Counter(r["klasse"] for r in recs)
    for k in ("gleich", "GEMISCHT", "n/a"):
        print("      %-10s %4d von %d = %5.1f %%" % (k, kc.get(k, 0), n,
                                                     100.0 * kc.get(k, 0) / n))
    print("      Vorzeichenmuster:", dict(Counter(r["konf"] for r in recs)))

    print("\n  KREUZTABELLE Anordnungsfamilie x Konfigurationsklasse + gemessene Anordnung.")
    print("    ⚠ Das ETIKETT ist keine Messung.  Rechts steht, was die WINKEL sagen:")
    print("    je Typenpaar 'c'=cis / 't'=trans, Mehrheit ueber die Frames der Familie.")
    kreuz = defaultdict(Counter)
    fam_ang = defaultdict(lambda: defaultdict(list))
    for r in recs:
        teile = r["lab"].split()
        lab = teile[-1] if len(teile) >= 3 else r["lab"]
        fam = lab.split("-conf")[0].replace("-Λ", "").replace("-Δ", "")
        kreuz[fam][r["klasse"]] += 1
        for k, v in r["paare"].items():
            fam_ang[fam][k].extend(v)
    schluessel = [("O", "O"), ("N_imin", "N_imin"), ("N_amin", "N_amin")]
    for fam in sorted(kreuz):
        c = kreuz[fam]
        teile = []
        for k in schluessel:
            v = fam_ang[fam].get(k)
            if not v:
                teile.append("%s/%s=--" % k)
                continue
            nc = sum(1 for x in v if x < 120.0)
            teile.append("%s/%s c%d t%d" % (k[0][:5], k[1][:5], nc, len(v) - nc))
        print("      %-40s gl %3d | GEM %3d | n/a %3d | %s"
              % (fam[:40], c.get("gleich", 0), c.get("GEMISCHT", 0),
                 c.get("n/a", 0), "  ".join(teile)))

    print("\n  BAUERSICHT -- _stereocenter_enum._find_centers (die echte Funktion):")
    for k, c in sorted(Counter(r["zentren"] for r in recs).items()):
        print("      %d Zentren gefunden   in %d von %d Frames" % (k, c, n))
    gc = Counter()
    for r in recs:
        for g in r["gruende"]:
            gc[g] += 1
    print("      Verwurfsgrund je NR3-Kandidat (ueber alle Frames):")
    for g, c in gc.most_common():
        print("        %-46s %5d" % (g, c))

    print("\n  ARMEBENE -- Donortripel (d1)-(d2 Mitte)-(d3), Kette aus zwei Chelatringen.")
    print("    oop = Winkel des Mitteldonors aus der Ebene {M,d1,d3} (0 = koplanar)")
    print("    mer = (d1Md2 + d2Md3) - d1Md3 (0 = meridional/planar, ~90 = facial)")
    arm_agg = defaultdict(list)
    for r in recs:
        for sig, det, oop, mer in r["arme"]:
            arm_agg[sig].append((oop, mer))
    for sig in sorted(arm_agg, key=lambda s: -len(arm_agg[s])):
        v = arm_agg[sig]
        oo = sorted(x[0] for x in v)
        mm = sorted(x[1] for x in v)
        n_planar = sum(1 for x in oo if x <= 15.0)
        print("      %-26s n=%4d  oop median %5.1f (p90 %5.1f)  mer median %5.1f"
              "  |  oop<=15deg: %d = %5.1f %%"
              % (sig[:26], len(v), oo[len(v) // 2], oo[min(len(v) - 1, int(.9 * len(v)))],
                 mm[len(v) // 2], n_planar, 100.0 * n_planar / len(v)))

    if crystal:
        print("\n=== KRISTALL  %s ===" % crystal)
        cf = _lies_frames(crystal)
        r = _messe_frame(*cf[0]) if cf else None
        if r is None:
            print("    nicht lesbar / kein Metall")
        else:
            print("    CN %d   Donortypen %s" % (r["cn"], dict(r["typen"])))
            print("    NR3 %d   Vorzeichen '%s'  -> %s" % (r["nr3"], r["konf"], r["klasse"]))
            print("    _find_centers sieht %d Zentren; Gruende %s" % (r["zentren"], r["gruende"]))
            for k in sorted(r["paare"]):
                print("    Winkel %-22s %s" % ("/".join(k),
                      " ".join("%.1f" % x for x in sorted(r["paare"][k]))))
            for sig, det, oop, mer in sorted(r["arme"]):
                print("    Arm %-26s oop %5.1f deg   mer %6.1f deg" % (sig[:26], oop, mer))
            print("    Kristallformel %s" % dict(sorted(r["formel"].items())))
            print("    Bauformel      %s" % dict(sorted(recs[0]["formel"].items())))

    if ausf:
        print("\n  JE FRAME:")
        for r in recs:
            oo = [x[2] for x in r["arme"] if x[0] == "O-N_imin-N_amin"]
            print("      %-56s cn=%d nr3=%d konf=%-4s %-8s zentren=%d oop=%s"
                  % (r["lab"][:56], r["cn"], r["nr3"], r["konf"], r["klasse"],
                     r["zentren"], " ".join("%.0f" % x for x in oo)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
