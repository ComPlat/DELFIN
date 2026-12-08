#!/usr/bin/env python
"""Stehen symmetrieaequivalente Ringe im KRISTALL gleich oder verschieden gefaltet?

DAS ZWEITE INSTRUMENT zu `pucker_symmetrie_bahnen.py`, und das entscheidende.

Jenes misst am GEBAUTEN Frame -- und der Bauer setzt seine Liganden nach Symmetrie,
also ist er der denkbar schlechteste Zeuge fuer die Frage, ob die Natur symmetrisch
faltet.  Ein Instrument, das seine eigene Annahme bestaetigt, misst nichts.
Dieses hier liest die CCDC-Kristallgeometrie -- vorhanden fuer den groessten Teil
des Pools und von DELFIN vollstaendig unabhaengig.

DIE FRAGE.  Wenn zwei Ringe im MOLEKUELGRAPHEN aequivalent sind (dieselbe Bahn),
faltet die REALE Struktur sie dann gleich?
    ja  -> die Symmetrie traegt bis in die Faltung  -> ein Kreuzprodukt ueber die
           Ringe erzeugt dort Duplikate  -> ERSPARNIS.
    nein-> die Faltung BRICHT die Graphensymmetrie  -> die relative Orientierung
           der Falten ist ein eigener, heute nicht aufgezaehlter Freiheitsgrad
           -> ACHSE.

⛔ KEIN NACHBAU.  Bindungsperzeption, Ringsuche und Ringordnung kommen aus dem
   AUGE selbst (`find_conformer_coverage._bonds_metal_aware` / `_smallest_rings` /
   `_order_ring`, inklusive der kalibrierten Metallradien), die
   Cremer-Pople-Werte und der Zustandsabstand aus dem BAUER
   (`_ring_pucker._cp_theta_phi` / `._cp_abstand`), das Zeitlimit aus
   `pucker_allpaths_reichweite` -- dieselben Funktionen und dieselbe Toleranz wie
   in `pucker_symmetrie_bahnen.py`, damit die beiden Instrumente vergleichbar
   bleiben.

⚠ VORBEHALTE
  * Der Symmetrieschluessel ist die sortierte Multimenge der
    `CanonicalRankAtoms(breakTies=False)`-Raenge -- notwendig, nicht hinreichend,
    also eine OBERGRENZE (siehe `pucker_symmetrie_bahnen.py --automorph`).
  * Der Graph wird aus ABSTAENDEN perzipiert, nicht aus einer Bindungstafel.  Die
    H-Zahl je Schweratom wird aus dem naechsten H unter 1,35 A gezaehlt und als
    `NumExplicitHs` gesetzt -- ohne das waeren ein Ring-CH und ein Ring-C mit
    Substituent im Rang ununterscheidbar.
  * Der Kristall ist EINE Struktur.  "Verschieden gefaltet" heisst: in DIESER
    Struktur verschieden.  Ob beide Faltungen einzeln auch symmetrisch vorkommen,
    beantwortet diese Messung nicht.

⛔ Kein Bau, kein Auge-Lauf, kein Schreiben ins Archiv.  CCDC-abgeleitet ->
   Ausgabe ausschliesslich unter agent_workspace.

    python pucker_symmetrie_kristall.py <pool.txt> --kristall <verz>
                                        [--max N] [--procs N] [--tsv <datei>]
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


import os
import sys
from collections import Counter, defaultdict

_HIER = os.path.dirname(os.path.abspath(__file__))
if _HIER not in sys.path:
    sys.path.insert(0, _HIER)
_DET = _paper_path("MANTA2/weddell/detectors", workspace=True)
if _DET not in sys.path:
    sys.path.insert(0, _DET)

# ⚠ RINGFENSTER DES AUGES VOR DEM IMPORT WEITEN.  `find_conformer_coverage` liest
#   DELFIN_EYE_RING_SIZE_MAX auf MODULEBENE -- danach gesetzt waere es wirkungslos,
#   und ein Neunring wie in TMC001133 faele stumm heraus.  Genau die Bauform, vor der
#   das Modul in seinem eigenen Kommentar warnt.
os.environ.setdefault("DELFIN_EYE_RING_SIZE_MAX", "12")

import numpy as np                                                 # noqa: E402
# REACH setzt DELFIN_dev an den Anfang des Suchpfads UND prueft die Herkunft der
# Module -- deshalb zuerst.  Ausserdem kommen `_Hang`/`_reach_alarm` von dort, statt
# ein drittes Mal geschrieben zu werden.
import pucker_allpaths_reichweite as REACH                         # noqa: E402
# `cp_satz` / `faltvergleich` kommen aus dem Schwesterinstrument, damit BEIDE
# Messungen buchstaeblich dieselbe Vergleichsregel benutzen -- eine zweite Kopie
# waere eine zweite Regel, und dann verglichen die Instrumente sich selbst.
from pucker_symmetrie_bahnen import cp_satz, faltvergleich          # noqa: E402
import find_conformer_coverage as FCC                              # noqa: E402
from delfin.manta import _ring_pucker as RP                        # noqa: E402
from rdkit import Chem                                             # noqa: E402

_CP_TOL = float(os.environ.get("DELFIN_FFFREE_PUCKER_CPTOL", "15") or 15.0)
_CP_QTOL = float(os.environ.get("DELFIN_FFFREE_PUCKER_CPQTOL", "0.15") or 0.15)
_Q_FLACH = 0.10          # unter dieser Amplitude ist nichts zu falten
_H_BINDUNG = 1.35        # A -- ein H gehoert zum naechsten Schweratom darunter


def _kristall_lesen(pfad):
    """(Atomtupel, Koordinaten) der EINEN Kristallstruktur.  Einzelframe-xyz."""
    with open(pfad) as fh:
        z = fh.read().splitlines()
    n = int(z[0].split()[0])
    atome, P = [], []
    for ln in z[2:2 + n]:
        t = ln.split()
        if len(t) < 4:
            continue
        atome.append((t[0], float(t[1]), float(t[2]), float(t[3])))
        P.append([float(t[1]), float(t[2]), float(t[3])])
    return atome, np.asarray(P, dtype=float)


def _graphmol(atome, nb):
    """RDKit-Mol aus dem perzipierten SCHWERATOM-Graphen, mit gezaehlten H.

    Alle Bindungen SINGLE -- die Bindungsordnung ist aus Abstaenden ohnehin nicht
    ablesbar, und fuer die Rangsymmetrie zaehlt sie nicht: ein Benzolring ist unter
    lauter Einfachbindungen genauso sechszaehlig symmetrisch.  Was DOCH zaehlt, ist
    die H-Zahl -- ohne sie sind ein Ring-CH und ein Ring-C mit Substituent nicht zu
    trennen.
    """
    schwer = [i for i, a in enumerate(atome) if a[0] != "H"]
    wasser = [i for i, a in enumerate(atome) if a[0] == "H"]
    nh = defaultdict(int)
    if wasser and schwer:
        SP = np.asarray([[atome[i][1], atome[i][2], atome[i][3]] for i in schwer])
        for h in wasser:
            hp = np.asarray([atome[h][1], atome[h][2], atome[h][3]])
            dd = np.linalg.norm(SP - hp, axis=1)
            k = int(np.argmin(dd))
            if float(dd[k]) <= _H_BINDUNG:
                nh[schwer[k]] += 1
    ab = {g: i for i, g in enumerate(schwer)}
    rw = Chem.RWMol()
    for g in schwer:
        a = Chem.Atom(atome[g][0])
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(int(nh.get(g, 0)))
        rw.AddAtom(a)
    fertig = set()
    for i, partner in nb.items():
        for j in partner:
            paar = (min(i, j), max(i, j))
            if i == j or paar in fertig or i not in ab or j not in ab:
                continue
            fertig.add(paar)
            rw.AddBond(ab[i], ab[j], Chem.BondType.SINGLE)
    m = rw.GetMol()
    try:
        Chem.SanitizeMol(m, catchErrors=True)
    except Exception:
        pass
    return m, ab


def _kristall_ringe(pfad):
    """Alle perzipierten Ringe EINER Kristallstruktur mit Bahnschluessel und CP."""
    atome, P = _kristall_lesen(pfad)
    nb = FCC._bonds_metal_aware(atome)
    rohringe = FCC._smallest_rings(nb, max_size=max(FCC.RING_SIZES))
    m, ab = _graphmol(atome, nb)
    try:
        rank = list(Chem.CanonicalRankAtoms(m, breakTies=False,
                                            includeChirality=False))
    except Exception:
        return {"status": "rang_fehler"}
    aus = []
    for r in rohringe:
        ordn = FCC._order_ring(r, nb)
        if ordn is None or any(i not in ab for i in ordn):
            continue
        try:
            Q, th, ph = RP._cp_theta_phi(P, ordn)
        except Exception:
            continue
        aus.append({"n": len(ordn),
                    "mc": any(atome[i][0] in FCC.METALS for i in ordn),
                    "key": tuple(sorted(rank[ab[i]] for i in ordn)),
                    "cp": (round(float(Q), 4), round(float(th), 2),
                           round(float(ph), 2)),
                    "_ordn": list(ordn)})
    # Der volle Beschriftungssatz (4N Cremer-Pople-Auswertungen) nur dort, wo es
    # ueberhaupt einen Bahnpartner zu vergleichen gibt.
    gef = [e for e in aus if e["cp"][0] >= _Q_FLACH]
    _g, multi = _paare(gef)
    for v in multi.values():
        for e in v:
            if "satz" not in e:
                e["satz"], e["spsatz"] = cp_satz(P, e["_ordn"])
    for e in aus:
        e.pop("_ordn", None)
    return {"status": "ok", "n_atome": len(atome), "ringe": aus}


def _job(z):
    import signal
    rc, pfad = z
    signal.signal(signal.SIGALRM, REACH._reach_alarm)
    signal.alarm(int(os.environ.get("SYMKRIST_TIMEOUT", "60")))
    try:
        return (rc, _kristall_ringe(pfad))
    except REACH._Hang:
        return (rc, {"status": "zeitueberschreitung"})
    except Exception as exc:
        return (rc, {"status": "fehler_" + type(exc).__name__})
    finally:
        signal.alarm(0)


def _bahntyp(v):
    return ("metallacyclus" if all(e["mc"] for e in v)
            else "organisch" if not any(e["mc"] for e in v) else "gemischt")


def _paare(gef):
    """{key: [ringe]} und die Bahnen mit >=2 GEFALTETEN Ringen."""
    g = defaultdict(list)
    for e in gef:
        g[e["key"]].append(e)
    return g, {k: v for k, v in g.items() if len(v) >= 2}


def _arg(name, vorgabe=None):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else vorgabe


def main() -> int:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        print(__doc__)
        return 1
    pool = args[0]
    kv = _arg("--kristall", "") or ""
    procs = int(_arg("--procs", "2"))
    nmax = int(_arg("--max", "0")) or 10 ** 9
    tsv = _arg("--tsv", "")

    rcs = [l.split("|", 1)[0].strip() for l in open(pool) if l.strip() and "|" in l]
    M_POOL = len(rcs)
    da = [(rc, os.path.join(kv, rc + ".xyz")) for rc in rcs]
    da = [p for p in da if os.path.exists(p[1])]
    print(f"[lauf] Pool {pool}: {M_POOL} Systeme | Kristall vorhanden: {len(da)}"
          f" ({len(da)*100.0/max(1,M_POOL):.1f} %) | Ringfenster bis"
          f" {max(FCC.RING_SIZES)} | procs {procs}")
    if nmax < len(da):
        schritt = len(da) / float(nmax)
        da = [da[int(i * schritt)] for i in range(nmax)]
        print(f"[stichprobe] {nmax} GLEICHVERTEILT gezogen (Schritt {schritt:.1f})")

    daten = {}
    from multiprocessing import Pool as _MP
    with _MP(processes=procs) as p:
        for k, (rc, rec) in enumerate(p.imap_unordered(_job, da, chunksize=8)):
            daten[rc] = rec
            if (k + 1) % 500 == 0:
                print(f"  ... {k+1}/{len(da)}", flush=True)

    c = Counter()
    bahn = Counter()
    bahntyp = Counter()
    emp = Counter()
    emp_typ = Counter()
    beisp = []
    ringgroessen = Counter()
    for rc, rec in sorted(daten.items()):
        c["N"] += 1
        if rec.get("status") != "ok":
            c["status__" + str(rec.get("status"))] += 1
            continue
        c["gelesen"] += 1
        ringe = rec.get("ringe") or []
        gef = [e for e in ringe if e["cp"][0] >= _Q_FLACH]
        for e in gef:
            ringgroessen[e["n"]] += 1
        if ringe:
            c["mit_ring"] += 1
        if len(gef) >= 1:
            c["ge1_gefaltet"] += 1
        if len(gef) >= 2:
            c["ge2_gefaltet"] += 1
        g, multi = _paare(gef)
        if multi:
            c["ge2_AEQUIVALENT_gefaltet"] += 1
        for k, v in g.items():
            bahn[len(v)] += 1
            if len(v) >= 2:
                bahntyp[_bahntyp(v)] += 1
        for k, v in multi.items():
            typ = _bahntyp(v)
            for i in range(len(v)):
                for j in range(i + 1, len(v)):
                    gl = faltvergleich(v[i], v[j])
                    if gl is None:
                        emp["unvergleichbar"] += 1
                        continue
                    marke = {"gleich": "GLEICH",
                             "spiegelgleich": "SPIEGELGLEICH",
                             "nur_amplitude": "NUR_AMPLITUDE",
                             "verschieden": "VERSCHIEDEN"}[gl]
                    emp[marke] += 1
                    emp_typ[(typ, marke)] += 1
                    if gl == "verschieden" and len(beisp) < 10:
                        beisp.append(
                            (rc, v[i]["n"], typ, v[i]["cp"], v[j]["cp"],
                             round(RP._cp_abstand(v[i]["cp"], v[j]["cp"]), 1),
                             round(abs(v[i]["cp"][0] - v[j]["cp"][0]), 2)))

    N = max(1, c["N"])
    print("\n" + "=" * 78)
    print("KRISTALL-INSTRUMENT -- CCDC-Geometrie, unabhaengig von DELFIN")
    print("=" * 78)
    print(f"  {'gelesene Kristalle (NENNER)':<40} {c['N']:>6}"
          f"   ({c['N']*100.0/max(1,M_POOL):.1f} % des Pools {M_POOL})")
    for k in sorted(x for x in c if x.startswith("status__")):
        print(f"  {k[8:]:<40} {c[k]:>6}")
    for k in ("gelesen", "mit_ring", "ge1_gefaltet", "ge2_gefaltet",
              "ge2_AEQUIVALENT_gefaltet"):
        zus = (f"  = {c[k]*100.0/max(1,M_POOL):.1f} % des Pools"
               if k == "ge2_AEQUIVALENT_gefaltet" else "")
        print(f"  {k:<40} {c[k]:>6}   ({c[k]*100.0/N:.1f} % von {c['N']}){zus}")
    if c["ge2_gefaltet"]:
        print(f"  ⇒ von den {c['ge2_gefaltet']} Systemen mit >=2 gefalteten Ringen"
              f" haben {c['ge2_AEQUIVALENT_gefaltet']}"
              f" ({c['ge2_AEQUIVALENT_gefaltet']*100.0/c['ge2_gefaltet']:.1f} %)"
              f" mindestens ZWEI davon symmetrieaequivalent")
    print("\n  --- Groessen der GEFALTETEN Ringe ---")
    for n, v in sorted(ringgroessen.items()):
        print(f"  n={n:<3} {v:>7}")
    print("\n  --- BAHNGROESSEN (ueber die gefalteten Ringe) ---")
    tot = sum(bahn.values())
    for gr, v in sorted(bahn.items()):
        print(f"  Bahn mit {gr:>2} gefalteten Ringen: {v:>7}"
              f"   ({v*100.0/max(1,tot):.1f} %)")
    if bahntyp:
        print("  Bahnen >=2 nach Typ: "
              + ", ".join(f"{k}={v}" for k, v in bahntyp.most_common()))
    print("\n  --- DIE ENTSCHEIDENDE ZAHL: gleich oder verschieden gefaltet? ---")
    print(f"      (Toleranz des ERZEUGERS: Grosskreis < {_CP_TOL} Grad UND"
          f" |dQ| < {_CP_QTOL} A)")
    print("      (verglichen wird ueber ALLE 2N Atombeschriftungen -- siehe cp_satz)")
    t = (emp["GLEICH"] + emp["SPIEGELGLEICH"] + emp["NUR_AMPLITUDE"]
         + emp["VERSCHIEDEN"])
    for k in ("GLEICH", "SPIEGELGLEICH", "NUR_AMPLITUDE", "VERSCHIEDEN",
              "unvergleichbar"):
        print(f"  {k:<16} {emp[k]:>7}   ({emp[k]*100.0/max(1,t):.1f} % von {t}"
              f" aequivalenten Ringpaaren)")
    print("  SPIEGELGLEICH = delta gegen lambda: dieselbe Faltung, andere Haendigkeit.")
    print("  NUR_AMPLITUDE = gleiche Phase/Form, andere Tiefe (Q).")
    print("  aufgeteilt nach Ringtyp:")
    for typ in ("metallacyclus", "organisch", "gemischt"):
        g_ = emp_typ[(typ, "GLEICH")]
        s_ = emp_typ[(typ, "SPIEGELGLEICH")]
        a_ = emp_typ[(typ, "NUR_AMPLITUDE")]
        v_ = emp_typ[(typ, "VERSCHIEDEN")]
        if g_ + s_ + a_ + v_:
            print(f"    {typ:<14} GLEICH {g_:>5} SPIEGEL {s_:>5} AMPL {a_:>5}"
                  f" VERSCHIEDEN {v_:>5}   ({v_*100.0/(g_+s_+a_+v_):.1f} % verschieden)")
    for b in beisp:
        print(f"     z.B. {b[0]} n={b[1]} {b[2]}: {b[3]} gegen {b[4]}"
              f"  dCP {b[5]} Grad, dQ {b[6]} A")

    if tsv:
        with open(tsv, "w") as fh:
            fh.write("refcode\tstatus\tn_ringe\tn_gefaltet\tn_bahnen_ge2"
                     "\tpaare_gleich\tpaare_spiegelgleich\tpaare_nur_amplitude"
                     "\tpaare_verschieden\n")
            for rc, rec in sorted(daten.items()):
                if rec.get("status") != "ok":
                    fh.write(f"{rc}\t{rec.get('status')}\t\t\t\t\t\t\t\n")
                    continue
                gef = [e for e in (rec.get("ringe") or [])
                       if e["cp"][0] >= _Q_FLACH]
                g, multi = _paare(gef)
                z = Counter()
                for k, v in multi.items():
                    for i in range(len(v)):
                        for j in range(i + 1, len(v)):
                            z[faltvergleich(v[i], v[j])] += 1
                fh.write(f"{rc}\tok\t{len(rec.get('ringe') or [])}\t{len(gef)}\t"
                         f"{len(multi)}\t{z['gleich']}\t{z['spiegelgleich']}\t"
                         f"{z['nur_amplitude']}\t{z['verschieden']}\n")
        print(f"\n[tsv] {tsv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
