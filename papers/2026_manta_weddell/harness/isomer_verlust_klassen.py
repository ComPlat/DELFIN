#!/usr/bin/env python
"""isomer_verlust_klassen -- WELCHE Klasse von Kristall-Isomeren wird systematisch NICHT gebaut?

WARUM ES DAS GIBT.  `crystal_scoreboard.py` zerlegt eine rows-Datei in die 33 JA/NEIN-
Kristallachsen und sagt, WIE VIELE Systeme eine Achse verfehlen.  Es sagt nicht, WAS die
verfehlenden Systeme gemeinsam haben.  Genau daran ist die Untersuchung hier schon
mehrfach gescheitert, immer auf dieselbe Weise:

    "schwere Hauptgruppendonoren sind die Ursache"
    Grundrate im Pool 41,45 %  ->  erwartet 4,6 von 11  ->  beobachtet 6.  KEIN SIGNAL.

Ein Merkmal, das bei den Fehlschlaegen haeufig ist, im Pool aber genauso haeufig, erklaert
NICHTS.  Dieses Werkzeug rechnet deshalb fuer JEDE Hypothese drei Zahlen nebeneinander:

    Grundrate p = n_mit_Merkmal / N_Pool         (der Nenner steht immer da)
    erwartet    = p * N_fehl                     (was der Zufall liefern wuerde)
    beobachtet  = obs                            (was dasteht)
    lift = obs/erwartet,  z = (obs-erwartet)/sqrt(N_fehl*p*(1-p))

ABGRENZUNG.  Es baut nichts und misst nichts nach -- es liest die FERTIGEN Augenfelder
einer rows-Datei.  Es benennt eine KLASSE, keine Ursache; die Ursache steht im Quelltext
und wird mit `scope_census.py` bzw. grep auf die Aufrufstellen geprueft.

    python harness/isomer_verlust_klassen.py results/rows_<label>.json [...]
    python harness/isomer_verlust_klassen.py --split-inexp results/rows_<label>.json
    python harness/isomer_verlust_klassen.py --list=<Merkmal>=<Wert> results/rows_<label>.json
    python harness/isomer_verlust_klassen.py --filter=<Merkmal>=<Wert> results/rows_<label>.json

⚠ EINE TAUTOLOGIE, die man herausrechnen MUSS.  `ccdc_isomer_realized` verlangt seit
15.07.2026 ein TOPOLOGIE-GUELTIGES Frame (eye.py:1652, `_vfk`).  Ein System, dessen
Frames ALLE gebrochen sind, kann sein Kristallisomer per Konstruktion nicht realisieren --
`alle_frames_broken=ja` hat darum immer Ausfall 100 %, und das ist kein Befund, sondern
die Definition.  Fuer die Frage "welches Isomer wird nicht ERZEUGT" gehoert diese Gruppe
herausgefiltert:  --filter=alle_frames_broken=nein
"""
from __future__ import annotations

import json
import math
import re
import sys
from collections import Counter, defaultdict

_ELEM = re.compile(r"[A-Z][a-z]?")
_FP = re.compile(r"^\[([^|]*)\|(.*)\]$")

# bereits VERWORFENE Hypothese -- bleibt messbar, damit die Verwerfung reproduzierbar ist
_HEAVY_MG = {"P", "As", "Sb", "Bi", "S", "Se", "Te", "Cl", "Br", "I", "Si", "Ge", "Sn", "Pb"}
_TM = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
}


def _klassen_zahl(x):
    return x if isinstance(x, (int, float)) and not isinstance(x, bool) else None


def _klassen_stufe(v, kanten):
    if v is None:
        return None
    for e in kanten:
        if v <= e:
            return f"<={e}"
    return f">{kanten[-1]}"


def klassen_merkmale(r: dict) -> dict:
    """Alle Merkmale EINER Augenzeile.  Fehlt ein Merkmal, faellt die Zeile fuer dieses
    Merkmal aus Zaehler UND Nenner -- nie stillschweigend als 0 gezaehlt."""
    f: dict = {}

    fp = r.get("ccdc_isomer_fp")
    donors: list[str] = []
    topo = None
    if isinstance(fp, str):
        m = _FP.match(fp)
        if m:
            donors = _ELEM.findall(m.group(1))
            topo = m.group(2)
    if donors:
        f["fpCN"] = f"CN={len(donors)}"
        f["donorsorten"] = f"{len(set(donors))} Donorsorten"
        f["donorsatz"] = "".join(sorted(set(donors)))
        f["schwere_hauptgruppe"] = "ja" if [d for d in donors if d in _HEAVY_MG] else "nein"
        f["nur_N_O_donoren"] = "ja" if set(donors) <= {"N", "O"} else "nein"
        f["C_donor"] = "ja" if "C" in donors else "nein"
        f["halogen_donor"] = "ja" if set(donors) & {"F", "Cl", "Br", "I"} else "nein"
    if topo is not None:
        if topo == "mono":
            f["chelatgrad"] = "nur monodentat"
            f["n_chelatringe"] = "0"
            f["max_zaehnigkeit"] = "1"
        else:
            ringe = [t for t in topo.split("+") if t]
            f["n_chelatringe"] = str(len(ringe))
            adj = defaultdict(set)
            for t in ringe:
                mm = re.match(r"chel(\d+)-(\d+)", t)
                if mm:
                    a, b = int(mm.group(1)), int(mm.group(2))
                    adj[a].add(b)
                    adj[b].add(a)
            gesehen, groesste = set(), 1
            for knoten in list(adj):
                if knoten in gesehen:
                    continue
                stapel, komp = [knoten], 0
                while stapel:
                    u = stapel.pop()
                    if u in gesehen:
                        continue
                    gesehen.add(u)
                    komp += 1
                    stapel.extend(adj[u] - gesehen)
                groesste = max(groesste, komp)
            f["max_zaehnigkeit"] = str(groesste)
            f["chelatgrad"] = "mit Chelat"

    # ---- OC-6: das Trans-Muster des KRISTALL-Isomers.
    # _polyhedra.py:69 legt die Oktaeder-Ecken als [+x,-x,+y,-y,+z,-z] fest, die
    # Trans-Paare sind also (0,1), (2,3), (4,5).  Der Fingerabdruck ist das Minimum
    # ueber die EIGENTLICHE Drehgruppe (find_isomer_coverage.py:345) -- Drehungen
    # bilden Trans-Paare auf Trans-Paare ab, das Muster ist damit wohldefiniert.
    if len(donors) == 6:
        paare = [tuple(sorted((donors[0], donors[1]))),
                 tuple(sorted((donors[2], donors[3]))),
                 tuple(sorted((donors[4], donors[5])))]
        n_homo = sum(1 for a, b in paare if a == b)
        zaehl = sorted(Counter(donors).values(), reverse=True)
        komp = "M" + "".join(f"{c}" for c in zaehl)          # z.B. M42, M33, M222
        f["oc6_komposition"] = komp
        f["oc6_homo_transpaare"] = f"{n_homo} homo-trans"
        # Lehrbuchname, wo er eindeutig ist
        if zaehl == [4, 2]:
            name = "trans-MA4B2" if n_homo == 3 else "cis-MA4B2"
        elif zaehl == [3, 3]:
            name = "fac-MA3B3" if n_homo == 0 else "mer-MA3B3"
        elif zaehl == [2, 2, 2]:
            name = {3: "all-trans-MA2B2C2", 1: "MA2B2C2 (1 trans)",
                    0: "all-cis-MA2B2C2"}.get(n_homo, f"MA2B2C2 ({n_homo} trans)")
        elif zaehl == [6]:
            name = "homoleptisch MA6"
        elif zaehl == [5, 1]:
            name = "MA5B"
        else:
            name = f"{komp} ({n_homo} homo-trans)"
        f["oc6_klasse"] = name
        f["oc6_grob"] = ("homoleptisch" if zaehl == [6] else
                         "1 Fremddonor" if zaehl[-1] == 1 and len(zaehl) == 2 else
                         "2 Donorsorten" if len(zaehl) == 2 else
                         f"{len(zaehl)} Donorsorten")

    cn = r.get("coord_cn_ccdc")
    if isinstance(cn, list) and cn:
        f["CN_ccdc"] = f"CN={cn[0]}"
        f["mehrkernig"] = "ja" if len(cn) > 1 else "nein"
    elif isinstance(cn, (int, float)):
        f["CN_ccdc"] = f"CN={int(cn)}"
    pc = r.get("poly_ccdc")
    if isinstance(pc, str) and pc:
        f["poly_ccdc"] = pc
    if r.get("poly_match") is not None:
        f["poly_match"] = str(r["poly_match"])
    if r.get("coord_cn_match") is not None:
        f["cn_match"] = str(r["coord_cn_match"])
    f["poly_zuweisbar"] = "ja" if isinstance(pc, str) and pc else "nein"

    met = r.get("elec_metals")
    if isinstance(met, str) and met:
        ms = [x for x in re.split(r"[,\s/]+", met) if x]
        if ms:
            f["metall"] = ms[0]
            f["n_metalle"] = f"{len(set(ms))} Metallsorte(n)"
            f["metallklasse"] = "Uebergangsmetall" if ms[0] in _TM else "kein TM"

    for key, name in (
        ("n_bridging_iso_theory", "brueckenisomere"),
        ("n_hapto_modes_theory", "haptomodi"),
        ("n_linkage_modes_theory", "linkagemodi"),
    ):
        v = _klassen_zahl(r.get(key))
        if v is not None:
            f[name] = ">1" if v > 1 else ("=1" if v == 1 else "=0")
    for key, name in (
        ("n_stereocentres", "stereozentren"),
        ("n_stereo_metal", "metallstereo"),
        ("n_stereo_backbone", "rueckgratstereo"),
    ):
        v = _klassen_zahl(r.get(key))
        if v is not None:
            f[name] = ">0" if v > 0 else "=0"
    if r.get("helicity_applicable") is not None:
        f["helizitaet"] = str(r["helicity_applicable"])

    nt = _klassen_zahl(r.get("n_isomers_theory"))
    if nt is not None:
        f["theorie_isomere"] = _klassen_stufe(nt, [1, 2, 4, 8, 16, 32])

    nf, nb = _klassen_zahl(r.get("n_frames")), _klassen_zahl(r.get("n_broken_frames"))
    if nf and nb is not None:
        f["broken_anteil"] = _klassen_stufe(round(nb / nf, 3), [0.0, 0.25, 0.5, 0.75, 0.99])
        f["alle_frames_broken"] = "ja" if nb >= nf else "nein"
    nh = _klassen_zahl(r.get("n_hard_frames"))
    if nf and nh is not None:
        f["alle_frames_hart"] = "ja" if nh >= nf else "nein"
    if r.get("topo_correct_frame") is not None:
        f["topo_correct_frame"] = str(r["topo_correct_frame"])
    if r.get("ccdc_isomer_in_expected") is not None:
        f["in_expected"] = str(r["ccdc_isomer_in_expected"])
    if nf is not None:
        f["n_frames"] = _klassen_stufe(nf, [1, 2, 4, 8, 16, 32])
    return f


def klassen_report(zeilen, titel, min_obs=5, nur=None, top=45):
    pool = [r for r in zeilen if isinstance(r.get("ccdc_isomer_realized"), bool)]
    fehl = [r for r in pool if r["ccdc_isomer_realized"] is False]
    N, NF = len(pool), len(fehl)
    print("=" * 102)
    print(titel)
    print(f"  Pool (Auge hat geurteilt): N = {N}   Fehlschlaege: {NF}"
          + (f"  ({100.0 * NF / N:.1f} % von {N})" if N else ""))
    print("=" * 102)
    if not N or not NF:
        return

    pool_f = [klassen_merkmale(r) for r in pool]
    fehl_f = [klassen_merkmale(r) for r in fehl]
    schluessel = sorted({k for d in pool_f for k in d})

    ausgabe = []
    for k in schluessel:
        if nur and k != nur:
            continue
        pv = [d[k] for d in pool_f if d.get(k) is not None]
        fv = [d[k] for d in fehl_f if d.get(k) is not None]
        Nk, NFk = len(pv), len(fv)
        if not Nk or not NFk:
            continue
        cp, cf = Counter(pv), Counter(fv)
        for wert, obs in cf.most_common():
            if obs < min_obs:
                continue
            npool = cp[wert]
            p = npool / Nk
            erw = p * NFk
            if erw <= 0:
                continue
            sd = math.sqrt(NFk * p * (1 - p)) or 1e-9
            ausgabe.append((abs((obs - erw) / sd), k, wert, npool, Nk, p, erw, obs,
                            obs / erw, (obs - erw) / sd, obs / npool))

    ausgabe.sort(reverse=True)
    print(f"{'Merkmal':<21}{'Wert':<25}{'im Pool':>12} {'Grundrate':>10} "
          f"{'erw.':>7} {'beob.':>6} {'lift':>6} {'z':>7} {'Ausfall%':>9}")
    print("-" * 102)
    for _, k, wert, npool, Nk, p, erw, obs, lift, z, rate in ausgabe[:top]:
        print(f"{k:<21}{str(wert)[:24]:<25}{npool:>5}/{Nk:<6} {100 * p:>9.1f}% "
              f"{erw:>7.1f} {obs:>6} {lift:>6.2f} {z:>+7.1f} {100 * rate:>8.1f}%")
    print(f"\n  Grundrate = Anteil im Pool | erw. = Grundrate x Fehlschlaege im selben Nenner")
    print(f"  Ausfall% = beob./im Pool -- Basis-Ausfallrate zum Vergleich: {100.0 * NF / N:.1f} %")


def main(argv):
    pfade = [a for a in argv if not a.startswith("--")]
    split = "--split-inexp" in argv
    nur = next((a.split("=", 1)[1] for a in argv if a.startswith("--only=")), None)
    liste = next((a.split("=", 1)[1] for a in argv if a.startswith("--list=")), None)
    filt = [a.split("=", 1)[1] for a in argv if a.startswith("--filter=")]
    minobs = int(next((a.split("=", 1)[1] for a in argv if a.startswith("--minobs=")), 5))

    zeilen = []
    for p in pfade:
        with open(p) as fh:
            d = json.load(fh)
        zeilen.extend(d if isinstance(d, list) else [d])

    for spec in filt:
        k, _, v = spec.partition("=")
        vor = len(zeilen)
        zeilen = [r for r in zeilen if klassen_merkmale(r).get(k) == v]
        print(f"[filter] {k}=={v}: {len(zeilen)} von {vor} Zeilen bleiben")

    if liste:
        k, _, v = liste.partition("=")
        for r in zeilen:
            if not isinstance(r.get("ccdc_isomer_realized"), bool):
                continue
            if klassen_merkmale(r).get(k) == v:
                print(f"{r.get('refcode')}\treal={r.get('ccdc_isomer_realized')}"
                      f"\tfp={r.get('ccdc_isomer_fp')}"
                      f"\tin_exp={r.get('ccdc_isomer_in_expected')}"
                      f"\ttheo={r.get('n_isomers_theory')}"
                      f"\tgebaut={r.get('n_isomers_built')}"
                      f"\tframes={r.get('n_frames')}"
                      f"\tbroken={r.get('n_broken_frames')}"
                      f"\tpoly={r.get('poly_ccdc')}")
        return

    klassen_report(zeilen, f"GESAMT  ({', '.join(pfade)})", nur=nur, min_obs=minobs)
    if split:
        for wunsch in (True, False):
            sub = [r for r in zeilen if r.get("ccdc_isomer_in_expected") is wunsch]
            klassen_report(sub, f"NUR ccdc_isomer_in_expected == {wunsch}", nur=nur,
                           min_obs=minobs)


if __name__ == "__main__":
    main(sys.argv[1:])
