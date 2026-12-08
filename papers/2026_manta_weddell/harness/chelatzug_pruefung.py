#!/usr/bin/env python
"""chelatzug_pruefung -- prueft die Behauptung von Aufgabe #45 nach.

BEHAUPTUNG (18.08.2026, BEFUNDE_2026_08_18.md ⑧):
    "Der Chelatzug dreht das Oktaeder halb durch -- groesster Polyederdefekt,
     988 Systeme netto."  Gemessen als McNemar auf poly_ccdc x poly_build ueber
     die Vereinigung von 851 rows_*.json (30 921 Systeme).

DIESES SKRIPT MISST NEU UND HAELT DAGEGEN.  Es baut nichts und startet kein Auge.

⚠ WIEDERVERWENDUNG STATT NEUBAU (Hook check_exists_first, 26.08.):
    Metallpraedikat  -> delfin.manta._bond_decollapse._is_metal  (dieselbe Quelle,
                        die metric_coord_shape und ~25 Augenpraedikate benutzen)
    CShM + Formen    -> weddell/detectors/metric_coord_shape.coord_shape
    Es wird KEINE zweite Elementtabelle und KEIN zweiter Formmesser definiert.

Unterbefehle:
    union     Vereinigung ueber alle results/rows_*.json, neuestes je Refcode.
    mcnemar   Kontingenz poly_ccdc x poly_build + McNemar je Formpaar.
    chelat    Chelatring-Zahl je Refcode aus dem SMILES (Ringe DURCH das Metall)
              -- GRUNDRATE im Pool GEGEN Rate in der Defektmenge (lift).
    cshm      CShM gegen OC-6 UND gegen TPR-6 auf ECHTEN Frames aus den Archiven.
              Fuer CN6 kennt metric_coord_shape NUR ZWEI Referenzen -- die Marke
              'TPR-6' ist also ein Naechster-von-zwei, keine Messung.

    /opt/delfin311/bin/python harness/chelatzug_pruefung.py <cmd> [args]

Ausgabe (CCDC-abgeleitet => PRIVAT) nach agent_workspace/MESSUNG_2026_08_26_chelatzug/.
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


import glob
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

M2 = Path(_paper_path("MANTA2", workspace=True))
RESULTS = M2 / "results"
OUT = Path(_paper_path("MESSUNG_2026_08_26_chelatzug", workspace=True))
OUT.mkdir(parents=True, exist_ok=True)
TSV = OUT / "union_poly.tsv"

sys.path.insert(0, str(M2 / "weddell" / "detectors"))
sys.path.insert(0, _paper_path("ComPlat/DELFIN"))

KEEP = ("poly_ccdc", "poly_build", "poly_match", "poly_cshm_vs_ccdc",
        "poly_cshm_ccdc_self", "n_frames", "topo_correct_frame",
        "manifold_clean", "n_hard_frames")


# ---------------------------------------------------------------- union
def cmd_union(argv):
    files = [Path(p) for p in glob.glob(str(RESULTS / "rows_*.json"))
             if "__chunk" not in p]
    files.sort(key=lambda p: p.stat().st_mtime)          # aeltestes zuerst -> neuestes gewinnt
    best = {}
    n_rows_seen = 0
    n_poly_null = 0
    for f in files:
        try:
            data = json.loads(f.read_text())
        except Exception:
            continue
        if not isinstance(data, list):
            continue
        mt = f.stat().st_mtime
        lbl = f.stem[len("rows_"):]
        for r in data:
            if not isinstance(r, dict):
                continue
            rc = r.get("refcode")
            if not rc:
                continue
            n_rows_seen += 1
            if r.get("poly_ccdc") is None:
                n_poly_null += 1
                continue
            rec = {k: r.get(k) for k in KEEP}
            rec["label"] = lbl
            rec["mtime"] = mt
            best[rc] = rec
        del data
    with TSV.open("w") as fh:
        fh.write("refcode\t" + "\t".join(KEEP) + "\tlabel\tmtime\n")
        for rc in sorted(best):
            rec = best[rc]
            fh.write(rc + "\t" + "\t".join(
                ("" if rec[k] is None else str(rec[k])) for k in KEEP)
                + f"\t{rec['label']}\t{rec['mtime']:.0f}\n")
    print(f"[union] rows-Dateien (ohne __chunk): {len(files)}")
    print(f"[union] Zeilen insgesamt gelesen:    {n_rows_seen}")
    print(f"[union] davon poly_ccdc == null:     {n_poly_null} "
          f"({100.0*n_poly_null/max(n_rows_seen,1):.1f} % der Zeilen)")
    print(f"[union] Refcodes mit poly_ccdc:      {len(best)}")
    print(f"[union] geschrieben: {TSV}")
    import datetime
    ages = Counter(datetime.date.fromtimestamp(r["mtime"]).isoformat()[:7]
                   for r in best.values())
    print("[union] Herkunft der gewaehlten Zeile nach Monat: " +
          ", ".join(f"{k}={v}" for k, v in sorted(ages.items())))


def _load_tsv():
    rows = []
    with TSV.open() as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
    return rows


# ---------------------------------------------------------------- mcnemar
def _mcnemar_chi(b, c):
    n = b + c
    return 0.0 if n == 0 else (abs(b - c) - 1.0) ** 2 / n     # stetigkeitskorrigiert


def cmd_mcnemar(argv):
    rows = _load_tsv()
    if argv and argv[0] == "--seit":                 # nur Zeilen ab Zeitstempel
        import datetime
        cut = datetime.datetime.fromisoformat(argv[1]).timestamp()
        rows = [r for r in rows if float(r["mtime"]) >= cut]
        print(f"[mcnemar] gefiltert auf Zeilen ab {argv[1]}: {len(rows)}")
    pairs = [(r["poly_ccdc"], r["poly_build"]) for r in rows
             if r["poly_ccdc"] and r["poly_build"]]
    n = len(pairs)
    print(f"[mcnemar] Nenner: {n} Systeme mit poly_ccdc UND poly_build "
          f"(von {len(rows)} Refcodes in der Vereinigung)")
    cc = Counter(a for a, _ in pairs)
    cb = Counter(b for _, b in pairs)
    shapes = sorted(set(cc) | set(cb), key=lambda s: -(cc[s] + cb[s]))
    print(f"\n{'Form':34s} {'Kristall':>9s} {'gebaut':>8s} {'Faktor':>8s}")
    for s in shapes:
        if cc[s] + cb[s] < 20:
            continue
        fac = cb[s] / cc[s] if cc[s] else float("inf")
        print(f"{s:34s} {cc[s]:9d} {cb[s]:8d} {fac:8.2f}")
    off = Counter((a, b) for a, b in pairs if a != b)
    seen, res = set(), []
    for (a, b) in list(off):
        key = tuple(sorted((a, b)))
        if key in seen:
            continue
        seen.add(key)
        x, y = key
        nxy, nyx = off.get((x, y), 0), off.get((y, x), 0)
        res.append((abs(nxy - nyx), x, y, nxy, nyx, _mcnemar_chi(nxy, nyx)))
    res.sort(reverse=True)
    print(f"\n{'Kristall':21s}     {'gebaut':21s} {'x->y':>6s} {'y->x':>6s} "
          f"{'netto':>6s} {'McNemar X2':>11s}")
    for netto, x, y, nxy, nyx, chi in res[:12]:
        print(f"{x[:21]:21s} <-> {y[:21]:21s} {nxy:6d} {nyx:6d} "
              f"{nxy-nyx:+6d} {chi:11.1f}")
    hit = sum(1 for a, b in pairs if a == b)
    print(f"\n[mcnemar] Treffer poly_build == poly_ccdc: {hit}/{n} "
          f"({100.0*hit/max(n,1):.1f} %)")
    # Der Nenner, der zaehlt: wie viele OC-6-Kristalle gibt es ueberhaupt?
    n_oc = sum(1 for a, _ in pairs if a.startswith("OC-6"))
    n_oc2tpr = sum(1 for a, b in pairs
                   if a.startswith("OC-6") and b.startswith("TPR-6"))
    print(f"[mcnemar] OC-6-Kristalle: {n_oc}; davon als TPR-6 gebaut: "
          f"{n_oc2tpr} ({100.0*n_oc2tpr/max(n_oc,1):.2f} %)")


# ---------------------------------------------------------------- chelat
def _smiles_index():
    """REFCODE -> SMILES.  Hauptquelle ist DIESELBE Datei, die das Auge liest
    (eye._smiles_for -> BATCH, Trennzeichen ';').  Die Pooldateien benutzen '|'
    und dienen nur als Ergaenzung."""
    idx = {}
    srcs = [Path(_paper_path("SMILES2XYZ/Batch.txt", workspace=True))]
    srcs += sorted(RESULTS.glob("pool_*.txt"))
    srcs += sorted((M2 / "pools").glob("*.txt")) if (M2 / "pools").is_dir() else []
    for p in srcs:
        if not p.exists():
            continue
        for line in p.read_text(errors="replace").splitlines():
            sep = ";" if ";" in line else ("|" if "|" in line else None)
            if not sep:
                continue
            rc, smi = line.split(sep, 1)
            rc, smi = rc.strip(), smi.split(sep)[0].strip()
            if rc and smi and rc not in idx:
                idx[rc] = smi
    return idx


def _chelatringe(smi):
    """(Ringe DURCH ein Metall, Zahl der Metalle) aus dem SMILES.

    Ringperzeption ohne Sanitisierung -- dative/ionische Metallkomplexe ueberleben
    kein sanitize.  Metallpraedikat: dieselbe Quelle wie im Auge."""
    from rdkit import Chem
    from delfin.manta._bond_decollapse import _is_metal
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return None, None
    try:
        Chem.FastFindRings(m)
    except Exception:
        return None, None
    ms = {a.GetIdx() for a in m.GetAtoms() if _is_metal(a.GetSymbol())}
    if not ms:
        return 0, 0
    ri = m.GetRingInfo()
    return sum(1 for ring in ri.AtomRings() if ms & set(ring)), len(ms)


def _bericht(name, defect_fn, uni):
    tot = len(uni)
    def_ = [r for r in uni if defect_fn(r)]
    base = len(def_) / max(tot, 1)
    print(f"\n=== {name} ===")
    print(f"Nenner {tot}, Defekte {len(def_)} ({100*base:.2f} %)")
    print(f"{'Chelatringe':>12s} {'im Pool':>9s} {'Anteil':>8s} "
          f"{'Defekte':>8s} {'Rate':>8s} {'lift':>6s} {'erwartet':>9s}")
    buckets = defaultdict(lambda: [0, 0])
    for r in uni:
        k = min(int(r["chel"]), 6)
        buckets[k][0] += 1
        if defect_fn(r):
            buckets[k][1] += 1
    for k in sorted(buckets):
        npool, nd = buckets[k]
        rate = nd / max(npool, 1)
        print(f"{k:12d} {npool:9d} {100*npool/max(tot,1):7.2f}% "
              f"{nd:8d} {100*rate:7.2f}% {rate/max(base,1e-9):6.2f} "
              f"{npool*base:9.1f}")
    with_ = [r for r in uni if int(r["chel"]) > 0]
    wo = [r for r in uni if int(r["chel"]) == 0]
    dw = sum(1 for r in with_ if defect_fn(r))
    dwo = sum(1 for r in wo if defect_fn(r))
    gr = len(with_) / max(tot, 1)
    exp = len(def_) * gr
    print(f"  GRUNDRATE Chelat im Nenner: {len(with_)}/{tot} = {100*gr:.1f} %")
    print(f"  Defekte mit Chelat: {dw}/{len(def_)} = "
          f"{100*dw/max(len(def_),1):.1f} %, erwartet {exp:.1f}, "
          f"lift {dw/max(exp,1e-9):.2f}")
    print(f"  Rate mit Chelat {100*dw/max(len(with_),1):.2f} % gegen ohne "
          f"{100*dwo/max(len(wo),1):.2f} %")


def cmd_chelat(argv):
    rows = _load_tsv()
    idx = _smiles_index()
    print(f"[chelat] SMILES-Index: {len(idx)} Refcodes")
    have = [r for r in rows if r["poly_ccdc"] and r["poly_build"] and r["refcode"] in idx]
    print(f"[chelat] Vereinigung mit poly-Paar UND SMILES: {len(have)} "
          f"(von {len(rows)} Refcodes)")
    cache, n_bad = {}, 0
    for r in have:
        rc = r["refcode"]
        if rc not in cache:
            try:
                cache[rc] = _chelatringe(idx[rc])
            except Exception:
                cache[rc] = (None, None)
        r["chel"], r["nmet"] = cache[rc]
        if r["chel"] is None:
            n_bad += 1
    have = [r for r in have if r.get("chel") is not None]
    print(f"[chelat] RDKit-Fehlschlaege: {n_bad}; auswertbar: {len(have)}")

    oc6 = [r for r in have if r["poly_ccdc"].startswith("OC-6")]
    _bericht("OC-6-Kristall -> TPR-6 gebaut (DIE BEHAUPTUNG)",
             lambda r: r["poly_build"].startswith("TPR-6"), oc6)
    _bericht("OC-6-Kristall -> IRGENDEIN Fehltreffer",
             lambda r: not r["poly_build"].startswith("OC-6"), oc6)
    _bericht("ALLE Systeme -> Polyeder verfehlt",
             lambda r: r["poly_build"] != r["poly_ccdc"], have)
    print("\n=== KONTROLLE: welche Kristallform tragen die Chelatsysteme? ===")
    bb = defaultdict(Counter)
    for r in have:
        bb[min(int(r["chel"]), 6)][r["poly_ccdc"].split()[0]] += 1
    for k in sorted(bb):
        tot = sum(bb[k].values())
        top = ", ".join(f"{s}={c} ({100*c/tot:.0f}%)" for s, c in bb[k].most_common(4))
        print(f"  chel={k} n={tot}: {top}")
    json.dump({r["refcode"]: r["chel"] for r in have}, open(OUT / "chelat.json", "w"))
    print(f"[chelat] geschrieben: {OUT/'chelat.json'}")


# ---------------------------------------------------------------- cshm
def _frames_of(path):
    """Minimaler Multiframe-XYZ-Leser (nur hier gebraucht, kein zweiter Parser
    im Auge -- eye.py benutzt R.parse_xyz_multiframe, das hier nicht importierbar
    ist, ohne die ganze Augenkette zu ziehen)."""
    lines = Path(path).read_text(errors="replace").splitlines()
    out, i = [], 0
    while i < len(lines):
        try:
            na = int(lines[i].strip())
        except Exception:
            break
        ats = []
        for j in range(i + 2, min(i + 2 + na, len(lines))):
            p = lines[j].split()
            if len(p) < 4:
                break
            try:
                ats.append((p[0], (float(p[1]), float(p[2]), float(p[3]))))
            except ValueError:
                break
        if ats:
            out.append(ats)
        i += 2 + na
    return out


def _med(a):
    return a[len(a) // 2] if a else float("nan")


def _bailar_twist(vecs):
    """Trigonaler Verdrehungswinkel theta (Grad) eines CN6-Donorsatzes.

    theta = 60 -> ideales Oktaeder (gestaffelte Dreiecksflaechen)
    theta =  0 -> ideales trigonales Prisma (auf Deckung)
    theta = 30 -> GENAU die Zwischenstellung, die die Behauptung von #45 meint.

    Das ist der DIREKTE Test von 'dreht das Oktaeder halb durch'.  CShM sagt nur
    'weit weg von X'; theta sagt WOHIN.  Es gibt im Baum keine solche Funktion
    (geprueft 26.08.: kein twist/bailar in weddell/detectors, kein
    DELFIN_FFFREE_OC6_TWIST_SEAT mehr im Quelltext) -- darum hier, nur als Messung.
    """
    import itertools
    import numpy as np
    V = np.asarray(vecs, float)
    V = V / np.linalg.norm(V, axis=1, keepdims=True)
    best = None
    for tri in itertools.combinations(range(6), 3):
        A = list(tri)
        B = [i for i in range(6) if i not in tri]
        ax = V[A].mean(axis=0) - V[B].mean(axis=0)
        na = float(np.linalg.norm(ax))
        if na < 1e-9:
            continue
        ax = ax / na
        da, db = V[A] @ ax, V[B] @ ax
        if not (np.all(da > 0) and np.all(db < 0)):
            continue                                   # keine zwei getrennten Flaechen
        sep = float(da.mean() - db.mean())
        e1 = np.cross(ax, V[A[0]] - (V[A[0]] @ ax) * ax)
        if np.linalg.norm(e1) < 1e-9:
            continue
        e1 = e1 / np.linalg.norm(e1)
        e2 = np.cross(ax, e1)

        def _ang(v):
            w = v - (v @ ax) * ax
            return math.degrees(math.atan2(w @ e2, w @ e1))
        pa = sorted(_ang(V[i]) for i in A)
        pb = sorted(_ang(V[i]) for i in B)
        # Die drei zyklischen Zuordnungen; genommen wird die KONSISTENTESTE
        # (kleinste Streuung), nicht die kleinste -- sonst zoege die Wahl
        # systematisch Richtung Prisma.
        loc = None
        for s in range(3):
            ds = [((pa[k] - pb[(k + s) % 3] + 180.0) % 120.0) - 60.0 for k in range(3)]
            mu = sum(ds) / 3.0
            sd = math.sqrt(sum((d - mu) ** 2 for d in ds) / 3.0)
            if loc is None or sd < loc[0]:
                loc = (sd, abs(mu))
        # |mu| = 0 -> Deckung = Prisma;  |mu| = 60 -> gestaffelt = Oktaeder
        if best is None or sep > best[0]:
            best = (sep, loc[1])
    return None if best is None else round(best[1], 2)


def cmd_cshm(argv):
    """Rechnet auf ECHTEN Frames nach -- ARCHIV AN DIE ZEILE GEBUNDEN.

    ⚠ Die erste Fassung nahm das NEUESTE Archiv je Refcode.  Das haelt die Marke
    aus Lauf A gegen die Frames aus Lauf B und ist ein Instrumentenfehler.  Hier
    wird ausschliesslich `archive_<label>` DER ZEILE gelesen, die die Marke
    getragen hat; wer dort fehlt, faellt aus dem Nenner und wird gezaehlt.

    Und es wird GEPAART berichtet: CShM(OC-6), CShM(TPR-6) und theta stammen aus
    EINEM Frame (dem oktaeder-naechsten), nicht aus drei verschiedenen Minima."""
    import numpy as np
    import metric_coord_shape as MCS

    n_per = int(argv[0]) if argv else 120
    rows = {r["refcode"]: r for r in _load_tsv() if r["poly_ccdc"] and r["poly_build"]}
    chel = {}
    if (OUT / "chelat.json").exists():
        chel = json.load(open(OUT / "chelat.json"))

    defect = [rc for rc, r in rows.items()
              if r["poly_ccdc"].startswith("OC-6") and r["poly_build"].startswith("TPR-6")]
    hit = [rc for rc, r in rows.items()
           if r["poly_ccdc"].startswith("OC-6") and r["poly_build"].startswith("OC-6")]
    truetpr = [rc for rc, r in rows.items() if r["poly_ccdc"].startswith("TPR-6")]
    print(f"[cshm] Klassen: OC6->TPR6 {len(defect)}, OC6->OC6 {len(hit)}, "
          f"TPR6-Kristall {len(truetpr)}")

    CC = M2 / "ccdc" / "clean_v2"

    def _cn6_zentren(ats):
        """(CShM_OC6, CShM_TPR6, theta) je CN6-Zentrum eines Frames.  Donorbegriff
        und CShM kommen aus metric_coord_shape -- derselbe wie im Auge."""
        P = np.array([p for _, p in ats], float)
        syms = [s for s, _ in ats]
        res = []
        for rec in MCS.coord_shape(syms, P):
            if rec.get("CN") != 6:
                continue
            ca = rec.get("cshm_all") or {}
            m = rec["metal"]
            th = None
            try:
                don = MCS._donors(syms, P, m)
                if len(don) == 6:
                    th = _bailar_twist([P[j] - P[m] for j in don])
            except Exception:
                th = None
            res.append((ca.get("OC-6 octahedron"), ca.get("TPR-6 trigonal prism"), th))
        return res

    def _messe(rclist, limit):
        got, n_noarch, n_nocn6 = [], 0, 0
        for rc in rclist:
            if len(got) >= limit:
                break
            src = RESULTS / f"archive_{rows[rc]['label']}" / f"{rc}.xyz"
            if not src.exists():
                n_noarch += 1
                continue
            try:
                frs = _frames_of(src)
            except Exception:
                continue
            best_oc = best_tpr = None
            n_cn6 = 0
            for ats in frs[:40]:
                try:
                    cs = _cn6_zentren(ats)
                except Exception:
                    continue
                for o, t, th in cs:
                    if o is None:
                        continue
                    n_cn6 += 1
                    if best_oc is None or o < best_oc[0]:
                        best_oc = (o, t, th)
                    if t is not None and (best_tpr is None or t < best_tpr[1]):
                        best_tpr = (o, t, th)
            if best_oc is None:
                n_nocn6 += 1
                continue
            k = (None, None, None)
            cf = CC / f"{rc}.xyz"
            if cf.exists():
                try:
                    cs = [x for x in _cn6_zentren(_frames_of(cf)[0]) if x[0] is not None]
                    if cs:
                        k = min(cs, key=lambda x: x[0])
                except Exception:
                    pass
            got.append(dict(rc=rc, oc=best_oc[0], tpr=best_oc[1], th=best_oc[2],
                            tpr_best=(best_tpr[1] if best_tpr else None),
                            nf=len(frs), ncn6=n_cn6, chel=int(chel.get(rc, -1)),
                            k_oc=k[0], k_tpr=k[1], k_th=k[2],
                            label=rows[rc]["label"]))
        return got, n_noarch, n_nocn6

    def _q(vals, p):
        v = sorted(x for x in vals if x is not None)
        return v[int(p * (len(v) - 1))] if v else float("nan")

    out = {}
    for name, lst in (("OC6->TPR6 (Defekt)", defect),
                      ("OC6->OC6 (Treffer)", hit),
                      ("TPR6-Kristall", truetpr)):
        g, n_na, n_nc = _messe(lst, n_per)
        out[name] = g
        print(f"\n### {name}   n={len(g)}  von {len(lst)} Kandidaten "
              f"(kein Archiv zur Zeile: {n_na}, kein CN6-Zentrum: {n_nc})")
        if not g:
            continue
        oc = [x["oc"] for x in g]
        tp = [x["tpr"] for x in g]
        th = [x["th"] for x in g]
        print("  GEPAART, am oktaeder-naechsten Frame:")
        print(f"    CShM(OC-6)  p10 {_q(oc,.1):6.2f}  Median {_q(oc,.5):6.2f}  "
              f"p90 {_q(oc,.9):6.2f}")
        print(f"    CShM(TPR-6) p10 {_q(tp,.1):6.2f}  Median {_q(tp,.5):6.2f}  "
              f"p90 {_q(tp,.9):6.2f}")
        print(f"    THETA (60=Oktaeder  30=HALB DURCH  0=Prisma)  "
              f"p10 {_q(th,.1):5.1f}  Median {_q(th,.5):5.1f}  p90 {_q(th,.9):5.1f}")
        thv = [x for x in th if x is not None]
        if thv:
            nb = len(thv)
            print(f"    THETA-Verteilung: <10 (Prisma) {sum(1 for x in thv if x<10)}/{nb}"
                  f" | 10-25 {sum(1 for x in thv if 10<=x<25)}/{nb}"
                  f" | 25-35 (HALB) {sum(1 for x in thv if 25<=x<35)}/{nb}"
                  f" | 35-50 {sum(1 for x in thv if 35<=x<50)}/{nb}"
                  f" | >=50 (Oktaeder) {sum(1 for x in thv if x>=50)}/{nb}")
        nk = sum(1 for x in g if x["k_th"] is not None)
        if nk:
            print(f"  KRISTALLBODEN n={nk}: CShM(OC-6) {_q([x['k_oc'] for x in g],.5):.2f}"
                  f"  CShM(TPR-6) {_q([x['k_tpr'] for x in g],.5):.2f}"
                  f"  THETA {_q([x['k_th'] for x in g],.5):.1f}")
        print(f"    ECHTES Prisma am besten TPR-Frame (CShM(TPR-6)<3): "
              f"{sum(1 for x in g if x['tpr_best'] is not None and x['tpr_best']<3)}/{len(g)}")
        print(f"    ECHTES Oktaeder irgendwo im Manifold (CShM(OC-6)<3): "
              f"{sum(1 for x in g if x['oc']<3)}/{len(g)}")
        for lab, sel in (("mit Chelat", [x for x in g if x["chel"] > 0]),
                         ("ohne Chelat", [x for x in g if x["chel"] == 0])):
            if sel:
                print(f"    {lab:11s} n={len(sel):3d}: OC-6 {_q([x['oc'] for x in sel],.5):6.2f}"
                      f"  TPR-6 {_q([x['tpr'] for x in sel],.5):6.2f}"
                      f"  THETA {_q([x['th'] for x in sel],.5):5.1f}")
    cols = ("rc", "oc", "tpr", "th", "tpr_best", "nf", "ncn6", "chel",
            "k_oc", "k_tpr", "k_th", "label")
    with (OUT / "cshm_frames.tsv").open("w") as fh:
        fh.write("klasse\t" + "\t".join(cols) + "\n")
        for k, g in out.items():
            for d in g:
                fh.write(k + "\t" + "\t".join(str(d[c]) for c in cols) + "\n")
    print(f"\n[cshm] geschrieben: {OUT/'cshm_frames.tsv'}")


def cmd_selftest(argv):
    """Das Lineal gegen bekannte Geometrien, bevor es urteilt.

    Erwartung: ideales Oktaeder theta=60, ideales Prisma theta=0, und die
    Zwischenstufen entlang des Bailar-Pfades monoton dazwischen."""
    import numpy as np
    import metric_coord_shape as MCS
    OC = MCS._REFS[("CN6", "OC-6 octahedron")]
    TP = MCS._REFS[("CN6", "TPR-6 trigonal prism")]
    print(f"  ideales Oktaeder : theta = {_bailar_twist(OC)}   (erwartet 60)")
    print(f"  ideales Prisma   : theta = {_bailar_twist(TP)}   (erwartet  0)")
    print(f"  CShM(Oktaeder gegen TPR-Referenz) = "
          f"{MCS.cshm(np.asarray(OC, float), TP):.2f}")
    print(f"  CShM(Prisma gegen OC-Referenz)    = "
          f"{MCS.cshm(np.asarray(TP, float), OC):.2f}")
    print("\n  Bailar-Pfad: obere Dreiecksflaeche um phi verdreht")
    base = np.asarray(TP, float)
    ax = np.array([0.0, 0.0, 1.0])
    top = [i for i in range(6) if base[i] @ ax > 0]
    print(f"  {'phi':>5s} {'theta':>7s} {'CShM(OC-6)':>11s} {'CShM(TPR-6)':>12s}")
    for phi in (0, 10, 20, 30, 40, 50, 60):
        a = math.radians(phi)
        Rz = np.array([[math.cos(a), -math.sin(a), 0],
                       [math.sin(a), math.cos(a), 0], [0, 0, 1]])
        V = base.copy()
        for i in top:
            V[i] = Rz @ V[i]
        print(f"  {phi:5d} {str(_bailar_twist(V)):>7s} "
              f"{MCS.cshm(V, OC):11.2f} {MCS.cshm(V, TP):12.2f}")


CMDS = {"union": cmd_union, "mcnemar": cmd_mcnemar, "chelat": cmd_chelat,
        "cshm": cmd_cshm, "selftest": cmd_selftest}

if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in CMDS:
        print(__doc__)
        sys.exit(2)
    CMDS[sys.argv[1]](sys.argv[2:])
