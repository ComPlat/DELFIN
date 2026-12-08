#!/usr/bin/env python3
"""cn_schalter_reichweite.py -- Reichweite JE CN-SCHALTER durch `decompose`.

FRAGE (27.08.2026).  `kappe_reichweite_je_schalter.py` hat die RESTMENGE gemessen:
480 von 6000 fallen an `decompose.py:836` (bzw. :640 im Hapto-Rumpf) mit
CN_OUT_OF_SCOPE, verteilt auf cn = 2/3/7/8/9/10-13.  Fuer cn 2,3,7,8,9 gibt es
Schalter -- keiner steht im Champion.  Diese Sonde misst, wieviele Systeme JE
SCHALTER wirklich durch `decompose` kommen.

DAS INSTRUMENT WIRD NICHT NACHGEBAUT.  Umgebungsaufbau (`_umgebung_aus_achsendatei`),
der `_bail`-Spion und der Einzelaufruf (`_einmal`) stehen bereits in
`kappe_reichweite_je_schalter.py` und sind dort am 27.08. gegen den echten
decompose gegengeprueft worden (Abschnitt C).  Dieses Modul IMPORTIERT sie.
Der Import hat Absicht als Nebenwirkung: er setzt die Champion-Umgebung aus der
Achsendatei und patcht `DEC._bail`.  Die drei CN-Schalter werden VORHER aus der
ererbten Shell-Umgebung geloescht -- stuende einer drin, waere er in ALLEN
Paessen gesetzt und damit eine KONSTANTE (Fehler vom 12.08.).

WICHTIG -- "CN-Tor offen" ist NICHT "zerlegt".  Hinter dem CN-Tor stehen noch
_default_geometry (:838), der Fragment-Split (:857), das Denticity-Tor und die
HEAVY-KAPPE (:1019).  Ein cn=9-System mit grossen Chelaten passiert das CN-Tor
und faellt drei Zeilen weiter an LIGAND_TOO_LARGE.  Deshalb wird BEIDES gemessen:
mit Champion-Kappen (die ehrliche Zahl) und mit offenen Kappen (die Obergrenze,
falls die Kappenschalter je eingereiht wuerden).

KANDIDATENMENGE = ALLE im Champion NICHT zerlegbaren Systeme, nicht nur die
CN_OUT_OF_SCOPE-Menge: ein System kann im HAPTO-Rumpf an CN scheitern (:640),
in den Werner-Rumpf durchfallen und dort aus einem ANDEREN Grund sterben --
dessen letzter _bail traegt dann nicht CN_OUT_OF_SCOPE, obwohl HIGHCN es
retten wuerde.  Systeme, die im Champion schon zerlegbar sind, koennen durch ein
rein additives `_allowed.update(...)` nicht verlieren; Kontrollpass P0 belegt es.

  P0  Champion (Kontrolle: muss die Rohdaten des 6000er-Laufs reproduzieren)
  P1  +DELFIN_FFFREE_CN_EXTEND     (nur Werner :833 -> {2,7,8})
  P2  +DELFIN_FFFREE_CN3           (Hapto :637 + Werner :831 -> {3})
  P3  +DELFIN_FFFREE_HIGHCN        (Hapto :635 + Werner :829 -> {7,8,9})
  P4  alle drei
  P5  alle drei + alle drei HEAVY-Kappen auf 100000 (Obergrenze)

NUR LESEN.  Kein Bau, kein Auge, kein Schreiben ausserhalb agent_workspace.

    /opt/delfin311/bin/python harness/cn_schalter_reichweite.py [--procs N] [--max N]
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


import json
import os
import sys
from collections import Counter

_WS = _paper_path("MANTA2", workspace=True)
sys.path.insert(0, os.path.join(_WS, "harness"))

# Die zu messenden Schalter VOR dem Import loeschen -- sonst waeren sie Konstante.
ZU_MESSEN = ("DELFIN_FFFREE_CN_EXTEND", "DELFIN_FFFREE_CN3", "DELFIN_FFFREE_HIGHCN",
             "DELFIN_CN_HIGH_ENABLE", "DELFIN_HIGH_CN_POLYHEDRA", "DELFIN_ALL_POLYHEDRA")
for _k in ZU_MESSEN:
    os.environ.pop(_k, None)

import kappe_reichweite_je_schalter as K                        # noqa: E402

for _k in ZU_MESSEN:                       # der Import darf sie nicht wieder setzen
    if _k in K._CHAMP:
        raise SystemExit(f"ABBRUCH: {_k} steht in der Achsendatei -- waere KONSTANTE")
    os.environ.pop(_k, None)

ROH = os.environ.get("CNS_ROH", os.path.join(_WS, "results/kappe_reichweite_roh_n6000.json"))

_MAX = None
_PROCS = 12
for _i, _a in enumerate(sys.argv):
    if _a == "--max":
        _MAX = int(sys.argv[_i + 1])
    elif _a == "--procs":
        _PROCS = int(sys.argv[_i + 1])

_CNX = {"DELFIN_FFFREE_CN_EXTEND": "1"}
_CN3 = {"DELFIN_FFFREE_CN3": "1"}
_HCN = {"DELFIN_FFFREE_HIGHCN": "1"}
_ALLE3 = {**_CNX, **_CN3, **_HCN}

PAESSE = [
    ("P0_champion", {}),
    ("P1_CN_EXTEND", _CNX),
    ("P2_CN3", _CN3),
    ("P3_HIGHCN", _HCN),
    ("P4_alle_drei", _ALLE3),
    ("P5_alle_drei_kappen_offen", {**_ALLE3, **K._OFFEN}),
]


def _alle_paesse(z):
    """Alle sechs Paesse in EINEM Arbeiteraufruf: `_prepare_mol_for_embedding` ist
    prozesslokal gecacht, der zweite bis sechste Aufruf derselben SMILES kostet
    fast nichts.  Getrennte Laeufe haetten den Preis sechsmal bezahlt."""
    import time
    rc, _, smi = z.partition("|")
    t0 = time.time()
    out = {}
    for name, extra in PAESSE:
        for k, v in extra.items():
            os.environ[k] = v
        r = K._einmal(smi)
        # (klasse, grund, detail-oder-cn_geom)
        out[name] = (r[0], r[1], r[5] if r[0] == "ok" else r[2])
        for k in extra:
            os.environ.pop(k, None)
    return (rc, out, round(time.time() - t0, 2))


def main() -> int:
    roh = json.load(open(ROH))
    N = int(roh["n"])
    base_alt = roh["base"]
    kandidaten = {r for r, v in base_alt.items() if v[0] != "ok"}
    smi_von = {}
    for ln in open(K.POOL):
        ln = ln.strip()
        if ln and "|" in ln:
            rc, _, smi = ln.partition("|")
            smi_von[rc] = smi
    zeilen = [f"{r}|{smi_von[r]}" for r in sorted(kandidaten) if r in smi_von]
    if _MAX:
        zeilen = zeilen[:_MAX]
    print(f"POOL      : {K.POOL}   NENNER (voller Pool) = {N}")
    print(f"ROHDATEN  : {os.path.basename(ROH)}")
    print(f"AXIS      : {os.path.basename(K.AXIS)}   "
          f"{len(K._AX.get('config_flags') or [])} Champion- + "
          f"{len(K._AX.get('on') or [])} Arm-Flaggen")
    print(f"KANDIDATEN: {len(zeilen)} (im Champion NICHT zerlegbar; die uebrigen "
          f"{N - len(kandidaten)} sind es bereits)")
    for f in ZU_MESSEN:
        print(f"    {f:<32} = {os.environ.get(f, '(nicht gesetzt)')}   <- muss ungesetzt sein")

    import time
    from multiprocessing import Pool as _MP
    erg, zeiten = {}, []
    t0 = time.time()
    fertig = 0
    with _MP(processes=_PROCS) as p:
        for rc, out, dt in p.imap_unordered(_alle_paesse, zeilen, chunksize=1):
            erg[rc] = out
            zeiten.append(dt)
            fertig += 1
            if fertig % 250 == 0:
                el = time.time() - t0
                print(f"    [{fertig}/{len(zeilen)}]  {el/60:.1f} min -> "
                      f"hochgerechnet {el/fertig*len(zeilen)/60:.1f} min", flush=True)
    zeiten.sort()
    nz = len(zeiten)
    print(f"[messlauf] {nz} Systeme, {(time.time()-t0)/60:.1f} min bei {_PROCS} Prozessen; "
          f"p50={zeiten[nz//2]:.2f}s p95={zeiten[int(0.95*nz)]:.2f}s max={zeiten[-1]:.2f}s",
          flush=True)

    # ---- Kontrolle P0 gegen die Rohdaten des 6000er-Laufs --------------------
    gleich = sum(1 for r, o in erg.items() if o["P0_champion"][1] == base_alt[r][1])
    p0_ok = {r for r, o in erg.items() if o["P0_champion"][0] == "ok"}
    print(f"\n=== KONTROLLE P0 (NENNER {len(erg)}) ===")
    print(f"    Ablehnungsgrund identisch zum 6000er-Lauf : {gleich} von {len(erg)}")
    print(f"    P0 doch zerlegbar (muss 0 sein)           : {len(p0_ok)}")

    # ---- Reichweite je Pass --------------------------------------------------
    print(f"\n=== REICHWEITE JE SCHALTER  (NENNER {N}; Champion-Basis = "
          f"{N - len(kandidaten)} zerlegbar) ===")
    print(f"    {'Pass':<28}{'neu ok':>8}{'% von N':>9}{'x0,565':>8}   Verteilung nach cn")
    mengen = {}
    for name, _ in PAESSE:
        neu = {r for r, o in erg.items() if o[name][0] == "ok"} - p0_ok
        mengen[name] = neu
        cnv = Counter((erg[r][name][2] or "?").split("|")[0] for r in neu)
        vert = " ".join(f"cn{k}:{v}" for k, v in sorted(cnv.items(), key=lambda x: -x[1])[:9])
        print(f"    {name:<28}{len(neu):>8}{100.0*len(neu)/N:>8.2f}%"
              f"{len(neu)*0.565:>8.0f}   {vert}")

    # ---- Wohin faellt, wer das CN-Tor passiert? ------------------------------
    cn_oos = {r for r, v in base_alt.items()
              if v[0] != "ok" and v[1] == "CN_OUT_OF_SCOPE" and r in erg}
    print(f"\n=== WOHIN FAELLT, WER DAS CN-TOR PASSIERT?  (NENNER {len(cn_oos)} "
          f"Systeme mit BASE-Grund CN_OUT_OF_SCOPE) ===")
    for pname in ("P4_alle_drei", "P5_alle_drei_kappen_offen"):
        c = Counter(erg[r][pname][1] if erg[r][pname][0] != "ok" else "OK_zerlegt"
                    for r in cn_oos)
        print(f"    -- {pname} --")
        for k, v in c.most_common():
            print(f"       {k:<26} {v:>5}  ({100.0*v/max(1, len(cn_oos)):5.1f} % von "
                  f"{len(cn_oos)})")

    # ---- je cn-Bucket --------------------------------------------------------
    print(f"\n=== JE cn-BUCKET: vom CN-Tor bis zum zerlegten System ===")
    bucket = {}
    for r in cn_oos:
        try:
            cn = int(base_alt[r][2].split("cn=")[1].split()[0])
        except Exception:
            cn = -1
        bucket.setdefault(cn, []).append(r)
    print(f"    {'cn':>4}{'im Pool':>9}{'P1 CNX':>9}{'P2 CN3':>9}{'P3 HCN':>9}"
          f"{'P4 alle':>9}{'P5 +Kappe':>11}")
    for cn in sorted(bucket):
        rs = bucket[cn]
        row = [cn, len(rs)]
        for pname in ("P1_CN_EXTEND", "P2_CN3", "P3_HIGHCN", "P4_alle_drei",
                      "P5_alle_drei_kappen_offen"):
            row.append(sum(1 for r in rs if erg[r][pname][0] == "ok"))
        print(f"    {row[0]:>4}{row[1]:>9}{row[2]:>9}{row[3]:>9}{row[4]:>9}"
              f"{row[5]:>9}{row[6]:>11}")

    # ---- Additivitaet --------------------------------------------------------
    s123 = mengen["P1_CN_EXTEND"] | mengen["P2_CN3"] | mengen["P3_HIGHCN"]
    print("\n=== ADDITIVITAET ===")
    print(f"    P1|P2|P3 vereinigt : {len(s123)}")
    print(f"    P4 gemeinsam       : {len(mengen['P4_alle_drei'])}")
    print(f"    P4 \\ (P1|P2|P3)    : {len(mengen['P4_alle_drei'] - s123)}  <- Kreuzgewinn")
    print(f"    (P1|P2|P3) \\ P4    : {len(s123 - mengen['P4_alle_drei'])}  <- muss 0 sein")
    print(f"    P1&P3 (cn7/8 doppelt abgedeckt): "
          f"{len(mengen['P1_CN_EXTEND'] & mengen['P3_HIGHCN'])}")

    # ⚠ DER NAME TRAEGT BEIDE NENNER -- Pool UND Kandidatenmenge.  Am 27.08. hat eine
    # Kleinsonde die Rohdaten eines 6000er-Laufs ueberschrieben, weil der Name nur den
    # Pool trug.  Eine Datei, die behauptet der Lauf zu sein und es nicht ist, ist
    # schlimmer als keine.
    aus = os.path.join(_WS, f"results/cn_schalter_reichweite_n{N}_kand{len(erg)}.json")
    with open(aus, "w") as fh:
        json.dump({"pool": K.POOL, "n_pool": N, "axis": K.AXIS, "roh": ROH,
                   "kandidaten": len(zeilen),
                   "reichweite": {k: sorted(v) for k, v in mengen.items()},
                   "erg": {r: {k: list(v) for k, v in o.items()} for r, o in erg.items()}},
                  fh)
    print(f"\nRohdaten -> {aus}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
