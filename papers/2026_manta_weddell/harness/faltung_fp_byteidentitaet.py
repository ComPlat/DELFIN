#!/usr/bin/env python3
"""faltung_fp_byteidentitaet.py -- IST DAS PRAEDIKAT BEI VORGABE AUS BYTE-IDENTISCH?

Der Faltungs-Fingerabdruck verschaerft drei Entdopplungsstellen in
``delfin/manta/assemble_complex.py``:

    :3294  assemble_heteroleptic_ensemble   (_complex_rmsd < rmsd_dedup, 0,50)
    :5377  assemble_from_config             (_complex_rmsd < rmsd_dedup, 0,50)
    :3959  _dedup_builds                    (_rmsd_aligned  < rmsd_tol,  0,25)
             Aufrufstellen :4038 assemble_hapto_ensemble
                           :4076 assemble_hapto_axis_rotants

Alle drei haengen an DELFIN_FFFREE_DEDUP_FOLD_FP (Vorgabe 0).  Bei Vorgabe AUS
muss das Praedikat EXAKT das alte sein.  Behauptet wird das nicht -- es wird
gemessen: dieselbe Batterie laeuft gegen ZWEI Baeume und die Zahlen werden
BYTEWEISE verglichen (%.17g, also Rundreise-genau fuer float64).

Aufruf (ein Baum):
    faltung_fp_byteidentitaet.py --root /pfad/zum/baum --out /pfad/dump.txt
Vergleich beider Baeume erledigt ``faltung_fp_vergleich.sh``.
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


import argparse
import json
import os
import sys
from pathlib import Path

args_auswahl = ""          # von main() gesetzt: Zwischenspeicher der Batch-Auswahl


def _dump_frame(schreib, name, syms, P):
    schreib(f"# {name} natoms={len(syms)}\n")
    for s, row in zip(syms, P):
        schreib("%s %.17g %.17g %.17g\n" % (s, float(row[0]), float(row[1]),
                                            float(row[2])))


ZENSUS: dict = {}


def _zensiere(AC) -> None:
    """ZAEHLT DIE AUFRUFE STATT SIE ANZUNEHMEN.  Ein Schalter, der die Ausgabe nicht
    aendert, hat ZWEI moegliche Gruende, und sie sind nicht dasselbe:
      (a) die Entdopplung feuert auf dieser Batterie ueberhaupt nicht -- dann sagt
          der Nulltest nichts ueber den Mechanismus;
      (b) der Fingerabdruck wird nie gebildet (Ringliste None) -- dann ist der
          Schalter DUNKEL.
    Gezaehlt wird darum an vier Stellen, mit NENNER.  Nur im Zensusmodus."""
    from collections import Counter
    Z = Counter()
    ZENSUS["z"] = Z

    _rings0, _fp0, _same0 = (AC._fold_rings_from_blocks, AC._fold_fp, AC._fold_same)
    _crm0, _rma0 = AC._complex_rmsd, AC._rmsd_aligned

    def rings(blocks, syms):
        r = _rings0(blocks, syms)
        Z["ringliste_aufrufe"] += 1
        if r is None:
            Z["ringliste_None"] += 1
        else:
            Z["ringliste_ok"] += 1
            Z["ringe_gesamt"] += len(r)
        return r

    def fp(P, rs):
        f = _fp0(P, rs)
        Z["fp_aufrufe"] += 1
        Z["fp_None" if f is None else "fp_ok"] += 1
        return f

    def same(a, b):
        s = _same0(a, b)
        Z["fold_same_aufrufe"] += 1
        Z["fold_same_GLEICH" if s else "fold_same_VERSCHIEDEN"] += 1
        return s

    def crm(syms, Pa, Pb):
        v = _crm0(syms, Pa, Pb)
        Z["complex_rmsd_aufrufe"] += 1
        if v < 0.5:
            Z["complex_rmsd_unter_0.5"] += 1
        return v

    def rma(A, B):
        v = _rma0(A, B)
        Z["rmsd_aligned_aufrufe"] += 1
        if v < 0.25:
            Z["rmsd_aligned_unter_0.25"] += 1
        return v

    AC._fold_rings_from_blocks = rings
    AC._fold_fp = fp
    AC._fold_same = same
    AC._complex_rmsd = crm
    AC._rmsd_aligned = rma


def batterie(schreib, zensus: bool = False) -> None:
    import numpy as np
    from rdkit import Chem
    from delfin.manta import assemble_complex as AC

    if zensus and hasattr(AC, "_fold_rings_from_blocks"):
        _zensiere(AC)
    schreib(f"# modul {AC.__file__}\n")
    schreib(f"# DELFIN_FFFREE_DEDUP_FOLD_FP={os.environ.get('DELFIN_FFFREE_DEDUP_FOLD_FP', '<unset>')}\n")

    # ---- A) assemble_heteroleptic_ensemble  (Stelle :3294) -------------------
    # Cyclohexylamin: ein ECHTER faltbarer Sechsring im Ligandblock, Donor N = 0.
    # Genau die Achse, um die es geht -- ein aromatischer Ligand waere ein Nulltest.
    faelle = [
        ("OC-6 octahedron", "NC1CCCCC1", 0, 6),
        ("T-4 tetrahedron", "OC1CCCCC1", 0, 4),
        ("SP-4 square planar", "N1CCCCC1", 0, 4),   # Piperidin, Donor = Ring-N
        ("T-4 tetrahedron", "NC1CCC(C)CC1", 0, 4),
    ]
    for geom, smi, di, nvert in faelle:
        frag = Chem.MolFromSmiles(smi)
        if frag is None:
            schreib(f"# A {geom} {smi} SMILES-FEHLER\n")
            continue
        specs = [(frag, di)] * nvert
        try:
            fr = AC.assemble_heteroleptic_ensemble("Fe", geom, specs, n_frames=6)
        except Exception as e:
            schreib(f"# A {geom} {smi} AUSNAHME {type(e).__name__}\n")
            continue
        if not fr:
            schreib(f"# A {geom} {smi} KEINE FRAMES\n")
            continue
        schreib(f"# A {geom} {smi} n_frames={len(fr)}\n")
        for k, (syms, P) in enumerate(fr):
            _dump_frame(schreib, f"A/{geom}/{smi}/{k}", syms, P)

    # ---- B/C) ECHTE Systeme aus Batch.txt --------------------------------------
    # Kein erfundenes SMILES: genommen wird der Anfang desselben Korpus, auf dem der
    # Bau laeuft.  Ausgewaehlt wird DETERMINISTISCH -- die ersten Treffer, die
    # zerlegbar sind UND einen nicht-aromatischen Ring im Ligandblock tragen (ohne
    # den waere jeder Faltungstest ein Nulltest).
    from delfin.manta.decompose import decompose
    from delfin.manta import polya_isomer_count as PIC

    def _hat_faltbaren_ring(d) -> bool:
        for lg in d.get("ligands", ()):
            m = lg.get("mol")
            if m is None:
                continue
            for r in m.GetRingInfo().AtomRings():
                if 4 <= len(r) <= 12 and not all(
                        m.GetAtomWithIdx(int(j)).GetIsAromatic() for j in r):
                    return True
        return False

    # ⚠ Die AUSWAHL haengt nur an `decompose`, das ich nicht angefasst habe.  Sie
    #   wird darum einmal berechnet und gemerkt -- sonst zerlegt jeder der beiden
    #   Laeufe denselben Batchanfang noch einmal, was nichts beweist und Minuten
    #   kostet.  Die BATTERIE selbst laeuft in beiden Baeumen voll.
    batch = Path(_paper_path("MANTA2/Batch.txt", workspace=True))
    b_smi, c_smi = [], []
    if args_auswahl and Path(args_auswahl).exists():
        _sel = json.loads(Path(args_auswahl).read_text())
        b_smi, c_smi = _sel["B"], _sel["C"]
    elif batch.exists():
        for zeile in batch.read_text(errors="replace").splitlines()[:150]:
            if len(b_smi) >= 3 and len(c_smi) >= 2:
                break
            smi = zeile.split(";")[-1].strip()
            if not smi:
                continue
            try:
                d = decompose(smi)
            except Exception:
                continue
            if not d or not d.get("ligands"):
                continue
            if any(lg.get("is_eta") for lg in d["ligands"]):
                if len(c_smi) < 2:
                    c_smi.append(smi)          # eta-Bau: Stelle :3959 in echt
            elif _hat_faltbaren_ring(d) and len(b_smi) < 3:
                b_smi.append(smi)              # nur MIT faltbarem Ring, sonst Nulltest
        if args_auswahl:
            Path(args_auswahl).write_text(json.dumps({"B": b_smi, "C": c_smi}))
    schreib(f"# Batch-Auswahl B={len(b_smi)} C={len(c_smi)}\n")

    from delfin.manta.converter_backend import _GEOM_TO_POLYA
    for smi in b_smi:
        d = decompose(smi)
        if not d:
            schreib(f"# B {smi} NICHT ZERLEGBAR\n")
            continue
        ligs = d["ligands"]
        specs = [{"type": Chem.MolToSmiles(lg["mol"]),
                  "denticity": lg["denticity"],
                  "asym": len(set(lg.get("donor_elems", []))) > 1,
                  "rigid_planar": bool(lg.get("rigid_planar"))} for lg in ligs]
        geom_key = _GEOM_TO_POLYA.get(d["geometry"])
        try:
            cfgs = PIC.enumerate_chelate_configs(geom_key, specs)
        except Exception as e:
            schreib(f"# B {smi} CONFIG-AUSNAHME {type(e).__name__} geom={geom_key!r}\n")
            continue
        if not cfgs:
            schreib(f"# B {smi} KEINE CONFIG\n")
            continue
        try:
            out = AC.assemble_from_config(d["metal"], d["geometry"], cfgs[0], ligs,
                                          n_frames=6)
        except Exception as e:
            schreib(f"# B {smi} AUSNAHME {type(e).__name__}\n")
            continue
        if not out:
            schreib(f"# B {smi} KEIN BAU\n")
            continue
        if not isinstance(out, list):
            out = [out]
        schreib(f"# B {smi} n_frames={len(out)}\n")
        for k, tup in enumerate(out):
            _dump_frame(schreib, f"B/{smi}/{k}", tup[0], tup[1])

    # ---- C) _dedup_builds ueber die eta-Bauten  (Stelle :3959) ----------------
    for smi in c_smi:
        d = decompose(smi)
        if not d:
            schreib(f"# C {smi} NICHT ZERLEGBAR\n")
            continue
        for fn, kw in (("assemble_hapto_ensemble", {"max_builds": 12}),
                       ("assemble_hapto_axis_rotants", {"n_axis": 6, "max_builds": 12})):
            try:
                bl = getattr(AC, fn)(d["metal"], d["geometry"], d, **kw)
            except Exception as e:
                schreib(f"# C {smi} {fn} AUSNAHME {type(e).__name__}\n")
                continue
            if not bl:
                schreib(f"# C {smi} {fn} KEINE BAUTEN\n")
                continue
            schreib(f"# C {smi} {fn} n_builds={len(bl)}\n")
            for k, b in enumerate(bl):
                _dump_frame(schreib, f"C/{smi}/{fn}/{k}", b[0], b[1])

    # ---- D) _dedup_builds direkt, mit SYNTHETISCHEN Bauten --------------------
    # Deckt die Stelle auch dann ab, wenn C oben nichts zerlegen konnte: dieselbe
    # Funktion, deterministische Eingabe, kein RDKit noetig.
    rng = np.random.RandomState(20260826)
    syms = ["Fe"] + ["C"] * 18 + ["N"] * 3
    base = rng.normal(size=(22, 3)) * 1.4
    builds = []
    for k in range(24):
        Q = base.copy()
        # Spreizung bis weit UEBER rmsd_tol=0,25, damit die Entdopplung wirklich
        # entscheidet statt alles zu verschmelzen (sonst waere D ein Nulltest).
        Q[1:] += rng.normal(size=(21, 3)) * (0.05 + 0.12 * (k % 7))
        builds.append((list(syms), Q, [1, 2, 3], []))
    kept = AC._dedup_builds(builds)
    schreib(f"# D _dedup_builds n_in={len(builds)} n_kept={len(kept)}\n")
    for k, b in enumerate(kept):
        _dump_frame(schreib, f"D/synth/{k}", b[0], b[1])

    # ---- E) DAS PRAEDIKAT SELBST, mit einem ECHTEN Faltungspaar ---------------
    # D oben laeuft mit `fold_rings=None`, kann den Schalter also per Konstruktion
    # nicht zeigen.  E baut ein Paar, das GENAU der gemessene Fall ist: ein
    # Sechsring, der von Sessel auf GEGENsessel umschlaegt, waehrend der Rest des
    # Komplexes steht -- Gesamt-RMSD weit unter 0,25, Faltung entgegengesetzt.
    if not hasattr(AC, "_dedup_builds") or "fold_rings" not in AC._dedup_builds.__code__.co_varnames:
        schreib("# E nicht vorhanden (alte Fassung ohne fold_rings)\n")
        return
    nat = 60
    ring = list(range(1, 7))
    Pa = np.zeros((nat, 3))
    for j in range(1, nat):                       # ruhender Rest, deterministisch
        Pa[j] = [3.0 + 0.37 * j, 1.9 * ((j * 7) % 5), 1.3 * ((j * 3) % 4)]
    for k, idx in enumerate(ring):                # flacher Sechsring um den Ursprung
        Pa[idx] = [1.45 * np.cos(2 * np.pi * k / 6), 1.45 * np.sin(2 * np.pi * k / 6), 0.0]
    Pb = Pa.copy()
    for k, idx in enumerate(ring):                # Sessel  ->  GEGENsessel
        Pa[idx][2] = +0.25 * ((-1) ** k)
        Pb[idx][2] = -0.25 * ((-1) ** k)
    syms_e = ["Fe"] + ["C"] * (nat - 1)
    bl = [(list(syms_e), Pa, [1], []), (list(syms_e), Pb, [1], [])]
    rmsd_e = AC._rmsd_aligned(Pa, Pb)
    ohne = AC._dedup_builds(bl)
    mit = AC._dedup_builds(bl, fold_rings=[tuple(ring)])
    fa, fb = AC._fold_fp(Pa, [tuple(ring)]), AC._fold_fp(Pb, [tuple(ring)])
    schreib("# E sessel_gegen_gegensessel rmsd=%.4f n_ohne_fp=%d n_mit_fp=%d "
            "fold_same=%s\n" % (rmsd_e, len(ohne), len(mit),
                                AC._fold_same(fa, fb) if (fa and fb) else "None"))
    schreib(f"# E cp_vorher={fa} cp_nachher={fb}\n")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True, help="Baum, aus dem delfin importiert wird")
    ap.add_argument("--out", required=True)
    ap.add_argument("--auswahl", default="", help="Zwischenspeicher der Batch-Auswahl")
    ap.add_argument("--zensus", action="store_true",
                    help="Aufrufe zaehlen statt sie anzunehmen")
    args = ap.parse_args()
    global args_auswahl
    args_auswahl = args.auswahl
    sys.path.insert(0, str(Path(args.root).resolve()))
    buf: list = []
    batterie(buf.append, zensus=args.zensus)
    Path(args.out).write_text("".join(buf))
    print(f"{args.out}: {len(buf)} Zeilenblöcke")
    if args.zensus and "z" in ZENSUS:
        print("ZENSUS " + json.dumps(dict(sorted(ZENSUS["z"].items())),
                                     ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
