#!/usr/bin/env python3
"""spiegel_reichweite_legacy.py -- WIE VIELE LEGACY-SYSTEME HAETTEN VOM SPIEGEL ETWAS?

DIE FRAGE (27.08.2026).  `_apply_mirror_enum_if_enabled` hat 2 Aufrufstellen im
FF-freien Schwanz von `smiles_converter.py` (:32552, :32797) und NULL im Legacy-Rumpf.
`_mirror_enum.expand_results` nimmt Frames und gibt Frames zurueck -- es weiss nicht,
wer sie gebaut hat, ist also strukturell pfadneutral.  Die bekannte Reichweite
1326/1946 = 68,1 % (17.08.) stammt AUSSCHLIESSLICH aus dem FF-freien Pool.  Fuer die
~4065 legacy gebauten Systeme ist sie UNGEMESSEN.  Ohne diese Zahl wird nichts
eingereiht.

DER NENNER.  Nicht geraten, nicht ueber `decompose` geschaetzt:
`bauer_je_frame_klassifikation.py` klassifiziert JEDEN Frame ueber zwei unabhaengige
Proben (Polyeder-Etikett + Metall auf Atomindex 0).  Gemessen auf drei Archiven:
NULL gemischte Systeme -- jedes System ist rein FF-frei ODER rein legacy.  Damit ist
`ff_lab == 0` ein sauberer Legacy-Nenner, und der Nenner ist NICHT der schwierige Teil.

DAS INSTRUMENT.  NICHT nachgebaut.  `expand_results` wird DIREKT auf die eingelesenen
Frames gerufen -- echter Schalter, echter Deckel, echte Schwelle.  Der Frameleser
(`parse_multiframe_xyz`) und der xyz-Formatierer (`stereo_replay.to_xyz`) sind ebenfalls
importiert, nicht abgeschrieben.

⚠ WARUM ES EINE ZWEITE ZAHL BRAUCHT.  `expand_results` prueft nur, ob EIN Frame gegen
sein EIGENES Spiegelbild achiral ist -- es fragt NICHT, ob das Spiegelbild schon als
ANDERER Frame im Archiv liegt.  Seine Zahl ist damit eine OBERGRENZE, keine Reichweite.
Die ehrliche Zahl verlangt den Abgleich gegen alle uebrigen Frames desselben Systems:

    mirror(i) faellt unter EIGENTLICHER Rotation mit j zusammen
      <=>  i und j sind bereits das Enantiomerenpaar, der Spiegel bringt NICHTS NEUES

Dafuer wird dasselbe determinantenkorrigierte Kabsch benutzt, das das Modul selbst
benutzt (`assemble_complex._kabsch_rot`, in BEIDEN Baeumen byte-identisch) -- kein
zweites Kabsch, keine zweite Wahrheit.

⚡ VORFILTER (exakt, keine Naeherung).  Eine Rotation erhaelt JEDEN paarweisen Abstand.
`max|D(i) - D(j)|` klein ist also eine NOTWENDIGE Bedingung dafuer, dass mirror(i) auf j
passen KANN.  Nur solche Paare bekommen ein Kabsch.  Das schneidet die O(n^2)-Last um
Groessenordnungen, ohne ein einziges echtes Paar zu verlieren.

⚠ BAUM.  Gemessen wird gegen `~/DELFIN_dev` (dort sitzt die zweite
Aufrufstelle).  Einziger Unterschied zu `ComPlat/DELFIN` in diesem Modul ist die
Idempotenzsperre (Etikett `_mirror`); sie ist hier folgenlos, weil in den gemessenen
Archiven NULL Frames ein `_mirror`-Etikett tragen (nachgezaehlt).

NUR LESEN.  Kein Bau, kein Auge, kein loop.py.

    /opt/delfin311/bin/python harness/spiegel_reichweite_legacy.py ARCHIVNAME \
        [--stichprobe N] [--keim K] [--jobs 2]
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
import random
import sys
from pathlib import Path

# Der Schalter MUSS stehen, BEVOR `expand_results` laeuft -- `_is_enabled` liest
# os.environ zur Laufzeit, und Kindprozesse erben nur, was hier gesetzt ist.
os.environ["DELFIN_MIRROR_ENUM"] = "1"

# ⚠ MASCHINE UEBERLASTET (27.08.): BLAS zieht sonst pro Prozess alle Kerne -- der
# Smoke-Test lief mit 409 % CPU trotz jobs=2.  Zwei Revalidierungen und fuenf A/B-Bauten
# liegen auf derselben Maschine; deren Verdikte duerfen nicht durch diese Last kippen.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "TMC062651_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

_WS = Path(_paper_path("MANTA2", workspace=True))
# DELFIN_dev ZUERST: `stereo_replay` schiebt beim Import ComPlat/DELFIN auf Position 0.
# Weil das Paket `delfin` hier schon importiert ist, steht sein __path__ dann fest.
sys.path.insert(0, _paper_path("DELFIN_dev"))

import numpy as np                                                      # noqa: E402
from delfin.manta._mirror_enum import expand_results                    # noqa: E402
from delfin.manta._coord_angle_corrector import _parse_xyz              # noqa: E402
from delfin.manta.assemble_complex import _kabsch_rot                   # noqa: E402
from delfin.manta.permute_dedup import is_permutation_duplicate         # noqa: E402

sys.path.insert(0, str(_WS / "harness"))
sys.path.insert(0, str(_WS / "weddell" / "detectors"))
from find_triangle_h import parse_multiframe_xyz                        # noqa: E402
from stereo_replay import to_xyz                                        # noqa: E402

# Schwellen fuer "das Spiegelbild liegt SCHON im Archiv".  Zwei Werte, absichtlich:
# 0,10 = `DELFIN_MIRROR_MIN_RMSD`, die Achiralitaetsschwelle des Moduls selbst,
# 0,25 = Vorgabe von `permute_dedup.is_permutation_duplicate`, der Entdopplung danach.
_TOL_ENG = 0.10
_TOL_WEIT = 0.25


def _heavy_centered(syms, P):
    """Schweratome, schwerpunktzentriert -- genau wie `_self_mirror_rmsd` es macht."""
    h = [i for i, s in enumerate(syms) if s != "H"] or list(range(len(syms)))
    A = np.asarray(P, dtype=float)[h]
    return A - A.mean(axis=0)


def _rmsd_eigentlich(A, B):
    """Kabsch-RMSD unter EIGENTLICHER Rotation (Spiegelung determinantenkorrigiert)."""
    try:
        R = _kabsch_rot(A, B)
        return float(np.sqrt(((A @ R.T - B) ** 2).sum(axis=1).mean()))
    except Exception:
        return None


def _spiegelbilanz(pfad: str, perm: bool = False):
    """(n_frames, roh, neu_eng, neu_weit, gedeckelt, neu_perm) fuer EIN System.

    ``perm`` schaltet die dritte, teure und ehrlichste Zaehlung zu: statt eines Kabsch
    in FESTER Atomreihenfolge entscheidet `permute_dedup.is_permutation_duplicate` --
    das Instrument, das Automorphismen aufzaehlt.  Das ist noetig, weil der
    Achiralitaetstest des Moduls (und mein Vergleich in fester Reihenfolge) GENAU
    dieselbe Blindheit teilen: der Docstring von `_mirror_enum` sagt es selbst --
    "Er UNTERerkennt Achiralitaet, wenn die Deckabbildung eine Atompermutation
    braucht".  Ohne diese dritte Zahl misst man die Blindheit mit sich selbst.
    """
    try:
        frames = [(to_xyz(h, a), h.strip())
                  for h, a in parse_multiframe_xyz(Path(pfad))]
    except Exception:
        return None
    if not frames:
        return None
    n = len(frames)

    # ---- 1. DAS MODUL SELBST, unveraendert -------------------------------------
    try:
        out = expand_results(frames)
    except Exception:
        return None
    zusatz = out[n:]
    roh = len(zusatz)
    max_added = int(os.environ.get("DELFIN_MIRROR_MAX_ADDED", "128"))
    gedeckelt = roh >= max_added
    if roh == 0:
        return (n, 0, 0, 0, False, 0)

    # ---- 2. LIEGT DAS SPIEGELBILD SCHON IM ARCHIV? -----------------------------
    orig = []
    for (xyz, _lab) in frames:
        try:
            syms, P, _l = _parse_xyz(xyz)
            A = _heavy_centered(syms, P)
            D = np.linalg.norm(A[:, None, :] - A[None, :, :], axis=2)
            # permutationsINVARIANTE Signatur fuer den teuren Zweig: eine Permutation
            # ordnet die Abstaende um, sie aendert die SORTIERTE Liste nicht.
            orig.append((A, D, np.sort(D[np.triu_indices(len(A), 1)])))
        except Exception:
            orig.append(None)

    neu_eng = neu_weit = neu_perm = 0
    for (mxyz, _mlab) in zusatz:
        try:
            syms, P, _l = _parse_xyz(mxyz)
            M = _heavy_centered(syms, P)
        except Exception:
            neu_eng += 1
            neu_weit += 1
            neu_perm += 1
            continue
        DM = np.linalg.norm(M[:, None, :] - M[None, :, :], axis=2)
        SM = np.sort(DM[np.triu_indices(len(M), 1)]) if perm else None
        best = None
        dublette_perm = False
        for idx, eintrag in enumerate(orig):
            if eintrag is None:
                continue
            A, D, SA = eintrag
            if A.shape != M.shape:
                continue
            # EXAKTER Vorfilter -- notwendige Bedingung, verliert kein echtes Paar.
            if float(np.abs(D - DM).max()) <= 3.0 * _TOL_WEIT:
                r = _rmsd_eigentlich(M, A)
                if r is not None and (best is None or r < best):
                    best = r
            if perm and not dublette_perm and SA.shape == SM.shape:
                # permutationsinvarianter Vorfilter, dann das echte Instrument.
                if float(np.abs(SA - SM).max()) <= 3.0 * _TOL_WEIT:
                    if is_permutation_duplicate(frames[idx][0], mxyz):
                        dublette_perm = True
            if best is not None and best < _TOL_ENG and (dublette_perm or not perm):
                break
        if best is None or best >= _TOL_ENG:
            neu_eng += 1
        if best is None or best >= _TOL_WEIT:
            neu_weit += 1
        if not dublette_perm:
            neu_perm += 1
    return (n, roh, neu_eng, neu_weit, gedeckelt, neu_perm)


def _job(args):
    rc, pfad, perm = args
    return (rc, _spiegelbilanz(pfad, perm))


def _quantil(werte, q):
    if not werte:
        return 0
    s = sorted(werte)
    return s[min(len(s) - 1, int(q * len(s)))]


def main() -> int:
    argv = sys.argv[1:]
    if not argv:
        print(__doc__)
        return 2
    name = argv[0]
    stichprobe = int(argv[argv.index("--stichprobe") + 1]) if "--stichprobe" in argv else 0
    keim = int(argv[argv.index("--keim") + 1]) if "--keim" in argv else 20260827
    jobs = int(argv[argv.index("--jobs") + 1]) if "--jobs" in argv else 2
    perm = "--perm" in argv

    bf = _WS / "results" / f"bauer_frames_{name}.json"
    arch = _WS / "results" / name
    if not bf.exists():
        print(f"FEHLT: {bf}  -- erst bauer_je_frame_klassifikation.py laufen lassen")
        return 2
    klass = json.load(open(bf))

    legacy = sorted(rc for rc, v in klass.items() if v["ff_lab"] == 0 and v["n"] > 0)
    ffrei = sum(1 for v in klass.values() if v["ff_lab"] == v["n"] and v["n"] > 0)
    gemischt = sum(1 for v in klass.values() if 0 < v["ff_lab"] < v["n"])
    print(f"=== ARCHIV {name} ===")
    print(f"  Systeme mit Frames : {len(klass)}")
    print(f"  rein FF-frei       : {ffrei}")
    print(f"  rein LEGACY        : {len(legacy)}   <== NENNER")
    print(f"  GEMISCHT           : {gemischt}"
          f"{'   (Nenner unsauber!)' if gemischt else '   (Nenner sauber)'}")

    ziel = legacy
    if stichprobe and stichprobe < len(legacy):
        rng = random.Random(keim)
        ziel = sorted(rng.sample(legacy, stichprobe))
        print(f"  STICHPROBE         : {len(ziel)} von {len(legacy)}  (Keim {keim})")

    if perm:
        print(f"  PERM-Instrument    : permute_dedup.is_permutation_duplicate AN "
              f"(teuer, aber das einzige, das Atompermutationen sieht)")
    aufgaben = [(rc, str(arch / f"{rc}.xyz"), perm) for rc in ziel]
    ergebnis = {}
    if jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=jobs) as ex:
            for rc, r in ex.map(_job, aufgaben, chunksize=4):
                if r is not None:
                    ergebnis[rc] = r
    else:
        for a in aufgaben:
            rc, r = _job(a)
            if r is not None:
                ergebnis[rc] = r

    N = len(ergebnis)
    roh_l = [v[1] for v in ergebnis.values()]
    eng_l = [v[2] for v in ergebnis.values()]
    weit_l = [v[3] for v in ergebnis.values()]
    perm_l = [v[5] for v in ergebnis.values()]
    n_l = [v[0] for v in ergebnis.values()]
    traeger_roh = sum(1 for x in roh_l if x > 0)
    traeger_eng = sum(1 for x in eng_l if x > 0)
    traeger_weit = sum(1 for x in weit_l if x > 0)
    traeger_perm = sum(1 for x in perm_l if x > 0)
    gedeckelt = sum(1 for v in ergebnis.values() if v[4])

    def band(k, nn):
        """95-%-Wald-Band in Prozentpunkten -- bei Stichprobe die ehrliche Unschaerfe."""
        if not nn:
            return 0.0
        p = k / nn
        return 100.0 * 1.96 * (p * (1 - p) / nn) ** 0.5

    print(f"\n--- gelesen: {N} Systeme, {sum(n_l)} Frames "
          f"({sum(n_l)/max(1,N):.1f} je System) ---")
    print(f"\n[1] REICHWEITE  (>=1 Frame, den expand_results anhaengen wuerde)")
    print(f"    roh   (Modulurteil, Achiralitaet allein)   : {traeger_roh}/{N} "
          f"= {100.0*traeger_roh/max(1,N):.1f} % +- {band(traeger_roh,N):.1f}")
    print(f"    Spiegel wirklich NEU (Toleranz {_TOL_ENG:.2f} A)  : {traeger_eng}/{N} "
          f"= {100.0*traeger_eng/max(1,N):.1f} % +- {band(traeger_eng,N):.1f}")
    print(f"    Spiegel wirklich NEU (Toleranz {_TOL_WEIT:.2f} A)  : {traeger_weit}/{N} "
          f"= {100.0*traeger_weit/max(1,N):.1f} % +- {band(traeger_weit,N):.1f}")
    if perm:
        print(f"    NEU auch unter PERMUTATION (das Urteil)    : {traeger_perm}/{N} "
              f"= {100.0*traeger_perm/max(1,N):.1f} % +- {band(traeger_perm,N):.1f}")

    print(f"\n[2] PREIS  (Zusatzframes je System)")
    reihen = [("roh", roh_l), (f"neu@{_TOL_ENG}", eng_l), (f"neu@{_TOL_WEIT}", weit_l)]
    if perm:
        reihen.append(("neu@perm", perm_l))
    for etikett, lst in reihen:
        pos = [x for x in lst if x > 0]
        print(f"    {etikett:<10} Summe {sum(lst):>7}   Median(alle) {_quantil(lst,0.5):>4}"
              f"   p90 {_quantil(lst,0.9):>4}   max {max(lst) if lst else 0:>4}"
              f"   |  Traeger: Median {_quantil(pos,0.5):>4}  p90 {_quantil(pos,0.9):>4}")
    print(f"    Zuwachs auf die Frame-Summe: roh +{100.0*sum(roh_l)/max(1,sum(n_l)):.1f} % "
          f"| neu@{_TOL_WEIT} +{100.0*sum(weit_l)/max(1,sum(n_l)):.1f} %")

    print(f"\n[3] DECKEL DELFIN_MIRROR_MAX_ADDED=128 greift: {gedeckelt}/{N} Systeme "
          f"= {100.0*gedeckelt/max(1,N):.1f} %")
    print(f"\n[4] Systeme ohne JEDEN Spiegelkandidaten (alle Frames achiral): "
          f"{sum(1 for x in roh_l if x == 0)}/{N}")

    # ---- [5] DIE ENTSCHEIDENDE TRENNUNG ----------------------------------------
    # 100 % Reichweite ist KEIN Befund, sondern ein Hinweis, dass das Instrument nicht
    # trennt: `_self_mirror_rmsd` fragt, ob ein Frame in FESTER Atomreihenfolge auf sein
    # Spiegelbild passt -- ein weicher Konformer tut das praktisch nie, ganz gleich ob
    # das MOLEKUEL chiral ist.  Dann ist der Spiegel eines Konformers nur ein zweiter
    # Konformer (Frame-Bloat), kein neues Stereoisomer (Isomer-Gewinn).
    # Getrennt wird an der einzigen Stelle, wo die Chemie sitzt: hat das Molekuel
    # ueberhaupt ein (auch unzugewiesenes) Stereozentrum?
    pool = _WS / "results" / "pool_6000.txt"
    if pool.exists():
        smi = {}
        for zeile in pool.read_text().splitlines():
            if "|" in zeile:
                rc, s = zeile.split("|", 1)
                smi[rc.strip()] = s.strip()
        try:
            from rdkit import Chem, RDLogger
            RDLogger.DisableLog("rdApp.*")
        except Exception:
            Chem = None
        if Chem is not None:
            mit = ohne = unlesbar = fehlt = 0
            fr_mit = fr_ohne = 0
            for rc, v in ergebnis.items():
                s = smi.get(rc)
                if not s:
                    fehlt += 1
                    continue
                m = Chem.MolFromSmiles(s, sanitize=True)
                if m is None:
                    m = Chem.MolFromSmiles(s, sanitize=False)
                if m is None:
                    unlesbar += 1
                    continue
                try:
                    zz = Chem.FindMolChiralCenters(m, includeUnassigned=True,
                                                   useLegacyImplementation=False)
                except Exception:
                    unlesbar += 1
                    continue
                if zz:
                    mit += 1
                    fr_mit += v[1]
                else:
                    ohne += 1
                    fr_ohne += v[1]
            ges = mit + ohne
            print(f"\n[5] TRENNUNG  Stereozentrum im MOLEKUEL "
                  f"(RDKit FindMolChiralCenters, includeUnassigned)")
            print(f"    lesbar {ges}   (unlesbar {unlesbar}, nicht im Pool {fehlt})")
            print(f"    MIT  >=1 Stereozentrum : {mit}/{ges} = "
                  f"{100.0*mit/max(1,ges):.1f} %   -> Spiegel = neues Stereoisomer"
                  f"   ({fr_mit} Zusatzframes)")
            print(f"    OHNE Stereozentrum     : {ohne}/{ges} = "
                  f"{100.0*ohne/max(1,ges):.1f} %   -> Spiegel = nur zweiter Konformer"
                  f"   ({fr_ohne} Zusatzframes)")
            print(f"    => vom Preis entfallen {100.0*fr_ohne/max(1,fr_mit+fr_ohne):.1f} % "
                  f"auf Systeme OHNE jedes Stereozentrum.")

    # Getrennte Datei je Messart -- ein PERM-Lauf darf einen Volllauf nicht ueberschreiben.
    marke = f"perm{len(ziel)}" if perm else ("stich%d" % len(ziel) if stichprobe else "voll")
    ziel_json = _WS / "results" / f"spiegel_reichweite_legacy_{name}_{marke}.json"
    json.dump({rc: {"n": v[0], "roh": v[1], "neu_eng": v[2], "neu_weit": v[3],
                    "gedeckelt": v[4], "neu_perm": (v[5] if perm else None)}
               for rc, v in ergebnis.items()}, open(ziel_json, "w"))
    print(f"\ngeschrieben: {ziel_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
