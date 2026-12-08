#!/usr/bin/env python
"""SELBSTTEST: entscheidet das GUELTIGKEITSTOR wirklich ueber den POLYEDER?

ANLASS (27.08.2026 abends).  `DELFIN_EYE_GEOM_VOTE_VALID_ONLY` wurde gebaut,
eingereiht -- und ich habe in der Warteschlange selbst vermerkt, dass er den
gegenlaeufigen Selbsttest NICHT hat, den das CN-Tor hat (dort 5/5).  Nachgewiesen
waren nur zwei Lesestellen, Byte-Gleichheit im AUS-Zustand und die Reichweite.
Das ist zu wenig: ein Schalter, der gar nichts tut, haette all das auch bestanden.

DIESER TEST SCHLIESST DIE LUECKE, mit derselben Bauart wie beim CN-Tor:
    A  Schalter AUS                              -> Mehrheit ueber ALLE Frames
    B  AN, gueltig = NUR das MINDERHEITS-Lager   -> muss das MINDERHEITS-Polyeder liefern
    C  AN, gueltig = NUR das MEHRHEITS-Lager     -> muss das MEHRHEITS-Polyeder liefern
    D  AN, gueltig = LEER                        -> Rueckfall auf A
    E  AN, valid_mask = None                     -> wie AUS
B und C sind GEGENLAEUFIG.  Ein Schalter ohne Wirkung besteht C, faellt aber
durch B -- genau deshalb braucht es beide.

⚠️ DER TEST SUCHT SICH SEIN SYSTEM SELBST.  Er braucht eines, dessen Frames sich
   ueber den Polyeder UNEINIG sind; ein System mit nur einem Lager wuerde
   bestehen, ohne etwas zu zeigen.  Findet er keines, sagt er das und gibt 2
   zurueck, statt ein gruenes Haekchen zu drucken.

⚠️ WAS ER NICHT ZEIGT: ob die vom Auge gelieferte Gueltigkeitsmenge die
   chemisch richtige ist.  Nur, dass der Entscheid ihr folgt.

Gebrauch:  python harness/geomvote_selbsttest.py [--refcode X] [--max 40]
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

import argparse
import collections
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/weddell", workspace=True))

# Dasselbe Instrument wie der Lauf -- aus dem Augenstempel, nicht geraten.
STEMPEL = ("~/agent_workspace/MANTA2/results/"
           "eyever_unioniso10k_on.json")
try:
    with open(STEMPEL) as _fh:
        for _k, _v in json.load(_fh).items():
            if _k != "eye_version" and isinstance(_v, str):
                os.environ.setdefault(_k, _v)
except Exception as _exc:                                       # pragma: no cover
    print("⚠️ Augenstempel nicht lesbar (%s)" % _exc)
os.environ.setdefault("DELFIN_EYE_COVALENT_BONDS", "1")

import numpy as np                                              # noqa: E402
import find_isomer_coverage as ISO                              # noqa: E402

EYEPKG = ("~/agent_workspace/MANTA2/results/"
          "eyepkg_unioniso10k_on")


def _polyeder_lager(pfad):
    """Frames nach ihrem BESTPASSENDEN Polyeder gruppieren.

    Genau die Groesse, ueber die `_pick_geometry` abstimmt -- gerechnet mit
    seiner eigenen Funktion `_cshm_resid` gegen seine eigene Referenz
    `_GEOM_REF`, damit hier kein zweites Instrument entsteht."""
    frames = list(ISO.parse_multiframe_xyz(Path(pfad)))
    if not frames:
        return None, None, None
    mi_liste, donors_roh, stimmen = [], [], collections.Counter()
    for _h, atome in frames:
        mi = ISO._find_metal(atome)
        mi_liste.append(mi)
        if mi is None:
            donors_roh.append([])
            continue
        ds = ISO._find_donors(atome, mi, cn_cap=None)
        donors_roh.append(ds)
        stimmen[len(ds)] += 1
    if not stimmen:
        return None, None, None
    cn = stimmen.most_common(1)[0][0]
    donors = []
    for (_h, atome), mi in zip(frames, mi_liste):
        donors.append([] if mi is None
                       else ISO._find_donors(atome, mi, cn_cap=cn))
    kand = [gk for gk in ISO.CN_TO_GEOM_KEYS.get(cn, [])
            if gk in ISO._GEOM_REF and len(ISO._GEOM_REF[gk]) == cn]
    if len(kand) < 2:
        return cn, kand, None
    lager = collections.defaultdict(list)
    for i, ((_h, atome), mi, dn) in enumerate(zip(frames, mi_liste, donors)):
        if mi is None or len(dn) != cn:
            continue
        m = atome[mi]
        d = np.array([(atome[j][1], atome[j][2], atome[j][3]) for j in dn])
        u = d - np.array([m[1], m[2], m[3]])
        nn = np.linalg.norm(u, axis=1, keepdims=True)
        nn[nn < 1e-9] = 1.0
        u = u / nn
        best, br = None, float("inf")
        for gk in kand:
            r = ISO._cshm_resid(u, ISO._GEOM_REF[gk])
            if r < br:
                br, best = r, gk
        if best is not None:
            lager[best].append(i)
    return cn, kand, (frames, mi_liste, donors, dict(lager))


def _entscheid(frames, mi_liste, donors, cn, maske, schalter):
    if schalter:
        os.environ["DELFIN_EYE_GEOM_VOTE_VALID_ONLY"] = "1"
    else:
        os.environ.pop("DELFIN_EYE_GEOM_VOTE_VALID_ONLY", None)
    return ISO._pick_geometry(frames, mi_liste, donors, cn, valid_mask=maske)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--refcode", default=None)
    ap.add_argument("--max", type=int, default=40,
                    help="wie viele Systeme durchsucht werden, wenn kein "
                         "--refcode gegeben ist")
    args = ap.parse_args()

    if args.refcode:
        kandidaten = [args.refcode]
    else:
        kandidaten = sorted({f.split("_ON.xyz")[0]
                             for f in os.listdir(EYEPKG)
                             if f.endswith("_ON.xyz")})[:args.max]

    gewaehlt = None
    for rc in kandidaten:
        pfad = os.path.join(EYEPKG, rc + "_ON.xyz")
        if not os.path.isfile(pfad):
            continue
        try:
            cn, kand, daten = _polyeder_lager(pfad)
        except Exception:
            continue
        if daten and len(daten[3]) >= 2:
            gewaehlt = (rc, cn, kand, daten)
            break

    print("=" * 74)
    print("POLYEDER-ABSTIMMUNG -- SELBSTTEST")
    print("=" * 74)
    if gewaehlt is None:
        print("  ⚠️ KEIN System mit zwei Polyeder-Lagern unter %d durchsuchten."
              % len(kandidaten))
        print("     Ein System mit nur EINEM Lager wuerde bestehen, ohne etwas")
        print("     zu zeigen -- darum hier KEIN gruenes Haekchen.")
        return 2

    rc, cn, kand, (frames, mi_liste, donors, lager) = gewaehlt
    sortiert = sorted(lager.items(), key=lambda x: -len(x[1]))
    mehr, minder = sortiert[0][0], sortiert[1][0]
    print("  System                       %s" % rc)
    print("  Koordinationszahl            %d" % cn)
    print("  Kandidatenpolyeder           %s" % ", ".join(kand))
    print("  Lager je Frame-Bestpassung   %s"
          % {k: len(v) for k, v in sortiert})
    print("  MEHRHEIT %-22s %d Frames" % (mehr, len(lager[mehr])))
    print("  Minderheit %-20s %d Frames" % (minder, len(lager[minder])))
    print()

    n = len(frames)

    def _maske(idx):
        m = [False] * n
        for i in idx:
            m[i] = True
        return m

    faelle = [
        ("A  Schalter AUS (Grundlinie)", None, False, mehr),
        ("B  AN, gueltig = NUR Minderheit (%s)" % minder,
         _maske(lager[minder]), True, minder),
        ("C  AN, gueltig = NUR Mehrheit (%s)" % mehr,
         _maske(lager[mehr]), True, mehr),
        ("D  AN, gueltig = LEER -> Rueckfall", [False] * n, True, mehr),
        ("E  AN, valid_mask = None", None, True, mehr),
    ]
    ok = []
    for name, maske, sch, erwartet in faelle:
        got = _entscheid(frames, mi_liste, donors, cn, maske, sch)
        gut = (got == erwartet)
        ok.append(gut)
        print("  %-46s -> %-20s %s"
              % (name, got, "✅" if gut else "🔴 erwartet %s" % erwartet))

    print()
    print("=" * 74)
    if all(ok):
        print("✅ %d/%d -- der POLYEDER-Entscheid folgt der Gueltigkeitsmenge."
              % (sum(ok), len(ok)))
        print("   B und C sind GEGENLAEUFIG und beide richtig.  Ein Schalter ohne")
        print("   Wirkung haette C bestanden und waere an B gescheitert.")
        print("   A, D und E liefern die ALTE Antwort -- Rueckfall ist sicher.")
    else:
        print("🔴 %d/%d -- der Schalter tut NICHT, was er soll." % (sum(ok), len(ok)))
    print("=" * 74)
    print("⚠️ Das sagt NICHT, ob die Gueltigkeitsmenge des Auges die chemisch")
    print("   richtige ist -- nur, dass der Entscheid ihr folgt.")
    return 0 if all(ok) else 1


if __name__ == "__main__":
    raise SystemExit(main())
