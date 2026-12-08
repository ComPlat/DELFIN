#!/usr/bin/env python
"""SELBSTTEST: entscheidet wirklich das GUELTIGKEITSTOR ueber die Koordinationszahl?

ANLASS (27.08.2026).  `find_isomer_coverage.analyse_complex` bestimmt `cn` als
Mehrheitsentscheid ueber ALLE Frames -- auch ueber topologisch kaputte.  Und `cn`
legt fest, wie der KRISTALL gelesen wird (`_isomer_fp_of_frame(..., cn)` ->
`_find_donors(cn_cap=cn)`).  Damit haengt der Fingerabdruck des Kristalls am Bau.

Gemessen an `unioniso10k`: von 8 `ccdc_isomer_lost` tragen SIEBEN einen
VERAENDERTEN Kristallabdruck.  TMC175808 ist der Musterfall --
    OFF   5 Frames, 0 kaputt  -> CN 6 -> [ClClClClSS]  in_expected TRUE
    ON   13 Frames, 8 kaputt  -> CN 4 -> [ClSClS]      in_expected FALSE
bei UNVERAENDERTEM `best_valid_rmsd` 0,276 -- demselben besten Frame.

DER SCHALTER `DELFIN_EYE_CN_VOTE_VALID_ONLY` laesst nur gueltige Frames abstimmen.

⚠️ WAS DIESER TEST BEWUSST NICHT TUT: er fragt nicht das Auge, welche Frames
   kaputt sind.  Dann pruefte er zwei Dinge auf einmal und koennte nicht sagen,
   welches gehalten hat.  Er UEBERGIBT die Gueltigkeitsmenge selbst und prueft
   nur die eine Frage: FOLGT der CN-Entscheid dieser Menge?  Darum die beiden
   GEGENLAEUFIGEN Faelle B und C -- dieselbe Datei, entgegengesetzte Vorgaben,
   entgegengesetzte Antworten.  Ein Test, der nur EINE Richtung prueft, wuerde
   auch dann bestehen, wenn der Schalter gar nichts tut.

Gebrauch:  python harness/cn_vote_selbsttest.py [--refcode TMC175808]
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
import os
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/weddell", workspace=True))

import json                                                     # noqa: E402

# ⚠️ DER TEST MUSS DASSELBE INSTRUMENT FAHREN WIE DER LAUF, sonst vergleicht er
#    zwei Augen.  Beim ersten Versuch tat er das NICHT: fuer TMC020955 lieferte er
#    `[NNNNNO]`, die gespeicherte Zeile sagt `[NN-N+NN-O]`.  Die `+`/`-` sind die
#    N-H-FALTUNGSVORZEICHEN aus `DELFIN_EYE_NH_STEREO=1` -- ein Schalter, den ich
#    nicht gesetzt hatte.  Bei TMC175808 (Cl/S-Donoren, kein N-H) fiel es nicht auf,
#    weil dort beide Fassungen dasselbe liefern.  Ein Test, der nur an dem Fall
#    geprueft wird, wo der Unterschied verschwindet, prueft nichts.
# ⇒ Die Umgebung wird aus dem AUGENSTEMPEL des Laufs gelesen, nicht geraten.
STEMPEL = ("~/agent_workspace/MANTA2/results/"
           "eyever_unioniso10k_on.json")
try:
    with open(STEMPEL) as _fh:
        for _k, _v in json.load(_fh).items():
            if _k != "eye_version" and isinstance(_v, str):
                os.environ.setdefault(_k, _v)
except Exception as _exc:                                       # pragma: no cover
    print("⚠️ Augenstempel nicht lesbar (%s) -- Test faehrt eine ANDERE "
          "Konfiguration als der Lauf, die Abdruecke sind dann nicht "
          "vergleichbar." % _exc)

os.environ.setdefault("DELFIN_EYE_COVALENT_BONDS", "1")
os.environ.setdefault("DELFIN_EYE_ISOMER_VALID_FRAME", "1")

import find_isomer_coverage as ISO                              # noqa: E402

# Genau das Paar, das das AUGE gelesen hat -- Bau und Kristall liegen im Augenpaket
# nebeneinander.  Ein anderswo geholter Kristall waere eine zweite Fehlerquelle.
EYEPKG = _paper_path("MANTA2/results/eyepkg_unioniso10k_on", workspace=True)


def _ein_durchgang(xyz, ccdc, valid_fkeys, schalter):
    """EIN Aufruf von analyse_complex unter genau einer Schalterstellung."""
    if schalter:
        os.environ["DELFIN_EYE_CN_VOTE_VALID_ONLY"] = "1"
    else:
        os.environ.pop("DELFIN_EYE_CN_VOTE_VALID_ONLY", None)
    return ISO.analyse_complex(Path(xyz), "", ccdc_xyz=ccdc,
                               valid_fkeys=valid_fkeys)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--refcode", default="TMC175808")
    args = ap.parse_args()
    rc = args.refcode

    xyz = os.path.join(EYEPKG, rc + "_ON.xyz")
    ccdc = os.path.join(EYEPKG, rc + "_CCDC.xyz")
    for p in (xyz, ccdc):
        if not os.path.isfile(p):
            print("FEHLT: %s" % p)
            return 2

    # Frames einlesen und nach ROHER Donorzahl gruppieren -- das ist die Groesse,
    # ueber die abgestimmt wird.
    frames = list(ISO.parse_multiframe_xyz(Path(xyz)))
    nach_cn = {}
    for _h, atoms in frames:
        mi = ISO._find_metal(atoms)
        if mi is None:
            continue
        n = len(ISO._find_donors(atoms, mi, cn_cap=None))
        nach_cn.setdefault(n, []).append(ISO._frame_content_key(atoms))
    verteilung = Counter({k: len(v) for k, v in nach_cn.items()})

    print("=" * 74)
    print("CN-ABSTIMMUNG -- SELBSTTEST an %s" % rc)
    print("=" * 74)
    print("  Frames gesamt                %d" % len(frames))
    print("  rohe Donorzahl -> wie oft    %s"
          % dict(sorted(verteilung.items())))
    if len(nach_cn) < 2:
        print("\n  ⚠️ NICHT AUSSAGEKRAEFTIG: alle Frames haben dieselbe Donorzahl.")
        print("     Ohne zwei Lager kann kein Entscheid zwischen ihnen geprueft")
        print("     werden.  Anderes System waehlen (--refcode).")
        return 2
    gross, klein = [c for c, _ in verteilung.most_common()][:2]
    print("  groesstes Lager  CN %-3d      %d Frames  <- gewinnt die Mehrheit"
          % (gross, verteilung[gross]))
    print("  zweites Lager    CN %-3d      %d Frames" % (klein, verteilung[klein]))
    print()

    faelle = [
        ("A  Schalter AUS (Grundlinie)",
         None, False, gross),
        ("B  AN, gueltig = NUR das kleine Lager (CN %d)" % klein,
         set(nach_cn[klein]), True, klein),
        ("C  AN, gueltig = NUR das grosse Lager (CN %d)" % gross,
         set(nach_cn[gross]), True, gross),
        ("D  AN, gueltig = LEER (alles kaputt) -> Rueckfall",
         set(), True, gross),
        ("E  AN, aber valid_fkeys=None (Auge liefert nichts)",
         None, True, gross),
    ]

    ergebnisse = []
    for name, vfk, schalter, erwartet in faelle:
        r = _ein_durchgang(xyz, ccdc, vfk, schalter)
        cn = r.get("cn")
        ok = (cn == erwartet)
        ergebnisse.append(ok)
        print("  %-48s cn=%-4s fp=%-20s %s"
              % (name, cn, str(r.get("ccdc_isomer_fp")),
                 "✅" if ok else "🔴 erwartet %s" % erwartet))
        if r.get("cn_vote_source"):
            print("     %-45s quelle=%s  waehler=%s  cn_alle=%s"
                  % ("", r.get("cn_vote_source"), r.get("cn_n_voters"),
                     r.get("cn_all_frames")))

    # ── SIND DIE GUELTIGEN FRAMES WIRKLICH DIE MIT DER HOHEN CN? ──────────────
    # Die Faelle B/C zeigen nur, DASS der Entscheid der Gueltigkeitsmenge folgt.
    # Ob die vom Auge gelieferte Menge die CN-6-Frames sind, laesst sich OHNE das
    # Auge beantworten: der OFF-Arm hat hier 5 Frames und NULL kaputte, und der
    # ON-Arm ist rein additiv (0 Frames fehlen, am 27.08. ueber das
    # Etiketten-Multiset geprueft).  Also sind die uebernommenen OFF-Frames die
    # unkaputten -- und man muss nur nachsehen, welche CN sie tragen.
    # ⚠️ Das Augenpaket nennt die Baudatei IMMER `<rc>_ON.xyz`, auch im OFF-Arm --
    #    der Suffix bezeichnet die Rolle im Paket (Bau gegen Kristall), nicht den
    #    Arm.  Wer hier `_OFF.xyz` sucht, findet nichts und haelt das fuer einen
    #    fehlenden Arm.
    off_xyz = os.path.join(EYEPKG.replace("_on", "_off"), rc + "_ON.xyz")
    if os.path.isfile(off_xyz):
        off_keys = set()
        off_cn = Counter()
        for _h, atoms in ISO.parse_multiframe_xyz(Path(off_xyz)):
            mi = ISO._find_metal(atoms)
            if mi is None:
                continue
            off_keys.add(ISO._frame_content_key(atoms))
            off_cn[len(ISO._find_donors(atoms, mi, cn_cap=None))] += 1
        uebernommen = Counter()
        for _h, atoms in frames:
            mi = ISO._find_metal(atoms)
            if mi is None:
                continue
            if ISO._frame_content_key(atoms) in off_keys:
                uebernommen[len(ISO._find_donors(atoms, mi, cn_cap=None))] += 1
        print()
        print("  ══ SIND DIE UEBERNOMMENEN (unkaputten) FRAMES DIE MIT HOHER CN? ══")
        print("     OFF-Arm insgesamt        %s" % dict(sorted(off_cn.items())))
        print("     davon im ON wiedergefunden %s" % dict(sorted(uebernommen.items())))
        if uebernommen and set(uebernommen) == {gross} and gross != klein:
            print("     ⚠️ die uebernommenen tragen die MEHRHEITS-CN -- kein Gewinn")
        elif uebernommen and klein in uebernommen and gross not in uebernommen:
            print("     ✅ die uebernommenen tragen GENAU die Minderheits-CN %d." % klein)
            print("        Der Gueltigkeitsentscheid waehlt damit dieselbe CN wie der")
            print("        OFF-Arm -- der Kristallabdruck kehrt zu seiner Lesart zurueck.")
        elif not uebernommen:
            print("     ⚠️ KEIN OFF-Frame im ON wiedergefunden -- dann ist der Arm nicht")
            print("        additiv und dieser Test sagt hier nichts.")
    else:
        print()
        print("  ⚠️ OFF-Augenpaket fehlt (%s) -- die Zusatzprobe entfaellt." % off_xyz)

    print()
    print("=" * 74)
    n_ok = sum(ergebnisse)
    if n_ok == len(faelle):
        print("✅ %d/%d -- der CN-Entscheid FOLGT der uebergebenen Gueltigkeitsmenge."
              % (n_ok, len(faelle)))
        print("   B und C sind GEGENLAEUFIG und beide richtig: es ist wirklich das")
        print("   Tor, das entscheidet, nicht die Framezahl und nicht der Zufall.")
        print("   A, D und E liefern die ALTE Antwort -- aus und Rueckfall sind sicher.")
    else:
        print("🔴 %d/%d -- der Schalter tut NICHT, was er soll." % (n_ok, len(faelle)))
    print("=" * 74)
    print("⚠️ WAS DAS NICHT ZEIGT: ob die vom AUGE gelieferte Gueltigkeitsmenge die")
    print("   chemisch richtige ist.  Nur, dass der Entscheid ihr folgt.  Ob die")
    print("   Reparatur netto hilft, entscheidet der Revalidierungslauf, nicht dieser")
    print("   Test.")
    return 0 if n_ok == len(faelle) else 1


if __name__ == "__main__":
    raise SystemExit(main())
