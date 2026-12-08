"""spiegel_isometrie.py -- IST der Spiegel eine Isometrie?  (21.08.2026)

WOZU.  mirrortail6k ist H0, und die vorregistrierte Attribution war eindeutig: 19 von 19
Verlust-Refcodes tragen ein `_mirror`-Frame (erwartet 5,4 bei 28,2 % Traegerquote).
Damit steht die Aussage im Raum, der SPIEGEL habe Kristallmerkmale gekostet -- und das
widerspricht dem Kostengesetz, denn eine Isometrie aendert keinen Abstand.

Genau zwei Erklaerungen, und dieser Test trennt sie OHNE einen einzigen Neubau:
  (a) der Spiegel ist KEINE Isometrie  -> Bauerfehler
  (b) das Auge zaehlt falsch           -> Augenfehler

WAS GEPRUEFT WIRD.  Eine Spiegelung erhaelt JEDEN paarweisen Abstand exakt.  Verglichen
wird also die vollstaendige Abstandsmatrix eines `_mirror`-Frames gegen die seines
Originals (dasselbe Grundetikett ohne `_mirror`).  Toleranz 1e-6 A -- eine echte
Reflexion ist bis auf Rundung exakt, nicht "ungefaehr".

⚠ ES WIRD NICHT UEBER FRAMES GEMITTELT.  Ein Mittelwert kann eine einzelne gebrochene
Spiegelung nicht sehen; ausgegeben wird die GROESSTE Abweichung und das Paar, an dem sie
sitzt.
"""
import sys, math, re
from pathlib import Path

RES = Path(__file__).resolve().parent.parent / "results"


def _frames(pfad):
    """[(etikett, [(sym,x,y,z), ...]), ...] aus einer Mehrframe-xyz."""
    out, zeilen = [], Path(pfad).read_text().splitlines()
    i = 0
    while i < len(zeilen):
        try:
            n = int(zeilen[i].strip())
        except Exception:
            break
        lab = zeilen[i + 1].strip() if i + 1 < len(zeilen) else ""
        at = []
        for k in range(i + 2, min(i + 2 + n, len(zeilen))):
            p = zeilen[k].split()
            if len(p) >= 4:
                at.append((p[0], float(p[1]), float(p[2]), float(p[3])))
        out.append((lab, at))
        i += 2 + n
    return out


def _dmax(a, b):
    """Groesste Abweichung der paarweisen Abstaende, plus das Paar."""
    n = min(len(a), len(b))
    worst, wij = 0.0, None
    for i in range(n):
        for j in range(i + 1, n):
            da = math.dist(a[i][1:], a[j][1:])
            db = math.dist(b[i][1:], b[j][1:])
            d = abs(da - db)
            if d > worst:
                worst, wij = d, (i, j, a[i][0], a[j][0], da, db)
    return worst, wij


def main(argv):
    if len(argv) < 3:
        sys.exit("gebrauch: spiegel_isometrie.py <archivname> <REFCODE> [REFCODE ...]")
    arch = RES / argv[1]
    ges_ok = ges_bad = 0
    for rc in argv[2:]:
        f = arch / f"{rc}.xyz"
        if not f.exists():
            print(f"{rc}: nicht im Archiv"); continue
        fr = _frames(f)
        nach = {}
        for _l, _a in fr:
            _p = _l.split()
            nach[_p[-1] if _p else _l] = _a
        paare = 0
        for lab, at in fr:
            _tag = lab.split()[-1] if lab.split() else lab
            if "_mirror" not in _tag:
                continue
            orig = _tag.replace("_mirror", "")
            if orig not in nach:
                continue
            paare += 1
            worst, wij = _dmax(nach[orig], at)
            n1, n2 = len(nach[orig]), len(at)
            status = "ISOMETRIE" if worst < 1e-6 else "KEINE ISOMETRIE"
            extra = ""
            if wij and worst >= 1e-6:
                i, j, s1, s2, da, db = wij
                extra = f"   groesste Abweichung {s1}{i}-{s2}{j}: {da:.4f} -> {db:.4f}"
            if n1 != n2:
                status += f"  ⚠ ATOMZAHL {n1} vs {n2}"
            print(f"{rc:10} {lab[:34]:34} max|dd|={worst:.2e}  {status}{extra}")
            if worst < 1e-6:
                ges_ok += 1
            else:
                ges_bad += 1
        if paare == 0:
            print(f"{rc}: kein _mirror-Frame mit auffindbarem Original")
    print(f"\nZUSAMMEN: {ges_ok} isometrisch, {ges_bad} NICHT isometrisch")
    if ges_bad:
        print("=> (a) DER SPIEGEL IST KEINE ISOMETRIE -- Bauerfehler, das Kostengesetz haelt.")
    elif ges_ok:
        print("=> (b) der Spiegel IST eine Isometrie -- dann zaehlt das AUGE falsch.")


if __name__ == "__main__":
    main(sys.argv)
