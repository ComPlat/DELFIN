#!/usr/bin/env python
"""Faltungs-Schluessel: sagt der BAUER dasselbe wie das AUGE -- und fehlt der Metallring?

WOZU (25.08.2026).  TMC007758 baut 79 Frames, davon zwanzig mit Etiketten wie
`pucker-6 chair`, `pucker-6 boat`, `pucker-14 chair`.  Das Auge meldet trotzdem

    ccdc_pucker_realized  false
    ccdc_pucker_missing   ["6:chair"]
    fv_soft_types         ring_high_energy_pucker: 79   <- ALLE Frames

Ein Bauer, der "chair" ans Frame schreibt, waehrend das Auge auf allen 79 Frames
Hochenergie-Faltung sieht, misst etwas ANDERES als das Auge.  Genau diese Sorte
Sprachverschiedenheit hat am 23.08. den Atropisomer-Enumerator lahmgelegt
(Signatur 103/103 verschieden, Vorzeichen 87 -- beides aus zwei stillen Fehlern).
Ein Etikett ist keine Messung.

WAS DIESES WERKZEUG BEANTWORTET, und zwar getrennt:

  1. WELCHE BECKEN zeigt der Kristall?  Mit `M` markiert das Auge einen
     METALLACYCLUS (`find_conformer_coverage.py:376`).  Damit ist sofort sichtbar,
     ob der fehlende Ring das Metall enthaelt oder ein freier Ligandring ist.
  2. WELCHE BECKEN erreicht der Bau ueber ALLE Frames?  (Das Auge nimmt hier
     bewusst alle Frames, nicht nur gueltige -- `eye.py:1828`.)
  3. DIE SPRACHPROBE: fuer jedes Frame, dessen ETIKETT `chair`/`boat`/`twist`
     behauptet -- welches Becken vergibt der Detektor des AUGES wirklich?
     Stimmen Etikett und Detektor nicht ueberein, ist die Wurzel die Sprache,
     nicht die Chemie.
  4. DER NENNER: wie viele Ringe sieht das Auge ueberhaupt je Frame?  Ohne ihn
     ist "kein Becken getroffen" nicht von "keinen Ring gefunden" zu trennen.

Kein Bau, kein Schreiben.

    python pucker_schluessel_vergleich.py <REFCODE> [--archiv <dir>] [--kristall <dir>]
    python pucker_schluessel_vergleich.py --archiv <dir> --alle [--max N]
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

_M2 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_DET = os.path.join(_M2, "weddell", "detectors")
sys.path.insert(0, _DET)

import numpy as np                                          # noqa: E402
import find_conformer_coverage as CPK                       # noqa: E402
import atropisomer_sign as FR                               # noqa: E402

if not os.path.abspath(CPK.__file__).startswith(_DET + os.sep):
    raise SystemExit(f"ABBRUCH: find_conformer_coverage kam aus {CPK.__file__}, erwartet {_DET}")

_KRISTALL_VORGABE = _paper_path("quality_framework/CCDC_all/clean_v2", workspace=True)


def _pk_fp_lesbar(fp) -> list:
    """Denselben Text wie das Auge: `6:chair`, `6M:boat` -- M heisst Metallacyclus."""
    return sorted(f"{s}{'M' if m else ''}:{b}"
                  for (s, m, b), c in fp.items() for _ in range(c))


def _pk_frames(pfad):
    """(Etikett, [(sym,x,y,z), ...]) je Frame -- H bleibt drin, das Auge wirft es selbst weg.

    ⚠ DIE ETIKETTEN KOMMEN AUS DER DATEI, NICHT AUS `_read_frames`.  Erster Entwurf
    (25.08.) rief `FR._read_frames` und nahm an, es liefere (label, syms, P).  Es
    liefert (syms, P) -- das Etikett war also IMMER leer, und die Sprachprobe meldete
    "kein Frame traegt ein Faltungswort".  Das sah aus wie ein Befund ueber den Bauer
    und war ein Fehler des Messgeraets.  Deshalb hier der eigene, stumpfe Leser:
    Zeile 1 = Atomzahl, Zeile 2 = Kommentar/Etikett, dann N Atomzeilen."""
    aus = []
    with open(pfad) as fh:
        zeilen = fh.read().splitlines()
    i = 0
    while i < len(zeilen):
        kopf = zeilen[i].strip()
        if not kopf:
            i += 1
            continue
        try:
            n = int(kopf)
        except ValueError:
            i += 1
            continue
        lbl = zeilen[i + 1].strip() if i + 1 < len(zeilen) else ""
        atome = []
        for j in range(i + 2, min(i + 2 + n, len(zeilen))):
            t = zeilen[j].split()
            if len(t) < 4:
                continue
            try:
                atome.append((t[0], float(t[1]), float(t[2]), float(t[3])))
            except ValueError:
                continue
        if len(atome) == n:
            aus.append((lbl, atome))
        i += 2 + n
    return aus


def _pk_etikett_becken(lbl: str) -> str:
    """Was BEHAUPTET das Etikett des Bauers?  Nur die groben Woerter, kein Raten."""
    l = (lbl or "").lower()
    for w in ("chair", "boat", "twist", "envelope", "planar"):
        if w in l:
            return w
    return ""


def _pk_ein_system(rc: str, archiv: str, kristall: str, knapp: bool = False) -> dict:
    kpfad = os.path.join(kristall, f"{rc}.xyz")
    bpfad = os.path.join(archiv, f"{rc}.xyz")
    if not os.path.exists(kpfad) or not os.path.exists(bpfad):
        return {"rc": rc, "fehler": "Datei fehlt"}
    kf = _pk_frames(kpfad)
    if not kf:
        return {"rc": rc, "fehler": "Kristall unlesbar"}
    _lbl, katome = kf[0]
    kx = np.array([(a[1], a[2], a[3]) for a in katome], float)
    kfp = CPK._ring_basins_of_frame(katome, kx)

    bframes = _pk_frames(bpfad)
    vereinigt = {}
    je_frame = []
    for lbl, atome in bframes:
        bx = np.array([(a[1], a[2], a[3]) for a in atome], float)
        try:
            ffp = CPK._ring_basins_of_frame(atome, bx)
        except Exception:
            ffp = Counter()
        for k, c in ffp.items():
            if c > vereinigt.get(k, 0):
                vereinigt[k] = c
        je_frame.append((lbl, ffp))

    fehlt = []
    for k, c in kfp.items():
        d = c - vereinigt.get(k, 0)
        if d > 0:
            s, m, b = k
            fehlt += [f"{s}{'M' if m else ''}:{b}"] * d

    erg = {
        "rc": rc,
        "n_frames": len(bframes),
        "kristall": _pk_fp_lesbar(kfp),
        "erreicht": _pk_fp_lesbar(vereinigt),
        "fehlt": sorted(fehlt),
        "kristall_metallring": sum(c for (s, m, b), c in kfp.items() if m),
        "kristall_freier_ring": sum(c for (s, m, b), c in kfp.items() if not m),
        "erreicht_metallring": sum(c for (s, m, b), c in vereinigt.items() if m),
        "fehlt_metallring": sum(1 for x in fehlt if "M:" in x),
        "je_frame": je_frame,
    }
    return erg


def _pk_sprachprobe(erg: dict) -> None:
    """Fuer jedes Frame mit einem Faltungswort im Etikett: was sagt das Auge?"""
    print("\n=== SPRACHPROBE: Etikett des BAUERS gegen Becken des AUGES ===")
    treffer = 0
    gesamt = 0
    tafel = defaultdict(Counter)
    for lbl, ffp in erg["je_frame"]:
        wort = _pk_etikett_becken(lbl)
        if not wort:
            continue
        gesamt += 1
        becken = {b for (s, m, b), c in ffp.items()}
        # Behauptet das Etikett `chair`, muss das Auge IRGENDWO `chair` sehen.
        if any(wort in str(b).lower() for b in becken):
            treffer += 1
        tafel[wort][",".join(sorted(str(b) for b in becken)) or "(kein Ring)"] += 1
    if gesamt == 0:
        print("  kein Frame traegt ein Faltungswort im Etikett -- nichts zu vergleichen")
        return
    print(f"  Frames mit Faltungswort: {gesamt}   davon vom Auge BESTAETIGT: {treffer}"
          f"  ({treffer * 100.0 / gesamt:.1f} %)")
    for wort in sorted(tafel):
        print(f"  Etikett sagt '{wort}':")
        for becken, n in tafel[wort].most_common(6):
            print(f"      Auge sieht  {becken:<44} {n}x")
    if treffer == 0:
        print("  ⛔ NULL Uebereinstimmung -- Bauer und Auge messen NICHT dasselbe.")


def main() -> int:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    archiv = sys.argv[sys.argv.index("--archiv") + 1] if "--archiv" in sys.argv else ""
    kristall = sys.argv[sys.argv.index("--kristall") + 1] if "--kristall" in sys.argv \
        else _KRISTALL_VORGABE
    nmax = int(sys.argv[sys.argv.index("--max") + 1]) if "--max" in sys.argv else 400
    if not archiv:
        print(__doc__)
        return 1

    if "--alle" in sys.argv:
        dateien = sorted(f[:-4] for f in os.listdir(archiv) if f.endswith(".xyz"))[:nmax]
        z = Counter()
        beckenA, beckenB = Counter(), Counter()
        for rc in dateien:
            e = _pk_ein_system(rc, archiv, kristall, knapp=True)
            if e.get("fehler"):
                z["uebersprungen"] += 1
                continue
            z["systeme"] += 1
            if e["kristall_metallring"]:
                z["kristall_hat_metallring"] += 1
            if e["kristall_freier_ring"]:
                z["kristall_hat_freien_ring"] += 1
            if e["fehlt"]:
                z["unvollstaendig"] += 1
            if e["fehlt_metallring"]:
                z["fehlt_ein_METALLring"] += 1
            if e["fehlt"] and not e["fehlt_metallring"]:
                z["fehlt_nur_freie_ringe"] += 1
            if e["kristall_metallring"] and not e["erreicht_metallring"]:
                z["metallring_NIE_erreicht"] += 1
            # ── DIE TRENNUNG, AUF DIE ES ANKOMMT ────────────────────────────────
            # Ein fehlendes Becken hat ZWEI voellig verschiedene Ursachen, und die
            # Reparatur ist jeweils eine andere:
            #   ART A  das Becken kommt im Bau NIRGENDS vor  -> der Erzeuger fehlt
            #   ART B  das Becken kommt vor, aber nie oft genug IN EINEM FRAME
            #          -> der Erzeuger ist da, die KOMBINATION fehlt (Kreuzprodukt)
            # Ohne diese Trennung baut man einen Erzeuger, den es schon gibt.
            erreicht_menge = set(e["erreicht"])
            if e["fehlt"]:
                artA = [x for x in set(e["fehlt"]) if x not in erreicht_menge]
                artB = [x for x in set(e["fehlt"]) if x in erreicht_menge]
                if artA:
                    z["A_becken_kommt_NIRGENDS_vor"] += 1
                    # WELCHES Becken fehlt -- ohne diese Aufschluesselung weiss man,
                    # DASS ein Erzeuger fehlt, aber nicht WELCHER.  Ist es immer
                    # dasselbe Becken, ist EIN Erzeuger die ganze Antwort.
                    for x in set(artA):
                        beckenA[x] += 1
                if artB:
                    z["B_nur_die_KOMBINATION_fehlt"] += 1
                    for x in set(artB):
                        beckenB[x] += 1
                if artB and not artA:
                    z["B_rein"] += 1
                for x in artB:
                    if "M:" in x:
                        z["B_davon_METALLring"] += 1
                        break
        n = max(1, z["systeme"])
        print(f"\n=== {archiv}: {z['systeme']} Systeme ===")
        for k in ("kristall_hat_metallring", "kristall_hat_freien_ring", "unvollstaendig",
                  "A_becken_kommt_NIRGENDS_vor", "B_nur_die_KOMBINATION_fehlt", "B_rein",
                  "B_davon_METALLring",
                  "fehlt_ein_METALLring", "fehlt_nur_freie_ringe", "metallring_NIE_erreicht",
                  "uebersprungen"):
            if k in z:
                print(f"  {k:<26} {z[k]:>5}   ({z[k] * 100.0 / n:.1f} %)")
        print("\n=== ART A -- WELCHER ERZEUGER FEHLT?  (Becken, das NIRGENDS vorkommt) ===")
        for becken, c in beckenA.most_common(14):
            mk = "  METALLRING" if "M:" in becken else ""
            print(f"  {becken:<24} {c:>5} Systeme{mk}")
        print("\n=== ART B -- welches Becken fehlt nur als KOMBINATION? ===")
        for becken, c in beckenB.most_common(10):
            mk = "  METALLRING" if "M:" in becken else ""
            print(f"  {becken:<24} {c:>5} Systeme{mk}")
        print("\n  NENNERPROBE: `kristall_hat_metallring` ist der Nenner fuer")
        print("  `metallring_NIE_erreicht`.  Ist er null, sagt die zweite Zahl NICHTS.")
        return 0

    if not args:
        print(__doc__)
        return 1
    rc = args[0]
    e = _pk_ein_system(rc, archiv, kristall)
    if e.get("fehler"):
        print(f"ABBRUCH: {e['fehler']}")
        return 1
    print(f"\n=== {rc} ===   {e['n_frames']} Bau-Frames, Kristall {kristall}")
    print(f"  KRISTALL zeigt   : {e['kristall']}")
    print(f"     davon Metallring {e['kristall_metallring']}, freier Ring {e['kristall_freier_ring']}")
    print(f"  BAU erreicht     : {e['erreicht']}")
    print(f"  FEHLT            : {e['fehlt'] or '(nichts)'}")
    if e["fehlt_metallring"]:
        print(f"     ⛔ davon {e['fehlt_metallring']} METALLACYCLUS-Becken")
    elif e["fehlt"]:
        print("     ⇒ es fehlen nur FREIE Ligandringe, kein Metallacyclus")
    _pk_sprachprobe(e)
    # ── DIE KOMBINATIONSFRAGE ────────────────────────────────────────────────────
    # Das Auge zaehlt je Fingerabdruck das MAXIMUM, das EIN EINZELNES Frame erreicht
    # (`find_conformer_coverage.py:379-381`: "a 2-chair crystal needs a frame with 2
    # chairs, not two 1-chair frames").  Zeigt der Kristall ein Becken MEHRFACH, ist
    # die Frage also nicht "kommt es vor", sondern "kommt es GLEICHZEITIG vor".
    mehrfach = {k: c for k, c in Counter(e["kristall"]).items() if c > 1}
    if mehrfach:
        print("\n=== KOMBINATIONSPROBE: der Kristall zeigt Becken MEHRFACH ===")
        for becken, c in sorted(mehrfach.items()):
            best = 0
            wo = ""
            for lbl, ffp in e["je_frame"]:
                n = sum(v for (s, m, b), v in ffp.items()
                        if f"{s}{'M' if m else ''}:{b}" == becken)
                if n > best:
                    best, wo = n, lbl
            zeichen = "✅" if best >= c else "⛔"
            print(f"  {zeichen} {becken}: Kristall {c}x -- bestes EINZELFRAME {best}x"
                  f"{'  (' + wo + ')' if wo else ''}")
            if best < c:
                anz = sum(1 for _l, f in e["je_frame"]
                          if sum(v for (s, m, b), v in f.items()
                                 if f"{s}{'M' if m else ''}:{b}" == becken) >= 1)
                print(f"       {anz} Frames erreichen es EINMAL, keines {c}x -- es fehlt")
                print("       nicht das Becken, sondern die KOMBINATION beider Ringe.")

    ringe = [sum(f.values()) for _l, f in e["je_frame"]]
    print(f"\n  NENNER: Ringe je Frame  min={min(ringe) if ringe else 0}"
          f"  median={sorted(ringe)[len(ringe) // 2] if ringe else 0}"
          f"  max={max(ringe) if ringe else 0}")
    print("     Ist das null, findet der Detektor keinen Ring -- dann sagt jedes")
    print("     'Becken fehlt' etwas ueber die Ringerkennung, nicht ueber die Faltung.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
