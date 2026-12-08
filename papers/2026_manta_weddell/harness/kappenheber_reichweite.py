#!/usr/bin/env python
"""DIE SCHWERATOM-KAPPE: wie viele Systeme haengen an EINER Zahl?

ANLASS (27.08.2026).  TMC001133 -- der Nutzerfall mit der xtb-Zielgeometrie --
scheitert an `decompose.py:1019`:

    if nheavy / max(denticity, 1) > cap:  bail("LIGAND_TOO_LARGE")

TMC001133: 52 Schweratome auf 6 Donoren = **8,67 gegen cap 8**.  Es fehlten 0,67
Schweratome je Donor.

UND `LIGAND_TOO_LARGE` IST DIE GROESSTE LEGACY-URSACHE UEBERHAUPT:
2445 von 3975 Verwuerfen = 61,5 % (Partition vom 27.08.).

DREI UNABHAENGIGE KAPPENHEBER, alle Vorgabe AUS (decompose.py:1010-1018):
    MAX_HEAVY_PER_DONOR   `_heavy_cap()` -- 8, ODER `SEATING_HEAVY_CAP` (24),
                          sobald `CONFORMER_SEATING` an ist.  Hebt JEDEN Arm.
    _mono_cap             `MONO_HEAVY_CAP` (nur mit JOINT_DECLASH) -- MONODENTATE
    _chel_cap             `CHELATE_HEAVY_CAP` (12, nur mit CHELATE_BACKBONE) -- CHELAT
Der wirksame Wert ist das MAXIMUM der zutreffenden -- sie sind additiv, nicht
konkurrierend.

WAS HIER GEZAEHLT WIRD.  Je System: welchen Bailgrund liefert `decompose` unter
vier Umgebungen?
    A  Champion pur                 (KAPPA4 an, Kappen 8)
    B  + CHELATE_BACKBONE           (Chelatarme 12)
    C  + CONFORMER_SEATING          (jeder Arm 24)
    D  beide
Die Zahl, die zaehlt, ist: **wie viele Systeme wechseln von LIGAND_TOO_LARGE zu
"decompose liefert d"** -- also von Legacy in den FF-freien Pfad.

⚠️ DAS IST EINE OBERGRENZE, KEIN GEWINN.  `decompose` anzunehmen heisst nicht,
   dass danach eine Config entsteht; die vier Nutzerfaelle vom Vormittag kommen
   alle durch `decompose` und fallen SPAETER an `nchel=0`.  Diese Messung sagt,
   wie viele Systeme die Kappe HEUTE aussperrt -- nicht, wie viele am Ende einen
   besseren Manifold haetten.
⚠️ UND ES IST EIN SCOPE-WECHSEL: Systeme wandern von Legacy nach FF-frei.  Der
   Kollapsboden hat gezeigt, was das ohne `UNION` anrichtet (cap_LOST 31 gegen
   gained 1).  Jede Einreihung daraus traegt UNION.

Gebrauch:  python harness/kappenheber_reichweite.py [--sample N] [--pool DATEI]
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
import os
import sys
import tempfile

sys.path.insert(0, _paper_path("DELFIN_dev"))

POOL = _paper_path("MANTA2/results/pool_6000.txt", workspace=True)
AUS = ("~/agent_workspace/MANTA2/results/"
       "kappenheber_reichweite.txt")

# ⚠️ WARUM MEHR ALS VIER ARME (ergaenzt 27.08. nach dem ersten Ergebnis).
#    C_seating hat 95,3 % der Kappenfaelle geoeffnet, B_chelbb nur 32,9 %.  Die
#    Differenz kann ZWEI Ursachen haben, und ein Schalter, der beide traegt, ist
#    genau die Buendelung, die kein zuordenbares Verdikt zulaesst:
#        (i)  KAPPENHOEHE   -- 24 statt 12
#        (ii) ARMREICHWEITE -- JEDER Arm statt nur Chelatarme
#    Dazu kommt, dass `CONFORMER_SEATING` nicht nur die Kappe hebt, sondern die
#    Konformer-Setzung EINSCHALTET (`_heavy_cap()` liest SEATING_HEAVY_CAP nur,
#    wenn `_seating_enabled()`).  Sein A/B misst also DREI Dinge.
#    E und F trennen das: E hebt nur die HOEHE (Chelatarme auf 24, ohne Setzung),
#    F nur die ARMREICHWEITE (monodentate Arme, der schon eingereihte monocap19).
ARME = (
    ("A_champion", {}),
    ("B_chelbb", {"DELFIN_FFFREE_CHELATE_BACKBONE": "1"}),
    ("C_seating", {"DELFIN_FFFREE_CONFORMER_SEATING": "1"}),
    ("D_beide", {"DELFIN_FFFREE_CHELATE_BACKBONE": "1",
                 "DELFIN_FFFREE_CONFORMER_SEATING": "1"}),
    ("E_chel24", {"DELFIN_FFFREE_CHELATE_BACKBONE": "1",
                  "DELFIN_FFFREE_CHELATE_HEAVY_CAP": "24"}),
    ("F_mono19", {"DELFIN_FFFREE_JOINT_DECLASH": "1",
                  "DELFIN_FFFREE_MONO_HEAVY_CAP": "19"}),
    ("G_chel24_mono19", {"DELFIN_FFFREE_CHELATE_BACKBONE": "1",
                         "DELFIN_FFFREE_CHELATE_HEAVY_CAP": "24",
                         "DELFIN_FFFREE_JOINT_DECLASH": "1",
                         "DELFIN_FFFREE_MONO_HEAVY_CAP": "19"}),
)
# KAPPA4 steht im Champion (cli_manta.py:50) -- ohne ihn misst man den falschen
# Bailgrund.  Genau das hat die erste TMC001133-Messung getan.
GRUND_ENV = {"DELFIN_FFFREE_KAPPA4": "1"}


def _grund(smi, extra):
    """Bailgrund von decompose unter einer Umgebung.  '' = angenommen."""
    for k in ("DELFIN_FFFREE_CHELATE_BACKBONE", "DELFIN_FFFREE_CONFORMER_SEATING",
              "DELFIN_FFFREE_CHELATE_HEAVY_CAP", "DELFIN_FFFREE_JOINT_DECLASH",
              "DELFIN_FFFREE_MONO_HEAVY_CAP"):
        os.environ.pop(k, None)
    os.environ.update(GRUND_ENV)
    os.environ.update(extra)
    sp = tempfile.NamedTemporaryFile(prefix="kap_", suffix=".log", delete=False)
    sp.close()
    os.environ["DELFIN_FFFREE_ISO_TRACE"] = sp.name
    for name in list(sys.modules):
        if "delfin" in name:
            del sys.modules[name]
    try:
        from delfin.manta import decompose as DEC
        d = DEC.decompose(smi)
    except Exception as exc:
        return "AUSNAHME:%s" % type(exc).__name__
    finally:
        try:
            gr = ""
            with open(sp.name) as fh:
                for z in fh:
                    if "DECOMPOSE_" in z:
                        gr = z.split("DECOMPOSE_", 1)[1].strip().split()[0]
            os.unlink(sp.name)
        except Exception:
            gr = ""
    return "" if d is not None else (gr or "None_ohne_Grund")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", type=int, default=200)
    ap.add_argument("--pool", default=POOL)
    args = ap.parse_args()

    paare = []
    with open(args.pool) as fh:
        for z in fh:
            z = z.strip()
            if not z or z.startswith("#"):
                continue
            t = z.split("|", 1)
            if len(t) == 2:
                paare.append((t[0].strip(), t[1].strip()))
    # Deterministische Stichprobe: jedes k-te, kein Zufall -- so ist die Messung
    # wiederholbar und niemand muss einen Seed mitschleppen.
    schritt = max(1, len(paare) // args.sample)
    probe = paare[::schritt][:args.sample]

    zaehl = {n: collections.Counter() for n, _ in ARME}
    wechsel = collections.Counter()
    # 🔑 DIE MENGEN, NICHT NUR DIE ZAHLEN (ergaenzt 27.08. abends).  Der erste
    #    7-Arm-Lauf lieferte fuer `B_chelbb` und `F_mono19` in ALLEN FUENF
    #    Kategorien identische Werte (483/207/78/77/55).  Zwei verschiedene
    #    Schalter mit derselben Zahl sind entweder dieselbe Systemmenge oder
    #    einer ohne Wirkung -- und das unterscheidet keine Haeufigkeit, sondern
    #    nur die MENGE.  Ein Detektorname ist keine Messung; eine Haeufigkeit
    #    auch nicht.
    geoeffnet = {nm: set() for nm, _ in ARME}
    n = 0
    for rc, smi in probe:
        gr = {}
        for name, extra in ARME:
            gr[name] = _grund(smi, extra)
        n += 1
        for name, _ in ARME:
            zaehl[name][gr[name] or "ANGENOMMEN"] += 1
        if gr["A_champion"] == "LIGAND_TOO_LARGE":
            for name in [nm for nm, _ in ARME if nm != "A_champion"]:
                if gr[name] == "":
                    wechsel[name] += 1
                    geoeffnet[name].add(rc)
            wechsel["A_zu_gross"] += 1

    def _pz(a, b):
        return "%5.2f %%" % (100.0 * a / b) if b else "  n/a"

    L = []
    L.append("=" * 74)
    L.append("SCHWERATOM-KAPPE -- Stichprobe %d von %d (jedes %d-te, deterministisch)"
             % (n, len(paare), schritt))
    L.append("=" * 74)
    for name, _ in ARME:
        L.append("")
        L.append("  %s" % name)
        for g, c in zaehl[name].most_common(6):
            L.append("     %-26s %5d   %s" % (g, c, _pz(c, n)))
    L.append("")
    L.append("=" * 74)
    L.append("DIE ZAHL: wie viele der an der KAPPE gescheiterten kommen durch?")
    L.append("=" * 74)
    gross = wechsel["A_zu_gross"]
    L.append("  im Champion an LIGAND_TOO_LARGE gescheitert  %5d   %s"
             % (gross, _pz(gross, n)))
    _TXT = {"B_chelbb": "nur CHELATE_BACKBONE (Chelat 12)",
            "C_seating": "nur CONFORMER_SEATING (jeder Arm 24 + Setzung)",
            "D_beide": "CHELATE_BACKBONE + CONFORMER_SEATING",
            "E_chel24": "CHELATE_HEAVY_CAP=24 (Hoehe allein, Chelat)",
            "F_mono19": "MONO_HEAVY_CAP=19 (Armreichweite allein, monodentat)",
            "G_chel24_mono19": "E + F (Hoehe UND Armreichweite, OHNE Setzung)"}
    for name, _ in ARME:
        if name == "A_champion":
            continue
        L.append("     davon angenommen mit %-46s %5d   %s"
                 % (_TXT.get(name, name), wechsel[name], _pz(wechsel[name], gross)))
    if n:
        L.append("")
        L.append("  Hochgerechnet auf 6000:")
        for name, _ in ARME:
            if name == "A_champion":
                continue
            L.append("     %-18s ~%d Systeme wechseln Legacy -> FF-frei"
                     % (name, int(round(wechsel[name] / n * 6000))))
        L.append("")
        L.append("  🔑 DIE ZUORDNUNG LIEST MAN AN DEN DIFFERENZEN:")
        L.append("     G gegen C  ->  was die SETZUNG jenseits der Kappe bringt")
        L.append("     E gegen B  ->  was die HOEHE allein bringt (12 -> 24)")
        L.append("     F allein   ->  was die ARMREICHWEITE allein bringt")
        L.append("     Ist G ~ C, ist `CONFORMER_SEATING` NUR eine Kappe -- dann")
        L.append("     gehoert die Kappe eingereiht, nicht die Setzung.")
        L.append("")
        L.append("  ══ DIE MENGEN GEGENEINANDER (nicht die Zahlen) ══")
        L.append("     Zwei Arme koennen gleich VIELE Systeme oeffnen und trotzdem")
        L.append("     ANDERE.  Nur der Schnitt entscheidet, ob ein Schalter etwas")
        L.append("     Eigenes beitraegt oder nur dasselbe noch einmal sagt.")
        _paare = [("B_chelbb", "F_mono19"), ("E_chel24", "F_mono19"),
                  ("E_chel24", "B_chelbb"), ("G_chel24_mono19", "C_seating")]
        for a, b in _paare:
            sa, sb = geoeffnet.get(a, set()), geoeffnet.get(b, set())
            if not sa and not sb:
                continue
            schnitt = sa & sb
            L.append("     %-16s %3d  ∩ %-16s %3d  ->  Schnitt %3d"
                     % (a, len(sa), b, len(sb), len(schnitt)))
            L.append("        nur %-13s %3d   ·  nur %-13s %3d   ·  Jaccard %.2f"
                     % (a, len(sa - sb), b, len(sb - sa),
                        len(schnitt) / max(1, len(sa | sb))))
            if sa and sa == sb:
                L.append("        🔴 IDENTISCHE MENGE -- die beiden Schalter oeffnen")
                L.append("           DIESELBEN Systeme.  Sie sind hier KEINE zwei")
                L.append("           unabhaengigen Hebel und duerfen nicht addiert werden.")
    L.append("")
    L.append("  ⚠️ OBERGRENZE, KEIN GEWINN: `decompose` anzunehmen heisst nicht,")
    L.append("     dass danach eine Config entsteht.  Die vier Nutzerfaelle vom")
    L.append("     Vormittag kommen alle durch decompose und fallen SPAETER an")
    L.append("     nchel=0.")
    L.append("  ⛔ SCOPE-WECHSEL -> jede Einreihung daraus traegt UNION.")

    text = "\n".join(L)
    print(text)
    try:
        with open(AUS, "w") as fh:
            fh.write(text + "\n")
        print("\n[geschrieben] %s" % AUS)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
