"""nr3_kaefig_zensus.py -- der NENNER fuer das koordinierende TERTIAERE N (27.08.2026).

WARUM NOCH EIN ZENSUS.  Zwei stehen schon, und keiner deckt diesen Fall ab:

  * `prochirale_flaechen_zensus.py` (Aufgabe #51, geschlossen mit 94/6000) zaehlt
    eta2-Olefine, Sulfoxide und Pnictoxide -- also FLAECHEN.  Ein koordinierendes
    NR3 kommt darin nicht vor.  Die 94 sagen ueber diese Klasse NICHTS.
  * `prochiral_zensus.py` (20.08.) zaehlt den XR-Fall MIT, aber nur unter der
    Bauer-Kennung `_pkey` (Radius 1) und ohne die Frage, ob die Arme in den
    Chelatring zuruecklaufen.  Genau diese zwei Bedingungen entscheiden aber, ob
    `_stereocenter_enum._find_centers` das Zentrum ueberhaupt annimmt.

DIESER ZENSUS TRENNT VIER DINGE, die sonst zu einer Zahl verschmelzen:

  A  KOORDINIERENDES NR3        N ohne H, mit genau 3 schweren Nichtmetall-Nachbarn,
                                das an mindestens ein Metall gebunden ist.
  B  KAEFIG UEBER DAS METALL    davon jene, bei denen >= 2 der drei Arme zum Metall
                                zurueckfuehren (`_stereocenter_enum._reaches_metal`).
                                Zwei Chelatringe an einem Donor heisst: die Konfiguration
                                ist durch das Geruest FESTGESETZT und eine Spiegelung
                                einzelner Arme ist keine Isometrie mehr.  Das ist der
                                TMC001133-Fall.
  C  ORGANISCHER KAEFIG         N in >= 2 Ringen, die KEIN Metall enthalten (DABCO,
                                Tren-Kaefig).  Getrennt ausgewiesen, weil der Bau
                                dort gar keinen Arm bewegen kann.
  D  BAUERURTEIL                die drei Bedingungen aus `_find_centers` (:202 drei
                                verschiedene Radius-1-Kennungen · :204 kein Arm
                                erreicht das Metall · :208 Arme ueberschneiden sich
                                nicht), einzeln gezaehlt.  So steht neben der Masse
                                sofort, WORAN sie scheitert.

⚠ ZWEI KENNUNGEN, ABSICHTLICH.  `_find_centers._pkey` laeuft auf einem 3D-Graphen MIT
expliziten Wasserstoffen; ein SMILES traegt sie implizit.  Gerechnet wird darum beides
(mit und ohne implizite H).  Weichen die Zahlen ab, ist die Differenz selbst der Befund.

⚠ AUFGABE (g): ZWEI UNABHAENGIGE STEREOGENE EINHEITEN.  Eine gemischte Konfiguration ist
ueberhaupt nur moeglich, wo mindestens ZWEI stereogene Einheiten sitzen.  Gezaehlt werden
vier Arten, jede einzeln und als Vereinigung:
    NR3_koord   koordinierendes tertiaeres N, drei paarweise VERSCHIEDENE Arme
    NHR2_koord  koordinierendes sekundaeres Amin (1 H, 2 verschiedene Arme) -- der XH-Fall,
                den `_stereocenter_enum` HEUTE baut
    CHALC_koord koordinierendes S/Se mit 2 verschiedenen Resten (Thioether/Sulfoxid)
    SP3C        sp3-Kohlenstoff-Stereozentrum im Geruest, im SMILES NICHT festgelegt
"Verschieden" heisst hier NICHT Radius 1, sondern die RDKit-Symmetrieklasse des ganzen
Molekuels (`CanonicalRankAtoms(breakTies=False)`).  Radius 1 unterscheidet zwei CH2-Arme
nie -- das ist der Grund, warum der Bauer die Zentren nicht sieht, und es waere ein
Zirkelschluss, mit derselben blinden Kennung den Nenner zu bestimmen.

GEBRAUCH
    /opt/delfin311/bin/python harness/nr3_kaefig_zensus.py results/pool_6000.txt [--namen]
"""
import sys
from collections import Counter

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except ImportError:                                   # pragma: no cover
    sys.exit("[nr3] RDKit nicht verfuegbar")

# Wortgleich aus harness/prochiral_zensus.py -- eine Quelle, keine Drift.
_METAL_Z = (set(range(21, 32)) | set(range(39, 51)) | set(range(57, 85))
            | set(range(89, 104)) | {3, 4, 11, 12, 13, 19, 20, 37, 38, 55, 56})


def _metallindizes(mol):
    return {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() in _METAL_Z}


def _arm_erreicht_metall(mol, start, sperre, metal_idx):
    """Bildet `_stereocenter_enum._reaches_metal` (:120) auf dem SMILES-Graphen nach:
    BFS ab `start`, nur der Donor `sperre` ist blockiert -- trifft sie ein Metall?"""
    seen, stack = {start, sperre}, [start]
    while stack:
        x = stack.pop()
        for nb in mol.GetAtomWithIdx(x).GetNeighbors():
            y = nb.GetIdx()
            if y in seen:
                continue
            if y in metal_idx:
                return True
            seen.add(y)
            stack.append(y)
    return False


def _armbaum(mol, start, blocked):
    """`_stereocenter_enum._subtree` (:105) auf dem SMILES-Graphen."""
    seen, stack = {start}, [start]
    while stack:
        x = stack.pop()
        for nb in mol.GetAtomWithIdx(x).GetNeighbors():
            y = nb.GetIdx()
            if y in blocked or y in seen:
                continue
            seen.add(y)
            stack.append(y)
    return seen


def _bauer_kennung(atom, metal_idx, mit_h):
    """`_find_centers._pkey` (:186).  `mit_h` haengt die impliziten H an, weil der
    Bauer auf einem Graphen MIT expliziten H arbeitet."""
    nachbarn = [n.GetSymbol() for n in atom.GetNeighbors() if n.GetIdx() not in metal_idx]
    if mit_h:
        nachbarn += ["H"] * atom.GetTotalNumHs()
    return (atom.GetSymbol(), tuple(sorted(nachbarn)))


def _symmetrieklassen(mol):
    """RDKit-Symmetrieklassen des GANZEN Molekuels.  None, wenn nicht berechenbar."""
    try:
        return list(Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=False))
    except Exception:
        return None


def _arme_verschieden(atom, metal_idx, klassen):
    """Sind alle schweren Nichtmetall-Arme paarweise verschieden?  Ohne Symmetrieklassen
    faellt der Test auf die Radius-1-Kennung zurueck."""
    arme = [n for n in atom.GetNeighbors()
            if n.GetIdx() not in metal_idx and n.GetSymbol() != "H"]
    if klassen is not None:
        k = [klassen[n.GetIdx()] for n in arme]
    else:
        k = [_bauer_kennung(n, metal_idx, True) for n in arme]
    return len(set(k)) == len(k)


def _ringe_ohne_metall(mol, idx, metal_idx):
    n = 0
    for r in mol.GetRingInfo().AtomRings():
        if idx in r and not any(x in metal_idx for x in r):
            n += 1
    return n


def _system(mol):
    """Alle Befunde EINES Systems."""
    metal_idx = _metallindizes(mol)
    c = Counter()
    if not metal_idx:
        return c
    klassen = _symmetrieklassen(mol)
    if klassen is None:
        c["ohne_symmetrieklassen"] = 1

    einheiten = 0
    for a in mol.GetAtoms():
        idx, sym = a.GetIdx(), a.GetSymbol()
        if idx in metal_idx:
            continue
        if not any(n.GetIdx() in metal_idx for n in a.GetNeighbors()):
            continue
        nh = a.GetTotalNumHs() + sum(1 for n in a.GetNeighbors() if n.GetSymbol() == "H")
        heavy = [n for n in a.GetNeighbors()
                 if n.GetIdx() not in metal_idx and n.GetSymbol() != "H"]

        # ---- A: koordinierendes tertiaeres N -------------------------------------
        if sym == "N" and nh == 0 and len(heavy) == 3:
            c["A_nr3_koord"] += 1
            n_ruecklauf = sum(1 for n in heavy
                              if _arm_erreicht_metall(mol, n.GetIdx(), idx, metal_idx))
            c["A_ruecklauf_%d" % n_ruecklauf] += 1
            if n_ruecklauf >= 2:
                c["B_kaefig_ueber_metall"] += 1
            if _ringe_ohne_metall(mol, idx, metal_idx) >= 2:
                c["C_organischer_kaefig"] += 1
            # ---- D: die drei Bedingungen aus _find_centers ------------------------
            for tag, mit_h in (("mitH", True), ("ohneH", False)):
                if len({_bauer_kennung(n, metal_idx, mit_h) for n in heavy}) == 3:
                    c["D_pkey_ok_%s" % tag] += 1
            if n_ruecklauf == 0:
                c["D_kein_arm_am_metall"] += 1
            blocked = {idx} | metal_idx
            subs = [_armbaum(mol, n.GetIdx(), blocked) for n in heavy]
            if len(subs[0] | subs[1] | subs[2]) == sum(len(s) for s in subs):
                c["D_arme_disjunkt"] += 1
                if (n_ruecklauf == 0
                        and len({_bauer_kennung(n, metal_idx, True) for n in heavy}) == 3):
                    c["D_VOM_BAUER_AKZEPTIERT"] += 1
            # ---- (g) stereogene Einheit? ------------------------------------------
            if _arme_verschieden(a, metal_idx, klassen):
                c["g_NR3_koord"] += 1
                einheiten += 1

        # ---- (g) weitere Einheitsarten --------------------------------------------
        if sym == "N" and nh == 1 and len(heavy) == 2:
            if _arme_verschieden(a, metal_idx, klassen):
                c["g_NHR2_koord"] += 1
                einheiten += 1
        if sym in ("S", "Se") and nh == 0 and len(heavy) == 2:
            if _arme_verschieden(a, metal_idx, klassen):
                c["g_CHALC_koord"] += 1
                einheiten += 1

    # ---- (g) sp3-C-Stereozentren im Geruest --------------------------------------
    try:
        zz = Chem.FindMolChiralCenters(mol, includeUnassigned=True,
                                       useLegacyImplementation=False)
        n_sp3c = sum(1 for i, _t in zz if i not in metal_idx)
    except Exception:
        n_sp3c = 0
    if n_sp3c:
        c["g_SP3C"] += n_sp3c
        einheiten += n_sp3c

    c["g_einheiten"] = einheiten
    return c


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    pfad, namen = argv[1], ("--namen" in argv)
    n_zeilen = n_parse = 0
    zentren, sys_mit = Counter(), Counter()
    refs, einheits_hist = {}, Counter()

    with open(pfad) as fh:
        for zeile in fh:
            zeile = zeile.strip()
            if not zeile:
                continue
            n_zeilen += 1
            ref, _, smi = zeile.partition("|")
            mol = Chem.MolFromSmiles(smi, sanitize=False)
            if mol is None:
                continue
            try:
                mol.UpdatePropertyCache(strict=False)
                Chem.FastFindRings(mol)
            except Exception:
                continue
            n_parse += 1
            c = _system(mol)
            e = c.pop("g_einheiten", 0)
            einheits_hist[min(e, 5)] += 1
            if e >= 2:
                sys_mit["g_ZWEI_ODER_MEHR_EINHEITEN"] += 1
                refs.setdefault("g2", []).append(ref)
            if c.get("g_NR3_koord", 0) >= 2:
                sys_mit["g_ZWEI_ODER_MEHR_NR3"] += 1
                refs.setdefault("g2nr3", []).append(ref)
            zentren.update(c)
            for k in c:
                sys_mit[k] += 1
                if k in ("A_nr3_koord", "B_kaefig_ueber_metall", "C_organischer_kaefig",
                         "D_VOM_BAUER_AKZEPTIERT"):
                    refs.setdefault(k, []).append(ref)

    print("=== ZENSUS KOORDINIERENDES TERTIAERES N  %s ===" % pfad)
    print("    Zeilen %d   parsebar %d" % (n_zeilen, n_parse))
    if not n_parse:
        return 1

    def zeig(k, txt):
        n = sys_mit.get(k, 0)
        print("      %-40s %5d von %d = %6.2f %%   (Zentren: %d)"
              % (txt, n, n_parse, 100.0 * n / n_parse, zentren.get(k, 0)))

    print("\n  (1) DIE MASSE -- SYSTEME (Nenner = parsebare Zeilen):")
    zeig("A_nr3_koord", "A koordinierendes tertiaeres N")
    zeig("B_kaefig_ueber_metall", "B davon Kaefig UEBER DAS METALL (>=2 Arme)")
    zeig("C_organischer_kaefig", "C davon organischer Kaefig (>=2 Ringe)")

    print("\n      Chelat-Ruecklauf je NR3-ZENTRUM (wieviele der 3 Arme zum Metall):")
    ges = sum(zentren.get("A_ruecklauf_%d" % i, 0) for i in range(4)) or 1
    for i in range(4):
        v = zentren.get("A_ruecklauf_%d" % i, 0)
        print("        %d Arme  %6d von %d = %5.1f %%" % (i, v, ges, 100.0 * v / ges))

    print("\n  (2) BAUERURTEIL -- die drei Bedingungen aus _find_centers, je ZENTRUM:")
    print("      Nenner = %d NR3-Zentren" % ges)
    for k, txt in (("D_pkey_ok_mitH", ":202 drei versch. Radius-1-Kennungen (mit impl. H)"),
                   ("D_pkey_ok_ohneH", ":202 dieselbe Bedingung OHNE implizite H"),
                   ("D_kein_arm_am_metall", ":204 kein Arm erreicht das Metall"),
                   ("D_arme_disjunkt", ":208 Arme ueberschneiden sich nicht"),
                   ("D_VOM_BAUER_AKZEPTIERT", "ALLE DREI -> Zentrum wird gebaut")):
        v = zentren.get(k, 0)
        print("        %-52s %6d = %5.2f %%" % (txt, v, 100.0 * v / ges))
    zeig("D_VOM_BAUER_AKZEPTIERT", "SYSTEME mit >=1 akzeptiertem NR3")

    print("\n  (g) ZWEI ODER MEHR UNABHAENGIGE STEREOGENE EINHEITEN:")
    for k, txt in (("g_NR3_koord", "koordinierendes NR3, Arme verschieden"),
                   ("g_NHR2_koord", "koordinierendes sek. Amin (XH, wird gebaut)"),
                   ("g_CHALC_koord", "koordinierendes S/Se, Reste verschieden"),
                   ("g_SP3C", "sp3-C-Stereozentrum im Geruest")):
        zeig(k, txt)
    print()
    zeig("g_ZWEI_ODER_MEHR_EINHEITEN", ">=2 Einheiten IRGENDWELCHER Art")
    zeig("g_ZWEI_ODER_MEHR_NR3", ">=2 koordinierende NR3 (TMC001133-Muster)")
    print("\n      Verteilung der Einheitenzahl je System:")
    for k in sorted(einheits_hist):
        v = einheits_hist[k]
        lab = ">=5" if k == 5 else str(k)
        print("        %-4s %5d von %d = %5.2f %%" % (lab, v, n_parse, 100.0 * v / n_parse))
    if sys_mit.get("ohne_symmetrieklassen"):
        print("\n      ⚠ ohne Symmetrieklassen (Rueckfall Radius 1): %d Systeme"
              % sys_mit["ohne_symmetrieklassen"])

    if namen:
        for k in ("A_nr3_koord", "B_kaefig_ueber_metall", "C_organischer_kaefig",
                  "D_VOM_BAUER_AKZEPTIERT", "g2", "g2nr3"):
            if refs.get(k):
                print("\n  %s (n=%d): %s" % (k, len(refs[k]), " ".join(refs[k][:500])))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
