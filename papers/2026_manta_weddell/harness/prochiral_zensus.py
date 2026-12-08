"""prochiral_zensus.py -- der NENNER fuer die prochirale Achse (User 20.08.).

WOZU.  Der Auftrag lautet "jede Ausrichtung prochiraler Systeme muss enumeriert werden".
Bevor gebaut wird, muss die MASSE stehen: wieviele Systeme tragen ueberhaupt einen Donor,
der durch die Koordination stereogen wird?  Ohne diesen Nenner ist jede spaetere
Reichweitenmeldung unlesbar -- Lehre aus dem Feuerzensus (14.08., "erreicht 0 UND feuert
990") und aus stereoff6k, das seine 44 von 109 vorher kannte.

WAS GEZAEHLT WIRD.  Ein koordinationserzeugtes Stereozentrum entsteht, wenn ein
nichtmetallischer Donor sein freies Elektronenpaar abgibt und die Konfiguration dadurch
festgesetzt wird.  Die noetige Substituentenzahl haengt an der Gruppe:

    Pnictogen (N, P, As)   3 Substituenten + M            -> stereogen, wenn alle 3 verschieden
    Chalkogen (S, Se)      2 Substituenten + M + Lonepair -> stereogen, wenn die 2 verschieden

_stereocenter_enum._STEREO_DONOR_ELEMENTS (:61) fuehrt NUR die Pnictogene.  Der Ausschluss
der Chalkogene ist begruendet mit "invert essentially barrierlessly" und mit zwei Faellen
belegt -- TMC044653 [OOOO] und TMC050021 [CC], also SAUERSTOFF und KOHLENSTOFF, nie Schwefel.
Am koordinierten Thioether liegt die Inversionsbarriere weit ueber der am Ether; die Zeile
dort sagt selbst "Chalcogen / other centres are a separate axis needing their own eye +
validation".  Dieser Zensus liefert deren Nenner -- er entscheidet NICHT, ob S stabil ist.

⚠ WELCHE UMGEBUNGSKENNUNG BENUTZT WIRD, UND WARUM DIESE.  Im Baum existieren ZWEI
Definitionen einer lokalen Umgebungsklasse:
    weddell/detectors/proton_state.py:143  _env_key(elem, nonmetal_nbrs, has_metal)
    delfin/manta/_stereocenter_enum.py:186 _pkey(x) = (sym, sorted(nichtmetall-Nachbarsymbole))
Dieser Zensus spiegelt **_pkey**, denn er soll vorhersagen, was DER BAUER faende.  Eine
eigene, strengere Kennung (etwa mit Knotengrad) wuerde weniger Zentren melden als der
Bauer spaeter erzeugt -- und die Differenz saehe aus wie ein Mechanismusfehler.

GEBRAUCH
    python harness/prochiral_zensus.py results/pool_6000.txt [--namen]
"""
import sys
from collections import Counter

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except ImportError:                                   # pragma: no cover
    sys.exit("[zensus] RDKit nicht verfuegbar")

# Grosszuegig gefasst: ein zuviel gezaehltes Metall macht einen Donor hoechstens
# unsichtbar, ein zuwenig ERFINDET Donoren.  Fehler in die sichere Richtung.
_METAL_Z = (set(range(21, 32)) | set(range(39, 51)) | set(range(57, 85))
            | set(range(89, 104)) | {3, 4, 11, 12, 13, 19, 20, 37, 38, 55, 56})
_PNICT = {"N", "P", "As"}
_CHALC = {"S", "Se"}


def _pkey_wie_bauer(atom, metal_idx):
    """Spiegelt _stereocenter_enum._pkey (:186) -- (Symbol, sortierte Nichtmetall-Nachbarn)."""
    return (atom.GetSymbol(),
            tuple(sorted(n.GetSymbol() for n in atom.GetNeighbors()
                         if n.GetIdx() not in metal_idx)))


def _zentren(mol):
    metal_idx = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() in _METAL_Z}
    out = []
    for a in mol.GetAtoms():
        sym = a.GetSymbol()
        if (sym not in _PNICT and sym not in _CHALC) or a.GetIdx() in metal_idx:
            continue
        nb = list(a.GetNeighbors())
        if not any(n.GetIdx() in metal_idx for n in nb):
            continue                                   # nicht koordiniert -> kein Zentrum
        n_h = a.GetTotalNumHs() + sum(1 for n in nb if n.GetSymbol() == "H")
        heavy = [n for n in nb if n.GetIdx() not in metal_idx and n.GetSymbol() != "H"]
        noetig = 3 if sym in _PNICT else 2
        if n_h + len(heavy) != noetig:
            continue                                   # falsche Valenz fuer diesen Fall
        # 🔑 DIE ENTSCHEIDENDE UNTERSCHEIDUNG (20.08.), sie bestimmt die BAUFORM:
        #   0 Ringbindungen -> freier Donor.  Inversion = Spiegelung der Einheit an ihrer
        #      eigenen Ebene, innere Geometrie unberuehrt => ISOMETRIE (+0,98 pp).
        #   1 Ringbindung  -> ein Arm im Ring, einer frei.  Eigenstaendiges Zentrum,
        #      aber die Spiegelung muss den freien Arm mitnehmen => noch Isometrie.
        #   2 Ringbindungen -> BEIDE Arme im Ring.  Die "Inversion" schiebt das freie
        #      Elektronenpaar auf die andere Ringflaeche, das Metall wandert mit --
        #      das IST die Ringfaltung, nicht ein eigenes Stereozentrum.  Gehoert damit
        #      auf die FALTUNGSACHSE (DELFIN_STEREOCENTER_FAMILY_PARTITION, Aufgabe #52)
        #      und NICHT auf eine neue Elementliste.  Doppelt gebaut waere es doppelt
        #      gezaehlte Vollstaendigkeit.
        # ⚠ ES ZAEHLT NUR DER CHELATRING, NICHT JEDER RING.  Die SMILES schliessen den
        # Chelatring UEBER DAS METALL ("[S+]1...[Ni-4]12"), also meldet IsInRing() auch ihn.
        # Ein Arm in einem reinen Carbocyclus ist zwar starr, aber ein UNABHAENGIGER
        # Substituent -- die Spiegelung nimmt ihn als Ganzes mit.  Nur ein Arm, dessen Ring
        # zum METALL zurueckfuehrt, koppelt die Inversion an die Ringgeometrie.
        # Ohne diese Trennung waere jede Bauform-Zahl bedeutungslos.
        _rings = mol.GetRingInfo().AtomRings()
        n_ringbind = 0
        for n in heavy:
            if not mol.GetBondBetweenAtoms(a.GetIdx(), n.GetIdx()).IsInRing():
                continue
            for r in _rings:
                if a.GetIdx() in r and n.GetIdx() in r and any(x in metal_idx for x in r):
                    n_ringbind += 1
                    break
        im_ring = n_ringbind > 0
        if n_h >= 1:
            fall, unterscheidbar = "XH", (n_h == 1)
        else:
            keys = [_pkey_wie_bauer(n, metal_idx) for n in heavy]
            fall, unterscheidbar = "XR", (len(set(keys)) == len(keys))
        out.append((sym, fall, unterscheidbar, im_ring, n_ringbind))
    return out


def _ez_bindungen(mol):
    """Stereogene C=C/C=N-Doppelbindungen OHNE angegebene Konfiguration.

    WOZU (20.08.).  Das Korpus traegt praktisch keine Stereochemie -- 9 von 129 314 SMILES.
    Fuer sp3-Haendigkeit ist daraus ENUMERATIONSPFLICHT geworden.  Fuer die
    Doppelbindungskonfiguration gilt Zeichen fuer Zeichen dasselbe Argument, und sie ist
    eine KONFIGURATION, keine Konformation: kein Konformerenlauf und keine Torsionssuche
    erzeugt sie, weil die Drehachse fehlt.  Wird sie nicht enumeriert, ist genau eine der
    beiden Formen unerreichbar -- unabhaengig davon, wie gut der Rest gebaut wird.

    Gezaehlt wird nur, was WIRKLICH stereogen ist: beide Enden brauchen zwei voneinander
    unterscheidbare Substituenten (H zaehlt als Substituent).  Ringdoppelbindungen bis
    Ringgroesse 7 fallen heraus -- dort ist die Konfiguration durch den Ring erzwungen und
    es gibt nichts zu waehlen.
    """
    ri = mol.GetRingInfo()
    frei = fest = starr = 0
    for b in mol.GetBonds():
        if b.GetBondType() != Chem.BondType.DOUBLE or b.GetIsAromatic():
            continue
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        if a1.GetSymbol() not in ("C", "N") or a2.GetSymbol() not in ("C", "N"):
            continue
        if any(n.GetAtomicNum() in _METAL_Z for n in list(a1.GetNeighbors()) + list(a2.GetNeighbors())):
            continue                                   # Metall am Ende -> Koordinationsfall
        if b.IsInRing() and min((len(r) for r in ri.AtomRings()
                                 if a1.GetIdx() in r and a2.GetIdx() in r), default=99) <= 7:
            starr += 1                                 # Ring erzwingt die Konfiguration
            continue
        ok = True
        for a, other in ((a1, a2), (a2, a1)):
            subs = [n for n in a.GetNeighbors() if n.GetIdx() != other.GetIdx()]
            keys = [n.GetSymbol() for n in subs] + ["H"] * a.GetTotalNumHs()
            if len(keys) < 2 or len(set(keys)) < 2:
                ok = False                             # zwei gleiche Reste -> nicht stereogen
                break
        if not ok:
            continue
        if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ,
                             Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS):
            fest += 1
        else:
            frei += 1
    return frei, fest, starr


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    pfad, namen = argv[1], ("--namen" in argv)
    ez = "--ez" in argv
    n_zeilen = n_parse = 0
    sys_mit, zentren, ring, treffer = Counter(), Counter(), Counter(), {}
    bind = Counter()
    ez_zahl, ez_refs = Counter(), []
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
            if ez:
                _f, _s, _r = _ez_bindungen(mol)
                ez_zahl["frei"] += _f
                ez_zahl["fest"] += _s
                ez_zahl["starr"] += _r
                if _f:
                    ez_zahl["systeme"] += 1
                    ez_refs.append(ref)
            gefunden = set()
            for sym, fall, unt, imring, nrb in _zentren(mol):
                g = "PNICT" if sym in _PNICT else "CHALC"
                zentren[(g, sym, fall, "unterscheidbar" if unt else "gleich")] += 1
                if unt:
                    gefunden.add(g)
                    if imring:
                        # ⚠ Der Schluessel MUSS den Fall tragen.  Erste Fassung zaehlte je
                        # (Gruppe, Element) und druckte dieselbe Zahl gegen XH UND XR --
                        # heraus kam "N XR unterscheidbar 10 (davon im Ring: 182)".  Eine
                        # Teilmenge groesser als ihre Menge ist der billigste Selbsttest,
                        # den eine Tabelle ueberhaupt anbietet.
                        ring[(g, sym, fall)] += 1
                    bind[(g, sym, fall, nrb)] += 1
            for g in gefunden:
                sys_mit[g] += 1
                treffer.setdefault(g, []).append(ref)

    print("\n=== PROCHIRALER ZENSUS  %s ===" % pfad)
    print("    Zeilen %d   parsebar %d" % (n_zeilen, n_parse))
    if not n_parse:
        return
    print("\n  SYSTEME mit >=1 koordinationserzeugtem, UNTERSCHEIDBAREM Zentrum:")
    for g in ("PNICT", "CHALC"):
        n = sys_mit.get(g, 0)
        print("      %-7s %5d von %d = %5.2f %%" % (g, n, n_parse, 100.0 * n / n_parse))
    print("\n  ZENTREN nach Element und Fall:")
    for key in sorted(zentren, key=lambda k: -zentren[k]):
        g, sym, fall, unt = key
        r = ring.get((g, sym, fall), 0)
        extra = "   (davon im Ring: %d)" % r if unt == "unterscheidbar" and r else ""
        print("      %-7s %-3s %-3s %-15s %5d%s" % (g, sym, fall, unt, zentren[key], extra))
    print("\n  🔑 BAUFORM -- Ringbindungen am Zentrum entscheiden ueber die Bewegungsklasse:")
    print("     0 = freier Donor (ISOMETRIE, +0,98 pp) | 1 = ein Arm frei (noch Isometrie)")
    print("     2 = beide Arme im Ring -> das IST die Ringfaltung, gehoert auf Aufgabe #52")
    for g in ("CHALC", "PNICT"):
        summe = {0: 0, 1: 0, 2: 0, 3: 0}
        for (gg, sym, fall, nrb), v in bind.items():
            if gg == g:
                summe[nrb] = summe.get(nrb, 0) + v
        ges = sum(summe.values()) or 1
        billig = summe.get(0, 0) + summe.get(1, 0)
        print("      %-7s  0:%4d  1:%4d  2:%4d  3:%4d   => ISOMETRIE-Anteil %4d/%d = %.1f %%"
              % (g, summe.get(0, 0), summe.get(1, 0), summe.get(2, 0), summe.get(3, 0),
                 billig, ges, 100.0 * billig / ges))
    if ez:
        _n = ez_zahl["systeme"]
        print("\n  === E/Z: STEREOGENE DOPPELBINDUNGEN OHNE ANGEGEBENE KONFIGURATION ===")
        print("      Systeme mit >=1 offener Konfiguration  %5d von %d = %5.2f %%"
              % (_n, n_parse, 100.0 * _n / n_parse))
        print("      Bindungen offen %d   im SMILES festgelegt %d   durch Ring erzwungen %d"
              % (ez_zahl["frei"], ez_zahl["fest"], ez_zahl["starr"]))
        print("      (offen = Enumerationspflicht; E/Z ist KONFIGURATION, keine Konformation --")
        print("       kein Konformerenlauf erreicht sie, die Drehachse fehlt)")

    print("\n  EICHUNG: der bekannte Zensus fand 291 von 9600 = 3,03 % Systeme mit k>=1")
    print("     Stereozentren (Pnictogen-Definition).  Weicht PNICT hier stark davon ab,")
    print("     misst dieses Skript etwas anderes als der Bauer -- DAS waere der Befund.")
    if namen:
        for g in ("PNICT", "CHALC"):
            if treffer.get(g):
                print("\n  %s Refcodes (erste 40): %s" % (g, " ".join(treffer[g][:40])))
    print()


if __name__ == "__main__":
    main(sys.argv)
