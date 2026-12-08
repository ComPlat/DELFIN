"""prochirale_flaechen_zensus.py -- der NENNER fuer die FLAECHEN-Achse (Aufgabe #51).

ABGRENZUNG, und sie ist der ganze Punkt.  `harness/prochiral_zensus.py` (20.08.) zaehlt
bereits die PYRAMIDALEN Zentren: ein Pnictogen- oder Chalkogen-Donor, der durch die
Koordination stereogen wird.  Diese Achse ist gebaut (`delfin/manta/_stereocenter_enum.py`,
Vorgabe AUS).  Was dort NICHT gezaehlt wird, ist die zweite Haelfte der Nutzerfrage
"alle prochiralen koordinationsmoeglichkeiten": eine prochirale FLAECHE.

Eine Flaeche ist kein Zentrum.  Bei einem pyramidalen Donor waehlt der Bau, auf welcher
SEITE das freie Elektronenpaar steht; bei einer Flaeche waehlt er, von welcher der ZWEI
Seiten einer planaren sp2-Einheit das Metall bindet (re/si).  Der Unterschied ist
konstruktiv: das Zentrum hat einen Substituenten, den man spiegeln kann, die Flaeche hat
NUR das Metall -- gespiegelt wird die Metallposition, nicht der Ligand.

GEZAEHLT WERDEN VIER MOTIVE (jedes einzeln, plus die Vereinigung als Systemzahl):

  ETA2_OLEFIN   BEIDE Kohlenstoffe einer C=C-Bindung binden DASSELBE Metall.  Das ist
                die Seitwaerts-Bindung.  Die zwei Flaechen sind unterscheidbar, sobald
                die Alken-Einheit nicht durch eine eigene Symmetrie auf sich selbst
                abbildbar ist -- geprueft ueber die Substituentenkennungen an beiden
                Enden (unten `_flaechen_verschieden`).

  ETA2_LOSE     nur EIN Kohlenstoff der C=C bindet das Metall.  Obergrenze/Kontrollzahl:
                so schreiben manche Quellen dieselbe Bindung auf.  Wird GETRENNT
                ausgewiesen und NICHT in die Vereinigung genommen -- sonst waere die
                Masse durch eine Schreibweise aufgeblasen.

  SULFOXID      ein Schwefel mit =O und zwei Kohlenstoffresten.  Er ist prochiral, sobald
                die zwei Reste verschieden sind, und wird chiral, sobald er (ueber S ODER
                ueber O) koordiniert.  ⚠ `prochiral_zensus._zentren` verlangt fuer ein
                Chalkogen GENAU zwei Nachbarn -- der Sulfoxid-Schwefel hat drei (2 C + O)
                und faellt dort deshalb heraus.  Genau diese Luecke schliesst diese Zeile.

  PNICTOXID     dasselbe fuer P/As mit =O und drei Resten, ueber O koordiniert.

⚠ WAS DIESES SKRIPT NICHT ENTSCHEIDET.  Es sagt, wieviele Systeme das MOTIV tragen --
nicht, ob der Bauer daran heute scheitert und nicht, ob das Auge den Unterschied misst.
Beides sind getrennte Messungen.  Ein Motiv ohne Augenachse waere eine Nullmessung.

Die Metalliste ist bewusst dieselbe wie in `prochiral_zensus.py` (eine Quelle, keine
Drift): ein zuviel gezaehltes Metall macht ein Motiv hoechstens unsichtbar, ein zuwenig
ERFINDET eines.  Fehler in die sichere Richtung.

GEBRAUCH
    /opt/delfin311/bin/python harness/prochirale_flaechen_zensus.py results/pool_6000.txt [--namen]
"""
import sys
from collections import Counter

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except ImportError:                                   # pragma: no cover
    sys.exit("[flaechen] RDKit nicht verfuegbar")

# Wortgleich aus harness/prochiral_zensus.py uebernommen -- eine Quelle, keine Drift.
_METAL_Z = (set(range(21, 32)) | set(range(39, 51)) | set(range(57, 85))
            | set(range(89, 104)) | {3, 4, 11, 12, 13, 19, 20, 37, 38, 55, 56})


def _rest_kennung(atom, metal_idx):
    """Substituentenkennung: (Symbol, sortierte Nichtmetall-Nachbarsymbole).  Spiegelt
    _stereocenter_enum._pkey (:186), damit diese Zahl vorhersagt, was der Bauer faende."""
    return (atom.GetSymbol(),
            tuple(sorted(n.GetSymbol() for n in atom.GetNeighbors()
                         if n.GetIdx() not in metal_idx)))


def _flaechen_verschieden(mol, a1, a2, metal_idx):
    """Sind die zwei Flaechen der planaren C=C-Einheit unterscheidbar?

    Die Flaechen sind GLEICH (homotop -> nichts zu enumerieren), wenn die Einheit eine
    eigene Symmetrie auf sich selbst abbildet.  Der billige, konservative Test: traegt
    EIN Ende zwei identische Reste UND das andere Ende ebenfalls, dann ist die Einheit
    zu symmetrisch, um eine Flaechenwahl zu tragen (Ethen, symmetrisch 1,1-disubstituiert).
    Sonst zaehlen wir sie als unterscheidbar.  Fehler in die GROSSZUEGIGE Richtung -- die
    Zahl ist damit eine OBERGRENZE der Flaechenmasse, und eine Obergrenze, die klein
    ausfaellt, ist das staerkere Urteil.
    """
    beide_symmetrisch = True
    for a, other in ((a1, a2), (a2, a1)):
        subs = [n for n in a.GetNeighbors()
                if n.GetIdx() != other.GetIdx() and n.GetIdx() not in metal_idx]
        keys = [_rest_kennung(n, metal_idx) for n in subs] + [("H", ())] * a.GetTotalNumHs()
        if len(keys) < 2 or len(set(keys)) != 1:
            beide_symmetrisch = False
            break
    return not beide_symmetrisch


def _wird_hapto_uebersprungen(mol, metal_idx):
    """Bildet `find_isomer_coverage._is_hapto` (:544) auf dem SMILES-Graphen nach.

    WARUM DAS HIERHER GEHOERT.  Die Augen-Achse fuer Isomer-Vollstaendigkeit setzt
    solche Systeme auf `status="hapto_skip"` (:1057) und laesst sie aus der Wertung
    fallen (:1511).  Eine Flaechen-Enumeration auf einem uebersprungenen System waere
    eine NULLMESSUNG -- gebaut, aber nie gemessen.  Darum ist diese Zahl Teil des
    Nenners und keine Randnotiz.

    Kriterium dort: EINE Ligandkomponente stellt >=3 Kohlenstoffdonoren, die
    zusammenhaengend gebunden sind (>=3 davon haben einen weiteren Donor-C als
    Nachbarn).  Ein einzelnes eta2-Olefin stellt nur ZWEI Donoren und faellt NICHT
    darunter; zwei eta2-Paare (COD) stellen VIER und fallen darunter.
    """
    kohlen = [a.GetIdx() for a in mol.GetAtoms()
              if a.GetSymbol() == "C"
              and any(n.GetIdx() in metal_idx for n in a.GetNeighbors())]
    if len(kohlen) < 3:
        return False
    cset = set(kohlen)
    inner = 0
    for c in kohlen:
        at = mol.GetAtomWithIdx(c)
        if any(n.GetIdx() in cset for n in at.GetNeighbors()):
            inner += 1
    return inner >= 3


def _motive(mol):
    """Liefert einen Counter der Motive dieses EINEN Systems."""
    metal_idx = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() in _METAL_Z}
    c = Counter()
    if not metal_idx:
        return c

    # --- ETA2: C=C, beide oder ein Ende am selben Metall -------------------------
    for b in mol.GetBonds():
        if b.GetBondType() != Chem.BondType.DOUBLE or b.GetIsAromatic():
            continue
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        if a1.GetSymbol() != "C" or a2.GetSymbol() != "C":
            continue
        m1 = {n.GetIdx() for n in a1.GetNeighbors() if n.GetIdx() in metal_idx}
        m2 = {n.GetIdx() for n in a2.GetNeighbors() if n.GetIdx() in metal_idx}
        if m1 & m2:
            c["eta2_olefin"] += 1
            if _flaechen_verschieden(mol, a1, a2, metal_idx):
                c["eta2_olefin_unterscheidbar"] += 1
        elif m1 or m2:
            c["eta2_lose"] += 1

    # --- SULFOXID / PNICTOXID ----------------------------------------------------
    for a in mol.GetAtoms():
        sym = a.GetSymbol()
        if sym not in ("S", "Se", "P", "As") or a.GetIdx() in metal_idx:
            continue
        oxo = None
        for b in a.GetBonds():
            o = b.GetOtherAtom(a)
            if o.GetSymbol() == "O" and b.GetBondType() == Chem.BondType.DOUBLE:
                oxo = o
                break
        if oxo is None:
            continue
        reste = [n for n in a.GetNeighbors()
                 if n.GetIdx() != oxo.GetIdx() and n.GetIdx() not in metal_idx
                 and n.GetSymbol() != "H"]
        ueber_z = any(n.GetIdx() in metal_idx for n in a.GetNeighbors())
        ueber_o = any(n.GetIdx() in metal_idx for n in oxo.GetNeighbors())
        if not (ueber_z or ueber_o):
            continue
        noetig = 2 if sym in ("S", "Se") else 3
        if len(reste) != noetig:
            continue
        keys = [_rest_kennung(n, metal_idx) for n in reste]
        art = "sulfoxid" if sym in ("S", "Se") else "pnictoxid"
        c[art] += 1
        if len(set(keys)) == len(keys):
            c[art + "_unterscheidbar"] += 1
    return c


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    pfad, namen = argv[1], ("--namen" in argv)
    n_zeilen = n_parse = 0
    zentren, sys_mit = Counter(), Counter()
    union_refs, eta_refs = [], []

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
            c = _motive(mol)
            zentren.update(c)
            for k in c:
                sys_mit[k] += 1
            treffer = [k for k in ("eta2_olefin_unterscheidbar", "sulfoxid_unterscheidbar",
                                   "pnictoxid_unterscheidbar") if c.get(k)]
            if treffer:
                union_refs.append(ref)
                metal_idx = {a.GetIdx() for a in mol.GetAtoms()
                             if a.GetAtomicNum() in _METAL_Z}
                if _wird_hapto_uebersprungen(mol, metal_idx):
                    sys_mit["union_vom_auge_uebersprungen"] += 1
                else:
                    sys_mit["union_vom_auge_gewertet"] += 1
            if c.get("eta2_olefin"):
                eta_refs.append(ref)

    print(f"=== ZENSUS PROCHIRALE FLAECHEN  {pfad} ===")
    print(f"    Zeilen {n_zeilen}   parsebar {n_parse}")
    print()
    print("  SYSTEME je Motiv (Nenner = parsebare Zeilen):")
    for k in ("eta2_olefin", "eta2_olefin_unterscheidbar", "eta2_lose",
              "sulfoxid", "sulfoxid_unterscheidbar",
              "pnictoxid", "pnictoxid_unterscheidbar"):
        n = sys_mit.get(k, 0)
        pct = (100.0 * n / n_parse) if n_parse else 0.0
        print(f"      {k:34s} {n:6d} von {n_parse} = {pct:6.2f} %   "
              f"(Motive gesamt: {zentren.get(k, 0)})")
    print()
    u = len(set(union_refs))
    pct = (100.0 * u / n_parse) if n_parse else 0.0
    print("  VEREINIGUNG (mind. EIN unterscheidbares Flaechenmotiv, ohne eta2_lose):")
    print(f"      {u} von {n_parse} = {pct:.2f} %")
    print()
    print("  DAVON, nach der Augen-Regel `find_isomer_coverage._is_hapto` (:544):")
    for k in ("union_vom_auge_gewertet", "union_vom_auge_uebersprungen"):
        n = sys_mit.get(k, 0)
        p2 = (100.0 * n / u) if u else 0.0
        print(f"      {k:34s} {n:6d} von {u} = {p2:6.2f} %")
    print()
    print("  ⚠ OBERGRENZE: der Flaechentest zaehlt im Zweifel MIT.")
    print("    'uebersprungen' heisst: gebaut waere gebaut, aber NIE gemessen.")
    if namen:
        print()
        print("  ETA2-Systeme:", " ".join(sorted(set(eta_refs))[:60]))
        print("  VEREINIGUNG :", " ".join(sorted(set(union_refs))[:60]))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
