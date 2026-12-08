#!/usr/bin/env python
"""Springt der PLANAR_MER-Detektor auf den 808 ueberhaupt an?

NUTZERFRAGE 27.08.  Gemessen ist: 1104 von 6000 (18,4 %) tragen einen
Dreizaehner, aber nur ~296 bekommen ein `mer`-Etikett.  Die Differenz von ~808
ist die offene Frage -- und `planarmer6k` greift nur dort, wo
`_is_rigid_planar_tridentate` FEUERT.  Wenn der Detektor auf den 808 nicht
anspringt, ist der eingereihte Lauf ein Verdikt ueber den DETEKTOR, nicht ueber
die meridionale Achse.

DER DETEKTOR IST STRENG, und zwar mit Absicht (decompose.py:86-132):
  (1) genau 3 Donoren
  (2) JEDER Donor-Donor-Pfad laeuft NUR durch sp2/aromatische Schweratome
  (3) die Donoren SELBST muessen aromatisch oder sp2 sein
  (4) geometrisch koplanar mit weiter Spanne auf einem eingebetteten Konformer

⇒ Ein Dreizaehner mit einem sp3-AMINARM faellt durch -- und das ist RICHTIG:
  ein flexibler Arm KANN facial binden.  Die Frage ist nicht, ob der Detektor
  zu streng ist, sondern ob die Krankheit ueberhaupt in seiner Klasse liegt.

⛔ POSITIVKONTROLLE IST PFLICHT.  Wenn meine Molekuelaufbereitung die
  Hybridisierung nicht setzt, liefert `GetShortestPath`-Pruefung ueberall False
  und ich messe meinen eigenen Aufbau statt des Korpus -- genau der Fehler, der
  heute schon zweimal passiert ist (UFF-Zwang, XYZ-Kopf).  Deshalb laeuft
  Terpyridin als bekannter Rigid-Planar-Dreizaehner mit.  Faellt die Kontrolle,
  ist die ganze Messung wertlos und wird als solche gemeldet.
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

import collections
import sys

sys.path.insert(0, _paper_path("DELFIN_dev"))

try:
    from rdkit import Chem, RDLogger
except Exception as exc:                                    # pragma: no cover
    print("RDKit fehlt: %s" % exc)
    sys.exit(2)
RDLogger.DisableLog("rdApp.*")

try:
    from delfin.manta.decompose import _is_rigid_planar_tridentate
except Exception as exc:
    print("Import scheitert: %s" % exc)
    sys.exit(2)

POOL = _paper_path("MANTA2/results/pool_6000.txt", workspace=True)
AUS = ("~/agent_workspace/MANTA2/results/"
       "planarmer_detektor_reichweite.txt")

_METALLE = set(
    "Li Na K Rb Cs Mg Ca Sr Ba Al Ga In Tl Sn Pb Bi Sc Ti V Cr Mn Fe Co Ni Cu "
    "Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg La Ce Pr Nd Pm "
    "Sm Eu Gd Tb Dy Ho Er Tm Yb Lu U Th".split())

# Terpyridin: der Lehrbuchfall eines starr-planaren Dreizaehners.
KONTROLLE_SMILES = "c1ccnc(c1)-c1cccc(n1)-c1ccccn1"


def _aufbereiten(smi):
    """VOLLE Sanitisierung -- die Hybridisierung MUSS gesetzt sein, sonst misst
    der Detektor meinen Aufbau statt der Chemie."""
    m = Chem.MolFromSmiles(smi)
    if m is not None:
        return m
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return None
    try:
        m.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL
                         ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    except Exception:
        try:
            m.UpdatePropertyCache(strict=False)
            Chem.SetHybridization(m)
            Chem.SetAromaticity(m)
        except Exception:
            return None
    return m


def _dreizaehner_fragmente(mol):
    """(fragment_mol, lokale_donorindizes) je dreizaehnigem Liganden."""
    metalle = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in _METALLE]
    if not metalle:
        return []
    donoren = set()
    for mi in metalle:
        for nb in mol.GetAtomWithIdx(mi).GetNeighbors():
            donoren.add(nb.GetIdx())
    em = Chem.RWMol(mol)
    for idx in sorted(metalle, reverse=True):
        em.RemoveAtom(idx)
    kern = em.GetMol()
    try:
        kern.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(kern, Chem.SanitizeFlags.SANITIZE_ALL
                         ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    except Exception:
        pass

    def _neu(idx):
        return idx - sum(1 for m2 in metalle if m2 < idx)

    try:
        frag_idx = Chem.GetMolFrags(kern, asMols=False)
        frag_mols = Chem.GetMolFrags(kern, asMols=True, sanitizeFrags=False)
    except Exception:
        return []
    aus = []
    for atome, fmol in zip(frag_idx, frag_mols):
        pos = {a: i for i, a in enumerate(atome)}
        lokal = [pos[_neu(d)] for d in donoren if _neu(d) in pos]
        if len(lokal) == 3:
            aus.append((fmol, sorted(lokal)))
    return aus


def main() -> int:
    # ---------------- Positivkontrolle -------------------------------------
    km = _aufbereiten(KONTROLLE_SMILES)
    kontrolle = None
    if km is not None:
        ns = [a.GetIdx() for a in km.GetAtoms() if a.GetSymbol() == "N"]
        if len(ns) == 3:
            try:
                kontrolle = bool(_is_rigid_planar_tridentate(km, ns))
            except Exception as exc:
                print("Kontrolle wirft: %s" % exc)
    print("=" * 72)
    print("POSITIVKONTROLLE  Terpyridin ist rigid-planar:  %s"
          % ("✅ True" if kontrolle else "🔴 %s" % kontrolle))
    if not kontrolle:
        print()
        print("🔴 DIE KONTROLLE FAELLT.  Der Detektor erkennt nicht einmal")
        print("   Terpyridin.  Dann misst diese Messung MEINE Molekuel-")
        print("   aufbereitung, nicht den Korpus -- sie ist wertlos und wird")
        print("   NICHT als Reichweitenbefund verbucht.")
        return 1
    print("=" * 72)
    print()

    zeilen = []
    with open(POOL) as fh:
        for z in fh:
            z = z.strip()
            if not z or z.startswith("#"):
                continue
            t = z.split("|", 1)
            if len(t) == 2:
                zeilen.append((t[0].strip(), t[1].strip()))

    # --- Gezielte Abfrage einzelner Refcodes ------------------------------
    # Die vom Nutzer getroffenen Faelle einzeln zu pruefen ist der Unterschied
    # zwischen "der Detektor erreicht 306" und "der Detektor erreicht DIESE".
    gesucht = [a for a in sys.argv[1:] if a.isupper()]
    if gesucht:
        print("GEZIELTE PRUEFUNG")
        print("-" * 72)
        smi_von = dict(zeilen)
        for rc in gesucht:
            smi = smi_von.get(rc)
            if smi is None:
                print("  %-10s nicht im Pool" % rc)
                continue
            mol = _aufbereiten(smi)
            if mol is None:
                print("  %-10s nicht aufbereitbar" % rc)
                continue
            frags = _dreizaehner_fragmente(mol)
            if not frags:
                print("  %-10s KEIN dreizaehniges Fragment gefunden" % rc)
                continue
            urteile = []
            for fmol, dons in frags:
                try:
                    urteile.append(bool(_is_rigid_planar_tridentate(fmol, dons)))
                except Exception:
                    urteile.append(False)
            print("  %-10s %d Dreizaehner -> rigid_planar %s"
                  % (rc, len(frags), urteile))
        print("-" * 72)
        print()
        return 0

    n_pool = len(zeilen)
    n_mit_3 = 0
    n_feuert = 0
    n_frag_3 = 0
    n_frag_feuert = 0
    beispiele_ja, beispiele_nein = [], []

    for rc, smi in zeilen:
        mol = _aufbereiten(smi)
        if mol is None:
            continue
        frags = _dreizaehner_fragmente(mol)
        if not frags:
            continue
        n_mit_3 += 1
        feuert_hier = False
        for fmol, dons in frags:
            n_frag_3 += 1
            try:
                if _is_rigid_planar_tridentate(fmol, dons):
                    n_frag_feuert += 1
                    feuert_hier = True
            except Exception:
                pass
        if feuert_hier:
            n_feuert += 1
            if len(beispiele_ja) < 8:
                beispiele_ja.append(rc)
        elif len(beispiele_nein) < 8:
            beispiele_nein.append(rc)

    def _pz(a, b):
        return "%5.2f %%" % (100.0 * a / b) if b else "  n/a"

    L = []
    L.append("=" * 72)
    L.append("SPRINGT DER PLANAR_MER-DETEKTOR AN?   Pool %d" % n_pool)
    L.append("=" * 72)
    L.append("  Systeme mit Dreizaehner        %5d   %s des Pools"
             % (n_mit_3, _pz(n_mit_3, n_pool)))
    L.append("  davon Detektor FEUERT          %5d   %s der Dreizaehner"
             % (n_feuert, _pz(n_feuert, n_mit_3)))
    L.append("  Detektor feuert NICHT          %5d   %s"
             % (n_mit_3 - n_feuert, _pz(n_mit_3 - n_feuert, n_mit_3)))
    L.append("")
    L.append("  je LIGAND (ein System kann mehrere tragen):")
    L.append("     dreizaehnige Fragmente      %5d" % n_frag_3)
    L.append("     davon rigid-planar          %5d   %s"
             % (n_frag_feuert, _pz(n_frag_feuert, n_frag_3)))
    L.append("")
    if beispiele_ja:
        L.append("  feuert:        %s" % " ".join(beispiele_ja))
    if beispiele_nein:
        L.append("  feuert NICHT:  %s" % " ".join(beispiele_nein))
    L.append("")
    L.append("=" * 72)
    L.append("URTEIL")
    L.append("=" * 72)
    if n_feuert >= 100:
        L.append("  ✅ Der Detektor erreicht %d Systeme -- ueber der 100er-Schranke."
                 % n_feuert)
        L.append("     `planarmer6k` misst damit die MERIDIONALE ACHSE, nicht nur")
        L.append("     die Reichweite des Detektors.")
    else:
        L.append("  🔴 Der Detektor erreicht nur %d Systeme -- UNTER der Schranke."
                 % n_feuert)
        L.append("     `planarmer6k` waere dann ein Verdikt ueber den DETEKTOR,")
        L.append("     nicht ueber die meridionale Achse.  Die Zeile gehoert")
        L.append("     gestrichen und der Detektor erweitert.")
    L.append("")
    L.append("  ⚠️ WAS DER DETEKTOR ABSICHTLICH NICHT NIMMT: Dreizaehner mit")
    L.append("     sp3-Aminarm.  Ein flexibler Arm KANN facial binden -- ihn")
    L.append("     meridional zu erzwingen waere falsch.  Die Frage ist nicht,")
    L.append("     ob der Detektor zu streng ist, sondern ob die vom Nutzer")
    L.append("     getroffenen Faelle in seiner Klasse LIEGEN.")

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
