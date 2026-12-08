#!/usr/bin/env python
"""DER ECHTE NENNER: wie viele Systeme tragen einen DREIZAEHNER?

NUTZERAUFTRAG 27.08.  Die meridionale Krankheit (TMC001133, TMC168221, TMC107915 falsch,
TMC170471 richtig) hat bisher nur Ober- und Untergrenzen:
    UNTERGRENZE  236 von 9598 = 2,45 %   nur-cis, kein trans
    OBERGRENZE   945          = 9,8 %    all-cis ohne mer-Etikett
Beide sind ETIKETTENZAEHLUNGEN, keine Chemie.  Der echte Nenner ist: wie viele
Systeme haben ueberhaupt einen Liganden mit genau DREI Donoratomen?

⚠️ WARUM NICHT UEBER `decompose`.  Das waere der Weg des Bauers -- aber
`decompose` liefert bei 66 % der Systeme None (LIGAND_TOO_LARGE 61,5 %,
DENTICITY_GT_3 18,9 %, ...).  Ein Nenner, der zwei Drittel des Pools nicht
sieht, ist kein Nenner.  Deshalb direkt am SMILES-GRAPHEN:

    Metall finden -> seine Nachbarn sind die Donoren -> Metall entfernen ->
    die verbleibenden Fragmente sind die Liganden -> je Fragment zaehlen,
    wie viele seiner Atome am Metall hingen.

Das ist dieselbe Definition von Zaehnigkeit, die `decompose` benutzt, nur ohne
dessen Kappen.  Es deckt 100 % des Pools.

⚠️ GRENZEN, ehrlich:
  * Ein System kann MEHRERE Metalle haben (polynuklear).  Dann wird je Metall
    gezaehlt und das System zaehlt als Dreizaehner, wenn IRGENDEIN Metall einen
    dreizaehnigen Liganden traegt.  Die Zahl der ZENTREN steht getrennt.
  * Verbrueckende Liganden (an zwei Metallen) werden je Metall gezaehlt -- ein
    Ligand mit 2+1 Donoren an zwei Metallen ist hier KEIN Dreizaehner.
  * Haptische Bindungen (eta-5 Cp) erscheinen als 5 Donoren, nicht als 1.  Das
    ist fuer die mer/fac-Frage richtig, fuer eine Zaehnigkeitsstatistik
    diskutabel -- deshalb wird eta-verdaechtiges separat ausgewiesen.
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

try:
    from rdkit import Chem, RDLogger
except Exception as exc:                                    # pragma: no cover
    print("RDKit fehlt: %s" % exc)
    sys.exit(2)
RDLogger.DisableLog("rdApp.*")

POOL = _paper_path("MANTA2/results/pool_6000.txt", workspace=True)
AUS = ("~/agent_workspace/MANTA2/results/"
       "zaehnigkeit_zensus.txt")

_METALLE = set(
    "Li Na K Rb Cs Mg Ca Sr Ba Al Ga In Tl Sn Pb Bi Sc Ti V Cr Mn Fe Co Ni Cu "
    "Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg La Ce Pr Nd Pm "
    "Sm Eu Gd Tb Dy Ho Er Tm Yb Lu U Th".split())


def _mol_aus_smiles(smi):
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return None
    try:
        m.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(
            m,
            Chem.SanitizeFlags.SANITIZE_ALL
            ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
            ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE,
        )
    except Exception:
        return None
    return m


def _zaehnigkeiten(mol):
    """Je Metall die Liste der Ligand-Zaehnigkeiten.

    Rueckgabe: (liste_je_metall, n_metalle, eta_verdacht)
    eta_verdacht = ein Fragment mit >=4 Donoren, die alle im SELBEN Ring liegen
    (Cp, Aren) -- das ist Haptizitaet, keine Zaehnigkeit.
    """
    metalle = [a.GetIdx() for a in mol.GetAtoms()
               if a.GetSymbol() in _METALLE]
    if not metalle:
        return [], 0, False
    ri = mol.GetRingInfo()
    aus = []
    eta = False
    for mi in metalle:
        donoren = [nb.GetIdx() for nb in mol.GetAtomWithIdx(mi).GetNeighbors()]
        if not donoren:
            aus.append([])
            continue
        # Fragmente OHNE alle Metalle -- ein Ligand darf nicht ueber ein
        # zweites Metall zusammenhaengen, sonst zaehlt eine Bruecke als ein Ligand.
        em = Chem.RWMol(mol)
        for idx in sorted(metalle, reverse=True):
            em.RemoveAtom(idx)
        frag_von = {}
        try:
            frags = Chem.GetMolFrags(em.GetMol(), asMols=False)
        except Exception:
            aus.append([])
            continue
        # Indexverschiebung: jedes entfernte Metall unterhalb eines Index
        # verschiebt ihn um eins nach unten.
        def _neu(idx):
            return idx - sum(1 for m2 in metalle if m2 < idx)
        for fi, frag in enumerate(frags):
            for a in frag:
                frag_von[a] = fi
        je_frag = collections.Counter()
        ring_von_frag = {}
        for d in donoren:
            f = frag_von.get(_neu(d))
            if f is None:
                continue
            je_frag[f] += 1
            ring_von_frag.setdefault(f, []).append(d)
        for f, k in je_frag.items():
            if k >= 4:
                ds = ring_von_frag[f]
                if any(ri.AreAtomsInSameRing(ds[0], x) for x in ds[1:]):
                    eta = True
        aus.append(sorted(je_frag.values()))
    return aus, len(metalle), eta


def main() -> int:
    zeilen = []
    with open(POOL) as fh:
        for z in fh:
            z = z.strip()
            if not z or z.startswith("#"):
                continue
            t = z.split("|", 1)
            if len(t) == 2:
                zeilen.append((t[0].strip(), t[1].strip()))
    n_pool = len(zeilen)

    n_ok = 0
    n_mit_metall = 0
    mit_3 = 0
    mit_3_eta = 0
    verteilung = collections.Counter()
    n_multi_metall = 0
    beispiele = []

    for rc, smi in zeilen:
        mol = _mol_aus_smiles(smi)
        if mol is None:
            continue
        n_ok += 1
        je_metall, n_m, eta = _zaehnigkeiten(mol)
        if n_m == 0:
            continue
        n_mit_metall += 1
        if n_m > 1:
            n_multi_metall += 1
        alle = [z for liste in je_metall for z in liste]
        for z in alle:
            verteilung[z] += 1
        if 3 in alle:
            mit_3 += 1
            if eta:
                mit_3_eta += 1
            elif len(beispiele) < 10:
                beispiele.append(rc)

    def _pz(a, b):
        return "%5.2f %%" % (100.0 * a / b) if b else "  n/a"

    L = []
    L.append("=" * 72)
    L.append("DER ECHTE NENNER -- Systeme mit einem DREIZAEHNER  (Pool %d)" % n_pool)
    L.append("=" * 72)
    L.append("  parsebar                  %5d von %d  %s"
             % (n_ok, n_pool, _pz(n_ok, n_pool)))
    L.append("  mit Metall                %5d          %s" % (n_mit_metall, _pz(n_mit_metall, n_ok)))
    L.append("  davon mehrkernig          %5d          %s" % (n_multi_metall, _pz(n_multi_metall, n_mit_metall)))
    L.append("")
    L.append("  ---- DIE ZAHL ----")
    L.append("  MIT DREIZAEHNER           %5d          %s von den Metallsystemen"
             % (mit_3, _pz(mit_3, n_mit_metall)))
    L.append("  davon eta-verdaechtig     %5d          %s (Cp/Aren, keine echte Zaehnigkeit)"
             % (mit_3_eta, _pz(mit_3_eta, mit_3) if mit_3 else "  n/a"))
    L.append("  bereinigt                 %5d          %s"
             % (mit_3 - mit_3_eta, _pz(mit_3 - mit_3_eta, n_mit_metall)))
    L.append("")
    L.append("  Zaehnigkeitsverteilung ueber ALLE Liganden:")
    for k in sorted(verteilung):
        if k > 8:
            break
        L.append("     %d-zaehnig  %6d Liganden" % (k, verteilung[k]))
    rest = sum(v for k, v in verteilung.items() if k > 8)
    if rest:
        L.append("     >8-zaehnig %6d" % rest)
    L.append("")
    if beispiele:
        L.append("  Beispiele mit Dreizaehner: %s" % " ".join(beispiele))
    L.append("")
    L.append("=" * 72)
    L.append("EINORDNUNG GEGEN DIE ETIKETTENZAEHLUNG")
    L.append("=" * 72)
    L.append("  Aus den Framenamen (archive_gk10kb_off, 9598 Systeme):")
    L.append("     mit mer-Etikett            474  =  4,94 %")
    L.append("     nur-cis ohne jedes trans   236  =  2,45 %   UNTERGRENZE")
    L.append("     all-cis ohne mer-Etikett   945  =  9,84 %   OBERGRENZE")
    L.append("  Diese Zahl hier ist die CHEMIE, jene sind ETIKETTEN.  Liegt die")
    L.append("  Chemie deutlich UEBER der Etikettenzahl, werden Dreizaehner")
    L.append("  systematisch nicht als solche erkannt -- und DAS waere die")
    L.append("  eigentliche Luecke, nicht der fehlende PLANAR_MER-Schalter.")
    L.append("")
    L.append("⚠️ GRENZEN: verbrueckende Liganden zaehlen je Metall (2+1 an zwei")
    L.append("   Metallen ist hier KEIN Dreizaehner) · haptische Bindungen")
    L.append("   erscheinen als mehrere Donoren, deshalb separat ausgewiesen.")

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
