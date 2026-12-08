#!/usr/bin/env python
"""Die vier fehlenden Reichweiten -- mit den ECHTEN Funktionen des Bauers, kein Nachbau.

WOZU (24.08.2026).  Gemessen ueber alle Verdikte der Tor-Aera: 27 von 39 scheitern an
BEIDEN Schranken (Pool < 5000 UND affected < 100).  Mehr als zwei Drittel der Laeufe
konnten nie landen, und es war vor dem Bau wissbar.  Seither gilt: keine Zeile in die
Warteschlange ohne Reichweitenzahl aus einem VORHANDENEN Archiv.

Vier Zeilen trugen sie noch nicht.  Hier sind sie -- und zwar mit dem Detektor des
Mechanismus selbst, nicht mit einer SMILES-Naeherung:

  chalco6k     `_stereocenter_enum._find_centers` MIT DELFIN_STEREOCENTER_CHALCOGEN=1,
               auf echten Frames.  Gezaehlt wird, in wie vielen Systemen ein S/Se-Zentrum
               gefunden wird, das ohne den Schalter NICHT gefunden wuerde -- das ist die
               Reichweite, nicht "hat S im SMILES" (2797 von 6000, wertlos).
  rhabl10k     `decompose._eta_groups(mol, m)` -- die eta-Gruppen am Metall.  Ein
               EINZELNES metallgebundenes C ist KEINE eta-Gruppe (sigma-M-C, Carbonyl,
               Methyl); genau diese Unterscheidung macht der Unterschied zu "hat einen
               aromatischen Ring" (1140 von 6000, ebenfalls wertlos).
  meso6k       Die im Quelltext beschriebene Regel, hier auf demselben Weg nachgezogen:
               endstaendige schwere Nachbarn je Atom nach Element gruppieren; >= 2
               Mitglieder UND verschiedene Bindungsordnungen = entartet.  Trifft
               Carboxylat, Nitro, Nitrat, Sulfonat, Phosphonat, Amidinat.
  kappa3perm6k `decompose.decompose(smiles)` -> Ligandenspezifikationen; gezaehlt werden
               Systeme mit einem ASYMMETRISCHEN Liganden der Zaehnigkeit >= 2, denn nur
               dort schaltet die Armpermutation ueberhaupt etwas frei
               (`polya_isomer_count.py:679`: spec["asym"] UND der Schalter).

⚠ DELFIN ZUERST IMPORTIEREN.  Mehrere Augendetektoren schieben den OEFFENTLICHEN Baum an
den Anfang des Suchpfads; wer das Auge zuerst laedt, misst den falschen Stand.  Am 23.08.
hat genau das einen Vergleich zeichengleich dieselben Zahlen melden lassen.

Kein Bau, kein Schreiben.

    python reichweite_vier.py <pool.txt> [--archiv <verzeichnis>] [--max N]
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
from collections import Counter

_DEV = _paper_path("DELFIN_dev")
sys.path.insert(0, _DEV)

from delfin.manta import decompose as DEC                       # noqa: E402
from delfin.manta import _stereocenter_enum as SC               # noqa: E402

if not os.path.abspath(DEC.__file__).startswith(_DEV + os.sep):
    raise SystemExit(f"ABBRUCH: decompose kam aus {DEC.__file__}, erwartet {_DEV}")

try:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception as exc:                                        # pragma: no cover
    raise SystemExit(f"ABBRUCH: RDKit fehlt ({exc})")

_M2 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _rv_meso_entartet(mol) -> bool:
    """Die Regel aus `assemble_complex._mesomery_seat`, Wort fuer Wort nachgezogen:
    endstaendige schwere Nachbarn je Atom nach Element gruppieren; hat eine Gruppe >= 2
    Mitglieder UND verschiedene Bindungsordnungen, ist sie entartet."""
    for a in mol.GetAtoms():
        if a.GetSymbol() == "H":
            continue
        grp = {}
        for nb in a.GetNeighbors():
            if nb.GetSymbol() == "H":
                continue
            # endstaendig = ausser `a` nur H als schwere Nachbarn
            schwer = [x for x in nb.GetNeighbors()
                      if x.GetIdx() != a.GetIdx() and x.GetSymbol() != "H"]
            if schwer:
                continue
            b = mol.GetBondBetweenAtoms(a.GetIdx(), nb.GetIdx())
            if b is None:
                continue
            grp.setdefault(nb.GetSymbol(), []).append(b.GetBondTypeAsDouble())
        for _el, ordn in grp.items():
            if len(ordn) >= 2 and len(set(ordn)) > 1:
                return True
    return False


def main() -> int:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        print(__doc__)
        return 1
    pool = args[0]
    nmax = int(sys.argv[sys.argv.index("--max") + 1]) if "--max" in sys.argv else 100000
    archiv = sys.argv[sys.argv.index("--archiv") + 1] if "--archiv" in sys.argv else ""

    zeilen = [l.strip() for l in open(pool) if l.strip() and "|" in l][:nmax]
    # `--liste <datei>`: die getroffenen Poolzeilen ausschreiben.  WOZU: die
    # Reichweiten-Sonde im Loop zieht 24 Systeme aus dem ganzen Pool; liegt der Effekt
    # bei 6,8 %, ist ihr erwarteter Nenner ZWEI und ihr tatsaechlicher oft EINS.  Aus
    # "0 von 1 hat sich geaendert" folgt nichts.  Mit einem DICHTEN Kandidatensatz
    # trennt `fire_census.py` dagegen sauber: feuert die bewachte Blockzeile dort nicht,
    # ist es die Verdrahtung; feuert sie, war die Sonde nur zu klein.
    liste = sys.argv[sys.argv.index("--liste") + 1] if "--liste" in sys.argv else ""
    _treffer = []
    c = Counter()
    for k, z in enumerate(zeilen):
        rc, _, smi = z.partition("|")
        c["systeme"] += 1
        try:
            mol = Chem.MolFromSmiles(smi, sanitize=False)
            if mol is None:
                c["smiles_unlesbar"] += 1
                continue
            try:
                Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL
                                 ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE
                                 ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
            except Exception:
                pass
        except Exception:
            c["smiles_unlesbar"] += 1
            continue
        # ---- meso: reine Graphfrage, braucht kein Metall -------------------------
        try:
            if _rv_meso_entartet(mol):
                c["meso_entartetes_paar"] += 1
        except Exception:
            c["meso_fehler"] += 1
        # ---- rhabl: eta-Gruppen am Metall ----------------------------------------
        try:
            m = DEC._resolve_metal_center(mol)
            if m is not None:
                eta = DEC._eta_groups(mol, m)
                if eta:
                    c["rhabl_eta_gruppe"] += 1
                    c["rhabl_eta_gruppen_gesamt"] += len(eta)
                # ---- chalco (Population): S/Se AM METALL ------------------------
                for nb in mol.GetAtomWithIdx(m).GetNeighbors():
                    if nb.GetSymbol() in ("S", "Se"):
                        c["chalco_SSe_am_metall"] += 1
                        break
            else:
                c["ohne_metallzentrum"] += 1
        except Exception:
            c["rhabl_fehler"] += 1
        # ---- kappa3: asymmetrischer Ligand mit Zaehnigkeit >= 2 -------------------
        # ⚠ NUR AUF ANFORDERUNG.  `decompose()` ist die teure Funktion in diesem Werkzeug --
        # sie macht die volle Zerlegung, nicht nur eine Graphfrage.  Ohne diesen Riegel
        # blockiert sie die drei billigen Messungen mit.  Gemessen: der erste Entwurf lief
        # 110 s ohne EINE Zeile Ausgabe, weil er auf ihr stand.
        if "--kappa3" not in sys.argv:
            continue
        # ⚠ ERSTER ENTWURF WAR STUMM, UND SEINE NULL SAH WIE EIN BEFUND AUS (24.08.).
        # Er fragte `spec.get("asym")` -- diesen Schluessel schreibt `decompose()` NIE.
        # `asym` entsteht erst eine Stufe spaeter, in `converter_backend.py:1697`, als
        #     len(set(lg.get("donor_elems", []))) > 1
        # also aus den Donorelementen DIESES Liganden.  Der Lauf ging sauber bis
        # 6000/6000 und druckte weder EINEN Treffer noch EINEN Fehler -- ein Zaehler,
        # der nicht feuern kann, meldet dasselbe wie ein Mechanismus ohne Reichweite.
        # Deshalb steht die Definition hier WORTGLEICH und nicht als Schluesselabfrage.
        try:
            d = DEC.decompose(smi)
            for lg in ((d or {}).get("ligands") or []):
                if not isinstance(lg, dict):
                    c["kappa3_ligand_kein_dict"] += 1
                    continue
                dent = lg.get("denticity") or 0
                de = lg.get("donor_elems")
                if de is None:
                    c["kappa3_ohne_donor_elems"] += 1      # Nenner, nicht Schweigen
                    continue
                if len(set(de)) > 1 and isinstance(dent, int) and dent >= 2:
                    c["kappa3_asym_multidentat"] += 1
                    if dent == 3:
                        c["kappa3_davon_genau_drei"] += 1
                    _treffer.append(z)
                    break
            else:
                if d:
                    c["kappa3_zerlegt_aber_kein_asym"] += 1
                else:
                    c["kappa3_nicht_zerlegbar"] += 1        # decompose -> None = legacy
        except Exception:
            c["kappa3_fehler"] += 1
        if (k + 1) % 200 == 0:
            print(f"  ... {k+1}/{len(zeilen)}", flush=True)

    n = max(1, c["systeme"])
    print(f"\n=== {pool}: {c['systeme']} Systeme ===")
    for key in ("meso_entartetes_paar", "rhabl_eta_gruppe", "rhabl_eta_gruppen_gesamt",
                "chalco_SSe_am_metall", "kappa3_asym_multidentat",
                "kappa3_davon_genau_drei", "kappa3_zerlegt_aber_kein_asym",
                "kappa3_nicht_zerlegbar", "kappa3_ohne_donor_elems",
                "kappa3_ligand_kein_dict", "ohne_metallzentrum", "smiles_unlesbar",
                "meso_fehler", "rhabl_fehler", "kappa3_fehler"):
        if key in c:
            print(f"  {key:<28} {c[key]:>6}   ({c[key]*100.0/n:.1f} %)")
    if "--kappa3" in sys.argv:
        _k = (c["kappa3_asym_multidentat"] + c["kappa3_zerlegt_aber_kein_asym"]
              + c["kappa3_nicht_zerlegbar"] + c["kappa3_fehler"])
        print(f"\n  NENNERPROBE kappa3: {_k} von {c['systeme']} Systemen erreicht"
              f" -- fehlt etwas, hat der Zaehler geschwiegen, nicht der Mechanismus.")
    if liste:
        with open(liste, "w") as fh:
            fh.write("\n".join(_treffer) + ("\n" if _treffer else ""))
        print(f"\n  {len(_treffer)} Trefferzeilen geschrieben nach {liste}")
    print("\n  ⚠ `chalco_SSe_am_metall` ist die POPULATION, nicht die Reichweite: der")
    print("    Mechanismus braucht zusaetzlich, dass das Chalkogen ein STEREOZENTRUM mit")
    print("    genau EINEM Chelatarm ist.  Die exakte Zahl liefert `_find_centers` auf")
    print("    Frames -- siehe --archiv.")
    if archiv:
        print(f"\n=== chalco EXAKT, mit dem Detektor auf {archiv} ===")
        sys.path.insert(0, os.path.join(_M2, "weddell", "detectors"))
        import atropisomer_sign as _FR                            # noqa: E402
        import numpy as np                                        # noqa: E402
        dateien = sorted(f for f in os.listdir(archiv) if f.endswith(".xyz"))[:nmax]
        mit = ohne = 0
        for f in dateien:
            try:
                fr = _FR._read_frames(os.path.join(archiv, f))
                if not fr:
                    continue
                syms, P = fr[0]
                P = np.asarray(P, float)
                nbrs, _bd = SC._build_geometric_adjacency(list(syms), P)
                mset = {i for i, s in enumerate(syms) if SC._is_metal_sym(s)}
                os.environ["DELFIN_STEREOCENTER_CHALCOGEN"] = "0"
                a = {x["d"] for x in SC._find_centers(list(syms), P, nbrs, mset)}
                os.environ["DELFIN_STEREOCENTER_CHALCOGEN"] = "1"
                b = {x["d"] for x in SC._find_centers(list(syms), P, nbrs, mset)}
                if b - a:
                    mit += 1
                else:
                    ohne += 1
            except Exception:
                continue
        os.environ["DELFIN_STEREOCENTER_CHALCOGEN"] = "0"
        g = max(1, mit + ohne)
        print(f"  Systeme mit einem NUR durch den Schalter gefundenen Chalkogenzentrum:"
              f" {mit} von {g}  ({mit*100.0/g:.1f} %)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
