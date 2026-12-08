#!/usr/bin/env python
"""Reichweite von DELFIN_FFFREE_PUCKER_ALLPATHS -- mit den ECHTEN Funktionen, kein Nachbau.

WOZU (26.08.2026).  `_append_ffree_ring_puckers` hatte genau ZWEI Aufrufstellen, beide im
Chelatzweig (converter_backend.py:2098 und :2160).  ALLPATHS verdrahtet ihn an zwei
weiteren Stellen:

    :2800   der monodentate Rumpf von `_fffree_isomers`
    :3103   `_enumerate_geometry` (SPY-5, TPR-6, CN4-Gegengeometrie, T-3, SP-3, TPY-3)

DER BEFUND, DER DIE GANZE MESSUNG TRAEGT -- BEIDE NEUEN STELLEN LIEGEN AUF DEMSELBEN AST.
`_fffree_isomers` verlaesst sich vor beiden:

    :2562  if d["has_eta"]:      return ... hapto ...        <- ALLPATHS unerreichbar
    :2565  if d["has_chelate"]:  return ... chelate ...      <- ALLPATHS unerreichbar

und `_enumerate_geometry` wird an genau SECHS Stellen gerufen (2814, 2850, 2864, 2870,
2873, 2885) -- ALLE hinter diesen beiden `return`s.  Ein Chelatsystem sieht also KEINE der
neuen Stellen, ein eta-System auch nicht.  Die Reichweite ist damit exakt:

    monodentat  =  zerlegbar  UND  Geometrie im Polya-Satz  UND  nicht eta  UND  nicht chelat

ZWEI INSTRUMENTE, wie es die Hausregel verlangt:

  A  POOL + `decompose.decompose`  -- die Verzweigungsbedingung SELBST, Zeile fuer Zeile.
     Zusaetzlich `_ring_pucker._is_puckerable` auf der ECHTEN Vorlage
     (`_config_template_mol`, Metall auf 0 + AddHs-Bloecke) -- denn ein monodentates
     System ohne faltbaren Ring erreicht die Stelle zwar, aber der Falter baut dort nichts.
     Und die Untermenge, die zusaetzlich ueber `_enumerate_geometry` laeuft, aufgeschluesselt
     nach Zweig -- inklusive des PRISMENZWEIGS (TPR-6), der als hart vermessen ist.

  B  ARCHIV `archive_gkfam6kb_on` -- derselbe Pool, `--config champion`, ALLPATHS AUS.
     Beantwortet, was A nicht kann: hat das System ueberhaupt FF-FREI gebaut, oder ist es
     an legacy uebergeben worden?  Faellt ein System an den Selbstgate, macht
     `_fffree_isomers` ein `return _scope_no(...)` und WIRFT `results` MITSAMT den
     ALLPATHS-Geschwistern WEG -- die Reichweite ist dort null, obwohl der Zweig passt.
     Unterschieden wird ueber das Etikett: der Chelatpfad ist der EINZIGE Erzeuger von
     "-chelate-" (:1821), der monodentate Pfad haengt `{geom_tag}-{k+1}` an (:2666).

⚠ DELFIN ZUERST IMPORTIEREN -- mehrere Augendetektoren schieben den oeffentlichen Baum an
den Anfang des Suchpfads.  Sonst misst man den falschen Stand (Vorfall 23.08.).

Kein Bau, kein Auge, kein Schreiben ins Archiv.

    python pucker_allpaths_reichweite.py <pool.txt> [--archiv <verz>] [--max N] [--procs N]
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
import re
import sys
from collections import Counter

_DEV = _paper_path("DELFIN_dev")
sys.path.insert(0, _DEV)

from delfin.manta import decompose as DEC                     # noqa: E402
from delfin.manta import converter_backend as CB              # noqa: E402
from delfin.manta import _ring_pucker as RP                   # noqa: E402
from delfin.manta import polya_isomer_count as PIC            # noqa: E402

for _mod in (DEC, CB, RP):
    if not os.path.abspath(_mod.__file__).startswith(_DEV + os.sep):
        raise SystemExit(f"ABBRUCH: {_mod.__name__} kam aus {_mod.__file__}, erwartet {_DEV}")

try:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception as exc:                                      # pragma: no cover
    raise SystemExit(f"ABBRUCH: RDKit fehlt ({exc})")

# Die Fruehuebergangsmetalle aus converter_backend.py:2843 -- WORTGLEICH uebernommen,
# weil der Champion `DELFIN_FFFREE_TPR6_EARLY_TM` traegt und der Prismenzweig damit
# genau auf diese Menge eingeschraenkt ist.
_TPR6_EARLY_TM = frozenset((
    "Sc", "Y", "La", "Ti", "Zr", "Hf", "V", "Nb", "Ta",
    "Cr", "Mo", "W", "Mn", "Tc", "Re",
))

# Geometrie-Kuerzel des FF-freien Etiketts: `d["geometry"].split()[0]`.
_GEOM_TAGS = sorted({k.split()[0] for k in CB._GEOM_TO_POLYA}, key=len, reverse=True)
_TAG_RE = re.compile(r"(?:^|[\s\-])(" + "|".join(re.escape(t) for t in _GEOM_TAGS) + r")-(?:\d+|chelate)")


# ---------------------------------------------------------------------------
# INSTRUMENT A -- die Verzweigungsbedingung selbst
# ---------------------------------------------------------------------------
# ⚠ DIE VORLAGE BRAUCHT EINEN KONFORMER, SONST MISST MAN ZU WENIG (26.08.2026).
# `_is_puckerable` liest die Hybridisierung; ist sie UNBESTIMMT (die Vorlage wird mit
# `SanitizeMol(catchErrors=True)` gebaut und darf frueh abbrechen), faellt es auf einen
# GEOMETRISCHEN sp3-Test zurueck -- und der beginnt mit `if P is None: continue`
# (_ring_pucker.py:661).  Ohne Konformer zaehlt also KEIN unbestimmtes Ringatom als sp3,
# `n_sat >= 3` scheitert, und der Ring gilt faelschlich als starr.  Erster Entwurf dieses
# Werkzeugs hatte genau diesen Fehler: er meldete 9 Systeme, wo der unabhaengige Detektor
# `find_conformer_coverage` 165 flexible Ringe fand.
# Die ECHTE Aufrufstelle haengt der Vorlage sofort einen Konformer an
# (`_append_ffree_ring_puckers`, converter_backend.py:437-444).  Diese Messung tut
# dasselbe -- mit den KOORDINATEN DES GEBAUTEN FRAMES aus dem Archiv, also genau der
# Geometrie, die der Falter zu sehen bekaeme.
# (Ein `_frame0` gibt es schon in weddell/detectors/torsion_band.py und
# run_all_detectors.py; beide sind Wrapper um detektorlokale Leser, und dieses Werkzeug
# parst xyz ohnehin schon in `_archiv_klasse` -- daher bewusst eigener, benannter Leser.)
_ARCHIV_FUER_KONFORMER = os.environ.get("PUCKER_REACH_ARCHIV", "")
# Warum der Konformer NICHT kam -- ohne diese Zeile waere "kein faltbarer Ring" von
# "die Vorlage bekam nie eine Geometrie" nicht zu unterscheiden.
_KONF: list = []


def _erstes_frame(pfad):
    """(Symbole, Koordinaten) des ERSTEN Frames einer Mehrframe-xyz."""
    try:
        with open(pfad) as fh:
            z = fh.read().splitlines()
    except Exception:
        return None, None
    i = 0
    while i < len(z):
        s = z[i].strip()
        if not s:
            i += 1
            continue
        try:
            n = int(s)
        except ValueError:
            i += 1
            continue
        sy, P = [], []
        for ln in z[i + 2:i + 2 + n]:
            t = ln.split()
            if len(t) < 4:
                continue
            try:
                P.append([float(t[1]), float(t[2]), float(t[3])])
            except ValueError:
                continue
            sy.append(t[0])
        return sy, P
    return None, None


# ⚠ WARUM DIE BLOCKREIHENFOLGE UEBERHAUPT ABWEICHT (27.08.2026).  Der CHELATZWEIG legt
# seine Ligandbloecke in der Einfuegereihenfolge von `config` an
# (`_lig_groups_from_config`: `by_lig` aus `config.items()`), diese Vorlage in der
# ZERLEGUNGSreihenfolge von `d["ligands"]`.  Beide beschreiben DASSELBE Molekuel, nur
# stehen die Bloecke anders.  Auf 60 Systemen gemessen: 78,7 % der zerlegbaren Systeme
# scheiterten NUR daran -- der Konformer, und damit jede Cremer-Pople-Zahl, fiel bei
# vier von fuenf Systemen aus.  Das ist keine Eigenschaft der Chemie, das ist eine
# Sortierung.
_BLOCK_KAND_MAX = 64          # Deckel gegen fakultatives Aufblaehen
_L_DATIV, _L_XH, _L_SCHWER = 3.4, 1.5, 2.7      # Angstrom


def _bindungen_plausibel(m, P) -> bool:
    """Traegt JEDE Bindung der Vorlage auf diesen Koordinaten eine Bindungslaenge?

    DIE ZWEITE PRUEFUNG NEBEN DEM SYMBOL.  Eine blosse Symbolgleichheit laesst zwei
    verschiedene Liganden mit derselben Summenformel gegeneinander vertauschen; dann
    stimmt jedes Element und trotzdem ist jede Koordinate falsch.  Eine falsche
    Zuordnung reisst Bindungspartner typisch 4 bis 12 A auseinander -- die Schranken
    hier sind deshalb bewusst GROSSZUEGIG (echte Bindungen bleiben locker darunter)
    und trennen trotzdem scharf.
    """
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        dx = P[i][0] - P[j][0]
        dy = P[i][1] - P[j][1]
        dz = P[i][2] - P[j][2]
        d2 = dx * dx + dy * dy + dz * dz
        if b.GetBondType() == Chem.BondType.DATIVE:
            g = _L_DATIV
        elif (m.GetAtomWithIdx(i).GetAtomicNum() == 1
              or m.GetAtomWithIdx(j).GetAtomicNum() == 1):
            g = _L_XH
        else:
            g = _L_SCHWER
        if d2 > g * g:
            return False
    return True


def _blockordnungen(bloecke, fsy):
    """Alle Reihenfolgen der Ligandbloecke, die die Frame-Symbolfolge exakt treffen.

    Rueckwaerts suchendes Anlegen statt `itertools.permutations`: bei sechs gleichen
    Bloecken hat die Fakultaet 720 Eintraege, von denen 719 dieselbe Symbolfolge
    erzeugen.  Bloecke mit gleicher SIGNATUR (Symbolfolge + kanonisches SMILES +
    Donorsatz) sind austauschbar und werden je Position nur EINMAL probiert.
    """
    n = len(bloecke)
    used = [False] * n
    order, aus = [], []

    def rek(pos):
        if len(aus) >= _BLOCK_KAND_MAX:
            return
        if pos == len(fsy):
            if all(used):
                aus.append(tuple(order))
            return
        gesehen = set()
        for k in range(n):
            if used[k]:
                continue
            sy, sig = bloecke[k][0], bloecke[k][1]
            if sig in gesehen:
                continue
            if list(fsy[pos:pos + len(sy)]) != list(sy):
                continue
            gesehen.add(sig)
            used[k] = True
            order.append(k)
            rek(pos + len(sy))
            order.pop()
            used[k] = False

    rek(1)
    return aus


def vorlage(d, rc="", archiv=None):
    """(mol, syms, konf_status) -- die ECHTE Bauvorlage, die der Falter selbst sieht.

    `_config_template_mol` (Metall auf 0, dann AddHs(frag)-Bloecke, M-D DATIV).  Die
    Ringmenge haengt NICHT von der Faerbung ab -- eine Permutation der Liganden ueber
    die Ecken verschiebt Indizes, nicht Ringe --, deshalb genuegt die
    Zerlegungsreihenfolge.

    ⚠ HERAUSGEZOGEN am 27.08.2026, damit die Symmetriemessung
      (`pucker_symmetrie_bahnen.py`) DIESELBE Vorlage benutzt und nicht eine zweite,
      leicht abweichende Nachbildung.  Fuer den MONODENTATEN Fall ist das Ergebnis
      identisch zur vorherigen Fassung: `donor_local_idxs == [donor_local_idx]` bei
      Zaehnigkeit 1, und `_lig_groups_from_vertex_specs` legt genau dieselben
      Bloecke an.

    ZWEI ERWEITERUNGEN gegenueber der monodentaten Fassung:
      * CHELAT -- `donor_local_idxs` (alle Donoren), wie `_lig_groups_from_config`
        es fuer den Chelatzweig tut.  Ohne das gibt es keinen Metallacyclus in der
        Vorlage, und genau die sind in TMC001133 die gefalteten Ringe.
      * ETA -- der M-pi-Kontakt wird BEWUSST WEGGELASSEN.  Eine dative Bindung vom
        Metall zu jedem Ringkohlenstoff wuerde Ringe ERFINDEN (M + zwei
        pi-Kohlenstoffe = Dreiring), die im gebauten Frame niemand faltet; eine
        Bindung zu genau einem waere Willkuer.  Die organischen Ringe des Liganden
        bleiben korrekt, die Metallacyclen der Ko-Liganden auch.  Konservativ:
        eher zu wenig als erfunden.
    """
    archiv = _ARCHIV_FUER_KONFORMER if archiv is None else archiv
    bloecke = []                      # (symbolliste, signatur, ligandmol, donorliste)
    for lg in (d.get("ligands") or []):
        try:
            gh = Chem.AddHs(lg["mol"])
        except Exception:
            return None, None, "addhs_fehler"
        sy = [a.GetSymbol() for a in gh.GetAtoms()]
        if lg.get("is_eta"):
            dons = []
        else:
            try:
                dons = [int(x) for x in (lg.get("donor_local_idxs")
                                         or [lg["donor_local_idx"]])]
            except Exception:
                return None, None, "kein_donorindex"
        try:
            sig = (tuple(sy), Chem.MolToSmiles(lg["mol"]), tuple(sorted(dons)))
        except Exception:
            sig = (tuple(sy), id(lg["mol"]), tuple(sorted(dons)))
        bloecke.append((sy, sig, lg["mol"], dons))
    if not bloecke:
        return None, None, "keine_liganden"

    def _bau(reihenfolge):
        groups, syms, pos = [], [str(d["metal"])], 1
        for k in reihenfolge:
            sy, _sig, mol, dons = bloecke[k]
            groups.append({"mol": mol, "global_idxs": list(range(pos, pos + len(sy))),
                           "donor_local": dons})
            syms += sy
            pos += len(sy)
        return CB._config_template_mol(d["metal"], groups, syms), syms

    m, syms = _bau(range(len(bloecke)))
    if m is None:
        return None, None, "vorlage_none"
    # DENSELBEN KONFORMER ANHAENGEN WIE DIE ECHTE AUFRUFSTELLE (converter_backend:437).
    # Koordinaten aus dem GEBAUTEN Frame; nur wenn die Symbolfolge Zeichen fuer Zeichen
    # passt -- eine Zahlpruefung allein liesse ein kompensierendes Fehlerpaar durch,
    # genau die Warnung aus dem Docstring von `_config_template_mol`.
    konf = "ohne_archiv_UNTERGRENZE"
    if archiv and rc:
        fsy, fP = _erstes_frame(os.path.join(archiv, rc + ".xyz"))
        if fsy is None:
            konf = "kein_archivframe"
        elif list(fsy) != list(syms):
            # ⚠ ZWEI URSACHEN, DIE NICHT IN EINEN EIMER DUERFEN (27.08.2026).  Gleiche
            # ATOMZAHL und gleiche Multimenge heisst: nur die BLOCKREIHENFOLGE weicht ab
            # (der Chelatzweig ordnet nach `config`-Einfuegereihenfolge, diese Vorlage
            # nach Zerlegungsreihenfolge) -- reparierbar.  Andere Atomzahl heisst: der
            # Frame stammt gar nicht aus diesem Bauweg (Legacy-Emitter, RDKit-Ordnung,
            # andere H-Behandlung) -- nicht reparierbar.  In EINEM Eimer liest sich das
            # eine wie das andere, und genau daran ist am 14.08. der Feuerzensus
            # gestorben.
            if len(fsy) != len(syms):
                konf = "atomzahl_weicht_ab"
            elif sorted(fsy) != sorted(syms):
                konf = "atommultimenge_weicht_ab"
            else:
                # NUR die Sortierung weicht ab -> umsortieren und BINDUNGSLAENGEN
                # gegenpruefen.  Ohne die Gegenprobe waere das Raten.
                konf = "blockreihenfolge_unloesbar"
                for ord_ in _blockordnungen(bloecke, fsy):
                    m2, syms2 = _bau(ord_)
                    if m2 is None or list(syms2) != list(fsy):
                        continue
                    if not _bindungen_plausibel(m2, fP):
                        continue
                    try:
                        conf = Chem.Conformer(m2.GetNumAtoms())
                        for i in range(m2.GetNumAtoms()):
                            conf.SetAtomPosition(i, [float(fP[i][0]), float(fP[i][1]),
                                                     float(fP[i][2])])
                        m2.RemoveAllConformers()
                        m2.AddConformer(conf, assignId=True)
                    except Exception:
                        continue
                    m, syms = m2, syms2
                    konf = "konformer_umsortiert"
                    break
        else:
            try:
                conf = Chem.Conformer(m.GetNumAtoms())
                for i in range(m.GetNumAtoms()):
                    conf.SetAtomPosition(i, [float(fP[i][0]), float(fP[i][1]),
                                             float(fP[i][2])])
                m.RemoveAllConformers()
                m.AddConformer(conf, assignId=True)
                konf = ("konformer_angehaengt" if _bindungen_plausibel(m, fP)
                        else "konformer_bindungen_unplausibel")
            except Exception:
                konf = "konformer_fehler"
    return m, syms, konf


def _faltbare_ringe(d, rc="") -> int:
    """Wieviele Ringe der ECHTEN Bauvorlage wuerde `_ring_pucker` anfassen?"""
    m, _syms, konf = vorlage(d, rc)
    _KONF.clear()
    _KONF.append(konf)
    if m is None:
        return -1
    try:
        ringe = [set(r) for r in m.GetRingInfo().AtomRings()]
    except Exception:
        return -1
    n = 0
    for r in ringe:
        try:
            if RP._is_puckerable(m, r):
                n += 1
        except Exception:
            pass
    return n


def _klassifiziere(smi, rc=""):
    """(klasse, cn, metall, geom, n_faltbar, enum_zweig, konf) fuer EIN System."""
    try:
        d = DEC.decompose(smi)
    except _Hang:
        raise
    except Exception:
        return ("zerlegung_fehler", None, None, None, -1, "", "")
    if d is None:
        return ("legacy_zerlegung_none", None, None, None, -1, "", "")
    geom = d.get("geometry")
    cn = d.get("cn")
    metall = str(d.get("metal") or "")
    gk = CB._GEOM_TO_POLYA.get(geom)
    if gk is None or gk not in PIC._GROUPS:
        return ("legacy_geom_nicht_polya", cn, metall, geom, -1, "", "")
    if d.get("has_eta"):
        return ("hapto", cn, metall, geom, -1, "", "")
    if d.get("has_chelate"):
        return ("chelat", cn, metall, geom, -1, "", "")
    # ---- ab hier: der monodentate Rumpf, also GENAU der neue Ast -------------
    nf = _faltbare_ringe(d, rc)
    konf = _KONF[0] if _KONF else ""
    # Welcher `_enumerate_geometry`-Zweig feuert unter CHAMPION-Flags?
    #   CN4_BOTH=1 (Champion) -> CN4 immer;  CN5 SPY-5 unbedingt;
    #   TPR6=1 UND TPR6_EARLY_TM=1 (Champion) -> CN6 nur Frueh-UM, und nur wenn
    #   die Primaergeometrie nicht schon das Prisma ist.
    #   DUAL_CN3 / CN3_PYRAMIDAL sind im Champion AUS -> CN3 nie.
    zweig = ""
    if cn == 5:
        zweig = "SPY-5"
    elif cn == 4 and CB._cn4_opposite_geometry(geom) is not None:
        zweig = "CN4-Gegengeometrie"
    elif cn == 6 and metall in _TPR6_EARLY_TM and geom != "TPR-6 trigonal prism":
        zweig = "TPR-6-PRISMA"
    return ("monodentat", cn, metall, geom, nf, zweig, konf)


# ⚠ PER-SYSTEM-DECKEL.  Bewusste ZWEITE Kopie des Musters aus
# `weddell/tools/measure_bond_bands.py:107` (_Hang/_alarm) -- dort steht auch die
# Begruendung: EIN pathologisches System mahlt einen Arbeiter, waehrend alle anderen
# leerlaufen, und der Elternprozess kommt nie zum Drucken.  Hier gemessen: auf der
# belasteten Maschine (Last 295) stand ein System der ersten 60 drei Minuten in
# `decompose`.  Kein Import quer durch die Werkzeugbaeume fuer zwei Zeilen Signalcode.
# ⚠ EIGENER EIMER IM NENNER.  Ein Deckel, der schweigt, liest sich hinterher als "kam
# nicht vor" -- genau der Fehlschluss, der am 14.08. den Feuerzensus wertlos machte.
class _Hang(Exception):
    pass


def _reach_alarm(_s, _f):
    raise _Hang()


def _job(z):
    import signal
    rc, _, smi = z.partition("|")
    signal.signal(signal.SIGALRM, _reach_alarm)
    signal.alarm(int(os.environ.get("PUCKER_REACH_TIMEOUT", "25")))
    try:
        return (rc, _klassifiziere(smi, rc))
    except _Hang:
        return (rc, ("zeitueberschreitung", None, None, None, -1, "", ""))
    except Exception:
        return (rc, ("zerlegung_fehler", None, None, None, -1, "", ""))
    finally:
        signal.alarm(0)


# ---------------------------------------------------------------------------
# INSTRUMENT B -- das fertige Archiv
# ---------------------------------------------------------------------------
def _archiv_klasse(pfad):
    """('ff_chelat' | 'ff_monodentat' | 'legacy' | 'leer', n_frames, n_pucker, metall0).

    ZWEITER, ETIKETT-UNABHAENGIGER DISKRIMINATOR: `metall0`.  Der FF-freie Bauer legt das
    METALL PER KONSTRUKTION auf Index 0 ("metal at 0, then AddHs(ligand) blocks",
    `_config_template_mol`); der Legacy-Emitter traegt RDKits eigene Reihenfolge.  Damit
    laesst sich die Etikettklassifikation gegen eine Groesse pruefen, die mit Etiketten
    nichts zu tun hat -- die Hausregel "EIN Instrument ohne zweites sagt nichts", innerhalb
    desselben Instruments noch einmal angewandt.
    """
    etiketten = []
    metall0 = None
    try:
        with open(pfad) as fh:
            z = fh.read().splitlines()
    except Exception:
        return ("leer", 0, 0, None)
    i = 0
    while i < len(z):
        s = z[i].strip()
        if not s:
            i += 1
            continue
        try:
            n = int(s)
        except ValueError:
            i += 1
            continue
        etiketten.append(z[i + 1].strip() if i + 1 < len(z) else "")
        if metall0 is None and i + 2 < len(z):
            erst = z[i + 2].split()
            if erst:
                try:
                    from delfin.manta import _elements as _EL
                    metall0 = bool(_EL.is_metal(erst[0]))
                except Exception:
                    metall0 = None
        i += 2 + n
    if not etiketten:
        return ("leer", 0, 0, metall0)
    ff = [e for e in etiketten if _TAG_RE.search(e)]
    chel = [e for e in ff if "chelate" in e]
    # Faltungsetikett: `f"{base_label}-{_plab}"`, _plab aus `_ring_pucker.generate`.
    # Das Etikett des FF-FREIEN Falters ist f"{base_label}-{_plab}" mit
    # _plab = "pucker r0:..." (_ring_pucker.py:1025).  Die nackten "pucker-global-chair"
    # / "pucker-boat-r0-a1" / "pucker r0:base+r1:1" OHNE Praefix stammen dagegen vom
    # LEGACY-Emitter (smiles_converter._append_ring_puckers) und sind ein ANDERER
    # Mechanismus -- sie duerfen hier nicht mitgezaehlt werden.
    npk = sum(1 for e in etiketten if re.search(r"-pucker ", e))
    if chel:
        return ("ff_chelat", len(etiketten), npk, metall0)
    if ff:
        return ("ff_monodentat", len(etiketten), npk, metall0)
    return ("legacy", len(etiketten), npk, metall0)


def _diagnose(pool, rc):
    """WARUM sagt der Falter nein?  Ein System, Ring fuer Ring, mit Begruendung.

    Gebaut, weil zwei Instrumente sich widersprachen: `find_conformer_coverage` fand auf
    denselben 1119 Systemen 165 flexible Ringe, dieses Werkzeug 9.  Ein Widerspruch
    zwischen zwei Messungen wird aufgeloest, nicht ausgesucht.
    """
    zeile = ""
    for l in open(pool):
        if l.startswith(rc + "|"):
            zeile = l.strip()
            break
    if not zeile:
        print(f"{rc}: nicht im Pool {pool}")
        return 1
    smi = zeile.partition("|")[2]
    d = DEC.decompose(smi)
    if d is None:
        print(f"{rc}: decompose -> None")
        return 0
    print(f"{rc}: geom={d.get('geometry')} cn={d.get('cn')} metall={d.get('metal')} "
          f"eta={bool(d.get('has_eta'))} chelat={bool(d.get('has_chelate'))} "
          f"n_ligands={len(d.get('ligands') or [])}")
    vs = [(lg["mol"], int(lg["donor_local_idx"])) for lg in (d.get("ligands") or [])]
    groups = CB._lig_groups_from_vertex_specs(vs)
    syms = [str(d["metal"])]
    for (frag, _di) in vs:
        syms += [a.GetSymbol() for a in Chem.AddHs(frag).GetAtoms()]
    fsy, fP = _erstes_frame(os.path.join(_ARCHIV_FUER_KONFORMER, rc + ".xyz")) \
        if _ARCHIV_FUER_KONFORMER else (None, None)
    print(f"  Vorlage {len(syms)} Atome | Archivframe "
          f"{len(fsy) if fsy else '-'} Atome | Symbolfolge "
          f"{'GLEICH' if fsy and list(fsy) == list(syms) else 'VERSCHIEDEN'}")
    m = CB._config_template_mol(d["metal"], groups, syms)
    if m is None:
        print("  _config_template_mol -> None")
        return 0
    if fsy and list(fsy) == list(syms):
        conf = Chem.Conformer(m.GetNumAtoms())
        for i in range(m.GetNumAtoms()):
            conf.SetAtomPosition(i, [float(fP[i][0]), float(fP[i][1]), float(fP[i][2])])
        m.RemoveAllConformers()
        m.AddConformer(conf, assignId=True)
        print("  Konformer aus dem gebauten Frame angehaengt")
    ringe = [set(r) for r in m.GetRingInfo().AtomRings()]
    print(f"  Ringe in der Vorlage: {len(ringe)}")
    for r in ringe:
        n = len(r)
        arom = [i for i in r if m.GetAtomWithIdx(int(i)).GetIsAromatic()]
        hyb = [str(m.GetAtomWithIdx(int(i)).GetHybridization()) for i in r]
        n_sp3 = sum(1 for h in hyb if h == "SP3")
        n_unbe = sum(1 for h in hyb if h in ("UNSPECIFIED", "S"))
        ok = RP._is_puckerable(m, r)
        grund = ("groesse" if (n < 5 or n > 8) else
                 "aromatisches Ringatom" if arom else
                 f"nur {n_sp3} sp3 (<3)" if not ok else "-")
        print(f"    Ring n={n} sp3={n_sp3} unbestimmt={n_unbe} arom={len(arom)} "
              f"-> puckerable={ok}  Grund: {grund}")
        print(f"       hyb: {','.join(hyb)}")
    return 0


def main() -> int:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        print(__doc__)
        return 1
    pool = args[0]
    if "--diagnose" in sys.argv:
        return _diagnose(pool, sys.argv[sys.argv.index("--diagnose") + 1])
    nmax = int(sys.argv[sys.argv.index("--max") + 1]) if "--max" in sys.argv else 10 ** 9
    procs = int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else 8
    archiv = sys.argv[sys.argv.index("--archiv") + 1] if "--archiv" in sys.argv else ""

    alle = [l.strip() for l in open(pool) if l.strip() and "|" in l]
    # ⚠ KEINE KOPFSCHEIBE.  `pool_6000.txt` ist nach FAMILIEN geordnet -- die ersten
    # Zeilen sind durchweg Salen-Typen (TMC033107/TMC008479/TMC107526: Cu/Co/Ni, dasselbe
    # Geruest).  Ein `[:nmax]` misst deshalb eine Familie, nicht den Pool; genau daran
    # ist die Reichweitensonde am 18.08. gestorben ("alle Pools dieselben ersten 24").
    # Gleichverteilt gezogen, wie loop.py es fuer seine Bauprobe tut.
    if nmax < len(alle):
        schritt = len(alle) / float(nmax)
        zeilen = [alle[int(i * schritt)] for i in range(nmax)]
        print(f"[stichprobe] {nmax} von {len(alle)} GLEICHVERTEILT gezogen "
              f"(Schrittweite {schritt:.1f}) -- keine Kopfscheibe")
    else:
        zeilen = alle
    M = len(zeilen)
    M_POOL = len(alle)

    c = Counter()
    cn_mono = Counter()
    zweige = Counter()
    prisma_metalle = Counter()
    pro_system = {}

    from multiprocessing import Pool as _MP
    with _MP(processes=procs) as p:
        for k, (rc, (kl, cn, metall, geom, nf, zweig, konf)) in enumerate(
                p.imap_unordered(_job, zeilen, chunksize=1)):
            c[kl] += 1
            pro_system[rc] = (kl, nf, zweig)
            if kl == "monodentat":
                cn_mono[cn] += 1
                c["konf__" + (konf or "unbekannt")] += 1
                if nf > 0:
                    c["mono_MIT_faltbarem_ring"] += 1
                elif nf == 0:
                    c["mono_ohne_faltbaren_ring"] += 1
                else:
                    c["mono_vorlage_fehlgeschlagen"] += 1
                if zweig:
                    zweige[zweig] += 1
                    if nf > 0:
                        zweige[zweig + " +faltbar"] += 1
                    if zweig == "TPR-6-PRISMA":
                        prisma_metalle[metall] += 1
                else:
                    zweige["(nur :2800, kein _enumerate_geometry)"] += 1
            if (k + 1) % 500 == 0:
                print(f"  ... {k+1}/{M}", flush=True)

    print(f"\n=== INSTRUMENT A -- {pool}: NENNER M = {M} Systeme ===")
    print("    (Verzweigung in _fffree_isomers, mit DEC.decompose gemessen)")
    _eimer = ("monodentat", "chelat", "hapto", "legacy_zerlegung_none",
              "legacy_geom_nicht_polya", "zerlegung_fehler", "zeitueberschreitung")
    for key in _eimer:
        print(f"  {key:<28} {c[key]:>6}   ({c[key]*100.0/max(1,M):.1f} % von {M})")
    probe = sum(c[k] for k in _eimer)
    print(f"  {'NENNERPROBE':<28} {probe:>6}   (muss {M} sein)")

    nm = c["monodentat"]
    print(f"\n--- der neue Ast: {nm} von {M} monodentate Systeme ---")
    for key in ("mono_MIT_faltbarem_ring", "mono_ohne_faltbaren_ring",
                "mono_vorlage_fehlgeschlagen"):
        print(f"  {key:<28} {c[key]:>6}   ({c[key]*100.0/max(1,nm):.1f} % von {nm})")
    print("  -- kam die Vorlage zu einer Geometrie? (sonst ist die Zahl eine UNTERGRENZE) --")
    for key in sorted(k for k in c if k.startswith("konf__")):
        print(f"  {key[6:]:<28} {c[key]:>6}   ({c[key]*100.0/max(1,nm):.1f} % von {nm})")
    print(f"  CN-Verteilung monodentat: "
          + ", ".join(f"CN{k}={v}" for k, v in sorted(cn_mono.items(), key=lambda x: str(x[0]))))

    print(f"\n--- davon zusaetzlich ueber _enumerate_geometry (:3103), Champion-Flags ---")
    for k, v in sorted(zweige.items(), key=lambda x: -x[1]):
        print(f"  {k:<34} {v:>6}")
    if prisma_metalle:
        print(f"  Prismen-Metalle: "
              + ", ".join(f"{k}={v}" for k, v in prisma_metalle.most_common()))

    # ---------------- INSTRUMENT B ----------------
    if archiv:
        dateien = sorted(f for f in os.listdir(archiv) if f.endswith(".xyz"))
        print(f"\n=== INSTRUMENT B -- {archiv}: {len(dateien)} xyz-Dateien ===")
        b = Counter()
        kreuz = Counter()
        b_kl_von = {}                      # EINMAL lesen, nicht zweimal: die xyz sind gross
        for f in dateien:
            rc = f[:-4]
            kl, nfr, npk, metall0 = _archiv_klasse(os.path.join(archiv, f))
            b_kl_von[rc] = kl
            b[kl] += 1
            b["frames"] += nfr
            b["pucker_frames"] += npk
            # Gegenprobe ohne Etikett: Metall auf Index 0 = FF-freie Bauart.
            if metall0 is not None:
                b[f"{kl}__metall0={int(metall0)}"] += 1
            a_kl = pro_system.get(rc, ("nicht_geprueft", -1, ""))[0]
            kreuz[(a_kl, kl)] += 1
        for k in ("ff_chelat", "ff_monodentat", "legacy", "leer"):
            print(f"  {k:<28} {b[k]:>6}   ({b[k]*100.0/max(1,len(dateien)):.1f} % von {len(dateien)})")
        print("  -- Gegenprobe OHNE Etikett: Metall auf Atomindex 0 (= FF-freie Bauart) --")
        for k in ("ff_chelat", "ff_monodentat", "legacy", "leer"):
            ja, nein = b[f"{k}__metall0=1"], b[f"{k}__metall0=0"]
            print(f"  {k:<28} metall0 ja={ja:<6} nein={nein:<6}")
        print(f"  {'Frames gesamt':<28} {b['frames']:>6}")
        print(f"  {'davon Faltungsetiketten':<28} {b['pucker_frames']:>6}")
        print(f"\n--- KREUZTABELLE  A (Zerlegung) x B (Archiv-Etikett) ---")
        for (a_kl, b_kl), v in sorted(kreuz.items(), key=lambda x: -x[1]):
            print(f"  A={a_kl:<26} B={b_kl:<16} {v:>6}")
        # DIE ZAHL, auf die es ankommt: monodentat UND ff-frei gebaut UND faltbarer Ring
        treffer = 0
        treffer_prisma = 0
        for rc, a in pro_system.items():
            if a[0] != "monodentat" or a[1] <= 0:
                continue
            if b_kl_von.get(rc) == "ff_monodentat":
                treffer += 1
                if a[2] == "TPR-6-PRISMA":
                    treffer_prisma += 1
        print(f"\n=== REICHWEITE (beide Instrumente in Konjunktion) ===")
        print(f"  monodentat (A)  UND  FF-frei gebaut (B)  UND  faltbarer Ring (A)")
        print(f"    {treffer} von {M} geprueften Systemen")
        print(f"    davon ueber den PRISMENZWEIG TPR-6: {treffer_prisma}")
        if M < M_POOL:
            skal = M_POOL / float(M)
            print(f"  ⚠ STICHPROBE: hochgerechnet auf den Pool ({M_POOL}) waeren das"
                  f" ~{int(round(treffer * skal))} Systeme (Faktor {skal:.2f}).")
            print(f"    Die HARTE Zahl bleibt {treffer} von {M} -- hochgerechnet ist"
                  f" geschaetzt, nicht gemessen.")
        print(f"  Landeschranke 100 betroffene Systeme: "
              f"{'ERREICHT' if treffer >= 100 else 'NICHT ERREICHT'} (gemessen, ungerechnet)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
