#!/usr/bin/env python3
"""pucker_defekt_xrd_reichweite.py -- SYSTEMREICHWEITE DER ZWEI NEUEN PUCKER-TORE.

Zwei Schalter sind am 26.08. in ``delfin/manta/_ring_pucker.py`` gebaut worden,
beide Vorgabe AUS, Byte-Identitaet bewiesen -- aber nie eingereiht, weil ihre
Reichweite IN SYSTEMEN nie gemessen wurde:

  (1) ``DELFIN_FFFREE_PUCKER_DEFEKT``  -- Defektfilter als MENGENDIFFERENZ gegen den
      Grundzustand (`_bindungs_ausreisser`, Boden `_bd.COLLAPSE_FLOOR` 0,82, Decke
      1,30).  Verworfen wird nur ein NEU eingebrachter Bindungsdefekt.
  (2) ``DELFIN_FFFREE_PUCKER_XRD`` + ``..._XRDTOL`` (0,15 A) -- kristallographische
      Ununterscheidbarkeit: GROESSTE Atomauslenkung nach Kabsch statt des RMSD-
      MITTELS, nur Schweratome, verdrahtet JE RING (`_ring_pucker_states`) und JE
      KOMBINATION (`generate`), jeweils VOR TFD.

⚠ WAS BISHER GEMESSEN WAR, REICHT NICHT.  Beide Zahlen (1227 Faltungspaare, 525
  Kombinationen) stammen aus `selbsttest_trennschaerfe` / `selbsttest_kombinatorik`
  -- ACHT KONSTRUIERTE MODELLMOLEKUELE.  Die Landeregel verlangt Systeme aus dem
  echten Pool, mindestens 100 von 6000.

===== DAS VERFAHREN, UND WARUM ES NICHT DAS DER SCHWESTERMESSUNGEN IST ============

`faltung_fp_rettung.py` / `..._metallacyclus.py` setzen die Faltung mit
`_set_pucker` auf einer XYZ-Attrappe (`_Konf`) und urteilen mit `_fold_fp`.  Das
geht dort, weil `_fold_fp` NUR Koordinaten liest.  Hier geht es NICHT:

  * `_bindungs_ausreisser` liest ``mol.GetBonds()`` und ``GetIsAromatic()`` -- ohne
    echten Bindungsgraphen gibt es kein Ideal und damit kein Verhaeltnis.
  * BEIDE Tore sitzen HINTER dem UFF-Relax (`_relax_hold_pucker_multi`).  Ohne
    Relax haette man die Bindungslaengen der ROHEN Faltung gemessen -- eine andere
    Groesse, und zwar systematisch zu schlecht.

Darum wird hier die ECHTE Bauvorlage rekonstruiert und die ECHTE Funktion gerufen:

    Pool-SMILES -> `decompose.decompose`
                -> Ligandbloecke (AddHs) gegen die Symbolfolge des ARCHIVFRAMES
                   GEKACHELT  (Reihenfolge der Bloecke ist die einzige Unbekannte)
                -> `converter_backend._config_template_mol`  (Metall auf 0, M-D DATIV)
                -> Konformer = KOORDINATEN DES GEBAUTEN FRAMES aus dem Archiv
                -> `_ring_pucker.generate(..., budget=48, angle_skip={0}, _zaehler=z)`

Das ist Zeile fuer Zeile das, was `converter_backend._append_ffree_ring_puckers`
(:437-464) tut.  Die Symbolfolge wird Zeichen fuer Zeichen geprueft -- eine
Zahlpruefung allein liesse ein kompensierendes Fehlerpaar durch (die Warnung steht
im Docstring von `_config_template_mol`).

===== ZWEI AUFRUFSTELLEN, NICHT EINE -- DER ERSTE ENTWURF HAT EINE UEBERSEHEN =====

`_ring_pucker.generate` wird an ZWEI lebenden Stellen gerufen, und die zweite ist
die GROESSERE:

  (a) `converter_backend._append_ffree_ring_puckers`  -- FF-FREIER Pfad.
      Ohne `DELFIN_FFFREE_PUCKER_ALLPATHS` (NICHT im Champion) hat er genau ZWEI
      Aufrufstellen, :2098 und :2160, BEIDE im Chelatzweig (gemessen in
      `pucker_allpaths_reichweite.py`).  Vorlage: Metall auf 0 + AddHs-Bloecke,
      ``frozen = {0} | donors``, ``angle_skip={0}`` (das Metall ist von der
      VSEPR-Pruefung ausgenommen), budget 48.

  (b) `smiles_converter._emit_ring_puckers_rp` (:29892, gerufen :34668) -- der
      LEGACY-Metallpfad.  Sein Schalter ist ``DELFIN_RING_PUCKER``, **Vorgabe 1**,
      also IM CHAMPION AN.  Vorlage: der SMILES-Mol des Konverters
      (`_prepare_mol_for_embedding`) mit einem Konformer aus dem gebauten Frame,
      ``frozen`` = Metalle + ihre Nachbarn (+ SP3C_TET_SEAT-Erweiterung, im
      Champion an), **KEIN `angle_skip`** -- hier urteilt das Winkeltor also AUCH
      ueber das Metallzentrum -- budget 48.

  Der Beweis steht in den ETIKETTEN des Archivs: (a) haengt das Etikett an das
  Geometrie-Etikett des Grundframes ("OC-6-chelate-1-pucker r0:base+r1:3"), (b)
  gibt das Etikett des Erzeugers ROH weiter ("pucker r0:base+r1:1").

  Gemessen wird JE SYSTEM an DER Stelle, die dieses System auch im Archivlauf
  genommen hat -- erkennbar an der Atomreihenfolge des Frames (FF-frei: Metall auf
  Index 0; Legacy: RDKits eigene Reihenfolge).  Beide Eimer werden GETRENNT
  ausgewiesen, weil ihre Tore verschieden parametriert sind.

⚠ GEGENPROBE STATT VERTRAUEN.  `frozen` muss fuer (b) nachgebildet werden, weil
  `_emit_ring_puckers_rp` keinen Zaehler annimmt.  Damit diese Nachbildung nicht
  geglaubt werden muss, wird zusaetzlich die ECHTE Funktion gerufen und ihre
  Framezahl gegen die des eigenen Laufs A gehalten (`rp_gegenprobe`).  Weichen sie
  ab, steht das in der Ausgabe und die Zahlen des Systems sind zu verwerfen.

===== DREI LAEUFE JE SYSTEM, UND WARUM GENAU DREI ================================

  A  BASIS   beide Schalter AUS
  B  DEFEKT  nur (1) AN
  C  XRD     nur (2) AN

Im Messmodus (`_zaehler is not None`) fragt `generate` alle Tore OHNE Kurzschluss
und zaehlt sie einzeln -- aber `bindung` zaehlt auch dann, wenn Kollision oder
Winkel ohnehin gefeuert haetten.  Die Frage lautet aber: was kommt HEUTE DURCH und
wuerde kuenftig sterben?  Diese Zahl ist eine DIFFERENZ und keine Spalte:

    defekt_exklusiv  =  tor_ueberlebt(A)  -  tor_ueberlebt(B)

Sie ist per Konstruktion 0 <= defekt_exklusiv <= bindung(B); beides wird geprueft
und Verletzungen werden gezaehlt (sie waeren ein Determinismusbefund).

Fuer (2) gibt es KEINEN Zaehler auf der Ringebene (`_ring_pucker_states` macht dort
ein blankes `continue`).  Gemessen wird sie deshalb an `zustaende_je_ring`, das der
Zaehler ohnehin fuehrt:

    xrd_ring_weg  =  sum(zustaende_je_ring(A))  -  sum(zustaende_je_ring(C))
    xrd_kombi     =  xrd_doppelt(C)

===== VIERTES INSTRUMENT: TRAEGT DIE BEGRUENDUNG DES XRD-SCHALTERS? ==============

Der Schalter ist mit "die vollstaendige Kombinatorik bezahlbar machen" begruendet,
die Modellmessung aber zaehlt PAARE, DIE DAS MAXIMUM TRENNT UND DIE RMSD
VERSCHMILZT (17 von 1227).  Das sind ZWEI ENTGEGENGESETZTE RICHTUNGEN:

  * VERDRAHTET wirkt er als zusaetzliches TOETUNGSTOR -- er kann nur Zustaende
    WEGNEHMEN (Laeufe B/C oben).
  * BEGRUENDET ist er mit TRENNSCHAERFE -- er wuerde Zustaende BEHALTEN, die eine
    RMSD-Entdopplung frisst.

Beide werden gemessen.  Die zweite Richtung an den FERTIGEN Frames des Laufs A:
je Paar ``_kabsch_max_rmsd`` (EINE Ausrichtung, beide Masse), gezaehlt wird
``rmsd < t <= maxabweichung`` fuer t = 0,15 / 0,25 / 0,30 / 0,50 -- 0,30 ist die
Bau-Entdopplungsschwelle (`_DEDUP_RMSD`), 0,50 die des Gesamtkomplexes.

⚠ NICHTS NACHGEBAUT, WO ES SCHON DA IST.  Der xyz-Leser ist
`find_triangle_h.parse_multiframe_xyz` (denselben benutzen die Schwestermessungen
ueber `faltung_dedup_schwelle`), der Schweratomfilter `find_isomer_dedup._heavy_coords`,
der Per-System-Deckel `pucker_allpaths_reichweite._Hang` / `_reach_alarm`, und beide
Masse kommen aus `_ring_pucker._kabsch_max_rmsd` selbst.

DIESES SKRIPT MISST NUR.  Es baut nichts, es schreibt nicht ins Archiv, es startet
keinen Bau- und keinen Augenlauf.  Kein Produktionscode wird veraendert.

    /opt/delfin311/bin/python harness/pucker_defekt_xrd_reichweite.py \
        <archiv> --pool results/pool_6000.txt --sample 500 --seed 11 --procs 8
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


import argparse
import json
import os
import random
import signal
import sys
from collections import Counter
from pathlib import Path

_DEV = _paper_path("DELFIN_dev")
sys.path.insert(0, _DEV)

import numpy as np                                                # noqa: E402

from delfin.manta import decompose as DEC                         # noqa: E402
from delfin.manta import converter_backend as CB                  # noqa: E402
from delfin.manta import _ring_pucker as RP                       # noqa: E402
from delfin import smiles_converter as SC                         # noqa: E402
from delfin.cli_manta import _CHAMPION_FLAGS                      # noqa: E402

# ⚠ DELFIN_dev MUSS DER GELADENE STAND SEIN.  Mehrere Augendetektoren schieben den
#   oeffentlichen Baum an den Anfang des Suchpfads; sonst misst man den falschen
#   Stand (Vorfall 23.08.).
for _mod in (DEC, CB, RP, SC):
    if not os.path.abspath(_mod.__file__).startswith(_DEV + os.sep):
        raise SystemExit(f"ABBRUCH: {_mod.__name__} kam aus {_mod.__file__}")

_HIER = Path(__file__).resolve().parent
sys.path.insert(0, str(_HIER))
sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))

from find_triangle_h import parse_multiframe_xyz                  # noqa: E402
from find_isomer_dedup import _heavy_coords                       # noqa: E402
# Per-System-Deckel: EIN pathologisches System mahlt sonst einen Arbeiter, waehrend
# alle anderen leerlaufen.  Der Mechanismus steht schon in der Schwestermessung
# derselben Familie -- importiert statt zum dritten Mal abgeschrieben.
from pucker_allpaths_reichweite import _Hang, _reach_alarm        # noqa: E402

try:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception as exc:                                          # pragma: no cover
    raise SystemExit(f"ABBRUCH: RDKit fehlt ({exc})")

BUDGET = 48          # der Wert, den `_append_ffree_ring_puckers` selbst uebergibt
ANGLE_SKIP = {0}     # das Metall -- s. converter_backend:458-463
TRENN_SCHWELLEN = (0.15, 0.25, 0.30, 0.50)

_PUCKER_ENV = ("DELFIN_FFFREE_PUCKER_DEFEKT", "DELFIN_FFFREE_PUCKER_XRD",
               "DELFIN_FFFREE_PUCKER_XRDTOL", "DELFIN_FFFREE_PUCKER_SPACE",
               "DELFIN_FFFREE_PUCKER_FULL", "DELFIN_FFFREE_PUCKER_PLANAR",
               "DELFIN_FFFREE_PUCKER_CPDEDUP", "DELFIN_FFFREE_PUCKER_TRACE",
               "DELFIN_FFFREE_PUCKER_ALLPATHS", "DELFIN_FFFREE_PUCKER_MC",
               "DELFIN_FFFREE_PUCKER_TFD_LOCAL", "DELFIN_FFFREE_PUCKER_TFD_LOCAL_KOMBI")


def _champion_env() -> None:
    """Genau die Umgebung des Archivlaufs: `cli_manta._apply_config('champion')`.

    ⚠ DIE PUCKER-UNTERSCHALTER WERDEN DANACH EXPLIZIT GELOESCHT.  Keiner von ihnen
      steht in `_CHAMPION_FLAGS`; stuende einer aus der aufrufenden Shell in der
      Umgebung, waere er in ALLEN DREI Laeufen gesetzt und damit eine KONSTANTE --
      genau der Fehler vom 12.08. ("ein Schalter in BEIDEN Armen ist eine
      Konstante")."""
    for f in _CHAMPION_FLAGS:
        os.environ["DELFIN_FFFREE_" + f] = "1"
    for k in _PUCKER_ENV:
        os.environ.pop(k, None)


def _zerlege_mit_grund(smi: str, rc: str):
    """(d, grund).  ``d is None`` bekommt einen NAMEN statt eines Schweigens.

    ⚠ "DECOMPOSE_NONE" IST KEINE URSACHE, SONDERN ZEHN AUSGAENGE UNTER EINEM NAMEN --
      das steht woertlich im Docstring von `decompose._bail`, und genau daran ist der
      Zensus vom 01.08. gescheitert (580 Systeme, zehn moegliche Gruende, keine
      Unterscheidung).  `_bail` schreibt den Grund bereits; er muss nur eingeschaltet
      und gelesen werden.  Der Trace wird NUR um `decompose` herum gesetzt und danach
      wieder entfernt, damit er in den drei Messlaeufen nichts anfassen kann.
    """
    spur = Path(os.environ.get("PUCKER_REACH_SPUR", "")
                or f"/tmp/pucker_reach_spur_{os.getpid()}.log")
    try:
        spur.write_text("")
    except Exception:
        pass
    os.environ["DELFIN_FFFREE_ISO_TRACE"] = str(spur)
    os.environ["DELFIN_FFFREE_TRACE_RID"] = rc
    try:
        d = DEC.decompose(smi)
    finally:
        os.environ.pop("DELFIN_FFFREE_ISO_TRACE", None)
        os.environ.pop("DELFIN_FFFREE_TRACE_RID", None)
    if d is not None:
        return d, ""
    grund = ""
    try:
        for ln in spur.read_text().splitlines():
            if "DECOMPOSE_" in ln:
                grund = ln.split("DECOMPOSE_", 1)[1].split()[0]
    except Exception:
        pass
    return None, (grund or "UNBENANNT")


def _archivframes(pfad: Path):
    """[(etikett, symbole, Nx3)] -- ueber den Leser der Schwestermessungen."""
    aus = []
    try:
        for kopf, atome in parse_multiframe_xyz(pfad):
            sy = [a[0] for a in atome]
            P = np.asarray([(a[1], a[2], a[3]) for a in atome], float)
            aus.append((str(kopf), sy, P))
    except Exception:
        return []
    return aus


def _xyz_text_atome(text: str):
    """Die Atomtupel eines `_conf_to_xyz`-Blocks (Symbol, x, y, z) -- KEIN Kopf."""
    at = []
    for ln in text.splitlines():
        t = ln.split()
        if len(t) >= 4:
            try:
                at.append((t[0], float(t[1]), float(t[2]), float(t[3])))
            except ValueError:
                continue
    return at


# ---------------------------------------------------------------------------
# Die Bauvorlage -- Bloecke gegen die Symbolfolge des Frames kacheln
# ---------------------------------------------------------------------------
def _kachele(frame_syms, bloecke):
    """Reihenfolge der Ligandbloecke, die die Symbolfolge des Frames ERZEUGT.

    ``bloecke`` = [(ligand_index, symbolliste)].  Gesucht ist die Permutation, deren
    Verkettung (nach dem Metall) Zeichen fuer Zeichen ``frame_syms[1:]`` ergibt.

    ⚠ WARUM NICHT `_lig_groups_from_config` WIE IM BAU.  Dessen Reihenfolge kommt aus
      der KONFIGURATION (welche Ecke welchen Arm traegt), und die entsteht erst im
      Isomer-Enumerator.  Sie nachzubauen hiesse, den Bau nachzubauen.  Die
      Symbolfolge des fertigen Frames legt die Reihenfolge aber bereits fest, soweit
      sie ueberhaupt unterscheidbar ist -- und wo zwei Bloecke dieselbe Symbolfolge
      haben, sind sie fuer JEDE Groesse dieser Messung (Ringe, Bindungsideale,
      UFF-Typen) austauschbar, ausser die Molekuele waeren Isomere zueinander.
      Dieser Fall wird als `mehrdeutig` GEZAEHLT statt verschwiegen.
    """
    ziel = list(frame_syms[1:])
    loesung = []
    mehrdeutig = [0]

    def rek(pos, offen, gewaehlt):
        if not offen:
            return pos == len(ziel)
        treffer = []
        for k, li in enumerate(offen):
            b = bloecke[li][1]
            if ziel[pos:pos + len(b)] == b:
                treffer.append((k, li, len(b)))
        if not treffer:
            return False
        if len(treffer) > 1:
            mehrdeutig[0] += 1
        for k, li, nb in treffer:
            rest = offen[:k] + offen[k + 1:]
            gewaehlt.append(li)
            if rek(pos + nb, rest, gewaehlt):
                return True
            gewaehlt.pop()
        return False

    if rek(0, list(range(len(bloecke))), loesung):
        return loesung, mehrdeutig[0]
    return None, mehrdeutig[0]


def _vorlage(d, frame_syms, frame_P):
    """(mol_mit_konformer, frozen, info) oder (None, None, grund)."""
    ligs = d.get("ligands") or []
    if not ligs:
        return None, None, "keine_ligandsaetze"
    if any(lg.get("is_eta") for lg in ligs):
        # eta-Systeme verlassen `_fffree_isomers` VOR dem Chelatzweig (:2562) --
        # der Falter wird dort nie gerufen.
        return None, None, "hapto_kein_falter"
    bloecke = []
    for i, lg in enumerate(ligs):
        try:
            bloecke.append((i, [a.GetSymbol() for a in Chem.AddHs(lg["mol"]).GetAtoms()]))
        except Exception:
            return None, None, "addhs_fehler"
    if not frame_syms or frame_syms[0] != str(d.get("metal") or ""):
        # Der FF-freie Bauer legt das Metall PER KONSTRUKTION auf Index 0; der
        # Legacy-Emitter traegt RDKits eigene Reihenfolge.  Etikettunabhaengiger
        # Diskriminator, s. `pucker_allpaths_reichweite._archiv_klasse`.
        return None, None, "frame_nicht_ffree_metall0"
    ordn, mehrdeutig = _kachele(frame_syms, bloecke)
    if ordn is None:
        return None, None, "kachelung_fehlgeschlagen"

    groups, pos = [], 1
    for li in ordn:
        lg = ligs[li]
        nb = len(bloecke[li][1])
        dons = [int(x) for x in (lg.get("donor_local_idxs")
                                 or [lg.get("donor_local_idx", 0)])]
        groups.append({"mol": lg["mol"], "global_idxs": list(range(pos, pos + nb)),
                       "donor_local": dons})
        pos += nb
    m = CB._config_template_mol(d["metal"], groups, list(frame_syms))
    if m is None:
        return None, None, "vorlage_none"
    try:
        conf = Chem.Conformer(m.GetNumAtoms())
        for i in range(m.GetNumAtoms()):
            conf.SetAtomPosition(i, [float(frame_P[i][0]), float(frame_P[i][1]),
                                     float(frame_P[i][2])])
        m.RemoveAllConformers()
        m.AddConformer(conf, assignId=True)
    except Exception:
        return None, None, "konformer_fehler"
    frozen = {0}
    for g in groups:
        b = g["global_idxs"][0]
        for dl in g["donor_local"]:
            frozen.add(int(b + dl))
    return m, frozen, {"mehrdeutig": mehrdeutig, "n_lig": len(groups)}


# ---------------------------------------------------------------------------
# Die drei Laeufe
# ---------------------------------------------------------------------------
def _ringinfo_sichern(m) -> str:
    """RingInfo initialisieren, falls sie es nicht ist -- SONST MISST MAN NULL.

    ⚠ GEMESSEN, und es war beinahe eine stille Null.  Der Mol des Konverters kommt
      bei Metallkomplexen aus stk (`_prepare_mol_for_embedding`, Strategie 1) und
      traegt KEINE initialisierte RingInfo.  `generate` liest als erstes
      ``mol_with_conf.GetRingInfo().AtomRings()`` -- auf einem solchen Mol ist die
      Liste LEER, und `generate` gibt kommentarlos ``[]`` zurueck.  TMC102663 haette
      damit "kein faltbarer Ring" gemeldet, waehrend im ARCHIV zehn Frames mit dem
      Etikett `pucker r0:6+r1:2` stehen -- also genau das Gegenteil.

      Im Bau ist die RingInfo laengst da, wenn `_emit_ring_puckers_rp` laeuft: der
      Mol ist vorher durch Sanitisierung und Einbettung gegangen.  Diese Messung
      holt genau das nach, mit demselben Doppelgriff, den `_config_template_mol`
      selbst benutzt (`SanitizeMol(catchErrors=True)` + `FastFindRings`).

    Gibt den ZUSTAND zurueck ("schon_da" / "nachgeholt" / "fehlgeschlagen"), damit
    in der Auswertung steht, wie viele Systeme ihn gebraucht haben.
    """
    try:
        m.GetRingInfo().NumRings()
        return "schon_da"
    except Exception:
        pass
    try:
        Chem.SanitizeMol(m, catchErrors=True)
    except Exception:
        pass
    try:
        Chem.FastFindRings(m)
        m.GetRingInfo().NumRings()
        return "nachgeholt"
    except Exception:
        return "fehlgeschlagen"


def _legacy_vorlage(smi: str, frames):
    """(mol_mit_konformer, frozen, info) fuer `_emit_ring_puckers_rp` (:29892).

    Zeile fuer Zeile dessen eigener Anlauf: Konverter-Mol, Konformer aus einem
    GEBAUTEN Frame ueber `_xyz_to_rdkit_conformer` (Symbol je Index, sonst AddHs),
    ``frozen`` = Metalle + ihre Nachbarn, erweitert um die SP3C_TET_SEAT-Regel.

    ⚠ WARUM `frozen` HIER NACHGEBILDET WIRD.  `_emit_ring_puckers_rp` nimmt keinen
      Zaehler an; ohne eigene Nachbildung gaebe es die drei Laeufe nicht.  Die
      Nachbildung wird nicht geglaubt, sondern in `_ein_system` gegen die ECHTE
      Funktion gehalten (`rp_gegenprobe`).
    """
    try:
        mol = SC._prepare_mol_for_embedding(smi)
    except Exception:
        mol = None
    if mol is None:
        return None, None, "legacy_mol_none"
    for kandidat in (mol, None):
        work = kandidat
        if work is None:
            try:
                work = Chem.AddHs(mol)
            except Exception:
                break
        for _lab, syms, P in frames:
            xyz = "\n".join("%-4s %12.6f %12.6f %12.6f" % (s, P[i][0], P[i][1], P[i][2])
                            for i, s in enumerate(syms))
            conf = SC._xyz_to_rdkit_conformer(work, xyz)
            if conf is None:
                continue
            m = Chem.Mol(work)
            m.RemoveAllConformers()
            m.AddConformer(conf, assignId=True)
            frozen = set()
            for a in m.GetAtoms():
                if a.GetSymbol() in SC._METAL_SET:
                    frozen.add(a.GetIdx())
                    for nb in a.GetNeighbors():
                        frozen.add(nb.GetIdx())
            if os.environ.get("DELFIN_FFFREE_SP3C_TET_SEAT", "0") == "1":
                extra = set()
                for fi in list(frozen):
                    fa = m.GetAtomWithIdx(fi)
                    if fa.GetSymbol() != "C" or fa.GetIsAromatic() or fa.IsInRing():
                        continue
                    if not any(nb.GetSymbol() in SC._METAL_SET for nb in fa.GetNeighbors()):
                        continue
                    for nb in fa.GetNeighbors():
                        if nb.GetSymbol() not in SC._METAL_SET and nb.GetAtomicNum() > 1:
                            extra.add(nb.GetIdx())
                frozen |= extra
            return m, frozen, {"basis_etikett": _lab, "n_atome_mol": m.GetNumAtoms(),
                               "ringinfo": _ringinfo_sichern(m)}
    return None, None, "legacy_kein_frame_passt"


def _lauf(m, frozen, defekt: bool, xrd: bool, angle_skip, cpdedup: bool = False):
    """Ein Arm.  `cpdedup` ergaenzt am 27.08. den dritten Schalter derselben Familie.

    WARUM HIER UND NICHT IN EINEM NEUEN SKRIPT.  `DELFIN_FFFREE_PUCKER_CPDEDUP`
    sitzt in DERSELBEN Kandidatenschleife wie DEFEKT und XRD
    (`_ring_pucker.py:1214`, direkt hinter `_relax_hold_pucker`) und wird von
    diesem Skript ohnehin schon geloescht, damit es nicht mitmisst (:186).  Ein
    zweites Messgeruest daneben haette dieselbe Vorlage, dieselbe Kachelung und
    denselben Zaehler noch einmal gebaut -- und zwei Gerueste driften.

    WAS CPDEDUP TUT: es vergleicht das Cremer-Pople-Tripel (Q, theta, phi) eines
    Ringzustands NACH dem Relax gegen die schon behaltenen und verwirft, was
    naeher als CPTOL (15 Grad) und CPQTOL (0,15 A) liegt.
    ⚠️ ES VERGLEICHT NUR ZUSTAENDE DESSELBEN RINGS, mit derselben Atomreihenfolge.
       Die bekannte CP-Falle -- die Phase haengt an der Nummerierung, ein
       Vergleich ZWEIER Ringe braucht Kanonisierung ueber alle 2N Etikettierungen
       -- greift hier also NICHT.  (Eigene Warnung vom 27.08. war zu weit gefasst.)
    ⚠️ Und es misst NACH dem Relax, nicht die Sollwerte: der Relax zieht den
       Startpunkt in die naechste echte Mulde, und deren Lage entscheidet.
    """
    os.environ["DELFIN_FFFREE_PUCKER_DEFEKT"] = "1" if defekt else "0"
    os.environ["DELFIN_FFFREE_PUCKER_XRD"] = "1" if xrd else "0"
    os.environ["DELFIN_FFFREE_PUCKER_XRDTOL"] = "0.15"
    if cpdedup:
        os.environ["DELFIN_FFFREE_PUCKER_CPDEDUP"] = "1"
    else:
        os.environ.pop("DELFIN_FFFREE_PUCKER_CPDEDUP", None)
    z = RP._neuer_zaehler()
    out = RP.generate(m, frozen=set(frozen), budget=BUDGET,
                      angle_skip=(set(angle_skip) if angle_skip else None), _zaehler=z)
    os.environ["DELFIN_FFFREE_PUCKER_DEFEKT"] = "0"
    os.environ["DELFIN_FFFREE_PUCKER_XRD"] = "0"
    os.environ.pop("DELFIN_FFFREE_PUCKER_CPDEDUP", None)
    return z, (out or [])


def _trennschaerfe(P_liste):
    """Paare, die die MAXIMALAUSLENKUNG trennt und die RMSD verschmilzt.

    Genau die Richtung, mit der der Schalter BEGRUENDET wurde -- gemessen an den
    fertigen Frames des Laufs A (Grundzustand eingeschlossen)."""
    n = len(P_liste)
    paare = 0
    trennt = {t: 0 for t in TRENN_SCHWELLEN}
    for i in range(n):
        for j in range(i + 1, n):
            mx, rm = RP._kabsch_max_rmsd(P_liste[i], P_liste[j])
            paare += 1
            for t in TRENN_SCHWELLEN:
                if rm < t <= mx:
                    trennt[t] += 1
    return paare, trennt


def _ein_system(args):
    pfad, smi, timeout, gegenprobe = args
    rc = Path(pfad).stem
    rek = {"rc": rc, "status": "?"}
    signal.signal(signal.SIGALRM, _reach_alarm)
    signal.alarm(int(timeout))
    try:
        fr = _archivframes(Path(pfad))
        if not fr:
            rek["status"] = "archiv_leer"
            return rek
        _lab0, syms, P0 = fr[0]
        rek["n_atome"] = len(syms)
        rek["n_frames"] = len(fr)
        rek["ffree_pucker_im_archiv"] = sum(1 for l, _s, _p in fr if "pucker r" in l)
        if not smi:
            rek["status"] = "pool_fehlt"
            return rek

        # ---- (a) FF-FREIE Aufrufstelle: nur mit Chelat und Metall auf Index 0 ----
        m = frozen = None
        d, grund = _zerlege_mit_grund(smi, rc)
        rek["zerlegung_grund"] = grund
        if d is not None:
            rek["cn"] = d.get("cn")
            rek["metall"] = str(d.get("metal") or "")
            rek["hat_chelat"] = bool(d.get("has_chelate"))
            if d.get("has_chelate"):
                for _lab, fs, fP in fr:
                    m, frozen, info = _vorlage(d, fs, fP)
                    if m is not None:
                        rek["pfad"] = "fffree"
                        rek["mehrdeutige_bloecke"] = info["mehrdeutig"]
                        rek["basis_etikett"] = _lab
                        break
                    rek["vorlage_grund"] = info if isinstance(info, str) else "?"

        # ---- (b) LEGACY-Aufrufstelle, DELFIN_RING_PUCKER Vorgabe 1 ----------------
        if m is None:
            m, frozen, info = _legacy_vorlage(smi, fr)
            if m is None:
                rek["status"] = info if isinstance(info, str) else "vorlage_fehler"
                return rek
            rek["pfad"] = "legacy"
            rek["basis_etikett"] = info["basis_etikett"]
            rek["ringinfo"] = info["ringinfo"]

        angle_skip = ANGLE_SKIP if rek.get("pfad") == "fffree" else None
        syms = [a.GetSymbol() for a in m.GetAtoms()]
        P0 = np.asarray(m.GetConformer().GetPositions(), float)
        try:
            ringe = [set(r) for r in m.GetRingInfo().AtomRings()]
            rek["n_faltbar"] = sum(1 for r in ringe if RP._is_puckerable(m, r))
        except Exception:
            rek["n_faltbar"] = -1
        if not rek["n_faltbar"]:
            rek["status"] = "kein_faltbarer_ring"
            return rek

        zA, oA = _lauf(m, frozen, False, False, angle_skip)
        zB, oB = _lauf(m, frozen, True, False, angle_skip)
        zC, oC = _lauf(m, frozen, False, True, angle_skip)

        # GEGENPROBE auf dem Legacy-Pfad: die ECHTE Funktion gegen den eigenen Lauf A.
        # ⚠ Sie kostet einen VIERTEN vollen `generate`-Lauf.  Darum nicht auf jedem
        #   System, sondern auf einer festen Teilmenge (`--gegenprobe-jedes`) -- eine
        #   Nachbildung muss BELEGT sein, aber nicht 500-mal.
        if rek.get("pfad") == "legacy" and gegenprobe:
            try:
                _res = [("\n".join("%-4s %12.6f %12.6f %12.6f"
                                   % (s, P0[i][0], P0[i][1], P0[i][2])
                                   for i, s in enumerate(syms)), "basis")]
                _n = SC._emit_ring_puckers_rp(Chem.Mol(m), _res, False, 10 ** 6)
                rek["rp_gegenprobe"] = int(_n)
                rek["rp_gegenprobe_ok"] = bool(int(_n) == len(oA))
            except Exception as e:
                rek["rp_gegenprobe"] = -1
                rek["rp_gegenprobe_ok"] = False
                rek["rp_gegenprobe_fehler"] = repr(e)[:120]

        rek["A"] = {k: zA[k] for k in ("ringgroessen", "zustaende_je_ring", "kreuzprodukt",
                                       "gem_max", "aufzaehlung", "gebaut", "relax_fehler",
                                       "kollision", "winkel", "bindung", "tor_ueberlebt",
                                       "tfd_doppelt", "xrd_doppelt", "ausnahme")}
        rek["A"]["konformere"] = len(oA)
        rek["B"] = {k: zB[k] for k in ("zustaende_je_ring", "gebaut", "kollision",
                                       "winkel", "bindung", "tor_ueberlebt",
                                       "tfd_doppelt", "ausnahme")}
        rek["B"]["konformere"] = len(oB)
        rek["C"] = {k: zC[k] for k in ("zustaende_je_ring", "gebaut", "kollision",
                                       "winkel", "tor_ueberlebt", "tfd_doppelt",
                                       "xrd_doppelt", "ausnahme")}
        rek["C"]["konformere"] = len(oC)
        # ---- ARM D: CPDEDUP (27.08.2026) ------------------------------------
        # Dieselbe Kandidatenschleife, dritter Schalter.  Gemessen wird, was am
        # Ende zaehlt: ZUSTAENDE JE RING.  Die gehen POTENZIERT in die
        # Kombinatorik ein (4,3 Ringe je System), ein Zustand weniger je Ring
        # spart also mehr als jede Regel weiter unten.
        zD, oD = _lauf(m, frozen, False, False, angle_skip, cpdedup=True)
        rek["D"] = {k: zD[k] for k in ("zustaende_je_ring", "gebaut", "kollision",
                                       "winkel", "tor_ueberlebt", "tfd_doppelt",
                                       "ausnahme")}
        rek["D"]["konformere"] = len(oD)
        rek["cp_ring_weg"] = int(sum(zA["zustaende_je_ring"])
                                 - sum(zD["zustaende_je_ring"]))
        rek["cp_konf_delta"] = int(len(oD) - len(oA))

        rek["defekt_exklusiv"] = int(zA["tor_ueberlebt"] - zB["tor_ueberlebt"])
        rek["defekt_konf_verlust"] = int(len(oA) - len(oB))
        rek["xrd_ring_weg"] = int(sum(zA["zustaende_je_ring"])
                                  - sum(zC["zustaende_je_ring"]))
        rek["xrd_kombi"] = int(zC["xrd_doppelt"])
        rek["xrd_konf_verlust"] = int(len(oA) - len(oC))
        # Konsistenz: 0 <= defekt_exklusiv <= bindung(B).  Eine Verletzung waere ein
        # Determinismusbefund und kein Nebensatz.
        rek["konsistenz_verletzt"] = bool(rek["defekt_exklusiv"] < 0
                                          or rek["defekt_exklusiv"] > zB["bindung"])

        # viertes Instrument -- die BEGRUENDUNGS-Richtung
        _e0, H0 = _heavy_coords([(s, float(P0[i][0]), float(P0[i][1]), float(P0[i][2]))
                                 for i, s in enumerate(syms)])
        PL = [H0]
        for xyz, _lab in oA:
            _e, H = _heavy_coords(_xyz_text_atome(xyz))
            if H.shape == H0.shape:
                PL.append(H)
        paare, trennt = _trennschaerfe(PL)
        rek["trenn_paare"] = paare
        rek["trennt"] = {str(t): trennt[t] for t in TRENN_SCHWELLEN}
        rek["status"] = "ok"
        return rek
    except _Hang:
        rek["status"] = "zeitueberschreitung"
        return rek
    except Exception as e:
        rek["status"] = "fehler"
        rek["error"] = repr(e)[:200]
        return rek
    finally:
        signal.alarm(0)


def _pool(pfad: Path) -> dict:
    aus = {}
    try:
        for ln in pfad.read_text().splitlines():
            rc, _, smi = ln.partition("|")
            if rc and smi:
                aus[rc.strip()] = smi.strip()
    except Exception:
        pass
    return aus


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archiv")
    ap.add_argument("--pool", default="~/agent_workspace/MANTA2/"
                                      "results/pool_6000.txt")
    ap.add_argument("--sample", type=int, default=500)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--timeout", type=int, default=420)
    ap.add_argument("--nur", default="", help="nur diese Refcodes (Komma) -- Pruefzweck")
    ap.add_argument("--gegenprobe-jedes", type=int, default=10,
                    help="jedes N-te System zusaetzlich gegen die ECHTE Funktion "
                         "`_emit_ring_puckers_rp` halten (0 = nie)")
    ap.add_argument("--output", default="")
    args = ap.parse_args()

    arch = Path(args.archiv)
    dateien = sorted(arch.glob("*.xyz"))
    im_archiv = len(dateien)
    if args.nur:
        _w = {s.strip() for s in args.nur.split(",") if s.strip()}
        dateien = [p for p in dateien if p.stem in _w]
    elif args.sample and args.sample < im_archiv:
        # IDENTISCHE Ziehung wie faltung_dedup_schwelle / faltung_fp_rettung(_mc):
        # sortierte Dateiliste, random.Random(seed).sample, danach wieder sortiert.
        dateien = random.Random(args.seed).sample(dateien, args.sample)
        dateien.sort()
    pool = _pool(Path(args.pool))
    jobs = [(str(p), pool.get(p.stem, ""), args.timeout,
             bool(args.gegenprobe_jedes) and (i % args.gegenprobe_jedes == 0))
            for i, p in enumerate(dateien)]

    _champion_env()
    if args.procs > 1:
        from multiprocessing import Pool
        with Pool(args.procs, initializer=_champion_env) as pl:
            recs = pl.map(_ein_system, jobs, chunksize=1)
    else:
        recs = [_ein_system(j) for j in jobs]

    status = Counter(r.get("status") for r in recs)
    ok = [r for r in recs if r.get("status") == "ok"]
    gezogen = len(dateien)

    def _n(pred, menge=ok):
        return sum(1 for r in menge if pred(r))

    def _hoch(k):
        """N von 6000 -- HOCHRECHNUNG aus der Stichprobe, Nenner immer daneben."""
        return round(6000.0 * k / gezogen, 1) if gezogen else None

    def _summe(feld, unter=None, menge=ok):
        return int(sum((r[unter][feld] if unter else r[feld]) for r in menge))

    sys_defekt = _n(lambda r: r["defekt_exklusiv"] > 0)
    sys_defekt_konf = _n(lambda r: r["defekt_konf_verlust"] != 0)
    sys_bindung_roh = _n(lambda r: r["B"]["bindung"] > 0)
    sys_koll = _n(lambda r: r["A"]["kollision"] > 0)
    sys_wink = _n(lambda r: r["A"]["winkel"] > 0)
    sys_xrd = _n(lambda r: r["xrd_ring_weg"] > 0 or r["xrd_kombi"] > 0)
    sys_xrd_konf = _n(lambda r: r["xrd_konf_verlust"] != 0)
    sys_trennt = {str(t): _n(lambda r, t=t: r["trennt"][str(t)] > 0)
                  for t in TRENN_SCHWELLEN}

    zus = {
        "archiv": str(arch),
        "pool": args.pool,
        "dateien_im_archiv": im_archiv,
        "dateien_gezogen": gezogen,
        "seed": args.seed,
        "budget": BUDGET,
        "champion_flags": len(_CHAMPION_FLAGS),
        "status": dict(status),
        "systeme_ok": len(ok),
        "systeme_nach_aufrufstelle": dict(Counter(r.get("pfad") for r in ok)),
        "systeme_mit_kandidaten": _n(lambda r: r["A"]["gebaut"] > 0),
        "systeme_mit_konformer_A": _n(lambda r: r["A"]["konformere"] > 0),
        "ringinfo_zustand": dict(Counter(r.get("ringinfo") for r in ok)),
        "GEGENPROBE_ARCHIV": {
            "was": ("ZWEITES, UNABHAENGIGES INSTRUMENT: das Archiv selbst.  Ein "
                    "System mit Frames vom Etikett 'pucker r...' hat den Falter im "
                    "Bau nachweislich durchlaufen.  Rekonstruiert die Messung dort "
                    "NULL Konformere, ist die Vorlage falsch und nicht die Reichweite."),
            "systeme_mit_pucker_r_im_archiv": sum(
                1 for r in recs if r.get("ffree_pucker_im_archiv", 0) > 0),
            "davon_ok_gemessen": _n(lambda r: r.get("ffree_pucker_im_archiv", 0) > 0),
            "davon_ok_und_null_konformere": _n(
                lambda r: r.get("ffree_pucker_im_archiv", 0) > 0
                and r["A"]["konformere"] == 0),
            "systeme_ohne_pucker_r_im_archiv_aber_konformere_rekonstruiert": _n(
                lambda r: r.get("ffree_pucker_im_archiv", 0) == 0
                and r["A"]["konformere"] > 0),
        },
        "GEGENPROBE_legacy": {
            "was": ("`smiles_converter._emit_ring_puckers_rp` (die ECHTE Funktion) "
                    "gegen den eigenen Lauf A -- Framezahl muss uebereinstimmen, "
                    "sonst ist die Nachbildung von `frozen` falsch"),
            "geprueft": _n(lambda r: "rp_gegenprobe" in r),
            "stimmt": _n(lambda r: r.get("rp_gegenprobe_ok") is True),
            "weicht_ab": _n(lambda r: r.get("rp_gegenprobe_ok") is False),
        },
        "HOCHRECHNUNG": {
            "was": ("Nenner der Hochrechnung ist die STICHPROBE (%d gezogene "
                    "Archivdateien).  Das Archiv hat %d Systeme; der Pool 6000 -- "
                    "die fehlenden %d haben nichts gebaut und koennen keine "
                    "Reichweite tragen, die Hochrechnung auf 6000 ist damit eher "
                    "zu gross als zu klein." % (gezogen, im_archiv, 6000 - im_archiv)),
            "faktor_auf_6000": round(6000.0 / gezogen, 3) if gezogen else None,
            "faktor_auf_archiv": round(im_archiv / gezogen, 3) if gezogen else None,
        },
        "DEFEKT": {
            "was": ("Systeme, auf denen mindestens EIN Faltungskandidat einen NEU "
                    "eingebrachten Bindungsdefekt traegt UND heute durch Kollisions- "
                    "und Winkeltor kommt: tor_ueberlebt(A) - tor_ueberlebt(B) > 0"),
            "systeme_in_stichprobe": sys_defekt,
            "von_6000_hochgerechnet": _hoch(sys_defekt),
            "systeme_mit_geaenderter_konformerzahl": sys_defekt_konf,
            "von_6000_hochgerechnet_konformerzahl": _hoch(sys_defekt_konf),
            "systeme_mit_bindung_ROH_inkl_ohnehin_verworfener": sys_bindung_roh,
            "kandidaten_exklusiv_gesamt": _summe("defekt_exklusiv"),
            "kandidaten_bindung_roh_gesamt": _summe("bindung", "B"),
            "konsistenz_verletzt_systeme": _n(lambda r: r["konsistenz_verletzt"]),
            "AUFSCHLUESSELUNG_DER_TORE": {
                "nenner_kombinationen_gebaut": _summe("gebaut", "A"),
                "kollision": _summe("kollision", "A"),
                "winkel": _summe("winkel", "A"),
                "bindung": _summe("bindung", "B"),
                "tor_ueberlebt": _summe("tor_ueberlebt", "A"),
                "systeme_mit_kollision": sys_koll,
                "systeme_mit_winkel": sys_wink,
                "systeme_mit_bindung": sys_bindung_roh,
            },
        },
        "XRD": {
            "was": ("Systeme, auf denen die Maximalauslenkung mindestens EINEN "
                    "Faltungszustand zusaetzlich VERWIRFT -- so ist der Schalter "
                    "verdrahtet (Toetungstor vor TFD, je Ring UND je Kombination)"),
            "systeme_in_stichprobe": sys_xrd,
            "von_6000_hochgerechnet": _hoch(sys_xrd),
            "systeme_mit_geaenderter_konformerzahl": sys_xrd_konf,
            "von_6000_hochgerechnet_konformerzahl": _hoch(sys_xrd_konf),
            "ringzustaende_weg_gesamt": _summe("xrd_ring_weg"),
            "kombinationen_weg_gesamt": _summe("xrd_kombi"),
            "ringzustaende_A_gesamt": int(sum(sum(r["A"]["zustaende_je_ring"]) for r in ok)),
            "TRENNSCHAERFE_die_BEGRUENDUNGSRICHTUNG": {
                "was": ("Paare fertiger Frames (Lauf A, Grundzustand eingeschlossen), "
                        "bei denen rmsd < t <= groesste Auslenkung -- also solche, die "
                        "eine RMSD-Entdopplung bei Schwelle t verschmelzen wuerde und "
                        "das Maximum trennt"),
                "nenner_paare": _summe("trenn_paare"),
                "paare_getrennt": {str(t): int(sum(r["trennt"][str(t)] for r in ok))
                                   for t in TRENN_SCHWELLEN},
                "systeme_mit_mindestens_einem": sys_trennt,
                "von_6000_hochgerechnet": {k: _hoch(v) for k, v in sys_trennt.items()},
            },
        },
        "JE_AUFRUFSTELLE": {
            p: {
                "systeme": _n(lambda r, p=p: r.get("pfad") == p),
                "kombinationen_gebaut": int(sum(r["A"]["gebaut"] for r in ok
                                                if r.get("pfad") == p)),
                "kollision": int(sum(r["A"]["kollision"] for r in ok
                                     if r.get("pfad") == p)),
                "winkel": int(sum(r["A"]["winkel"] for r in ok if r.get("pfad") == p)),
                "bindung": int(sum(r["B"]["bindung"] for r in ok if r.get("pfad") == p)),
                "tor_ueberlebt": int(sum(r["A"]["tor_ueberlebt"] for r in ok
                                         if r.get("pfad") == p)),
                "systeme_defekt_exklusiv": _n(lambda r, p=p: r.get("pfad") == p
                                              and r["defekt_exklusiv"] > 0),
                "systeme_xrd": _n(lambda r, p=p: r.get("pfad") == p
                                  and (r["xrd_ring_weg"] > 0 or r["xrd_kombi"] > 0)),
            } for p in sorted({r.get("pfad") for r in ok} - {None})
        },
    }
    print(json.dumps(zus, indent=2, ensure_ascii=False))
    if args.output:
        Path(args.output).write_text(json.dumps(
            {"zusammenfassung": zus, "records": recs}, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
