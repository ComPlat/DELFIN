#!/usr/bin/env python3
"""faltung_warum_kein_ffree.py -- WARUM baut der FF-freie Pfad diese Systeme nicht?

ANSCHLUSS an `faltung_pfadanteil_ffree_gegen_legacy.py`.  Dort ist gemessen: die
Faltungsframes des LEGACY-Emitters (`_emit_ring_puckers_rp`) und die des FF-FREIEN
(`_append_ffree_ring_puckers`) sitzen auf DISJUNKTEN Systemmengen -- Schnittmenge 0.
Der Grund steht im Code: `smiles_converter.py:32855  return _ff, None` schliesst den
gesamten Legacy-Rumpf kurz, und `_emit_ring_puckers_rp` steht 1813 Zeilen SPAETER
(:34668).  Ein FF-frei gebautes System kann den Legacy-Falter nie erreichen.

Damit ist die Legacy-Faltung kein ZUSAETZLICHER Pfad, sondern der Pfad der Systeme,
die der FF-freie Bauer ABGELEHNT hat.  Dieses Werkzeug zaehlt, WORAN.

VERFAHREN -- die erste Weiche wird mit dem ECHTEN `decompose` gemessen, nicht geraten.
`_fffree_isomers` faellt in dieser Reihenfolge aus:

    decompose(smiles) is None                 -> Zerlegung unmoeglich (Mehrmetall, kein
                                                 expliziter M-D-Graph, ...)
    _GEOM_TO_POLYA[geometry] fehlt / kein     -> Geometrie ausserhalb des Polya-Satzes
      Eintrag in polya_isomer_count._GROUPS
    sonst                                     -> der Bauer WIRD betreten; eine Ablehnung
                                                 faellt dann erst am Selbstgate
                                                 (`_scope_no`, 16 Stellen), und die ist
                                                 ohne DELFIN_FFFREE_TRACE nicht
                                                 rekonstruierbar.

Die Klassifikation selbst wird NICHT neu geschrieben, sondern aus
`pucker_allpaths_reichweite.py` importiert (`_job`) -- dasselbe Instrument, das die
ALLPATHS-Reichweite gemessen hat.

NUR LESEN.  Kein Bau, kein Auge.

    /opt/delfin311/bin/python harness/faltung_warum_kein_ffree.py [LISTEN] [POOL]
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

_HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HIER)
os.environ.setdefault("PUCKER_REACH_ARCHIV",
                      _paper_path("MANTA2/results/archive_gkfam6kb_on", workspace=True))

# ===== DIE UMGEBUNG DES LAUFS, VOR JEDEM delfin-IMPORT ============================
# ⚠ ERSTER ENTWURF MASS OHNE SIE UND WAR FALSCH.  `decompose.py` liest 19
# DELFIN_FFFREE_*-Schalter (KAPPA4, METALLOID_DONOR, NHC_CARBENE, RIGID_HAPTO,
# HAPTO_HALFSANDWICH_GATE, JOINT_DECLASH, ...), und mehrere davon WEITEN den
# Geltungsbereich.  Ohne sie meldete die Positivkontrolle -- 76 Systeme, die FF-frei
# NACHWEISLICH gebaut haben -- 22-mal "Zerlegung unmoeglich": 28,9 % Falschnegative.
# Die Flaggenliste kommt aus der AXIS-DATEI DES LAUFS, nicht aus dem Gedaechtnis.
_AXIS = os.environ.get(
    "WARUM_AXIS",
    _paper_path("MANTA2/results/axis_gkfam6kb_on.json", workspace=True))
try:
    import json as _json
    _ax = _json.load(open(_AXIS))
    for _f in list(_ax.get("config_flags") or []) + list(_ax.get("on") or []):
        os.environ[_f] = "1"
    os.environ["DELFIN_FFFREE_BUILDER"] = "1"     # cli_manta._apply_construction_env
    os.environ["DELFIN_FRAME_RANK_FIX"] = "1"
    os.environ["DELFIN_CHIRAL_ENUM"] = "1"
    print(f"[umgebung] {len(_ax.get('config_flags') or [])} Champion-Flaggen + "
          f"{len(_ax.get('on') or [])} Arm-Flaggen aus {os.path.basename(_AXIS)} gesetzt")
except Exception as _e:                            # pragma: no cover
    raise SystemExit(f"ABBRUCH: Axis-Datei nicht lesbar ({_e}) -- ohne die Laufumgebung "
                     f"misst decompose einen ANDEREN Geltungsbereich.")

from pucker_allpaths_reichweite import _job          # noqa: E402  (bewusster Import)

LISTEN = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    _HIER, "_faltung_pfadanteil_listen.txt")
POOL = sys.argv[2] if len(sys.argv) > 2 else (
    _paper_path("MANTA2/results/pool_6000.txt", workspace=True))
STICHPROBE = int(os.environ.get("WARUM_STICHPROBE", "600"))
PROCS = int(os.environ.get("WARUM_PROCS", "12"))


def _listen_lesen(pfad):
    gruppen, akt = {}, None
    for ln in open(pfad):
        ln = ln.strip()
        if not ln:
            continue
        if ln.startswith("#"):
            akt = ln[1:].split()[0]
            gruppen[akt] = []
        elif akt:
            gruppen[akt].append(ln)
    return gruppen


_SPUR_VZ = os.environ.get("WARUM_SPUR_VERZ", "/tmp/warum_ffree_spur")


def _tally(name, rcs, smi_von, tag=""):
    """Klassifikation + -- zweite Ebene -- WELCHER Ausgang von decompose zugeschlagen hat.

    `_bail` benennt zehn verschiedene Ausgaenge, meldet aber nur, wenn
    DELFIN_FFFREE_ISO_TRACE auf eine DATEI zeigt (converter_backend.py:1606, der Fehler
    vom 09.08.: nach stderr geschrieben und damit nie gelesen).  Genau dafuer wird er
    hier gesetzt -- je Gruppe eine eigene Datei, damit die Verteilungen nicht
    ineinanderlaufen.  Die Umgebung wird VOR dem Pool gesetzt, also erbt sie jeder
    Arbeiter beim fork.
    """
    zeilen = [f"{rc}|{smi_von[rc]}" for rc in rcs if rc in smi_von]
    fehlt = len(rcs) - len(zeilen)
    os.makedirs(_SPUR_VZ, exist_ok=True)
    spur = os.path.join(_SPUR_VZ, f"spur_{tag or 'x'}.txt")
    try:
        os.remove(spur)
    except OSError:
        pass
    os.environ["DELFIN_FFFREE_ISO_TRACE"] = spur
    from multiprocessing import Pool as _MP
    c = Counter()
    with _MP(processes=PROCS) as p:
        for rc, tup in p.imap_unordered(_job, zeilen, chunksize=1):
            c[tup[0]] += 1
    os.environ["DELFIN_FFFREE_ISO_TRACE"] = "0"
    n = sum(c.values())
    print(f"\n--- {name}:  NENNER = {n} Systeme"
          + (f"  (+{fehlt} nicht im Pool)" if fehlt else "") + " ---")
    for k, v in c.most_common():
        print(f"    {k:<28} {v:>6}   ({100.0*v/max(1,n):5.1f} %)")
    try:
        gruende = Counter(ln.split()[1] for ln in open(spur)
                          if ln.startswith("[FFREE_SCOPE] DECOMPOSE_"))
    except Exception:
        gruende = Counter()
    if gruende:
        gn = sum(gruende.values())
        print(f"    -- welcher Ausgang von decompose? (Nenner {gn} Meldungen auf"
              f" {c.get('legacy_zerlegung_none', 0)} abgelehnte Systeme) --")
        for k, v in gruende.most_common():
            print(f"       {k:<32} {v:>6}   ({100.0*v/max(1,gn):5.1f} %)")
    return c


def main() -> int:
    smi_von = {}
    for ln in open(POOL):
        ln = ln.strip()
        if ln and "|" in ln:
            rc, _, smi = ln.partition("|")
            smi_von[rc] = smi
    g = _listen_lesen(LISTEN)
    print(f"POOL {POOL}: {len(smi_von)} Systeme")
    print("Gruppen aus", LISTEN, ":", {k: len(v) for k, v in g.items()})
    print("\nKLASSE = erste Weiche in _fffree_isomers, mit dem ECHTEN decompose gemessen.")
    print("  'chelat'/'hapto'/'monodentat' heisst: der Bauer WIRD betreten -- eine")
    print("  Ablehnung faellt dort erst am Selbstgate und ist hier NICHT sichtbar.")

    _tally("B  Legacy-Faltung (_emit_ring_puckers_rp)", g.get("B_legacy_pucker_r", []),
           smi_von, "B")
    _tally("A  FF-freie Faltung (Kontrolle, muss FF-frei-faehig sein)",
           g.get("A_ffree_pucker_r", []), smi_von, "A")
    _tally("D  alte Legacy-Falter (pucker-<n>/global)", g.get("D_legacy_alt", []),
           smi_von, "D")

    lg = g.get("bauer_LEGACY", [])
    if lg:
        if len(lg) > STICHPROBE:
            schritt = len(lg) / float(STICHPROBE)
            probe = [lg[int(i * schritt)] for i in range(STICHPROBE)]
            print(f"\n[stichprobe] {STICHPROBE} von {len(lg)} Legacy-Systemen GLEICHVERTEILT")
        else:
            probe = lg
        _tally("ALLE Legacy-gebauten Systeme (Stichprobe)", probe, smi_von, "LG")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
