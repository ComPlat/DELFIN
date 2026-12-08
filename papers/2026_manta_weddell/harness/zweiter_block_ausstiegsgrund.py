#!/usr/bin/env python3
"""zweiter_block_ausstiegsgrund.py -- WORAN gibt der FF-freie Bauer auf den 1243 auf?

FRAGE (27.08.2026).  2890 der 6000 Systeme zerlegt `decompose`, aber nur 1616 bauen
FF-frei; 1243 (43,48 % von 2859 mit Archivdatei) fallen trotzdem auf Legacy zurueck.
Zwei Kandidaten standen im Raum -- der Polya-Satz (die Aufzaehlung) und das Selbstgate
(`_build_is_clean`).  Beide werden hier GEGENEINANDER gemessen, an EINEM Nenner.

VERFAHREN.  `_fffree_isomers` benennt jeden seiner Ausstiege schon selbst: 16 Aufrufe von
`_scope_no` (Systemausstieg) und `_iso_trace` (ENUMERATED / BUILD_NONE / SELFGATE /
GATE_<grund> je Config).  Beide werden NUR IM MESSPROZESS monkeygepatcht -- die
Spurdatei DELFIN_FFFREE_ISO_TRACE traegt keine Systemzuordnung und interleavt unter
multiprocessing, deshalb prozesslokale Listen wie in `kappe_reichweite_je_schalter.py`.

Der Bauer wird mit GENAU der Champion-Umgebung des Archivs gerufen (Flaggen aus
results/axis_gkfam6kb_on.json, nie aus dem Kopf: decompose liest 19 DELFIN_FFFREE_*-
Schalter, mehrere WEITEN den Geltungsbereich; ohne sie 22 von 76 Falschnegativen am 26.08.)
und mit union=False, denn DELFIN_FFFREE_UNION steht in der Achsendatei NICHT.

NUR MESSEN.  Kein loop.py, kein Auge, keine Archivschreibung.

    /opt/delfin311/bin/python harness/zweiter_block_ausstiegsgrund.py \
        [--liste NAME] [--max N] [--procs N] [--timeout S] [--aus DATEI]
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


import json
import os
import signal
import sys
import time
from collections import Counter

_DEV = _paper_path("DELFIN_dev")
_WS = _paper_path("MANTA2", workspace=True)

AXIS = os.environ.get("ZB_AXIS", os.path.join(_WS, "results/axis_gkfam6kb_on.json"))
LISTEN = os.path.join(_WS, "harness/_zweiter_block_listen.txt")

_LISTE = "ZWEITER_BLOCK_zerlegbar_aber_legacy"
_MAX = None
_PROCS = 10
_TIMEOUT = 300
_DEADLINE = 3600          # globale Frist, siehe Begruendung an der Sammelschleife
_AUS = os.path.join(_WS, "results/zweiter_block_ausstiegsgrund.json")
_PLUS = []                # zusaetzlich zu setzende Schalter (Gegenprobe eines Hebels)
for _i, _a in enumerate(sys.argv):
    if _a == "--liste":
        _LISTE = sys.argv[_i + 1]
    elif _a == "--max":
        _MAX = int(sys.argv[_i + 1])
    elif _a == "--procs":
        _PROCS = int(sys.argv[_i + 1])
    elif _a == "--timeout":
        _TIMEOUT = int(sys.argv[_i + 1])
    elif _a == "--plus":
        _PLUS = [x for x in sys.argv[_i + 1].split(",") if x]
    elif _a == "--deadline":
        _DEADLINE = int(sys.argv[_i + 1])
    elif _a == "--aus":
        _AUS = sys.argv[_i + 1]


# ===== 1. DIE UMGEBUNG DES LAUFS, VOR JEDEM delfin-IMPORT =========================
def _umgebung():
    ax = json.load(open(AXIS))
    flaggen = list(ax.get("config_flags") or []) + list(ax.get("on") or [])
    behalten = {"DELFIN_FFFREE_BUILDER", "DELFIN_FRAME_RANK_FIX", "DELFIN_CHIRAL_ENUM",
                "DELFIN_FFFREE_ISO_TRACE", "DELFIN_SRC"}
    # Schalter, die NICHT im Champion stehen, explizit loeschen: stuende einer aus der
    # Shell in der Umgebung, waere die Messung ein anderer Geltungsbereich (12.08.).
    for k in list(os.environ):
        if k.startswith("DELFIN_") and k not in flaggen and k not in behalten:
            os.environ.pop(k, None)
    for f in flaggen:
        os.environ[f] = "1"
    os.environ["DELFIN_FFFREE_BUILDER"] = "1"
    os.environ["DELFIN_FRAME_RANK_FIX"] = "1"
    os.environ["DELFIN_CHIRAL_ENUM"] = "1"
    os.environ["DELFIN_FFFREE_ISO_TRACE"] = "0"       # wir patchen, wir schreiben nicht
    # --plus: EIN Hebel zusaetzlich, damit seine Reichweite gegen denselben Nenner
    # gemessen wird statt gegen einen zweiten Lauf mit anderer Population.
    for f in _PLUS:
        os.environ[f] = "1"
    return ax, flaggen + list(_PLUS)


_AX, _FLAGGEN = _umgebung()

sys.path.insert(0, _DEV)
from delfin.manta import decompose as DEC                        # noqa: E402
from delfin.manta import converter_backend as CB                 # noqa: E402
from delfin.manta import polya_isomer_count as PIC               # noqa: E402
from delfin import smiles_converter as SC                        # noqa: E402,F401

if not os.path.abspath(CB.__file__).startswith(_DEV + os.sep):
    raise SystemExit(f"ABBRUCH: converter_backend kam aus {CB.__file__}")

try:
    from rdkit import RDLogger
    from rdkit import Chem
    RDLogger.DisableLog("rdApp.*")
except Exception as exc:                                         # pragma: no cover
    raise SystemExit(f"ABBRUCH: RDKit fehlt ({exc})")


# ===== 2. die Ausstiege abfangen (nur im Messprozess) =============================
_SCOPE = []          # [(grund, detail), ...]  -- Systemausstieg
_ISO = []            # [(grund, k, geom), ...] -- je Config / je Gate


def _scope_spion(reason, detail=""):
    _SCOPE.append((reason, detail))
    return None


def _iso_spion(reason, k, geom_tag):
    _ISO.append((reason, k, geom_tag))


CB._scope_no = _scope_spion
CB._iso_trace = _iso_spion


class _Hang(Exception):
    pass


def _zb_alarm(_s, _f):
    raise _Hang()


def _zweig(d):
    """Die freie Vorklassifikation: welcher ZWEIG von _fffree_isomers ist zustaendig."""
    if d is None:
        return "DECOMPOSE_NONE", None
    dents = [int(lg.get("denticity") or 1) for lg in d["ligands"]]
    md = max(dents or [1])
    if d.get("has_eta"):
        return "HAPTO", md
    if d.get("has_chelate"):
        return ("KAPPA4" if md >= 4 else "CHELAT"), md
    return "MONODENTAT", md


def _eine(z):
    rc, _, smi = z.partition("\t")
    smi = smi.strip()
    t0 = time.time()
    del _SCOPE[:]
    del _ISO[:]
    out = {"rc": rc}

    # --- (a) die FREIE Vorklassifikation + der Polya-Test ohne jede Geometrie ------
    signal.signal(signal.SIGALRM, _zb_alarm)
    signal.alarm(_TIMEOUT)
    try:
        d = DEC.decompose(smi)
    except _Hang:
        out.update(klasse="ZEITUEBERSCHREITUNG_DECOMPOSE", grund="TIMEOUT", n=0,
                   t=round(time.time() - t0, 1))
        return out
    except Exception as e:
        out.update(klasse="DECOMPOSE_EXC", grund=type(e).__name__, n=0,
                   t=round(time.time() - t0, 1))
        return out
    finally:
        signal.alarm(0)

    kl, maxdent = _zweig(d)
    out["klasse"] = kl
    out["maxdent"] = maxdent
    if d is not None:
        out["cn"] = d.get("cn")
        out["geom"] = d.get("geometry")
        out["nlig"] = len(d["ligands"])

    # der Polya-Test: enumerate_chelate_configs / enumerate_isomers ist reine
    # Kombinatorik, kostet keine Geometrie -- also getrennt gemessen.
    out["nconfigs"] = None
    out["polya_grund"] = ""
    if d is not None:
        gk = CB._GEOM_TO_POLYA.get(d["geometry"])
        out["geom_key"] = gk
        if gk is None or gk not in PIC._GROUPS:
            out["polya_grund"] = "GEOM_NOT_IN_POLYA"
        elif kl in ("CHELAT", "KAPPA4"):
            try:
                specs = [{"type": Chem.MolToSmiles(lg["mol"]),
                          "denticity": lg["denticity"],
                          "asym": len(set(lg.get("donor_elems", []))) > 1,
                          "rigid_planar": bool(lg.get("rigid_planar"))}
                         for lg in d["ligands"]]
                cfg = PIC.enumerate_chelate_configs(gk, specs)
                out["nconfigs"] = len(cfg or [])
                if not cfg:
                    out["polya_grund"] = "ENUM_LEER"
            except Exception as e:
                out["nconfigs"] = -1
                out["polya_grund"] = "ENUM_EXC:" + type(e).__name__
        elif kl == "MONODENTAT":
            try:
                lab = [Chem.MolToSmiles(lg["mol"]) for lg in d["ligands"]]
                cfg = PIC.enumerate_isomers(gk, dict(Counter(lab)))
                out["nconfigs"] = len(cfg or [])
                if not cfg:
                    out["polya_grund"] = "ENUM_LEER"
            except Exception as e:
                out["nconfigs"] = -1
                out["polya_grund"] = "ENUM_EXC:" + type(e).__name__

    # --- (b) der echte Bauer, mit abgefangenen Ausstiegen -------------------------
    del _SCOPE[:]
    del _ISO[:]
    signal.signal(signal.SIGALRM, _zb_alarm)
    signal.alarm(_TIMEOUT)
    try:
        res = CB._fffree_isomers(smi, max_isomers=100000, union=False)
        out["n"] = len(res or [])
    except _Hang:
        out["n"] = -1
        out["bau_exc"] = "TIMEOUT"
    except Exception as e:
        out["n"] = -1
        out["bau_exc"] = type(e).__name__ + ":" + str(e)[:60]
    finally:
        signal.alarm(0)

    out["scope"] = [list(x) for x in _SCOPE]
    out["grund"] = (_SCOPE[-1][0] if _SCOPE else
                    ("OK" if out.get("n") else "STILL_NONE"))
    out["detail"] = (_SCOPE[-1][1] if _SCOPE else "")
    out["iso"] = dict(Counter(r for r, _k, _g in _ISO))
    out["t"] = round(time.time() - t0, 1)
    return out


def _lies_liste(name):
    zeilen, an = [], False
    for ln in open(LISTEN):
        if ln.startswith("# "):
            an = ln[2:].split()[0] == name
            continue
        if an and ln.strip():
            zeilen.append(ln.rstrip("\n"))
    return zeilen


def main() -> int:
    zeilen = _lies_liste(_LISTE)
    if _MAX:
        zeilen = zeilen[:_MAX]
    print(f"[umgebung] {len(_FLAGGEN)} Flaggen aus {os.path.basename(AXIS)}")
    print(f"[liste]    {_LISTE}  n={len(zeilen)}  procs={_PROCS}  timeout={_TIMEOUT}s")
    sys.stdout.flush()

    # ⚠ WARUM NICHT `ex.map`.  Der erste Lauf am 27.08. blieb bei 1000/1243 stehen: elf
    # Arbeiter waren fertig und leer, EINER lief seit ueber 600 s -- also laenger als beide
    # SIGALRM-Fenster zusammen.  Der Wecker wird an einer C-Ebene (RDKit/numpy) nicht
    # zugestellt, und `ex.map` gibt der REIHE nach heraus, also haelt ein einziges
    # haengendes System die 1242 fertigen Zeilen im Elternprozess fest und die Datei wird
    # nie geschrieben.  Ein Toeten des Arbeiters haette ALLES verloren.
    # Darum: `submit` + `as_completed` mit GLOBALER Frist.  Was bis dahin fertig ist, wird
    # geschrieben; die Haenger erscheinen als eigene Zeile mit Grund und werden im Nenner
    # ausgewiesen, statt die Messung zu verschlucken.
    from concurrent.futures import ProcessPoolExecutor, as_completed, TimeoutError as _TO
    t0 = time.time()
    rows = []
    ex = ProcessPoolExecutor(max_workers=_PROCS)
    futs = {ex.submit(_eine, z): z for z in zeilen}
    fertig = 0
    try:
        for f in as_completed(list(futs), timeout=_DEADLINE):
            try:
                rows.append(f.result(timeout=1))
            except Exception as e:
                rows.append({"rc": futs[f].split("\t")[0], "klasse": "ARBEITERFEHLER",
                             "grund": type(e).__name__, "n": -1, "t": -1.0})
            fertig += 1
            if fertig % 50 == 0 or fertig == len(zeilen):
                print(f"  {fertig}/{len(zeilen)}  {time.time()-t0:.0f}s", flush=True)
    except _TO:
        print(f"  ⚠ GLOBALE FRIST {_DEADLINE}s erreicht bei {fertig}/{len(zeilen)}",
              flush=True)
    offen_rc = [futs[f].split("\t")[0] for f in futs if not f.done()]
    for rc in offen_rc:
        rows.append({"rc": rc, "klasse": "HAENGER", "grund": "HAENGER_UEBER_FRIST",
                     "n": -1, "t": -1.0})
    if offen_rc:
        print(f"  Haenger ({len(offen_rc)}): {offen_rc[:10]}", flush=True)
    for f in futs:
        f.cancel()
    ex.shutdown(wait=False, cancel_futures=True)

    with open(_AUS, "w") as fh:
        json.dump({"liste": _LISTE, "n": len(rows), "axis": AXIS,
                   "timeout": _TIMEOUT, "rows": rows}, fh)
    print(f"\nRoh -> {_AUS}")

    N = len(rows)
    print(f"\n=== AUSSTIEGSGRUND, NENNER = {N} ===")
    for g, k in Counter(r.get("grund") for r in rows).most_common():
        print(f"  {str(g):<26}{k:>7}  ({100.0*k/max(1,N):.2f} %)")
    print(f"\n=== ZWEIG (freie Vorklassifikation), NENNER = {N} ===")
    for g, k in Counter(r.get("klasse") for r in rows).most_common():
        print(f"  {str(g):<26}{k:>7}  ({100.0*k/max(1,N):.2f} %)")
    print(f"\n=== POLYA-VORTEST (Aufzaehlung allein), NENNER = {N} ===")
    for g, k in Counter(r.get("polya_grund") or "-" for r in rows).most_common():
        print(f"  {str(g):<26}{k:>7}  ({100.0*k/max(1,N):.2f} %)")
    print("\n=== ZWEIG x GRUND ===")
    for (a, b), k in Counter((r.get("klasse"), r.get("grund"))
                             for r in rows).most_common(25):
        print(f"  {str(a):<12}{str(b):<26}{k:>7}  ({100.0*k/max(1,N):.2f} %)")
    print("\n=== CONFIG-EBENE (Summe ueber alle Systeme) ===")
    tot = Counter()
    for r in rows:
        tot.update(r.get("iso") or {})
    for g, k in tot.most_common(30):
        print(f"  {g:<26}{k:>9}")
    print(f"\n  Systeme mit ENUMERATED-Zeile: "
          f"{sum(1 for r in rows if (r.get('iso') or {}).get('ENUMERATED'))}")
    print(f"  gebaute Frames gesamt: {sum(max(0, r.get('n') or 0) for r in rows)}")
    zeit = sorted(r.get("t", 0.0) for r in rows)
    print(f"  Laufzeit gesamt {time.time()-t0:.0f}s, median {zeit[len(zeit)//2]:.1f}s, "
          f"max {zeit[-1]:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
