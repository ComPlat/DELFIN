#!/usr/bin/env python
"""MANTA2 CONNECTED LOOP RUNNER — the single entry point for every iteration.

Forces ONE pipeline so we never "break out" into ad-hoc work:
  build (from the pinned anchor) -> ALL metrics (RMSD-vs-CCDC + detector battery
  + round-trip topology) -> gates (vs quick, vs baseline archive; never-worse) ->
  eye-package (emitted frame-0). Builds the candidate config AND quick(UFF) on the
  same pool, scores both vs CCDC truth, and prints a per-pillar verdict.

Usage:
  python loop.py --pool <refcode|smiles file> --label run1 [--config champion]
                 [--on FLAG,FLAG] [--off FLAG] [--baseline <archive_dir>]
                 [--nmax N] [--no-quick] [--no-detectors]

Pillars measured: quality (min-RMSD vs CCDC), completeness (n_isomers/n_frames),
topology (round-trip + topology_preservation), determinism (separate det_check).
License: construction is CCDC/COD-free; this runner only MEASURES with CCDC.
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

import os, sys, json, subprocess, argparse, shutil
import time as _tmod          # per-system build timing (see _b below)
from pathlib import Path

# THE OPERATOR'S ENVIRONMENT, before anything of ours touches it.  The undeclared-axis guard
# further down asks "what did the caller bring in that changes the build" -- and that question
# is only answerable HERE: importing delfin later sets DELFIN_ variables of its own (UI_INLINE
# and friends), which would otherwise read as caller-supplied axes and refuse every run.
_ENV_AT_START = {k: v for k, v in os.environ.items()
                 if k.startswith(("DELFIN_", "WEDDELL_"))}

# MANTA2 root DEFAULTS to the shipped main checkout; override with LOOP_MANTA2_ROOT to run an
# ISOLATED WORKTREE's eye + results (so a worktree A/B tests its OWN instrument, not main's).
M2      = Path(os.environ.get("LOOP_MANTA2_ROOT") or _paper_path("MANTA2", workspace=True))
# Anchor = the DELFIN construction source under test.  DEFAULT = shipped main
# (user 2026-07-05: "work on main"); override with DELFIN_SRC for a pinned worktree.
ANCHOR  = Path(os.environ.get("DELFIN_SRC", _paper_path("ComPlat/DELFIN")))
CCDC    = M2 / "ccdc" / "clean_v2"
PY      = _paper_path("micromamba/envs/delfin/bin/python")
SCORER  = M2 / "scorers" / "csd_rmsd_best_isomer.py"   # RMSD = INFORMATIONAL ONLY, never a gate
DETECT  = M2 / "detectors" / "run_all_detectors.py"
RTTOPO  = M2 / "weddell" / "tools" / "rt_topo.py"   # canonical location (harness/ had a broken symlink)
EYE     = M2 / "weddell" / "eye.py"                    # THE topology-first multi-metric gate
DETCHK  = M2 / "harness" / "det_check.py"              # determinism (byte-id)
RESULTS = M2 / "results"


def _verdict_list(v, key):
    """First list under `key` anywhere in a verdict dict (the excuse lists live under "never_worse";
    older verdicts kept them at the top level).  18.09.2026 (#458 b)."""
    if isinstance(v, dict):
        if isinstance(v.get(key), list):
            return v[key]
        for _x in v.values():
            _r = _verdict_list(_x, key) if isinstance(_x, dict) else None
            if _r:
                return _r
    return []


def _load_build_status(label: str) -> dict:
    """Build status per refcode (ok / timeout / empty / fail) for a label.

    🔴 THE GAP THIS CLOSES (found 28.08.2026).  Since 25.08., the gate removes
    TIME LIMITS from `build_lost` -- justified with 70 of 70 losses all being
    the time limit and none a real build loss.  But the subtraction hangs on
    `if _cand_status`, and that was loaded ONLY from `build_<label>.json`.

    A REVALIDATION label (`--revalidate SRC --label DST`) DOES NOT BUILD.  It
    therefore never has its own status file -- so every `--compare` on a
    revalidated pair fell back to the fail-safe and counted the time limits
    in full as a capability loss again.  Evidence case: `unioniso10k` carries
    9771 ok / 228 timeout / 1 empty in the ON arm; its status file is 171 KB
    and fully present -- but `build_RVU_unioniso10k_on.json` does not exist,
    so it was never read and `build_lost` stood at 4.

    ⚠️ THIS IS NOT A LOOSENING.  The lines of the RV label come, frame by
    frame, from the archive of the source label; only the EYE changed, not the
    build.  The source archive's status IS the status of these lines.  So we
    read the RIGHT file instead of inventing a wrong one.

    ⚠️ FAIL-SAFE UNCHANGED: if both are missing, an empty dict is returned,
    and every caller falls back to the old, stricter behaviour -- a missing
    file must never acquit.

    ⚠️ AND NO COPY.  Creating a `build_<RV-label>.json` would be an artifact
    that looks like a build record for a label that never built.  The
    provenance instead lives in `revalsrc_<label>.json` and is followed HERE.
    """
    direkt = RESULTS / f"build_{label}.json"
    if direkt.exists():
        try:
            return json.load(open(direkt))
        except Exception:
            return {}
    quelle = RESULTS / f"revalsrc_{label}.json"
    if quelle.exists():
        try:
            _src = json.load(open(quelle)).get("revalidate_src")
        except Exception:
            _src = None
        if _src:
            _sp = RESULTS / f"build_{_src}.json"
            if _sp.exists():
                try:
                    return json.load(open(_sp))
                except Exception:
                    return {}
        if _src and os.environ.get("LOOP_COMPARE_SOURCE_EXCUSES", "0") == "1":
            # 18.09.2026 (#458 b): a revalidation of an archive whose build predates build_<label>.json
            # still has a VERDICT with its excuse lists.  Derive the status map from it: every system
            # in the source archive is "ok", the verdict's build_lost_timeout refs are "timeout".  The
            # original gate excused exactly these; the re-read must not count them as capability loss
            # a third time (RV3 and RV4 of pairgate6kv both blocked on the same 25 timeouts).
            _ax = _src[:-4] if _src.endswith("_off") else (_src[:-3] if _src.endswith("_on") else _src)
            _vp = RESULTS / f"verdict_{_ax}.json"
            _ad = RESULTS / f"archive_{_src}"
            if _vp.exists() and _ad.is_dir():
                try:
                    _v = json.load(open(_vp))
                    _st = {p.stem: "ok" for p in _ad.glob("*.xyz")}
                    for _rc in _verdict_list(_v, "build_lost_timeout"):
                        _rc = _rc.get("refcode") if isinstance(_rc, dict) else _rc
                        if _rc:
                            _st[str(_rc)] = "timeout"
                    for _rc in _verdict_list(_v, "rt_unscored_timeout_not_gating_refs"):
                        _rc = _rc.get("refcode") if isinstance(_rc, dict) else _rc
                        if _rc:
                            _st[str(_rc)] = "timeout"        # round-trip timeout of the source run (TMC209763)
                    print(f"[loop] build status for '{label}' derived from verdict_{_ax}.json "
                          f"(LOOP_COMPARE_SOURCE_EXCUSES): {len(_st)} systems, "
                          f"{sum(1 for v in _st.values() if v == 'timeout')} timeouts")
                    return _st
                except Exception:
                    return {}
    return {}


def _quelllabel(label):
    """Which label built the ARCHIVE that `label`'s lines come from?

    `label` itself -- or, on a revalidation, the source label from
    `revalsrc_<label>.json`.  The same provenance sequence as in `_load_build_status`,
    just as its own two-liner so it is not copied a third time.
    """
    quelle = RESULTS / f"revalsrc_{label}.json"
    if quelle.exists():
        try:
            return json.load(open(quelle)).get("revalidate_src") or label
        except Exception:
            return label
    return label


ANSCHAUEN = M2 / "ANSCHAUEN"   # HARD viewing tree (baked in, gitignored): every --ab run drops its built
                               # manifolds here so ANY run (120, 1000, ...) stays viewable in MANTA2 forever.

# WHY the eye is the gate and RMSD is not (user 2026-07-03, verified): RMSD is a point-cloud
# distance AFTER optimal permutation -> a WRONGLY-CONNECTED (broken-topology) frame still scores
# LOW, so RMSD HID the regressions and drove construction into the ditch (Goodhart-in-code).  The
# never-worse decision therefore runs through eye.py `validate` (MolBar-topology + Pólya-isomers +
# bond/angle + realism FIRST; RMSD is only a tiebreaker column).  We do NOT optimize on RMSD.

# ---- single-SMILES build driver (one process per system → isolatable + timeout-able) ----
_ONE = r'''
import os, sys, json
ANCHOR, RID, SMI, OUT, CONFIG = sys.argv[1:6]
ON=[x for x in sys.argv[6].split(",") if x]; OFF=[x for x in sys.argv[7].split(",") if x]; NMAX=int(sys.argv[8])
os.environ["DELFIN_UI_INLINE"]="1"; os.environ["DELFIN_MAX_PROCESS_WORKERS"]="1"
# threads PER BUILD: the loop sets this so that (concurrent systems x threads) ~= cores.  A pool run
# gets 1-2 (system-level parallelism is the cheap axis); a single-system probe gets the whole box.
os.environ["DELFIN_MAX_THREAD_WORKERS"]=os.environ.get("LOOP_THREADS_PER_BUILD","1")
# Pin BLAS/OpenMP: multi-threaded reductions re-associate float sums run to run, and the conformer
# dedup decides on an RMSD THRESHOLD -- one last-bit wobble flips a frame in or out.  Not proven to
# be THE root (a pinned repeat still diverged), but it removes one uncontrolled variable for good.
for _t in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_t, "1")
sys.path.insert(0, ANCHOR)
from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
# THE CHAMPION IS DEFINED IN EXACTLY ONE PLACE: cli_manta._CHAMPION_FLAGS.
#
# 2026-08-03: this used to fall back to a HAND-COPIED champion list when the import failed.
# That copy had gone stale beyond recognition -- 30 flags against the real 15, and only TWO
# names in common (HAPTO_AXIS_ROT, KAPPA4).  It even carried SIGMA_ENSEMBLE, which the real
# champion does not have: had the import ever failed during the sigmaens A/Bs, the flag would
# have been ON in BOTH arms and the run would have reported a serene "0 affected" while
# measuring nothing at all.  A silently different builder is the worst outcome an instrument
# can have -- worse than no run, because the number still looks like an answer.
#
# So there is no second list any more.  If the champion cannot be read, the run STOPS.
try:
    from delfin.cli_manta import _apply_construction_env; _apply_construction_env(CONFIG)
except Exception as _e:
    sys.stderr.write(
        "FATAL: cannot import the champion definition (delfin.cli_manta._apply_construction_env): "
        "%s: %s\n" % (type(_e).__name__, _e))
    sys.stderr.write(
        "       Refusing to guess it.  Every verdict from a guessed champion is unattributable.\n")
    raise SystemExit(3)
def _envname(f):  # accept full DELFIN_* names AND short FFFREE codes
    return f if f.startswith("DELFIN_") else "DELFIN_FFFREE_"+f
# ===== WERT-ACHSEN: `--on FLAG=WERT` (28.08.2026) ===================================
# BIS HEUTE konnte eine Achse nur EIN- oder AUSgeschaltet werden ("1"/"0").  Nicht
# jeder Schalter ist aber boolesch:
#     decompose.py:986        int(os.environ.get("DELFIN_FFFREE_MONO_HEAVY_CAP", "18"))
#     converter_backend:1532  float(os.environ.get("DELFIN_FFFREE_SHAPE_MAX", "20.0"))
# Fuer die schrieb die Warteschlange den WERT in die Zusatz-Env -- und die geht
# ueber `env $XENV` an BEIDE Arme.  Dann kappen beide gleich, es gibt keine Achse,
# und die Reichweitensonde meldet zwingend 0/24.  ⚠️ Die andere Lesart waere
# SCHLIMMER gewesen: stand der Name in `--on`, bekam der ON-Arm die "1" von hier --
# also eine Kappe von EINEM Schweratom statt 19, bzw. eine Formschranke von 1,0
# statt 10,0.  Kein Nullbefund, sondern ein zerstoerender Lauf, der wie ein Befund
# aussieht.  Zwei eingereihte Zeilen mit GEMESSENER Reichweite (650 und ~165) waren
# dadurch nicht lauffaehig.
# ⇒ `FLAG=WERT` wird jetzt verstanden.  OHNE `=` bleibt alles wie bisher ("1"/"0"),
#   also byte-identisch fuer jede bestehende Zeile.
# ⚠️ Der OFF-Arm bekommt fuer eine Wert-Achse NICHTS -- er soll die VORGABE des
#   Bauers tragen, nicht eine "0".  Deshalb gehoert der Wert in `--on`, und `--off`
#   bleibt leer.  Eine "0" waere bei einer Kappe ein drittes, drittes Verhalten.
def _apply(f, fallback):
    _n, _sep, _v = f.partition("=")
    os.environ[_envname(_n)] = _v if _sep else fallback
for f in ON: _apply(f, "1")
for f in OFF: _apply(f, "0")
# ===== ROOT-ONLY GATE (user 2026-07-07: "zwing dich, immer die Wurzel zu fixen") =====
# Post-hoc geometry-repair passes treat the SYMPTOM: the construction (embed/seating)
# builds a collapsed/distorted geometry and a repair flicks it afterwards.  They are
# FORCED OFF here so the gate measures the RAW construction only.  Consequence: a
# repair pass can NEVER count as progress -- the score improves ONLY when the root
# (the embed/seating that produced the defect) is fixed.  This structurally forbids
# symptom-treatment; unless LOOP_ALLOW_REPAIR=1 is set for a deliberate isolated test.
if os.environ.get("LOOP_ALLOW_REPAIR","0") != "1":
    # BROADENED 2026-07-07 to a NAMING PATTERN (not a fixed 2-name list) so a NEWLY-written repair
    # can NEVER slip through the gate and count as progress.  ANY DELFIN_* env flag whose name contains
    # REPAIR / RESTORE / FIXUP / POSTHOC is, by convention, a POST-construction symptom pass that patches
    # the finished geometry -> forced OFF, so the gate measures the RAW construction and the score rises
    # ONLY when the embed/seating/enumeration WURZEL is fixed.  Convention (THE_ONE_LOOP.md): every
    # post-hoc pass MUST be named with one of these tags; a ROOT fix instead modifies the construction
    # chain BEFORE emit and therefore is never disabled here.
    for _k in list(os.environ):
        if _k.startswith("DELFIN_") and any(_t in _k for _t in ("REPAIR","RESTORE","FIXUP","POSTHOC")):
            os.environ[_k]="0"
import delfin.smiles_converter as sc
# FIDELITY (2026-07-09): MEASURE WHAT WE SHIP.  The loop built with quality_mode="fast" and
# max_isomers=200, while the shipped CLI uses the default quality and _ALL_ISOMERS -- the
# COMPLETE-manifold contract ("0 = never cut off").  Optimising a configuration nobody ships is
# Goodhart by construction: a fix can look never-worse on the fast/capped build and regress the
# real one.  User: "der build kann auch mehrere minuten dauern ... zeit ist, wenn es keine stunden
# sind, nicht so wichtig" -> buy fidelity with wall-clock, never the other way round.
# The shipped CLI: --quality default "extreme" (60 seeds; its own help says fast/normal MISS the
# GFN2 global minimum by ~2.5 kcal/mol) and --max-isomers default _ALL_ISOMERS = 100_000.
# The loop was measuring 12 seeds and a 200-isomer cap: a FIFTH of the conformer depth and a
# fraction of the isomer space.  Match the shipped call EXPLICITLY -- never inherit a library
# default, which may itself be "fast".
# LOOP_APPLY_UFF exists ONLY to bisect the determinism bug (which stage decides on a float
# threshold?).  It is 1 = shipped behaviour unless a diagnostic run says otherwise.
_kw = dict(apply_uff=bool(int(os.environ.get("LOOP_APPLY_UFF", "1"))),
           collapse_label_variants=False, include_binding_mode_isomers=True,
           deterministic=bool(int(os.environ.get("LOOP_DETERMINISTIC","1"))), max_isomers=(NMAX if NMAX > 0 else 100000),
           quality_mode=os.environ.get("LOOP_QUALITY", "extreme"))
# ===== CONTENT-ADDRESSED BUILD CACHE (LOOP_BUILD_CACHE=<dir>; unset = off) =====
# User 2026-07-30: identical systems must not be rebuilt, not even inside the loop.
# --reuse-build already exists but is per-ARCHIVE and all-or-nothing; it cannot help when
# a pool differs by one system, when a run was killed at 60 %, or -- the normal case --
# when two A/Bs share the same champion baseline.
#
# A WRONG cache is worse than none: it would silently compare stale frames, which is
# exactly the failure class that cost this whole day.  So the key covers everything that
# can change the result:
#   * the code state (mtime+size of every delfin/**/*.py) -- else every patch serves stale
#     manifolds.  Conservative on purpose: a touch invalidates.
#   * the THREAD variables -- this file notes above that multi-threaded reductions
#     re-associate float sums and the conformer dedup decides on an RMSD THRESHOLD, so a
#     manifold built with different threading is NOT the same frame set.
#   * every DELFIN_/WEDDELL_/LOOP_ variable, not just --on/--off: the champion sets ~30 of
#     them and table paths like DELFIN_FFREE_BOND_BANDS change the result without ever
#     appearing in --on.
_cache_dir = os.environ.get("LOOP_BUILD_CACHE", "")
# ===== JEDE SPUR SCHLIESST DEN CACHE AUS -- ALS MUSTER, NICHT ALS LISTE (26.08.2026) =====
# ⛔ EIN CACHE-TREFFER BAUT NICHT -- und was nicht baut, kann nicht feuern.  Der Prozess
# verlaesst _one.py beim Treffer per sys.exit(), also VOR smiles_to_xyz_isomers: kein
# einziger DELFIN-Codepfad laeuft, jede Bau-Instrumentierung ist stumm.  Eine Spur meldet
# dann "feuert nirgends", obwohl der Bauer nie lief -- exakt die Verwechslung, gegen die
# sie gebaut ist.
#
# BIS HEUTE STAND HIER EINE LISTE VON ZWEI NAMEN (LOOP_FIRE_TRACE, DELFIN_FFFREE_ISO_TRACE),
# und der Cache haengt seit dem 19.08. per queue_runner.sh an JEDER Baulaufzeile.  Alles
# andere war damit still ausgeschaltet: DELFIN_FFFREE_PUCKER_TRACE (in drei aktiven
# QUEUE-Zeilen!), TRACE_CLEAN_GATE, TRACE_SEATING, FFFREE_WELLS_TRACE, MESO_TRACE,
# ASSERT_TRACE, LIGAND_DOF_TRACE, SEAT_ORDER_TRACE, CAGE_DEBUG, CN4_DEBUG, _PI_DEBUG.
# Eine Liste, die jeder neue Schalter von Hand ergaenzen muss, ist genau die Bauart, die
# hier schon dreimal aufgeflogen ist -- also ein MUSTER, das neue Namen von selbst deckt.
#
# ⚠ WORTGRENZE, KEIN TEILSTRING.  `DELFIN_FFFREE_SPURIOUS_BOND` enthaelt "SPUR" und ist ein
#   KONSTRUKTIONSschalter -- ein naives `"SPUR" in name` haette den Cache fuer einen
#   normalen A/B-Lauf abgeschaltet.  Verglichen werden deshalb die durch "_" getrennten
#   WORTE des Namens.
# ⚠ Die Zwillingsliste steht in loop.py in `_is_trace_env` (Spur-SENKE).  Beide Stellen
#   muessen dieselben Worte kennen; _one.py laeuft eigenstaendig und kann nichts importieren.
_TRACE_WORDS = ("TRACE", "DEBUG", "CENSUS", "ZENSUS", "SPUR")
# Ausnahmen ohne DELFIN_-Praefix: die Feuerspur des Harnisches und ein Schalter in
# delfin/manta/_multiarm_coplanar.py, der bewusst mit "_" beginnt.
_TRACE_EXTRA = ("LOOP_FIRE_TRACE", "_PI_DEBUG")
def _is_trace_env(_k):
    if _k in _TRACE_EXTRA:
        return True
    if not _k.startswith("DELFIN_"):
        return False
    return any(_w in _k.split("_") for _w in _TRACE_WORDS)
_traces_on = sorted(k for k, v in os.environ.items()
                    if _is_trace_env(k) and (v or "") not in ("", "0"))
if _traces_on:
    _cache_dir = ""
    sys.stderr.write("[_one] SPUR AKTIV (%s) -> Build-Cache AUS, dieses System wird "
                     "wirklich gebaut\n" % ",".join(_traces_on))
# Der Refcode gehoert in jede Zeile der FF-freien AUSSTIEGSSPUR: sonst hat man eine
# Rangliste, aber keinen POOL, und der naechste Schritt waere wieder ein aus Augen-Feldern
# geratener Pool.
if (os.environ.get("DELFIN_FFFREE_ISO_TRACE", "0") or "") not in ("", "0"):
    os.environ["DELFIN_FFFREE_TRACE_RID"] = RID
_cpath = None
if _cache_dir:
    import hashlib, shutil as _sh
    _envsig = {k: v for k, v in os.environ.items()
               if k.startswith(("DELFIN_", "WEDDELL_", "LOOP_"))
               or k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                        "NUMEXPR_NUM_THREADS", "PYTHONHASHSEED")}
    _envsig.pop("LOOP_BUILD_CACHE", None)          # the cache location is not an input
    # ⚠ 2026-08-09: NUR die LOOP_-Variablen behalten, die DIESE Datei ueberhaupt liest.  Der
    # Schluessel nahm bisher JEDE LOOP_-Variable auf -- auch LOOP_HISTORIC_REF, LOOP_PARALLEL,
    # LOOP_REACH_PROBE, LOOP_PER_TIMEOUT.  Die werden vom HARNESS im Elternprozess ausgewertet
    # und erreichen den Bau nie; trotzdem bekam jeder Lauf mit anderer Referenz oder anderem
    # Fan-out einen anderen Schluessel und damit NULL Treffer.  Genau deshalb liegen 44 500
    # Eintraege im Cache und keiner davon half je einem A/B.
    # Die Liste ist bewusst eine POSITIVLISTE: eine neue Variable, die hier gelesen wird, muss
    # aufgenommen werden, sonst serviert der Cache stale Frames.  Sie steht drei Zeilen unter
    # den Lesestellen, damit das auffaellt.  (THREADS_PER_BUILD bleibt drin -- mehrfaedige
    # Reduktionen re-assoziieren Float-Summen, und der Konformer-Dedup entscheidet auf einer
    # RMSD-SCHWELLE.)
    _LOOP_KEYS_THAT_BUILD = ("LOOP_ALLOW_REPAIR", "LOOP_APPLY_UFF", "LOOP_DETERMINISTIC",
                             "LOOP_FIRE_TRACE", "LOOP_QUALITY", "LOOP_THREADS_PER_BUILD")
    for _k in [k for k in _envsig if k.startswith("LOOP_") and k not in _LOOP_KEYS_THAT_BUILD]:
        _envsig.pop(_k, None)
    _code = []
    for _root, _dirs, _files in os.walk(os.path.join(ANCHOR, "delfin")):
        _dirs[:] = [d for d in _dirs if d != "__pycache__"]
        for _f in sorted(_files):
            if _f.endswith(".py"):
                _p = os.path.join(_root, _f)
                try:
                    _st = os.stat(_p)
                    _code.append((os.path.relpath(_p, ANCHOR), int(_st.st_mtime), _st.st_size))
                except OSError:
                    pass
    _key = hashlib.sha256(json.dumps(
        {"smi": SMI, "cfg": CONFIG, "nmax": NMAX,
         "kw": {k: str(v) for k, v in sorted(_kw.items())},
         "env": _envsig, "code": _code}, sort_keys=True).encode()).hexdigest()
    _cpath = os.path.join(_cache_dir, _key[:2], _key + ".xyz")
    if os.path.exists(_cpath):
        try:
            os.makedirs(OUT, exist_ok=True)
            if os.environ.get("LOOP_ARCHIVE_OWN_LABEL", "1") == "1":
                # #459: the cached file was written by the FIRST refcode of this SMILES (TMC001090 inside
                # TMC000027.xyz).  Same coordinates, own label: "<RID> frame<k> <lbl>".
                with open(_cpath) as _fi, open(os.path.join(OUT, RID + ".xyz"), "w") as _fo:
                    _L = _fi.read().splitlines()
                    _i = 0
                    while _i < len(_L):
                        try:
                            _n = int(_L[_i].split()[0])
                        except (ValueError, IndexError):
                            _i += 1
                            continue
                        _hdr = _L[_i + 1].split(None, 1) if _i + 1 < len(_L) else []
                        _rest = _hdr[1] if len(_hdr) > 1 else ""
                        _fo.write(f"{_n}\n{RID} {_rest}\n" + "\n".join(_L[_i + 2:_i + 2 + _n]) + "\n")
                        _i += 2 + _n
            else:
                _sh.copyfile(_cpath, os.path.join(OUT, RID + ".xyz"))
            print(json.dumps({"rid": RID, "status": "ok", "cached": 1}))
            sys.exit()
        except Exception:
            _cpath = None                          # unreadable cache -> just build it

# ===== FEUERSPUR (LOOP_FIRE_TRACE=datei.py:zeile,datei.py:zeile,...) =====
# WOZU: neun Fehlstarts an einem Tag hatten dieselbe Ursache -- der Pool wurde aus AUGEN-Feldern
# abgeleitet (Koordinationszahl laut Auge, Defektklasse laut Auge), waehrend der Hebel an einer
# BAUER-Bedingung haengt.  Die Sonde meldete dann "0 % Reichweite" und der Lauf brach ab, ohne
# dass irgendwer sagen konnte, ob der Hebel NICHT WIRKT oder NICHT GELAUFEN ist.  scope_census
# beantwortet nur "ist der Codepfad erreichbar" -- statisch, ueber alle Systeme.  Diese Spur
# beantwortet "feuert er auf DIESEM System", und zwar aus dem Bau selbst.
#
# BILLIG GEBAUT: der globale Tracer bekommt CALL-Events und gibt fuer jede fremde Datei None
# zurueck -- Zeilenereignisse entstehen also NUR in den paar Dateien, nach denen gefragt wurde.
# Ein voller Zeilentracer ueber RDKit waere unbezahlbar; dieser kostet gemessen wenig.
# threading.settrace deckt Threads ab, die DELFIN spaeter selbst startet.
_fire_hits = {}
_fire_spec = os.environ.get("LOOP_FIRE_TRACE", "")
if _fire_spec:
    import threading as _th
    _want = {}
    for _t in _fire_spec.split(","):
        _t = _t.strip()
        if ":" not in _t:
            continue
        _f, _l = _t.rsplit(":", 1)
        if _l.isdigit():
            _want.setdefault(os.path.basename(_f), set()).add(int(_l))
    def _fire_tracer(_frame, _event, _arg):
        _b = os.path.basename(_frame.f_code.co_filename)
        _ln = _want.get(_b)
        if _ln is None:
            return None                      # fremde Datei -> keine Zeilenereignisse, kein Preis
        def _line(_fr, _ev, _ar):
            if _ev == "line" and _fr.f_lineno in _ln:
                _k = _b + ":" + str(_fr.f_lineno)
                _fire_hits[_k] = _fire_hits.get(_k, 0) + 1
            return _line
        return _line
    if _want:
        # ALLE gefragten Zeilen auf 0 VORBELEGEN.  Sonst ist "Schluessel fehlt" nicht von
        # "Zeile lief nie" zu unterscheiden -- und der Leser sieht 0 % dort, wo in Wahrheit
        # nichts gemessen wurde.  Das ist woertlich der Fehler, gegen den diese Spur gebaut
        # ist; er darf nicht in ihr selbst stecken.
        for _b0, _ls in _want.items():
            for _l0 in _ls:
                _fire_hits.setdefault(_b0 + ":" + str(_l0), 0)
        _th.settrace(_fire_tracer)
        sys.settrace(_fire_tracer)
def _peak_gb():
    # SPITZENSPEICHER DIESES BAUS, exakt und gratis (der Kernel fuehrt ihn ohnehin).
    # WOZU: die Bau-Parallelitaet wird gegen die cgroup-Decke gerechnet, und der Divisor war
    # bis heute eine ZAHL AUS EINEM DOCSTRING (7 GB).  Gemessen sind p50 0,28 G -- die Bremse
    # war also 20-fach zu scharf und hat die Maschine bei 14 % Last gehalten.  Ein Divisor,
    # den niemand nachmisst, ist derselbe Fehler wie eine Achse, die niemand liest.
    try:
        import resource
        return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576.0, 3)
    except Exception:
        return None
def _fire_out():
    if not _fire_spec:
        return {}
    sys.settrace(None)
    # IMMER mitgeben, auch leer: "gemessen und nichts getroffen" ist eine ANDERE Aussage als
    # "nicht gemessen", und nur die erste erlaubt ein Urteil ueber den Geltungsbereich.
    return {"fire": _fire_hits, "fire_measured": 1}

iso,err = sc.smiles_to_xyz_isomers(SMI, **_kw)
if not iso: print(json.dumps({"rid":RID,"status":"empty", **_fire_out(), "peak_gb": _peak_gb()})); sys.exit()
with open(os.path.join(OUT, RID+".xyz"),"w") as fh:
    _seen_blocks = set(); _wi = 0
    for fr,(xyz,lbl) in enumerate(iso):
        atoms=[l for l in str(xyz).splitlines() if len(l.split())==4]
        if os.environ.get("DELFIN_FFFREE_DROP_IDENTICAL_FRAMES", "0") == "1":
            _blk = "\n".join(atoms)
            if _blk in _seen_blocks:
                continue                              # #459: byte-identical frame is dead weight
            _seen_blocks.add(_blk)
        fh.write(f"{len(atoms)}\n{RID} frame{_wi} {lbl}\n"+"\n".join(atoms)+"\n"); _wi += 1
if _cpath:
    try:                                           # atomic: a killed build leaves no half entry
        os.makedirs(os.path.dirname(_cpath), exist_ok=True)
        _tmp = _cpath + f".{os.getpid()}.tmp"
        _sh.copyfile(os.path.join(OUT, RID + ".xyz"), _tmp)
        os.replace(_tmp, _cpath)
    except Exception:
        pass
def _rg_out():
    """Die Torzaehler in die Zeile, die der Bauer ohnehin schreibt.

    WARUM NICHT INS PROTOKOLL (01.09.2026, gemessen).  `refine-gate` stand in
    0 von 2031 Lauf-Logs.  Ich habe daraufhin auf WARNING gehoben und auf
    `addroot4` nachgemessen: es erreicht UEBERHAUPT KEINE Bauer-Warnung das
    Lauf-Log, auch `mirror_enum` nicht, das dort sicher gefeuert hat.  Der Bauer
    ist ein Unterprozess, dessen Logstrom verworfen wird -- das Protokoll ist der
    falsche Kanal, auf JEDER Stufe.
    ⇒ Dieselbe Bauform wie `_fire_out()` daneben, und aus demselben Grund:
      "gemessen und nichts getroffen" ist eine ANDERE Aussage als "nicht
      gemessen".  Die `..._gelaufen`-Zaehler trennen genau das.
    """
    try:
        from delfin.manta._refine_gate import ZAEHLER as _Z
        return {"rg": dict(_Z)}
    except Exception:
        return {}
print(json.dumps({"rid":RID,"status":"ok","niso":len(iso), **_fire_out(), **_rg_out(), "peak_gb": _peak_gb()}))
'''

# ===== TRACE DETECTION (twin of the version in _ONE above -- maintain BOTH) ==============
# _one.py is a standalone program and cannot import anything from loop.py, so the same
# rule stands there again.  The words are the contract between the two:
# was here counts as a trace, switches off the build cache there, and gets written
# into the sink here.  WORD BOUNDARY, not substring -- measured over all 751 DELFIN_
# variables of main and DELFIN_dev, a naive "SPUR in name" catches exactly one false hit:
# DELFIN_FFFREE_SPURIOUS_BOND, a CONSTRUCTION switch.
_TRACE_WORDS = ("TRACE", "DEBUG", "CENSUS", "ZENSUS", "SPUR")
_TRACE_EXTRA = ("LOOP_FIRE_TRACE", "_PI_DEBUG")


def _is_trace_env(k: str) -> bool:
    if k in _TRACE_EXTRA:
        return True
    if not k.startswith("DELFIN_"):
        return False
    return any(w in k.split("_") for w in _TRACE_WORDS)


def _traces_active(env) -> list:
    """Which trace variables are actually ON in THIS environment?  '' and '0' do not count."""
    return sorted(k for k, v in env.items()
                  if _is_trace_env(k) and (v or "") not in ("", "0"))


_CODE_SIG: str | None = None


def loop_per_timeout() -> int:
    """THE per-system time limit -- ONE source, not two (05.09.2026).

    ⚠️ THERE WERE TWO, AND THEY DISAGREED.  On 09.08. the limit in the BUILDER
    was raised from 900 to 7200 s (see the comment at `build(...)`), but the
    five REPORTING places -- `axis_*.json`, the three `_reach_receipt` calls and
    the verdict -- kept reading `os.environ.get("LOOP_PER_TIMEOUT", "900")`.
    Result: every run that does not set the variable itself WRITES 900 and
    BUILDS with 7200.

    Demonstrated on `pairgate6kv` on 05.09.: three systems of the determinism
    sample ran 4400 s and were not capped, while `axis_pairgate6k_on.json`
    carries `per_timeout: 900` and the queue line never set the variable.

    The number is not a verdict term (`_reach_receipt`: "purely additive"), so
    none of this changes a decision -- it only makes the evidence true.  And
    `build_lost` is read as "time limit": read against the wrong bound, that
    is a narration.
    """
    return int(os.environ.get("LOOP_PER_TIMEOUT", "7200"))


def _code_sig() -> str:
    """sha256 over the CONTENT of all delfin/**/*.py -- the builder's identity.

    The build cache in _one.py has the same idea via (path, mtime, size).  Here the
    CONTENT stands, because the question is a different one: the cache may be conservative
    (a `touch` costs a rebuild), but an expensive 5000-archive with identical content
    should NOT be invalidated by a `git checkout` either.  Computed once per run, ~200 files.
    """
    global _CODE_SIG
    if _CODE_SIG is None:
        import hashlib
        h = hashlib.sha256()
        for p in sorted((ANCHOR/"delfin").rglob("*.py")):
            if "__pycache__" in p.parts:
                continue
            try:
                h.update(str(p.relative_to(ANCHOR)).encode())
                h.update(p.read_bytes())
            except OSError:
                pass
        _CODE_SIG = h.hexdigest()
    return _CODE_SIG


def _reach_receipt(pool_spec, arm_labels, affected_n=None, per_timeout=None):
    """The MANDATORY FIELDS of a run -- so far computed, printed, and never into the verdict.

    Sentence 2 of the three that must not be forgotten (BAUSTELLE §6): "The size is
    computed and only printed, never written into the verdict."  `cached_total`, the
    censorship share and `fire_*.json` all exist -- none of these numbers ever reached
    `verdict_*.json`.  Whoever reads a verdict later therefore CANNOT check whether the
    run had any reach at all, how much came from the cache, and how many systems ran
    within the time budget.  Exactly these three gaps have cost a full measuring day each:

      Reach       `CHELATE_RIGID_FALLBACK` 0/24 -- visible only after 19 h of machine time
      Cache       the "quick pool" of 12.08. was `cached_total 6766/10000`, factor 77
      Censoring   the arm-cap measurement lay ENTIRELY under 900 s (305/1000 censored)

    Purely additive: this field is NOT a verdict term and changes no existing verdict.
    First see the distribution, then set a bound -- never the reverse.
    """
    out = {"code_sig": _code_sig(), "pool": pool_spec}
    if affected_n is not None:
        out["affected"] = affected_n
        out["reach_null"] = (affected_n == 0)
    if per_timeout is not None:
        out["per_timeout_s"] = per_timeout
    arms = {}
    for _lbl in [x for x in (arm_labels or []) if x]:
        _a = {}
        _p = RESULTS/f"build_{_lbl}.json"
        if _p.exists():
            try:
                _st = json.load(open(_p))
            except Exception:
                _st = {}
            for _v in _st.values():
                _a[_v] = _a.get(_v, 0) + 1
            _n = sum(_a.values())
            _a["n"] = _n
            # CENSORING: a timeout is not a measurement, but a missing measurement.
            _a["censored_frac"] = round((_a.get("timeout", 0) + _a.get("oom", 0)) / _n, 4) if _n else None
        # FIRE TRACE: count over the VALUES, never over the dict's truth value --
        # the tracer pre-fills every requested line with 0, and a full dict of zeros
        # means "measured and never ran", the OPPOSITE of a hit.
        _f = RESULTS/f"fire_{_lbl}.json"
        if _f.exists():
            try:
                _ff = json.load(open(_f))
            except Exception:
                _ff = {}
            if _ff:
                _keys = sorted({k for h in _ff.values() for k in (h or {})})
                _a["fire"] = {
                    "measured_lines": _keys,
                    "built": len(_ff),
                    "systems_fired": sum(1 for h in _ff.values() if any((h or {}).values())),
                    "per_line": {k: sum(1 for h in _ff.values() if (h or {}).get(k)) for k in _keys},
                }
        if _a:
            arms[_lbl] = _a
    if arms:
        out["arms"] = arms
    return out


def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)


# Build statuses that are a CENSORING (machine budget), not a construction verdict: the time limit
# and -- only under LOOP_PER_BUILD_MEM_GB -- the memory limit per system (05.10.2026).  Without the
# variable, "oom" appears in no status file; every place that checked == "timeout" so far,
# then behaves exactly as before.
_CENSORED_BUILD = ("timeout", "oom")


def _tree_rss_kb(pid):
    """RSS of the process including all descendants in kB (from /proc; 0 when gone)."""
    tot, todo, seen = 0, [pid], set()
    while todo:
        p = todo.pop()
        if p in seen:
            continue
        seen.add(p)
        try:
            with open(f"/proc/{p}/status") as fh:
                for ln in fh:
                    if ln.startswith("VmRSS:"):
                        tot += int(ln.split()[1]); break
        except Exception:
            continue
        try:
            for t in os.listdir(f"/proc/{p}/task"):
                with open(f"/proc/{p}/task/{t}/children") as fh:
                    todo.extend(int(x) for x in fh.read().split())
        except Exception:
            pass
    return tot


def _run_mem_capped(cmd, timeout, env, lim_gb, poll=1.0):
    """Like run(), but with an RSS limit per build.  Returns CompletedProcess, or None when
    the limit is exceeded (process group killed).  Time limit -> TimeoutExpired like run().
    communicate() may be called again after TimeoutExpired without losing output."""
    import signal as _sig
    lim_kb = int(lim_gb * 1048576)
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                         env=env, start_new_session=True)
    t0 = _tmod.time()

    def _kill():
        try:
            os.killpg(p.pid, _sig.SIGKILL)
        except Exception:
            try: p.kill()
            except Exception: pass
        try: p.communicate(timeout=60)
        except Exception: pass

    while True:
        try:
            so, se = p.communicate(timeout=poll)
            return subprocess.CompletedProcess(cmd, p.returncode, so, se)
        except subprocess.TimeoutExpired:
            pass
        if timeout and _tmod.time() - t0 > timeout:
            _kill()
            raise subprocess.TimeoutExpired(cmd, timeout)
        if _tree_rss_kb(p.pid) > lim_kb:
            _kill()
            return None

def build(pool, out, config="champion", on="", off="", nmax=0,
          # ===== THE 128 WAS THE BRAKE, NOT THE MACHINE (2026-08-11, MEASURED) =====
          # The default stood at 128 and was therefore on THIS machine the binding bound:
          #     cores 384  ->  core bound (384-8) = 376
          #     cgroup 700G at ~1.5 G per build  ->  memory bound ~466
          #     LOOP_PARALLEL default  ->  128        <- won, by a factor of 3
          # While unioniso10k ran with 700 G, measured: load 169 of 384 cores, 1119 G RAM
          # free, and exactly 150 build processes (128 from the union run + 21 from the 40-G side run).
          # The machine thus ran at about a third, and the 10000-run needed three times
          # the time for it.
          # Same error class as _BUILD_CHUNK_GB = 7.0 from a docstring: a number for
          # a smaller machine, never re-measured, and it throttles silently.
          # Now what should bind binds -- cores and the cgroup ceiling.  The memory bound stays
          # untouched (_mem_par further below keeps reducing the fan-out number to what the
          # scope allows), so an OOM is no nearer than before.  Whoever needs the old number,
          # sets LOOP_PARALLEL=128.
          # ⚠ `os.environ.get(name, "0") or DEFAULT` would be WRONG: "0" is a non-empty
          # string and thus TRUE, the `or` never fires, int("0") = 0 -> ThreadPoolExecutor(max_workers=0)
          # raises, and the run dies in the first second.  That is exactly what happened on 11.08.
          # Correct is `get(name)` without a default (None when unset) and a max(1, ...) outside.
          parallel=max(1, min(int(os.environ.get("LOOP_PARALLEL") or 10 ** 6),
                              (os.cpu_count() or 8) - 8)),
          # ===== TIME LIMIT PER BUILD: 900 -> 7200 (2026-08-09, MEASURED) =====
          # The 900 s stood here from the start without any justification.  From three runs that
          # went 21600 s and are therefore NOT censored (1000 systems each):
          #     lpsib1k    p50  436 s   p90 3890 s   p95 7871 s   p99 19033 s
          #     ffpuck1k   p50  269 s   p90 1868 s   p95 3546 s   p99  7724 s
          #     betastr1k  p50  590 s   p90 5204 s   p95 9843 s   p99 19116 s
          #     over 900 s:  32.2 % / 20.3 % / 38.6 %
          # The limit therefore cut in at p68 to p80: one fifth to two fifths of EACH pool were
          # discarded in EVERY A/B.  It became visible on 09.08. with the 5000-pool, where the
          # reported p90 was exactly 900.2 s -- the distribution stuck to its own cap.
          #
          # WHY THIS IS WORSE THAN MISSING DATA.  A timeout does NOT hit both arms symmetrically:
          # a system close to the boundary falls out here and not there, lands as only_off/only_on
          # in the byte partition and gets attributed to the SWITCH.  And `build_lost` is a hard
          # term of the landing gate.
          #
          # 7200 s covers p95 to p99 of the lighter pools and ~p97 of the heavy ones, but still
          # bounds the wall time: the run ends at the latest at bulk + 2 h.  Two hours for ONE
          # system is pathological anyway -- a time limit exists for that, not for shearing off
          # the normal tail.
          per_timeout=loop_per_timeout(), debug="", label="",
          arms=None, nsystems=0, spread=False):
    # nsystems (2026-08-04): build only the FIRST n entries of the pool.  `nmax` does NOT do
    # this -- it is the per-system isomer cap and is handed straight down to the per-system
    # builder.  The REACH PROBE below passed its sample size as `nmax` and therefore built the
    # ENTIRE pool on BOTH arms while its own comment promised "two dozen builds, a few minutes".
    # On a 1000-system --ab that turned 2000 manifolds into 4000: the probe silently doubled the
    # cost of every A/B in the project.  Found 2026-08-04 when a probe dir held 464 of 1000.
    """Parallel, per-system-timeout build (one subprocess per SMILES). Scales to
    hundreds/thousands without one slow system stalling the run.

    parallel: this box has 384 cores and every build subprocess is pinned to ONE thread
    (DELFIN_MAX_*_WORKERS=1 + OMP/OPENBLAS/MKL=1), so 6 workers used 6 of 384 cores -- which is why
    `extreme` fidelity looked unaffordable.  It never was; the loop was just idle.
    A pool build is embarrassingly parallel (one process per SMILES, no shared state), so this is the
    cheap axis: 128 workers, capped at cores-8 so the box stays responsive.  n_det used ~207G of its
    450G cgroup with 64 workers (~3 GB each); if 128 overshoots, the kernel kills the JOB, not us.
    NOTE the ceiling that remains: a SINGLE system is still ONE core, because determinism was bought
    with serial classification (DET_CLASSIFY).  The better fix is per-worker Chem.Mol copies -- no
    shared mol, cache pre-warmed, results collected in submission order: deterministic AND parallel.
    The 2026-07-09 crash was NOT caused by concurrency: it was a 700G cgroup cap plus an UNBOUNDED
    ZFS ARC (c_max 756G, invisible to MemAvailable) plus no swap.  The ARC is now pinned at 192 GiB,
    so the arithmetic is 192 + <job cap> of 1511G.  64 workers under a 450G cap leaves ~7 GB per
    build -- ample -- and the cgroup kills the JOB, never the session.  Override with LOOP_PARALLEL.

    debug: OBSERVABILITY (hardens the loop, changes nothing) — a refcode (or "all") whose per-system
    BUILD SUBPROCESS stderr is normally discarded (only the JSON status line on stdout is read).  When
    it matches, the subprocess stderr is written to results/debug_<rid>.log AND DELFIN_TRACE_SEATING=1
    is set for that build (env-gated, default-OFF DELFIN diagnostic that logs the seating branch taken).
    So `--debug <rid>` surfaces exactly which construction path a system takes + why."""
    from concurrent.futures import ThreadPoolExecutor, as_completed
    # EVERY arm's directory, not just `out`.  _one.py opens OUT/<rid>.xyz for writing and a
    # missing directory makes that raise, so the arm silently produces nothing while its
    # builds burn full CPU.  That is exactly what happened on the first interleaved run:
    # 159 candidate-arm builds ran for an hour into a directory that did not exist, and the
    # 12-system smoke test had already shown it as "off 3, on 0" -- which I explained away
    # as "B6 is slower" instead of looking.  Create them all, up front.
    for _d in ([out] + [a[0] for a in (arms or [])]):
        Path(_d).mkdir(parents=True, exist_ok=True)
    # ===== VERSIONSFESTER PFAD STATT EINES GETEILTEN `_one.py` (26.08.2026) ===============
    # Here stood `one = RESULTS/"_one.py"; one.write_text(_ONE)`.  EVERY concurrent
    # running loop.py process wrote the same file -- as long as the content was identical in
    # all states, it never showed.  As soon as two versions of the template
    # live at once (today: the cache exception as the name pattern), one run overwrites
    # the other's template, and a build starting right in the write window
    # reads HALF a file.  Five build runs were live at that moment.
    # The name now carries the template's fingerprint: different states can no longer
    # meet each other; writing happens only when the file is missing, and then atomically
    # (tmp + os.replace) -- a half template is thereby impossible.
    import hashlib as _hl
    _one_sig = _hl.sha256(_ONE.encode()).hexdigest()[:12]
    one = RESULTS/f"_one_{_one_sig}.py"
    if not one.exists():
        _tmp = RESULTS/f"_one_{_one_sig}.{os.getpid()}.tmp"
        _tmp.write_text(_ONE)
        os.replace(str(_tmp), str(one))

    # ===== BUILD PARALLELISM AGAINST THE CGROUP CEILING (2026-08-06) =====
    # The same gap as with the eye, one phase earlier.  The docstring above assumes ~7 GB per build
    # ("64 workers under a 450G cap leaves ~7 GB per build -- ample"), but NOTHING ever
    # checked whether the actual ceiling allows it: `parallel` hangs only on LOOP_PARALLEL
    # and the core count.  Measured: hist1k0701 with LOOP_PARALLEL=20 in a 120G scope = 6 GB
    # per build, and the 01.07. state (CONFORMER_SEATING, cap 8->24) builds more conformers per
    # system than today's -- OOM after 45 min, three lines of log, not a single result.
    # The user drew the lesson on 01.08.: more memory did NOT help the fourth time;
    # right was to shrink the WORK.  So the loop now shrinks it itself instead
    # of relying on the caller having the ceiling in their head.
    # ⚠ 2026-08-09 CORRECTED.  Here stood 7.0 with the comment "the number from the docstring,
    # not guessed" -- but the docstring itself was an estimate, and NOBODY ever
    # re-measured.  Measured on 49 live builds: p50 0.28 G, p90 0.32 G, max 0.36 G.
    # The divisor was thus about 20x too large and pressed build parallelism in EVERY run
    # since 06.08. down to a twentieth: 180G scope -> 20 instead of 400 builds, and
    # the machine sat at 14 % load while measurements ran for days.  That is the same
    # error class as everywhere this week -- a number that looked like a measurement.
    #
    # The OOM of 06.08. (hist1k0701, ~6 G per build) was real nonetheless: it ran on the
    # 01.07. state with the CONFORMER_SEATING cap 8->24, which builds a multiple of the conformers.
    # Peak demand therefore hangs on the STATE and on the tail, not on the median -- hence
    # the default sits at 1.5 G (roughly 5x the measured p90, with room for the tail) and
    # not at 0.32.  Every run writes its own distribution to buildmem_<label>.json;
    # LOOP_BUILD_CHUNK_GB sets the divisor for a deliberately differently sized run.
    _BUILD_CHUNK_GB = float(os.environ.get("LOOP_BUILD_CHUNK_GB", "1.5"))
    _cg = _cgroup_mem_limit_gb()
    if _cg:
        _mem_par = max(1, int(_cg * 0.8 / _BUILD_CHUNK_GB))
        if _mem_par < parallel:
            print(f"[loop] build fan-out {parallel} -> {_mem_par}: cgroup ceiling {_cg:.0f}G at "
                  f"~{_BUILD_CHUNK_GB:.2f}G per build. An OOM-killed archive is incomplete, "
                  f"not empty -- better slower than unusable after the fact.")
            # ⚠ 14.08.2026: SAY WHAT WOULD HAVE BEEN MISSING.  For months this line has
            # cut parallelism to a third while only reporting THAT it does so.  Whoever
            # starts the run does not see the core count and does not work out the needed
            # ceiling in their head -- the census therefore stood by default at 80G = 42
            # builds.  The divisor is the OOM reserve and stays; what is missing is the
            # CEILING, and it costs nothing as long as RAM is free.
            _need = _BUILD_CHUNK_GB * parallel / 0.8
            print(f"[loop]    -> the full {parallel} builds would need "
                  f"--mem {_need:.0f}G (capped.sh) instead of {_cg:.0f}G. The divisor is the "
                  f"OOM reserve, not the fault: do NOT lower it, raise the ceiling.")
            parallel = _mem_par
    items=[]
    for ln in open(pool):
        ln=ln.strip()
        if not ln: continue
        rid, smi = (ln.split("|",1)+[""])[:2] if "|" in ln else (ln.split()[0], ln.split()[0])
        items.append((rid, smi or rid))
    if nsystems and nsystems > 0 and len(items) > nsystems:
        # ⛔ 2026-08-18: THE HEAD SLICE WAS STABLE, BUT NOT A SAMPLE — and it deterministically
        #    killed living axes.
        #
        #    The old comment said: "the pools are in a fixed order, so the first n are a
        #    stable sample".  Stable yes, sample no.  MEASURED: pool_6000,
        #    pool_full_10000 and pool_full_1000 have THE SAME first 24 entries
        #    (24 of 24 identical).  Every reach probe of the project has therefore always
        #    tested the same fixed test set.
        #
        #    Consequence: a mechanism with a minority population does NOT fail with a
        #    probability, but ALWAYS.  Example from the same day:
        #    _stereocenter_enum attaches frames in 436 of 9598 systems (4.54 %) --
        #    of the 24 probe systems it hits EXACTLY ONE.  `stereoff6k` died of
        #    "REACH 0/24", and a restart would have delivered the same result.
        #
        #    CORRECTION: draw evenly over the WHOLE pool instead of cutting off the front.
        #    Stays fully deterministic (no RNG, same order, same
        #    cost) -- just representative now.  `spread=False` keeps the head slice
        #    for --nsystems, where "the first n" is the intended meaning.
        if spread:
            _n0 = len(items)                       # remember BEFORE the reassignment
            _step = _n0 / float(nsystems)
            items = [items[int(i * _step)] for i in range(nsystems)]
            print(f"[loop] build: {nsystems} of {_n0} systems drawn EVENLY distributed "
                  f"(step {_step:.1f}) -- no head slice, otherwise the probe "
                  "would be the same fixed test set in every run")
        else:
            print(f"[loop] build: pool cut to the first {nsystems} of {len(items)} systems (nsystems)")
            items = items[:nsystems]
    tally={"ok":0,"empty":0,"timeout":0,"fail":0}
    status={}   # rid -> ok|empty|timeout|fail.  Without this, build_lost cannot tell a LOAD-DEPENDENT
                # timeout (re-measure) from a REAL construction failure (fix the root).
    # SYSTEMS x THREADS ~= CORES.  A 120-system pool wants many single-threaded builds; a ONE-system
    # probe wants one build with the whole box -- that is why TMC196695 sat at 1.5% load.  Threads inside
    # a build only pay off with DELFIN_FFFREE_DET_CLASSIFY_PAR (private mol copies); without it the
    # classification is serial by design and extra threads buy nothing.
    _cores = max(1, (os.cpu_count() or 8) - 8)
    _tpb = int(os.environ.get("LOOP_THREADS_PER_BUILD", "0")) or \
        max(1, min(64, _cores // max(1, min(parallel, len(items) or 1))))
    _benv = {**os.environ, "LOOP_THREADS_PER_BUILD": str(_tpb)}

    # ARMS.  Default is the one arm the caller asked for; an --ab caller passes BOTH so they
    # share ONE queue.  Sequential arms pay the tail twice: measured on bandsAB, 939 of 1000
    # systems were done while 61 macrocycles held 300 build slots idle, and the candidate
    # arm could not start until they finished.  Interleaved, both arms chew their slow
    # systems simultaneously and the tail is paid once.  Each arm keeps its own out-dir,
    # flags, tally and status file -- only the QUEUE is shared, so the byte partition that
    # follows is untouched.
    _cache_hits = []
    _arms = list(arms) if arms else [(out, on, off, label)]
    tallies = {(a[3] or ""): {"ok": 0, "empty": 0, "timeout": 0, "fail": 0} for a in _arms}
    # ===== MEMORY LIMIT PER SYSTEM (05.10.2026, LOOP_PER_BUILD_MEM_GB; unset = OFF) =========
    # probe20k_v2 (20000 systems, champion, build-only) died THREE times to the OOM killer of the
    # capped.sh cgroup (150/450G, 120/650G, 60/700G): ONE system devoured hundreds of GB, and the
    # kernel killed the whole run -- including builds long finished but not
    # written yet (build_<label>.json only appears at the end).  For the freeze-build of the
    # whole batch that is a blocker.
    # With LOOP_PER_BUILD_MEM_GB=<G> the parent process watches the RSS of the build process
    # (including descendants) and terminates it on exceeding.  Status "oom" -- the same
    # design as "timeout": no file, no abort of the run, counted in build_<label>.json
    # and buildtime_<label>.json, and in the comparison treated like a time limit as CENSORING
    # (machine budget, not a capability loss), but reported separately.
    # ⚠ Why a watcher in the parent process and not systemd-run per build: a dedicated
    #   --user scope does NOT hang under the capped.sh cgroup -- it would bypass the outer
    #   ceiling.  RLIMIT_AS breaks numpy/BLAS arenas long before the real load.
    # ⚠ Unset: no "oom" key in the tally, the same run() call as before --
    #   byte-identical behaviour.
    try:
        _mem_lim_gb = float(os.environ.get("LOOP_PER_BUILD_MEM_GB") or 0) or None
    except ValueError:
        _mem_lim_gb = None
    _oom_seen = {}
    if _mem_lim_gb is not None:
        for _tl in tallies.values():
            _tl["oom"] = 0
        tally["oom"] = 0
        print(f"[loop] MEMORY LIMIT PER SYSTEM: {_mem_lim_gb:g} G RSS (LOOP_PER_BUILD_MEM_GB) -- "
              f"above that status 'oom', like a time limit; the run continues")
    statuses = {(a[3] or ""): {} for a in _arms}

    # PER-SYSTEM BUILD TIME.  Nothing in this loop recorded how long a system takes -- not in
    # the tally, not in the rows, nowhere.  So "the exotic tail is too slow" has been a task
    # for weeks with no number attached; a straggler holding 300 idle build slots was
    # invisible until somebody watched `ps`; and a speedup could not be shown to BE one.
    # User 2026-07-31: "faster speed at the same quality is also a gain" -- and it
    # is the safest kind, because byte-identical output in less time is strictly better by
    # proof, with no gate risk. Measuring it is the precondition for any of it.
    _times = {}
    _fires = {}          # (arm, rid) -> {"file.py:line": hits}; only under LOOP_FIRE_TRACE
    _peaks = {}          # (arm, rid) -> peak RSS of the build in GB (always, costs nothing)
    # (arm, rid) -> counters of the two take-back gates (`_refine_gate.ZAEHLER`).
    # ⚠ THIRD ATTEMPT FOR THE SAME CHANNEL (01.09.2026).  (1) INFO log: stands
    #   in 0 of 2031 logs.  (2) raised to WARNING: NO builder warning
    #   reaches the run log at all, `mirror_enum` included.  (3) counters into the
    #   builder's JSON line -- it arrives here, but the parser below fetched only
    #   `cached`, `fire`, `peak_gb`, `status` out and THREW the rest away.  Without
    #   this line `rg` would have been the third silent channel, and the zero would
    #   again have meant nothing.
    _rgs = {}

    # ===== THE TRACE SINK: WHERE A TRACE ARRIVES (26.08.2026) ============================
    # To this day NO build trace had a destination.  The output of the build process is read
    # here in exactly two ways:
    #   * stderr  -- saved only under `--debug <rid>`, otherwise discarded;
    #   * stdout  -- only lines that start with "{" (the status line).
    # Everything else falls away.  `DELFIN_FFFREE_PUCKER_TRACE` prints "[pucker] ..." on
    # stdout and "[pucker-trace] ..." via logging on stderr -- measured on 10 really
    # built systems NONE of it arrived.  The trace stood in three active QUEUE lines
    # and delivered nothing; that looked like "the condition never fires".
    #
    # Hence a FILE DESTINATION here.  Default: as soon as any trace variable is on, the
    # otherwise discarded output moves to results/trace_<run>.log, one line per hit, with
    # ARM and REFCODE in front -- without the two, a trace over 6000 systems is a cloud
    # without an address.  LOOP_TRACE_SINK=<path> moves the destination elsewhere,
    # LOOP_TRACE_SINK=off switches the sink off.
    # ⚠ CHANGES NO NUMBER.  Only what used to be thrown away is written;
    #   no status value, no tally, no verdict hangs on it.  Every error while
    #   writing is swallowed -- a log line must never kill a build.
    # ⚠ FILTERED AND CAPPED, and both stand at the head of the file: only lines with "["
    #   (that is how ALL trace lines look from DELFIN's side, checked examples "[pucker] ..." and
    #   "[pucker-trace] ..."), at most LOOP_TRACE_MAX_LINES per system and arm.
    #   LOOP_TRACE_ALL=1 takes every line.  Where truncation happened, it stands in the file --
    #   a silent cap would be here the same fault as a silent trace.
    import threading as _thr
    _trace_lock = _thr.Lock()
    _trace_on = _traces_active(_benv)
    _trace_sink = None
    _trace_all = os.environ.get("LOOP_TRACE_ALL", "0") == "1"
    try:      # a crooked environment variable must not kill a build in the first second
        _trace_max = max(1, int(os.environ.get("LOOP_TRACE_MAX_LINES") or 200))
    except ValueError:
        _trace_max = 200
    _sink_env = os.environ.get("LOOP_TRACE_SINK", "")
    if _trace_on and _sink_env.lower() not in ("off", "0", "none"):
        try:
            if _sink_env:
                _trace_sink = Path(_sink_env)
            else:
                _l0 = (label or (_arms[0][3] if _arms else "") or "run")
                _l0 = _l0[:-4] if _l0.endswith("_off") else (_l0[:-3] if _l0.endswith("_on") else _l0)
                _trace_sink = RESULTS / f"trace_{_l0 or 'run'}.log"
            _trace_sink.parent.mkdir(parents=True, exist_ok=True)
            with open(_trace_sink, "a") as _fh:
                _fh.write(f"# ==== SPUR {_tmod.strftime('%Y-%m-%dT%H:%M:%S')} "
                          f"arme={[a[3] or '-' for a in _arms]} systeme={len(items)}\n"
                          f"# aktive Spur-Variablen: "
                          + ", ".join(f"{k}={_benv.get(k)}" for k in _trace_on) + "\n"
                          f"# Filter: " + ("ALLE Zeilen (LOOP_TRACE_ALL=1)" if _trace_all
                                           else "Zeilen mit '['")
                          + f", hoechstens {_trace_max} je System und Arm\n"
                          f"# Spalten: arm <tab> refcode <tab> quelle <tab> zeile\n")
            print(f"[loop] TRACE ACTIVE ({', '.join(_trace_on)}) -> {_trace_sink}  "
                  f"(build cache is OFF for these systems -- a cache hit does not build "
                  f"and cannot fire)")
        except Exception as _te:
            print(f"[loop] ⚠ trace sink not writable ({type(_te).__name__}: {_te}) -- "
                  f"the run continues, but the trace is blind again.")
            _trace_sink = None

    def _trace_write(a_lbl, rid, r):
        if _trace_sink is None:
            return
        try:
            _rows = [("err", l) for l in (r.stderr or "").splitlines()]
            _rows += [("out", l) for l in (r.stdout or "").splitlines()
                      if not l.startswith("{")]
            if not _trace_all:
                _rows = [(s, l) for s, l in _rows if "[" in l]
            if not _rows:
                return
            _cut = len(_rows) - _trace_max
            _rows = _rows[:_trace_max]
            _txt = "".join(f"{a_lbl or '-'}\t{rid}\t{s}\t{l}\n" for s, l in _rows)
            if _cut > 0:
                _txt += (f"{a_lbl or '-'}\t{rid}\tcut\t... {_cut} weitere Zeilen "
                         f"GEKUERZT (LOOP_TRACE_MAX_LINES={_trace_max})\n")
            with _trace_lock:
                with open(_trace_sink, "a") as _fh:
                    _fh.write(_txt)
        except Exception:
            pass          # a log line must never kill a build

    def _b(rid, smi, a_out, a_on, a_off, a_lbl):
        _t0 = _tmod.time()
        _dbg = bool(debug) and (debug == "all" or debug == rid)
        _env = {**_benv, "DELFIN_TRACE_SEATING": "1"} if _dbg else _benv
        try:
            _cmd1 = [PY, str(one), str(ANCHOR), rid, smi, str(a_out), config, a_on, a_off, str(nmax)]
            if _mem_lim_gb is None:
                r=run(_cmd1, timeout=per_timeout, env=_env)
            else:
                r = _run_mem_capped(_cmd1, per_timeout, _env, _mem_lim_gb)
                if r is None:                      # this system's memory limit exceeded
                    _oom_seen[(a_lbl or "", rid)] = _mem_lim_gb
                    # A half-written file would be an archive that looks like a build.
                    try:
                        _px = Path(a_out) / f"{rid}.xyz"
                        if _px.exists() and _px.stat().st_mtime >= _t0:
                            _px.unlink()
                    except Exception:
                        pass
                    return "oom"
            if _dbg:
                _sfx = f"_{a_lbl}" if (a_lbl and len(_arms) > 1) else ""
                try: (RESULTS/f"debug_{rid}{_sfx}.log").write_text((r.stderr or "") + "\n--- STDOUT ---\n" + (r.stdout or ""))
                except Exception: pass
            # THE SINK.  Before the stdout filter below, because exactly that throws away everything that
            # does not start with "{" -- and that is the whole trace.
            _trace_write(a_lbl, rid, r)
            for l in r.stdout.splitlines():
                if l.startswith("{"):
                    try:
                        _j = json.loads(l)
                        # Count cache hits so the log can SAY how many systems were reused.
                        # An invisible cache is an unverifiable cache -- the same lesson as
                        # the silent fallback in U_C.
                        if _j.get("cached"):
                            _cache_hits.append(1)
                        if _j.get("fire_measured"):
                            _fires[(a_lbl or "", rid)] = _j.get("fire") or {}
                        if isinstance(_j.get("peak_gb"), (int, float)):
                            _peaks[(a_lbl or "", rid)] = _j["peak_gb"]
                        if isinstance(_j.get("rg"), dict):
                            _rgs[(a_lbl or "", rid)] = _j["rg"]
                        return _j.get("status", "fail")
                    except Exception:
                        pass
            return "fail"
        except subprocess.TimeoutExpired: return "timeout"
        except Exception: return "fail"
        finally:
            # distinct key per (arm, system) -> no lock needed, and it records the time even
            # for a timeout or a crash, which are exactly the cases worth seeing.
            _times[(a_lbl or "", rid)] = round(_tmod.time() - _t0, 2)
    with ThreadPoolExecutor(max_workers=parallel) as ex:
        futs = {}
        for rid, smi in items:                       # system-major: a slow system is in
            for (a_out, a_on, a_off, a_lbl) in _arms:  # flight for every arm at once
                futs[ex.submit(_b, rid, smi, a_out, a_on, a_off, a_lbl)] = (rid, a_lbl or "")
        for f in as_completed(futs):
            _rid, _lbl = futs[f]
            st = f.result() if f.result() in tallies[_lbl] else "fail"
            tallies[_lbl][st] += 1; statuses[_lbl][_rid] = st
    for (_ao, _an, _af, _al) in _arms:
        _k = _al or ""
        tallies[_k]["n"] = len(items)
        if _cache_hits:
            tallies[_k]["cached_total"] = len(_cache_hits)
        if _al:
            (RESULTS/f"build_{_al}.json").write_text(
                json.dumps(statuses[_k], indent=1, sort_keys=True))
            _ff = {r: h for (l_, r), h in _fires.items() if l_ == _k}
            if _ff:
                # ALSO the zeros: a system that built and was NOT hit is the actual finding
                # ("here the condition does not fire").  Whoever writes only the hits cannot
                # say afterwards whether the rest was measured or never ran at all.
                (RESULTS/f"fire_{_al}.json").write_text(
                    json.dumps(_ff, indent=1, sort_keys=True))
                # ⛔ 14.08.2026: here stood `if h` -- the dict's TRUTH VALUE.  Because above
                # the zeros are explicitly written AS WELL (and the tracer PRE-FILLS every
                # requested line with 0, see _fire_hits.setdefault), {"a": 0} is not empty
                # and counted as a hit.  The sentence three lines above and the count then
                # said the opposite of each other.  Counting runs over the
                # VALUES -- the same correction as in fire_census.report_fire.
                _hit = sorted(r for r, h in _ff.items() if any((h or {}).values()))
                print(f"[loop] FIRE TRACE {_al}: {len(_hit)} of {len(_ff)} built systems "
                      f"meet the condition -> results/fire_{_al}.json")
            _pk = sorted(v for (l_, r), v in _peaks.items() if l_ == _k)
            if _pk:
                # THE NUMBER THAT CAPS THE PARALLELISM -- measured now instead of guessed.
                (RESULTS/f"buildmem_{_al}.json").write_text(json.dumps(
                    {r: v for (l_, r), v in sorted(_peaks.items()) if l_ == _k},
                    indent=1, sort_keys=True))
                _q = lambda x: _pk[min(len(_pk) - 1, int(x * len(_pk)))]
                print(f"[loop] build mem {_al}: n={len(_pk)} p50={_q(0.5):.2f}G "
                      f"p90={_q(0.9):.2f}G p99={_q(0.99):.2f}G max={_pk[-1]:.2f}G "
                      f"(the brake's divisor was {_BUILD_CHUNK_GB:.2f}G)")
            # THE TAKE-BACK GATES, MADE VISIBLE (01.09.2026).  `keep_better` has existed
            # for weeks and in 2031 runs NEVER left a line -- its effect was assumed,
            # never seen.  Here it stands.
            # ⚠ `ran` separate from `hit`: a zero at `ran>0` means
            #   "checked and nothing found", a zero at `ran==0` means
            #   "the gate never ran".  Without the separation the zero is unreadable, and
            #   exactly that is what sank addroot3 and addroot4.
            _rg = [v for (l_, r), v in _rgs.items() if l_ == _k]
            if _rg:
                # ⚠ print ALL keys that arrive -- not a fixed list.
                #   MEASURED 01.09. 13:50: I had put `dual_parse_gelaufen` and
                #   `dual_sig_kollision` into the counter, but this line
                #   formatted only the four `keep_*`.  The values arrived and were
                #   still invisible -- the same channel fault as in the morning, just
                #   one step later.  A fixed format list is a channel that
                #   falls silent again on the next counter.
                _alle = sorted({kk for d in _rg for kk in d})
                _sum = {kk: sum(int(d.get(kk) or 0) for d in _rg) for kk in _alle}
                # ⚠ 08.09.2026: the fixed format list repeated exactly the fault the comment
                #   above warns about -- `keep_better_geprueft` would have arrived and been
                #   swallowed again by `_rest` (only non-`keep_` keys).  Now
                #   the CHECKED number stands in the line, and everything else with a `keep_`
                #   prefix the list does not know is printed anyway.
                #   WHY: "0 taken back of 0 checked" means "the gate never saw anything"
                #   (wiring), "0 of 500 checked" means "checked and nothing found"
                #   (criterion).  Exactly at this distinction picopret6k got stuck:
                #   905 calls, 0 take-backs, and the number in between was invisible (#392/#393).
                _keep_gezeigt = {"keep_better_zurueck", "keep_better_gelaufen",
                                 "keep_better_geprueft", "keep_all_wieder", "keep_all_gelaufen"}
                print(f"[loop] TAKE-BACK GATES {_al}: keep_better {_sum.get('keep_better_zurueck',0)} "
                      f"Frame(s) taken back of {_sum.get('keep_better_geprueft',0)} checked "
                      f"in {_sum.get('keep_better_gelaufen',0)} calls | "
                      f"ADD-never-replace {_sum.get('keep_all_wieder',0)} restored in "
                      f"{_sum.get('keep_all_gelaufen',0)} calls "
                      f"({len(_rg)} of {len(items)} systems reported)")
                _keep_rest = {kk: vv for kk, vv in _sum.items()
                              if kk.startswith("keep_") and kk not in _keep_gezeigt}
                if _keep_rest:
                    print(f"[loop] TAKE-BACK GATES {_al} further counters: {_keep_rest}")
                _rest = {kk: vv for kk, vv in _sum.items() if not kk.startswith("keep_")}
                if _rest:
                    print("[loop] COUNTERS %s: %s" % (_al, "  ".join(
                        f"{kk}={vv}" for kk, vv in sorted(_rest.items()))))
            # SAY THE CENSORING OUT LOUD.  A time limit that shears off the normal tail looks
            # in every statistic afterwards like a construction failure -- and `build_lost`
            # is a hard term of the landing gate.  Until 09.08. the limit stood at 900 s
            # and thus hit 20-39 % of every pool without a single line naming it.
            _n_to = tallies[_k].get("timeout", 0)
            if _n_to:
                _frac = 100.0 * _n_to / max(1, tallies[_k].get("n") or len(items))
                print(f"[loop] ⚠ TIME LIMIT {_al}: {_n_to} builds ({_frac:.1f} %) cut at the "
                      f"limit of {per_timeout} s.  That is CENSORING, not construction "
                      f"failure -- and it does not hit the arms symmetrically."
                      + ("  At this rate the verdict is questionable: raise LOOP_PER_TIMEOUT."
                         if _frac >= 10.0 else ""))
            _n_oom = tallies[_k].get("oom", 0)
            if _n_oom:
                _oo = sorted(r for (l_, r) in _oom_seen if l_ == _k)
                print(f"[loop] ⚠ MEMORY LIMIT {_al}: {_n_oom} builds at {_mem_lim_gb:g} G RSS "
                      f"aborted (status 'oom', like a time limit CENSORING): "
                      + ", ".join(_oo[:20]) + (" ..." if len(_oo) > 20 else ""))
            _tt = {r: s for (l_, r), s in _times.items() if l_ == _k and s is not None}
            if _tt:
                (RESULTS/f"buildtime_{_al}.json").write_text(
                    json.dumps(_tt, indent=1, sort_keys=True))
                _v = sorted(_tt.values())
                _tot = sum(_v)
                _top = sorted(_tt.items(), key=lambda kv: -kv[1])[:5]
                # The tail is the whole story, so print the SHARE it eats, not just a max:
                # if the slowest 1 % carry a third of the wall clock, that is where a speed
                # fix pays and where a straggler blocks the queue.
                _n = len(_v); _p = lambda q: _v[min(_n - 1, int(q * _n))]
                _slow1 = sum(_v[int(0.99 * _n):]) / max(_tot, 1e-9)
                print(f"[loop] build time {_al}: n={_n} total={_tot/3600:.2f}h "
                      f"p50={_p(0.5):.1f}s p90={_p(0.9):.1f}s p99={_p(0.99):.1f}s "
                      f"max={_v[-1]:.0f}s | slowest 1 % eat {100*_slow1:.0f} % of the wall clock")
                print(f"[loop]   slowest: " + ", ".join(f"{r}={s:.0f}s" for r, s in _top))
                # PERSIST (2026-08-04).  Until today these times were printed and thrown away, so
                # no two runs could ever be compared on SPEED.  That is how TMC004223/TMC099617 slipped:
                # on 2026-07-01 they did not even reach the five slowest of their pool, today they
                # exceed 3600 s and are lost as build_lost_timeout -- a capability loss whose
                # MECHANISM (construction got slower) was invisible because the evidence was never
                # written down.  Cost of keeping it: one small json per arm.
                # ⚠ Times are LOAD-DEPENDENT.  This is deliberately DATA, not a gate term: a
                # blocking term on a quantity that swings with machine load would either be noise
                # or block everything.  Persist first, calibrate a band later on real pairs.
                try:
                    (RESULTS/f"buildtime_{_al or (label or 'run')}.json").write_text(
                        json.dumps({r: s for r, s in _tt.items()}, indent=0, sort_keys=True))
                except Exception:
                    pass
    if arms:
        return tallies                                # {label: tally} for the multi-arm call
    tally.update(tallies[label or ""])
    return tally

def setup_view(label, affected, arc_off, arc_on):
    """HARD, PERMANENT viewing layout (user 2026-07-16: "everything hard into the loop", "always so that
    I can look at everything. 120 1000 all of it").  After every --ab run, COPY the built manifolds into
    ANSCHAUEN/<label>/ INSIDE MANTA2 so they survive the next same-label rmtree and open trivially in
    ase gui / Mercury.  COPIES, never symlinks (durable across rebuilds).  Layout:
      alle_gebaut/                every candidate(on) manifold = the whole constructed space ("everything")
      vorher_baseline/ nachher_kandidat/ kristall/   the affected systems: #19 vs candidate vs real crystal
      LISTE.txt (affected, biggest additive Δframes first) · anschauen.sh <RID> · README.txt
    Baked in so the layout never drifts with ad-hoc scripting."""
    import shutil
    vd = ANSCHAUEN / label
    shutil.rmtree(vd, ignore_errors=True)
    d_all, d_pre, d_post, d_cry = vd/"alle_gebaut", vd/"vorher_baseline", vd/"nachher_kandidat", vd/"kristall"
    for d in (d_all, d_pre, d_post, d_cry):
        d.mkdir(parents=True, exist_ok=True)
    def _nf(p):   # frame count = xyz atom-count headers (a line that is a lone integer)
        try: return sum(1 for l in open(p) if l.strip().isdigit())
        except Exception: return 0
    for p in Path(arc_on).glob("*.xyz"):
        try: shutil.copy2(p, d_all/p.name)
        except Exception: pass
    rows = []
    for rc in affected:
        fo, fn, fc = Path(arc_off)/f"{rc}.xyz", Path(arc_on)/f"{rc}.xyz", CCDC/f"{rc}.xyz"
        if fo.exists():
            try: shutil.copy2(fo, d_pre/f"{rc}.xyz")
            except Exception: pass
        if fn.exists():
            try: shutil.copy2(fn, d_post/f"{rc}.xyz")
            except Exception: pass
        if fc.exists():
            try: shutil.copy2(fc, d_cry/f"{rc}.xyz")
            except Exception: pass
        rows.append((rc, _nf(fo), _nf(fn)))
    rows.sort(key=lambda r: -(r[2]-r[1]))
    (vd/"LISTE.txt").write_text("".join(f"{rc}\tvorher={a}\tnachher={b}\tdelta={b-a:+d}\n" for rc,a,b in rows))
    (vd/"anschauen.sh").write_text(
        "#!/usr/bin/env bash\n"
        "# bash anschauen.sh <REFCODE>   -- Kristall + vorher(#19) + nachher(Kandidat) in ase gui\n"
        'RID=${1:?"usage: bash anschauen.sh REFCODE  (siehe LISTE.txt)"}\n'
        f'D="{vd}"\n'
        '[ -f "$D/kristall/$RID.xyz" ] && ase gui "$D/kristall/$RID.xyz" &\n'
        'ase gui "$D/vorher_baseline/$RID.xyz" &\n'
        'ase gui "$D/nachher_kandidat/$RID.xyz" &\nwait\n')
    (vd/"README.txt").write_text(
        f"DELFIN -- gebaute Strukturen, Lauf '{label}' (alles in MANTA2, mit eigenen Augen anschaubar)\n"
        f"  alle_gebaut/       {len(list(d_all.glob('*.xyz')))} x <RID>.xyz = jedes System (Kandidat-Bau, ganzes Manifold)\n"
        f"  vorher_baseline/   die {len(affected)} geaenderten Systeme, Baseline #19\n"
        f"  nachher_kandidat/  dieselben mit dem Kandidaten-Fix\n"
        f"  kristall/          der echte CCDC-Kristall (die Wahrheit)\n"
        f"  LISTE.txt          geaenderte Systeme, groesster additiver Effekt (delta=+N Frames) zuerst\n"
        f"  bash anschauen.sh <RID>   oeffnet Kristall+vorher+nachher nebeneinander (ase gui, X-Display)\n"
        f"  VERDIKT.md         was das AUGE pro System sagt (jede Achse OFF->ON) -- bestaetige es gegen die xyz!\n"
        f"  Jede .xyz = ganzes Isomer x Konformer Manifold (Frames; Pfeiltasten). Sonst: xyz -> Mercury/Avogadro.\n")
    # EYE VERDICT next to the build-vs-crystal xyz so a HUMAN can CONFIRM the eye caught what it should
    # (user 2026-07-18: "add more of my eye to catch Goodhart ... always build eye packages so
    # I can confirm it").  BAKED IN -> every --ab emits it; a regression the human sees where the eye
    # said never-worse == a blindspot to wire as a NEW axis.  No ad-hoc per-system scripting -- one path.
    import json as _json
    def _load_rows(lbl):
        try: return {r.get("rid"): r for r in _json.loads((RESULTS/f"rows_{lbl}.json").read_text()) if isinstance(r, dict)}
        except Exception: return {}
    _ro, _rn = _load_rows(f"{label}_off"), _load_rows(f"{label}_on")
    _AX = ["org_bond_bv_sev","coord_angle_bv_sev","donor_angle_bv_sev","graph_geom_bv_sev","ml_len_bv_sev",
           "conj_planar_bv_sev","arrangement_bv_sev","torsion_bv_sev","linear_centre_bv_sev","hydride_bv_sev","elec_bv_sev"]
    def _sev(r):   # residual badness of the ON build -> worst-first sort
        if not r: return -1.0
        s = float(r.get("n_broken_frames",0) or 0)*3 + max(0.0,100-float(r.get("isomer_coverage_pct",100) or 100))/20.0
        for a in _AX:
            try: s += float(r.get(a,0) or 0)
            except Exception: pass
        return s
    _vl = ["# VERDIKT -- was das AUGE pro System sagt (bestaetige gegen vorher/nachher/kristall)\n#\n"
           "# Oeffne  bash anschauen.sh <RID>  (vorher_baseline + nachher_kandidat + kristall) und BESTAETIGE:\n"
           "#   Auge 'besser' + du siehst besser             -> bestaetigt (kein Goodhart)\n"
           "#   Auge 'never-worse' + du siehst wo schlechter -> BLINDSPOT -> sag mir die Achse -> wir bauen sie ein\n"
           "# Sortiert: hoechste Rest-Schwere im Kandidaten (ON) zuerst.\n\n"]
    for rc in sorted(affected, key=lambda r: -_sev(_rn.get(r))):
        o, n = _ro.get(rc,{}), _rn.get(rc,{})
        _vl.append(f"## {rc}   [Rest-Schwere ON: {_sev(n):.1f}]\n")
        for k in ["n_broken_frames","best_valid_rmsd","isomer_coverage_pct","n_isomers_missing",
                  "ccdc_isomer_realized","ccdc_pucker_realized","ccdc_backbone_realized"]+_AX:
            vo, vn = o.get(k), n.get(k)
            if vo is not None or vn is not None: _vl.append(f"  {k:22} OFF {vo} -> ON {vn}\n")
        _vl.append("\n")
    (vd/"VERDIKT.md").write_text("".join(_vl))
    try: os.chmod(vd/"anschauen.sh", 0o700)
    except Exception: pass
    print(f"[loop][ansehen] {ANSCHAUEN}/{label}/ : alle_gebaut={len(list(d_all.glob('*.xyz')))}, "
          f"vorher/nachher/kristall={len(affected)} systems (in MANTA2, viewable with the eye)")

def score_ccdc(archive, label):
    out = RESULTS/f"rmsd_{label}.csv"
    # A0 hardening: restrict the CSD reference to refcodes present in the archive
    # (else the scorer scans all 307k clean_v2 per call). Raise per-refcode timeout.
    rids=[p.stem for p in Path(archive).glob("*.xyz")]
    csdsub=RESULTS/f"_csdsub_{label}"; shutil.rmtree(csdsub, ignore_errors=True); csdsub.mkdir(parents=True, exist_ok=True)
    nref=0
    for rid in rids:
        src=CCDC/f"{rid}.xyz"
        if src.exists():
            try: (csdsub/f"{rid}.xyz").symlink_to(src); nref+=1
            except: pass
    csd_arg = csdsub if nref else CCDC
    run([PY, str(SCORER), "--csd-dir", str(csd_arg), "--delfin-archive", str(archive),
         "--output", str(out), "--timeout", "120"], timeout=14400)
    import csv, statistics as st
    per={}; vals=[]
    if out.exists():
        with open(out) as fh:
            lines=[l for l in fh if not l.startswith("#")]   # scorer prepends '#' summary lines
        for row in csv.DictReader(lines):
            v=row.get("rmsd_heavy") or row.get("min_rmsd")
            try:
                fv=float(v); per[row["refcode"]]=fv; vals.append(fv)
            except: pass
    return {"n":len(vals), "p50":round(st.median(vals),3) if vals else None,
            "recall_2.0":round(sum(v<2.0 for v in vals)/len(vals),3) if vals else None,
            "recall_1.5":round(sum(v<1.5 for v in vals)/len(vals),3) if vals else None,
            "per":per, "csv":str(out)}

def eye_package(archive, label, per_rmsd):
    """Un-gameable ground-truth gate: per refcode, write MANTA emitted frame-0
    THEN the CCDC crystal as a 2-frame xyz so the user clicks through and SEES
    construction vs truth. RMSD annotated in the comment."""
    eye = RESULTS/f"eye_{label}"; eye.mkdir(parents=True, exist_ok=True); n=0
    for xyzf in sorted(Path(archive).glob("*.xyz")):
        rid=xyzf.stem; crys=CCDC/f"{rid}.xyz"
        if not crys.exists(): continue
        L=xyzf.read_text().splitlines(); CL=crys.read_text().splitlines()
        try: N=int(L[0].split()[0]); CN=int(CL[0].split()[0])
        except: continue
        rr=per_rmsd.get(rid)
        with open(eye/f"{rid}.xyz","w") as fh:
            fh.write(f"{N}\n{rid} MANTA emitted frame-0  rmsd_vs_ccdc={rr}\n"+"\n".join(L[2:2+N])+"\n")
            fh.write(f"{CN}\n{rid} CCDC crystal (GROUND TRUTH)\n"+"\n".join(CL[2:2+CN])+"\n")
        n+=1
    return {"dir":str(eye), "n":n}

def detectors(archive, label, pool=None):
    out = RESULTS/f"metrics_{label}.json"
    # It printed "DETECTORS (full battery)" and passed --skip-xtb.  The battery that GATES is
    # FV.run_full inside eye._frame_gate (which has no xtb axis at all), so this aggregate is
    # informational -- but a line that names itself 'full' and is not is exactly the kind of label
    # this loop exists to distrust.  Say what ran.  LOOP_DETECT_XTB=1 turns the axis on.
    _xtb = int(os.environ.get("LOOP_DETECT_XTB", "0"))
    # THE SMILES POOL WAS NEVER PASSED (2026-07-10): the 7 topology detectors resolve a refcode to a
    # SMILES via run_all_detectors._load_pool, which read only 9 hardcoded pools -- none holding this
    # campaign's refcodes -- so topology/topodiag/cnmatch/substructure/isocoverage/bridginghapto all
    # died on "smiles not found" and the pillar reported an aggregate as if the battery were whole.
    _pool_arg = ["--smiles-pool", str(pool)] if pool else []
    _cmd = [PY, str(DETECT), str(archive), "--all"] + ([] if _xtb else ["--skip-xtb"]) + _pool_arg + \
           ["--parallel", os.environ.get("LOOP_DETECT_PARALLEL", "48"), "--output", str(out)]
    r = run(_cmd, timeout=7200)
    return str(out) if out.exists() else f"(detectors failed: {r.stderr[-200:]})"

def _roundtrip_enabled(a) -> bool:
    """ONE place that decides whether the round-trip pillar may run.

    THE HOLE (found 2026-07-30, 22:40).  The User deactivated round-trip on 2026-07-15 after it
    leaked 935 GB and ran 1.7 days with no output, and the fix put an opt-in guard
    (LOOP_ENABLE_ROUNDTRIP) on the PILLAR call site -- but roundtrip() has THREE call sites, and the
    other two (the --ablate path and the --ab path) were still guarded by --no-roundtrip alone.
    Measured consequence: bandsAB ran --ab without --no-roundtrip, hit the unguarded door, and sat
    44 min in a ProcessPool deadlock (64 workers, all 0.0% CPU, parent in futex_wait) on its way to
    a 4h timeout -- PER ARM, so 8h per A/B, with three more A/Bs queued behind it.

    A deactivation implemented at one of three call sites is not a deactivation.  Hence one
    predicate, used by all three, so they cannot drift apart again.
    """
    # ===== 2026-08-10: ON NOW, BUT TAMED (user decision) =====
    # The reason for switching it on: the axis is a HARD conjunct of never_worse_ok
    # (loop.py:1707).  When it stands still, the gate is not strict but UNFULFILLABLE -- and
    # counted over all 595 verdicts it stood still in 161 runs.  A gate that does not say
    # "I did not measure" but "not passed" is worse than none.
    # The user's standing rule ("an instrument without a second says nothing") demands the
    # independent topology oracle especially at landing.
    #
    # WHAT HAPPENED BEFORE, so it does not happen again: on 15.07. the axis ran
    # 1.7 days without output and leaked 935 GB; on 30.07. bandsAB sat 44 min in a
    # ProcessPool deadlock (64 workers at 0 % CPU, parent in futex_wait) on the way into a
    # 4-hour timeout -- PER ARM, so 8 h per A/B, with three A/Bs queued behind it.
    # That was not a chemistry problem, it was concurrency in the subprocess.
    #
    # Tamed therefore means three things, see roundtrip():
    #   * the time limit is down to 1 h per arm (LOOP_ROUNDTRIP_TIMEOUT), not 4;
    #     the computation runs on nmax=200 systems anyway, not the whole pool
    #   * a timeout is CAUGHT instead of breaking through the whole A/B -- before, a
    #     TimeoutExpired would have taken down the entire run
    #   * it then reports "NOT MEASURED", not "failed through"
    # LOOP_ENABLE_ROUNDTRIP=0 keeps deliberately switching it off (diagnostic runs, hurry).
    return (os.environ.get("LOOP_ENABLE_ROUNDTRIP", "1") == "1"
            and not getattr(a, "no_roundtrip", False))


def roundtrip(archive, label, nmax=200, pool=None):
    """Round-trip topology pillar.  It was SILENTLY DEAD: xyz2mol_tm lives in harness/ but was not on
    the subprocess sys.path, so every run stored the string 'ModuleNotFoundError: No module named
    xyz2mol_tm' AS ITS RESULT and the loop looked like it measured a pillar it never ran.  A dead
    pillar must SHOUT, never masquerade as a value -> put harness/ on PYTHONPATH and return an explicit
    error marker the caller checks."""
    # Import root is the xyz2mol_tm REPO dir (which contains the package dir of the same name),
    # not harness/ itself -- harness/xyz2mol_tm has no __init__.py and is not importable.
    _env = {**os.environ,
            "PYTHONPATH": str(M2/"harness"/"xyz2mol_tm") + os.pathsep + os.environ.get("PYTHONPATH","")}
    _js = RESULTS/f"rt_{label}.json"      # per-system, so the pillar can enter the floor
    _cmd = [PY, str(RTTOPO), str(archive), str(nmax), "--json", str(_js)]
    if pool: _cmd += ["--smiles", str(pool)]   # the exact SMILES that were built
    # ⚠ 2026-08-10: ONE TIMEOUT MUST NOT TAKE DOWN THE WHOLE A/B.  Here stood a bare
    # run(..., timeout=14400): if the subprocess hits the ProcessPool deadlock of
    # 30.07., run() raises a TimeoutExpired that NOBODY catches -- and the complete run
    # dies after four hours, per arm.  Computation runs on nmax=200 systems, an hour
    # is ample for that; longer is no longer a slow run but the deadlock.
    _rt_to = int(os.environ.get("LOOP_ROUNDTRIP_TIMEOUT", "3600"))
    # ===== THE INNER DEADLINE BEATS THE OUTER CAP (2026-08-30) ========================
    # Until now there was only the outer cap, and it delivers EITHER everything OR nothing.
    # A single hanging system (TMC100798, directly observed: 5:41 CPU, SIGALRM
    # ineffective because get_tmc_mol computes in C) thereby took 199 finished measurements
    # with it -- and the gate reads the missing file as "not landable".
    # RT_DEADLINE sits 120 s before that: rt_topo cuts off itself, kills its workers
    # and writes what is finished, including the side file rt_<label>.meta.json with
    # n_requested/n_measured.  Whoever reads the pillar sees the partial measurement.
    # ⚠ Whoever wants the old all-or-nothing form sets RT_DEADLINE=0.
    _env.setdefault("RT_DEADLINE", str(max(60, _rt_to - 120)))
    if os.environ.get("RT_DEADLINE"):
        _env["RT_DEADLINE"] = os.environ["RT_DEADLINE"]
    # ⚠ 2026-08-30: THE TIME WATCHER KILLED ONLY THE CHILD, NEVER THE GRANDCHILD.
    # rt_topo.py itself fans out over a ProcessPoolExecutor (RT_PARALLEL,
    # default 64).  subprocess.run(timeout=) on expiry kills the DIRECT
    # subprocess -- the 64 workers below it init inherits and they live on.
    #
    # MEASURED on 30.08. after the two picop6k arms: 128 rt_topo processes with
    # ppid 1 on the machine, for 3 and 5 hours respectively.  126 of them in state S,
    # 0.2 h CPU together -- they computed nothing but released nothing.  The
    # last checkpoint came from minute 11 of the first run.  Two full pools,
    # one per arm, exactly as many as RT_PARALLEL says.
    #
    # ⇒ Own process group (start_new_session) and on expiry kill the WHOLE group.
    #   Otherwise every failed round trip leaves 64 orphans per arm,
    #   and the next runs inherit a machine that is already occupied -- the
    #   failure reproduces itself.  (Task #65: 320 orphans over 6 days.)
    import signal as _sig
    try:
        _p = subprocess.Popen(_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              text=True, env=_env, start_new_session=True)
    except Exception as _e:
        print(f"[loop][rt] ⚠ {label}: round trip not executable ({type(_e).__name__}) -- "
              f"NOT MEASURED.  The run continues.")
        return "PILLAR_DEAD: %s" % type(_e).__name__
    try:
        _so, _se = _p.communicate(timeout=_rt_to)
    except subprocess.TimeoutExpired:
        _n_killed = 0
        try:
            _pgid = os.getpgid(_p.pid)
            os.killpg(_pgid, _sig.SIGKILL)
            _n_killed = 1
        except Exception:
            try: _p.kill()
            except Exception: pass
        try: _p.communicate(timeout=60)
        except Exception: pass
        print(f"[loop][rt] ⚠ {label}: round trip aborted after {_rt_to} s -- the axis is "
              f"NOT MEASURED for this arm, not failed through.  (Known failure: "
              f"ProcessPool deadlock in the scorer, 30.07.)  The run continues.")
        _pg_txt = ("Prozessgruppe mitgetoetet -- keine Waisen." if _n_killed else
                   "Prozessgruppe NICHT erreichbar -- auf Waisen pruefen: pgrep -f rt_topo.py")
        print(f"[loop][rt]    {_pg_txt}")
        return "PILLAR_TIMEOUT: %ds" % _rt_to
    except Exception as _e:
        try: os.killpg(os.getpgid(_p.pid), _sig.SIGKILL)
        except Exception: pass
        print(f"[loop][rt] ⚠ {label}: round trip not executable ({type(_e).__name__}) -- "
              f"NOT MEASURED.  The run continues.")
        return "PILLAR_DEAD: %s" % type(_e).__name__
    out = (_so or "").strip()
    err = (_se or "").strip()
    if _p.returncode != 0 or not out:
        return "PILLAR_DEAD: " + (err or "no output")[-300:]
    return out[-400:]

def mogul_realism(archive, label, nmax=0):
    """5th signal (INTERNAL oracle): CCDC geometry realism over EVERY FRAME of EVERY system.

    It used to score frame-0 of the first 20 systems.  That is blind twice over: a manifold can
    have a realistic frame 0 and be unrealistic everywhere else (TMC047322: frame0=0.703 passes the
    0.70 flag, while 6 of its 8 frames sit at 0.594-0.672), and 100 of 120 systems were never
    looked at.  User 2026-07-09: "mogul must see all frames ... every frame must
    always be tested."  One CCDC process per SYSTEM (not per frame) keeps it affordable.

    Writes results/mogul_<label>.json = {rid: {n, best, median, min, n_below_0.7}} so the gate can
    apply a per-system floor instead of eyeballing an aggregate."""
    scorer = M2/"ccdc_tools"/"score_geometry_realism.py"
    import statistics as st
    from concurrent.futures import ThreadPoolExecutor, as_completed
    files = sorted(Path(archive).glob("*.xyz"))
    if nmax: files = files[:nmax]
    per={}; best_vals=[]

    # ===== PILLAR MEMOISATION (2026-07-10) ====================================================
    # DETERMINISM IS THE EFFICIENCY LEVER.  A root fix typically rebuilds <10% of a pool byte-
    # differently; the rest is byte-identical to the baseline and its Mogul score cannot have
    # changed.  So cache on the sha256 of the BUILT MANIFOLD itself.  The key IS the measured
    # object: a stale value is impossible by construction, and no flag, refcode or label can be
    # used to fake a hit.  Turns the gate from O(pool) into O(change).
    # The key must cover BOTH the subject (the manifold bytes) and the question (the scorer version).
    # Keyed on the manifold alone, a changed scorer would silently return its predecessor's answers.
    _cache = RESULTS/"cache"/"mogul"/_tool_sha(scorer); _cache.mkdir(parents=True, exist_ok=True)

    def _sha(p):
        import hashlib
        return hashlib.sha256(Path(p).read_bytes()).hexdigest()[:32]

    def _score_one(xyzf):
        # ALWAYS returns (stem, rec) where rec carries a "status".  A None used to mean three
        # different things -- CCDC has no opinion on this fixed chemistry (Te/Pt/Re), the scorer
        # crashed, the scorer timed out -- and all three collapsed to "system absent" = "clean".
        # The realism floor was therefore silent on 11/109 systems.  Now the outcome is recorded.
        # Cache: legal for a real score AND for a deterministic "unscorable" (fixed chemistry given
        # the manifold bytes + scorer version); NEVER for crash/timeout (transient).
        _cp = _cache/f"{_sha(xyzf)}.json"
        if _cp.exists():
            try:
                _c = json.load(open(_cp))
                if _c.get("status") in ("ok", "unscorable"): return xyzf.stem, _c
            except Exception: pass
        try:
            r=run([PY, str(scorer), "--all-frames", str(xyzf)], timeout=7200)
        except subprocess.TimeoutExpired:
            return xyzf.stem, {"status":"timeout", "n":0}
        d=None
        for ln in r.stdout.splitlines():
            if not ln.startswith("{"): continue
            try: d=json.loads(ln); break
            except Exception: continue
        if d is None:
            return xyzf.stem, {"status":"crash", "n":0, "stderr":(r.stderr or "")[-200:]}
        fr=[v for v in (d.get("frames") or []) if v is not None]
        if fr:
            rec={"status":"ok", "n":len(fr), "best":max(fr), "median":round(st.median(fr),3),
                 "min":min(fr), "n_below_0.7":sum(1 for v in fr if v < 0.70)}
        else:
            # scorer ran cleanly but CCDC returned no realism for any frame -> unscorable chemistry.
            rec={"status":"unscorable", "n":0, "errors":(d.get("errors") or [])[:4]}
        try: _cp.write_text(json.dumps(rec))
        except Exception: pass
        return xyzf.stem, rec

    # The pillars, not the construction, were the wall-clock wall: one CCDC subprocess after another
    # on a 384-core box.  Each call is an independent external process, so fan them out -- BUT each
    # holds the Mogul CSD distributions (~7-8G), so 64 concurrent blew the 450G cgroup on a FRESH
    # full-mogul run (2026-07-12 baseline OOM, rc=143).  Batching many systems per process gives NO
    # speedup (the cost is CCDC analyse_molecule per MOLECULE, ~minutes, not the process init --
    # benchmarked byte-equivalent, speedup 1.0), so the only safe lever is fewer concurrent processes.
    # Default 16 (16 x ~8G + manifold overhead << 450G).  Raise via LOOP_PILLAR_PARALLEL only when
    # memory headroom is confirmed (cache-heavy runs have few live scorers and tolerate more).
    _w = int(os.environ.get("LOOP_PILLAR_PARALLEL", "16"))
    status={}
    with ThreadPoolExecutor(max_workers=_w) as ex:
        for fut in as_completed([ex.submit(_score_one, f) for f in files]):
            rid, d = fut.result()
            status[rid]=d.get("status","crash")
            if d.get("status")=="ok":
                per[rid]=d; best_vals.append(d["best"])
    # mogul_<label>.json stays scored-only (the frozen gate's input contract is byte-unchanged).
    (RESULTS/f"mogul_{label}.json").write_text(json.dumps(per, indent=1, sort_keys=True))
    # ...but the blindness is now VISIBLE alongside it: every system's outcome, not just the winners.
    (RESULTS/f"mogul_status_{label}.json").write_text(json.dumps(status, indent=1, sort_keys=True))
    _unsc=sorted(r for r,s in status.items() if s=="unscorable")
    _fail=sorted(r for r,s in status.items() if s in ("crash","timeout"))
    return {"n_total":len(status), "n_scored":len(per), "n_unscorable":len(_unsc),
            "n_failed":len(_fail), "unscorable":_unsc[:20], "failed":_fail[:20],
            "n_frames":sum(v["n"] for v in per.values()),
            "realism_best_p50":round(st.median(best_vals),3) if best_vals else None,
            "systems_with_unrealistic_frames":sum(1 for v in per.values() if v["n_below_0.7"])}

def _cgroup_mem_limit_gb():
    """The cgroup ceiling this process actually runs under, in GiB; 0.0 if unlimited/unreadable.

    capped.sh puts every job in its own systemd scope with MemoryMax, and it is THAT limit -- not
    the machine's 1511G -- which kills a run (2026-08-05: two OOM-kills of the same job at 500G and
    700G while the host sat at 374G used).  Reading it lets the eye size its fan-out to the box it
    was actually given instead of to the core count.  Returns 0.0 on anything unexpected so the
    caller keeps its old behaviour -- this must never be the reason a run refuses to start."""
    try:
        path = ""
        with open("/proc/self/cgroup") as fh:
            for ln in fh:
                if ln.startswith("0::"):
                    path = ln.strip()[3:]
        if not path:
            return 0.0
        with open(f"/sys/fs/cgroup{path}/memory.max") as fh:
            v = fh.read().strip()
        return 0.0 if v == "max" else int(v) / (1024.0 ** 3)
    except Exception:
        return 0.0


def _eye_chunkstat(rows_path) -> dict:
    """The chunk loss of this run, prepared for the stamp.

    Reads the evidence file that `_eye_validate_parallel` writes.  Returns an
    EMPTY dict when there is none -- then the run was either single-threaded
    (one chunk, the failure stands in the rc anyway) or older than
    27.08.2026.  A missing key in the stamp therefore means "unknown", not
    "zero lost"; the gate below treats the two differently."""
    try:
        p = RESULTS/f"chunkstat_{rows_path.stem}.json"
        if not p.exists():
            return {}
        d = json.load(open(p))
        return {"eye_chunks": d.get("n_chunks"),
                "eye_chunks_failed": d.get("n_chunks_failed"),
                "eye_systems_lost": d.get("n_systems_lost")}
    except Exception:
        return {}


def _eye_maschinenfaktor() -> float:
    """How much SLOWER does an eye chunk run on THIS machine right now?

    The time budget of a chunk so far scaled only with its own byte load
    relative to the chunk mean.  With equal-sized chunks this quotient is 1 --
    so the budget stood fixed at 14400 s, whether the machine was idle or ran
    472 processes on 384 cores.  Exactly that killed RVdonA on 27.08.2026.

    The factor is the overbooking (load mean per core), clipped to [1, 3]:
      * below 1 it is NEVER shortened -- an idle machine must not shrink the
        budget, otherwise this line would break existing runs;
      * above 3 it is NOT extended further -- that would be the trap of 01.08.
        ("shrink the work, do not drag in resources"): a run that is not done
        at threefold overbooking belongs in smaller chunks.

    EYE_TIMEOUT_FACTOR sets the factor by hand (for repeats of a run that
    demonstrably needs longer).  If the measurement fails, the factor is
    1.0 -- exactly the old behaviour, never worse."""
    try:
        v = os.environ.get("EYE_TIMEOUT_FACTOR", "")
        if v:
            return max(1.0, min(6.0, float(v)))
    except Exception:
        pass
    try:
        kerne = os.cpu_count() or 1
        return max(1.0, min(3.0, os.getloadavg()[0] / float(kerne)))
    except Exception:
        return 1.0


def _eye_validate_parallel(pkg, rows_path, nchunks):
    """SPEED (env EYE_PARALLEL=N): the eye's per-system validate loop is serial (1 core).  Split the
    package into N chunks, run the UNCHANGED `eye.py validate` on each chunk as a separate process in
    parallel, then MERGE the per-chunk rows JSONs.  The eye's gate logic is byte-identical (same code,
    disjoint system subsets); only the orchestration is parallel.  The aggregate summary counts are
    ADDITIVE across chunks (topo x/y, gate sum/n, incomplete), so a synthetic summary line reproduces
    the serial numbers exactly.  Returns (txt, rows_fresh, returncode, stderr) like the serial path."""
    import glob as _glob, re as _re
    from concurrent.futures import ThreadPoolExecutor
    rids = sorted(os.path.basename(p)[:-len("_ON.xyz")] for p in _glob.glob(str(pkg/"*_ON.xyz")))
    n = max(1, min(int(nchunks), len(rids) or 1))

    # ⛔ 2026-08-19: `rids[i::n]` DISTRIBUTES BY INDEX, NOT BY WORK — and it has
    #    killed the ground run twice.
    #
    #    The eye checks PER FRAME and within a chunk SERIAL.  The frame count per
    #    system scatters by orders of magnitude though: in `archive_HIST1K_268f120a`
    #    TMC112376 carries **21 719 frames**, the 25-fold of the second-largest system in the same chunk.
    #
    #    Under `rids[i::n]` it landed at n=24 AND at n=48 in `chunk3` -- chunk 3 at
    #    n=48 a subset of chunk 3 at n=24.  Both runs died there in the timeout,
    #    and the second was hopeless from the start: more fanout does not help when ONE
    #    system determines the chunk time.
    #
    #    CORRECTION, two parts:
    #    (a) DISTRIBUTE BY WORK.  File size is a cheap proxy for
    #        frames x atoms (one stat per file).  Largest first, then each into the
    #        lightest chunk so far -- classic greedy bin-packing, deterministic.
    #    (b) TIME BUDGET BY LOAD.  A flat cap of 14 400 s punished exactly the
    #        chunk that drew the heaviest system.  The budget now scales with the
    #        load share and stays at least 14 400 s.
    _size = {}
    for rc in rids:
        try: _size[rc] = (pkg/f"{rc}_ON.xyz").stat().st_size
        except Exception: _size[rc] = 0
    # ===== (d) SEPARATE CHUNK COUNT FROM CONCURRENCY (31.08.2026) ======================
    #
    # THE ROOT OF #84, and it sat one level above (b) and (c).  `nchunks` was
    # TWO things in one number: how many parts the package gets AND how many
    # of them run at once.  That number is computed above from the cgroup ceiling
    # (`ceiling_GB * 0.6 / 5.5`) -- so it hangs on free MEMORY,
    # and that hangs on what else runs on the machine.  Consequence: a full
    # machine forces FEW and thus LARGE chunks -- and the time budget notices
    # nothing of it, because it scales only with `_load[i]/_mean` and that quotient
    # is always 1 with equal-sized chunks.
    #
    # MEASURED on 31.08.2026, all on THE SAME archive (archive_aromrad6k_on,
    # 422 646 531 bytes ON over 5765 systems = 73.3 KB per system:
    #   RVD_donor_aus  run 1   cap  83G ->  8 chunks of 52.8 MB / 716 systems
    #                                          -> 8 of 8 DEAD at 14400 s
    #   RVD_donor_aus  run 2   cap 120G -> 12 chunks of 35.2 MB / 478 systems
    #                                          -> 0 dead, run complete
    #   RVR_ring7                 cap 120G -> 12 chunks of 35.2 MB -> 1 dead (the heaviest)
    #   RVR_ring7b                cap 193G -> 20 chunks of 21.1 MB -> 0 dead
    #   RVD_donor_an              cap 130G -> 20 chunks of 21.1 MB -> 0 dead
    # Same label, same archive, same eye state, run twice:
    # the ONLY difference is the chunk size, and it decides between
    # total loss and clean.  That is no longer a near overflow, it is a
    # fence at the wrong place.
    #
    # ⚠️ TWO THINGS THESE NUMBERS DO NOT EXPLAIN -- and they are therefore own
    #    causes, not this one:
    #    * RVS_sp2_alt ran with EXACTLY this geometry (12 chunks of 35.2 MB) and
    #      even 2 % more budget (14707 s) and lost ALL TWELVE.  Difference to
    #      the two clean runs of the same size: only the eye switch
    #      DELFIN_EYE_SP2_DONOR_V2=1.  It therefore belongs in another cost class
    #      and needs EYE_TIMEOUT_FACTOR, not smaller chunks.
    #    * RVBV_uni_on ran with 36 000 s (factor 2.5) at 39.3 MB per chunk and
    #      still lost 2 of 20.  More time does not heal that -- that is the
    #      straggler from #65 (TMC100798 class), against which only the split follow-up helps.
    #    ⇒ Three mechanisms, not one.  This line heals the first.
    #
    # THE CURE IS THE HOUSE RULE: SHRINK THE WORK, DO NOT DRAG IN RESOURCES.
    # Not more time (RVBV_uni_on died at 36 000 s anyway), not more memory
    # (there is none) -- but SMALLER PARTS at UNCHANGED concurrency.
    # The memory demand stays exactly the same: still at most
    # `_n_par` eye processes run, the rest wait in the queue.
    #
    # ⚠️ BY CONCHEDULE NEVER WORSE: the chunk count can only RISE, never fall.
    #    If the package already fits in `_n_par` parts under the reference, n is unchanged
    #    and the run byte-identical.  For the standard cases above (cap 120G/193G
    #    on a 6000-archive) nothing changes.
    # ⚠️ THE REFERENCE IS MEASURED, NOT CHOSEN.  35.2 MB per chunk is the largest
    #    size at which a full run came through without loss (donor_aus run 2,
    #    and ring7 at the same size lost only its heaviest).  52.8 MB was
    #    total loss.  36 MB sits just above the established safe point --
    #    that keeps the standard case (cap 120G, 13 parts) EXACTLY as today
    #    (422.6/36 = 11.7 -> 12 <= 13), and only the memory emergency is split.
    # ⚠️ OWN MEASUREMENT FAULT, recorded: I had first measured these sizes with
    #    `du -Lsm` on the chunk dirs and got 21 instead of 35 MB.  The
    #    code counts `Path.stat().st_size` of the _ON.xyz -- the archive provably
    #    holds 422 646 531 bytes.  Had I calibrated to the du number, the reference would
    #    be a factor 1.7 too small and the line would have split healthy runs.
    #    Rule: calibrate with the number the code itself uses.
    _n_par = n
    _ges = sum(_size.values())
    try: _ref_mb = float(os.environ.get("EYE_CHUNK_REF_MB", "36") or 36)
    except Exception: _ref_mb = 36.0
    _ref = int(max(1.0, _ref_mb) * 1e6)
    n = max(_n_par, -(-_ges // _ref) if _ges > 0 else _n_par)
    n = max(1, min(n, len(rids) or 1))
    if n != _n_par:
        print(f"[loop] eye: {n} chunks of ~{_ges/1e6/n:.0f} MB at {_n_par} concurrent "
              f"(memory cap allowed only {_n_par} parts, that would be "
              f"~{_ges/1e6/_n_par:.0f} MB per chunk -- reference {_ref_mb:.0f} MB)")

    _order = sorted(rids, key=lambda r: (-_size.get(r, 0), r))   # largest first, name as tiebreak
    chunks = [[] for _ in range(n)]
    _load = [0] * n
    for rc in _order:
        j = _load.index(min(_load))
        chunks[j].append(rc)
        _load[j] += _size.get(rc, 0)
    # ⚠️ (c) THE MACHINE FACTOR -- the root of #84, measured on 27.08.2026.
    #     The budget above scales with the CHUNK LOAD relative to the mean.  With
    #     evenly distributed chunks this quotient is exactly 1, so the default
    #     14400 s stands -- INDEPENDENT of whether the machine is idle or
    #     runs 472 processes on 384 cores.  That is exactly the missing
    #     term: under overload EVERY chunk runs slower, and none gets
    #     more time.  RVdonA died of it (chunks 6 and 7, "timed out after 14400
    #     seconds", zero lines from nine chunks), RVuni ran into the same wall.
    #     The objection of (b) does NOT apply here: there it was about ONE heavy
    #     chunk whose death does not cost the other 47.  Here ALL die
    #     simultaneously -- that is not a fast failure, that is four hours
    #     on eight cores for zero lines.
    #     Capped at 3x: more would be the "drag in resources" trap of 01.08.
    chunks = [sorted(c) for c in chunks]                          # sorted stable within
    #    ⚠️ (b) ONLY A SLIGHT SURCHARGE, NOT A GENEROUS ONE.  The first version
    #        scaled fully with the load and would have given TMC112376 (85 MB alone, 7.5x the mean
    #        chunk load) 90 HOURS; capped at 12 h the run would have waited TWELVE
    #        HOURS on this one chunk before merging the 47 finished ones.
    #        Both are worse than a fast failure.
    #        Right: a tight surcharge (max 1.5x) and the chunk may DIE -- the
    #        isolation below merges the rest.  A floor over 949 of 970 systems
    #        in two hours beats one over 970 in fourteen.
    _mean = (sum(_load) / float(n)) or 1.0
    _mf = _eye_maschinenfaktor()
    # ⚠️ SELF-TEST KNOB (31.08.2026).  EYE_TIMEOUT_FACTOR is clamped to [1.0 .. 6.0]
    #    -- chunk death cannot be forced in seconds with it, and
    #    a branch one cannot trigger is not testable.  EYE_CHUNK_TIMEOUT_S
    #    sets the cap DIRECTLY (seconds) and exists ONLY for that.
    #    ⛔ Do not use in production lines: it bypasses load share AND machine factor.
    _forced = 0
    try: _forced = int(os.environ.get("EYE_CHUNK_TIMEOUT_S", "0") or 0)
    except Exception: _forced = 0
    _tmo = [min(int(21600 * _mf), max(int(14400 * _mf), int(14400 * _mf * (_load[i] / _mean))))
            for i in range(n)]
    if _forced > 0:
        _tmo = [_forced] * n
        print(f"[loop] ⚠ EYE_CHUNK_TIMEOUT_S={_forced} s -- cap SET BY HAND "
              f"(self-test; load share and machine factor bypassed)")
    if max(_load) > 3 * _mean:
        print(f"[loop] eye chunks distributed by load: heaviest {max(_load)/1e6:.0f} MB against "
              f"mean {_mean/1e6:.0f} MB -- time budget there {max(_tmo)} s instead of 14400 s")

    cdirs, crows = [], []
    for ci, cr in enumerate(chunks):
        cd = pkg/f"_chunk_{ci}"; shutil.rmtree(cd, ignore_errors=True); cd.mkdir(parents=True)
        for rc in cr:
            for suf in ("_ON.xyz", "_CCDC.xyz"):
                src = pkg/f"{rc}{suf}"
                if src.exists():
                    try: (cd/f"{rc}{suf}").symlink_to(src.resolve())
                    except Exception: pass
        cdirs.append(cd); crows.append(RESULTS/f"rows_{rows_path.stem}__chunk{ci}.json")
    _mt = {cr: (cr.stat().st_mtime if cr.exists() else -1) for cr in crows}
    def _one(i):
        # ⛔ 2026-08-19: ONE FAILED CHUNK MUST NOT DISCARD 47 FINISHED ONES.
        #    The merge below skips missing chunks on its own -- but
        #    `list(ex.map(...))` let the TimeoutExpired through from the thread and aborted
        #    the function BEFORE merging.  The ground run thus lost twice 47 of 48
        #    finished chunks because of a single system (TMC112376, 21 719 frames).
        #    Now: isolate the failure, report, continue.  The affected systems
        #    then miss from the rows -- the floor computes on the INTERSECTION anyway,
        #    a few missing systems cost coverage, not validity.
        try:
            return run([PY, str(EYE), "validate", str(cdirs[i]), "ON", "--json", str(crows[i])],
                       timeout=_tmo[i])
        except Exception as _e:
            print(f"[loop] ⚠ eye chunk {i} FAILED after {_tmo[i]} s ({type(_e).__name__}) -- "
                  f"{len(chunks[i])} systems missing in rows_{rows_path.stem}, "
                  f"the other {n-1} chunks stay valid and get merged")
            class _Failed:
                returncode = 1; stdout = ""; stderr = str(_e)
            return _Failed()
    # ⚠️ `max_workers=_n_par`, NOT `n`: n is the number of PARTS, _n_par the number
    #    running at once.  If there are more parts than slots, they run in waves --
    #    the memory demand stays exactly that of the cap, the chunks get smaller.
    with ThreadPoolExecutor(max_workers=_n_par) as ex:
        rr = list(ex.map(_one, range(n)))

    # ===== A DEAD CHUNK IS RETRIED SPLIT (31.08.2026) =================================
    #
    # WHY NOT SIMPLY MORE TIME.  `RVBV_uni_on` already ran with
    # EYE_TIMEOUT_FACTOR=2.5 (36 000 s) and still lost chunks 1 and 3.  A
    # larger cap only extends the wait before the same result.
    #
    # WHAT WAS MEASURED ON 31.08., and what is NOT the cause:
    #   load spread      real chunk sizes 22·22·22·23·23 MB -- the dead ones are not heavier
    #   frame count       lost 26 on average against 22 in the archive, max 304 against 231
    #   mass              lost 75 KB against 65 KB, random
    #   system pattern    intersection of two independent failures 21 of 200 --
    #                   at a 10 % loss rate one expects 20, so pure chance
    # ⇒ No large outlier, no shared system: the dead chunk sits JUST
    #   above the budget, and file size does not track eye cost precisely enough.
    #
    # FROM THAT FOLLOWS THE FORM OF THE CURE.  With a near overflow, splitting suffices: eight
    # parts of a chunk each get the full budget and run in parallel, the
    # wall time stays about the same.  And if it is ONE pathological
    # system after all, only its eighth dies -- instead of 485 systems, 61 are lost.
    # Same pattern as RT_DEADLINE in the round trip (30.08.): rather a partial measurement
    # that identifies itself as partial, than silence over everything.
    # ⚠ Fires ONLY on failure -- without a dead chunk this block is a no-op and the
    #   run byte-identical.  EYE_CHUNK_RETRY_SPLIT=0 switches it off.
    _lost0 = [i for i, cr in enumerate(crows)
              if not (cr.exists() and cr.stat().st_mtime > _mt[cr])]
    _extra_rows = []
    try:
        _split = int(os.environ.get("EYE_CHUNK_RETRY_SPLIT", "8"))
    except Exception:
        _split = 8
    if _lost0 and _split > 1:
        print(f"[loop] ⟳ {len(_lost0)} dead chunk/chunks -- retry SPLIT into "
              f"{_split} parts each (every one with the full budget, parallel)")
        _jobs = []
        for i in _lost0:
            for j in range(_split):
                sub = chunks[i][j::_split]
                if not sub:
                    continue
                sd = cdirs[i].parent / f"{cdirs[i].name}_r{j}"
                shutil.rmtree(sd, ignore_errors=True)
                sd.mkdir(parents=True, exist_ok=True)
                for rc in sub:
                    for suf in ("_ON.xyz", "_CCDC.xyz"):
                        src = pkg/f"{rc}{suf}"
                        if src.exists():
                            try: (sd/f"{rc}{suf}").symlink_to(src.resolve())
                            except Exception: pass
                _jobs.append((sd, RESULTS/f"rows_{rows_path.stem}__chunk{i}_r{j}.json", _tmo[i]))
        def _retry(job):
            _sd, _rp, _t = job
            try:
                return run([PY, str(EYE), "validate", str(_sd), "ON", "--json", str(_rp)],
                           timeout=_t)
            except Exception as _e:
                print(f"[loop]     ⚠ Part {_sd.name} failed as well ({type(_e).__name__})")
                class _F:
                    returncode = 1; stdout = ""; stderr = str(_e)
                return _F()
        with ThreadPoolExecutor(max_workers=max(1, min(_n_par, len(_jobs)))) as _ex2:
            rr += list(_ex2.map(_retry, _jobs))
        _extra_rows = [rp for (_s, rp, _t) in _jobs]
        _geborgen = sum(1 for rp in _extra_rows if rp.exists())
        print(f"[loop] ⟳ Retry: {_geborgen} of {len(_jobs)} parts written")

    # ===== PUT THE CHUNK LOSS ON RECORD (27.08.2026) ==================================
    # To this day a dead chunk was only PRINTED ("eye chunk N FAILED").
    # No code ever read the message back -- the mandatory check "grep -c
    # FAILED must be 0" stood only in QUEUE.txt and in a human head.
    #
    # 🔑 AND THE GUARD ALREADY THERE DOES NOT COVER IT.  `_arm_row_skew` compares the
    #    arms AGAINST EACH OTHER.  If the same three chunks die in BOTH arms, the
    #    skew is exactly zero, the gate says "ok", and the verdict computes on a
    #    silently thinned population -- with `build_lost` (a HARD veto term) on
    #    systems whose row was just never written.  Symmetric loss is
    #    less visible than asymmetric, not more harmless.
    #
    # ⚠️ WHAT IS MEASURED IS THE RESULT, NOT THE EXCEPTION: a chunk counts as lost,
    #    when its rows file is NOT fresh.  That catches timeout, crash and
    #    silent failure alike -- an `except` branch catches only what raises.
    _lost = [i for i, cr in enumerate(crows)
             if not (cr.exists() and cr.stat().st_mtime > _mt[cr])]
    # ⚠️ THE LIST WAS CAPPED AT 200 AND THEREFORE UNUSABLE FOR ITS PURPOSE
    #    (noticed 28.08. at night on the ring-window pair).  There 481 systems
    #    were lost, 200 were named -- and the very purpose of this list is to allow a
    #    TARGETED follow-up on exactly these systems.  A partial list
    #    cannot do that; it only looks as if it could.  I had also
    #    read the number 481 as "all refcodes by name" and had to correct
    #    myself: a cap that does not identify itself is worse than no
    #    list.  Cost: 481 refcodes are ~4 KB -- the cap saved nothing.
    # ➕ `lost_by_chunk` new: WITHOUT the mapping one cannot check whether two
    #    arms lost THE SAME chunk.  That was exactly the first question on the
    #    ring pair, and it could be answered only over the (capped)
    #    total list.
    # ⚠️ 31.08.2026: THE RETRY MUST ENTER THE ACCOUNTING.  Without that
    #    `chunkstat` kept reporting ALL systems of the dead chunk as lost -- including those
    #    that the split follow-up just rescued.  The guard would then refuse a
    #    verdict whose lines are complete.  What is counted therefore is
    #    what IS REALLY MISSING: the systems of the dead chunk MINUS those with a
    #    fresh partial rows file.  Same rule as above -- the RESULT
    #    counts, not the exception.
    _geborgen_rcs = set()
    for _rp in _extra_rows:
        try:
            if _rp.exists():
                for _row in json.load(open(_rp)):
                    _rc = _row.get("refcode") or _row.get("rid")
                    if _rc:
                        _geborgen_rcs.add(_rc)
        except Exception:
            pass
    _lost_rcs = sorted(rc for i in _lost for rc in chunks[i] if rc not in _geborgen_rcs)
    if _geborgen_rcs:
        print(f"[loop] ⟳ {len(_geborgen_rcs)} systems rescued from dead chunks -- still missing: {len(_lost_rcs)}")
    # A chunk only still counts as open if systems are missing AFTER the retry.
    _lost = [i for i in _lost if any(rc not in _geborgen_rcs for rc in chunks[i])]
    _cap = int(os.environ.get("LOOP_CHUNKSTAT_MAX_NAMES", "20000"))
    _stat = {"n_chunks": n, "n_chunks_failed": len(_lost),
             "failed_chunks": _lost,
             "n_systems_lost": len(_lost_rcs),
             "systems_lost": _lost_rcs[:_cap],
             "systems_lost_truncated": bool(len(_lost_rcs) > _cap),
             "lost_by_chunk": {str(i): sorted(chunks[i])[:_cap] for i in _lost}}
    try:
        (RESULTS/f"chunkstat_{rows_path.stem}.json").write_text(json.dumps(_stat))
    except Exception:
        pass
    if _lost:
        print(f"[loop] ⛔ {len(_lost)} of {n} eye chunks without fresh rows -- "
              f"{_stat['n_systems_lost']} systems missing in rows_{rows_path.stem}.  "
              f"Recorded in chunkstat_{rows_path.stem}.json; --compare refuses on that.")
    # merge rows (the landing-critical output)
    # ⚠️ 31.08.2026: the partial rows files of the retry belong IN the merge --
    #    otherwise the rescued systems would be counted but not written.  They
    #    carry no `_mt` entry (they did not exist before), so here mere existence counts.
    #    mere existence.
    merged, fresh = [], False
    for cr in crows:
        if cr.exists() and cr.stat().st_mtime > _mt[cr]:
            fresh = True
            try: merged += json.load(open(cr))
            except Exception: pass
    for cr in _extra_rows:
        if cr.exists():
            fresh = True
            try: merged += json.load(open(cr))
            except Exception: pass
    # ⚠️ Exclude duplicates: a system may have only ONE row.  The split
    #    follow-up cannot by construction overlap a surviving chunk
    #    (it runs only on dead ones), but the merge should not have to assume that.
    _seen_rc, _uniq = set(), []
    for _row in merged:
        _rc = _row.get("refcode") or _row.get("rid")
        if _rc in _seen_rc:
            continue
        _seen_rc.add(_rc); _uniq.append(_row)
    merged = _uniq
    merged.sort(key=lambda x: x.get("refcode", ""))
    json.dump(merged, open(rows_path, "w"))
    # aggregate the per-chunk stdout summaries (all counts additive) into one synthetic summary block
    def _g(pat, s):
        m = _re.search(pat, s); return m.groups() if m else None
    tx = "\n".join((_r.stdout or "") for _r in rr)
    def _sumxy(pat):
        xs = ys = 0; any_ = False
        for _r in rr:
            g = _g(pat, _r.stdout or "")
            if g: xs += int(g[0]); ys += int(g[1]); any_ = True
        return (xs, ys) if any_ else None
    synth = []
    t = _sumxy(r"realistic frame EXISTS\s*:\s*(\d+)\s*/\s*(\d+)")
    if t: synth.append(f"realistic frame EXISTS : {t[0]} / {t[1]}")
    ig = _sumxy(r"isomer-completeness gap.*?:\s*(\d+)\s*/\s*(\d+)")
    if ig: synth.append(f"isomer-completeness gap : {ig[0]} / {ig[1]}")
    bt = _sumxy(r"VALID best beats champion\s*:\s*(\d+)\s*/\s*(\d+)")
    if bt: synth.append(f"VALID best beats champion : {bt[0]} / {bt[1]}")
    zb = _sumxy(r"ZERO broken frames\s*:\s*(\d+)\s*/\s*(\d+)")
    if zb: synth.append(f"ZERO broken frames : {zb[0]} / {zb[1]}")
    gsum = gn = ginc = 0.0; gany = False
    for _r in rr:
        g = _g(r"MANIFOLD GATE.*?mean\s+([\d.]+)\s+over\s+(\d+).*?sum\s+([\d.]+);\s*(\d+)\s+incomplete", _r.stdout or "")
        if g: gn += int(g[1]); gsum += float(g[2]); ginc += int(g[3]); gany = True
    if gany and gn:
        synth.append(f"MANIFOLD GATE (folded) : mean {gsum/gn:.3f} over {int(gn)} (sum {gsum:.1f}; {int(ginc)} incomplete)")
    txt = tx + "\n" + "\n".join(synth)
    return txt, fresh, max((_r.returncode for _r in rr), default=1), "\n".join((_r.stderr or "")[-200:] for _r in rr)


def _distinct_frames_copy(src: Path, dst: Path) -> int:
    """DELFIN_EYE_DISTINCT_FRAMES (#459, 17.09.2026): the eye judges DISTINCT frames.  A byte-identical
    duplicate frame (T-4-1-reembed1 == T-4-1 in 32 % of the champion arm) counted as a second clean
    frame and diluted hard_frame_frac -- so removing duplicates in a candidate arm raised the fraction
    by the denominator alone (+0.085 on totgewicht_mini).  Writes a copy of the archive file with each
    atom block once (frame numbers renumbered); returns the number of dropped frames."""
    L = src.read_text().splitlines(); i = 0; out = []; seen = set(); dropped = 0; k = 0
    while i < len(L):
        try: n = int(L[i].split()[0])
        except Exception: break
        hdr = L[i + 1] if i + 1 < len(L) else ""
        blk = "\n".join(L[i + 2:i + 2 + n])
        if blk in seen:
            dropped += 1
        else:
            seen.add(blk)
            parts = hdr.split(None, 2)
            if len(parts) >= 2 and parts[1].startswith("frame"):
                hdr = f"{parts[0]} frame{k}" + (f" {parts[2]}" if len(parts) > 2 else "")
            k += 1
            out.append(f"{n}\n{hdr}\n{blk}\n")
        i += 2 + n
    dst.write_text("".join(out))
    return dropped


def eye_validate(archive, label):
    # THE SHARP EYE IS THE DEFAULT (User 2026-07-14: "everything into the eye, everything into the gate").  The eye
    # subprocess inherits os.environ, so default these ON here (override by exporting =0):
    #   NH_STEREO           -> the prochiral +/- fold axis (ccdc_isomer_realized N-H-aware) is measured/gated.
    #   COVALENT_BONDS      -> element-dependent bonds so heavy-donor chelates aren't misread as monodentate.
    #   UNIVERSAL_LOCAL_GEOM-> every covalent heavy p-block donor (P/S/As/Se/Sb/Te/Si/Ge/Sn/B) must keep
    #     its pyramidal/bent local geometry (M-D-X > 155 deg = collapsed-to-linear = a ligand-quality defect
    #     that feeds the battery -> broken_regressed/good_regressions).  Silent on clean CCDC (0/275,
    #     weak-contact ratio-gated); the C-only precise pass was already wired -- this makes it UNIVERSAL.
    #   STEREO_G15 -> the fold sign only for CONFIGURATIONALLY STABLE stereocentres, i.e. the
    #     group-15 pnictogens, exactly the scope the BUILDER settled on 2026-07-14
    #     (delfin/manta/_stereocenter_enum.py: coordination locks their pyramidal inversion,
    #     while O/chalcogen invert essentially barrierlessly and a coordinated C-H is not this
    #     axis at all -- including them drove TMC044653 [OOOO] and TMC050021 [CC] from
    #     ccdc_isomer_realized true to FALSE).  _nh_sign was element-free, so the eye demanded a
    #     fold the chemistry forbids and the builder deliberately refuses to make.
    #     LANDED 2026-08-02 on TWO DISJOINT POOLS, no cost either time:
    #       in-sample builderAB : in_expected 661->683 (+22), ccdc_isomer_realized 764->776 (+12)
    #       holdout (disjoint)  : in_expected 639->655 (+16), ccdc_isomer_realized 722->729  (+7)
    #       n_isomers_built EXACTLY unchanged in both -- the build never moves, only the reading
    #       crystal-silence gate on the holdout: 0 systems flipped true -> not-true
    os.environ.setdefault("DELFIN_EYE_NH_STEREO", "1")
    os.environ.setdefault("DELFIN_EYE_STEREO_G15", "1")
    os.environ.setdefault("DELFIN_EYE_COVALENT_BONDS", "1")
    os.environ.setdefault("DELFIN_EYE_UNIVERSAL_LOCAL_GEOM", "1")
    #   THEORY_FOLD -> the fold axis on the THEORY side.  Left OFF here, deliberately, and the
    #     asymmetry is the reason a whole defect class is invisible: the REALISED fingerprint has
    #     carried the +/- fold since NH_STEREO (turned ON one line up, for every run), but the
    #     THEORETICAL set never has.  The eye therefore compares fold-BEARING built fingerprints
    #     against a fold-BLIND expectation.  Two consequences, both measured:
    #       (a) a crystal whose fold sign is set cannot be a member of expected_set at all --
    #           0/83 in_expected on exactly those systems against 661/800 elsewhere
    #           (2026-08-01; find_isomer_coverage.py:1068 carries the note);
    #       (b) THE EYE CANNOT SEE A MISSING FOLD.  With no folds in the theory set, a manifold
    #           holding one diastereomer scores exactly as complete as one holding both.
    #     (b) is now a measured hole, not a hypothetical.  TMC090321 (2026-08-10,
    #     archive_tpr6abl10k_champ) builds 160 frames across its three largest arrangement
    #     families -- O-trans 60, N0-trans 60, all-cis 40 -- and every single one is the ANTI
    #     fold.  The crystal is anti too (O-Mn-O 178.5 deg, the two amine N cis at 84.6 deg, each
    #     N-H pointing at a different phenolate O, H...O 2.65 / 2.57 A), so the built member is
    #     right and its (R,R)/(S,S) partner is simply absent.  The eye reported nothing.
    #     Switching this ON is what makes that hole visible.  It stays OFF by default because it
    #     changes what the SAME build scores: adopt it by REVALIDATION (--revalidate SRC --label
    #     DST, then --compare), never inside an --ab, and never mid-campaign -- the historic-floor
    #     rows were taken with it off.  It is part of the eye signature below, so a fold-aware
    #     reading can never be silently compared against a fold-blind one.
    #     Builder counterpart: DELFIN_STEREOCENTER_FAMILY_PARTITION fills the hole; this proves it.
    os.environ.setdefault("DELFIN_EYE_THEORY_FOLD", "0")
    # ===== THE EYE WAS NEVER THREAD-PINNED (found 27.08.2026) ============================
    # The BLAS/OpenMP pinning of this file stands in `_ONE` -- a STRING LITERAL, the
    # driver for ONE build.  It reaches the builder and NEVER the eye.  Re-measured on a
    # live run: the eye chunk carries **128 threads** while delivering 2.4 to 3.0
    # cores; its process environment holds NOT a single *_NUM_THREADS.  Nine chunks are
    # thus 1152 threads on a machine already carrying 214 build processes.
    # THAT IS THE ROOT OF #84 AND OF RVdonA: nine chunks, four hours, ZERO lines.
    #
    # TWO CONSEQUENCES, and the second is the worse:
    #   (1) Speed -- a chunk over 750 systems needs more than four hours.
    #   (2) DETERMINISM -- the reasoning stands in this file, just in the builder branch:
    #       multi-threaded reductions re-associate float sums, and the conformer dedup
    #       decides on an RMSD THRESHOLD; a last-bit wobble tips a frame
    #       in or out.  The BUILDER is protected against that, the EYE is not -- and the
    #       eye is the referee of every A/B.
    #
    # ⛔ PINNING OFF, and that is not hesitation but task #70 verbatim: "Pinning only
    #    with an A/A test".  Pinning can shift numbers against ALL earlier runs
    #    (even if it only REMOVES non-determinism), and the historical floor was
    #    taken unpinned.  Only the A/A on the same archive says whether it is byte-identical.
    #    Until then: switch on deliberately, e.g. when repeating a run that died at
    #    the time limit.
    # ===== PINNING ON, SINCE THE A/A IS DONE (27.08.2026 15:03) ===================
    # The A/A on `collapse075_off` (1090 systems, 8 chunks, 0 failed):
    #     unpinned   md5 8130f1044015619a25ec6e4f08d24d14
    #     PINNED    md5 8130f1044015619a25ec6e4f08d24d14
    # BYTE-IDENTICAL.  And already before: the same unpinned reading at 06:37 and at
    # 14:09 -- 7.5 hours, four loop.py commits, different load, same md5.
    # ⇒ The eye is deterministic, with and without pinning.  Pinning changes
    #   NOTHING about the result and takes away 127 of 128 threads per chunk.
    # ⚠ WHAT THE MEASUREMENT DOES NOT SHOW: the speed gain.  53 min against 73 min --
    #   but the arms ran at load 176 against 290.  The difference is CONFOUNDED with
    #   machine load and is NOT claimed here.  Established is the
    #   byte equality, and that is load-independent.
    # ⚠ THE EVIDENCE BASE IS ONE ARCHIVE.  collapse075 has small manifolds (7.7
    #   frames/system).  An archive with 43 frames/system can take different number paths.
    #   Whoever sees a deviation sets EYE_PIN_THREADS=0 and reports it
    #   -- the reversal stays reachable with one variable.
    if os.environ.get("EYE_PIN_THREADS", "1") == "1":
        for _t in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                   "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            os.environ.setdefault(_t, "1")
        os.environ.setdefault("DELFIN_DETECTOR_JOBS", "1")
    #   ISOMER_VALID_FRAME -> a BROKEN frame may no longer realize an isomer.  SET ON
    #     2026-08-11, and the reason is a number: **912 systems** read `ccdc_isomer_realized=true`,
    #     although EACH SINGLE one of their frames was broken (n_broken == n_frames; recounted on
    #     rows_foldrev, 9586 systems).  Pucker 610, conf 585, arrangement 480, backbone 472 likewise.
    #     A manifold whose frames are all torn has NOT realized the isomer of the crystal
    #     -- it was credited toward it.  As long as that counts, every
    #     completeness number is biased in favour of the build, and unnoticed at that.
    #     The switch existed since 15.07. reading "EYE PRIO 1 (User): only
    #     TOPOLOGY-VALID frames may realize an isomer" (find_isomer_coverage.py:1136-1139) and stood
    #     at 0 ever since.  It did nothing for almost a month.
    #     ⚠ IT MAKES THE NUMBERS WORSE.  That is the point: they were too good.  Whoever after
    #     the switch sees a drop in ccdc_isomer_realized sees no regression of the build,
    #     but the end of a credit.
    #     From now it stands in the instrument signature below -- before, it could change what
    #     the eye reports WITHOUT eye_mismatch noticing.  That was possible for a month.
    #     Overridable with DELFIN_EYE_ISOMER_VALID_FRAME=0 for an old-style comparison.
    os.environ.setdefault("DELFIN_EYE_ISOMER_VALID_FRAME", "1")
    #   ON_LOCAL_GEOM -> the group-aware O/N companion (ether/amine backbone M-O-C/M-N-C must stay bent;
    #     nitrate/nitro/carboxylate/N-oxide/aromatic-N/oxo-anion/aqua-H excluded).  Silent on clean CCDC
    #     (0/275); same battery path (donor_local_geom_linear -> broken_regressed/good_regressions).
    #   LONE_PAIR -> group-16 (O/S/Se/Te) donors coordinate ONE of their two lone pairs; the SECOND is
    #     stereochemically active and must keep its free tetrahedral cone (User: "the other one takes up
    #     space").  Flags an atom clashed into that free-lone-pair cone.  Silent 0/275 clean.
    os.environ.setdefault("DELFIN_EYE_ON_LOCAL_GEOM", "1")
    os.environ.setdefault("DELFIN_EYE_LONE_PAIR", "1")
    """THE GATE (topology-first, RMSD demoted).  Runs weddell/eye.py `validate` on the built
    archive = the multi-metric verdict yesterday's eye already encodes: MolBar-topology +
    Polya-isomer-completeness + bond/angle + realism, and beats_champion computed ONLY on
    topology-correct VALID frames (a broken-topology frame can never pass, no matter its RMSD).
    Parses the eye's own summary so the loop reports the eye's decision verbatim.

    Bridges layouts WITHOUT drift: eye.validate expects the canonical build_eye_package
    standing structure (<RC>_<tag>.xyz + <RC>_CCDC.xyz).  loop.build writes flat <RC>.xyz,
    so we materialise that structure by symlink (tag=ON) + symlink the CCDC crystal."""
    pkg = RESULTS/f"eyepkg_{label}"; shutil.rmtree(pkg, ignore_errors=True); pkg.mkdir(parents=True)
    # LICENSE-SAFE crystal resolver: guarantee a cleaned crystal for EVERY refcode (clean_v2 -> cache
    # -> CSD-API fetch+clean).  Oracle-only (MANTA2), never in shipped DELFIN.
    rids = [x.stem for x in Path(archive).glob("*.xyz")]
    try:
        sys.path.insert(0, str(M2/"ccdc_tools")); import ensure_crystals as _EC
        _EC.ensure(rids); _cpath = _EC.crystal_path
    except Exception:
        _cpath = lambda r: ((CCDC/f"{r}.xyz") if (CCDC/f"{r}.xyz").exists() else None)
    if os.environ.get("EYE_CCDC_DIR"):
        # #457 (17.09.2026): the crystal resolver is metal-only (clean_v2 -> CSD fetch+clean rejects
        # no_metal); an organic archive gets its crystals from clean_org through this override.
        _cdir = Path(os.environ["EYE_CCDC_DIR"])
        _cpath = lambda r, _d=_cdir: ((_d/f"{r}.xyz") if (_d/f"{r}.xyz").exists() else None)
    for x in Path(archive).glob("*.xyz"):
        rid = x.stem
        if os.environ.get("DELFIN_EYE_DISTINCT_FRAMES", "0") == "1":
            try:
                _distinct_frames_copy(x.resolve(), pkg/f"{rid}_ON.xyz")
            except Exception:
                try: (pkg/f"{rid}_ON.xyz").symlink_to(x.resolve())
                except Exception: pass
        else:
            try: (pkg/f"{rid}_ON.xyz").symlink_to(x.resolve())
            except Exception: pass
        crys = _cpath(rid)
        if crys:
            try: (pkg/f"{rid}_CCDC.xyz").symlink_to(Path(crys).resolve())
            except Exception: pass
    # ALWAYS dump per-system rows (harden the gate: the manifold_gate MEAN can hide per-system
    # regressions -- a few big wins can mask systems the change BREAKS.  Persisting rows_<label>.json
    # lets per_system_never_worse() enforce a per-system floor, not just the mean.)
    rows_path = RESULTS/f"rows_{label}.json"
    _stamp = RESULTS/f"eyever_{label}.json"
    # The stamp must be written AFTER the eye has actually produced the rows.  Writing it first made
    # it certify a reading that had not happened yet: rows_n_base still held the OLD instrument's
    # numbers while its stamp already claimed the new one, and the guard waved the comparison through.
    # A certificate issued before the measurement is exactly the class of silent failure this loop
    # exists to catch.  Remove any stale stamp first, so a crashed eye leaves NO certificate at all.
    try: _stamp.unlink()
    except FileNotFoundError: pass
    _mtime_before = rows_path.stat().st_mtime if rows_path.exists() else -1
    # DEFAULT-ON parallelism -- BAKED IN so it can never again be forgotten.  The eye's per-system
    # validate is otherwise serial (1 of 384 cores), which is why the gate crawled at ~0.4% load.  Fan
    # it across chunk-processes -- each is the UNCHANGED `eye.py validate` on a disjoint system subset
    # (byte-identical gate; only orchestration is parallel).
    # Override with EYE_PARALLEL (set EYE_PARALLEL=1 to force the old serial path for debugging).
    #
    # ⚠ THE CORE COUNT IS NOT THE BINDING CONSTRAINT -- THE CGROUP IS.  The comment that stood here
    # said "~3G each << 450G cap", and that arithmetic was true when it was written.  It is not true
    # on a 1000-system package: 2026-08-05 the HIST1K floor run was OOM-killed TWICE in this exact
    # phase, at a 500G cap and again at 700G, having survived the whole BUILD both times (962 of 1000
    # systems built, then dead ~2 minutes into the eye).  128 chunks x >5.5G is >700G.  The machine
    # never came close -- 374 of 1511G in use; it was the JOB's cgroup that tore, every time.
    # So bound the fan-out by the cgroup ceiling we actually run under, not by the core count.
    # _EYE_CHUNK_GB is not a guess from nowhere: it is the LOWER bound the two kills prove
    # (>700G / 128 chunks).  Raise EYE_PARALLEL explicitly to override; the choice is logged.
    _EYE_CHUNK_GB = 5.5
    _eye_par_default = max(1, min(128, (os.cpu_count() or 8) - 8))
    _cg_gb = _cgroup_mem_limit_gb()
    if _cg_gb:
        # 0.6 of the ceiling: the detectors and the parent hold memory too, and an OOM costs the
        # whole run while a slightly slower eye costs minutes.
        _mem_par = max(1, int(_cg_gb * 0.6 / _EYE_CHUNK_GB))
        if _mem_par < _eye_par_default:
            print(f"[loop] eye fan-out {_eye_par_default} -> {_mem_par}: cgroup ceiling {_cg_gb:.0f}G "
                  f"/ ~{_EYE_CHUNK_GB}G per chunk.  Raise with EYE_PARALLEL if you know better.")
            _eye_par_default = _mem_par
    _eye_par = _eye_par_default
    try: _eye_par = int(os.environ.get("EYE_PARALLEL", str(_eye_par_default)) or _eye_par_default)
    except Exception: _eye_par = _eye_par_default
    # ===== THE OVERRIDE WAS SILENT (31.08.2026) =======================================
    # The line above lets `EYE_PARALLEL` OVERRIDE the memory cap -- and
    # that has been invisible so far: the message `eye fan-out 128 -> N` is printed BEFORE
    # and names the value derived from the cgroup.  Whoever reads the log sees the
    # safe number, not the one used.
    #
    # 🔴 FOUND ON THE TWO MOST IMPORTANT RUNS OF THE CAMPAIGN.  `mirrleg6k` and
    # `torsff6k` both log `-> 12` at MemoryMax=110G but have per arm TWENTY
    # chunk directories; the process environment holds `EYE_PARALLEL=20`.
    #     12 x 5.5 G = 66 G   that is the cap times 0.6, i.e. WITH reserve
    #     20 x 5.5 G = 110 G  that is the cap ITSELF, without any reserve
    # Exactly this situation is described by the comment thirty lines above: the
    # HIST1K run was OOM-killed TWICE in this phase on 05.08., after surviving the
    # whole BUILD.  The safety factor 0.6 is built against exactly that.
    #
    # ⚠️ This line FORBIDS nothing -- the override stays allowed and is often
    # right (a small package size does not need the reserve).  It only makes the
    # decision VISIBLE.  A cap silently bypassed is not a cap.
    if _cg_gb and _eye_par > _eye_par_default:
        _implied = _eye_par * _EYE_CHUNK_GB
        print(f"[loop] ⚠ EYE_PARALLEL={_eye_par} OVERRIDES the memory cap "
              f"({_eye_par_default} from {_cg_gb:.0f}G x 0.6 / {_EYE_CHUNK_GB}G).")
        print(f"[loop]   Expected demand {_implied:.0f}G against cgroup {_cg_gb:.0f}G "
              f"= {100.0 * _implied / _cg_gb:.0f} % of the cap"
              + ("  -- WITHOUT RESERVE, the 0.6 buffer is gone." if _implied >= _cg_gb * 0.95
                 else "."))
    # ===== THE STAMP MUST BE TAKEN BEFORE THE MEASUREMENT (23.08.2026) ========================
    # `eye_version()` stood so far BELOW, in the `if _rows_fresh` branch -- i.e. AFTER validating.
    # An eye run over 10 000 systems takes hours; if during that a file under
    # weddell/ or detectors/ is changed, the already-started chunk processes KEEP reading the
    # old code (Python loads at start), but the stamp below takes the NEW hash.
    # Result: rows from the old instrument, stamp from the new -- exactly the mix-up this
    # function was built against, just in the other direction.  Noticed on 23.08., when
    # an eye change (eye bundle ⑥) landed in the middle of four running follow-ups.
    # The instrument's fingerprint is the state IT WAS MEASURED WITH -- i.e. the one at
    # start time.  A later hash describes an instrument that never saw these rows.
    _eye_ver_at_start = eye_version()
    if _eye_par > 1:
        # SPEED: fan the serial per-system validate loop across _eye_par processes; byte-identical rows.
        txt, _rows_fresh, _rc, _err = _eye_validate_parallel(pkg, rows_path, _eye_par)
    else:
        # The same machine factor as in the parallel branch -- otherwise the
        # serial path dies under overload exactly where the parallel one is rescued.
        r = run([PY, str(EYE), "validate", str(pkg), "ON", "--json", str(rows_path)],
                timeout=int(14400 * _eye_maschinenfaktor()))
        _rows_fresh = rows_path.exists() and rows_path.stat().st_mtime > _mtime_before
        txt = (r.stdout or "") + "\n" + (r.stderr or ""); _rc = r.returncode; _err = (r.stderr or "")
    if _rows_fresh:
        _stamp.write_text(json.dumps(
            {"eye_version": _eye_ver_at_start,   # taken BEFORE the measurement -- see above
             "EYE_CN_TOL": os.environ.get("EYE_CN_TOL", "0"),
             "EYE_POLYA_ALL_POLYHEDRA": os.environ.get("EYE_POLYA_ALL_POLYHEDRA", "1"),
             "DELFIN_EYE_NH_STEREO": os.environ.get("DELFIN_EYE_NH_STEREO", ""),
             "DELFIN_EYE_COVALENT_BONDS": os.environ.get("DELFIN_EYE_COVALENT_BONDS", ""),
             "DELFIN_EYE_UNIVERSAL_LOCAL_GEOM": os.environ.get("DELFIN_EYE_UNIVERSAL_LOCAL_GEOM", ""),
             "DELFIN_EYE_ON_LOCAL_GEOM": os.environ.get("DELFIN_EYE_ON_LOCAL_GEOM", ""),
             "DELFIN_EYE_THEORY_FOLD": os.environ.get("DELFIN_EYE_THEORY_FOLD", ""),
             "DELFIN_EYE_ISOMER_VALID_FRAME": os.environ.get("DELFIN_EYE_ISOMER_VALID_FRAME", ""),
             "DELFIN_EYE_LONE_PAIR": os.environ.get("DELFIN_EYE_LONE_PAIR", ""),
             # ---- EVERY SET EYE SWITCH, NOT ONLY THE HAND-MAINTAINED ONES ----
             # (28.08.2026)  The list above is hand-maintained, and exactly that made it
             # blow up: `DELFIN_EYE_CN_VOTE_VALID_ONLY` and
             # `DELFIN_EYE_GEOM_VOTE_VALID_ONLY` were built on 27.08., change the
             # CRYSTAL PRINT -- and stood in NO stamp.  A reading taken with
             # a print switch could then not be told apart from one without.
             # That is exactly what this stamp shall prevent.
             # ⇒ PATTERN instead of list, the same lesson as the cache exception
             #   (`_ONE`: "A list every new switch must extend by hand
             #   is exactly the design that has blown up here three times already").
             # ⚠ ONLY SET variables -- an empty value would be noise, and the
             #   default state is "not set" anyway.
             "eye_switches": {k: v for k, v in sorted(os.environ.items())
                              if (k.startswith("DELFIN_EYE_") or k.startswith("EYE_"))
                              and v not in ("", None)},
             # ---- CHUNK LOSS INTO THE STAMP (27.08.2026) -----------------------------
             # The stamp is the one file `--compare` reads for BOTH arms
             # anyway.  That is where the number belongs; otherwise the gate would have to
             # search logs -- and a log can rotate, a stamp cannot.
             # If the key is MISSING, the run is OLD: then the old
             #   behaviour stays (no suspicion), because ignorance is no evidence.
             **_eye_chunkstat(rows_path)}, indent=1))
    else:
        # THE GATE ITSELF FAILED.  A gate that cannot run must stop the run, not decorate it.
        print(f"[loop] ⛔ EYE VALIDATE FAILED (rc={_rc}) -- rows_{label}.json was NOT rewritten. "
              f"No stamp issued; every comparison against this label will refuse. stderr: "
              f"{_err[-300:]}")
    import re
    def _grab(pat):
        m = re.search(pat, txt); return m.groups() if m else None
    topo = _grab(r"realistic frame EXISTS\s*:\s*(\d+)\s*/\s*(\d+)")
    isog = _grab(r"isomer-completeness gap.*?:\s*(\d+)\s*/\s*(\d+)")
    beat = _grab(r"VALID best beats champion\s*:\s*(\d+)\s*/\s*(\d+)")
    zbrk = _grab(r"ZERO broken frames\s*:\s*(\d+)\s*/\s*(\d+)")
    # THE FOLDED MANIFOLD GATE (L3 frame quality + L2 completeness) — the primary never-worse
    # scalar: mean over systems (lower=better).  ON is never-worse than OFF iff its mean does not rise.
    mgate = _grab(r"MANIFOLD GATE.*?mean\s+([\d.]+)\s+over\s+(\d+).*?sum\s+([\d.]+);\s*(\d+)\s+incomplete")
    out = {"raw_tail": txt.strip().splitlines()[-16:]}
    if topo: out["topology_correct_frame_exists"] = f"{topo[0]}/{topo[1]}"; out["construction_gap_no_valid"] = int(topo[1])-int(topo[0])
    if isog: out["isomer_completeness_gap"] = f"{isog[0]}/{isog[1]}"
    if beat: out["valid_beats_champion"] = f"{beat[0]}/{beat[1]}"
    if zbrk: out["manifolds_zero_broken"] = f"{zbrk[0]}/{zbrk[1]}"
    if mgate:
        out["manifold_gate_mean"] = float(mgate[0]); out["manifold_gate_n"] = int(mgate[1])
        out["manifold_gate_sum"] = float(mgate[2]); out["n_incomplete_manifolds"] = int(mgate[3])
    out["rows_json"] = str(rows_path) if rows_path.exists() else None
    out["eye_ok"] = bool(_rows_fresh)      # the gate ran and produced fresh rows -- landing depends on it
    if _rows_fresh:
        try:
            out["reality_gap"] = _reality_report(rows_path, label)
        except Exception as _e:                       # a report must never fail a run
            print(f"[loop] reality report skipped: {type(_e).__name__}: {_e}")
    return out


# ============================== THE ABSOLUTE READING =========================================
# Every gate in this file is a DIFFERENCE: broken_regressed, poly_cshm_regressed,
# ccdc_isomer_lost, manifold-gate mean vs mean.  All of them ask "worse than the other arm?".
# None of them asks "how bad is it, actually?".  That is not a small omission -- it is the
# reason a d8 Pt(II) with a rigid planar tetradentate ligand sat in the manifold built see-saw
# for days, while the eye said so on every affected frame in plain words ("d8 Pt CN4 built
# TETRAHEDRAL (T-4 4.3 < SP-4 26.8); must be square-planar", hard, severity 4).  The finding
# was recorded in fv_types the whole time.  Nothing read it, because a difference operator
# cancels anything present on BOTH sides, and no report showed the absolute level.  It
# surfaced only when the user opened one archive file by hand (2026-07-31).
#
# So: read the thermometer, once per run, against reality rather than against the other arm.
#
#     gap(type) = P(fires | our frame) - P(fires | clean CCDC crystal)
#
# The crystal term is not a nuisance: a detector that fires on real crystals as often as on us
# is reporting its own threshold, and fixing the builder there is provably wasted work.
# Costs no compute -- fv_types already counts FRAMES per finding type, and the crystal floor is
# a static measurement (weddell/tools/reality_gap.py crystals).  The floor stays in the private
# workspace: it is aggregate statistics over CCDC structures, not a shipped table.
def _reality_report(rows_path, label, top=12):
    floor_p = RESULTS / "reality_floor.json"
    if not floor_p.exists():
        print("[loop] reality report: no results/reality_floor.json "
              "(build it: weddell/tools/reality_gap.py crystals 1500 --out results/reality_floor.json)")
        return None
    fl = json.loads(floor_p.read_text())
    rows = json.loads(rows_path.read_text())
    if not isinstance(rows, list):
        rows = rows.get("rows", [])
    # Crystals carrying a SMILES are the honest denominator: without one every SMILES-referencing
    # detector silently skips, its floor reads 0.0 %, and it tops the ranking by artefact alone.
    nS = int(fl.get("n_with_smiles") or 0)
    if nS >= 100 and fl.get("hard_smi"):
        nC, c_hard, basis = nS, fl["hard_smi"], "SMILES-bearing"
    else:
        nC, c_hard, basis = int(fl.get("n_crystals") or 1), fl.get("hard", {}), "all"
    # THE EYE CONFIGURATION IS PART OF BOTH SIDES.  Extra DELFIN_EYE_* axes find more on the
    # same structures: rows_bitesharp_off (a revalidation of archive_biteAB_off with six extra
    # axes) reports pyramidal_sp2 at 40.1 % where the default battery on that very archive
    # reports 15.7 %.  Subtracting a default-eye floor from a sharp-eye run inflates every gap.
    # Say so rather than quietly producing a bigger number.
    _eye_now = {k: v for k, v in os.environ.items()
                if k.startswith(("DELFIN_EYE_", "WEDDELL_")) and v not in ("", "0")}
    _eye_floor = fl.get("eye_env")
    if _eye_floor is None:
        print("[reality] NOTE: this floor predates eye-config recording -- if this run enables "
              "extra DELFIN_EYE_* axes, the gaps below are inflated.")
    elif _eye_now != _eye_floor:
        _d = sorted(set(_eye_now) ^ set(_eye_floor))
        print(f"[reality] ⚠ EYE MISMATCH: run and floor were measured with different eye axes "
              f"({', '.join(_d[:8])}). Gaps are NOT comparable -- re-measure the floor with the "
              f"same axes.")

    n_frames = n_hard = 0
    per = {}
    leaked = 0
    for r in rows:
        nf = r.get("n_frames") or 0
        if not nf:
            continue
        n_frames += nf
        n_hard += min(int(r.get("n_hard_frames") or 0), nf)
        for t, c in (r.get("fv_types") or {}).items():
            if int(c) > nf:
                leaked += 1
            per[t] = per.get(t, 0) + min(int(c), nf)
    if not n_frames:
        return None
    # fv_types counts FRAMES, so a count above the system's own frame count is impossible.
    # Until 2026-07-31 those accumulators were never reset between systems, making every row a
    # running total; clamping the overflow away would have turned a broken reading into a
    # plausible one, which is worse than no reading.  Refuse and say which rows to re-read.
    if leaked:
        print(f"[reality] ⛔ rows carry LEAKED per-type counts ({leaked} entries exceed their "
              f"system's n_frames) -- produced by the eye before the fv_types reset fix. "
              f"Re-read with `loop.py --revalidate {label} --label {label}` (no rebuild).")
        return None

    scored = []
    for t, n in per.items():
        ours, crys = n / n_frames, c_hard.get(t, 0) / max(nC, 1)
        scored.append(((ours - crys) * n, t, n, ours, crys))
    scored.sort(reverse=True)

    lines = [f"[reality] {label}: {len(rows)} systems, {n_frames} frames vs {nC} clean crystals "
             f"({basis})",
             f"[reality] frames carrying a HARD finding: {n_hard}/{n_frames} "
             f"({100.0*n_hard/n_frames:.1f} %)  <- the absolute level, not a delta",
             f"[reality] {'type':30s} {'frames':>7s} {'ours':>7s} {'crystal':>8s} {'gap':>7s} {'mass':>8s}"]
    for mass, t, n, ours, crys in scored[:top]:
        lines.append(f"[reality] {t:30s} {n:7d} {100*ours:6.2f}% {100*crys:7.2f}% "
                     f"{100*(ours-crys):+6.2f}% {mass:8.1f}")
    neg = [t for m, t, n, o, c in scored if (o - c) <= 0]
    if neg:
        lines.append(f"[reality] detector-limited (gap<=0, threshold not construction): "
                     f"{', '.join(neg[:8])}")
    txt = "\n".join(lines)
    print(txt)
    (RESULTS / f"realitygap_{label}.txt").write_text(txt + "\n")
    return {"n_frames": n_frames, "n_hard_frames": n_hard,
            "hard_frame_frac": round(n_hard / n_frames, 4),
            "top": [{"type": t, "frames": n, "ours": round(o, 4), "crystal": round(c, 4),
                     "mass": round(m, 1)} for m, t, n, o, c in scored[:top]]}


def per_system_never_worse(base_label, cand_label, severe=5.0):
    """HARDEN the never-worse gate on the TRUE floor: CAPABILITY (does a working build regress?).

    Two lessons are folded in here:
    1. The manifold_gate MEAN is a Goodhart hole -- a few big wins can hide per-system damage.
    2. But the per-system manifold_gate itself conflates COSMETIC movement (an already-broken system,
       no topology-correct frame, whose folded gate rises further -- e.g. from a residual L2 isomer
       over-count) with a REAL regression (a system that HAD a topology-correct valid frame and LOST
       it).  Only the second is a capability loss.  (heavy_donor metalloid fix: 5 "severe" gate rises,
       ALL on systems with no valid frame in OFF -> 0 working builds lost, +9 gained.)

    So the PRIMARY, un-gameable never-worse floor is CAPABILITY: no system may lose its
    topology-correct valid frame (topo_correct_frame OFF true -> ON false).  Landing requires
    capability_lost == 0 AND the mean not rising.  The manifold_gate severe count stays reported
    (with how many were cosmetic = already no-valid) as a quality signal, not the hard gate --
    you cannot game 'gain valid frames' without actually building correct topology.  Read-only."""
    bp = RESULTS/f"rows_{base_label}.json"; cp = RESULTS/f"rows_{cand_label}.json"
    if not (bp.exists() and cp.exists()):
        return None
    # ---- AXIS GUARD (2026-07-09): an A/B is only meaningful if the two runs differ in ONE axis.
    # `--on` carries a NON-EMPTY argparse default (5 completeness maximisers), so OMITTING --on while
    # passing --off silently changes SEVEN flags, not the two under test.  That produced a confident
    # but WRONG verdict ("ring-pucker destroys capability"; the frame explosion was BURNSIDE_FULL +
    # DEEP_ENUM + CONFORMER_POOL).  A confounded pair can never again be reported never-worse.
    axis = {}
    for _tag, _lbl in (("base", base_label), ("cand", cand_label)):
        _ap = RESULTS/f"axis_{_lbl}.json"
        axis[_tag] = json.load(open(_ap)) if _ap.exists() else None
    # ---- EYE-VERSION GUARD: two readings are comparable only if the INSTRUMENT was the same.
    # An eye change (exact CN gate, Pólya over all polyhedra, a new floor) rewrites what rows_*.json
    # MEANS.  Comparing old rows to new ones measures the instrument and calls it construction.
    # An eye change must never force a rebuild -- use `--revalidate` -- but it MUST force a re-read.
    _ev = {}
    _esw = {}
    _stmp = {}                                    # the WHOLE stamp, see denominator guard/chunk counts below
    for _tag, _lbl in (("base", base_label), ("cand", cand_label)):
        _ep = RESULTS/f"eyever_{_lbl}.json"
        _st = json.load(open(_ep)) if _ep.exists() else {}
        _stmp[_tag] = _st
        _ev[_tag] = _st.get("eye_version")
        _esw[_tag] = _st.get("eye_switches")      # None = old stamp, see below
    # A MISSING stamp is not a free pass -- it is an unknown instrument, and rows are cheap to re-read.
    # Demonstrated: comparing new rows against un-stamped old ones reported cap_LOST=5 and 10 severe
    # regressions for DET_CLASSIFY.  Every one of them was the eye moving (exact CN gate 85->80,
    # Pólya over all polyhedra 6.96->8.61).  Without this, that verdict would have condemned the fix.
    eye_mismatch = (not _ev["base"]) or (not _ev["cand"]) or (_ev["base"] != _ev["cand"])
    # ---- THE EYE VERSION ALONE IS NOT THE INSTRUMENT (28.08.2026) ----------------------------
    # `eye_version` hangs on the FILES under weddell/.  Two readings of the same files with
    # DIFFERENT switches have the same version -- and thus counted as the same
    # instrument.  Evidence case: `RVU_unioniso10k_off` (without switch) and `RVCN_uni_off` (with
    # `DELFIN_EYE_CN_VOTE_VALID_ONLY=1`) read the SAME archive and deliver
    # `ccdc_isomer_lost` 4 vs 1 -- the guard would have compared them without complaint.
    # ⚠️ And it is not hypothetical: the two print switches change the CRYSTAL
    #    fingerprint, i.e. exactly the quantity all hard verdicts check against.
    # ⚠ FAIL-SAFE: `eye_switches` exists only since today.  If the key is missing in ONE of the
    #   two stamps, the switch state is UNKNOWN -- then the old behaviour stands
    #   (only `eye_version`), rather than refusing a comparison that has been allowed so far.
    #   As soon as BOTH stamps are new, the difference counts.
    eye_switch_mismatch = (isinstance(_esw["base"], dict) and isinstance(_esw["cand"], dict)
                           and _esw["base"] != _esw["cand"])
    # ═══ A PAIR MUST NOT DIE OF A WORKER COUNT (02.09.2026) -- DEFAULT OFF ═══
    #
    # MEASURED on the pair `RVPOLY_off`/`RVPOLY_on`.  Both stamps carry the same
    # eye version `869a1aa2fa625cd6`, the same ten eye switches -- and the
    # switch lists differ in EXACTLY ONE entry: the OFF arm has
    # `"EYE_PARALLEL": "16"`, the ON arm does not have it at all.  `eye_switch_mismatch`
    # turns true on that, `eye_mismatch` turns true, and `eye_mismatch` stands in
    # `_LG_FORBID_LOSS` -- an ABSOLUTE veto.  A landing candidate can fail
    # because an arm logged its worker count.
    #
    # ⚠️ THE DIVIDING LINE IS NOT THE NAME, BUT THE READ PATH.  A key may
    #    be ignored only when TWO things hold:
    #      (i)  no verdict path reads it -- it determines neither a threshold nor
    #           a detector nor a theory number, and
    #      (ii) its only verdict-relevant consequence is DIRECTLY measured, not
    #           inferred from the name.
    #
    # WHY `EYE_PARALLEL` SATISFIES (i).  It is read in this file at EXACTLY ONE place
    # (`_eye_par`, :2020) and there chooses (a) serial vs parallel and
    # (b) the number of chunks/concurrent processes.  Each chunk calls the
    # UNCHANGED `eye.py validate` on a disjoint system subset; in
    # `eye.validate` ALL collectors per system are reset
    # (`_frame_types/_frame_soft/_frame_sev/_root_types/_root_layers/_frame_hard/
    #  _frame_roots.clear()`, eye.py:1411-1428), the champion envelope comes from
    # a FILE and every randomness source under `detectors/` is seeded-set
    # (`random.Random(seed)`, `np.random.default_rng(0)`).  A system's
    # membership of a chunk cannot change the CONTENT of its row that way.
    # ⚠️ And that is not a claim into the blue: exactly this collector leak was open until
    #    31.07.2026 (fv_types kept running across system boundaries), so chunk membership
    #    HAS already changed rows once.  That is why (ii) stands there.
    #
    # WHY (ii) IS PROVEN, NOT BELIEVED.  What `EYE_PARALLEL` very well
    # can shift is the chunk GEOMETRY and with it whether a chunk
    # DIES at the time limit -- then rows are missing entirely.  That consequence has
    # been stamped directly since 27.08. (`eye_chunks_failed`, `eye_systems_lost`).  Ignored
    # therefore ONLY when BOTH arms report a REAL zero.  If the number is missing from a stamp
    # (a run before 27.08.), it is NOT ignored -- ignorance is no acquittal.
    #
    # ⛔ WHAT IS EXPLICITLY NOT IN THE LIST, and why -- each entry checked individually
    #    against the read path, not the name:
    #    * EYE_TIMEOUT_FACTOR / EYE_CHUNK_TIMEOUT_S -- set the time budget per chunk
    #      (:1445, :1601).  They decide WHICH systems finish.  That is
    #      a verdict difference.
    #    * EYE_CHUNK_REF_MB -- sets the chunk size (:1554).  Measured on 31.08.:
    #      same archive, same eye state, 52.8 MB per chunk = total loss,
    #      35.2 MB = clean.  The chunk geometry here is the difference
    #      between everything and nothing.
    #    * EYE_CHUNK_RETRY_SPLIT -- decides whether a dead chunk is retried split
    #      (:1674), i.e. whether lost systems come back.
    #    * EYE_PIN_THREADS -- pins OMP/OpenBLAS/MKL/NUMEXPR to one thread
    #      (:1924).  That is NOT a speed switch: multi-threaded reductions
    #      re-associate float sums, and the conformer dedup decides on an
    #      RMSD THRESHOLD.  The A/A of 27.08. was byte-identical -- on ONE archive;
    #      the comment there itself says "THE EVIDENCE BASE IS ONE ARCHIVE".
    #    * EYE_CN_TOL / EYE_POLYA_ALL_POLYHEDRA -- stand in `eye_version()` itself,
    #      they are verdict switches in pure form.
    #    * EYE_ON_FLAGS / EYE_PER_TIMEOUT / EYE_RAM_PER_BUILD_GB / EYE_RAM_FLOOR_GB --
    #      read in `EYE/build_eye_package.py` (build flags and build time limit or
    #      memory bounds that hold back a build).  Construction, not
    #      orchestration.
    #    * all `DELFIN_EYE_*` -- without exception detector, threshold or
    #      theory switches.  None of them is ever ignorable.
    #   ⇒ The list has ONE entry.  A too-large list is a hole in the gate.
    _EYEMM_IGNORE = ("EYE_PARALLEL",)
    eyemm_ignored_keys = []
    if (os.environ.get("LOOP_EYEMM_IGNORE_PARALLELISM", "0") == "1" and eye_switch_mismatch):
        _diffk = sorted(k for k in (set(_esw["base"]) | set(_esw["cand"]))
                        if _esw["base"].get(k) != _esw["cand"].get(k))
        if _diffk and all(k in _EYEMM_IGNORE for k in _diffk):
            # (ii) THE EVIDENCE: no chunk died, no system lost -- in BOTH
            # arms, and as a REAL number.  `None` means unknown and is refused.
            _cl_ok = True
            for _tag in ("base", "cand"):
                for _k in ("eye_chunks_failed", "eye_systems_lost"):
                    _v = (_stmp.get(_tag) or {}).get(_k)
                    if not (isinstance(_v, int) and not isinstance(_v, bool) and _v == 0):
                        _cl_ok = False
            if _cl_ok:
                eyemm_ignored_keys = _diffk
                eye_switch_mismatch = False
    if eye_switch_mismatch:
        eye_mismatch = True
    try:
        B = {r["refcode"]: r for r in json.load(open(bp)) if r.get("manifold_gate") is not None}
        C = {r["refcode"]: r for r in json.load(open(cp)) if r.get("manifold_gate") is not None}
    except Exception:
        return None
    both = sorted(set(B) & set(C))
    if not both:
        return None
    # ---- SURVIVORSHIP GUARD (2026-07-09): a system that HAD a manifold in the baseline and has NONE
    # in the candidate (timeout / empty / fail) used to vanish from `both` and thus from the verdict.
    # That is a Goodhart hole: a fix that merely SLOWS construction pushes the systems it hurts out of
    # the comparison and buys itself a green never-worse.  Losing a build IS a capability loss.
    # (Demonstrated: the confounded rp_OFF run silently dropped TMC099783 TMC016276 TMC076424 TMC042404 and still
    #  reported 'valid 69->73' over the surviving 102.)
    build_lost   = sorted(set(B) - set(C))
    build_gained = sorted(set(C) - set(B))
    # WHY did it vanish?  A timeout is LOAD-dependent (re-measure); empty/fail is a REAL construction
    # regression (fix the root).  Both block a landing -- fail-safe -- but they demand different work.
    _cand_status = _load_build_status(cand_label)
    # The base status was so far only TALLIED (`_arm_tally`) and then thrown away.  For
    # the automatic follow-up one needs it per refcode: "timeout in BOTH arms" is
    # machine budget, "ok -> timeout" is the switch, "ok -> fail" is real damage.
    # Without the base, these three cases cannot be told apart.
    _base_status = _load_build_status(base_label)
    # TALLY BOTH status files, not only the candidate's.  A timeout in the BASE
    # removes the system from `both` -- the verdict's base set shrinks without a
    # single field saying so.  And an ASYMMETRIC timeout (here yes, there no) lands as
    # only_off/only_on in the byte partition and is attributed to the switch, although it
    # belongs to machine load.
    _arm_tally = {}
    for _tag, _lbl in (("base", base_label), ("cand", cand_label)):
        _p = RESULTS/f"build_{_lbl}.json"
        if not _p.exists():
            continue
        try:
            _st = json.load(open(_p))
        except Exception:
            continue
        _c = {}
        for _v in _st.values():
            _c[_v] = _c.get(_v, 0) + 1
        _arm_tally[_tag] = _c
    # ---- BUILT BUT NOT COUNTED IS NO LOSS (2026-08-06) ---------------------------------------
    # `--ab` BUILDS the whole pool and runs the EYE only over the non-byte-identical
    # systems ("alle_gebaut=895, vorher/nachher/kristall=268").  For the comparison
    # on<->off that is exactly right: a byte-identical system has delta 0 and cannot move a
    # floor.  Against a HISTORICAL state it is wrong -- there the same system is just
    # NOT byte-identical, it was only not counted.  set(B)-set(C) read this gap
    # as build loss and reported "700 systems built in the baseline, none in the candidate ->
    # capability loss, NOT an excluded sample".  Measured on picop1k: 970 against 268 counted
    # -> 700 invented losses; on m4clean: 970 against 795 -> 182, practically all the
    # historical damage reported there.
    #
    # The build status knows better: if a system stands at "ok", it IS BUILT -- then its
    # absence from the rows is a missing MEASUREMENT, not a missing build.  It is therefore
    # neither counted as loss nor silently booked as passed, but reported
    # separately as `build_unscored` (the same design as `rt_unscored`).
    # ⚠ The survivorship lock above stays sharp: if the status is missing or stands at
    # timeout/empty/fail, it keeps counting in full as a loss.  Without build_<label>.json it
    # all falls back to the old, stricter behaviour.
    build_unscored = [rc for rc in build_lost if _cand_status.get(rc) == "ok"]
    if build_unscored:
        build_lost = [rc for rc in build_lost if _cand_status.get(rc) != "ok"]
    # ---- NEVER TRIED IS ALSO NO LOSS (2026-08-06, second facet) ------------------------------
    # The survivorship lock catches a fix that DRAINS systems out of the measurement.  For that
    # the system must have been TRIED at all -- what was never built cannot survive anything.
    # If the candidate runs on a SMALLER pool than the reference (exactly the case
    # of the historical floor: union180b on 180 systems against HIST1K with 970), it reported
    # set(B)-set(C) the pool difference as capability loss: 794 invented ones.
    # The status file is the log of the attempts.  If a refcode is missing from it ENTIRELY, it
    # was not tried -> out of scope, reported separately.
    # ⚠ Fail-safe: only if the status file is present and filled at all.  Without it the
    # old, stricter behaviour stands -- a missing file must never acquit.
    build_out_of_scope = []
    if _cand_status:
        build_out_of_scope = [rc for rc in build_lost if rc not in _cand_status]
        if build_out_of_scope:
            build_lost = [rc for rc in build_lost if rc in _cand_status]
    lost_timeout = [rc for rc in build_lost if _cand_status.get(rc) in _CENSORED_BUILD]
    lost_hard    = [rc for rc in build_lost if _cand_status.get(rc) in ("empty", "fail")]
    # ---- A TIME LIMIT IS MACHINE LOAD, NOT A CAPABILITY LOSS (2026-08-25) -------------------
    #
    # THE NUMBER THAT DECIDES IT.  Over all 16 verdicts with root breakdown:
    #     build_lost_timeout_n   70
    #     build_lost_hard_n       0     <- zero in every single run
    # 70 of 70 losses were the time limit.  Not one was a real build loss.
    # The term was called `build_lost` and measured the MACHINE UTILISATION -- a detector name
    # is not a measurement, and this one blocked in 32 of 85 verdicts.
    #
    # That a time limit is load-dependent has stood in every A/B log since 10.08.
    # ("That is CENSORING, not construction failure -- and it does not hit the arms
    # symmetrically").  The split has stood here since then and was REPORTED (:2422),
    # but the gating term never used it.
    #
    # ⛔ THIS IS NOT A LOOSENING, BUT THE SAME DESIGN AS TWICE ABOVE.
    # `build_unscored` (:1599) and `build_out_of_scope` (:1612) already take out exactly such
    # a cause that is no loss, and report it SEPARATELY.  The hard
    # loss (`empty`/`fail`) keeps gating character for character.
    # ⚠ Fail-safe as there: only if the status file is present and filled.  Without it the
    # old, stricter behaviour stands -- a missing file must never acquit.
    build_lost_timeout_only = []
    if _cand_status and lost_timeout:
        build_lost_timeout_only = list(lost_timeout)
        build_lost = [rc for rc in build_lost if _cand_status.get(rc) not in _CENSORED_BUILD]
    # NONDETERMINISM MUST BE VISIBLE TO THE GATE (user 2026-07-09: "the gate must see it").
    # A system that builds differently on every run may have gained its valid frame by luck, so it
    # can never be CREDITED as a capability gain.  It still counts fully as a LOSS.
    _nd = set()
    for _l in (base_label, cand_label):
        _dp = RESULTS/f"det_{_l}.json"
        if not _dp.exists():
            _dp = RESULTS/f"det_{_quelllabel(_l)}.json"       # 18.09. (#458 b): revalidation -> source label
        if os.environ.get("LOOP_COMPARE_SOURCE_EXCUSES", "0") == "1":
            _q = _quelllabel(_l)
            _ax = _q[:-4] if _q.endswith("_off") else (_q[:-3] if _q.endswith("_on") else _q)
            _vp = RESULTS/f"verdict_{_ax}.json"
            if _vp.exists():
                try: _nd |= set(str(x.get("refcode") if isinstance(x, dict) else x)
                                for x in _verdict_list(json.load(open(_vp)), "nondeterministic_seen"))
                except Exception: pass
        if _dp.exists():
            try: _nd |= set(json.load(open(_dp)).get("nondeterministic_refs", []))
            except Exception: pass
    # ---- REALISM FLOOR (2026-07-09): the topology gate alone is gameable -- a fix may WIN topology
    # by TRADING geometric realism, and a one-axis never-worse would applaud it.  Mogul now scores
    # every frame of every system, so the floor is per-system and binary: the system's BEST frame may
    # not become less realistic.  (Best, not min: completeness is holy -- adding a legitimately worse
    # conformer must never be punished, only degrading the good one.)
    _mog = {}
    for _tag, _l in (("base", base_label), ("cand", cand_label)):
        _mp = RESULTS/f"mogul_{_l}.json"
        _mog[_tag] = json.load(open(_mp)) if _mp.exists() else None
    # The realism pillar was silently blind on 11/109 systems: a CCDC crash on Te/Pt/Re, a scorer
    # timeout and an inherently-unscorable chemistry all collapsed to "system absent" = "no
    # regression" (project_mogul_silent_blindness_2026_07_10).  The status file now separates the
    # three.  A crash/timeout is a BROKEN measurement -- fixable, must force a re-run, never pass as
    # clean -- so it BLOCKS in either label.  An "unscorable" (CCDC has no opinion on this fixed
    # chemistry) is inherent, identical in both directions, and stays EXEMPT (no fix can invent an
    # opinion the oracle lacks).  Status file absent (pre-fix runs) -> no data, floor contributes
    # nothing and the older asymmetric realism_lost floor still blocks.
    _mst = {}
    for _tag, _l in (("base", base_label), ("cand", cand_label)):
        _sp = RESULTS/f"mogul_status_{_l}.json"
        try: _mst[_tag] = json.load(open(_sp)) if _sp.exists() else {}
        except Exception: _mst[_tag] = {}
    realism_pillar_failed = sorted({rc for _t in ("base", "cand")
                                    for rc, s in _mst[_t].items() if s in ("crash", "timeout")})
    # A SOFT axis (realism, RMSD -- continuous) cannot conclude on a system whose BASELINE is
    # nondeterministic: its "before" is not a number, it is a draw from a distribution, so a small
    # delta lies inside the baseline's own spread.  Such systems are reported as UNVERIFIABLE, never
    # as regressions.  The HARD floors (capability, build_lost, round-trip) keep blocking there --
    # blocking is the fail-safe side.  The exemption is self-liquidating: once a determinism fix
    # lands those systems are stable, and every later fix is gated on all of them.
    _nd_base = set()
    _bdp = RESULTS/f"det_{base_label}.json"
    if not _bdp.exists():
        _bdp = RESULTS/f"det_{_quelllabel(base_label)}.json"      # 18.09. (#458 b): revalidation -> source
    if os.environ.get("LOOP_COMPARE_SOURCE_EXCUSES", "0") == "1":
        _qb = _quelllabel(base_label)
        _axb = _qb[:-4] if _qb.endswith("_off") else (_qb[:-3] if _qb.endswith("_on") else _qb)
        _vpb = RESULTS/f"verdict_{_axb}.json"
        if _vpb.exists():
            try: _nd_base |= set(str(x.get("refcode") if isinstance(x, dict) else x)
                                 for x in _verdict_list(json.load(open(_vpb)), "nondeterministic_seen"))
            except Exception: pass
    if _bdp.exists():
        try: _nd_base = set(json.load(open(_bdp)).get("nondeterministic_refs", []))
        except Exception: pass
    # A system the CANDIDATE could not score at all (scorer crash, missing smiles) vanishes from the
    # pillar's json and the floor silently skips it.  Absence of a score is not absence of a
    # regression.  A shrunken axis blocks, exactly like a missing axis.
    # ⚠ A TOTAL LOSS SLIPPED THROUGH, A PARTIAL ONE DID NOT (2026-09-05, measured).
    #   The comment above says "A shrunken axis blocks, exactly like a missing axis" --
    #   the condition `and _mog["cand"]` did exactly the opposite: SINGLE systems
    #   vanished from the candidate measurement, the term blocked; the WHOLE measurement
    #   vanished, `realism_lost` was empty and the run counted as clean.  The heavier
    #   case blocked less than the lighter one.  Noticed at `gate_selftest`: "unmeasured
    #   realism axis blocks" was one of the three blind guards.
    #   ⛔ TIGHTENING, NO LOOSENING -- a tightening can only prevent a landing, never
    #      invent one.  SCOPE MEASURED before it was built: NONE of the 14 wide runs
    #      (n_verglichen >= 5000) has a `mogul_*.json` at all; the 39 that exist all
    #      belong to the July diagnostics (d8*, n_*, m_*, periso*).  If the base is
    #      empty, the term stays empty as before.
    realism_lost = (sorted(set(_mog["base"] or {}) - set(_mog["cand"] or {}))
                    if _mog["base"] else [])
    # NOISE BAND (user 2026-07-11: "fix that with the noise").  Mogul best-frame realism is a
    # soft ~0-1 CCDC score; a drop of 0.01-0.03 is within its sensitivity to trivial geometry
    # perturbation -- NOT a regression.  The old floor fired on ANY drop > 1e-6, so BAUSTEIN3 (a broad
    # win, mean_delta -0.182) was blocked by TMC123791 0.861->0.851 (-0.01).  Only a drop BEYOND the band
    # is a real regression.  (The frame-count case is deliberately NOT special-cased: if the manifold
    # shrank and the best frame fell with it, a genuinely good frame was dropped -- completeness is
    # holy, so those alarm bells SHOULD ring.  Mogul compares the best of each; that is correct.)
    # ---- THE FRAME-SWITCH GUARD, ONCE AND FOR ALL CONSUMERS (2026-08-25) ----------
    #
    # Several terms compare a quantity of the BEST frame before and after the fix.
    # If that frame switches -- because the candidate found a NEW one, closer to the
    # crystal -- they compare two DIFFERENT frames and report a "worsening" that is
    # in truth a change of the measurement point.
    #
    # `tier2_regressed` has had this guard since 08 Aug (`3694b4fc2`), and it works,
    # measurably: of 213 refs, BEFORE 116 (54.5 %) had a better best frame, AFTER
    # 9 of 133 (6.8 %) -- and all nine in one run whose verdict the field does not
    # even know.  picop6k thereby excludes 69 systems, sp3veto6k 6.
    #
    # TWO SIBLING TERMS NEVER GOT IT, although they read the same columns:
    #   `poly_cshm_regressed`   blocks 28 of 85 verdicts;  `poly_cshm_vs_ccdc` is the
    #                           CShM of the BEST-FITTING frame.  Measured: 9 of 66 refs
    #                           after 08 Aug (13.6 %) with a better best frame.
    #   `quality_agg_regressed` blocks 24 of 85;  reads the SAME `*_bv_sev` columns
    #                           as tier2, with the same bands -- only without the guard.
    #                           Measured: 55 of 113 refs (48.7 %) with a better frame.
    #
    # ⛔ NO LOOSENING, BUT AN ALIGNMENT -- same condition, same quantity, same epsilon
    # as the sibling term.  A system whose best frame STAYS and worsens there still
    # gates unchanged.
    # ⚠ DEFINED HERE AT THE TOP and not at :2289, because `poly_cshm_regressed` sits at
    # :1802 -- so BEFORE the old definition site.  Python knows no forward reference;
    # defined below it would be a NameError on every run.  The old definition stays
    # as an alias, so nothing at its site needs renaming.
    _t2_bvrmsd_eps = 1e-3

    def _frame_switched(rc):
        """Did the candidate find a BETTER best frame?  Then an axis comparison is a
        comparison of two different frames."""
        _cb, _bb = C[rc].get("best_valid_rmsd"), B[rc].get("best_valid_rmsd")
        if not isinstance(_cb, (int, float)) or not isinstance(_bb, (int, float)):
            return False
        if os.environ.get("LOOP_TIER2_KEY_AWARE", "0") == "1":
            # #506 (28.09.2026): two frames with the SAME rounded RMSD -- the min-RMSD tie is broken by scan
            # order, so an added sibling can make a DIFFERENT frame the best_valid (TMC099783: all-cis-conf1 ->
            # all-cis-conf2, both 0.546, graph_geom 0 -> 5.7 read as tier2 regression).  A different frame
            # is a frame switch, whatever its RMSD.  Needs bv_key in both rows (EYE24+).
            _kb, _kc = B[rc].get("bv_key"), C[rc].get("bv_key")
            if _kb is not None and _kc is not None and _kb != _kc:
                return True
        if os.environ.get("LOOP_TIER2_POLY_AWARE", "0") == "1":
            # #496 (25.09.2026): best_valid moved from the FALLBACK (no frame of the crystal's polyhedron)
            # to a frame OF the crystal's polyhedron -- the polyhedron was gained; comparing the two
            # frames' local axes is comparing two classes (TMC101782: SPY fallback vs gained TBP).
            if B[rc].get("bv_own_polyhedron") is False and C[rc].get("bv_own_polyhedron") is True:
                return True
        return bool(_cb < _bb - _t2_bvrmsd_eps)

    _MOGUL_NOISE = float(os.environ.get("LOOP_MOGUL_NOISE_BAND", "0.03"))
    realism_regressed, realism_unverifiable = [], []
    if _mog["base"] and _mog["cand"]:
        for rc in sorted(set(_mog["base"]) & set(_mog["cand"])):
            _b, _c = _mog["base"][rc].get("best"), _mog["cand"][rc].get("best")
            if _b is None or _c is None or _c >= _b - _MOGUL_NOISE:
                continue
            (realism_unverifiable if rc in _nd_base else realism_regressed).append(
                {"rc": rc, "base": _b, "cand": _c, "drop": round(_b - _c, 3)})
    # ---- ROUND-TRIP FLOOR: capability = "at least one emitted frame recovers the input graph".
    # Binary and un-gameable; a continuous match-RATE would fall merely by ADDING frames, which
    # completeness demands.  Losing the last recovering frame is a real regression.
    # ═══ THE ROUND-TRIP FLOOR WAS A VETO OVER EVERY REVALIDATED PAIR (2026-08-29) ═══════
    #
    # At the very bottom of `never_worse_ok` sits `and bool(_rt["base"] and _rt["cand"])`.  If
    # ONE of the two round-trip files is missing, the whole expression is false -- regardless
    # of how good the run is.  `roundtrip()` is called ONLY in the build path (`:4558`,
    # `:5042`), never at `--revalidate`.  Measured: all checked BUILT runs have
    # `rt_<label>.json`, and of 26 REVALIDATED arms NOT A SINGLE one had one.
    #
    # Proven with two instruments that hold each other up -- an arm compared against
    # ITSELF, where by construction nothing can be worse:
    #     mirror1326_off -> mirror1326_off   (rt present)    never_worse_ok = True
    #     RVMIRBV_off    -> RVMIRBV_off      (rt missing)    never_worse_ok = FALSE
    # The only difference is the file.  With that, NO RV pair of this campaign could ever
    # land, no matter how good the mechanism was.  And nobody said so either: the term is
    # not named `*_lost`/`*_regressed`, so every blocking pressure stayed silent, and the
    # "ROUND-TRIP axis NOT measured" line stood as ⚠ beside two harmless hints.
    #
    # ⚠️ THE REPAIR IS NO LOOSENING, IT READS THE RIGHT FILE.  A revalidation does NOT
    #    build -- its rows come frame by frame from the archive of the source label;
    #    only the EYE is different.  The round trip hangs on the ARCHIVE
    #    (`roundtrip(archive, ...)`) and not at all on the eye, so the round trip of the
    #    source archive IS the round trip of these rows.
    # ⚠️ AND NO COPY -- word-for-word the reasoning in `_load_build_status`: a
    #    `rt_<RV-label>.json` would be an artifact that looks like its own measurement for a
    #    label that never built.  What is followed is the PROVENANCE.
    # ⚠️ FAIL-SAFE UNCHANGED: if the source file is missing too, it stays `None` and the
    #    floor keeps blocking.  A missing file must never acquit.
    _rt = {}
    for _tag, _l in (("base", base_label), ("cand", cand_label)):
        _rp = RESULTS/f"rt_{_l}.json"
        if not _rp.exists():
            _rq = _quelllabel(_l)
            if _rq != _l:
                _rp = RESULTS/f"rt_{_rq}.json"
        _rt[_tag] = json.load(open(_rp)) if _rp.exists() else None
        # ⚠ NO SILENT TRUNCATION (2026-08-30).  Since rt_topo truncates at RT_DEADLINE
        # and writes what is finished, a pillar file CAN be a partial measurement.
        # A partial measurement that looks like a full one would be exactly the gameable
        # hole: 5 of 200 measured, all 5 good, pillar "passed".  The side file says so,
        # so the gate says it too -- unasked, in the same output as the verdict.
        _mp = Path(str(_rp)[:-5] + ".meta.json")
        if _rp.exists() and _mp.exists():
            try:
                _m = json.load(open(_mp))
                if int(_m.get("n_skipped", 0)) > 0:
                    _req = int(_m.get("n_requested", 0)) or 1
                    print(f"[loop][rt] ⚠ {_tag} ({_rp.name}) is a PARTIAL measurement: "
                          f"{_m.get('n_measured')} of {_req} systems "
                          f"({100.0*int(_m.get('n_measured',0))/_req:.0f} %), "
                          f"{_m.get('n_skipped')} truncated after RT_DEADLINE.")
                    print(f"[loop][rt]    The pillar judges over this subset, not "
                          f"over the archive.  First skipped: "
                          f"{', '.join((_m.get('skipped') or [])[:5])}")
            except Exception:
                pass
    rt_lost = []
    rt_unscored = sorted(set(_rt["base"] or {}) - set(_rt["cand"] or {})) if (_rt["base"] and _rt["cand"]) else []
    # ---- A TIMEOUT IS MACHINE LOAD HERE TOO (2026-08-28) -----------------------------
    # `rt_unscored` has exactly the build form of `build_lost`: set(base) - set(candidate).  The
    # timeout deduction was added on 25 Aug but ONLY there, and so the same machine-load
    # artifact keeps blocking through this second gate.
    # DOCUMENTED CASE that exposed it: `stereoff6k` re-read with today's code.  `build_lost`
    # was gone (the four stood correctly as "TIMEOUT, NOT GATING"), and EXACTLY THE SAME
    # FOUR -- TMC212626, TMC192852, TMC021942, TMC081587 -- came back as `ROUND-TRIP AXIS SHRANK`.
    # A system that died at the timeout in the candidate has no round-trip row; that is
    # the same absence as in the build and the same reason.
    # ⛔ NO LOOSENING: `rt_lost` (the base recovered the graph, the candidate no longer --
    #    BOTH have a row) stays gating character for character.  Only the ABSENCE is
    #    removed, and only with a status file; without it the stricter behaviour stays.
    # ⚠️ AND IT REPORTS ITSELF, see `_print_losses` -- a truncation that stays silent no
    #    longer exists here (the same lesson as the 200-cap on the loss list).
    rt_unscored_timeout_only = []
    if _cand_status and rt_unscored:
        rt_unscored_timeout_only = [rc for rc in rt_unscored
                                    if _cand_status.get(rc) in _CENSORED_BUILD]
        if rt_unscored_timeout_only:
            rt_unscored = [rc for rc in rt_unscored
                           if _cand_status.get(rc) not in _CENSORED_BUILD]
    if _rt["base"] and _rt["cand"]:
        for rc in sorted(set(_rt["base"]) & set(_rt["cand"])):
            if _rt["base"][rc].get("rt_ok") and not _rt["cand"][rc].get("rt_ok"):
                rt_lost.append(rc)
    # ---- POLYHEDRON FLOOR: the eye MEASURED poly_match and nothing ever acted on it.  TMC019603 builds
    # a T-4 tetrahedron where the crystal is an SS-4 seesaw, manifold_gate 1.525, and passed as healthy.
    # Binary and loss-only, like the round-trip: a system whose build matched the crystal's polyhedron
    # may not stop matching it.  (A system that never matched cannot lose it, so the many systems the
    # construction cannot yet reach block nothing.)
    # ══ FIX 2 (2026-09-04): THE ONE MEMBER OF THIS FAMILY WITHOUT ANY GUARD ═══
    # Measured in the audit (register #322), cross-checked on 681 verdicts:
    #     poly_cshm_regressed       topo_correct_frame · _nd_base · _frame_switched
    #     poly_type_lost            topo_correct_frame · _nd_base · _frame_switched
    #     poly_became_unassessable  topo_correct_frame · _nd_base
    #     poly_lost                 NONE               <- fires in 143 of 681
    #
    # THE PROOF, on real rows: TMC044209 (`bbre6k_off -> _on`) has
    #     n_frames 33 -> 81   frame0_rmsd 0.924 -> 0.924 (stock untouched)
    #     best_valid_rmsd 0.883 -> 0.869 (BETTER)   poly_ccdc SPY-5 -> SPY-5
    #     poly_build SPY-5 -> TBP-5      poly_match true -> false
    # `_frame_switched(TMC044209)` is True.  ⇒ `poly_type_lost` excuses it
    # TODAY, `poly_lost` keeps blocking it.  Two terms, the same column
    # `poly_build`, opposite verdicts.
    #
    # ⚠️ ALIGNMENT, NO LOOSENING.  No threshold is moved and no new exception is
    #    invented -- the three conditions already stand verbatim at the siblings.
    #    A build that loses the crystal form WITHOUT a better frame coming in still
    #    fires: `_frame_switched` does not touch it.
    # ⚠️ `is not True` -> `is False` additionally closes the gap from #321:
    #    a `None` in the candidate is NOT measured and must not be a loss.
    # ⚠️ Default OFF -> byte-identical.
    if os.environ.get("LOOP_GATE_POLY_LOST_GUARDS", "0") == "1":
        poly_lost = [rc for rc in both
                     if B[rc].get("poly_match") is True
                     and B[rc].get("topo_correct_frame") and rc not in _nd_base
                     and not _frame_switched(rc)
                     and C[rc].get("poly_match") is False]
        poly_lost_unmeasured = [rc for rc in both
                                if B[rc].get("poly_match") is True
                                and C[rc].get("poly_match") is None]
    else:
        poly_lost = [rc for rc in both
                     if B[rc].get("poly_match") is True and C[rc].get("poly_match") is not True]
        poly_lost_unmeasured = []
    # ---- COMPLETENESS FLOOR.  "completeness is holy" was doctrine and had no guard: losing an
    # isomer only raised n_isomers_missing inside the SOFT gate, and three had to vanish before the
    # severe-regression threshold noticed.  A fix may never realise FEWER coordination isomers than
    # the baseline did.  Loss-only: a system that realises none cannot lose one, so the systems the
    # construction cannot yet reach block nothing.  Adding isomers is free -- that is the point.
    # ...and it is a COUNT, so the same scope rule as realism applies: on a system whose baseline is
    # nondeterministic the before-value is a draw, not a number.  This floor fired on TMC196695 the very
    # first time it ran (9 isomers vs 8) -- and TMC196695 is one of the seven flaky systems.  The floor
    # was right; its scope was not.  Flaky systems are reported, never counted as a regression.
    # COMPLETENESS = COVERAGE OF THEORY OVER A TOPOLOGICALLY-CORRECT MANIFOLD, not raw built-count.
    # The raw-count floor fired on PHANTOMS (project_bisect_verdict_and_isomer_hole_2026_07_10):
    # TMC190466 baseline built=16 with theory=2 and topo_correct=FALSE; a loose Ag-Sb bond let
    # geometrically-distinct-but-chemically-identical variants of a WRONG topology survive MolBar
    # dedup.  Polya/Burnside is an UPPER BOUND -- 16 real coordination isomers where theory allows 2
    # is impossible; the excess is dedup failure, not completeness.  A fix that shortens the bond,
    # collapses the 16 phantoms to the near-theory count AND makes the system topology-correct for the
    # first time then registered as "isomers lost" -- the floor punished a correction.
    # Two guards, both required for a loss to count:
    #   (1) the BASELINE must be topology-correct -- an isomer count over a manifold with no valid
    #       frame is counting variants of a wrong structure, not coordination isomers (same scope rule
    #       as "realism on a nondeterministic baseline is a draw").
    #   (2) compare EFFECTIVE isomers = min(built, theory) -- realisation beyond the theoretical bound
    #       is over-split, not completeness, so it cannot be "lost".
    def _eff_iso(r):
        b, t = r.get("n_isomers_built"), r.get("n_isomers_theory")
        if b is None: return None
        return min(b, t) if t else b
    _iso_all = []
    _iso_broken = []            # baseline had no valid frame -> its isomer count is not a measurement
    for rc in both:
        _eb, _ec = _eff_iso(B[rc]), _eff_iso(C[rc])
        if _eb is None or _ec is None or _ec >= _eb:
            continue
        #   (3) COMPARABLE THEORY (2026-07-30, user-approved).  n_isomers_theory is derived from a
        #       CONCRETE frame -- the Polya count depends on the classified polyhedron, and different
        #       frames of one manifold can classify differently (OC-6 and TPR-6 have different isomer
        #       counts).  A reordering fix therefore moves the theory baseline underneath the count.
        #       Proven on TMC139391 with BYTE-IDENTICAL frame sets in both arms: 2/2 -> 1/1, i.e. built AND
        #       theory both fell and isomer_coverage_pct stayed at 100.0 in both.  Comparing absolute
        #       counts across a moved baseline is not a measurement, so when the theory differs the
        #       floor judges COVERAGE, which is the order-invariant quantity.  With equal theory
        #       nothing changes -- a genuinely lost isomer keeps firing exactly as before.
        _tb, _tc = B[rc].get("n_isomers_theory"), C[rc].get("n_isomers_theory")
        if _tb is not None and _tc is not None and _tb != _tc:
            _cb, _cc = B[rc].get("isomer_coverage_pct"), C[rc].get("isomer_coverage_pct")
            if _cb is None or _cc is None or _cc >= _cb - 1e-9:
                continue                     # coverage held (or is unmeasurable) -> nothing was lost
        d = {"rc": rc, "base": B[rc].get("n_isomers_built"), "cand": C[rc].get("n_isomers_built"),
             "eff_base": _eb, "eff_cand": _ec, "theory": B[rc].get("n_isomers_theory"),
             "theory_cand": _tc,
             "cov_base": B[rc].get("isomer_coverage_pct"), "cov_cand": C[rc].get("isomer_coverage_pct"),
             # (4) THE ORDER-INDEPENDENT COUNTER (2026-09-06, synthesis rank 5).  The eye counts
             #     under DELFIN_EYE_ISOMER_HONESTY=1 the DISTINCT coordination isomers per
             #     frame fingerprint (`isomer_distinct_n`, eye.py ~1925-1961) -- independent
             #     of the CN majority and the Spec-Frame on which `n_isomers_built` hangs
             #     (the wandering denominator, ice list (1)).  Always recorded, never
             #     trusted: it is read only under LOOP_GATE_ISOMERS_DISTINCT=1 (below).
             "distinct_base": B[rc].get("isomer_distinct_n"), "distinct_cand": C[rc].get("isomer_distinct_n"),
             "fp_failed_base": B[rc].get("iso_fp_failed"), "fp_failed_cand": C[rc].get("iso_fp_failed"),
             "nfr_base": B[rc].get("n_frames"), "nfr_cand": C[rc].get("n_frames")}
        if not B[rc].get("topo_correct_frame"):
            _iso_broken.append(d)
        else:
            _iso_all.append(d)
    # ===== LOOP_GATE_ISOMERS_DISTINCT (default OFF, pre-registered 2026-09-06) =============
    # A "lost" isomer where (a) both arms carry the fingerprint counter and no
    # fingerprint failed, (b) the candidate does NOT have fewer distinct isomers and
    # (c) does NOT have fewer frames, is a RENAME, not a loss: all frames are still there,
    # only their assignment moved with the majority (TMC137965 3 -> 1 with 27 unchanged
    # frames + 2 new, register 01 Sep.).  Thesis, measured at frame level: monocap19 17/17,
    # unionhapto10k 9/9, torsff6k 64/65 blockers with OFF ⊆ ON (reader 05 Sep.).
    # ⚠️ Known gap: a SWAP (one isomer away, another new, same numbers) falls
    #    through (b)+(c).  By construction it can only happen without existing_frames_proven_intact
    #    possible, and the landing gate reads that field separately.  If the counter is missing in one arm,
    #    the switch CHANGES NOTHING -- byte-identical to the previous gate.
    _iso_relabelled = []
    if os.environ.get("LOOP_GATE_ISOMERS_DISTINCT", "0") == "1":
        _keep = []
        for d in _iso_all:
            _ok = (d["distinct_base"] is not None and d["distinct_cand"] is not None
                   and not d["fp_failed_base"] and not d["fp_failed_cand"]
                   and d["distinct_cand"] >= d["distinct_base"]
                   and d["nfr_base"] is not None and d["nfr_cand"] is not None
                   and d["nfr_cand"] >= d["nfr_base"])
            (_iso_relabelled if _ok else _keep).append(d)
        if _iso_relabelled:
            print(f"[loop] ISOMERS_DISTINCT: {len(_iso_relabelled)} of {len(_iso_all)} isomer 'losses' are "
                  f"renames (fingerprint counter and frame count did not fall): "
                  f"{' '.join(d['rc'] for d in _iso_relabelled[:12])}")
        _iso_all = _keep
    isomers_lost = [d for d in _iso_all if d["rc"] not in _nd_base]
    isomers_unverifiable = [d for d in _iso_all if d["rc"] in _nd_base] + _iso_broken
    # ===== ISOMERS GAINED -- the mirror-image term (2026-08-29) ==========================  
    # OCCASION.  The swarm measured the axis out: on `RVU_unioniso10k` stand
    #   n_isomers_built          436 gains :  16 losses
    #   n_isomers_built_molbar  1633 gains :   0 losses
    #   arrangement_n_realized   198 gains :   0 losses
    # Three independent counting instruments, two of them WITHOUT any loss.  And the reason
    # why the gate sees none of it: the only isomer carrier wired there is
    # `ccdc_isomer_realized`, a BOOLEAN -- at a gain from 1 to 5 isomers it stands
    # long since at `true`.  Measured: 363 of the 436 gains (83 %) are invisible to it, and
    # NOT ONE of the 16 count losers fires `isomers_lost`.  Punishment axis and counting axis
    # are DISJOINT.
    #
    # 🔑 THE SAME FOUR TMC098611 AS THE LOSS, mirrored -- otherwise gain and loss would
    #    have different denominators, and the balance would be embellished instead of measured:
    #      (1) effective isomers `min(built, theory)`  -- overcounting is not a gain
    #      (2) with differing theory, the COVERAGE counts, not the absolute number
    #      (3) the BASELINE must be topology-correct
    #      (4) nondeterministic baselines (`_nd_base`) count neither as loss
    #          nor as gain
    #
    # ⚠️ WHY THE NUMBER HERE IS AGGREGATION-SAFE -- the question `h_realism` already
    #    failed on today.  `n_isomers_built` is NO maximum over frames, but a MANIFOLD
    #    property: the number of realised isomers.  Attaching frames can only raise it,
    #    never lower it -- so a gain is real, and equally a drop.  With `h_realism_worst_sev`
    #    (a maximum), 193 of 201 "worsenings" were pure growth; here that path does not exist.
    _iso_gain = []
    for rc in both:
        _eb, _ec = _eff_iso(B[rc]), _eff_iso(C[rc])
        if _eb is None or _ec is None or _ec <= _eb:
            continue
        _tb, _tc = B[rc].get("n_isomers_theory"), C[rc].get("n_isomers_theory")
        if _tb is not None and _tc is not None and _tb != _tc:
            _cb, _cc = B[rc].get("isomer_coverage_pct"), C[rc].get("isomer_coverage_pct")
            if _cb is None or _cc is None or _cc <= _cb + 1e-9:
                continue          # theory moved and coverage NOT better -> no gain
        if not B[rc].get("topo_correct_frame"):
            continue
        if rc in _nd_base:
            continue
        _iso_gain.append(rc)
    isomers_gained = _iso_gain
    # DEFAULT OFF: without `LOOP_GATE_ISOMERS_NET=1` the term changes NOTHING in the
    # verdict.  It is only RECORDED, so its reach is readable in every verdict before it
    # ever gates.  Exactly the order that 85 wired-in switches would have needed.
    _iso_net = os.environ.get("LOOP_GATE_ISOMERS_NET", "0") == "1"
    # ---- CCDC-ISOMER FLOOR (HARD).  The isomer that actually crystallised -- INCLUDING its prochiral
    # +/- fold (N-H-aware, DELFIN_EYE_NH_STEREO) -- MUST stay built.  ccdc_isomer_realized true->false is
    # never allowed (SHIP_PATH: the crystal's isomer is ALWAYS buildable).  Loss-only; the field is None on
    # both sides without NH_STEREO in the eye env, so it then contributes nothing.  VALID-BASELINE scope
    # (2026-07-16, SAME artifact class as ccdc_pucker_lost): fire only when the BASELINE had a topo-correct
    # frame.  A "realisation" on a manifold with NO valid frame (TMC158073: ALARM_no_valid + topo=false in BOTH
    # off and on) is a fingerprint match on a BROKEN frame, not a real build -- losing it is no regression on
    # a good structure.  Firing-side VERIFIED: TMC126816 (off topo=true, valid) STILL fires when its isomer drops.
    ccdc_isomer_lost = [rc for rc in both
                        if B[rc].get("ccdc_isomer_realized") is True
                        and B[rc].get("topo_correct_frame")
                        and C[rc].get("ccdc_isomer_realized") is not True
                        and rc not in _nd_base]
    # ---- POLY-DISTORTION FLOOR.  poly_cshm_vs_ccdc = the build's CShM to the CRYSTAL polyhedron (0=ideal;
    # matched median 0.25 vs mismatched 8.05).  A fix may not make the build fit the crystal's polyhedron
    # WORSE (trading identity for distortion, or clashing the coordination).  Loss-only, baseline
    # topology-correct + deterministic, noise band (CShM units) so tiny wobble is not a regression.
    _poly_cshm_band = float(os.environ.get("LOOP_POLY_CSHM_BAND", "1.0"))
    poly_cshm_regressed = [rc for rc in both
                           if B[rc].get("poly_cshm_vs_ccdc") is not None
                           and C[rc].get("poly_cshm_vs_ccdc") is not None
                           and B[rc].get("topo_correct_frame") and rc not in _nd_base
                           # FRAME-SWITCH GUARD, see the reasoning at `_frame_switched`:
                           # `poly_cshm_vs_ccdc` is the CShM of the BEST-FITTING frame.  If the
                           # candidate found a better one, this term compares two
                           # DIFFERENT frames.  The sibling term `tier2_regressed` excludes
                           # exactly that since 08 Aug; here it was missing.
                           and not _frame_switched(rc)
                           and (C[rc]["poly_cshm_vs_ccdc"] - B[rc]["poly_cshm_vs_ccdc"]) > _poly_cshm_band]
    # ---- POLY-TYPE FLOOR (User 2026-07-20 eye-review: the build makes a TRIGONAL PRISM where the crystal
    # has an OCTAHEDRON — the DOMINANT polyhedron defect the human eye flagged, MEASURED (poly_build vs
    # poly_ccdc) but ungated; ~13% of topo-correct systems build the wrong TYPE).  A fix may not regress a
    # system that built the crystal's polyhedron TYPE to a DIFFERENT type.  Categorical (cleaner than CShM,
    # where a distorted-but-right-type reads borderline while a clean prism-vs-octahedron reads only ~8);
    # loss-only, valid-baseline + deterministic-scoped -> 0 on a self-compare.  poly_ccdc is the SAME
    # crystal on both sides, so the comparison isolates the BUILD's type choice.
    # ═══ THE GUARD THE IMMEDIATE NEIGHBOR HAS HAD SINCE 08 AUG (2026-08-29) ═════
    #
    # `poly_cshm_regressed` sits thirty lines above, reads the SAME frame selection (the
    # best valid frame) and carries `not _frame_switched(rc)` with exactly this
    # reasoning: "if the candidate found a better one, this term compares two DIFFERENT
    # FRAMES ... the sibling term `tier2_regressed` has excluded exactly that since
    # 08 Aug; here it was missing."  Here it was missing too.
    #
    # `poly_build` is the polyhedron TYPE OF THE BEST FRAME.  When the manifold grows
    # and another frame moves closer to the crystal, the string switches -- without the
    # build having become worse.  Measured on `RVU_unioniso10k`:
    #     TMC085180  frames  3 -> 22   rmsd 1.399 -> 1.342   OC-6  -> TPR-6
    #     TMC034834  frames  2 -> 66   rmsd 1.737 -> 0.705   SPY-5 -> TBP-5
    # For TMC034834 the RMSD falls from 1.737 to 0.705 -- the build moves DRAMATICALLY closer
    # to the crystal and is blocked exactly for that.  SPY-5 and TBP-5 lie on the
    # Berry continuum; a CShM assignment flips easily there.
    #
    # 🔑 THE EYE ALREADY KNOWS IT BETTER.  In BOTH arms `poly_match = true`,
    #    and `poly_cshm_vs_ccdc` FALLS (TMC085180 7.505 -> 6.717; TMC034834 7.583 -> 4.704).
    #    The manifold keeps realising the crystal polyhedron and moves closer to it.
    #
    # ⚠️ AND IT DOES NOT MAKE THE TERM BLIND -- measured beforehand, not hoped: over 295
    #    arm pairs it fires 399 times, 83 (20.8 %) of them with a frame switch.  316 cases
    #    (79.2 %) keep blocking unchanged, e.g. TMC041315 in `RVC_collapse075`.
    poly_type_lost = [rc for rc in both
                      if B[rc].get("poly_build") and B[rc].get("poly_ccdc")
                      and C[rc].get("poly_build") and C[rc].get("poly_ccdc")
                      and B[rc].get("topo_correct_frame") and rc not in _nd_base
                      and not _frame_switched(rc)                          # FRAME-SWITCH GUARD
                      and B[rc]["poly_build"] == B[rc]["poly_ccdc"]        # baseline built the RIGHT type
                      and C[rc]["poly_build"] != C[rc]["poly_ccdc"]]       # candidate broke it to the wrong type
    # ===== THE HOLE: NULL MEANT "NOT ASSESSABLE" INSTEAD OF "WORST CASE" ==========
    # Measured 2026-08-18 over four archives: 2623 systems (28.7 %) carry
    # `poly_build == null`, and they account for **23.4 % of the TOTAL hardness mass**.
    # But all four polyhedron floors here require non-null in BOTH arms:
    # the `poly_match` floor, `poly_cshm_regressed`, `poly_type_lost` above and
    # `_AGG_AXES`.  ⇒ **No A/B can ever reward a repair of this mass, and none can
    # ever punish its destruction.**  That is a Goodhart hole in the gate itself:
    # the largest ignored block is invisible by construction.
    #
    # And `null` here is NOT "unknown".  It is 98.63 % the same bit as
    # `ALARM_no_valid`, i.e. "no frame was simultaneously realistic AND
    # topology-correct".  A candidate that flips a system from named to null
    # has taken its last valid frame away -- that is the worst single damage of
    # all and is not counted today.
    #
    # DELFIN/LOOP_POLY_NULL_IS_LOSS (default 0 -> the list stays empty, everything
    # byte-identical).  Deliberately its OWN term and not folded into
    # `poly_type_lost`: it measures something else (loss of assessability instead
    # of loss of type), and a term that counts two things cannot be decomposed
    # afterwards.
    poly_became_unassessable = []
    if os.environ.get("LOOP_POLY_NULL_IS_LOSS", "0") == "1":
        poly_became_unassessable = [rc for rc in both
                                    if B[rc].get("poly_build")
                                    and not C[rc].get("poly_build")
                                    and B[rc].get("topo_correct_frame")
                                    and rc not in _nd_base]
    # ---- LIGAND-QUALITY FLOOR (User 2026-07-14: a poly/isomer fix must NOT make the ligands clash/worse).
    # n_broken_frames may not rise BEYOND the frames added: (C.broken - B.broken) > (C.frames - B.frames)
    # means an EXISTING frame DEGRADED (a modifying regression -- D8 SP-4 clashing a bulky ligand), while
    # purely ADDITIVE broken frames (new folds/conformers) are completeness, not punished.  Baseline
    # topology-correct + deterministic.
    def _nbk(r): return r.get("n_broken_frames") or 0
    def _nfr(r): return r.get("n_frames") or 0
    # ═══ FRAME LOSS WITHOUT CAPABILITY LOSS (2026-09-02, user decision) ═══════════════
    #
    # OCCASION.  `mirrleg6k` -- the closest landing candidate there ever was (n_compared 5747,
    # n_intersection 1571) -- still fails on TWO systems after every instrument correction.
    # Re-measured, arm against arm:
    #
    #                       TMC000003              TMC226271
    #     n_frames          58 -> 59            89 -> 90
    #     n_broken_frames   20 -> 22            71 -> 73
    #     INTACT frames     38 -> 37  (-1)      18 -> 17  (-1)
    #     topo_correct      True -> True        True -> True
    #     best_valid_rmsd   1.808 -> 1.808      0.249 -> 0.249
    #     ccdc_pucker       True -> True        True -> True
    #     ccdc_isomer         --                True -> True
    #     built isomers     3 -> 3              2 -> 2
    #
    # ONE intact frame disappears each, two broken ones come.  That is REAL -- but it is
    # NO capability loss: no crystal isomer, no crystal pucker, no topology, the best frame
    # identical to three digits.  What falls away is a conformer.
    #
    # ⚠️ WHY THIS IS A REAL LOOSENING AND MUST LOOK LIKE THIS.  Without a quantity cap the
    # rule "frame loss does not matter as long as the capabilities hold" would be attackable
    # by any mechanism that swaps MANY intact frames for few broken ones without a capability
    # flipping.  Hence two caps, and the absolute one is the operative one:
    #     LOOP_GATE_FRAMELOSS_MAX_ABS   (default 1)      at most ONE intact frame
    #     LOOP_GATE_FRAMELOSS_MAX_FRAC  (default 0.10)  and at most 10 % of them
    # The second binds only below 10 intact frames -- there a loss is relatively large.
    # ⚠️ HONEST ABOUT IT: 0.10 is chosen so that TMC226271 (1 of 18) gets through.  The
    # load-bearing cap is the ABSOLUTE 1; the rate is a second belt.
    #
    # Default OFF -> byte-identical.  A missing number does NOT acquit (the same
    # rule as with `_gd_excused`).
    _FV_AN = os.environ.get("LOOP_GATE_FRAMELOSS_CAPABILITY_GUARD", "0") == "1"
    _FV_MAX_ABS = int(os.environ.get("LOOP_GATE_FRAMELOSS_MAX_ABS", "1"))
    _FV_MAX_FRAC = float(os.environ.get("LOOP_GATE_FRAMELOSS_MAX_FRAC", "0.10"))
    _FV_GRUND: dict = {}
    _FV_BELEG: dict = {}
    # The capabilities anchored at the CRYSTAL -- wording mirrored from the `*_lost`
    # blocking terms, so the guard and the gate do not drift apart.
    _FV_CAPS = ("ccdc_isomer_realized", "ccdc_pucker_realized", "ccdc_backbone_realized",
                "ccdc_arrangement_realized", "ccdc_biaryl_realized", "ccdc_pyramid_realized",
                "ccdc_atropisomer_realized", "ccdc_linkage_realized",
                "ccdc_bridge_config_realized", "ccdc_hapto_modes_realized",
                "ccdc_backbone_stereo_realized", "stereo_config_realized")

    def _fv_excused(rc):
        """May a frame loss be excused because NO capability falls?"""
        if not _FV_AN:
            return False
        _b, _c = B[rc], C[rc]
        # (1) NO crystal-anchored capability may flip.  That is the condition the user
        #     set: losing a ccdc isomer is a blocker.
        for _k in _FV_CAPS:
            if _b.get(_k) is True and _c.get(_k) is not True:
                _FV_GRUND[rc] = "%s True -> %s -- FAEHIGKEIT verloren" % (_k, _c.get(_k))
                return False
        # (2) Topology holds
        if _b.get("topo_correct_frame") and not _c.get("topo_correct_frame"):
            _FV_GRUND[rc] = "topo_correct_frame True -> False"
            return False
        # (3) The BUILT isomer count may not sink (denominator-independently computed)
        _tb, _tc = _b.get("n_isomers_theory"), _c.get("n_isomers_theory")
        _mb, _mc = _b.get("n_isomers_missing"), _c.get("n_isomers_missing")
        if all(isinstance(_x, int) for _x in (_tb, _tc, _mb, _mc)):
            if (_tc - _mc) < (_tb - _mb):
                _FV_GRUND[rc] = ("GEBAUTE Isomere %d -> %d gesunken"
                                 % (_tb - _mb, _tc - _mc))
                return False
        # (4) The best frame may not become worse
        _rb, _rc = _b.get("best_valid_rmsd"), _c.get("best_valid_rmsd")
        if isinstance(_rb, (int, float)) and isinstance(_rc, (int, float)) and _rc > _rb + 1e-6:
            _FV_GRUND[rc] = "best_valid_rmsd %.3f -> %.3f schlechter" % (_rb, _rc)
            return False
        # (5) QUANTITY CAP on the INTACT frames
        _fb, _fc = _b.get("n_frames"), _c.get("n_frames")
        _kb, _kc = _b.get("n_broken_frames"), _c.get("n_broken_frames")
        if not all(isinstance(_x, int) for _x in (_fb, _fc, _kb, _kc)):
            _FV_GRUND[rc] = "Framezaehler fehlen -- eine fehlende Zahl spricht nicht frei"
            return False
        _hb, _hc = _fb - _kb, _fc - _kc          # intact frames per arm
        _verlust = _hb - _hc
        if _verlust > _FV_MAX_ABS:
            _FV_GRUND[rc] = ("%d heile Frames verloren > Schranke %d"
                             % (_verlust, _FV_MAX_ABS))
            return False
        if _verlust > 0 and _verlust > _FV_MAX_FRAC * max(1, _hb):
            _FV_GRUND[rc] = ("%d von %d heilen Frames (%.1f %%) > Quote %.0f %%"
                             % (_verlust, _hb, 100.0 * _verlust / max(1, _hb),
                                100.0 * _FV_MAX_FRAC))
            return False
        _FV_BELEG[rc] = {"heil": [_hb, _hc], "verlust": _verlust,
                         "frames": [_fb, _fc], "kaputt": [_kb, _kc],
                         "schranke_abs": _FV_MAX_ABS, "schranke_quote": _FV_MAX_FRAC}
        return True

    broken_regressed = [rc for rc in both
                        if B[rc].get("topo_correct_frame") and rc not in _nd_base
                        and (_nbk(C[rc]) - _nbk(B[rc])) > max(0, _nfr(C[rc]) - _nfr(B[rc]))
                        and not _fv_excused(rc)]
    # ---- HARD-FINDING FLOOR (User 2026-07-15 "everything the eye sees must go into the gate"): a MODEST hard
    # finding (severity 1-3) leaves gate_score below the 3.0 broken threshold AND raises manifold_gate
    # below the severe=5.0 band, so NEITHER broken_regressed NOR good_regressions reacts -- the eye SEES
    # the defect but the gate would stay blind.  n_hard_frames = frames carrying >=1 hard finding (core OR
    # battery, any severity); it may rise only by the frames ADDED (additive completeness/isomers), never
    # on an EXISTING baseline frame.  isinstance-guarded so an OLDER baseline (no n_hard_frames key) is
    # DORMANT (not spuriously gated) until both sides report it.  Loss-only, deterministic-baseline-scoped,
    # topology-correct baseline -> 0 on a self-compare.
    def _nhf(r): return r.get("n_hard_frames") or 0
    hard_frames_regressed = [rc for rc in both
                             if B[rc].get("topo_correct_frame") and rc not in _nd_base
                             and isinstance(C[rc].get("n_hard_frames"), int)
                             and isinstance(B[rc].get("n_hard_frames"), int)
                             and (_nhf(C[rc]) - _nhf(B[rc])) > max(0, _nfr(C[rc]) - _nfr(B[rc]))
                             # THE SAME guard as at `broken_regressed` -- a
                             # frame loss without capability loss, within the
                             # quantity cap.  Default OFF -> byte-identical.
                             and not _fv_excused(rc)]
    # ---- CCDC-PUCKER FLOOR (conformer axis, loss-only, GATING).  The crystal's ring-pucker (ligand rings
    # AND metallacycles) realised in the base manifold MUST NOT go true->false (a fix dropped the crystal's
    # conformer).  Loss-only + deterministic-baseline-scoped -> 0 on a self-compare.  Wired into
    # never_worse_ok (User 2026-07-14 "the conformer loss simply counted in"); verified 0 spurious on the
    # D8 additive A/B.  Metallacycle basin coarsened (_MC_PLANAR_Q 0.45) so it is noise-robust.
    ccdc_pucker_lost = [rc for rc in both
                        if B[rc].get("ccdc_pucker_realized") is True
                        and C[rc].get("ccdc_pucker_realized") is not True
                        # SHARPNESS (2026-07-16): a crystal-pucker "loss" on a system with NO topo-correct valid
                        # baseline frame (e.g. a d8-no-valid system whose pucker sits on a broken frame) is not a
                        # real CONFORMER loss -- the whole build is broken regardless.  Scope to a valid baseline,
                        # exactly like broken_regressed / the isomer floor (which already exclude broken baselines),
                        # so the pucker floor stops firing on broken-baseline artefacts (TMC050537 in pool_d8novalid).
                        and B[rc].get("topo_correct_frame")
                        and rc not in _nd_base]
    # ---- CCDC-BACKBONE FLOOR (conformer axis, loss-only, GATING).  The ACYCLIC ligand-backbone rotamers
    # the crystal shows must not be realised LESS: ccdc_backbone_frac may not DROP (a fix that stops
    # sampling a crystal backbone conformer).  Graded (fraction, not bool) + small band so deterministic
    # wobble is not a regression; deterministic-baseline-scoped -> 0 on a self-compare.
    _bb_band = float(os.environ.get("LOOP_BACKBONE_BAND", "0.001"))
    ccdc_backbone_lost = [rc for rc in both
                          if B[rc].get("ccdc_backbone_frac") is not None
                          and C[rc].get("ccdc_backbone_frac") is not None
                          and B[rc].get("topo_correct_frame") and rc not in _nd_base
                          and (B[rc]["ccdc_backbone_frac"] - C[rc]["ccdc_backbone_frac"]) > _bb_band]

    # ═══ THE GAIN SIDE OF THE CRYSTAL AXES (2026-08-25, user: "align loop and gate
    #     in this direction") ══════════════════════════════════════════════
    #
    # WHAT WAS MISSING HERE, and it explains 0 of 85 landings completely: the verdict
    # knows TWELVE `ccdc_*_lost` fields and NOT ONE `ccdc_*_gained`.  A lever that
    # ADDS the crystal conformer on 500 systems produces no number anywhere; one that
    # loses it on ONE system produces a blocker.  The gate -- and already the measurement
    # note before it -- was blind to PROGRESS and saw only the DAMAGE.
    #
    # HOW LARGE THE GAP IS, measured on 25 Aug over `rows_census50k.json`
    # (36,079 crystal-related systems):
    #     backbone     missing 15543 of 29364   52.9 %   <- largest gap overall
    #     arrangement  missing 11524 of 30477   37.8 %
    #     pucker       missing  7343 of 29137   25.2 %
    #     isomer       missing  7638 of 35335   21.6 %
    #   All four fulfilled at once: 11,945 = 33.1 %.
    #
    # ⚠ WHAT IS HERE IS NO LOOSENING, AND THAT IS THE WHOLE POINT.  No prohibition term
    # is removed, no cap lowered, `never_worse_ok` stays character for character as it
    # was.  Only the OTHER DIRECTION of the SAME detector is counted, with the same
    # sharpenings (topology-correct baseline, deterministically scoped, same band).
    # With that, progress toward the goal becomes for the first time a NUMBER instead of
    # a feeling -- and the question whether a large gain may outweigh a small loss becomes
    # DECIDABLE instead of remaining unaskable.
    # ⛔ That question is NOT answered here.  A net rule would be gameable (completeness
    #    is holy) and needs its own measurement over the verdict corpus before anyone
    #    switches it on.  First measure, then talk.
    ccdc_isomer_gained = [rc for rc in both
                          if B[rc].get("ccdc_isomer_realized") is not True
                          and C[rc].get("ccdc_isomer_realized") is True
                          and C[rc].get("topo_correct_frame") and rc not in _nd_base]
    ccdc_pucker_gained = [rc for rc in both
                          if B[rc].get("ccdc_pucker_realized") is not True
                          and C[rc].get("ccdc_pucker_realized") is True
                          and C[rc].get("topo_correct_frame") and rc not in _nd_base]
    ccdc_backbone_gained = [rc for rc in both
                            if B[rc].get("ccdc_backbone_frac") is not None
                            and C[rc].get("ccdc_backbone_frac") is not None
                            and C[rc].get("topo_correct_frame") and rc not in _nd_base
                            and (C[rc]["ccdc_backbone_frac"] - B[rc]["ccdc_backbone_frac"]) > _bb_band]
    ccdc_arrangement_gained = [rc for rc in both
                               if B[rc].get("ccdc_arrangement_realized") is not True
                               and C[rc].get("ccdc_arrangement_realized") is True
                               and C[rc].get("topo_correct_frame") and rc not in _nd_base]
    stereo_config_gained = [rc for rc in both
                            if B[rc].get("stereo_config_realized") is not True
                            and C[rc].get("stereo_config_realized") is True
                            and C[rc].get("topo_correct_frame") and rc not in _nd_base]
    ccdc_pyramid_gained = [rc for rc in both
                           if B[rc].get("ccdc_pyramid_realized") is not True
                           and C[rc].get("ccdc_pyramid_realized") is True
                           and C[rc].get("topo_correct_frame") and rc not in _nd_base]
    # ---- CCDC-ANCHORED LIGAND/HYBRIDISATION-QUALITY FLOORS (User 2026-07-15: "everything the eye
    # sees must go into the gate ... the loop must see the connections + react").  Each of these
    # 5 axes is XRD-silent BY CONSTRUCTION (realized=True / count=0 on a crystal-vs-itself), so on a
    # deterministic self-compare the floor is 0.  All are env-gated in the eye (None when the axis is
    # OFF) -> DORMANT (empty) until the axis is deliberately switched on for BOTH sides, then they
    # GATE.  Loss-only (true->false) or count-increase; deterministic-scoped (rc not in _nd_base).
    _LOST_UNMEASURED = {}   # FIX 4: axis -> systems whose candidate did NOT measure

    def _lost_true(field):
        # ---- THE MISSING VALID-BASELINE GUARD (2026-08-25) -------------------------------
        #
        # Eight terms hang on this one function, and it lacked what its SIBLING TERMS
        # have long had: `B[rc].get("topo_correct_frame")`.
        #   ccdc_isomer_lost  :1793     ccdc_pucker_lost  :1877     stereo_config_lost  :1976
        # The reasoning stands in the tree itself (at `ccdc_pucker_lost`): a "realisation"
        # on a manifold WITHOUT a valid frame is a fingerprint hit on a BROKEN frame,
        # not a real build.  When such a hit is lost, nothing that was ever there has
        # been lost.
        #
        # MEASURED over the 85 verdicts with `landing_gate`:
        #   ccdc_bridge_config_lost   12/16 refs auf kaputter Grundlinie = 75,0 %
        #   ccdc_hapto_mode_lost      20/36 = 55,6 %      ccdc_atropisomer_lost  5/9  = 55,6 %
        #   ccdc_pyramid_lost         39/82 = 47,6 %      ccdc_linkage_lost      2/5  = 40,0 %
        #   ccdc_biaryl_lost          15/42 = 35,7 %      ccdc_arrangement_lost 52/174 = 29,9 %
        #   ccdc_backbone_stereo_lost  1/8  = 12,5 %
        #   ────────────────────────────────────────────────────────────────────────────
        #   in total 146 of 372 refs (39.2 %) -- and 33 WHOLE blockades fall away with that.
        #
        # ⛔ NO LOOSENING, BUT AN ALIGNMENT.  The condition is word-for-word that of the
        # three sisters; it simply was not given to these eight on 16 Jul.
        # A loss on a valid baseline still gates fully.
        # ⚠ Fail-safe: if the field is missing, `.get()` is None -> falsy -> the term does
        #   NOT fire.  That is the right direction: without proof of a valid baseline no
        #   loss is claimed.  (For `_nd_base` it is the same logic.)
        # ══ FIX 4 (2026-09-04): THE BASE SIDE IS FAIL-SAFE, THE CANDIDATE SIDE IS NOT ══
        # The comment two lines above safeguards `B[...] is True` -- correct.
        # `C[...] is not True` swallows `None`, though, and books it as a LOSS.
        # And the matching eye fields are created in bare `try/except: pass`
        # (`eye.py:2122-2133` biaryl, `:2200-2210` arrangement, `:2324-2338` pyramid):
        # an exception in ONE arm silently leaves `None`.  Then the gate books a
        # NOT MEASURED value as damage.  Register #321.
        # ⚠️ The `None` case does not disappear, it is RELABELLED -- model:
        #    `isomers_unverifiable` (`:2736`).  Sum(old) == Sum(new) +
        #    Sum(unmeasured), system for system; that is exactly the
        #    pre-registered check (4b).
        # ⚠️ Default OFF -> byte-identical.
        if os.environ.get("LOOP_GATE_LOST_NULL_UNMEASURED", "0") == "1":
            _LOST_UNMEASURED[field] = sorted(
                rc for rc in both if B[rc].get(field) is True
                and B[rc].get("topo_correct_frame")
                and C[rc].get(field) is None and rc not in _nd_base)
            return [rc for rc in both if B[rc].get(field) is True
                    and B[rc].get("topo_correct_frame")
                    and C[rc].get(field) is False and rc not in _nd_base]
        return [rc for rc in both if B[rc].get(field) is True
                and B[rc].get("topo_correct_frame")
                and C[rc].get(field) is not True and rc not in _nd_base]
    ccdc_biaryl_lost = _lost_true("ccdc_biaryl_realized")                  # build over-planarised a crystal biaryl twist
    ccdc_backbone_stereo_lost = _lost_true("ccdc_backbone_stereo_realized")  # build lost the crystal cis/trans backbone config
    ccdc_arrangement_lost = _lost_true("ccdc_arrangement_realized")         # build lost the crystal donor trans-pattern
    ccdc_pyramid_lost = _lost_true("ccdc_pyramid_realized")                 # build pyramidalised an sp2 the crystal keeps planar
    ccdc_linkage_lost = _lost_true("ccdc_linkage_realized")                 # build dropped the crystal's ambidentate linkage mode (S-vs-N ...)
    ccdc_atropisomer_lost = _lost_true("ccdc_atropisomer_realized")         # build lost the crystal's axial biaryl M/P sign
    # ---- STEREOCENTRE (R/S) ABSOLUTE-CONFIG COMPLETENESS FLOOR (2026-07-17, human eich TMC026793, the
    # MANTA<->Weddell co-evolution tier-1 floor).  The crystal's FULL absolute stereoisomer (every graph-
    # defined R/S centre + CN4 metal Delta/Lambda twist) that a VALID baseline REALISED must not go
    # true->false: a fix may not DROP the crystal's handedness from the manifold.  COMPLETENESS, never
    # "must match the crystal" -- an ALTERNATIVE valid enantiomer/diastereomer is DIVERSITY, never punished;
    # the floor fires ONLY on LOSING the crystal's own config.  Modelled EXACTLY on ccdc_isomer_lost /
    # ccdc_pucker_lost: loss-only (True -> not-True), VALID-baseline-scoped (a "realisation" on a manifold
    # with NO topo-correct frame is a fingerprint match on a broken frame, not a real build) +
    # deterministic-scoped -> 0 on a self-compare.  Env-gated in the eye (DELFIN_EYE_STEREO_RS): the field
    # is None on both sides when the R/S axis is OFF -> the floor is DORMANT (empty) and the run stays
    # byte-identical, GATING only once the axis is switched on for BOTH sides.
    stereo_config_lost = [rc for rc in both
                          if B[rc].get("stereo_config_realized") is True
                          and B[rc].get("topo_correct_frame")
                          and C[rc].get("stereo_config_realized") is not True
                          and rc not in _nd_base]
    # sp2-donor metal-in-plane: GRADED (count of donors out of the pi-plane may not RISE); baseline
    # topology-correct + deterministic-scoped so a self-compare (equal counts) is 0.
    # ══ GUARD: A COUNT RISES ON A GROWN MANIFOLD BY ITSELF ══
    # (2026-09-04, user decision after register #309.)
    #
    # `n_sp2_donor_out_of_plane` is a COUNT over the manifold, not a fraction and
    # not a maximum.  Whoever ATTACHES frames can only raise it -- even when the share
    # FALLS and the worst deviation gets BETTER.  Measured at TMC033134
    # (`unionhapto10k`, the only system of this term):
    #     off   2 frames   n_out_of_plane 1   oop_max 1.29   manifold_gate 33.874
    #     on    7 frames   n_out_of_plane 2   oop_max 1.05   manifold_gate  6.495
    # Share 1/2 = 0.50 -> 2/7 = 0.286 (HALVED), worst deviation 1.29 -> 1.05 (BETTER),
    # the gate falls by 27 points -- and the term blocks over 1 -> 2.
    # That is anchor class 6 of seven: COUNT instead of fraction.
    #
    # ⚠️ NARROWLY DRAWN, ON PURPOSE.  It fires ONLY when the manifold has grown AND the
    #    share has not risen AND the MAXIMUM has not become worse.  A run that worsens
    #    the chemistry does not satisfy that: there either the share or the worst deviation
    #    rises.  Default OFF -> byte-identical.
    _sp2_guard = os.environ.get("LOOP_GATE_SP2_COUNT_RATE_GUARD", "0") == "1"
    _SP2_BELEG, _SP2_GRUND = {}, {}

    def _sp2_rate_excused(rc):
        if not _sp2_guard:
            return False
        _b, _c = B[rc], C[rc]
        _nb, _nc = _b.get("n_frames"), _c.get("n_frames")
        if not (isinstance(_nb, int) and isinstance(_nc, int) and 0 < _nb < _nc):
            _SP2_GRUND[rc] = "Manifold nicht gewachsen (%s -> %s)" % (_nb, _nc)
            return False
        _qb = float(_b["n_sp2_donor_out_of_plane"]) / _nb
        _qc = float(_c["n_sp2_donor_out_of_plane"]) / _nc
        if _qc > _qb + 1e-9:
            _SP2_GRUND[rc] = ("ANTEIL gestiegen %.3f -> %.3f -- echte Verschlechterung"
                              % (_qb, _qc))
            return False
        _xb, _xc = _b.get("sp2_donor_metal_oop_max"), _c.get("sp2_donor_metal_oop_max")
        if isinstance(_xb, (int, float)) and isinstance(_xc, (int, float)) \
                and float(_xc) > float(_xb) + 1e-9:
            _SP2_GRUND[rc] = ("MAXIMUM schlechter %.3f -> %.3f -- der schlimmste "
                              "Fall ist gewachsen" % (_xb, _xc))
            return False
        _SP2_BELEG[rc] = {"frames": [_nb, _nc],
                          "zahl": [_b["n_sp2_donor_out_of_plane"],
                                   _c["n_sp2_donor_out_of_plane"]],
                          "anteil": [round(_qb, 4), round(_qc, 4)],
                          "oop_max": [_xb, _xc]}
        return True

    sp2_donor_oop_regressed = [rc for rc in both
                               if B[rc].get("n_sp2_donor_out_of_plane") is not None
                               and C[rc].get("n_sp2_donor_out_of_plane") is not None
                               and B[rc].get("topo_correct_frame") and rc not in _nd_base
                               and (C[rc]["n_sp2_donor_out_of_plane"] - B[rc]["n_sp2_donor_out_of_plane"]) > 0
                               and not _sp2_rate_excused(rc)]
    # PER-FRAME hybridisation quality (NOT best-of, user 2026-07-15 "if an atom in a frame has an
    # atypical geometry it must jump into the eye"): the WORST frame's build-vs-crystal sp2 Walsh
    # excess may not RISE -- catches a fix that pyramidalises an sp2 in SOME frame even though the manifold
    # still contains a planar frame (which keeps the best-of ccdc_pyramid_realized True).  XRD-silent by
    # construction (0 on self-compare); baseline topology-correct + deterministic-scoped; band for wobble.
    # ===== EYE BUNDLE ⑥, PART 1 (2026-08-23): THIS TERM NEEDED NO EYE CHANGE ======
    #
    # WHAT WAS WRONG.  The term read ONLY `pyramid_over_worst` -- the MAXIMUM over all
    # frames.  An additive mechanism attaches frames; if even ONE of them carries stronger
    # pyramidalisation than the previous worst, the maximum rises EVEN THOUGH not a single
    # existing frame was touched.  Third term with this design flaw after
    # `smiles_ccdc_regressed` and `root_defects_increased`.
    #
    # MEASURED at `stereoff6k`, the four systems that blocked the best landing candidate:
    #     TMC026317   worst 0.0 -> 22.9   BEST frame 0.0 -> 0.0    3 -> 6 frames
    #     TMC011401   worst 10.5 -> 20.4  BEST frame 0.0 -> 0.0    8 -> 20 frames
    #     TMC155386   worst 0.0 -> 19.2   BEST frame 0.0 -> 0.0    6 -> 15 frames
    #     TMC146793   worst 0.0 -> 24.0   BEST frame 0.0 -> 0.0    7 -> 17 frames
    # The original frames are, in all four, BYTE-IDENTICAL (`head -n <rows_OFF> ON | cmp - OFF`),
    # and the frame count grows by exactly the number of attached `_stereo-` frames.
    #
    # 🔑 THE COMPANION ALREADY EXISTED.  `pyramid_over_max` is, per the eye (eye.py:3092), "best
    # frame's build-vs-crystal Walsh excess" -- exactly the diversity-safe quantity this
    # term needs.  No eye change was needed, only the right column.
    #
    # TWO CONDITIONS, ONE SUFFICES TO FIRE -- and BOTH are dimension-clean:
    #   (1) the BEST frame worsens past the band  -> a real regression hits every frame,
    #       so also the best.  Degrees against degrees.
    #   (2) the NUMBER of affected frames rises faster than the number of ADDED frames ->
    #       attaching alone cannot explain that.  Frames against frames.
    # With that, completeness can no longer be read as a regression, and a genuine
    # worsening still gets through -- via (1) when it hits the best, via (2) when it
    # spoils existing frames.
    # ⚠ If one of the new columns is missing, the term falls back to the OLD, stricter
    # behaviour.  A missing field must never lead to a loosening.
    _pyr_band = float(os.environ.get("LOOP_PYRAMID_BAND", "3.0"))

    def _pyr_fires(rc):
        _b, _c = B[rc], C[rc]
        if _b.get("pyramid_over_worst") is None or _c.get("pyramid_over_worst") is None:
            return False
        if not (_b.get("topo_correct_frame") and rc not in _nd_base):
            return False
        if (_c["pyramid_over_worst"] - _b["pyramid_over_worst"]) <= _pyr_band:
            return False                                  # not even the maximum moved
        _bm, _cm = _b.get("pyramid_over_max"), _c.get("pyramid_over_max")
        _bn, _cn = _b.get("n_frames_pyramid_over"), _c.get("n_frames_pyramid_over")
        if not (isinstance(_bm, (int, float)) and isinstance(_cm, (int, float))
                and isinstance(_bn, int) and isinstance(_cn, int)):
            return True                                   # missing columns -> the old, stricter behaviour
        if (_cm - _bm) > _pyr_band:
            return True                                   # (1) the BEST frame has become worse
        return (_cn - _bn) > max(0, _nfr(_c) - _nfr(_b))   # (2) more affected frames than attached ones

    pyramid_frame_regressed = [rc for rc in both if _pyr_fires(rc)]
    # ---- HAPTO/BRIDGING COMPLETENESS FLOORS (MANIFOLD, 2026-07-15).  Gate on the BUILT count (grounded,
    # loss-only): a fix may not drop a hapticity ring-slip mode or a bridging isomer the manifold HAD; the
    # deficit-vs-theory is a REPORT only (theory can over-count -> never a false block).  Plus the CCDC
    # anchor: the crystal's realised eta-mode / bridge config must not go true->false.  Deterministic-scoped
    # + baseline topology-correct -> 0 on a self-compare; env-gated -> dormant until on for both sides.
    def _bi(r, k):
        v = r.get(k)
        return v if isinstance(v, int) else None
    hapto_modes_lost = [rc for rc in both if B[rc].get("topo_correct_frame") and rc not in _nd_base
                        and _bi(B[rc], "n_hapto_modes_built") is not None and _bi(C[rc], "n_hapto_modes_built") is not None
                        and C[rc]["n_hapto_modes_built"] < B[rc]["n_hapto_modes_built"]]
    bridge_iso_lost = [rc for rc in both if B[rc].get("topo_correct_frame") and rc not in _nd_base
                       and _bi(B[rc], "n_bridging_iso_built") is not None and _bi(C[rc], "n_bridging_iso_built") is not None
                       and C[rc]["n_bridging_iso_built"] < B[rc]["n_bridging_iso_built"]]
    # ---- THE 25 AUG REPAIR WAS NEVER WIRED FOR TWO OF EIGHT (2026-08-28) ----------------
    #
    # The note at `_lost_true` (:2441) names EIGHT terms and measures EIGHT over 85 verdicts --
    # `_lost_true` is called at exactly SIX sites.  Precisely the two with the LARGEST share of
    # broken baselines measured there stayed without a guard:
    #     ccdc_bridge_config_lost  12/16 = 75.0 %      ccdc_hapto_mode_lost  20/36 = 55.6 %
    # And the block comment three lines up already CLAIMS the property ("+ baseline
    # topology-correct") -- the intent thus stood twice in the tree, only never in the
    # code.  The note's reasoning applies here word for word: a "realisation" on a
    # manifold WITHOUT a valid frame is a fingerprint hit on a BROKEN frame; losing it
    # loses nothing that was ever there.  ALIGNMENT with the six sisters, no loosening --
    # a loss on a valid baseline gates fully.
    #
    # ⚠️ DISCLOSED, BECAUSE OTHERWISE IT WOULD BE GOODHART.  This change makes possible a
    # landing that I myself run: `unionhapto31` was blocked by exactly ONE substantive
    # term (`ccdc_hapto_mode_lost` on `TMC144306`), and TMC144306's baseline carries
    # `topo_correct_frame=false`.  The finding therefore does NOT rest on my need, but on
    # three pieces older than it:
    #   (a) the intent is dated 25 Aug and names both terms,
    #   (b) the 55.6 % / 75.0 % were measured there over 85 verdicts, not today,
    #   (c) six sisters have carried the condition unchanged for three days.
    # The effect is reported over ALL verdicts, not only over mine.
    ccdc_hapto_mode_lost = _lost_true("ccdc_hapto_modes_realized")          # build lost the crystal's η-slip mode
    ccdc_bridge_config_lost = _lost_true("ccdc_bridge_config_realized")     # build lost the crystal's μ-bridge config
    # ---- CAUSAL axis-dependency floor (2026-07-15, user "consider axis dependencies"): a fix
    # may not ADD an independent ROOT defect to a good build (the worst frame's causal_triage root count
    # rises).  ROOT-AWARE: a symptom implied by an existing root does NOT count (causal_triage collapsed each
    # root+cascade to one), so only a genuinely NEW independent cause blocks.  Baseline topology-correct +
    # deterministic-scoped -> 0 on a self-compare; contributes nothing until causal is measured on both sides.
    # ===== EYE BUNDLE ⑥, PART 3 (2026-08-23): DIMENSION-CLEAN INSTEAD OF DEFECT COUNT VS FRAME COUNT ==
    # The exception of 2026-07-16 compared a DEFECT COUNT with a FRAME COUNT: "the root
    # count may rise by the number of added frames".  That assumes every attached frame
    # carries AT MOST ONE root defect -- and that does not hold.  A single sibling with
    # three roots raises the maximum by three and tears a tolerance of one.
    # Measured at `atrop10k`: all four reported systems (TMC123362, TMC189759, TMC107708,
    # TMC142694) are BYTE-IDENTICAL without the attached frames, each got exactly ONE
    # frame added.
    #
    # `n_root_defects_best` (eye, MINIMUM over the same per-frame list) makes the check
    # dimension-clean: root count against root count.  Attaching can only lower or hold a
    # minimum; a real worsening raises it, because it hits EVERY frame.
    # ⚠ If the column is missing (rows from before 23 Aug), the old counting variant
    # stays -- a missing field must never lead to a loosening.
    def _root_fires(rc):
        _b, _c = B[rc], C[rc]
        if not (_b.get("topo_correct_frame") and rc not in _nd_base):
            return False
        if not (isinstance(_b.get("n_root_defects"), int) and isinstance(_c.get("n_root_defects"), int)):
            return False
        if _c["n_root_defects"] <= _b["n_root_defects"]:
            return False                              # not even the maximum rises
        _bb, _cb = _b.get("n_root_defects_best"), _c.get("n_root_defects_best")
        if isinstance(_bb, int) and isinstance(_cb, int):
            return _cb > _bb                          # the BEST frame carries a new root
        # Fallback for rows without the new column (dimensionally wrong, but stricter)
        return (_c["n_root_defects"] - _b["n_root_defects"]) > max(0, _nfr(_c) - _nfr(_b))

    root_defects_increased = [rc for rc in both if _root_fires(rc)]
    # ---- DUAL-DERIVED (SMILES ∧ CCDC) sp2/sp3 STRICT LIGAND FLOOR (2026-07-16, HARD).  A ligand centre the
    # SMILES AND the crystal BOTH call trigonal-PLANAR may NEVER be built pyramidal (sp3) in ANY frame (CCDC
    # wins on conflict -> the TMC106496 fix).  SEVERITY-DRIVEN (user: "the gate must fire on the STRONGEST defect
    # first, never a flat count"): gate on the WORST frame's strongest sp2/sp3 violation SEVERITY rising past a
    # small band.  Valid-baseline + deterministic-scoped + isinstance-guarded -> DORMANT on an older baseline (no
    # field) and 0 on a self-compare.  LIGAND-only: the detector excludes the metal + the M-donor vector (the
    # metal's OWN coordination geometry is isomer COMPLETENESS, not a ligand error).  XRD-silent by construction.
    _sccdc_band = float(os.environ.get("LOOP_SMILES_CCDC_BAND", "0.5"))
    # ===== ADDITIV-BEWUSST GEMACHT (2026-08-23, User-Freigabe) =====
    # WHAT WAS WRONG BEFORE.  The term compared ONLY `smiles_ccdc_worst_sev` -- the
    # MAXIMUM over all frames.  An additive mechanism attaches frames; if even ONE of
    # them is worse than the previous worst, the maximum rises EVEN THOUGH not a single
    # existing frame was touched.  The term thereby punished completeness as if it were
    # a regression -- by construction, not case by case.
    # Measured: atrop10k 9 (additive enumerator, otherwise ALL eleven ccdc_*_lost = 0),
    # cbytePOST 1 (additive chalcogen axis, there the ONLY blocker).
    #
    # ⚠ THE PATTERN IS NOT NEW, IT STOOD TWELVE LINES LOWER.  `torn_ligand_regressed`
    # (below), `broken_regressed` and `root_defects_increased` are since 16 Jul
    # additive-aware: the worsening may rise by the number of ADDED frames
    # never on an existing one.  Only this one term lacked the exception.
    #
    # ⚠ WHY NOT VIA `bv_sev` LIKE THE TIER-2 FAMILY.  That would be the cleaner route --
    # an added distorted sibling has a higher RMSD and never becomes best_valid,
    # so bv_sev is diversity-safe BY CONSTRUCTION.  But `smiles_ccdc_bv_sev`
    # DOES NOT EXIST in the rows (checked: only worst_sev, worst_atom,
    # n_smiles_ccdc_worst).  Introducing it would be an EYE CHANGE, and that is until the
    # end of the campaign locked (eye_version hashes weddell/ and detectors/).
    # Belongs in the eye bundle; until then the counting variant below applies.
    #
    # HOW IT NOW CHECKS -- TWO CONDITIONS, BOTH MUST HOLD:
    #   (1) the severity still exceeds the band  (real worsening), AND
    #   (2) the NUMBER of worst sites rises faster than the number of
    #       added frames  (so it is not explicable by merely attaching).
    # If `n_smiles_ccdc_worst` is missing, the old stricter behaviour stays -- a missing
    # field must never lead to a loosening.
    # ===== EYE BUNDLE ⑥, PART 2 (2026-08-23): THE MISSING `bv_sev` IS BUILT ==================
    # The note twelve lines up said it: the clean way is `smiles_ccdc_bv_sev`, and this
    # axis was the only one of the family without it.  Now it exists (eye.py, MINIMUM over
    # the same loop that already builds the maximum -- no second detector logic).
    # With that, the dimension-wrong counting variant goes away: it compared a NUMBER OF
    # ATOMS with a NUMBER OF FRAMES.  That was the same mistake I had named as such twenty
    # minutes before at `root_defects_increased`.
    #
    # TWO CONDITIONS, ONE SUFFICES -- both dimension-clean:
    #   (1) the BEST frame worsens past the band   (severity against severity)
    #   (2) the number of violating sites rises faster than the number of ADDED
    #       frames -- as a fallback, as long as `bv_sev` is missing in old rows.
    # ⚠ If `smiles_ccdc_bv_sev` is missing (rows from before 23 Aug), only (2) applies with
    # the old stricter behaviour.  A missing field must never lead to a loosening.
    def _sccdc_fires(rc):
        _b, _c = B[rc], C[rc]
        if not (_b.get("topo_correct_frame") and rc not in _nd_base):
            return False
        if not (isinstance(_c.get("smiles_ccdc_worst_sev"), (int, float))
                and isinstance(_b.get("smiles_ccdc_worst_sev"), (int, float))):
            return False
        if (_c["smiles_ccdc_worst_sev"] - _b["smiles_ccdc_worst_sev"]) <= _sccdc_band:
            return False                              # not even the maximum moved
        _bb, _cb = _b.get("smiles_ccdc_bv_sev"), _c.get("smiles_ccdc_bv_sev")
        if isinstance(_bb, (int, float)) and isinstance(_cb, (int, float)):
            if (_cb - _bb) > _sccdc_band:
                return True                           # (1) the BEST frame has become worse
            return False                              # maximum raised, best untouched -> addition
        # Fallback for rows without the new column
        return not (isinstance(_c.get("n_smiles_ccdc_worst"), int)
                    and isinstance(_b.get("n_smiles_ccdc_worst"), int)
                    and (_c["n_smiles_ccdc_worst"] - _b["n_smiles_ccdc_worst"])
                        <= max(0, _nfr(_c) - _nfr(_b)))

    smiles_ccdc_regressed = [rc for rc in both if _sccdc_fires(rc)]
    # ---- BOND-GRAPH INTEGRITY LIGAND FLOOR (2026-07-16, HARD).  For every SMILES ligand bond: realised or
    # TORN?  A fix may not add a torn/collapsed ligand bond (flying methyl / flying H / crushed bond) to an
    # EXISTING frame.  ADDITIVE-AWARE (mirror broken_regressed / root_defects_increased): the worst-frame torn
    # count may rise only by the frames ADDED (new imperfect sibling frames = completeness), never on an
    # existing frame.  ROOT axis -- every torn bond is high-severity (this is NOT a flat count of tiny
    # anomalies; a torn bond is catastrophic and ranks above the angle/hyb symptoms it causes).  Valid-baseline
    # + deterministic-scoped + isinstance-guarded.  Metal-donor bonds excluded (coordination sphere).
    # ⚠ 2026-08-25 -- THIS TERM WAS BLIND TO THE SEVERITY, and the evidence has a
    # name.  `sp3veto6k`, system TMC089612:
    #     torn_ligand_worst_n    7 -> 8      <- that is what the term stood on, so BLOCK
    #     torn_ligand_worst_sev  8.0 -> 5.4  <- the worst tear becomes one third MILDER
    # One ligand more is torn, but the heaviest tear has become clearly better.  The term
    # counts a NUMBER and does not see the SEVERITY: eight light tears block, seven
    # catastrophic ones do not.  Exactly the confusion the comment two lines above itself
    # warns against ("this is NOT a flat count of tiny anomalies; a torn bond is catastrophic").
    #
    # ⛔ THE REPAIR IS NO LOOSENING, it is STRICTER in one place:
    #   (0) if the SEVERITY rises, it blocks from now on -- even without the count rising.
    #       The old term could NOT do that, and it is the more dangerous case.
    #   (1) if the severity falls noticeably, the axis has improved; a higher count of
    #       MILDER tears is then no worsening.
    #   (2) if the severity stays the same, the old count rule applies unchanged,
    #       including the offsetting of attached frames.
    # Same build form as `_pyr_fires` and `_sccdc_fires`: first the BEST/heaviest
    # quantity, then the count.  Band from the same family as the others.
    _torn_band = float(os.environ.get("LOOP_TORN_SEV_BAND", "0.20"))

    def _torn_fires(rc):
        _b, _c = B[rc], C[rc]
        if not (_b.get("topo_correct_frame") and rc not in _nd_base):
            return False
        # ═══ BRANCH (0) SHADOWED THE ONLY ADDITIVITY-AWARE RULE (2026-08-29) ═════
        #
        # `torn_ligand_worst_sev` is, per `eye.py:2519`, the PER-FRAME MAXIMUM
        # (`_tb["worst_max_sev"]) over ALL frames -- not the best frame.  A
        # over a GROWING set can only rise: if a purely additive mechanism attaches ONE
        # frame with a torn bond, (0) fires although no existing
        # frame was touched.
        #
        # The right rule already stands there -- branch (2) normalises against the number of
        # ADDED frames.  It was just unreachable: (0) fires earlier, as soon as the severity
        # columns exist.  So (0) is restricted to the case where a maximum is meaningful at
        # all: the manifold has NOT grown.
        #
        # MANDATORY, NOT PLAUSIBLE, on three of the six cases of `RVU_unioniso10k`:
        # TMC069255, TMC086741 and TMC018384 have in the off arm `worst_sev` = EXACTLY 0.0 -- not
        # a single frame carried a tear there.  `UNION` adds without replacing (contract break
        # only on TMC124528/TMC128826/TMC167054, none of the six).  The existing frames are
        # therefore unchanged at 0; the rise to 3.9/5.1/3.9 MUST come from an added frame.
        #
        # ⚠️ AND IT DOES NOT MAKE THE TERM BLIND -- measured beforehand, not hoped:
        #    over 295 arm pairs (0) fires 1787 times, 553 (30.9 %) of them with a grown
        #    manifold.  1234 cases (69.1 %) keep blocking unchanged.
        # ⚠️ BRANCH (1) STAYS UNCONDITIONAL: if the severity falls despite MORE frames, that
        #    is all the more an improvement.
        _gewachsen = (isinstance(_nfr(_c), int) and isinstance(_nfr(_b), int)
                      and _nfr(_c) > _nfr(_b))
        _bs, _cs = _b.get("torn_ligand_worst_sev"), _c.get("torn_ligand_worst_sev")
        if isinstance(_bs, (int, float)) and isinstance(_cs, (int, float)):
            if (_cs - _bs) > _torn_band and not _gewachsen:
                return True                    # (0) the heaviest tear gets WORSE
            if (_bs - _cs) > _torn_band:
                return False                   # (1) it becomes MILDER -> axis improved
        _bn, _cn = _b.get("torn_ligand_worst_n"), _c.get("torn_ligand_worst_n")
        if not (isinstance(_bn, int) and isinstance(_cn, int)):
            return False                       # column missing -> do not judge
        # ── (3) THE CLEAN FRAME COUNT, when the eye supplies it (2026-09-05) ──
        #    Vorregistriert in VORREGISTRIERUNG_2026_09_05_TORN_SAUBERE_FRAMES.md.
        #    Branch (2) below compares "bonds in the worst frame" against
        #    "number of frames" -- two different quantities.  ONE attached frame
        #    raises a maximum by any amount; TMC170547: worst_n 2 -> 5 at 86 -> 87
        #    frames, severity unchanged 8.0, frame0_rmsd unchanged -- and that
        #    blocks SIX wide runs (register #335).
        #    `n_frames_scored - n_frames_torn` = the CLEAN frames.  Attaching
        #    does not change them, damaging lowers them -- not confusable, so
        #    not gameable by adding.
        #    ⛔ ONLY if BOTH columns exist in BOTH arms.  Otherwise (2) applies
        #       unchanged: no acquittal out of ignorance.
        #    ⚠️ The error class is SMALL: 16 of 211 firings (7.5 %) with
        #       a grown manifold.  The term is right in 91.1 % of cases -- what gets repaired
        #       is the class where a maximum is read over a growing set.
        if os.environ.get("LOOP_GATE_TORN_CLEAN_FRAMES", "0") == "1":
            def _sauber(_r):
                _s = _r.get("torn_ligand_n_frames_scored")
                _t = _r.get("torn_ligand_n_frames_torn")
                if (isinstance(_s, int) and not isinstance(_s, bool)
                        and isinstance(_t, int) and not isinstance(_t, bool)):
                    return _s - _t
                return None
            _sb, _sc = _sauber(_b), _sauber(_c)
            if _sb is not None and _sc is not None:
                return _sc < _sb               # (3) CLEAN frames are lost
        return (_cn - _bn) > max(0, _nfr(_c) - _nfr(_b))   # (2) old count rule

    torn_ligand_regressed = [rc for rc in both if _torn_fires(rc)]
    # ---- TIER-2 CRYSTAL-ANCHORED PER-AXIS REGRESSION FLOOR FAMILY (2026-07-17, MANTA<->Weddell co-evolution:
    # "wire the 12 tier-2 realism axes into the gate as ONE uniform mechanism, not 12 ad-hoc wirings").  ONE
    # loop over the Weddell tier-2 realism axes (M-L length, coordination-angle, donor-angle, organic-bond,
    # graph-geometry, linear-centre, electronic/J-T, hydride, proper-torsion, coordination-arrangement,
    # conjugation-planarity).  Each exposes a BEST-VALID-FRAME severity <axis>_bv_sev: the severity ON the
    # crystal-matching (min-RMSD topo-valid) frame -- NOT the per-frame worst.  DIVERSITY-SAFE BY
    # CONSTRUCTION: a legitimately-added distorted sibling frame has a HIGHER RMSD, so it never becomes
    # best_valid -> bv_sev is UNCHANGED by adding it -> a diversity add can NEVER trip this floor (the
    # per-frame-worst columns, which WOULD rise, are deliberately NOT read here -- that is the whole point of
    # anchoring on best_valid).  A defect FIX lowers bv_sev (allowed); a within-band wobble is ignored; only a
    # REAL regression on the emitted frame past the axis band blocks.  Modelled EXACTLY on smiles_ccdc_regressed:
    # valid-baseline + deterministic-scoped + isinstance-guarded -> 0 on a self-compare, DORMANT (None on a
    # side) on an older baseline OR when the axis env flag is OFF (byte-identical then).  Band = env-tunable
    # CONSERVATIVE default in the axis's own units (severity |Δ|/scale, or raw degrees) -- generous pending a
    # clean-CCDC p99.9 sweep so it fires only on CLEAR regressions (a false block STALLS the loop; a missed
    # small regression is the safe failure, still caught by the tier-1 battery floors).  WW is HELD read-only
    # (the eye's own "informational, bands want calibration"; broken-COUNT with an unstable intra/inter split)
    # -> its ww_bv_sev column is reported but NOT in this gating table.
    _t2_sev = float(os.environ.get("LOOP_TIER2_SEV_BAND", "2.0"))   # severity axes: sev=|Δ|/scale (band 2.0 ~ 0.3-0.4 A or ~40 deg)
    _t2_deg = float(os.environ.get("LOOP_TIER2_DEG_BAND", "30.0"))  # raw-degree axes (torsion / arrangement / conj-planar)
    _TIER2_AXES = [("ml_len_bv_sev", _t2_sev), ("coord_angle_bv_sev", _t2_sev),
                   ("donor_angle_bv_sev", _t2_sev), ("org_bond_bv_sev", _t2_sev),
                   ("graph_geom_bv_sev", _t2_sev), ("linear_centre_bv_sev", _t2_sev),
                   ("elec_bv_sev", _t2_sev), ("hydride_bv_sev", _t2_sev),
                   ("torsion_bv_sev", _t2_deg), ("arrangement_bv_sev", _t2_deg),
                   ("conj_planar_bv_sev", _t2_deg),
                   ("lone_pair_bv_sev", 0.3), ("reffree_torsion_bv_sev", 2.0)]  # lone-pair (0-0.6) + reffree amide/ester torsion (0-~5); ww_bv_sev HELD
    # ===== THE BEST FRAME CAN BE A DIFFERENT ONE (2026-08-08) =====
    # The comment above assumes an additively added sibling has a HIGHER RMSD and therefore
    # never becomes best_valid -- "a diversity add can NEVER trip this floor".
    # That is EMPIRICALLY WRONG.  Measured at tpr6early/TMC193112:
    #
    #     best_valid_rmsd   2.040 -> 1.961     the added TPR-6 frame is CLOSER
    #     coord_angle_best_maxdev   7.4 -> 7.4  the old best frame is unchanged, good
    #     coord_angle_bv_sev        0.0 -> 2.5  but the NEW frame is what is measured
    #
    # best_valid is the min-RMSD frame.  If the candidate is closer to the crystal, it is a
    # DIFFERENT frame -- and then this term compares the axis severity of TWO DIFFERENT
    # FRAMES and calls the difference a regression.  That is a category error, not a finding:
    # at TMC193112 nothing became worse, an isomer was added that the crystal is not -- and
    # its angles naturally deviate.
    #
    # It is also exactly the Goodhart this repo itself names: RMSD CHOOSES THE FRAME THE
    # GATE MEASURES ON, and by the top project rule RMSD is the worst instrument.
    #
    # THE RULE, narrow and safe on the loss side: the term stays silent ONLY if the candidate
    # has a BETTER best frame (smaller best_valid_rmsd) -- then the base is a different frame.
    # If the best frame becomes WORSE or stays the same, the term fires unchanged; a mechanism
    # that worsens the crystal-closest frame therefore still does not get through.  And it is
    # COUNTED, never silently skipped.
    # ⚠ `_t2_bvrmsd_eps` and the guard itself have sat HIGHER UP since 25 Aug (at
    # `_frame_switched`), because `poly_cshm_regressed` at :1802 already needs them -- so
    # before this site.  Only the alias stays here, so nothing in the grown block below
    # needs renaming and a future change does not accidentally hit just ONE of the two
    # names.  Two definitions of the same rule are exactly the build style that has already
    # drifted apart several times in this project.
    _t2_frame_switched = []
    _t2_frame_changed = _frame_switched

    def _t2_reg(col, band):
        out = []
        for rc in both:
            if not (B[rc].get("topo_correct_frame") and rc not in _nd_base):
                continue
            cv, bv = C[rc].get(col), B[rc].get(col)
            if not (isinstance(cv, (int, float)) and not isinstance(cv, bool)):
                continue
            if not (isinstance(bv, (int, float)) and not isinstance(bv, bool)):
                continue
            if (cv - bv) <= band:
                continue
            if _t2_frame_changed(rc):
                if rc not in _t2_frame_switched:
                    _t2_frame_switched.append(rc)
                continue
            out.append(rc)
        return out
    tier2_by_axis = {col: _t2_reg(col, band) for col, band in _TIER2_AXES}
    tier2_regressed = sorted({rc for _lst in tier2_by_axis.values() for rc in _lst})
    # ---- HOLISTIC PER-FRAME GEOMETRY-QUALITY FLOOR (User 2026-07-19: "completeness only up to the
    # degree where it has no holistic regressions in the per-frame geometry quality").  The
    # per-system tier2 floors above block a LARGE single-axis single-system rise (> band); this AGGREGATE
    # floor blocks the completeness-chase's SILENT quality TAX -- many SMALL per-frame degradations, each
    # UNDER the per-axis band (so no single system trips tier2_regressed) that COLLECTIVELY worsen the
    # emitted frames' geometry.  Per system, sum the BAND-NORMALISED rise across the tier2 realism axes
    # (units-correct: each axis's Δ / its own band -> degrees and severities become comparable), then
    # average over the valid-baseline deterministic intersection.  DIVERSITY-SAFE BY CONSTRUCTION: every
    # term is a BEST-VALID-FRAME severity, which never shifts to a legitimately-added distorted sibling ->
    # a pure completeness ADD cannot inflate it (only a real degradation of the crystal-matching frame
    # does).  0 on a self-compare; an axis unmeasured on either side contributes 0 (dormant).  Refs + worst
    # axes are ALWAYS reported (the direction to loop -- user: "look at what it says and loop in that
    # direction"), even below the block band.  Env: LOOP_QUALITY_AGG_BAND (per-system-avg band-fractions,
    # generous default so it fires only on a CLEAR holistic drop -- a false block stalls the loop);
    # DELFIN_GATE_QUALITY_AGG=0 reverts.
    _agg_on_flag = os.environ.get("DELFIN_GATE_QUALITY_AGG", "1") == "1"
    _agg_band = float(os.environ.get("LOOP_QUALITY_AGG_BAND", "0.5"))
    # FRAME-SWITCH GUARD, the same one as `tier2_regressed` and `poly_cshm_regressed`.
    # This aggregate reads the SAME `*_bv_sev` columns as tier2 with the same bands
    # (`_AGG_AXES = _TIER2_AXES + poly`), but did not have the guard.  Measured:
    # 55 of 113 refs (48.7 %) with a BETTER best frame -- there it compared two different
    # frames.  The term blocks 24 of 85 verdicts.
    # ⚠ REMOVED FROM THE POOL, not scored as zero: `_agg_delta` is a MEAN over
    # `_agg_pool` (:2391).  Leaving a system in and counting it as 0 would dilute the
    # mean -- measuring something else instead of less.  For the same reason
    # `tier2_regressed` skips it entirely (`continue`, :2307).
    _agg_pool = [rc for rc in both if B[rc].get("topo_correct_frame") and rc not in _nd_base
                 and not _frame_switched(rc)]
    def _qnorm_rise(rc, col, band):
        vb, vc = B[rc].get(col), C[rc].get(col)
        if (isinstance(vb, (int, float)) and not isinstance(vb, bool)
                and isinstance(vc, (int, float)) and not isinstance(vc, bool)):
            return max(0.0, (float(vc) - float(vb)) / max(band, 1e-9))
        return 0.0
    # POLYHEDRON QUALITY folded into the HOLISTIC aggregate (User 2026-07-20 eye-review: poly is the #1
    # visible quality axis but was NOT in the aggregate).  Added as an EXTRA aggregate axis only -- NOT to
    # _TIER2_AXES, so the per-system poly_cshm_regressed floor above is not duplicated.  Diversity-safe
    # (poly_cshm_vs_ccdc is the best-matching frame's CShM to the crystal polyhedron -> an added distorted
    # sibling never lowers it), band = the same LOOP_POLY_CSHM_BAND, dormant when poly is unmeasured.
    _AGG_AXES = _TIER2_AXES + [("poly_cshm_vs_ccdc", _poly_cshm_band)]
    _agg_by_axis = {col: round(sum(_qnorm_rise(rc, col, band) for rc in _agg_pool), 3)
                    for col, band in _AGG_AXES}
    _agg_per_sys = {rc: sum(_qnorm_rise(rc, col, band) for col, band in _AGG_AXES) for rc in _agg_pool}
    _agg_delta = sum(_agg_per_sys.values()) / max(1, len(_agg_pool))
    quality_agg_regressed = bool(_agg_on_flag and len(_agg_pool) > 0 and _agg_delta > _agg_band)
    quality_agg_regressed_refs = [rc for rc, _d in sorted(_agg_per_sys.items(), key=lambda kv: -kv[1])
                                  if _d > 1e-6][:12]
    quality_agg_worst_axes = [k for _v, k in sorted(((v, k) for k, v in _agg_by_axis.items() if v > 1e-6),
                                                    reverse=True)][:5]
    # The ~31-detector battery silently falls back to core realism when it crashes.  The eye now
    # reports battery_failed_frames per system; any system whose battery did not run has an L3 score
    # that is not what it claims, so the verdict for that pair is not trustworthy.
    battery_blind = sorted({rc for rc in both
                            if (B[rc].get("battery_failed_frames") or 0)
                            or (C[rc].get("battery_failed_frames") or 0)})
    def _g(r): return r["manifold_gate"]
    def _valid(r): return bool(r.get("topo_correct_frame"))
    diffs = [(rc, _g(C[rc])-_g(B[rc]), _g(B[rc]), _g(C[rc])) for rc in both]
    worse = sorted([d for d in diffs if d[1] > 1e-3], key=lambda x: -x[1])
    sev = [d for d in worse if d[1] > severe]
    # CAPABILITY: a working build (topology-correct valid frame) that regresses to none.
    cap_lost = [rc for rc in both if _valid(B[rc]) and not _valid(C[rc])]
    # QUALITY-WEIGHTED COMPLETENESS (User 2026-07-19): completeness = all REALISTIC frames AT quality,
    # ANCHORED by the CCDC isomer -- NOT every Polya isomer.  A generic (non-CCDC) Polya isomer that is
    # only buildable at LOW quality MAY be dropped ("less is more, but at the CCDC floor, perfect in
    # geometry").  So the generic `isomers_lost` count-floor is SOFTENED; ALL CCDC-anchored floors
    # (ccdc_isomer/pucker/backbone/arrangement/stereo/...) + QUALITY floors (poly/poly_cshm/broken/
    # tier2/ligand + cap_lost/build_lost) stay HARD -- they protect the real, observed, high-quality
    # frames.  Revert with DELFIN_GATE_QUALITY_WEIGHTED=0.
    _quality_weighted = os.environ.get("DELFIN_GATE_QUALITY_WEIGHTED", "1") == "1"
    cap_gained_all = [rc for rc in both if not _valid(B[rc]) and _valid(C[rc])]
    cap_gained       = [rc for rc in cap_gained_all if rc not in _nd]
    cap_gained_flaky = [rc for rc in cap_gained_all if rc in _nd]
    # A GOOD system that regresses SEVERELY = the real, un-gameable damage: it HAD a valid frame
    # and its folded gate still rose a lot (quality loss on a working build).  A severe rise on a
    # system that had NO valid frame is COSMETIC -- often the fix made its frames PERFECT (best_frame
    # ->0) and only a SEPARATE, newly-visible L2 isomer-incompleteness raised the folded gate (TMC203427:
    # best_frame 4.0->0.0, broken_frac 1.0->0.0, but n_isomers_missing 0->37 -> gate 7->74).  That is
    # the distance fix EXPOSING the next gap, not regressing.  So it must not block landing.
    # ═══ TWO TMC098611 THAT ALREADY EXIST ELSEWHERE -- default OFF (2026-08-30) ═════════
    #
    # OCCASION.  `RVU_unioniso10k` (n=9260, cap_gained=204) is blocked by TWELVE systems.
    # Nine of them are no damage, and both causes already have a guard in the code -- only
    # not HERE:
    #
    # (A) FRAME SWITCH.  `manifold_gate` contains `2*_caq` (eye.py:3276-3297), and `_caq`
    #     reads the axes of the BEST VALID frame.  When a mechanism builds the crystal's
    #     handedness for the first time, a DIFFERENT frame becomes the best -- and the axis
    #     comparison holds two DIFFERENT frames against each other.  Exactly for that
    #     `_frame_switched` (:2164) exists, wired at tier2 (:2943) and two other sites,
    #     but never at `good_regressions`.
    #     Measured: TMC102584 0.825->0.629 · TMC212174 1.218->0.760 · TMC038265 0.573->0.473 ·
    #     TMC115121 0.950->0.608 · TMC033134 1.629->0.690 -- all with a BETTER best frame.
    #
    # (B) GROWN THEORY.  `manifold_gate` adds `2*n_missing_iso` without checking whether
    #     `n_isomers_theory` is THE SAME in both arms.  When the theory grows
    #     (TMC126873 3->7, TMC146793 3->7, TMC040568 3->6), "missing" counts against a
    #     DIFFERENT reference quantity.  `isomers_lost` has checked exactly that for a
    #     long time -- the folded gate value does not.
    #
    # 🔑 THIS IS NO LOOSENING, BUT CONSISTENCY.  Both rules already apply in the same gate
    #    for neighbouring terms.  Here they were missing.
    #
    # ⚠️ THE HARD CONDITION STAYS: excused ONLY if the candidate is not worse on the
    #    OTHER gate components -- `best_frame_gate` and `broken_frac` must NOT rise.  Real
    #    worsenings thus stay blockers.  Cross-checked on the measured cases: TMC011289 (broken_frac
    #    0.0->0.2) and TMC146793 (0.167->0.35) are NOT excused, TMC124528, TMC128826
    #    and TMC167054 just as little.
    #
    # ⚠️ AND IT DOES NOT LAND THIS RUN.  After the guard TMC124528, TMC128826,
    #    TMC167054, TMC011289 and TMC146793 stay blockers -- the guard is thus no
    #    free pass for the run it was found on.  That is exactly why
    #    it may be built at all.
    _gr_guard = os.environ.get("LOOP_GATE_GOODREG_FRAME_GUARD", "0") == "1"
    _GR_GRUND = {}   # rc -> why NOT excused (see below)

    def _gr_excused(rc):
        """Is the gate rise a comparison of two DIFFERENT quantities instead of damage?"""
        if not _gr_guard:
            return False
        _b, _c = B[rc], C[rc]
        # Basic condition: the other gate components must NOT become worse.
        # ── WHY NOT EXCUSED, MADE VISIBLE (2026-09-01) ────────────────────────────
        # MEASURED at `bbre6k`: the guard excuses 0 of 2 -- and that can mean THREE
        # different things (best_frame_gate rose · broken_frac rose · neither a frame
        # nor a theory switch).  The three lead to OPPOSITE conclusions: the first two
        # say "real damage", the third says "the guard does not even apply here".
        # Without separation every zero reads the same -- the same mistake as `ran`
        # vs `hit` (01 Sep., morning).  So the REASON is recorded.
        for _k in ("best_frame_gate", "broken_frac"):
            _bv, _cv = _b.get(_k), _c.get(_k)
            if not isinstance(_bv, (int, float)) or isinstance(_bv, bool) \
               or not isinstance(_cv, (int, float)) or isinstance(_cv, bool):
                _GR_GRUND[rc] = "%s NICHT IN DEN ZEILEN" % _k
                return False
            if _cv > _bv + 1e-9:
                _GR_GRUND[rc] = "%s GESTIEGEN %.3f -> %.3f (echter Schaden)" % (_k, _bv, _cv)
                return False
        # (A) better best valid frame -> the axis comparison runs over two frames
        if _frame_switched(rc):
            return True
        # (B) different isomer theory -> `n_missing_iso` is not comparable
        #
        # ⛔ TIGHTENING 2026-08-30 -- BRANCH (B) DOES NOT APPLY ON A PURE
        #    EYE AXIS.  Found on the second run where the guard was ever measured:
        #    `RVD_donor_aus` -> `RVD_donor_an` (donor cut, #98).  There it excused
        #    ALL 27 `good_regressions` and made `never_worse_ok` true -- and that
        #    was WRONG.
        #
        #    The reasoning of (B) is: the theory has moved, so `n_missing_iso` compares
        #    two different DENOMINATORS.  That holds when the CANDIDATE builds
        #    differently.  But if both arms come from the SAME build archive
        #    (140,990 frames per arm, identical), the denominator has not shifted --
        #    the EYE now reads the crystal correctly.  The NEW theory is then the TRUE
        #    one, and the newly missing isomers are genuinely missing.  The guard
        #    would explain away a real, only-just-visible gap -- on exactly the axis
        #    kind whose whole purpose is correcting the theory.
        #
        #    Branch (A) stays untouched: a frame switch is, on an eye axis too, a
        #    comparison of two different frames.
        if _quelllabel(base_label) == _quelllabel(cand_label):
            _GR_GRUND[rc] = "kein Rahmenwechsel; Zweig B gesperrt (dasselbe Quellarchiv)"
            return False
        _tb, _tc = _b.get("n_isomers_theory"), _c.get("n_isomers_theory")
        if isinstance(_tb, int) and not isinstance(_tb, bool) \
           and isinstance(_tc, int) and not isinstance(_tc, bool) and _tb != _tc:
            return True
        _GR_GRUND[rc] = ("kein Rahmenwechsel, Theorie GLEICH (%s) -- die Wache "
                         "greift hier gar nicht" % _tb)
        return False

    # ═══ THE WANDERING DENOMINATOR, COMPUTED RATHER THAN BY NAME (2026-09-02) ═══════
    #                                   Default OFF: LOOP_GATE_GOODREG_DENOM_GUARD=1
    #
    # WHAT WAS MEASURED.  Of 28 recomputable `good_regressions`, ELEVEN are no damage but
    # the isomer THEORY COUNT.  `manifold_gate` is
    #     best_frame_gate + 3*broken_frac + 2*n_missing_iso + 2*caq   (eye.py:1922-1925,
    #     :3343)
    # and the third summand counts against a reference quantity that can move along.
    # DOCUMENTED CASE TMC222240 (`RVD_donor_aus` -> `RVD_donor_an`):
    #     n_isomers_missing  10 -> 62      n_isomers_theory  14 -> 66
    #     BUILT = theory - missing          4 ->  4   UNCHANGED
    #     Penalty exactly +104.00 = 2*(62-10)
    # Nothing broke; the theory grew, and "missing" is counted against a DIFFERENT
    # denominator.  Three cases even build MORE and are punished anyway
    # bestraft (TMC208623 1->2, TMC162417 1->4, TMC129320 1->5).
    #
    # ⛔ WHY NOT JUST BRANCH (B) OF THE FRAME GUARD ABOVE.  It checks ONLY whether
    #    `n_isomers_theory` differs, and since 30 Aug it is BLOCKED on a pure eye axis --
    #    for good reason: there it excused all 27 cases and made `never_worse_ok` wrongly
    #    true.  This guard here is a DIFFERENT and distinctly narrower question, and so it
    #    may also apply there:
    #
    #      (a) THE PENALTY MUST BE THE DENOMINATOR.  Rest := delta - 2*(missing_c-missing_b).
    #          By construction the rest is exactly the NON-denominator part of the gate,
    #          i.e.  d(best_frame_gate) + 3*d(broken_frac) + 2*d(caq)  -- each summand
    #          real quality.  It must be small.
    #      (b) THE BUILT NUMBER MUST NOT SINK.  theory - missing is the counter, and a
    #          sunk counter is a real loss, no matter what the denominator does.  That is
    #          the condition branch (B) lacked.
    #
    #    ⇒ The 27 cases of `RVD_donor` that (B) wrongly acquitted must pass HERE through
    #      (a) AND (b) one by one.  Whoever passes both has provably not built less and
    #      provably worsened nothing else.
    #
    # THE TOLERANCE IN (a) IS CALIBRATED ON THE MEASURED RESTS, not chosen:
    #     TMC130259 0,10 · TMC137965 0,02 · TMC145817 0,70 | TMC126539 2,25 · TMC147930 2,10
    # Between 0.70 and 2.10 lies a factor THREE -- the rests form two clusters, and 1.0
    # sits in the gap.  The number also has three independent readings, all saying the
    # same: 1.0 is ONE whole unit of `best_frame_gate`, or ONE THIRD of the whole
    # `broken_frac` range (the summand runs 0..3), or HALF a band mass of crystal-anchored
    # quality (`caq` enters with 2.0).  Below it the rest cannot carry a defect that anyone
    # would call damage.
    # ⚠️ TMC126539 (2.25) and TMC147930 (2.10) REMAIN DELIBERATE BLOCKERS.  That is 42-45 % of
    #    the severity band (severe=5.0), i.e. up to ~1.1 band masses of crystal-anchored
    #    quality -- exactly the class of damage for which `tier2` and `quality_agg`
    #    exist at all.  They stand with their rest by name in
    #    `goodreg_denom_grund`; whoever wants to judge them differently later has the
    #    number right there instead of having to re-derive it.
    #    🔬 BOTH ARE RECOMPUTED ON REAL LINES, not adopted: the pair is
    #       `torsff6k_off -> torsff6k_on`, there TMC126539 stands at gate +8.25 with
    #       missing 0->3 (denominator 6.00, rest 2.25) and TMC147930 at +8.10 (rest 2.10) --
    #       to the second place exactly.  `harness/gate_guards_selftest.py` recomputes it
    #       on every run against the lines, so the calibration stays a count,
    #       stays a count.  And condition (b) also has a real case there: TMC137965
    #       builds 3 -> 1 and is therefore never excused, whatever the denominator does.
    # ⚠️ The rest is CAPPED ABOVE, not below: if quality falls
    #    together with the denominator (rest strongly negative), that is no damage.
    # ⚠️ MISSING `n_isomers_missing` or `n_isomers_theory` in ONE arm, NOT
    #    excused -- a missing number may never acquit (same rule as
    #    with `build_unscored`, `_feuert` and the chunk count above).
    _gd_guard = os.environ.get("LOOP_GATE_GOODREG_DENOM_GUARD", "0") == "1"
    try:
        _GD_TOL = float(os.environ.get("LOOP_GOODREG_DENOM_TOL", "1.0"))
    except Exception:
        _GD_TOL = 1.0
    _GD_GRUND = {}   # rc -> why NOT excused
    _GD_BELEG = {}   # rc -> the arithmetic with which the excuse was made
    def _gd_excused(rc):
        """Is the gate rise the wandered isomer DENOMINATOR instead of damage?"""
        if not _gd_guard:
            return False
        _b, _c = B[rc], C[rc]
        _iz = lambda v: isinstance(v, int) and not isinstance(v, bool)
        _mb, _mc = _b.get("n_isomers_missing"), _c.get("n_isomers_missing")
        _tb, _tc = _b.get("n_isomers_theory"), _c.get("n_isomers_theory")
        if not (_iz(_mb) and _iz(_mc) and _iz(_tb) and _iz(_tc)):
            _GD_GRUND[rc] = ("n_isomers_missing/-theory FEHLT in einem Arm "
                             "(%s/%s -> %s/%s) -- eine fehlende Zahl spricht nicht frei"
                             % (_mb, _tb, _mc, _tc))
            return False
        # (b) THE BUILT NUMBER.  Checked first: a sunk counter is a
        # loss, which the denominator arithmetic must not judge at all.
        _geb_b, _geb_c = _tb - _mb, _tc - _mc
        if _geb_c < _geb_b:
            _GD_GRUND[rc] = ("GEBAUT GESUNKEN %d -> %d (theory %d->%d, missing %d->%d) "
                             "-- echter Verlust" % (_geb_b, _geb_c, _tb, _tc, _mb, _mc))
            return False
        # (a) DOES THE DENOMINATOR EXPLAIN THE PENALTY?
        _delta = float(_g(_c)) - float(_g(_b))
        _erkl = 2.0 * (_mc - _mb)
        _rest = _delta - _erkl
        if _rest > _GD_TOL:
            _GD_GRUND[rc] = ("REST %.2f > %.2f von %.2f Toranstieg -- der Nenner erklaert "
                             "nur %.2f, der Ueberhang ist Qualitaet (best_frame_gate / "
                             "broken_frac / caq)" % (_rest, _GD_TOL, _delta, _erkl))
            return False
        _GD_BELEG[rc] = {"delta": round(_delta, 3), "nenner_erklaert": round(_erkl, 3),
                         "rest": round(_rest, 3), "toleranz": _GD_TOL,
                         "missing": [_mb, _mc], "theory": [_tb, _tc],
                         "gebaut": [_geb_b, _geb_c]}
        return True

    # ══ THIRD GUARD: THE ANCHOR WANDERED, NOT THE QUALITY FALLING ══════
    # (2026-09-04, user decision after register #309.)
    #
    # FINDING THAT TRIGGERS IT.  Of twelve blocker systems, the three next
    # candidates have EXACTLY CONTAINED inventories (`Frames(off) ⊆
    # Frames(on)` as a multiset).  For THREE -- TMC038265, TMC115121, TMC212174 --
    # `manifold_gate` rises by 7 to 10 points while EVERY visible
    # component improves:
    #     TMC038265  gate 6.2->16.1  broken 0->0        missing 2->1  rmsd 0.573->0.473
    #     TMC115121  gate 2.7->11.5  broken 0.25->0.17  missing =     rmsd 0.950->0.608
    #     TMC212174  gate 4.5->11.5  broken 0.55->0.43  missing =     rmsd 1.218->0.760
    #
    # WHERE THE RISE COMES FROM.  `manifold_gate` is
    #     min(reals) + 3*broken_frac + 2*n_missing_iso + 2*_caq
    # `broken_frac` falls, `n_missing_iso` does not rise, and `min(reals)` is a
    # MINIMUM over frames -- attaching can only LOWER it.  ⇒ The rise
    # necessarily sits in `2*_caq`, and `_caq` (`eye.py:3323-3339`) reads five
    # crystal deviations at the BEST-VALID FRAME.  Exactly this frame has
    # moved: `best_valid_rmsd` falls clearly in all three.
    # ⇒ A BETTER FRAME BECAME THE ANCHOR, AND THE BETTER FRAME IS WORSE ON THE
    #   CRYSTAL AXES.  That is the doctrine "what ATTACHES lands,
    #   what CHANGES dies" -- here the gate punishes an improvement.
    #
    # ⚠️ DELIMITATION FROM `_gd_excused`.  The denominator guard excuses when the
    #    rise comes from the isomer DENOMINATOR, and refuses when the
    #    excess "quality (best_frame_gate / broken_frac / caq)" is (see
    #    its own reason text above).  That is RIGHT as long as nobody
    #    shows WHERE the quality change comes from.  This guard delivers
    #    exactly that proof -- and only then.
    #
    # ⚠️ NOT GAMEABLE, and that is the condition for a relaxation: it
    #    demands that ALL other gate components demonstrably do NOT
    #    worsen, that the inventory grew and frame 0 is unchanged,
    #    and that the best RMSD becomes STRICTLY better.  Whoever deletes
    #    frames does not satisfy it.  Whoever worsens any component, likewise
    #    not.
    _GA_TOL = float(os.environ.get("LOOP_GATE_ANCHOR_MOVE_EPS", "1e-3"))
    _ga_guard = os.environ.get("LOOP_GATE_ANCHOR_MOVE_GUARD", "0") == "1"
    _GA_BELEG, _GA_GRUND = {}, {}

    def _ga_excused(rc):
        """Is the gate rise a WANDERED ANCHOR instead of fallen quality?"""
        if not _ga_guard:
            return False
        _b, _c = B[rc], C[rc]
        _z = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
        _nb, _nc = _b.get("n_frames"), _c.get("n_frames")
        if not (isinstance(_nb, int) and isinstance(_nc, int) and _nc > _nb):
            _GA_GRUND[rc] = ("Manifold NICHT gewachsen (%s -> %s) -- ohne Zuwachs "
                             "kann der Anker nicht durch Anhaengen gewandert sein"
                             % (_nb, _nc))
            return False
        _f0b, _f0c = _b.get("frame0_rmsd"), _c.get("frame0_rmsd")
        if _f0b is None or _f0c is None or _f0b != _f0c:
            _GA_GRUND[rc] = ("frame0_rmsd %s -> %s -- der BESTAND ist angetastet "
                             "oder unbekannt" % (_f0b, _f0c))
            return False
        _bb, _bc = _b.get("broken_frac"), _c.get("broken_frac")
        if not (_z(_bb) and _z(_bc)) or float(_bc) > float(_bb) + 1e-9:
            _GA_GRUND[rc] = ("broken_frac %s -> %s -- gestiegen oder unbekannt, "
                             "also KEIN reiner Ankerwechsel" % (_bb, _bc))
            return False
        _mb, _mc = _b.get("n_isomers_missing"), _c.get("n_isomers_missing")
        if _z(_mb) and _z(_mc) and _mc > _mb:
            _GA_GRUND[rc] = ("n_isomers_missing %s -> %s gestiegen -- das ist der "
                             "NENNER, dafuer ist `_gd_excused` zustaendig" % (_mb, _mc))
            return False
        _rb, _rc = _b.get("best_valid_rmsd"), _c.get("best_valid_rmsd")
        if not (_z(_rb) and _z(_rc)) or not (float(_rc) < float(_rb) - _GA_TOL):
            _GA_GRUND[rc] = ("best_valid_rmsd %s -> %s -- der Anker ist NICHT "
                             "nachweislich auf ein besseres Frame gewandert" % (_rb, _rc))
            return False
        _GA_BELEG[rc] = {"delta": round(float(_g(_c)) - float(_g(_b)), 3),
                         "frames": [_nb, _nc], "frame0_rmsd": _f0b,
                         "broken_frac": [_bb, _bc], "missing": [_mb, _mc],
                         "best_valid_rmsd": [_rb, _rc], "toleranz": _GA_TOL}
        return True

    # ⚠️ ORDERING WITH INTENT: `_gr_excused` first, so that `_GR_GRUND` under the default
    #    holds character for character the same as before.  With the denominator guard off,
    #    `_gd_excused` is an immediate False and the expression stays byte-identical.
    #    The anchor guard comes LAST, for the same reason.
    def _gr_or_gd_excused(rc):
        return _gr_excused(rc) or _gd_excused(rc) or _ga_excused(rc)

    good_regressions = [d for d in sev if _valid(B[d[0]]) and not _gr_or_gd_excused(d[0])]
    good_regressions_excused = [d[0] for d in sev if _valid(B[d[0]]) and _gr_or_gd_excused(d[0])]
    sev_cosmetic = [d for d in sev if not _valid(B[d[0]])]
    off_mean = sum(_g(B[rc]) for rc in both)/len(both)
    on_mean = sum(_g(C[rc]) for rc in both)/len(both)
    # Which flags actually differ?  A clean A/B changes the ON axis OR the OFF axis, never both, and
    # never the pool.  Anything else is a confound: the verdict cannot be attributed to one cause.
    axis_confound, axis_note, on_diff, off_diff = None, "", [], []
    if axis["base"] and axis["cand"]:
        _s = lambda d, k: set(d.get(k) or [])
        on_diff  = sorted(_s(axis["base"], "on")  ^ _s(axis["cand"], "on"))
        off_diff = sorted(_s(axis["base"], "off") ^ _s(axis["cand"], "off"))
        pool_same = axis["base"].get("pool") == axis["cand"].get("pool")
        cfg_same  = axis["base"].get("config") == axis["cand"].get("config")
        # A landed fix mutates _CHAMPION_FLAGS -> an OLDER baseline is a DIFFERENT construction.
        _bf, _cf2 = axis["base"].get("config_flags"), axis["cand"].get("config_flags")
        cfg_flags_same = (_bf is None or _cf2 is None or _bf == _cf2)
        # build fidelity (quality / isomer cap / per-system timeout) is part of the construction
        _fid = lambda d: (d.get("quality"), d.get("max_isomers"), d.get("per_timeout"))
        fid_same = (_fid(axis["base"]) == _fid(axis["cand"])
                    or None in _fid(axis["base"]) or None in _fid(axis["cand"]))
        # construction-affecting env knobs are a hidden axis (LOOP_APPLY_UFF / LOOP_ALLOW_REPAIR).
        # A run that predates this field has env absent -> treat as same (can't diff what wasn't
        # recorded; the older flags still catch a genuine confound).
        _be, _ce = axis["base"].get("env"), axis["cand"].get("env")
        env_diff = sorted(k for k in (set(_be or {}) | set(_ce or {}))
                          if (_be or {}).get(k) != (_ce or {}).get(k)) if (_be and _ce) else []
        axis_confound = bool((on_diff and off_diff) or not pool_same or not cfg_same
                             or not cfg_flags_same or not fid_same or env_diff)
        if not pool_same: axis_note = "DIFFERENT POOLS"
        elif not cfg_same: axis_note = "DIFFERENT CONFIG"
        elif not cfg_flags_same:
            axis_note = ("baseline predates a landed fix: config_flags differ by "
                         f"{sorted(set(_bf) ^ set(_cf2))} -- rebuild the baseline")
        elif not fid_same:
            axis_note = (f"different BUILD FIDELITY (quality/max_isomers/per_timeout): "
                         f"{_fid(axis['base'])} vs {_fid(axis['cand'])} -- rebuild the baseline")
        elif env_diff:
            axis_note = (f"different CONSTRUCTION ENV (a hidden second axis): {env_diff} "
                         f"differ -- {[(k,(_be or {}).get(k),(_ce or {}).get(k)) for k in env_diff]}")
        elif on_diff and off_diff: axis_note = "BOTH axes changed at once"
    else:
        axis_note = "axis unknown (run predates the axis guard) -- verify the flags by hand"
    _nw_out = {
        "n_intersection": len(both),
        "off_mean": round(off_mean, 3), "on_mean": round(on_mean, 3),
        "off_n_valid": sum(1 for rc in both if _valid(B[rc])),
        "on_n_valid": sum(1 for rc in both if _valid(C[rc])),
        "capability_lost": len(cap_lost), "capability_lost_refs": cap_lost[:12],
        # GAINED refs matter as much as LOST: when a default-ON feature is switched OFF and systems
        # GAIN a valid frame, those refcodes localise WHERE that feature destroys capability.  Without
        # the names the loop can only say 'something breaks 5 systems', never which root to fix.
        "capability_gained": len(cap_gained), "capability_gained_refs": cap_gained[:12],
        # gains on nondeterministic systems are NOT credited (may be luck); losses always count
        "capability_gained_flaky": cap_gained_flaky[:12],
        "nondeterministic_seen": sorted(_nd)[:12],
        "n_improved": sum(1 for d in diffs if d[1] < -1e-3),
        "n_equal": sum(1 for d in diffs if abs(d[1]) <= 1e-3),
        "n_worse": len(worse),
        "n_severe_regression": len(sev),
        "n_severe_cosmetic": len(sev_cosmetic),   # severe gate rise but had no valid frame (not real damage)
        "n_good_regressions": len(good_regressions),   # GOOD system (had valid) that regressed severely
        # Excused by the guard (default OFF).  MUST stand in the verdict: an
        # excuse that cannot be counted up is a silent gate release.
        "n_good_regressions_excused": len(good_regressions_excused),
        "good_regressions_excused_refs": good_regressions_excused[:12],
        "goodreg_frame_guard": bool(_gr_guard),
        # WHY not excused -- per system.  Without it every zero reads
        # the same, although "damage measured" and "guard does not fire" are
        # the opposite of one another (see comment at `_gr_excused`).
        "goodreg_guard_grund": dict(_GR_GRUND),
        # DELIBERATELY OWN KEYS and not folded into the frame guard: it measures
        # something else (wandered anchor instead of swapped frame), and a field
        # that counts two things is afterwards no longer decomposable -- the same
        # reasoning as with `poly_became_unassessable` versus `poly_type_lost`.
        "goodreg_denom_guard": bool(_gd_guard),
        "goodreg_denom_tol": _GD_TOL,
        "n_good_regressions_denom_excused": len(_GD_BELEG),
        "goodreg_denom_excused_refs": sorted(_GD_BELEG)[:12],
        # THE ARITHMETIC per excused system -- without it the excuse
        # is not reconstructable, and a non-reconstructable excuse is silent.
        # ...and WHY a system was NOT excused.  "built sunk",
        "goodreg_denom_beleg": dict(_GD_BELEG),
        "goodreg_denom_grund": dict(_GD_GRUND),
        # ---- WHICH systems?  UNTIL 25 AUG THIS STOOD NOWHERE. ----------------------------
        # `n_good_regressions` blocks 45 of 85 verdicts -- more often than almost any
        # other term -- and its affected systems were NEVER written down.  There was only
        # `worst_regressions`: the twelve largest deltas, mixed with the COSMETIC ones
        # (systems without a valid baseline, which do NOT count here).  Whoever wanted to
        # figure out why a run dies on this term found not a single identifier.
        #
        # A blocker without a name list is not diagnosable -- and therefore not repairable.
        # Exactly that almost sank today's check of `sp3veto6k`:
        # `blocker_check.py` reads `<term>_refs`, and for this term there were none.
        #
        # ⚠ The term itself stays character for character unchanged.  This is pure
        # REPORTING -- the same form as for every other term (`_refs`, capped at 12), so
        # `blocker_check.py` finds it without a special case.
        # Structure inspected, not guessed (`diffs`, :2415): (rc, delta, before, after).
        # That is why not only the identifier stands here but the WHOLE triple -- a delta
        # without its starting point does not say whether 4 -> 74 or 70 -> 140 happened,
        # and that is the difference between "broken" and "gap became visible".
        "n_good_regressions_refs": [d[0] for d in good_regressions[:12]],
        "n_good_regressions_detail": [
            {"rc": d[0], "delta": round(float(d[1]), 3),
             "gate_off": round(float(d[2]), 3), "gate_on": round(float(d[3]), 3)}
            for d in good_regressions[:12] if len(d) >= 4],
        "mean_delta": round(on_mean - off_mean, 3),
        # PRIMARY, un-gameable never-worse floor: no working build lost AND no currently-good system
        # regresses severely.  The MEAN is reported (mean_delta) but NOT the hard gate -- it is dragged
        # by cosmetic already-broken outliers (the eye's L2 exposing a separate gap), which are not
        # regressions of THIS fix.  You cannot game 'lose no valid frame + keep every good system good'.
        # A CONFOUNDED pair can never be reported never-worse: the result is not attributable to one
        # cause, so it must not license a landing.  (Missing axis files -> axis_confound is None ->
        # the floor behaves as before, but the caller prints a loud 'axis unknown' warning.)
        "axis_confound": axis_confound, "axis_note": axis_note,
        "axis_on_diff": on_diff, "axis_off_diff": off_diff,
        # A vanished build is a LOST capability, never an excluded sample.
        "build_lost": len(build_lost), "build_lost_refs": build_lost[:12],
        # BUILT, but not scored by the eye (--ab scores only the not-byte-identical ones).
        # NO loss -- but also no acquittal: a missing measurement is a missing measurement.
        # Whoever computes the historical floor over a --ab arm sees here how large the
        # unmeasured part was.
        "build_unscored": len(build_unscored), "build_unscored_refs": build_unscored[:12],
        # NEVER TRIED (not in the candidate's pool).  Out of scope -- visible so that
        # nobody mistakes a pool difference for a verdict.
        "build_out_of_scope": len(build_out_of_scope), "build_out_of_scope_refs": build_out_of_scope[:12],
        # ⚠ 2026-08-09: only the twelve truncated refcodes stood here and NO number.
        # A run with 200 load-induced timeouts looked like one with twelve.  Exactly this
        # number decides whether a `build_lost` is a finding about the lever or about the
        # machine: the comment six lines above says "a timeout is LOAD-dependent
        # (re-measure)" -- and then it was not readable.
        # Measured the same day: under full load the p90 of a build time is 830 s against a
        # time limit of 900 s.  The share is therefore not an edge case but two-digit.
        # The timeout losses that since 25 Aug no longer gate -- reported, not hidden.
        # Without this line `build_lost_timeout_only` would be a counter without its
        # effective line, and the reader would see only a smaller number without learning
        # why.
        "build_lost_timeout_not_gating": len(build_lost_timeout_only),
        "build_lost_timeout_not_gating_refs": build_lost_timeout_only[:12],
        "build_lost_timeout_n": len(lost_timeout), "build_lost_hard_n": len(lost_hard),
        "build_lost_timeout": lost_timeout[:12], "build_lost_hard": lost_hard[:12],
        # Memory cap per system (LOOP_PER_BUILD_MEM_GB, 2026-10-05): included in
        # build_lost_timeout* (same censoring), shown separately here.  Key only when there
        # are "oom" entries.
        **({"build_lost_oom_n": sum(1 for rc in lost_timeout if _cand_status.get(rc) == "oom"),
            "build_lost_oom": [rc for rc in lost_timeout if _cand_status.get(rc) == "oom"][:12]}
           if any(_cand_status.get(rc) == "oom" for rc in lost_timeout) else {}),
        # BOTH ARMS, not only the candidate.  A timeout in the BASE makes the system vanish
        # from `both` -- the measurement shrinks silently, and no number says by how much.
        "build_tally": _arm_tally,
        "build_gained": len(build_gained), "build_gained_refs": build_gained[:12],
        "realism_regressed": len(realism_regressed), "realism_regressed_refs": realism_regressed[:8],
        "realism_unverifiable": len(realism_unverifiable), "realism_unverifiable_refs": realism_unverifiable[:8],
        "realism_axis_measured": bool(_mog["base"] and _mog["cand"]),
        "roundtrip_lost": len(rt_lost), "roundtrip_lost_refs": rt_lost[:12],
        "poly_lost": len(poly_lost), "poly_lost_refs": poly_lost[:12],
        "ccdc_isomer_lost": len(ccdc_isomer_lost), "ccdc_isomer_lost_refs": ccdc_isomer_lost[:12],
        "poly_cshm_regressed": len(poly_cshm_regressed), "poly_cshm_regressed_refs": poly_cshm_regressed[:12],
        "poly_type_lost": len(poly_type_lost), "poly_type_lost_refs": poly_type_lost[:12],  # GATING (wrong polyhedron type, e.g. prism-for-octahedron)
        # Loss of ASSESSABILITY: named -> null.  98.63 % of the time that means the
        # candidate took the system's last realistic-AND-topology-correct
        # frame away.  Default OFF -> always 0, byte-identical.
        "poly_became_unassessable": len(poly_became_unassessable),
        "poly_became_unassessable_refs": poly_became_unassessable[:12],
        "broken_regressed": len(broken_regressed), "broken_regressed_refs": broken_regressed[:12],
        "hard_frames_regressed": len(hard_frames_regressed), "hard_frames_regressed_refs": hard_frames_regressed[:12],  # GATING (any new hard finding on an existing frame)
        "ccdc_pucker_lost": len(ccdc_pucker_lost), "ccdc_pucker_lost_refs": ccdc_pucker_lost[:12],  # GATING (conformer axis, loss-only)
        "ccdc_backbone_lost": len(ccdc_backbone_lost), "ccdc_backbone_lost_refs": ccdc_backbone_lost[:12],  # GATING (conformer axis, loss-only frac)
        # ── THE GAIN SIDE.  NOT GATING -- REPORTING. �───────────────────────────
        # Without this block, the six counters above would have been computed and
        # THROWN AWAY; this exact build style ("counter without an effective line")
        # surfaced -- in the rollback gate and at the kappa3 measuring tool.  This is the
        # effective line: they stand in the verdict and are thereby evaluable.
        # ⚠ They block NOTHING and are meant to keep doing so for now.  They make progress
        #   toward the goal -- "the manifold holds isomer AND conformer of the crystal" --
        #   a number for the first time, one that a loss can be held against.  Whether that
        #   is ALLOWED is decided by a later measurement over the verdict corpus, not this
        #   line.
        "ccdc_isomer_gained": len(ccdc_isomer_gained), "ccdc_isomer_gained_refs": ccdc_isomer_gained[:12],
        "ccdc_pucker_gained": len(ccdc_pucker_gained), "ccdc_pucker_gained_refs": ccdc_pucker_gained[:12],
        "ccdc_backbone_gained": len(ccdc_backbone_gained), "ccdc_backbone_gained_refs": ccdc_backbone_gained[:12],
        "ccdc_arrangement_gained": len(ccdc_arrangement_gained), "ccdc_arrangement_gained_refs": ccdc_arrangement_gained[:12],
        "stereo_config_gained": len(stereo_config_gained), "stereo_config_gained_refs": stereo_config_gained[:12],
        "ccdc_pyramid_gained": len(ccdc_pyramid_gained), "ccdc_pyramid_gained_refs": ccdc_pyramid_gained[:12],
        # The ONE number that sums up the goal: net gained crystal features.
        # Positive means "the manifold holds MORE of the crystal than before".
        "ccdc_net_gain": (len(ccdc_isomer_gained) + len(ccdc_pucker_gained)
                          + len(ccdc_backbone_gained) + len(ccdc_arrangement_gained)
                          + len(stereo_config_gained) + len(ccdc_pyramid_gained)
                          - len(ccdc_isomer_lost) - len(ccdc_pucker_lost)
                          - len(ccdc_backbone_lost) - len(ccdc_arrangement_lost)
                          - len(stereo_config_lost) - len(ccdc_pyramid_lost)),
        "ccdc_biaryl_lost": len(ccdc_biaryl_lost), "ccdc_biaryl_lost_refs": ccdc_biaryl_lost[:12],  # GATING (ligand-quality, loss-only)
        "ccdc_backbone_stereo_lost": len(ccdc_backbone_stereo_lost), "ccdc_backbone_stereo_lost_refs": ccdc_backbone_stereo_lost[:12],
        "stereo_config_lost": len(stereo_config_lost), "stereo_config_lost_refs": stereo_config_lost[:12],  # GATING (absolute R/S completeness, loss-only)
        "ccdc_arrangement_lost": len(ccdc_arrangement_lost), "ccdc_arrangement_lost_refs": ccdc_arrangement_lost[:12],
        "ccdc_pyramid_lost": len(ccdc_pyramid_lost), "ccdc_pyramid_lost_refs": ccdc_pyramid_lost[:12],  # GATING (hybridisation, loss-only)
        "ccdc_linkage_lost": len(ccdc_linkage_lost), "ccdc_linkage_lost_refs": ccdc_linkage_lost[:12],  # GATING (linkage-isomer completeness, loss-only)
        "ccdc_atropisomer_lost": len(ccdc_atropisomer_lost), "ccdc_atropisomer_lost_refs": ccdc_atropisomer_lost[:12],  # GATING (axial M/P sign, loss-only)
        "sp2_donor_oop_regressed": len(sp2_donor_oop_regressed), "sp2_donor_oop_regressed_refs": sp2_donor_oop_regressed[:12],
        "pyramid_frame_regressed": len(pyramid_frame_regressed), "pyramid_frame_regressed_refs": pyramid_frame_regressed[:12],  # GATING (per-frame hybridisation)
        "hapto_modes_lost": len(hapto_modes_lost), "hapto_modes_lost_refs": hapto_modes_lost[:12],  # GATING (hapto completeness, BUILT loss-only)
        "bridge_iso_lost": len(bridge_iso_lost), "bridge_iso_lost_refs": bridge_iso_lost[:12],
        "ccdc_hapto_mode_lost": len(ccdc_hapto_mode_lost), "ccdc_hapto_mode_lost_refs": ccdc_hapto_mode_lost[:12],
        "ccdc_bridge_config_lost": len(ccdc_bridge_config_lost), "ccdc_bridge_config_lost_refs": ccdc_bridge_config_lost[:12],
        "root_defects_increased": len(root_defects_increased), "root_defects_increased_refs": root_defects_increased[:12],  # GATING (causal axis-dependency)
        "smiles_ccdc_regressed": len(smiles_ccdc_regressed), "smiles_ccdc_regressed_refs": smiles_ccdc_regressed[:12],  # GATING (dual-derived sp2/sp3 ligand, severity-driven)
        "torn_ligand_regressed": len(torn_ligand_regressed), "torn_ligand_regressed_refs": torn_ligand_regressed[:12],  # GATING (ligand bond-graph integrity, additive-aware)
        "tier2_regressed": len(tier2_regressed), "tier2_regressed_refs": tier2_regressed[:12],
        # Systems whose bv_sev rise was NOT scored because the candidate has a
        # BETTER (i.e. different) best frame -- the term would have compared two different
        # frames there.  Visible so that it never happens silently.
        "tier2_frame_switched": len(_t2_frame_switched),
        "tier2_frame_switched_refs": _t2_frame_switched[:12],  # GATING (12 crystal-anchored realism axes, best-valid-frame; ww held read-only)
        "tier2_by_axis": {k: v[:6] for k, v in tier2_by_axis.items() if v},                     # which axis(es) regressed on which systems
        # HOLISTIC per-frame geometry-quality aggregate (User 2026-07-19): band-normalised best-valid-frame
        # severity rise, averaged over the valid intersection = the direction to loop when it blocks.
        "quality_agg_delta": round(_agg_delta, 3), "quality_agg_band": _agg_band, "quality_agg_n": len(_agg_pool),
        "quality_agg_regressed": quality_agg_regressed,                                          # GATING (holistic per-frame quality)
        "quality_agg_regressed_refs": quality_agg_regressed_refs, "quality_agg_worst_axes": quality_agg_worst_axes,
        "quality_agg_by_axis": {k: v for k, v in sorted(_agg_by_axis.items(), key=lambda kv: -kv[1]) if v > 1e-6},
        "isomers_lost": len(isomers_lost), "isomers_lost_refs": isomers_lost[:8],
        # mirror-image, ALWAYS recorded (also at default OFF) -- so the reach is readable
        # in every verdict before the term ever gates
        "isomers_gained": len(isomers_gained), "isomers_gained_refs": isomers_gained[:12],
        "isomers_net_gate": bool(_iso_net),
        "isomers_unverifiable": len(isomers_unverifiable), "isomers_unverifiable_refs": isomers_unverifiable[:8],
        # renames under LOOP_GATE_ISOMERS_DISTINCT (default OFF -> always 0); recorded so a
        # verdict says HOW MANY 'losses' the switch read as reassignments.
        "isomers_relabelled": len(_iso_relabelled), "isomers_relabelled_refs": [d["rc"] for d in _iso_relabelled[:12]],
        "realism_lost": len(realism_lost), "realism_lost_refs": realism_lost[:12],
        "realism_pillar_failed": len(realism_pillar_failed), "realism_pillar_failed_refs": realism_pillar_failed[:12],
        "rt_unscored": len(rt_unscored), "rt_unscored_refs": rt_unscored[:12],
        "rt_unscored_timeout_not_gating": len(rt_unscored_timeout_only),
        "rt_unscored_timeout_not_gating_refs": rt_unscored_timeout_only[:12],
        # (2026-08-28: the line stood here TWICE identically -- Python took the second, so
        #  no consequence, but a duplicated line in a verdict reads like two sources.)
        "eye_mismatch": eye_mismatch, "eye_version_base": _ev["base"], "eye_version_cand": _ev["cand"],
        # The switch state belongs INTO the verdict too: `eye_version` hangs on the files,
        # not on the switches, and two readings of the same files with different fingerprint
        # switches are NOT the same instrument.  `null` means "old stamp, state unknown" --
        # then the fail-safe applies and only `eye_version` counts.
        "eye_switch_mismatch": eye_switch_mismatch,
        "eye_switches_base": _esw["base"], "eye_switches_cand": _esw["cand"],
        # Which keys the concurrency guard skipped at all.
        # EMPTY by default -- and a guard that cannot be re-counted would be a silent gate
        # loosening, so the list stands in the verdict and not only in the log.
        "eyemm_ignored_keys": eyemm_ignored_keys,
        "roundtrip_axis_measured": bool(_rt["base"] and _rt["cand"]),
        "battery_blind": len(battery_blind), "battery_blind_refs": battery_blind[:12],
        "baseline_nondeterministic": len((_bdet := (json.load(open(RESULTS/f"det_{base_label}.json"))
                                                   if (RESULTS/f"det_{base_label}.json").exists()
                                                   else {})).get("nondeterministic_refs", [])),
        "baseline_det_checked": _bdet.get("n", 0),
        # An UNMEASURED axis used to pass: realism_regressed == [] reads as "no regression", so the
        # boolean said never-worse while the text warned that nobody had looked.  Absence of a
        # measurement is not evidence of no regression.  You cannot claim never-worse on an axis you
        # did not measure -- so the axes must be present for the floor to be True at all.
        # ═══ NET INSTEAD OF ZERO ON THE SEVEN PAIRED AXES (2026-08-26) ═══════════
        # Measured over all 197 stored pairs: 183 had pools below 5000 and could NEVER
        # land by rule.  Of the FOURTEEN with landing size, none landed -- among them
        # unioniso10k with cap_LOST=3 against cap_gained=204 on 9771 systems, sp3veto6k
        # with 0 against 34, aromrad6k with 2 against 44.
        # A gate that turns away 204 gains because of 3 losses cannot say yes.
        # The seven axes with a MEASURED gain side therefore judge net.
        # ⛔ PER AXIS, not global -- an isomer loss is NOT offsettable against a
        #    folding gain (a mean sees no dead class, 04 Aug).
        # ⛔ Everything structural stays at ZERO: build_lost, poly_*, broken_regressed,
        #    torn_ligand, root_defects, good_regressions, realism_*.
        # ⚠️ `never_worse_ok_strict` stands beside it and says what the old rule would
        #    have said.
        "never_worse_ok": bool(len(cap_lost) <= len(cap_gained) and len(good_regressions) == 0
                               and len(build_lost) == 0 and not axis_confound
                               and len(rt_lost) == 0 and len(rt_unscored) == 0
                               and len(poly_lost) == 0 and (len(isomers_lost) == 0 or _quality_weighted
                                                            # NET BRANCH, default OFF: a mechanism that realises MORE isomers
                                                            # than it loses is no longer blocked by the loss side alone -- the
                                                            # same balance rule `ccdc_isomer_lost <= ccdc_isomer_gained`
                                                            # has always used.
                                                            or (_iso_net and len(isomers_lost) <= len(isomers_gained))) and not eye_mismatch
                               and len(battery_blind) == 0
                               # CCDC-anchored COMPLETENESS + QUALITY floors, all wired (User 2026-07-14:
                               # "alles in den Gate verdrahten"): the crystal isomer (incl prochiral +/-)
                               # stays built, the polyhedron is not distorted vs the crystal, and no
                               # existing frame's ligands are made worse (clash).
                               and len(ccdc_isomer_lost) <= len(ccdc_isomer_gained)
                               and len(poly_cshm_regressed) == 0
                               # POLY-TYPE floor (User 2026-07-20): no system regresses from the crystal's
                               # polyhedron TYPE to a different one (prism-for-octahedron = the eye-review's
                               # #1 defect).  Loss-only, 0 on self-compare.
                               and len(poly_type_lost) == 0
                               and len(broken_regressed) == 0
                               # CONFORMER completeness (User 2026-07-14 "the conformer loss simply
                               # counted in"): the crystal's ring-pucker (ligand + metallacycle) that WAS
                               # realised must not go true->false.  Loss-only + deterministic-scoped ->
                               # 0 on a self-compare; verified 0 spurious on the D8 additive A/B.
                               and len(ccdc_pucker_lost) <= len(ccdc_pucker_gained)
                               and len(ccdc_backbone_lost) <= len(ccdc_backbone_gained)
                               # CCDC-anchored ligand/hybridisation-quality axes (User 2026-07-15
                               # "everything the eye sees must go into the gate"): biaryl twist, backbone
                               # cis/trans, donor trans-pattern, sp2 planarity, sp2-donor in-plane.
                               # All XRD-silent by construction -> 0 on a self-compare; env-gated ->
                               # dormant until switched on for both sides.
                               and len(ccdc_biaryl_lost) == 0
                               and len(ccdc_backbone_stereo_lost) == 0
                               # ABSOLUTE R/S completeness (2026-07-17, tier-1 co-evolution floor): the
                               # crystal's own absolute stereoisomer, once realised on a valid baseline,
                               # must stay built.  Loss-only + valid/deterministic-scoped -> 0 on a self-
                               # compare; env-gated (DELFIN_EYE_STEREO_RS) -> dormant until on for both sides.
                               and len(stereo_config_lost) <= len(stereo_config_gained)
                               and len(ccdc_arrangement_lost) <= len(ccdc_arrangement_gained)
                               and len(ccdc_pyramid_lost) <= len(ccdc_pyramid_gained)
                               # LINKAGE / ATROPISOMER completeness (dormant until env-on both sides):
                               # build kept the crystal's ambidentate donor mode + axial M/P sign.
                               and len(ccdc_linkage_lost) == 0 and len(ccdc_atropisomer_lost) == 0
                               and len(sp2_donor_oop_regressed) == 0
                               and len(pyramid_frame_regressed) == 0
                               # HAPTO/BRIDGING completeness (MANIFOLD): built modes/isomers not lost + the
                               # crystal's realised eta-mode/bridge config kept.  Dormant until env-on both sides.
                               and len(hapto_modes_lost) == 0 and len(bridge_iso_lost) == 0
                               and len(ccdc_hapto_mode_lost) == 0 and len(ccdc_bridge_config_lost) == 0
                               # CAUSAL: no NEW independent root defect on a good build (axis-dependency).
                               and len(root_defects_increased) == 0
                               # LOCAL LIGAND GEOMETRY + BOND-GRAPH INTEGRITY (User 2026-07-16, CEILING):
                               # dual-derived (SMILES ∧ CCDC) sp2/sp3 strict on the ligand + every SMILES
                               # ligand bond realised (not torn).  HARD, ligand-only, metal-sphere-exempt,
                               # additive-aware + valid-baseline-scoped -> 0 on a self-compare, dormant on
                               # an older baseline.  Severity-driven (the STRONGEST defect gates).
                               and len(smiles_ccdc_regressed) == 0
                               and len(torn_ligand_regressed) == 0
                               # TIER-2 CRYSTAL-ANCHORED REALISM AXES (2026-07-17): ONE uniform family over
                               # the 12 per-axis BEST-VALID-FRAME severities (M-L length, coord/donor angle,
                               # organic bond, graph geometry, linear centre, electronic/J-T, hydride, proper
                               # torsion, arrangement, conjugation planarity; ww held).  Diversity-safe by
                               # construction (best_valid never shifts to an added distorted sibling), valid-
                               # baseline + deterministic-scoped -> 0 on a self-compare, dormant on an older
                               # baseline / axis-off.  Blocks only a real regression on the emitted frame.
                               and len(tier2_regressed) == 0
                               # HOLISTIC per-frame geometry-quality floor (User 2026-07-19): completeness
                               # only up to NO aggregate per-frame geometry regression -- the silent quality
                               # tax the per-system tier2 band misses.  Diversity-safe (best-valid-frame),
                               # 0 on self-compare, generous default band -> fires only on a CLEAR holistic
                               # drop (LOOP_QUALITY_AGG_BAND; DELFIN_GATE_QUALITY_AGG=0 reverts).
                               and not quality_agg_regressed
                               # HARD-FINDING FLOOR: no new hard finding (any severity) on an existing
                               # baseline frame -> closes the modest-severity gate hole below broken/severe.
                               and len(hard_frames_regressed) == 0
                               # REALISM = the eye BATTERY (broken_regressed + battery_blind + good_
                               # regressions), NOT the deactivated CCDC-Mogul (User: "no Mogul, the battery
                                # is the floor").  The mogul-derived terms are empty when mogul is off, and
                               # still BLOCK if it was explicitly run (LOOP_ENABLE_MOGUL=1):
                               and len(realism_regressed) == 0 and len(realism_lost) == 0
                               and len(realism_pillar_failed) == 0
                               and bool(_rt["base"] and _rt["cand"])),
        # ---- THE OLD VERDICT, UNCHANGED BESIDE IT (2026-08-26) -----------------------
        # The net rule above loosens EXACTLY seven conditions: instead of `== 0` it reads
        # `<= len(gained)`.  The strict verdict is then exactly "net AND all seven at
        # zero" -- no duplication of the 60-line condition, and by construction unable to
        # drift apart.
        # ⚠️ WITHOUT THIS LINE the loosening would be invisible, and that is exactly the
        #    whitewashing forbidden here.  Whoever wants to know what the never-worse
        #    rule would have said, reads it here.
        "never_worse_ok_strict": bool(
            len(cap_lost) == 0 and len(ccdc_isomer_lost) == 0
            and len(ccdc_pucker_lost) == 0 and len(ccdc_backbone_lost) == 0
            and len(ccdc_arrangement_lost) == 0 and len(ccdc_pyramid_lost) == 0
            and len(stereo_config_lost) == 0),
        # What the loosening concretely moved on THIS run -- per axis loss against gain,
        # so nobody has to recompute it.
        "netto_bilanz": {"capability": [len(cap_lost), len(cap_gained)],
                         "ccdc_isomer": [len(ccdc_isomer_lost), len(ccdc_isomer_gained)],
                         "ccdc_pucker": [len(ccdc_pucker_lost), len(ccdc_pucker_gained)],
                         "ccdc_backbone": [len(ccdc_backbone_lost), len(ccdc_backbone_gained)],
                         "ccdc_arrangement": [len(ccdc_arrangement_lost), len(ccdc_arrangement_gained)],
                         "ccdc_pyramid": [len(ccdc_pyramid_lost), len(ccdc_pyramid_gained)],
                         "stereo_config": [len(stereo_config_lost), len(stereo_config_gained)]},
        # the topology-only floor, kept separate so a diagnostic compare stays readable
        "topology_floor_ok": bool(len(cap_lost) == 0 and len(good_regressions) == 0
                                  and len(build_lost) == 0 and not axis_confound),
        "worst_regressions": [{"rc": d[0], "delta": round(d[1], 2), "off": round(d[2], 2),
                               "on": round(d[3], 2), "had_valid": _valid(B[d[0]])} for d in worse[:8]],
    }
    # ===== EVERY LOSS IS AUTOMATICALLY ITEMISED (2026-08-24, user requirement) ========
    # HERE and not in the landing gate, and that is not a matter of style: `B`, `C` and the
    # two status dictionaries live in THIS function.  My first attempt called the diagnosis
    # in the verdict block -- there they are NOT in reach, and the call would have thrown a
    # NameError while writing the verdict and cost the run its result.  Found before it
    # ran; the lesson is to take the data site, not the
    # Leseort.
    _nw_out["loss_diagnose"] = _lg_diagnose(_nw_out, B, C, _cand_status, _base_status,
                                            [k[:-5] for k in _nw_out
                                             if k.endswith("_refs") and _nw_out.get(k)])
    return _nw_out


# ===== ARM-ROW GUARD: A SKEWED PAIR IS NO COMPARISON (2026-08-26) ==================
# WHY.  `--compare` reads two rows_*.json and computes a verdict from them.  Every refcode
# that has a row in the BASE but not in the CANDIDATE falls into `build_lost` there -- a
# HARD prohibition term of the landing gate.  The term is right as long as the missing row
# means "the system did not build".  But it can also mean "the EYE did not score this
# block": a dead eye chunk takes its whole load of rows with it.
#
# MEASURED ON 26 AUG: on the --ab path this loss is ZERO.  On the --revalidate path
# there are 261 hits `eye chunk N FAILED` in 16 logs, and several revalidations wrote
# ZERO rows (atbv_off/on, GKBV2_9598, RV_mtail_off/on, RV_picop6k_on).
# The dangerous case is `mtbv`:  OFF 4956 gatable rows, ON 4278, intersection 3904 --
# 1052 systems only in OFF, 374 only in ON.  A --compare on that would have fired
# `build_lost` on 1052 systems that are no build errors but dead eye chunks -- an
# invented regression finding on a HARD prohibition term.
#
# WHERE THE THRESHOLD COMES FROM (not guessed, two independent derivations, same result):
#
#  (1) MECHANISM.  The ONLY legitimate reason the two ARMS OF A RUN have different row
#      counts is build loss per system (timeout / hard error).  For exactly this rate this
#      file already has a declared bar: the TIMEOUT note in `build()` says from
#      `_frac >= 10.0` "at this rate the verdict is dubious".  What makes the verdict
#      dubious there must never carry one here.
#
#  (2) STOCK.  Over ALL 285 stored `<stem>_off`/`<stem>_on` pairs, counted in
#      GATABLE rows (`manifold_gate != null` -- exactly the ones per_system_never_worse
#      reads):  190 (67.4 %) sit at exactly 0 skew, 243 (86.2 %) at <= 3.7 %,
#      254 (90.1 %) at <= 10 %.  The distribution has a sharp head and a thin tail --
#      10 % lies in the empty space between, not in a cloud.
#      With the row floor below the rule turns away 16 of 285 (5.6 %) for skew, another
#      7 (2.5 %) have an empty arm.  `mtbv` (4956/4278 = 13.7 %) falls by far; the next
#      neighbour below (cap10swingunion 214/193 = 9.8 %) stays in.
#
# ABSOLUTE FLOOR: 5 ROWS.  A pure ratio threshold would refuse on tiny diagnostic pairs
# differing by a single missing row (1 of 5 = 20 %; affected would be cn6oh_1krt, rig2,
# cselqrt, mreach100, ffpuck4rt, kappa3flexrt ...).  A dead eye chunk, though, costs at
# least ONE chunk, and the chunk size is pool / workers -- for a 6000 pool never below
# 24.  5 thus lies far below anything that can vanish chunk-wise, and above the one-to-
# four-row jitter of small pools.  Both must hold for the refusal to fire.
#
# ⛔ ONLY ON COMPARABLE SCOPE -- and that is no loosening but the correction of a
#    mis-attempt from today.  The first version checked EVERY --compare pair for row
#    equality and would have crushed the FLOOR FOLLOW-UP: it deliberately stands a small
#    historical reference against the affected subset of a large run.  Measured at
#    `floor_followup_reading.sh`: HIST1KV2_268f120a has 964 gatable rows against unioniso10k_on
#    2142 (55 %), step1clean_on 506 (48 %), fastArmPerm_on 228 (76 %) -- ELEVEN of the
#    script's twelve rows would have been refused although each one is a fully regular
#    comparison over DIFFERENT pools.  For that case this file already has a mechanism:
#    `build_out_of_scope`.
#    The refusal therefore only holds when the two identifiers are the two ARMS OF A RUN
#    (`<stem>_off` / `<stem>_on`) or their axis files name the same pool.  Exactly those
#    are the reported cases: mtbv_off/on, atbv_off/on, RV_mtail_off/on, RV_picop6k.
#    At unequal scope the skew is STATED, but not refused.
#
# ⛔ AN EMPTY ARM IS ALWAYS REFUSED, scope-independently.  Zero gatable rows means:
#    nothing was measured.  So far this ran in `per_system_never_worse` into
#    `return None` and the caller printed "need results/rows_<label>.json" -- a LIE, for
#    the file is there, it is only empty.  That hits GKBV2_9598 and the zero-row
#    revalidations.
#
# ⚠ THE DEFAULT IS THE REFUSAL.  LOOP_COMPARE_ALLOW_SKEW=1 consciously overrides it
#   (e.g. when the skew is provably real build loss), LOOP_COMPARE_MAX_ARM_SKEW
#   moves the bar -- both stand in the expression, so no silent bypass arises.
# ⚠ ONLY on the --compare path.  The --ab path has its byte partition (only_off/only_on)
#   and carries the difference reported there; this guard does not touch it.
_COMPARE_SKEW_MIN_DIFF = 5


def _arm_row_skew(base_label, cand_label):
    """How unequally were the two arms MEASURED?  Read-only, no side effect.

    Returns None if one of the two rows files is missing or unreadable -- then the caller
    decides as before.  Otherwise a dictionary with BOTH counts (all rows and the gatable
    ones with `manifold_gate`), the skew, and the verdict.
    Where `build_<arm>.json` exists, it additionally breaks down how many of the missing
    refcodes were `ok` per BUILD STATUS -- those are NOT build-lost but unscored, and
    exactly they are the fingerprint of a dead eye chunk."""
    _n, _g, _ids = {}, {}, {}
    for _tag, _lbl in (("base", base_label), ("cand", cand_label)):
        _p = RESULTS / f"rows_{_lbl}.json"
        if not _p.exists():
            return None
        try:
            _rows = json.load(open(_p))
        except Exception:
            return None
        _n[_tag] = len(_rows)
        _gat = {r.get("refcode") for r in _rows if r.get("manifold_gate") is not None}
        _gat.discard(None)
        _g[_tag] = len(_gat)
        _ids[_tag] = _gat
    _hi, _lo = max(_g["base"], _g["cand"]), min(_g["base"], _g["cand"])
    _diff = _hi - _lo
    _skew = (_diff / _hi) if _hi else None
    _max = float(os.environ.get("LOOP_COMPARE_MAX_ARM_SKEW", "0.10"))
    # ---- IS THE SCOPE EVEN THE SAME? (see header comment) ------------------------------
    # Two arms OF ONE RUN: same stem, `_off` against `_on`.  Order does not matter.
    _stem = lambda s: s[:-4] if s.endswith("_off") else (s[:-3] if s.endswith("_on") else None)
    _sb, _sc = _stem(base_label), _stem(cand_label)
    _same_run = bool(_sb and _sc and _sb == _sc and base_label != cand_label)
    # Or: both axis files name the same pool.  If one is missing, the pool is UNKNOWN and
    # grounds no comparability -- ignorance is no proof.
    _pools = {}
    for _tag, _lbl in (("base", base_label), ("cand", cand_label)):
        _ap = RESULTS / f"axis_{_lbl}.json"
        try:
            _pools[_tag] = json.load(open(_ap)).get("pool") if _ap.exists() else None
        except Exception:
            _pools[_tag] = None
    _same_pool = bool(_pools["base"] and _pools["cand"] and _pools["base"] == _pools["cand"])
    _scope = bool(_same_run or _same_pool)
    # An empty arm means: NOTHING was measured.  That is not a small difference, that is
    # no comparison at all -- and the old message ("need results/rows_*.json") logged on
    # top of it, for the files are there.  Holds ALWAYS, even without equal scope.
    _empty_arm = (_lo == 0)
    _skewed = bool(_skew is not None and _skew > _max and _diff >= _COMPARE_SKEW_MIN_DIFF)
    # ===== THE THIRD MANDATORY CHECK, NOW IN CODE (2026-08-27) =========================
    # So far this gate covered ONLY the skew between the arms.  Systems dying in
    # BOTH arms with the same chunks, skew exactly zero, gate "ok" -- on a silently
    # truncated population.  Exactly the case the mandatory line in QUEUE.txt catches
    # with "grep -c FAILED must be 0", which until today was only ever checked by hand.
    # Three times by hand means: it belongs in the code.
    # ⚠️ A MISSING KEY IS NOT ZERO.  Runs before 27 Aug do not carry the number; they are
    #    NOT retroactively suspected (ignorance is no proof) but reported as `unknown`.
    #    Only a REAL number > 0
    _lost = {}
    for _tag, _lbl in (("base", base_label), ("cand", cand_label)):
        _sp = RESULTS / f"eyever_{_lbl}.json"
        try:
            _lost[_tag] = (json.load(open(_sp)).get("eye_chunks_failed")
                           if _sp.exists() else None)
        except Exception:
            _lost[_tag] = None
    _chunk_loss = sum(v for v in _lost.values() if isinstance(v, int) and v > 0)
    _ok = (not _empty_arm) and (not _chunk_loss) and not (_skewed and _scope)
    _out = {"n_rows_base": _n["base"], "n_rows_cand": _n["cand"],
            "n_gated_base": _g["base"], "n_gated_cand": _g["cand"],
            "diff": _diff, "skew": (round(_skew, 4) if _skew is not None else None),
            "max_skew": _max, "min_diff": _COMPARE_SKEW_MIN_DIFF,
            "same_run_arms": _same_run, "same_pool": _same_pool,
            "pool_base": _pools["base"], "pool_cand": _pools["cand"],
            "scope_comparable": _scope, "skewed": _skewed,
            "chunks_failed_base": _lost["base"], "chunks_failed_cand": _lost["cand"],
            "chunk_loss": _chunk_loss,
            "empty_arm": _empty_arm, "both_empty": (_hi == 0), "ok": bool(_ok)}
    # WHICH systems are missing, and what does their BUILD STATUS say?  `ok` in the build
    # status + no row = built but not scored -> instrument, not construction.
    for _tag, _lbl, _other in (("base", base_label, "cand"), ("cand", cand_label, "base")):
        _miss = sorted(_ids[_tag] - _ids[_other])
        if not _miss:
            continue
        _st = {}
        # The status of the OTHER arm explains why the row is missing THERE.
        _bp = RESULTS / f"build_{cand_label if _other == 'cand' else base_label}.json"
        if _bp.exists():
            try:
                _st = json.load(open(_bp))
            except Exception:
                _st = {}
        if _st:
            _built_ok = [rc for rc in _miss if _st.get(rc) == "ok"]
            _out[f"only_in_{_tag}_n"] = len(_miss)
            _out[f"only_in_{_tag}_built_ok_but_unscored"] = len(_built_ok)
            _out[f"only_in_{_tag}_built_ok_refs"] = _built_ok[:12]
        else:
            _out[f"only_in_{_tag}_n"] = len(_miss)
            _out[f"only_in_{_tag}_status_unknown"] = True
    return _out


def det_compare(a1, a2) -> dict:
    """Byte-compare two archives of the SAME construction.  Extracted so it can be RED-TESTED:
    a guard whose logic lives inside a 20-minute build cannot be shown to fire.

    SURVIVORSHIP -- the same hole the capability floor had.  A system that times out in the REPLICA
    silently leaves the intersection, and the check then reports "deterministic: True" over a smaller
    sample.  A change that merely SLOWS construction would buy a clean determinism verdict by dropping
    what it could no longer build.  `not_compared` is not "fine": it forbids the claim."""
    import hashlib

    def _h(a):
        return {p.stem: hashlib.sha256(p.read_bytes()).hexdigest()[:16] for p in Path(a).glob("*.xyz")}
    h1, h2 = _h(a1), _h(a2)
    common = sorted(set(h1) & set(h2))
    not_compared = sorted(set(h1) - set(h2))
    offenders = [k for k in common if h1[k] != h2[k]]
    ident = len(common) - len(offenders)
    return {"n": len(common), "byte_identical": ident, "nondeterministic": len(offenders),
            "nondeterministic_refs": offenders[:12],
            "not_compared": len(not_compared), "not_compared_refs": not_compared[:12],
            "deterministic": (not offenders) and (not not_compared) and len(common) > 0}


def landing_verdict(skipped, det_ok, nw_ok) -> bool:
    """Extracted for the same reason: a landing rule that only exists inside main() is a rule nobody
    can prove fires.  A landing needs EVERY pillar measured, determinism clean, and never-worse not
    false.  A pillar that was skipped, or a determinism sample that shrank, forbids it."""
    return bool(not skipped and det_ok and (nw_ok is not False))


def determinism(pool, config, on, off, nmax, label, det_n=32, main_archive=None):
    """Byte-id gate: build the pool TWICE into separate archives, hash-compare per refcode.

    Runs on EVERY loop.py invocation (determinism is a core product promise, and it was measured in
    1 of 51 verdicts).  Building the FULL pool twice triples a run, so it checks a deterministic
    HEAD SUBSAMPLE of det_n systems (pool order is already deterministic).  Cutting the SAMPLE is
    allowed; cutting the CHECK is not.  det_n=0 -> the whole pool (use for the 50k / ship gate).

    Returns the OFFENDING REFCODES, not just a count: 'the eye must see it' (user 2026-07-09) --
    a nondeterministic system's 'valid frame' may be luck, so it must be nameable downstream."""
    import hashlib
    sub = pool
    if det_n and det_n > 0:
        lines = [l for l in open(pool) if l.strip()]
        if len(lines) > det_n:
            sub = RESULTS/f"pool_det_{label}.txt"
            Path(sub).write_text("".join(lines[:det_n]))
    # The main archive IS already a build with exactly this config/on/off/nmax.  Building TWO fresh
    # replicas re-did it a third time for nothing.  Build ONE replica and byte-compare it against the
    # archive that already exists: same strictness, a third of the work.  (Falls back to two replicas
    # when no main archive is given, e.g. a standalone determinism probe.)
    a2 = RESULTS/f"det_{label}_2"; shutil.rmtree(a2, ignore_errors=True)
    if main_archive and Path(main_archive).exists():
        a1 = Path(main_archive)
    else:
        a1 = RESULTS/f"det_{label}_1"; shutil.rmtree(a1, ignore_errors=True)
        build(sub, a1, config, on, off, nmax)
    build(sub, a2, config, on, off, nmax)
    d = det_compare(a1, a2)      # the comparison lives in a testable function, not inside a build
    (RESULTS/f"det_{label}.json").write_text(json.dumps(
        {"n": d["n"], "byte_identical": d["byte_identical"],
         "nondeterministic_refs": d["nondeterministic_refs"],
         "not_compared_refs": d["not_compared_refs"]}, indent=1))
    return d


# main's completeness maximisers (default-OFF in shipped main): full Burnside/Pólya isomer enumeration
# + deep enum + rotamer / conformer / ring-template diversity.  The loop's designed question is
# "does max completeness build MORE valid isomers without regressing topology?" -- ask it EXPLICITLY.
_COMPLETENESS = ("DELFIN_BURNSIDE_FULL", "DELFIN_5M_X_DEEP_ENUM", "DELFIN_5L_T6_ROTAMER_DIVERSITY",
                 "DELFIN_5O_CONFORMER_POOL", "DELFIN_5P_B_RING_TEMPLATES")


def _lg_diagnose(nw, B, C, cand_status, base_status, blocked, per_term=6):
    """EVERY LOSS IS AUTOMATICALLY ITEMISED (2026-08-24, user requirement).

    Until now the verdict held a NUMBER.  Whoever wanted to know whether it was real had
    to check by hand -- and when nobody checked, an instrument artifact read like a
    regression finding.  On 23 Aug I did it for `stereoff6k`: of FOUR blockers, THREE were
    instrument (all four `build_lost` timeouts, all four `pyramid_frame_regressed` with
    byte-identical originals, the historical floor measured the champion's timeouts).  A
    number one must open to believe belongs opened -- by the TOOL, not by the patience of
    the reader.

    Three questions per refcode, all from fields that already exist.  NO new measurement,
    no second denominator, no judgement -- only the indication of WHERE to start looking:

        status   build status in BOTH arms ("timeout->timeout" = machine budget,
                 "ok->timeout" = the switch makes it slower, "ok->fail" = damage)
        frames   did the frame count GROW?  Then a maximum may have risen by ATTACHING,
                 without an existing frame being touched.
        frame0   did `frame0_rmsd` move?  NO means: the original build is untouched, the
                 loss sits on a NEW frame.

    ⚠ This function JUDGES NOTHING.  It writes no assessment "artifact" or "real" --
    that would be an automatic replacing exactly the thinking step this is about.  It lays
    the three numbers beside, from which the conclusion can be drawn.
    """
    out = {}
    for term in (blocked or []):
        refs = nw.get(term + "_refs")
        if not isinstance(refs, list) or not refs:
            continue
        zeilen = []
        for rc in refs[:per_term]:
            # ⚠ NOT EVERY `_refs` LIST CONTAINS IDENTIFIERS.  Several terms lay
            # DICTIONARIES -- `isomers_lost_refs`, for example
            # {"rc": "TMC100823", "base": 5, "cand": 1, ...}, because there the numbers
            # belong to the loss.  A dictionary is not hashable in Python, and
            # `dict.get(<dict>)` raises `TypeError: unhashable type: 'dict'`.
            #
            # ⛔ FOUND ON 25.08. IN A DRY RUN, BEFORE IT
            # COST A VERDICT -- but the situation was serious: this function was added on 24 Aug at
            # 05:36, and EVERY run started since (chalco6k, hplacegate6k, mclen6k, stail69,
            # gkbv2, rhabl10k) would have crashed writing its verdict as soon as
            # `isomers_lost` is not empty.  Surfaced
            # -- running `--compare` against real rows instead of trusting
            # `py_compile` -- Python does NOT check names and types at compile time.  The
            # same lesson as the NameError that cost BACKBONE_REEMBED fifteen days.
            if isinstance(rc, dict):
                rc = rc.get("rc") or rc.get("refcode") or ""
            if not isinstance(rc, str) or not rc:
                continue
            b, c = (B or {}).get(rc) or {}, (C or {}).get(rc) or {}
            nb, nc = b.get("n_frames"), c.get("n_frames")
            f0b, f0c = b.get("frame0_rmsd"), c.get("frame0_rmsd")
            zeilen.append({
                "refcode": rc,
                "status": f"{(base_status or {}).get(rc, '-')}->{(cand_status or {}).get(rc, '-')}",
                "frames": (f"{nb}->{nc}" if nb is not None or nc is not None else "-"),
                "frames_gewachsen": (bool(isinstance(nb, int) and isinstance(nc, int) and nc > nb)),
                "frame0_unveraendert": (f0b == f0c) if (f0b is not None and f0c is not None) else None,
            })
        if zeilen:
            out[term] = zeilen
    return out


def eye_version() -> str:
    """Fingerprint of the MEASURING INSTRUMENT: every .py under weddell/ plus the env knobs that
    change what it reports.  rows_<label>.json is a READING, and two readings are only comparable if
    the instrument was the same.  I built an axis guard for construction flags and left exactly the
    same door open for the eye: change EYE_CN_TOL or EYE_POLYA_ALL_POLYHEDRA, compare against old
    rows, and half of the 'construction effect' is the instrument moving.  Same disease as the
    ring-pucker confound, one level up."""
    import hashlib
    h = hashlib.sha256()
    # eye.py loads the ~31-detector battery from MANTA2/detectors (see eye.DETECTORS), which sits
    # OUTSIDE weddell/.  Hashing only weddell/ meant a changed detector would not bump the version --
    # the guard against a moving instrument, blind to the largest part of the instrument.
    # 17.09.2026 (#458): the stamp is the INSTRUMENT -- eye.py, manifold_gate.py, weddell/detectors and
    # MANTA2/detectors.  weddell/tools (floor and report tools) is NOT hashed any more: a report tool
    # added between two arm starts made RV3_pairgate6kv formally invalid without touching a detector.
    for _f in ("eye.py", "manifold_gate.py"):
        try: h.update((M2/"weddell"/_f).read_bytes())
        except Exception: pass
    for _root in (M2/"weddell"/"detectors", M2/"detectors"):
        for p in sorted(_root.rglob("*.py")):
            try: h.update(p.read_bytes())
            except Exception: pass
    # ...and the DATA the eye reads.  A fingerprint over code alone is blind to a changed reference:
    # champion_best_hist feeds `valid_beats_champion`, and the CCDC package is the ground truth every
    # row is diffed against.  Change either and the rows change while the stamp swears they did not.
    for _d in (M2/"weddell"/"champion_best_hist.tsv", M2/"champion_best_hist.tsv"):
        try: h.update(_d.read_bytes())
        except Exception: pass
    try: h.update(f"ccdc_n={len(list(CCDC.glob('*')))}".encode())
    except Exception: pass
    # The eye-sharpness knobs change what the SAME code reports (prochiral fold axis, element-dependent
    # bonds, universal heavy-donor local geometry), so they are part of the instrument's identity: two
    # readings that differ only in these are NOT comparable and eye_mismatch must catch it.
    for k in ("EYE_CN_TOL", "EYE_POLYA_ALL_POLYHEDRA",
              "DELFIN_EYE_NH_STEREO", "DELFIN_EYE_STEREO_G15", "DELFIN_EYE_COVALENT_BONDS",
              "DELFIN_EYE_UNIVERSAL_LOCAL_GEOM", "DELFIN_EYE_ON_LOCAL_GEOM", "DELFIN_EYE_LONE_PAIR",
              "DELFIN_EYE_THEORY_FOLD", "DELFIN_EYE_ISOMER_VALID_FRAME",
              "DELFIN_EYE_SMILES_CCDC", "DELFIN_EYE_TORN_LIGAND",
              "LOOP_SMILES_CCDC_BAND"):
        h.update(f"{k}={os.environ.get(k,'')}".encode())
    return h.hexdigest()[:16]


def _tool_sha(path) -> str:
    """Version of a MEASURING TOOL.  A pillar cache keyed only on the manifold bytes returns the OLD
    answer after the tool changes -- a stale hit that is indistinguishable from a fresh one.  The key
    must cover the question, not just the subject."""
    import hashlib
    try:
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()[:12]
    except Exception:
        return "nover"


def _print_losses(nw):
    """Build losses are reported BEFORE the gate numbers: a candidate that stops building a system
    has regressed, no matter how good the surviving systems look."""
    # ---- THE DENOMINATOR GUARD MUST REPORT ITSELF (2026-09-02) -----------------------
    # It sits HERE and not beside the frame guard in the `--compare` branch, because
    # `_print_losses` is called from BOTH paths (`--ab` and `--compare`) -- the frame
    # guard today prints on only one, and an excuse that stays invisible on the other
    # path would be exactly the silent gate loosening forbidden here.  ALWAYS print as
    # soon as the guard is on: the difference between "guard off" and "guard on, nothing
    # excused" is itself a finding.
    if nw.get("goodreg_denom_guard"):
        _bel = nw.get("goodreg_denom_beleg") or {}
        print(f"    ⚖️ DENOMINATOR GUARD ON (LOOP_GATE_GOODREG_DENOM_GUARD=1, tolerance "
              f"{nw.get('goodreg_denom_tol')}): "
              f"{nw.get('n_good_regressions_denom_excused', 0)} system(s) excused "
              f"-- penalty from the wandered isomer denominator explained AND built count not "
              f"dropped.")
        for _rc, _d in sorted(_bel.items()):
            print(f"       excused: {_rc:<10s} gate +{_d.get('delta')}  of which denominator "
                  f"{_d.get('nenner_erklaert')}  rest {_d.get('rest')}  "
                  f"missing {_d.get('missing')}  theory {_d.get('theory')}  "
                  f"BUILT {_d.get('gebaut')}")
        for _rc, _grd in sorted((nw.get("goodreg_denom_grund") or {}).items()):
            print(f"       NOT excused: {_rc:<10s} {_grd}")
    if nw.get("build_lost"):
        print(f"    ⛔ BUILD LOST ({nw['build_lost']} systems built in the baseline, none in the "
              f"candidate -> capability loss, NOT an excluded sample): {nw['build_lost_refs']}")
        if nw.get("build_lost_hard"):
            print(f"       HARD (empty/fail = real construction regression, fix the root): {nw['build_lost_hard']}")
        if nw.get("build_lost_timeout"):
            print(f"       TIMEOUT (load-dependent = re-measure, or the fix made construction slower): {nw['build_lost_timeout']}")
    # ⚠ A TRUNCATION THAT DOES NOT REPORT ITSELF DOES NOT EXIST (2026-08-28).
    # The timeout deduction (:1985) removes systems from `build_lost` -- and because the
    # line above only prints when `build_lost > 0`, they VANISHED without trace as soon
    # as the deduction caught all of them.  Measured at
    # `RVU_unioniso10k_off/on`: the output lost exactly one line, and with it four
    # systems known by name.  That looks like "no blocker" but is "blocker booked
    # differently" -- and that difference belongs to the reader, not to me.
    if nw.get("build_lost_timeout_not_gating"):
        print(f"    ℹ️ TIMEOUT, NOT GATING ({nw['build_lost_timeout_not_gating']} system(s)): "
              f"{nw.get('build_lost_timeout_not_gating_refs', [])} -- built in the base arm, the "
              f"candidate died at the timeout.  That is machine load, no build loss "
              f"(25 Aug: 70 of 70 build_lost were timeouts, 0 real).  Stays OUT of the gate, "
              f"but stands here so nobody mistakes it for 'did not happen'.")
    # Twin of the line above, for the second gate (round trip).  Without it the
    # deduction would vanish here just as silently as in the build.
    if nw.get("rt_unscored_timeout_not_gating"):
        print(f"    ℹ️ TIMEOUT, NOT GATING — ROUND TRIP "
              f"({nw['rt_unscored_timeout_not_gating']} system(s)): "
              f"{nw.get('rt_unscored_timeout_not_gating_refs', [])} -- in the candidate at "
              f"timeout death, therefore without a round-trip row.  The same absence as "
              f"in the build and the same reason; `rt_lost` (both arms have a row, the "
              f"candidate no longer recovers the graph) stays gating.")
    if nw.get("build_gained"):
        print(f"    BUILD GAINED ({nw['build_gained']} newly building): {nw['build_gained_refs']}")
    # ---- A BLOCKING TERM THAT SAYS NOTHING IS A MUTE BLOCKING TERM (2026-08-28) ---------
    #
    # OCCASION: `unionhapto31` was blocked by exactly ONE substantive term --
    # `ccdc_hapto_mode_lost` on `TMC144306` -- and this term has NO print line of its own.
    # The run log said nothing about it; it was found only because the verdict JSON was
    # read by hand.  Counted up, 15 of the 36 hard gate terms have no line:
    #   bridge_iso_lost · cap_lost · ccdc_arrangement_lost · ccdc_atropisomer_lost
    #   ccdc_backbone_stereo_lost · ccdc_biaryl_lost · ccdc_bridge_config_lost
    #   ccdc_hapto_mode_lost · ccdc_linkage_lost · ccdc_pyramid_lost · hapto_modes_lost
    #   hard_frames_regressed · pyramid_frame_regressed · root_defects_increased
    #   sp2_donor_oop_regressed
    #
    # ⚠️ NO GATE CHANGE.  Only output: what gates is also said.  The catch is deliberately
    # GENERIC -- a hand-maintained list would go stale again at the next new term, and that
    # staleness is exactly the defect here.  Terms with their own line
    # are skipped, so nothing appears twice.
    _hat_eigene_zeile = {
        "build_lost", "build_gained", "rt_lost", "rt_unscored", "isomers_lost", "poly_lost",
        "ccdc_isomer_lost", "poly_type_lost", "ccdc_pucker_lost", "ccdc_backbone_lost",
        "broken_regressed", "poly_cshm_regressed", "stereo_config_lost", "realism_regressed",
        "torn_ligand_regressed", "tier2_regressed", "smiles_ccdc_regressed", "realism_lost",
    }
    # ⚠ THE CATCH-ALL PRESSURE HAD A GAP OF ITS OWN (2026-08-29).  It demanded
    #   `isinstance(_v, int)` and the endings `_lost/_regressed/_increased`.  A blocking
    #   term that is a LIST or ends differently fell through it -- `quality_agg_regressed`,
    #   `battery_blind`, `realism_pillar_failed`, `isomers_unverifiable`.  Aufgefallen an
    #   `RVMIRBV_off/on`: `good_regressions=0`, `tier2_regressed=0`, `cap_LOST=0`,
    #   `topology_floor=True` -- and still `never_worse_ok=False` without ONE line
    #   said what at.  A blocker the diagnostic path does not name is not repairable;
    #   exactly for that this print was built, and it did only half the job.
    _WEITERE = ("battery_blind", "realism_pillar_failed", "isomers_unverifiable",
                "realism_unverifiable", "poly_became_unassessable", "build_unscored",
                "nondeterministic_seen", "axis_confound", "eye_mismatch")
    _stumm = []
    for _k, _v in sorted(nw.items()):
        if _k.endswith("_refs") or _k in _hat_eigene_zeile:
            continue
        if not (_k.endswith(("_lost", "_regressed", "_increased", "_failed", "_blind"))
                or _k in _WEITERE):
            continue
        # Number OR list OR truth value -- the length of a list is as much a blocking
        # reason as a number, and `True` is too.
        if isinstance(_v, bool):
            _n = 1 if _v else 0
        elif isinstance(_v, int):
            _n = _v
        elif isinstance(_v, (list, tuple, set, dict)):
            _n = len(_v)
        else:
            continue
        if _n <= 0:
            continue
        _stumm.append((_k, _n, nw.get(_k + "_refs") or []))
    if _stumm:
        # ⚠️ WORDING CORRECTED (2026-08-29, my own mistake from 20 minutes before).  This
        #    used to say "they gate just as hard as those above" -- and that is WRONG.  On
        #    `RVU_unioniso10k` it showed `capability_lost = 3` underneath although the term
        #    is offset against the gain (3 <= 204) and does not block at all; equally
        #    `isomers_unverifiable`, which two lines below itself says "not a loss".
        #    A diagnostic tool that labels wrongly is more harmful than none.
        # ⛔ AND THE DISTINCTION IS NOT REBUILT HERE.  Which term sits hard at zero and
        #    which runs against a gain, the condition itself says -- a second list beside
        #    it is exactly the build style that has already drifted apart several times in
        #    this project (see `_t2_bvrmsd_eps`).  So: report neutrally and point to the
        #    one source.
        print(f"    ⚠ FURTHER TERMS NON-ZERO ({len(_stumm)}), without their own line.  WHETHER "
              f"one blocks stands in `never_worse_ok` -- some are HARD (== 0), others are "
              f"offset against their gain (<= gained), some are not in the gate at all:")
        for _k, _v, _r in _stumm:
            print(f"       {_k} = {_v}  {_r}")


def _print_det_coverage(nw):
    """A per-system floor can only conclude on systems whose BASELINE is reproducible.  With a
    nondeterministic baseline, its Mogul/RMSD values are one draw from a distribution, so a small
    soft-axis delta may be that draw and nothing else.  Never loosen the floor for this -- blocking
    is fail-safe -- but say out loud which systems were never determinism-checked, so the analyst
    verifies instead of guessing."""
    _nd, _cov = nw.get("baseline_nondeterministic"), nw.get("baseline_det_checked")
    if _nd:
        print(f"    ⚠ BASELINE IS NONDETERMINISTIC ({_nd} of {_cov} checked systems). Per-system SOFT-axis "
              f"deltas (realism/RMSD) on systems outside that check are NOT conclusive: the baseline "
              f"value is one draw. Verify the system's determinism before calling it a regression.")
    elif _cov:
        print(f"    baseline determinism: verified on {_cov} systems, 0 nondeterministic")


def _print_realism(nw):
    if not nw.get("realism_axis_measured"):
        print("    ⚠ REALISM axis NOT measured for this pair (run without --no-mogul) -- topology-only verdict")
    elif nw.get("realism_unverifiable"):
        print(f"    ⚠ REALISM UNVERIFIABLE on {nw['realism_unverifiable']} system(s): their BASELINE is "
              f"nondeterministic, so the before-value is one draw, not a number -- not a regression: "
              f"{nw['realism_unverifiable_refs']}")
    if nw.get("realism_regressed"):
        print(f"    ⛔ REALISM REGRESSED on {nw['realism_regressed']} system(s) -- the fix traded geometry "
              f"for topology: {nw['realism_regressed_refs']}")
    if not nw.get("roundtrip_axis_measured"):
        print("    ⚠ ROUND-TRIP axis NOT measured for this pair -- the independent topology oracle is silent")
    elif nw.get("roundtrip_lost"):
        print(f"    ⛔ ROUND-TRIP LOST on {nw['roundtrip_lost']} system(s) -- no emitted frame recovers the "
              f"input graph any more: {nw['roundtrip_lost_refs']}")
    if nw.get("realism_lost"):
        print(f"    ⛔ REALISM AXIS SHRANK: {nw['realism_lost']} system(s) the baseline scored can no "
              f"longer be scored (scorer crash / missing input). Absence of a score is not absence of "
              f"a regression: {nw['realism_lost_refs']}")
    if nw.get("realism_pillar_failed"):
        print(f"    ⛔ REALISM PILLAR FAILED on {nw['realism_pillar_failed']} system(s) -- the CCDC scorer "
              f"CRASHED or TIMED OUT, so their realism is unmeasured (a broken measurement, not a clean "
              f"one). Re-run required: {nw['realism_pillar_failed_refs']}")
    if nw.get("rt_unscored"):
        print(f"    ⛔ ROUND-TRIP AXIS SHRANK: {nw['rt_unscored']} system(s) the baseline scored are "
              f"missing from the candidate (no SMILES / parse failure). Same rule: {nw['rt_unscored_refs']}")
    if nw.get("isomers_unverifiable"):
        print(f"    ⚠ ISOMER COUNT UNVERIFIABLE on {nw['isomers_unverifiable']} system(s): their BASELINE is "
              f"nondeterministic OR topologically broken (an isomer count over a wrong-topology or "
              f"over-split manifold is not a completeness measurement) -- not a loss: {nw['isomers_unverifiable_refs']}")
    if nw.get("isomers_lost"):
        print(f"    ⛔ ISOMERS LOST on {nw['isomers_lost']} system(s) -- the manifold realises FEWER "
              f"coordination isomers than the baseline. Completeness is holy: {nw['isomers_lost_refs']}")
    # The OTHER SIDE, always printed as soon as it is not empty -- also with default OFF.
    # safety net that shows only blocking terms leaves the balance unreadable; exactly there the
    # axis stayed one-sided unnoticed for years (swarm measurement 29 Aug: 436 to 16).
    if nw.get("isomers_gained"):
        _ig_state = "GATEND (LOOP_GATE_ISOMERS_NET=1)" if nw.get("isomers_net_gate") else "nur gemessen, Vorgabe AUS"
        print(f"    ✅ ISOMERS GAINED on {nw['isomers_gained']} system(s) -- the same four guards as the "
              f"loss, mirrored [{_ig_state}]: {nw['isomers_gained_refs']}")
    if nw.get("poly_lost"):
        print(f"    ⛔ POLYHEDRON LOST on {nw['poly_lost']} system(s) -- the build no longer realises the "
              f"crystal's coordination polyhedron: {nw['poly_lost_refs']}")
    if nw.get("ccdc_isomer_lost"):
        print(f"    ⛔ CCDC-ISOMER LOST on {nw['ccdc_isomer_lost']} system(s) -- the crystal's isomer (incl "
              f"its prochiral +/- fold) is no longer built. HARD completeness floor: {nw['ccdc_isomer_lost_refs']}")
    if nw.get("poly_cshm_regressed"):
        print(f"    ⛔ POLY DISTORTION on {nw['poly_cshm_regressed']} system(s) -- the build fits the crystal's "
              f"polyhedron WORSE (identity traded for distortion/clash): {nw['poly_cshm_regressed_refs']}")
    if nw.get("poly_type_lost"):
        print(f"    ⛔ POLY-TYPE LOST on {nw['poly_type_lost']} system(s) -- the build now makes a DIFFERENT "
              f"polyhedron type than the crystal (e.g. trigonal prism for an octahedron): {nw['poly_type_lost_refs']}")
    if nw.get("broken_regressed"):
        print(f"    ⛔ LIGAND QUALITY REGRESSED on {nw['broken_regressed']} system(s) -- an existing frame's "
              f"ligands were made worse (clash/broken), beyond any added frames: {nw['broken_regressed_refs']}")
    if nw.get("smiles_ccdc_regressed"):
        print(f"    ⛔ LIGAND HYBRIDISATION REGRESSED on {nw['smiles_ccdc_regressed']} system(s) -- a ligand centre "
              f"the SMILES ∧ CCDC call trigonal-planar was built more pyramidal (dual-derived, CCDC wins; "
              f"severity-driven): {nw['smiles_ccdc_regressed_refs']}")
    if nw.get("torn_ligand_regressed"):
        print(f"    ⛔ LIGAND BOND TORN on {nw['torn_ligand_regressed']} system(s) -- a SMILES ligand bond (flying "
              f"methyl / flying H / crushed bond) is torn on an existing frame, beyond any added frames: "
              f"{nw['torn_ligand_regressed_refs']}")
    if nw.get("tier2_regressed"):
        print(f"    ⛔ TIER-2 REALISM AXIS REGRESSED on {nw['tier2_regressed']} system(s) -- the crystal-matching "
              f"(best-valid) frame got WORSE past the band on a per-axis realism metric (M-L length / coord "
              f"or donor angle / organic bond / graph geometry / linear centre / electronic-J-T / hydride / "
              f"proper torsion / arrangement / conjugation planarity): {nw['tier2_regressed_refs']} "
              f"axis-breakdown={nw.get('tier2_by_axis')}")
    if nw.get("quality_agg_regressed"):
        print(f"    ⛔ HOLISTIC PER-FRAME QUALITY REGRESSED: aggregate best-valid-frame geometry severity rose "
              f"{nw['quality_agg_delta']}/{nw['quality_agg_band']} band-fractions per system over {nw['quality_agg_n']} "
              f"systems -- completeness gains TAXED the emitted frames' geometry (the silent tax the per-system "
              f"tier2 band misses).  LOOP TOWARD {nw.get('quality_agg_worst_axes')} on {nw['quality_agg_regressed_refs']} "
              f"(per-axis {nw.get('quality_agg_by_axis')})")
    elif nw.get("quality_agg_delta", 0) > 1e-6:
        print(f"    · holistic per-frame quality DRIFT {nw['quality_agg_delta']}/{nw['quality_agg_band']} band-frac/sys "
              f"(under the block band) -- watch {nw.get('quality_agg_worst_axes')} {nw.get('quality_agg_by_axis')}")
    if nw.get("ccdc_pucker_lost"):
        print(f"    ⛔ CCDC-PUCKER LOST on {nw['ccdc_pucker_lost']} system(s) -- the crystal's ring-pucker "
              f"(ligand/metallacycle) conformer is no longer realised: {nw['ccdc_pucker_lost_refs']}")
    if nw.get("ccdc_backbone_lost"):
        print(f"    ⛔ CCDC-BACKBONE LOST on {nw['ccdc_backbone_lost']} system(s) -- the crystal's acyclic "
              f"backbone rotamer is realised LESS (frac dropped): {nw['ccdc_backbone_lost_refs']}")
    if nw.get("stereo_config_lost"):
        print(f"    ⛔ STEREOCONFIG LOST on {nw['stereo_config_lost']} system(s) -- the crystal's absolute "
              f"stereoisomer (R/S + metal Λ/Δ) is no longer built. Completeness floor: {nw['stereo_config_lost_refs']}")
    if nw.get("battery_blind"):
        print(f"    ⛔ BATTERY BLIND on {nw['battery_blind']} system(s) -- the 31-detector battery CRASHED and "
              f"fell back to core realism, so their L3 score is not what it claims: {nw['battery_blind_refs']}")


def _print_eye(nw):
    # ═══ THE GUARD CHECKED THE ARMS AGAINST EACH OTHER, NEVER AGAINST TODAY (2026-08-29) ═══════
    #
    # `eye_mismatch` is TRUE when the two arms carry DIFFERENT stamps.  If both carry
    # the SAME one, but a stale stamp, it stays silent -- and the pair looks like a clean
    # measurement.  Measured over all 295 arm pairs of the campaign: 39 pass
    # `never_worse_ok` with today's gate, but only ONE SINGLE also carries today's
    # eye.  The other 38 are today's GATE on an old EYE -- exactly the
    # confusion of instrument and construction this file was built against.
    # Most extreme case: five `sigmaens*` pairs from 03 Aug (26 days), which with
    # `cap_gained=8` and `good_regressions=0` look like landing candidates.
    #
    # ⚠️ THIS IS A WARNING, NOT A GATE.  A stale stamp does not make the rows wrong, it
    #    makes them UNCOMPARABLE WITH TODAY.  Whoever wants to judge anyway should see it
    #    and decide -- not have to bypass a gate.  That is why this stands as ⚠ and not
    #    ⛔, and why `never_worse_ok` does not fall from it.
    # ⛔ AND THIS WARNING WAS IMMEDIATELY TAKEN BACK AGAIN -- IT COULD NOT WORK.
    #
    #    The first draft compared the stamps of the two arms against `eye_version()`,
    #    computed LIVE in the comparison process.  That is a comparison with a FICTION:
    #    besides the code under `weddell/`+`detectors/`, `eye_version()` also hashes EIGHT
    #    eye switches from the environment (`EYE_CN_TOL`, `DELFIN_EYE_NH_STEREO`,
    #    `..._LONE_PAIR`, `..._COVALENT_BONDS`, `..._UNIVERSAL_LOCAL_GEOM`,
    #    `..._ON_LOCAL_GEOM`, `..._THEORY_FOLD`, `..._ISOMER_VALID_FRAME`, ...).  A
    #    `--compare` runs in a bare shell in which NONE of them is set -- the "today's
    #    state" is then the stamp of an eye with all switches OFF, i.e. a configuration
    #    that not a single run ever used.
    #
    #    Measured on the project's own example: `RVMIRBV_on` carries `d818673f` and has,
    #    per its stamp file, eight switches set.  The live-computed "state" was
    #    `fe0fc303` -- although since 20:27:47 of the previous day NO `.py` under
    #    `weddell/` or `detectors/` was touched, `champion_best_hist.tsv` does not even
    #    exist at either hashed path, and `ccdc/clean_v2` is unchanged since 16 Jul.  The
    #    difference was solely the missing switch environment.
    #
    # 🔑 THE LESSON THAT STAYS: A STAMP DIFFERENCE IS NO PROOF OF AGE.  It conflates code
    #    state AND switch configuration.  Whoever wants to claim "stale eye" needs the
    #    DATE of the rows against the modification time of `weddell/`+`detectors/` -- not
    #    the hash.  A proper recency test would have to recompute `eye_version()` with the
    #    switches the run LOGGED in `eye_switches`; the file already carries them.
    #    That can be built, but not in one line, and a half-right guard is more harmful
    #    than none.
    # A skipped switch difference MUST be visible, precisely because it removes the
    # veto.  Without this line `eye_mismatch` falls to false and the report below stays
    # silent -- one would no longer see the run's loosening.
    _ign = nw.get("eyemm_ignored_keys") or []
    if _ign:
        print(f"    ⚖️ EYE-MISMATCH GUARD (LOOP_EYEMM_IGNORE_PARALLELISM=1): switch difference "
              f"SKIPPED on {_ign} -- pure parallelism, and both stamps report "
              f"eye_chunks_failed=0 and eye_systems_lost=0.  Eye revision and all other "
              f"switches are equal; any other difference would have kept blocking.")
    if not nw.get("eye_mismatch"):
        return
    _b, _c = nw.get("eye_version_base"), nw.get("eye_version_cand")
    if not _b or not _c:
        print(f"    ⛔ EYE VERSION UNKNOWN on one side (base={_b or 'missing'}, cand={_c or 'missing'}). "
              f"Rows read by an unknown instrument cannot be compared. Re-read both with "
              f"`loop.py --revalidate LABEL --label LABEL` (no rebuild).")
    else:
        print(f"    ⛔ EYE VERSION MISMATCH: the two rows were read with different instruments "
              f"({_b} vs {_c}). Half of any 'construction effect' would be the eye moving. "
              f"Re-read BOTH with `loop.py --revalidate LABEL --label LABEL` (no rebuild).")


def _print_axis(nw):
    """Make the axis under test IMPOSSIBLE to overlook: a silent confound is how a wrong verdict
    ('ring-pucker destroys capability') gets stated with confidence.  Prints what actually differed."""
    if nw.get("axis_confound") is None:
        print(f"    ⚠ AXIS: {nw.get('axis_note','')}"); return
    print(f"    AXIS under test: on±{nw['axis_on_diff']} off±{nw['axis_off_diff']}")
    # WHICH MECHANISM did that flag actually switch?  A flag name is not a mechanism, and
    # 2026-08-02 cost days on exactly that: DELFIN_FFREE_TRILAT_BOUNDS (assemble_complex:273)
    # was measured at 0/57 reach, and I filed the verdict against DELFIN_FFREE_TRILATERATE
    # (assemble_complex:883) -- a different flag, the ring-closure generalisation to any
    # denticity, which had never been tested at all.  Two similar names, one judgement, the
    # better lever written off.  Printing the read sites makes the confusion impossible to
    # repeat: the operator sees the file and line the verdict is actually about.
    for _f in [x.lstrip("+-") for x in (nw.get("axis_on_diff") or [])
               if isinstance(x, str) and x.lstrip("+-").startswith("DELFIN_")]:
        try:
            _hits = subprocess.run(["grep", "-rn", "--include=*.py", _f, str(ANCHOR/"delfin")],
                                   capture_output=True, text=True, timeout=20).stdout.splitlines()
            # ⚠️ THE FILTER WAS BLIND TO INDIRECTNESS (fixed 2026-08-18, twice).
            #
            # It originally demanded literally "os.environ" in the line.  DELFIN reads
            # switches through a dozen helper functions though, and for those it fell
            # through: SEVEN of the thirty champion flags reported "NOWHERE -- typo?"
            # although they are read (AROM_PLANARIZE, ARYL_RING_SIZE, CN6_OH_ADD,
            # D8_SQ_ADD, DET_CLASSIFY, ENUM_FEAS_PREFERRED, STEREOCENTER_ENUM), plus
            # MIRROR_ENUM.
            #
            # ⚠️ THE FIRST FIX WAS ITSELF AN ENUMERATION -- and missed _env_bool
            # (_rotamer_diversity.py:106).  With that, the probe again reported "NOWHERE"
            # for a switch whose firing census had counted 283 hits on 149 systems.
            # Twice the same error class: a list of names is never complete, because every
            # new helper function breaks it again.
            #
            # THE ROBUST RULE does not ask WHICH function reads, but whether the name
            # stands as an ARGUMENT at all: a read site always writes it in quotation
            # marks -- _env_bool("DELFIN_X"), os.environ.get("DELFIN_X") -- while a
            # docstring or comment mention carries it naked or in backticks.  That holds
            # for every future helper function with.
            _sites = [h.split(":", 2)[0].split("/delfin/")[-1] + ":" + h.split(":", 2)[1]
                      for h in _hits
                      if ('"%s"' % _f) in h or ("'%s'" % _f) in h]
            print(f"      {_f} is read at: {', '.join(_sites) if _sites else 'NOWHERE -- typo?'}")
        except Exception:
            pass
    if nw["axis_confound"]:
        print(f"    ⛔ AXIS CONFOUND ({nw['axis_note']}) -> verdict NOT attributable, never_worse_ok forced False")


# ═══ THE LANDING GATE'S FORBIDDEN TERMS -- ONE SOURCE (2026-09-02) ═══════════════════
# Wording UNCHANGED, moved here from `main()`; the whole reasoning stands there, where
# the decision is made (`_LG_FORBID = _LG_FORBID_TERMS`).  Only the names stand here,
# because the reach probe needs them about 700 lines earlier and a second copy inevitably
# drifts apart.  ⚠ Whoever extends a term extends it HERE -- and the landing gate sees it
# in the same breath.
_LG_FORBID_TERMS = ("capability_lost", "isomers_lost", "ccdc_isomer_lost", "ccdc_backbone_lost",
                    "ccdc_pucker_lost", "ccdc_arrangement_lost", "ccdc_biaryl_lost",
                    "ccdc_pyramid_lost", "tier2_regressed", "smiles_ccdc_regressed",
                    "torn_ligand_regressed", "root_defects_increased")
_LG_FORBID_LOSS_TERMS = ("build_lost", "poly_lost", "poly_type_lost", "poly_cshm_regressed",
                         "poly_became_unassessable",
                         "broken_regressed", "hard_frames_regressed", "n_good_regressions",
                         "ccdc_backbone_stereo_lost", "stereo_config_lost",
                         "ccdc_linkage_lost", "ccdc_atropisomer_lost",
                         "sp2_donor_oop_regressed", "pyramid_frame_regressed",
                         "hapto_modes_lost", "bridge_iso_lost",
                         "ccdc_hapto_mode_lost", "ccdc_bridge_config_lost",
                         "realism_regressed", "realism_lost", "realism_pillar_failed",
                         "battery_blind", "axis_confound", "eye_mismatch")
# The seven axes with a measured GAIN SIDE.  Wording unchanged, lifted from `main()`
# here; the fire rule above reads them directly (`lg_feuert`).
_LG_NETTO_TERMS = {"capability_lost":      "capability_gained",
                   "ccdc_isomer_lost":     "ccdc_isomer_gained",
                   "ccdc_pucker_lost":     "ccdc_pucker_gained",
                   "ccdc_backbone_lost":   "ccdc_backbone_gained",
                   "ccdc_arrangement_lost": "ccdc_arrangement_gained",
                   "ccdc_pyramid_lost":    "ccdc_pyramid_gained",
                   "stereo_config_lost":   "stereo_config_gained"}
# The six axes of the HISTORIC FLOOR.  Wording unchanged, moved here from `main()`
# (2026-09-05), for the same reason as `lg_feuert`: whoever recomputes the gate over
# existing verdicts must be able to READ the list and is not allowed to copy it.
_LG_HIST_FORBID_TERMS = ("capability_lost", "build_lost", "ccdc_isomer_lost", "isomers_lost",
                         "poly_lost", "poly_type_lost")


def lg_boden_erlass(per_ref, floor_min):
    """D2: which historic floors may NOT block because of too small an intersection?

    A floor with `n_intersection < floor_min` says "no verdict possible", not "worse".
    Until 2026-09-07 the landing gate treated both the same and let a run fail on missing
    evidence instead of measured damage.

    ⛔ THE SECOND HALF IS THE IMPORTANT ONE.  The waiver holds ONLY if at least one OTHER
       floor was measured, large enough (`n_intersection >= floor_min`) AND without its
       own blocking term.  Without it the rule would be gameable: a run whose affected
       set misses every reference would have no floor at all and would look better than
       one that was checked.  With it, a real, large, passed floor must always exist.

    Default since 2026-09-07 ON -- user decision D2, measured and pre-registered (#376:
    control OFF = 1 landing, ON = 2; only 3 of 692 verdicts touched at all; self-test
    without deviation; no landing disappears).  `LOOP_GATE_INSUFFICIENT_FLOOR_OK=0`
    switches back to the old behaviour.  `historic_unmeasurable`
    (reference not read at all) is NOT touched and keeps blocking.

    The rule stands ONLY here; `regate.py` calls the same function -- two readers would
    be two truths.

    Returns: the set of reference names whose `insufficient` is waived.
    """
    if os.environ.get("LOOP_GATE_INSUFFICIENT_FLOOR_OK", "1") != "1":
        return set()
    eintraege = list(per_ref or [])
    traegt = [e for e in eintraege
              if e.get("measured")
              and int(e.get("n_intersection") or 0) >= floor_min
              and not (e.get("blocked_by") or [])]
    if not traegt:
        return set()
    _erl = {e.get("ref") for e in eintraege
            if e.get("measured") and int(e.get("n_intersection") or 0) < floor_min}
    # ── D2b (07.09.2026): the same for the EMPTY intersection ────────────────────
    #    A floor whose rows file exists but does not intersect the run at all,
    #    says "no verdict possible" even more clearly than one with n < floor_min: it
    #    says so with n = 0.  Its own switch, since the 07.09.2026 default of ON (measured, #379:
    #    9 verdicts carry the term, all with a reference present, exactly ONE lands
    #    because of it); `LOOP_GATE_EMPTY_FLOOR_OK=0` switches back.  The SAME guard as D2.
    #    If the rows file is missing, it stays a blocking term -- then the reference was never
    #    read, and that is not a statement about the run but about us.
    if os.environ.get("LOOP_GATE_EMPTY_FLOOR_OK", "1") == "1":
        _erl |= {e.get("ref") for e in eintraege
                 if not e.get("measured") and e.get("rows_vorhanden")}
    return _erl


def lg_feuert(nw, k):
    """Does term `k` block at this measurement?  THE ONE firing rule of the landing gate.

    ⚠️ TMC073399 TO MODULE LEVEL (05.09.2026), unchanged.  It stood as
    the nested `_feuert` in the verdict path and was thus from outside
    unreachable -- anyone who wanted to recompute the gate over EXISTING rows
    (`harness/regate.py`) would have had to REBUILD it.  That is exactly the
    second truth this project has already failed on several times:
    `metric_inter_ligand_clash` against `find_inter_ligand_clash` (0.65 vs
    0.70), two own multi-frame readers, six covalent radii for iron.

    The body is character for character the old one; the nested `_feuert`
    now calls here.  Behaviour-identical by construction.
    """
    _v = nw.get(k) or 0
    if not _v:
        return False
    _gk = _LG_NETTO_TERMS.get(k)
    if _gk is None:
        return True                      # no measured gain side -> absolute
    _g = nw.get(_gk)
    if _g is None:
        return True                      # gain counter MISSING (old run) -> absolute,
                                         # never an acquittal out of ignorance
    return _v > _g

# ⛔ WHAT THE PROBE MUST NOT READ OUT -- measured, not assumed (02.09.2026).
#    Two classes, and the first almost finished off the project's best
#    candidate:
#    (a) NETTO AXES (`_LG_NETTO_TERMS`).  They do not block at the first loss,
#        but only once the loss exceeds the GAIN.  The ratio tips
#        systematically in the wrong direction on 24 systems.  PROOF from
#        `verdict_unioniso10k.json`: full shows there capability_lost=3 against
#        capability_gained=204, i.e. 3 <= 204 -> the term does NOT fire.  On 24
#        systems one would typically see 1 against 0, i.e. 1 <= 0 -> it FIRES.  A
#        reader without this exception would have reported `unioniso10k` as hopeless.
#    (b) TIME-LIMIT AXES.  `build_lost` is, in 70 of 70 cases, the time limit
#        (25.08.) and `battery_blind` hangs on the same thread; both measure
#        MACHINE LOAD.  24 systems run under a completely different load than 6000.
_PROBE_LAST_TERME = ("build_lost", "battery_blind")


def _probe_absolute_terme():
    """The blocking terms a 24-system probe can read out reliably at all.

    Derived from THE SAME source as the landing gate -- no second wording.
    Whoever adds a term to the gate automatically has it here too."""
    return tuple(k for k in (_LG_FORBID_TERMS + _LG_FORBID_LOSS_TERMS)
                 if k not in _LG_NETTO_TERMS and k not in _PROBE_LAST_TERME)


def _probe_gate_report(off_lbl, on_lbl, probe_off, probe_on, n_probe):
    """BLOCKING-TERM READER ON THE RANGE PROBE (LOOP_PROBE_GATE_REPORT=1, default 0).

    PURELY ADDITIVE.  This function prints and otherwise writes nothing: it touches neither
    `never_worse_ok` nor the verdict nor the question of whether the run continues.  It
    catches every exception itself -- a broken report must never stop a run,
    the same rule as for the probe above.

    ⚠️ THE DIRECTION, AND IT IS THE REVERSE OF WHAT ONE EXPECTS.
       Measured backwards over 95 runs with a probe archive and a finished verdict:
           Precision     274/274 = 100.0 %   no term that fired on 24 stayed silent in full
           Hit rate       3/264 =   1.1 %   on the 19 landing-large runs
       ⇒ AN ALERT IS PROOF, SILENCE IS NONE.  Not the other way round.
       And the 100 % are structural, not luck: every per-system term compares
       only `B[rc]` against `C[rc]`, and `severe` is a constant
       default parameter (`per_system_never_worse(base, cand, severe=5.0)`).  Which
       subset a system belongs to cannot change the content of its row.

    ⚠️ THE EYE VERDICT OF THE 24 DOES NOT EXIST ON ITS OWN.  The probe archives contain
       only `.xyz`; `rows_probe_*` exists nowhere else.  So this
       reader runs the eye ITSELF over both probe archives -- that is the price
       of the mechanism and the reason it stands behind a switch.

    ⚠️ Terms from THE SAME source as the landing gate (`_probe_absolute_terme`), never
       from an own list."""
    _plo, _pln = f"probe_{off_lbl}", f"probe_{on_lbl}"
    try:
        print(f"[loop][ab] BLOCKING-TERM READER on the same {n_probe} probe systems "
              f"(LOOP_PROBE_GATE_REPORT=1) -- the eye runs over both "
              f"probe archives for it, otherwise there is no verdict on this size ...")
        eye_validate(probe_off, _plo)
        eye_validate(probe_on, _pln)
        _pnw = per_system_never_worse(_plo, _pln)
        if not _pnw:
            print("[loop][ab]    (no rows from the probe -- no reader possible)")
            return
        _terme = _probe_absolute_terme()
        _feuernd = []
        for _k in _terme:
            _v = _pnw.get(_k)
            if isinstance(_v, bool):
                _n = 1 if _v else 0
            elif isinstance(_v, int):
                _n = _v
            elif isinstance(_v, (list, tuple, set, dict)):
                _n = len(_v)
            else:
                continue
            if _n > 0:
                _feuernd.append((_k, _n, (_pnw.get(_k + "_refs") or [])[:6]))
        if _feuernd:
            print(f"[loop][ab]    ⛔ {len(_feuernd)} blocking term(s) fire ALREADY ON "
                  f"{n_probe} SYSTEMS:")
            for _k, _n, _r in _feuernd:
                print(f"[loop][ab]       {_k} = {_n}  {_r}")
            print(f"[loop][ab]    ⇒ THAT IS ROBUST: backwards over 95 runs the "
                  f"precision was 274/274 = 100 %.  No term that fired on the probe "
                  f"stayed silent in the full build.  Look at these terms BEFORE the full build.")
        else:
            print(f"[loop][ab]    no read-out blocking term fires on these "
                  f"{n_probe} systems.")
        # The classification is ALWAYS there, even next to a firing list -- otherwise
        # a short list reads as "and nothing else", and that would be exactly the
        # confusion the number below was measured against.
        print(f"[loop][ab]    ⚠ A REPORTED TERM IS PROOF, SILENCE IS "
              f"NONE.  The hit rate of this probe is 3/264 = 1.1 % -- out of "
              f"a hundred terms that block in the full build it shows one.  An empty "
              f"list says NOTHING about the landing ability.")
        print(f"[loop][ab]    ⚠ DELIBERATELY NOT READ OUT: the seven net axes "
              f"({', '.join(sorted(_LG_NETTO_TERMS))}) -- their loss/gain ratio "
              f"tips on {n_probe} systems in the wrong direction (unioniso10k: full "
              f"3 <= 204 does NOT block, on the probe one would see 1 <= 0 and it blocked) -- "
              f"and {', '.join(_PROBE_LAST_TERME)}, which hang on the time limit and thus on "
              f"machine load.")
    except Exception as _ge:
        print(f"[loop][ab]    (blocking-term reader not possible: "
              f"{type(_ge).__name__}: {_ge} -- purely additive, the run continues)")


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--pool"); ap.add_argument("--label")
    # --compare BASE CAND: re-run the CAPABILITY never-worse verdict on two ALREADY-BUILT labels
    # (reads results/rows_<label>.json).  Builds nothing, costs no heavy job.  Every extra question
    # about an existing pair of runs ("does the root fix recover what the feature destroys?") is
    # answerable without re-measuring -- so the loop is never tempted into an ad-hoc script.
    ap.add_argument("--compare", nargs=2, metavar=("BASE", "CAND"), default=None)
    # --revalidate SRC --label DST: re-run THE EYE over an already-built archive and write rows_DST.
    # An eye change must never force a rebuild: the manifold is the product, the rows are a reading of
    # it.  This makes an eye A/B (e.g. EYE_CN_TOL=1 vs 0) cost seconds instead of a full pool build.
    ap.add_argument("--reality-report", dest="reality_report", default="", metavar="LABEL",
                    help="ABSOLUTE reading of an existing run: rows_<LABEL>.json against the "
                         "clean-CCDC firing floor.  Reads only; builds nothing.")
    ap.add_argument("--revalidate", default="", metavar="SRC_LABEL")
    # --det-only SRC: byte-determinism over an EXISTING archive (one replica build, no re-measure)
    ap.add_argument("--det-only", default="", metavar="SRC_LABEL")
    ap.add_argument("--config", default="champion")
    # ON-axis default = main's true completeness maximisers (default-OFF flags that EXPAND the
    # manifold: full Burnside/Polya isomers + deep enum + rotamer/conformer/ring diversity).
    # OFF = shipped main (ALL_POLYHEDRA already on).  So OFF/ON = "does max completeness build
    # MORE valid isomers/conformers without regressing topology?" (never-worse, completeness sacred).
    # ROOT FIX (2026-07-09): --on used to carry these five flags as an IMPLICIT default, so FORGETTING
    # --on silently changed the construction axis and confounded the A/B (see the retracted ring-pucker
    # verdict).  An axis guard that DETECTS the confound is a symptom pass; the ROOT is the silent
    # default.  --on is now REQUIRED and explicit: `--on ''` for none, `--on completeness` for the
    # named preset below.  The doctrine's question is preserved as a NAME, not as a trap.
    ap.add_argument("--on", default=None,
                    help="REQUIRED. '' = none | 'completeness' = main's completeness maximisers | FLAG,FLAG")
    ap.add_argument("--off", default="")
    ap.add_argument("--ab", action="store_true",
                    help="AFFECTED-FOCUSED A/B: build baseline(off)+candidate(on), BYTE-partition, and run "
                         "the EYE ONLY on non-byte-identical systems (a byte-identical system has delta 0 -> "
                         "it can move no floor, so the verdict is identical at a fraction of the cost). The "
                         "byte-identical set is the reach/no-collateral proof. Enrich affected via a class: pool.")
    ap.add_argument("--ablate", default="",
                    help="ABLATION (user 2026-07-21): test REMOVING champion FLAG[,FLAG]. Baseline = FULL "
                         "champion, candidate = champion MINUS FLAG; same eye/never-worse gate as --ab but "
                         "in reverse. removal_never_worse=True -> the flag is REDUNDANT/net-neutral-or-better "
                         "-> de-bloat candidate. never-worse is 'better IN SUM', not 'only additive'.")
    ap.add_argument("--activate-sweep", dest="activate_sweep", default="", metavar="FILE",
                    help="ACTIVATION sweep (2026-08-01): one file of DARK flags, one per line; "
                         "baseline = full champion built ONCE and reused, candidate = champion "
                         "PLUS one flag.  The mirror of --ablate-sweep.  WHY IT IS NOT the same "
                         "as switching them all on: the user's record is that these flags were "
                         "not forgotten, they were DEACTIVATED after the eye was sharpened -- "
                         "they had scored well against a weaker Weddell (Goodhart), and all of "
                         "them together measured WORSE.  So an all-on run repeats a known "
                         "failure; the open question is which INDIVIDUAL ones survive the "
                         "sharper eye, on a metric that did not exist then: isomer coverage "
                         "against Polya.")
    ap.add_argument("--ablate-sweep", dest="ablate_sweep", action="store_true",
                    help="run --ablate for EVERY champion flag (baseline built once, reused) -> which flags "
                         "no longer earn their place. Confirm each REMOVE? on >=100 of its class before deleting.")
    ap.add_argument("--build-only", dest="build_only", action="store_true",
                    help="ONLY build, no eye, no verdict -- the carrier of the fire trace "
                         "(LOOP_FIRE_TRACE). See harness/fire_census.py.")
    ap.add_argument("--nsystems", type=int, default=0,
                    help="build only the first N systems of the pool (a deterministic head). "
                         "NOT --nmax, that is the per-system isomer cap.")
    ap.add_argument("--baseline", default=""); ap.add_argument("--nmax", type=int, default=0)
    # ---- ROUND-TRIP RECOMPUTE (30.08.2026) --------------------------------------------
    # 117 of 254 builds have no (or only one) `rt_<label>.json` and therefore
    # can never reach `never_worse_ok` -- the term stands at `:3428`.  The measurement
    # is not lost: it hangs on the `_chg` archive, and that is there in every checked case.
    ap.add_argument("--roundtrip-only", dest="roundtrip_only", default="", metavar="LABEL",
                    help="recomputes ONLY the round-trip over archive_<LABEL>_chg and writes "
                         "rt_<LABEL>.json.  Builds nothing, re-measures nothing, changes no gate. "
                         "Aborts if the target file already exists.")
    ap.add_argument("--rt-label", dest="rt_label", default="", metavar="NAME",
                    help="writes the recomputed round-trip under NAME instead of under LABEL -- "
                         "for the SELF-TEST against an existing file, without touching it.")
    ap.add_argument("--rt-nmax", dest="rt_nmax", type=int, default=200,
                    help="Sample size of the round-trip (default 200, as in the build path).")
    ap.add_argument("--resume-build", dest="resume_build", action="store_true",
                    help="--ab: RESUME a PARTIALLY built run. Keeps archive_<label>_{off,on} "
                         "and rebuilds only the systems MISSING from the pool (--reuse-build is "
                         "all-or-nothing and cannot do that).  Code identity applies just the same: "
                         "filling an archive of yesterday with systems of today mixes two "
                         "builders into ONE arm.  LOOP_RESUME_DRYRUN=1 prints only the plan.")
    # ── READ THE BUILDER SIGNATURE WITHOUT BUILDING ANYTHING (05.09.2026) ──────────────
    # `--reuse-build` rejects an archive when `_code_sig()` differs from the signature in
    # `axis_<label>.json`  -- correct, but until now the decision fell
    # only IN THE MIDDLE of the run, after the reach probe.  Anyone who wants to know whether an
    # expensive archive is still reusable should be able to ask BEFORE.
    ap.add_argument("--code-sig", action="store_true",
                    help="Only print the sha256 of the builder under DELFIN_SRC and exit. "
                         "Compare against axis_<label>.json[code_sig]: equal = --reuse-build "
                         "accepts the archive, different = rebuild.")
    ap.add_argument("--reuse-build", action="store_true",
                    help="--ab: RESUME an interrupted gate. Skip rmtree+rebuild when archive_<label>_{off,on} "
                         "already exist and hold manifolds; reuse them and re-run only the eye + never-worse "
                         "(now parallel by default). Assumes the SAME command -- the existing archive must have "
                         "been built with these same --on/--off flags (the axis json records them).")
    ap.add_argument("--no-quick", action="store_true", help="(kept for compat; the quick baseline is now OFF by default)")
    ap.add_argument("--quick-baseline", action="store_true",
                    help="also build a quick(UFF) pool for the INFORMATIONAL RMSD column (a whole extra build)")
    ap.add_argument("--no-detectors", action="store_true")
    ap.add_argument("--no-roundtrip", action="store_true",
                    help="skip the slow xyz2mol round-trip pillar (holds the lock long after the "
                         "eye rows are done); for EXPLORATORY A/Bs only -- the full landing gate "
                         "must run WITH it (roundtrip_lost is a never-worse axis)")
    ap.add_argument("--no-mogul", action="store_true",
                    help="disable the CCDC-Mogul geometry-realism axis (default: ON — the eye sees "
                         "everything; universal resolver via ccdc_tools/ccdc_env, graceful if no CSD)")
    # Determinism is a CORE PRODUCT PROMISE (byte-identical manifold), so it is checked on EVERY run.
    # It was opt-in (`--det`) and therefore ran in 1 of 51 verdicts -- a promise nobody was measuring.
    ap.add_argument("--det", action="store_true", help="(kept for compat; determinism is now always on)")
    ap.add_argument("--det-n", type=int, default=32,
                    help="determinism subsample size (0 = whole pool; use 0 for the 50k/ship gate)")
    ap.add_argument("--no-det", action="store_true",
                    help="skip the determinism gate -> the run can NEVER license a landing")
    ap.add_argument("--debug", default="", help="OBSERVABILITY: refcode (or 'all') whose build-subprocess "
                    "stderr -> results/debug_<rid>.log + DELFIN_TRACE_SEATING=1 (env-gated construction trace)")
    a=ap.parse_args()
    # 01.10.2026 AXIS GUARD (occasion: armgraph_mini).  The queue line carried two switches with
    # SPACES instead of a comma; the loop read them as ONE name, reported only "is read at: NOWHERE --
    # typo?" and built the on-arm without switches -- 39/40 byte-identical, a null test as verdict.
    # A switch name is a single token [A-Z0-9_]+; anything else is a typo and
    # aborts HERE, before an arm is built (a warning was not enough: it was overlooked).
    import re as _re_axis
    _bad_axis = [t for t in ((a.on or "") + "," + (a.off or "")).split(",")
                 if t and t.lower() != "completeness" and not _re_axis.fullmatch(r"[A-Z0-9_]+", t)]
    if _bad_axis:
        sys.exit("AXIS GUARD: invalid switch names %r -- switches comma-separated, no spaces" % _bad_axis)
    if getattr(a, "code_sig", False):
        print(_code_sig())
        return 0
    RESULTS.mkdir(exist_ok=True)
    # ===== THE RUN WRITES ITS OWN RUN LOG, NOT ITS STARTER =====
    # Until 2026-08-11 callers attached `> results/<label>.log` themselves.  Exactly
    # that broke on the night of the 11th: a guard script started
    # unioniso10k per `exec bash EYE/capped.sh ...` and itself ran to /dev/null, so
    # the 18-hour run inherited /dev/null.  Lost were the reach probe, the
    # build-time summary and every warning (e.g. UNDECLARED AXIS) -- the verdict JSON
    # and the build_*/buildtime_* artifacts survived, so the verdict was never in danger,
    # but the diagnosis was gone and had to be reconstructed from the archives.
    #
    # A promise to think of the redirection in future has been broken three times here.
    # So it now stands in code (feedback_enforce_in_code_not_memory): the run mirrors its
    # own output to results/<label>.log, however it was started.  APPENDED,
    # never overwritten (never delete), and a failure to open must not cost the run
    # anything -- then it simply keeps running without a mirror.
    if getattr(a, "label", ""):
        try:
            _logf = open(RESULTS / f"{a.label}.log", "a", buffering=1)

            class _Tee:
                def __init__(self, *streams): self._s = streams
                def write(self, d):
                    for s in self._s:
                        try: s.write(d)
                        except Exception: pass
                    return len(d)
                def flush(self):
                    for s in self._s:
                        try: s.flush()
                        except Exception: pass
                def isatty(self): return False

            sys.stdout = _Tee(sys.stdout, _logf)
            sys.stderr = _Tee(sys.stderr, _logf)
        except Exception:
            pass
    if a.reality_report:
        _rp = RESULTS/f"rows_{a.reality_report}.json"
        if not _rp.exists():
            print(f"[loop] --reality-report: {_rp} not found"); return 2
        return 0 if _reality_report(_rp, a.reality_report) else 2
    if a.roundtrip_only:
        # ═══ CATCH UP ON THE ROUND-TRIP THE RUN NEVER WROTE (30.08.2026) ═══════
        #
        # OCCASION, measured over all 254 labels with verdict AND archive:
        #     137 have both rt files · 6 only one · 111 NONE
        #     => 117 (46 %) can never reach `never_worse_ok` by construction,
        #        because the last term of the conjunction (`:3428`) reads `bool(_rt["base"] and
        #        _rt["cand"])`.  Among them SEVEN above the 5000 landing floor:
        #        gk10kb 9599 · atrop10k 9550 · erdbeben10k 7105 · sp3veto6k 5776 ·
        #        aromrad6k 5765 · picop6k 5744 · dplane6k 5643.
        #
        # WHY IT IS MISSING: `roundtrip()` has two call sites (`:4852`, `:5433`), both
        # at the END of the build path.  A run that dies earlier (time limit, abort, OOM)
        # has archive, rows and verdict -- but no round-trip.  The verdict looks
        # complete; nothing says "this run cannot land".
        #
        # ⚠️ THIS IS NO GATE LOOSENING.  The term stays character for character.
        #    What is caught up is the MEASUREMENT, not the permission -- word-for-word the logic of the
        #    repair of 29.08., which read the right file instead of removing the term.
        #    The round-trip hangs exclusively on the ARCHIVE (`roundtrip(archive, ...)`),
        #    not on the eye, so over an existing `_chg` archive it is exactly
        #    the same size as at build time.
        #
        # ⛔ NOTHING IS OVERWRITTEN.  If `rt_<label>.json` already exists, the mode
        #    aborts.  A recomputed file replacing a real measurement
        #    would be exactly the artifact the comment at `_load_build_status`
        #    warns about.  For the self-test there is `--rt-label`, which writes under a DIFFERENT
        #    name and thus makes it comparable, without touching the original.
        _lbl = a.roundtrip_only
        _arch = RESULTS/f"archive_{_lbl}_chg"
        if not _arch.is_dir():
            print(f"[loop] ⛔ --roundtrip-only: {_arch} missing -- without the _chg archive the "
                  f"round-trip cannot be recomputed."); return 2
        _n_chg = len(list(_arch.iterdir()))
        _out = a.rt_label or _lbl
        _dst = RESULTS/f"rt_{_out}.json"
        if _dst.exists():
            print(f"[loop] ⛔ --roundtrip-only: {_dst} exists ALREADY and is not "
                  f"overwritten.  For a self-test --rt-label <other-name>."); return 2
        print(f"[loop] ROUND-TRIP RECOMPUTE: archive={_arch.name} ({_n_chg} systems), "
              f"sample nmax={a.rt_nmax}, target={_dst.name}")
        roundtrip(_arch, _out, a.rt_nmax, a.pool)
        if not _dst.exists():
            print(f"[loop] ⛔ {_dst.name} was NOT written -- the round-trip "
                  f"failed, not caught up."); return 2
        try:
            _d = json.loads(_dst.read_text())
            _ok = sum(1 for v in _d.values() if isinstance(v, dict) and v.get("rt_ok"))
            print(f"[loop] ✅ {_dst.name}: {len(_d)} systems, of which rt_ok {_ok} "
                  f"({100.0*_ok/max(1,len(_d)):.1f} %)")
        except Exception as _e:
            print(f"[loop] ⚠ {_dst.name} written, but not readable: {_e}"); return 2
        return 0
    if a.compare:
        b, c = a.compare
        # ===== FIRST THE QUESTION OF WHETHER THE TWO ARMS ARE EVEN COMPARABLY MEASURED ==
        # Derivation of the threshold: see _arm_row_skew.  A verdict from two unequally
        # measured arms is not a mild verdict, it is a WRONG one -- `build_lost` is
        # hard, and dead eye chunks look exactly like build failures there.  So better no
        # verdict at all than an invented one.
        _skew = _arm_row_skew(b, c)

        def _skew_who():
            """Who is missing where, and what their BUILD STATUS says -- the line that moves the reader forward."""
            for _t, _lb in (("base", b), ("cand", c)):
                if not _skew.get(f"only_in_{_t}_n"):
                    continue
                _uo = _skew.get(f"only_in_{_t}_built_ok_but_unscored")
                # ⚠ `if _uo` would be wrong: 0 is the MOST IMPORTANT value of this row -- it
                # clears the instrument and attributes the loss to the construction.
                # Exactly the confusion of "not present" with "null" let the fire census
                # invent findings on 14.08.
                if _uo is None:
                    _tail = "  (kein Baustatus vorhanden -- Ursache offen)"
                elif _uo:
                    _tail = (f", davon {_uo} laut Baustatus OK GEBAUT und trotzdem ohne Zeile "
                             f"-> UNGEWERTET, nicht bauverloren: "
                             f"{_skew.get(f'only_in_{_t}_built_ok_refs')}")
                else:
                    _tail = ("  -- KEINES davon war laut Baustatus 'ok': der Verlust ist "
                               "Konstruktion (Zeitlimit/Fehler), nicht Instrument")
                print(f"[loop]    only in '{_lb}': {_skew[f'only_in_{_t}_n']} systems{_tail}")

        if _skew and not _skew["ok"]:
            _allow = os.environ.get("LOOP_COMPARE_ALLOW_SKEW", "0") == "1"
            if _skew["empty_arm"]:
                print(f"[loop] ⛔ --compare REFUSES: "
                      + ("BOTH arms have" if _skew["both_empty"] else "one arm has")
                      + f" NULL gatable rows ('{b}' {_skew['n_gated_base']} of "
                        f"{_skew['n_rows_base']}, '{c}' {_skew['n_gated_cand']} of "
                        f"{_skew['n_rows_cand']}).  The file is there, nothing was measured -- "
                        f"the pattern of a --revalidate whose eye chunks died "
                        f"(measured 26.08.: 267 hits of `eye chunk N FAILED` in 16 logs, "
                        f"on the --ab path ZERO).  Re-read first (--revalidate SRC --label "
                        f"DST), then compare.")
            elif _skew["chunk_loss"]:
                print(f"[loop] ⛔ --compare REFUSES: EYE CHUNKS HAVE DIED.  "
                      f"'{b}' {_skew['chunks_failed_base']} lost chunks, "
                      f"'{c}' {_skew['chunks_failed_cand']} (None = run older than the "
                      f"27.08., number unknown -- the suspect does NOT).")
                print(f"[loop]    The rows of the affected systems were never written.  "
                      f"A verdict on this lets `build_lost` (HARD forbid term) fire on "
                      f"systems that built and were only not scored.")
                print(f"[loop]    ⚠ THIS CASE IS INVISIBLE TO THE SKEW: if the SAME chunks die in "
                      f"BOTH arms, the skew is exactly ZERO.  "
                      f"Symmetric loss is more invisible than asymmetric, not "
                      f"more harmless.")
                print(f"[loop]    -> re-read the affected arm (--revalidate SRC --label "
                      f"DST), if necessary with EYE_TIMEOUT_FACTOR.  Details: "
                      f"results/chunkstat_rows_<label>.json")
                # ➕ WHICH chunks, and the same ones in both arms? (28.08.)
                # The gate stays unchanged -- these lines decide nothing,
                # they only tell the reader WHICH of the two cases they are looking at.
                # For the ring pair I had to assemble that by hand from two side
                # files; three times by hand means it belongs in the code.
                # ⚠️ `lost_by_chunk` only exists from 28.08.; older runs do not carry it
                #    -- if it is missing, NOTHING is claimed.
                try:
                    _lbc = {}
                    for _tag, _lbl in (("base", b), ("cand", c)):
                        _sp = RESULTS / f"chunkstat_rows_{_lbl}.json"
                        _lbc[_tag] = (json.load(open(_sp)) if _sp.exists() else {})
                    _fb = set(_lbc["base"].get("failed_chunks") or [])
                    _fc = set(_lbc["cand"].get("failed_chunks") or [])
                    if _fb or _fc:
                        _gleich = _fb == _fc and bool(_fb)
                        print(f"[loop]    Dead chunks: '{b}' {sorted(_fb)} · "
                              f"'{c}' {sorted(_fc)} -> "
                              + ("THE SAME (population symmetrically truncated -- "
                                 "invisible to the skew, NOT harmless)"
                                 if _gleich else
                                 "DIFFERENT (population ASYMMETRICALLY truncated -- "
                                 "`build_lost` fires on bare measurement gaps)"))
                        _tr = [_l for _t, _l in (("base", b), ("cand", c))
                               if _lbc[_t].get("systems_lost_truncated")]
                        if _tr:
                            print(f"[loop]    ⚠ Name list TRUNCATED in {_tr} -- not enough for a "
                                  f"targeted follow-up.")
                except Exception:
                    pass
            else:
                print(f"[loop] ⛔ --compare REFUSES: the arms are UNEQUALLY MEASURED.  "
                      f"'{b}' {_skew['n_gated_base']} gatable rows against '{c}' "
                      f"{_skew['n_gated_cand']} -- difference {_skew['diff']} "
                      f"({100.0*_skew['skew']:.1f} %, bar {100.0*_skew['max_skew']:.0f} % "
                      f"AND at least {_skew['min_diff']} rows; scope "
                      + ("same run" if _skew["same_run_arms"] else "same pool") + ").")
                _skew_who()
                print(f"[loop]    A verdict on this would let `build_lost` (HARD forbid term) "
                      f"fire on systems that may have built and were only "
                      f"not scored.  Measured 26.08.: --ab loses zero chunks, "
                      f"--revalidate 267 in 16 logs.")
                print(f"[loop]    -> re-read the weaker arm (--revalidate SRC --label "
                      f"DST) and only then --compare.  If the skew is provably real "
                      f"build loss: LOOP_COMPARE_ALLOW_SKEW=1 (or "
                      f"LOOP_COMPARE_MAX_ARM_SKEW=<number>) -- deliberately, not silently.")
            if not _allow:
                # ⚠ `return 2` alone does not refuse VISIBLY: main() is called as main()
                # its return value never lands in an exit code (end of file),
                # so every caller would see a 0.  A refusal the caller cannot
                # distinguish from success is none.  So here explicitly --
                # and ONLY here; the other `return 2` stay untouched.
                sys.exit(2)
            print(f"[loop] ⚠ LOOP_COMPARE_ALLOW_SKEW=1 -- refusal OVERRULED.  Every "
                  f"build_lost in this verdict stands under this reservation.")
        elif _skew and _skew["skewed"]:
            # Skewed, but the two identifiers are NOT the two arms of one run and
            # also do not name the same pool.  That is the regular case of the
            # floor follow-up (a small historic reference against a large run) -- no
            # reason to refuse, but a reason NOT to read `build_lost` here as
            # construction damage.
            print(f"[loop] ⚠ UNEQUAL SIZE (no abort): '{b}' {_skew['n_gated_base']} "
                  f"gatable rows against '{c}' {_skew['n_gated_cand']} "
                  f"({100.0*_skew['skew']:.1f} %).  The two are neither the two arms of a "
                  f"run nor built on the same pool "
                  f"(pool: {_skew['pool_base']} vs {_skew['pool_cand']}) -- the difference "
                  f"is SCOPE, not measurement.  Read `build_lost` here as "
                  f"`build_out_of_scope`.")
        nw = per_system_never_worse(b, c)
        if not nw:
            print(f"[loop] --compare: need results/rows_{b}.json and results/rows_{c}.json"); return 2
        if _skew:
            nw["arm_row_skew"] = _skew
        print(f"[loop] CAPABILITY NEVER-WORSE '{b}' -> '{c}': "
              f"n={nw['n_intersection']} valid {nw['off_n_valid']}->{nw['on_n_valid']} "
              f"cap_LOST={nw['capability_lost']} cap_gained={nw['capability_gained']} | "
              f"good_regressions={nw['n_good_regressions']} "
              f"severe={nw['n_severe_regression']}(cosmetic {nw['n_severe_cosmetic']}) "
              f"mean_delta={nw['mean_delta']} -> never_worse_ok={nw['never_worse_ok']} "
                  f"(topology_floor={nw['topology_floor_ok']})")
        if nw["capability_lost_refs"]:   print("    CAPABILITY LOST   :", nw["capability_lost_refs"])
        if nw["capability_gained_refs"]: print("    CAPABILITY GAINED :", nw["capability_gained_refs"])
        # `n_good_regressions` blocks 45 of 85 verdicts and until 25.08 was the ONLY
        # large term without a name list -- in the verdict as in the print.  Without this line
        # the number would stand in the verdict and stay invisible in the diagnostic path (--compare),
        # precisely where one needs it.  With gate_off -> gate_on, because a delta
        # without its baseline does not reveal whether 4 -> 74 or 70 -> 140 happened.
        if nw.get("n_good_regressions_detail"):
            print("    ⛔ GOOD REGRESSIONS (had a valid frame, the gate rose sharply):")
            for _d in nw["n_good_regressions_detail"]:
                print(f"       {_d['rc']:<12} gate {_d['gate_off']:.2f} -> {_d['gate_on']:.2f}"
                      f"  (+{_d['delta']:.2f})")
        # An excuse one cannot see is a silent gate loosening.  So
        # ALWAYS print as soon as the guard is on -- also at zero cases, so the
        # difference between "guard off" and "guard on, nothing excused" becomes visible.
        if nw.get("goodreg_frame_guard"):
            _ex = nw.get("good_regressions_excused_refs") or []
            print(f"    ⚖️ FRAME/THEORY GUARD ON: {nw.get('n_good_regressions_excused', 0)} "
                  f"system(s) excused (a better best frame OR a different isomer theory, "
                  f"with best_frame_gate not risen and broken_frac): {_ex}")
            # ⚠ A ZERO HAS THREE MEANINGS.  "best_frame_gate risen" means
            #   REAL DAMAGE, "guard does not apply" means the OPPOSITE.  Without
            #   this line both look the same.
            for _rc, _g in sorted((nw.get("goodreg_guard_grund") or {}).items()):
                print(f"       NOT excused: {_rc:<10s} {_g}")
        _print_losses(nw); _print_realism(nw); _print_det_coverage(nw); _print_eye(nw); _print_axis(nw)
        # ══ THE HISTORIC FLOOR, NOW ALSO IN THE DIAGNOSTIC PATH (28.08.2026) ═══════════
        #
        # THE RULE READS: read the landing decision with BOTH numbers --
        # `n_compared` AND `never_worse.n_intersection`.  The second so far stood
        # ONLY in the verdict path; `--compare` wrote no verdict file and also gave
        # with `LOOP_HISTORIC_REF` set no floor row.  For a
        # REVALIDATED pair (RVU_*, RVCN_*) there is no verdict at all -- the
        # number was therefore not retrievable there in principle.  Noticed at the first
        # clean `unioniso10k` comparison, where exactly it was missing.
        #
        # ⛔ THIS CHANGES NO GATE.  It only computes and PRINTS; the landing decision
        #    still falls in the verdict path.  A diagnostic path that sets gates
        #    would be a second verdict next to the first.
        # 🔑 AND IT COMPUTES WITH A CONTROL ARM, as the verdict path has since 23.08.:
        #    the floor blocks only if the CANDIDATE stands worse against the reference
        #    than the BASELINE against the same reference.  Without a control arm
        #    every loss of today's champion is blamed on the switch.
        _hr = [r.strip() for r in os.environ.get("LOOP_HISTORIC_REF", "").split(",") if r.strip()]
        if _hr:
            print("    ── HISTORIC FLOOR (display only, sets NO gate) ──")
            for _r in _hr:
                _nc = per_system_never_worse(_r, c)
                _nb = per_system_never_worse(_r, b)
                if _nc is None:
                    print(f"       {_r:<26} not computable (rows missing / empty intersection)")
                    continue
                _ic = _nc.get("n_intersection")
                _ib = _nb.get("n_intersection") if _nb else None
                print(f"       {_r:<26} n_intersection  candidate {_ic}"
                      + (f" · control arm {_ib}" if _ib is not None else " · control arm not computable"))
                for _t in ("capability_lost", "build_lost", "ccdc_isomer_lost",
                           "isomers_lost", "poly_lost", "poly_type_lost"):
                    _vc = _nc.get(_t); _vb = (_nb or {}).get(_t)
                    _lc = len(_vc) if isinstance(_vc, (list, set)) else (_vc or 0)
                    _lb = len(_vb) if isinstance(_vb, (list, set)) else (_vb or 0)
                    if _lc or _lb:
                        _mark = "  <- NUR im Kandidaten" if _lc > _lb else ""
                        print(f"          {_t:<20} candidate {_lc:<5} control arm {_lb}{_mark}")
            print("    ⚠️ An intersection below 100 carries no verdict "
                  "(LOOP_HISTORIC_MIN_N) -- it is recorded as `insufficient`, "
                  "not as passed.")
        return 0
    if a.det_only:
        # Determinism over an EXISTING archive: build ONE replica and byte-compare.  You cannot
        # certify a determinism fix on soft axes against a baseline whose per-system values are draws
        # from a distribution -- so when it matters, measure the WHOLE pool, not a subsample.
        _src = RESULTS/f"archive_{a.det_only}"
        if not _src.exists():
            print(f"[loop] --det-only: {_src} not found"); return 2
        _ax = RESULTS/f"axis_{a.det_only}.json"
        _axd = json.load(open(_ax)) if _ax.exists() else {}
        _pool = a.pool or _axd.get("pool") or ""
        if _pool.startswith("full:"):
            _pool = str(RESULTS/f"pool_full_{_pool.split(':',1)[1]}.txt")
        if not _pool or not Path(_pool).exists():
            print(f"[loop] --det-only: need --pool (axis says {_axd.get('pool')})"); return 2
        _lbl = a.label or f"{a.det_only}_full"
        # The replica MUST be built with the archive's own flags.  This branch runs before the
        # "--on is required" check, so `a.on or ""` would silently build the replica WITHOUT them:
        # every system would then differ from the archive and be reported nondeterministic.  A
        # determinism check that manufactures its own positives is worse than none.  Read the axis.
        if not _axd:
            print(f"[loop] --det-only: axis_{a.det_only}.json missing -- cannot know how the archive "
                  f"was built, refusing to compare a replica against it"); return 2
        _strip = lambda f: f[len("DELFIN_FFFREE_"):] if f.startswith("DELFIN_FFFREE_") else f
        _on = ",".join(_strip(f) for f in (_axd.get("on") or []))
        _off = ",".join(_axd.get("off") or [])
        if (a.on and a.on != _on) or (a.off and a.off != _off):
            print(f"[loop] --det-only: ignoring --on/--off; using the ARCHIVE's axis on=[{_on}] off=[{_off}]")
        print(f"[loop] DETERMINISM-ONLY over {_src} (det_n={a.det_n}, one replica vs the existing "
              f"archive, axis on=[{_on}] off=[{_off}])")
        d = determinism(_pool, _axd.get("config", a.config), _on, _off, a.nmax, _lbl, a.det_n, _src)
        print("[loop] DETERMINISM:", {k: d[k] for k in ("n","byte_identical","nondeterministic","deterministic")})
        if d["nondeterministic_refs"]:
            print("    NONDETERMINISTIC:", d["nondeterministic_refs"])
        return 0
    if a.build_only:
        # ===== ONLY BUILD, NOT JUDGE =====
        # The one purpose: the FIRE TRACE (LOOP_FIRE_TRACE) needs ONE arm and NO eye.
        # Running it over --ab would mean building both arms and paying the whole eye chain
        # to answer a yes/no question per system.  No second build path:
        # the same build() function, the same status files, the same cache -- only without
        # a verdict afterwards.  The caller is harness/fire_census.py.
        if not (a.pool and a.label):
            print("[loop] --build-only: --pool and --label needed"); return 2
        _out = RESULTS/f"archive_{a.label}"
        print(f"[loop] BUILD-ONLY -> {_out}  on=[{a.on or ''}] off=[{a.off or ''}]"
              + (f"  FEUERSPUR aktiv" if os.environ.get("LOOP_FIRE_TRACE") else ""))
        print("[loop] build:", build(a.pool, _out, a.config, a.on or "", a.off, a.nmax,
                                     label=a.label, nsystems=a.nsystems))
        return 0
    if a.revalidate:
        _src = RESULTS/f"archive_{a.revalidate}"
        if not _src.exists():
            print(f"[loop] --revalidate: {_src} not found"); return 2
        _dst = a.label or a.revalidate
        print(f"[loop] RE-VALIDATE (no build): eye over {_src} -> rows_{_dst}.json "
              f"[EYE_CN_TOL={os.environ.get('EYE_CN_TOL','0')}]")
        g = eye_validate(_src, _dst)
        # RECORD THE PROVENANCE -- otherwise nobody later knows which archive built
        # these rows, and `_load_build_status` cannot apply the time-limit deduction
        # (see there: `build_lost` sat too high on every revalidated pair, because the
        # status file exists only under the SOURCE label).
        # Written AFTER the measurement, for the same reason as the eye stamp:
        # a certificate before the measurement certifies nothing.
        if _dst != a.revalidate:
            try:
                (RESULTS / f"revalsrc_{_dst}.json").write_text(json.dumps(
                    {"revalidate_src": a.revalidate,
                     "note": "rows_%s stammen Frame fuer Frame aus archive_%s; "
                             "nur das AUGE ist anders, der BAU ist derselbe."
                             % (_dst, a.revalidate)}, indent=1))
            except Exception as _rsx:
                print(f"[loop] ⚠ provenance not recorded ({_rsx}) -- `--compare` on "
                      f"{_dst} falls back to the stricter behaviour on the "
                      "time-limit deduction.")
        for k in ("manifold_gate_mean","manifolds_zero_broken","topology_correct_frame_exists",
                  "construction_gap_no_valid","isomer_completeness_gap"):
            if k in g: print(f"    {k}: {g[k]}")
        return 0
    if not (a.pool and a.label):
        print("[loop] --pool and --label are required (unless --compare BASE CAND)"); return 2
    if a.on is None and (getattr(a, "ablate", "") or getattr(a, "ablate_sweep", False)
                         or getattr(a, "activate_sweep", "")):
        a.on = ""   # ablation DEFINES the axis (candidate = champion MINUS flag); --on is not needed
    if a.on is None:
        print("[loop] --on is REQUIRED and must be explicit (a silent default confounds every A/B).\n"
              "       --on ''             -> no extra flags (shipped champion only)\n"
              f"       --on completeness   -> {','.join(_COMPLETENESS)}\n"
              "       --on FLAG,FLAG      -> the flags under test\n"
              "       (for ABLATION use --ablate FLAG / --ablate-sweep instead of --on)")
        return 2
    if a.on.strip() == "completeness":
        a.on = ",".join(_COMPLETENESS)
    _pool_spec = a.pool
    # --pool full:N -> class-balanced WHOLE-SPACE sample via the canonical selector (no drift:
    # same select_full_space build_eye_package uses; deterministic seed 42; never freq-weighted).
    if a.pool.startswith("full:"):
        n=int(a.pool.split(":",1)[1]); sys.path.insert(0, str(M2/"EYE"))
        import build_eye_package as BEP
        sel=BEP.select_full_space(n); items=sel.items() if isinstance(sel,dict) else sel
        poolf=RESULTS/f"pool_full_{n}.txt"
        with open(poolf,"w") as fh:
            for rid,smi in items: fh.write(f"{rid}|{smi}\n")
        a.pool=str(poolf); print(f"[loop] full-space pool: {poolf} ({n} systems, class-balanced)")
    elif a.pool.startswith("class:"):
        # class-focused pool: class:CLS:N  -> exactly N systems of chemical class CLS.  The doctrine's
        # per-fix gate needs >=100 systems OF THE TARGET CLASS (feedback_validate_on_100_from_batch);
        # full:N is class-balanced (caps each class) so it can't deliver that.  Same classifier/seed.
        _, cls, ns = a.pool.split(":", 2); n=int(ns); sys.path.insert(0, str(M2/"EYE"))
        import build_eye_package as BEP
        sel=BEP.select_class(cls, n); items=sel.items() if isinstance(sel,dict) else sel
        poolf=RESULTS/f"pool_class_{cls}_{n}.txt"
        with open(poolf,"w") as fh:
            for rid,smi in items: fh.write(f"{rid}|{smi}\n")
        a.pool=str(poolf); print(f"[loop] class-focused pool: {poolf} ({cls}, {n} systems)")
    # Record the EFFECTIVE construction axis of this run so any later comparison can prove it was a
    # one-axis A/B.  Flags are normalised (SP3C_TET_SEAT == DELFIN_FFFREE_SP3C_TET_SEAT) so the diff
    # is over real env vars, not spelling.  Note --on has a non-empty DEFAULT: omitting it is itself
    # an axis change, and this file is what makes that visible.
    # `partition("=")[0]` -- a value axis (`--on FLAG=19`, see _ONE) must be
    # recognised by the axis guard under its NAME, otherwise it reports it as
    # undeclared even though it was explicitly declared.
    _norm = lambda f: (lambda n: n if n.startswith("DELFIN_")
                       else "DELFIN_FFFREE_"+n)(f.partition("=")[0])
    # "champion" is a NAME, not a set: _CHAMPION_FLAGS grows every time a fix lands, so two runs both
    # tagged champion can be different constructions.  Record the RESOLVED set -- otherwise a baseline
    # built before a landing silently confounds every later comparison against it.
    try:
        sys.path.insert(0, str(ANCHOR)); from delfin.cli_manta import _CHAMPION_FLAGS as _CF
        _cfg_flags = sorted(_norm(f) for f in _CF) if a.config == "champion" else []
    except Exception:
        _cfg_flags = None
    # The BUILD FIDELITY is part of the axis: a baseline built at quality=fast / max_isomers=200 /
    # timeout=180 is a DIFFERENT construction from the shipped one.  Recording it makes every stale
    # comparison a detected confound instead of a silent one.
    # ENV KNOBS THAT CHANGE THE CONSTRUCTION (2026-07-10): LOOP_APPLY_UFF and LOOP_ALLOW_REPAIR alter
    # what is built, exactly like an --on/--off flag, yet the axis guard did not record them.  Two
    # runs differing only in LOOP_APPLY_UFF would have compared as a clean one-axis A/B -- the same
    # silent-second-axis disease as the old --on default that poisoned the ring-pucker verdict.
    # 2026-07-31 -- THE HARDCODED LIST WAS THE HOLE.  chain_ablateCD.sh exported
    # DELFIN_B6_WIRED=1 for BOTH arms, switching on the FF-free functional that bandsAB had
    # already measured as net destructive (valid 588->425).  The whole run therefore sat on a
    # baseline that is NOT the champion, and none of it was recorded: DELFIN_B6_WIRED is not
    # one of the four names above, so axis_ablateCD_{on,off}.json show an empty env and read
    # like a clean champion A/B.  A shared change is also invisible to the A/B itself -- a
    # never-worse comparison cannot see what stands on BOTH sides.  It surfaced only because
    # the user opened one archive file and said the structure was broken.
    # The build cache in this same file already fingerprints EVERY DELFIN_/WEDDELL_/LOOP_
    # variable ("table paths like DELFIN_FFREE_BOND_BANDS change the result without ever
    # appearing in --on") -- the RECORD simply never used the same rule.  It does now.  Empty
    # values are dropped so the record stays readable; presence is what matters.
    _env_axis = {k: v for k, v in sorted(os.environ.items())
                 if (k.startswith(("DELFIN_", "WEDDELL_", "LOOP_"))
                     or k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                              "NUMEXPR_NUM_THREADS", "PYTHONHASHSEED"))
                 and v != "" and k != "LOOP_BUILD_CACHE"}
    # UNRECORDED AXIS GUARD.  Recording the env is necessary but not sufficient: the axis guard
    # at the top of this file compares the BASE arm against the CAND arm, and a variable exported
    # for BOTH arms is identical on both sides, so it passes.  That is precisely how B6 got in.
    # The only thing that catches a SHARED extra axis is asking what "champion" is supposed to
    # mean: --config champion promises the shipped construction, so any DELFIN_ switch set in the
    # environment that is neither a champion flag nor named in --on/--off is an extra axis nobody
    # declared.  Discriminate mechanically, with no vocabulary of flag names: a value containing
    # "/" is a data path (band tables -- an input, recorded above and legitimate); anything else
    # is a behaviour switch.  Refuse on a switch; LOOP_ALLOW_EXTRA_AXES=1 permits it deliberately,
    # which is a sentence the operator has to write down rather than a default they inherit.
    #
    # "0" IS NOT "OFF" (hole found 2026-08-02, and it had already let two runs through).  The
    # exemption used to read `v not in ("", "0")`, i.e. an explicit zero counted as unset.  That
    # is right for a BOOLEAN switch and wrong for a NUMERIC knob, and the guard cannot tell the
    # two apart by name.  DELFIN_FFFREE_GD_RESID=0 is a real value -- it means "only the axis on
    # which the donors provably do not move", it changes the construction in the ON arm, and it
    # sailed past this check while the SAME knob at 0.05 was correctly refused.  Two sibling jobs
    # ran undeclared that afternoon; they stayed traceable only because the env RECORD above
    # keeps every non-empty DELFIN_ variable regardless.
    # So only genuinely UNSET is exempt now.  Blast radius measured before changing it: nothing
    # in harness/ or EYE/ exports a DELFIN_ variable as "0" -- the one commented case
    # (DELFIN_GATE_QUALITY_AGG=0 as a revert) is a deliberate act that should be written down,
    # and turning a champion flag off is what --off is for anyway.
    if a.config == "champion" and _cfg_flags is not None:
        _declared = set(_cfg_flags) | {_norm(x) for x in
                                       ((a.on or "") + "," + (a.off or "")).split(",") if x}
        _extra = sorted(k for k, v in _ENV_AT_START.items()
                        if k.startswith("DELFIN_") and v != ""
                        and "/" not in v and _norm(k) not in _declared)
        # ⚠️ A BUILDER CONSTANT AND AN EYE CONSTANT ARE NOT THE SAME THING (31.08.2026).
        #    The guard reports both with the same sentence -- "the arms are NOT
        #    the champion" -- and for a `DELFIN_EYE_*` constant that is simply
        #    wrong: it does not change a single built frame, only how
        #    the judging is done.  Caught on `symmfold6k`, which runs with
        #    `DELFIN_EYE_RING_SIZE_MAX=15`; the switch is read exclusively in
        #    `weddell/detectors/find_conformer_coverage.py`, so it is eye-side.
        #    Whoever reads the old sentence takes the verdict for one about a different
        #    CONSTRUCTION -- but it is one about the same construction, only with
        #    a different yardstick.  Both are a caveat, but a different one:
        #      builder constant  -> the verdict is about a different BASELINE
        #      eye constant      -> the verdict is about a different YARDSTICK
        #    (How large the yardstick share can be is stated, measured, in the
        #     finding of 31.08.: the ring window alone moves `ccdc_backbone_realized`
        #     by +-2.85 %, without changing a frame.)
        _extra_eye = [k for k in _extra if k.startswith("DELFIN_EYE_")]
        _extra_bau = [k for k in _extra if not k.startswith("DELFIN_EYE_")]
        if _extra:
            print(f"[loop] UNDECLARED AXIS: {', '.join(_extra)} set in the environment but not a "
                  f"champion flag and not in --on/--off.", file=sys.stderr)
            if _extra_bau:
                print(f"[loop]   BUILD SIDE ({', '.join(_extra_bau)}): both arms carry it, so "
                      f"the A/B cannot see it, and the 'champion' arm is not the Champion.",
                      file=sys.stderr)
            if _extra_eye:
                print(f"[loop]   EYE SIDE ({', '.join(_extra_eye)}): the CONSTRUCTION stays the "
                      f"champion's -- what changed is the YARDSTICK with which both arms are read. "
                      f"The A/B stays clean, the ABSOLUTE VALUES do not.",
                      file=sys.stderr)
            if os.environ.get("LOOP_ALLOW_EXTRA_AXES", "0") != "1":
                print("[loop] REFUSING. Set LOOP_ALLOW_EXTRA_AXES=1 to run it deliberately.",
                      file=sys.stderr)
                sys.exit(4)
            if _extra_bau:
                print("[loop] LOOP_ALLOW_EXTRA_AXES=1 -- proceeding; the arms are NOT the shipped "
                      "champion and the verdict is about that other baseline.", file=sys.stderr)
            else:
                print("[loop] LOOP_ALLOW_EXTRA_AXES=1 -- proceeding; the arms ARE the champion, "
                      "only the eye reads with a different setting.", file=sys.stderr)

    # ===== AFFECTED-FOCUSED A/B (--ab): the eye runs ONLY on non-byte-identical systems ===========
    # User 2026-07-15 ("eye only on non-byte-identical systems, build everything hard into the loop"): build
    # baseline(off) + candidate(on), BYTE-partition, and EYE only the systems whose XYZ changed.  A
    # byte-identical system yields an identical eye row on both sides -> delta 0 -> it can move no loss
    # floor; skipping the eye on it gives the SAME never-worse verdict at a fraction of the cost
    # (proven on CN6: 73 affected + 48 identical == identical floors to the full 121-eye compare).  The
    # byte-identical set IS the reach / no-collateral control (proves the fix touches only what we
    # think).  Enrich `affected` via a class: pool; the identical rest is free byte-identity proof.
    # ===== ABLATION (--ablate / --ablate-sweep) — user 2026-07-21: "hard into the loop, not only additive" =====
    # The never-worse law is "better IN SUM", not "only additive".  A landed _CHAMPION_FLAG can become
    # REDUNDANT (a by-construction root superseded it), interact badly with a later flag, or turn net-
    # destructive as the EYE sharpens (co-evolution).  So the champion is NOT sacred: every flag must keep
    # re-earning its place.  --ablate FLAG builds baseline = FULL champion vs candidate = champion MINUS
    # FLAG and asks the SAME eye/never-worse question in reverse: does REMOVING it regress?
    #   removal_never_worse True  -> removal is SAFE -> the flag is redundant/net-neutral-or-better ->
    #                                de-bloat (confirm on >=100 of its TARGET class before deleting).
    #   removal_never_worse False -> the flag still EARNS its place -> keep.
    # --ablate-sweep runs this for EVERY champion flag (baseline built ONCE, reused).  Self-contained and
    # ADDITIVE: it does NOT touch the proven --ab landing gate below.  Enforce-in-code, not memory.
    if (getattr(a, "ablate", "") or getattr(a, "ablate_sweep", False)
            or getattr(a, "activate_sweep", "")):
        import hashlib
        def _abl_axis(_lbl, _off_s):
            (RESULTS/f"axis_{_lbl}.json").write_text(json.dumps(
                {"pool": _pool_spec, "config": a.config, "config_flags": _cfg_flags, "mode": "ablate",
                 "env": _env_axis, "on": [], "off": sorted(_norm(x) for x in _off_s.split(",") if x)}, indent=1))
        def _abl_build(_lbl, _off_s, _on_s=""):
            _arc = RESULTS/f"archive_{_lbl}"
            # A TRUNCATED ARCHIVE IS NOT A REUSABLE ONE (2026-08-01).  `any(*.xyz)` accepted any
            # archive with at least ONE manifold, so an arm whose build was interrupted -- e.g.
            # by the OOM kill that ended the first actsw2 -- was reused as if complete.  Every
            # system missing from the candidate then has no row, and per_system_never_worse
            # counts it as capability/build LOST: the flag is condemned for the interruption.
            # Measured: the six shortest of forty candidate archives were EXACTLY the six worst
            # verdicts (RING_BOUNDS 128/187 valid 21->7, SIGMA_ENSEMBLE 162 build_lost=25,
            # OC6_VERTEX 184 cap_LOST=23, CHELATE_BITE 185, LIGANDFF 185, RIGID_LIGAND_SEAT 172).
            # Reuse now requires the arm to be at least as complete as the baseline.
            _n_have = len(list(_arc.glob("*.xyz"))) if _arc.exists() else 0
            try:
                _n_need = len(list((RESULTS/f"archive_{a.label}_champ").glob("*.xyz")))
            except Exception:
                _n_need = 0
            _short = bool(_n_need and _n_have and _n_have < _n_need)
            if a.reuse_build and _n_have and not _short:
                print(f"[loop][ablate] REUSE {_lbl} ({_n_have} manifolds)")
            else:
                if _short:
                    print(f"[loop][ablate] REBUILD {_lbl}: archive INCOMPLETE ({_n_have}/{_n_need} "
                          f"manifolds) -- reusing it would score every missing system as a LOSS")
                shutil.rmtree(_arc, ignore_errors=True)
                _dir = f"PLUS [{_on_s}]" if _on_s else f"MINUS [{_off_s or '-'}]"
                print(f"[loop][ablate] BUILD {_lbl} (champion {_dir}) -> {_arc}")
                print("  build:", build(a.pool, _arc, a.config, _on_s, _off_s, a.nmax, label=_lbl))
            return _arc

        def _iso_rows(_lbl):
            """census rows of one label, keyed by refcode."""
            _p = RESULTS/f"rows_{_lbl}.json"
            if not _p.exists():
                return None
            try:
                _rows = json.loads(_p.read_text())
                _rows = _rows if isinstance(_rows, list) else _rows.get("rows", [])
                return {r.get("refcode"): r for r in _rows if r.get("refcode")}
            except Exception:
                return None

        def _iso_cov(_lbl):
            """built / theory isomer coverage of ONE arm -- an absolute reading, never a delta.

            The metric the ACTIVATION sweep exists for.  never_worse_ok answers 'did anything
            get worse'; this answers the paper's question -- 'is the manifold complete'.  A
            flag can be never-worse and move coverage not at all, and it can raise coverage
            while the folded gate reads worse.  Measured 2026-08-01: FF-free realises 522 of
            706 Polya-predicted isomers (73 %) where it fires, legacy 692 (97 %)."""
            _R = _iso_rows(_lbl)
            if not _R:
                return None
            _b = sum(r.get("n_isomers_built") or 0 for r in _R.values()
                     if (r.get("n_isomers_theory") or 0) > 0)
            _t = sum(r.get("n_isomers_theory") or 0 for r in _R.values()
                     if (r.get("n_isomers_theory") or 0) > 0)
            return (_b, _t) if _t else None

        def _iso_cov_pair(base_lbl, cand_lbl):
            """Both arms' coverage over the COMPARABLE subset -- systems whose DENOMINATOR held.

            n_isomers_theory is NOT a property of the SMILES.  find_isomer_coverage reads the
            modal CN off OUR OWN frames (find_isomer_coverage.py:894 'cn_votes.most_common')
            and the expected isomer set follows from that CN.  So a flag that costs a donor
            SHRINKS the denominator, and coverage rises while the build got worse.  Measured
            2026-08-01 on isoH_FOLLOW: TMC033298 1/3 -> 0/2, pool coverage read 41.1 % -> 43.7 %
            with the numerator unchanged at 14 -- the whole 'gain' was the denominator moving.

            The never-worse floor has guarded exactly this since 2026-07-30 (COMPARABLE
            THEORY, ~line 1090); this metric did not.  Systems whose theory moved are
            EXCLUDED and COUNTED -- a silent drop would read as 'covered everything'.

            ⚠️ SCOPE LIMIT, measured 2026-08-01: in --ab mode the eye only writes rows for
            AFFECTED systems, so the comparable subset here is whatever survived BOTH the
            affected filter AND the dedup filter AND equal theory -- in the activation sweep
            that was 4 to 7 systems per flag.  A coverage ranking cannot be built on that.
            Answering "which flag raises coverage" needs the eye run over the FULL arm, which
            is exactly what --ab is designed to avoid paying for.  Do not read a ranking out of
            this function on an --ab run; read it per-flag with n_comparable in view.

            Returns (built_base, built_cand, theory, n_comparable, n_moved)."""
            _B, _C = _iso_rows(base_lbl), _iso_rows(cand_lbl)
            if not _B or not _C:
                return None
            _bb = _bc = _t = _n = _moved = 0
            for _rc in set(_B) & set(_C):
                # n_isomers_built is only an ISOMER COUNT when dedup_method says so.  Where the
                # eye could not dedup, it is the RAW frame count (capped at 50) against a theory
                # of 1-2, and summing those produced deltas like +1020 pp in the 2026-08-01
                # activation sweep.  I fixed the moving DENOMINATOR in this same function that
                # morning and left this filter out -- the very error I had diagnosed hours
                # earlier, in the function written to be honest about it.
                if (_B[_rc].get("dedup_method") != "coverage_fingerprint"
                        or _C[_rc].get("dedup_method") != "coverage_fingerprint"):
                    continue
                _tb = _B[_rc].get("n_isomers_theory") or 0
                _tc = _C[_rc].get("n_isomers_theory") or 0
                if _tb <= 0 or _tc <= 0:
                    continue
                if _tb != _tc:
                    _moved += 1
                    continue
                _bb += _B[_rc].get("n_isomers_built") or 0
                _bc += _C[_rc].get("n_isomers_built") or 0
                _t += _tb
                _n += 1
            return (_bb, _bc, _t, _n, _moved) if _t else None
        def _abl_gate(base_lbl, cand_lbl, arc_base, arc_cand, flag, direction="removal"):
            """Gate one candidate against the baseline.  SHARED by --ablate and --activate-sweep,
            which point in OPPOSITE directions: ablation's candidate is champion MINUS the flag,
            activation's is champion PLUS it.  The arithmetic is identical, the WORD is not --
            and printing 'removal_never_worse=False' for an activation run reads as 'the flag is
            needed' when it actually means 'adding it makes things worse'.  Exactly the label
            trap that cost two readings today, so the direction is now carried explicitly."""
            def _h(_d): return {p.stem: hashlib.sha256(p.read_bytes()).hexdigest() for p in Path(_d).glob("*.xyz")}
            hb, hc = _h(arc_base), _h(arc_cand); common = set(hb) & set(hc)
            changed = sorted(k for k in common if hb[k] != hc[k])
            only_b = sorted(set(hb) - set(hc)); only_c = sorted(set(hc) - set(hb))
            affected = sorted(set(changed) | set(only_b) | set(only_c)); ident = len(common) - len(changed)
            print(f"[loop][ablate] {flag}: BYTE-PARTITION affected={len(affected)} "
                  f"(changed={len(changed)}, only_champ={len(only_b)}, only_minus={len(only_c)}) | byte-identical={ident}")
            if not affected:
                print(f"[loop][ablate] {flag}: removal is BYTE-IDENTICAL on this pool = DEAD CODE here (no reach) "
                      f"-> REDUNDANT. Confirm reach on its TARGET class (--pool class:CLS:120) before deleting.")
                # ⛔ 14.08.2026 -- NO VERDICT WAS BEING WRITTEN HERE.  The null test
                # is the MOST COMMON outcome of the campaign (59 cases) and was the only
                # one that left no file behind: whoever counted `verdict_*.json` later
                # did not see the null reaches and took the remainder for the base set.
                # "Never ran" vanished behind "ran and did nothing" -- exactly the
                # confusion the reach probe was built against.
                # A null finding IS a finding and gets the same receipt as any other.
                _nullv = {"mode": direction, "flag": flag, "affected": 0, "reach_null": True,
                          "never_worse_ok": True, "verdict": "NO_REACH",
                          "landing_candidate": False,
                          "reading": "byte-identisch auf diesem Pool: der Schalter LIEF NICHT. "
                                     "Das ist eine Aussage ueber die VERDRAHTUNG bzw. den Pool, "
                                     "NICHT ueber die Idee -- nicht als 'wirkungslos' verbuchen.",
                          "s8": _reach_receipt(_pool_spec, [base_lbl, cand_lbl], 0,
                                               loop_per_timeout())}
                (RESULTS/f"verdict_{cand_lbl}.json").write_text(
                    json.dumps(_nullv, indent=1, default=str))
                print(f"[loop][ablate] {flag}: NULL FINDING recorded -> "
                      f"results/verdict_{cand_lbl}.json (verdict=NO_REACH)")
                return {"never_worse_ok": True, "affected": 0}
            for _lbl, _src in ((base_lbl, arc_base), (cand_lbl, arc_cand)):
                _chg = RESULTS/f"archive_{_lbl}_chg"; shutil.rmtree(_chg, ignore_errors=True); _chg.mkdir(parents=True, exist_ok=True)
                for _rc in affected:
                    _fp = Path(_src)/f"{_rc}.xyz"
                    if _fp.exists():
                        try: (_chg/f"{_rc}.xyz").symlink_to(_fp.resolve())
                        except FileExistsError: pass
                eye_validate(_chg, _lbl)
            if _roundtrip_enabled(a):
                for _lbl in (base_lbl, cand_lbl): roundtrip(RESULTS/f"archive_{_lbl}_chg", _lbl, 200, a.pool)
            nw = per_system_never_worse(base_lbl, cand_lbl)
            if not nw:
                print(f"[loop][ablate] {flag}: never-worse uncomputable (missing rows)"); return None
            print(f"[loop][ablate] {flag}: n={nw['n_intersection']} valid {nw['off_n_valid']}->{nw['on_n_valid']} "
                  f"cap_LOST={nw['capability_lost']} good_regr={nw['n_good_regressions']} mean_delta={nw['mean_delta']} "
                  f"-> {direction}_never_worse={nw['never_worse_ok']} (topology_floor={nw['topology_floor_ok']})")
            _print_losses(nw); _print_realism(nw)
            # ===== THE WIDTH BELONGS HERE TOO (user rule 09.08.) =====
            # Since a flag that is already in the champion is measurable only through
            # --ablate, the ablation IS the landing instrument -- otherwise it would have
            # exactly the hole the --ab branch closed this morning.  Same semantics: what is
            # counted is what the run actually compared (the manifold in at least ONE arm),
            # not the line count of the pool file.
            _n_cmp = len(set(hb) | set(hc))
            try:
                _n_pl = sum(1 for _l in open(a.pool) if _l.strip())
            except OSError:
                _n_pl = 0
            _minreq = int(os.environ.get("LOOP_MIN_LANDING_SAMPLE", "5000"))
            _sample = {"n_compared": _n_cmp, "n_pool": _n_pl, "min_required": _minreq,
                       "ok": bool(_n_cmp >= _minreq),
                       "env_override": bool(os.environ.get("LOOP_MIN_LANDING_SAMPLE"))}
            print(f"[loop][ablate] SAMPLE: {_n_cmp} compared systems (pool {_n_pl}), "
                  f"required {_minreq} -> "
                  + ("landing-capable width" if _sample["ok"] else
                     "DIAGNOSIS ONLY, no landing and no subtraction"))
            if not _sample["ok"] and _n_pl and _n_cmp >= 0.9 * _n_pl:
                # See the matching place in the ab branch: about 3 % of every pool builds
                # in no arm, so a 5000-pool can never satisfy the 5000 rule.
                print(f"[loop][ablate]    ⚠ that is {100.0*_n_cmp/_n_pl:.0f} % of the pool -- "
                      f"the POOL is too small, not the run bad.  Take pool_full_10000 "
                      f"(user decision 10.08.).")
            (RESULTS/f"verdict_{cand_lbl}.json").write_text(json.dumps(
                {"mode": direction, "flag": flag, "pool": _pool_spec, "affected": len(affected),
                 "sample": _sample, "code_sig": _code_sig(),
                 "s8": _reach_receipt(_pool_spec, [base_lbl, cand_lbl], len(affected),
                                      loop_per_timeout()),
                 f"{direction}_never_worse": nw["never_worse_ok"], "never_worse": nw}, indent=1, default=str))
            if direction == "addition":
                if nw["never_worse_ok"]:
                    print(f"[loop][activate] ✅ {flag}: ADDING it is never-worse here -> landing CANDIDATE. "
                          f"Confirm on >=100 of its TARGET class before it joins _CHAMPION_FLAGS.")
                else:
                    print(f"[loop][activate] ⛔ {flag}: ADDING it REGRESSES -> stays dark. "
                          f"(Not 'the flag is needed' -- it is the opposite of the ablation reading.)")
            elif nw["never_worse_ok"]:
                print(f"[loop][ablate] ✅ {flag}: REMOVAL SAFE -> redundant / net-neutral-or-better here. De-bloat "
                      f"candidate: confirm on >=100 of its TARGET class, then drop from _CHAMPION_FLAGS + re-run full gate.")
            else:
                print(f"[loop][ablate] ⛔ {flag}: KEEP -> removal REGRESSES, the flag still earns its place.")
            return nw
        _champ = _cfg_flags or []
        if getattr(a, "activate_sweep", ""):
            _fl = [l.strip() for l in open(a.activate_sweep) if l.strip()
                   and not l.startswith("#")]
            if not _fl:
                print("[loop][activate-sweep] empty flag file"); return 2
            base_lbl = f"{a.label}_champ"; _abl_axis(base_lbl, "")
            arc_base = _abl_build(base_lbl, "")
            _cb = _iso_cov(base_lbl)
            print(f"[loop][activate-sweep] baseline champion built; testing {len(_fl)} DARK flags"
                  + (f"  [baseline isomer coverage {_cb[0]}/{_cb[1]}"
                     f" = {100.0*_cb[0]/_cb[1]:.1f} %]" if _cb else ""))
            # PARALLEL CANDIDATES.  The candidate builds are independent of each other -- only
            # the baseline has to exist first -- so running them one at a time pays the pool's
            # STRAGGLER TAIL once per flag.  Measured on this box: a 187-system pool ends with
            # a dozen slow systems holding ~300 build slots idle, and the sweep would pay that
            # 40 times over (load sat at 75 of 384 cores).  Overlapping K candidates fills each
            # other's tail.  Cores are split K ways so the total process count is unchanged.
            # This also makes the COMBINATORICS affordable later: pairs and triples of the
            # surviving flags are many more runs than 40, and they are equally independent.
            _sj = max(1, int(os.environ.get("LOOP_SWEEP_JOBS", "4")))
            _per = max(8, (int(os.environ.get("LOOP_PARALLEL", "0")) or 240) // _sj)
            print(f"[loop][activate-sweep] {_sj} candidates in parallel, "
                  f"LOOP_PARALLEL={_per} each")
            from concurrent.futures import ThreadPoolExecutor as _TPE

            def _one_flag(_f):
                _short = _f.replace("DELFIN_FFFREE_", "").replace("DELFIN_", "")
                cand_lbl = f"{a.label}_act_{_short}"
                _prev = os.environ.get("LOOP_PARALLEL")
                os.environ["LOOP_PARALLEL"] = str(_per)
                try:
                    _abl_axis(cand_lbl, "")
                    arc_cand = _abl_build(cand_lbl, "", _on_s=_f)
                finally:
                    if _prev is None:
                        os.environ.pop("LOOP_PARALLEL", None)
                    else:
                        os.environ["LOOP_PARALLEL"] = _prev
                return _f, cand_lbl, arc_cand

            _built = []
            with _TPE(max_workers=_sj) as _ex:
                for _r in _ex.map(_one_flag, _fl):
                    _built.append(_r)
            # the GATE stays serial: it reads the eye and must not interleave its rows files.
            _sum = []
            for _f, cand_lbl, arc_cand in _built:
                nw = _abl_gate(base_lbl, cand_lbl, arc_base, arc_cand, _f, direction="addition")
                # PAIRWISE, over the comparable subset only: the denominator is read off our
                # own frames, so an arm-to-arm delta of two independently-summed coverages
                # can be pure denominator motion (see _iso_cov_pair).
                _pr = _iso_cov_pair(base_lbl, cand_lbl)
                _d, _mv = None, None
                if _pr:
                    _bb, _bc, _t, _n, _mv = _pr
                    _d = 100.0 * (_bc - _bb) / _t
                # per_system_never_worse returns n_intersection, never "affected" -- the old key
                # read 0 for all forty flags in the 2026-08-01 sweep and made every line look
                # like it had touched nothing.  Fall back to the byte-partition count.
                _aff = (nw or {}).get("n_intersection") or 0
                _sum.append((_f, bool(nw and nw.get("never_worse_ok")), _aff, _d, _mv))
            print("\n[loop][activate-sweep] ===== SUMMARY  (coverage delta = the paper's metric) =====")
            print("    delta is BUILT-only over systems whose theory denominator held in both arms;")
            print("    'moved' = systems excluded because the denominator itself changed.")
            for _f, _ok, _aff, _d, _mv in sorted(_sum, key=lambda x: -(x[3] if x[3] is not None else -99)):
                print(f"    cov {'%+6.2f pp' % _d if _d is not None else '   n/a  '}"
                      f"  {'never-worse' if _ok else 'worse/mixed':12s}  affected={_aff:4d}"
                      f"  moved={_mv if _mv is not None else '?':>3}  {_f}")
            _win = [f for f, _o, _a, d, _m in _sum if d is not None and d > 0]
            print(f"[loop][activate-sweep] {len(_win)} raise isomer coverage: {_win}")
            print("[loop][activate-sweep] NOTE: these were DEACTIVATED after the eye was")
            print("    sharpened (Goodhart against a weaker Weddell) and all-on measured WORSE.")
            print("    A positive delta here is a candidate to RE-TEST, not a landing.")
            (RESULTS/f"verdict_{a.label}_actsweep.json").write_text(json.dumps(
                {"pool": _pool_spec, "baseline_coverage": _cb,
                 "results": [{"flag": f, "never_worse": o, "affected": af, "cov_delta_pp": d,
                              "theory_moved_excluded": m}
                             for f, o, af, d, m in _sum]}, indent=1))
            return 0
        if getattr(a, "ablate_sweep", False):
            if not _champ:
                print("[loop][ablate-sweep] no champion flags resolved (need --config champion)"); return 2
            base_lbl = f"{a.label}_champ"; _abl_axis(base_lbl, "")
            arc_base = _abl_build(base_lbl, "")
            print(f"[loop][ablate-sweep] baseline champion built; testing {len(_champ)} flags for removability")
            _summary = []
            for _f in _champ:
                _short = _f.replace("DELFIN_FFFREE_", "").replace("DELFIN_", "")
                cand_lbl = f"{a.label}_abl_{_short}"; _abl_axis(cand_lbl, _f)
                arc_cand = _abl_build(cand_lbl, _f)
                nw = _abl_gate(base_lbl, cand_lbl, arc_base, arc_cand, _f)
                _summary.append((_f, bool(nw and nw.get("never_worse_ok")), (nw or {}).get("affected", 0)))
            print("\n[loop][ablate-sweep] ===== SUMMARY (REMOVE? = removal is never-worse = flag no longer earns its place) =====")
            for _f, _ok, _aff in _summary:
                print(f"    {'REMOVE?' if _ok else 'KEEP   '}  {_f}  (affected={_aff})")
            _rm = [f for f, ok, _ in _summary if ok]
            print(f"[loop][ablate-sweep] {len(_rm)}/{len(_summary)} REMOVAL-SAFE on this pool: {_rm}")
            print("[loop][ablate-sweep] NEXT: for each REMOVE?, confirm on >=100 of its TARGET class "
                  "(--pool class:CLS:120 --ablate FLAG) before deleting from _CHAMPION_FLAGS.")
            (RESULTS/f"verdict_{a.label}_sweep.json").write_text(json.dumps(
                {"pool": _pool_spec, "results": [{"flag": f, "removal_safe": ok, "affected": aff} for f, ok, aff in _summary]}, indent=1))
            return 0
        _f = a.ablate
        base_lbl, cand_lbl = f"{a.label}_champ", f"{a.label}_minus"
        _abl_axis(base_lbl, ""); _abl_axis(cand_lbl, _f)
        # ARMS INTERLEAVED, as --ab has done since bandsAB.  Two separate build() calls
        # pay the slow tail TWICE: there 939 of 1000 systems were done, while 61 macro
        # cycles held 300 build slots empty and the second arm could not even start.
        # On 5000 systems that is hours.  One queue, both arms -- each keeps its own
        # archive, its status file and its axis; only the order of the builds changes.
        arc_base, arc_cand = RESULTS/f"archive_{base_lbl}", RESULTS/f"archive_{cand_lbl}"
        _todo = []
        for _lbl2, _off2, _arc2 in ((base_lbl, "", arc_base), (cand_lbl, _f, arc_cand)):
            _n_have = len(list(_arc2.glob("*.xyz"))) if _arc2.exists() else 0
            if a.reuse_build and _n_have:
                print(f"[loop][ablate] REUSE {_lbl2} ({_n_have} manifolds)")
            else:
                shutil.rmtree(_arc2, ignore_errors=True)
                _todo.append((str(_arc2), "", _off2, _lbl2))
        if len(_todo) == 2:
            print(f"[loop][ablate] BOTH ARMS INTERLEAVED (one queue) -> "
                  f"{arc_base} + {arc_cand}")
            _r2 = build(a.pool, str(arc_base), a.config, "", "", a.nmax, arms=_todo)
            print(f"  build champion      : {_r2.get(base_lbl)}")
            print(f"  build champion MINUS: {_r2.get(cand_lbl)}")
        elif len(_todo) == 1:
            _o2, _, _off2, _l2 = _todo[0]
            print(f"[loop][ablate] BUILD {_l2} (champion "
                  + (f"MINUS [{_off2}]" if _off2 else "full") + f") -> {_o2}")
            print("  build:", build(a.pool, _o2, a.config, "", _off2, a.nmax, label=_l2))
        nw = _abl_gate(base_lbl, cand_lbl, arc_base, arc_cand, _f)
        return 0 if nw is not None else 2

    if getattr(a, "ab", False):
        def _mk_axis(_lbl, _on_s, _off_s):
            _ax = {"pool": _pool_spec, "config": a.config, "nmax": a.nmax, "config_flags": _cfg_flags,
                   "code_sig": _code_sig(),
                   "quality": os.environ.get("LOOP_QUALITY", "<shipped-default>"),
                   "per_timeout": loop_per_timeout(),
                   "max_isomers": (a.nmax if a.nmax > 0 else 0), "env": _env_axis,
                   "on": sorted(_norm(x) for x in _on_s.split(",") if x),
                   "off": sorted(_norm(x) for x in _off_s.split(",") if x)}
            (RESULTS/f"axis_{_lbl}.json").write_text(json.dumps(_ax, indent=1))
        off_lbl, on_lbl = f"{a.label}_off", f"{a.label}_on"
        # THE OFF ARM INHERITS THE ENVIRONMENT, SO A FLAG UNDER TEST MAY NOT ALREADY BE IN IT.
        #
        # The off arm is built with no extra flags: whatever the shell exported is simply
        # carried into it.  So a job that both `export`s the flag AND passes it via --on sets
        # it in BOTH arms, the two builds come out byte-identical, and the run reports
        # "affected=0 -- no reach".  That reads like a statement about the idea and is a
        # statement about the job script.  It cost two runs on 2026-08-03 (lpseat, donorfollow)
        # and one wrong conclusion drawn from them before the pattern was noticed: the same
        # levers measured 49 and 8 affected once the export was removed.
        #
        # There is no legitimate reason to pre-export a flag that --on will set, so this is a
        # hard refusal, not a warning.
        _pre_set = sorted({_f for _f in (_norm(x) for x in (a.on or "").split(",") if x.strip())
                           if os.environ.get(_f) == "1"})
        if _pre_set:
            print("[loop][ab] ⛔ REFUSING: these flags are ALREADY set to 1 in the environment "
                  "and are being set at the same time via --on:")
            for _f in _pre_set:
                print(f"           {_f}")
            print("           The off arm inherits the environment, so it would NOT be a null "
                  "point -- both arms would build identically\n"
                  "           and the run would report 'no reach' without having measured "
                  "anything.  Remove the export from the job.")
            return 3
        # ===== THE SAME HOLE, A DIFFERENT SOURCE: THE CHAMPION ALREADY SETS THE FLAG =====
        # 2026-08-09, learned at cost.  The guard for this checks `os.environ` -- i.e. the
        # SHELL.  But the champion is set ONLY IN THE BUILD SUBPROCESS
        # (_apply_construction_env in _one.py), and so stands in no environment that this
        # process sees.  A flag that landed YESTERDAY is part of the champion from today:
        # `--on FLAG` then sets to 1 what is already 1, the off arm is no null point, and
        # both arms build byte-identically.
        #
        # Exactly that happened today: a 5000-run on TPR6 -- 1093 systems in both arms,
        # ZERO byte differences -- and the probe that would have caught it in the first 24
        # systems had been switched off with LOOP_REACH_PROBE=0, because "the reach is
        # known anyway".  It was known for the state BEFORE the landing.  That is why the
        # check stands here, where it cannot be switched off.
        #
        # For a switch that is already in the champion, the right question is the reverse
        # anyway: what happens when it is TAKEN OUT.  --ablate is for that.
        _cfg_set = set(_cfg_flags or [])
        _in_cfg = sorted({_f for _f in (_norm(x) for x in (a.on or "").split(",") if x.strip())
                          if _f in _cfg_set})
        if _in_cfg:
            print(f"[loop][ab] ⛔ REFUSING: these flags are ALREADY in the configuration "
                    f"'{a.config}' and are being set at the same time via --on:")
            for _f in _in_cfg:
                print(f"           {_f}")
            print("           The off arm builds with the configuration, so it has them TOO -- "
                "both arms are identical\n"
                "           and the run reports 'no reach' without having measured anything.\n"
                "           For a flag IN the champion the question is the reverse:\n"
                f"             python harness/loop.py --pool {a.pool} --label {a.label} "
                f"--ablate {','.join(_in_cfg)}")
            return 3
        _mk_axis(off_lbl, "", a.off); _mk_axis(on_lbl, a.on, a.off)
        # ===== DRY RUN OF THE RESUME PLAN -- BEFORE ANY WORK =====
        # `LOOP_RESUME_DRYRUN=1` prints what `--resume-build` WOULD build, and exits.
        # It MUST stand here, before the reach probe: the first version sat behind it,
        # and a dry run that exits only after 372 build processes have started is no dry
        # run.  Measured on my own failure: load 784, 333 orphans at the abort.
        # ⚠️ THE DRY RUN PRESUPPOSES THE RESUME WISH.  At first it hung on
        #    `LOOP_RESUME_DRYRUN` alone -- so it fired even without `--resume-build`, and
        #    my test of the environment path proved nothing: it would have printed in
        #    both cases.  Coupled, the same call now checks BOTH, the plan and the way
        #    there.
        if (os.environ.get("LOOP_RESUME_DRYRUN") == "1"
                and (getattr(a, "resume_build", False)
                     or os.environ.get("LOOP_RESUME_BUILD") == "1")):
            _a_off = RESULTS/f"archive_{off_lbl}"; _a_on = RESULTS/f"archive_{on_lbl}"
            try:
                _pl0 = [ln for ln in Path(a.pool).read_text().splitlines() if ln.strip()]
            except Exception as _e0:
                print(f"[loop][ab] DRYRUN: pool not readable ({_e0})"); return 2
            _rc0 = [ln.split("|", 1)[0].strip() for ln in _pl0]
            _un0 = set()
            for _ar, _lb in ((_a_off, off_lbl), (_a_on, on_lbl)):
                _da0 = {p.stem for p in Path(_ar).glob("*.xyz")} if Path(_ar).exists() else set()
                _mi0 = [r for r in _rc0 if r not in _da0]
                _un0 |= set(_mi0)
                print(f"[loop][ab] DRYRUN {_lb}: {len(_da0)} of {len(_rc0)} present, "
                      f"{len(_mi0)} missing")
            # ⚠️ A NUMBER IS NOT A CHECK.  "7793" does not say whether those are the RIGHT 7793
            #    are.  The dry run writes the list out for that reason -- under its own name,
            #    so that it is never confused with the real resume pool -- and the checker
            #    can cross-check the MEMBERSHIP against the archives.
            _dp = RESULTS/f"_dryrun_resumepool_{a.label}.txt"
            _dp.write_text("\n".join(ln for ln in _pl0
                                     if ln.split("|", 1)[0].strip() in _un0) + "\n")
            print(f"[loop][ab] DRYRUN RESUME-POOL would be {len(_un0)} systems "
                  f"(union of both missing sets) -> {_dp}.  NOTHING built.")
            return 0
        arc_off = RESULTS/f"archive_{off_lbl}"; arc_on = RESULTS/f"archive_{on_lbl}"
        def _has_build(_arc):  # a reusable build = the dir exists and holds at least one manifold
            if not (a.reuse_build and Path(_arc).exists() and any(Path(_arc).glob("*.xyz"))):
                return False
            # ===== AND THE CODE MUST BE THE SAME TOO (2026-08-09) =====
            # --reuse-build until today ONLY asked whether files are lying around.  Holding an
            # archive of yesterday against a candidate of today then measures the changes
            # SINCE -- and attributes them to the switch.  That is exactly the failure _one.py
            # already catches for the build cache (key over all delfin/**/*.py) and which the
            # reuse path left open beside it.  An instrument that is strict in one place and
            # not at its neighbour's place is not strict.
            #
            # CONTENT hash, not mtime: a `git checkout` that rewrites the same content
            # must not invalidate an expensive archive; a real change must always do so.
            _axp = RESULTS/f"axis_{Path(_arc).name[len('archive_'):]}.json"
            try:
                _old = (json.loads(_axp.read_text()) or {}).get("code_sig")
            except Exception:
                _old = None
            _now = _code_sig()
            if _old and _now and _old != _now:
                print(f"[loop][ab] ⛔ REUSE REFUSED for {Path(_arc).name}: the builder code has "
                      f"changed since the archive ({_old[:12]} -> {_now[:12]}).  A comparison "
                      f"across that would attribute foreign changes to the switch -> rebuild.")
                return False
            if not _old:
                print(f"[loop][ab] ⚠ {Path(_arc).name} has NO code signature (archive from before "
                      "the 09.08.).  Reuse runs, but the builder equality is UNCHECKED.")
            return True
        # INTERLEAVED ARMS.  Both arms go into ONE build queue instead of running one after
        # the other.  Sequential arms pay the slow tail twice -- on bandsAB, 939 of 1000
        # systems were finished while 61 macrocycles held 300 slots idle and the candidate
        # arm could not even start.  Sharing the queue lets both arms work their slow
        # systems at the same time.  Nothing downstream changes: each arm still writes its
        # own archive and its own build_<label>.json, and the byte partition below reads
        # the files exactly as before.
        # ===== REACH PROBE (LOOP_REACH_PROBE=<n>, 0 disables) =====
        # ENFORCED, not advised: build a small sample on BOTH arms first and count how many
        # systems actually come out different.  A lever with zero reach cannot be measured,
        # and an A/B that reports "no effect" on a lever that never fired is the single
        # most expensive failure mode this project has -- it looks like evidence.
        #
        # It is not a hypothetical.  Found this week, all the same shape -- a mechanism
        # that exists but does not reach its case: B6 was never called (an early return
        # 2260 lines before it); the round-trip deactivation sat on one of THREE call
        # sites, so --ab walked straight through and burned 8 h per run in a ProcessPool
        # deadlock; _fix_hapto_donor_h only ran under an experimental mode; a documented
        # uniform-scale seating alternative has been dark since it was written.
        #
        # Cost is two dozen builds, a few minutes.  It buys the difference between "the
        # change did nothing" and "the change never ran", which no amount of downstream
        # statistics can recover afterwards.
        #
        # REACH IS NOT QUALITY.  This says only HOW MANY systems change, never whether they
        # got better -- 25 systems once said 10:3 better where 1000 said 213:197 worse.
        # The probe gates the RUN, never the verdict.
        _probe_n = int(os.environ.get("LOOP_REACH_PROBE", "24"))
        if _probe_n > 0 and a.on and not (_has_build(arc_off) or _has_build(arc_on)):
            _pa, _pb = RESULTS/f"probe_{off_lbl}", RESULTS/f"probe_{on_lbl}"
            shutil.rmtree(_pa, ignore_errors=True); shutil.rmtree(_pb, ignore_errors=True)
            print(f"[loop][ab] REACH PROBE on {_probe_n} systems (both arms) ...")
            try:
                # nsystems=_probe_n, NOT nmax=_probe_n: nmax is the per-system isomer cap and
                # left the pool at full length, so this "two dozen builds" probe was building
                # the whole pool twice before the real run built it twice again.
                # spread=True: draw uniformly over the whole pool.  The head slice
                # was, in ALL pools, the same fixed 24-set (measured 18.08.) and so declared
                # every axis with a minority population deterministically dead.
                build(a.pool, _pa, a.config, "", a.off, a.nmax, nsystems=_probe_n, spread=True,
                      arms=[(str(_pa), "", a.off, f"probe_{off_lbl}"),
                            (str(_pb), a.on, a.off, f"probe_{on_lbl}")])
                import hashlib as _hl
                def _ph(_d):
                    return {p.stem: _hl.sha256(p.read_bytes()).hexdigest()
                            for p in Path(_d).glob("*.xyz")}
                _x, _y = _ph(_pa), _ph(_pb)
                _both = set(_x) & set(_y)
                _chg = sum(1 for k in _both if _x[k] != _y[k])
                _only = len(set(_x) ^ set(_y))
                _n = len(_both) + _only
                print(f"[loop][ab] REACH: {_chg + _only}/{_n} systems changed "
                      f"({100.0 * (_chg + _only) / max(1, _n):.0f} %)")
                # ===== A SMALL HIT IS ALSO NOT A MEASUREMENT (31.08.2026) ===========
                # The counterpart to the null warning below -- and the gap was ONE-SIDED:
                # at zero hits the probe warned, at ONE hit it printed a smooth percentage
                # and stayed silent.  A smooth percentage looks like
                # a measurement.
                #
                # EVIDENCE, today: probeK3F2 reported "1/24 systems changed (4 %)".  The
                # pre-registration of k3funion215 compared that 4 % with its threshold
                # of 11.9 %.  The full build on all 215 gave 2/215 = 0.93 % -- the probe
                # had overestimated by a factor of 4.5.  At k=1 and n=24 the 95 % band spans
                # 0.7 % to 20.2 %: it contains the threshold, so this probe could never
                # answer the question, in EITHER direction.
                #
                # Wilson score instead of Wald: at k<=2 the Wald interval is nonsense (it
                # runs below zero), Wilson stays closed and needs no scipy.
                if _chg + _only > 0 and _n > 0:
                    try:
                        _pool_n2 = sum(1 for _l in open(a.pool)
                                       if _l.strip() and not _l.lstrip().startswith("#"))
                    except Exception:
                        _pool_n2 = 0
                    # Both bounds from the SAME source as the gate (loop.py:5249 and
                    # :6397).  A probe that carries its own copy of the threshold
                    # drifts away from the gate and then claims landing capability that does
                    # not exist -- forced in code, not held in memory.
                    _MIN_LANDING = int(os.environ.get("LOOP_MIN_LANDING_SAMPLE", "5000"))
                    _MIN_AFFECTED = float(os.environ.get("LOOP_MIN_LANDING_AFFECTED", "100"))
                    _k = float(_chg + _only); _nn = float(_n); _z = 1.96; _z2 = _z * _z
                    _ctr = (_k + _z2 / 2.0) / (_nn + _z2)
                    _hw = (_z / (_nn + _z2)) * ((_k * (_nn - _k) / _nn + _z2 / 4.0) ** 0.5)
                    _lo = max(0.0, _ctr - _hw); _hi = min(1.0, _ctr + _hw)
                    print(f"[loop][ab]    95 % band of the rate: {100.0*_lo:.1f} % .. "
                          f"{100.0*_hi:.1f} %  (point estimate "
                          f"{100.0*_k/_nn:.1f} % is NOT the reach)")
                    if _pool_n2 >= 100:
                        _slo, _shi = _lo * _pool_n2, _hi * _pool_n2
                        print(f"[loop][ab]    on {_pool_n2} pool systems: {_slo:.0f} .. "
                              f"{_shi:.0f} systems")
                        # ⚠ THE 100 RULE IS A CORPUS RULE, NOT A POOL RULE.
                        # On a 215 target pool, "100 systems" would mean 46.5 % -- a
                        # threshold no target pool ever reaches, and comparing against it
                        # would be a category error (caught exactly like that in the self-test).
                        # That is why the probe judges only when the pool itself is landing-capable
                        # large; otherwise it reports the class-internal rate and says
                        # explicitly that the corpus reach depends on the CLASS SIZE
                        # that this run does not know.
                        if _pool_n2 >= _MIN_LANDING:
                            if _slo >= _MIN_AFFECTED:
                                print(f"[loop][ab]    ⇒ the threshold {_MIN_AFFECTED:.0f} "
                                      f"lies BELOW the band -- reach secured, "
                                      f"run justified.")
                            elif _shi < _MIN_AFFECTED:
                                print(f"[loop][ab]    ⇒ the threshold {_MIN_AFFECTED:.0f} "
                                      f"lies ABOVE the band -- secured too small, "
                                      f"no full build.")
                            else:
                                print(f"[loop][ab]    ⚠ the threshold {_MIN_AFFECTED:.0f} "
                                      f"lies INSIDE the band -- this probe cannot answer the question.  "
                                      f"Target pool or more draws, "
                                      f"otherwise a blind flight.")
                        else:
                            _k100 = _MIN_AFFECTED / max(1e-9, _hi)
                            print(f"[loop][ab]    ⚠ TARGET POOL ({_pool_n2} < {_MIN_LANDING}): "
                                  f"that is the CLASS-INTERNAL rate, not the corpus"
                                  f"reach.  The {_MIN_AFFECTED:.0f} threshold holds "
                                  f"on the CORPUS.")
                            print(f"[loop][ab]       To reach {_MIN_AFFECTED:.0f} corpus "
                                  f"systems, the class must be at least "
                                  f"{_k100:.0f} systems (at the band "
                                  f" upper bound; at the lower bound "
                                  f"{_MIN_AFFECTED / max(1e-9, _lo):.0f}).  Class "
                                  f"size is measured, not estimated.")
                # ===== A NULL IS NOT A REFUTATION (30.08.2026) ==================
                # The message used to say "NO reach" and left open that the
                # probe cannot at all RESOLVE the entry threshold.
                #   P(0 hits | share p, n draws) = (1-p)^n
                # At the threshold 100 of 6000 (p = 1.67 %) and n = 24 that is 66.8 %.
                # The probe separates only from 704 of 6000 on, at 95 %.  Between 100 and 704,
                # i.e. across the WHOLE decision band, a null says nothing.
                # EVIDENCE, twice the same day: probeHAP 0/24 on pool_6000 -- then
                # 8/24 on pool_hapto449, the target pool.  The class was 4.5 %.
                # ⇒ The way out is a TARGET POOL, not more draws.  If the pool holds
                #   only the class, the same 24 draws separate from 11.7 % class-internal
                #   rate -- and that is exactly where the threshold sits when the class
                #   is about 850 systems.  A target pool costs nothing; 178
                #   draws on pool_6000 cost seven times that.
                if _chg + _only == 0:
                    try:
                        _pool_n = sum(1 for _l in open(a.pool)
                                      if _l.strip() and not _l.lstrip().startswith("#"))
                    except Exception:
                        _pool_n = 0
                    if _pool_n >= 100 and _n > 0:
                        _blind = (1.0 - 100.0 / _pool_n) ** _n
                        _aufl = 1.0 - 0.05 ** (1.0 / _n)
                        print(f"[loop][ab] ⚠ RESOLUTION: with {_pool_n} pool systems and "
                              f"{_n} draws, even an effect of 100 systems gives "
                              f"NULL in {100.0 * _blind:.0f} % of cases.")
                        print(f"[loop][ab]    This null UNDERCUTS the threshold, it "
                              f"does not refute it.  Resolution limit here: "
                              f"{_aufl * _pool_n:.0f} of {_pool_n} (95 %).")
                        print(f"[loop][ab]    ⇒ On a TARGET POOL (only the class) the same "
                              f"{_n} draws separate from {100.0 * _aufl:.1f} % "
                              f"class-internal rate.  That is the way.")
                # ===== PINNING THE NUMBER DOWN (17.08.2026) ==============================
                # PURPOSE: BACKBONE_REEMBED had reach 135/187 = 72 % on 01.08.
                # (byte comparison of the actsweep arms) and 0/24 on 17.08.  SIXTEEN DAYS
                # unnoticed, and the register kept claiming 72 %.  The probe MEASURED it correctly
                # every time -- it just never wrote it down, so there was
                # nothing against which a drop could have stood out.
                # A measurement without a course cannot show a regression.
                #
                # Falls out as a BYPRODUCT of every A/B, not only in the guard run -- a
                # course one has to produce specially never gets produced.
                # ⚠ POOL AND COMMIT BELONG IN THE SENTENCE.  Two reaches over
                # DIFFERENT pools are not comparable (the same trap as with the
                # crystal_scoreboard on 16.08.: disjoint denominators), and a drop without
                # a commit range is not attributable.
                try:
                    import subprocess as _sp
                    import datetime as _dtm      # loop.py does not import datetime globally;
                                                 # without this line the entry falls into the
                                                 # except below and is silently never written
                    try:
                        _sha = _sp.run(["git", "rev-parse", "--short", "HEAD"],
                                       cwd=str(ANCHOR), capture_output=True, text=True,
                                       timeout=10).stdout.strip() or "?"
                    except Exception:
                        _sha = "?"
                    _rec = {"ts": _dtm.datetime.now().isoformat(timespec="seconds"),
                            "flag": a.on, "pool": a.pool, "label": on_lbl,
                            "n": _n, "changed": _chg + _only,
                            "pct": round(100.0 * (_chg + _only) / max(1, _n), 1),
                            "delfin_commit": _sha}
                    with open(RESULTS / "reach_history.jsonl", "a") as _fh:
                        _fh.write(json.dumps(_rec, sort_keys=True) + "\n")
                except Exception as _rhe:
                    print(f"[loop][ab] (reach history not written: {_rhe})")
                # ===== BLOCKING-TERM READER (LOOP_PROBE_GATE_REPORT=1, default 0) ======
                # Today the probe only says HOW MANY systems change.  But it has
                # already built both arms -- for the question "and WHAT would block
                # there?" only the eye on the same 24 systems is missing.  That
                # costs two small eye runs and answers before the full build which
                # blocking terms are within reach at all.
                # ⚠️ BEFORE `LOOP_PROBE_ONLY`, deliberately: the probe run without
                #    a full build is exactly the situation where the reader is wanted.
                # ⚠️ PURELY ADDITIVE -- output only.  No influence on `never_worse_ok`,
                #    no verdict, no decision whether the run continues.
                if os.environ.get("LOOP_PROBE_GATE_REPORT", "0") == "1":
                    if _chg + _only > 0:
                        _probe_gate_report(off_lbl, on_lbl, _pa, _pb, _n)
                    else:
                        print("[loop][ab] BLOCKING-TERM READER: reach 0, both probe arms "
                              "byte-identical -- NO term can fire.  That is a statement about the "
                              "wiring, not about the blocking terms.")
                # PROBE-ONLY: the guard wants the NUMBER, not the run.  Without it the guard
                # would have to wait for the full run or kill it after a passed probe.
                if os.environ.get("LOOP_PROBE_ONLY", "0") == "1":
                    print("[loop][ab] LOOP_PROBE_ONLY=1 -- reach recorded, no run.")
                    sys.exit(0)
                if _chg + _only == 0:
                    print(f"[loop][ab] ⛔ REFUSING: the lever {a.on} has no reach on {_n} systems "
                          f"no reach -- both arms byte-identical.")
                    print("[loop][ab]    An A/B from that would report 'no effect', and "
                          "that would be a statement about the wiring, not about the idea.")
                    print("[loop][ab]    First check whether the flag reaches the build at all "
                          "LOOP_REACH_PROBE=0 deliberately bypasses this guard.")
                    sys.exit(3)
            except SystemExit:
                raise
            except Exception as _pe:
                print(f"[loop][ab] reach probe failed ({type(_pe).__name__}: {_pe}) "
                      f"-- continuing, a broken probe must never block a real run")

        # ═══ RESUMING A PARTIAL BUILD (--resume-build, 29.08.2026) ══════════════════
        #
        # `--reuse-build` is ALL-OR-NOTHING per archive: if ONE manifold is there, the
        # archive is taken as it is; if none is there, everything is rebuilt.  For a run that
        # died at 22 % there is nothing in between -- `unionhapto10k` had 2209 of
        # 10 000 systems finished, and both paths throw that away or freeze it.
        #
        # This is the third way: KEEP the archive and build only the MISSING systems.
        # The pool is filtered to the difference for that.
        #
        # ⚠️ THE CODE EQUALITY HOLDS HERE TOO -- it is the whole reason why
        #    `_has_build` has checked it since 09.08.  An archive of yesterday filled up with
        #    systems of today mixes two builders in ONE arm, and that is worse than a
        #    comparison across two build states: it would not even be visible any more.
        # ⚠️ DEFAULT OFF.  Without `--resume-build` no line of behaviour changes.
        # ⚠️ Both arms build from ONE queue, so from ONE pool.  If
        #    their missing sets differ (here: 2209 against 2207), the UNION is built; the
        #    further-progressed arm rebuilds the few extra ones deterministically.
        # ⚠️ THE DRY RUN NOW STANDS HIGHER UP, RIGHT AFTER `_mk_axis` (29.08.2026).
        #    It stood here first -- i.e. BEHIND the reach probe.  A "dry run",
        #    which exits only after 372 build processes have started, is none: the attempt
        #    drove the machine to load 784 and left 333 orphans at the abort,
        #    own fault, measured and cleaned up.
        # ⚠️ ALSO ACROSS THE ENVIRONMENT (29.08.2026).  The queue can forward ONLY
        #    environment -- its format is `LABEL | POOL | ON_FLAGS | BAUER | EXTRA_ENV`,
        #    and a `LOOP_EXTRA_ARGS` does not exist (I had it for the landing-run line
        #    made up, and noticed before queuing).  Without this branch
        #    `--resume-build` would have been unreachable from the queue -- a
        #    switch that cannot be set is no switch.
        _resume_pool = None
        if getattr(a, "resume_build", False) or os.environ.get("LOOP_RESUME_BUILD") == "1":
            try:
                _pl = [ln for ln in Path(a.pool).read_text().splitlines() if ln.strip()]
                _pool_rc = [ln.split("|", 1)[0].strip() for ln in _pl]
            except Exception as _rpe:
                print(f"[loop][ab] ⚠ --resume-build: pool not readable ({_rpe}) -- normal build")
                _pl, _pool_rc = [], []
            _fehlt = {}
            for _arc3, _lbl4 in ((arc_off, off_lbl), (arc_on, on_lbl)):
                if not (_pool_rc and Path(_arc3).exists()):
                    continue
                _da = {p.stem for p in Path(_arc3).glob("*.xyz")}
                _m = [rc for rc in _pool_rc if rc not in _da]
                if 0 < len(_m) < len(_pool_rc):
                    _fehlt[_lbl4] = set(_m)
                    print(f"[loop][ab] RESUME {_lbl4}: {len(_da)} of {len(_pool_rc)} present, "
                          f"{len(_m)} missing")
            if _fehlt:
                _un = set().union(*_fehlt.values())
                _rp = RESULTS/f"_resumepool_{a.label}.txt"
                _rp.write_text("\n".join(ln for ln in _pl
                                         if ln.split("|", 1)[0].strip() in _un) + "\n")
                print(f"[loop][ab] RESUME-POOL: {len(_un)} systems -> {_rp}")
                _resume_pool = str(_rp)
                if os.environ.get("LOOP_RESUME_DRYRUN") == "1":
                    print("[loop][ab] LOOP_RESUME_DRYRUN=1 -- plan printed, NOT built.")
                    return 0

        _todo = []
        if _has_build(arc_off):
            print(f"[loop][ab] REUSE baseline(off) -> {arc_off} "
                  f"({len(list(Path(arc_off).glob('*.xyz')))} manifolds; --reuse-build, no rebuild)")
        else:
            if not _resume_pool:
                shutil.rmtree(arc_off, ignore_errors=True)
            _todo.append((arc_off, "", a.off, off_lbl))
        if _has_build(arc_on):
            print(f"[loop][ab] REUSE candidate(on={a.on}) -> {arc_on} "
                  f"({len(list(Path(arc_on).glob('*.xyz')))} manifolds; --reuse-build, no rebuild)")
        else:
            if not _resume_pool:
                shutil.rmtree(arc_on, ignore_errors=True)
            _todo.append((arc_on, a.on, a.off, on_lbl))
        # ══ THE BUILD RECEIPT BELONGS TO THE ARCHIVE, NOT TO THE LABEL (05.09.2026) ═══
        #
        # MEASURED AGAINST `pairgate6kv`, the attempt to rewrite a verdict without a rebuild.
        # `--reuse-build` takes over the archives and builds nothing -- so no
        # `build_<label>.json` is created either.  The time-limit exemption reads exactly
        # this file: it takes systems out of the gate that died on the candidate arm at
        # the TIME LIMIT (machine load, no build loss; 25.08.: 70 of 70 `build_lost` were
        # time limits, 0 real).
        # Without the file the exemption has nothing to read, and the same systems count
        # as a hard `build_lost`.
        #
        # NUMBERS: `pairgate6k` reported 25 systems as "TIME LIMIT, NOT GATING" and ended up
        # onto ONE blocking term.  `pairgate6kv` -- the same archives, frame for frame --
        # reported the same 25 as `BUILD LOST` plus 3 as round-trip shrinkage.  The
        # difference was NOT a construction but a missing receipt.
        # (`build_pairgate6k_on.json` carries 250 systems with status `timeout`.)
        #
        # ⛔ NO COPY -- the same rule that `_load_build_status` (:70) already writes down:
        #    a `build_<label>.json` for a label that never built would be a
        #    forged build record.  What is recorded is the PROVENANCE, and the existing
        #    resolver follows it.  The archive itself says who owns it: a symlink
        #    points at `archive_<source label>`.
        # ⚠️ ONLY if the target has no receipt of its own and the archive really points
        #    elsewhere.  A restart under the same name changes nothing.
        for _lbl_, _arc_ in ((off_lbl, arc_off), (on_lbl, arc_on)):
            try:
                if (RESULTS/f"build_{_lbl_}.json").exists():
                    continue
                if (RESULTS/f"revalsrc_{_lbl_}.json").exists():
                    continue
                _echt = Path(_arc_).resolve().name
                if not _echt.startswith("archive_"):
                    continue
                _qlbl = _echt[len("archive_"):]
                if _qlbl == _lbl_ or not (RESULTS/f"build_{_qlbl}.json").exists():
                    continue
                (RESULTS/f"revalsrc_{_lbl_}.json").write_text(json.dumps(
                    {"revalidate_src": _qlbl,
                     "note": "archive_%s zeigt auf archive_%s; der BAU ist derselbe, nur "
                             "das Label ist neu.  Ohne diese Herkunft laese der "
                             "Zeitlimit-Erlass nichts und die Zeitlimits des Champions "
                             "wuerden dem Schalter angelastet." % (_lbl_, _qlbl)}, indent=1))
                print(f"[loop][ab] PROVENANCE recorded: build_{_lbl_} missing, the archive points "
                      f"at {_echt} -> build receipt from {_qlbl} (no copy)")
            except Exception as _hx:
                print(f"[loop][ab] ⚠ provenance not recorded for {_lbl_} ({_hx}) -- the "
                      f"time-limit exemption will find NOTHING on this arm.")
        if _resume_pool:
            a.pool = _resume_pool          # from here the queue builds only the difference
        if len(_todo) == 2:
            print(f"[loop][ab] BUILD BOTH ARMS INTERLEAVED (one queue) -> {arc_off} + {arc_on}")
            _res = build(a.pool, arc_off, a.config, "", a.off, a.nmax, arms=_todo)
            print(f"  build off: {_res.get(off_lbl)}")
            print(f"  build on : {_res.get(on_lbl)}")
        elif len(_todo) == 1:
            _o, _on, _off, _lbl = _todo[0]
            print(f"[loop][ab] BUILD {'candidate' if _lbl == on_lbl else 'baseline'} -> {_o}")
            print(f"  build {'on ' if _lbl == on_lbl else 'off'}:",
                  build(a.pool, _o, a.config, _on, _off, a.nmax, label=_lbl))
        import hashlib
        def _hashes(_d):
            return {p.stem: hashlib.sha256(p.read_bytes()).hexdigest() for p in Path(_d).glob("*.xyz")}
        ho, hn = _hashes(arc_off), _hashes(arc_on)
        common = set(ho) & set(hn)
        changed  = sorted(k for k in common if ho[k] != hn[k])
        only_off = sorted(set(ho) - set(hn)); only_on = sorted(set(hn) - set(ho))
        identical = sorted(k for k in common if ho[k] == hn[k])
        affected = sorted(set(changed) | set(only_off) | set(only_on))
        print(f"[loop][ab] BYTE-PARTITION: affected={len(affected)} "
              f"(changed={len(changed)}, only_off={len(only_off)}, only_on={len(only_on)}) | "
              f"byte-identical={len(identical)} (proven never-worse, NO eye)")
        if not affected:
            print("[loop][ab] 0 affected -> the flag is byte-identical on this pool (no reach). "
                  "Strongest possible never-worse; nothing to measure.")
            # ⛔ 14.08.2026 -- SEE _abl_gate: here too the null test returned without a receipt
            # "Strongest possible never-worse" is moreover the most dangerous
            # reading this branch can offer: NULL REACH IS NOT A SEAL OF QUALITY.
            # Byte-identical means the switch never ran on this pool --
            # a finding about wiring or the pool, not about the lever.  Whoever files that
            # as "never-worse" books an experiment NOT carried out as
            # passed.  The field now says both, and `landing_candidate` is false.
            _nullv = {"mode": "ab", "pool": _pool_spec, "affected": 0, "reach_null": True,
                      "byte_identical": len(identical), "never_worse_ok": True,
                      "verdict": "NO_REACH", "landing_candidate": False,
                      "reading": "byte-identisch auf diesem Pool: der Schalter LIEF NICHT. "
                                 "Kein Guetesiegel -- ein nicht durchgefuehrtes Experiment. "
                                 "Reichweite auf der ZIELKLASSE belegen (fire_census), bevor "
                                 "hieraus 'wirkungslos' wird.",
                      "s8": _reach_receipt(_pool_spec, [off_lbl, on_lbl], 0,
                                           loop_per_timeout())}
            (RESULTS/f"verdict_{a.label}.json").write_text(
                json.dumps(_nullv, indent=1, default=str))
            print(f"[loop][ab] NULL FINDING recorded -> results/verdict_{a.label}.json "
                  f"(verdict=NO_REACH, landing_candidate=false)")
            return 0
        # EYE (+ optional rt/det) ONLY the affected -> changed-only symlink sub-archives
        #
        # THE ABSOLUTE READING BELONGS IN THE VERDICT (user 2026-08-03: "that can already be seen
        # from the topology -- the protons are broken, C atoms collapse, distances far too
        # short, the eye sees all of that").  He is right, and the gap is not the eye:
        # _reality_report ALREADY COMPUTES the number ("frames carrying a HARD finding: X/Y <-
        # the absolute level, not a delta") -- it stayed in the log and never reached the
        # verdict.  Every term in verdict_*.json is a DIFFERENCE, so a lever that
        # CLEANER makes, at best "not worse" and never "better".
        #
        # Here the return value is collected and stored under "absolute".  PURELY ADDITIVE:
        # no gate term, no existing verdict changes.  First see the distribution, then
        # a threshold -- the reversed order has today three times built a bar at the
        # wrong place.
        # ⚠ Applies to the AFFECTED systems, not the pool (own lesson 08-01: a
        # metric on the affected subset is not a pool value) -- the key says so.
        _abs_read = {}
        for _lbl, _src in ((off_lbl, arc_off), (on_lbl, arc_on)):
            _chg = RESULTS/f"archive_{_lbl}_chg"; shutil.rmtree(_chg, ignore_errors=True); _chg.mkdir(parents=True, exist_ok=True)
            for _rc in affected:
                _fp = Path(_src)/f"{_rc}.xyz"
                if _fp.exists():
                    try: (_chg/f"{_rc}.xyz").symlink_to(_fp.resolve())
                    except FileExistsError: pass
            _ev = eye_validate(_chg, _lbl)
            try:
                _rg = ((_ev or {}).get("reality_gap") or {})
                if _rg.get("n_frames"):
                    _abs_read["off" if _lbl == off_lbl else "on"] = {
                        "n_frames": _rg.get("n_frames"),
                        "n_hard_frames": _rg.get("n_hard_frames"),
                        "hard_frame_frac": _rg.get("hard_frame_frac")}
            except Exception as _e:
                print(f"[loop][ab] absolute reading skipped ({type(_e).__name__}: {_e})")
        if _roundtrip_enabled(a):
            for _lbl in (off_lbl, on_lbl):
                roundtrip(RESULTS/f"archive_{_lbl}_chg", _lbl, 200, a.pool)
        if not a.no_det:
            determinism(a.pool, a.config, a.on, a.off, a.nmax, on_lbl, a.det_n, arc_on)
        nw = per_system_never_worse(off_lbl, on_lbl)
        # ══ MEASURE DETERMINISM WHERE THE VERDICT DEPENDS ON IT (05.09.2026) ═══════
        #
        # `_nd_base` (:2527) is the gate's determinism exception: a system whose
        # BASE ARM does not build deterministically cannot carry a regression -- the base value
        # is ONE draw.  The exception stands 34 times in the code and protects about fourteen
        # blocking terms.  It reads `det_{base_label}.json`.
        #
        # THIS FILE NEVER ARISES IN THE A/B.  The line above calls `determinism()`
        #    exclusively for the CANDIDATE ARM.  Measured on 01.09: the exception has
        # in 2031 runs never once applied -- not because everything is deterministic
        # but because nobody ever looked.
        #
        # ⚠ AND THE SAMPLE SAT IN THE WRONG PLACE.  `determinism()` takes the HEAD of the
        # pool (`lines[:det_n]`, default 32).  TMC125903 -- the one system where
        # `pairgate6k` hung -- never stood there.  A repaired call alone would not
        # have found it.  That is why the measurement here runs on EXACTLY THE SYSTEMS that
        # are currently to be counted as a regression.
        #
        # WHY THIS IS NO SOFTENING.  Three things, and the third is new:
        #   1. Excused is only what a BYTE-EXACT REBUILD reports as nondeterministic
        # at the eye.  Nothing can be turned there.
        #   2. The exception is user logic and has always stood in the code: a base value from
        #      ONE draw is no basis for comparison.
        #   3. THE CANDIDATE ARM IS MEASURED ON THE SAME SYSTEMS.  If a system is nondeterministic
        # in the candidate but not in the base arm, then the SWITCH
        # brought the noise -- that stands as `candidate_nondeterministic` in the verdict
        #      and excuses NOTHING.  Without this half the build would be a loophole.
        #
        # ⚠ A `null -> value` IS NOT A CHANGE BUT A NEW MEASUREMENT (lesson 04.09).
        #   `_nd_base` goes from EMPTY to SET.  That is why the blocking sets BEFORE and
        # AFTER both stand in the verdict; whoever reads only the second sees an effect where a
        # switch event was.
        _det_blk = None
        if os.environ.get("LOOP_DET_ON_BLOCKERS", "0") == "1" and nw:
            _blk0 = [k for k in (_LG_FORBID_TERMS + _LG_FORBID_LOSS_TERMS)
                     if lg_feuert(nw, k)]
            _brefs = []
            for _k in _blk0:
                for _e in (nw.get(f"{_k}_refs") or []):
                    _rc = _e.get("rc") if isinstance(_e, dict) else _e
                    if isinstance(_rc, str):
                        _brefs.append(_rc)
            _brefs = sorted(set(_brefs))
            _cap = int(os.environ.get("LOOP_DET_BLOCKER_CAP", "64"))
            _use = _brefs[:_cap]
            _det_blk = {"terms_before": _blk0, "n_blocking_refs": len(_brefs),
                        "checked": _use, "truncated": len(_brefs) > _cap, "cap": _cap}
            if not _use:
                print("[loop][ab] DET-AM-BLOCKER: no blocking systems -- nothing to measure.")
            else:
                _plines = [l for l in open(a.pool)
                           if l.strip() and l.split("|", 1)[0].strip() in set(_use)]
                _fehlt = sorted(set(_use) - {l.split("|", 1)[0].strip() for l in _plines})
                _det_blk["missing_in_pool"] = _fehlt
                if _fehlt:
                    print(f"[loop][ab] ⚠ DET-AM-BLOCKER: {len(_fehlt)} blocking systems are "
                          f"not in the pool and cannot be checked: {_fehlt[:10]}")
                if _plines:
                    _dp = RESULTS/f"pool_detblk_{a.label}.txt"
                    _dp.write_text("".join(_plines))
                    print(f"[loop][ab] DET-ON-BLOCKER: {len(_plines)} blocking systems, both arms"
                          + (f"  ⚠ CAPPED at {_cap} of {len(_brefs)}"
                             if _det_blk["truncated"] else ""))
                    # ── NOT PAYING TWICE FOR A MEASUREMENT THAT ALREADY EXISTS (05.09.2026) ──
                    #    The blocking systems are by definition the HARD ones; for
                    #    `pairgate6kv` there were 13, and a double build per arm costs
                    #    hours.  If an earlier measured set covers today’s, it is
                    #    REUSED -- the question is "does this system build
                    #    identically twice?", and the answer hangs on the builder, not the
                    # occasion.  ⚠ Only if the builder signature is the same; otherwise it
                    # is an answer to a different question.
                    _mk = RESULTS/f"detblk_{a.label}.json"
                    _alt = {}
                    if _mk.exists():
                        try:
                            _alt = json.loads(_mk.read_text())
                        except Exception:
                            _alt = {}
                    _deckt = (set(_use) <= set(_alt.get("checked") or [])
                              and _alt.get("code_sig") == _code_sig()
                              and (RESULTS/f"det_{off_lbl}.json").exists()
                              and (RESULTS/f"det_{on_lbl}_blk.json").exists())
                    if _deckt:
                        _det_blk["wiederverwendet"] = True
                        print(f"[loop][ab] DET-AT-BLOCKER: existing measurement covers all "
                              f"{len(_use)} systems (same builder signature) -- not rebuilt.")
                        _db = json.loads((RESULTS/f"det_{off_lbl}.json").read_text())
                        _dc = json.loads((RESULTS/f"det_{on_lbl}_blk.json").read_text())
                    else:
                        _db = determinism(str(_dp), a.config, "", a.off, a.nmax,
                                          off_lbl, 0, arc_off)
                        _dc = determinism(str(_dp), a.config, a.on, a.off, a.nmax,
                                          f"{on_lbl}_blk", 0, arc_on)
                        _mk.write_text(json.dumps(
                            {"checked": _use, "code_sig": _code_sig(),
                             "note": "welche Systeme die Determinismusmessung am Blocker "
                                     "wirklich abgedeckt hat -- ohne diese Liste laesst sich "
                                     "eine Wiederverwendung nicht belegen."}, indent=1))
                    _ndb = set((_db or {}).get("nondeterministic_refs") or [])
                    _ndc = set((_dc or {}).get("nondeterministic_refs") or [])
                    _det_blk["nondeterministic_base"] = sorted(_ndb)
                    _det_blk["nondeterministic_candidate"] = sorted(_ndc)
                    # Nondeterministic ONLY in the candidate: the SWITCH brought that.
                    _det_blk["candidate_nondeterministic"] = sorted(_ndc - _ndb)
                    print(f"[loop][ab] DET-AT-BLOCKER: base arm nondeterministic {sorted(_ndb)} | "
                          f"candidate nondeterministic {sorted(_ndc)} | candidate ONLY "
                          f"{sorted(_ndc - _ndb)} (excuses NOTHING)")
                    nw = per_system_never_worse(off_lbl, on_lbl)
                    _blk1 = [k for k in (_LG_FORBID_TERMS + _LG_FORBID_LOSS_TERMS)
                             if lg_feuert(nw, k)]
                    _det_blk["terms_after"] = _blk1
                    print(f"[loop][ab] DET-AT-BLOCKER: blocking terms BEFORE {_blk0} -> "
                          f"AFTER {_blk1}")
        _bt = nw.get("build_tally") or {}
        if _bt:
            print("[loop][ab] BUILD TALLY per arm: "
                  + "  |  ".join(f"{k}: " + " ".join(f"{s}={n}" for s, n in sorted(v.items()))
                                 for k, v in sorted(_bt.items())))
            _to = {k: (v.get("timeout") or 0) + (v.get("oom") or 0) for k, v in _bt.items()}
            if any(_to.values()):
                print(f"[loop][ab] ⚠ TIME LIMIT: {_to} of {sum(_bt.get('cand', {}).values())} "
                      f"systems.  A timeout is LOAD-DEPENDENT, not a construction finding -- "
                      f"asymmetric timeouts stand as only_off/only_on in the byte partition "
                      f"and are otherwise attributed to the switch.")
        if not nw:
            print("[loop][ab] never-worse could not be computed (missing rows)"); return 2
        print(f"[loop][ab] AFFECTED NEVER-WORSE: n={nw['n_intersection']} valid {nw['off_n_valid']}->{nw['on_n_valid']} "
              f"cap_LOST={nw['capability_lost']} cap_gained={nw['capability_gained']} good_regr={nw['n_good_regressions']} "
              f"mean_delta={nw['mean_delta']} -> never_worse_ok={nw['never_worse_ok']} (topology_floor={nw['topology_floor_ok']})")
        if nw.get("capability_lost_refs"):   print("    CAPABILITY LOST   :", nw["capability_lost_refs"])
        if nw.get("capability_gained_refs"): print("    CAPABILITY GAINED :", nw["capability_gained_refs"])
        _print_losses(nw); _print_realism(nw); _print_det_coverage(nw); _print_eye(nw); _print_axis(nw)
        # the absolute reading: not "worse than the other arm?", but "how broken IS it?"
        _abs_out = dict(_abs_read)
        if "off" in _abs_read and "on" in _abs_read:
            _fo, _fn = _abs_read["off"]["hard_frame_frac"], _abs_read["on"]["hard_frame_frac"]
            _abs_out["hard_frame_frac_delta_all"] = round(_fn - _fo, 4)
            _abs_out["cleaner_all"] = bool(_fn < _fo)
            # ===== ON THE INTERSECTION (user decision 2026-08-05) =====
            # The reading above sums over the affected systems of EACH ARM SEPARATELY.  A
            # system that jumps from "no build" to "builds with 60 % hard frames" counts on
            # the ON side in counter AND denominator and worsens the rate -- although
            # it is strictly better than nothing at all.  That is THE SAME SHAPE as the fault
            # of 04.07., only mirrored: there a LOST build made the percentage rise
            # (len(scored) loses counter and denominator), here a GAINED one makes it fall.
            # Both times two different system sets are compared and the difference is read
            # as a quality change.
                        #
            # Gating is therefore the rate over the systems that build in BOTH arms.  That is
            # NOT a softening: the 36 forbid terms stay unchanged, and both numbers
            # stand in the verdict so nothing is hidden.  It is the same intersection
                        # arithmetic that per_system_never_worse and the historic floor already use.
            try:
                _rb = {r["refcode"]: r for r in json.load(open(RESULTS/f"rows_{off_lbl}.json"))}
                _rc = {r["refcode"]: r for r in json.load(open(RESULTS/f"rows_{on_lbl}.json"))}
                _common = [k for k in (set(_rb) & set(_rc))
                           if (_rb[k].get("n_frames") or 0) > 0 and (_rc[k].get("n_frames") or 0) > 0]
                _sum = lambda d, ks, f: sum((d[k].get(f) or 0) for k in ks)
                _nfo, _nho = _sum(_rb, _common, "n_frames"), _sum(_rb, _common, "n_hard_frames")
                _nfn, _nhn = _sum(_rc, _common, "n_frames"), _sum(_rc, _common, "n_hard_frames")
                if _nfo > 0 and _nfn > 0:
                    _io, _in = _nho / _nfo, _nhn / _nfn
                    _abs_out["intersection"] = {
                        "n_systems": len(_common),
                        "off": {"n_frames": _nfo, "n_hard_frames": _nho, "hard_frame_frac": round(_io, 4)},
                        "on": {"n_frames": _nfn, "n_hard_frames": _nhn, "hard_frame_frac": round(_in, 4)},
                        "hard_frame_frac_delta": round(_in - _io, 4)}
                    _fo, _fn = _io, _in
                    print(f"[loop][ab] ABSOLUTE on the INTERSECTION ({len(_common)} systems that build "
                          f"in BOTH arms): hard frames {_nho}/{_nfo} = {_io:.4f} -> "
                          f"{_nhn}/{_nfn} = {_in:.4f}  (delta {_in - _io:+.4f})")
                                # ===== WHERE DOES THE SHARE LIE: ON THE OLD OR ON THE NEW FRAMES? =====
                    # `absolute_not_improved` is a SHARE and thereby structurally blocks every
                    # additive completeness mechanism -- it was the only blocker of the
                    # landing of 08.08. (187 frames added: 134 clean, 53 defective).  The term
                    # mixes two statements that have nothing to do with each other:
                                 #     (a) existing frames became worse        <- a real regression
                    #     (b) frames were added, some of them hard      <- dilution
                    # (a) is already PROVEN EXCLUDED when `hard_frames_regressed` is null
                    # : this term is additivity-aware and fires exactly when the hard
                    # frames rise by MORE than frames are added (loop.py:1449).  That leaves (b) --
                    # and the decisive number for it stood nowhere: how hard are the NEW
                    # frames compared to the standing stock?  A purely additive reading, no gate term:
                    # first see the number, then argue about a threshold.
                    _dF, _dH = _nfn - _nfo, _nhn - _nho
                    _hfr = nw.get("hard_frames_regressed")
                    _added = {"n_frames_added": _dF, "n_hard_added": _dH,
                              "baseline_hard_frac": round(_io, 4),
                              # ONLY if the term was really measured.  A missing
                    # key means UNKNOWN, not "intact" -- the rule this repo
                              # already failed at on 30.07.
                              "existing_frames_proven_intact":
                                  (len(_hfr) == 0 if isinstance(_hfr, list) else
                                   (not _hfr if isinstance(_hfr, int) else None))}
                    if _dF > 0:
                        _added["hard_frac_added"] = round(_dH / _dF, 4)
                        _added["additions_cleaner_than_baseline"] = bool(_dH / _dF < _io)
                        # ⚠ OVER 100 % IS PROOF, NOT DILUTION.  More hard frames
                        # can come in as frames only if EXISTING frames have turned hard
                        # -- the same arithmetic that hard_frames_regressed rests on
                        # (loop.py:1449).  Measured on oc6vert: 120 frames added, 145 hard ones added
                        # = 120.8 %, and the term fired on 8 systems.  The two instruments
                        # must always agree here; when they do not, one of them is broken.
                        _r = _dH / _dF
                        print(f"[loop][ab]   of which NEW: {_dF} frames, {_dH} of them hard = "
                              f"{100 * _r:.1f} %  against the inventory {100 * _io:.1f} %  -> "
                              + ("⛔ OVER 100 %: more hard frames were added than "
                                 "frames exist at all -- EXISTING frames are degraded, that is "
                                 "not dilution but a regression"
                                 if _r > 1.0 else
                                 "the additions are CLEANER than the inventory" if _r < _io else
                                 "the additions are DIRTIER than the inventory -> they "
                                 "dilute the quality without touching what exists"))
                        _added["degradation_proven"] = bool(_r > 1.0)
                    elif _dF < 0:
                        print(f"[loop][ab]   {-_dF} frames GONE, {-_dH} of them hard -- subtractive, "
                              f"not additive (the forbidden terms decide whether that is allowed)")
                    _abs_out["added"] = _added
                else:
                    _abs_out["intersection"] = {"measured": False, "reason": "keine Frames auf der Schnittmenge"}
            except Exception as _e:
                _abs_out["intersection"] = {"measured": False, "reason": f"{type(_e).__name__}: {_e}"}
                print(f"[loop][ab] intersection reading not possible ({type(_e).__name__}: {_e}) "
                      f"-> the reading over ALL affected systems gates")
            _abs_out["hard_frame_frac_delta"] = round(_fn - _fo, 4)
            _abs_out["cleaner"] = bool(_fn < _fo)
            print(f"[loop][ab] ABSOLUTE (only the affected systems): hard frames "
                  f"{_abs_read['off']['n_hard_frames']}/{_abs_read['off']['n_frames']} "
                  f"({100*_fo:.1f} %) -> {_abs_read['on']['n_hard_frames']}/{_abs_read['on']['n_frames']} "
                  f"({100*_fn:.1f} %)   {'CLEANER' if _fn < _fo else ('same' if _fn == _fo else 'DIRTYER')}"
                  f"  -- no gate term, a reading")
        # ================== THE LANDING GATE (user 2026-08-04) ==================
        # never_worse_ok rewards ADDING, not IMPROVING.  An additive lever hangs frames
        # on, violates no regression term and has taken the bar -- so on the night to 04.08,
        # FOUR of FOUR landings were additive, and the hard frame share stood
        # afterwards at exactly the same 62.7 % as before.  That is Goodhart in pure form: the metric
        # was met, the goal was not.  (It was not hidden -- the 62.7 % stood in every
        # report and in every champion comment -- but they were not a GATE.)
        #
        # The rule the user drew from that, in his words: "only rewarding improving
        # anymore, rewarding better but less -- losing no isomers and also no
        # larger deviation from the CCDC floor of the best frame."
        #
        #   REWARDED   hard_frame_frac drops            less scrap
        #   ALLOWED    n_frames drops                 scrap MAY go
        #   FORBIDDEN  isomers_lost / ccdc_*_lost     no isomer, no crystal hit fewer
        #              quality_agg / tier2 / smiles_ccdc regressed
        #                                             the CCDC floor of the BEST frame
        #              capability_lost                no system loses its build
        #
        # Not gameable: deleting does lower the hard SHARE, but falls over the forbids --
        # cleangateW lowered it by 7 points and lost 3 crystal backbones and 3 isomers, pirigidW
        # removed 32 CLEAN frames and not a single hard one (1824 -> 1824).  Both would be
        # blocked here, both passed the old gate on the additive side.
        #
        # ADDITIVE to never_worse_ok, which stays unchanged: existing tools keep reading it,
        # and "more complete" stays a legitimate but SEPARATELY named goal.
        # ⚠️ THE NAMES THEMSELVES HAVE STOOD AT MODULE LEVEL SINCE 02.09. (`_LG_FORBID_TERMS`,
        #    `_LG_FORBID_LOSS_TERMS`, right before `main()`).  Reason: the reach probe
        #    runs about 700 lines BEFORE this spot and should be able to report WHICH
        #    blocking terms would fire.  A probe with its own copy of the list
        # drifts away from the gate -- exactly the mistake the probe already made
        # with the thresholds (see there: "Both bounds from the SAME source
        # as the gate").  The list is unchanged, only its place is not, and
        # the whole comment above stays where the decision happens.
        _LG_FORBID = _LG_FORBID_TERMS
        # 2026-08-04, FROM THE FORENSICS ON f8141ce3: this gate was ASYMMETRIC to
        # never_worse_ok.  The comment above says "FORBIDDEN ... capability_lost -- no
        # system loses its build"), but `build_lost` (the system DISAPPEARS entirely from
        # the build) was not in the list -- and that is exactly the failure mode of
        # 04.07.  Likewise missing was `poly_type_lost`, which per its own comment
        # catches "prism-for-octahedron = the eye-review's #1 defect" -- POCV's defect
        # VERBATIM (trans-OC-6 -> trigonal-prismatic in 54 of 55 frames).  A gate that
        # does not catch already-found damage is not a gate.  All terms here are
        # loss-side and 0 on a self-compare, so they cannot make the gate
        # unsatisfiable.
        #
        # ⛔ DELIBERATELY NOT INCLUDED: roundtrip_lost / rt_unscored.  The roundtrip axis has been
        # 30.07. dead (see roundtrip_axis_measured); hanging exactly that into a gate
        # once already made never_worse_ok UNSATISFIABLE for weeks without anyone
        # noticing.  Do not repeat.
        # `poly_became_unassessable` stands here because it measures a real loss:
        # named -> null means in 98.63 % of cases "the last realistic AND topology-
        # correct frame is gone".  The switch default is OFF, the term is then
        # always 0 and blocks nothing -- its inclusion in the list is itself
        # byte-identical.  (Measured 18.08: 23.4 % of the hard mass was invisible to EVERY
        # polyhedron threshold, because all four require non-null in both arms
        # to be measured.)
        _LG_FORBID_LOSS = _LG_FORBID_LOSS_TERMS      # names at module level, see above
        # ═══ NET INSTEAD OF NULL -- ON THE AXES THAT HAVE A GAIN SIDE (26.08.2026) ═══
        #
        # WHY.  Measured over all 197 stored pairs: 183 had pools under 5000
        # and could by the rule NEVER land.  Of the FOURTEEN with landing size, none
        # has landed -- among them:
        #
        #     unioniso10k   9771 systems     cap_LOST=  3   cap_gained=204
        #     aromrad6k     5765           cap_LOST=  2   cap_gained= 44
        #     sp3veto6k     5776           cap_LOST=  0   cap_gained= 34
        #     erdbeben10k   7105           cap_LOST=  0   cap_gained= 19
        #
        # A mechanism that helps 204 systems and hurts 3 was rejected.  That is
        # no quality assurance any more, but a gate that CANNOT say yes: about 34
        # purely loss-side terms on 6000 systems, and each one is a veto from
        # a value of 1.  A month without a landing is the consequence, not the chance.
        #
        # WHAT CHANGES.  ONLY the axes for which there is a MEASURED gain counter
        # judge from now on net: they block when the loss outweighs the
        # gain, not already at the first loss.
        #
        # ⛚ WHAT DOES NOT CHANGE, and that is the core:
        #   * NET HOLDS PER AXIS.  An isomer loss can NOT be offset against a
        # folding gain.  Otherwise it would be a mean, and a
        # mean sees no dead class (lesson of 04.08).
        #   * EVERYTHING STRUCTURAL STAYS ABSOLUTE: build_lost, poly_*, broken_regressed,
        #     hard_frames_regressed, torn_ligand_regressed, tier2_regressed,
        #     root_defects_increased, n_good_regressions, realism_*.  What breaks
        # breaks -- there is no compensation for that.
        #   * NOT GAMEABLE: scrap produces losses on the SAME axes on which it
        # claims gains.  Computed over the fourteen, five pass --
        # picop6k with 39 to 6 still fails, rightly.
        #
        # ⚠️ THE OLD VERDICT DOES NOT DISAPPEAR.  `never_worse_ok_strict` and
        #   `blocked_by_strict` stand next to it in every verdict file.  Whoever wants to know
        # what the zero-loss rule would have said reads it there -- without it this
        # change would be exactly the whitewashing forbidden here.

        def _feuert(k):
            # body has stood at MODULE LEVEL since 05.09.2026 (`lg_feuert`, above at
            # `_LG_NETTO_TERMS`).  Behaviour-identical, but callable from outside:
            # `harness/regate.py` recomputes the gate over EXISTING verdicts with
            # exactly this rule, instead of building it a second time.
            return lg_feuert(nw, k)

        _lg_block = [k for k in (_LG_FORBID + _LG_FORBID_LOSS) if _feuert(k)]
        # The strict verdict runs unchanged alongside and is written out.
        _lg_block_strict = [k for k in (_LG_FORBID + _LG_FORBID_LOSS) if (nw.get(k) or 0)]
        if nw.get("quality_agg_regressed"):
            _lg_block.append("quality_agg_regressed")
            _lg_block_strict.append("quality_agg_regressed")
        # ===== A TERM THAT CANNOT FIRE MUST NOT COUNT AS CHECKED (2026-08-12) =====
        # realism_regressed / realism_lost / realism_pillar_failed all hang on
        # realism_axis_measured (see :2008, bool(_mog["base"] and _mog["cand"])).  Measured on
        # 12.08 over the whole verdict corpus: that field is FALSE in 251 of 251 verdicts,
        # because the Mogul scorer is permanently off by user rule.  The three terms thus
        # stand structurally at 0 and read like "passed" -- exactly the mistake of 30.07 that
        # :2060 already named for the never-worse side.
        #
        # They are NOT removed here: if the axis measures again one day, they bite immediately
        # as before.  They are only honestly reported as UNMEASURED and dropped from the count
        # forbid_terms_checked taken, so that "36 forbidden terms checked" does not claim 36 where
        # 33 were checkable.  NO decision changes thereby -- the three terms never
        # fired over the whole corpus.
        _LG_REALISM_TERMS = ("realism_regressed", "realism_lost", "realism_pillar_failed")
        _lg_unmeasured = ([] if nw.get("realism_axis_measured")
                          else [k for k in _LG_REALISM_TERMS
                                if k in (_LG_FORBID + _LG_FORBID_LOSS)])
        # ===== `absolute_not_improved` COUNTED (2026-08-11, user approval) =====
        # The term has until today gated the SHARE of hard frames and thereby structurally punished
        # every mechanism that delivers COMPLETENESS -- because completeness means more
        # frames, and more frames do not dilute a share, they raise it as soon as even one
        # of the new ones is hard.  That is our stated goal, and the gate stood against it.
        #
        # ALL 21 FIRINGS REVIEWED INDIVIDUALLY (results/verdict_*.json, 11.08):
        #     8  had REAL damage (capability_lost 3..43) -- other terms block there anyway,
        #        this one was never the deciding one
        #    11  had capability_lost 0 AND hard_frames_regressed 0, so provably nothing
        #        damaged: the whole UNION family, the TPR6 family, cap10swingunion.
        #        `ligswingcshm` is the proof in pure form: ONE frame added, ONE hard among it,
        # blocked.
        #     1  `carbonylCO`: 78 frames -> 78 frames, 67 hard -> 67 hard, share 0.859 -> 0.859.
        #        IDENTICAL. Blocked because `cleaner` required strict inequality and
        #        0.859 is not smaller than 0.859.  A no-op could not land.
        #
        # TWO CHANGES, both narrow:
        # (1) Exact neutrality passes.  Whoever worsens nothing is not punished.
        # (2) The term only fires when the inventory is NOT provably untouched.
        #     `existing_frames_proven_intact` is formed two blocks above from
        #     `hard_frames_regressed` -- the additively aware term that fires exactly when
        # the hard frames rise by MORE than frames are added.  When it is
        # null, statement (a) "existing frames became worse" is PROVEN excluded,
        # and all that remains is (b) "frames were added, some of them hard" -- dilution,
        # not a regression.
        #     ⚠ `None` means UNKNOWN and does NOT count as intact.  A missing key
        # must never act like a passed test; this repo already failed exactly there on 30.07.
        #     -- it was already burned there once.
        #
        # WHAT THE GATE STILL CATCHES: capability_lost, isomers_lost, ccdc_*_lost, tier2_regressed,
        # poly_*, quality_agg_regressed, the historical floor and hard_frames_regressed itself.
        # A lever that worsens what exists does NOT pass here -- it is just not
        # punished more for additionally having built something.
        _lg_improves = bool(_abs_out.get("cleaner")) or (_abs_out.get("hard_frame_frac_delta") == 0)
        _lg_intact = (_abs_out.get("added") or {}).get("existing_frames_proven_intact")
        if not _lg_improves and _lg_intact is not True:
            _lg_block.append("absolute_not_improved")
        elif not _lg_improves:
            _abs_out["absolute_waived_stock_intact"] = True
            print("[loop][ab] ⚠ absolute_not_improved WOULD have fired but is EXEMPTED: the "
                  "inventory is provably untouched over hard_frames_regressed=0, the "
                  "risen SHARE comes only from added frames (dilution).")
        # ===== LANDING RULE #473(b) IN CODE (28.09.2026, user rule, refinement #501) =====
        # The rule "hard frames drop ABSOLUTELY, never only as a share" stood until today only
        # in memory; the exemption above (`absolute_waived_stock_intact`) let an additive
        # lever through whose siblings are as hard as their parents (pcmbid6k: share
        # 57.0 -> 56.8 %, absolutely +6754 hard frames).  What gates is the absolute number of hard
        # frames on the intersection: it must not rise.  Clean added frames stay
        # allowed (completeness), additional hard ones do not.  LOOP_LAND_ABS_HARD=0 switches
        # the term off (only for recomputations of old verdicts).
        if os.environ.get("LOOP_LAND_ABS_HARD", "1") == "1":
            _isec = _abs_out.get("intersection") or {}
            if _isec.get("off") and _isec.get("on"):
                _h_off = int(_isec["off"].get("n_hard_frames") or 0)
                _h_on = int(_isec["on"].get("n_hard_frames") or 0)
                _abs_out["hard_frames_abs"] = {"off": _h_off, "on": _h_on, "delta": _h_on - _h_off}
                if _h_on > _h_off:
                    _lg_block.append("hard_frames_abs_increased")
                    print(f"[loop][ab] ⛔ LANDING RULE #473(b): hard frames absolute {_h_off} -> {_h_on} "
                          f"(+{_h_on - _h_off}) on the intersection -- no landing, even if the "
                          f"share falls.")
            else:
                _lg_block.append("hard_frames_abs_unmeasured")
                print("[loop][ab] ⛔ LANDING RULE #473(b): absolute hard frames on the intersection "
                      "NOT measured -- unknown does not count as passed.")
        # ===== HISTORIC FLOOR (User 2026-08-04: "no old commit may be better") =====
        # WHY THIS EXISTS: `never_worse_ok` and `landing_gate` compare the candidate
        # ALWAYS only with the IMMEDIATELY previous state.  A chain of "not worse than
        # yesterday" can fall arbitrarily far below "better than five weeks ago" without
        # a single gate firing -- exactly how the regression from f8141ce3 (04.07.) lived
        # five weeks unnoticed, while every single landing in between passed its gate.
        # It was found only when someone compared by hand against an OLD state.
        #
        # The instrument for that costs almost nothing: per_system_never_worse() needs NO
        # rebuild, only two rows_*.json, and computes on the INTERSECTION -- so immune
        # to the two runs having progressed differently far.
        #
        # LOOP_HISTORIC_REF=<label>  ->  the rows_<label>.json of a frozen reference
        # state (e.g. fx_lastgood = commit 268f120a from 01.07., the last 31-flag state).
        #
        # ⛔ A TERM THAT WAS NOT MEASURED NEVER COUNTS AS PASSED.  If no reference is set
        # or the comparison is not computable (missing rows / empty intersection), the
        # verdict is INVALID, not "passed".  That is the same rule on which the gate on
        # 30.07 failed, when a silent axis read like a regression finding.
        # SEVERAL references, comma-separated -- "no old commit may be better" means
        # against EVERY relevant state, not against one.  One argument says that
        # the 01.07. state covers a lot: f8141ce3 is the ONLY subtractive commit of the
        # history, everything else is additive -- the 31-flag stand thus has everything ever
        # removed.  But the additive landings BEFORE 09.07 ran through a gate that
        # did not yet know capability_lost; capability can have been lost there without
        # anyone ever seeing it.  Therefore: a LIST, and ALL must pass.
        _HIST_FORBID = _LG_HIST_FORBID_TERMS   # at module level, see `lg_feuert` above
        _hist_refs = [r.strip() for r in os.environ.get("LOOP_HISTORIC_REF", "").split(",")
                      if r.strip()]
        _hist_out = {"refs": _hist_refs, "per_ref": [], "measured": bool(_hist_refs)}
        if not _hist_refs:
            _hist_out["reason"] = "LOOP_HISTORIC_REF nicht gesetzt -- kein historischer Boden geprueft"
            _lg_block.append("historic_ref_not_set")
        for _r in _hist_refs:
            _nwh = per_system_never_worse(_r, on_lbl)
            if _nwh is None:
                # ── D2b (07.09.2026): "rows missing" and "empty intersection" are NOT
                #    the same thing.  The first case means "the reference was never read" and
                #    must block hard; the second means "the reference is there and does not
                #    see this run" -- the same statement as `insufficient`, only with n=0.
                #    Found at symmfoldadd6k (#378): every never-worse term 0,
                #    improves_absolute true, hard_frame_frac_delta -0.0013, and the only
                #    blocking term was a 969-floor with ZERO common systems, while
                #    the second floor with 118 passed.  Pre-registration:
                #    agent_workspace/VORREGISTRIERUNG_2026_09_07_D2b_LEERE_SCHNITTMENGE.md
                _rows_da = (RESULTS/f"rows_{_r}.json").exists()
                _hist_out["per_ref"].append({
                    "ref": _r, "measured": False,
                    "reason": ("Schnittmenge leer (rows vorhanden)" if _rows_da
                               else "rows fehlen"),
                    "rows_vorhanden": bool(_rows_da),
                    "n_intersection": 0 if _rows_da else None})
                _hist_out["measured"] = False
                _lg_block.append(f"historic_unmeasurable[{_r}]")
                continue
            # ===== THE FLOOR MUST BE COMPUTED AGAINST THE CONTROL ARM (23.08.2026) ======
            #
            # WHAT WAS WRONG.  The historic floor compared ONLY the ON arm against
            # the reference.  Everything the CURRENT CHAMPION lost relative to the old state
            # was thereby attributed to the SWITCH -- although the control arm loses it
            # exactly the same.  The floor then measures not the effect of the change but
            # the difference of two eras.
            #
            # MEASURED AT `stereoff6k` (the best landing candidate we have):
            #     969 reference systems, 732 of them in the pool
            #     709 "ok" and 23 "timeout" -- IDENTICAL IN BOTH ARMS
            #     systems broken ONLY in the ON arm: NONE
            # Yet the floor reported `build_lost = 22` and blocked.  (The report was
            # already arithmetically suspicious: 22 losses at `n_intersection = 5` -- the two
            # numbers are computed over different sets.)
            #
            # THE RULE: the floor blocks only what the SWITCH costs -- i.e. only when the
            # ON arm stands WORSE against the reference than the OFF arm does against the
            # same reference.  If the change really destroys something the champion
            # already had, ON is genuinely worse than OFF and the term keeps blocking --
            # the promise stays sharp, it is only attributed to the right side.
            #
            # ⚠ FAIL-SAFE: if the control arm is not computable, the OLD, absolute
            # behaviour applies.  A missing control arm must never acquit -- the same
            # rule as everywhere else in this gate.
            _nwh_ctrl = None
            try:
                _nwh_ctrl = per_system_never_worse(_r, off_lbl)
            except Exception:
                _nwh_ctrl = None
            if _nwh_ctrl is None:
                _hb = [k for k in _HIST_FORBID if (_nwh.get(k) or 0)]
                _hist_ctrl_note = ("Kontrollarm nicht rechenbar -- absoluter Boden, "
                                   "alte strengere Regel")
            else:
                _hb = [k for k in _HIST_FORBID
                       if (_nwh.get(k) or 0) > (_nwh_ctrl.get(k) or 0)]
                _hist_ctrl_note = f"gegen Kontrollarm {off_lbl}"
            # ===== A FLOOR WITH A TINY INTERSECTION IS BLIND, NOT STRICT ========
            # (measured 27.08.2026, `harness/landing_gate_census.py` over 39 floors)
            #     n_intersection   min 2 · p25 18 · MEDIAN 40 · p75 166 · max 783
            #     under 100 systems: 25 of 39 = 64.1 %
            # The comment 30 lines above already suspected it ("22 losses at
            # n_intersection = 5 -- the two numbers are computed over different
            # sets"); here is the distribution to go with it.
            #
            # ⛔ THIS DOES NOT LOOSEN THE GATE.  A run whose floor cannot judge,
            #    STILL does not land -- it only blocks under the HONEST name.  Instead
            #    of `historic_capability_lost` (which claims the switch destroyed
            #    something) there stands `historic_insufficient`, and that points at
            #    the reference instead of the change.  Whoever reads the wrong name
            #    repairs the wrong switch -- the same lesson as today at TMC001133.
            # ⚠ The bound is the SAME 100 as for the reach (`min_required_
            #   affected`).  A second, different number would be a second convention.
            _floor_min = int(os.environ.get("LOOP_HISTORIC_MIN_N", "100"))
            _n_ref = int(_nwh.get("n_intersection") or 0)
            _duenn = _n_ref < _floor_min
            if _duenn:
                _hb = ["insufficient"]
                _hist_ctrl_note += (f" -- ABER n_intersection={_n_ref} < {_floor_min}: "
                                    f"der Boden urteilt ueber zu wenige Systeme, das "
                                    f"Verdikt zeigt auf die REFERENZ, nicht auf die "
                                    f"Aenderung")
            _hist_out["per_ref"].append({
                "ref": _r, "measured": True, "n_intersection": _nwh.get("n_intersection"),
                "insufficient": bool(_duenn), "floor_min_n": _floor_min,
                "blocked_by": _hb, "values": {k: _nwh.get(k) for k in _HIST_FORBID},
                # The control arm belongs INTO the verdict as well: otherwise it is not
                # checkable from outside why a value of 22 did not block.
                "control_arm": off_lbl, "control_note": _hist_ctrl_note,
                "control_values": ({k: _nwh_ctrl.get(k) for k in _HIST_FORBID}
                                   if _nwh_ctrl is not None else None),
                "capability_gained": _nwh.get("capability_gained"),
                "mean_delta": _nwh.get("mean_delta")})
            _lg_block += [f"historic_{k}[{_r}]" for k in _hb]
        # ── D2 (07.09.2026, user decision): may a floor BLOCK that cannot
        #    judge?  Default OFF, pre-registration in
        #    agent_workspace/VORREGISTRIERUNG_2026_09_07_D2_UNBELEGBARER_BODEN.md.
        #    Occasion: pairgate70 (#375) had EXACTLY ONE blocking term --
        #    `historic_insufficient[HIST1KV2]` with n_intersection 66 instead of 100, while
        #    the second floor with 968 systems and all terms 0 passed, and the
        #    candidate on the 66 visible systems matched the control arm NUMBER FOR NUMBER.
        _erlass = lg_boden_erlass(_hist_out["per_ref"],
                                  int(os.environ.get("LOOP_HISTORIC_MIN_N", "100")))
        if _erlass:
            _weg = ({f"historic_insufficient[{_r2}]" for _r2 in _erlass}
                    | {f"historic_unmeasurable[{_r2}]" for _r2 in _erlass})
            _lg_block = [t for t in _lg_block if t not in _weg]
            _hist_out["erlassen_insufficient"] = sorted(_erlass)
            print("[loop][ab] BODEN-ERLASS (LOOP_GATE_INSUFFICIENT_FLOOR_OK=1): "
                  f"{sorted(_erlass)} judges over too few systems and no longer blocks "
                  "more -- another, sufficiently large floor carries the verdict.")
        for _e in _hist_out["per_ref"]:
            print(f"[loop][ab] HISTORIC FLOOR [{_e['ref']}]: measured={_e['measured']} "
                  + (f"n={_e.get('n_intersection')} values={_e.get('values')}"
                     if _e["measured"] else f"({_e.get('reason')})"))
        if not _hist_refs:
            print("[loop][ab] HISTORIC FLOOR: NO reference set -> verdict INVALID, "
                  "not passed.  Set LOOP_HISTORIC_REF=HIST_268f120a[,more].")
        # ===== STICHPROBENUNTERGRENZE (User 2026-08-09) =====
        #   "under a 5000 A/B no landing may happen, so in the end for the
        #    landing there is always a 5000 A/B"
        #   "the 5000 must be firmly in the loop, in memory you forget it eventually"
        #
        # WHY THE RULE EXISTS: on 08.08 TPR6+TPR6_EARLY_TM landed on n=17,
        # measured on a 69 pool enriched exactly toward the lever's target condition
        # was.  The MECHANISM was universal (element-based, no refcode), the EVIDENCE was
        # not -- "almost SMILES-specific", so the user, and he is right: an
        # enriched small pool can by construction only show that the lever helps there,
        # where it fires.  It can NOT show that it does nothing to the rest of the world -- and
        # exactly this second half IS the never-worse promise.  The re-check on an
        # independent pool reported REACH 0/40: neither confirmation nor refutation.
        #
        # WHY IT STANDS HERE AND NOT IN MEMORY: standing repo rule
        # (feedback_enforce_in_code_not_memory, 13.07).  A discipline that only a human
        # or an agent has to remember falls out at the first long run -- the same
        # failure class like a gate hanging on a silent axis.
        #
        # WHAT IS MEASURED IS WHAT THE RUN ACTUALLY COMPARED: systems of which
        # at least one arm has a manifold.  Not the line count of the pool file -- a
        # 5000 pool of which 800 build is evidence over 800 systems.  BOTH numbers stand
        # in the verdict, so the difference never again falls under the table.
        #
        # ⚠ COUNT BYTE-IDENTICAL ONES TOO.  "The lever changes nothing here" is the
        # never-worse statement there is, and it is the real purpose of the large
        # pool.  The denominator is the COMPARISON, not `affected` -- otherwise the rule is a
        # premium on levers with wide reach instead of on broad evidence.
        #
        # ⚠ THIS DOES NOT MAKE THE GATE UNSATISFIABLE, it makes it COSTLIER: 1000 systems = 140
        # CPU-hours measured, 5000 thus about 2 h wall time at 340 parallel builds.  Small pools
        # remain allowed for diagnostics, reach probes and calibration curves -- their verdict
        # then honestly says `ok=False, sample_below_5000`, instead of reading like a landing
        # permission.  LOOP_MIN_LANDING_SAMPLE lowers the threshold ONLY for self-tests; every
        # lowering stands as a number in the verdict and the commit-msg hook reads it there.
        _LG_MIN_SAMPLE = int(os.environ.get("LOOP_MIN_LANDING_SAMPLE", "5000"))
        _n_compared = len(set(ho) | set(hn))
        try:
            _n_pool = sum(1 for _l in open(a.pool) if _l.strip())
        except OSError:
            _n_pool = 0
        # ===== SECOND THRESHOLD: THE EVIDENCE, NOT ONLY THE COMPARISON (user 12.08.) =====
        # The comment above stays right: byte-identical IS never-worse evidence, and the
        # denominator of the COMPARISON therefore stays `_n_compared`.  But it does not cover
        # a second question, and that one blew up on 12.08 at `fastArmPerm`:
        #   sample.n_compared = 5000  ->  "landing-capable width"      while  affected = 236.
        # 4764 byte-identical systems carried the statement; the decision was made over 236.  A
        # lever with 4.7 % reach thereby passed the width test.  That is not a wrong
        # denominator, it is a MISSING second one -- the rule measured the POOL and read like
        # a statement about the EVIDENCE.
        #
        # ⛚ NOT swap the denominator.  `affected >= 5000` would be unsatisfiable: TPR6 had 161,
        # fastArmPerm 236, unionclean 165.  The repo already had two structurally never-
        # opening gates (never_worse_ok, roundtrip) and they cost weeks.  So BOTH
        # thresholds, both numbers in the verdict, each with its own name in the blocker.
        #
        # UNCAL: 100 is a PROPOSAL, not a measurement.  Effect on the existing verdicts:
        #   admit  TPR6 161 · fastArmPerm 236 · unionclean 165
        #   deny   tpr6final 17  <- exactly the candidate that, alone, ever took all blocking
        #                            terms; it sits on 17 systems.
        # The user sets the real number; LOOP_MIN_LANDING_AFFECTED overrides it, and
        # every lowering stands as a number in the verdict.
        _LG_MIN_AFFECTED = int(os.environ.get("LOOP_MIN_LANDING_AFFECTED", "100"))
        _n_affected = len(affected)
        # ===== THE THRESHOLD READ THE WRONG NUMBER (26.08.2026, MEASURED) ==============
        # `affected` is the BYTE-partition: changed | only_off | only_on.  A system in
        # `only_off` does not exist in the ON arm at all -- it has no row in rows_<on>.json
        # and appears in NO term of the never-worse verdict.  The judging is done over
        # `never_worse.n_intersection` = the systems of which BOTH arms have a manifold
        # only there can a loss be measured at all.
        #
        # The gap is not a rounding artifact.  Measured on the existing verdicts:
        #     dplane6k      affected 318   judged 190   ->  40.3 % overestimate
        #     mirrortail6k  affected 1632  judged 1462  ->  10.4 %
        #     hplace6k      affected  390  judged 355  ->   9.0 %
        #     atrop10k      affected  255  judged 232  ->   9.0 %
        #     ligdof6k      affected  464  judged 428  ->   7.8 %
        #     (range over all 14 verdicts with affected >= 100: 0 to 40.3 %.)
        # For dplane6k, 118 of the 318 do not exist in the ON arm -- the threshold read them
        # as evidence although not a single term decided over them.
        #
        # ⚠ TIGHTENING, deliberately: the threshold now hangs on the number that
        #   the verdict actually carried.  BOTH numbers stay in the verdict
        #   (`n_affected` AND `n_intersection`), no denominator disappears -- the difference
        #   is also recorded as `n_affected_unjudged`, so it is never invisible again.
        # ⛚ `n_compared >= 5000` stays character for character unchanged.  It measures the
        #   WIDTH of the comparison (byte-identical is real never-worse evidence) and is meant to.
        # Effect on the inventory: at the default of 100, NO stored verdict flips --
        # smallest `n_intersection` among the passed ones is 135 (bbrefix).  The rule
        # bites only at a higher bar, and then at the right number.
        _n_judged = int((nw or {}).get("n_intersection") or 0)
        _lg_sample = {"n_compared": _n_compared, "n_pool": _n_pool,
                      "n_affected": _n_affected,
                      # THE JUDGED EVIDENCE -- the gating term.  Until 26.08 it stood
                      # in the never-worse block and was nowhere a condition.
                      "n_intersection": _n_judged,
                      "n_affected_unjudged": _n_affected - _n_judged,
                      "min_required": _LG_MIN_SAMPLE,
                      "min_required_affected": _LG_MIN_AFFECTED,
                      "ok": bool(_n_compared >= _LG_MIN_SAMPLE
                                 and _n_judged >= _LG_MIN_AFFECTED),
                      "compared_ok": bool(_n_compared >= _LG_MIN_SAMPLE),
                      "affected_ok": bool(_n_judged >= _LG_MIN_AFFECTED),
                      "env_override": bool(os.environ.get("LOOP_MIN_LANDING_SAMPLE")),
                      "env_override_affected": bool(
                          os.environ.get("LOOP_MIN_LANDING_AFFECTED"))}
        if not _lg_sample["affected_ok"]:
            _lg_block.append(
                f"affected_below_{_LG_MIN_AFFECTED}[n={_n_judged}_von_{_n_affected}]")
            print(f"[loop][ab] EVIDENZ: {_n_affected} systems were changed by the lever, "
                  f"but only {_n_judged} of them could be JUDGED "
                  f"(< {_LG_MIN_AFFECTED}); {_n_affected - _n_judged} have no manifold in "
                  f"one of the two arms and carry no term.  The remaining "
                  f"{_n_compared - _n_affected} are byte-identical -- they document "
                  f"never-worse, but they decide nothing.  NO LANDING.")
        if not _lg_sample["compared_ok"]:
            _lg_block.append(f"sample_below_{_LG_MIN_SAMPLE}[n={_n_compared}]")
            print(f"[loop][ab] SAMPLE: {_n_compared} systems compared "
                  f"(Pool {_n_pool}) < {_LG_MIN_SAMPLE} -> NO LANDING. "
                  f"Diagnosis yes, landing no (user rule 09.08.).")
            # ⚠ A POOL OF EXACTLY 5000 DOES NOT SUFFICE, and that is not the gate being harsh,
            # but arithmetic: about 3 % of every pool builds in NEITHER arm (hard failures,
            # time limit).  Measured on 10.08 on pool_full_5000 with the corrected
            # time limit: 4850 of 5000 compared -- 150 short, and no additional
            # run changes that.  Whoever wants to satisfy the rule on a 5000 pool
            # builds a gate that structurally never opens; this repo already had two of
            # those (never_worse_ok, roundtrip) and they cost weeks.
            # The intent of the rule is WIDTH OF EVIDENCE, not the number 5000 -- so a
            # larger pool, not a softer threshold.
            if _n_pool and _n_compared >= 0.9 * _n_pool:
                print(f"[loop][ab]    ⚠ {_n_compared} of {_n_pool} is already "
                      f"{100.0*_n_compared/_n_pool:.0f} % of the pool -- the pool is too small, "
                      f"not the run bad.  Take pool_full_10000 "
                      f"(user decision 10.08.).")
        else:
            # BOTH numbers, always.  "landing-capable width" must never again rest on a
            # comparison whose decision hangs on a fraction of it.
            print(f"[loop][ab] STICHPROBE: {_n_compared} verglichene Systeme "
                  f"(pool {_n_pool}) >= {_LG_MIN_SAMPLE}, of which {_n_affected} changed by the lever "
                  f"({100.0*_n_affected/_n_compared:.1f} %), of which "
                  f"{_n_judged} JUDGED (intersection of both arms; "
                  f"{_n_affected - _n_judged} built in only one arm) -> "
                  + ("landing-capable width."
                     if _lg_sample["affected_ok"]
                     else f"comparison wide, evidence too thin (< {_LG_MIN_AFFECTED})."))
        _verdict_landing = {
            "sample": _lg_sample,
            # ===== THE LINE THAT MADE THE 11.08. EXEMPTION MOOT (fix 2026-08-12) =====
            # The exemption at :3539-3545 ("COUNTED") sets only a report flag
            # (_abs_out["absolute_waived_stock_intact"]) and prevents ONE entry in
            # _lg_block -- an entry that is filtered out here anyway
            # (k != "absolute_not_improved").  It does not touch _lg_improves.  Result:
            # exact neutrality with provably untouched inventory still fell through.
            # git blame: this line dates from 04.08, the exemption from 11.08 -- the
            # deciding line was never touched.  Measured: landing_gate.ok == false in
            # 44 of 44 verdicts, the gate has never opened.
            #
            # NOT GAMEABLE: _lg_intact is added.existing_frames_proven_intact, which hangs on
            # hard_frames_regressed == 0 on the INTERSECTION of the existing frames.  Whoever
            # deletes does not satisfy it -- then ΔF < 0 and the loss terms in
            # _LG_FORBID_LOSS (build_lost, capability_lost, poly_lost, ...) fire, plus the
            # historical floor per system.  The exemption covers exactly ONE case: the inventory
            # is provably untouched and the risen SHARE comes only from
            # hinzugefuegten Frames (Verduennung).
            "ok": bool((_lg_improves or _lg_intact is True)
                       and not [k for k in _lg_block
                                if k != "absolute_not_improved"]),
            "historic_floor": _hist_out,
            "improves_absolute": _lg_improves,
            "stock_proven_intact": (_lg_intact is True),
            "unmeasured_by": _lg_unmeasured,
            "hard_frame_frac_delta": _abs_out.get("hard_frame_frac_delta"),
            "blocked_by": _lg_block,
            # 2026-08-04: RECORD VALUES, not just names.  A gate hanging on a term
            # that was never measured or is structurally never zero reads
            # like a real regression finding (error of 30.07.).
            "blocked_by_values": {k: nw.get(k) for k in _lg_block if k in nw},
            # ===== EVERY LOSS IS ITEMISED AUTOMATICALLY (24.08.2026, User) ============
            # Until now the verdict held a NUMBER, and whoever wanted to know whether it is real
            # had to check by hand.  Yesterday I did that for `stereoff6k`:
            # of the four blockers, THREE were instrument (all four `build_lost` were
            # time limits, all four `pyramid_frame_regressed` had byte-identical
            # originals, the historical floor measured the champion time limits).
            # A number one has to open up in order to believe it belongs opened up --
            # by the TOOL, not by the patience of the reader.
            #
            # Three questions per refcode, all from fields already present, no new
            # measurement and no second denominator:
            #   status    build status in BOTH arms -- "timeout/timeout" means
            #             machine budget, "ok/timeout" means the switch makes it
            #             slower, "ok/fail" means real damage.
            #   frames    did the frame count GROW?  Then a maximum may have risen by
            #             APPENDING, without touching an existing frame.
            #   frame0    did `frame0_rmsd` move?  If NO, the original build
            #             is untouched and the loss sits on a new frame.
            # That does not replace a follow-up look -- it tells the reader WHERE to start.
            "blocked_by_diagnose": {k: v for k, v in (nw.get("loss_diagnose") or {}).items()
                                    if k in _lg_block},
            "forbid_terms_checked": (len(_LG_FORBID) + len(_LG_FORBID_LOSS) + 1
                                     - len(_lg_unmeasured)),
        }
        print(f"[loop][ab] LANDUNGSTOR: ok={_verdict_landing['ok']}  "
              f"hard_frame_frac_delta={_verdict_landing['hard_frame_frac_delta']}  "
              f"({_verdict_landing['forbid_terms_checked']} forbid terms checked"
              + (f", {len(_lg_unmeasured)} NOT MEASURABLE: {', '.join(_lg_unmeasured)}"
                 if _lg_unmeasured else "")
              + ")  blocked by: "
              + (", ".join(f"{k}={nw.get(k)}" if k in nw else k for k in _lg_block)
                 if _lg_block else "-"))
        if _lg_intact is True and not _lg_improves:
            print("[loop][ab]    ⚠ ok despite absolute_not_improved: the inventory is proven untouched over "
                  "hard_frames_regressed=0 (stock_proven_intact).")
        _verdict = {"mode": "ab", "pool": _pool_spec, "affected": len(affected), "byte_identical": len(identical),
                    # The determinism measurement at the blocker belongs IN the verdict, with both
                    # blocking sets (before/after) -- otherwise a switching operation reads like
                    # an effect.  None means: not measured, not "everything deterministic".
                    "det_am_blocker": _det_blk,
                    "changed": len(changed), "only_off": only_off[:20], "only_on": only_on[:20],
                    "affected_refs": affected[:60], "never_worse_ok": nw["never_worse_ok"], "never_worse": nw,
                    "absolute_on_affected": _abs_out, "landing_gate": _verdict_landing,
                    "s8": _reach_receipt(_pool_spec, [off_lbl, on_lbl], len(affected),
                                         loop_per_timeout())}
        # ── THE CHUNK LOSS BELONGS IN THE VERDICT (01.09.2026, measured) ─────────────
        # `torsff6k` lost `chunk2` in the ON arm (36 000 s time limit, 188 systems).
        # `chunkstat_*.json` records that and `--compare` REFUSES on it -- the
        # verdict writer here did not know the guard and wrote a file with
        # `n_compared=5736`.  Whoever reads it later sees a landing-sized result
        # and NOT that one arm has 188 systems fewer.
        # ⚠ A hole that falls exactly in the direction one likes to err in: the
        #   number looks better than the measurement is.  That is why it now stands IN
        #   the verdict, not only in a side file, and `armgleich` says it in one word.
        _cs = {}
        for _lbl_, _armname in ((off_lbl, "off"), (on_lbl, "on")):
            try:
                _p = RESULTS / f"chunkstat_rows_{_lbl_}.json"
                if _p.exists():
                    _d = json.loads(_p.read_text())
                    if int(_d.get("n_chunks_failed") or 0) > 0:
                        _cs[_armname] = {"n_chunks_failed": _d.get("n_chunks_failed"),
                                         "failed_chunks": _d.get("failed_chunks"),
                                         "n_systems_lost": _d.get("n_systems_lost")}
            except Exception:
                pass
        if _cs:
            _verdict["chunk_loss"] = _cs
            _verdict["armgleich"] = False
            _verdict["WARNUNG"] = ("Ein Augen-Chunk ist gestorben; die Arme sind NICHT gleich "
                     "besetzt.  --compare verweigert auf diesen Zeilen.  Bergung: "
                     "BEIDE Arme revalidieren, nie nur den kaputten.")
            print("[loop][ab] ⛔ VERDICT CARRIES A CHUNK LOSS: %s -- armgleich=False,"
                  "the numbers below are NOT landing-ready." % _cs)
        else:
            _verdict["armgleich"] = True
        (RESULTS/f"verdict_{a.label}.json").write_text(json.dumps(_verdict, indent=1, default=str))
        print(f"[loop][ab] VERDICT: {len(affected)} affected (eye-measured) + {len(identical)} byte-identical "
              f"(proven-safe) -> never_worse_ok={nw['never_worse_ok']}. results/verdict_{a.label}.json")
        print("[loop][ab] ♻ ABLATION-CHECK (standing discipline, user 2026-07-21): never-worse = 'better IN SUM', "
              "NOT 'only additive'. A landed root can make an OLDER champion flag redundant/destructive -> "
              "periodically run `--ablate-sweep` so every flag re-earns its place (enforce-in-code, not memory).")
        try: setup_view(a.label, affected, arc_off, arc_on)
        except Exception as _e: print(f"[loop][ansehen] view setup skipped (non-fatal): {_e}")
        return 0
    _axis = {"pool": _pool_spec, "config": a.config, "nmax": a.nmax, "config_flags": _cfg_flags,
             "quality": os.environ.get("LOOP_QUALITY", "<shipped-default>"),
             "per_timeout": loop_per_timeout(),
             "max_isomers": (a.nmax if a.nmax > 0 else 0),
             "env": _env_axis,
             "on": sorted(_norm(x) for x in a.on.split(",") if x),
             "off": sorted(_norm(x) for x in a.off.split(",") if x)}
    (RESULTS/f"axis_{a.label}.json").write_text(json.dumps(_axis, indent=1))
    print(f"[loop] AXIS on={_axis['on']} off={_axis['off']} pool={_pool_spec}")
    arc = RESULTS/f"archive_{a.label}"; shutil.rmtree(arc, ignore_errors=True)
    print(f"[loop] BUILD candidate (src={ANCHOR}, {a.config}, on={a.on}, off={a.off}) -> {arc}")
    bc = build(a.pool, arc, a.config, a.on, a.off, a.nmax, debug=a.debug, label=a.label); print("  build:", bc)
    # ===== THE PILLARS RUN CONCURRENTLY ========================================================
    # They are INDEPENDENT READERS of one archive, each writing its own file.  Running them one after
    # another made the wall-clock their SUM when it could be their MAX.  Measured on n_det (after the
    # 22 min build): eye 11, round-trip 15, detectors 6, determinism 30, mogul 97 -> 159 min serial,
    # ~97 concurrent.  Not one byte of output changes; only the waiting does.
    # (The determinism replica is a separate archive, so it too can run alongside.)
    from concurrent.futures import ThreadPoolExecutor as _PTP
    _pillars = {}
    with _PTP(max_workers=5) as _pex:
        _pillars["eye"] = _pex.submit(eye_validate, arc, a.label)
        # ROUNDTRIP DEACTIVATED BY DEFAULT (User 2026-07-15 after a 935 GB LEAK): rt_topo (the xyz2mol
        # round-trip pillar) HANGS -- it spins a large ProcessPool at 99.9% CPU that never finishes and
        # leaks memory unbounded (measured: 191 stuck workers, 466+424+84 GB, running 1.7 days with NO
        # output file).  It crashed the box's headroom.  Like mogul it is now OPT-IN only
        # (LOOP_ENABLE_ROUNDTRIP=1), so it can never auto-start and leak again.  The eye battery +
        # structural never-worse (additive fixes only ADD frames) are the landing gate; round-trip was
        # already the pillar the RESUMEs disabled with --no-roundtrip everywhere.
        if _roundtrip_enabled(a):
            _pillars["rt"] = _pex.submit(roundtrip, arc, a.label, 200, a.pool)
        if not a.no_detectors: _pillars["det"] = _pex.submit(detectors, arc, a.label, a.pool)
        # MOGUL DEACTIVATED BY DEFAULT (User 2026-07-13): the live CCDC GeometryAnalyser is slow AND
        # fragile (hangs when the licence server is unreachable, and leaks concurrent seats on hard-kill).
        # Its role moved to OFFLINE eye-sharpening + the paper realism benchmark -- NOT the per-run gate.
        # It now runs ONLY with an explicit opt-in (LOOP_ENABLE_MOGUL=1), so it can never be forgotten
        # back into a routine run.  The eye battery (topology + MolBar + bond/angle vs CCDC distributions)
        # is the gate; --no-mogul is kept for compatibility but is now redundant.
        if os.environ.get("LOOP_ENABLE_MOGUL", "0") == "1" and not a.no_mogul:
            _pillars["mog"] = _pex.submit(mogul_realism, arc, a.label)
        if not a.no_det:
            _pillars["dchk"] = _pex.submit(determinism, a.pool, a.config, a.on, a.off,
                                           a.nmax, a.label, a.det_n, arc)
        print(f"[loop] PILLARS running concurrently: {sorted(_pillars)}")
        _res = {k: f.result() for k, f in _pillars.items()}

    # ===== THE GATE (topology-first via the eye) — decides never-worse =====
    print("[loop] GATE = eye.py validate (MolBar-topology + Polya + bond/angle + realism; RMSD demoted)")
    gate = _res["eye"]
    # THE HONEST LEDGER (2026-07-10): the eye's "81/108" is 81 of the COMPARABLE systems; it excludes
    # 1 formula-mismatch and never sees the systems that TIMED OUT (no archive to measure).  Reporting
    # 81/108 flatters capability against the ambition, which is 120 attempted.  Carry the build tally
    # so attempted / built / timeout is visible next to the topology count.
    if isinstance(bc, dict):
        _att = bc.get("n", 0); _tmo = bc.get("timeout", 0); _emp = bc.get("empty", 0)
        _fal = bc.get("fail", 0); _blt = bc.get("ok", 0)
        gate["build_ledger"] = {"attempted": _att, "built": _blt, "timeout": _tmo,
                                "empty": _emp, "fail": _fal}
        print(f"    build_ledger: {_att} attempted -> {_blt} built "
              f"({_tmo} timeout, {_emp} empty, {_fal} fail) -- capability is measured against "
              f"{_att} attempted, not just the comparable subset")
    for k in ("manifold_gate_mean","manifold_gate_sum","n_incomplete_manifolds","manifolds_zero_broken",
              "topology_correct_frame_exists","construction_gap_no_valid","isomer_completeness_gap","valid_beats_champion"):
        if k in gate: print(f"    {k}: {gate[k]}")
    # HARDENED never-worse: with --baseline <label> compare per-system (not just the mean) so a
    # net-positive change that BREAKS individual systems cannot pass hidden behind a lower mean.
    if a.baseline:
        nw = per_system_never_worse(a.baseline, a.label)
        if nw:
            gate["per_system_vs_baseline"] = nw
            print(f"[loop] CAPABILITY NEVER-WORSE vs '{a.baseline}': "
                  f"n={nw['n_intersection']} valid {nw['off_n_valid']}->{nw['on_n_valid']} "
                  f"cap_LOST={nw['capability_lost']} cap_gained={nw['capability_gained']} | "
                  f"good_regressions={nw['n_good_regressions']} "
                  f"severe={nw['n_severe_regression']}(cosmetic {nw['n_severe_cosmetic']}) "
                  f"mean_delta={nw['mean_delta']} -> never_worse_ok={nw['never_worse_ok']} "
                  f"(topology_floor={nw['topology_floor_ok']})")
            if nw["capability_lost_refs"]:
                print("    CAPABILITY LOST (working build regressed):", nw["capability_lost_refs"])
            if nw["capability_gained_refs"]:
                print("    CAPABILITY GAINED (newly-working build):", nw["capability_gained_refs"])
            _print_losses(nw); _print_realism(nw); _print_det_coverage(nw); _print_eye(nw); _print_axis(nw)
            if nw["worst_regressions"]:
                print("    worst gate rises:", nw["worst_regressions"][:5])
        else:
            print(f"[loop] PER-SYSTEM NEVER-WORSE: baseline rows_{a.baseline}.json not found (run OFF first)")
    rt = _res.get("rt") or ""   # empty when --no-roundtrip; a reporting line must never kill a run
    if not rt:
        print("[loop] ROUND-TRIP: skipped (--no-roundtrip)")
    elif rt.startswith("PILLAR_DEAD"):
        print(f"[loop] ⛔ ROUND-TRIP PILLAR DEAD -- it is NOT measuring anything: {rt[:200]}")
    else:
        print("[loop] ROUND-TRIP topology:", rt.splitlines()[-1] if rt.strip() else "(none)")
    det = _res.get("det", "skipped")
    _xtb_on = "ON" if int(os.environ.get("LOOP_DETECT_XTB", "0")) else "OFF (deliberate: xtb is expensive)"
    print(f"[loop] DETECTORS (informational aggregate; xtb axis {_xtb_on}; "
          f"the GATING battery is eye._frame_gate):", det)
    dchk = _res.get("dchk")
    if dchk: print("[loop] DETERMINISM:", dchk)
    mog = _res.get("mog")   # CCDC-Mogul axis ON by default (ran concurrently above)
    # A REPORTING line must never be able to kill a run.  This one did: mogul_realism was widened to
    # every frame and its return keys changed, the print was not updated, and a KeyError threw away
    # the verdict of a 2.5h full-fidelity run AFTER every measurement had already been written to
    # disk.  Print whatever the pillar returned; never index a key that may not be there.
    if mog: print("[loop] MOGUL realism (5th signal, ALL frames):", mog)
    # ===== LANDING VERDICT =====================================================================
    # never_worse_ok answers "did the TOPOLOGY gate regress?".  It is NOT a licence to land.  A fix
    # can trade topology against realism, and a one-axis gate would never see it.  So a landing needs
    # EVERY pillar actually measured, plus determinism.  If a run is too expensive, cut the SAMPLE,
    # never the AXES: fewer systems lowers confidence, fewer axes changes what "never-worse" MEANS.
    skipped = []
    if a.no_detectors: skipped.append("detectors(35-battery)")
    # CCDC-Mogul is DEACTIVATED by project decision (User 2026-07-13/14: "no Mogul, the battery is the
    # realism floor").  Its realism role is now carried by the eye BATTERY (broken_regressed +
    # battery_blind + good_regressions), which IS measured every run -> mogul-off is NOT a missing pillar
    # and must NOT block a landing.  It only blocks if EXPLICITLY run and it then failed (handled in the
    # never-worse floors).  Informational note only.
    if os.environ.get("LOOP_ENABLE_MOGUL", "0") != "1" or a.no_mogul:
        print("[loop] mogul-realism DEACTIVATED (project decision) -- realism floor = the eye battery "
              "(broken_regressed + battery_blind + good_regressions), which IS measured.")
    if a.no_roundtrip: skipped.append("roundtrip(xyz2mol)")
    # NOT a pillar: the quick(UFF) run exists only to print an RMSD-vs-CCDC comparison, and RMSD is
    # NEVER a gate (it scores wrongly-connected frames as good -- the reason this project ended up in
    # a ditch).  Requiring it for a landing made a whole extra build of the pool mandatory for a
    # number that decides nothing.  It stays available (--quick-baseline) and stays informational.
    if a.quick_baseline: pass
    if a.no_det:       skipped.append("determinism")
    if str(rt).startswith("PILLAR_DEAD"): skipped.append("round-trip(DEAD)")
    if not gate.get("eye_ok", True):    skipped.append("eye-validate(FAILED)")
    if isinstance(dchk, dict) and dchk.get("not_compared"):
        skipped.append(f"determinism(sample shrank by {dchk['not_compared']})")
    # byte_identical is a COUNT, not a bool -- `if dchk["byte_identical"]` would be green on 1/105.
    det_ok = True if dchk is None else bool(
        isinstance(dchk, dict) and dchk.get("n", 0) > 0 and dchk.get("nondeterministic", 1) == 0)
    nw_ok = bool(gate.get("per_system_vs_baseline", {}).get("never_worse_ok")) if a.baseline else None
    landing_allowed = landing_verdict(skipped, det_ok, nw_ok)
    gate["pillars_skipped"] = skipped
    gate["determinism_ok"] = det_ok
    gate["landing_allowed"] = landing_allowed
    if skipped:
        print(f"[loop] ⛔ LANDING FORBIDDEN -- pillars not measured: {skipped}")
        print( "        This run is EXPLORATION, not a gate.  Re-run with every pillar before landing.")
    elif not det_ok:
        print("[loop] ⛔ LANDING FORBIDDEN -- determinism check failed (the manifold must be byte-identical)")
    else:
        print(f"[loop] LANDING ALLOWED = {landing_allowed} (all pillars measured, determinism ok, "
              f"never_worse={nw_ok})")
    eye = eye_package(arc, a.label, {}); print("[loop] EYE-PACKAGE (frame-0 vs CCDC truth):", eye)
    # ===== INFORMATIONAL ONLY — RMSD is NEVER a gate (it hides broken-topology frames) =====
    print("[loop] (informational) RMSD vs CCDC — tiebreaker column, NOT the gate")
    sc_cand = score_ccdc(arc, a.label)
    print("    rmsd:", {k:sc_cand[k] for k in ("n","p50","recall_2.0","recall_1.5")})
    sc_quick=None
    if a.quick_baseline:
        arq=RESULTS/f"archive_{a.label}_quick"; shutil.rmtree(arq, ignore_errors=True)
        print("[loop] (informational) quick(UFF) baseline"); build(a.pool, arq, "default", "", "", a.nmax)
        sc_quick = score_ccdc(arq, a.label+"_quick"); print("    quick rmsd:", {k:sc_quick[k] for k in ("n","p50","recall_2.0")})
    def _slim(s): return {k:s[k] for k in ("n","p50","recall_2.0","recall_1.5","csv")} if s else None
    verdict={"label":a.label,"src":str(ANCHOR),"build":bc,
             "GATE_eye_topology_first":gate,          # <-- the decision lives here
             "roundtrip":rt.splitlines()[-1] if rt.strip() else None,
             "determinism":dchk,
             "mogul_realism":mog,   # whatever the pillar returned; never re-index its keys here
             "eye_package":eye,"metrics":det,
             "informational_rmsd_NEVER_A_GATE":{"candidate":_slim(sc_cand),"quick":_slim(sc_quick)}}
    (RESULTS/f"verdict_{a.label}.json").write_text(json.dumps(verdict, indent=2))
    print("[loop] VERDICT (gate=eye topology-first):",
          json.dumps({k:verdict[k] for k in ("GATE_eye_topology_first","roundtrip","determinism") if k in verdict}, indent=2))
    print(f"[loop] full verdict -> {RESULTS}/verdict_{a.label}.json")

if __name__=="__main__":
    main()
