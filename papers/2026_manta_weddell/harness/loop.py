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
# (user 2026-07-05: "auf main arbeiten"); override with DELFIN_SRC for a pinned worktree.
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
    """Bau-Status je Refcode (ok / timeout / empty / fail) fuer ein Label.

    🔴 DIE LUECKE, DIE DAS SCHLIESST (gefunden 28.08.2026).  Seit dem 25.08. nimmt
    das Tor ZEITLIMITS aus `build_lost` heraus -- begruendet mit 70 von 70
    Verlusten, die alle das Zeitlimit waren und keiner ein echter Bauverlust.
    Der Abzug haengt aber an `if _cand_status`, und der wurde AUSSCHLIESSLICH aus
    `build_<label>.json` geladen.

    Ein REVALIDIERUNGS-Label (`--revalidate SRC --label DST`) BAUT NICHT.  Es hat
    darum nie eine eigene Statusdatei -- und damit fiel jeder `--compare` auf
    einem revalidierten Paar in den Fail-safe zurueck und zaehlte die Zeitlimits
    wieder voll als Faehigkeitsverlust.  Belegfall: `unioniso10k` traegt im ON-Arm
    9771 ok / 228 timeout / 1 empty, seine Statusdatei ist 171 KB gross und
    vollstaendig da -- aber `build_RVU_unioniso10k_on.json` existiert nicht, also
    wurde sie nie gelesen und `build_lost` stand auf 4.

    ⚠️ DAS IST KEINE LOCKERUNG.  Die Zeilen des RV-Labels stammen Frame fuer Frame
    aus dem Archiv des Quell-Labels; nur das AUGE hat sich geaendert, nicht der
    Bau.  Der Status des Quellarchivs IST der Status dieser Zeilen.  Wir lesen
    also die RICHTIGE Datei, statt eine falsche zu erfinden.

    ⚠️ FAIL-SAFE UNVERAENDERT: fehlt beides, kommt ein leeres dict zurueck, und
    jeder Aufrufer faellt auf das alte, strengere Verhalten -- eine fehlende
    Datei darf nie freisprechen.

    ⚠️ UND KEINE KOPIE.  Ein `build_<RV-Label>.json` anzulegen waere ein Artefakt,
    das wie ein Bauprotokoll fuer ein Label aussieht, das nie gebaut hat.  Die
    Herkunft steht stattdessen in `revalsrc_<label>.json` und wird HIER gefolgt.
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
                    print(f"[loop] Baustatus fuer '{label}' aus verdict_{_ax}.json abgeleitet "
                          f"(LOOP_COMPARE_SOURCE_EXCUSES): {len(_st)} Systeme, "
                          f"{sum(1 for v in _st.values() if v == 'timeout')} Zeitlimit")
                    return _st
                except Exception:
                    return {}
    return {}


def _quelllabel(label):
    """Welches Label hat das ARCHIV gebaut, aus dem `label`s Zeilen stammen?

    `label` selbst -- oder bei einer Revalidierung das Quell-Label aus
    `revalsrc_<label>.json`.  Dieselbe Herkunftsfolge wie in `_load_build_status`,
    nur als eigener Zweizeiler, damit sie nicht ein drittes Mal abgeschrieben wird.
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

# ===== SPUR-ERKENNUNG (Zwilling der Fassung in _ONE oben -- BEIDE pflegen) ================
# _one.py ist ein eigenstaendiges Programm und kann aus loop.py nichts importieren, also
# steht dieselbe Regel dort noch einmal.  Die Worte sind der Vertrag zwischen beiden:
# was hier als Spur gilt, schaltet dort den Build-Cache ab und wird hier in die Senke
# geschrieben.  WORTGRENZE, kein Teilstring -- gemessen ueber alle 751 DELFIN_-Variablen
# von main und DELFIN_dev faengt ein naives "SPUR in name" genau einen Fehltreffer:
# DELFIN_FFFREE_SPURIOUS_BOND, einen KONSTRUKTIONSschalter.
_TRACE_WORDS = ("TRACE", "DEBUG", "CENSUS", "ZENSUS", "SPUR")
_TRACE_EXTRA = ("LOOP_FIRE_TRACE", "_PI_DEBUG")


def _is_trace_env(k: str) -> bool:
    if k in _TRACE_EXTRA:
        return True
    if not k.startswith("DELFIN_"):
        return False
    return any(w in k.split("_") for w in _TRACE_WORDS)


def _traces_active(env) -> list:
    """Welche Spur-Variablen sind in DIESER Umgebung wirklich an?  '' und '0' zaehlen nicht."""
    return sorted(k for k, v in env.items()
                  if _is_trace_env(k) and (v or "") not in ("", "0"))


_CODE_SIG: str | None = None


def loop_per_timeout() -> int:
    """DAS Zeitlimit je System -- EINE Quelle, nicht zwei (05.09.2026).

    ⚠️ ES WAREN ZWEI, UND SIE STANDEN AUSEINANDER.  Am 09.08. wurde das Limit im
    BAUER von 900 auf 7200 s gehoben (siehe den Kommentar bei `build(...)`), aber die
    fuenf BERICHTENDEN Stellen -- `axis_*.json`, die drei `_reach_receipt`-Aufrufe und
    das Verdikt -- lasen weiter `os.environ.get("LOOP_PER_TIMEOUT", "900")`.  Ergebnis:
    jeder Lauf, der die Variable nicht selbst setzt, SCHREIBT 900 und BAUT mit 7200.

    Nachgewiesen an `pairgate6kv` am 05.09.: drei Systeme der Determinismus-Stichprobe
    liefen 4400 s und wurden nicht gekappt, waehrend `axis_pairgate6k_on.json`
    `per_timeout: 900` traegt und die Warteschlangenzeile die Variable nie setzte.

    Die Zahl ist kein Torterm (`_reach_receipt`: "rein additiv"), also aendert das
    keine Entscheidung -- es macht nur den Beleg wahr.  Und `build_lost` wird als
    "Zeitlimit" gelesen: gegen die falsche Grenze gelesen ist das eine Erzaehlung.
    """
    return int(os.environ.get("LOOP_PER_TIMEOUT", "7200"))


def _code_sig() -> str:
    """sha256 ueber den INHALT aller delfin/**/*.py -- die Identitaet des Bauers.

    Der Build-Cache in _one.py hat dieselbe Idee ueber (Pfad, mtime, Groesse).  Hier steht
    der INHALT, weil die Frage eine andere ist: der Cache darf konservativ sein (ein `touch`
    kostet einen Neubau), ein teures 5000er-Archiv soll ein `git checkout` mit identischem
    Inhalt aber NICHT entwerten.  Einmal pro Lauf gerechnet, ~200 Dateien.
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
    """Die PFLICHTFELDER eines Laufs -- bisher gerechnet, gedruckt, und nie ins Urteil.

    Satz 2 der drei, die nicht vergessen werden duerfen (BAUSTELLEN §6): "Die Groesse
    wird gerechnet und nur gedruckt, nie ins Verdikt geschrieben."  `cached_total`, der
    Zensuranteil und `fire_*.json` existieren alle -- keine dieser Zahlen hat je
    `verdict_*.json` erreicht.  Wer ein Verdikt spaeter liest, kann darum NICHT
    nachpruefen, ob der Lauf ueberhaupt Reichweite hatte, wie viel aus dem Cache kam
    und wie viele Systeme in den Zeitdeckel gelaufen sind.  Genau diese drei Luecken
    haben je einen ganzen Messtag gekostet:

      Reichweite  `CHELATE_RIGID_FALLBACK` 0/24 -- erst nach 19 h Maschinenzeit sichtbar
      Cache       der "Schnellpool" vom 12.08. war `cached_total 6766/10000`, Faktor 77
      Zensur      die Arm-Deckel-Messung lag GANZ unter 900 s (305/1000 zensiert)

    Rein additiv: dieses Feld ist KEIN Torterm und aendert kein bestehendes Urteil.
    Erst die Verteilung sehen, dann eine Schranke -- nie umgekehrt.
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
            # ZENSUR: ein Timeout ist kein Messwert, sondern eine fehlende Messung.
            _a["censored_frac"] = round((_a.get("timeout", 0) + _a.get("oom", 0)) / _n, 4) if _n else None
        # FEUERSPUR: ueber die WERTE zaehlen, nie ueber den Wahrheitswert des Dicts --
        # der Tracer belegt jede gefragte Zeile mit 0 vor, ein volles Dict voller Nullen
        # heisst "gemessen und nie gelaufen" und ist das GEGENTEIL eines Treffers.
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


# Bau-Status, die eine ZENSUR sind (Maschinenbudget), kein Konstruktionsbefund: das Zeitlimit
# und -- nur unter LOOP_PER_BUILD_MEM_GB -- die Speichergrenze je System (05.10.2026).  Ohne die
# Variable kommt "oom" in keiner Statusdatei vor; jede Stelle, die bisher == "timeout" pruefte,
# verhaelt sich dann exakt wie vorher.
_CENSORED_BUILD = ("timeout", "oom")


def _tree_rss_kb(pid):
    """RSS des Prozesses samt aller Nachkommen in kB (aus /proc; 0 wenn weg)."""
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
    """Wie run(), aber mit RSS-Grenze je Bau.  Rueckgabe CompletedProcess, oder None bei
    Ueberschreitung der Grenze (Prozessgruppe getoetet).  Zeitlimit -> TimeoutExpired wie run().
    communicate() darf nach TimeoutExpired erneut gerufen werden, ohne Ausgabe zu verlieren."""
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
          # ===== DIE 128 WAR DIE BREMSE, NICHT DIE MASCHINE (2026-08-11, GEMESSEN) =====
          # Die Vorgabe stand auf 128 und war damit auf DIESER Maschine die bindende Schranke:
          #     Kerne 384  ->  Kernschranke (384-8) = 376
          #     cgroup 700G bei ~1,5 G pro Bau  ->  Speicherschranke ~466
          #     LOOP_PARALLEL-Vorgabe  ->  128        <- gewann, um Faktor 3
          # Waehrend unioniso10k mit 700 G lief, gemessen: load 169 von 384 Kernen, 1119 G RAM
          # frei, und exakt 150 Bauprozesse (128 vom Union-Lauf + 21 vom 40-G-Nebenlauf).
          # Die Maschine lief also bei rund einem Drittel, und der 10000er-Lauf hat dafuer die
          # dreifache Zeit gebraucht.
          # Dieselbe Fehlerklasse wie _BUILD_CHUNK_GB = 7.0 aus einem Docstring: eine Zahl fuer
          # eine kleinere Maschine, nie nachgemessen, und sie drosselt still.
          # Jetzt bindet, was binden soll -- Kerne und cgroup-Decke.  Die Speicherschranke bleibt
          # unangetastet (_mem_par weiter unten reduziert die Fan-out-Zahl weiterhin auf das, was
          # der Scope hergibt), ein OOM ist also nicht naeher als vorher.  Wer die alte Zahl
          # braucht, setzt LOOP_PARALLEL=128.
          # ⚠ `os.environ.get(name, "0") or DEFAULT` waere FALSCH: "0" ist ein nichtleerer String
          # und damit WAHR, das `or` greift nie, int("0") = 0 -> ThreadPoolExecutor(max_workers=0)
          # wirft, und der Lauf stirbt in der ersten Sekunde.  Genau so am 11.08. passiert.
          # Richtig ist `get(name)` ohne Vorgabe (None bei ungesetzt) und ein max(1, ...) aussen.
          parallel=max(1, min(int(os.environ.get("LOOP_PARALLEL") or 10 ** 6),
                              (os.cpu_count() or 8) - 8)),
          # ===== ZEITLIMIT PRO BAU: 900 -> 7200 (2026-08-09, GEMESSEN) =====
          # Die 900 s standen hier seit jeher ohne Begruendung.  Aus drei Laeufen, die mit
          # 21600 s liefen und daher NICHT zensiert sind (je 1000 Systeme):
          #     lpsib1k    p50  436 s   p90 3890 s   p95 7871 s   p99 19033 s
          #     ffpuck1k   p50  269 s   p90 1868 s   p95 3546 s   p99  7724 s
          #     betastr1k  p50  590 s   p90 5204 s   p95 9843 s   p99 19116 s
          #     ueber 900 s:  32,2 % / 20,3 % / 38,6 %
          # Das Limit schnitt also bei p68 bis p80 ab: ein Fuenftel bis zwei Fuenftel JEDES
          # Pools wurden in JEDEM A/B verworfen.  Sichtbar wurde es am 09.08. am 5000er, wo
          # der gemeldete p90 exakt 900,2 s war -- die Verteilung klebte am eigenen Deckel.
          #
          # WARUM DAS SCHLIMMER IST ALS FEHLENDE DATEN.  Ein Timeout trifft die beiden Arme
          # NICHT symmetrisch: ein System dicht an der Grenze faellt hier raus und dort nicht,
          # landet als only_off/only_on in der Byte-Partition und wird dem SCHALTER
          # zugeschrieben.  Und `build_lost` ist ein harter Term des Landungstors.
          #
          # 7200 s deckt p95 bis p99 der leichteren Pools und ~p97 der schweren, begrenzt die
          # Wandzeit aber weiterhin: der Lauf endet spaetestens Bulk + 2 h.  Zwei Stunden fuer
          # EIN System sind ohnehin pathologisch -- dafuer ist ein Zeitlimit da, nicht dafuer,
          # den normalen Schwanz abzuschneiden.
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
    # Hier stand `one = RESULTS/"_one.py"; one.write_text(_ONE)`.  JEDER gleichzeitig
    # laufende loop.py-Prozess schrieb dieselbe Datei -- solange der Inhalt in allen
    # Staenden identisch war, fiel das nie auf.  Sobald zwei Fassungen der Vorlage
    # gleichzeitig leben (heute: die Cache-Ausnahme als Namensmuster), ueberschreibt der
    # eine Lauf die Vorlage des anderen, und ein Bau, der genau im Schreibfenster startet,
    # liest eine HALBE Datei.  Fuenf Baulaeufe laufen gerade.
    # Der Name traegt jetzt den Fingerabdruck der Vorlage: verschiedene Staende koennen sich
    # nicht mehr begegnen, geschrieben wird nur, wenn die Datei fehlt, und dann atomar
    # (tmp + os.replace) -- eine halbe Vorlage ist damit nicht mehr moeglich.
    import hashlib as _hl
    _one_sig = _hl.sha256(_ONE.encode()).hexdigest()[:12]
    one = RESULTS/f"_one_{_one_sig}.py"
    if not one.exists():
        _tmp = RESULTS/f"_one_{_one_sig}.{os.getpid()}.tmp"
        _tmp.write_text(_ONE)
        os.replace(str(_tmp), str(one))

    # ===== BAU-PARALLELITAET GEGEN DIE CGROUP-DECKE (2026-08-06) =====
    # Dieselbe Luecke wie beim Auge, eine Phase frueher.  Der Docstring oben legt ~7 GB pro Bau
    # zugrunde ("64 workers under a 450G cap leaves ~7 GB per build -- ample"), aber NICHTS hat je
    # geprueft, ob die tatsaechliche Decke das hergibt: `parallel` haengt allein an LOOP_PARALLEL
    # und an der Kernzahl.  Gemessen: hist1k0701 mit LOOP_PARALLEL=20 in einem 120G-Scope = 6 GB
    # pro Bau, und der 01.07.-Stand (CONFORMER_SEATING, Kappe 8->24) baut mehr Konformere pro
    # System als der heutige -- OOM nach 45 min, drei Zeilen Log, kein einziges Ergebnis.
    # Der User hat die Lehre am 01.08. schon gezogen: mehr Speicher half beim vierten Mal NICHT,
    # richtig war, die ARBEIT zu verkleinern.  Also verkleinert der Loop sie jetzt selbst, statt
    # sich darauf zu verlassen, dass der Aufrufer die Decke im Kopf hat.
    # ⚠ 2026-08-09 KORRIGIERT.  Hier stand 7.0 mit dem Kommentar "die Zahl aus dem Docstring,
    # nicht geraten" -- aber der Docstring war selbst eine Schaetzung, und NIEMAND hat je
    # nachgemessen.  Gemessen an 49 laufenden Bauten: p50 0,28 G, p90 0,32 G, max 0,36 G.
    # Der Divisor war also rund 20-fach zu gross und hat die Bau-Parallelitaet in JEDEM Lauf
    # seit dem 06.08. auf ein Zwanzigstel gedrueckt: 180G-Scope -> 20 statt 400 Bauten, und
    # die Maschine lag bei 14 % Last, waehrend Messungen tagelang liefen.  Das ist dieselbe
    # Fehlerklasse wie ueberall diese Woche -- eine Zahl, die wie eine Messung aussah.
    #
    # Der OOM vom 06.08. (hist1k0701, ~6 G pro Bau) war trotzdem echt: er lief auf dem
    # 01.07.-Stand mit CONFORMER_SEATING-Kappe 8->24, der ein Vielfaches an Konformeren baut.
    # Der Spitzenbedarf haengt also am ZUSTAND und am Schwanz, nicht am Median -- deshalb
    # sitzt der Default bei 1,5 G (rund 5x der gemessene p90, mit Luft fuer den Schwanz) und
    # nicht bei 0,32.  Jeder Lauf schreibt seine eigene Verteilung nach buildmem_<label>.json;
    # LOOP_BUILD_CHUNK_GB setzt den Divisor fuer einen bewusst anders dimensionierten Lauf.
    _BUILD_CHUNK_GB = float(os.environ.get("LOOP_BUILD_CHUNK_GB", "1.5"))
    _cg = _cgroup_mem_limit_gb()
    if _cg:
        _mem_par = max(1, int(_cg * 0.8 / _BUILD_CHUNK_GB))
        if _mem_par < parallel:
            print(f"[loop] build fan-out {parallel} -> {_mem_par}: cgroup-Decke {_cg:.0f}G bei "
                  f"~{_BUILD_CHUNK_GB:.2f}G pro Bau. Ein OOM-getoetetes Archiv ist unvollstaendig, "
                  f"nicht leer -- lieber langsamer als nachtraeglich unbrauchbar.")
            # ⚠ 14.08.2026: SAGEN, WAS GEFEHLT HAETTE.  Diese Zeile hat monatelang die
            # Parallelitaet gedrittelt und dabei nur mitgeteilt, DASS sie es tut.  Wer
            # den Lauf startet, sieht die Kernzahl nicht und rechnet den noetigen Deckel
            # nicht im Kopf aus -- der Zensus stand deshalb per Vorgabe auf 80G = 42
            # Bauten.  Der Divisor ist die OOM-Reserve und bleibt; was fehlt, ist der
            # DECKEL, und der kostet nichts, solange RAM frei ist.
            _need = _BUILD_CHUNK_GB * parallel / 0.8
            print(f"[loop]    -> fuer die vollen {parallel} Bauten braeuchte es "
                  f"--mem {_need:.0f}G (capped.sh) statt {_cg:.0f}G. Der Divisor ist die "
                  f"OOM-Reserve, nicht der Fehler: NICHT ihn senken, den Deckel heben.")
            parallel = _mem_par
    items=[]
    for ln in open(pool):
        ln=ln.strip()
        if not ln: continue
        rid, smi = (ln.split("|",1)+[""])[:2] if "|" in ln else (ln.split()[0], ln.split()[0])
        items.append((rid, smi or rid))
    if nsystems and nsystems > 0 and len(items) > nsystems:
        # ⛔ 2026-08-18: DIE KOPFSCHEIBE WAR STABIL, ABER KEINE STICHPROBE — und sie hat
        #    lebende Achsen deterministisch getoetet.
        #
        #    Der alte Kommentar sagte: "the pools are in a fixed order, so the first n are a
        #    stable sample".  Stabil ja, Stichprobe nein.  GEMESSEN: pool_6000,
        #    pool_full_10000 und pool_full_1000 haben ALLE DIESELBEN ersten 24 Eintraege
        #    (24 von 24 identisch).  Jede Reichweitensonde des Projekts prueft also seit
        #    jeher denselben festen Testsatz.
        #
        #    Folge: ein Mechanismus mit Minderheitspopulation faellt NICHT mit einer
        #    Wahrscheinlichkeit durch, sondern IMMER.  Beispiel vom selben Tag:
        #    _stereocenter_enum haengt in 436 von 9598 Systemen (4,54 %) Frames an --
        #    von den 24 Sondensystemen trifft es GENAU EINES.  `stereoff6k` starb an
        #    "REACH 0/24", und ein Neustart haette dasselbe Ergebnis geliefert.
        #
        #    KORREKTUR: gleichmaessig ueber den GANZEN Pool ziehen statt vorne abschneiden.
        #    Bleibt vollstaendig deterministisch (kein RNG, gleiche Reihenfolge, gleiche
        #    Kosten) -- nur eben repraesentativ.  `spread=False` behaelt die Kopfscheibe
        #    fuer --nsystems, wo "die ersten n" die gewollte Bedeutung ist.
        if spread:
            _n0 = len(items)                       # VOR der Neuzuweisung merken
            _step = _n0 / float(nsystems)
            items = [items[int(i * _step)] for i in range(nsystems)]
            print(f"[loop] build: {nsystems} von {_n0} Systemen GLEICHVERTEILT gezogen "
                  f"(Schrittweite {_step:.1f}) -- keine Kopfscheibe, sonst waere die Sonde "
                  f"in jedem Lauf derselbe feste Testsatz")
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
    # ===== SPEICHERGRENZE JE SYSTEM (05.10.2026, LOOP_PER_BUILD_MEM_GB; ungesetzt = AUS) =====
    # probe20k_v2 (20000 Systeme, Champion, build-only) starb DREIMAL am OOM-Killer der
    # capped.sh-cgroup (150/450G, 120/650G, 60/700G): EIN System frass Hunderte GB, und der
    # Kernel toetete den ganzen Lauf -- auch alle Bauten, die laengst fertig waren, aber noch
    # nicht geschrieben (build_<label>.json entsteht erst am Ende).  Fuer den Freeze-Bau der
    # ganzen Batch ist das ein Blocker.
    # Mit LOOP_PER_BUILD_MEM_GB=<G> beobachtet der Elternprozess die RSS des Bauprozesses
    # (samt Nachkommen) und beendet ihn beim Ueberschreiten.  Status "oom" -- dieselbe
    # Bauform wie "timeout": keine Datei, kein Abbruch des Laufs, gezaehlt in build_<label>.json
    # und buildtime_<label>.json, und im Vergleich wie ein Zeitlimit als ZENSUR behandelt
    # (Maschinenbudget, kein Faehigkeitsverlust), aber getrennt ausgewiesen.
    # ⚠ Warum ein Waechter im Elternprozess und kein systemd-run je Bau: ein eigener
    #   --user-Scope haengt NICHT unter der capped.sh-cgroup -- er wuerde die aeussere Decke
    #   umgehen.  RLIMIT_AS bricht numpy/BLAS-Arenen lange vor der echten Last.
    # ⚠ Ungesetzt: kein "oom"-Schluessel im Tally, derselbe run()-Aufruf wie bisher --
    #   byte-identisches Verhalten.
    try:
        _mem_lim_gb = float(os.environ.get("LOOP_PER_BUILD_MEM_GB") or 0) or None
    except ValueError:
        _mem_lim_gb = None
    _oom_seen = {}
    if _mem_lim_gb is not None:
        for _tl in tallies.values():
            _tl["oom"] = 0
        tally["oom"] = 0
        print(f"[loop] SPEICHERGRENZE JE SYSTEM: {_mem_lim_gb:g} G RSS (LOOP_PER_BUILD_MEM_GB) -- "
              f"darueber Status 'oom', wie ein Zeitlimit; der Lauf geht weiter")
    statuses = {(a[3] or ""): {} for a in _arms}

    # PER-SYSTEM BUILD TIME.  Nothing in this loop recorded how long a system takes -- not in
    # the tally, not in the rows, nowhere.  So "the exotic tail is too slow" has been a task
    # for weeks with no number attached; a straggler holding 300 idle build slots was
    # invisible until somebody watched `ps`; and a speedup could not be shown to BE one.
    # User 2026-07-31: "speed schneller ist bei gleicher qualitaet auch ein gewinn" -- and it
    # is the safest kind, because byte-identical output in less time is strictly better by
    # proof, with no gate risk. Measuring it is the precondition for any of it.
    _times = {}
    _fires = {}          # (arm, rid) -> {"datei.py:zeile": treffer}; nur unter LOOP_FIRE_TRACE
    _peaks = {}          # (arm, rid) -> Spitzen-RSS des Baus in GB (immer, kostet nichts)
    # (arm, rid) -> Zaehler der beiden Ruecknahmetore (`_refine_gate.ZAEHLER`).
    # ⚠ DRITTER ANLAUF FUER DENSELBEN KANAL (01.09.2026).  (1) INFO-Protokoll: steht
    #   in 0 von 2031 Logs.  (2) auf WARNING gehoben: es erreicht UEBERHAUPT keine
    #   Bauer-Warnung das Lauf-Log, auch `mirror_enum` nicht.  (3) Zaehler in die
    #   JSON-Zeile des Bauers -- die kommt hier an, aber der Parser unten holte nur
    #   `cached`, `fire`, `peak_gb`, `status` heraus und WARF den Rest weg.  Ohne
    #   diese Zeile waere `rg` der dritte stumme Kanal gewesen, und die Null haette
    #   wieder nichts bedeutet.
    _rgs = {}

    # ===== DIE SPUR-SENKE: WO EINE SPUR ANKOMMT (26.08.2026) =============================
    # Bis heute hatte KEINE Bau-Spur ein Ziel.  Der Ausgang des Bauprozesses wird hier auf
    # genau zwei Arten gelesen:
    #   * stderr  -- nur unter `--debug <rid>` gerettet, sonst verworfen;
    #   * stdout  -- nur Zeilen, die mit "{" beginnen (die Statuszeile).
    # Alles andere faellt weg.  `DELFIN_FFFREE_PUCKER_TRACE` druckt "[pucker] ..." auf
    # stdout und "[pucker-trace] ..." ueber logging auf stderr -- gemessen an 10 wirklich
    # gebauten Systemen kam davon NICHTS an.  Die Spur stand in drei aktiven QUEUE-Zeilen
    # und lieferte nichts; das sah aus wie "die Bedingung feuert nie".
    #
    # Deshalb hier ein DATEIZIEL.  Vorgabe: sobald irgendeine Spur-Variable an ist, wandert
    # der sonst verworfene Ausgang nach results/trace_<lauf>.log, eine Zeile je Fund, mit
    # ARM und REFCODE davor -- ohne die beiden ist eine Spur ueber 6000 Systeme eine Wolke
    # ohne Adresse.  LOOP_TRACE_SINK=<pfad> legt das Ziel woandershin, LOOP_TRACE_SINK=off
    # schaltet die Senke ab.
    # ⚠ AENDERT KEINE ZAHL.  Es wird ausschliesslich geschrieben, was bisher weggeworfen
    #   wurde; kein Statuswert, kein Tally, kein Urteil haengt daran.  Jeder Fehler beim
    #   Schreiben wird geschluckt -- eine Protokollzeile darf nie einen Bau toeten.
    # ⚠ GEFILTERT UND GEDECKELT, und beides steht im Kopf der Datei: nur Zeilen mit "["
    #   (so sehen ALLE Spurzeilen von DELFIN aus, gepruefte Beispiele "[pucker] ..." und
    #   "[pucker-trace] ..."), hoechstens LOOP_TRACE_MAX_LINES je System und Arm.
    #   LOOP_TRACE_ALL=1 nimmt jede Zeile.  Wo gekuerzt wurde, steht es in der Datei --
    #   eine stille Kappe waere hier derselbe Fehler wie eine stille Spur.
    import threading as _thr
    _trace_lock = _thr.Lock()
    _trace_on = _traces_active(_benv)
    _trace_sink = None
    _trace_all = os.environ.get("LOOP_TRACE_ALL", "0") == "1"
    try:      # eine krumme Umgebungsvariable darf keinen Bau in der ersten Sekunde toeten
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
            print(f"[loop] SPUR AKTIV ({', '.join(_trace_on)}) -> {_trace_sink}  "
                  f"(Build-Cache ist fuer diese Systeme AUS -- ein Cache-Treffer baut nicht "
                  f"und kann nicht feuern)")
        except Exception as _te:
            print(f"[loop] ⚠ Spur-Senke nicht schreibbar ({type(_te).__name__}: {_te}) -- "
                  f"der Lauf geht weiter, aber die Spur ist wieder blind.")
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
            pass          # eine Protokollzeile darf nie einen Bau toeten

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
                if r is None:                      # Speichergrenze dieses Systems ueberschritten
                    _oom_seen[(a_lbl or "", rid)] = _mem_lim_gb
                    # Eine halb geschriebene Datei waere ein Archiv, das wie ein Bau aussieht.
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
            # DIE SENKE.  Vor dem stdout-Filter unten, denn genau der wirft alles weg, was
            # nicht mit "{" beginnt -- und das ist die ganze Spur.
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
                # AUCH die Nullen: ein System, das gebaut hat und NICHT getroffen wurde, ist
                # der eigentliche Befund ("hier feuert die Bedingung nicht").  Wer nur die
                # Treffer schreibt, kann hinterher wieder nicht sagen, ob der Rest gemessen
                # wurde oder gar nicht erst lief.
                (RESULTS/f"fire_{_al}.json").write_text(
                    json.dumps(_ff, indent=1, sort_keys=True))
                # ⛔ 14.08.2026: hier stand `if h` -- der Wahrheitswert des DICTS.  Weil oben
                # ausdruecklich AUCH die Nullen geschrieben werden (und der Tracer jede
                # gefragte Zeile mit 0 VORBELEGT, s. _fire_hits.setdefault), ist {"a": 0}
                # nicht leer und galt als Treffer.  Der Satz drei Zeilen darueber und die
                # Zaehlung sagten damit das Gegenteil voneinander.  Gezaehlt wird ueber die
                # WERTE -- dieselbe Korrektur wie in fire_census.report_fire.
                _hit = sorted(r for r, h in _ff.items() if any((h or {}).values()))
                print(f"[loop] FEUERSPUR {_al}: {len(_hit)} von {len(_ff)} gebauten Systemen "
                      f"treffen die Bedingung -> results/fire_{_al}.json")
            _pk = sorted(v for (l_, r), v in _peaks.items() if l_ == _k)
            if _pk:
                # DIE ZAHL, DIE DIE PARALLELITAET DECKELT -- ab jetzt gemessen statt geraten.
                (RESULTS/f"buildmem_{_al}.json").write_text(json.dumps(
                    {r: v for (l_, r), v in sorted(_peaks.items()) if l_ == _k},
                    indent=1, sort_keys=True))
                _q = lambda x: _pk[min(len(_pk) - 1, int(x * len(_pk)))]
                print(f"[loop] build mem {_al}: n={len(_pk)} p50={_q(0.5):.2f}G "
                      f"p90={_q(0.9):.2f}G p99={_q(0.99):.2f}G max={_pk[-1]:.2f}G "
                      f"(Divisor der Bremse war {_BUILD_CHUNK_GB:.2f}G)")
            # DIE RUECKNAHMETORE, SICHTBAR GEMACHT (01.09.2026).  `keep_better` gibt es
            # seit Wochen und hat in 2031 Laeufen NIE eine Zeile hinterlassen -- seine
            # Wirkung war angenommen, nie gesehen.  Hier steht sie.
            # ⚠ `gelaufen` getrennt von `getroffen`: eine Null bei `gelaufen>0` heisst
            #   "geprueft und nichts gefunden", eine Null bei `gelaufen==0` heisst
            #   "das Tor lief nicht".  Ohne die Trennung ist die Null unlesbar, und
            #   genau daran sind addroot3 und addroot4 gescheitert.
            _rg = [v for (l_, r), v in _rgs.items() if l_ == _k]
            if _rg:
                # ⚠ ALLE Schluessel drucken, die ankommen -- nicht eine feste Liste.
                #   GEMESSEN 01.09. 13:50: ich hatte `dual_parse_gelaufen` und
                #   `dual_sig_kollision` in den ZAEHLER gelegt, aber diese Zeile
                #   formatierte nur die vier `keep_*`.  Die Werte kamen an und waren
                #   trotzdem unsichtbar -- derselbe Kanalfehler wie am Vormittag, nur
                #   eine Stufe spaeter.  Eine feste Formatliste ist ein Kanal, der
                #   beim naechsten Zaehler wieder schweigt.
                _alle = sorted({kk for d in _rg for kk in d})
                _sum = {kk: sum(int(d.get(kk) or 0) for d in _rg) for kk in _alle}
                # ⚠ 08.09.2026: die feste Formatliste hat genau den Fehler wiederholt, vor dem
                #   der Kommentar darueber warnt -- `keep_better_geprueft` waere angekommen und
                #   von `_rest` (nur Nicht-`keep_`-Schluessel) wieder verschluckt worden.  Jetzt
                #   steht die GEPRUEFT-Zahl in der Zeile, und alles weitere mit `keep_`-Praefix,
                #   das die Liste nicht kennt, wird trotzdem gedruckt.
                #   WOZU: "0 zurueckgenommen von 0 geprueften" heisst "das Tor sah nie etwas"
                #   (Verdrahtung), "0 von 500 geprueften" heisst "geprueft und nichts gefunden"
                #   (Kriterium).  An genau dieser Unterscheidung ist picopret6k haengengeblieben:
                #   905 Aufrufe, 0 Ruecknahmen, und die Zahl dazwischen war unsichtbar (#392/#393).
                _keep_gezeigt = {"keep_better_zurueck", "keep_better_gelaufen",
                                 "keep_better_geprueft", "keep_all_wieder", "keep_all_gelaufen"}
                print(f"[loop] RUECKNAHMETORE {_al}: keep_better {_sum.get('keep_better_zurueck',0)} "
                      f"Frame(s) zurueckgenommen von {_sum.get('keep_better_geprueft',0)} geprueften "
                      f"in {_sum.get('keep_better_gelaufen',0)} Aufrufen | "
                      f"ADD-never-replace {_sum.get('keep_all_wieder',0)} wiederhergestellt in "
                      f"{_sum.get('keep_all_gelaufen',0)} Aufrufen "
                      f"({len(_rg)} von {len(items)} Systemen berichteten)")
                _keep_rest = {kk: vv for kk, vv in _sum.items()
                              if kk.startswith("keep_") and kk not in _keep_gezeigt}
                if _keep_rest:
                    print(f"[loop] RUECKNAHMETORE {_al} weitere Zaehler: {_keep_rest}")
                _rest = {kk: vv for kk, vv in _sum.items() if not kk.startswith("keep_")}
                if _rest:
                    print("[loop] ZAEHLER %s: %s" % (_al, "  ".join(
                        f"{kk}={vv}" for kk, vv in sorted(_rest.items()))))
            # ZENSUR LAUT SAGEN.  Ein Zeitlimit, das den normalen Schwanz abschneidet, sieht
            # in jeder Statistik danach wie ein Konstruktionsversagen aus -- und `build_lost`
            # ist ein harter Term des Landungstors.  Bis zum 09.08. stand das Limit auf 900 s
            # und traf damit 20-39 % jedes Pools, ohne dass eine Zeile es nannte.
            _n_to = tallies[_k].get("timeout", 0)
            if _n_to:
                _frac = 100.0 * _n_to / max(1, tallies[_k].get("n") or len(items))
                print(f"[loop] ⚠ ZEITLIMIT {_al}: {_n_to} Bauten ({_frac:.1f} %) am Limit von "
                      f"{per_timeout} s abgeschnitten.  Das ist ZENSUR, kein Konstruktions-"
                      f"versagen -- und sie trifft die Arme nicht symmetrisch."
                      + ("  Bei dieser Quote ist das Urteil fragwuerdig: LOOP_PER_TIMEOUT hoeher."
                         if _frac >= 10.0 else ""))
            _n_oom = tallies[_k].get("oom", 0)
            if _n_oom:
                _oo = sorted(r for (l_, r) in _oom_seen if l_ == _k)
                print(f"[loop] ⚠ SPEICHERGRENZE {_al}: {_n_oom} Bauten an {_mem_lim_gb:g} G RSS "
                      f"abgebrochen (Status 'oom', wie ein Zeitlimit ZENSUR): "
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
    """HARD, PERMANENT viewing layout (user 2026-07-16: "alles hart in der loop", "immer so das ich
    alles anschauen kann. 120 1000 alles").  After every --ab run, COPY the built manifolds into
    ANSCHAUEN/<label>/ INSIDE MANTA2 so they survive the next same-label rmtree and open trivially in
    ase gui / Mercury.  COPIES, never symlinks (durable across rebuilds).  Layout:
      alle_gebaut/                every candidate(on) manifold = the whole constructed space ("alles")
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
    # (user 2026-07-18: "mehr mein Auge einbauen um Goodhart zu fangen ... immer Augen-Pakete bauen damit
    # ich das bestaetige").  BAKED IN -> every --ab emits it; a regression the human sees where the eye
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
    try: os.chmod(vd/"anschauen.sh", 0o755)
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
    # ===== 2026-08-10: JETZT AN, ABER GEBAENDIGT (User-Entscheidung) =====
    # Der Grund fuers Einschalten: die Achse ist ein HARTER Konjunkt von never_worse_ok
    # (loop.py:1707).  Steht sie still, ist das Tor nicht streng, sondern UNERFUELLBAR -- und
    # nachgezaehlt ueber alle 595 Urteile war sie in 161 Laeufen still.  Ein Tor, das nicht
    # "ich habe nicht gemessen" sagt, sondern "nicht bestanden", ist schlimmer als keines.
    # Die stehende Regel des Users ("ein Instrument ohne zweites sagt nichts") verlangt das
    # unabhaengige Topologie-Orakel gerade beim Landen.
    #
    # WAS FRUEHER PASSIERT IST, damit es nicht wieder passiert: am 15.07. lief die Achse
    # 1,7 Tage ohne Ausgabe und leckte 935 GB; am 30.07. sass bandsAB 44 min in einem
    # ProcessPool-Deadlock (64 Worker bei 0 % CPU, Eltern in futex_wait) auf dem Weg in ein
    # 4-Stunden-Timeout -- PRO ARM, also 8 h je A/B, mit drei A/Bs dahinter in der Schlange.
    # Das war kein Chemieproblem, es war Nebenlaeufigkeit im Unterprozess.
    #
    # Gebaendigt heisst deshalb dreierlei, siehe roundtrip():
    #   * das Zeitlimit ist auf 1 h pro Arm herunter (LOOP_ROUNDTRIP_TIMEOUT), nicht 4;
    #     gerechnet wird ohnehin nur auf nmax=200 Systemen, nicht auf dem ganzen Pool
    #   * ein Timeout wird GEFANGEN statt durch den A/B durchzuschlagen -- vorher haette
    #     eine TimeoutExpired den ganzen Lauf mitgenommen
    #   * er meldet dann "NICHT GEMESSEN" und nicht "durchgefallen"
    # LOOP_ENABLE_ROUNDTRIP=0 schaltet sie weiterhin bewusst ab (Diagnoselaeufe, Eile).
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
    # ⚠ 2026-08-10: EIN TIMEOUT DARF NICHT DEN GANZEN A/B MITNEHMEN.  Hier stand ein nacktes
    # run(..., timeout=14400): schlaegt der Unterprozess in den ProcessPool-Deadlock vom
    # 30.07., wirft run() eine TimeoutExpired, die NIEMAND faengt -- und der komplette Lauf
    # stirbt nach vier Stunden, pro Arm.  Gerechnet wird auf nmax=200 Systemen, eine Stunde
    # ist dafuer reichlich; laenger ist kein langsamer Lauf mehr, sondern der Deadlock.
    _rt_to = int(os.environ.get("LOOP_ROUNDTRIP_TIMEOUT", "3600"))
    # ===== DIE INNERE FRIST SCHLAEGT DEN AEUSSEREN DECKEL (2026-08-30) ================
    # Bisher gab es nur den aeusseren Deckel, und der liefert ENTWEDER alles ODER nichts.
    # Ein einziges haengendes System (TMC100798, direkt beobachtet: 5:41 CPU, SIGALRM
    # wirkungslos weil get_tmc_mol in C rechnet) hat damit 199 fertige Messungen
    # mitgenommen -- und das Tor liest die fehlende Datei als "nicht landbar".
    # RT_DEADLINE liegt 120 s davor: rt_topo schneidet selbst ab, toetet seine Arbeiter
    # und schreibt, was fertig ist, samt Nebendatei rt_<label>.meta.json mit
    # n_requested/n_measured.  Wer die Saeule liest, sieht die Teilmessung.
    # ⚠ Wer die alte Ganz-oder-gar-nicht-Form will, setzt RT_DEADLINE=0.
    _env.setdefault("RT_DEADLINE", str(max(60, _rt_to - 120)))
    if os.environ.get("RT_DEADLINE"):
        _env["RT_DEADLINE"] = os.environ["RT_DEADLINE"]
    # ⚠ 2026-08-30: DER ZEITWAECHTER TOETETE NUR DAS KIND, NIE DEN ENKEL.
    # rt_topo.py faechert selbst ueber einen ProcessPoolExecutor auf (RT_PARALLEL,
    # Vorgabe 64).  subprocess.run(timeout=) toetet beim Ablauf den DIREKTEN
    # Unterprozess -- die 64 Arbeiter darunter erbt init und sie leben weiter.
    #
    # GEMESSEN am 30.08. nach den beiden picop6k-Armen: 128 rt_topo-Prozesse mit
    # ppid 1 auf der Maschine, seit 3 bzw. 5 Stunden.  126 davon im Zustand S,
    # zusammen 0,2 h CPU -- sie rechneten nichts, gaben aber nichts frei.  Der
    # letzte Pruefpunkt stammte aus Minute 11 des ersten Laufs.  Zwei volle Pools,
    # einer je Arm, exakt so viele wie RT_PARALLEL sagt.
    #
    # ⇒ Eigene Prozessgruppe (start_new_session) und beim Ablauf die GANZE Gruppe
    #   toeten.  Sonst hinterlaesst jeder gescheiterte Rundlauf 64 Waisen je Arm,
    #   und die naechsten Laeufe erben eine Maschine, die schon belegt ist -- der
    #   Ausfall vermehrt sich selbst.  (Aufgabe #65: 320 Waisen ueber 6 Tage.)
    import signal as _sig
    try:
        _p = subprocess.Popen(_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              text=True, env=_env, start_new_session=True)
    except Exception as _e:
        print(f"[loop][rt] ⚠ {label}: Roundtrip nicht ausfuehrbar ({type(_e).__name__}) -- "
              f"NICHT GEMESSEN.  Der Lauf geht weiter.")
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
        print(f"[loop][rt] ⚠ {label}: Roundtrip nach {_rt_to} s abgebrochen -- die Achse ist "
              f"fuer diesen Arm NICHT GEMESSEN, nicht durchgefallen.  (Bekannter Ausfall: "
              f"ProcessPool-Deadlock im Scorer, 30.07.)  Der Lauf geht weiter.")
        _pg_txt = ("Prozessgruppe mitgetoetet -- keine Waisen." if _n_killed else
                   "Prozessgruppe NICHT erreichbar -- auf Waisen pruefen: pgrep -f rt_topo.py")
        print(f"[loop][rt]    {_pg_txt}")
        return "PILLAR_TIMEOUT: %ds" % _rt_to
    except Exception as _e:
        try: os.killpg(os.getpgid(_p.pid), _sig.SIGKILL)
        except Exception: pass
        print(f"[loop][rt] ⚠ {label}: Roundtrip nicht ausfuehrbar ({type(_e).__name__}) -- "
              f"NICHT GEMESSEN.  Der Lauf geht weiter.")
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
    looked at.  User 2026-07-09: "mogul muss alle frames sehen ... es muss immer jedes frame
    getestet werden."  One CCDC process per SYSTEM (not per frame) keeps it affordable.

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
    """Der Chunk-Verlust dieses Laufs, fuer den Stempel aufbereitet.

    Liest die Beiakte, die `_eye_validate_parallel` schreibt.  Gibt ein LEERES
    dict zurueck, wenn es keine gibt -- dann war der Lauf entweder einfaedig
    (ein Chunk, der Fehlschlag steht ohnehin im rc) oder aelter als der
    27.08.2026.  Ein fehlender Schluessel im Stempel heisst darum "unbekannt",
    nicht "null verloren"; das Tor unten behandelt beides verschieden."""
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
    """Wieviel LANGSAMER laeuft ein Augen-Chunk auf DIESER Maschine gerade?

    Das Zeitbudget eines Chunks skalierte bisher nur mit seiner eigenen Byte-Last
    relativ zum Chunkmittel.  Bei gleich grossen Chunks ist dieser Quotient 1 --
    also stand das Budget fest auf 14400 s, egal ob die Maschine leer war oder mit
    472 Prozessen auf 384 Kernen lief.  Genau daran starb RVdonA am 27.08.2026.

    Der Faktor ist die Ueberbuchung (Lastmittel je Kern), auf [1, 3] beschnitten:
      * unter 1 wird NIE gekuerzt -- eine freie Maschine darf das Budget nicht
        verkleinern, sonst wuerde diese Zeile bestehende Laeufe brechen;
      * ueber 3 wird NICHT weiter verlaengert -- das waere die Falle vom 01.08.
        ("Arbeit verkleinern, nicht Ressourcen mitziehen"): ein Lauf, der bei
        dreifacher Ueberbuchung noch nicht fertig ist, gehoert in kleinere Chunks.

    EYE_TIMEOUT_FACTOR setzt den Faktor von Hand (fuer Wiederholungen eines
    Laufs, der nachweislich laenger braucht).  Faellt die Messung aus, ist der
    Faktor 1,0 -- also exakt das alte Verhalten, nie schlechter."""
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

    # ⛔ 2026-08-19: `rids[i::n]` VERTEILT NACH INDEX, NICHT NACH ARBEIT — und hat den
    #    Bodenlauf zweimal getoetet.
    #
    #    Das Auge prueft PRO FRAME und innerhalb eines Chunks SERIELL.  Die Framezahl je
    #    System streut aber um Groessenordnungen: in `archive_HIST1K_268f120a` traegt
    #    TMC112376 **21 719 Frames**, das 25-fache des zweitgroessten Systems im selben Chunk.
    #
    #    Bei `rids[i::n]` landete es bei n=24 UND bei n=48 in `chunk3` -- Chunk 3 ist bei
    #    n=48 eine Teilmenge von Chunk 3 bei n=24.  Beide Laeufe starben dort im Timeout,
    #    und der zweite war von Anfang an chancenlos: mehr Fanout hilft nicht, wenn EIN
    #    System die Chunkzeit bestimmt.
    #
    #    KORREKTUR, zwei Teile:
    #    (a) VERTEILEN NACH ARBEIT.  Dateigroesse ist ein billiger Stellvertreter fuer
    #        Frames x Atome (ein stat je Datei).  Groesste zuerst, dann jeweils in den
    #        bisher leichtesten Chunk -- klassisches greedy bin-packing, deterministisch.
    #    (b) ZEITBUDGET NACH LAST.  Ein flacher Deckel von 14 400 s bestraft genau den
    #        Chunk, der das schwerste System zog.  Das Budget skaliert jetzt mit dem
    #        Lastanteil und bleibt bei mindestens 14 400 s.
    _size = {}
    for rc in rids:
        try: _size[rc] = (pkg/f"{rc}_ON.xyz").stat().st_size
        except Exception: _size[rc] = 0
    # ===== (d) CHUNKZAHL VON DER NEBENLAEUFIGKEIT TRENNEN (31.08.2026) ================
    #
    # DIE WURZEL VON #84, und sie lag eine Ebene ueber (b) und (c).  `nchunks` war
    # ZWEI Dinge in einer Zahl: wie viele Teile das Paket bekommt UND wie viele
    # davon gleichzeitig laufen.  Diese Zahl wird oben aus dem cgroup-Deckel
    # gerechnet (`ceiling_GB * 0,6 / 5,5`) -- sie haengt also am freien SPEICHER,
    # und der haengt daran, was sonst auf der Maschine laeuft.  Folge: eine volle
    # Maschine erzwingt WENIGE und damit GROSSE Chunks -- und das Zeitbudget merkt
    # davon nichts, weil es nur mit `_load[i]/_mean` skaliert und dieser Quotient
    # bei gleich grossen Chunks immer 1 ist.
    #
    # GEMESSEN am 31.08.2026, alle auf DEMSELBEN Archiv (archive_aromrad6k_on,
    # 422 646 531 Bytes ON ueber 5765 Systeme = 73,3 KB je System):
    #   RVD_donor_aus  Lauf 1   Deckel  83G ->  8 Chunks a 52,8 MB / 716 Systeme
    #                                          -> 8 von 8 TOT bei 14400 s
    #   RVD_donor_aus  Lauf 2   Deckel 120G -> 12 Chunks a 35,2 MB / 478 Systeme
    #                                          -> 0 tot, Lauf vollstaendig
    #   RVR_ring7               Deckel 120G -> 12 Chunks a 35,2 MB -> 1 tot (der schwerste)
    #   RVR_ring7b              Deckel 193G -> 20 Chunks a 21,1 MB -> 0 tot
    #   RVD_donor_an            Deckel 130G -> 20 Chunks a 21,1 MB -> 0 tot
    # Gleiches Label, gleiches Archiv, gleicher Augenzustand, zweimal gelaufen:
    # der EINZIGE Unterschied ist die Chunkgroesse, und sie entscheidet zwischen
    # Totalverlust und fehlerfrei.  Das ist kein knapper Ueberlauf mehr, das ist ein
    # Zaun an der falschen Stelle.
    #
    # ⚠️ ZWEI DINGE, DIE DIESE ZAHLEN NICHT ERKLAEREN -- und die deshalb eigene
    #    Ursachen sind, nicht diese hier:
    #    * RVS_sp2_alt lief mit GENAU dieser Geometrie (12 Chunks a 35,2 MB) und
    #      sogar 2 % mehr Budget (14707 s) und verlor ALLE ZWOELF.  Unterschied zu
    #      den beiden sauberen Laeufen derselben Groesse: nur der Augenschalter
    #      DELFIN_EYE_SP2_DONOR_V2=1.  Der gehoert damit in eine andere Kostenklasse
    #      und braucht EYE_TIMEOUT_FACTOR, nicht kleinere Chunks.
    #    * RVBV_uni_on lief mit 36 000 s (Faktor 2,5) auf 39,3 MB je Chunk und
    #      verlor trotzdem 2 von 20.  Mehr Zeit heilt das nicht -- das ist der
    #      Haenger aus #65 (TMC100798-Klasse), gegen den nur der geteilte Nachlauf hilft.
    #    ⇒ Drei Mechanismen, nicht einer.  Diese Zeile heilt den ersten.
    #
    # DIE HEILUNG IST DIE HAUSREGEL: ARBEIT VERKLEINERN, NICHT RESSOURCEN MITZIEHEN.
    # Nicht mehr Zeit (RVBV_uni_on starb bei 36 000 s trotzdem), nicht mehr Speicher
    # (den gibt es nicht) -- sondern KLEINERE TEILE bei UNVERAENDERTER Gleichzeitigkeit.
    # Der Speicherbedarf bleibt exakt derselbe: es laufen nach wie vor hoechstens
    # `_n_par` Augenprozesse, die uebrigen warten in der Schlange.
    #
    # ⚠️ BY CONSTRUCTION NEVER WORSE: die Chunkzahl kann nur STEIGEN, nie fallen.
    #    Passt das Paket schon in `_n_par` Teile unter die Referenz, ist n unveraendert
    #    und der Lauf byte-identisch.  Fuer die Standard-Faelle oben (Deckel 120G/193G
    #    auf einem 6000er Archiv) aendert sich nichts.
    # ⚠️ REFERENZ IST GEMESSEN, NICHT GEWAEHLT.  35,2 MB je Chunk ist die groesste
    #    Groesse, bei der ein ganzer Lauf ohne Verlust durchkam (donor_aus Lauf 2,
    #    und ring7 verlor bei derselben Groesse nur seinen schwersten).  52,8 MB war
    #    Totalverlust.  36 MB liegt gerade oberhalb des belegten sicheren Punktes --
    #    damit bleibt der Standardfall (Deckel 120G, 13 Teile) EXAKT wie heute
    #    (422,6/36 = 11,7 -> 12 <= 13), und nur der Speichernotfall wird geteilt.
    # ⚠️ EIGENE FEHLMESSUNG, festgehalten: ich hatte diese Groessen zuerst mit
    #    `du -Lsm` auf den Chunkordnern gemessen und 21 statt 35 MB erhalten.  Der
    #    Code zaehlt `Path.stat().st_size` der _ON.xyz -- das Archiv hat nachweislich
    #    422 646 531 Bytes.  Haette ich die du-Zahl geeicht, waere die Referenz um
    #    Faktor 1,7 zu klein und die Zeile haette gesunde Laeufe zerteilt.
    #    Regel: eichen mit der Zahl, die der Code selbst benutzt.
    _n_par = n
    _ges = sum(_size.values())
    try: _ref_mb = float(os.environ.get("EYE_CHUNK_REF_MB", "36") or 36)
    except Exception: _ref_mb = 36.0
    _ref = int(max(1.0, _ref_mb) * 1e6)
    n = max(_n_par, -(-_ges // _ref) if _ges > 0 else _n_par)
    n = max(1, min(n, len(rids) or 1))
    if n != _n_par:
        print(f"[loop] eye: {n} Chunks a ~{_ges/1e6/n:.0f} MB bei {_n_par} gleichzeitig "
              f"(Speicherdeckel liess nur {_n_par} Teile zu, das waeren "
              f"~{_ges/1e6/_n_par:.0f} MB je Chunk -- Referenz {_ref_mb:.0f} MB)")

    _order = sorted(rids, key=lambda r: (-_size.get(r, 0), r))   # gross zuerst, Name als Tiebreak
    chunks = [[] for _ in range(n)]
    _load = [0] * n
    for rc in _order:
        j = _load.index(min(_load))
        chunks[j].append(rc)
        _load[j] += _size.get(rc, 0)
    # ⚠️ (c) DER MASCHINENFAKTOR -- die Wurzel von #84, gemessen am 27.08.2026.
    #     Das Budget oben skaliert mit der CHUNKLAST relativ zum Mittel.  Bei
    #     gleichmaessig verteilten Chunks ist dieser Quotient exakt 1, also greift
    #     die Vorgabe 14400 s -- UNABHAENGIG davon, ob die Maschine frei ist oder
    #     mit 472 Prozessen auf 384 Kernen laeuft.  Genau das ist der fehlende
    #     Term: unter Ueberlast laeuft JEDER Chunk langsamer, und keiner bekommt
    #     mehr Zeit.  RVdonA starb daran (Chunks 6 und 7, "timed out after 14400
    #     seconds", null Zeilen aus neun Chunks), RVuni lief in dieselbe Wand.
    #     Der Einwand von (b) traegt hier NICHT: dort ging es um EINEN schweren
    #     Chunk, dessen Tod die uebrigen 47 nicht kostet.  Hier sterben ALLE
    #     gleichzeitig -- das ist kein schneller Fehlschlag, das sind vier Stunden
    #     auf acht Kernen fuer null Zeilen.
    #     Gedeckelt auf 3x: mehr waere die "Ressourcen mitziehen"-Falle vom 01.08.
    chunks = [sorted(c) for c in chunks]                          # innerhalb stabil sortiert
    #    ⚠️ (b) NUR EIN SCHMALER ZUSCHLAG, KEIN GROSSZUEGIGER.  Erste Fassung skalierte
    #        voll mit der Last und haette fuer TMC112376 (85 MB allein, 7,5x die mittlere
    #        Chunklast) 90 STUNDEN ergeben; gedeckelt auf 12 h haette der Lauf ZWOELF
    #        STUNDEN auf diesen einen Chunk gewartet, bevor er die 47 fertigen mergt.
    #        Beides ist schlechter als ein schneller Fehlschlag.
    #        Richtig ist: knapper Zuschlag (max 1,5x) und der Chunk darf STERBEN -- die
    #        Isolierung unten mergt die uebrigen.  Ein Boden ueber 949 von 970 Systemen
    #        in zwei Stunden schlaegt einen ueber 970 in vierzehn.
    _mean = (sum(_load) / float(n)) or 1.0
    _mf = _eye_maschinenfaktor()
    # ⚠️ SELBSTTEST-KNOPF (31.08.2026).  EYE_TIMEOUT_FACTOR ist auf [1,0 .. 6,0]
    #    geklemmt -- der Chunktod laesst sich damit nicht in Sekunden erzwingen, und
    #    ein Zweig, den man nicht ausloesen kann, ist nicht pruefbar.  EYE_CHUNK_TIMEOUT_S
    #    setzt den Deckel DIREKT (Sekunden) und existiert AUSSCHLIESSLICH dafuer.
    #    ⛔ Nicht in Produktionszeilen verwenden: er umgeht Lastanteil UND Maschinenfaktor.
    _forced = 0
    try: _forced = int(os.environ.get("EYE_CHUNK_TIMEOUT_S", "0") or 0)
    except Exception: _forced = 0
    _tmo = [min(int(21600 * _mf), max(int(14400 * _mf), int(14400 * _mf * (_load[i] / _mean))))
            for i in range(n)]
    if _forced > 0:
        _tmo = [_forced] * n
        print(f"[loop] ⚠ EYE_CHUNK_TIMEOUT_S={_forced} s -- Deckel VON HAND gesetzt "
              f"(Selbsttest; Lastanteil und Maschinenfaktor umgangen)")
    if max(_load) > 3 * _mean:
        print(f"[loop] eye chunks nach Last verteilt: schwerster {max(_load)/1e6:.0f} MB gegen "
              f"Mittel {_mean/1e6:.0f} MB -- Zeitbudget dort {max(_tmo)} s statt 14400 s")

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
        # ⛔ 2026-08-19: EIN GESCHEITERTER CHUNK DARF NICHT 47 FERTIGE VERWERFEN.
        #    Die Zusammenfuehrung unten ueberspringt fehlende Chunks von sich aus -- aber
        #    `list(ex.map(...))` liess die TimeoutExpired aus dem Thread durch und brach die
        #    Funktion ab, BEVOR gemergt wurde.  Der Bodenlauf verlor so zweimal 47 von 48
        #    fertigen Chunks wegen eines einzigen Systems (TMC112376, 21 719 Frames).
        #    Jetzt: Fehlschlag isolieren, melden, weitermachen.  Die betroffenen Systeme
        #    fehlen dann in den rows -- der Boden rechnet ohnehin auf der SCHNITTMENGE,
        #    ein paar fehlende Systeme kosten Deckung, nicht Gueltigkeit.
        try:
            return run([PY, str(EYE), "validate", str(cdirs[i]), "ON", "--json", str(crows[i])],
                       timeout=_tmo[i])
        except Exception as _e:
            print(f"[loop] ⚠ eye chunk {i} GESCHEITERT nach {_tmo[i]} s ({type(_e).__name__}) -- "
                  f"{len(chunks[i])} Systeme fehlen in rows_{rows_path.stem}, "
                  f"die uebrigen {n-1} Chunks bleiben gueltig und werden gemergt")
            class _Failed:
                returncode = 1; stdout = ""; stderr = str(_e)
            return _Failed()
    # ⚠️ `max_workers=_n_par`, NICHT `n`: n ist die Zahl der TEILE, _n_par die Zahl der
    #    gleichzeitig laufenden.  Sind es mehr Teile als Plaetze, laufen sie in Wellen --
    #    der Speicherbedarf bleibt exakt der des Deckels, die Chunks werden kleiner.
    with ThreadPoolExecutor(max_workers=_n_par) as ex:
        rr = list(ex.map(_one, range(n)))

    # ===== EIN TOTER CHUNK WIRD GETEILT WIEDERHOLT (31.08.2026) =======================
    #
    # WARUM NICHT EINFACH MEHR ZEIT.  `RVBV_uni_on` lief bereits mit
    # EYE_TIMEOUT_FACTOR=2,5 (36 000 s) und verlor Chunk 1 und 3 trotzdem.  Ein
    # groesserer Deckel verlaengert nur die Wartezeit vor demselben Ergebnis.
    #
    # WAS AM 31.08. GEMESSEN WURDE, und was NICHT die Ursache ist:
    #   Lastverteilung  echte Chunkgroessen 22·22·22·23·23 MB -- die toten sind nicht schwerer
    #   Framezahl       verlorene 26 im Mittel gegen 22 im Archiv, Max 304 gegen 231
    #   Masse           verlorene 75 KB gegen 65 KB zufaellig
    #   Systemmuster    Schnittmenge zweier unabhaengiger Ausfaelle 21 von 200 --
    #                   bei 10 % Verlustrate erwartet man 20, also reiner Zufall
    # ⇒ Kein grosser Ausreisser, kein gemeinsames System: der tote Chunk liegt KNAPP
    #   ueber dem Budget, und die Dateigroesse trifft die Augenkosten nicht genau genug.
    #
    # DARAUS FOLGT DIE FORM DER HEILUNG.  Bei knappem Ueberlauf reicht Teilen: acht
    # Teile eines Chunks bekommen jeder das volle Budget und laufen parallel, die
    # Wandzeit bleibt also etwa dieselbe.  Und liegt es doch an EINEM pathologischen
    # System, stirbt nur dessen Achtel -- statt 485 Systemen sind 61 verloren.
    # Dasselbe Muster wie RT_DEADLINE beim Rundlauf (30.08.): lieber eine Teilmessung,
    # die sich als Teilmessung ausweist, als ein Schweigen ueber alles.
    # ⚠ Feuert NUR im Fehlerfall -- ohne toten Chunk ist dieser Block ein no-op und der
    #   Lauf byte-identisch.  EYE_CHUNK_RETRY_SPLIT=0 schaltet ihn ab.
    _lost0 = [i for i, cr in enumerate(crows)
              if not (cr.exists() and cr.stat().st_mtime > _mt[cr])]
    _extra_rows = []
    try:
        _split = int(os.environ.get("EYE_CHUNK_RETRY_SPLIT", "8"))
    except Exception:
        _split = 8
    if _lost0 and _split > 1:
        print(f"[loop] ⟳ {len(_lost0)} toter Chunk/Chunks -- Wiederholung GETEILT in je "
              f"{_split} Teile (jeder mit vollem Budget, parallel)")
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
                print(f"[loop]     ⚠ Teil {_sd.name} ebenfalls gescheitert ({type(_e).__name__})")
                class _F:
                    returncode = 1; stdout = ""; stderr = str(_e)
                return _F()
        with ThreadPoolExecutor(max_workers=max(1, min(_n_par, len(_jobs)))) as _ex2:
            rr += list(_ex2.map(_retry, _jobs))
        _extra_rows = [rp for (_s, rp, _t) in _jobs]
        _geborgen = sum(1 for rp in _extra_rows if rp.exists())
        print(f"[loop] ⟳ Wiederholung: {_geborgen} von {len(_jobs)} Teilen geschrieben")

    # ===== DEN CHUNK-VERLUST AKTENKUNDIG MACHEN (27.08.2026) ==========================
    # Bis heute wurde ein gestorbener Chunk nur GEDRUCKT ("eye chunk N GESCHEITERT").
    # Kein Code hat die Meldung je zurueckgelesen -- die Pflichtpruefung "grep -c
    # GESCHEITERT muss 0 sein" stand allein in QUEUE.txt und in einem Menschenkopf.
    #
    # 🔑 UND DER VORHANDENE WAECHTER DECKT SIE NICHT AB.  `_arm_row_skew` vergleicht die
    #    Arme GEGENEINANDER.  Sterben in BEIDEN Armen dieselben drei Chunks, ist die
    #    Schieflage exakt null, das Tor sagt "ok", und das Verdikt rechnet auf einer
    #    still gekuerzten Population -- mit `build_lost` (HARTER Verbotsterm) auf
    #    Systemen, deren Zeile nur nie geschrieben wurde.  Symmetrischer Verlust ist
    #    unsichtbarer als asymmetrischer, nicht harmloser.
    #
    # ⚠️ GEMESSEN WIRD DAS ERGEBNIS, NICHT DIE AUSNAHME: ein Chunk gilt als verloren,
    #    wenn seine rows-Datei NICHT frisch ist.  Das faengt Zeitlimit, Absturz und
    #    stillen Fehlschlag gleichermassen -- ein `except`-Zweig faengt nur, was wirft.
    _lost = [i for i, cr in enumerate(crows)
             if not (cr.exists() and cr.stat().st_mtime > _mt[cr])]
    # ⚠️ DIE LISTE WAR AUF 200 GEDECKELT UND DAMIT FUER IHREN ZWECK UNBRAUCHBAR
    #    (bemerkt 28.08. nachts am Ringfenster-Paar).  Dort gingen 481 Systeme
    #    verloren, benannt waren 200 -- und der Zweck dieser Liste ist gerade, einen
    #    GEZIELTEN Nachlauf auf genau diesen Systemen zu erlauben.  Eine Teilliste
    #    kann das nicht; sie sieht nur so aus, als koennte sie es.  Ich habe die
    #    Zahl 481 obendrein als "alle Refcodes namentlich" gelesen und musste mich
    #    korrigieren: ein Deckel, der sich nicht ausweist, ist schlimmer als keine
    #    Liste.  Kosten: 481 Refcodes sind ~4 KB -- der Deckel sparte nichts.
    # ➕ `lost_by_chunk` neu: OHNE die Zuordnung laesst sich nicht pruefen, ob zwei
    #    Arme DENSELBEN Chunk verloren haben.  Genau das war die erste Frage am
    #    Ringpaar, und sie liess sich nur ueber die (gedeckelte) Gesamtliste
    #    beantworten.
    # ⚠️ 31.08.2026: DIE WIEDERHOLUNG MUSS IN DIE BUCHFUEHRUNG.  Ohne das meldete
    #    `chunkstat` weiterhin ALLE Systeme des toten Chunks als verloren -- auch die,
    #    die der geteilte Nachlauf gerade geborgen hat.  Der Waechter wuerde dann ein
    #    Verdikt verweigern, dessen Zeilen vollstaendig sind.  Gezaehlt wird deshalb,
    #    was WIRKLICH FEHLT: die Systeme des toten Chunks MINUS die, fuer die eine
    #    frische Teil-Zeilendatei existiert.  Dieselbe Regel wie oben -- das ERGEBNIS
    #    zaehlt, nicht die Ausnahme.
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
        print(f"[loop] ⟳ {len(_geborgen_rcs)} Systeme aus toten Chunks geborgen -- "
              f"es fehlen noch {len(_lost_rcs)}")
    # Ein Chunk gilt nur noch dann als offen, wenn NACH der Wiederholung Systeme fehlen.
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
        print(f"[loop] ⛔ {len(_lost)} von {n} Augen-Chunks ohne frische Zeilen -- "
              f"{_stat['n_systems_lost']} Systeme fehlen in rows_{rows_path.stem}.  "
              f"Notiert in chunkstat_{rows_path.stem}.json; --compare verweigert darauf.")
    # merge rows (the landing-critical output)
    # ⚠️ 31.08.2026: die Teil-Zeilendateien der Wiederholung gehoeren MIT in den Merge --
    #    sonst waeren die geborgenen Systeme gezaehlt, aber nicht geschrieben.  Sie
    #    tragen keinen `_mt`-Eintrag (es gab sie vorher nicht), also zaehlt hier die
    #    blosse Existenz.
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
    # ⚠️ Doppelte ausschliessen: ein System darf nur EINE Zeile haben.  Der geteilte
    #    Nachlauf kann per Konstruktion nicht mit einem ueberlebenden Chunk ueberlappen
    #    (er laeuft nur auf toten), aber der Merge soll das nicht voraussetzen muessen.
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
    # THE SHARP EYE IS THE DEFAULT (User 2026-07-14: "alles ins Auge, alles in den Gate").  The eye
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
    # ===== DAS AUGE WAR NIE FADEN-FIXIERT (gefunden 27.08.2026) ==========================
    # Die BLAS/OpenMP-Fixierung dieser Datei steht in `_ONE` -- einem STRING-LITERAL, dem
    # Treiber fuer EINEN Bau.  Sie erreicht den Bauer und NIE das Auge.  Nachgemessen am
    # laufenden Lauf: der Augen-Chunk traegt **128 Threads** und liefert dabei 2,4 bis 3,0
    # Kerne; in seiner Prozessumgebung steht KEIN einziges *_NUM_THREADS.  Neun Chunks sind
    # also 1152 Threads auf einer Maschine, die schon 214 Bauprozesse traegt.
    # DAS IST DIE URSACHE VON #84 UND VON RVdonA: neun Chunks, vier Stunden, NULL Zeilen.
    #
    # ZWEI FOLGEN, und die zweite ist die schlimmere:
    #   (1) Tempo -- ein Chunk ueber 750 Systeme braucht mehr als vier Stunden.
    #   (2) BESTIMMTHEIT -- die Begruendung steht in dieser Datei, nur eben im Bauer-Zweig:
    #       mehrfaedige Reduktionen re-assoziieren Float-Summen, und der Konformer-Dedup
    #       entscheidet auf einer RMSD-SCHWELLE; ein Wackeln im letzten Bit kippt ein Frame
    #       hinein oder hinaus.  Der BAUER ist dagegen geschuetzt, das AUGE nicht -- und das
    #       Auge ist der Schiedsrichter jedes A/B.
    #
    # ⛔ VORGABE AUS, und das ist kein Zoegern, sondern Aufgabe #70 woertlich: "Pinning nur
    #    mit A/A-Test".  Fixieren kann Zahlen gegenueber ALLEN frueheren Laeufen verschieben
    #    (auch wenn es Nichtbestimmtheit nur ENTFERNT), und der historische Boden wurde
    #    unfixiert genommen.  Erst der A/A auf demselben Archiv sagt, ob es byte-identisch
    #    ist.  Bis dahin: bewusst einschalten, etwa beim Wiederholen eines Laufs, der am
    #    Zeitlimit gestorben ist.
    # ===== VORGABE AN, SEIT DER A/A DURCH IST (27.08.2026 15:03) ==================
    # Der A/A auf `collapse075_off` (1090 Systeme, 8 Chunks, 0 gescheiterte):
    #     unfixiert  md5 8130f1044015619a25ec6e4f08d24d14
    #     FIXIERT    md5 8130f1044015619a25ec6e4f08d24d14
    # BYTE-IDENTISCH.  Und schon davor: dieselbe unfixierte Lesung um 06:37 und um
    # 14:09 -- 7,5 Stunden, vier loop.py-Commits, andere Last, gleicher md5.
    # ⇒ Das Auge ist bestimmt, mit und ohne Fixierung.  Die Fixierung aendert
    #   NICHTS am Ergebnis und nimmt 127 von 128 Threads je Chunk weg.
    # ⚠ WAS DIE MESSUNG NICHT HERGIBT: den Tempogewinn.  53 min gegen 73 min --
    #   aber die Arme liefen bei Last 176 gegen 290.  Der Unterschied ist mit der
    #   Maschinenlast KONFUNDIERT und wird hier NICHT behauptet.  Belegt ist die
    #   Byte-Gleichheit, und die ist lastunabhaengig.
    # ⚠ EVIDENZBASIS IST EIN ARCHIV.  collapse075 hat kleine Manifolds (7,7
    #   Frames/System).  Ein Archiv mit 43 Frames/System kann andere Zahlenpfade
    #   nehmen.  Wer eine Abweichung sieht, setzt EYE_PIN_THREADS=0 und meldet es
    #   -- die Umkehrung bleibt mit einer Variablen erreichbar.
    if os.environ.get("EYE_PIN_THREADS", "1") == "1":
        for _t in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                   "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            os.environ.setdefault(_t, "1")
        os.environ.setdefault("DELFIN_DETECTOR_JOBS", "1")
    #   ISOMER_VALID_FRAME -> ein KAPUTTES Frame darf kein Isomer mehr realisieren.  AN gesetzt
    #     2026-08-11, und der Grund ist eine Zahl: **912 Systeme** lasen `ccdc_isomer_realized=true`,
    #     obwohl JEDER EINZELNE ihrer Frames kaputt war (n_broken == n_frames; nachgezaehlt auf
    #     rows_foldrev, 9586 Systeme).  Pucker 610, conf 585, arrangement 480, backbone 472 ebenso.
    #     Ein Manifold, dessen Frames alle zerrissen sind, hat das Isomer des Kristalls NICHT
    #     realisiert -- es wurde daraufgerechnet.  Solange das zaehlt, ist jede
    #     Vollstaendigkeitszahl zugunsten des Baus verzerrt, und zwar unbemerkt.
    #     Der Schalter existierte seit dem 15.07. mit der Aufschrift "EYE PRIO 1 (User): only
    #     TOPOLOGY-VALID frames may realize an isomer" (find_isomer_coverage.py:1136-1139) und stand
    #     seither auf 0.  Er hat fast einen Monat nichts getan.
    #     ⚠ ER MACHT DIE ZAHLEN SCHLECHTER.  Das ist der Zweck: sie waren zu gut.  Wer nach dem
    #     Umschalten einen Einbruch in ccdc_isomer_realized sieht, sieht keine Regression des Baus,
    #     sondern das Ende einer Gutschrift.
    #     Er steht ab jetzt in der Instrumenten-Signatur unten -- vorher konnte er veraendern, was
    #     das Auge meldet, OHNE dass eye_mismatch es bemerkt.  Genau das ist ein Monat lang moeglich
    #     gewesen.  Ueberschreibbar mit DELFIN_EYE_ISOMER_VALID_FRAME=0 fuer einen Alt-Vergleich.
    os.environ.setdefault("DELFIN_EYE_ISOMER_VALID_FRAME", "1")
    #   ON_LOCAL_GEOM -> the group-aware O/N companion (ether/amine backbone M-O-C/M-N-C must stay bent;
    #     nitrate/nitro/carboxylate/N-oxide/aromatic-N/oxo-anion/aqua-H excluded).  Silent on clean CCDC
    #     (0/275); same battery path (donor_local_geom_linear -> broken_regressed/good_regressions).
    #   LONE_PAIR -> group-16 (O/S/Se/Te) donors coordinate ONE of their two lone pairs; the SECOND is
    #     stereochemically active and must keep its free tetrahedral cone (User: "das andere nimmt Platz
    #     ein").  Flags an atom clashed into that free-lone-pair cone.  Silent 0/275 clean.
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
    # ===== DIE UEBERSTEUERUNG WAR STUMM (31.08.2026) ==================================
    # Die Zeile darueber laesst `EYE_PARALLEL` den Speicherdeckel UEBERSCHREIBEN -- und
    # das war bisher unsichtbar: die Meldung `eye fan-out 128 -> N` wird VORHER gedruckt
    # und nennt den aus dem cgroup abgeleiteten Wert.  Wer das Log liest, sieht die
    # sichere Zahl und nicht die benutzte.
    #
    # 🔴 GEFUNDEN AN DEN ZWEI WICHTIGSTEN LAEUFEN DER KAMPAGNE.  `mirrleg6k` und
    # `torsff6k` loggen beide `-> 12` bei MemoryMax=110G, haben aber je Arm ZWANZIG
    # Chunkverzeichnisse; in der Prozessumgebung steht `EYE_PARALLEL=20`.
    #     12 x 5,5 G = 66 G   das ist der Deckel mal 0,6, also MIT Reserve
    #     20 x 5,5 G = 110 G  das ist der Deckel SELBST, ohne jede Reserve
    # Genau diese Lage beschreibt der Kommentar dreissig Zeilen weiter oben: der
    # HIST1K-Lauf wurde am 05.08. ZWEIMAL in dieser Phase OOM-getoetet, nachdem er den
    # ganzen BAU ueberlebt hatte.  Der Sicherheitsfaktor 0,6 ist gegen genau das gebaut.
    #
    # ⚠️ Diese Zeile VERBIETET nichts -- die Uebersteuerung bleibt erlaubt und ist oft
    # richtig (eine kleine Paketgroesse braucht die Reserve nicht).  Sie macht die
    # Entscheidung nur SICHTBAR.  Ein Deckel, der stumm umgangen wird, ist kein Deckel.
    if _cg_gb and _eye_par > _eye_par_default:
        _implied = _eye_par * _EYE_CHUNK_GB
        print(f"[loop] ⚠ EYE_PARALLEL={_eye_par} UEBERSTEUERT den Speicherdeckel "
              f"({_eye_par_default} aus {_cg_gb:.0f}G x 0.6 / {_EYE_CHUNK_GB}G).")
        print(f"[loop]   Erwarteter Bedarf {_implied:.0f}G gegen cgroup {_cg_gb:.0f}G "
              f"= {100.0 * _implied / _cg_gb:.0f} % des Deckels"
              + ("  -- OHNE RESERVE, der 0.6-Puffer ist weg." if _implied >= _cg_gb * 0.95
                 else "."))
    # ===== DER STEMPEL MUSS VOR DER MESSUNG GENOMMEN WERDEN (23.08.2026) =====================
    # `eye_version()` stand bisher UNTEN, im `if _rows_fresh`-Zweig -- also NACH dem Validieren.
    # Ein Augenlauf ueber 10 000 Systeme dauert Stunden; wird waehrenddessen eine Datei unter
    # weddell/ oder detectors/ geaendert, lesen die bereits gestarteten Chunkprozesse WEITER den
    # alten Code (Python laedt beim Start), der Stempel unten nimmt aber den NEUEN Hash.
    # Ergebnis: Zeilen vom alten Instrument, Stempel vom neuen -- genau die Verwechslung, gegen
    # die diese Funktion gebaut wurde, nur in die andere Richtung.  Aufgefallen am 23.08., als
    # eine Augenaenderung (Augenbuendel ⑥) mitten in vier laufende Nachlesen fiel.
    # Der Fingerabdruck des Instruments ist der Stand, MIT DEM GEMESSEN WURDE -- also der zum
    # Zeitpunkt des Starts.  Ein spaeterer Hash beschreibt ein Instrument, das diese Zeilen nie
    # gesehen hat.
    _eye_ver_at_start = eye_version()
    if _eye_par > 1:
        # SPEED: fan the serial per-system validate loop across _eye_par processes; byte-identical rows.
        txt, _rows_fresh, _rc, _err = _eye_validate_parallel(pkg, rows_path, _eye_par)
    else:
        # Derselbe Maschinenfaktor wie im parallelen Zweig -- sonst stirbt der
        # serielle Pfad unter Ueberlast genau dort, wo der parallele gerettet wird.
        r = run([PY, str(EYE), "validate", str(pkg), "ON", "--json", str(rows_path)],
                timeout=int(14400 * _eye_maschinenfaktor()))
        _rows_fresh = rows_path.exists() and rows_path.stat().st_mtime > _mtime_before
        txt = (r.stdout or "") + "\n" + (r.stderr or ""); _rc = r.returncode; _err = (r.stderr or "")
    if _rows_fresh:
        _stamp.write_text(json.dumps(
            {"eye_version": _eye_ver_at_start,   # VOR der Messung genommen -- siehe oben
             "EYE_CN_TOL": os.environ.get("EYE_CN_TOL", "0"),
             "EYE_POLYA_ALL_POLYHEDRA": os.environ.get("EYE_POLYA_ALL_POLYHEDRA", "1"),
             "DELFIN_EYE_NH_STEREO": os.environ.get("DELFIN_EYE_NH_STEREO", ""),
             "DELFIN_EYE_COVALENT_BONDS": os.environ.get("DELFIN_EYE_COVALENT_BONDS", ""),
             "DELFIN_EYE_UNIVERSAL_LOCAL_GEOM": os.environ.get("DELFIN_EYE_UNIVERSAL_LOCAL_GEOM", ""),
             "DELFIN_EYE_ON_LOCAL_GEOM": os.environ.get("DELFIN_EYE_ON_LOCAL_GEOM", ""),
             "DELFIN_EYE_THEORY_FOLD": os.environ.get("DELFIN_EYE_THEORY_FOLD", ""),
             "DELFIN_EYE_ISOMER_VALID_FRAME": os.environ.get("DELFIN_EYE_ISOMER_VALID_FRAME", ""),
             "DELFIN_EYE_LONE_PAIR": os.environ.get("DELFIN_EYE_LONE_PAIR", ""),
             # ---- JEDER GESETZTE AUGENSCHALTER, NICHT NUR DIE VON HAND GEPFLEGTEN ----
             # (28.08.2026)  Die Liste darueber ist handgepflegt, und genau daran ist sie
             # aufgeflogen: `DELFIN_EYE_CN_VOTE_VALID_ONLY` und
             # `DELFIN_EYE_GEOM_VOTE_VALID_ONLY` wurden am 27.08. gebaut, aendern den
             # KRISTALLABDRUCK -- und standen in KEINEM Stempel.  Eine Lesung, die mit
             # einem Abdruck-Schalter entstand, war damit nicht von einer ohne zu
             # unterscheiden.  Genau das soll dieser Stempel verhindern.
             # ⇒ MUSTER statt Liste, dieselbe Lehre wie bei der Cache-Ausnahme
             #   (`_ONE`: "Eine Liste, die jeder neue Schalter von Hand ergaenzen muss,
             #   ist genau die Bauart, die hier schon dreimal aufgeflogen ist").
             # ⚠ NUR GESETZTE Variablen -- ein leerer Wert waere Rauschen, und der
             #   Vorgabezustand ist ohnehin "nicht gesetzt".
             "eye_switches": {k: v for k, v in sorted(os.environ.items())
                              if (k.startswith("DELFIN_EYE_") or k.startswith("EYE_"))
                              and v not in ("", None)},
             # ---- CHUNK-VERLUST IN DEN STEMPEL (27.08.2026) --------------------------
             # Der Stempel ist die einzige Datei, die `--compare` fuer BEIDE Arme
             # ohnehin liest.  Dort gehoert die Zahl hin, sonst muesste das Tor Logs
             # durchsuchen -- und ein Log kann rotieren, ein Stempel nicht.
             # FEHLT der Schluessel, ist der Lauf ALT: dann bleibt es beim alten
             # Verhalten (kein Verdacht), denn Unwissen ist kein Nachweis.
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
    _stmp = {}                                    # der GANZE Stempel, s. Nennerwache/Chunkzahlen unten
    for _tag, _lbl in (("base", base_label), ("cand", cand_label)):
        _ep = RESULTS/f"eyever_{_lbl}.json"
        _st = json.load(open(_ep)) if _ep.exists() else {}
        _stmp[_tag] = _st
        _ev[_tag] = _st.get("eye_version")
        _esw[_tag] = _st.get("eye_switches")      # None = alter Stempel, s.u.
    # A MISSING stamp is not a free pass -- it is an unknown instrument, and rows are cheap to re-read.
    # Demonstrated: comparing new rows against un-stamped old ones reported cap_LOST=5 and 10 severe
    # regressions for DET_CLASSIFY.  Every one of them was the eye moving (exact CN gate 85->80,
    # Pólya over all polyhedra 6.96->8.61).  Without this, that verdict would have condemned the fix.
    eye_mismatch = (not _ev["base"]) or (not _ev["cand"]) or (_ev["base"] != _ev["cand"])
    # ---- DIE AUGENFASSUNG ALLEIN IST NICHT DAS INSTRUMENT (28.08.2026) ----------------------
    # `eye_version` haengt an den DATEIEN unter weddell/.  Zwei Lesungen derselben Dateien mit
    # VERSCHIEDENEN Schaltern haben dieselbe Fassung -- und galten damit als dasselbe
    # Instrument.  Belegfall: `RVU_unioniso10k_off` (ohne Schalter) und `RVCN_uni_off` (mit
    # `DELFIN_EYE_CN_VOTE_VALID_ONLY=1`) lesen DASSELBE Archiv und liefern
    # `ccdc_isomer_lost` 4 gegen 1 -- der Waechter haette sie anstandslos verglichen.
    # ⚠️ Und es ist nicht hypothetisch: die beiden Abdruck-Schalter aendern den KRISTALL-
    #    fingerabdruck, also genau die Groesse, gegen die alle harten Boeden pruefen.
    # ⚠ FAIL-SAFE: `eye_switches` gibt es erst seit heute.  Fehlt der Schluessel in EINEM der
    #   beiden Stempel, ist der Schalterstand UNBEKANNT -- dann bleibt es beim alten Verhalten
    #   (nur `eye_version`), statt einen Vergleich zu verweigern, der bisher zulaessig war.
    #   Sobald BEIDE Stempel neu sind, zaehlt der Unterschied.
    eye_switch_mismatch = (isinstance(_esw["base"], dict) and isinstance(_esw["cand"], dict)
                           and _esw["base"] != _esw["cand"])
    # ═══ EIN PAAR DARF NICHT AN EINER ARBEITERZAHL STERBEN (02.09.2026) -- Vorgabe AUS ═══
    #
    # GEMESSEN am Paar `RVPOLY_off`/`RVPOLY_on`.  Beide Stempel tragen dieselbe
    # Augenfassung `869a1aa2fa625cd6`, dieselben zehn Augenschalter -- und die
    # Schalterlisten unterscheiden sich in GENAU EINEM Eintrag: im OFF-Arm steht
    # `"EYE_PARALLEL": "16"`, im ON-Arm steht er gar nicht.  `eye_switch_mismatch`
    # wird darauf wahr, `eye_mismatch` wird wahr, und `eye_mismatch` steht in
    # `_LG_FORBID_LOSS` -- also ein ABSOLUTES Veto.  Ein Landekandidat kann daran
    # scheitern, dass ein Arm seine Arbeiterzahl protokolliert hat.
    #
    # ⚠️ DIE TRENNLINIE IST NICHT DER NAME, SONDERN DER LESEPFAD.  Ein Schluessel darf
    #    nur ignoriert werden, wenn ZWEIERLEI gilt:
    #      (i)  kein Urteilspfad liest ihn -- er bestimmt weder eine Schwelle noch
    #           einen Detektor noch eine Theoriezahl, und
    #      (ii) seine einzige urteilsrelevante Folge ist DIREKT gemessen, nicht
    #           aus dem Namen erschlossen.
    #
    # WARUM `EYE_PARALLEL` (i) erfuellt.  Er wird in dieser Datei an GENAU EINER Stelle
    # gelesen (`_eye_par`, :2020) und waehlt dort (a) seriell gegen parallel und
    # (b) die Zahl der Chunks/gleichzeitigen Prozesse.  Jeder Chunk ruft das
    # UNVERAENDERTE `eye.py validate` auf einer disjunkten Systemteilmenge; in
    # `eye.validate` werden ALLE Sammler je System zurueckgesetzt
    # (`_frame_types/_frame_soft/_frame_sev/_root_types/_root_layers/_frame_hard/
    #  _frame_roots.clear()`, eye.py:1411-1428), die Champion-Huellkurve kommt aus
    # einer DATEI und jede Zufallsquelle unter `detectors/` ist gesetzt-gesaet
    # (`random.Random(seed)`, `np.random.default_rng(0)`).  Die Zugehoerigkeit eines
    # Systems zu einem Chunk kann den INHALT seiner Zeile damit nicht aendern.
    # ⚠️ Und das ist keine Behauptung ins Blaue: genau dieser Sammler-Leck war bis zum
    #    31.07.2026 offen (fv_types lief ueber Systemgrenzen weiter), also HAT die
    #    Chunkzugehoerigkeit schon einmal Zeilen veraendert.  Deshalb steht (ii) da.
    #
    # WARUM (ii) NACHGEWIESEN WIRD UND NICHT GEGLAUBT.  Was `EYE_PARALLEL` sehr wohl
    # verschieben kann, ist die Chunk-GEOMETRIE und damit, ob ein Chunk am Zeitlimit
    # STIRBT -- dann fehlen Zeilen ganz.  Diese Folge wird seit dem 27.08. direkt
    # gestempelt (`eye_chunks_failed`, `eye_systems_lost`).  Ignoriert wird deshalb
    # NUR, wenn BEIDE Arme eine ECHTE Null melden.  Fehlt die Zahl in einem Stempel
    # (Lauf vor dem 27.08.), wird NICHT ignoriert -- Unwissen ist kein Freispruch.
    #
    # ⛔ WAS AUSDRUECKLICH NICHT IN DER LISTE STEHT, und warum -- jeder Eintrag einzeln
    #    am Lesepfad geprueft, nicht am Namen:
    #    * EYE_TIMEOUT_FACTOR / EYE_CHUNK_TIMEOUT_S -- setzen das Zeitbudget je Chunk
    #      (:1445, :1601).  Sie entscheiden, WELCHE Systeme fertig werden.  Das ist
    #      eine Urteilsdifferenz.
    #    * EYE_CHUNK_REF_MB -- setzt die Chunkgroesse (:1554).  Am 31.08. gemessen:
    #      dasselbe Archiv, gleicher Augenzustand, 52,8 MB je Chunk = Totalverlust,
    #      35,2 MB = fehlerfrei.  Die Chunkgeometrie ist hier der Unterschied
    #      zwischen allem und nichts.
    #    * EYE_CHUNK_RETRY_SPLIT -- entscheidet, ob ein toter Chunk geteilt
    #      wiederholt wird (:1674), also ob verlorene Systeme zurueckkommen.
    #    * EYE_PIN_THREADS -- fixiert OMP/OpenBLAS/MKL/NUMEXPR auf einen Faden
    #      (:1924).  Das ist KEIN Tempo-Schalter: mehrfaedige Reduktionen
    #      re-assoziieren Float-Summen, und der Konformer-Dedup entscheidet auf einer
    #      RMSD-SCHWELLE.  Der A/A vom 27.08. war byte-identisch -- auf EINEM Archiv;
    #      der Kommentar dort sagt selbst "EVIDENZBASIS IST EIN ARCHIV".
    #    * EYE_CN_TOL / EYE_POLYA_ALL_POLYHEDRA -- stehen in `eye_version()` selbst,
    #      es sind Urteilsschalter in Reinform.
    #    * EYE_ON_FLAGS / EYE_PER_TIMEOUT / EYE_RAM_PER_BUILD_GB / EYE_RAM_FLOOR_GB --
    #      gelesen in `EYE/build_eye_package.py` (Bauflags und Bau-Zeitlimit bzw.
    #      Speicherschranken, die einen Bau zurueckhalten).  Konstruktion, nicht
    #      Orchestrierung.
    #    * saemtliche `DELFIN_EYE_*` -- ausnahmslos Detektor-, Schwellen- oder
    #      Theorieschalter.  Keiner davon ist je ignorierbar.
    #   ⇒ Die Liste hat EINEN Eintrag.  Eine zu grosse Liste ist ein Loch im Tor.
    _EYEMM_IGNORE = ("EYE_PARALLEL",)
    eyemm_ignored_keys = []
    if (os.environ.get("LOOP_EYEMM_IGNORE_PARALLELISM", "0") == "1" and eye_switch_mismatch):
        _diffk = sorted(k for k in (set(_esw["base"]) | set(_esw["cand"]))
                        if _esw["base"].get(k) != _esw["cand"].get(k))
        if _diffk and all(k in _EYEMM_IGNORE for k in _diffk):
            # (ii) DER NACHWEIS: kein Chunk gestorben, kein System verloren -- in BEIDEN
            # Armen, und als ECHTE Zahl.  `None` heisst unbekannt und wird abgelehnt.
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
    # Der Basisstatus wurde bisher nur GEZAEHLT (`_arm_tally`) und dann weggeworfen.  Fuer
    # die automatische Nachschau braucht man ihn je Refcode: "timeout in BEIDEN Armen" ist
    # Maschinenbudget, "ok -> timeout" ist der Schalter, "ok -> fail" ist echter Schaden.
    # Ohne die Basis kann man diese drei Faelle nicht auseinanderhalten.
    _base_status = _load_build_status(base_label)
    # BEIDE Statusdateien auszaehlen, nicht nur die des Kandidaten.  Ein Timeout in der BASIS
    # nimmt das System aus `both` -- die Grundmenge des Urteils schrumpft, ohne dass ein
    # einziges Feld es sagt.  Und ein ASYMMETRISCHER Timeout (hier ja, dort nein) landet als
    # only_off/only_on in der Byte-Partition und wird dem Schalter zugeschrieben, obwohl er
    # der Maschinenlast gehoert.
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
    # ---- GEBAUT ABER NICHT GEWERTET IST KEIN VERLUST (2026-08-06) ----------------------------
    # `--ab` BAUT den ganzen Pool und laesst das AUGE nur ueber die nicht-byte-identischen
    # Systeme laufen ("alle_gebaut=895, vorher/nachher/kristall=268").  Fuer den Vergleich
    # on<->off ist das exakt richtig: ein byte-identisches System hat Delta 0 und kann keinen
    # Boden bewegen.  Gegen einen HISTORISCHEN Stand ist es falsch -- dort ist dasselbe System
    # eben NICHT byte-identisch, es wurde nur nicht gewertet.  set(B)-set(C) las diese Luecke
    # als Bauverlust und meldete "700 systems built in the baseline, none in the candidate ->
    # capability loss, NOT an excluded sample".  Gemessen an picop1k: 970 gegen 268 gewertete
    # -> 700 erfundene Verluste; an m4clean: 970 gegen 795 -> 182, praktisch der ganze dort
    # gemeldete historische Schaden.
    #
    # Der Bau-Status weiss es besser: steht ein System auf "ok", ist es GEBAUT -- dann ist seine
    # Abwesenheit aus den Zeilen eine fehlende MESSUNG, kein fehlender Bau.  Es wird deshalb
    # weder als Verlust gezaehlt noch stillschweigend als bestanden verbucht, sondern getrennt
    # als `build_unscored` ausgewiesen (dieselbe Bauform wie `rt_unscored`).
    # ⚠ Die Survivorship-Sperre darueber bleibt scharf: fehlt der Status oder steht er auf
    # timeout/empty/fail, zaehlt es weiter voll als Verlust.  Ohne build_<label>.json faellt
    # alles auf das alte, strengere Verhalten zurueck.
    build_unscored = [rc for rc in build_lost if _cand_status.get(rc) == "ok"]
    if build_unscored:
        build_lost = [rc for rc in build_lost if _cand_status.get(rc) != "ok"]
    # ---- NIE VERSUCHT IST AUCH KEIN VERLUST (2026-08-06, zweite Facette) --------------------
    # Die Survivorship-Sperre faengt einen Fix, der Systeme aus der Messung DRAENGT.  Dazu muss
    # das System aber ueberhaupt VERSUCHT worden sein -- was nie gebaut wurde, kann nichts
    # ueberleben.  Laeuft der Kandidat auf einem kleineren POOL als die Referenz (genau der Fall
    # beim historischen Boden: union180b auf 180 Systemen gegen HIST1K mit 970), meldete
    # set(B)-set(C) die Pool-Differenz als Faehigkeitsverlust: 794 erfundene.
    # Die Status-Datei ist das Protokoll der Versuche.  Fehlt ein Refcode darin GANZ, wurde er
    # nicht versucht -> ausserhalb des Geltungsbereichs, getrennt ausgewiesen.
    # ⚠ Fail-safe: nur wenn die Status-Datei ueberhaupt da und gefuellt ist.  Ohne sie bleibt
    # alles beim alten, strengeren Verhalten -- eine fehlende Datei darf nie freisprechen.
    build_out_of_scope = []
    if _cand_status:
        build_out_of_scope = [rc for rc in build_lost if rc not in _cand_status]
        if build_out_of_scope:
            build_lost = [rc for rc in build_lost if rc in _cand_status]
    lost_timeout = [rc for rc in build_lost if _cand_status.get(rc) in _CENSORED_BUILD]
    lost_hard    = [rc for rc in build_lost if _cand_status.get(rc) in ("empty", "fail")]
    # ---- EIN ZEITLIMIT IST MASCHINENLAST, KEIN FAEHIGKEITSVERLUST (2026-08-25) ---------------
    #
    # DIE ZAHL, DIE DAS ENTSCHEIDET.  Ueber alle 16 Verdikte mit Ursachenaufschluesselung:
    #     build_lost_timeout_n   70
    #     build_lost_hard_n       0     <- in JEDEM einzelnen Lauf null
    # 70 von 70 Verlusten waren das Zeitlimit.  Kein einziger war ein echter Bauverlust.
    # Der Term hiess `build_lost` und mass die AUSLASTUNG DER MASCHINE -- ein Detektorname
    # ist keine Messung, und dieser hier hat in 32 von 85 Verdikten blockiert.
    #
    # Dass ein Zeitlimit lastabhaengig ist, steht seit dem 10.08. in jedem A/B-Log
    # ("Das ist ZENSUR, kein Konstruktions-versagen -- und sie trifft die Arme nicht
    # symmetrisch").  Die Aufteilung liegt seit damals hier und wurde BERICHTET (:2422),
    # aber der gatende Term hat sie nie benutzt.
    #
    # ⛔ DIES IST KEINE LOCKERUNG, SONDERN DIESELBE BAUFORM WIE ZWEIMAL DARUEBER.
    # `build_unscored` (:1599) und `build_out_of_scope` (:1612) nehmen bereits genau so
    # eine Ursache heraus, die kein Verlust ist, und weisen sie GETRENNT aus.  Der harte
    # Verlust (`empty`/`fail`) bleibt Zeichen fuer Zeichen gatend.
    # ⚠ Fail-safe wie dort: nur wenn die Statusdatei da und gefuellt ist.  Ohne sie bleibt
    # alles beim alten, strengeren Verhalten -- eine fehlende Datei darf nie freisprechen.
    build_lost_timeout_only = []
    if _cand_status and lost_timeout:
        build_lost_timeout_only = list(lost_timeout)
        build_lost = [rc for rc in build_lost if _cand_status.get(rc) not in _CENSORED_BUILD]
    # NONDETERMINISM MUST BE VISIBLE TO THE GATE (user 2026-07-09: "das Gate muss es sehen").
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
    # ⚠ EIN TOTALER SCHWUND RUTSCHTE DURCH, EIN TEILWEISER NICHT (05.09.2026, gemessen).
    #   Der Kommentar darueber sagt "A shrunken axis blocks, exactly like a missing axis" --
    #   die Bedingung `and _mog["cand"]` tat genau das Gegenteil: verschwanden EINZELNE
    #   Systeme aus der Kandidatenmessung, sperrte der Term; verschwand die GANZE Messung,
    #   war `realism_lost` leer und der Lauf galt als sauber.  Der schwerere Fall sperrte
    #   weniger als der leichtere.  Aufgefallen an `gate_selftest`: "unmeasured realism
    #   axis blocks" war einer von drei tauben Waechtern.
    #   ⛔ VERSCHAERFUNG, kein Aufweichen -- eine Verschaerfung kann eine Landung nur
    #      verhindern, nie erfinden.  REICHWEITE GEMESSEN, bevor sie eingebaut wurde:
    #      KEINER der 14 breiten Laeufe (n_verglichen >= 5000) hat ueberhaupt eine
    #      `mogul_*.json`; die 39 vorhandenen gehoeren alle zu Julidiagnosen (d8*, n_*,
    #      m_*, periso*).  Ist die Basis leer, bleibt der Term leer wie bisher.
    realism_lost = (sorted(set(_mog["base"] or {}) - set(_mog["cand"] or {}))
                    if _mog["base"] else [])
    # NOISE BAND (user 2026-07-11: "behebe das mit dem rauschen").  Mogul best-frame realism is a
    # soft ~0-1 CCDC score; a drop of 0.01-0.03 is within its sensitivity to trivial geometry
    # perturbation -- NOT a regression.  The old floor fired on ANY drop > 1e-6, so BAUSTEIN3 (a broad
    # win, mean_delta -0.182) was blocked by TMC123791 0.861->0.851 (-0.01).  Only a drop BEYOND the band
    # is a real regression.  (The frame-count case is deliberately NOT special-cased: if the manifold
    # shrank and the best frame fell with it, a genuinely good frame was dropped -- completeness is
    # holy, so those alarm bells SHOULD ring.  Mogul compares the best of each; that is correct.)
    # ---- DIE RAHMENWECHSEL-WACHE, EINMAL UND FUER ALLE VERBRAUCHER (2026-08-25) ----------
    #
    # Mehrere Terme vergleichen eine Groesse des BESTEN Frames vor und nach dem Fix.
    # Wechselt dieses Frame -- weil der Kandidat ein NEUES, kristallnaeheres gefunden hat --
    # vergleichen sie zwei VERSCHIEDENE Frames und melden eine "Verschlechterung", die in
    # Wahrheit ein Wechsel des Messpunkts ist.
    #
    # `tier2_regressed` hat diese Wache seit dem 08.08. (`3694b4fc2`), und sie wirkt
    # messbar: von 213 refs hatten VORHER 116 (54,5 %) ein besseres bestes Frame, NACHHER
    # 9 von 133 (6,8 %) -- und alle neun in einem Lauf, dessen Verdikt das Feld gar nicht
    # kennt.  picop6k schliesst damit 69 Systeme aus, sp3veto6k 6.
    #
    # ZWEI SCHWESTERTERME HABEN SIE NIE BEKOMMEN, obwohl sie dieselben Spalten lesen:
    #   `poly_cshm_regressed`   blockiert 28 von 85 Verdikten;  `poly_cshm_vs_ccdc` ist die
    #                           CShM des BESTPASSENDEN Frames.  Gemessen: 9 von 66 refs
    #                           nach dem 08.08. (13,6 %) mit besserem besten Frame.
    #   `quality_agg_regressed` blockiert 24 von 85;  liest die GLEICHEN `*_bv_sev`-Spalten
    #                           wie tier2, mit denselben Baendern -- nur ohne die Wache.
    #                           Gemessen: 55 von 113 refs (48,7 %) mit besserem Frame.
    #
    # ⛔ KEINE LOCKERUNG, SONDERN EINE ANGLEICHUNG -- dieselbe Bedingung, dieselbe Groesse,
    # dasselbe Epsilon wie beim Schwesterterm.  Ein System, dessen bestes Frame BLEIBT und
    # dort schlechter wird, gattert unveraendert.
    # ⚠ HIER OBEN definiert und nicht bei :2289, weil `poly_cshm_regressed` bei :1802
    # steht -- also VOR der alten Definitionsstelle.  Python kennt keine Vorwaertsreferenz;
    # unten definiert waere es ein NameError bei jedem Lauf.  Die alte Definition bleibt
    # als Alias stehen, damit an ihrer Stelle nichts umbenannt werden muss.
    _t2_bvrmsd_eps = 1e-3

    def _frame_switched(rc):
        """Hat der Kandidat ein BESSERES bestes Frame gefunden?  Dann ist ein
        Achsenvergleich ein Vergleich zweier verschiedener Frames."""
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
    # ═══ DER RUNDLAUF-BODEN WAR EIN VETO UEBER JEDES REVALIDIERTE PAAR (29.08.2026) ═══════
    #
    # Ganz unten in `never_worse_ok` steht `and bool(_rt["base"] and _rt["cand"])`.  Fehlt
    # EINE der beiden Rundlaufdateien, ist der ganze Ausdruck falsch -- unabhaengig davon,
    # wie gut der Lauf ist.  `roundtrip()` wird aber NUR im Baupfad gerufen (`:4558`,
    # `:5042`), nie bei `--revalidate`.  Gemessen: alle geprueften GEBAUTEN Laeufe haben
    # `rt_<label>.json`, und von 26 REVALIDIERTEN Armen hatte KEIN EINZIGER eine.
    #
    # Bewiesen mit zwei Instrumenten, die sich gegenseitig halten -- ein Arm gegen SICH
    # SELBST verglichen, wo per Konstruktion nichts schlechter sein kann:
    #     mirror1326_off -> mirror1326_off   (rt vorhanden)   never_worse_ok = True
    #     RVMIRBV_off    -> RVMIRBV_off      (rt fehlt)       never_worse_ok = FALSE
    # Der einzige Unterschied ist die Datei.  Damit konnte KEIN RV-Paar dieser Kampagne
    # jemals landen, egal wie gut der Mechanismus war.  Und es sagte auch niemand: der
    # Term heisst nicht `*_lost`/`*_regressed`, also schwieg jeder Sperrdruck, und die
    # Zeile "ROUND-TRIP axis NOT measured" stand als ⚠ neben zwei harmlosen Hinweisen.
    #
    # ⚠️ DIE REPARATUR IST KEINE LOCKERUNG, SIE LIEST DIE RICHTIGE DATEI.  Eine
    #    Revalidierung baut NICHT -- ihre Zeilen stammen Frame fuer Frame aus dem Archiv
    #    des Quell-Labels, nur das AUGE ist anders.  Der Rundlauf haengt am ARCHIV
    #    (`roundtrip(archive, ...)`) und ueberhaupt nicht am Auge, also IST der Rundlauf
    #    des Quellarchivs der Rundlauf dieser Zeilen.
    # ⚠️ UND KEINE KOPIE -- wortgleich zur Begruendung in `_load_build_status`: ein
    #    `rt_<RV-Label>.json` waere ein Artefakt, das wie eine eigene Messung fuer ein
    #    Label aussieht, das nie gebaut hat.  Gefolgt wird die HERKUNFT.
    # ⚠️ FAIL-SAFE UNVERAENDERT: fehlt auch die Quelldatei, bleibt es `None` und der Boden
    #    sperrt weiter.  Eine fehlende Datei darf nie freisprechen.
    _rt = {}
    for _tag, _l in (("base", base_label), ("cand", cand_label)):
        _rp = RESULTS/f"rt_{_l}.json"
        if not _rp.exists():
            _rq = _quelllabel(_l)
            if _rq != _l:
                _rp = RESULTS/f"rt_{_rq}.json"
        _rt[_tag] = json.load(open(_rp)) if _rp.exists() else None
        # ⚠ KEINE STILLE KUERZUNG (30.08.2026).  Seit rt_topo bei RT_DEADLINE abschneidet
        # und schreibt, was fertig ist, KANN eine Saeulendatei eine Teilmessung sein.
        # Eine Teilmessung, die aussieht wie eine Vollmessung, waere genau das gamebare
        # Loch: 5 von 200 gemessen, alle 5 gut, Saeule "bestanden".  Die Nebendatei sagt
        # es, also sagt es das Tor auch -- ungefragt, in derselben Ausgabe wie das Urteil.
        _mp = Path(str(_rp)[:-5] + ".meta.json")
        if _rp.exists() and _mp.exists():
            try:
                _m = json.load(open(_mp))
                if int(_m.get("n_skipped", 0)) > 0:
                    _req = int(_m.get("n_requested", 0)) or 1
                    print(f"[loop][rt] ⚠ {_tag} ({_rp.name}) ist eine TEILMESSUNG: "
                          f"{_m.get('n_measured')} von {_req} Systemen "
                          f"({100.0*int(_m.get('n_measured',0))/_req:.0f} %), "
                          f"{_m.get('n_skipped')} nach RT_DEADLINE abgeschnitten.")
                    print(f"[loop][rt]    Die Saeule urteilt ueber diese Teilmenge, nicht "
                          f"ueber das Archiv.  Erste Ausgelassene: "
                          f"{', '.join((_m.get('skipped') or [])[:5])}")
            except Exception:
                pass
    rt_lost = []
    rt_unscored = sorted(set(_rt["base"] or {}) - set(_rt["cand"] or {})) if (_rt["base"] and _rt["cand"]) else []
    # ---- EIN ZEITLIMIT IST AUCH HIER MASCHINENLAST (28.08.2026) -----------------------------
    # `rt_unscored` hat exakt die Bauform von `build_lost`: set(Basis) - set(Kandidat).  Der
    # Zeitlimit-Abzug wurde am 25.08. aber NUR dort eingebaut, und deshalb blockiert derselbe
    # Maschinenlast-Artefakt weiter durch diese zweite Tuer.
    # BELEGFALL, an dem es auffiel: `stereoff6k` mit heutigem Code neu gelesen.  `build_lost`
    # war weg (die vier standen korrekt als "ZEITLIMIT, NICHT GATEND"), und GENAU DIESELBEN
    # VIER -- TMC212626, TMC192852, TMC021942, TMC081587 -- kamen als `ROUND-TRIP AXIS SHRANK` zurueck.
    # Ein System, das im Kandidaten am Zeitlimit starb, hat keine Rundlauf-Zeile; das ist
    # dieselbe Abwesenheit wie beim Bau und derselbe Grund.
    # ⛔ KEINE LOCKERUNG: `rt_lost` (die Basis erholte den Graphen, der Kandidat nicht mehr --
    #    BEIDE haben eine Zeile) bleibt Zeichen fuer Zeichen gatend.  Herausgenommen wird nur
    #    die ABWESENHEIT, und nur mit Statusdatei; ohne sie bleibt das strengere Verhalten.
    # ⚠️ UND ES MELDET SICH SELBST, s. `_print_losses` -- eine Kuerzung, die stumm bleibt, gibt
    #    es hier nicht mehr (dieselbe Lehre wie beim 200er-Deckel der Verlustliste).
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
    # ══ FIX 2 (04.09.2026): DAS EINZIGE GLIED DIESER FAMILIE OHNE JEDE WACHE ═══
    # Gemessen im Audit (Register #322), an 681 Verdikten gegengerechnet:
    #     poly_cshm_regressed       topo_correct_frame · _nd_base · _frame_switched
    #     poly_type_lost            topo_correct_frame · _nd_base · _frame_switched
    #     poly_became_unassessable  topo_correct_frame · _nd_base
    #     poly_lost                 KEINE              <- feuert in 143 von 681
    #
    # DER BELEG, an echten Zeilen: TMC044209 (`bbre6k_off -> _on`) hat
    #     n_frames 33 -> 81   frame0_rmsd 0,924 -> 0,924 (Bestand unangetastet)
    #     best_valid_rmsd 0,883 -> 0,869 (BESSER)   poly_ccdc SPY-5 -> SPY-5
    #     poly_build SPY-5 -> TBP-5      poly_match true -> false
    # `_frame_switched(TMC044209)` ist True.  ⇒ `poly_type_lost` entschuldigt ihn
    # HEUTE, `poly_lost` sperrt ihn weiter.  Zwei Terme, dieselbe Spalte
    # `poly_build`, entgegengesetztes Urteil.
    #
    # ⚠️ ANGLEICHUNG, KEINE LOCKERUNG.  Es wird keine Schwelle bewegt und keine
    #    neue Ausnahme erfunden -- die drei Bedingungen stehen woertlich schon
    #    bei den Geschwistern.  Ein Bau, der die Kristallform verliert, OHNE
    #    dass ein besseres Frame dazukommt, feuert weiter: `_frame_switched`
    #    beruehrt ihn nicht.
    # ⚠️ `is not True` -> `is False` schliesst zusaetzlich die Luecke aus #321:
    #    ein `None` im Kandidaten ist NICHT gemessen und darf kein Verlust sein.
    # ⚠️ Vorgabe AUS -> byte-identisch.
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
    # ---- COMPLETENESS FLOOR.  "Vollstaendigkeit heilig" was doctrine and had no guard: losing an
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
             # (4) DER ORDNUNGSUNABHAENGIGE ZAEHLER (06.09.2026, Synthese Rang 5).  Das Auge zaehlt
             #     unter DELFIN_EYE_ISOMER_HONESTY=1 die VERSCHIEDENEN Koordinationsisomere je
             #     Frame-Fingerabdruck (`isomer_distinct_n`, eye.py ~1925-1961) -- unabhaengig von
             #     der CN-Mehrheit und vom Spec-Frame, an denen `n_isomers_built` haengt (der
             #     wandernde Nenner, Eisliste (1)).  Immer mitgeschrieben, nie geglaubt: gelesen
             #     wird er nur unter LOOP_GATE_ISOMERS_DISTINCT=1 (unten).
             "distinct_base": B[rc].get("isomer_distinct_n"), "distinct_cand": C[rc].get("isomer_distinct_n"),
             "fp_failed_base": B[rc].get("iso_fp_failed"), "fp_failed_cand": C[rc].get("iso_fp_failed"),
             "nfr_base": B[rc].get("n_frames"), "nfr_cand": C[rc].get("n_frames")}
        if not B[rc].get("topo_correct_frame"):
            _iso_broken.append(d)
        else:
            _iso_all.append(d)
    # ===== LOOP_GATE_ISOMERS_DISTINCT (Vorgabe AUS, vorregistriert 06.09.2026) ==============
    # Ein "verlorenes" Isomer, bei dem (a) beide Arme den Fingerabdruck-Zaehler tragen und kein
    # Fingerabdruck fehlschlug, (b) der Kandidat NICHT weniger verschiedene Isomere hat und
    # (c) NICHT weniger Frames hat, ist eine UMBENENNUNG, kein Verlust: alle Frames stehen noch,
    # nur ihre Zuordnung ist mit der Mehrheit gewandert (TMC137965 3 -> 1 bei 27 unveraenderten
    # Frames + 2 neuen, Register 01.09.).  These, gemessen auf Frame-Ebene: monocap19 17/17,
    # unionhapto10k 9/9, torsff6k 64/65 Sperrer mit OFF ⊆ ON (Leser 05.09.).
    # ⚠️ Bekannte Luecke: ein TAUSCH (ein Isomer weg, ein anderes neu, gleiche Zahlen) faellt
    #    durch (b)+(c).  Er ist per Konstruktion nur ohne existing_frames_proven_intact
    #    moeglich, und das Landetor liest jenes Feld getrennt.  Fehlt der Zaehler in einem Arm,
    #    aendert der Schalter NICHTS -- byte-identisch zum bisherigen Tor.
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
            print(f"[loop] ISOMERS_DISTINCT: {len(_iso_relabelled)} von {len(_iso_all)} Isomer-'Verlusten' sind "
                  f"Umbenennungen (Fingerabdruck-Zaehler und Framezahl nicht gefallen): "
                  f"{' '.join(d['rc'] for d in _iso_relabelled[:12])}")
        _iso_all = _keep
    isomers_lost = [d for d in _iso_all if d["rc"] not in _nd_base]
    isomers_unverifiable = [d for d in _iso_all if d["rc"] in _nd_base] + _iso_broken
    # ===== ISOMERS GAINED -- der spiegelbildliche Term (29.08.2026) ==========================
    # ANLASS.  Der Schwarm hat die Achse ausgemessen: auf `RVU_unioniso10k` stehen
    #   n_isomers_built          436 Gewinne :  16 Verluste
    #   n_isomers_built_molbar  1633 Gewinne :   0 Verluste
    #   arrangement_n_realized   198 Gewinne :   0 Verluste
    # Drei unabhaengige Zaehlinstrumente, zwei davon OHNE jeden Verlust.  Und der Grund,
    # warum das Tor nichts davon sieht: der einzige dort verdrahtete Isomer-Traeger ist
    # `ccdc_isomer_realized`, ein BOOLEAN -- bei einem Zuwachs von 1 auf 5 Isomeren steht er
    # laengst auf `true`.  Gemessen: 363 der 436 Gewinne (83 %) sind fuer ihn unsichtbar, und
    # KEIN EINZIGER der 16 Zaehlverlierer loest `isomers_lost` aus.  Strafachse und Zaehlachse
    # sind DISJUNKT.
    #
    # 🔑 DIESELBEN VIER TMC098611 WIE DER VERLUST, gespiegelt -- sonst haetten Gewinn und Verlust
    #    verschiedene Nenner, und die Bilanz waere geschoenigt statt gemessen:
    #      (1) effektive Isomere `min(built, theory)`  -- Ueberzaehlung ist kein Gewinn
    #      (2) bei abweichender Theorie zaehlt die ABDECKUNG, nicht die absolute Zahl
    #      (3) die GRUNDLINIE muss topologisch korrekt sein
    #      (4) nichtdeterministische Grundlinien (`_nd_base`) zaehlen weder als Verlust
    #          noch als Gewinn
    #
    # ⚠️ WARUM DIE ZAHL HIER AGGREGATIONSSICHER IST -- die Frage, an der heute schon
    #    `h_realism` gescheitert ist.  `n_isomers_built` ist KEIN Maximum ueber Frames,
    #    sondern eine MANIFOLD-Eigenschaft: die Zahl der realisierten Isomere.  Frames
    #    anzuhaengen kann sie nur heben, nie senken -- ein Zuwachs ist also echt und ein
    #    Rueckgang ebenso.  Bei `h_realism_worst_sev` (Maximum) waren 193 von 201
    #    "Verschlechterungen" reines Wachstum; hier gibt es diesen Weg nicht.
    _iso_gain = []
    for rc in both:
        _eb, _ec = _eff_iso(B[rc]), _eff_iso(C[rc])
        if _eb is None or _ec is None or _ec <= _eb:
            continue
        _tb, _tc = B[rc].get("n_isomers_theory"), C[rc].get("n_isomers_theory")
        if _tb is not None and _tc is not None and _tb != _tc:
            _cb, _cc = B[rc].get("isomer_coverage_pct"), C[rc].get("isomer_coverage_pct")
            if _cb is None or _cc is None or _cc <= _cb + 1e-9:
                continue          # Theorie verschoben und Abdeckung NICHT besser -> kein Gewinn
        if not B[rc].get("topo_correct_frame"):
            continue
        if rc in _nd_base:
            continue
        _iso_gain.append(rc)
    isomers_gained = _iso_gain
    # VORGABE AUS: ohne `LOOP_GATE_ISOMERS_NET=1` aendert der Term NICHTS am Urteil.  Er wird
    # nur MITGESCHRIEBEN, damit seine Reichweite in jedem Verdikt nachlesbar ist, bevor er
    # jemals gattet.  Genau die Reihenfolge, die 85 eingereihte Schalter gebraucht haetten.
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
                           # RAHMENWECHSEL-WACHE, siehe die Begruendung bei `_frame_switched`:
                           # `poly_cshm_vs_ccdc` ist die CShM des BESTPASSENDEN Frames.  Hat der
                           # Kandidat ein besseres gefunden, vergleicht dieser Term zwei
                           # VERSCHIEDENE Frames.  Der Schwesterterm `tier2_regressed` schliesst
                           # genau das seit dem 08.08. aus; hier fehlte es.
                           and not _frame_switched(rc)
                           and (C[rc]["poly_cshm_vs_ccdc"] - B[rc]["poly_cshm_vs_ccdc"]) > _poly_cshm_band]
    # ---- POLY-TYPE FLOOR (User 2026-07-20 eye-review: the build makes a TRIGONAL PRISM where the crystal
    # has an OCTAHEDRON — the DOMINANT polyhedron defect the human eye flagged, MEASURED (poly_build vs
    # poly_ccdc) but ungated; ~13% of topo-correct systems build the wrong TYPE).  A fix may not regress a
    # system that built the crystal's polyhedron TYPE to a DIFFERENT type.  Categorical (cleaner than CShM,
    # where a distorted-but-right-type reads borderline while a clean prism-vs-octahedron reads only ~8);
    # loss-only, valid-baseline + deterministic-scoped -> 0 on a self-compare.  poly_ccdc is the SAME
    # crystal on both sides, so the comparison isolates the BUILD's type choice.
    # ═══ DIE WACHE, DIE DER UNMITTELBARE NACHBAR SEIT DEM 08.08. HAT (29.08.2026) ══════
    #
    # `poly_cshm_regressed` steht dreissig Zeilen weiter oben, liest DIESELBE
    # Frame-Auswahl (den besten gueltigen Frame) und traegt `not _frame_switched(rc)`
    # mit genau dieser Begruendung: "Hat der Kandidat ein besseres gefunden, vergleicht
    # dieser Term zwei VERSCHIEDENE FRAMES ... der Schwesterterm `tier2_regressed`
    # schliesst genau das seit dem 08.08. aus; hier fehlte es."  Hier fehlte es auch.
    #
    # `poly_build` ist der Polyedertyp DES BESTEN FRAMES.  Waechst der Manifold und
    # rueckt ein anderes Frame naeher an den Kristall, wechselt der String -- ohne dass
    # der Bau schlechter geworden waere.  Gemessen auf `RVU_unioniso10k`:
    #     TMC085180  Frames  3 -> 22   rmsd 1,399 -> 1,342   OC-6  -> TPR-6
    #     TMC034834  Frames  2 -> 66   rmsd 1,737 -> 0,705   SPY-5 -> TBP-5
    # Bei TMC034834 faellt das RMSD von 1,737 auf 0,705 -- der Bau rueckt DRAMATISCH naeher
    # an den Kristall und wird genau dafuer gesperrt.  SPY-5 und TBP-5 liegen auf dem
    # Berry-Kontinuum; eine CShM-Zuordnung kippt dort leicht.
    #
    # 🔑 DAS AUGE WEISS ES BEREITS BESSER.  In BEIDEN Armen steht `poly_match = true`,
    #    und `poly_cshm_vs_ccdc` FAELLT (TMC085180 7,505 -> 6,717; TMC034834 7,583 -> 4,704).
    #    Der Manifold realisiert den Kristallpolyeder also weiter und kommt ihm naeher.
    #
    # ⚠️ UND ES MACHT DEN TERM NICHT BLIND -- vorher gemessen, nicht gehofft: ueber 295
    #    Armpaare feuert er 399-mal, davon 83 (20,8 %) mit Rahmenwechsel.  316 Faelle
    #    (79,2 %) bleiben unveraendert sperren, z. B. TMC041315 in `RVC_collapse075`.
    poly_type_lost = [rc for rc in both
                      if B[rc].get("poly_build") and B[rc].get("poly_ccdc")
                      and C[rc].get("poly_build") and C[rc].get("poly_ccdc")
                      and B[rc].get("topo_correct_frame") and rc not in _nd_base
                      and not _frame_switched(rc)                          # RAHMENWECHSEL-WACHE
                      and B[rc]["poly_build"] == B[rc]["poly_ccdc"]        # baseline built the RIGHT type
                      and C[rc]["poly_build"] != C[rc]["poly_ccdc"]]       # candidate broke it to the wrong type
    # ===== DAS LOCH: NULL HIESS "NICHT BEURTEILBAR" STATT "SCHLECHTESTER FALL" =====
    # Gemessen 18.08.2026 ueber vier Archive: 2623 Systeme (28,7 %) tragen
    # `poly_build == null`, und sie stellen **23,4 % der GESAMTEN Haertemasse**.
    # Alle vier Polyederschranken hier verlangen aber nicht-null in BEIDEN Armen:
    # der `poly_match`-Boden, `poly_cshm_regressed`, `poly_type_lost` oben und
    # `_AGG_AXES`.  ⇒ **Kein A/B kann eine Reparatur dieser Masse je belohnen, und
    # keines kann ihre Zerstoerung je bestrafen.**  Das ist ein Goodhart-Loch im
    # Tor selbst: der groesste unbeachtete Block ist per Konstruktion unsichtbar.
    #
    # Und `null` ist hier NICHT "unbekannt".  Es ist zu 98,63 % dasselbe Bit wie
    # `ALARM_no_valid`, also "kein Frame war gleichzeitig realistisch UND
    # topologiekorrekt".  Ein Kandidat, der ein System von benannt nach null
    # kippt, hat ihm sein letztes gueltiges Frame genommen -- das ist der
    # schlimmste Einzelschaden ueberhaupt und wird heute nicht gezaehlt.
    #
    # DELFIN/LOOP_POLY_NULL_IS_LOSS (Vorgabe 0 -> die Liste bleibt leer, alles
    # byte-identisch).  Bewusst als EIGENER Term und nicht in `poly_type_lost`
    # hineingerechnet: er misst etwas anderes (Verlust der Beurteilbarkeit statt
    # Verlust des Typs), und ein Term, der zwei Dinge zaehlt, ist hinterher nicht
    # mehr zerlegbar.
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
    # ═══ FRAMEVERLUST OHNE FAEHIGKEITSVERLUST (02.09.2026, Nutzerentscheid) ═══════════════
    #
    # ANLASS.  `mirrleg6k` -- der naechste Landekandidat den es je gab (n_compared 5747,
    # n_intersection 1571) -- scheitert nach allen Instrumentenkorrekturen noch an ZWEI
    # Systemen.  Nachgemessen, Arm gegen Arm:
    #
    #                       TMC000003              TMC226271
    #     n_frames          58 -> 59            89 -> 90
    #     n_broken_frames   20 -> 22            71 -> 73
    #     HEILE Frames      38 -> 37  (-1)      18 -> 17  (-1)
    #     topo_correct      True -> True        True -> True
    #     best_valid_rmsd   1,808 -> 1,808      0,249 -> 0,249
    #     ccdc_pucker       True -> True        True -> True
    #     ccdc_isomer         --                True -> True
    #     gebaute Isomere   3 -> 3              2 -> 2
    #
    # Je EIN heiles Frame verschwindet, zwei kaputte kommen.  Das ist ECHT -- aber es ist
    # KEIN Faehigkeitsverlust: kein Kristallisomer, kein Kristall-Pucker, keine Topologie,
    # der beste Frame auf drei Stellen identisch.  Was faellt, ist ein Konformer.
    #
    # ⚠️ WARUM DAS EINE ECHTE LOCKERUNG IST UND SO AUSSEHEN MUSS.  Ohne Mengenschranke
    # waere die Regel "Frameverlust egal, solange die Faehigkeiten halten" von jedem
    # Mechanismus angreifbar, der VIELE heile Frames gegen wenige kaputte tauscht, ohne
    # dass eine Faehigkeit kippt.  Deshalb zwei Schranken, und die absolute ist die
    # eigentliche:
    #     LOOP_GATE_FRAMELOSS_MAX_ABS   (Vorgabe 1)     hoechstens EIN heiles Frame
    #     LOOP_GATE_FRAMELOSS_MAX_FRAC  (Vorgabe 0.10)  und hoechstens 10 % davon
    # Die zweite bindet erst unter 10 heilen Frames -- dort ist ein Verlust relativ gross.
    # ⚠️ EHRLICH DAZU: 0.10 ist so gewaehlt, dass TMC226271 (1 von 18) durchkommt.  Die
    # tragende Schranke ist die ABSOLUTE 1; die Quote ist ein zweiter Guertel.
    #
    # Vorgabe AUS -> byte-identisch.  Eine fehlende Zahl spricht NICHT frei (dieselbe
    # Regel wie bei `_gd_excused`).
    _FV_AN = os.environ.get("LOOP_GATE_FRAMELOSS_CAPABILITY_GUARD", "0") == "1"
    _FV_MAX_ABS = int(os.environ.get("LOOP_GATE_FRAMELOSS_MAX_ABS", "1"))
    _FV_MAX_FRAC = float(os.environ.get("LOOP_GATE_FRAMELOSS_MAX_FRAC", "0.10"))
    _FV_GRUND: dict = {}
    _FV_BELEG: dict = {}
    # Die am KRISTALL verankerten Faehigkeiten -- Wortlaut aus den `*_lost`-Sperrtermen
    # gespiegelt, damit Wache und Tor nicht auseinanderlaufen.
    _FV_CAPS = ("ccdc_isomer_realized", "ccdc_pucker_realized", "ccdc_backbone_realized",
                "ccdc_arrangement_realized", "ccdc_biaryl_realized", "ccdc_pyramid_realized",
                "ccdc_atropisomer_realized", "ccdc_linkage_realized",
                "ccdc_bridge_config_realized", "ccdc_hapto_modes_realized",
                "ccdc_backbone_stereo_realized", "stereo_config_realized")

    def _fv_excused(rc):
        """Darf ein Frameverlust entschuldigt werden, weil KEINE Faehigkeit faellt?"""
        if not _FV_AN:
            return False
        _b, _c = B[rc], C[rc]
        # (1) KEINE kristallverankerte Faehigkeit darf kippen.  Das ist die Bedingung,
        #     die der Nutzer gesetzt hat: geht ein ccdc-Isomer verloren, ist es Sperrer.
        for _k in _FV_CAPS:
            if _b.get(_k) is True and _c.get(_k) is not True:
                _FV_GRUND[rc] = "%s True -> %s -- FAEHIGKEIT verloren" % (_k, _c.get(_k))
                return False
        # (2) Topologie haelt
        if _b.get("topo_correct_frame") and not _c.get("topo_correct_frame"):
            _FV_GRUND[rc] = "topo_correct_frame True -> False"
            return False
        # (3) Die GEBAUTE Isomerzahl darf nicht sinken (Nenner-unabhaengig gerechnet)
        _tb, _tc = _b.get("n_isomers_theory"), _c.get("n_isomers_theory")
        _mb, _mc = _b.get("n_isomers_missing"), _c.get("n_isomers_missing")
        if all(isinstance(_x, int) for _x in (_tb, _tc, _mb, _mc)):
            if (_tc - _mc) < (_tb - _mb):
                _FV_GRUND[rc] = ("GEBAUTE Isomere %d -> %d gesunken"
                                 % (_tb - _mb, _tc - _mc))
                return False
        # (4) Der beste Frame darf nicht schlechter werden
        _rb, _rc = _b.get("best_valid_rmsd"), _c.get("best_valid_rmsd")
        if isinstance(_rb, (int, float)) and isinstance(_rc, (int, float)) and _rc > _rb + 1e-6:
            _FV_GRUND[rc] = "best_valid_rmsd %.3f -> %.3f schlechter" % (_rb, _rc)
            return False
        # (5) MENGENSCHRANKE auf die HEILEN Frames
        _fb, _fc = _b.get("n_frames"), _c.get("n_frames")
        _kb, _kc = _b.get("n_broken_frames"), _c.get("n_broken_frames")
        if not all(isinstance(_x, int) for _x in (_fb, _fc, _kb, _kc)):
            _FV_GRUND[rc] = "Framezaehler fehlen -- eine fehlende Zahl spricht nicht frei"
            return False
        _hb, _hc = _fb - _kb, _fc - _kc          # heile Frames je Arm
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
    # ---- HARD-FINDING FLOOR (User 2026-07-15 "alles was das Auge sieht muss ins Gate"): a MODEST hard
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
                             # DIESELBE Wache wie bei `broken_regressed` -- ein
                             # Frameverlust ohne Faehigkeitsverlust, innerhalb der
                             # Mengenschranke.  Vorgabe AUS -> byte-identisch.
                             and not _fv_excused(rc)]
    # ---- CCDC-PUCKER FLOOR (conformer axis, loss-only, GATING).  The crystal's ring-pucker (ligand rings
    # AND metallacycles) realised in the base manifold MUST NOT go true->false (a fix dropped the crystal's
    # conformer).  Loss-only + deterministic-baseline-scoped -> 0 on a self-compare.  Wired into
    # never_worse_ok (User 2026-07-14 "den Konformerverlust mit rein draten"); verified 0 spurious on the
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

    # ═══ DIE GEWINNSEITE DER KRISTALL-ACHSEN (25.08.2026, User: "loop und tor in
    #     diese Richtung ausrichten") ══════════════════════════════════════════════
    #
    # WAS HIER GEFEHLT HAT, und es erklaert 0 von 85 Landungen restlos: das Verdikt
    # kennt ZWOELF `ccdc_*_lost`-Felder und KEIN EINZIGES `ccdc_*_gained`.  Ein Hebel,
    # der den Kristall-Konformer auf 500 Systemen HINZUFUEGT, erzeugt nirgends eine
    # Zahl; einer, der ihn auf EINEM System verliert, erzeugt einen Blocker.  Das Tor
    # -- und schon der Messschrieb davor -- war fuer den FORTSCHRITT blind und sah
    # ausschliesslich den SCHADEN.
    #
    # WIE GROSS DIE LUECKE IST, gemessen am 25.08. ueber `rows_census50k.json`
    # (36 079 Systeme mit Kristallbezug):
    #     backbone     fehlt 15543 von 29364   52,9 %   <- groesste Luecke ueberhaupt
    #     arrangement  fehlt 11524 von 30477   37,8 %
    #     pucker       fehlt  7343 von 29137   25,2 %
    #     isomer       fehlt  7638 von 35335   21,6 %
    #   Alle vier gleichzeitig erfuellt: 11 945 = 33,1 %.
    #
    # ⚠ DAS HIER IST KEINE LOCKERUNG, UND DAS IST DER GANZE PUNKT.  Kein Verbotsterm
    # wird entfernt, keine Schranke gesenkt, `never_worse_ok` bleibt Zeichen fuer
    # Zeichen wie es war.  Gezaehlt wird nur die ANDERE RICHTUNG DESSELBEN Detektors,
    # mit denselben Schaerfungen (topologiekorrekte Grundlinie, deterministisch
    # begrenzt, dasselbe Band).  Damit ist der Fortschritt zum Ziel erstmals eine
    # ZAHL statt eines Gefuehls -- und die Frage, ob ein grosser Gewinn einen kleinen
    # Verlust aufwiegen darf, wird ENTSCHEIDBAR statt weiter unstellbar.
    # ⛔ Diese Frage wird hier NICHT beantwortet.  Eine Netto-Regel waere gamebar
    #    (Vollstaendigkeit ist heilig) und braucht eine eigene Messung ueber den
    #    Verdiktkorpus, bevor irgendjemand sie einschaltet.  Erst messen, dann reden.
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
    # ---- CCDC-ANCHORED LIGAND/HYBRIDISATION-QUALITY FLOORS (User 2026-07-15: "alles was das Auge
    # sieht muss ins Gate ... die Loop muss die Zusammenhaenge sehen + reagieren").  Each of these
    # 5 axes is XRD-silent BY CONSTRUCTION (realized=True / count=0 on a crystal-vs-itself), so on a
    # deterministic self-compare the floor is 0.  All are env-gated in the eye (None when the axis is
    # OFF) -> DORMANT (empty) until the axis is deliberately switched on for BOTH sides, then they
    # GATE.  Loss-only (true->false) or count-increase; deterministic-scoped (rc not in _nd_base).
    _LOST_UNMEASURED = {}   # FIX 4: achse -> Systeme, deren Kandidat NICHT gemessen hat

    def _lost_true(field):
        # ---- DIE FEHLENDE GUELTIG-GRUNDLINIEN-WACHE (2026-08-25) ------------------------
        #
        # Acht Terme haengen an dieser einen Funktion, und ihr fehlte, was ihre
        # SCHWESTERTERME laengst haben: `B[rc].get("topo_correct_frame")`.
        #   ccdc_isomer_lost  :1793     ccdc_pucker_lost  :1877     stereo_config_lost  :1976
        # Die Begruendung steht im Baum selbst (bei `ccdc_pucker_lost`): eine
        # "Realisierung" auf einem Manifold OHNE gueltiges Frame ist ein
        # Fingerabdrucktreffer auf einem KAPUTTEN Frame, kein echter Bau.  Geht ein
        # solcher Treffer verloren, ist nichts verloren gegangen, was je da war.
        #
        # GEMESSEN ueber die 85 Verdikte mit `landing_gate`:
        #   ccdc_bridge_config_lost   12/16 refs auf kaputter Grundlinie = 75,0 %
        #   ccdc_hapto_mode_lost      20/36 = 55,6 %      ccdc_atropisomer_lost  5/9  = 55,6 %
        #   ccdc_pyramid_lost         39/82 = 47,6 %      ccdc_linkage_lost      2/5  = 40,0 %
        #   ccdc_biaryl_lost          15/42 = 35,7 %      ccdc_arrangement_lost 52/174 = 29,9 %
        #   ccdc_backbone_stereo_lost  1/8  = 12,5 %
        #   ────────────────────────────────────────────────────────────────────────────
        #   zusammen 146 von 372 refs (39,2 %) -- und 33 GANZE Blockaden fallen damit weg.
        #
        # ⛔ KEINE LOCKERUNG, SONDERN EINE ANGLEICHUNG.  Die Bedingung ist wortgleich die
        # der drei Schwestern; sie wurde diesen acht am 16.07. schlicht nicht mitgegeben.
        # Ein Verlust auf einer gueltigen Grundlinie gattert weiterhin voll.
        # ⚠ Fail-safe: fehlt das Feld, ist `.get()` None -> falsy -> der Term feuert NICHT.
        #   Das ist die richtige Richtung: ohne Nachweis einer gueltigen Grundlinie wird
        #   kein Verlust behauptet.  (Bei `_nd_base` ist es dieselbe Logik.)
        # ══ FIX 4 (04.09.2026): DIE BASISSEITE IST FAIL-SAFE, DIE KANDIDATENSEITE NICHT ══
        # Der Kommentar zwei Zeilen darueber sichert `B[...] is True` ab -- richtig.
        # `C[...] is not True` verschluckt dagegen `None` und bucht es als VERLUST.
        # Und die zugehoerigen Augenfelder entstehen in nacktem `try/except: pass`
        # (`eye.py:2122-2133` biaryl, `:2200-2210` arrangement, `:2324-2338` pyramid):
        # eine Ausnahme in EINEM Arm hinterlaesst still `None`.  Dann bucht das Tor
        # einen NICHT GEMESSENEN Wert als Schaden.  Register #321.
        # ⚠️ Der `None`-Fall verschwindet nicht, er wird UMETIKETTIERT -- Vorbild
        #    `isomers_unverifiable` (`:2736`).  Summe(alt) == Summe(neu) +
        #    Summe(unmeasured), System fuer System; genau das ist die
        #    vorregistrierte Pruefung (4b).
        # ⚠️ Vorgabe AUS -> byte-identisch.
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
    # ══ WACHE: EINE ZAEHLUNG STEIGT AUF EINEM GEWACHSENEN MANIFOLD VON SELBST ══
    # (04.09.2026, Nutzerentscheidung nach Register #309.)
    #
    # `n_sp2_donor_out_of_plane` ist eine ZAEHLUNG ueber den Manifold, kein
    # Bruch und kein Maximum.  Wer Frames ANHAENGT, kann sie nur erhoehen --
    # auch dann, wenn der Anteil FAELLT und die schlimmste Abweichung BESSER
    # wird.  Gemessen an TMC033134 (`unionhapto10k`, einziges System dieses Terms):
    #     off   2 Frames   n_out_of_plane 1   oop_max 1,29   manifold_gate 33,874
    #     on    7 Frames   n_out_of_plane 2   oop_max 1,05   manifold_gate  6,495
    # Anteil 1/2 = 0,50 -> 2/7 = 0,286 (HALBIERT), schlimmste Abweichung 1,29 ->
    # 1,05 (BESSER), Tor faellt um 27 Punkte -- und der Term sperrt ueber 1 -> 2.
    # Das ist Ankerklasse 6 der Sieben: ZAEHLUNG statt Bruch.
    #
    # ⚠️ ENG GEFASST, mit Absicht.  Sie greift NUR, wenn der Manifold gewachsen
    #    ist UND der Anteil nicht steigt UND das MAXIMUM nicht schlechter wird.
    #    Ein Lauf, der die Chemie verschlechtert, erfuellt das nicht: dort steigt
    #    entweder der Anteil oder die schlimmste Abweichung.  Vorgabe AUS ->
    #    byte-identisch.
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
    # PER-FRAME hybridisation quality (NOT best-of, user 2026-07-15 "wenn ein Atom in einem Frame eine
    # untypische Geometrie hat muss das ins Auge springen"): the WORST frame's build-vs-crystal sp2 Walsh
    # excess may not RISE -- catches a fix that pyramidalises an sp2 in SOME frame even though the manifold
    # still contains a planar frame (which keeps the best-of ccdc_pyramid_realized True).  XRD-silent by
    # construction (0 on self-compare); baseline topology-correct + deterministic-scoped; band for wobble.
    # ===== AUGENBUENDEL ⑥, TEIL 1 (23.08.2026): DIESER TERM BRAUCHTE KEINE AUGENAENDERUNG ======
    #
    # WAS FALSCH WAR.  Der Term las ALLEIN `pyramid_over_worst` -- das MAXIMUM ueber alle Frames.
    # Ein additiver Mechanismus haengt Frames an; traegt auch nur EINES davon eine staerkere
    # Pyramidalisierung als das bisher schlechteste, steigt das Maximum, OBWOHL kein einziges
    # bestehendes Frame angefasst wurde.  Dritter Term mit diesem Bauartfehler nach
    # `smiles_ccdc_regressed` und `root_defects_increased`.
    #
    # GEMESSEN an `stereoff6k`, den vier Systemen, die den besten Landekandidaten blockierten:
    #     TMC026317   worst 0,0 -> 22,9   BESTES Frame 0,0 -> 0,0    3 -> 6 Frames
    #     TMC011401   worst 10,5 -> 20,4  BESTES Frame 0,0 -> 0,0    8 -> 20 Frames
    #     TMC155386   worst 0,0 -> 19,2   BESTES Frame 0,0 -> 0,0    6 -> 15 Frames
    #     TMC146793   worst 0,0 -> 24,0   BESTES Frame 0,0 -> 0,0    7 -> 17 Frames
    # Die Originalframes sind in allen vier BYTE-IDENTISCH (`head -n <Zeilen_OFF> ON | cmp - OFF`),
    # und die Framezahl waechst um genau die Zahl der angehaengten `_stereo-`Frames.
    #
    # 🔑 DER BEGLEITER EXISTIERTE SCHON.  `pyramid_over_max` ist laut Auge (eye.py:3092) "best
    # frame's build-vs-crystal Walsh excess" -- also genau die diversitaetssichere Groesse, die
    # dieser Term braucht.  Es war keine Augenaenderung noetig, nur die richtige Spalte.
    #
    # ZWEI BEDINGUNGEN, EINE REICHT ZUM FEUERN -- und BEIDE sind dimensionsrein:
    #   (1) das BESTE Frame verschlechtert sich ueber das Band  -> eine echte Regression trifft
    #       jedes Frame, also auch das beste.  Grad gegen Grad.
    #   (2) die ZAHL der betroffenen Frames steigt staerker als die Zahl der HINZUGEFUEGTEN
    #       Frames -> Anhaengen allein kann das nicht erklaeren.  Frames gegen Frames.
    # Damit kann Vollstaendigkeit nicht mehr als Regression gelesen werden, und eine echte
    # Verschlechterung kommt trotzdem durch -- ueber (1), wenn sie das Beste trifft, ueber (2),
    # wenn sie bestehende Frames verdirbt.
    # ⚠ Fehlt eine der neuen Spalten, faellt der Term auf das ALTE, strengere Verhalten zurueck.
    # Ein fehlendes Feld darf nie zur Lockerung fuehren.
    _pyr_band = float(os.environ.get("LOOP_PYRAMID_BAND", "3.0"))

    def _pyr_fires(rc):
        _b, _c = B[rc], C[rc]
        if _b.get("pyramid_over_worst") is None or _c.get("pyramid_over_worst") is None:
            return False
        if not (_b.get("topo_correct_frame") and rc not in _nd_base):
            return False
        if (_c["pyramid_over_worst"] - _b["pyramid_over_worst"]) <= _pyr_band:
            return False                                  # nicht einmal das Maximum bewegt sich
        _bm, _cm = _b.get("pyramid_over_max"), _c.get("pyramid_over_max")
        _bn, _cn = _b.get("n_frames_pyramid_over"), _c.get("n_frames_pyramid_over")
        if not (isinstance(_bm, (int, float)) and isinstance(_cm, (int, float))
                and isinstance(_bn, int) and isinstance(_cn, int)):
            return True                                   # Spalten fehlen -> altes, strengeres Verhalten
        if (_cm - _bm) > _pyr_band:
            return True                                   # (1) das BESTE Frame ist schlechter geworden
        return (_cn - _bn) > max(0, _nfr(_c) - _nfr(_b))   # (2) mehr betroffene Frames als angehaengte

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
    # ---- DIE REPARATUR VOM 25.08. WAR ZU ZWEI ACHTELN NIE VERDRAHTET (2026-08-28) --------
    #
    # Die Notiz bei `_lost_true` (:2441) nennt ACHT Terme und misst ACHT ueber 85 Verdikte --
    # `_lost_true` wird an genau SECHS Stellen aufgerufen.  Ausgerechnet die beiden mit dem
    # GROESSTEN dort gemessenen Anteil kaputter Grundlinien blieben ohne Wache:
    #     ccdc_bridge_config_lost  12/16 = 75,0 %      ccdc_hapto_mode_lost  20/36 = 55,6 %
    # Und der Blockkommentar drei Zeilen hoeher BEHAUPTET die Eigenschaft bereits
    # ("+ baseline topology-correct") -- die Absicht stand also doppelt im Baum, nur nie im
    # Code.  Die Begruendung der Notiz gilt hier wortgleich: eine "Realisierung" auf einem
    # Manifold OHNE gueltiges Frame ist ein Fingerabdrucktreffer auf einem KAPUTTEN Frame;
    # geht er verloren, ist nichts verloren, was je da war.  ANGLEICHUNG an die sechs
    # Schwestern, keine Lockerung -- ein Verlust auf gueltiger Grundlinie gattert voll.
    #
    # ⚠️ OFFENGELEGT, WEIL ES SONST GOODHART WAERE.  Diese Aenderung macht eine Landung
    # moeglich, die ich selbst betreibe: `unionhapto31` wurde von genau EINEM sachlichen
    # Term blockiert (`ccdc_hapto_mode_lost` auf `TMC144306`), und JOGWEHs Grundlinie traegt
    # `topo_correct_frame=false`.  Der Befund steht deshalb NICHT auf meinem Bedarf,
    # sondern auf drei Stuecken, die aelter sind als er:
    #   (a) die Absicht ist auf 25.08. datiert und nennt beide Terme beim Namen,
    #   (b) die 55,6 % / 75,0 % sind dort ueber 85 Verdikte gemessen, nicht heute,
    #   (c) sechs Schwestern tragen die Bedingung seit drei Tagen unveraendert.
    # Der Effekt wird ueber ALLE Verdikte ausgewiesen, nicht nur ueber meines.
    ccdc_hapto_mode_lost = _lost_true("ccdc_hapto_modes_realized")          # build lost the crystal's η-slip mode
    ccdc_bridge_config_lost = _lost_true("ccdc_bridge_config_realized")     # build lost the crystal's μ-bridge config
    # ---- CAUSAL axis-dependency floor (2026-07-15, user "achsen abhaengigkeiten beruecksichtigen"): a fix
    # may not ADD an independent ROOT defect to a good build (the worst frame's causal_triage root count
    # rises).  ROOT-AWARE: a symptom implied by an existing root does NOT count (causal_triage collapsed each
    # root+cascade to one), so only a genuinely NEW independent cause blocks.  Baseline topology-correct +
    # deterministic-scoped -> 0 on a self-compare; contributes nothing until causal is measured on both sides.
    # ===== AUGENBUENDEL ⑥, TEIL 3 (23.08.2026): DIMENSIONSREIN STATT DEFEKTZAHL GEGEN FRAMEZAHL ==
    # Die Ausnahme von 2026-07-16 verglich eine DEFEKTZAHL mit einer FRAMEZAHL: "die Wurzelzahl
    # darf um die Zahl der hinzugefuegten Frames steigen".  Das unterstellt, jedes angehaengte
    # Frame trage hoechstens EINEN Wurzeldefekt -- und das gilt nicht.  Ein einziges Geschwister
    # mit drei Wurzeln hebt das Maximum um drei und reisst eine Toleranz von eins.
    # Gemessen an `atrop10k`: alle vier gemeldeten Systeme (TMC123362, TMC189759, TMC107708, TMC142694) sind
    # ohne die angehaengten Frames BYTE-IDENTISCH, jedes bekam genau EIN Frame dazu.
    #
    # `n_root_defects_best` (Auge, MINIMUM ueber dieselbe Pro-Frame-Liste) macht die Pruefung
    # dimensionsrein: Wurzelzahl gegen Wurzelzahl.  Anhaengen kann ein Minimum nur senken oder
    # halten; eine echte Verschlechterung hebt es, weil sie JEDES Frame trifft.
    # ⚠ Fehlt die Spalte (rows von vor dem 23.08.), greift die alte Zaehlvariante weiter --
    # ein fehlendes Feld darf nie zur Lockerung fuehren.
    def _root_fires(rc):
        _b, _c = B[rc], C[rc]
        if not (_b.get("topo_correct_frame") and rc not in _nd_base):
            return False
        if not (isinstance(_b.get("n_root_defects"), int) and isinstance(_c.get("n_root_defects"), int)):
            return False
        if _c["n_root_defects"] <= _b["n_root_defects"]:
            return False                              # nicht einmal das Maximum steigt
        _bb, _cb = _b.get("n_root_defects_best"), _c.get("n_root_defects_best")
        if isinstance(_bb, int) and isinstance(_cb, int):
            return _cb > _bb                          # das BESTE Frame traegt eine neue Wurzel
        # Rueckfall fuer rows ohne die neue Spalte (dimensionswidrig, aber strenger)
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
    # WAS VORHER FALSCH WAR.  Der Term verglich ALLEIN `smiles_ccdc_worst_sev` -- das
    # MAXIMUM ueber alle Frames.  Ein additiver Mechanismus haengt Frames an; ist auch nur
    # EINES davon schlechter als das bisher schlechteste, steigt das Maximum, OBWOHL kein
    # einziges bestehendes Frame angefasst wurde.  Der Term bestrafte damit
    # Vollstaendigkeit als waere sie eine Regression -- per Konstruktion, nicht im Einzelfall.
    # Gemessen: atrop10k 9 (additiver Enumerator, sonst ALLE elf ccdc_*_lost = 0),
    # cbytePOST 1 (additive Chalkogen-Achse, dort der EINZIGE Blocker).
    #
    # ⚠ DAS MUSTER IST NICHT NEU, ES STAND ZWOELF ZEILEN TIEFER.  `torn_ligand_regressed`
    # (unten), `broken_regressed` und `root_defects_increased` sind seit dem 16.07.
    # additiv-bewusst: die Verschlechterung darf um die Zahl der HINZUGEFUEGTEN Frames
    # steigen, nie auf einem bestehenden.  Nur dieser eine Term hatte die Ausnahme nicht.
    #
    # ⚠ WARUM NICHT UEBER `bv_sev` WIE DIE TIER-2-FAMILIE.  Das waere der sauberere Weg --
    # ein hinzugefuegtes verzerrtes Geschwister hat hoeheren RMSD und wird nie best_valid,
    # also ist bv_sev diversitaetssicher BY CONSTRUCTION.  Aber `smiles_ccdc_bv_sev`
    # EXISTIERT NICHT in den rows (nachgesehen: nur worst_sev, worst_atom,
    # n_smiles_ccdc_worst).  Es einzufuehren waere eine AUGENAENDERUNG, und die ist bis zum
    # Ende der Kampagne gesperrt (eye_version hasht weddell/ und detectors/).
    # Gehoert ins Augenbuendel; bis dahin gilt die Zaehlvariante unten.
    #
    # WIE ES JETZT PRUEFT -- ZWEI BEDINGUNGEN, BEIDE MUESSEN GELTEN:
    #   (1) die Schwere ueberschreitet weiterhin das Band  (echte Verschlechterung), UND
    #   (2) die ZAHL der schlechtesten Stellen steigt staerker als die Zahl der
    #       hinzugefuegten Frames  (also nicht durch blosses Anhaengen erklaerbar).
    # Fehlt `n_smiles_ccdc_worst`, bleibt es beim alten, strengeren Verhalten -- ein
    # fehlendes Feld darf nie zur Lockerung fuehren.
    # ===== AUGENBUENDEL ⑥, TEIL 2 (23.08.2026): DER FEHLENDE `bv_sev` IST GEBAUT ==============
    # Die Notiz zwoelf Zeilen hoeher sagte es: der saubere Weg ist `smiles_ccdc_bv_sev`, und diese
    # Achse war die einzige der Familie ohne ihn.  Jetzt gibt es ihn (eye.py, MINIMUM ueber
    # dieselbe Schleife, die schon das Maximum bildet -- keine zweite Detektorlogik).
    # Damit faellt die dimensionswidrige Zaehlvariante weg: sie verglich eine ANZAHL VERLETZTER
    # ATOME mit einer ANZAHL FRAMES.  Das war derselbe Fehler, den ich zwanzig Minuten vorher
    # bei `root_defects_increased` als solchen benannt hatte.
    #
    # ZWEI BEDINGUNGEN, EINE REICHT -- beide dimensionsrein:
    #   (1) das BESTE Frame verschlechtert sich ueber das Band   (Schwere gegen Schwere)
    #   (2) die Zahl der verletzenden Stellen steigt staerker als die Zahl der HINZUGEFUEGTEN
    #       Frames -- als Rueckfall, solange `bv_sev` in alten rows fehlt.
    # ⚠ Fehlt `smiles_ccdc_bv_sev` (rows von vor dem 23.08.), greift ausschliesslich (2) mit dem
    # alten, strengeren Verhalten.  Ein fehlendes Feld darf nie zur Lockerung fuehren.
    def _sccdc_fires(rc):
        _b, _c = B[rc], C[rc]
        if not (_b.get("topo_correct_frame") and rc not in _nd_base):
            return False
        if not (isinstance(_c.get("smiles_ccdc_worst_sev"), (int, float))
                and isinstance(_b.get("smiles_ccdc_worst_sev"), (int, float))):
            return False
        if (_c["smiles_ccdc_worst_sev"] - _b["smiles_ccdc_worst_sev"]) <= _sccdc_band:
            return False                              # nicht einmal das Maximum bewegt sich
        _bb, _cb = _b.get("smiles_ccdc_bv_sev"), _c.get("smiles_ccdc_bv_sev")
        if isinstance(_bb, (int, float)) and isinstance(_cb, (int, float)):
            if (_cb - _bb) > _sccdc_band:
                return True                           # (1) das BESTE Frame ist schlechter geworden
            return False                              # Maximum gehoben, Bestes unberuehrt -> Anhang
        # Rueckfall fuer rows ohne die neue Spalte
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
    # ⚠ 25.08.2026 -- DIESER TERM WAR FUER DIE SCHWERE BLIND, und der Beleg hat einen
    # Namen.  `sp3veto6k`, System TMC089612:
    #     torn_ligand_worst_n    7 -> 8      <- darauf stand der Term, also BLOCK
    #     torn_ligand_worst_sev  8.0 -> 5.4  <- der schlimmste Riss wird um ein Drittel MILDER
    # Ein Ligand mehr ist angerissen, aber der schwerste Riss ist deutlich besser
    # geworden.  Der Term zaehlt eine ANZAHL und sieht die SCHWERE nicht: acht leichte
    # Risse blocken, sieben katastrophale nicht.  Genau die Verwechslung, vor der der
    # Kommentar zwei Zeilen weiter oben selbst warnt ("this is NOT a flat count of tiny
    # anomalies; a torn bond is catastrophic").
    #
    # ⛔ DIE REPARATUR IST KEINE LOCKERUNG, sie ist an einer Stelle SCHAERFER:
    #   (0) steigt die SCHWERE, blockt es ab jetzt -- auch ohne dass die Anzahl steigt.
    #       Das konnte der alte Term NICHT, und es ist der gefaehrlichere Fall.
    #   (1) faellt die Schwere spuerbar, ist die Achse besser geworden; eine hoehere
    #       Anzahl MILDERER Risse ist dann keine Verschlechterung.
    #   (2) bleibt die Schwere gleich, gilt die alte Anzahlregel unveraendert,
    #       einschliesslich der Verrechnung angehaengter Frames.
    # Dieselbe Bauform wie `_pyr_fires` und `_sccdc_fires`: erst die BESTE/schwerste
    # Groesse, dann die Anzahl.  Band aus derselben Familie wie die uebrigen.
    _torn_band = float(os.environ.get("LOOP_TORN_SEV_BAND", "0.20"))

    def _torn_fires(rc):
        _b, _c = B[rc], C[rc]
        if not (_b.get("topo_correct_frame") and rc not in _nd_base):
            return False
        # ═══ ZWEIG (0) BESCHATTETE DIE EINZIGE ADDITIV-BEWUSSTE REGEL (29.08.2026) ═════
        #
        # `torn_ligand_worst_sev` ist laut `eye.py:2519` das PER-FRAME MAXIMUM
        # (`_tb["worst_max_sev"]`) ueber ALLE Frames -- nicht der beste Frame.  Ein
        # Maximum ueber eine WACHSENDE Menge kann nur steigen: haengt ein rein additiver
        # Mechanismus EIN Frame mit gerissener Bindung an, feuert (0), obwohl kein
        # vorhandenes Frame angefasst wurde.
        #
        # Die richtige Regel steht schon da -- Zweig (2) normiert gegen die Zahl der
        # HINZUGEFUEGTEN Frames.  Sie war nur unerreichbar: (0) greift vorher, sobald die
        # Schwere-Spalten da sind.  Also wird (0) auf den Fall beschraenkt, in dem ein
        # Maximum ueberhaupt aussagekraeftig ist: der Manifold ist NICHT gewachsen.
        #
        # ZWINGEND, NICHT PLAUSIBEL, an drei der sechs Faelle von `RVU_unioniso10k`:
        # TMC069255, TMC086741 und TMC018384 haben im Off-Arm `worst_sev` = EXAKT 0,0 -- kein
        # einziges Frame trug dort einen Riss.  `UNION` fuegt hinzu ohne zu ersetzen
        # (Vertragsbruch nur auf TMC124528/TMC128826/TMC167054, keines der sechs).  Die
        # vorhandenen Frames sind also unveraendert bei 0; der Anstieg auf 3,9/5,1/3,9
        # MUSS von einem hinzugefuegten Frame kommen.
        #
        # ⚠️ UND ES MACHT DEN TERM NICHT BLIND -- vorher gemessen, nicht gehofft:
        #    ueber 295 Armpaare feuert (0) 1787-mal, davon 553 (30,9 %) mit gewachsenem
        #    Manifold.  1234 Faelle (69,1 %) bleiben unveraendert sperren.
        # ⚠️ ZWEIG (1) BLEIBT UNBEDINGT: faellt die Schwere trotz MEHR Frames, ist das
        #    erst recht eine Verbesserung.
        _gewachsen = (isinstance(_nfr(_c), int) and isinstance(_nfr(_b), int)
                      and _nfr(_c) > _nfr(_b))
        _bs, _cs = _b.get("torn_ligand_worst_sev"), _c.get("torn_ligand_worst_sev")
        if isinstance(_bs, (int, float)) and isinstance(_cs, (int, float)):
            if (_cs - _bs) > _torn_band and not _gewachsen:
                return True                    # (0) der schwerste Riss wird SCHLIMMER
            if (_bs - _cs) > _torn_band:
                return False                   # (1) er wird MILDER -> Achse verbessert
        _bn, _cn = _b.get("torn_ligand_worst_n"), _c.get("torn_ligand_worst_n")
        if not (isinstance(_bn, int) and isinstance(_cn, int)):
            return False                       # Spalte fehlt -> nicht urteilen
        # ── (3) DIE SAUBERE FRAMEANZAHL, wenn das Auge sie mitliefert (05.09.2026) ──
        #    Vorregistriert in VORREGISTRIERUNG_2026_09_05_TORN_SAUBERE_FRAMES.md.
        #    Zweig (2) darunter vergleicht "Bindungen im schlimmsten Frame" gegen
        #    "Anzahl Frames" -- zwei verschiedene Groessen.  EIN angehaengtes Frame
        #    hebt ein Maximum um beliebig viel; TMC170547: worst_n 2 -> 5 bei 86 -> 87
        #    Frames, Schwere unveraendert 8,0, frame0_rmsd unveraendert -- und das
        #    sperrt SECHS breite Laeufe (Register #335).
        #    `n_frames_scored - n_frames_torn` = die SAUBEREN Frames.  Anhaengen
        #    veraendert sie nicht, Beschaedigen senkt sie -- nicht verduennbar, also
        #    nicht gamebar durch Hinzufuegen.
        #    ⛔ NUR wenn BEIDE Spalten in BEIDEN Armen liegen.  Sonst gilt (2)
        #       unveraendert: kein Freispruch aus Unwissen.
        #    ⚠️ Die Fehlklasse ist KLEIN: 16 von 213 Feuerungen (7,5 %) mit
        #       gewachsenem Manifold.  Der Term hat in 91,1 % recht -- repariert wird
        #       die Klasse, in der ein Maximum ueber eine wachsende Menge gelesen wird.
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
                return _sc < _sb               # (3) SAUBERE Frames gehen verloren
        return (_cn - _bn) > max(0, _nfr(_c) - _nfr(_b))   # (2) alte Anzahlregel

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
    # ===== DER BESTE FRAME KANN EIN ANDERER SEIN (2026-08-08) =====
    # Der Kommentar oben nimmt an, ein additiv ergaenztes Geschwister habe einen HOEHEREN
    # RMSD und werde deshalb nie best_valid -- "a diversity add can NEVER trip this floor".
    # Das ist EMPIRISCH FALSCH.  Gemessen an tpr6early/TMC193112:
    #
    #     best_valid_rmsd   2,040 -> 1,961     der ergaenzte TPR-6-Frame ist NAEHER
    #     coord_angle_best_maxdev   7,4 -> 7,4  der alte beste Frame ist unveraendert gut
    #     coord_angle_bv_sev        0,0 -> 2,5  gemessen wird aber der NEUE Frame
    #
    # best_valid ist der min-RMSD-Frame.  Ist der Kandidat naeher am Kristall, ist es ein
    # ANDERER Frame -- und dann vergleicht dieser Term die Achsenschwere ZWEIER VERSCHIEDENER
    # FRAMES und nennt die Differenz eine Regression.  Das ist ein Kategorienfehler, kein
    # Befund: bei TMC193112 ist nichts schlechter geworden, es ist ein Isomer dazugekommen, das
    # der Kristall nicht ist -- und dessen Winkel weichen naturgemaess ab.
    #
    # Es ist zugleich exakt der Goodhart, den dieses Repo selbst benennt: RMSD WAEHLT DEN
    # FRAME, AUF DEM DAS TOR MISST, und RMSD ist nach der obersten Projektregel das
    # schlechteste Instrument.
    #
    # DIE REGEL, eng und verlustseitig sicher: der Term schweigt NUR, wenn der Kandidat einen
    # BESSEREN besten Frame hat (kleinerer best_valid_rmsd) -- dann ist die Basis ein anderer
    # Frame.  Wird der beste Frame SCHLECHTER oder bleibt er gleich, feuert der Term
    # unveraendert; ein Mechanismus, der den kristallnaechsten Frame verschlechtert, kommt
    # also weiterhin nicht durch.  Und es wird GEZAEHLT, nie stillschweigend uebergangen.
    # ⚠ `_t2_bvrmsd_eps` und die Wache selbst stehen seit dem 25.08. WEITER OBEN (bei
    # `_frame_switched`), weil `poly_cshm_regressed` bei :1802 sie schon braucht -- also
    # vor dieser Stelle.  Hier bleibt nur der Alias, damit im gewachsenen Block darunter
    # nichts umbenannt werden muss und eine kuenftige Aenderung nicht versehentlich nur
    # EINEN der beiden Namen trifft.  Zwei Definitionen derselben Regel waeren genau die
    # Bauart, die in diesem Projekt schon mehrfach auseinandergelaufen ist.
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
    # ---- HOLISTIC PER-FRAME GEOMETRY-QUALITY FLOOR (User 2026-07-19: "vollständigkeit nur bis zu dem
    # Grad wo sie keine gesamtheitlichen Regressionen in der Pro-Frame-Geometrie-Qualität hat").  The
    # per-system tier2 floors above block a LARGE single-axis single-system rise (> band); this AGGREGATE
    # floor blocks the completeness-chase's SILENT quality TAX -- many SMALL per-frame degradations, each
    # UNDER the per-axis band (so no single system trips tier2_regressed) that COLLECTIVELY worsen the
    # emitted frames' geometry.  Per system, sum the BAND-NORMALISED rise across the tier2 realism axes
    # (units-correct: each axis's Δ / its own band -> degrees and severities become comparable), then
    # average over the valid-baseline deterministic intersection.  DIVERSITY-SAFE BY CONSTRUCTION: every
    # term is a BEST-VALID-FRAME severity, which never shifts to a legitimately-added distorted sibling ->
    # a pure completeness ADD cannot inflate it (only a real degradation of the crystal-matching frame
    # does).  0 on a self-compare; an axis unmeasured on either side contributes 0 (dormant).  Refs + worst
    # axes are ALWAYS reported (the direction to loop -- User: "schauen was es sagt und in die Richtung
    # loopen"), even below the block band.  Env: LOOP_QUALITY_AGG_BAND (per-system-avg band-fractions,
    # generous default so it fires only on a CLEAR holistic drop -- a false block stalls the loop);
    # DELFIN_GATE_QUALITY_AGG=0 reverts.
    _agg_on_flag = os.environ.get("DELFIN_GATE_QUALITY_AGG", "1") == "1"
    _agg_band = float(os.environ.get("LOOP_QUALITY_AGG_BAND", "0.5"))
    # RAHMENWECHSEL-WACHE, dieselbe wie bei `tier2_regressed` und `poly_cshm_regressed`.
    # Dieser Aggregatwert liest die GLEICHEN `*_bv_sev`-Spalten wie tier2 und mit denselben
    # Baendern (`_AGG_AXES = _TIER2_AXES + poly`), hatte die Wache aber nicht.  Gemessen:
    # 55 von 113 refs (48,7 %) mit einem BESSEREN besten Frame -- dort verglich er zwei
    # verschiedene Frames.  Der Term blockiert 24 von 85 Verdikten.
    # ⚠ AUS DEM POOL genommen, nicht mit null bewertet: `_agg_delta` ist ein MITTEL ueber
    # `_agg_pool` (:2391).  Ein System drin zu lassen und mit 0 zu zaehlen wuerde den
    # Mittelwert verduennen -- also etwas anderes messen statt weniger.  `tier2_regressed`
    # ueberspringt aus demselben Grund ganz (`continue`, :2307).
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
    # only buildable at LOW quality MAY be dropped ("weniger ist mehr, aber am CCDC-Floor, perfekt in
    # Geometrie").  So the generic `isomers_lost` count-floor is SOFTENED; ALL CCDC-anchored floors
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
    # ═══ ZWEI TMC098611, DIE ES ANDERSWO SCHON GIBT -- Vorgabe AUS (30.08.2026) ═════════
    #
    # ANLASS.  `RVU_unioniso10k` (n=9260, cap_gained=204) wird von ZWOELF Systemen
    # gesperrt.  Neun davon sind kein Schaden, und beide Ursachen haben im Code bereits
    # eine Wache -- nur nicht HIER:
    #
    # (A) RAHMENWECHSEL.  `manifold_gate` enthaelt `2*_caq` (eye.py:3276-3297), und `_caq`
    #     liest die Achsen des BESTEN GUELTIGEN Frames.  Baut ein Mechanismus erstmals
    #     die Haendigkeit des Kristalls, wird ein ANDERER Frame der beste -- und der
    #     Achsenvergleich haelt zwei VERSCHIEDENE Frames gegeneinander.  Genau dafuer
    #     existiert `_frame_switched` (:2164), verdrahtet an tier2 (:2943) und zwei
    #     weiteren Stellen, aber nie an `good_regressions`.
    #     Gemessen: TMC102584 0,825->0,629 · TMC212174 1,218->0,760 · TMC038265 0,573->0,473 ·
    #     TMC115121 0,950->0,608 · TMC033134 1,629->0,690 -- alle mit BESSEREM besten Frame.
    #
    # (B) GEWACHSENE THEORIE.  `manifold_gate` addiert `2*n_missing_iso` ohne zu pruefen,
    #     ob `n_isomers_theory` in beiden Armen DIESELBE ist.  Waechst die Theorie
    #     (TMC126873 3->7, TMC146793 3->7, TMC040568 3->6), zaehlt "fehlend" gegen eine ANDERE
    #     Bezugsgroesse.  `isomers_lost` prueft genau das laengst -- der gefaltete
    #     Torwert nicht.
    #
    # 🔑 DAS IST KEIN LOCKERN, SONDERN WIDERSPRUCHSFREIHEIT.  Beide Regeln gelten im
    #    selben Tor bereits fuer benachbarte Terme.  Hier fehlten sie.
    #
    # ⚠️ DIE HARTE BEDINGUNG BLEIBT: entschuldigt wird NUR, wenn der Kandidat auf den
    #    ANDEREN Torbestandteilen nicht schlechter ist -- `best_frame_gate` und
    #    `broken_frac` duerfen NICHT steigen.  Damit bleiben echte Verschlechterungen
    #    Sperrer.  Gegengeprueft an den gemessenen Faellen: TMC011289 (broken_frac
    #    0,0->0,2) und TMC146793 (0,167->0,35) werden NICHT entschuldigt, TMC124528, TMC128826
    #    und TMC167054 ebensowenig.
    #
    # ⚠️ UND SIE LANDET DIESEN LAUF NICHT.  Nach der Wache bleiben TMC124528, TMC128826,
    #    TMC167054, TMC011289 und TMC146793 als Sperrer -- die Wache ist also kein
    #    Freifahrtschein fuer den Lauf, an dem sie gefunden wurde.  Genau deshalb
    #    darf sie ueberhaupt gebaut werden.
    _gr_guard = os.environ.get("LOOP_GATE_GOODREG_FRAME_GUARD", "0") == "1"
    _GR_GRUND = {}   # rc -> warum NICHT entschuldigt (siehe unten)

    def _gr_excused(rc):
        """Ist der Toranstieg ein Vergleich zweier VERSCHIEDENER Groessen statt ein Schaden?"""
        if not _gr_guard:
            return False
        _b, _c = B[rc], C[rc]
        # Grundbedingung: die uebrigen Torbestandteile duerfen NICHT schlechter werden.
        # ── WARUM NICHT ENTSCHULDIGT, SICHTBAR (01.09.2026) ────────────────────────
        # GEMESSEN an `bbre6k`: die Wache entschuldigt 0 von 2 -- und das kann DREI
        # verschiedene Dinge heissen (best_frame_gate gestiegen · broken_frac
        # gestiegen · weder Rahmen- noch Theoriewechsel).  Die drei fuehren zu
        # ENTGEGENGESETZTEN Schluessen: die ersten beiden sagen "echter Schaden",
        # der dritte sagt "die Wache greift hier gar nicht".  Ohne Trennung liest
        # sich jede Null gleich -- derselbe Fehler wie bei `gelaufen` gegen
        # `getroffen` (01.09. Vormittag).  Deshalb wird der GRUND vermerkt.
        for _k in ("best_frame_gate", "broken_frac"):
            _bv, _cv = _b.get(_k), _c.get(_k)
            if not isinstance(_bv, (int, float)) or isinstance(_bv, bool) \
               or not isinstance(_cv, (int, float)) or isinstance(_cv, bool):
                _GR_GRUND[rc] = "%s NICHT IN DEN ZEILEN" % _k
                return False
            if _cv > _bv + 1e-9:
                _GR_GRUND[rc] = "%s GESTIEGEN %.3f -> %.3f (echter Schaden)" % (_k, _bv, _cv)
                return False
        # (A) besserer bester gueltiger Frame -> der Achsenvergleich laeuft ueber zwei Frames
        if _frame_switched(rc):
            return True
        # (B) andere Isomer-Theorie -> `n_missing_iso` ist nicht vergleichbar
        #
        # ⛔ VERSCHAERFUNG 30.08.2026 -- ZWEIG (B) GILT NICHT AUF EINER REINEN
        #    AUGENACHSE.  Gefunden am zweiten Lauf, an dem die Wache je gemessen
        #    wurde: `RVD_donor_aus` -> `RVD_donor_an` (Donorschnitt, #98).  Dort
        #    entschuldigte sie ALLE 27 `good_regressions` und machte
        #    `never_worse_ok` wahr -- und das war FALSCH.
        #
        #    Die Begruendung von (B) lautet: die Theorie hat sich bewegt, also
        #    vergleicht `n_missing_iso` zwei verschiedene NENNER.  Das gilt, wenn
        #    der KANDIDAT anders BAUT.  Stammen aber beide Arme aus DEMSELBEN
        #    Bauarchiv (140 990 Frames je Arm, identisch), dann hat sich nicht der
        #    Nenner verschoben, sondern das AUGE liest den Kristall jetzt richtig.
        #    Die NEUE Theorie ist dann die WAHRE, und die neu fehlenden Isomere
        #    fehlen wirklich.  Die Wache wuerde eine echte, gerade erst sichtbar
        #    gewordene Luecke wegerklaeren -- auf genau der Achsenart, deren
        #    ganzer Zweck die Korrektur der Theorie ist.
        #
        #    Zweig (A) bleibt unberuehrt: ein Rahmenwechsel ist auch auf einer
        #    Augenachse ein Vergleich zweier verschiedener Frames.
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

    # ═══ DER WANDERNDE NENNER, RECHNERISCH STATT DEM NAMEN NACH (02.09.2026) ═══════
    #                                   Vorgabe AUS: LOOP_GATE_GOODREG_DENOM_GUARD=1
    #
    # WAS GEMESSEN WURDE.  Von 28 nachrechenbaren `good_regressions` sind ELF kein
    # Schaden, sondern die Isomer-THEORIEZAHL.  `manifold_gate` ist
    #     best_frame_gate + 3*broken_frac + 2*n_missing_iso + 2*caq   (eye.py:1922-1925,
    #     :3343)
    # und der dritte Summand zaehlt gegen eine Bezugsgroesse, die sich mitbewegen kann.
    # BELEGFALL TMC222240 (`RVD_donor_aus` -> `RVD_donor_an`):
    #     n_isomers_missing  10 -> 62      n_isomers_theory  14 -> 66
    #     GEBAUT = theory - missing         4 ->  4   UNVERAENDERT
    #     Strafe  genau +104,00 = 2*(62-10)
    # Nichts ist kaputtgegangen; die Theorie ist gewachsen, und "fehlend" wird gegen
    # einen ANDEREN Nenner gezaehlt.  Drei Faelle bauen sogar MEHR und werden trotzdem
    # bestraft (TMC208623 1->2, TMC162417 1->4, TMC129320 1->5).
    #
    # ⛔ WARUM NICHT EINFACH ZWEIG (B) DER RAHMENWACHE OBEN.  Der prueft NUR, ob
    #    `n_isomers_theory` verschieden ist, und ist seit dem 30.08. auf einer reinen
    #    Augenachse GESPERRT -- aus gutem Grund: dort entschuldigte er alle 27 Faelle
    #    und machte `never_worse_ok` faelschlich wahr.  Diese Wache hier ist eine
    #    ANDERE und deutlich engere Frage, und deshalb darf sie auch dort greifen:
    #
    #      (a) DIE STRAFE MUSS DER NENNER SEIN.  Rest := Delta - 2*(missing_c-missing_b).
    #          Der Rest ist per Konstruktion genau der NICHT-Nenner-Teil des Tores,
    #          also  d(best_frame_gate) + 3*d(broken_frac) + 2*d(caq)  -- jeder
    #          Summand echte Qualitaet.  Er muss klein sein.
    #      (b) DIE GEBAUTE ZAHL DARF NICHT SINKEN.  theory - missing ist der Zaehler,
    #          und ein gesunkener Zaehler ist ein echter Verlust, ganz gleich was der
    #          Nenner tut.  Das ist die Bedingung, die Zweig (B) fehlte.
    #
    #    ⇒ Die 27 Faelle von `RVD_donor`, die (B) faelschlich freisprach, muessen
    #      hier einzeln durch (a) UND (b).  Wer beides besteht, hat nachweislich nicht
    #      weniger gebaut und nachweislich nichts anderes verschlechtert.
    #
    # DIE TOLERANZ IN (a) IST AN DEN GEMESSENEN RESTEN GEEICHT, nicht gewaehlt:
    #     TMC130259 0,10 · TMC137965 0,02 · TMC145817 0,70 | TMC126539 2,25 · TMC147930 2,10
    # Zwischen 0,70 und 2,10 liegt ein Faktor DREI -- die Reste bilden zwei Haufen, und
    # 1,0 liegt in der Luecke.  Die Zahl hat ausserdem drei unabhaengige Lesarten, die
    # alle dasselbe sagen: 1,0 ist EINE ganze Einheit `best_frame_gate`, oder EIN
    # DRITTEL des gesamten `broken_frac`-Bereichs (der Summand laeuft 0..3), oder EIN
    # HALBES Bandmass kristallverankerter Qualitaet (`caq` geht mit 2,0 ein).  Unterhalb
    # davon kann der Rest keinen Defekt tragen, den jemand Schaden nennen wuerde.
    # ⚠️ TMC126539 (2,25) und TMC147930 (2,10) BLEIBEN BEWUSST SPERRER.  Das sind 42-45 % des
    #    Schwerebandes (severe=5,0), also bis zu ~1,1 Bandmass kristallverankerter
    #    Qualitaet -- genau die Klasse Schaden, fuer die `tier2` und `quality_agg`
    #    ueberhaupt existieren.  Sie stehen mit ihrem Rest namentlich in
    #    `goodreg_denom_grund`; wer sie spaeter anders bewerten will, hat die Zahl vor
    #    sich, statt sie neu herleiten zu muessen.
    #    🔬 BEIDE SIND AN ECHTEN ZEILEN NACHGERECHNET, nicht uebernommen: das Paar ist
    #       `torsff6k_off -> torsff6k_on`, dort steht TMC126539 auf Tor +8,25 bei
    #       missing 0->3 (Nenner 6,00, Rest 2,25) und TMC147930 auf +8,10 (Rest 2,10) --
    #       auf die zweite Stelle genau.  `harness/torwachen_selbsttest.py` rechnet es
    #       bei jedem Lauf gegen die Zeilen nach, damit die Eichung nicht Erzaehlung
    #       bleibt.  Und Bedingung (b) hat dort ebenfalls einen echten Fall: TMC137965
    #       baut 3 -> 1 und wird deshalb nie entschuldigt, egal was der Nenner tut.
    # ⚠️ Der Rest ist NACH OBEN begrenzt, nach unten nicht: faellt die Qualitaet
    #    zusammen mit dem Nenner (Rest stark negativ), ist das kein Schaden.
    # ⚠️ FEHLT `n_isomers_missing` oder `n_isomers_theory` in EINEM Arm, wird NICHT
    #    entschuldigt -- eine fehlende Zahl darf nie freisprechen (dieselbe Regel wie
    #    bei `build_unscored`, `_feuert` und der Chunkzahl oben).
    _gd_guard = os.environ.get("LOOP_GATE_GOODREG_DENOM_GUARD", "0") == "1"
    try:
        _GD_TOL = float(os.environ.get("LOOP_GOODREG_DENOM_TOL", "1.0"))
    except Exception:
        _GD_TOL = 1.0
    _GD_GRUND = {}   # rc -> warum NICHT entschuldigt
    _GD_BELEG = {}   # rc -> die Rechnung, mit der entschuldigt wurde

    def _gd_excused(rc):
        """Ist der Toranstieg der gewanderte Isomer-NENNER statt ein Schaden?"""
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
        # (b) DIE GEBAUTE ZAHL.  Zuerst geprueft: ein gesunkener Zaehler ist ein
        # Verlust, ueber den die Nennerrechnung gar nicht erst urteilen darf.
        _geb_b, _geb_c = _tb - _mb, _tc - _mc
        if _geb_c < _geb_b:
            _GD_GRUND[rc] = ("GEBAUT GESUNKEN %d -> %d (theory %d->%d, missing %d->%d) "
                             "-- echter Verlust" % (_geb_b, _geb_c, _tb, _tc, _mb, _mc))
            return False
        # (a) ERKLAERT DER NENNER DIE STRAFE?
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

    # ══ DRITTE WACHE: DER ANKER IST GEWANDERT, NICHT DIE QUALITAET GEFALLEN ══════
    # (04.09.2026, Nutzerentscheidung nach Register #309.)
    #
    # BEFUND, DER DAS AUSLOEST.  Von zwoelf Sperrsystemen der drei naechsten
    # Kandidaten haben ELF einen exakt enthaltenen Bestand (`Frames(off) ⊆
    # Frames(on)` als Multimenge).  Bei DREIEN -- TMC038265, TMC115121, TMC212174 --
    # steigt `manifold_gate` um 7 bis 10 Punkte, waehrend JEDE sichtbare
    # Komponente besser wird:
    #     TMC038265  gate  6,2->16,1  broken 0->0        missing 2->1  rmsd 0,573->0,473
    #     TMC115121  gate  2,7->11,5  broken 0,25->0,17  missing =     rmsd 0,950->0,608
    #     TMC212174  gate  4,5->11,5  broken 0,55->0,43  missing =     rmsd 1,218->0,760
    #
    # WORAUS DER ANSTIEG KOMMT.  `manifold_gate` ist
    #     min(reals) + 3*broken_frac + 2*n_missing_iso + 2*_caq
    # `broken_frac` faellt, `n_missing_iso` steigt nicht, und `min(reals)` ist ein
    # MINIMUM ueber Frames -- durch Anhaengen kann es nur FALLEN.  ⇒ Der Anstieg
    # sitzt zwingend in `2*_caq`, und `_caq` (`eye.py:3323-3339`) liest fuenf
    # Kristallabweichungen am BEST-VALID-FRAME.  Genau dieses Frame hat sich
    # bewegt: `best_valid_rmsd` faellt in allen dreien deutlich.
    # ⇒ EIN BESSERES FRAME WURDE ZUM ANKER, UND DAS BESSERE FRAME IST AUF DEN
    #   KRISTALLACHSEN SCHLECHTER.  Das ist die Doktrin "was HINZUFUEGT landet,
    #   was WAEHLT stirbt" -- hier bestraft das Tor eine Verbesserung.
    #
    # ⚠️ ABGRENZUNG ZU `_gd_excused`.  Die Nennerwache entschuldigt, wenn der
    #    Anstieg vom Isomer-NENNER kommt, und verweigert ausdruecklich, wenn der
    #    Ueberhang "Qualitaet (best_frame_gate / broken_frac / caq)" ist (siehe
    #    ihren eigenen Grundtext oben).  Das ist RICHTIG, solange niemand
    #    nachweist, WOHER die Qualitaetsaenderung kommt.  Diese Wache liefert
    #    genau diesen Nachweis -- und nur dann.
    #
    # ⚠️ NICHT GAMEBAR, und das ist die Bedingung fuer eine Lockerung: sie
    #    verlangt, dass ALLE anderen Torbestandteile nachweislich NICHT
    #    schlechter werden, dass der Bestand gewachsen und Frame 0 unveraendert
    #    ist, und dass der beste RMSD STRENG besser wird.  Wer Frames loescht,
    #    erfuellt sie nicht.  Wer irgendeine Komponente verschlechtert, ebenso
    #    nicht.
    _GA_TOL = float(os.environ.get("LOOP_GATE_ANCHOR_MOVE_EPS", "1e-3"))
    _ga_guard = os.environ.get("LOOP_GATE_ANCHOR_MOVE_GUARD", "0") == "1"
    _GA_BELEG, _GA_GRUND = {}, {}

    def _ga_excused(rc):
        """Ist der Toranstieg ein GEWANDERTER ANKER statt gefallene Qualitaet?"""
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

    # ⚠️ REIHENFOLGE MIT ABSICHT: `_gr_excused` zuerst, damit `_GR_GRUND` bei Vorgabe
    #    Zeichen fuer Zeichen dasselbe enthaelt wie bisher.  Steht die Nennerwache aus,
    #    ist `_gd_excused` ein sofortiges False und der Ausdruck ist byte-identisch.
    #    Die Ankerwache kommt ZULETZT, aus demselben Grund.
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
        # Von der Wache entschuldigt (Vorgabe AUS).  MUSS im Verdikt stehen: eine
        # Entschuldigung, die man nicht nachzaehlen kann, ist eine stille Torlockerung.
        "n_good_regressions_excused": len(good_regressions_excused),
        "good_regressions_excused_refs": good_regressions_excused[:12],
        "goodreg_frame_guard": bool(_gr_guard),
        # WARUM nicht entschuldigt -- je System.  Ohne das liest sich jede Null
        # gleich, obwohl "Schaden gemessen" und "Wache greift nicht" das Gegenteil
        # voneinander sind (siehe Kommentar bei `_gr_excused`).
        "goodreg_guard_grund": dict(_GR_GRUND),
        # ---- DIE NENNERWACHE, getrennt ausgewiesen (Vorgabe AUS -> alles leer/false).
        # BEWUSST EIGENE SCHLUESSEL und nicht in die Rahmenwache hineingerechnet: sie misst
        # etwas anderes (gewanderte Bezugsgroesse statt gewechseltes Frame), und ein Feld,
        # das zwei Dinge zaehlt, ist hinterher nicht mehr zerlegbar -- dieselbe Begruendung
        # wie bei `poly_became_unassessable` gegenueber `poly_type_lost`.
        "goodreg_denom_guard": bool(_gd_guard),
        "goodreg_denom_tol": _GD_TOL,
        "n_good_regressions_denom_excused": len(_GD_BELEG),
        "goodreg_denom_excused_refs": sorted(_GD_BELEG)[:12],
        # DIE RECHNUNG je entschuldigtem System -- ohne sie waere die Entschuldigung
        # nicht nachrechenbar, und eine nicht nachrechenbare Entschuldigung ist still.
        "goodreg_denom_beleg": dict(_GD_BELEG),
        # ...und WARUM ein System NICHT entschuldigt wurde.  "gebaut gesunken",
        # "Rest zu gross" und "Zahl fehlt" fuehren zu entgegengesetzten Schluessen.
        "goodreg_denom_grund": dict(_GD_GRUND),
        # ---- WELCHE Systeme?  BIS 25.08. STAND DAS NIRGENDS. -----------------------------
        # `n_good_regressions` blockiert 45 von 85 Verdikten -- haeufiger als fast jeder
        # andere Term -- und seine betroffenen Systeme wurden NIE aufgeschrieben.  Es gab nur
        # `worst_regressions`: die zwoelf groessten Deltas, gemischt mit den KOSMETISCHEN
        # (Systeme ohne gueltige Grundlinie, die hier gerade NICHT zaehlen).  Wer aufmachen
        # wollte, warum ein Lauf an diesem Term stirbt, fand keine einzige Kennung.
        #
        # Ein Blocker ohne Namensliste ist nicht diagnostizierbar -- und damit auch nicht
        # reparierbar.  Genau daran ist heute die Pruefung von `sp3veto6k` fast gescheitert:
        # `blocker_pruefung.py` liest `<term>_refs`, und fuer diesen Term gab es keine.
        #
        # ⚠ Der Term selbst bleibt Zeichen fuer Zeichen unveraendert.  Das hier ist reine
        # BERICHTERSTATTUNG -- dieselbe Form wie bei allen anderen Termen (`_refs`, auf 12
        # gekuerzt), damit `blocker_pruefung.py` ihn ohne Sonderfall findet.
        # Struktur nachgesehen, nicht geraten (`diffs`, :2415): (rc, delta, vorher, nachher).
        # Deshalb steht hier nicht nur die Kennung, sondern das GANZE Tripel -- ein Delta
        # ohne seine Ausgangslage sagt nicht, ob aus 4 -> 74 oder aus 70 -> 140 wurde, und
        # das ist der Unterschied zwischen "kaputtgemacht" und "Luecke sichtbar geworden".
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
        # GEBAUT, aber vom Auge nicht gewertet (--ab wertet nur die nicht-byte-identischen).
        # KEIN Verlust -- aber auch kein Freispruch: eine fehlende Messung ist eine fehlende
        # Messung.  Wer den historischen Boden ueber einen --ab-Arm rechnet, sieht hier, wie
        # gross der ungemessene Teil war.
        "build_unscored": len(build_unscored), "build_unscored_refs": build_unscored[:12],
        # NIE VERSUCHT (nicht im Pool des Kandidaten).  Ausserhalb des Geltungsbereichs --
        # sichtbar, damit niemand einen Pool-Unterschied fuer ein Urteil haelt.
        "build_out_of_scope": len(build_out_of_scope), "build_out_of_scope_refs": build_out_of_scope[:12],
        # ⚠ 2026-08-09: hier standen NUR die zwoelf abgeschnittenen Refcodes und KEINE Zahl.
        # Ein Lauf mit 200 lastbedingten Timeouts sah damit aus wie einer mit zwoelf.  Genau
        # diese Zahl entscheidet aber, ob ein `build_lost` ein Befund ueber den Hebel ist oder
        # ueber die Maschine: der Kommentar sechs Zeilen weiter oben sagt "a timeout is
        # LOAD-dependent (re-measure)" -- und dann war sie nicht ablesbar.
        # Gemessen am selben Tag: unter Vollast liegt der p90 einer Bauzeit bei 830 s gegen ein
        # Zeitlimit von 900 s.  Der Anteil ist also kein Randfall, sondern zweistellig.
        # Die Zeitlimit-Verluste, die seit dem 25.08. NICHT mehr gattern -- ausgewiesen,
        # nicht verschwiegen.  Ohne diese Zeile waere `build_lost_timeout_only` ein
        # Zaehler ohne Wirkzeile, und der Leser saehe nur eine kleiner gewordene Zahl
        # ohne zu erfahren, warum.
        "build_lost_timeout_not_gating": len(build_lost_timeout_only),
        "build_lost_timeout_not_gating_refs": build_lost_timeout_only[:12],
        "build_lost_timeout_n": len(lost_timeout), "build_lost_hard_n": len(lost_hard),
        "build_lost_timeout": lost_timeout[:12], "build_lost_hard": lost_hard[:12],
        # Speichergrenze je System (LOOP_PER_BUILD_MEM_GB, 05.10.2026): in build_lost_timeout*
        # enthalten (dieselbe Zensur), hier getrennt sichtbar.  Schluessel nur, wenn es "oom" gibt.
        **({"build_lost_oom_n": sum(1 for rc in lost_timeout if _cand_status.get(rc) == "oom"),
            "build_lost_oom": [rc for rc in lost_timeout if _cand_status.get(rc) == "oom"][:12]}
           if any(_cand_status.get(rc) == "oom" for rc in lost_timeout) else {}),
        # BEIDE ARME, nicht nur der Kandidat.  Ein Timeout in der BASIS laesst das System aus
        # `both` verschwinden -- die Messung schrumpft still, und keine Zahl sagt um wie viel.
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
        # Verlust der BEURTEILBARKEIT: benannt -> null.  Zu 98,63 % heisst das, der
        # Kandidat hat dem System sein letztes realistisch-UND-topologiekorrektes
        # Frame genommen.  Vorgabe AUS -> immer 0, byte-identisch.
        "poly_became_unassessable": len(poly_became_unassessable),
        "poly_became_unassessable_refs": poly_became_unassessable[:12],
        "broken_regressed": len(broken_regressed), "broken_regressed_refs": broken_regressed[:12],
        "hard_frames_regressed": len(hard_frames_regressed), "hard_frames_regressed_refs": hard_frames_regressed[:12],  # GATING (any new hard finding on an existing frame)
        "ccdc_pucker_lost": len(ccdc_pucker_lost), "ccdc_pucker_lost_refs": ccdc_pucker_lost[:12],  # GATING (conformer axis, loss-only)
        "ccdc_backbone_lost": len(ccdc_backbone_lost), "ccdc_backbone_lost_refs": ccdc_backbone_lost[:12],  # GATING (conformer axis, loss-only frac)
        # ── DIE GEWINNSEITE.  NICHT GATING -- BERICHTEND. ────────────────────────────
        # Ohne diesen Block waeren die sechs Zaehler oben berechnet und WEGGEWORFEN;
        # genau diese Bauart ("Zaehler ohne Wirkzeile") ist heute schon zweimal
        # aufgeflogen -- im Ruecknahmetor und beim kappa3-Messwerkzeug.  Hier ist die
        # Wirkzeile: sie stehen im Verdikt und sind damit auswertbar.
        # ⚠ Sie blockieren NICHTS und sollen es vorerst auch nicht.  Sie machen den
        #   Fortschritt zum Ziel -- "der Manifold enthaelt Isomer UND Konformer des
        #   Kristalls" -- zum ersten Mal zu einer Zahl, gegen die man einen Verlust
        #   halten kann.  Ob man das DARF, entscheidet eine spaetere Messung ueber den
        #   Verdiktkorpus, nicht diese Zeile.
        "ccdc_isomer_gained": len(ccdc_isomer_gained), "ccdc_isomer_gained_refs": ccdc_isomer_gained[:12],
        "ccdc_pucker_gained": len(ccdc_pucker_gained), "ccdc_pucker_gained_refs": ccdc_pucker_gained[:12],
        "ccdc_backbone_gained": len(ccdc_backbone_gained), "ccdc_backbone_gained_refs": ccdc_backbone_gained[:12],
        "ccdc_arrangement_gained": len(ccdc_arrangement_gained), "ccdc_arrangement_gained_refs": ccdc_arrangement_gained[:12],
        "stereo_config_gained": len(stereo_config_gained), "stereo_config_gained_refs": stereo_config_gained[:12],
        "ccdc_pyramid_gained": len(ccdc_pyramid_gained), "ccdc_pyramid_gained_refs": ccdc_pyramid_gained[:12],
        # Die EINE Zahl, die das Ziel zusammenfasst: netto gewonnene Kristall-Merkmale.
        # Positiv heisst "der Manifold enthaelt MEHR vom Kristall als vorher".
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
        # Systeme, deren bv_sev-Anstieg NICHT gewertet wurde, weil der Kandidat einen
        # BESSEREN (also anderen) besten Frame hat -- der Term haette dort zwei verschiedene
        # Frames verglichen.  Sichtbar, damit es nie stillschweigend passiert.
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
        # spiegelbildlich, IMMER mitgeschrieben (auch bei Vorgabe AUS) -- damit die
        # Reichweite in jedem Verdikt nachlesbar ist, bevor der Term jemals gattet
        "isomers_gained": len(isomers_gained), "isomers_gained_refs": isomers_gained[:12],
        "isomers_net_gate": bool(_iso_net),
        "isomers_unverifiable": len(isomers_unverifiable), "isomers_unverifiable_refs": isomers_unverifiable[:8],
        # Umbenennungen unter LOOP_GATE_ISOMERS_DISTINCT (Vorgabe AUS -> immer 0); mitgeschrieben,
        # damit ein Verdikt sagt, WIE VIELE 'Verluste' der Schalter als Zuordnung gelesen hat.
        "isomers_relabelled": len(_iso_relabelled), "isomers_relabelled_refs": [d["rc"] for d in _iso_relabelled[:12]],
        "realism_lost": len(realism_lost), "realism_lost_refs": realism_lost[:12],
        "realism_pillar_failed": len(realism_pillar_failed), "realism_pillar_failed_refs": realism_pillar_failed[:12],
        "rt_unscored": len(rt_unscored), "rt_unscored_refs": rt_unscored[:12],
        "rt_unscored_timeout_not_gating": len(rt_unscored_timeout_only),
        "rt_unscored_timeout_not_gating_refs": rt_unscored_timeout_only[:12],
        # (28.08.: die Zeile stand hier ZWEIMAL identisch -- Python nahm die zweite, also
        #  folgenlos, aber eine doppelte Zeile in einem Verdikt liest sich wie zwei Quellen.)
        "eye_mismatch": eye_mismatch, "eye_version_base": _ev["base"], "eye_version_cand": _ev["cand"],
        # Der Schalterstand gehoert MIT ins Verdikt: `eye_version` haengt an den Dateien,
        # nicht an den Schaltern, und zwei Lesungen derselben Dateien mit verschiedenen
        # Abdruck-Schaltern sind NICHT dasselbe Instrument.  `null` heisst "alter Stempel,
        # Stand unbekannt" -- dann greift der Fail-safe und nur `eye_version` zaehlt.
        "eye_switch_mismatch": eye_switch_mismatch,
        "eye_switches_base": _esw["base"], "eye_switches_cand": _esw["cand"],
        # Welche Schluessel die Nebenlaeufigkeits-Wache ueberhaupt uebergangen hat.
        # LEER bei Vorgabe -- und eine Wache, die man nicht nachzaehlen kann, waere
        # eine stille Torlockerung, darum steht die Liste im Verdikt und nicht nur im Log.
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
        # ═══ NETTO STATT NULL AUF DEN SIEBEN GEPAARTEN ACHSEN (26.08.2026) ═══════════
        # Gemessen ueber alle 197 gespeicherten Paare: 183 hatten Pools unter 5000 und
        # konnten per Regel NIE landen.  Von den VIERZEHN mit Landegroesse ist keines
        # gelandet -- darunter unioniso10k mit cap_LOST=3 gegen cap_gained=204 auf 9771
        # Systemen, sp3veto6k mit 0 gegen 34, aromrad6k mit 2 gegen 44.
        # Ein Tor, das 204 Gewinne wegen 3 Verlusten abweist, kann nicht ja sagen.
        # Die sieben Achsen mit GEMESSENER Gewinnseite urteilen darum netto.
        # ⛔ PRO ACHSE, nicht global -- ein Isomerverlust ist NICHT mit einem
        #    Faltungsgewinn verrechenbar (ein Mittelwert sieht keine tote Klasse, 04.08.).
        # ⛔ Alles Strukturelle bleibt bei NULL: build_lost, poly_*, broken_regressed,
        #    torn_ligand, root_defects, good_regressions, realism_*.
        # ⚠️ `never_worse_ok_strict` steht daneben und sagt, was die alte Regel gesagt haette.
        "never_worse_ok": bool(len(cap_lost) <= len(cap_gained) and len(good_regressions) == 0
                               and len(build_lost) == 0 and not axis_confound
                               and len(rt_lost) == 0 and len(rt_unscored) == 0
                               and len(poly_lost) == 0 and (len(isomers_lost) == 0 or _quality_weighted
                                                            # NETTO-ZWEIG, Vorgabe AUS: ein Mechanismus, der MEHR Isomere
                                                            # realisiert als er verliert, wird nicht mehr allein durch die
                                                            # Verlustseite gesperrt -- dieselbe Bilanzregel, die
                                                            # `ccdc_isomer_lost <= ccdc_isomer_gained` seit jeher benutzt.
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
                               # CONFORMER completeness (User 2026-07-14 "den Konformerverlust mit rein
                               # draten"): the crystal's ring-pucker (ligand + metallacycle) that WAS
                               # realised must not go true->false.  Loss-only + deterministic-scoped ->
                               # 0 on a self-compare; verified 0 spurious on the D8 additive A/B.
                               and len(ccdc_pucker_lost) <= len(ccdc_pucker_gained)
                               and len(ccdc_backbone_lost) <= len(ccdc_backbone_gained)
                               # CCDC-anchored ligand/hybridisation-quality axes (User 2026-07-15
                               # "alles was das Auge sieht muss ins Gate"): biaryl twist, backbone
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
                               # regressions), NOT the deactivated CCDC-Mogul (User: "kein Mogul, Batterie
                               # ist der Floor").  The mogul-derived terms are empty when mogul is off, and
                               # still BLOCK if it was explicitly run (LOOP_ENABLE_MOGUL=1):
                               and len(realism_regressed) == 0 and len(realism_lost) == 0
                               and len(realism_pillar_failed) == 0
                               and bool(_rt["base"] and _rt["cand"])),
        # ---- DAS ALTE URTEIL, UNVERAENDERT DANEBEN (26.08.2026) ----------------------
        # Die Netto-Regel oben lockert GENAU sieben Bedingungen: statt `== 0` steht dort
        # `<= len(Gewinn)`.  Das strenge Urteil ist damit exakt "netto UND alle sieben
        # auf null" -- keine Verdopplung der 60-zeiligen Bedingung, und per Konstruktion
        # nicht auseinanderlaufbar.
        # ⚠️ OHNE DIESE ZEILE waere die Lockerung unsichtbar, und genau das ist die
        #    Schoenfaerberei, die hier verboten ist.  Wer wissen will, was die
        #    Null-Verlust-Regel gesagt haette, liest es hier ab.
        "never_worse_ok_strict": bool(
            len(cap_lost) == 0 and len(ccdc_isomer_lost) == 0
            and len(ccdc_pucker_lost) == 0 and len(ccdc_backbone_lost) == 0
            and len(ccdc_arrangement_lost) == 0 and len(ccdc_pyramid_lost) == 0
            and len(stereo_config_lost) == 0),
        # Was die Lockerung auf DIESEM Lauf konkret bewegt hat -- je Achse Verlust
        # gegen Gewinn, damit man es nicht nachrechnen muss.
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
    # ===== JEDER VERLUST WIRD AUTOMATISCH AUFGEMACHT (24.08.2026, User-Vorgabe) ==========
    # HIER und nicht im Landetor, und das ist keine Stilfrage: `B`, `C` und die beiden
    # Statuswoerterbuecher leben in DIESER Funktion.  Mein erster Versuch rief die Diagnose
    # im Verdiktblock -- dort sind sie NICHT in Reichweite, und der Aufruf haette beim
    # Schreiben des Verdikts einen NameError geworfen und den Lauf um sein Ergebnis
    # gebracht.  Gefunden, bevor er lief; die Lehre ist, den Datenort zu nehmen, nicht den
    # Leseort.
    _nw_out["loss_diagnose"] = _lg_diagnose(_nw_out, B, C, _cand_status, _base_status,
                                            [k[:-5] for k in _nw_out
                                             if k.endswith("_refs") and _nw_out.get(k)])
    return _nw_out


# ===== ARMZEILEN-WAECHTER: EIN SCHIEFES PAAR IST KEIN VERGLEICH (26.08.2026) ============
# WOZU.  `--compare` liest zwei rows_*.json und rechnet daraus ein Verdikt.  Jeder Refcode,
# der in der BASIS eine Zeile hat und im KANDIDATEN nicht, faellt dort in `build_lost` --
# einen HARTEN Verbotsterm des Landetors.  Der Term ist richtig, solange die fehlende Zeile
# heisst "das System hat nicht gebaut".  Sie kann aber auch heissen "das AUGE hat diesen
# Block nicht gewertet": ein gestorbener Augen-Chunk nimmt seine ganze Ladung Zeilen mit.
#
# GEMESSEN AM 26.08.: auf dem --ab-Pfad ist dieser Verlust NULL.  Auf dem --revalidate-Pfad
# stehen 267 Treffer `eye chunk N GESCHEITERT` in 16 Logs, und mehrere Revalidierungen haben
# NULL Zeilen geschrieben (atbv_off/on, GKBV2_9598, RV_mtail_off/on, RV_picop6k_on).
# Der gefaehrliche Fall ist `mtbv`:  OFF 4956 gattbare Zeilen, ON 4278, Schnittmenge 3904 --
# 1052 Systeme nur in OFF, 374 nur in ON.  Ein --compare darauf haette `build_lost` auf 1052
# Systemen feuern lassen, die kein Baufehler sind, sondern tote Augen-Chunks -- ein
# erfundener Regressionsbefund auf einem HARTEN Verbotsterm.
#
# WOHER DIE SCHWELLE KOMMT (nicht geraten, zwei unabhaengige Herleitungen, gleiches Ergebnis):
#
#  (1) MECHANISMUS.  Der EINZIGE legitime Grund, warum die beiden ARME EINES LAUFS
#      verschieden viele Zeilen haben, ist Bauverlust pro System (Zeitlimit / harter
#      Fehler).  Fuer genau diese Quote hat diese Datei schon eine erklaerte Latte: der
#      ZEITLIMIT-Hinweis in `build()` sagt ab `_frac >= 10.0` "Bei dieser Quote ist das
#      Urteil fragwuerdig".  Was dort das Urteil fragwuerdig macht, darf hier keines tragen.
#
#  (2) BESTAND.  Ueber ALLE 285 gespeicherten `<stem>_off`/`<stem>_on`-Paare, gezaehlt in
#      GATTBAREN Zeilen (`manifold_gate != null` -- genau die, die per_system_never_worse
#      liest):  190 (67,4 %) liegen bei exakt 0 Schieflage, 243 (86,2 %) bei <= 3,7 %,
#      254 (90,1 %) bei <= 10 %.  Die Verteilung hat also einen scharfen Kopf und einen
#      duennen Schwanz -- 10 % liegt im leeren Raum dazwischen, nicht in einer Wolke.
#      Mit dem Zeilenboden unten weist die Regel 16 von 285 (5,6 %) wegen Schieflage ab,
#      weitere 7 (2,5 %) haben einen leeren Arm.  `mtbv` (4956/4278 = 13,7 %) faellt mit
#      Abstand; der naechste Nachbar darunter (cap10swingunion 214/193 = 9,8 %) bleibt zu.
#
# ABSOLUTER BODEN: 5 ZEILEN.  Eine reine Verhaeltnisschwelle wuerde auf winzigen
# Diagnosepaaren aus einer einzigen fehlenden Zeile eine Weigerung machen (1 von 5 = 20 %;
# betroffen waeren cn6oh_1krt, rig2, cselqrt, mreach100, ffpuck4rt, kappa3flexrt ...).
# Ein toter Augen-Chunk kostet dagegen mindestens EINEN Chunk, und die Chunkgroesse ist
# Pool / Arbeiter -- fuer einen 6000er Pool nie unter 24.  5 liegt also weit unter allem,
# was chunkfoermig verschwinden kann, und ueber dem Ein-bis-vier-Zeilen-Zittern kleiner
# Pools.  Beides muss zutreffen, damit die Weigerung greift.
#
# ⛔ NUR AUF VERGLEICHBAREM GELTUNGSBEREICH -- und das ist keine Aufweichung, sondern die
#    Korrektur eines Fehlversuchs von heute.  Die erste Fassung pruefte JEDES --compare-Paar
#    auf Zeilengleichheit und haette damit die BODEN-NACHLESE erschlagen: dort steht
#    absichtlich eine kleine historische Referenz gegen die affected-Teilmenge eines
#    grossen Laufs.  Gemessen an `boden_nachlese.sh`: HIST1KV2_268f120a hat 964 gattbare
#    Zeilen gegen unioniso10k_on 2142 (55 %), step1clean_on 506 (48 %), fastArmPerm_on 228
#    (76 %) -- ELF von zwoelf Zeilen des Skripts waeren verweigert worden, obwohl jede
#    einzelne davon ein voellig regulaerer Vergleich ueber VERSCHIEDENE Pools ist.  Fuer
#    den Fall hat diese Datei schon einen Mechanismus: `build_out_of_scope`.
#    Die Weigerung gilt deshalb nur, wenn die beiden Kennungen die zwei ARME EINES LAUFS
#    sind (`<stem>_off` / `<stem>_on`) oder ihre axis-Dateien denselben Pool nennen.  Genau
#    das sind die gemeldeten Faelle: mtbv_off/on, atbv_off/on, RV_mtail_off/on, RV_picop6k.
#    Bei ungleichem Geltungsbereich wird die Schieflage GESAGT, aber nicht verweigert.
#
# ⛔ EIN LEERER ARM WIRD IMMER VERWEIGERT, geltungsbereichsunabhaengig.  Null gattbare
#    Zeilen heisst: es wurde nichts gemessen.  Bisher lief das in `per_system_never_worse`
#    auf `return None` und der Aufrufer druckte "need results/rows_<label>.json" -- eine
#    LUEGE, denn die Datei ist da, sie ist nur leer.  Das trifft GKBV2_9598 und die
#    Null-Zeilen-Revalidierungen.
#
# ⚠ DIE VORGABE IST DIE WEIGERUNG.  LOOP_COMPARE_ALLOW_SKEW=1 uebersteuert sie bewusst
#   (z.B. wenn die Schieflage nachweislich echter Bauverlust ist), LOOP_COMPARE_MAX_ARM_SKEW
#   verschiebt die Latte -- beides steht im Ausdruck, damit keine stille Umgehung entsteht.
# ⚠ NUR auf dem --compare-Pfad.  Der --ab-Pfad hat seine Byte-Partition (only_off/only_on)
#   und traegt den Unterschied dort ausgewiesen; er wird von diesem Waechter nicht angefasst.
_COMPARE_SKEW_MIN_DIFF = 5


def _arm_row_skew(base_label, cand_label):
    """Wie ungleich sind die beiden Arme GEMESSEN worden?  Read-only, keine Nebenwirkung.

    Gibt None zurueck, wenn eine der beiden rows-Dateien fehlt oder unlesbar ist -- dann
    entscheidet der Aufrufer wie bisher.  Sonst ein Woerterbuch mit BEIDEN Zaehlungen
    (alle Zeilen und die gattbaren mit `manifold_gate`), der Schieflage und dem Urteil.
    Wo `build_<arm>.json` vorliegt, wird zusaetzlich aufgeschluesselt, wie viele der
    fehlenden Refcodes laut BAUSTATUS `ok` waren -- die sind NICHT bauverloren, sondern
    ungewertet, und genau sie sind der Fingerabdruck eines toten Augen-Chunks."""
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
    # ---- IST DER GELTUNGSBEREICH UEBERHAUPT DERSELBE? (siehe Kopfkommentar) ------------
    # Zwei Arme EINES Laufs: gleicher Stamm, `_off` gegen `_on`.  Reihenfolge egal.
    _stem = lambda s: s[:-4] if s.endswith("_off") else (s[:-3] if s.endswith("_on") else None)
    _sb, _sc = _stem(base_label), _stem(cand_label)
    _same_run = bool(_sb and _sc and _sb == _sc and base_label != cand_label)
    # Oder: beide axis-Dateien nennen denselben Pool.  Fehlt eine, ist der Pool UNBEKANNT
    # und begruendet keine Vergleichbarkeit -- Unwissen ist kein Nachweis.
    _pools = {}
    for _tag, _lbl in (("base", base_label), ("cand", cand_label)):
        _ap = RESULTS / f"axis_{_lbl}.json"
        try:
            _pools[_tag] = json.load(open(_ap)).get("pool") if _ap.exists() else None
        except Exception:
            _pools[_tag] = None
    _same_pool = bool(_pools["base"] and _pools["cand"] and _pools["base"] == _pools["cand"])
    _scope = bool(_same_run or _same_pool)
    # Ein leerer Arm heisst: es wurde NICHTS gemessen.  Das ist kein kleiner Unterschied,
    # das ist gar kein Vergleich -- und die alte Meldung ("need results/rows_*.json") log
    # obendrein, denn die Dateien sind da.  Gilt IMMER, auch ohne gleichen Geltungsbereich.
    _empty_arm = (_lo == 0)
    _skewed = bool(_skew is not None and _skew > _max and _diff >= _COMPARE_SKEW_MIN_DIFF)
    # ===== DIE DRITTE PFLICHTPRUEFUNG, JETZT IN CODE (27.08.2026) =====================
    # Bisher deckte dieses Tor NUR die Schieflage zwischen den Armen ab.  Sterben in
    # BEIDEN Armen dieselben Chunks, ist die Schieflage exakt null und das Tor sagt
    # "ok" -- auf einer still gekuerzten Population.  Genau der Fall, den die
    # Pflichtzeile in QUEUE.txt mit "grep -c GESCHEITERT muss 0 sein" abfaengt, und
    # der bis heute nur von Hand geprueft wurde.  Dreimal von Hand gemacht heisst:
    # gehoert in den Code.
    # ⚠️ FEHLENDER SCHLUESSEL IST NICHT NULL.  Laeufe vor dem 27.08. tragen die Zahl
    #    nicht; die werden NICHT rueckwirkend verdaechtigt (Unwissen ist kein
    #    Nachweis), sondern als `unbekannt` ausgewiesen.  Nur eine ECHTE Zahl > 0
    #    verweigert.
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
    # WELCHE Systeme fehlen, und was sagt ihr BAUSTATUS?  `ok` im Baustatus + keine Zeile
    # = gebaut, aber nicht gewertet -> Instrument, nicht Konstruktion.
    for _tag, _lbl, _other in (("base", base_label, "cand"), ("cand", cand_label, "base")):
        _miss = sorted(_ids[_tag] - _ids[_other])
        if not _miss:
            continue
        _st = {}
        # Der Status des ANDEREN Arms erklaert, warum DORT die Zeile fehlt.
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
    """JEDER VERLUST WIRD AUTOMATISCH AUFGEMACHT (24.08.2026, User-Vorgabe).

    Bisher stand im Verdikt eine ZAHL.  Wer wissen wollte, ob sie echt ist, musste von Hand
    nachsehen -- und wenn niemand nachsah, las sich ein Instrumentenartefakt wie ein
    Regressionsbefund.  Am 23.08. habe ich es fuer `stereoff6k` getan: von VIER Blockern
    waren DREI Instrument (alle vier `build_lost` Zeitlimits, alle vier
    `pyramid_frame_regressed` mit byte-identischen Originalen, der historische Boden mass
    die Zeitlimits des Champions).  Eine Zahl, die man aufmachen muss, um sie zu glauben,
    gehoert aufgemacht -- vom WERKZEUG, nicht von der Geduld des Lesenden.

    Drei Fragen je Refcode, alle aus schon vorhandenen Feldern.  KEINE neue Messung, kein
    zweiter Nenner, keine Wertung -- nur die Angabe, WO die Nachschau anzufangen hat:

        status   Baustatus in BEIDEN Armen ("timeout->timeout" = Maschinenbudget,
                 "ok->timeout" = der Schalter macht es langsamer, "ok->fail" = Schaden)
        frames   ist die Framezahl GEWACHSEN?  Dann kann ein Maximum durch ANHAENGEN
                 gestiegen sein, ohne dass ein bestehendes Frame angefasst wurde.
        frame0   hat sich `frame0_rmsd` bewegt?  NEIN heisst: der Originalbau ist
                 unangetastet, der Verlust sitzt auf einem NEUEN Frame.

    ⚠ Diese Funktion URTEILT NICHT.  Sie schreibt keine Bewertung "Artefakt" oder "echt" --
    das waere eine Automatik, die genau den Denkschritt ersetzt, um den es geht.  Sie legt
    die drei Zahlen daneben, aus denen der Schluss gezogen werden kann.
    """
    out = {}
    for term in (blocked or []):
        refs = nw.get(term + "_refs")
        if not isinstance(refs, list) or not refs:
            continue
        zeilen = []
        for rc in refs[:per_term]:
            # ⚠ NICHT JEDE `_refs`-LISTE ENTHAELT KENNUNGEN.  Mehrere Terme legen
            # WOERTERBUECHER ab -- `isomers_lost_refs` etwa
            # {"rc": "TMC100823", "base": 5, "cand": 1, ...}, weil dort die Zahlen zum
            # Verlust dazugehoeren.  Ein Woerterbuch ist in Python nicht hashbar, und
            # `dict.get(<dict>)` wirft `TypeError: unhashable type: 'dict'`.
            #
            # ⛔ GEFUNDEN 25.08. IN EINER TROCKENPROBE, BEVOR ES EIN VERDIKT GEKOSTET
            # HAT -- aber die Lage war ernst: diese Funktion kam am 24.08. um 05:36
            # dazu, und JEDER seither gestartete Lauf (chalco6k, hplacegate6k,
            # mclen6k, stail69, gkbv2, rhabl10k) waere beim Schreiben seines Verdikts
            # abgestuerzt, sobald `isomers_lost` nicht leer ist.  Sichtbar geworden
            # ist es nur, weil ich `--compare` gegen echte rows laufen liess statt
            # `py_compile` zu glauben -- Python prueft Namen und Typen NICHT beim
            # Uebersetzen.  Dieselbe Lehre wie beim NameError, der BACKBONE_REEMBED
            # fuenfzehn Tage gekostet hat.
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
    # ---- DIE NENNERWACHE MUSS SICH SELBST MELDEN (02.09.2026) ------------------------
    # Sie sitzt HIER und nicht neben der Rahmenwache im `--compare`-Zweig, weil
    # `_print_losses` von BEIDEN Wegen gerufen wird (`--ab` und `--compare`) -- die
    # Rahmenwache druckt heute nur auf einem, und eine Entschuldigung, die auf dem
    # anderen Weg unsichtbar bleibt, waere genau die stille Torlockerung, die hier
    # verboten ist.  IMMER drucken, sobald die Wache an ist: der Unterschied zwischen
    # "Wache aus" und "Wache an, nichts entschuldigt" ist selbst ein Befund.
    if nw.get("goodreg_denom_guard"):
        _bel = nw.get("goodreg_denom_beleg") or {}
        print(f"    ⚖️ NENNER-WACHE AN (LOOP_GATE_GOODREG_DENOM_GUARD=1, Toleranz "
              f"{nw.get('goodreg_denom_tol')}): "
              f"{nw.get('n_good_regressions_denom_excused', 0)} System(e) entschuldigt "
              f"-- Strafe vom gewanderten Isomer-Nenner erklaert UND gebaute Zahl nicht "
              f"gesunken.")
        for _rc, _d in sorted(_bel.items()):
            print(f"       entschuldigt: {_rc:<10s} Tor +{_d.get('delta')}  davon Nenner "
                  f"{_d.get('nenner_erklaert')}  Rest {_d.get('rest')}  "
                  f"missing {_d.get('missing')}  theory {_d.get('theory')}  "
                  f"GEBAUT {_d.get('gebaut')}")
        for _rc, _grd in sorted((nw.get("goodreg_denom_grund") or {}).items()):
            print(f"       NICHT entschuldigt: {_rc:<10s} {_grd}")
    if nw.get("build_lost"):
        print(f"    ⛔ BUILD LOST ({nw['build_lost']} systems built in the baseline, none in the "
              f"candidate -> capability loss, NOT an excluded sample): {nw['build_lost_refs']}")
        if nw.get("build_lost_hard"):
            print(f"       HARD (empty/fail = real construction regression, fix the root): {nw['build_lost_hard']}")
        if nw.get("build_lost_timeout"):
            print(f"       TIMEOUT (load-dependent = re-measure, or the fix made construction slower): {nw['build_lost_timeout']}")
    # ⚠ EINE KUERZUNG, DIE SICH NICHT SELBST MELDET, GIBT ES NICHT (28.08.2026).
    # Der Zeitlimit-Abzug (:1985) nimmt Systeme aus `build_lost` heraus -- und weil
    # die Zeile darueber nur bei `build_lost > 0` druckt, VERSCHWANDEN sie bisher
    # spurlos, sobald der Abzug alle erwischte.  Gemessen an
    # `RVU_unioniso10k_off/on`: die Ausgabe verlor genau eine Zeile und mit ihr
    # vier namentlich bekannte Systeme.  Das sieht aus wie "kein Blocker", ist aber
    # "Blocker anders verbucht" -- und der Unterschied gehoert dem Leser, nicht mir.
    if nw.get("build_lost_timeout_not_gating"):
        print(f"    ℹ️ ZEITLIMIT, NICHT GATEND ({nw['build_lost_timeout_not_gating']} System(e)): "
              f"{nw.get('build_lost_timeout_not_gating_refs', [])} -- im Basisarm gebaut, im "
              f"Kandidaten am Zeitlimit gestorben.  Das ist Maschinenlast, kein Bauverlust "
              f"(25.08.: 70 von 70 build_lost waren Zeitlimit, 0 echte).  Bleibt AUS dem Tor, "
              f"steht aber hier, damit es niemand fuer 'gab es nicht' haelt.")
    # Zwilling der Zeile darueber, fuer die zweite Tuer (Rundlauf).  Ohne sie
    # verschwaende der Abzug hier genauso stumm wie beim Bau.
    if nw.get("rt_unscored_timeout_not_gating"):
        print(f"    ℹ️ ZEITLIMIT, NICHT GATEND — RUNDLAUF "
              f"({nw['rt_unscored_timeout_not_gating']} System(e)): "
              f"{nw.get('rt_unscored_timeout_not_gating_refs', [])} -- im Kandidaten am "
              f"Zeitlimit gestorben, deshalb ohne Rundlauf-Zeile.  Dieselbe Abwesenheit wie "
              f"beim Bau und derselbe Grund; `rt_lost` (beide Arme haben eine Zeile, der "
              f"Kandidat erholt den Graphen nicht mehr) bleibt gatend.")
    if nw.get("build_gained"):
        print(f"    BUILD GAINED ({nw['build_gained']} newly building): {nw['build_gained_refs']}")
    # ---- EIN SPERRTERM, DER NICHTS SAGT, IST EIN STUMMER SPERRTERM (28.08.2026) ---------
    #
    # ANLASS: `unionhapto31` wurde von genau EINEM sachlichen Term blockiert --
    # `ccdc_hapto_mode_lost` auf `TMC144306` -- und dieser Term hat KEINE eigene Druckzeile.
    # Im Lauflog stand darueber nichts; gefunden wurde er nur, weil das Verdikt-JSON von
    # Hand gelesen wurde.  Nachgezaehlt haben 15 der 36 harten Tor-Terme keine Zeile:
    #   bridge_iso_lost · cap_lost · ccdc_arrangement_lost · ccdc_atropisomer_lost
    #   ccdc_backbone_stereo_lost · ccdc_biaryl_lost · ccdc_bridge_config_lost
    #   ccdc_hapto_mode_lost · ccdc_linkage_lost · ccdc_pyramid_lost · hapto_modes_lost
    #   hard_frames_regressed · pyramid_frame_regressed · root_defects_increased
    #   sp2_donor_oop_regressed
    #
    # ⚠️ KEINE TORAENDERUNG.  Nur Ausgabe: was gattert, wird auch gesagt.  Der Auffang ist
    # bewusst GENERISCH -- eine handgepflegte Liste wuerde beim naechsten neuen Term wieder
    # veralten, und genau diese Veraltung ist der Defekt hier.  Terme mit eigener Zeile
    # werden uebersprungen, damit nichts doppelt erscheint.
    _hat_eigene_zeile = {
        "build_lost", "build_gained", "rt_lost", "rt_unscored", "isomers_lost", "poly_lost",
        "ccdc_isomer_lost", "poly_type_lost", "ccdc_pucker_lost", "ccdc_backbone_lost",
        "broken_regressed", "poly_cshm_regressed", "stereo_config_lost", "realism_regressed",
        "torn_ligand_regressed", "tier2_regressed", "smiles_ccdc_regressed", "realism_lost",
    }
    # ⚠ DER AUFFANGDRUCK HATTE SELBST EINE LUECKE (29.08.2026).  Er verlangte
    #   `isinstance(_v, int)` und die Endungen `_lost/_regressed/_increased`.  Ein Sperrterm,
    #   der eine LISTE ist oder anders endet, fiel damit durch -- `quality_agg_regressed`,
    #   `battery_blind`, `realism_pillar_failed`, `isomers_unverifiable`.  Aufgefallen an
    #   `RVMIRBV_off/on`: `good_regressions=0`, `tier2_regressed=0`, `cap_LOST=0`,
    #   `topology_floor=True` -- und trotzdem `never_worse_ok=False`, ohne dass EINE Zeile
    #   sagte, woran.  Ein Blocker, den der Diagnoseweg nicht nennt, ist nicht reparierbar;
    #   genau dafuer war dieser Druck gebaut, und er tat es nur zur Haelfte.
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
        # Zahl ODER Liste ODER Wahrheitswert -- die Laenge einer Liste ist genauso ein
        # Sperrgrund wie eine Zahl, und `True` ist es auch.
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
        # ⚠️ WORTWAHL KORRIGIERT (29.08.2026, eigener Fehler von vor 20 Minuten).  Hier stand
        #    "sie gattern genauso hart wie die oben" -- und das ist FALSCH.  Auf
        #    `RVU_unioniso10k` erschien darunter `capability_lost = 3`, obwohl der Term gegen
        #    den Gewinn verrechnet wird (3 <= 204) und gar nicht sperrt; ebenso
        #    `isomers_unverifiable`, das zwei Zeilen tiefer selbst sagt "not a loss".
        #    Ein Diagnosewerkzeug, das falsch etikettiert, ist schaedlicher als keines.
        # ⛔ UND DIE UNTERSCHEIDUNG WIRD HIER NICHT NACHGEBAUT.  Welcher Term hart auf null
        #    steht und welcher gegen einen Gewinn laeuft, sagt die Bedingung selbst -- eine
        #    zweite Liste daneben ist genau die Bauart, die in diesem Projekt schon mehrfach
        #    auseinandergelaufen ist (siehe `_t2_bvrmsd_eps`).  Also: neutral berichten und
        #    auf die eine Quelle verweisen.
        print(f"    ⚠ WEITERE TERME UNGLEICH NULL ({len(_stumm)}), ohne eigene Zeile.  OB einer "
              f"sperrt, steht in `never_worse_ok` -- manche sind HART (== 0), andere werden "
              f"gegen ihren Gewinn verrechnet (<= gained), einige stehen gar nicht im Tor:")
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
    # Die GEGENSEITE, immer gedruckt sobald sie nicht leer ist -- auch bei Vorgabe AUS.
    # Ein Fangnetz, das nur Sperrterme zeigt, laesst die Bilanz unlesbar; genau daran ist die
    # Achse jahrelang unbemerkt einseitig geblieben (Schwarm-Messung 29.08.: 436 zu 16).
    if nw.get("isomers_gained"):
        _ig_state = "GATEND (LOOP_GATE_ISOMERS_NET=1)" if nw.get("isomers_net_gate") else "nur gemessen, Vorgabe AUS"
        print(f"    ✅ ISOMERS GAINED on {nw['isomers_gained']} system(s) -- dieselben vier Wachen wie der "
              f"Verlust, gespiegelt [{_ig_state}]: {nw['isomers_gained_refs']}")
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
    # ═══ DER WAECHTER PRUEFTE DIE ARME GEGENEINANDER, NIE GEGEN HEUTE (29.08.2026) ═══════
    #
    # `eye_mismatch` ist WAHR, wenn die beiden Arme VERSCHIEDENE Stempel tragen.  Tragen
    # beide DENSELBEN, aber veralteten Stempel, schweigt er -- und das Paar sieht aus wie
    # eine saubere Messung.  Gemessen ueber alle 295 Armpaare der Kampagne: 39 bestehen
    # `never_worse_ok` mit heutigem Tor, aber nur EIN EINZIGES traegt auch das heutige
    # Auge.  Die uebrigen 38 sind das heutige TOR auf einem alten AUGE -- genau die
    # Verwechslung von Instrument und Konstruktion, gegen die diese Datei gebaut ist.
    # Krassester Fall: fuenf `sigmaens*`-Paare vom 03.08. (26 Tage), die mit
    # `cap_gained=8` und `good_regressions=0` wie Landekandidaten aussehen.
    #
    # ⚠️ DAS IST EINE WARNUNG, KEIN TOR.  Ein veralteter Stempel macht die Zeilen nicht
    #    falsch, er macht sie UNVERGLEICHBAR MIT HEUTE.  Wer trotzdem urteilen will, soll
    #    es sehen und entscheiden -- nicht ein Tor umgehen muessen.  Deshalb steht hier
    #    ⚠ und nicht ⛔, und deshalb faellt `never_worse_ok` davon nicht.
    # ⛔ UND DIESE WARNUNG WURDE SOFORT WIEDER ZURUECKGENOMMEN -- SIE KONNTE NICHT FUNKTIONIEREN.
    #
    #    Der erste Entwurf verglich die Stempel der beiden Arme gegen `eye_version()`, LIVE
    #    berechnet im Vergleichsprozess.  Das ist ein Vergleich mit einer FIKTION: `eye_version()`
    #    hasht neben dem Code unter `weddell/`+`detectors/` auch ACHT Augen-Schalter aus der
    #    Umgebung (`EYE_CN_TOL`, `DELFIN_EYE_NH_STEREO`, `..._LONE_PAIR`, `..._COVALENT_BONDS`,
    #    `..._UNIVERSAL_LOCAL_GEOM`, `..._ON_LOCAL_GEOM`, `..._THEORY_FOLD`,
    #    `..._ISOMER_VALID_FRAME`, ...).  Ein `--compare` laeuft in einer nackten Shell, in der
    #    KEINER davon gesetzt ist -- der "heutige Stand" ist damit der Stempel eines Auges mit
    #    allen Schaltern AUS, also einer Konfiguration, die kein einziger Lauf je benutzt hat.
    #
    #    Gemessen am eigenen Beispiel: `RVMIRBV_on` traegt `d818673f` und hat laut seiner
    #    Stempeldatei acht Schalter gesetzt.  Der live berechnete "Stand" war `fe0fc303` --
    #    obwohl seit 20:27:47 des Vortages KEINE `.py` unter `weddell/` oder `detectors/`
    #    angefasst wurde, `champion_best_hist.tsv` an beiden gehashten Pfaden gar nicht
    #    existiert und `ccdc/clean_v2` seit dem 16.07. unveraendert ist.  Der Unterschied war
    #    ausschliesslich die fehlende Schalterumgebung.
    #
    # 🔑 DIE LEHRE, DIE BLEIBT: EIN STEMPELUNTERSCHIED IST KEIN ALTERSNACHWEIS.  Er vermengt
    #    Codestand UND Schalterkonfiguration.  Wer "veraltetes Auge" behaupten will, braucht das
    #    DATUM der Zeilen gegen die Aenderungszeit von `weddell/`+`detectors/` -- nicht den Hash.
    #    Ein richtiger Aktualitaetstest muesste `eye_version()` mit den in `eye_switches`
    #    PROTOKOLLIERTEN Schaltern des Laufs neu berechnen; die Datei traegt sie bereits.
    #    Das ist gebaut werden koennen, aber nicht in einer Zeile, und ein halb richtiger
    #    Waechter ist schaedlicher als keiner.
    # Eine uebergangene Schalterdifferenz MUSS sichtbar sein, gerade weil sie das
    # Veto entfernt.  Ohne diese Zeile faellt `eye_mismatch` auf false und der Bericht
    # unten schweigt -- also saehe man dem Lauf die Lockerung nicht mehr an.
    _ign = nw.get("eyemm_ignored_keys") or []
    if _ign:
        print(f"    ⚖️ EYE-MISMATCH-WACHE (LOOP_EYEMM_IGNORE_PARALLELISM=1): Schalterdifferenz "
              f"UEBERGANGEN auf {_ign} -- reine Nebenlaeufigkeit, und beide Stempel melden "
              f"eye_chunks_failed=0 und eye_systems_lost=0.  Augenfassung und alle uebrigen "
              f"Schalter sind gleich; jeder andere Unterschied haette weiter gesperrt.")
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
            # ⚠️ DER FILTER WAR BLIND FUER INDIREKTION (behoben 18.08.2026, zweimal).
            #
            # Er verlangte urspruenglich woertlich "os.environ" in der Zeile.  DELFIN liest
            # Schalter aber ueber ein Dutzend Hilfsfunktionen, und fuer die fiel er durch:
            # SIEBEN der dreissig Champion-Flags meldeten "NOWHERE -- typo?", obwohl sie
            # gelesen werden (AROM_PLANARIZE, ARYL_RING_SIZE, CN6_OH_ADD, D8_SQ_ADD,
            # DET_CLASSIFY, ENUM_FEAS_PREFERRED, STEREOCENTER_ENUM), dazu MIRROR_ENUM.
            #
            # ⚠️ DER ERSTE FIX WAR SELBST EINE AUFZAEHLUNG -- und hat _env_bool uebersehen
            # (_rotamer_diversity.py:106).  Damit meldete die Sonde beim rotdiv300-Vergleich
            # erneut "NOWHERE" fuer einen Schalter, dessen Feuerzensus 283 Treffer auf 149
            # Systemen gezaehlt hatte.  Zweimal dieselbe Fehlerklasse: eine Liste von Namen
            # ist nie vollstaendig, weil jede neue Hilfsfunktion sie wieder bricht.
            #
            # DIE ROBUSTE REGEL fragt nicht, WELCHE Funktion liest, sondern ob der Name
            # ueberhaupt als ARGUMENT dasteht: eine Lesestelle schreibt ihn IMMER in
            # Anfuehrungszeichen -- _env_bool("DELFIN_X"), os.environ.get("DELFIN_X") --
            # waehrend eine Docstring- oder Kommentarerwaehnung ihn nackt oder in
            # Backticks fuehrt.  Das gilt fuer jede kuenftige Hilfsfunktion mit.
            _sites = [h.split(":", 2)[0].split("/delfin/")[-1] + ":" + h.split(":", 2)[1]
                      for h in _hits
                      if ('"%s"' % _f) in h or ("'%s'" % _f) in h]
            print(f"      {_f} is read at: {', '.join(_sites) if _sites else 'NOWHERE -- typo?'}")
        except Exception:
            pass
    if nw["axis_confound"]:
        print(f"    ⛔ AXIS CONFOUND ({nw['axis_note']}) -> verdict NOT attributable, never_worse_ok forced False")


# ═══ DIE VERBOTSTERME DES LANDUNGSTORS -- EINE QUELLE (02.09.2026) ═══════════════════
# Wortlaut UNVERAENDERT aus `main()` hierher gehoben; die ganze Begruendung steht dort,
# wo die Entscheidung faellt (`_LG_FORBID = _LG_FORBID_TERMS`).  Hier stehen nur die
# Namen, weil die Reichweitensonde sie rund 700 Zeilen frueher braucht und eine zweite
# Kopie zwangslaeufig auseinanderlaeuft.  ⚠ Wer einen Term ergaenzt, ergaenzt ihn HIER
# -- und das Landungstor sieht ihn im selben Atemzug.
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
# Die sieben Achsen mit gemessener GEWINNSEITE.  Wortlaut unveraendert aus `main()`
# hierher gehoben; die Feuerregel darueber liest sie direkt (`lg_feuert`).
_LG_NETTO_TERMS = {"capability_lost":      "capability_gained",
                   "ccdc_isomer_lost":     "ccdc_isomer_gained",
                   "ccdc_pucker_lost":     "ccdc_pucker_gained",
                   "ccdc_backbone_lost":   "ccdc_backbone_gained",
                   "ccdc_arrangement_lost": "ccdc_arrangement_gained",
                   "ccdc_pyramid_lost":    "ccdc_pyramid_gained",
                   "stereo_config_lost":   "stereo_config_gained"}
# Die sechs Achsen des HISTORISCHEN BODENS.  Wortlaut unveraendert aus `main()`
# hierher gehoben (05.09.2026), aus demselben Grund wie `lg_feuert`: wer das Tor
# ueber bestehende Verdikte neu rechnet, muss die Liste LESEN koennen und darf
# sie nicht abschreiben.
_LG_HIST_FORBID_TERMS = ("capability_lost", "build_lost", "ccdc_isomer_lost", "isomers_lost",
                         "poly_lost", "poly_type_lost")


def lg_boden_erlass(per_ref, floor_min):
    """D2: welche historischen Boeden duerfen wegen zu kleiner Schnittmenge NICHT sperren?

    Ein Boden mit `n_intersection < floor_min` sagt "kein Urteil moeglich", nicht
    "schlechter".  Bis zum 07.09.2026 behandelte das Landetor beides gleich und liess
    einen Lauf an fehlender Evidenz scheitern statt an gemessenem Schaden.

    ⛔ DIE ZWEITE HAELFTE IST DIE WICHTIGE.  Der Erlass gilt NUR, wenn mindestens ein
       ANDERER Boden gemessen, gross genug (`n_intersection >= floor_min`) UND ohne
       eigenen Sperrterm ist.  Ohne sie waere die Regel gameable: ein Lauf, dessen
       betroffene Menge alle Referenzen verfehlt, haette gar keinen Boden mehr und
       stuende besser da als einer, der geprueft wurde.  Mit ihr muss immer ein echter,
       grosser, bestandener Boden existieren.

    Vorgabe seit 07.09.2026 AN -- Nutzerentscheidung D2, gemessen und vorregistriert (#376:
    Kontrolle AUS = 1 Landung, AN = 2; nur 3 von 692 Verdikten ueberhaupt beruehrt; Selbsttest
    ohne Abweichung; keine Landung verschwindet).  `LOOP_GATE_INSUFFICIENT_FLOOR_OK=0` schaltet
    zurueck auf das alte Verhalten.  `historic_unmeasurable`
    (Referenz gar nicht gelesen) wird NICHT angefasst und sperrt weiter.

    Die Regel steht NUR hier; `regate.py` ruft dieselbe Funktion auf -- zwei Leser waeren
    zwei Wahrheiten.

    Rueckgabe: Menge der Referenznamen, deren `insufficient` erlassen wird.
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
    # ── D2b (07.09.2026): dasselbe fuer die LEERE Schnittmenge ────────────────────
    #    Ein Boden, dessen rows-Datei existiert, der den Lauf aber gar nicht schneidet,
    #    sagt "kein Urteil moeglich" noch deutlicher als einer mit n < floor_min: er
    #    sagt es mit n = 0.  Eigener Schalter, seit 07.09.2026 Vorgabe AN (gemessen, #379:
    #    9 Verdikte tragen den Term, alle mit vorhandener Referenz, genau EINES landet
    #    dadurch); `LOOP_GATE_EMPTY_FLOOR_OK=0` schaltet zurueck.  DIESELBE Wache wie D2.
    #    Fehlt die rows-Datei, bleibt es ein Sperrterm -- dann wurde die Referenz nie
    #    gelesen, und das ist keine Aussage ueber den Lauf, sondern ueber uns.
    if os.environ.get("LOOP_GATE_EMPTY_FLOOR_OK", "1") == "1":
        _erl |= {e.get("ref") for e in eintraege
                 if not e.get("measured") and e.get("rows_vorhanden")}
    return _erl


def lg_feuert(nw, k):
    """Sperrt Term `k` bei dieser Messung?  DIE EINE Feuerregel des Landetors.

    ⚠️ AUF MODULEBENE GEHOBEN (05.09.2026), unveraendert.  Sie stand als
    verschachteltes `_feuert` im Verdikt-Pfad und war damit von aussen
    unerreichbar -- wer das Tor ueber BESTEHENDE Zeilen neu rechnen wollte
    (`harness/regate.py`), haette sie NACHBAUEN muessen.  Genau das ist die
    zweite Wahrheit, an der dieses Projekt schon mehrfach gescheitert ist:
    `metric_inter_ligand_clash` gegen `find_inter_ligand_clash` (0,65 gegen
    0,70), zwei eigene Mehrframe-Leser, sechs Kovalenzradien fuer Eisen.

    Der Rumpf ist Zeichen fuer Zeichen der alte; der verschachtelte `_feuert`
    ruft jetzt hierher.  Verhaltensgleich by construction.
    """
    _v = nw.get(k) or 0
    if not _v:
        return False
    _gk = _LG_NETTO_TERMS.get(k)
    if _gk is None:
        return True                      # keine gemessene Gewinnseite -> absolut
    _g = nw.get(_gk)
    if _g is None:
        return True                      # Gewinnzaehler FEHLT (alter Lauf) -> absolut,
                                         # niemals ein Freispruch aus Unwissen
    return _v > _g

# ⛔ WAS DIE SONDE NICHT ABLESEN DARF -- gemessen, nicht vermutet (02.09.2026).
#    Zwei Klassen, und die erste haette fast den besten Kandidaten des Projekts
#    erledigt:
#    (a) NETTO-ACHSEN (`_LG_NETTO_TERMS`).  Sie sperren nicht beim ersten Verlust,
#        sondern erst wenn der Verlust den GEWINN uebersteigt.  Das Verhaeltnis kippt
#        auf 24 Systemen systematisch in die falsche Richtung.  BELEG aus
#        `verdict_unioniso10k.json`: voll steht dort capability_lost=3 gegen
#        capability_gained=204, also 3 <= 204 -> der Term feuert NICHT.  Auf 24
#        Systemen saehe man typisch 1 gegen 0, also 1 <= 0 -> er FEUERT.  Ein
#        Ableser ohne diese Ausnahme haette `unioniso10k` als aussichtslos gemeldet.
#    (b) ZEITLIMIT-ACHSEN.  `build_lost` ist zu 70 von 70 Faellen das Zeitlimit
#        (25.08.) und `battery_blind` haengt am selben Faden; beide messen die
#        MASCHINENLAST.  24 Systeme laufen unter voellig anderer Last als 6000.
_PROBE_LAST_TERME = ("build_lost", "battery_blind")


def _probe_absolute_terme():
    """Die Sperrterme, die eine 24er-Sonde ueberhaupt belastbar ablesen kann.

    Abgeleitet aus DERSELBEN Quelle wie das Landungstor -- kein zweiter Wortlaut.
    Wer dem Tor einen Term hinzufuegt, hat ihn hier automatisch mit."""
    return tuple(k for k in (_LG_FORBID_TERMS + _LG_FORBID_LOSS_TERMS)
                 if k not in _LG_NETTO_TERMS and k not in _PROBE_LAST_TERME)


def _probe_gate_report(off_lbl, on_lbl, probe_off, probe_on, n_probe):
    """SPERRTERM-ABLESER AUF DER REICHWEITENSONDE (LOOP_PROBE_GATE_REPORT=1, Vorgabe 0).

    REIN ADDITIV.  Diese Funktion druckt und schreibt sonst nichts: sie beruehrt weder
    `never_worse_ok` noch das Verdikt noch die Frage, ob der Lauf weitergeht.  Sie
    faengt jede Ausnahme selbst ab -- ein kaputter Bericht darf nie einen Lauf stoppen,
    dieselbe Regel wie bei der Sonde darueber.

    ⚠️ DIE RICHTUNG, UND SIE IST DIE UMGEKEHRTE VON DER, DIE MAN ERWARTET.
       Rueckwaerts an 95 Laeufen mit Sondenarchiv und fertigem Verdikt gemessen:
           Praezision    274/274 = 100,0 %   kein Term, der auf 24 feuerte, blieb voll still
           Trefferquote    3/264 =   1,1 %   auf den 19 landegrossen Laeufen
       ⇒ EIN ALARM IST EIN BEWEIS, EIN SCHWEIGEN IST KEINER.  Nicht andersherum.
       Und die 100 % sind strukturell, nicht Glueck: jeder Pro-System-Term vergleicht
       ausschliesslich `B[rc]` gegen `C[rc]`, und `severe` ist ein konstanter
       Vorgabeparameter (`per_system_never_worse(base, cand, severe=5.0)`).  Welcher
       Teilmenge ein System angehoert, kann den Inhalt seiner Zeile nicht aendern.

    ⚠️ DAS AUGENURTEIL DER 24 EXISTIERT NICHT VON SELBST.  Die Sondenarchive enthalten
       nur `.xyz`; `rows_probe_*` gibt es sonst nirgends.  Deshalb laesst dieser
       Ableser das Auge SELBST ueber beide Sondenarchive laufen -- das ist der Preis
       des Mechanismus und der Grund, warum er hinter einem Schalter steht.

    ⚠️ Terme aus DERSELBEN Quelle wie das Landungstor (`_probe_absolute_terme`), nie
       aus einer eigenen Liste."""
    _plo, _pln = f"probe_{off_lbl}", f"probe_{on_lbl}"
    try:
        print(f"[loop][ab] SPERRTERM-ABLESER auf denselben {n_probe} Sondensystemen "
              f"(LOOP_PROBE_GATE_REPORT=1) -- das Auge laeuft dafuer ueber beide "
              f"Sondenarchive, sonst gibt es kein Urteil auf dieser Groesse ...")
        eye_validate(probe_off, _plo)
        eye_validate(probe_on, _pln)
        _pnw = per_system_never_worse(_plo, _pln)
        if not _pnw:
            print("[loop][ab]    (keine Zeilen aus der Sonde -- kein Ableser moeglich)")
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
            print(f"[loop][ab]    ⛔ {len(_feuernd)} Sperrterm(e) feuern SCHON AUF "
                  f"{n_probe} SYSTEMEN:")
            for _k, _n, _r in _feuernd:
                print(f"[loop][ab]       {_k} = {_n}  {_r}")
            print(f"[loop][ab]    ⇒ DAS IST BELASTBAR: rueckwaerts an 95 Laeufen war die "
                  f"Praezision 274/274 = 100 %.  Kein Term, der auf der Sonde feuerte, "
                  f"blieb im Vollbau still.  Diese Terme VOR dem Vollbau anschauen.")
        else:
            print(f"[loop][ab]    kein abgelesener Sperrterm feuert auf diesen "
                  f"{n_probe} Systemen.")
        # Die Einordnung steht IMMER da, auch neben einer Feuerliste -- sonst liest
        # sich eine kurze Liste wie "und sonst nichts", und das waere genau die
        # Verwechslung, gegen die die Zahl unten gemessen wurde.
        print(f"[loop][ab]    ⚠ EIN GEMELDETER TERM IST EIN BEWEIS, EIN SCHWEIGEN IST "
              f"KEINER.  Die Trefferquote dieser Sonde liegt bei 3/264 = 1,1 % -- von "
              f"hundert Termen, die im Vollbau sperren, zeigt sie einen.  Eine leere "
              f"Liste sagt NICHTS ueber die Landefaehigkeit.")
        print(f"[loop][ab]    ⚠ BEWUSST NICHT ABGELESEN: die sieben Netto-Achsen "
              f"({', '.join(sorted(_LG_NETTO_TERMS))}) -- ihr Verlust/Gewinn-Verhaeltnis "
              f"kippt auf {n_probe} Systemen in die falsche Richtung (unioniso10k: voll "
              f"3 <= 204 sperrt NICHT, auf der Sonde saehe man 1 <= 0 und es sperrte) -- "
              f"und {', '.join(_PROBE_LAST_TERME)}, die am Zeitlimit und damit an der "
              f"Maschinenlast haengen.")
    except Exception as _ge:
        print(f"[loop][ab]    (Sperrterm-Ableser nicht moeglich: "
              f"{type(_ge).__name__}: {_ge} -- rein additiv, der Lauf geht weiter)")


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
    # ON-axis default = mains echte Completeness-Maximierer (default-OFF flags that EXPAND the
    # manifold: full Burnside/Polya isomers + deep enum + rotamer/conformer/ring diversity).
    # OFF = shipped main (ALL_POLYHEDRA already on).  So OFF/ON = "does max completeness build
    # MORE valid isomers/conformers without regressing topology?" (never-worse, completeness heilig).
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
                    help="NUR bauen, kein Auge, kein Urteil -- der Traeger der Feuerspur "
                         "(LOOP_FIRE_TRACE). Siehe harness/fire_census.py.")
    ap.add_argument("--nsystems", type=int, default=0,
                    help="nur die ersten N Systeme des Pools bauen (deterministischer Kopf). "
                         "NICHT --nmax, das ist die Isomerkappe pro System.")
    ap.add_argument("--baseline", default=""); ap.add_argument("--nmax", type=int, default=0)
    # ---- RUNDLAUF NACHRECHNEN (30.08.2026) --------------------------------------------
    # 117 von 254 Bauten haben keine (oder nur eine) `rt_<label>.json` und koennen damit
    # `never_worse_ok` nie erreichen -- der Term steht bei `:3428`.  Die Messung ist nicht
    # verloren: sie haengt am `_chg`-Archiv, und das liegt in allen geprueften Faellen da.
    ap.add_argument("--roundtrip-only", dest="roundtrip_only", default="", metavar="LABEL",
                    help="rechnet NUR den Rundlauf ueber archive_<LABEL>_chg nach und schreibt "
                         "rt_<LABEL>.json.  Baut nichts, misst nichts nach, aendert kein Tor. "
                         "Bricht ab, wenn die Zieldatei schon existiert.")
    ap.add_argument("--rt-label", dest="rt_label", default="", metavar="NAME",
                    help="schreibt den nachgerechneten Rundlauf unter NAME statt unter LABEL -- "
                         "fuer den SELBSTTEST gegen eine vorhandene Datei, ohne sie anzutasten.")
    ap.add_argument("--rt-nmax", dest="rt_nmax", type=int, default=200,
                    help="Stichprobengroesse des Rundlaufs (Vorgabe 200, wie im Baupfad).")
    ap.add_argument("--resume-build", dest="resume_build", action="store_true",
                    help="--ab: einen TEILWEISE gebauten Lauf FORTSETZEN. Behaelt archive_<label>_{off,on} "
                         "und baut nur die im Pool FEHLENDEN Systeme nach (--reuse-build ist "
                         "alles-oder-nichts und kann das nicht). Die Code-Gleichheit gilt genauso: "
                         "ein Archiv von gestern mit Systemen von heute aufzufuellen mischt zwei "
                         "Bauer in EINEM Arm. LOOP_RESUME_DRYRUN=1 druckt nur den Plan.")
    # ── DIE BAUER-SIGNATUR ABLESEN, OHNE ETWAS ZU BAUEN (05.09.2026) ──────────────
    # `--reuse-build` lehnt ein Archiv ab, wenn `_code_sig()` von der Signatur im
    # `axis_<label>.json` abweicht -- richtig so, aber die Entscheidung fiel bisher
    # erst MITTEN im Lauf, nach der Reichweitensonde.  Wer wissen will, ob ein teures
    # Archiv noch wiederverwendbar ist, soll das VORHER fragen koennen.
    ap.add_argument("--code-sig", action="store_true",
                    help="Nur die sha256 des Bauers unter DELFIN_SRC drucken und beenden. "
                         "Gegen axis_<label>.json[code_sig] halten: gleich = --reuse-build "
                         "akzeptiert das Archiv, ungleich = Neubau.")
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
    # 01.10.2026 AXIS-WAECHTER (Anlass: armgraph_mini). Die Warteschlangenzeile trug zwei Schalter mit
    # LEERZEICHEN statt Komma; der Loop las sie als EINEN Namen, meldete nur "is read at: NOWHERE --
    # typo?" und baute den An-Arm ohne Schalter -- 39/40 byteidentisch, ein Nulltest als Verdikt.
    # Ein Schaltername ist ein einzelnes Token [A-Z0-9_]+; alles andere ist ein Tippfehler und
    # bricht HIER ab, bevor ein Arm gebaut wird (Warnung reicht nicht: sie wurde uebersehen).
    import re as _re_axis
    _bad_axis = [t for t in ((a.on or "") + "," + (a.off or "")).split(",")
                 if t and t.lower() != "completeness" and not _re_axis.fullmatch(r"[A-Z0-9_]+", t)]
    if _bad_axis:
        sys.exit("AXIS-WAECHTER: ungueltige Schalternamen %r -- Schalter kommagetrennt, ohne Leerzeichen" % _bad_axis)
    if getattr(a, "code_sig", False):
        print(_code_sig())
        return 0
    RESULTS.mkdir(exist_ok=True)
    # ===== DAS LAUFPROTOKOLL SCHREIBT DER LAUF SELBST, NICHT SEIN STARTER =====
    # Bis 2026-08-11 haben die Aufrufer `> results/<label>.log` selbst angehaengt.  Genau
    # das ist in der Nacht auf den 11.08. schiefgegangen: ein Waechter-Skript startete
    # unioniso10k per `exec bash EYE/capped.sh ...` und lief selbst nach /dev/null, also
    # erbte der 18-Stunden-Lauf /dev/null.  Verloren waren die Reichweiten-Sonde, die
    # Bauzeit-Zusammenfassung und jede Warnung (z.B. UNDECLARED AXIS) -- die Verdikt-JSON
    # und die build_*/buildtime_*-Artefakte ueberlebten, das Urteil war also nie in Gefahr,
    # aber die Diagnose war weg und musste aus den Archiven rekonstruiert werden.
    #
    # Eine Zusage, kuenftig an die Umleitung zu denken, ist hier dreimal gebrochen worden.
    # Also steht es im Code (feedback_enforce_in_code_not_memory): der Lauf spiegelt seine
    # eigene Ausgabe nach results/<label>.log, egal wie er gestartet wurde.  ANGEHAENGT,
    # nie ueberschrieben (niemals loeschen), und ein Fehlschlag beim Oeffnen darf den Lauf
    # nicht kosten -- dann laeuft er eben ohne Spiegel weiter.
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
        # ═══ DEN RUNDLAUF NACHHOLEN, DEN DER LAUF NIE GESCHRIEBEN HAT (30.08.2026) ═══════
        #
        # ANLASS, gemessen ueber alle 254 Labels mit Verdikt UND Archiv:
        #     137 haben beide rt-Dateien · 6 nur eine · 111 KEINE
        #     => 117 (46 %) koennen `never_worse_ok` per Konstruktion nie erreichen,
        #        weil der letzte Term der Konjunktion (`:3428`) `bool(_rt["base"] and
        #        _rt["cand"])` lautet.  Darunter SIEBEN ueber dem 5000er-Landeboden:
        #        gk10kb 9599 · atrop10k 9550 · erdbeben10k 7105 · sp3veto6k 5776 ·
        #        aromrad6k 5765 · picop6k 5744 · dplane6k 5643.
        #
        # WARUM SIE FEHLT: `roundtrip()` hat zwei Aufrufstellen (`:4852`, `:5433`), beide
        # am ENDE des Baupfads.  Ein Lauf, der vorher stirbt (Zeitlimit, Abbruch, OOM),
        # hat Archiv, Zeilen und Verdikt -- aber keinen Rundlauf.  Das Verdikt sieht
        # vollstaendig aus; nichts sagt "dieser Lauf kann nicht landen".
        #
        # ⚠️ DAS IST KEINE TORLOCKERUNG.  Der Term bleibt Zeichen fuer Zeichen stehen.
        #    Nachgeholt wird die MESSUNG, nicht die Erlaubnis -- wortgleich zur Logik der
        #    Reparatur vom 29.08., die die richtige Datei las statt den Term zu entfernen.
        #    Der Rundlauf haengt ausschliesslich am ARCHIV (`roundtrip(archive, ...)`),
        #    nicht am Auge, also ist er ueber ein vorhandenes `_chg`-Archiv exakt
        #    dieselbe Groesse wie zur Bauzeit.
        #
        # ⛔ ES WIRD NICHTS UEBERSCHRIEBEN.  Existiert `rt_<label>.json` bereits, bricht
        #    der Modus ab.  Eine nachgerechnete Datei, die eine echte Messung ersetzt,
        #    waere genau das Artefakt, vor dem der Kommentar bei `_load_build_status`
        #    warnt.  Fuer den Selbsttest gibt es `--rt-label`, das unter einem ANDEREN
        #    Namen schreibt und damit vergleichbar macht, ohne das Original anzutasten.
        _lbl = a.roundtrip_only
        _arch = RESULTS/f"archive_{_lbl}_chg"
        if not _arch.is_dir():
            print(f"[loop] ⛔ --roundtrip-only: {_arch} fehlt -- ohne das _chg-Archiv ist "
                  f"der Rundlauf nicht nachrechenbar."); return 2
        _n_chg = len(list(_arch.iterdir()))
        _out = a.rt_label or _lbl
        _dst = RESULTS/f"rt_{_out}.json"
        if _dst.exists():
            print(f"[loop] ⛔ --roundtrip-only: {_dst} existiert BEREITS und wird nicht "
                  f"ueberschrieben.  Fuer einen Selbsttest --rt-label <anderer-name>."); return 2
        print(f"[loop] RUNDLAUF NACHRECHNEN: archiv={_arch.name} ({_n_chg} Systeme), "
              f"Stichprobe nmax={a.rt_nmax}, Ziel={_dst.name}")
        roundtrip(_arch, _out, a.rt_nmax, a.pool)
        if not _dst.exists():
            print(f"[loop] ⛔ {_dst.name} wurde NICHT geschrieben -- der Rundlauf ist "
                  f"gescheitert, nicht nachgeholt."); return 2
        try:
            _d = json.loads(_dst.read_text())
            _ok = sum(1 for v in _d.values() if isinstance(v, dict) and v.get("rt_ok"))
            print(f"[loop] ✅ {_dst.name}: {len(_d)} Systeme, davon rt_ok {_ok} "
                  f"({100.0*_ok/max(1,len(_d)):.1f} %)")
        except Exception as _e:
            print(f"[loop] ⚠ {_dst.name} geschrieben, aber nicht lesbar: {_e}"); return 2
        return 0
    if a.compare:
        b, c = a.compare
        # ===== ZUERST DIE FRAGE, OB DIE BEIDEN ARME UEBERHAUPT VERGLEICHBAR GEMESSEN SIND ==
        # Herleitung der Schwelle: siehe _arm_row_skew.  Ein Verdikt aus zwei ungleich
        # gemessenen Armen ist kein mildes Verdikt, es ist ein FALSCHES -- `build_lost` ist
        # hart, und tote Augen-Chunks sehen dort exakt aus wie Baufehler.  Also lieber gar
        # kein Urteil als ein erfundenes.
        _skew = _arm_row_skew(b, c)

        def _skew_who():
            """Wer fehlt wo, und was sagt sein BAUSTATUS -- die Zeile, die den Leser weiterbringt."""
            for _t, _lb in (("base", b), ("cand", c)):
                if not _skew.get(f"only_in_{_t}_n"):
                    continue
                _uo = _skew.get(f"only_in_{_t}_built_ok_but_unscored")
                # ⚠ `if _uo` waere falsch: 0 ist der WICHTIGSTE Wert dieser Zeile -- er
                # spricht das Instrument frei und weist den Verlust der Konstruktion zu.
                # Genau die Verwechslung von "nicht vorhanden" mit "null" hat am 14.08. den
                # Feuerzensus Befunde erfinden lassen.
                if _uo is None:
                    _tail = "  (kein Baustatus vorhanden -- Ursache offen)"
                elif _uo:
                    _tail = (f", davon {_uo} laut Baustatus OK GEBAUT und trotzdem ohne Zeile "
                             f"-> UNGEWERTET, nicht bauverloren: "
                             f"{_skew.get(f'only_in_{_t}_built_ok_refs')}")
                else:
                    _tail = ("  -- KEINES davon war laut Baustatus 'ok': der Verlust ist "
                             "Konstruktion (Zeitlimit/Fehler), nicht Instrument")
                print(f"[loop]    nur in '{_lb}': {_skew[f'only_in_{_t}_n']} Systeme{_tail}")

        if _skew and not _skew["ok"]:
            _allow = os.environ.get("LOOP_COMPARE_ALLOW_SKEW", "0") == "1"
            if _skew["empty_arm"]:
                print(f"[loop] ⛔ --compare VERWEIGERT: "
                      + ("BEIDE Arme haben" if _skew["both_empty"] else "ein Arm hat")
                      + f" NULL gattbare Zeilen ('{b}' {_skew['n_gated_base']} von "
                        f"{_skew['n_rows_base']}, '{c}' {_skew['n_gated_cand']} von "
                        f"{_skew['n_rows_cand']}).  Die Datei ist da, gemessen wurde nichts -- "
                        f"das Muster einer --revalidate, deren Augen-Chunks gestorben sind "
                        f"(gemessen 26.08.: 267 Treffer `eye chunk N GESCHEITERT` in 16 Logs, "
                        f"auf dem --ab-Pfad NULL).  Erst neu lesen (--revalidate SRC --label "
                        f"DST), dann vergleichen.")
            elif _skew["chunk_loss"]:
                print(f"[loop] ⛔ --compare VERWEIGERT: AUGEN-CHUNKS SIND GESTORBEN.  "
                      f"'{b}' {_skew['chunks_failed_base']} verlorene Chunks, "
                      f"'{c}' {_skew['chunks_failed_cand']} (None = Lauf aelter als der "
                      f"27.08., Zahl unbekannt -- der verdaechtigt NICHT).")
                print(f"[loop]    Die Zeilen der betroffenen Systeme wurden nie geschrieben.  "
                      f"Ein Verdikt hierauf laesst `build_lost` (HARTER Verbotsterm) auf "
                      f"Systemen feuern, die gebaut haben und nur nicht gewertet wurden.")
                print(f"[loop]    ⚠ DIESER FALL IST UNSICHTBAR FUER DIE SCHIEFLAGE: sterben in "
                      f"BEIDEN Armen dieselben Chunks, ist die Schieflage exakt NULL.  "
                      f"Symmetrischer Verlust ist unsichtbarer als asymmetrischer, nicht "
                      f"harmloser.")
                print(f"[loop]    -> den betroffenen Arm neu lesen (--revalidate SRC --label "
                      f"DST), notfalls mit EYE_TIMEOUT_FACTOR.  Details: "
                      f"results/chunkstat_rows_<label>.json")
                # ➕ WELCHE Chunks, und dieselben in beiden Armen? (28.08.)
                # Das Tor bleibt unveraendert ZU -- diese Zeilen entscheiden nichts,
                # sie sagen dem Leser nur, WELCHEN der beiden Faelle er vor sich hat.
                # Am Ringpaar musste ich das von Hand aus zwei Nebendateien
                # zusammensuchen; dreimal von Hand heisst, es gehoert in den Code.
                # ⚠️ `lost_by_chunk` gibt es erst ab 28.08.; aeltere Laeufe tragen es
                #    nicht -- fehlt es, wird NICHTS behauptet.
                try:
                    _lbc = {}
                    for _tag, _lbl in (("base", b), ("cand", c)):
                        _sp = RESULTS / f"chunkstat_rows_{_lbl}.json"
                        _lbc[_tag] = (json.load(open(_sp)) if _sp.exists() else {})
                    _fb = set(_lbc["base"].get("failed_chunks") or [])
                    _fc = set(_lbc["cand"].get("failed_chunks") or [])
                    if _fb or _fc:
                        _gleich = _fb == _fc and bool(_fb)
                        print(f"[loop]    Gestorbene Chunks: '{b}' {sorted(_fb)} · "
                              f"'{c}' {sorted(_fc)} -> "
                              + ("DIESELBEN (Population symmetrisch gekuerzt -- "
                                 "unsichtbar fuer die Schieflage, NICHT harmlos)"
                                 if _gleich else
                                 "VERSCHIEDENE (Population ASYMMETRISCH gekuerzt -- "
                                 "`build_lost` feuert auf blossen Messluecken)"))
                        _tr = [_l for _t, _l in (("base", b), ("cand", c))
                               if _lbc[_t].get("systems_lost_truncated")]
                        if _tr:
                            print(f"[loop]    ⚠ Namensliste GEKAPPT in {_tr} -- fuer einen "
                                  f"gezielten Nachlauf reicht sie nicht.")
                except Exception:
                    pass
            else:
                print(f"[loop] ⛔ --compare VERWEIGERT: die Arme sind UNGLEICH GEMESSEN.  "
                      f"'{b}' {_skew['n_gated_base']} gattbare Zeilen gegen '{c}' "
                      f"{_skew['n_gated_cand']} -- Unterschied {_skew['diff']} "
                      f"({100.0*_skew['skew']:.1f} %, Latte {100.0*_skew['max_skew']:.0f} % "
                      f"UND mindestens {_skew['min_diff']} Zeilen; Geltungsbereich "
                      + ("gleicher Lauf" if _skew["same_run_arms"] else "gleicher Pool") + ").")
                _skew_who()
                print(f"[loop]    Ein Verdikt hierauf wuerde `build_lost` (HARTER Verbotsterm) "
                      f"auf Systemen feuern lassen, die moeglicherweise gebaut haben und nur "
                      f"nicht gewertet wurden.  Gemessen 26.08.: --ab verliert null Chunks, "
                      f"--revalidate 267 in 16 Logs.")
                print(f"[loop]    -> den schwaecheren Arm neu lesen (--revalidate SRC --label "
                      f"DST) und erst dann --compare.  Wenn die Schieflage nachweislich echter "
                      f"Bauverlust ist: LOOP_COMPARE_ALLOW_SKEW=1 (oder "
                      f"LOOP_COMPARE_MAX_ARM_SKEW=<zahl>) -- bewusst, nicht still.")
            if not _allow:
                # ⚠ `return 2` allein WEIGERT SICH NICHT SICHTBAR: main() wird als main()
                # aufgerufen, sein Rueckgabewert landet nie in einem Exitcode (Dateiende),
                # also saehe jeder Aufrufer eine 0.  Eine Weigerung, die der Aufrufer nicht
                # von einem Erfolg unterscheiden kann, ist keine.  Deshalb hier explizit --
                # und NUR hier, die uebrigen `return 2` bleiben unberuehrt.
                sys.exit(2)
            print(f"[loop] ⚠ LOOP_COMPARE_ALLOW_SKEW=1 -- Weigerung UEBERSTIMMT.  Jeder "
                  f"build_lost in diesem Verdikt steht unter diesem Vorbehalt.")
        elif _skew and _skew["skewed"]:
            # Schief, aber die beiden Kennungen sind NICHT die zwei Arme eines Laufs und
            # nennen auch nicht denselben Pool.  Das ist der regulaere Fall der
            # Boden-Nachlese (kleine historische Referenz gegen einen grossen Lauf) -- kein
            # Grund zur Weigerung, aber ein Grund, `build_lost` hier NICHT als
            # Konstruktionsschaden zu lesen.
            print(f"[loop] ⚠ UNGLEICHER UMFANG (kein Abbruch): '{b}' {_skew['n_gated_base']} "
                  f"gattbare Zeilen gegen '{c}' {_skew['n_gated_cand']} "
                  f"({100.0*_skew['skew']:.1f} %).  Die beiden sind weder die zwei Arme eines "
                  f"Laufs noch auf demselben Pool gebaut "
                  f"(pool: {_skew['pool_base']} vs {_skew['pool_cand']}) -- der Unterschied "
                  f"ist GELTUNGSBEREICH, nicht Messung.  `build_lost` hier gegen "
                  f"`build_out_of_scope` lesen.")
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
        # `n_good_regressions` blockiert 45 von 85 Verdikten und war bis 25.08. der EINZIGE
        # grosse Term ohne Namensliste -- im Verdikt wie im Ausdruck.  Ohne diese Zeile
        # stuende die Zahl im Verdikt und bliebe im Diagnoseweg (`--compare`) unsichtbar,
        # also genau dort, wo man sie braucht.  Mit gate_off -> gate_on, weil ein Delta
        # ohne Ausgangslage nicht verraet, ob aus 4 -> 74 oder aus 70 -> 140 wurde.
        if nw.get("n_good_regressions_detail"):
            print("    ⛔ GOOD REGRESSIONS (hatten ein gueltiges Frame, Tor stieg stark):")
            for _d in nw["n_good_regressions_detail"]:
                print(f"       {_d['rc']:<12} gate {_d['gate_off']:.2f} -> {_d['gate_on']:.2f}"
                      f"  (+{_d['delta']:.2f})")
        # Eine Entschuldigung, die man nicht sieht, ist eine stille Torlockerung.  Darum
        # IMMER drucken, sobald die Wache an ist -- auch bei null Faellen, damit der
        # Unterschied zwischen "Wache aus" und "Wache an, nichts entschuldigt" sichtbar wird.
        if nw.get("goodreg_frame_guard"):
            _ex = nw.get("good_regressions_excused_refs") or []
            print(f"    ⚖️ RAHMEN-/THEORIE-WACHE AN: {nw.get('n_good_regressions_excused', 0)} "
                  f"System(e) entschuldigt (besserer bester Frame ODER andere Isomer-Theorie, "
                  f"bei nicht gestiegenem best_frame_gate und broken_frac): {_ex}")
            # ⚠ EINE NULL HAT DREI BEDEUTUNGEN.  "best_frame_gate gestiegen" heisst
            #   ECHTER SCHADEN, "Wache greift nicht" heisst das GEGENTEIL.  Ohne
            #   diese Zeile sehen beide gleich aus.
            for _rc, _g in sorted((nw.get("goodreg_guard_grund") or {}).items()):
                print(f"       NICHT entschuldigt: {_rc:<10s} {_g}")
        _print_losses(nw); _print_realism(nw); _print_det_coverage(nw); _print_eye(nw); _print_axis(nw)
        # ══ DER HISTORISCHE BODEN, JETZT AUCH IM DIAGNOSEWEG (28.08.2026) ═══════════
        #
        # DIE REGEL LAUTET: die Landeentscheidung mit BEIDEN Zahlen lesen --
        # `n_compared` UND `never_worse.n_intersection`.  Die zweite stand bisher
        # NUR im Verdikt-Pfad; `--compare` schrieb keine Verdikt-Datei und gab auch
        # mit gesetztem `LOOP_HISTORIC_REF` keine Bodenzeile aus.  Fuer ein
        # REVALIDIERTES Paar (RVU_*, RVCN_*) gibt es aber gar kein Verdikt -- die
        # Zahl war dort also grundsaetzlich nicht abrufbar.  Bemerkt beim ersten
        # sauberen `unioniso10k`-Vergleich, wo genau sie gefehlt hat.
        #
        # ⛔ DIES AENDERT KEIN TOR.  Es rechnet und DRUCKT nur; die Landeentscheidung
        #    faellt weiterhin im Verdikt-Pfad.  Ein Diagnoseweg, der Tore stellt,
        #    waere ein zweites Urteil neben dem ersten.
        # 🔑 UND ER RECHNET MIT KONTROLLARM, wie der Verdikt-Pfad seit dem 23.08.:
        #    der Boden blockiert nur, wenn der KANDIDAT gegen die Referenz schlechter
        #    dasteht als die GRUNDLINIE gegen dieselbe Referenz.  Ohne Kontrollarm
        #    wird jeder Verlust des heutigen Champions dem Schalter angelastet.
        _hr = [r.strip() for r in os.environ.get("LOOP_HISTORIC_REF", "").split(",") if r.strip()]
        if _hr:
            print("    ── HISTORISCHER BODEN (nur Anzeige, stellt KEIN Tor) ──")
            for _r in _hr:
                _nc = per_system_never_worse(_r, c)
                _nb = per_system_never_worse(_r, b)
                if _nc is None:
                    print(f"       {_r:<26} nicht rechenbar (rows fehlen / Schnittmenge leer)")
                    continue
                _ic = _nc.get("n_intersection")
                _ib = _nb.get("n_intersection") if _nb else None
                print(f"       {_r:<26} n_intersection  Kandidat {_ic}"
                      + (f" · Kontrollarm {_ib}" if _ib is not None else " · Kontrollarm nicht rechenbar"))
                for _t in ("capability_lost", "build_lost", "ccdc_isomer_lost",
                           "isomers_lost", "poly_lost", "poly_type_lost"):
                    _vc = _nc.get(_t); _vb = (_nb or {}).get(_t)
                    _lc = len(_vc) if isinstance(_vc, (list, set)) else (_vc or 0)
                    _lb = len(_vb) if isinstance(_vb, (list, set)) else (_vb or 0)
                    if _lc or _lb:
                        _mark = "  <- NUR im Kandidaten" if _lc > _lb else ""
                        print(f"          {_t:<20} Kandidat {_lc:<5} Kontrollarm {_lb}{_mark}")
            print("    ⚠️ Eine Schnittmenge unter 100 traegt kein Urteil "
                  "(LOOP_HISTORIC_MIN_N) -- sie wird als `insufficient` gefuehrt, "
                  "nicht als bestanden.")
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
        # ===== NUR BAUEN, NICHT URTEILEN =====
        # Der eine Zweck: die FEUERSPUR (LOOP_FIRE_TRACE) braucht EINEN Arm und KEIN Auge.
        # Ihn ueber --ab zu fahren hiesse, beide Arme zu bauen und die ganze Augenkette zu
        # zahlen, um eine Ja/Nein-Frage pro System zu beantworten.  Kein zweiter Bauweg:
        # dieselbe build()-Funktion, dieselben Statusdateien, derselbe Cache -- nur ohne
        # Urteil danach.  Aufgerufen wird das von harness/fire_census.py.
        if not (a.pool and a.label):
            print("[loop] --build-only: --pool und --label noetig"); return 2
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
        # HERKUNFT FESTHALTEN -- sonst weiss spaeter niemand, welches Archiv diese
        # Zeilen gebaut hat, und `_load_build_status` kann den Zeitlimit-Abzug nicht
        # anwenden (siehe dort: `build_lost` stand auf jedem revalidierten Paar zu
        # hoch, weil die Statusdatei nur unter dem QUELL-Label existiert).
        # NACH der Messung geschrieben, aus demselben Grund wie der Augenstempel:
        # eine Bescheinigung vor der Messung bescheinigt nichts.
        if _dst != a.revalidate:
            try:
                (RESULTS / f"revalsrc_{_dst}.json").write_text(json.dumps(
                    {"revalidate_src": a.revalidate,
                     "note": "rows_%s stammen Frame fuer Frame aus archive_%s; "
                             "nur das AUGE ist anders, der BAU ist derselbe."
                             % (_dst, a.revalidate)}, indent=1))
            except Exception as _rsx:
                print(f"[loop] ⚠ Herkunft nicht notiert ({_rsx}) -- `--compare` auf "
                      f"{_dst} faellt beim Zeitlimit-Abzug auf das strengere "
                      f"Verhalten zurueck.")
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
    # `partition("=")[0]` -- eine Wert-Achse (`--on FLAG=19`, siehe _ONE) muss der
    # Achsenwaechter unter ihrem NAMEN wiedererkennen, sonst meldet er sie als
    # undeklariert, obwohl sie ausdruecklich deklariert wurde.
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
        # ⚠️ BAUERKONSTANTE UND AUGENKONSTANTE SIND NICHT DASSELBE (31.08.2026).
        #    Der Waechter hat beide mit demselben Satz gemeldet -- "die Arme sind NICHT
        #    der Champion" -- und das ist fuer eine `DELFIN_EYE_*`-Konstante schlicht
        #    falsch: sie aendert keinen einzigen gebauten Frame, sondern nur, wie
        #    geurteilt wird.  Aufgefallen an `symmfold6k`, das mit
        #    `DELFIN_EYE_RING_SIZE_MAX=15` laeuft; der Schalter wird ausschliesslich in
        #    `weddell/detectors/find_conformer_coverage.py` gelesen, also augenseitig.
        #    Wer den alten Satz liest, haelt das Verdikt fuer eines ueber eine andere
        #    KONSTRUKTION -- es ist aber eines ueber dieselbe Konstruktion, nur mit
        #    einem anderen Massstab.  Beides ist ein Vorbehalt, aber ein anderer:
        #      Bauerkonstante -> das Verdikt gilt fuer eine andere GRUNDLINIE
        #      Augenkonstante -> das Verdikt gilt in einem anderen MASSSTAB
        #    (Wie gross der Massstabsanteil sein kann, steht gemessen im Befund vom
        #     31.08.: das Ringfenster allein verschiebt `ccdc_backbone_realized` um
        #     +-2,85 %, ohne einen Frame zu aendern.)
        _extra_eye = [k for k in _extra if k.startswith("DELFIN_EYE_")]
        _extra_bau = [k for k in _extra if not k.startswith("DELFIN_EYE_")]
        if _extra:
            print(f"[loop] UNDECLARED AXIS: {', '.join(_extra)} set in the environment but not a "
                  f"champion flag and not in --on/--off.", file=sys.stderr)
            if _extra_bau:
                print(f"[loop]   BAUERSEITIG ({', '.join(_extra_bau)}): beide Arme tragen es, das "
                      f"A/B kann es nicht sehen, und der 'champion'-Arm ist nicht der Champion.",
                      file=sys.stderr)
            if _extra_eye:
                print(f"[loop]   AUGENSEITIG ({', '.join(_extra_eye)}): die KONSTRUKTION bleibt die "
                      f"des Champions -- geaendert ist der MASSSTAB, mit dem beide Arme gelesen "
                      f"werden.  Das A/B bleibt sauber, die ABSOLUTWERTE sind es nicht.",
                      file=sys.stderr)
            if os.environ.get("LOOP_ALLOW_EXTRA_AXES", "0") != "1":
                print("[loop] REFUSING. Set LOOP_ALLOW_EXTRA_AXES=1 to run it deliberately.",
                      file=sys.stderr)
                sys.exit(4)
            if _extra_bau:
                print("[loop] LOOP_ALLOW_EXTRA_AXES=1 -- proceeding; the arms are NOT the shipped "
                      "champion and the verdict is about that other baseline.", file=sys.stderr)
            else:
                print("[loop] LOOP_ALLOW_EXTRA_AXES=1 -- proceeding; die Arme SIND der Champion, "
                      "nur das Auge liest mit einer anderen Einstellung.", file=sys.stderr)

    # ===== AFFECTED-FOCUSED A/B (--ab): the eye runs ONLY on non-byte-identical systems ===========
    # User 2026-07-15 ("Auge nur auf nicht byte-identische Systeme, alles hart in loop bauen"): build
    # baseline(off) + candidate(on), BYTE-partition, and EYE only the systems whose XYZ changed.  A
    # byte-identical system yields an identical eye row on both sides -> delta 0 -> it can move no loss
    # floor; skipping the eye on it gives the SAME never-worse verdict at a fraction of the cost
    # (proven on CN6: 73 affected + 48 identical == identical floors to the full 121-eye compare).  The
    # byte-identical set IS the reach / no-collateral control (proves the fix touches only what we
    # think).  Enrich `affected` via a class: pool; the identical rest is free byte-identity proof.
    # ===== ABLATION (--ablate / --ablate-sweep) — user 2026-07-21: "hard in die loop, nicht nur additiv" =====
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
                # ⛔ 14.08.2026 -- HIER WURDE BISHER KEIN VERDIKT GESCHRIEBEN.  Der Nulltest
                # ist das HAEUFIGSTE Ergebnis der Kampagne (59 Stueck) und war das einzige,
                # das keine Datei hinterliess: wer spaeter `verdict_*.json` auszaehlte, sah
                # die Nullreichweiten nicht und hielt die Restmenge fuer die Grundmenge.
                # "Lief nie" verschwand damit hinter "lief und wirkte nicht" -- genau die
                # Verwechslung, gegen die die Reichweitensonde gebaut wurde.
                # Ein Nullbefund IST ein Befund und bekommt dieselbe Quittung wie jeder andere.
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
                print(f"[loop][ablate] {flag}: NULLBEFUND protokolliert -> "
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
            # ===== DIE BREITE GEHOERT AUCH HIER HIN (User-Regel 09.08.) =====
            # Seit ein Flag, das schon im Champion steht, nur noch ueber --ablate messbar ist,
            # IST die Ablation das Landeinstrument -- und haette sonst genau das Loch, das im
            # --ab-Zweig heute frueh geschlossen wurde.  Gleiche Semantik: gezaehlt wird, was
            # der Lauf tatsaechlich verglichen hat (Manifold in mindestens EINEM Arm), nicht
            # die Zeilenzahl der Pooldatei.
            _n_cmp = len(set(hb) | set(hc))
            try:
                _n_pl = sum(1 for _l in open(a.pool) if _l.strip())
            except OSError:
                _n_pl = 0
            _minreq = int(os.environ.get("LOOP_MIN_LANDING_SAMPLE", "5000"))
            _sample = {"n_compared": _n_cmp, "n_pool": _n_pl, "min_required": _minreq,
                       "ok": bool(_n_cmp >= _minreq),
                       "env_override": bool(os.environ.get("LOOP_MIN_LANDING_SAMPLE"))}
            print(f"[loop][ablate] STICHPROBE: {_n_cmp} verglichene Systeme (Pool {_n_pl}), "
                  f"verlangt {_minreq} -> "
                  + ("landefaehige Breite" if _sample["ok"] else
                     "NUR DIAGNOSE, keine Landung und keine Subtraktion"))
            if not _sample["ok"] and _n_pl and _n_cmp >= 0.9 * _n_pl:
                # Siehe die gleichlautende Stelle im ab-Zweig: rund 3 % jedes Pools bauen in
                # keinem Arm, ein 5000er-Pool kann die 5000er-Regel also nie erfuellen.
                print(f"[loop][ablate]    ⚠ das sind {100.0*_n_cmp/_n_pl:.0f} % des Pools -- "
                      f"der POOL ist zu klein, nicht der Lauf schlecht.  pool_full_10000 "
                      f"nehmen (User-Entscheidung 10.08.).")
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
        # ARME VERSCHRAENKT, wie --ab es seit bandsAB tut.  Zwei getrennte build()-Aufrufe
        # zahlen den langsamen Schwanz ZWEIMAL: dort waren 939 von 1000 Systemen fertig,
        # waehrend 61 Makrozyklen 300 Bauplaetze leer hielten und der zweite Arm nicht einmal
        # anfangen konnte.  Auf 5000 Systemen sind das Stunden.  Eine Warteschlange, beide
        # Arme -- jeder behaelt sein eigenes Archiv, seine Statusdatei und seine Achse, nur
        # die Reihenfolge der Bauten aendert sich.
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
            print(f"[loop][ablate] BEIDE ARME VERSCHRAENKT (eine Warteschlange) -> "
                  f"{arc_base} + {arc_cand}")
            _r2 = build(a.pool, str(arc_base), a.config, "", "", a.nmax, arms=_todo)
            print(f"  build champion      : {_r2.get(base_lbl)}")
            print(f"  build champion MINUS: {_r2.get(cand_lbl)}")
        elif len(_todo) == 1:
            _o2, _, _off2, _l2 = _todo[0]
            print(f"[loop][ablate] BUILD {_l2} (champion "
                  + (f"MINUS [{_off2}]" if _off2 else "voll") + f") -> {_o2}")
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
            print("[loop][ab] ⛔ ABBRUCH: diese Flags stehen SCHON in der Umgebung auf 1 und "
                  "werden zugleich mit --on gesetzt:")
            for _f in _pre_set:
                print(f"           {_f}")
            print("           Der Aus-Arm erbt die Umgebung, waere also KEIN Nullpunkt -- beide "
                  "Arme wuerden identisch bauen\n"
                  "           und der Lauf 'keine Reichweite' melden, obwohl er nichts gemessen "
                  "hat.  Das export aus dem Job entfernen.")
            return 3
        # ===== DASSELBE LOCH, ANDERE QUELLE: DER CHAMPION SETZT DEN SCHALTER SCHON =====
        # 2026-08-09, teuer gelernt.  Der Waechter darueber prueft `os.environ` -- also die
        # SHELL.  Der Champion wird aber ERST IM BAU-UNTERPROZESS gesetzt
        # (_apply_construction_env in _one.py), und steht damit in keiner Umgebung, die dieser
        # Prozess sieht.  Ein Flag, das GESTERN GELANDET ist, ist ab heute Teil des Champions:
        # `--on FLAG` setzt dann auf 1, was ohnehin 1 ist, der Aus-Arm ist kein Nullpunkt, und
        # beide Arme bauen byte-identisch.
        #
        # Genau so ist heute ein 5000er-Lauf auf TPR6 gestartet -- 1093 Systeme in beiden Armen,
        # NULL Byte-Unterschiede -- und die Sonde, die es in den ersten 24 Systemen gefangen
        # haette, war mit LOOP_REACH_PROBE=0 abgeschaltet, weil "die Reichweite ist doch bekannt".
        # Sie war bekannt fuer den Stand VOR der Landung.  Deshalb steht die Pruefung hier, wo
        # sie nicht abschaltbar ist.
        #
        # Fuer einen Schalter, der bereits im Champion steht, ist die richtige Frage ohnehin die
        # umgekehrte: was passiert, wenn man ihn WEGNIMMT.  Dafuer gibt es --ablate.
        _cfg_set = set(_cfg_flags or [])
        _in_cfg = sorted({_f for _f in (_norm(x) for x in (a.on or "").split(",") if x.strip())
                          if _f in _cfg_set})
        if _in_cfg:
            print(f"[loop][ab] ⛔ ABBRUCH: diese Flags stehen SCHON in der Konfiguration "
                  f"'{a.config}' und werden zugleich mit --on gesetzt:")
            for _f in _in_cfg:
                print(f"           {_f}")
            print("           Der Aus-Arm baut mit der Konfiguration, hat sie also AUCH -- beide "
                  "Arme sind identisch\n"
                  "           und der Lauf meldet 'keine Reichweite', ohne etwas gemessen zu haben.\n"
                  "           Fuer ein Flag IM Champion ist die Frage die umgekehrte:\n"
                  f"             python harness/loop.py --pool {a.pool} --label {a.label} "
                  f"--ablate {','.join(_in_cfg)}")
            return 3
        _mk_axis(off_lbl, "", a.off); _mk_axis(on_lbl, a.on, a.off)
        # ═══ TROCKENLAUF DES FORTSETZUNGSPLANS -- VOR JEDER ARBEIT ════════════════════
        # `LOOP_RESUME_DRYRUN=1` druckt, was `--resume-build` bauen WUERDE, und steigt aus.
        # Er MUSS hier stehen, vor der Reichweitensonde: die erste Fassung sass dahinter,
        # und ein Trockenlauf, der erst nach 372 gestarteten Bauprozessen aussteigt, ist
        # keiner.  Gemessen am eigenen Fehler: Last 784, 333 Waisen beim Abbruch.
        # ⚠️ DER TROCKENLAUF SETZT DEN FORTSETZUNGSWUNSCH VORAUS.  Erst hing er allein an
        #    `LOOP_RESUME_DRYRUN` -- damit feuerte er auch ohne `--resume-build`, und mein
        #    Test des Umgebungswegs bewies nichts: er haette in beiden Faellen gedruckt.
        #    Gekoppelt prueft derselbe Aufruf jetzt BEIDES, den Plan und den Weg dorthin.
        if (os.environ.get("LOOP_RESUME_DRYRUN") == "1"
                and (getattr(a, "resume_build", False)
                     or os.environ.get("LOOP_RESUME_BUILD") == "1")):
            _a_off = RESULTS/f"archive_{off_lbl}"; _a_on = RESULTS/f"archive_{on_lbl}"
            try:
                _pl0 = [ln for ln in Path(a.pool).read_text().splitlines() if ln.strip()]
            except Exception as _e0:
                print(f"[loop][ab] DRYRUN: Pool nicht lesbar ({_e0})"); return 2
            _rc0 = [ln.split("|", 1)[0].strip() for ln in _pl0]
            _un0 = set()
            for _ar, _lb in ((_a_off, off_lbl), (_a_on, on_lbl)):
                _da0 = {p.stem for p in Path(_ar).glob("*.xyz")} if Path(_ar).exists() else set()
                _mi0 = [r for r in _rc0 if r not in _da0]
                _un0 |= set(_mi0)
                print(f"[loop][ab] DRYRUN {_lb}: {len(_da0)} von {len(_rc0)} vorhanden, "
                      f"{len(_mi0)} fehlen")
            # ⚠️ EINE ZAHL IST KEINE PRUEFUNG.  "7793" sagt nicht, ob es die RICHTIGEN 7793
            #    sind.  Der Trockenlauf schreibt die Liste deshalb aus -- unter eigenem Namen,
            #    damit sie nie mit dem echten Resume-Pool verwechselt wird -- und der Pruefer
            #    kann die MITGLIEDSCHAFT gegen die Archive kreuzen.
            _dp = RESULTS/f"_dryrun_resumepool_{a.label}.txt"
            _dp.write_text("\n".join(ln for ln in _pl0
                                     if ln.split("|", 1)[0].strip() in _un0) + "\n")
            print(f"[loop][ab] DRYRUN RESUME-POOL waere {len(_un0)} Systeme "
                  f"(Vereinigung beider Fehlmengen) -> {_dp}.  NICHTS gebaut.")
            return 0
        arc_off = RESULTS/f"archive_{off_lbl}"; arc_on = RESULTS/f"archive_{on_lbl}"
        def _has_build(_arc):  # a reusable build = the dir exists and holds at least one manifold
            if not (a.reuse_build and Path(_arc).exists() and any(Path(_arc).glob("*.xyz"))):
                return False
            # ===== UND DER CODE MUSS DERSELBE SEIN (2026-08-09) =====
            # --reuse-build hat bis heute NUR gefragt, ob Dateien daliegen.  Ein Archiv von
            # gestern gegen einen Kandidaten von heute zu stellen misst dann die Aenderungen
            # SEITDEM mit -- und schreibt sie dem Schalter zu.  Das ist genau der Ausfall, den
            # _one.py fuer den Build-Cache laengst abfaengt (Schluessel ueber alle delfin/**/*.py)
            # und den der Reuse-Pfad daneben offen liess.  Ein Instrument, das an einer Stelle
            # streng ist und an der Nachbarstelle nicht, ist nicht streng.
            #
            # INHALTS-Hash, nicht mtime: ein `git checkout`, das denselben Inhalt zurueckschreibt,
            # darf ein teures Archiv nicht entwerten; eine echte Aenderung muss es immer.
            _axp = RESULTS/f"axis_{Path(_arc).name[len('archive_'):]}.json"
            try:
                _old = (json.loads(_axp.read_text()) or {}).get("code_sig")
            except Exception:
                _old = None
            _now = _code_sig()
            if _old and _now and _old != _now:
                print(f"[loop][ab] ⛔ REUSE ABGELEHNT fuer {Path(_arc).name}: der Bauer-Code hat "
                      f"sich seit dem Archiv geaendert ({_old[:12]} -> {_now[:12]}).  Ein Vergleich "
                      f"darueber hinweg schriebe fremde Aenderungen dem Schalter zu -> Neubau.")
                return False
            if not _old:
                print(f"[loop][ab] ⚠ {Path(_arc).name} hat KEINE Code-Signatur (Archiv von vor "
                      f"dem 09.08.).  Reuse laeuft, aber die Gleichheit des Bauers ist UNGEPRUEFT.")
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
                # spread=True: gleichverteilt ueber den ganzen Pool ziehen.  Die Kopfscheibe
                # war in ALLEN Pools derselbe feste 24er-Satz (gemessen 18.08.) und hat damit
                # jede Achse mit Minderheitspopulation deterministisch fuer tot erklaert.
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
                # ===== EIN KLEINER TREFFER IST AUCH KEINE MESSUNG (31.08.2026) =======
                # Das Gegenstueck zur Null-Warnung unten -- und die Luecke war EINSEITIG:
                # bei null Treffern warnte die Sonde, bei EINEM Treffer druckte sie eine
                # glatte Prozentzahl und schwieg.  Eine glatte Prozentzahl sieht aus wie
                # eine Messung.
                #
                # BELEG, heute: probeK3F2 meldete "1/24 systems changed (4 %)".  Die
                # Vorregistrierung von k3funion215 verglich diese 4 % mit ihrer Schwelle
                # von 11,9 %.  Der Vollbau auf allen 215 ergab 2/215 = 0,93 % -- die
                # Sonde hatte um Faktor 4,5 ueberschaetzt.  Bei k=1 und n=24 reicht das
                # 95-%-Band von 0,7 % bis 20,2 %: es enthaelt die Schwelle, also konnte
                # diese Sonde die Frage nie beantworten, in KEINE Richtung.
                #
                # Wilson-Score statt Wald: bei k<=2 ist das Wald-Intervall sinnlos (es
                # laeuft unter null), Wilson bleibt geschlossen und braucht kein scipy.
                if _chg + _only > 0 and _n > 0:
                    try:
                        _pool_n2 = sum(1 for _l in open(a.pool)
                                       if _l.strip() and not _l.lstrip().startswith("#"))
                    except Exception:
                        _pool_n2 = 0
                    # Beide Schranken aus DERSELBEN Quelle wie das Tor (loop.py:5249 und
                    # :6397).  Eine Sonde, die eine eigene Kopie der Schwelle mitfuehrt,
                    # driftet vom Tor weg und behauptet dann Landefaehigkeit, die es nicht
                    # gibt -- in Code erzwungen, nicht im Gedaechtnis gehalten.
                    _MIN_LANDING = int(os.environ.get("LOOP_MIN_LANDING_SAMPLE", "5000"))
                    _MIN_AFFECTED = float(os.environ.get("LOOP_MIN_LANDING_AFFECTED", "100"))
                    _k = float(_chg + _only); _nn = float(_n); _z = 1.96; _z2 = _z * _z
                    _ctr = (_k + _z2 / 2.0) / (_nn + _z2)
                    _hw = (_z / (_nn + _z2)) * ((_k * (_nn - _k) / _nn + _z2 / 4.0) ** 0.5)
                    _lo = max(0.0, _ctr - _hw); _hi = min(1.0, _ctr + _hw)
                    print(f"[loop][ab]    95-%-Band der Rate: {100.0*_lo:.1f} % .. "
                          f"{100.0*_hi:.1f} %  (Punktschaetzer "
                          f"{100.0*_k/_nn:.1f} % ist NICHT die Reichweite)")
                    if _pool_n2 >= 100:
                        _slo, _shi = _lo * _pool_n2, _hi * _pool_n2
                        print(f"[loop][ab]    auf {_pool_n2} Poolsysteme: {_slo:.0f} .. "
                              f"{_shi:.0f} Systeme")
                        # ⚠ DIE 100er-REGEL IST EINE KORPUSREGEL, KEINE POOLREGEL.
                        # Auf einem 215er-Zielpool hiesse "100 Systeme" 46,5 % -- eine
                        # Schwelle, die kein Zielpool je erreicht, und ein Vergleich damit
                        # waere ein Kategorienfehler (im Selbsttest genau so aufgefallen).
                        # Deshalb urteilt die Sonde nur, wenn der Pool selbst landefaehig
                        # gross ist; sonst nennt sie die klasseninterne Rate und sagt
                        # ausdruecklich, dass die Korpusreichweite von der KLASSENGROESSE
                        # abhaengt, die dieser Lauf nicht kennt.
                        if _pool_n2 >= _MIN_LANDING:
                            if _slo >= _MIN_AFFECTED:
                                print(f"[loop][ab]    ⇒ die Schwelle {_MIN_AFFECTED:.0f} "
                                      f"liegt UNTER dem Band -- Reichweite gesichert, "
                                      f"Lauf gerechtfertigt.")
                            elif _shi < _MIN_AFFECTED:
                                print(f"[loop][ab]    ⇒ die Schwelle {_MIN_AFFECTED:.0f} "
                                      f"liegt UEBER dem Band -- gesichert ZU KLEIN, "
                                      f"kein Vollbau.")
                            else:
                                print(f"[loop][ab]    ⚠ die Schwelle {_MIN_AFFECTED:.0f} "
                                      f"liegt IM Band -- diese Sonde kann die Frage NICHT "
                                      f"beantworten.  Zielpool oder mehr Ziehungen, "
                                      f"sonst Blindflug.")
                        else:
                            _k100 = _MIN_AFFECTED / max(1e-9, _hi)
                            print(f"[loop][ab]    ⚠ ZIELPOOL ({_pool_n2} < {_MIN_LANDING}): "
                                  f"das ist die KLASSENINTERNE Rate, nicht die Korpus"
                                  f"reichweite.  Die {_MIN_AFFECTED:.0f}er-Schwelle gilt "
                                  f"am KORPUS.")
                            print(f"[loop][ab]       Damit {_MIN_AFFECTED:.0f} Korpus"
                                  f"systeme erreicht werden, muss die Klasse mindestens "
                                  f"{_k100:.0f} Systeme gross sein (bei der Band"
                                  f"obergrenze; bei der Untergrenze "
                                  f"{_MIN_AFFECTED / max(1e-9, _lo):.0f}).  Klassen"
                                  f"groesse messen, nicht schaetzen.")
                # ===== EINE NULL IST KEINE WIDERLEGUNG (30.08.2026) ==================
                # Die Meldung sagte bisher "KEINE Reichweite" und liess offen, dass die
                # Sonde die Einreihschwelle gar nicht aufloesen KANN.
                #   P(0 Treffer | Anteil p, n Ziehungen) = (1-p)^n
                # Bei der Schwelle 100 von 6000 (p = 1,67 %) und n = 24 ist das 66,8 %.
                # Die Sonde trennt erst ab 704 von 6000 mit 95 %.  Zwischen 100 und 704,
                # also im GANZEN Entscheidungsband, sagt eine Null nichts.
                # BELEG, am selben Tag zweimal: probeHAP 0/24 auf pool_6000 -- danach
                # 8/24 auf pool_hapto449, dem Zielpool.  Die Klasse war 4,5 % gross.
                # ⇒ Der Ausweg ist ein ZIELPOOL, nicht mehr Ziehungen.  Enthaelt der Pool
                #   nur die Klasse, trennen dieselben 24 Ziehungen ab 11,7 % klassen-
                #   interner Rate -- und genau dort liegt die Schwelle, wenn die Klasse
                #   rund 850 Systeme gross ist.  Ein Zielpool kostet nichts, 178
                #   Ziehungen auf pool_6000 kosten das Siebenfache.
                if _chg + _only == 0:
                    try:
                        _pool_n = sum(1 for _l in open(a.pool)
                                      if _l.strip() and not _l.lstrip().startswith("#"))
                    except Exception:
                        _pool_n = 0
                    if _pool_n >= 100 and _n > 0:
                        _blind = (1.0 - 100.0 / _pool_n) ** _n
                        _aufl = 1.0 - 0.05 ** (1.0 / _n)
                        print(f"[loop][ab] ⚠ TRENNSCHAERFE: bei {_pool_n} Poolsystemen und "
                              f"{_n} Ziehungen liefert selbst eine Wirkung von 100 Systemen "
                              f"in {100.0 * _blind:.0f} % der Faelle NULL.")
                        print(f"[loop][ab]    Diese Null UNTERSCHREITET die Schwelle, sie "
                              f"widerlegt sie nicht.  Aufloesungsgrenze hier: "
                              f"{_aufl * _pool_n:.0f} von {_pool_n} (95 %).")
                        print(f"[loop][ab]    ⇒ Auf einem ZIELPOOL (nur die Klasse) trennen "
                              f"dieselben {_n} Ziehungen ab {100.0 * _aufl:.1f} % "
                              f"klasseninterner Rate.  Das ist der Weg.")
                # ===== DIE ZAHL FESTHALTEN (17.08.2026) ==============================
                # WOZU: BACKBONE_REEMBED hatte am 01.08. Reichweite 135/187 = 72 %
                # (Byte-Vergleich der actsweep-Arme) und am 17.08. 0/24.  SECHZEHN TAGE
                # unbemerkt, und das Register behauptete weiter 72 %.  Die Probe MASS es
                # jedes Mal richtig -- sie hat es nur nie aufgeschrieben, also gab es
                # nichts, wogegen ein Abfall haette auffallen koennen.
                # Eine Messung ohne Verlauf kann keine Regression zeigen.
                #
                # Faellt als NEBENPRODUKT jedes A/B an, nicht nur im Waechterlauf -- ein
                # Verlauf, den man eigens erzeugen muss, entsteht nie.
                # ⚠ POOL UND COMMIT GEHOEREN IN DEN SATZ.  Zwei Reichweiten ueber
                # VERSCHIEDENE Pools sind nicht vergleichbar (dieselbe Falle wie beim
                # crystal_scoreboard am 16.08.: disjunkte Nenner), und ein Abfall ohne
                # Commit-Bereich ist nicht zuordenbar.
                try:
                    import subprocess as _sp
                    import datetime as _dtm      # loop.py importiert datetime NICHT global;
                                                 # ohne diese Zeile faellt der Satz in das
                                                 # except unten und wird STILL nie geschrieben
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
                    print(f"[loop][ab] (Reichweiten-Verlauf nicht geschrieben: {_rhe})")
                # ===== SPERRTERM-ABLESER (LOOP_PROBE_GATE_REPORT=1, Vorgabe 0) ========
                # Die Sonde sagt heute nur WIE VIELE Systeme sich aendern.  Sie hat aber
                # beide Arme schon gebaut -- fuer die Frage "und WAS wuerde daran
                # sperren?" fehlt nur noch das Auge auf denselben 24 Systemen.  Das
                # kostet zwei kleine Augenlaeufe und beantwortet vor dem Vollbau, welche
                # Verbotsterme ueberhaupt in Reichweite sind.
                # ⚠️ VOR `LOOP_PROBE_ONLY`, mit Absicht: gerade der Sondenlauf ohne
                #    Vollbau ist die Lage, in der man den Ableser will.
                # ⚠️ REIN ADDITIV -- nur Ausgabe.  Kein Einfluss auf `never_worse_ok`,
                #    kein Verdikt, keine Entscheidung, ob der Lauf weitergeht.
                if os.environ.get("LOOP_PROBE_GATE_REPORT", "0") == "1":
                    if _chg + _only > 0:
                        _probe_gate_report(off_lbl, on_lbl, _pa, _pb, _n)
                    else:
                        print("[loop][ab] SPERRTERM-ABLESER: Reichweite 0, beide Sondenarme "
                              "byte-identisch -- KEIN Term kann feuern.  Das ist eine "
                              "Aussage ueber die Verdrahtung, nicht ueber die Sperrterme.")
                # PROBE-ONLY: der Waechter will die ZAHL, nicht den Lauf.  Ohne das muesste
                # er nach bestandener Probe den vollen Lauf abwarten oder toeten.
                if os.environ.get("LOOP_PROBE_ONLY", "0") == "1":
                    print("[loop][ab] LOOP_PROBE_ONLY=1 -- Reichweite festgehalten, kein Lauf.")
                    sys.exit(0)
                if _chg + _only == 0:
                    print(f"[loop][ab] ⛔ ABBRUCH: der Hebel {a.on} hat auf {_n} Systemen "
                          f"KEINE Reichweite -- beide Arme byte-identisch.")
                    print("[loop][ab]    Ein A/B daraus wuerde 'keine Wirkung' melden, und "
                          "das waere eine Aussage ueber die Verdrahtung, nicht ueber die Idee.")
                    print("[loop][ab]    Erst pruefen, ob das Flag im Bau ueberhaupt "
                          "ankommt; LOOP_REACH_PROBE=0 umgeht diese Sperre bewusst.")
                    sys.exit(3)
            except SystemExit:
                raise
            except Exception as _pe:
                print(f"[loop][ab] reach probe failed ({type(_pe).__name__}: {_pe}) "
                      f"-- continuing, a broken probe must never block a real run")

        # ═══ FORTSETZUNG EINES TEILBAUS (--resume-build, 29.08.2026) ══════════════════
        #
        # `--reuse-build` ist ALLES-ODER-NICHTS pro Archiv: liegt EIN Manifold da, wird das
        # Archiv genommen wie es ist; liegt keines da, wird alles neu gebaut.  Fuer einen bei
        # 22 % gestorbenen Lauf gibt es dazwischen nichts -- `unionhapto10k` hat 2209 von
        # 10 000 Systemen fertig, und beide Wege werfen das weg oder frieren es ein.
        #
        # Das hier ist der dritte Weg: Archiv BEHALTEN und nur die FEHLENDEN Systeme bauen.
        # Der Pool wird dazu auf die Differenz gefiltert.
        #
        # ⚠️ DIE CODE-GLEICHHEIT GILT HIER GENAUSO -- sie ist der ganze Grund, warum
        #    `_has_build` sie seit dem 09.08. prueft.  Ein Archiv von gestern mit Systemen von
        #    heute aufzufuellen mischt zwei Bauer in EINEM Arm, und das ist schlimmer als ein
        #    Vergleich ueber zwei Baustaende: es waere nicht einmal mehr sichtbar.
        # ⚠️ VORGABE AUS.  Ohne `--resume-build` aendert sich keine Zeile Verhalten.
        # ⚠️ Beide Arme bauen aus EINER Warteschlange, also aus EINEM Pool.  Unterscheiden
        #    sich ihre Fehlmengen (hier: 2209 gegen 2207), wird die VEREINIGUNG gebaut; der
        #    weiter fortgeschrittene Arm baut die wenigen Ueberzaehligen deterministisch neu.
        # ⚠️ DER TROCKENLAUF STEHT JETZT WEITER OBEN, DIREKT NACH `_mk_axis` (29.08.2026).
        #    Hier stand er zuerst -- also HINTER der Reichweitensonde.  Ein "Trockenlauf",
        #    der erst nach 372 gestarteten Bauprozessen aussteigt, ist keiner: der Versuch
        #    hat die Maschine auf Last 784 getrieben und beim Abbruch 333 Waisen
        #    hinterlassen.  Eigener Fehler, gemessen und aufgeraeumt.
        # ⚠️ AUCH UEBER DIE UMGEBUNG (29.08.2026).  Die Warteschlange kann NUR Umgebung
        #    weiterreichen -- ihr Format ist `LABEL | POOL | ON_FLAGS | BAUER | EXTRA_ENV`,
        #    und ein `LOOP_EXTRA_ARGS` gibt es nicht (ich hatte es fuer die Landelauf-Zeile
        #    erfunden und vor dem Einreihen gemerkt).  Ohne diesen Zweig waere
        #    `--resume-build` aus der Warteschlange heraus unerreichbar gewesen -- ein
        #    Schalter, den man nicht stellen kann, ist kein Schalter.
        _resume_pool = None
        if getattr(a, "resume_build", False) or os.environ.get("LOOP_RESUME_BUILD") == "1":
            try:
                _pl = [ln for ln in Path(a.pool).read_text().splitlines() if ln.strip()]
                _pool_rc = [ln.split("|", 1)[0].strip() for ln in _pl]
            except Exception as _rpe:
                print(f"[loop][ab] ⚠ --resume-build: Pool nicht lesbar ({_rpe}) -- normaler Bau")
                _pl, _pool_rc = [], []
            _fehlt = {}
            for _arc3, _lbl4 in ((arc_off, off_lbl), (arc_on, on_lbl)):
                if not (_pool_rc and Path(_arc3).exists()):
                    continue
                _da = {p.stem for p in Path(_arc3).glob("*.xyz")}
                _m = [rc for rc in _pool_rc if rc not in _da]
                if 0 < len(_m) < len(_pool_rc):
                    _fehlt[_lbl4] = set(_m)
                    print(f"[loop][ab] RESUME {_lbl4}: {len(_da)} von {len(_pool_rc)} vorhanden, "
                          f"{len(_m)} fehlen")
            if _fehlt:
                _un = set().union(*_fehlt.values())
                _rp = RESULTS/f"_resumepool_{a.label}.txt"
                _rp.write_text("\n".join(ln for ln in _pl
                                         if ln.split("|", 1)[0].strip() in _un) + "\n")
                print(f"[loop][ab] RESUME-POOL: {len(_un)} Systeme -> {_rp}")
                _resume_pool = str(_rp)
                if os.environ.get("LOOP_RESUME_DRYRUN") == "1":
                    print("[loop][ab] LOOP_RESUME_DRYRUN=1 -- Plan gedruckt, NICHT gebaut.")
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
        # ══ DIE BAUQUITTUNG GEHOERT ZUM ARCHIV, NICHT ZUM LABEL (05.09.2026) ═══════════
        #
        # GEMESSEN AN `pairgate6kv`, dem Versuch, ein Verdikt ohne Neubau neu zu schreiben.
        # `--reuse-build` uebernimmt die Archive und baut nichts -- also entsteht auch kein
        # `build_<label>.json`.  Der Zeitlimit-Erlass liest genau diese Datei: er nimmt
        # Systeme aus dem Tor, die im Kandidatenarm am ZEITLIMIT gestorben sind (Maschinen-
        # last, kein Bauverlust; 25.08.: 70 von 70 `build_lost` waren Zeitlimit, 0 echte).
        # Ohne die Datei hat der Erlass nichts zu lesen, und dieselben Systeme zaehlen als
        # harter `build_lost`.
        #
        # ZAHLEN: `pairgate6k` meldete 25 Systeme als "ZEITLIMIT, NICHT GATEND" und landete
        # damit auf EINEM Sperrterm.  `pairgate6kv` -- dieselben Archive, Frame fuer Frame --
        # meldete dieselben 25 als `BUILD LOST` und dazu 3 als Rundlauf-Schwund.  Der
        # Unterschied war KEINE Konstruktion, sondern eine fehlende Quittung.
        # (`build_pairgate6k_on.json` traegt 250 Systeme mit Status `timeout`.)
        #
        # ⛔ KEINE KOPIE -- dieselbe Regel, die `_load_build_status` (:70) schon aufschreibt:
        #    ein `build_<label>.json` fuer ein Label, das nie gebaut hat, waere ein
        #    gefaelschtes Bauprotokoll.  Notiert wird die HERKUNFT, und der vorhandene
        #    Aufloeser folgt ihr.  Das Archiv sagt selbst, wem es gehoert: ein Symlink
        #    zeigt auf `archive_<Quelllabel>`.
        # ⚠️ NUR wenn das Ziel keine eigene Quittung hat und das Archiv wirklich woandershin
        #    zeigt.  Ein gleichnamiger Neustart aendert nichts.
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
                print(f"[loop][ab] HERKUNFT notiert: build_{_lbl_} fehlt, das Archiv zeigt "
                      f"auf {_echt} -> Bauquittung von {_qlbl} (keine Kopie)")
            except Exception as _hx:
                print(f"[loop][ab] ⚠ Herkunft nicht notiert fuer {_lbl_} ({_hx}) -- der "
                      f"Zeitlimit-Erlass wird auf diesem Arm NICHTS finden.")
        if _resume_pool:
            a.pool = _resume_pool          # ab hier baut die Warteschlange nur die Differenz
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
            # ⛔ 14.08.2026 -- SIEHE _abl_gate: auch hier kehrte der Nulltest ohne Quittung
            # zurueck.  "Strongest possible never-worse" ist obendrein die gefaehrlichste
            # Lesart, die dieser Zweig anbieten kann: NULL REICHWEITE IST KEIN GUETESIEGEL.
            # Byte-identisch heisst, dass der Schalter auf diesem Pool nie gelaufen ist --
            # ein Befund ueber Verdrahtung oder Pool, nicht ueber den Hebel.  Wer das als
            # "never-worse" ablegt, verbucht ein NICHT durchgefuehrtes Experiment als
            # bestandenes.  Das Feld sagt jetzt beides, und `landing_candidate` ist false.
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
            print(f"[loop][ab] NULLBEFUND protokolliert -> results/verdict_{a.label}.json "
                  f"(verdict=NO_REACH, landing_candidate=false)")
            return 0
        # EYE (+ optional rt/det) ONLY the affected -> changed-only symlink sub-archives
        #
        # DAS ABSOLUTE ABLESEN GEHOERT IN DAS URTEIL (User 2026-08-03: "das erkennt man doch schon
        # an der Topologie -- die Protonen sind kaputt, C-Atome kollabieren, Abstaende viel zu
        # kurz, das Auge sieht das doch alles").  Er hat recht, und die Luecke ist nicht das Auge:
        # _reality_report RECHNET die Zahl bereits aus ("frames carrying a HARD finding: X/Y <-
        # the absolute level, not a delta") -- sie blieb im Log stehen und erreichte das Urteil
        # nie.  Jeder Term in verdict_*.json ist eine DIFFERENZ, also kann ein Hebel, der Frames
        # SAUBERER macht, bestenfalls "nicht schlechter" heissen und nie "besser".
        #
        # Hier wird der Rueckgabewert eingesammelt und unter "absolute" abgelegt.  REIN ADDITIV:
        # kein Gate-Term, kein bestehendes Urteil aendert sich.  Erst die Verteilung sehen, dann
        # eine Schranke -- die umgekehrte Reihenfolge hat heute dreimal eine Latte an der
        # falschen Stelle gebaut.
        # ⚠ Gilt fuer die BETROFFENEN Systeme, nicht fuer den Pool (eigene Lehre 08-01: eine
        # Kennzahl auf der affected-Teilmenge ist kein Poolwert) -- der Schluessel sagt das.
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
        # ══ DETERMINISMUS DORT MESSEN, WO DAS URTEIL DAVON ABHAENGT (05.09.2026) ═══════
        #
        # `_nd_base` (:2527) ist die Determinismus-Ausnahme des Tors: ein System, dessen
        # BASISARM nicht deterministisch baut, kann keine Regression tragen -- der Basiswert
        # ist EINE Ziehung.  Die Ausnahme steht 34-mal im Code und schuetzt rund vierzehn
        # Sperrterme.  Sie liest `det_{base_label}.json`.
        #
        # ⛔ DIESE DATEI ENTSTEHT IM A/B NIE.  Die Zeile darueber ruft `determinism()`
        #    ausschliesslich fuer den KANDIDATENARM.  Gemessen am 01.09.: die Ausnahme hat
        #    in 2031 Laeufen kein einziges Mal gegriffen -- nicht weil alles deterministisch
        #    waere, sondern weil nie jemand nachgesehen hat.
        #
        # ⚠ UND DIE STICHPROBE SASS AM FALSCHEN ORT.  `determinism()` nimmt den KOPF des
        #   Pools (`lines[:det_n]`, Vorgabe 32).  TMC125903 -- das eine System, an dem
        #   `pairgate6k` hing -- stand dort nie.  Ein reparierter Aufruf allein haette ihn
        #   also nicht gefunden.  Deshalb wird hier auf GENAU DEN SYSTEMEN gemessen, die
        #   gerade als Regression gezaehlt werden sollen.
        #
        # ⛔ WARUM DAS KEINE AUFWEICHUNG IST.  Drei Dinge, und das dritte ist neu:
        #   1. Entschuldigt wird nur, was ein BYTEWEISER DOPPELBAU als nichtdeterministisch
        #      ausweist.  Am Auge laesst sich daran nichts drehen.
        #   2. Die Ausnahme ist Nutzerlogik und steht seit jeher im Code: ein Basiswert aus
        #      EINER Ziehung ist keine Vergleichsgrundlage.
        #   3. DER KANDIDATENARM WIRD AUF DENSELBEN SYSTEMEN MITGEMESSEN.  Ist ein System im
        #      Kandidaten nichtdeterministisch, im Basisarm aber nicht, dann hat der SCHALTER
        #      das Rauschen gebracht -- das steht als `candidate_nondeterministic` im Verdikt
        #      und entschuldigt NICHTS.  Ohne diese Haelfte waere der Bau ein Schlupfloch.
        #
        # ⚠ EIN `null -> Wert` IST KEINE AENDERUNG, SONDERN EINE NEUE MESSUNG (Lehre 04.09.).
        #   `_nd_base` geht von LEER auf BESETZT.  Deshalb stehen die Sperrmengen VORHER und
        #   NACHHER beide im Verdikt; wer nur die zweite liest, sieht einen Effekt, wo ein
        #   Schaltvorgang war.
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
                print("[loop][ab] DET-AM-BLOCKER: keine Sperrsysteme -- nichts zu messen.")
            else:
                _plines = [l for l in open(a.pool)
                           if l.strip() and l.split("|", 1)[0].strip() in set(_use)]
                _fehlt = sorted(set(_use) - {l.split("|", 1)[0].strip() for l in _plines})
                _det_blk["missing_in_pool"] = _fehlt
                if _fehlt:
                    print(f"[loop][ab] ⚠ DET-AM-BLOCKER: {len(_fehlt)} Sperrsysteme stehen "
                          f"nicht im Pool und koennen nicht geprueft werden: {_fehlt[:10]}")
                if _plines:
                    _dp = RESULTS/f"pool_detblk_{a.label}.txt"
                    _dp.write_text("".join(_plines))
                    print(f"[loop][ab] DET-AM-BLOCKER: {len(_plines)} Sperrsysteme, beide Arme"
                          + (f"  ⚠ GEKAPPT bei {_cap} von {len(_brefs)}"
                             if _det_blk["truncated"] else ""))
                    # ── EINE VORHANDENE MESSUNG NICHT ZWEIMAL BEZAHLEN (05.09.2026) ──
                    #    Die Sperrsysteme sind per Definition die SCHWEREN; bei
                    #    `pairgate6kv` waren es 13, und ein Doppelbau je Arm kostet
                    #    Stunden.  Deckt eine frueher gemessene Menge die heutige ab,
                    #    wird sie WIEDERVERWENDET -- die Frage ist "baut dieses System
                    #    zweimal gleich?", und die Antwort haengt am Bauer, nicht am
                    #    Anlass.  ⚠ Nur wenn die Bauer-Signatur dieselbe ist; sonst ist
                    #    es eine Antwort auf eine andere Frage.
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
                        print(f"[loop][ab] DET-AM-BLOCKER: vorhandene Messung deckt alle "
                              f"{len(_use)} Systeme (gleiche Bauer-Signatur) -- nicht neu gebaut.")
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
                    # NUR im Kandidaten unstet: das hat der SCHALTER gebracht.
                    _det_blk["candidate_nondeterministic"] = sorted(_ndc - _ndb)
                    print(f"[loop][ab] DET-AM-BLOCKER: Basisarm unstet {sorted(_ndb)} | "
                          f"Kandidat unstet {sorted(_ndc)} | NUR Kandidat "
                          f"{sorted(_ndc - _ndb)} (entschuldigt NICHTS)")
                    nw = per_system_never_worse(off_lbl, on_lbl)
                    _blk1 = [k for k in (_LG_FORBID_TERMS + _LG_FORBID_LOSS_TERMS)
                             if lg_feuert(nw, k)]
                    _det_blk["terms_after"] = _blk1
                    print(f"[loop][ab] DET-AM-BLOCKER: Sperrterme VORHER {_blk0} -> "
                          f"NACHHER {_blk1}")
        _bt = nw.get("build_tally") or {}
        if _bt:
            print("[loop][ab] BAUBILANZ je Arm: "
                  + "  |  ".join(f"{k}: " + " ".join(f"{s}={n}" for s, n in sorted(v.items()))
                                 for k, v in sorted(_bt.items())))
            _to = {k: (v.get("timeout") or 0) + (v.get("oom") or 0) for k, v in _bt.items()}
            if any(_to.values()):
                print(f"[loop][ab] ⚠ ZEITLIMIT: {_to} von je {sum(_bt.get('cand', {}).values())} "
                      f"Systemen.  Ein Timeout ist LASTABHAENGIG, kein Konstruktionsbefund -- "
                      f"asymmetrische Timeouts stehen als only_off/only_on in der Byte-Partition "
                      f"und werden sonst dem Schalter zugeschrieben.")
        if not nw:
            print("[loop][ab] never-worse could not be computed (missing rows)"); return 2
        print(f"[loop][ab] AFFECTED NEVER-WORSE: n={nw['n_intersection']} valid {nw['off_n_valid']}->{nw['on_n_valid']} "
              f"cap_LOST={nw['capability_lost']} cap_gained={nw['capability_gained']} good_regr={nw['n_good_regressions']} "
              f"mean_delta={nw['mean_delta']} -> never_worse_ok={nw['never_worse_ok']} (topology_floor={nw['topology_floor_ok']})")
        if nw.get("capability_lost_refs"):   print("    CAPABILITY LOST   :", nw["capability_lost_refs"])
        if nw.get("capability_gained_refs"): print("    CAPABILITY GAINED :", nw["capability_gained_refs"])
        _print_losses(nw); _print_realism(nw); _print_det_coverage(nw); _print_eye(nw); _print_axis(nw)
        # das absolute Ablesen: nicht "schlechter als der andere Arm?", sondern "wie kaputt IST es?"
        _abs_out = dict(_abs_read)
        if "off" in _abs_read and "on" in _abs_read:
            _fo, _fn = _abs_read["off"]["hard_frame_frac"], _abs_read["on"]["hard_frame_frac"]
            _abs_out["hard_frame_frac_delta_all"] = round(_fn - _fo, 4)
            _abs_out["cleaner_all"] = bool(_fn < _fo)
            # ===== AUF DER SCHNITTMENGE (User-Entscheidung 2026-08-05) =====
            # Die Lesung oben summiert ueber die betroffenen Systeme JEDES ARMS EINZELN.  Ein
            # System, das von "kein Bau" auf "baut mit 60 % harten Frames" springt, zaehlt damit
            # nur auf der AN-Seite in Zaehler UND Nenner und verschlechtert die Quote -- obwohl
            # es strikt besser ist als gar nichts.  Das ist DIESELBE FORM wie der Fehler vom
            # 04.07., nur gespiegelt: dort liess ein VERLORENER Bau die Prozentzahl steigen
            # (len(scored) verliert Zaehler und Nenner), hier laesst ein GEWONNENER sie fallen.
            # Beide Male werden zwei verschiedene Systemmengen verglichen und die Differenz als
            # Qualitaetsaenderung gelesen.
            #
            # Gatend ist deshalb die Quote ueber die Systeme, die in BEIDEN Armen bauen.  Das ist
            # KEINE Aufweichung: die 36 Verbotsterme bleiben unveraendert, und beide Zahlen
            # stehen im Urteil, damit nichts versteckt ist.  Es ist dieselbe Schnittmengen-
            # Arithmetik, die per_system_never_worse und der historische Boden schon benutzen.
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
                    print(f"[loop][ab] ABSOLUT auf der SCHNITTMENGE ({len(_common)} Systeme, die in "
                          f"BEIDEN Armen bauen): harte Frames {_nho}/{_nfo} = {_io:.4f} -> "
                          f"{_nhn}/{_nfn} = {_in:.4f}  (delta {_in - _io:+.4f})")
                    # ===== WORAN LIEGT DER ANTEIL: AN DEN ALTEN ODER AN DEN NEUEN FRAMES? =====
                    # `absolute_not_improved` ist ein ANTEIL und blockiert damit STRUKTURELL jeden
                    # additiven Vollstaendigkeitsmechanismus -- es war der einzige Blocker der
                    # Landung vom 08.08. (187 Frames dazu: 134 saubere, 53 defekte).  Der Term
                    # vermischt zwei Aussagen, die nichts miteinander zu tun haben:
                    #     (a) bestehende Frames wurden schlechter        <- echte Regression
                    #     (b) es kamen Frames dazu, davon manche hart    <- Verduennung
                    # (a) ist bereits BEWIESEN AUSGESCHLOSSEN, wenn `hard_frames_regressed` null
                    # ist: dieser Term ist additiv-bewusst und feuert genau dann, wenn die harten
                    # Frames um MEHR steigen als Frames dazukommen (loop.py:1449).  Bleibt (b) --
                    # und die dafuer entscheidende Zahl stand nirgends: wie hart sind die NEUEN
                    # Frames im Vergleich zum Bestand?  Rein additive Ablesung, kein Gate-Term:
                    # erst die Zahl sehen, dann ueber eine Schranke reden.
                    _dF, _dH = _nfn - _nfo, _nhn - _nho
                    _hfr = nw.get("hard_frames_regressed")
                    _added = {"n_frames_added": _dF, "n_hard_added": _dH,
                              "baseline_hard_frac": round(_io, 4),
                              # NUR wenn der Term wirklich gemessen wurde.  Ein fehlender
                              # Schluessel heisst UNBEKANNT, nicht "intakt" -- die Regel, an der
                              # dieses Repo am 30.07. schon einmal gescheitert ist.
                              "existing_frames_proven_intact":
                                  (len(_hfr) == 0 if isinstance(_hfr, list) else
                                   (not _hfr if isinstance(_hfr, int) else None))}
                    if _dF > 0:
                        _added["hard_frac_added"] = round(_dH / _dF, 4)
                        _added["additions_cleaner_than_baseline"] = bool(_dH / _dF < _io)
                        # ⚠ UEBER 100 % IST EIN BEWEIS, KEINE VERDUENNUNG.  Mehr harte Frames
                        # dazu als Frames dazu geht nur, wenn BESTEHENDE Frames hart geworden
                        # sind -- dieselbe Arithmetik, auf der hard_frames_regressed beruht
                        # (loop.py:1449).  Gemessen an oc6vert: 120 Frames dazu, 145 harte dazu
                        # = 120,8 %, und der Term feuerte auf 8 Systemen.  Die beiden Instrumente
                        # muessen hier immer uebereinstimmen; tun sie es nicht, ist eines kaputt.
                        _r = _dH / _dF
                        print(f"[loop][ab]   davon NEU: {_dF} Frames, {_dH} davon hart = "
                              f"{100 * _r:.1f} %  gegen Bestand {100 * _io:.1f} %  -> "
                              + ("⛔ UEBER 100 %: es sind mehr harte Frames dazugekommen als "
                                 "Frames ueberhaupt -- BESTEHENDE Frames sind degradiert, das "
                                 "ist keine Verduennung sondern eine Regression"
                                 if _r > 1.0 else
                                 "die Ergaenzungen sind SAUBERER als der Bestand" if _r < _io else
                                 "die Ergaenzungen sind SCHMUTZIGER als der Bestand -> sie "
                                 "verduennen die Qualitaet, ohne Bestehendes anzutasten"))
                        _added["degradation_proven"] = bool(_r > 1.0)
                    elif _dF < 0:
                        print(f"[loop][ab]   {-_dF} Frames WEG, {-_dH} davon harte -- subtraktiv, "
                              f"nicht additiv (die Verbotsterme entscheiden, ob das erlaubt ist)")
                    _abs_out["added"] = _added
                else:
                    _abs_out["intersection"] = {"measured": False, "reason": "keine Frames auf der Schnittmenge"}
            except Exception as _e:
                _abs_out["intersection"] = {"measured": False, "reason": f"{type(_e).__name__}: {_e}"}
                print(f"[loop][ab] Schnittmengen-Lesung nicht moeglich ({type(_e).__name__}: {_e}) "
                      f"-> es gatet die Lesung ueber ALLE betroffenen Systeme")
            _abs_out["hard_frame_frac_delta"] = round(_fn - _fo, 4)
            _abs_out["cleaner"] = bool(_fn < _fo)
            print(f"[loop][ab] ABSOLUT (nur die betroffenen Systeme): harte Frames "
                  f"{_abs_read['off']['n_hard_frames']}/{_abs_read['off']['n_frames']} "
                  f"({100*_fo:.1f} %) -> {_abs_read['on']['n_hard_frames']}/{_abs_read['on']['n_frames']} "
                  f"({100*_fn:.1f} %)   {'SAUBERER' if _fn < _fo else ('gleich' if _fn == _fo else 'SCHMUTZIGER')}"
                  f"  -- kein Gate-Term, eine Ablesung")
        # ================== DAS LANDUNGSTOR (User 2026-08-04) ==================
        # never_worse_ok belohnt HINZUFUEGEN, nicht VERBESSERN.  Ein additiver Hebel haengt Frames
        # an, verletzt keinen Regressionsterm und hat die Latte genommen -- deshalb waren in der
        # Nacht zum 04.08. VIER von VIER Landungen additiv, und der harte Frame-Anteil stand
        # danach bei exakt denselben 62,7 % wie davor.  Das ist Goodhart in Reinform: die Kennzahl
        # war erfuellt, das Ziel nicht.  (Verdeckt war es nicht -- die 62,7 % standen in jedem
        # Bericht und in jedem Champion-Kommentar -- aber sie waren kein TOR.)
        #
        # Die Regel, die der User daraus gezogen hat, in seinen Worten: "nur noch Verbessern
        # belohnen, besser aber weniger belohnen -- keine Isomere einbuessen und auch keine
        # groessere Abweichung zum CCDC-Boden des besten Frames."
        #
        #   BELOHNT    hard_frame_frac sinkt          weniger Schrott
        #   ERLAUBT    n_frames sinkt                 Schrott DARF weg
        #   VERBOTEN   isomers_lost / ccdc_*_lost     kein Isomer, kein Kristalltreffer weniger
        #              quality_agg / tier2 / smiles_ccdc regressed
        #                                             der CCDC-Boden des BESTEN Frames
        #              capability_lost                kein System verliert seinen Bau
        #
        # Nicht spielbar: Loeschen senkt zwar den harten ANTEIL, faellt aber ueber die Verbote --
        # cleangateW senkte um 7 Punkte und verlor 3 Kristall-Rueckgrate und 3 Isomere, pirigidW
        # entfernte 32 SAUBERE Frames und kein einziges hartes (1824 -> 1824).  Beide waeren hier
        # blockiert, beide bestanden das alte Tor auf der Additivitaetsseite.
        #
        # ADDITIV zu never_worse_ok, das unveraendert bleibt: bestehende Werkzeuge lesen es weiter,
        # und "vollstaendiger" bleibt ein legitimes, aber SEPARAT benanntes Ziel.
        # ⚠️ DIE NAMEN SELBST STEHEN SEIT DEM 02.09. AUF MODULEBENE (`_LG_FORBID_TERMS`,
        #    `_LG_FORBID_LOSS_TERMS`, direkt vor `main()`).  Grund: die Reichweitensonde
        #    laeuft rund 700 Zeilen VOR dieser Stelle und soll berichten koennen, WELCHE
        #    Sperrterme feuern wuerden.  Eine Sonde mit einer eigenen Kopie der Liste
        #    driftet vom Tor weg -- genau der Fehler, den die Sonde bei den Schwellen
        #    schon einmal gemacht hat (siehe dort: "Beide Schranken aus DERSELBEN Quelle
        #    wie das Tor").  Die Liste ist unveraendert, nur ihr Ort ist es nicht, und
        #    der ganze Kommentar oben bleibt, wo die Entscheidung faellt.
        _LG_FORBID = _LG_FORBID_TERMS
        # 2026-08-04, AUS DER FORENSIK ZU f8141ce3: dieses Tor war ASYMMETRISCH zu
        # never_worse_ok.  Der Kommentar oben sagt "VERBOTEN ... capability_lost -- kein
        # System verliert seinen Bau", aber `build_lost` (das System VERSCHWINDET ganz aus
        # dem Bau) stand nicht in der Liste -- und genau das ist der Ausfallmodus vom
        # 04.07.  Ebenso fehlte `poly_type_lost`, das laut seinem eigenen Kommentar
        # "prism-for-octahedron = the eye-review's #1 defect" abfaengt -- POCVIOs Defekt
        # WOERTLICH (trans-OC-6 -> trigonal-prismatic in 54 von 55 Frames).  Ein Tor, das
        # den bereits gefundenen Schaden nicht faengt, ist kein Tor.  Alle Terme hier sind
        # verlustseitig und 0 auf einem Self-Compare, koennen das Tor also nicht
        # unerfuellbar machen.
        #
        # ⛔ BEWUSST NICHT DRIN: roundtrip_lost / rt_unscored.  Die Roundtrip-Achse ist seit
        # dem 30.07. still (siehe roundtrip_axis_measured); genau sie in ein Tor zu haengen
        # hat never_worse_ok schon einmal fuer Wochen UNERFUELLBAR gemacht, ohne dass es
        # jemand merkte.  Nicht wiederholen.
        # `poly_became_unassessable` steht hier, weil es einen echten Verlust misst:
        # benannt -> null heisst zu 98,63 % "das letzte realistisch UND topologie-
        # korrekte Frame ist weg".  Vorgabe des Schalters ist AUS, der Term ist dann
        # immer 0 und blockiert nichts -- die Aufnahme in die Liste ist selbst
        # byte-identisch.  (Gemessen 18.08.: 23,4 % der Haertemasse waren fuer JEDE
        # Polyederschranke unsichtbar, weil alle vier nicht-null in beiden Armen
        # verlangen.)
        _LG_FORBID_LOSS = _LG_FORBID_LOSS_TERMS      # Namen auf Modulebene, s. oben
        # ═══ NETTO STATT NULL -- AUF DEN ACHSEN, DIE EINE GEWINNSEITE HABEN (26.08.2026) ═══
        #
        # WARUM.  Gemessen ueber alle 197 gespeicherten Paare: 183 hatten Pools unter 5000
        # und konnten per Regel NIE landen.  Von den VIERZEHN mit Landegroesse ist keines
        # gelandet -- darunter diese:
        #
        #     unioniso10k   9771 Systeme   cap_LOST=  3   cap_gained=204
        #     aromrad6k     5765           cap_LOST=  2   cap_gained= 44
        #     sp3veto6k     5776           cap_LOST=  0   cap_gained= 34
        #     erdbeben10k   7105           cap_LOST=  0   cap_gained= 19
        #
        # Ein Mechanismus, der 204 Systemen hilft und 3 schadet, wurde abgewiesen.  Das ist
        # keine Qualitaetssicherung mehr, sondern ein Tor, das nicht ja sagen KANN: rund 34
        # rein verlustseitige Terme auf 6000 Systemen, und jeder einzelne ist ein Veto ab
        # dem Wert 1.  Ein Monat ohne Landung ist die Folge, nicht der Zufall.
        #
        # WAS SICH AENDERT.  NUR die Achsen, fuer die es einen GEMESSENEN Gewinnzaehler
        # gibt, urteilen ab jetzt netto: sie blockieren, wenn der Verlust den Gewinn
        # UEBERSTEIGT, nicht schon beim ersten Verlust.
        #
        # ⛔ WAS SICH NICHT AENDERT, und das ist der Kern:
        #   * NETTO GILT PRO ACHSE.  Ein Isomerverlust laesst sich NICHT mit einem
        #     Faltungsgewinn verrechnen.  Sonst waere es ein Mittelwert, und ein
        #     Mittelwert sieht keine tote Klasse (Lehre vom 04.08.).
        #   * ALLES STRUKTURELLE BLEIBT ABSOLUT: build_lost, poly_*, broken_regressed,
        #     hard_frames_regressed, torn_ligand_regressed, tier2_regressed,
        #     root_defects_increased, n_good_regressions, realism_*.  Was zerbricht,
        #     zerbricht -- dafuer gibt es keinen Ausgleich.
        #   * NICHT GAMEBAR: Muell erzeugt Verluste auf DENSELBEN Achsen, auf denen er
        #     Gewinne behauptet.  Gerechnet auf den vierzehn kaemen fuenf durch --
        #     picop6k mit 39 zu 6 faellt weiter durch, zu Recht.
        #
        # ⚠️ DAS ALTE URTEIL VERSCHWINDET NICHT.  `never_worse_ok_strict` und
        #   `blocked_by_strict` stehen daneben in jeder Verdiktdatei.  Wer wissen will, was
        #   die Null-Verlust-Regel gesagt haette, liest es dort ab -- ohne das waere diese
        #   Aenderung genau die Schoenfaerberei, die hier verboten ist.

        def _feuert(k):
            # Rumpf steht seit 05.09.2026 auf MODULEBENE (`lg_feuert`, oben bei
            # `_LG_NETTO_TERMS`).  Verhaltensgleich, aber von aussen aufrufbar:
            # `harness/regate.py` rechnet das Tor ueber BESTEHENDE Verdikte mit
            # genau dieser Regel neu, statt sie ein zweites Mal zu bauen.
            return lg_feuert(nw, k)

        _lg_block = [k for k in (_LG_FORBID + _LG_FORBID_LOSS) if _feuert(k)]
        # Das strenge Urteil laeuft unveraendert mit und wird mitgeschrieben.
        _lg_block_strict = [k for k in (_LG_FORBID + _LG_FORBID_LOSS) if (nw.get(k) or 0)]
        if nw.get("quality_agg_regressed"):
            _lg_block.append("quality_agg_regressed")
            _lg_block_strict.append("quality_agg_regressed")
        # ===== EIN TERM, DER NICHT FEUERN KANN, DARF NICHT ALS GEPRUEFT GELTEN (2026-08-12) =====
        # realism_regressed / realism_lost / realism_pillar_failed haengen alle drei an
        # realism_axis_measured (siehe :2008, bool(_mog["base"] and _mog["cand"])).  Gemessen am
        # 12.08. ueber den ganzen Verdiktkorpus: dieses Feld ist in 251 von 251 Verdikten FALSE,
        # weil der Mogul-Scorer per Nutzerregel dauerhaft aus ist.  Die drei Terme stehen damit
        # strukturell auf 0 und lesen sich wie "bestanden" -- exakt der Fehler vom 30.07., den
        # :2060 fuer die never-worse-Seite schon einmal benannt hat.
        #
        # Sie werden hier NICHT entfernt: misst die Achse eines Tages wieder, greifen sie sofort
        # wie bisher.  Sie werden nur ehrlich als UNGEMESSEN ausgewiesen und aus der Zaehlung
        # forbid_terms_checked genommen, damit "36 Verbotsterme geprueft" nicht 36 behauptet, wo
        # 33 pruefbar waren.  KEINE Entscheidung aendert sich dadurch -- die drei Terme haben
        # ueber den ganzen Korpus nie gefeuert.
        _LG_REALISM_TERMS = ("realism_regressed", "realism_lost", "realism_pillar_failed")
        _lg_unmeasured = ([] if nw.get("realism_axis_measured")
                          else [k for k in _LG_REALISM_TERMS
                                if k in (_LG_FORBID + _LG_FORBID_LOSS)])
        # ===== `absolute_not_improved` GEZAEHMT (2026-08-11, User-Freigabe) =====
        # Der Term hat bis heute den ANTEIL harter Frames gegatet und damit strukturell jeden
        # Mechanismus bestraft, der VOLLSTAENDIGKEIT liefert -- denn Vollstaendigkeit heisst mehr
        # Frames, und mehr Frames verduennen keinen Anteil, sie heben ihn, sobald auch nur einer
        # der neuen hart ist.  Das ist unser erklaertes Ziel, und das Tor stand dagegen.
        #
        # ALLE 21 FEUERUNGEN EINZELN NACHGESEHEN (results/verdict_*.json, 11.08.):
        #     8  hatten ECHTEN Schaden (capability_lost 3..43) -- dort blockieren ohnehin andere
        #        Terme, dieser war nie der entscheidende
        #    11  hatten capability_lost 0 UND hard_frames_regressed 0, also beweisbar nichts
        #        beschaedigt: die ganze UNION-Familie, die TPR6-Familie, cap10swingunion.
        #        `ligswingcshm` ist der Beleg in Reinform: EIN Frame dazu, EIN harter dabei,
        #        blockiert.
        #     1  `carbonylCO`: 78 Frames -> 78 Frames, 67 hart -> 67 hart, Anteil 0,859 -> 0,859.
        #        IDENTISCH. Blockiert, weil `cleaner` strikte Ungleichheit verlangte und
        #        0,859 nicht kleiner als 0,859 ist. Ein No-op konnte nicht landen.
        #
        # ZWEI AENDERUNGEN, beide eng:
        # (1) Exakte Neutralitaet geht durch. Wer nichts verschlechtert, wird nicht bestraft.
        # (2) Der Term feuert nur noch, wenn der Bestand NICHT beweisbar unangetastet ist.
        #     `existing_frames_proven_intact` wird zwei Bloecke weiter oben aus
        #     `hard_frames_regressed` gebildet -- dem additiv-bewussten Term, der genau dann
        #     feuert, wenn die harten Frames um MEHR steigen als Frames dazukommen.  Ist er
        #     null, ist Aussage (a) "bestehende Frames wurden schlechter" BEWIESEN ausgeschlossen,
        #     und uebrig bleibt nur (b) "es kamen Frames dazu, davon manche hart" -- Verduennung,
        #     keine Regression.
        #     ⚠ `None` heisst UNBEKANNT und zaehlt NICHT als intakt.  Ein fehlender Schluessel
        #     darf nie wie ein bestandener Test wirken; genau daran ist dieses Repo am 30.07.
        #     schon einmal gescheitert.
        #
        # WAS DAS TOR WEITER FAENGT: capability_lost, isomers_lost, ccdc_*_lost, tier2_regressed,
        # poly_*, quality_agg_regressed, der historische Boden und hard_frames_regressed selbst.
        # Ein Hebel, der Bestehendes verschlechtert, kommt hier NICHT durch -- er wird nur nicht
        # mehr dafuer bestraft, dass er zusaetzlich etwas gebaut hat.
        _lg_improves = bool(_abs_out.get("cleaner")) or (_abs_out.get("hard_frame_frac_delta") == 0)
        _lg_intact = (_abs_out.get("added") or {}).get("existing_frames_proven_intact")
        if not _lg_improves and _lg_intact is not True:
            _lg_block.append("absolute_not_improved")
        elif not _lg_improves:
            _abs_out["absolute_waived_stock_intact"] = True
            print("[loop][ab] ⚠ absolute_not_improved WAERE gefallen, wird aber ERLASSEN: der "
                  "Bestand ist ueber hard_frames_regressed=0 beweisbar unangetastet, der "
                  "gestiegene ANTEIL kommt allein von hinzugefuegten Frames (Verduennung).")
        # ===== LANDEREGEL #473(b) IM CODE (28.09.2026, Nutzerregel, Praezisierung #501) =====
        # Die Regel "harte Frames sinken ABSOLUT, nie nur als Anteil" stand bis heute nur im
        # Gedaechtnis; der Erlass oben (`absolute_waived_stock_intact`) liess einen additiven
        # Hebel durch, dessen Geschwister so hart sind wie ihre Eltern (pcmbid6k: Anteil
        # 57,0 -> 56,8 %, absolut +6754 harte Frames).  Gatend ist die absolute Zahl harter
        # Frames auf der Schnittmenge: sie darf nicht steigen.  Saubere Zusatzframes bleiben
        # erlaubt (Vollstaendigkeit), zusaetzliche harte nicht.  LOOP_LAND_ABS_HARD=0 schaltet
        # den Term ab (nur fuer Nachrechnungen alter Verdikte).
        if os.environ.get("LOOP_LAND_ABS_HARD", "1") == "1":
            _isec = _abs_out.get("intersection") or {}
            if _isec.get("off") and _isec.get("on"):
                _h_off = int(_isec["off"].get("n_hard_frames") or 0)
                _h_on = int(_isec["on"].get("n_hard_frames") or 0)
                _abs_out["hard_frames_abs"] = {"off": _h_off, "on": _h_on, "delta": _h_on - _h_off}
                if _h_on > _h_off:
                    _lg_block.append("hard_frames_abs_increased")
                    print(f"[loop][ab] ⛔ LANDEREGEL #473(b): harte Frames absolut {_h_off} -> {_h_on} "
                          f"(+{_h_on - _h_off}) auf der Schnittmenge -- kein Landen, auch wenn der "
                          f"Anteil faellt.")
            else:
                _lg_block.append("hard_frames_abs_unmeasured")
                print("[loop][ab] ⛔ LANDEREGEL #473(b): absolute harte Frames auf der Schnittmenge "
                      "NICHT gemessen -- unbekannt zaehlt nicht als bestanden.")
        # ===== HISTORISCHER BODEN (User 2026-08-04: "kein alter Commit darf besser sein") =====
        # WARUM ES DAS BRAUCHT: `never_worse_ok` und `landing_gate` vergleichen den Kandidaten
        # IMMER nur mit dem UNMITTELBAR vorigen Stand.  Eine Kette aus "nicht schlechter als
        # gestern" kann beliebig weit unter "besser als vor fuenf Wochen" fallen, ohne dass ein
        # einziges Tor anschlaegt -- genau so lebte die Regression aus f8141ce3 (04.07.) fuenf
        # Wochen lang unbemerkt, waehrend jede einzelne Landung dazwischen ihr Tor bestand.
        # Gefunden wurde sie erst, als jemand von Hand gegen einen ALTEN Stand verglich.
        #
        # Das Instrument dafuer kostet fast nichts: per_system_never_worse() braucht KEINEN
        # Neubau, nur zwei rows_*.json, und rechnet auf der SCHNITTMENGE -- also immun dagegen,
        # dass die beiden Laeufe unterschiedlich weit gekommen sind.
        #
        # LOOP_HISTORIC_REF=<label>  ->  das rows_<label>.json eines eingefrorenen Referenz-
        # standes (z.B. fx_lastgood = Commit 268f120a vom 01.07., der letzte 31-Flag-Stand).
        #
        # ⛔ EIN NICHT GEMESSENER TERM ZAEHLT NIE ALS BESTANDEN.  Ist keine Referenz gesetzt
        # oder ist der Vergleich nicht rechenbar (fehlende rows / leere Schnittmenge), dann ist
        # das Urteil UNGUELTIG, nicht "bestanden".  Das ist dieselbe Regel, an der das Tor am
        # 30.07. gescheitert ist, als eine stille Achse sich wie ein Regressionsbefund las.
        # MEHRERE Referenzen, komma-separiert -- "kein alter Commit darf besser sein" heisst
        # gegen JEDEN relevanten Stand, nicht gegen einen.  Ein Argument spricht dafuer, dass
        # der 01.07.-Stand viel abdeckt: f8141ce3 ist der EINZIGE subtraktive Commit der
        # Historie, alles andere ist additiv -- der 31-Flag-Stand hat also alles, was je
        # entfernt wurde.  Aber die additiven Landungen VOR dem 09.07. liefen durch ein Tor,
        # das capability_lost noch nicht kannte; dort kann Faehigkeit verloren sein, ohne dass
        # es je jemand sah.  Deshalb: eine LISTE, und ALLE muessen bestehen.
        _HIST_FORBID = _LG_HIST_FORBID_TERMS   # auf Modulebene, s. `lg_feuert` oben
        _hist_refs = [r.strip() for r in os.environ.get("LOOP_HISTORIC_REF", "").split(",")
                      if r.strip()]
        _hist_out = {"refs": _hist_refs, "per_ref": [], "measured": bool(_hist_refs)}
        if not _hist_refs:
            _hist_out["reason"] = "LOOP_HISTORIC_REF nicht gesetzt -- kein historischer Boden geprueft"
            _lg_block.append("historic_ref_not_set")
        for _r in _hist_refs:
            _nwh = per_system_never_worse(_r, on_lbl)
            if _nwh is None:
                # ── D2b (07.09.2026): "rows fehlen" und "Schnittmenge leer" sind NICHT
                #    dasselbe.  Der erste Fall heisst "die Referenz wurde nie gelesen" und
                #    muss hart sperren; der zweite heisst "die Referenz ist da und sieht
                #    diesen Lauf nicht" -- dieselbe Aussage wie `insufficient`, nur mit n=0.
                #    Gefunden an symmfoldadd6k (#378): jeder never-worse-Term 0,
                #    improves_absolute true, hard_frame_frac_delta -0,0013, und der einzige
                #    Sperrterm war ein 969er-Boden mit NULL gemeinsamen Systemen, waehrend
                #    der zweite Boden mit 118 bestand.  Vorregistrierung:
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
            # ===== DER BODEN MUSS GEGEN DEN KONTROLLARM GERECHNET WERDEN (23.08.2026) =========
            #
            # WAS FALSCH WAR.  Der historische Boden verglich AUSSCHLIESSLICH den ON-Arm gegen
            # die Referenz.  Alles, was der HEUTIGE CHAMPION gegenueber dem alten Stand verloren
            # hat, wurde damit dem SCHALTER angelastet -- obwohl der Kontrollarm es genauso
            # verliert.  Der Boden misst dann nicht die Wirkung der Aenderung, sondern die
            # Differenz zweier Zeitalter.
            #
            # GEMESSEN an `stereoff6k` (der beste Landekandidat, den wir haben):
            #     969 Referenzsysteme, davon 732 im Pool
            #     709 "ok" und 23 "timeout" -- IN BEIDEN ARMEN IDENTISCH
            #     Systeme, die NUR im ON-Arm kaputt sind: KEINES
            # Trotzdem meldete der Boden `build_lost = 22` und blockierte.  (Die Meldung war
            # schon arithmetisch verdaechtig: 22 Verluste bei `n_intersection = 5` -- die beiden
            # Zahlen werden ueber verschiedene Mengen gerechnet.)
            #
            # DIE REGEL: der Boden blockiert nur, was der SCHALTER kostet -- also nur, wenn der
            # ON-Arm gegenueber der Referenz SCHLECHTER dasteht als der OFF-Arm gegen dieselbe
            # Referenz.  Zerstoert die Aenderung wirklich etwas, das der Champion noch hatte,
            # ist ON echt schlechter als OFF und der Term blockiert weiter -- die Zusage bleibt
            # scharf, sie wird nur dem Richtigen zugerechnet.
            #
            # ⚠ FAIL-SAFE: ist der Kontrollarm nicht rechenbar, gilt das ALTE, absolute
            # Verhalten.  Ein fehlender Kontrollarm darf nie freisprechen -- dieselbe Regel wie
            # ueberall sonst in diesem Tor.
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
            # ===== EIN BODEN MIT WINZIGER SCHNITTMENGE IST BLIND, NICHT STRENG =========
            # (gemessen 27.08.2026, `harness/landetor_zensus.py` ueber 39 Boeden)
            #     n_intersection   min 2 · p25 18 · MEDIAN 40 · p75 166 · max 783
            #     unter 100 Systemen: 25 von 39 = 64,1 %
            # Der Kommentar 30 Zeilen weiter oben ahnte es schon ("22 Verluste bei
            # n_intersection = 5 -- die beiden Zahlen werden ueber verschiedene Mengen
            # gerechnet"); hier ist die Verteilung dazu.
            #
            # ⛔ DIES LOCKERT DAS TOR NICHT.  Ein Lauf, dessen Boden nicht urteilen kann,
            #    landet WEITER NICHT -- er blockiert nur unter dem EHRLICHEN Namen.  Statt
            #    `historic_capability_lost` (was behauptet, der Schalter habe etwas
            #    zerstoert) steht dann `historic_insufficient`, und das zeigt auf die
            #    Referenz statt auf die Aenderung.  Wer den falschen Namen liest,
            #    repariert den falschen Schalter -- dieselbe Lehre wie heute bei TMC001133.
            # ⚠ Die Schranke ist DIESELBE 100 wie bei der Reichweite (`min_required_
            #   affected`).  Eine zweite, andere Zahl waere eine zweite Konvention.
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
                # Der Kontrollarm gehoert MIT ins Verdikt: sonst ist von aussen nicht
                # nachpruefbar, warum ein Wert von 22 nicht blockiert hat.
                "control_arm": off_lbl, "control_note": _hist_ctrl_note,
                "control_values": ({k: _nwh_ctrl.get(k) for k in _HIST_FORBID}
                                   if _nwh_ctrl is not None else None),
                "capability_gained": _nwh.get("capability_gained"),
                "mean_delta": _nwh.get("mean_delta")})
            _lg_block += [f"historic_{k}[{_r}]" for k in _hb]
        # ── D2 (07.09.2026, Nutzerentscheidung): darf ein Boden SPERREN, der nicht
        #    urteilen KANN?  Vorgabe AUS, Vorregistrierung in
        #    agent_workspace/VORREGISTRIERUNG_2026_09_07_D2_UNBELEGBARER_BODEN.md.
        #    Anlass: pairgate70 (#375) hatte GENAU EINEN Sperrterm --
        #    `historic_insufficient[HIST1KV2]` mit n_intersection 66 statt 100, waehrend
        #    der zweite Boden mit 968 Systemen und allen Termen 0 bestand und der
        #    Kandidat auf den 66 sichtbaren Systemen ZAHL FUER ZAHL dem Kontrollarm glich.
        _erlass = lg_boden_erlass(_hist_out["per_ref"],
                                  int(os.environ.get("LOOP_HISTORIC_MIN_N", "100")))
        if _erlass:
            _weg = ({f"historic_insufficient[{_r2}]" for _r2 in _erlass}
                    | {f"historic_unmeasurable[{_r2}]" for _r2 in _erlass})
            _lg_block = [t for t in _lg_block if t not in _weg]
            _hist_out["erlassen_insufficient"] = sorted(_erlass)
            print("[loop][ab] BODEN-ERLASS (LOOP_GATE_INSUFFICIENT_FLOOR_OK=1): "
                  f"{sorted(_erlass)} urteilt ueber zu wenige Systeme und sperrt nicht "
                  "mehr -- ein anderer, ausreichend grosser Boden traegt das Urteil.")
        for _e in _hist_out["per_ref"]:
            print(f"[loop][ab] HISTORISCHER BODEN [{_e['ref']}]: gemessen={_e['measured']} "
                  + (f"n={_e.get('n_intersection')} werte={_e.get('values')}"
                     if _e["measured"] else f"({_e.get('reason')})"))
        if not _hist_refs:
            print("[loop][ab] HISTORISCHER BODEN: KEINE Referenz gesetzt -> Urteil UNGUELTIG, "
                  "nicht bestanden.  LOOP_HISTORIC_REF=HIST_268f120a[,weitere] setzen.")
        # ===== STICHPROBENUNTERGRENZE (User 2026-08-09) =====
        #   "unter einem 5000er A/B darf nicht gelandet werden, also zum Schluss fuer das
        #    Landen immer ein 5000er A/B"
        #   "die 5000er muss fest in die Loop, im Memory vergisst du es irgendwann"
        #
        # WARUM DIE REGEL EXISTIERT: am 08.08. ist TPR6+TPR6_EARLY_TM auf n=17 gelandet,
        # gemessen auf einem 69er-Pool, der genau auf die Zielbedingung des Hebels angereichert
        # war.  Der MECHANISMUS war universell (elementbasiert, kein Refcode), die EVIDENZ war
        # es nicht -- "fast SMILES-spezifisch", so der User, und er hat recht: ein
        # angereicherter Kleinpool kann per Konstruktion nur zeigen, dass der Hebel dort hilft,
        # wo er feuert.  Er kann NICHT zeigen, dass er dem Rest der Welt nichts tut -- und
        # genau diese zweite Haelfte IST die never-worse-Zusage.  Die Nachpruefung auf einem
        # unabhaengigen Pool meldete REACH 0/40: weder Bestaetigung noch Widerlegung.
        #
        # WARUM SIE HIER STEHT UND NICHT IM GEDAECHTNIS: stehende Repo-Regel
        # (feedback_enforce_in_code_not_memory, 13.07.).  Eine Disziplin, die nur ein Mensch
        # oder ein Agent erinnern muss, faellt beim ersten langen Lauf aus -- dieselbe
        # Fehlerklasse wie ein Tor, das an einer stillen Achse haengt.
        #
        # GEMESSEN WIRD, WAS DER LAUF TATSAECHLICH VERGLICHEN HAT: Systeme, von denen
        # mindestens ein Arm ein Manifold hat.  Nicht die Zeilenzahl der Pooldatei -- ein
        # 5000er Pool, von dem 800 bauen, ist Evidenz ueber 800 Systeme.  BEIDE Zahlen stehen
        # im Urteil, damit der Unterschied nie wieder unter den Tisch faellt.
        #
        # ⚠ BYTE-IDENTISCHE ZAEHLEN MIT.  "Der Hebel aendert hier nichts" ist die staerkste
        # never-worse-Aussage, die es gibt, und sie ist der eigentliche Zweck des grossen
        # Pools.  Der Nenner ist der VERGLEICH, nicht `affected` -- sonst waere die Regel eine
        # Praemie auf Hebel mit grosser Reichweite statt auf breite Evidenz.
        #
        # ⚠ DIES MACHT DAS TOR NICHT UNERFUELLBAR, es macht es TEURER: 1000 Systeme = 140
        # CPU-h gemessen, 5000 also rund 2 h Wandzeit bei 340 parallelen Bauten.  Kleine Pools
        # bleiben fuer Diagnose, Reichweitensonden und Kalibrierkurven erlaubt -- ihr Urteil
        # sagt dann ehrlich `ok=False, sample_below_5000`, statt sich wie eine Landeerlaubnis
        # zu lesen.  LOOP_MIN_LANDING_SAMPLE senkt die Schranke NUR fuer Selbsttests; jede
        # Absenkung steht als Zahl im Urteil und der commit-msg-Hook liest sie dort.
        _LG_MIN_SAMPLE = int(os.environ.get("LOOP_MIN_LANDING_SAMPLE", "5000"))
        _n_compared = len(set(ho) | set(hn))
        try:
            _n_pool = sum(1 for _l in open(a.pool) if _l.strip())
        except OSError:
            _n_pool = 0
        # ===== ZWEITE SCHRANKE: DIE EVIDENZ, NICHT NUR DER VERGLEICH (User 12.08.) =====
        # Der Kommentar oben bleibt richtig: byte-identisch IST never-worse-Evidenz, und der
        # Nenner des VERGLEICHS ist deshalb weiter `_n_compared`.  Aber er deckt eine zweite
        # Frage nicht ab, und die ist am 12.08. an `fastArmPerm` aufgeflogen:
        #   sample.n_compared = 5000  ->  "landefaehige Breite"      waehrend  affected = 236.
        # 4764 byte-identische Systeme trugen die Aussage; entschieden wurde ueber 236.  Ein
        # Hebel mit 4,7 % Reichweite bestand damit den Breitentest.  Das ist kein falscher
        # Nenner, es ist ein FEHLENDER zweiter -- die Regel mass den POOL und las sich wie
        # eine Aussage ueber die EVIDENZ.
        #
        # ⛔ NICHT den Nenner tauschen.  `affected >= 5000` waere unerfuellbar: TPR6 hatte 161,
        # fastArmPerm 236, unionclean 165.  Das Repo hatte schon zwei strukturell nie
        # aufgehende Tore (never_worse_ok, roundtrip) und sie kosteten Wochen.  Also BEIDE
        # Schranken, beide Zahlen im Urteil, jede mit eigenem Namen im Blocker.
        #
        # UNCAL: 100 ist ein VORSCHLAG, keine Messung.  Wirkung an den vorhandenen Verdikten:
        #   admit  TPR6 161 · fastArmPerm 236 · unionclean 165
        #   deny   tpr6final 17  <- genau der Kandidat, der als einziger je alle Verbotsterme
        #                            genommen hat; er ruht auf 17 Systemen.
        # Der Nutzer setzt die echte Zahl; LOOP_MIN_LANDING_AFFECTED uebersteuert sie, und
        # jede Absenkung steht als Zahl im Urteil.
        _LG_MIN_AFFECTED = int(os.environ.get("LOOP_MIN_LANDING_AFFECTED", "100"))
        _n_affected = len(affected)
        # ===== DIE SCHRANKE LAS DIE FALSCHE ZAHL (26.08.2026, GEMESSEN) ==============
        # `affected` ist die BYTE-Partition: changed | only_off | only_on.  Ein System in
        # `only_off` existiert im ON-Arm gar nicht -- es hat keine Zeile in rows_<on>.json
        # und taucht in KEINEM Term des never-worse-Urteils auf.  Geurteilt wird ueber
        # `never_worse.n_intersection` = die Systeme, von denen BEIDE Arme ein Manifold
        # haben; nur dort kann ein Verlust ueberhaupt gemessen werden.
        #
        # Die Luecke ist keine Rundung.  Gemessen an den vorhandenen Verdikten:
        #     dplane6k      affected 318   geurteilt 190   ->  40,3 % Ueberschaetzung
        #     mirrortail6k  affected 1632  geurteilt 1462  ->  10,4 %
        #     hplace6k      affected  390  geurteilt  355  ->   9,0 %
        #     atrop10k      affected  255  geurteilt  232  ->   9,0 %
        #     ligdof6k      affected  464  geurteilt  428  ->   7,8 %
        #     (Spanne ueber alle 14 Verdikte mit affected >= 100: 0 bis 40,3 %.)
        # Bei dplane6k existieren 118 der 318 im ON-Arm nicht -- die Schranke las sie als
        # Evidenz, obwohl ueber sie kein einziger Term entschieden hat.
        #
        # ⚠ VERSCHAERFUNG, und zwar gewollt: die Schranke haengt ab jetzt an der Zahl, die
        #   das Urteil auch wirklich getragen hat.  BEIDE Zahlen bleiben im Verdikt stehen
        #   (`n_affected` UND `n_intersection`), es verschwindet kein Nenner -- die Differenz
        #   steht zusaetzlich als `n_affected_unjudged`, damit sie nie wieder unsichtbar ist.
        # ⛔ `n_compared >= 5000` bleibt Zeichen fuer Zeichen unveraendert.  Der misst die
        #   BREITE des Vergleichs (byte-identisch ist echte never-worse-Evidenz) und soll das.
        # Wirkung auf den Bestand: bei der Vorgabe 100 kippt KEIN gespeichertes Verdikt --
        # das kleinste `n_intersection` unter den bestandenen ist 135 (bbrefix).  Die Regel
        # beisst erst bei einer hoeheren Latte, und dann an der richtigen Zahl.
        _n_judged = int((nw or {}).get("n_intersection") or 0)
        _lg_sample = {"n_compared": _n_compared, "n_pool": _n_pool,
                      "n_affected": _n_affected,
                      # DIE GEURTEILTE EVIDENZ -- der Schrankenterm.  Stand bis 26.08. nur
                      # im never_worse-Block und war nirgends eine Bedingung.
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
            print(f"[loop][ab] EVIDENZ: {_n_affected} Systeme wurden vom Hebel veraendert, "
                  f"aber nur {_n_judged} davon konnten GEURTEILT werden "
                  f"(< {_LG_MIN_AFFECTED}); {_n_affected - _n_judged} haben in einem der "
                  f"beiden Arme gar kein Manifold und tragen keinen Term.  Die uebrigen "
                  f"{_n_compared - _n_affected} sind byte-identisch -- sie belegen "
                  f"never-worse, aber sie entscheiden nichts.  KEINE LANDUNG.")
        if not _lg_sample["compared_ok"]:
            _lg_block.append(f"sample_below_{_LG_MIN_SAMPLE}[n={_n_compared}]")
            print(f"[loop][ab] STICHPROBE: {_n_compared} verglichene Systeme "
                  f"(Pool {_n_pool}) < {_LG_MIN_SAMPLE} -> KEINE LANDUNG. "
                  f"Diagnose ja, Landung nein (User-Regel 09.08.).")
            # ⚠ EIN POOL VON GENAU 5000 REICHT NICHT, und das ist keine Haerte des Tors,
            # sondern Arithmetik: rund 3 % jedes Pools bauen in KEINEM Arm (harte Fehler,
            # Zeitlimit).  Gemessen am 10.08. auf pool_full_5000 mit dem korrigierten
            # Zeitlimit: 4850 von 5000 verglichen -- 150 zu wenig, und daran aendert kein
            # weiterer Lauf etwas.  Wer die Regel auf einem 5000er-Pool erfuellen will,
            # baut ein Tor, das strukturell nie aufgeht; dieses Repo hatte davon schon zwei
            # (never_worse_ok, roundtrip) und sie kosteten Wochen.
            # Die Absicht der Regel ist BREITE DER EVIDENZ, nicht die Zahl 5000 -- also
            # groesserer Pool, nicht weichere Schranke.
            if _n_pool and _n_compared >= 0.9 * _n_pool:
                print(f"[loop][ab]    ⚠ {_n_compared} von {_n_pool} ist bereits "
                      f"{100.0*_n_compared/_n_pool:.0f} % des Pools -- der Pool ist zu klein, "
                      f"nicht der Lauf schlecht.  pool_full_10000 nehmen "
                      f"(User-Entscheidung 10.08.).")
        else:
            # BEIDE Zahlen, immer.  "landefaehige Breite" darf nie wieder auf einem Vergleich
            # stehen, dessen Entscheidung an einem Bruchteil davon haengt.
            print(f"[loop][ab] STICHPROBE: {_n_compared} verglichene Systeme "
                  f"(Pool {_n_pool}) >= {_LG_MIN_SAMPLE}, davon {_n_affected} vom Hebel "
                  f"VERAENDERT ({100.0*_n_affected/_n_compared:.1f} %), davon "
                  f"{_n_judged} GEURTEILT (Schnittmenge beider Arme; "
                  f"{_n_affected - _n_judged} nur in einem Arm gebaut) -> "
                  + ("landefaehige Breite."
                     if _lg_sample["affected_ok"]
                     else f"Vergleich breit, EVIDENZ zu duenn (< {_LG_MIN_AFFECTED})."))
        _verdict_landing = {
            "sample": _lg_sample,
            # ===== DIE ZEILE, DIE DEN ERLASS VOM 11.08. WIRKUNGSLOS MACHTE (Fix 2026-08-12) =====
            # Der Erlass bei :3539-3545 ("GEZAEHMT") setzt nur ein Report-Flag
            # (_abs_out["absolute_waived_stock_intact"]) und verhindert EINEN Eintrag in
            # _lg_block -- einen Eintrag, der hier ohnehin herausgefiltert wird
            # (k != "absolute_not_improved").  An _lg_improves fasst er nicht an.  Ergebnis:
            # exakte Neutralitaet mit beweisbar unangetastetem Bestand fiel weiter durch.
            # git blame: diese Zeile stammt vom 04.08., der Erlass vom 11.08. -- die
            # Entscheidungszeile wurde nie angefasst.  Gemessen: landing_gate.ok == false in
            # 44 von 44 Verdikten, das Tor hat noch nie geoeffnet.
            #
            # NICHT GAMEBAR: _lg_intact ist added.existing_frames_proven_intact, das haengt an
            # hard_frames_regressed == 0 auf der SCHNITTMENGE der bestehenden Frames.  Wer
            # loescht, erfuellt es nicht -- dann ist ΔF < 0 und die Verlustterme in
            # _LG_FORBID_LOSS (build_lost, capability_lost, poly_lost, ...) greifen, plus der
            # historische Boden pro System.  Der Erlass deckt genau EINEN Fall ab: der Bestand
            # ist beweisbar unangetastet und der gestiegene ANTEIL kommt allein aus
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
            # 2026-08-04: WERTE mitschreiben, nicht nur Namen.  Ein Tor, das an einem Term
            # haengt, der gar nicht gemessen wurde oder strukturell nie null wird, liest
            # sich sonst wie ein echter Regressionsbefund (Fehler vom 30.07.).
            "blocked_by_values": {k: nw.get(k) for k in _lg_block if k in nw},
            # ===== JEDER VERLUST WIRD AUTOMATISCH AUFGEMACHT (24.08.2026, User) =========
            # Bisher stand im Verdikt eine ZAHL, und wer wissen wollte, ob sie echt ist,
            # musste von Hand nachsehen.  Gestern habe ich das fuer `stereoff6k` getan:
            # von vier Blockern waren DREI Instrument (alle vier `build_lost` waren
            # Zeitlimits, alle vier `pyramid_frame_regressed` hatten byte-identische
            # Originale, der historische Boden mass die Zeitlimits des Champions).
            # Eine Zahl, die man aufmachen muss, um sie zu glauben, gehoert aufgemacht --
            # und zwar VOM WERKZEUG, nicht von der Geduld des Lesenden.
            #
            # Drei Fragen je Refcode, alle aus schon vorhandenen Feldern, keine neue
            # Messung und kein zweiter Nenner:
            #   status    Baustatus in BEIDEN Armen -- "timeout/timeout" heisst
            #             Maschinenbudget, "ok/timeout" heisst der Schalter macht es
            #             langsamer, "ok/fail" heisst echter Schaden.
            #   frames    ist die Framezahl GEWACHSEN?  Dann kann ein Maximum durch
            #             ANHAENGEN gestiegen sein, ohne ein bestehendes Frame anzufassen.
            #   frame0    hat sich `frame0_rmsd` bewegt?  Wenn NEIN, ist der Originalbau
            #             unangetastet und der Verlust sitzt auf einem neuen Frame.
            # Das ersetzt keine Nachschau -- es sagt dem Lesenden, WO sie anzufangen hat.
            "blocked_by_diagnose": {k: v for k, v in (nw.get("loss_diagnose") or {}).items()
                                    if k in _lg_block},
            "forbid_terms_checked": (len(_LG_FORBID) + len(_LG_FORBID_LOSS) + 1
                                     - len(_lg_unmeasured)),
        }
        print(f"[loop][ab] LANDUNGSTOR: ok={_verdict_landing['ok']}  "
              f"hard_frame_frac_delta={_verdict_landing['hard_frame_frac_delta']}  "
              f"({_verdict_landing['forbid_terms_checked']} Verbotsterme geprueft"
              + (f", {len(_lg_unmeasured)} NICHT MESSBAR: {', '.join(_lg_unmeasured)}"
                 if _lg_unmeasured else "")
              + ")  blockiert von: "
              + (", ".join(f"{k}={nw.get(k)}" if k in nw else k for k in _lg_block)
                 if _lg_block else "-"))
        if _lg_intact is True and not _lg_improves:
            print("[loop][ab]    ⚠ ok trotz absolute_not_improved: der Bestand ist ueber "
                  "hard_frames_regressed=0 beweisbar unangetastet (stock_proven_intact).")
        _verdict = {"mode": "ab", "pool": _pool_spec, "affected": len(affected), "byte_identical": len(identical),
                    # Die Determinismus-Messung am Blocker gehoert INS Verdikt, mit beiden
                    # Sperrmengen (vorher/nachher) -- sonst liest sich ein Schaltvorgang wie
                    # ein Effekt.  None heisst: nicht gemessen, nicht "alles deterministisch".
                    "det_am_blocker": _det_blk,
                    "changed": len(changed), "only_off": only_off[:20], "only_on": only_on[:20],
                    "affected_refs": affected[:60], "never_worse_ok": nw["never_worse_ok"], "never_worse": nw,
                    "absolute_on_affected": _abs_out, "landing_gate": _verdict_landing,
                    "s8": _reach_receipt(_pool_spec, [off_lbl, on_lbl], len(affected),
                                         loop_per_timeout())}
        # ── DER CHUNKVERLUST GEHOERT INS VERDIKT (01.09.2026, gemessen) ─────────────
        # `torsff6k` verlor im ON-Arm `chunk2` (36 000 s Zeitgrenze, 188 Systeme).
        # `chunkstat_*.json` haelt das fest und `--compare` VERWEIGERT darauf -- der
        # Verdikt-Schreiber hier kannte die Sperre aber nicht und legte eine Datei mit
        # `n_compared=5736` ab.  Wer sie spaeter liest, sieht ein landegrosses Ergebnis
        # und NICHT, dass ein Arm 188 Systeme weniger hat.
        # ⚠ Ein Loch, das genau in die Richtung faellt, in die man sich gern irrt: die
        #   Zahl sieht besser aus als die Messung ist.  Deshalb steht sie jetzt IM
        #   Verdikt, nicht nur in einer Nebendatei, und `armgleich` sagt es in einem Wort.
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
            print("[loop][ab] ⛔ VERDIKT TRAEGT EINEN CHUNKVERLUST: %s -- armgleich=False, "
                  "die Zahlen unten sind NICHT landereif." % _cs)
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
    # CCDC-Mogul is DEACTIVATED by project decision (User 2026-07-13/14: "kein Mogul, die Batterie ist der
    # Realismus-Floor").  Its realism role is now carried by the eye BATTERY (broken_regressed +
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
