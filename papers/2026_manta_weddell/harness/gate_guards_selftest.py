#!/usr/bin/env python
"""SELF-TEST OF THREE GATE GUARDS -- each with the switch OFF, each with a CROSS-CHECK.

    A guard one has only seen PASS THROUGH is not tested.
    It must also BLOCK -- and exactly where it must not intervene.
    (Attitude adopted from `gate_selftest.py`, which enforces the same rule for the old
    floors.  This file complements it, it does not replace it.)

WHAT IS TESTED
  1  LOOP_PROBE_GATE_REPORT        the blocking-term reader on the reach probe
  2  LOOP_EYEMM_IGNORE_PARALLELISM `eye_mismatch` not on a worker count
  3  LOOP_GATE_GOODREG_DENOM_GUARD guard for the wandering isomer denominator

FOR EACH GUARD THREE SITUATIONS, and the third is the real test:
  * switch OFF  -> behaviour unchanged
  * switch ON   -> intervenes in the intended case
  * switch ON   -> does NOT intervene in the case it must not cover

⚠️ THE REAL FUNCTION FROM loop.py IS CALLED, never a replica -- a replica gate tests
   itself.  For that, real rows-/stamp files are created under ONE throwaway prefix
   and removed afterwards; existing results are NEVER touched.

⚠️ NO EYE RUN.  For guard 1 `eye_validate` is replaced by a dummy for the duration of
   the case (the lines are already there then).  What is tested is the READER, not the
   eye -- and that is exactly the question here.

Usage:  python harness/gate_guards_selftest.py
           return 0 = all cases passed, 1 = at least one guard is a hole.
"""
import io
import json
import os
import sys
from contextlib import redirect_stdout
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import loop as L  # noqa: E402

R = L.RESULTS
PFX = "_torwachen_"
BASE, CAND = PFX + "base", PFX + "cand"

ERGEBNIS = []          # (name, passed, why_not)


# ────────────────────────────────────────────────────────────────────────────────
#  Tooling
# ────────────────────────────────────────────────────────────────────────────────
def _wegwerf_loeschen():
    """Every case starts at zero.  A surviving state from the previous case reads like
    a fresh measurement -- exactly the disease this suite was built against, inside the
    suite itself (the same lesson stands in `gate_selftest._purge`)."""
    for f in R.glob("*%s*" % PFX):
        try:
            f.unlink()
        except Exception:
            pass


def _schreibe(label, rows, eyever="AAA", schalter=None, chunks_failed=0, systems_lost=0,
              chunkzahlen=True):
    (R / ("rows_%s.json" % label)).write_text(json.dumps(rows))
    stempel = {"eye_version": eyever}
    if schalter is not None:
        stempel["eye_switches"] = schalter
    if chunkzahlen:
        stempel["eye_chunks"] = 12
        stempel["eye_chunks_failed"] = chunks_failed
        stempel["eye_systems_lost"] = systems_lost
    (R / ("eyever_%s.json" % label)).write_text(json.dumps(stempel))


def _augenzeile(rc, gate=1.0, topo=True, missing=None, theory=None, bvr=None):
    """The smallest row that `per_system_never_worse` can judge at all.

    ⚠ `manifold_gate` MUST be set -- judgeable is exactly what this field carries.
      (The first version of `chunk_loss_gate_selftest.py` failed exactly there.)
    ⚠ `best_valid_rmsd` is equal in BOTH arms, so that `_frame_switched` is false:
      otherwise, with the FRAME guard switched on, its branch (A) excused the case and the
      test would never see the denominator guard.  Here the frame guard is off anyway."""
    r = {"refcode": rc, "manifold_gate": gate, "topo_correct_frame": topo,
         "n_frames": 3, "n_isomers_built": 1,
         "best_valid_rmsd": (1.0 if bvr is None else bvr)}
    if missing is not None:
        r["n_isomers_missing"] = missing
    if theory is not None:
        r["n_isomers_theory"] = theory
    return r


def _mit_env(**kv):
    """Sets/removes environment variables and returns the previous state."""
    alt = {}
    for k, v in kv.items():
        alt[k] = os.environ.get(k)
        if v is None:
            os.environ.pop(k, None)
        else:
            os.environ[k] = v
    return alt


def _zurueck(alt):
    for k, v in alt.items():
        if v is None:
            os.environ.pop(k, None)
        else:
            os.environ[k] = v


def pruefe(name, bedingung, warum=""):
    ERGEBNIS.append((name, bool(bedingung), "" if bedingung else warum))


def _nw(base_rows, cand_rows, *, base_stempel=None, cand_stempel=None, env=None):
    """Create an arm pair and compute the REAL never-worse on it."""
    _wegwerf_loeschen()
    _schreibe(BASE, base_rows, **(base_stempel or {}))
    _schreibe(CAND, cand_rows, **(cand_stempel or {}))
    alt = _mit_env(**(env or {}))
    try:
        with redirect_stdout(io.StringIO()):
            return L.per_system_never_worse(BASE, CAND)
    finally:
        _zurueck(alt)


def _augenstand(nw):
    return (nw and nw.get("eye_mismatch"), nw and nw.get("eyemm_ignored_keys"))


# ════════════════════════════════════════════════════════════════════════════════
#  GUARD 1 -- the blocking-term reader on the reach probe
# ════════════════════════════════════════════════════════════════════════════════
def _kaputtes_auge(archive, label):
    raise RuntimeError("eye run deliberately broken")


def wache1():
    import inspect

    # ---- 1  SWITCH OFF: the WIRING -- the call hangs on the switch -------
    # Deliberately a STRUCTURE test, and it is named as such: the call site sits in
    # `main()` behind the probe and is unreachable without a real build.  What is
    # checked is that there is EXACTLY ONE call site and its `if` is the switch -- what
    # the reader then prints, the cases check afterwards.
    zeilen = inspect.getsource(L.main).splitlines()
    idx = [i for i, ln in enumerate(zeilen) if "_probe_gate_report(" in ln]
    davor = "\n".join(zeilen[max(0, idx[0] - 6):idx[0]]) if idx else ""
    pruefe("W1 Vorgabe AUS: genau EINE Aufrufstelle, und sie haengt an LOOP_PROBE_GATE_REPORT",
           len(idx) == 1
           and 'os.environ.get("LOOP_PROBE_GATE_REPORT", "0") == "1"' in davor,
           "Aufrufe=%d davor=%r" % (len(idx), davor[-160:]))
    pruefe("W1 Vorgabe AUS: der Schalter steht per Vorgabe auf 0",
           os.environ.get("LOOP_PROBE_GATE_REPORT", "0") != "1",
           "LOOP_PROBE_GATE_REPORT=%s" % os.environ.get("LOOP_PROBE_GATE_REPORT"))

    # ---- 2  THE READABLE TERM SET (measured 02.09., not chosen) -----------
    # Precision 274/274 = 100 %, hit rate 3/264 = 1.1 % -- but ONLY for the
    # ABSOLUTE terms.  The seven net axes tip on 24 systems into the wrong
    # direction (unioniso10k: full 3 <= 204 does not block, on the probe 1 <= 0 blocks),
    # `build_lost`/`battery_blind` hang on the time limit.
    terme = set(L._probe_absolute_terme())
    alle = set(L._LG_FORBID_TERMS) | set(L._LG_FORBID_LOSS_TERMS)
    pruefe("W1 Termmenge: aus DERSELBEN Quelle wie das Tor abgeleitet (echte Teilmenge)",
           terme < alle and len(terme) > 0,
           "terme=%d alle=%d" % (len(terme), len(alle)))
    pruefe("W1 GEGENPROBE: KEINE der sieben Netto-Achsen wird abgelesen",
           not (terme & set(L._LG_NETTO_TERMS)),
           "faelschlich drin: %s" % sorted(terme & set(L._LG_NETTO_TERMS)))
    pruefe("W1 GEGENPROBE: build_lost und battery_blind werden NICHT abgelesen",
           not (terme & set(L._PROBE_LAST_TERME)),
           "faelschlich drin: %s" % sorted(terme & set(L._PROBE_LAST_TERME)))
    pruefe("W1 Termmenge: die tragenden absoluten Terme sind DRIN",
           {"n_good_regressions", "isomers_lost", "poly_type_lost",
            "tier2_regressed", "broken_regressed"} <= terme,
           "fehlen: %s" % sorted({"n_good_regressions", "isomers_lost", "poly_type_lost",
                                  "tier2_regressed", "broken_regressed"} - terme))

    # ---- dummy for the eye: the lines are already there, NOTHING is measured
    _echt = L.eye_validate
    L.eye_validate = lambda archive, label: {}

    def _ableser(base_rows, cand_rows):
        _wegwerf_loeschen()
        _schreibe("probe_" + BASE, base_rows)
        _schreibe("probe_" + CAND, cand_rows)
        puffer = io.StringIO()
        with redirect_stdout(puffer):
            L._probe_gate_report(BASE, CAND, R / "nichts_off", R / "nichts_on", 24)
        return puffer.getvalue()

    try:
        # ---- 3  SWITCH ON: a firing ABSOLUTE term is NAMED ----------
        # System A: valid baseline, the gate rises hard (1.0 -> 40.0) -> that is
        # `n_good_regressions`, an absolute term.
        # System B simultaneously loses its valid frame -> `capability_lost`,
        # a NET axis.  It must NOT appear in the report -- exactly the case where a
        # naive reader would have settled `unioniso10k`.
        txt = _ableser([_augenzeile("A"), _augenzeile("B")],
                       [_augenzeile("A", gate=40.0), _augenzeile("B", topo=False)])
        pruefe("W1 AN: ein feuernder absoluter Sperrterm wird namentlich gemeldet",
               "n_good_regressions" in txt and "Sperrterm(e) feuern" in txt,
               "Ausgabe=%r" % txt[-500:])
        pruefe("W1 GEGENPROBE: capability_lost feuert, wird aber NICHT als Befund gemeldet",
               "⛔" in txt and "capability_lost = " not in txt,
               "Ausgabe=%r" % txt[-500:])
        pruefe("W1 AN: die Richtung steht in der GEDRUCKTEN Zeile (Alarm=Beweis)",
               "EIN GEMELDETER TERM IST EIN BEWEIS, EIN SCHWEIGEN IST KEINER" in txt,
               "Ausgabe=%r" % txt[-500:])
        pruefe("W1 AN: die ausgelassenen Klassen werden benannt, nicht verschwiegen",
               "BEWUSST NICHT ABGELESEN" in txt and "build_lost" in txt,
               "Ausgabe=%r" % txt[-500:])

        # ---- 4  CROSS-CHECK: an empty list is NO acquittal ----------------
        # The case the reader must not cover: from "no term fires" must
        # never "landable" arise -- the hit rate is 1.1 %.
        txt = _ableser([_augenzeile("A"), _augenzeile("B")],
                       [_augenzeile("A"), _augenzeile("B")])
        pruefe("W1 GEGENPROBE: kein Term feuert -> KEIN Freispruch, die Einordnung steht da",
               "kein abgelesener Sperrterm feuert" in txt
               and "EIN SCHWEIGEN IST KEINER" in txt
               and "1,1 %" in txt
               and "Sperrterm(e) feuern" not in txt,
               "Ausgabe=%r" % txt[-500:])
        pruefe("W1 GEGENPROBE: der Ableser faellt nie ein Verdikt (kein never_worse_ok)",
               "never_worse_ok" not in txt, "Ausgabe=%r" % txt[-500:])

        # ---- 5  CROSS-CHECK: PURELY ADDITIVE -- a broken reader stops nothing ---
        L.eye_validate = _kaputtes_auge
        puffer = io.StringIO()
        with redirect_stdout(puffer):
            L._probe_gate_report(BASE, CAND, R / "nichts_off", R / "nichts_on", 24)
        txt = puffer.getvalue()
        pruefe("W1 GEGENPROBE: ein Fehler im Ableser wird gefangen, der Lauf geht weiter",
               "nicht moeglich" in txt, "Ausgabe=%r" % txt[-500:])
    finally:
        L.eye_validate = _echt

    # ---- 6  CROSS-CHECK: the landing gate reads the SAME source -------------------
    # A probe with a copy of the term list drifts away from the gate; exactly against
    # that, the reach probe was built once already at the landing thresholds.
    msrc = inspect.getsource(L.main)
    pruefe("W1 GEGENPROBE: das Landungstor liest die Namen von der Modulebene",
           "_LG_FORBID = _LG_FORBID_TERMS" in msrc
           and "_LG_FORBID_LOSS = _LG_FORBID_LOSS_TERMS" in msrc
           and "_LG_NETTO = _LG_NETTO_TERMS" in msrc,
           "das Tor fuehrt eine eigene Liste")


# ════════════════════════════════════════════════════════════════════════════════
#  GUARD 2 -- eye_mismatch shall not fire on a worker count
# ════════════════════════════════════════════════════════════════════════════════
#  The MEASURED cause, character for character from results/eyever_RVPOLY_{off,on}.json:
#  identical eye version 869a1aa2fa625cd6, ten identical eye switches, and the
#  ONLY difference is `"EYE_PARALLEL": "16"` in the OFF arm.
SCHALTER_GLEICH = {
    "DELFIN_EYE_COVALENT_BONDS": "1", "DELFIN_EYE_ISOMER_VALID_FRAME": "1",
    "DELFIN_EYE_LONE_PAIR": "1", "DELFIN_EYE_NH_STEREO": "1",
    "DELFIN_EYE_ON_LOCAL_GEOM": "1", "DELFIN_EYE_STEREO_G15": "1",
    "DELFIN_EYE_THEORY_FOLD": "0", "DELFIN_EYE_UNIVERSAL_LOCAL_GEOM": "1",
    "EYE_POLYA_ALL_POLYHEDRA": "0", "EYE_TIMEOUT_FACTOR": "2.5",
}
MIT_PARALLEL = dict(SCHALTER_GLEICH, EYE_PARALLEL="16")

ZEILEN = [_augenzeile("A"), _augenzeile("B")]


def wache2():
    aus = {"LOOP_EYEMM_IGNORE_PARALLELISM": None}
    an = {"LOOP_EYEMM_IGNORE_PARALLELISM": "1"}

    def lauf(sb, sc, env, base_extra=None, cand_extra=None):
        return _nw(ZEILEN, ZEILEN,
                   base_stempel=dict({"schalter": sb}, **(base_extra or {})),
                   cand_stempel=dict({"schalter": sc}, **(cand_extra or {})),
                   env=env)

    # ---- 1  SWITCH OFF: the binding case blocks unchanged -----------------------
    nw = lauf(MIT_PARALLEL, SCHALTER_GLEICH, aus)
    pruefe("W2 Vorgabe AUS: nur EYE_PARALLEL verschieden -> eye_mismatch bleibt WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 2  SWITCH ON: the binding case is bypassed --------------------------
    nw = lauf(MIT_PARALLEL, SCHALTER_GLEICH, an)
    pruefe("W2 AN: nur EYE_PARALLEL verschieden, beide Stempel 0 tote Chunks -> kein Mismatch",
           nw and nw["eye_mismatch"] is False
           and nw.get("eyemm_ignored_keys") == ["EYE_PARALLEL"],
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 3  CROSS-CHECK: EYE_TIMEOUT_FACTOR is a VERDICT difference -------------
    # It decides WHICH systems finish.  Exactly the case the guard
    # must not cover.
    nw = lauf(dict(SCHALTER_GLEICH, EYE_TIMEOUT_FACTOR="2.5"),
              dict(SCHALTER_GLEICH, EYE_TIMEOUT_FACTOR="3.0"), an)
    pruefe("W2 GEGENPROBE: EYE_TIMEOUT_FACTOR verschieden -> eye_mismatch bleibt WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 4  CROSS-CHECK: EYE_CHUNK_REF_MB (chunk geometry) -----------------------
    nw = lauf(SCHALTER_GLEICH, dict(SCHALTER_GLEICH, EYE_CHUNK_REF_MB="8"), an)
    pruefe("W2 GEGENPROBE: EYE_CHUNK_REF_MB verschieden -> eye_mismatch bleibt WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 5  CROSS-CHECK: EYE_PIN_THREADS (number determination, no speed) --------
    nw = lauf(SCHALTER_GLEICH, dict(SCHALTER_GLEICH, EYE_PIN_THREADS="0"), an)
    pruefe("W2 GEGENPROBE: EYE_PIN_THREADS verschieden -> eye_mismatch bleibt WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 6  CROSS-CHECK: one eye switch ALSO DIFFERENT suffices to block ------------
    nw = lauf(MIT_PARALLEL, dict(SCHALTER_GLEICH, DELFIN_EYE_DONOR_CUT_COVALENT="1"), an)
    pruefe("W2 GEGENPROBE: EYE_PARALLEL UND ein Augenschalter verschieden -> WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 7  CROSS-CHECK: a DEAD CHUNK forbids skipping it ----------------
    # Exactly the aftermath EYE_PARALLEL CAN have: different chunk geometry, a chunk
    # dies, rows are missing.  When it is reported, it is not ignored.
    nw = lauf(MIT_PARALLEL, SCHALTER_GLEICH, an,
              cand_extra={"chunks_failed": 1, "systems_lost": 188})
    pruefe("W2 GEGENPROBE: nur EYE_PARALLEL, aber ein Arm meldet einen toten Chunk -> WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 8  CROSS-CHECK: a MISSING chunk count is no acquittal ------------------
    nw = lauf(MIT_PARALLEL, SCHALTER_GLEICH, an, cand_extra={"chunkzahlen": False})
    pruefe("W2 GEGENPROBE: Chunkzahlen fehlen im Stempel (alter Lauf) -> WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 9  CROSS-CHECK: the EYE VERSION stays untouched -------------------
    _wegwerf_loeschen()
    _schreibe(BASE, ZEILEN, eyever="AAA", schalter=MIT_PARALLEL)
    _schreibe(CAND, ZEILEN, eyever="BBB", schalter=SCHALTER_GLEICH)
    alt = _mit_env(**an)
    try:
        with redirect_stdout(io.StringIO()):
            nw = L.per_system_never_worse(BASE, CAND)
    finally:
        _zurueck(alt)
    pruefe("W2 GEGENPROBE: verschiedene eye_version -> WAHR, die Wache greift dort nie",
           nw and nw["eye_mismatch"] is True,
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 10 CROSS-CHECK: a stamp without a switch list (older run) -------------
    # If `eye_switches` is missing in ONE stamp, the state is unknown; the fail-safe
    # of 28.08. stays responsible and the new guard must do nothing at all.
    nw = _nw(ZEILEN, ZEILEN, base_stempel={"schalter": MIT_PARALLEL},
             cand_stempel={"schalter": None}, env=an)
    pruefe("W2 GEGENPROBE: ein Stempel ohne eye_switches -> die Wache greift nicht",
           nw and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))


# ════════════════════════════════════════════════════════════════════════════════
#  GUARD 3 -- the wandering denominator
# ════════════════════════════════════════════════════════════════════════════════
#  Columns: (rc, gate_before, gate_after, missing_v, missing_n, theory_v, theory_n);
#  everything else falls out of it:  rest = dGate - 2*(missing_c - missing_b).
#
#  ⚠️ PROVENANCE, REPORTED SEPARATELY -- because it is NOT uniform:
#     * TMC222240, TMC208623, TMC162417, TMC129320 carry the REAL rows from
#       rows_RVD_donor_aus/-an, read field for field (the "REAL ROWS" section
#       below recomputes them live).
#     * TMC130259, TMC137965, TMC145817, TMC126539, TMC147930, TMC211423, TMC085227 carry the HANDED-DOWN
#       rest values (0.10 · 0.02 · 0.70 · 2.25 · 2.10 and the penalties +5.9 and +5.7) from
#       another arm pair; on RVD_donor they sit at delta 0.00.  The remaining
#       fields are chosen here so that exactly this rest results -- what is
#       tested is thus the GUARD on these rests, not the provenance of the row.
#       ⇒ THE "REAL ROWS" SECTION HAS FOUND THE PAIR: `torsff6k_off ->
#         torsff6k_on`.  There TMC126539 with rest 2.25 and TMC147930 with 2.10 sit
#         exactly on the spot -- the two boundary cases on which the tolerance hangs
#         are thus recomputed on REAL rows, not merely handed down.
#       ⚠ HONEST ABOUT IT: TMC130259 (0.13 there) and TMC145817 (-0.09 there) do NOT reproduce
#         the handed-down 0.10 and 0.70, and both have a
#         FALLING gate in `torsff6k`, so there they are not a regression at all.  They come from a
#         third pair that is not present here.  For the calibration this has no consequence --
#         it hangs on the gap between ~0.7 and ~2.1, and the lower side is
#         pinned by the four REAL zero rests from RVD_donor.
#     * SANKTAB is invented outright and therefore is not named like a refcode: it stands
#       for the one case that neither of the two measurements provides -- a sunk
#       BUILT number while the denominator grew at the same time.
FAELLE = [
    # EXCUSED: the denominator explains the penalty, BUILT (theory-missing) not sunk
    ("TMC222240", 21.21, 125.21, 10, 62, 14, 66),   # REAL: built 4 -> 4, rest 0.00
    ("TMC208623", 7.17, 31.17, 0, 12, 1, 14),       # REAL: builds MORE 1 -> 2, rest 0.00
    ("TMC162417", 12.31, 32.31, 0, 10, 1, 14),      # REAL: builds MORE 1 -> 4, rest 0.00
    ("TMC129320", 7.64, 23.64, 1, 9, 2, 14),        # REAL: builds MORE 1 -> 5, rest 0.00
    ("TMC130259", 12.00, 30.10, 5, 14, 7, 17),      # rest 0.10  (handed down)
    ("TMC137965", 12.00, 30.02, 5, 14, 7, 18),      # rest 0.02  (handed down)
    ("TMC145817", 12.00, 30.70, 5, 14, 7, 17),      # rest 0.70  (handed down)
]
GEGENPROBEN = [
    # NOT EXCUSED
    ("TMC126539", 12.00, 32.25, 5, 14, 7, 17),      # rest 2.25 -- boundary case, deliberately blocking
    ("TMC147930", 12.00, 32.10, 5, 14, 7, 17),      # rest 2.10 -- boundary case, deliberately blocking
    ("TMC211423", 10.00, 15.90, 1, 1, 6, 6),        # missing 1->1, rest 5.90 = real damage
    ("TMC085227", 10.00, 15.70, 0, 0, 6, 6),        # missing 0->0, rest 5.70 = real damage
    ("SANKTAB", 10.00, 60.00, 5, 30, 40, 60),    # built 35 -> 30 SUNK despite the denominator
]


def _w3_zeilen(faelle):
    b, c = [], []
    for rc, gb, gc, mb, mc, tb, tc in faelle:
        b.append(_augenzeile(rc, gate=gb, missing=mb, theory=tb))
        c.append(_augenzeile(rc, gate=gc, missing=mc, theory=tc))
    return b, c


def wache3():
    aus = {"LOOP_GATE_GOODREG_DENOM_GUARD": None, "LOOP_GATE_GOODREG_FRAME_GUARD": None,
           "LOOP_GOODREG_DENOM_TOL": None}
    an = dict(aus, **{"LOOP_GATE_GOODREG_DENOM_GUARD": "1"})

    alle = FAELLE + GEGENPROBEN
    b, c = _w3_zeilen(alle)

    # ---- 1  DEFAULT OFF: EVERY case stays a good_regression -------------------
    nw = _nw(b, c, env=aus)
    pruefe("W3 Vorgabe AUS: alle %d Faelle sperren weiter, kein Feld gefuellt" % len(alle),
           nw and nw["n_good_regressions"] == len(alle)
           and nw.get("n_good_regressions_denom_excused") == 0
           and nw.get("goodreg_denom_guard") is False
           and not nw.get("goodreg_denom_beleg")
           and not nw.get("goodreg_denom_grund"),
           "n_good_regressions=%s entschuldigt=%s wache=%s"
           % (nw and nw.get("n_good_regressions"),
              nw and nw.get("n_good_regressions_denom_excused"),
              nw and nw.get("goodreg_denom_guard")))

    # ---- 2  SWITCH ON: exactly the denominator cases are excused --------------
    nw = _nw(b, c, env=an)
    ent = set(nw.get("goodreg_denom_beleg") or {}) if nw else set()
    soll = {f[0] for f in FAELLE}
    pruefe("W3 AN: die %d Nennerfaelle werden entschuldigt" % len(FAELLE),
           ent == soll, "entschuldigt=%s soll=%s" % (sorted(ent), sorted(soll)))
    pruefe("W3 AN: n_good_regressions faellt auf die %d Gegenproben" % len(GEGENPROBEN),
           nw and nw["n_good_regressions"] == len(GEGENPROBEN),
           "n_good_regressions=%s" % (nw and nw.get("n_good_regressions")))

    # ---- 3  CROSS-CHECKS, each one named individually -----------------------------------
    grund = (nw.get("goodreg_denom_grund") or {}) if nw else {}
    for rc in (f[0] for f in GEGENPROBEN):
        pruefe("W3 GEGENPROBE: %s wird NICHT entschuldigt" % rc,
               rc not in ent and rc in grund,
               "in Beleg=%s Grund=%s" % (rc in ent, grund.get(rc)))
    pruefe("W3 GEGENPROBE: SANKTAB wird mit 'GEBAUT GESUNKEN' begruendet",
           "GEBAUT GESUNKEN" in (grund.get("SANKTAB") or ""),
           "Grund=%s" % grund.get("SANKTAB"))
    for rc in ("TMC211423", "TMC085227", "TMC126539", "TMC147930"):
        pruefe("W3 GEGENPROBE: %s wird mit dem REST begruendet" % rc,
               "REST" in (grund.get(rc) or ""), "Grund=%s" % grund.get(rc))

    # ---- 4  THE ARITHMETIC IS RIGHT (recomputable, not taken on faith) -----------------
    bel = ((nw.get("goodreg_denom_beleg") or {}).get("TMC222240") or {}) if nw else {}
    pruefe("W3 Beleg TMC222240: Tor +104,0 = Nenner 104,0, Rest 0,0, gebaut 4->4",
           abs(bel.get("delta", 0) - 104.0) < 1e-6
           and abs(bel.get("nenner_erklaert", 0) - 104.0) < 1e-6
           and abs(bel.get("rest", 9) - 0.0) < 1e-6
           and bel.get("gebaut") == [4, 4],
           "Beleg=%s" % bel)

    # ---- 5  CROSS-CHECK: a MISSING number never grants an acquittal ---------------------
    b2 = [_augenzeile("TMC222240", gate=20.0, missing=10, theory=14)]
    c2 = [_augenzeile("TMC222240", gate=124.0, missing=62)]          # theory is missing
    nw2 = _nw(b2, c2, env=an)
    pruefe("W3 GEGENPROBE: n_isomers_theory fehlt in einem Arm -> NICHT entschuldigt",
           nw2 and nw2["n_good_regressions"] == 1
           and not (nw2.get("goodreg_denom_beleg") or {})
           and "FEHLT" in ((nw2.get("goodreg_denom_grund") or {}).get("TMC222240") or ""),
           "n_gr=%s Grund=%s" % (nw2 and nw2.get("n_good_regressions"),
                                 nw2 and (nw2.get("goodreg_denom_grund") or {}).get("TMC222240")))

    b3 = [_augenzeile("TMC222240", gate=20.0, missing=10, theory=14)]
    c3 = [_augenzeile("TMC222240", gate=124.0, theory=66)]           # missing is missing
    nw3 = _nw(b3, c3, env=an)
    pruefe("W3 GEGENPROBE: n_isomers_missing fehlt in einem Arm -> NICHT entschuldigt",
           nw3 and nw3["n_good_regressions"] == 1
           and not (nw3.get("goodreg_denom_beleg") or {}),
           "n_gr=%s" % (nw3 and nw3.get("n_good_regressions")))

    # ---- 6  THE TOLERANCE IS EFFECTIVE, not decorative ---------------------------
    # At 2.5, TMC126539 (2.25) and TMC147930 (2.10) must fall through -- that is NOT
    # a recommendation, it is the proof that the rest really decides and not
    # coincidentally something else.  SANKTAB, TMC211423 and TMC085227 stay outside even then.
    nw4 = _nw(b, c, env=dict(an, LOOP_GOODREG_DENOM_TOL="2.5"))
    ent4 = set(nw4.get("goodreg_denom_beleg") or {}) if nw4 else set()
    pruefe("W3 Toleranz: mit 2,5 fallen TMC126539 und TMC147930 hinein, die drei anderen NICHT",
           {"TMC126539", "TMC147930"} <= ent4 and "SANKTAB" not in ent4
           and "TMC211423" not in ent4 and "TMC085227" not in ent4,
           "entschuldigt=%s" % sorted(ent4))

    # ---- 7  CROSS-CHECK: a quiet system is not touched at all -----------------
    b5 = b + [_augenzeile("RUHIG", gate=10.0, missing=1, theory=5)]
    c5 = c + [_augenzeile("RUHIG", gate=10.5, missing=1, theory=5)]
    nw5 = _nw(b5, c5, env=an)
    pruefe("W3 GEGENPROBE: ein ruhiges System (Delta 0,5) taucht in keiner Liste auf",
           nw5 and "RUHIG" not in (nw5.get("goodreg_denom_beleg") or {})
           and "RUHIG" not in (nw5.get("goodreg_denom_grund") or {}),
           "Beleg/Grund enthalten RUHIG")

    # ---- 8  CROSS-CHECK: the guard touches NO other gate ---------------------
    # `capability_lost` is the hard floor.  The denominator guard must not move it
    # by one jot -- neither on nor off.
    b6 = b + [_augenzeile("KAPUTT", gate=10.0, topo=True, missing=1, theory=5)]
    c6 = c + [_augenzeile("KAPUTT", gate=99.0, topo=False, missing=1, theory=5)]
    nw6a = _nw(b6, c6, env=aus)
    nw6b = _nw(b6, c6, env=an)
    pruefe("W3 GEGENPROBE: capability_lost ist mit und ohne Wache identisch",
           nw6a and nw6b and nw6a["capability_lost"] == nw6b["capability_lost"] == 1,
           "aus=%s an=%s" % (nw6a and nw6a.get("capability_lost"),
                             nw6b and nw6b.get("capability_lost")))


# ════════════════════════════════════════════════════════════════════════════════
#  THE SECOND MEASUREMENT: against REAL rows, when they are present
# ════════════════════════════════════════════════════════════════════════════════
#  ⚠️ WHICH PAIR BELONGS TO WHICH SYSTEM IS ITSELF A FINDING.  The first version
#     of this file claimed that ALL twelve numbers came from `RVD_donor` -- the section
#     below refuted that: there only TMC222240, TMC208623, TMC162417 and TMC129320 show a
#     movement, the others sit at delta 0.00.  They belong to a different pair.
#     That is why this section looks for every system in SEVERAL pairs and records
#     WHERE it was found.  A number without its provenance is no measurement.
ECHTE_PAARE = (("RVD_donor_aus", "RVD_donor_an"),
               ("torsff6k_off", "torsff6k_on"),
               ("RVTORS_off", "RVTORS_on"))


def echte_zeilen():
    """ONE INSTRUMENT WITHOUT A SECOND SAYS NOTHING.  The cases above are rebuilt rows
    with measured quantities; here the same computation runs over REAL rows.  When the
    files are absent, the section is skipped and this is SAID -- a silently
    skipped test is a passed one that never existed."""
    tol = float(os.environ.get("LOOP_GOODREG_DENOM_TOL", "1.0"))
    paare = []
    for bl, cl in ECHTE_PAARE:
        bp, cp = R / ("rows_%s.json" % bl), R / ("rows_%s.json" % cl)
        if bp.exists() and cp.exists():
            paare.append((bl, cl,
                          {r["refcode"]: r for r in json.load(open(bp))
                           if r.get("manifold_gate") is not None},
                          {r["refcode"]: r for r in json.load(open(cp))
                           if r.get("manifold_gate") is not None}))
        else:
            print("  (pair %s -> %s is not present)" % (bl, cl))
    if not paare:
        print("  (skipped: no arm pair on disk)")
        return
    print("  %-9s %8s %8s | %6s %6s | %5s %5s | %7s  %-16s %s"
          % ("rc", "delta", "denom", "miss_b", "miss_c", "built_b", "built_c",
             "rest", "guard", "pair"))
    interessant = [f[0] for f in FAELLE] + [f[0] for f in GEGENPROBEN]
    bewegt = 0
    for rc in interessant:
        # The pair with the LARGEST movement is the one the number comes from.
        besser = None
        for bl, cl, B, C in paare:
            b, c = B.get(rc), C.get(rc)
            if not b or not c:
                continue
            gb, gc = b.get("manifold_gate"), c.get("manifold_gate")
            mb, mc = b.get("n_isomers_missing"), c.get("n_isomers_missing")
            tb, tc = b.get("n_isomers_theory"), c.get("n_isomers_theory")
            if None in (gb, gc, mb, mc, tb, tc):
                continue
            d = float(gc) - float(gb)
            if besser is None or abs(d) > abs(besser[0]):
                besser = (d, mb, mc, tb, tc, "%s->%s" % (bl, cl))
        if besser is None:
            print("  %-9s not judgeable in any of the pairs present" % rc)
            continue
        d, mb, mc, tb, tc, wo = besser
        nenner = 2.0 * (mc - mb)
        rest = d - nenner
        if abs(d) < 1e-9:
            print("  %-9s %8.2f %8s | %6d %6d | %5d %5d | %7s  %-16s %s"
                  % (rc, d, "-", mb, mc, tb - mb, tc - mc, "-",
                     "no movement", wo))
            continue
        bewegt += 1
        urteil = ("GEBAUT GESUNKEN" if (tc - mc) < (tb - mb)
                  else ("entschuldigt" if rest <= tol else "REST zu gross"))
        print("  %-9s %8.2f %8.2f | %6d %6d | %5d %5d | %7.2f  %-16s %s"
              % (rc, d, nenner, mb, mc, tb - mb, tc - mc, rest, urteil, wo))
    print("  -> %d of %d named systems move in a pair that is present."
          % (bewegt, len(interessant)))
    print("     The others come from a pair that is not present here -- their rests "
          "are HANDED-DOWN measurements, not ones recomputed here.")
    # ---- AND NOW AS A CHECK, not as printout ------------------------------------
    # A section that only prints never fails.  The cases that a real
    # row provides are therefore CHECKED -- and when the file is missing, the
    # case is recorded as "skipped" instead of silently as passed.
    _echt_pruefen(paare, tol)


def _echt_pruefen(paare, tol):
    def _hole(bl, cl, rc):
        for _bl, _cl, B, C in paare:
            if (_bl, _cl) != (bl, cl):
                continue
            b, c = B.get(rc), C.get(rc)
            if not b or not c:
                return None
            gb, gc = b.get("manifold_gate"), c.get("manifold_gate")
            mb, mc = b.get("n_isomers_missing"), c.get("n_isomers_missing")
            tb, tc = b.get("n_isomers_theory"), c.get("n_isomers_theory")
            if None in (gb, gc, mb, mc, tb, tc):
                return None
            d = float(gc) - float(gb)
            return {"delta": d, "rest": d - 2.0 * (mc - mb),
                    "geb_b": tb - mb, "geb_c": tc - mc}
        return None

    # (1) THE PROOF CASE, field for field from real rows.
    k = _hole("RVD_donor_aus", "RVD_donor_an", "TMC222240")
    if k is None:
        pruefe("ECHT: TMC222240 nachgerechnet (uebersprungen, Zeilen fehlen)", False,
               "rows_RVD_donor_{aus,an}.json nicht lesbar -- kein stiller Freispruch")
    else:
        pruefe("ECHT TMC222240: Tor +104,00, Rest 0,00, GEBAUT 4 -> 4 (unveraendert)",
               abs(k["delta"] - 104.0) < 0.01 and abs(k["rest"]) < 0.01
               and k["geb_b"] == 4 and k["geb_c"] == 4, "gemessen=%s" % k)

    # (2) THE TWO BOUNDARY CASES, on which the tolerance hangs.
    for rc, soll in (("TMC126539", 2.25), ("TMC147930", 2.10)):
        g = _hole("torsff6k_off", "torsff6k_on", rc)
        if g is None:
            pruefe("ECHT: %s nachgerechnet (uebersprungen, Zeilen fehlen)" % rc, False,
                   "rows_torsff6k_{off,on}.json nicht lesbar -- kein stiller Freispruch")
            continue
        pruefe("ECHT %s: Rest %.2f an echten Zeilen, mit Toleranz %.2f SPERRER"
               % (rc, soll, tol),
               abs(g["rest"] - soll) < 0.01 and g["rest"] > tol, "gemessen=%s" % g)

    # (3) A REAL CASE OF A SUNK BUILT NUMBER -- condition (b) on data.
    x = _hole("torsff6k_off", "torsff6k_on", "TMC137965")
    if x is None:
        pruefe("ECHT: TMC137965 nachgerechnet (uebersprungen, Zeilen fehlen)", False,
               "rows_torsff6k_{off,on}.json nicht lesbar -- kein stiller Freispruch")
    else:
        pruefe("ECHT TMC137965: GEBAUT %d -> %d gesunken -- Bedingung (b) hat echte Faelle"
               % (x["geb_b"], x["geb_c"]), x["geb_c"] < x["geb_b"], "gemessen=%s" % x)


def main():
    print("SELF-TEST OF THREE GATE GUARDS -- default OFF, switch ON, cross-check")
    print()
    try:
        wache1()
        wache2()
        wache3()
    finally:
        _wegwerf_loeschen()
    # The second instrument runs BEFORE the balance -- it brings its own checks,
    # and a balance printed before the last cases would not count them.
    print("REAL ROWS (second instrument):")
    echte_zeilen()
    print()
    fehler = [t for t in ERGEBNIS if not t[1]]
    for name, ok, warum in ERGEBNIS:
        print("  %s  %s%s" % ("OK  " if ok else "FAIL", name,
                              ("\n        <- " + warum) if warum else ""))
    print()
    print("%d of %d cases passed." % (len(ERGEBNIS) - len(fehler), len(ERGEBNIS)))
    if fehler:
        print("⛔ %d case/cases NOT passed -- at least one guard is a hole."
              % len(fehler))
        return 1
    print("✅ all cases passed, cross-checks included.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
