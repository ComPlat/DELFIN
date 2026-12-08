#!/usr/bin/env python
"""ADVERSARIAL SELF-TEST OF THE GATE.

Every guard in this loop was, until now, verified by watching a GOOD comparison pass.  That proves
nothing.  Two guards built on 2026-07-10 -- the eye-version stamp and --det-only's flag handling --
were broken on the day they were written, and the happy-path check waved both through.

    A guard that has only been shown to LET THINGS THROUGH has not been tested.
    It must be shown to BLOCK.

So: for every floor, construct the smallest synthetic pair of readings that MUST trip it, and assert
never_worse_ok is False.  Then construct the clean pair and assert it is True.  A guard that fails to
fire here is a hole, reported as such, before any fix can land behind it.

Run:  python harness/gate_selftest.py        (exit 0 = every guard fires; exit 1 = a guard is deaf)

This file is part of the loop, not a throwaway: it runs before a landing, and every NEW guard must
arrive with a red case here.  No red case, no guard.
"""
import json
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import loop as L  # noqa: E402

R = L.RESULTS
PFX = "_selftest_"


def _row(rc, gate=1.0, topo=True, poly=True, batt=0, iso=3, theory=None, stereo=None, bv=None):
    r = {"refcode": rc, "manifold_gate": gate, "topo_correct_frame": topo,
         "poly_match": poly, "battery_failed_frames": batt, "n_isomers_built": iso,
         "n_isomers_theory": theory, "stereo_config_realized": stereo}
    if bv:                         # tier-2 best-valid-frame axis severities (<axis>_bv_sev), None-safe
        r.update(bv)
    return r


def _write(label, rows, *, mogul=None, rt=None, det=None, axis=None, eyever="AAA", mstatus=None):
    (R / f"rows_{label}.json").write_text(json.dumps(rows))
    if mogul is not None: (R / f"mogul_{label}.json").write_text(json.dumps(mogul))
    if rt is not None:    (R / f"rt_{label}.json").write_text(json.dumps(rt))
    if det is not None:   (R / f"det_{label}.json").write_text(json.dumps(det))
    if axis is not None:  (R / f"axis_{label}.json").write_text(json.dumps(axis))
    if eyever:            (R / f"eyever_{label}.json").write_text(json.dumps({"eye_version": eyever}))
    if mstatus is not None: (R / f"mogul_status_{label}.json").write_text(json.dumps(mstatus))


AXIS_A = {"pool": "p", "config": "champion", "config_flags": ["F"],
          "quality": "extreme", "max_isomers": 0, "per_timeout": 900, "on": [], "off": []}
AXIS_B = dict(AXIS_A, on=["X"])                      # one axis moved  -> clean A/B
AXIS_BOTH = dict(AXIS_A, on=["X"], off=["Y"])        # both axes moved -> confound

MOG = {"A": {"best": 0.9}, "B": {"best": 0.9}}
RT = {"A": {"rt_ok": True}, "B": {"rt_ok": True}}
DET = {"n": 2, "byte_identical": 2, "nondeterministic_refs": []}
ROWS = [_row("A"), _row("B")]


def _purge():
    """Every case starts from nothing.  The first run of this suite reported a DEAF guard that was in
    fact a leftover mogul_<label>.json from the previous case being read as a fresh measurement -- the
    very disease the suite exists to detect, inside the suite.  State that survives a test is not
    state, it is evidence of the wrong thing."""
    for f in R.glob(f"*{PFX}*"):
        try: f.unlink()
        except Exception: pass


def case(name, base_kw, cand_kw, *, expect_ok, env=None):
    """env: Umgebung NUR fuer diesen Fall.  Gebraucht, seit ein Boden per Schalter
    weich gestellt ist (`DELFIN_GATE_QUALITY_WEIGHTED`, Nutzer 19.07.) -- dann muss die
    Testreihe BEIDE Seiten zeigen: dass die Vorgabe wirklich durchlaesst UND dass der
    Boden dahinter noch existiert.  Ein Fall allein waere in beiden Lesarten wahr."""
    b, c = PFX + "base", PFX + "cand"
    _purge()
    _write(b, **base_kw)
    _write(c, **cand_kw)
    _alt = {}
    for _k, _v in (env or {}).items():
        _alt[_k] = os.environ.get(_k)
        os.environ[_k] = _v
    try:
        nw = L.per_system_never_worse(b, c)
    finally:
        for _k, _v in _alt.items():
            if _v is None:
                os.environ.pop(_k, None)
            else:
                os.environ[_k] = _v
    if nw is None:
        return name, False, "per_system_never_worse returned None"
    got = bool(nw["never_worse_ok"])
    ok = (got == expect_ok)
    why = "" if ok else f"never_worse_ok={got}, expected {expect_ok}"
    return name, ok, why


def main():
    base = dict(rows=ROWS, mogul=MOG, rt=RT, det=DET, axis=AXIS_A, eyever="AAA")
    tests = []

    # the control: a clean, one-axis, fully-measured pair MUST pass.  If this fails the suite is lying.
    tests.append(case("clean pair passes", base,
                      dict(base, axis=AXIS_B), expect_ok=True))

    # every floor, each with the smallest reading that must trip it
    tests.append(case("capability lost blocks", base,
                      dict(base, rows=[_row("A", topo=False), _row("B")], axis=AXIS_B), expect_ok=False))
    tests.append(case("build lost blocks (system vanished)", base,
                      dict(base, rows=[_row("B")], axis=AXIS_B), expect_ok=False))
    tests.append(case("realism regression blocks (drop 0.10 > noise band)", base,
                      dict(base, mogul={"A": {"best": 0.80}, "B": {"best": 0.9}}, axis=AXIS_B), expect_ok=False))
    # NOISE BAND (user 2026-07-11): a Mogul best-frame drop within the band (default 0.03) is trivial-
    # geometry sensitivity, not a regression -- must NOT block.  TMC123791 0.861->0.851 (-0.01) blocked
    # BAUSTEIN3, a broad win.  A drop BEYOND the band still blocks (test above).
    tests.append(case("realism drop within noise band (-0.01) does NOT block", base,
                      dict(base, mogul={"A": {"best": 0.89}, "B": {"best": 0.9}}, axis=AXIS_B), expect_ok=True))
    tests.append(case("realism axis shrank blocks", base,
                      dict(base, mogul={"B": {"best": 0.9}}, axis=AXIS_B), expect_ok=False))
    tests.append(case("round-trip loss blocks", base,
                      dict(base, rt={"A": {"rt_ok": False}, "B": {"rt_ok": True}}, axis=AXIS_B), expect_ok=False))
    tests.append(case("round-trip axis shrank blocks", base,
                      dict(base, rt={"B": {"rt_ok": True}}, axis=AXIS_B), expect_ok=False))
    tests.append(case("polyhedron loss blocks", base,
                      dict(base, rows=[_row("A", poly=False), _row("B")], axis=AXIS_B), expect_ok=False))
    tests.append(case("battery-blind blocks", base,
                      dict(base, rows=[_row("A", batt=3), _row("B")], axis=AXIS_B), expect_ok=False))
    # ---- DER GENERISCHE ISOMER-BODEN IST SEIT DEM 19.07. EIN SCHALTER, KEIN GESETZ ------
    # `DELFIN_GATE_QUALITY_WEIGHTED` steht auf 1 (Vorgabe).  Nutzerentscheidung 19.07.:
    # Vollstaendigkeit heisst alle REALISTISCHEN Frames auf Qualitaet, verankert am
    # CCDC-Isomer -- nicht jedes Polya-Isomer.  Ein generisches Isomer, das nur bei
    # NIEDRIGER Qualitaet baubar ist, DARF fallen ("weniger ist mehr, aber am CCDC-Floor").
    #
    # ⚠ DIESER FALL STAND BIS ZUM 05.09. AUF `expect_ok=False` UND WAR DAMIT TAUB -- er
    #   pruefte einen Boden, den eine Nutzerentscheidung 51 Tage zuvor weich gestellt
    #   hatte.  Ein Testfall, der gegen eine ueberholte Vorgabe prueft, meldet ein Loch,
    #   wo eine Entscheidung steht, und lenkt die Reparatur auf die falsche Stelle.
    # ⛔ DESHALB ZWEI FAELLE STATT EINEM.  Einer allein waere in beiden Lesarten wahr:
    #   die Vorgabe laesst durch, UND der Boden dahinter existiert noch.  Erst beide
    #   zusammen sagen, dass hier ein SCHALTER steht und kein Leck.
    tests.append(case("isomer loss does NOT block -- quality-weighted, Vorgabe (User 19.07.)", base,
                      dict(base, rows=[_row("A", iso=2), _row("B")], axis=AXIS_B),
                      expect_ok=True))
    tests.append(case("isomer loss BLOCKS mit DELFIN_GATE_QUALITY_WEIGHTED=0 -- der Boden lebt",
                      base, dict(base, rows=[_row("A", iso=2), _row("B")], axis=AXIS_B),
                      expect_ok=False, env={"DELFIN_GATE_QUALITY_WEIGHTED": "0"}))
    tests.append(case("isomer GAIN does not block (adding is free)", base,
                      dict(base, rows=[_row("A", iso=9), _row("B")], axis=AXIS_B), expect_ok=True))
    _nd1 = {"n": 2, "byte_identical": 1, "nondeterministic_refs": ["A"]}
    tests.append(case("isomer loss on a nondeterministic baseline does NOT block (count is a draw)",
                      dict(base, det=_nd1),
                      dict(base, det=_nd1, rows=[_row("A", iso=2), _row("B")], axis=AXIS_B),
                      expect_ok=True))
    # PHANTOM over-split over a topo-BROKEN baseline does NOT block (TMC190466: built=16 theory=2
    # topo=false -> a fix collapses to built=1 theory=2 topo=TRUE).  16>theory is dedup failure over a
    # WRONG structure, not completeness; punishing its correction was the hole.
    tests.append(case("isomer 'loss' over a topo-broken baseline does NOT block (phantom over-split)",
                      dict(base, rows=[_row("A", topo=False, iso=16, theory=2), _row("B")]),
                      dict(base, rows=[_row("A", topo=True, iso=1, theory=2), _row("B")], axis=AXIS_B),
                      expect_ok=True))
    # dropping isomers that EXCEED theory (over-split) on a topo-correct baseline does NOT block --
    # effective completeness min(built,theory) is unchanged (2 -> 2).
    tests.append(case("dropping supra-theory over-split does NOT block (effective coverage unchanged)",
                      dict(base, rows=[_row("A", topo=True, iso=16, theory=2), _row("B")]),
                      dict(base, rows=[_row("A", topo=True, iso=2, theory=2), _row("B")], axis=AXIS_B),
                      expect_ok=True))
    # ...und eine ECHTE Abdeckungsregression ueber einer topo-KORREKTEN Basis (3/3 -> 1/3).
    # ⚠ AUCH DIESER FALL WAR TAUB und aus demselben Grund: er haengt an DEMSELBEN
    #   Schalter.  `never_worse_ok` laesst ihn bei Vorgabe durch -- aber das Landetor
    #   nicht: `isomers_lost` steht in `_LG_FORBID_TERMS` und hat KEINE Gewinnseite in
    #   `_LG_NETTO_TERMS`, sperrt also absolut.  Beide Aussagen stehen jetzt als eigene
    #   Faelle da (der Tor-Teil unten bei den `lg_feuert`-Faellen), damit niemand aus
    #   "never_worse_ok=True" auf "Isomerverlust ist erlaubt" schliesst.
    tests.append(case("echte Abdeckungsregression 3/3->1/3: never_worse_ok laesst durch (Vorgabe)",
                      dict(base, rows=[_row("A", topo=True, iso=3, theory=3), _row("B")]),
                      dict(base, rows=[_row("A", topo=True, iso=1, theory=3), _row("B")], axis=AXIS_B),
                      expect_ok=True))
    tests.append(case("echte Abdeckungsregression 3/3->1/3 BLOCKT mit QUALITY_WEIGHTED=0",
                      dict(base, rows=[_row("A", topo=True, iso=3, theory=3), _row("B")]),
                      dict(base, rows=[_row("A", topo=True, iso=1, theory=3), _row("B")], axis=AXIS_B),
                      expect_ok=False, env={"DELFIN_GATE_QUALITY_WEIGHTED": "0"}))
    # ---- STEREOCENTRE (R/S) ABSOLUTE-CONFIG COMPLETENESS FLOOR (2026-07-17).  The crystal's absolute
    # stereoisomer realised on a VALID baseline must not be dropped; an ALTERNATIVE valid config is
    # diversity (never punished); None-on-both (R/S axis off) is dormant + byte-identical.
    tests.append(case("stereoconfig lost blocks (crystal handedness dropped on a valid baseline)",
                      dict(base, rows=[_row("A", stereo=True), _row("B")]),
                      dict(base, rows=[_row("A", stereo=False), _row("B")], axis=AXIS_B), expect_ok=False))
    tests.append(case("stereoconfig kept does NOT block (config still realised)",
                      dict(base, rows=[_row("A", stereo=True), _row("B")]),
                      dict(base, rows=[_row("A", stereo=True), _row("B")], axis=AXIS_B), expect_ok=True))
    tests.append(case("stereoconfig GAIN does NOT block (adding the crystal's config is free)",
                      dict(base, rows=[_row("A", stereo=False), _row("B")]),
                      dict(base, rows=[_row("A", stereo=True), _row("B")], axis=AXIS_B), expect_ok=True))
    tests.append(case("stereoconfig None on both sides (R/S axis off) does NOT block (dormant, byte-id)",
                      dict(base, rows=[_row("A", stereo=None), _row("B")]),
                      dict(base, rows=[_row("A", stereo=None), _row("B")], axis=AXIS_B), expect_ok=True))
    tests.append(case("stereoconfig loss on a topo-BROKEN baseline does NOT block (match on a broken frame)",
                      dict(base, rows=[_row("A", topo=False, stereo=True), _row("B")]),
                      dict(base, rows=[_row("A", topo=True, stereo=False), _row("B")], axis=AXIS_B),
                      expect_ok=True))
    # ---- TIER-2 CRYSTAL-ANCHORED PER-AXIS REGRESSION FLOORS (2026-07-17).  ONE uniform family over the 12
    # Weddell realism axes, gating on the BEST-VALID-FRAME severity (<axis>_bv_sev), NOT the per-frame worst.
    # Representative axes: ml_len + coord_angle (severity, band 2.0), torsion (raw degrees, band 30).  The five
    # non-negotiables (User): (a) a real regression on the emitted frame BLOCKS; (b) a diversity-add (best-valid
    # unchanged) does NOT block; (c) axis-off (None on both sides) is dormant; (d) a within-band wobble does NOT
    # block; (e) a defect FIX (severity DOWN) does NOT block.  Plus the valid-baseline scope.
    tests.append(case("tier2 ml_len regression blocks (best-valid frame worse, Δ4.0 > band 2.0)",
                      dict(base, rows=[_row("A", bv={"ml_len_bv_sev": 1.0}), _row("B")]),
                      dict(base, rows=[_row("A", bv={"ml_len_bv_sev": 5.0}), _row("B")], axis=AXIS_B), expect_ok=False))
    tests.append(case("tier2 coord_angle regression blocks (2nd axis -- proves the mechanism is uniform)",
                      dict(base, rows=[_row("A", bv={"coord_angle_bv_sev": 0.5}), _row("B")]),
                      dict(base, rows=[_row("A", bv={"coord_angle_bv_sev": 4.0}), _row("B")], axis=AXIS_B), expect_ok=False))
    tests.append(case("tier2 torsion regression blocks (degree axis, Δ45 > band 30)",
                      dict(base, rows=[_row("A", bv={"torsion_bv_sev": 10.0}), _row("B")]),
                      dict(base, rows=[_row("A", bv={"torsion_bv_sev": 55.0}), _row("B")], axis=AXIS_B), expect_ok=False))
    tests.append(case("tier2 diversity-add does NOT block (best-valid frame unchanged; per-frame worst is ignored)",
                      dict(base, rows=[_row("A", bv={"ml_len_bv_sev": 1.0}), _row("B")]),
                      dict(base, rows=[_row("A", bv={"ml_len_bv_sev": 1.0}), _row("B")], axis=AXIS_B), expect_ok=True))
    tests.append(case("tier2 axis OFF (None on both sides) does NOT block (dormant, byte-identical)",
                      dict(base, rows=[_row("A", bv={"ml_len_bv_sev": None}), _row("B")]),
                      dict(base, rows=[_row("A", bv={"ml_len_bv_sev": None}), _row("B")], axis=AXIS_B), expect_ok=True))
    tests.append(case("tier2 within-band wobble does NOT block (Δ1.5 < band 2.0)",
                      dict(base, rows=[_row("A", bv={"ml_len_bv_sev": 1.0}), _row("B")]),
                      dict(base, rows=[_row("A", bv={"ml_len_bv_sev": 2.5}), _row("B")], axis=AXIS_B), expect_ok=True))
    tests.append(case("tier2 defect FIX (severity DOWN) does NOT block (improvement is free)",
                      dict(base, rows=[_row("A", bv={"ml_len_bv_sev": 5.0}), _row("B")]),
                      dict(base, rows=[_row("A", bv={"ml_len_bv_sev": 1.0}), _row("B")], axis=AXIS_B), expect_ok=True))
    tests.append(case("tier2 regression on a topo-BROKEN baseline does NOT block (valid-baseline scope)",
                      dict(base, rows=[_row("A", topo=False, bv={"ml_len_bv_sev": 1.0}), _row("B")]),
                      dict(base, rows=[_row("A", topo=True, bv={"ml_len_bv_sev": 9.0}), _row("B")], axis=AXIS_B), expect_ok=True))
    tests.append(case("axis confound blocks (both axes moved)", base,
                      dict(base, axis=AXIS_BOTH), expect_ok=False))
    tests.append(case("eye-version mismatch blocks", base,
                      dict(base, axis=AXIS_B, eyever="BBB"), expect_ok=False))
    tests.append(case("missing eye stamp blocks", base,
                      dict(base, axis=AXIS_B, eyever=""), expect_ok=False))
    # ⚠ DER TOTALE SCHWUND DER REALISMUS-ACHSE (Basis gemessen, Kandidat gar nicht).
    #   Bis zum 05.09. TAUB: `realism_lost` hing an `if _mog["base"] and _mog["cand"]`,
    #   also sperrte der TEILWEISE Schwund (einzelne Systeme fehlen) und der TOTALE
    #   nicht -- der schwerere Fall sperrte weniger als der leichtere.  Repariert in
    #   loop.py:2534; Reichweite vorher gemessen (keiner der 14 breiten Laeufe hat eine
    #   mogul-Datei), eine Verschaerfung kann eine Landung ohnehin nur verhindern.
    tests.append(case("Realismus-Achse GANZ verschwunden blockt (totaler Schwund)", base,
                      dict(rows=ROWS, rt=RT, det=DET, axis=AXIS_B, eyever="AAA"), expect_ok=False))

    # ══ RISS-BODEN: EIN MAXIMUM UEBER EINER WACHSENDEN MENGE (05.09.2026) ═══════════
    # TMC170547 in Zahlen: 86 -> 87 Frames, `torn_ligand_worst_n` 2 -> 5, Schwere
    # unveraendert.  Zweig (2) rechnet (5-2) > (87-86) und sperrt -- er vergleicht
    # "Bindungen im schlimmsten Frame" gegen "Anzahl Frames".  Sechs breite Laeufe
    # haengen daran (Register #335).  Drei Faelle, weil ein Fall die Wache nicht von
    # einem Leck unterscheidet.
    _TORN_OFF = {"torn_ligand_worst_n": 2, "torn_ligand_worst_sev": 8.0,
                 "torn_ligand_n_frames_scored": 86, "torn_ligand_n_frames_torn": 1,
                 "n_frames": 86}
    _TORN_ON_ADD = {"torn_ligand_worst_n": 5, "torn_ligand_worst_sev": 8.0,
                    "torn_ligand_n_frames_scored": 87, "torn_ligand_n_frames_torn": 2,
                    "n_frames": 87}                    # +1 Frame, +1 davon gerissen
    _TORN_ON_DMG = {"torn_ligand_worst_n": 5, "torn_ligand_worst_sev": 8.0,
                    "torn_ligand_n_frames_scored": 87, "torn_ligand_n_frames_torn": 6,
                    "n_frames": 87}                    # +1 Frame, aber 5 SAUBERE weniger
    tests.append(case("Riss: TMC170547-Muster sperrt OHNE den Schalter (alte Anzahlregel)",
                      dict(base, rows=[_row("A", bv=_TORN_OFF), _row("B")]),
                      dict(base, rows=[_row("A", bv=_TORN_ON_ADD), _row("B")], axis=AXIS_B),
                      expect_ok=False))
    tests.append(case("Riss: angehaengtes kaputtes Frame sperrt NICHT (saubere Zahl gleich)",
                      dict(base, rows=[_row("A", bv=_TORN_OFF), _row("B")]),
                      dict(base, rows=[_row("A", bv=_TORN_ON_ADD), _row("B")], axis=AXIS_B),
                      expect_ok=True, env={"LOOP_GATE_TORN_CLEAN_FRAMES": "1"}))
    tests.append(case("Riss: BESCHAEDIGTE bestehende Frames sperren weiter (saubere Zahl faellt)",
                      dict(base, rows=[_row("A", bv=_TORN_OFF), _row("B")]),
                      dict(base, rows=[_row("A", bv=_TORN_ON_DMG), _row("B")], axis=AXIS_B),
                      expect_ok=False, env={"LOOP_GATE_TORN_CLEAN_FRAMES": "1"}))

    # ---- REALISM PILLAR STATUS (2026-07-10): a CCDC crash/timeout is a BROKEN measurement, not a
    # clean one.  It must not pass silently as "no regression" (project_mogul_silent_blindness).
    # But an inherently-unscorable chemistry (CCDC has no opinion on Te/Pt/Re), identical in both
    # labels, is not a regression and must NOT block -- no fix can invent an opinion the oracle lacks.
    tests.append(case("realism pillar CRASH blocks (broken measurement, re-run needed)", base,
                      dict(base, mstatus={"A": "ok", "B": "crash"}, axis=AXIS_B), expect_ok=False))
    tests.append(case("realism pillar TIMEOUT blocks", base,
                      dict(base, mstatus={"A": "ok", "B": "timeout"}, axis=AXIS_B), expect_ok=False))
    tests.append(case("realism pillar CRASH in the BASELINE also blocks",
                      dict(base, mstatus={"A": "ok", "B": "crash"}),
                      dict(base, mstatus={"A": "ok", "B": "ok"}, axis=AXIS_B), expect_ok=False))
    tests.append(case("realism UNSCORABLE-in-both does NOT block (CCDC has no opinion, not a regression)",
                      dict(base, mstatus={"A": "ok", "B": "unscorable"}),
                      dict(base, mstatus={"A": "ok", "B": "unscorable"}, axis=AXIS_B), expect_ok=True))

    # the axis guard has FOUR dimensions and only one of them had a red case.  An untested dimension
    # is an untested guard.
    tests.append(case("axis: config_flags differ blocks (baseline predates a landing)", base,
                      dict(base, axis=dict(AXIS_B, config_flags=["F", "G"])), expect_ok=False))
    tests.append(case("axis: build fidelity differs blocks", base,
                      dict(base, axis=dict(AXIS_B, quality="fast", max_isomers=200)), expect_ok=False))
    tests.append(case("axis: different pool blocks", base,
                      dict(base, axis=dict(AXIS_B, pool="other")), expect_ok=False))
    # a construction-affecting env knob is a HIDDEN second axis (LOOP_APPLY_UFF / LOOP_ALLOW_REPAIR):
    # two runs differing only there must confound, exactly like the old --on default.
    _envA = dict(AXIS_A, env={"LOOP_APPLY_UFF": "1", "LOOP_ALLOW_REPAIR": "0"})
    _envB = dict(AXIS_B, env={"LOOP_APPLY_UFF": "0", "LOOP_ALLOW_REPAIR": "0"})   # UFF differs
    tests.append(case("axis: construction env (LOOP_APPLY_UFF) differs blocks",
                      dict(base, axis=_envA), dict(base, axis=_envB), expect_ok=False))
    _envA2 = dict(AXIS_A, env={"LOOP_APPLY_UFF": "1"})
    _envB2 = dict(AXIS_B, env={"LOOP_APPLY_UFF": "1"})                             # env identical
    tests.append(case("axis: identical construction env does NOT block",
                      dict(base, axis=_envA2), dict(base, axis=_envB2), expect_ok=True))

    # ...and the cases that must NOT block, because blocking there would be dishonest, not strict.
    nd = {"n": 2, "byte_identical": 1, "nondeterministic_refs": ["A"]}
    tests.append(case("realism wobble on a nondeterministic baseline does NOT block",
                      dict(base, det=nd),
                      dict(base, det=nd, mogul={"A": {"best": 0.80}, "B": {"best": 0.9}}, axis=AXIS_B),
                      expect_ok=True))

    # a capability GAINED on a flaky system must not be credited -- otherwise a fix could look better
    # by winning exactly where the baseline is a coin toss.
    b, c = PFX + "base", PFX + "cand"
    _purge()
    _write(b, rows=[_row("A", topo=False), _row("B")], mogul=MOG, rt=RT, det=nd, axis=AXIS_A)
    _write(c, rows=ROWS, mogul=MOG, rt=RT, det=nd, axis=AXIS_B)
    _nw = L.per_system_never_worse(b, c)
    _ok = (_nw["capability_gained"] == 0 and _nw["capability_gained_flaky"] == ["A"])
    tests.append(("flaky capability gain is not credited", _ok,
                  "" if _ok else f"gained={_nw['capability_gained']} flaky={_nw['capability_gained_flaky']}"))

    # ---- det_compare: the determinism guard itself, not my arithmetic about it ------------------
    def _archives(a_files, b_files):
        d1, d2 = R / f"{PFX}det1", R / f"{PFX}det2"
        for d in (d1, d2):
            shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
        for n, body in a_files.items(): (d1 / f"{n}.xyz").write_text(body)
        for n, body in b_files.items(): (d2 / f"{n}.xyz").write_text(body)
        return d1, d2

    X, Y = "1\nA\nH 0 0 0\n", "1\nA\nH 0 0 1\n"
    for nm, a, b, want in [
        ("det_compare: identical archives are deterministic", {"A": X, "B": X}, {"A": X, "B": X}, True),
        ("det_compare: one differing frame is NOT deterministic", {"A": X, "B": X}, {"A": Y, "B": X}, False),
        ("det_compare: a system missing from the replica is NOT deterministic (survivorship)",
         {"A": X, "B": X}, {"A": X}, False),
        ("det_compare: an empty intersection is NOT deterministic", {"A": X}, {"B": X}, False),
    ]:
        d1, d2 = _archives(a, b)
        got = L.det_compare(d1, d2)["deterministic"]
        tests.append((nm, got == want, "" if got == want else f"deterministic={got}, expected {want}"))
        shutil.rmtree(d1, ignore_errors=True); shutil.rmtree(d2, ignore_errors=True)

    # the survivorship case must also SAY which system it could not compare
    d1, d2 = _archives({"A": X, "B": X}, {"A": X})
    _nc = L.det_compare(d1, d2)["not_compared_refs"]
    tests.append(("det_compare: names the uncompared system", _nc == ["B"],
                  "" if _nc == ["B"] else f"got {_nc}"))
    shutil.rmtree(d1, ignore_errors=True); shutil.rmtree(d2, ignore_errors=True)

    # ══ DIE FEUERREGEL DES LANDETORS -- bis zum 05.09. UNGETESTET ═══════════════════
    #
    # `lg_feuert(nw, k)` entscheidet je Term, ob er die Landung sperrt.  Sie stand bis
    # heute VERSCHACHTELT im Verdikt-Pfad und war von aussen nicht aufrufbar; damit war
    # sie auch nicht pruefbar.  Genau die Sorte Waechter, vor der der Kopf dieser Datei
    # warnt: nur dabei beobachtet, wie er durchlaesst.
    #
    # ⚠ ZWEI TORE, ZWEI STRENGEN.  `never_worse_ok` ist bei `isomers_lost` seit dem
    #   19.07. per Schalter weich (siehe oben).  DAS LANDETOR IST ES NICHT: der Term
    #   steht in `_LG_FORBID_TERMS` und hat keine Gewinnseite in `_LG_NETTO_TERMS`,
    #   sperrt also absolut.  Wer aus "never_worse_ok=True" auf "Isomerverlust ist
    #   erlaubt" schliesst, liest das falsche Tor -- dieser Fall haelt es fest.
    for nm, nwd, term, want in [
        ("Tor: isomers_lost sperrt ABSOLUT (keine Gewinnseite)",
         {"isomers_lost": 1}, "isomers_lost", True),
        ("Tor: capability_lost 3 gegen gained 5 sperrt nicht (Netto)",
         {"capability_lost": 3, "capability_gained": 5}, "capability_lost", False),
        ("Tor: capability_lost 5 gegen gained 3 sperrt (Netto)",
         {"capability_lost": 5, "capability_gained": 3}, "capability_lost", True),
        ("Tor: gleich viele Verluste wie Gewinne sperrt nicht",
         {"capability_lost": 3, "capability_gained": 3}, "capability_lost", False),
        ("Tor: FEHLENDER Gewinnzaehler sperrt -- kein Freispruch aus Unwissen",
         {"capability_lost": 3}, "capability_lost", True),
        ("Tor: null sperrt nicht", {"capability_lost": 0}, "capability_lost", False),
        ("Tor: None ist wie null, nicht wie unbekannt",
         {"poly_cshm_regressed": None}, "poly_cshm_regressed", False),
        ("Tor: fehlender Schluessel sperrt nicht", {}, "poly_lost", False),
    ]:
        got = L.lg_feuert(nwd, term)
        tests.append((nm, got == want, "" if got == want else f"got {got}, expected {want}"))

    # ⛔ KEIN VERBOTSTERM DARF STUMM SEIN.  Ein Term, der auf dem Wert 1 nicht feuert,
    #    steht im Tor und kann nie sperren -- das ist der Ausfall vom 30.07. in Reinform.
    #    Gerechnet ueber ALLE Terme, nicht ueber eine Stichprobe.
    _stumm = [k for k in (L._LG_FORBID_TERMS + L._LG_FORBID_LOSS_TERMS)
              if not L.lg_feuert({k: 1}, k)]
    tests.append(("Tor: JEDER der %d Verbotsterme feuert auf dem Wert 1"
                  % (len(L._LG_FORBID_TERMS) + len(L._LG_FORBID_LOSS_TERMS)),
                  not _stumm, "" if not _stumm else f"stumm: {_stumm}"))
    # Und jede Netto-Achse muss ueberhaupt ein Verbotsterm sein -- sonst verrechnet die
    # Regel eine Gewinnseite gegen einen Verlust, den niemand gatet.
    _fremd = [k for k in L._LG_NETTO_TERMS
              if k not in (L._LG_FORBID_TERMS + L._LG_FORBID_LOSS_TERMS)]
    tests.append(("Tor: jede Netto-Achse ist auch ein Verbotsterm",
                  not _fremd, "" if not _fremd else f"nicht im Tor: {_fremd}"))

    # ---- landing_verdict: a landing needs every pillar, clean determinism, and never-worse --------
    for nm, args, want in [
        ("landing: all pillars + det ok + never-worse -> allowed", ([], True, True), True),
        ("landing: a skipped pillar forbids", (["mogul"], True, True), False),
        ("landing: failed determinism forbids", ([], False, True), False),
        ("landing: never_worse=False forbids", ([], True, False), False),
        ("landing: no baseline (never_worse=None) is allowed", ([], True, None), True),
    ]:
        got = L.landing_verdict(*args)
        tests.append((nm, got == want, "" if got == want else f"got {got}, expected {want}"))

    width = max(len(t[0]) for t in tests)
    bad = 0
    for name, ok, why in tests:
        print(f"  {'PASS' if ok else 'DEAF'}  {name:<{width}}  {why}")
        bad += (not ok)

    for f in R.glob(f"*{PFX}*"):
        try: f.unlink()
        except Exception: pass

    print(f"\n{len(tests) - bad}/{len(tests)} guards behave as specified")
    if bad:
        print("A guard that does not fire is a hole.  Fix it before landing anything behind it.")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
