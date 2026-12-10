#!/usr/bin/env python
"""TODAY'S LANDING GATE OVER ALL STORED VERDICTS.

OCCASION (user, 04.09.2026): *"one could run all of them through the new gate again,
if it then fits?"* -- and the condition given right away:
**ALL are recomputed and ALL results are reported, also the ones that
get WORSE in the process.**  A tool that shows only the climbers would be
exactly the window dressing that is forbidden here.

WHICH GAP THIS CLOSES.  `landing_margin_census.py` says about itself:
    "It reads the verdicts AS THEY WERE WRITTEN.  Many come from
     an older instrument."
That no longer applies here.  The gate has changed six times since 04.08
(net axes, `_nd_base`, the counted `absolute_not_improved`, the control arm
of the historic floor, `n_intersection` instead of `affected`,
`LOOP_HISTORIC_MIN_N`) -- every stored verdict carries the gate of ITS day.

⛔ NO SECOND TRUTH.  The firing rule is NOT reimplemented, it is
   imported: `loop.lg_feuert`, `loop._LG_FORBID_TERMS`,
   `loop._LG_FORBID_LOSS_TERMS`, `loop._LG_HIST_FORBID_TERMS` and the
   never-worse calculator `loop.per_system_never_worse` itself.  That is why
   `lg_feuert` and `_LG_HIST_FORBID_TERMS` were lifted to module level on
   05.09 -- they were nested and thus unreachable from outside.  This project
   has already stumbled three times over reimplemented second copies (0.65 vs
   0.70 on the ligand bump, two multi-frame readers, six covalent radii for iron).

WHAT STILL CANNOT BE IMPORTED: THE COMPOSITION.  It stands
inline in `loop.main()` (:6952, :6956, :7012, :7050, :7057, :7133, :7248,
:7257, :7306) and is traced here line by line -- the only place
of this tool that is copied.  `--selbsttest` checks it against a
stored verdict whose gate was written by the same version.

TWO SOURCES, STRICTLY SEPARATE
    STORED       the `never_worse` numbers from the verdict.  They come from
                 the calculator AND the eye of its day -- only the FIRING RULE
                 is renewed, not the measurement.  Available for all 683.
    FRESH        `per_system_never_worse` runs anew over the existing
                 `rows_<label>_{off,on}.json`.  That renews the calculator (so
                 e.g. the determinism exception `_nd_base`), NOT the eye --
                 for that it needs `--revalidate`.  Possible only where both
                 arm files are still on disk.

⚠️ WHAT EVEN FRESH DOES NOT RENEW, and it decides too:
    `absolute_on_affected` (cleaner, hard_frame_frac_delta,
    existing_frames_proven_intact) ALWAYS comes from the stored verdict --
    it is computed over the ARCHIVES, not over the rows.
    If the block is missing, the verdict is INVALID (`absolute_unmessbar`),
    never "passed".  The same rule as everywhere in this gate.
⚠️ `control_values: null` is ambiguous -- either the control arm was not
    computable, or the verdict is OLDER than the control-arm rule (23.08.).
    Both get the STRICT, absolute reading here.  Fail-safe: it can prevent a
    landing, never invent one.  `--frisch` resolves the ambiguity
    where the reference rows are still there.

Usage:
    python harness/regate.py                 # all, only stored numbers
    python harness/regate.py --frisch        # also recompute, where rows exist
    python harness/regate.py --selbsttest    # composition against a fresh verdict
    python harness/regate.py --label X       # only one verdict, verbose
"""
import argparse
import collections
import json
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import loop                                                          # noqa: E402

RES = loop.RESULTS
_HIST_UEBER = []          # set by --hist-ref, otherwise the verdict's references


def schranken():
    """The three numbers of the gate, from the SAME environment with the SAME
    settings as `loop.main()` (:7160, :7198, :7108).  They stand there as literals
    in the body and cannot be imported; `--selbsttest` catches a deviation by
    recomputing a fresh verdict."""
    return {"min_sample": int(os.environ.get("LOOP_MIN_LANDING_SAMPLE", "5000")),
            "min_affected": int(os.environ.get("LOOP_MIN_LANDING_AFFECTED", "100")),
            "hist_min_n": int(os.environ.get("LOOP_HISTORIC_MIN_N", "100"))}


def historischer_block(eintraege, hist_min_n):
    """loop.py:7050 / :7057 / :7085-7133, rule for rule."""
    if not eintraege:
        return ["historic_ref_not_set"]
    block = []
    frisch = []                    # entries with blocked_by recomputed HERE
    for e in eintraege:
        r = e.get("ref")
        if not e.get("measured"):
            block.append(f"historic_unmeasurable[{r}]")
            # D2b: old verdicts do not carry `rows_vorhanden` -- then look here.
            # If the reference file exists, the intersection was empty (and not the
            # reference unread); only the first case may fall under the waiver.
            _e0 = dict(e)
            if "rows_vorhanden" not in _e0:
                _e0["rows_vorhanden"] = (Path(loop.RESULTS)/f"rows_{r}.json").exists()
            frisch.append(_e0)
            continue
        v = e.get("values") or {}
        cv = e.get("control_values")
        if cv is None:
            hb = [k for k in loop._LG_HIST_FORBID_TERMS if (v.get(k) or 0)]
        else:
            hb = [k for k in loop._LG_HIST_FORBID_TERMS
                  if (v.get(k) or 0) > (cv.get(k) or 0)]
        if int(e.get("n_intersection") or 0) < hist_min_n:
            hb = ["insufficient"]
        # D2 (07.09.2026): the waiver must rest on the blocking state computed HERE,
        # not on the stored one -- otherwise a floor would pass judgment on a verdict
        # that regate itself blocks.  The decision itself lives in loop.lg_boden_erlass,
        # so that it stays ONE rule and not two readers with two truths.
        _e2 = dict(e)
        _e2["blocked_by"] = hb
        frisch.append(_e2)
        block += [f"historic_{k}[{r}]" for k in hb]
    _erlass = loop.lg_boden_erlass(frisch, hist_min_n)
    if _erlass:
        _weg = ({f"historic_insufficient[{r}]" for r in _erlass}
                | {f"historic_unmeasurable[{r}]" for r in _erlass})
        block = [t for t in block if t not in _weg]
    return block


def tor(nw, absout, hist_eintraege, sample, sch):
    """The composition of the landing gate, traced from `loop.main()`.

    Returns: (blocked_by, ok, teile).  `ok` is character for character the
    formula of loop.py:7306 -- (improved OR stock proven intact)
    AND no blocking term except the waived `absolute_not_improved`."""
    nw = nw or {}
    block = [k for k in (loop._LG_FORBID_TERMS + loop._LG_FORBID_LOSS_TERMS)
             if loop.lg_feuert(nw, k)]                               # :6952
    if nw.get("quality_agg_regressed"):                              # :6956
        block.append("quality_agg_regressed")

    if not isinstance(absout, dict):
        improves, intact = False, None
        block.append("absolute_unmessbar")
    else:
        improves = (bool(absout.get("cleaner"))
                    or (absout.get("hard_frame_frac_delta") == 0))   # :7010
        intact = (absout.get("added") or {}).get("existing_frames_proven_intact")
    if not improves and intact is not True:                          # :7012
        block.append("absolute_not_improved")

    block += historischer_block(hist_eintraege, sch["hist_min_n"])

    if not isinstance(sample, dict):
        block.append("sample_unmessbar")
        n_comp = n_judged = 0
    else:
        n_comp = int(sample.get("n_compared") or 0)
        # :7226 -- judgment is on the INTERSECTION, not `affected`.
        n_judged = int(nw.get("n_intersection")
                       or sample.get("n_intersection") or 0)
        n_aff = int(sample.get("n_affected") or 0)
        if n_judged < sch["min_affected"]:                           # :7248
            block.append(
                f"affected_below_{sch['min_affected']}[n={n_judged}_von_{n_aff}]")
        if n_comp < sch["min_sample"]:                               # :7257
            block.append(f"sample_below_{sch['min_sample']}[n={n_comp}]")

    ok = bool((improves or intact is True)
              and not [k for k in block if k != "absolute_not_improved"])  # :7306
    return block, ok, {"improves_absolute": improves,
                       "stock_proven_intact": (intact is True),
                       "n_compared": n_comp, "n_judged": n_judged}


def hist_aus_verdikt(lg):
    """The per-reference entries, as they are stored."""
    hf = (lg or {}).get("historic_floor")
    if not isinstance(hf, dict):
        return []
    return [e for e in (hf.get("per_ref") or []) if isinstance(e, dict)]


def hist_frisch(refs, off_lbl, on_lbl):
    """Recompute the historic floor NEW -- including the control arm (:7080)."""
    eintr = []
    for r in refs:
        try:
            nwh = loop.per_system_never_worse(r, on_lbl)
        except Exception:
            nwh = None
        if nwh is None:
            eintr.append({"ref": r, "measured": False})
            continue
        try:
            nwc = loop.per_system_never_worse(r, off_lbl)
        except Exception:
            nwc = None
        eintr.append({"ref": r, "measured": True,
                      "n_intersection": nwh.get("n_intersection"),
                      "values": {k: nwh.get(k) for k in loop._LG_HIST_FORBID_TERMS},
                      "control_values": ({k: nwc.get(k)
                                          for k in loop._LG_HIST_FORBID_TERMS}
                                         if nwc is not None else None)})
    return eintr


def sachlich(term):
    """FORMAL means: healed with more evidence, not with better construction.
    The same two-part split as in `landing_margin_census.py` (28.08.)."""
    return not (term.startswith("sample_below_") or term.startswith("affected_below_")
                or term.startswith("historic_ref_not_set")
                or term.startswith("historic_unmeasurable")
                or term.startswith("historic_insufficient")
                or term in ("absolute_unmessbar", "sample_unmessbar",
                            "absolute_not_improved"))


def _sperrsysteme(nw, block):
    """Per blocking term, the refcodes that carry it -- from `<term>_refs`.

    Formal blockers (sample, historic floor) have no ref list; they
    appear with `None`, not with an empty list.  An empty list would mean
    "measured and nobody", `None` means "this question does not arise here"."""
    aus = {}
    for k in block:
        st = k.split("[")[0]
        roh = nw.get(f"{st}_refs")
        if roh is None:
            aus[k] = None
            continue
        rcs = []
        for e in roh:
            rc = e.get("rc") if isinstance(e, dict) else e
            if isinstance(rc, str):
                rcs.append(rc)
        aus[k] = sorted(set(rcs))
    return aus


def ein_verdikt(pfad, sch, frisch):
    lab = pfad.name[len("verdict_"):-len(".json")]
    try:
        d = json.loads(pfad.read_text())
    except Exception as e:
        return {"label": lab, "fehler": f"unlesbar: {e}"}
    lg = d.get("landing_gate") if isinstance(d.get("landing_gate"), dict) else {}
    absout = d.get("absolute_on_affected")
    sample = lg.get("sample")
    hist_gesp = hist_aus_verdikt(lg)

    b_g, ok_g, t_g = tor(d.get("never_worse"), absout, hist_gesp, sample, sch)
    # ⚠️ A MISSING GATE IS NOT A PASSED GATE -- and also not a worsened one.
    #   565 of the 683 verdicts are OLDER than the landing gate (04.08.2026); their
    #   `landing_gate` is missing entirely.  Whoever holds their empty blocker list
    #   against today's reads a `null -> value` as a worsening -- exactly the error
    #   I made on 04.09. at `donor-h-clus` (194 of 200 "effect", in truth 0 of 200:
    #   a switching event, no effect).  Therefore its OWN class, not a line in the comparison.
    erg = {"label": lab,
           "hatte_tor": bool(lg) and ("blocked_by" in lg),
           "ok_gespeichert_damals": bool(lg.get("ok")),
           "blocked_by_damals": list(lg.get("blocked_by") or []),
           "ok_heute_gespeicherte_zahlen": ok_g,
           "blocked_by_heute_gespeicherte_zahlen": b_g,
           "teile_gespeichert": t_g,
           "quelle_frisch": None}

    if frisch:
        off_lbl, on_lbl = f"{lab}_off", f"{lab}_on"
        if (RES / f"rows_{off_lbl}.json").exists() and (RES / f"rows_{on_lbl}.json").exists():
            try:
                nw_f = loop.per_system_never_worse(off_lbl, on_lbl)
            except Exception as e:
                nw_f = None
                erg["frisch_fehler"] = str(e)
            if nw_f is not None:
                # --hist-ref: compute the floor against a DIFFERENT reference, without
                # a rebuild.  A floor with n_intersection 5 says nothing about the lever,
                # only about the reference (lesson 27.08.).  Whether a second reference
                # carries it is a question to existing rows -- not a measurement that costs a run.
                refs = (_HIST_UEBER if _HIST_UEBER
                        else [e.get("ref") for e in hist_gesp if e.get("ref")])
                hist_f = hist_frisch(refs, off_lbl, on_lbl) if refs else []
                b_f, ok_f, t_f = tor(nw_f, absout, hist_f, sample, sch)
                erg.update({"quelle_frisch": "rows",
                            "ok_heute_frisch": ok_f,
                            "blocked_by_heute_frisch": b_f,
                            "teile_frisch": t_f,
                            "historischer_boden_frisch": hist_f,
# ⚠️ NOT THE NUMBER, THE SYSTEMS.  "poly_cshm_regressed = 1"
                            #    does not say WHICH system blocks -- and exactly that
                            #    decides whether a blocker is a structural defect or an
                            #    instrument artefact (pairgate6k hung on ONE
                            #    non-deterministic system).  Every term carries its
                            #    `<term>_refs` list; here it is written along.
                            "sperrsysteme": _sperrsysteme(nw_f, b_f),
                            "never_worse_ok_frisch": nw_f.get("never_worse_ok")})
            else:
                erg["quelle_frisch"] = "rows_unlesbar"
        else:
            erg["quelle_frisch"] = "keine_rows"
    return erg


def bericht(erg, sch, frisch, aus):
    zeilen = []
    P = zeilen.append
    P("=" * 78)
    P("DAS HEUTIGE LANDETOR UEBER ALLE GESPEICHERTEN VERDIKTE")
    P(f"  Zeit: {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}")
    P(f"  Schranken: n_compared >= {sch['min_sample']} · n_intersection >= "
      f"{sch['min_affected']} · historischer Boden n >= {sch['hist_min_n']}")
    P(f"  Verdikte gelesen: {len(erg)}")
    P("=" * 78)

    lesbar = [e for e in erg if "fehler" not in e]
    P(f"unlesbar: {len(erg) - len(lesbar)}")

    # ⚠️ TWO CLASSES, STRICTLY SEPARATED.  Only those who had a landing gate THEN can
    #    stand better or worse today.  The rest are judged for the FIRST time --
    #    a measurement, not a change.
    mit_tor = [e for e in lesbar if e.get("hatte_tor")]
    ohne_tor = [e for e in lesbar if not e.get("hatte_tor")]
    damals = sum(1 for e in mit_tor if e["ok_gespeichert_damals"])
    heute = sum(1 for e in lesbar if e["ok_heute_gespeicherte_zahlen"])
    heute_mit = sum(1 for e in mit_tor if e["ok_heute_gespeicherte_zahlen"])
    P("")
    P("── (1) DAS URTEIL, GESPEICHERTE ZAHLEN + HEUTIGE REGEL ──────────────────")
    P(f"  Verdikte MIT gespeichertem Landetor : {len(mit_tor)}   (vergleichbar)")
    P(f"  Verdikte OHNE Landetor              : {len(ohne_tor)}   (aelter als das")
    P("                                        Tor, 04.08.2026 -- ERSTMESSUNG,")
    P("                                        keine Verschlechterung)")
    P(f"  landete DAMALS (von den {len(mit_tor)} vergleichbaren)  : {damals}")
    P(f"  landet HEUTE   (von den {len(mit_tor)} vergleichbaren)  : {heute_mit}")
    P(f"  landet HEUTE   (ueber ALLE {len(lesbar)})              : {heute}")

    # ⚠️ THREE ARTEFACTS THAT READ LIKE A WORSENING -- all three happened on
    #    the first run of this tool and are excluded here:
    #    (a) RENAMED.  `affected_below_100[n=9]` is called since 26.08.
    #        `affected_below_100[n=9_von_9]`.  Same blocking reason, other text.
    #        ⇒ the STEM before the bracket is compared, the bracket only reports.
    #    (b) NOT COMPUTABLE.  `absolute_unmessbar` / `sample_unmessbar` mean
    #        "the file does not carry the block", not "the run is worse".
    #        ⇒ its own class, never in `schlechter`.
    #    (c) A MISSING GATE (above, `hatte_tor`).
    #    Without (a)+(b) the first run reported 75 worsenings; truly there are
    #    fewer.  Exactly the error class of 04.09.: a switching event that
    #    reads like an effect.
    def _stamm(k):
        return k.split("[")[0]

    UNMESSBAR = {"absolute_unmessbar", "sample_unmessbar"}
    besser, schlechter, gleich, unrechenbar = [], [], [], []
    for e in mit_tor:
        a = {_stamm(k) for k in e["blocked_by_damals"]}
        b = {_stamm(k) for k in e["blocked_by_heute_gespeicherte_zahlen"]}
        e["_neu"] = sorted(b - a - UNMESSBAR)
        e["_weg"] = sorted(a - b)
        e["_unmess"] = sorted((b & UNMESSBAR) - a)
        if e["_neu"]:
            schlechter.append(e)
        elif e["_weg"]:
            besser.append(e)
        elif e["_unmess"]:
            unrechenbar.append(e)
        else:
            gleich.append(e)
    P(f"  Blockerliste WENIGER geworden : {len(besser)}")
    P(f"  Blockerliste MEHR geworden    : {len(schlechter)}   <- die, die dabei "
      f"schlechter dastehen")
    P(f"  unveraendert                  : {len(gleich)}")
    P(f"  aus der Datei nicht rechenbar : {len(unrechenbar)}   (alter Verdiktaufbau,")
    P("                                   kein Urteil ueber die Konstruktion)")

    if besser:
        P("")
        P("  ✅ WENIGER BLOCKER, jeder einzeln:")
        for e in sorted(besser, key=lambda x: x["label"]):
            P(f"     {e['label']:<34} - {', '.join(e['_weg'])}"
              + (f"   (nicht rechenbar: {', '.join(e['_unmess'])})"
                 if e["_unmess"] else ""))

    if schlechter:
        P("")
        P("  ⚠️ SCHLECHTER GEWORDEN, jeder einzeln (Nutzerbedingung 04.09.):")
        for e in sorted(schlechter, key=lambda x: x["label"]):
            P(f"     {e['label']:<34} + {', '.join(e['_neu'])}"
              + (f"   (dafuer weg: {', '.join(e['_weg'])})" if e["_weg"] else "")
              + (f"   (nicht rechenbar: {', '.join(e['_unmess'])})"
                 if e["_unmess"] else ""))
    P("")
    P("── (2) WAS HEUTE NOCH SPERRT ────────────────────────────────────────────")
    zaehl = collections.Counter()
    for e in lesbar:
        for k in e["blocked_by_heute_gespeicherte_zahlen"]:
            zaehl[k.split("[")[0]] += 1
    for k, n in zaehl.most_common(30):
        P(f"     {n:>4}  {k}")

    P("")
    P("── (3) DIE NAECHSTEN AN DER LANDUNG ─────────────────────────────────────")
    P("     SACHLICHE Blocker = Konstruktion/Qualitaet.  FORMALE = zu wenig")
    P("     Evidenz; die heilt ein groesserer Pool, nicht ein besserer Bau.")
    # ⛔ A ZERO WITHOUT EVIDENCE IS NO CLOSENESS.  The first run put
    #    `carbonylCO` at the top with n_verglichen=0 -- a run that measured
    #    nothing also has nothing to lose.  The same lesson as on 28.08. in
    #    `landing_margin_census.py`, only sharper: ONLY those ranked who meet
    #    the gate's own width threshold.
    breit = [e for e in lesbar
             if e["teile_gespeichert"]["n_compared"] >= sch["min_sample"]]
    P(f"     Verdikte mit landefaehiger BREITE (n_verglichen >= "
      f"{sch['min_sample']}): {len(breit)} von {len(lesbar)}")
    rang = []
    for e in breit:
        b = e["blocked_by_heute_gespeicherte_zahlen"]
        s = [k for k in b if sachlich(k)]
        f = [k for k in b if not sachlich(k)]
        rang.append((len(s), len(f), e["label"], s, f, e["teile_gespeichert"]))
    rang.sort(key=lambda r: (r[0], r[1]))
    for ns, nf, lab, s, f, t in rang[:25]:
        P(f"     {ns} sachlich / {nf} formal  {lab:<30} "
          f"n_verglichen={t['n_compared']} n_geurteilt={t['n_judged']}")
        if s:
            P(f"           sachlich: {', '.join(s)}")
        if f:
            P(f"           formal  : {', '.join(f)}")

    if frisch:
        mit = [e for e in lesbar if e.get("quelle_frisch") == "rows"]
        P("")
        P("── (4) FRISCH NACHGERECHNET (rows beider Arme vorhanden) ────────────────")
        P(f"  nachgerechnet: {len(mit)} von {len(lesbar)}   "
          f"(ohne Zeilen: {sum(1 for e in lesbar if e.get('quelle_frisch') == 'keine_rows')})")
        f_ok = sum(1 for e in mit if e.get("ok_heute_frisch"))
        P(f"  landet frisch gerechnet: {f_ok}")
        kipp = [e for e in mit
                if bool(e.get("ok_heute_frisch")) != bool(e["ok_heute_gespeicherte_zahlen"])]
        P(f"  Urteil kippt gegenueber den gespeicherten Zahlen: {len(kipp)}")
        for e in sorted(kipp, key=lambda x: x["label"]):
            P(f"     {e['label']:<34} gespeichert={e['ok_heute_gespeicherte_zahlen']} "
              f"-> frisch={e.get('ok_heute_frisch')}")
        f_rang = []
        for e in mit:
            b = e.get("blocked_by_heute_frisch") or []
            f_rang.append((len([k for k in b if sachlich(k)]),
                           len([k for k in b if not sachlich(k)]), e["label"], b))
        f_rang.sort(key=lambda r: (r[0], r[1]))
        P("")
        P("  DIE NAECHSTEN, FRISCH GERECHNET:")
        for ns, nf, lab, b in f_rang[:20]:
            P(f"     {ns} sachlich / {nf} formal  {lab:<30} {', '.join(b) if b else '-'}")

        # ── (5) HOW MANY SYSTEMS DOES EACH BLOCKING TERM CARRY? ─────────────
        # ⚠️ A NUMBER IS NOT A FINDING.  `poly_cshm_regressed = 1` and
        #    `poly_cshm_regressed = 340` are the same word and two completely
        #    different situations.  pairgate6k hung on ONE system, and that one
        #    was non-deterministic -- an instrument artefact, not a structural defect.
        #    Only the system count says whether a determinism measurement at the
        #    blocker (LOOP_DET_ON_BLOCKERS) can even reach the run.
        P("")
        P("── (5) SPERRTERME MIT IHRER SYSTEMZAHL (breite Laeufe, frisch) ─────────")
        P("     duenne Sperren (1-3 Systeme) sind Kandidaten fuer eine Nachschau,")
        P("     dicke sind Konstruktion.  Formale Terme tragen keine Refliste.")
        _breit_lbl = {e["label"] for e in breit}
        for ns, nf, lab, b in f_rang:
            if lab not in _breit_lbl or not b:
                continue
            e = next(x for x in mit if x["label"] == lab)
            sp = e.get("sperrsysteme") or {}
            duenn = sum(1 for k in b
                        if sachlich(k) and isinstance(sp.get(k), list)
                        and 1 <= len(sp[k]) <= 3)
            P(f"     {lab:<28} {ns} sachlich / {nf} formal"
              + (f"   davon {duenn} auf 1-3 Systemen" if duenn else ""))
            for k in b:
                v = sp.get(k)
                if v is None:
                    P(f"           {k:<42} (formal, keine Refliste)")
                else:
                    P(f"           {k:<42} {len(v):>4} Systeme"
                      + (f": {', '.join(v[:8])}" if len(v) <= 8 else
                         f": {', '.join(v[:8])} ..."))

        # ── (6) THE REPEAT OFFENDERS ─────────────────────────────────────────
        # ⛔ THIS IS THE QUESTION THE SINGLE TABLE DOES NOT ASK.  Do the
        #    23 wide runs block at 23 different harms -- or always at the
        #    SAME systems?  A system that blocks FIVE independent axes is, with
        #    much higher probability an instrument or system artefact than five
        #    independent construction errors.
        #    Evidence case: TMC125903 blocked `pairgate6k` -- and was non-deterministic.
        # ⚠️ THIS IS A SUSPICION, NOT A FINDING.  Frequency is not a cause
        #    (own lesson 27.08.).  The list says WHERE the follow-up begins --
        #    LOOP_DET_ON_BLOCKERS measures whether it is noise; everything else
        #    needs the WHY.
        _wt_laeufe, _wt_terme = collections.Counter(), collections.Counter()
        _wt_wo = collections.defaultdict(set)
        for e in mit:
            if e["label"] not in _breit_lbl:
                continue
            sp = e.get("sperrsysteme") or {}
            _hier = collections.Counter()
            for k, v in sp.items():
                if v is None or not sachlich(k):
                    continue
                for rc in v:
                    _hier[rc] += 1
                    _wt_wo[rc].add(e["label"])
            for rc, n in _hier.items():
                _wt_laeufe[rc] += 1
                _wt_terme[rc] += n
        P("")
        P("── (6) DIE WIEDERHOLUNGSTAETER ueber die breiten Laeufe ─────────────────")
        P(f"     {len(_wt_laeufe)} verschiedene Systeme tragen ALLE sachlichen Sperren")
        P(f"     der {len(_breit_lbl)} breiten Laeufe zusammen.")
        _rang6 = sorted(_wt_laeufe, key=lambda rc: (-_wt_laeufe[rc], -_wt_terme[rc], rc))
        P("     Laeufe · Terme · System · wo")
        for rc in _rang6[:25]:
            P(f"     {_wt_laeufe[rc]:>3}  {_wt_terme[rc]:>3}   {rc:<10} "
              f"{', '.join(sorted(_wt_wo[rc])[:6])}"
              + (" ..." if len(_wt_wo[rc]) > 6 else ""))
        _einmal = sum(1 for rc in _wt_laeufe if _wt_laeufe[rc] == 1)
        P(f"     nur in EINEM Lauf: {_einmal} von {len(_wt_laeufe)} "
          f"({100.0*_einmal/max(1,len(_wt_laeufe)):.0f} %)")

    P("")
    P("⚠️ WAS DIESE ZAHLEN NICHT SIND.  Kein Verdikt wird hier NEU GESCHRIEBEN.")
    P("   `absolute_on_affected` kommt immer aus der Datei (es haengt an den")
    P("   Archiven), und das AUGE bleibt das des jeweiligen Laufs -- dafuer gibt")
    P("   es `--revalidate`.  Wer landen will, laesst den Kandidaten durch den")
    P("   Pfad, dem das Urteil gehoert; das hier sagt nur, WEN es lohnt.")
    txt = "\n".join(zeilen)
    Path(aus).write_text(txt + "\n")
    print(txt)


def selbsttest(sch):
    """Check the copied COMPOSITION against a verdict written by the
    current version: the same blocked_by set, the same ok.
    If the test fails, this tool is the second truth its own
    header warns about."""
    kand = sorted(RES.glob("verdict_*.json"), key=lambda p: p.stat().st_mtime,
                  reverse=True)[:12]
    n_ok = n_ab = 0
    for p in kand:
        d = json.loads(p.read_text())
        lg = d.get("landing_gate")
        if not isinstance(lg, dict) or "blocked_by" not in lg:
            continue
        b, ok, _ = tor(d.get("never_worse"), d.get("absolute_on_affected"),
                       hist_aus_verdikt(lg), lg.get("sample"), sch)
        gleich = (sorted(b) == sorted(lg.get("blocked_by") or [])
                  and ok == bool(lg.get("ok")))
        print(f"  {'OK  ' if gleich else 'AB  '}{p.name}")
        if not gleich:
            n_ab += 1
            print(f"      file : {sorted(lg.get('blocked_by') or [])}  ok={lg.get('ok')}")
            print(f"      new   : {sorted(b)}  ok={ok}")
        else:
            n_ok += 1
    print(f"\n  same={n_ok}  deviating={n_ab}")
    print("  ⚠️ Deviations at OLD verdicts are EXPECTED -- they carry the gate")
    print("     of their day.  Only the YOUNGEST must not deviate.")
    return 0 if n_ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--frisch", action="store_true",
                    help="where both rows files exist, recompute never-worse anew")
    ap.add_argument("--selbsttest", action="store_true")
    ap.add_argument("--label", default=None, help="only this one verdict")
    ap.add_argument("--hist-ref", default=None,
                    help="comma-separated: compute the historic floor against THESE references "
                         "instead of the ones stored in the verdict (only with --frisch)")
    ap.add_argument("--aus", default=None)
    a = ap.parse_args()
    sch = schranken()
    global _HIST_UEBER
    _HIST_UEBER = [r.strip() for r in (a.hist_ref or "").split(",") if r.strip()]

    if a.selbsttest:
        return selbsttest(sch)

    dateien = (sorted(RES.glob(f"verdict_{a.label}.json")) if a.label
               else sorted(RES.glob("verdict_*.json")))
    if not dateien:
        print("no verdicts found")
        return 2
    erg = []
    for i, p in enumerate(dateien, 1):
        erg.append(ein_verdikt(p, sch, a.frisch))
        if a.frisch and i % 25 == 0:
            print(f"[regate] {i}/{len(dateien)} ...", file=sys.stderr, flush=True)

    stempel = time.strftime("%Y_%m_%d", time.gmtime())
    # ⛔ A SINGLE-LABEL RUN MUST NOT OVERWRITE THE FULL RUN (05.09.2026).
    #    `--label stereoff6k` wrote into the SAME file as the run over all 683 --
    #    afterwards it held ONE entry, and the evaluation of the full run read a
    #    file with 1 instead of 683 lines.  Noticed because a jq query over all
    #    blocking terms reported NULL hits: a zero that looked like a finding.
    #    Standing rule: never overwrite, new name.
    _teil = f"_{a.label}" if a.label else ""
    aus = a.aus or str(RES / f"regate_{stempel}{'_frisch' if a.frisch else ''}{_teil}.txt")
    (RES / f"regate_{stempel}{'_frisch' if a.frisch else ''}{_teil}.json").write_text(
        json.dumps(erg, indent=1, default=str))
    if a.label:
        print(json.dumps(erg, indent=1, default=str))
        return 0
    bericht(erg, sch, a.frisch, aus)
    return 0


if __name__ == "__main__":
    sys.exit(main())
