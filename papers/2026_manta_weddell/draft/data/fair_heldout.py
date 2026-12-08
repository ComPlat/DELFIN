#!/usr/bin/env python3
"""fair_heldout.py -- the fair comparison of all tools on the held-out set, one judge (block `stage1_fair` of
final_inputs.yaml, keys si.fair.*, tables data/tables/si_fair_*.csv).  Called by si_analyses.py (analysis
`stage1_fair`); runs whenever the inputs exist and marks every tool without its final reading as pending.

The rules are the pre-registered ones (agent_workspace/VORREGISTRIERUNG_PAPER_2026_10_28.md and addenda 1-7);
nothing here chooses by a result.

Reading per tool (addendum 6): rows_RVF_<label>_nt6.json (main reading + re-read of the systems the judge left
  unread) when it exists; otherwise the tool is pending.  A tool may be allowed the main reading (`provisional:
  true`, only for MANTA until its re-read exists); its numbers then carry status 'provisional'.
Clean frame (primary endpoint 2): no hard finding of the judge (rows fv_frame_types, mapped from archive frames to
  the judge's byte-distinct frames as distinkt.py does) AND no severe class of the probe; a frame the probe skipped
  or the judge did not read is not clean (distinkt.dk_flags, reused).
Per molecule, best frame against best frame: every endpoint is a property of a system's best frame(s); the unit is
  one molecule (RDKit canonical SMILES, data/per_molecule.py; the held-out set is SMILES-deduplicated, so normally
  one entry = one molecule).
Endpoints (per system; a tool that built nothing, timed out or was not admissible scores 0 where the system is
  determinable):
  clean            >= 1 clean frame (primary 2)
  k2_le_<t>        >= 1 clean frame whose largest |d M-L| against the crystal is <= t (primary 1, M-L part,
                   t = 0.03 / 0.05 / 0.08 / 0.10; determinable when any tool's probe maps crystal M-D).  The
                   registered angle condition (5 degrees, same frame) is not in the per-frame readings; it is
                   measured afterwards on every system that meets the distance part (k2_registered.py, 24.11.2026,
                   endpoint k2_005_reg = the registered K2); the older upper bound k2_le_0.05 AND best
                   coordination-angle deviation <= 5 on possibly another frame stays as k2_005_ang_ub.
  iso              crystal isomer built (primary 3, judge field ccdc_isomer_realized; determinable when any
                   tool's reading determines it)
  isocov           meaningful isomers built: min(built, expected) / expected per molecule (primary 3, judge's
                   isomer theory; expected = the most frequent count over the tools' readings)
  f0_df, f0_df_nobnd   first frame defect-free (addendum 1): frame 0 clean AND no severe unit of the
                   crystal-calibrated geometry audit (pi, mpl, dang, hyb, con, bnd), and without bnd
  first k (addendum 4, frame-count-neutral): clean_k<k>, k2_005_k<k> on each tool's first k frames (k = 1, 3, 10)
  distinct         distinct clean frames (primary 2, addendum 7): distinkt.py thr 0.40 on at most the first
                   1 000 clean frames (DK_MAX_FRAMES=1000); a capped system is a lower bound, counted per tool
Denominators (addenda 5, 6 and the Methods):
  no crystal       held-out systems without a cleaned crystal (clean_v2 or the CSD-fetched cache) cannot be judged
                   against the crystal: out of every denominator, counted once
  formula          systems whose crystal formula differs from the input (judge status formula_mismatch; a property
                   of the system, the same for every tool): out of every denominator, counted once
  common           admissible for every tool, not class B, not rxembed-dative-only, judgeable, read for every tool
  common_strict    common + the systems that are unread for some tool; unread = no clean frame (strictest reading)
  own              per tool: its admissible judgeable systems without class B, minus its unread systems
  own_strict       own + its unread systems as failures
  rx_dative_only   the 607 systems rxembed receives through the dative form only (separate, all tools)
  class_b          faulty source SMILES (separate for all tools incl. MANTA)
  seen / unseen    common systems MANTA built and read during development (10 022 entries) / the rest
  common_without_h_short  common without the inputs that carry fewer hydrogens than the crystal formula (robustness)
  common_graph_eq_ref  common restricted to inputs whose graph equals the published crystal graph (external xyz2mol
                   check; robustness against errors of the input set itself)
  common_without_mace  NOT registered, secondary: the common rule without the two epic-MACE runs (epic-MACE
                   accepts only octahedral and square-planar centres, so the registered common set is that domain)
Statistics: 95 % percentile bootstrap (2000, seed 12) clustered by CSD family (refcode root): per-system values
  are summed per family and the families resampled (paired_bootstrap.compare_tools on the family table, one
  replicate set for all tools), paired differences MANTA - tool on the same families; McNemar (exact binomial) on
  the discordant systems.
Private caches (per refcode) go to {private}/fair_cache/; tables carry aggregates only.
"""
from __future__ import annotations

import csv
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import paired_bootstrap as PB  # noqa: E402
import paper_inputs as PI  # noqa: E402

DIGEST_VERSION = 6                       # 4: first-frame endpoints in the emitted order (emit_map), 20.11.2026; 6: hard types per system (ty)
TOOL_ORDER = ("manta", "architector", "architector_norelax", "molsimplify", "mace", "mace_ext", "mecobi",
              "mecobi_norelax", "molassembler", "rxembed")
FAIR_NAME = {"manta": "MANTA", "architector": "Architector", "architector_norelax": "Architector (no relaxation)",
             "molsimplify": "molSimplify", "mace": "epic-MACE", "mace_ext": "epic-MACE (extended)",
             "mecobi": "MeCoBi", "mecobi_norelax": "MeCoBi (no relaxation)", "molassembler": "Molassembler",
             "rxembed": "rxembed"}
BUILT = ("ok", "partial")               # addendum 5, 1a: a partial run (some geometries finished) counts as built
K2_T = (0.03, 0.05, 0.08, 0.10)
FIRST_K = (1, 3, 10)
NO_CLEAN = 99.0                          # best clean M-L of a system without a clean frame with crystal M-D
MAIN = ("clean", "k2_005", "k2_005_reg", "iso", "isocov", "f0_df", "f0_df_nobnd", "distinct")
REG = ("k2_005_reg", "k2_005_reg_len", "k2_005_reg_judge")   # registered K2 with the angle on the same frame (k2_registered.py)


def _tkey(t):
    return f"{t:.2f}".replace(".", "")                                     # 0.05 -> '005'


# ============================================================================ inputs
def fair_cfg(cfg):
    return cfg.get("stage1_fair") or {}


# Element-order fix of the geometry probe (rw_probe.py, 01.12.2026): before it, the probe mapped only the frames in the
# atom order of a system's frame 0 and marked every other frame {"skip": "elements"}, which counted as never clean
# (archives that mix two atom orders: MANTA, MeCoBi, epic-MACE).  The re-run with the fix is
# probe_<L>_fixel_ccdc_.jsonl next to the original; a label whose original has no such skip keeps its original
# (identical by construction).  probe_element_skips() makes every reader refuse a probe file with an element skip.
PROBE_FIXEL = "fixel"
_ELEMENT_SKIP = '"skip": "elements"'


def probe_path(ext, label):
    """probe file of a label: the re-run with the element-order fix when present, else the original run."""
    if not ext:
        return None
    p = os.path.join(ext, f"probe_{label}_{PROBE_FIXEL}_ccdc_.jsonl")
    return p if PI.input_exists(p) else os.path.join(ext, f"probe_{label}_ccdc_.jsonl")


def probe_element_skips(line, path):
    """raise on a probe line with a frame skipped for element order (a probe run before the fix)."""
    if _ELEMENT_SKIP in line:
        raise SystemExit(f"FATAL: {os.path.basename(path)} skips frames for element order (probe before the fix of "
                         "01.12.2026): re-run rw_probe.py and name the output probe_<label>_fixel_ccdc_.jsonl")


def rows_choice(results, label, provisional_ok, partial=None, rows_dir=None):
    """(path, reading) -- reading 'nt6' (final), 'main' (provisional), 'partial' (provisional: the chunks of a
    main reading still running, merged; config key rows_partial) or 'pending'.

    rows_dir (config key stage1_fair.rows_dir, 27.11.2026): the final reading with the judge's SMILES source
    corrected, rows_RVF_<label>_smv2.json (the _nt6 rows with every affected system re-read with the Batch_v2
    SMILES the tools were built from; REVIEW_2026_11_24/smiles_source/make_rows_v2.py).  Used when present;
    it is a final reading ('nt6').  The other name keeps the distinct counts and K2 caches of the old rows stale."""
    if rows_dir:
        sm = os.path.join(rows_dir, f"rows_RVF_{label}_smv2.json")
        if PI.input_exists(sm) and os.path.getsize(sm) > 2:
            return sm, "nt6"
    nt6 = os.path.join(results, f"rows_RVF_{label}_nt6.json")
    if PI.input_exists(nt6) and os.path.getsize(nt6) > 2:
        return nt6, "nt6"
    base = os.path.join(results, f"rows_RVF_{label}.json")
    if provisional_ok and PI.input_exists(base):
        return base, "main"
    if provisional_ok and partial and PI.input_exists(partial):
        return partial, "partial"
    return None, "pending"


def read_ids_smiles(path):
    out = {}
    for ln in open(path):
        s = ln.strip()
        if s:
            rid, _, smi = s.replace("|", ";").partition(";")
            out[rid.strip()] = smi.strip()
    return out


def has_crystal(rid, dirs):
    return any(os.path.exists(os.path.join(d, rid + ".xyz")) for d in dirs)


def molecule_keys(smiles, cache):
    """{refcode: canonical SMILES} (per_molecule.canonical_smiles), cached privately."""
    if os.path.exists(cache):
        d = json.load(open(cache))
        if set(d) == set(smiles):
            return d
    import per_molecule as PM
    d = {rid: PM.canonical_smiles(s)[0] for rid, s in smiles.items()}
    json.dump(d, open(cache, "w"))
    return d


def load_lists(fc, ids):
    """class B (registered 323), rxembed dative-only (607), seen (10 022) -- sets of held-out refcodes."""
    out = {"class_b": set(), "class_b_classified": set(), "rx_dative_only": set(), "seen": set(), "h_short": set(), "graph_eq_ref": set(), "graph_ref_ok": set()}
    # inputs with fewer hydrogens than the formula of the crystal's heaviest fragment (Methods: 155 of the input set)
    p = fc.get("h_short")
    if PI.input_exists(p):
        for r in csv.DictReader(open(p), delimiter="\t"):
            if r["rid"] in ids and int(r.get("h_lost") or 0) > 0:
                out["h_short"].add(r["rid"])
            # input graph equals the published crystal graph (external xyz2mol check, valid reference only)
            if r["rid"] in ids and r.get("ref_ok") == "1":
                out["graph_ref_ok"].add(r["rid"])
                if r.get("input_eq_ref_conn") == "1":
                    out["graph_eq_ref"].add(r["rid"])
    p = fc.get("class_b")
    if PI.input_exists(p):
        adm_ref = {}
        ar = fc.get("class_b_admissible_ref")
        if PI.input_exists(ar):
            adm_ref = json.load(open(ar))
        for r in csv.DictReader(open(p), delimiter="\t"):
            if r.get("class") == "B" and r["refcode"] in ids:
                out["class_b_classified"].add(r["refcode"])
                # registered count (addendum 5): the class-B systems the converter could not express
                if not adm_ref or adm_ref.get(r["refcode"]) == "not_expressible":
                    out["class_b"].add(r["refcode"])
    p = fc.get("rx_input")
    if PI.input_exists(p):
        for ln in open(p):
            f = ln.rstrip("\n").split("\t")
            if len(f) > 1 and f[1] == "rasmussen_dative" and f[0] in ids:
                out["rx_dative_only"].add(f[0])
    rx = re.compile(r"^([A-Z]{6}(?:\d{2})?)\b")
    for p in fc.get("seen_pools") or []:
        if PI.input_exists(p):
            for ln in open(p, errors="ignore"):
                m = rx.match(ln.strip())
                if m and m.group(1) in ids:
                    out["seen"].add(m.group(1))
    return out


# ============================================================================ per-system digest (cached)
def _small_row(r):
    if r.get("n_frames") is None:
        return {"status": r.get("status") or "no_frames"}
    return {k: r.get(k) for k in ("n_frames", "n_hard_frames", "fv_frame_types", "ccdc_isomer_realized",
                                  "n_isomers_built", "n_isomers_theory", "coord_angle_best_maxdev")}


def _small_probe(p, severe):
    fr = []
    for f in p.get("frames") or []:
        g = {"k": f.get("k")}
        if "skip" in f:
            g["skip"] = 1
        for c in severe:
            if f.get(c):
                g[c] = True
        if f.get("ml_dev"):
            g["ml"] = max(abs(x[0]) for x in f["ml_dev"])
        fr.append(g)
    return {"frames": fr}


def _eye_idx_job(path):
    """archive frame -> judge frame (the judge reads each byte-identical atom block once), as distinkt.py."""
    import distinkt as DK
    try:
        fr = DK.dk_read_frames(path)
    except Exception:
        return path, None
    first, idx = {}, []
    for _l, _e, _X, blk in fr:
        if blk not in first:
            first[blk] = len(first)
        idx.append(first[blk])
    return path, idx


def _best_ml(fl, prow, idx=None):
    """best clean max|d M-L| over the frames idx (canonical indices; None = all frames); None = no frame with
    crystal M-D; NO_CLEAN = none clean."""
    pf = {int(f["k"]): f for f in prow.get("frames") or [] if f.get("k") is not None}
    vals, any_ml = [], False
    for i in (range(len(fl)) if idx is None else idx):
        if i >= len(fl):
            continue
        f = fl[i]
        g = pf.get(i)
        if g is None or "ml" not in g:
            continue
        any_ml = True
        if f[2]:
            vals.append(g["ml"])
    if not any_ml:
        return None
    return min(vals) if vals else NO_CLEAN


def build_digest(label, rows_p, probe_p, audit_p, results, ids, scripts, cache_dir, workers=12, emit_p=None):
    """{refcode: compact record} for one tool on the held-out ids; cached against the input files' size/mtime.

    Per-frame flags are indexed in the order of the canonical archive the judge read (md5-sorted, not the
    tool's order).  The first-frame endpoints use the EMITTED order: emit_p (data/emit_map.py) gives, per
    system, the canonical index of each of the first emitted frames; without it they are not determinable."""
    sys.path.insert(0, scripts)
    import distinkt as DK
    stamp = [[os.path.basename(p), os.path.getsize(p), int(os.path.getmtime(p))]
             for p in (rows_p, probe_p, audit_p, emit_p) if PI.input_exists(p)]
    emit = json.load(open(emit_p))["map"] if PI.input_exists(emit_p) else {}
    cache = os.path.join(cache_dir, f"fair_digest_{label}.json")
    if os.path.exists(cache):
        try:
            d = json.load(open(cache))
            if d.get("version") == DIGEST_VERSION and d.get("stamp") == stamp and d.get("n_ids") == len(ids):
                return d["sys"]
        except Exception:
            pass
    print(f"[fair] digest {label}: reading {os.path.basename(rows_p)}", flush=True)
    R = json.load(open(rows_p))
    R = list(R.values()) if isinstance(R, dict) else R
    rows = {r["refcode"]: _small_row(r) for r in R if isinstance(r, dict) and r.get("refcode") in ids}
    del R
    probe = {}
    if PI.input_exists(probe_p):
        rx = re.compile(r'\{"rid": ?"([^"]+)"')
        for ln in open(probe_p):
            m = rx.match(ln)
            if m and m.group(1) in ids:
                probe_element_skips(ln, probe_p)
                probe[m.group(1)] = _small_probe(json.loads(ln), DK.SEVERE)
    audit = {}
    if PI.input_exists(audit_p):
        for ln in open(audit_p):
            a = json.loads(ln)
            if a.get("rid") in ids:
                f0 = (a.get("frames") or [{}])[0]
                audit[a["rid"]] = {"st": a.get("st"), "sev": f0.get("sev") if a.get("st") == "ok" else None}
    arch = os.path.join(results, f"archive_{label}")
    need = [rid for rid, r in rows.items() if "n_frames" in r and rid in probe
            and r["n_frames"] != len(probe[rid]["frames"])]
    eidx = {}
    if need:
        with Pool(max(1, min(workers, 16))) as pl:
            for p, idx in pl.imap_unordered(_eye_idx_job, [os.path.join(arch, r + ".xyz") for r in need], chunksize=4):
                eidx[os.path.basename(p)[:-4]] = idx
    out = {}
    for rid in sorted(set(rows) | set(probe) | set(audit)):
        r, p = rows.get(rid), probe.get(rid)
        rec = {"row": None if r is None else ("read" if "n_frames" in r else r.get("status")),
               "pr": p is not None, "nf": len(p["frames"]) if p else None}
        if r is not None and "n_frames" in r:
            nf = rec["nf"] if rec["nf"] is not None else r["n_frames"]
            fl = DK.dk_flags(r, p, nf, eidx.get(rid))
            clean = [i for i, f in enumerate(fl) if f[2]]
            eclean = [i for i, f in enumerate(fl) if f[0] is False]
            em = [j for j in (emit.get(rid) or []) if j < len(fl)]
            # first clean frame and frame 0 in the EMITTED order (fc = emitted position, < KMAX of emit_map)
            fc = next((pos for pos, j in enumerate(em) if fl[j][2]), None)
            rec.update(ne=r["n_frames"], nh=r.get("n_hard_frames") or 0, iso=r.get("ccdc_isomer_realized"),
                       nib=r.get("n_isomers_built"), nit=r.get("n_isomers_theory"),
                       ang=r.get("coord_angle_best_maxdev"), ncl=len(clean), fc=fc,
                       fce=eclean[0] if eclean else None, f0c=bool(em and fl[em[0]][2]),
                       emok=rid in emit)   # no probe frames (graph not matched): judged, nothing clean
            # hard judge types present in >= 1 frame (failure profile per tool, 22.11.2026)
            rec["ty"] = sorted({ty for tys in (r.get("fv_frame_types") or []) for ty in (tys or [])})
            pp = p or {"frames": []}
            rec["b"] = {str(k): (_best_ml(fl, pp, em[:k]) if em else None) for k in FIRST_K}
            rec["b"]["all"] = _best_ml(fl, pp, None)
        elif p is not None:
            ml = any("ml" in f for f in p["frames"])
            rec["b"] = {"all": None if not ml else NO_CLEAN}
        a = audit.get(rid)
        if a is not None:
            rec["a_st"] = a["st"]
            rec["a_sev"] = a["sev"]
        out[rid] = rec
    json.dump({"version": DIGEST_VERSION, "stamp": stamp, "n_ids": len(ids), "label": label, "sys": out},
              open(cache, "w"))
    print(f"[fair] digest {label}: {len(out)} systems ({len(need)} re-mapped from the archive)", flush=True)
    return out


def distinct_path(ext, label, rows_dir=None):
    """distinct-count file of a label, first found of: made with the fixed probe (_fixel_) on the SMILES-corrected rows
    (rows_dir), with the fixed probe in the extern dir, on the SMILES-corrected rows, in the extern dir;
    load_distinct checks that it was made on the rows file and the probe file actually read."""
    cand = []
    for tag in (f"_{PROBE_FIXEL}", ""):
        cand += [os.path.join(d, f"distinkt_fair_{label}{tag}_ccdc_.json") for d in (rows_dir, ext) if d]
    for p in cand:
        if PI.input_exists(p):
            return p
    return os.path.join(ext, f"distinkt_fair_{label}_ccdc_.json") if ext else None


def load_distinct(path, rows_p, probe_p=None):
    """{refcode: (n_clean_distinct, capped)} from a distinkt.py json made on the SAME rows file (and, when probe_p is
    given, the same probe file), else None."""
    if not PI.input_exists(path):
        return None, "pending"
    d = json.load(open(path))
    spec = next(iter((d.get("arms") or {}).values()), "")
    rb = os.path.basename(rows_p or "")
    if rb and rb != os.path.basename(spec.split(",")[1] if "," in spec else spec):
        return None, f"stale ({os.path.basename(spec.split(',')[1]) if ',' in spec else spec})"
    sp = spec.split(",")
    if probe_p and len(sp) > 2 and os.path.basename(sp[2]) != os.path.basename(probe_p):
        return None, f"stale probe ({os.path.basename(sp[2])})"
    lab = next(iter(d["res"]))
    return {rid: (v["n_clean_distinct"], bool(v.get("clean_gekappt"))) for rid, v in d["res"][lab].items()}, "ok"


# ============================================================================ per-system values
def system_values(t, rid, D, st, distinct, ctx):
    """dict metric -> (num, den) for tool t on one system; den 0 = not determinable."""
    rec = D.get(rid) or {}
    built = st in BUILT
    read = built and rec.get("row") == "read"
    v = {}
    v["built"] = (1.0 if built else 0.0, 1.0)
    v["clean"] = (1.0 if read and rec.get("ncl", 0) > 0 else 0.0, 1.0)
    v["clean_eye"] = (1.0 if read and rec.get("fce") is not None else 0.0, 1.0)
    k2d = rid in ctx["k2_det"]
    b = rec.get("b") or {}
    for tt in K2_T:
        x = b.get("all") if read else None
        v[f"k2_{_tkey(tt)}"] = ((1.0 if (x is not None and x <= tt) else 0.0), 1.0 if k2d else 0.0)
    ang = rec.get("ang")
    x = b.get("all") if read else None
    v["k2_005_ang_ub"] = (1.0 if (x is not None and x <= 0.05 and ang is not None and ang <= 5.0) else 0.0,
                          1.0 if k2d else 0.0)
    # registered K2 (distance AND angle on the same clean frame), measured by k2_registered.py on every system that
    # meets the distance part; a candidate system missing from that file is not determinable (counted in the log)
    kr = (ctx.get("kreg") or {}).get(t)
    for key, fld in (("k2_005_reg", "graph"), ("k2_005_reg_len", "graph_len"), ("k2_005_reg_judge", "judge")):
        if kr is None:
            continue
        if x is not None and x <= 0.05:
            o = kr.get(rid)
            v[key] = (float(o.get(fld, 0) or 0), 1.0 if k2d else 0.0) if (o and not o.get("err")) else (math.nan, math.nan)
        else:
            v[key] = (0.0, 1.0 if k2d else 0.0)
    for k in FIRST_K:
        fc = rec.get("fc")
        v[f"clean_k{k}"] = (1.0 if read and fc is not None and fc < k else 0.0, 1.0)
        x = b.get(str(k)) if read else None
        v[f"k2_005_k{k}"] = (1.0 if (x is not None and x <= 0.05) else 0.0, 1.0 if k2d else 0.0)
    v["iso"] = (1.0 if read and rec.get("iso") is True else 0.0, 1.0 if rid in ctx["iso_det"] else 0.0)
    th = ctx["theory"].get(rid)
    if th:
        nb = rec.get("nib") if read and isinstance(rec.get("nib"), (int, float)) else 0
        v["isocov"] = (min(nb, th) / th, 1.0)
    else:
        v["isocov"] = (0.0, 0.0)
    v["f0_clean"] = (1.0 if read and rec.get("f0c") else 0.0, 1.0)
    for key, drop in (("f0_df", ()), ("f0_df_nobnd", ("bnd",))):
        if not (read and rec.get("f0c")):
            v[key] = (0.0, 1.0)
        elif ctx["audit_ready"].get(t) and rec.get("a_st") == "ok":
            sev = rec.get("a_sev")
            ok = sev is not None and not {c for c in sev if c not in drop}
            v[key] = (1.0 if ok else 0.0, 1.0)
        else:
            v[key] = (math.nan, math.nan)        # audit missing for a built frame 0: not determinable
    if distinct is not None:
        n, cap = distinct.get(rid, (0, False)) if read else (0, False)
        v["distinct"] = (float(n), 1.0)
        v["capped"] = (1.0 if cap else 0.0, 1.0)
    v["hard_frame_frac"] = (float(rec.get("nh") or 0), float(rec.get("ne") or 0)) if read else (0.0, 0.0)
    if read and not rec.get("emok"):
        # emitted order unknown (no emit map for this system): first-frame endpoints not determinable
        for key in [f"clean_k{k}" for k in FIRST_K] + [f"k2_005_k{k}" for k in FIRST_K] + \
                   ["f0_clean", "f0_df", "f0_df_nobnd"]:
            v[key] = (math.nan, math.nan)
    return v


METRIC_DEF = {
    "built": "share of systems built (status ok or partial)",
    "clean": ">= 1 clean frame (no hard judge finding and no severe probe class)",
    "clean_eye": ">= 1 frame without a hard judge finding (judge only; secondary)",
    "k2_005_ang_ub": "upper bound of K2: a clean frame within 0.05 A of every crystal M-L distance AND the best "
                     "coordination-angle deviation <= 5 deg (possibly another frame)",
    "k2_005_reg": "K2 as registered: ONE clean frame with every crystal M-L distance within 0.05 A AND every "
                  "donor-metal-donor angle of the crystal's coordination sphere within 5 deg of the crystal's angle "
                  "(same frame; symmetry-equivalent donors interchangeable; k2_registered.py)",
    "k2_005_reg_len": "K2 as registered, lenient bound for the few systems whose automorphism enumeration was "
                      "capped (any permutation within a symmetry class allowed); equals k2_005_reg elsewhere",
    "k2_005_reg_judge": "K2 with the angle as the judge's coordination-angle axis compares it on the same frame "
                        "(cis/trans swap pairs and Jahn-Teller pairs up to 30 deg skipped; secondary)",
    "iso": "crystal isomer built (judge ccdc_isomer_realized; systems where any tool's reading determines it)",
    "isocov": "meaningful isomers built: mean over molecules of min(built, expected)/expected (judge's theory)",
    "f0_clean": "frame 0 clean (judge and probe)",
    "f0_df": "first frame defect-free: frame 0 clean and no severe unit of the crystal-calibrated geometry audit",
    "f0_df_nobnd": "first frame defect-free without the bond-length category of the audit",
    "distinct": "distinct clean frames per molecule (distinkt.py, 0.40 A, at most the first 1000 clean frames)",
    "capped": "share of systems whose clean frames exceed the 1000-frame cap of the distinct count (lower bound)",
    "hard_frame_frac": "frames with a hard judge finding / frames read (frame level, secondary)",
}
for _t in K2_T:
    METRIC_DEF[f"k2_{_tkey(_t)}"] = (f"K2 (M-L part): a clean frame with every crystal M-L distance within {_t:.2f} A "
                                     "(systems with crystal M-D mapped by any tool)")
for _k in FIRST_K:
    METRIC_DEF[f"clean_k{_k}"] = f">= 1 clean frame among the tool's first {_k} frames (frame-count-neutral)"
    METRIC_DEF[f"k2_005_k{_k}"] = f"K2 0.05 A (M-L part) among the tool's first {_k} frames (frame-count-neutral)"
PCT = set(METRIC_DEF) - {"distinct"}


# ============================================================================ statistics
def family_table(tools, ids, vals, w, fam, metrics):
    """per family sums of w*num and w*den for each tool/metric; a family with den 0 -> NaN (not determinable)."""
    fams = sorted({fam[r] for r in ids})
    fi = {f: i for i, f in enumerate(fams)}
    tab = {}
    for t in tools:
        tab[t] = {}
        for m in metrics:
            nu, de = np.zeros(len(fams)), np.zeros(len(fams))
            for r in ids:
                a, b = vals[t][r].get(m, (math.nan, math.nan))
                if not (math.isfinite(a) and math.isfinite(b)) or b == 0:
                    continue
                j = fi[fam[r]]
                nu[j] += w[r] * a
                de[j] += w[r] * b
            bad = de == 0
            nu[bad], de[bad] = np.nan, np.nan
            tab[t][m + "_n"], tab[t][m + "_d"] = nu, de
    return tab, len(fams)


def mcnemar(ids, vals, ref, t, m):
    b = c = 0
    for r in ids:
        a1, d1 = vals[ref][r].get(m, (math.nan, 0))
        a2, d2 = vals[t][r].get(m, (math.nan, 0))
        if not (d1 and d2 and math.isfinite(a1) and math.isfinite(a2)):
            continue
        b += a1 > 0.5 and a2 <= 0.5
        c += a1 <= 0.5 and a2 > 0.5
    n = b + c
    if n == 0:
        return b, c, 1.0
    k = min(b, c)
    lg = [math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) - n * math.log(2) for i in range(k + 1)]
    mx = max(lg)
    p = 2 * math.exp(mx) * sum(math.exp(x - mx) for x in lg)
    return b, c, min(1.0, p)


# ============================================================================ the analysis
def analysis_stage1_fair(cfg, N, tools_obj, si_write_csv, tdir):
    N.drop_prefix("si.fair.")
    fc = fair_cfg(cfg)
    roots = cfg["roots"]
    results = roots["results"]
    tc = fc.get("tools") or {}
    order = [t for t in TOOL_ORDER if t in tc] + [t for t in tc if t not in TOOL_ORDER]
    hdr_s = ["tool", "label", "reading"]
    if not PI.input_exists(fc.get("members")):
        si_write_csv("si_fair_status.csv", hdr_s, [[t, "", "pending"] for t in order])
        return []
    smiles = read_ids_smiles(fc["members"])
    ids = sorted(smiles)
    idset = set(ids)
    tools_obj.stage1_ids = getattr(tools_obj, "stage1_ids", set()) | idset
    cache_dir = os.path.join(roots["private"], "fair_cache")
    os.makedirs(cache_dir, exist_ok=True)
    mol = molecule_keys(smiles, os.path.join(cache_dir, "stage1_molecules.json"))
    nmol = Counter(mol.values())
    w = {r: 1.0 / nmol[mol[r]] for r in ids}
    fam = {r: r[:6] for r in ids}
    lists = load_lists(fc, idset)
    cry_dirs = fc.get("crystal_dirs") or [roots["ccdc"]]
    no_cry = {r for r in ids if not has_crystal(r, cry_dirs)}
    ext = fc.get("extern")
    scripts = fc.get("scripts")
    ref = fc.get("ref", "manta")
    B, seed = int(fc.get("bootstrap_B", 2000)), int(fc.get("bootstrap_seed", 12))
    workers = int(fc.get("workers") or (cfg.get("run") or {}).get("workers", 12))
    src = os.path.basename(fc["members"])

    # ---- per tool: build status, reading, digest, distinct counts
    status, reading, D, distinct, dstate, label = {}, {}, {}, {}, {}, {}
    audit_ready, kreg = {}, {}
    for t in order:
        c = tc[t] or {}
        L = label[t] = c.get("label")
        bj = c.get("build")
        bs = json.load(open(bj)) if PI.input_exists(bj) else {}
        status[t] = {r: bs.get(r, "missing") for r in ids}
        rp, rd = rows_choice(results, L, bool(c.get("provisional")), c.get("rows_partial"), fc.get("rows_dir"))
        if c.get("force_pending"):
            rp, rd = None, "pending"
        reading[t] = (rp, rd)
        if rp is None:
            continue
        probe_p = probe_path(ext, L)
        audit_p = os.path.join(ext, f"audit_f0emit_{L}_ccdc_.jsonl") if ext else None    # emitted frame 0
        emit_p = os.path.join(ext, f"emit_map_{L}.json") if ext else None
        audit_ready[t] = PI.input_exists(audit_p)
        D[t] = build_digest(L, rp, probe_p, audit_p if audit_ready[t] else None, results, idset, scripts, cache_dir,
                            workers, emit_p=emit_p)
        dp = distinct_path(ext, L, fc.get("rows_dir"))
        distinct[t], dstate[t] = load_distinct(dp, rp if L != "canon_manta_freeze2_all" else
                                               "rows_" + os.path.basename(rp), probe_p)
        kp = os.path.join(cache_dir, f"k2_registered_{L}.json")
        if PI.input_exists(kp):
            kd = json.load(open(kp))
            # a K2 file names its probe since 01.12.2026; one without that field was made on the original probe
            kprobe = kd.get("probe", f"probe_{L}_ccdc_.jsonl")
            if kd.get("rows") == os.path.basename(rp) and kprobe != os.path.basename(probe_p or ""):
                print(f"[fair] {t}: registered K2 file is stale (probe {kprobe})", flush=True)
            elif kd.get("rows") == os.path.basename(rp):
                kreg[t] = kd["sys"]
                miss = [r for r, rec in D[t].items() if rec.get("row") == "read" and (rec.get("b") or {}).get("all")
                        is not None and rec["b"]["all"] <= 0.05 and (r not in kd["sys"] or kd["sys"][r].get("err"))]
                print(f"[fair] {t}: registered K2 read ({len(kd['sys'])} systems, {len(miss)} candidates without a "
                      "measurement)", flush=True)
            else:
                print(f"[fair] {t}: registered K2 file is stale ({kd.get('rows')})", flush=True)
    ready = [t for t in order if reading[t][0] is not None]

    # ---- system-level sets
    fm_sys = {r for t in ready for r, rec in D[t].items() if rec.get("row") == "formula_mismatch"}
    judgeable = idset - no_cry - fm_sys
    adm = {t: {r for r in ids if status[t][r] != "not_expressible"} for t in order}
    built = {t: {r for r in ids if status[t][r] in BUILT} for t in order}
    unread = {}
    for t in ready:
        arch = os.path.join(results, f"archive_{label[t]}")
        u = set()
        for r in built[t] & judgeable:
            rec = D[t].get(r) or {}
            if rec.get("row") == "read":
                continue
            p = os.path.join(arch, r + ".xyz")
            if (rec.get("nf") or 0) > 0 or (os.path.exists(p) and os.path.getsize(p) > 0):
                u.add(r)
        unread[t] = u
    excl_sep = lists["class_b"] | lists["rx_dative_only"]
    adm_all = set.intersection(*[adm[t] for t in order]) if order else set()
    any_unread = set().union(*unread.values()) if unread else set()
    common_strict = (adm_all & judgeable) - excl_sep
    common = common_strict - any_unread
    sets = {"common": sorted(common), "common_strict": sorted(common_strict),
            "rx_dative_only": sorted(lists["rx_dative_only"] & judgeable),
            "class_b": sorted(lists["class_b"] & judgeable),
            "seen": sorted(common & lists["seen"]), "unseen": sorted(common - lists["seen"]),
            "common_without_h_short": sorted(common - lists["h_short"]),
            "common_graph_eq_ref": sorted(common & lists["graph_eq_ref"])}
    # NOT registered, secondary: epic-MACE accepts only octahedral and square-planar centres, so the registered
    # common set is a domain subset; the same rule without the two epic-MACE runs is reported beside it
    gen = [t for t in order if not t.startswith("mace")]
    if gen and len(gen) < len(order):
        cg = ((set.intersection(*[adm[t] for t in gen]) & judgeable) - excl_sep
              - set().union(*[unread.get(t, set()) for t in gen]))
        sets["common_without_mace"] = sorted(cg)
    # the subset lists themselves, for follow-up analyses on exactly these molecules (Mogul sample, 21.11.2026);
    # private cache directory (refcodes only, no coordinates)
    with open(os.path.join(cache_dir, "fair_sets.json"), "w") as fh:
        json.dump(sets, fh, sort_keys=True)
    own ={t: sorted((adm[t] & judgeable) - lists["class_b"] - unread.get(t, set())) for t in ready}
    own_strict = {t: sorted((adm[t] & judgeable) - lists["class_b"]) for t in ready}

    # ---- determinability across tools (system properties)
    k2_det, iso_det, th_votes = set(), set(), defaultdict(list)
    for t in ready:
        for r, rec in D[t].items():
            if (rec.get("b") or {}).get("all") is not None:
                k2_det.add(r)
            if rec.get("row") == "read":
                if rec.get("iso") is not None:
                    iso_det.add(r)
                if isinstance(rec.get("nit"), int) and rec["nit"] > 0:
                    th_votes[r].append(rec["nit"])
    theory = {r: Counter(v).most_common(1)[0][0] for r, v in th_votes.items()}
    ctx = {"k2_det": k2_det, "iso_det": iso_det, "theory": theory, "audit_ready": audit_ready, "kreg": kreg}
    vals = {t: {r: system_values(t, r, D[t], status[t][r], distinct[t], ctx) for r in ids} for t in ready}
    prov = {t: ("provisional" if reading[t][1] in ("main", "partial") else "final") for t in ready}

    # ---- global counts
    def put(key, value, definition, st="final"):
        N.put("si.fair." + key, value, definition, src, status=st)
    put("n_set", len(ids), "held-out systems (stage 1)")
    put("n_molecules", len(nmol), "distinct molecules (canonical SMILES) of the held-out set")
    put("n_families", len({fam[r] for r in ids}), "CSD families (refcode roots) of the held-out set (bootstrap clusters)")
    put("n_no_crystal", len(no_cry), "held-out systems without a cleaned crystal structure (clean_v2 or the CSD-fetched "
        "cache): cannot be judged against the crystal, out of every denominator")
    put("n_formula_mismatch", len(fm_sys - no_cry), "held-out systems with a crystal whose formula differs from the "
        "input (judge status formula_mismatch, the same for every tool read so far): out of every denominator")
    put("n_judgeable", len(judgeable), "held-out systems that can be judged against their crystal")
    put("n_class_b", len(lists["class_b"]), "class-B systems (faulty source SMILES) that no converter could express "
        "(registered 323), reported separately for every tool")
    put("n_class_b_classified", len(lists["class_b_classified"]), "held-out systems classified B (faulty source "
        "SMILES), including those a converter still expressed")
    put("n_rx_dative_only", len(lists["rx_dative_only"]), "held-out systems rxembed received in the dative form of "
        "the published set only (registered 607): separate, not in the common denominator")
    put("n_h_short", len(lists["h_short"]), "held-out entries whose input has fewer hydrogens than the formula of the crystal's heaviest fragment")
    put("n_graph_ref_ok", len(lists["graph_ref_ok"]), "held-out entries with a valid published crystal graph (external xyz2mol check)")
    put("n_graph_eq_ref", len(lists["graph_eq_ref"]), "held-out entries whose input graph equals the published crystal graph (same elements and bonds)")
    put("n_seen", len(lists["seen"]), "held-out entries MANTA built and read during development (registered 10 022)")
    put("n_unseen", len(ids) - len(lists["seen"]), "held-out entries not seen during development")
    put("n_admissible_all", len(adm_all), "held-out systems admissible for every tool (input expressible)")
    put("n_unread_any", len(any_unread & common_strict), "systems of the common admissible set left unread by at "
        "least one tool (out of the main common set, in the strictest reading as failures)")
    for s, v in sets.items():
        put(f"subset.{s}.n", len(v), f"systems in the subset {s!r} (see fair_heldout.py)")
    put("common_complete", "final" if len(ready) == len(order) and all(reading[t][1] == "nt6" for t in ready)
        else "provisional", "common set final only when every tool has its re-read reading", st="meta")
    put("tools_ready", len(ready), "tools with a reading entering the fair comparison")

    # ---- per tool status
    st_rows = []
    st_keys = ("ok", "partial", "empty", "fail", "timeout", "oom", "not_expressible", "missing")
    for t in order:
        cnt = Counter(status[t].values())
        rec = {k: cnt.get(k, 0) for k in st_keys}
        rec["other"] = sum(v for k, v in cnt.items() if k not in st_keys)
        rec["admissible"] = len(adm[t])
        rec["built"] = len(built[t])
        rd = reading[t][1]
        if t in ready:
            rec["read"] = sum(1 for r in built[t] if (D[t].get(r) or {}).get("row") == "read")
            rec["formula_mismatch"] = sum(1 for r in built[t] if (D[t].get(r) or {}).get("row") == "formula_mismatch")
            rec["built_no_crystal"] = len(built[t] & no_cry)
            rec["unread"] = len(unread[t])
            rec["probe_missing"] = sum(1 for r in built[t] if (D[t].get(r) or {}).get("row") == "read"
                                       and not D[t][r].get("pr"))
            rec["audit_missing"] = (sum(1 for r in built[t] if (D[t].get(r) or {}).get("row") == "read"
                                        and D[t][r].get("a_st") != "ok") if audit_ready.get(t) else None)
            rec["n_own"] = len(own[t])
            rec["n_own_strict"] = len(own_strict[t])
        put(f"status.{t}.reading", {"nt6": "final (main + re-read)", "main": "provisional (main reading, re-read "
            "pending)", "partial": "provisional (main reading still running, chunks read so far)",
            "pending": "pending"}[rd], f"{FAIR_NAME.get(t, t)}: judge reading used", st="meta")
        put(f"status.{t}.audit", "ok" if audit_ready.get(t) else "pending", "frame-0 geometry audit", st="meta")
        put(f"status.{t}.distinct", dstate.get(t, "pending"), "distinct-frame count input", st="meta")
        for k, v in rec.items():
            if v is not None:
                put(f"status.{t}.n_{k}", v, f"{FAIR_NAME.get(t, t)} on the {len(ids)} held-out systems: n {k} "
                    "(build status of the run; built = ok or partial; unread = built, judgeable, frames, no judge "
                    "row after the re-read)", st=prov.get(t, "final"))
        st_rows.append([t, label[t], rd] + [rec.get(k) for k in ("admissible", "not_expressible", "built", "ok",
                        "partial", "empty", "fail", "timeout", "oom", "missing", "other", "read", "formula_mismatch",
                        "built_no_crystal", "unread", "probe_missing", "audit_missing", "n_own", "n_own_strict")])
    si_write_csv("si_fair_status.csv", hdr_s + ["admissible", "not_expressible", "built", "ok", "partial", "empty",
                 "fail", "timeout", "oom", "missing", "other", "read", "formula_mismatch", "built_no_crystal",
                 "unread", "probe_missing", "audit_missing", "n_own", "n_own_strict"], st_rows)

    # ---- failure profile per tool (22.11.2026, descriptive, not registered): share of the common molecules (per
    # molecule weights) whose judged frames carry a hard judge type in >= 1 frame; denominator = molecules of the
    # common set the tool built and the judge read.  Old digests without 'ty' give no profile.
    ty_rows = []
    if all("ty" in (rec or {}) for t in ready for rec in D[t].values() if (rec or {}).get("row") == "read"):
        cs = sorted(common)
        tcount = {}
        for t in ready:
            rd_ = [r for r in cs if (D[t].get(r) or {}).get("row") == "read"]
            den = sum(w[r] for r in rd_)
            c = defaultdict(float)
            for r in rd_:
                for ty in D[t][r]["ty"]:
                    c[ty] += w[r]
            tcount[t] = {ty: 100.0 * v / den for ty, v in c.items()} if den else {}
            put(f"types.{t}.n_read", len(rd_), f"{FAIR_NAME.get(t, t)}: common molecules read (failure profile "
                "denominator, systems)", st=prov[t])
        top = sorted({ty for t in tcount for ty in tcount[t]}, key=lambda ty: -max(tcount[t].get(ty, 0) for t in tcount))
        for ty in top[:40]:
            for t in ready:
                v = tcount[t].get(ty, 0.0)
                key = re.sub(r"[^A-Za-z0-9_]", "_", ty)
                put(f"types.{t}.{key}", v, f"{FAIR_NAME.get(t, t)}: % of the common molecules it built and the judge "
                    f"read with the hard judge type '{ty}' in at least one frame (per molecule; descriptive)",
                    st=prov[t])
                ty_rows.append([ty, t, v, prov[t]])
    si_write_csv("si_fair_types.csv", ["type", "tool", "pct_molecules_with_type", "status"], ty_rows)

    # ---- endpoints per subset
    all_metrics = list(METRIC_DEF)
    ep_rows, pair_rows = [], []

    def metrics_for(t):
        ms = [m for m in all_metrics if m not in ("distinct", "capped") or distinct.get(t) is not None]
        if not audit_ready.get(t):
            ms = [m for m in ms if m not in ("f0_df", "f0_df_nobnd")]
        if t not in kreg:
            ms = [m for m in ms if m not in REG]
        return ms

    def run_block(name, tools_, ids_, with_ci, paired, mlist=None):
        # an unread system already scores 0 for its tool (system_values reads only judged rows), so the strictest
        # reading of addendum 6 is the same computation on a set that keeps the unread systems
        if not ids_ or not tools_:
            return
        vv = vals
        ms = [m for m in (mlist or all_metrics) if any(m in metrics_for(t) for t in tools_)]
        tab, nf = family_table(tools_, ids_, vv, w, fam, ms)
        M = [PB.Metric(m, num=m + "_n", den=m + "_d", scale=(100.0 if m in PCT else 1.0)) for m in ms]
        res = PB.compare_tools(tab, tools_, M, ref=ref, B=B, seed=seed) if (with_ci or paired) else []
        est = {(r.metric, r.tool): r for r in res if r.kind == "estimate"}
        for t in tools_:
            for m in [x for x in ms if x in metrics_for(t)]:
                r = est.get((m, t))
                nu = sum(w[i] * vv[t][i][m][0] for i in ids_ if math.isfinite(vv[t][i][m][1]) and vv[t][i][m][1] > 0)
                de = sum(w[i] * vv[t][i][m][1] for i in ids_ if math.isfinite(vv[t][i][m][1]) and vv[t][i][m][1] > 0)
                val = (100.0 if m in PCT else 1.0) * nu / de if de else None
                nd = sum(1 for i in ids_ if math.isfinite(vv[t][i][m][1]) and vv[t][i][m][1] > 0)
                lo, hi = (r.lo, r.hi) if r is not None else (None, None)
                ep_rows.append([name, t, m, nd, val, lo, hi, prov[t]])
                d0 = f"{FAIR_NAME.get(t, t)}, held-out subset '{name}' ({len(ids_)} systems, {nf} families): {METRIC_DEF[m]}"
                if val is not None:
                    put(f"{name}.{t}.{m}", val, d0 + (" [%]" if m in PCT else ""), st=prov[t])
                if r is not None and with_ci and math.isfinite(r.lo):
                    put(f"{name}.{t}.{m}_lo", r.lo, d0 + ": 95 % CI low (bootstrap over CSD families)", st=prov[t])
                    put(f"{name}.{t}.{m}_hi", r.hi, d0 + ": 95 % CI high", st=prov[t])
            put(f"{name}.{t}.n", len(ids_), f"systems of subset '{name}' for {FAIR_NAME.get(t, t)}", st=prov[t])
            if "distinct" in ms and "distinct" in metrics_for(t):
                tot = sum(vv[t][i]["distinct"][0] for i in ids_)
                ncap = sum(1 for i in ids_ if vv[t][i].get("capped", (0, 0))[0] > 0)
                put(f"{name}.{t}.distinct_total", int(tot), f"distinct clean frames of {FAIR_NAME.get(t, t)} on '{name}' "
                    "(capped systems contribute a lower bound)", st=prov[t])
                put(f"{name}.{t}.n_capped", ncap, f"systems of '{name}' where {FAIR_NAME.get(t, t)} has more than "
                    "1000 clean frames (distinct count = lower bound)", st=prov[t])
                ds = sorted(vv[t][i]["distinct"][0] for i in ids_)
                put(f"{name}.{t}.distinct_median", float(np.median(ds)), "median distinct clean frames per molecule",
                    st=prov[t])
        if paired and ref in tools_:
            for r in res:
                if r.kind != "difference" or not math.isfinite(r.est):
                    continue
                b, c, p = mcnemar(ids_, vv, ref, r.tool, r.metric) if r.metric in PCT - {"hard_frame_frac", "isocov", "capped"} \
                    else (None, None, None)
                pair_rows.append([name, r.tool, r.metric, r.n, r.est, r.lo, r.hi, r.lo_fw, r.hi_fw, b, c, (None if p is None else f"{p:.3g}"),
                                  prov[r.tool] if prov[ref] == "final" else "provisional"])
                stt = "provisional" if "provisional" in (prov[ref], prov[r.tool]) else "final"
                d0 = (f"MANTA minus {FAIR_NAME.get(r.tool, r.tool)} on '{name}' (paired, same CSD families): "
                      f"{METRIC_DEF[r.metric]}" + (" [percentage points]" if r.metric in PCT else ""))
                put(f"paired.{name}.{r.tool}.{r.metric}.diff", r.est, d0, st=stt)
                if math.isfinite(r.lo):
                    put(f"paired.{name}.{r.tool}.{r.metric}.lo", r.lo, d0 + ": 95 % CI low", st=stt)
                    put(f"paired.{name}.{r.tool}.{r.metric}.hi", r.hi, d0 + ": 95 % CI high", st=stt)
                if b is not None:
                    put(f"paired.{name}.{r.tool}.{r.metric}.n_manta_only", int(b), d0 + ": systems where only MANTA "
                        "meets the endpoint (McNemar b)", st=stt)
                    put(f"paired.{name}.{r.tool}.{r.metric}.n_tool_only", int(c), d0 + ": systems where only the "
                        "other tool meets it (McNemar c)", st=stt)
                    put(f"paired.{name}.{r.tool}.{r.metric}.mcnemar_p", p if p >= 1e-4 else "< 0.0001", d0 + ": exact McNemar p (two-sided)",
                        st=stt)
        # head-to-head pairs without MANTA that the text states (config extra_pairs, e.g. rxembed vs Molassembler):
        # the same family table and the same replicates (weights depend only on n, B, seed), difference a - b
        if paired and name == "common":
            for a, b in (fc.get("extra_pairs") or []):
                if a not in tools_ or b not in tools_:
                    continue
                for r in PB.compare_tools(tab, [a, b], M, ref=a, B=B, seed=seed):
                    if r.kind != "difference" or not math.isfinite(r.est):
                        continue
                    stt = "provisional" if "provisional" in (prov[a], prov[b]) else "final"
                    d0 = (f"{FAIR_NAME.get(a, a)} minus {FAIR_NAME.get(b, b)} on '{name}' (paired, same CSD families): "
                          f"{METRIC_DEF[r.metric]}" + (" [percentage points]" if r.metric in PCT else ""))
                    k0 = f"paired.{name}.{a}_vs_{b}.{r.metric}"
                    put(f"{k0}.diff", r.est, d0, st=stt)
                    if math.isfinite(r.lo):
                        put(f"{k0}.lo", r.lo, d0 + ": 95 % CI low", st=stt)
                        put(f"{k0}.hi", r.hi, d0 + ": 95 % CI high", st=stt)
                    if r.metric in PCT - {"hard_frame_frac", "isocov", "capped"}:
                        nb, nc, p = mcnemar(ids_, vv, a, b, r.metric)
                        put(f"{k0}.mcnemar_p", p if p >= 1e-4 else "< 0.0001", d0 + ": exact McNemar p (two-sided)",
                            st=stt)

    rd_tools = [t for t in order if t in ready]
    print("[fair] subsets: " + ", ".join(f"{k} {len(v)}" for k, v in sets.items()), flush=True)
    run_block("common", rd_tools, sets["common"], True, True)
    run_block("common_strict", rd_tools, sets["common_strict"], True, True, mlist=MAIN + ("k2_005_k1",))
    run_block("common_without_h_short", rd_tools, sets["common_without_h_short"], True, True, mlist=MAIN)
    run_block("common_graph_eq_ref", rd_tools, sets["common_graph_eq_ref"], True, True, mlist=MAIN)
    for s in ("rx_dative_only", "class_b", "seen", "unseen"):
        run_block(s, rd_tools, sets[s], s in ("seen", "unseen"), s in ("seen", "unseen"), mlist=MAIN)
    if "common_without_mace" in sets:
        run_block("common_without_mace", [t for t in rd_tools if not t.startswith("mace")],
                  sets["common_without_mace"], True, True, mlist=MAIN + ("clean_k1", "k2_005_k1"))
    for t in rd_tools:
        run_block("own", [t], own[t], True, False)
        run_block("own_strict", [t], own_strict[t], False, False, mlist=MAIN)
    # robustness subsets: largest shift of any share endpoint of any tool against 'common' (percentage points),
    # and whether the tools keep their order on every endpoint (differences within 0.05 points count as ties)
    EV = {(r[0], r[1], r[2]): r[4] for r in ep_rows if isinstance(r[4], (int, float))}
    # registered K2 (k2_registered.py): bookkeeping of the measurement over all tools (common set)
    if kreg:
        cs = set(common)
        cand = [(t, r) for t in kreg for r, o in kreg[t].items() if o.get("is_cand") and r in cs]
        put("k2reg.n_tools", len(kreg), "tools with the registered closeness endpoint measured (k2_registered.py)")
        put("k2reg.n_candidates", len(cand), "tool-molecule pairs of the common set meeting the distance part of K2 "
            "(candidates whose same-frame angle was measured)")
        put("k2reg.n_auto_capped", sum(1 for t, r in cand if kreg[t][r].get("auto_capped")), "candidate tool-molecule "
            "pairs whose automorphism enumeration stopped at its limit (2 000 000 isomorphisms or 90 s)")
        put("k2reg.n_errors", sum(1 for t, r in cand if kreg[t][r].get("err")), "candidate pairs whose angle "
            "measurement failed (not determinable)")
        vv_ = [o["val"] for t in kreg for o in kreg[t].values() if o.get("val") and o["val"][1] is not None]
        put("k2reg.n_validation", len(vv_), "test molecules (all tools, at most 60 judge frames, md5 sample) on which "
            "the judge's stored best coordination-angle deviation is compared with the re-measured one")
        put("k2reg.n_validation_ok", sum(1 for b_, r_ in vv_ if b_ is not None and abs(b_ - r_) <= 0.051),
            "test molecules whose re-measured best judge angle equals the stored value (0.1 deg rounding)")
        sh = [abs(EV[("common", t, "k2_005_reg_len")] - EV[("common", t, "k2_005_reg")]) for t in kreg
              if ("common", t, "k2_005_reg_len") in EV and ("common", t, "k2_005_reg") in EV]
        if sh:
            put("k2reg.max_lenient_shift_pp", max(sh), "largest difference between the lenient bound and the "
                "registered closeness endpoint of any tool on the common set [percentage points]")
    for sub in ("common_without_h_short", "common_graph_eq_ref"):
        keys = [(t, m) for (s, t, m) in EV if s == sub and ("common", t, m) in EV]
        if not keys:
            continue
        shift = max(abs(EV[(sub, t, m)] - EV[("common", t, m)]) for t, m in keys if m in PCT)
        same = True
        for m in {m for _t, m in keys}:
            tl = [t for t, mm in keys if mm == m]
            for a in tl:
                for b in tl:
                    d0 = EV[("common", a, m)] - EV[("common", b, m)]
                    d1 = EV[(sub, a, m)] - EV[(sub, b, m)]
                    if abs(d0) > 0.05 and abs(d1) > 0.05 and (d0 > 0) != (d1 > 0):
                        same = False
        put(f"robust.{sub}.max_abs_shift_pp", shift, f"largest absolute shift of any share endpoint of any tool on "
            f"'{sub}' against 'common' [percentage points]")
        put(f"robust.{sub}.order_same", 1 if same else 0, f"1 = on every endpoint (including distinct frames) the "
            f"tools keep their order on '{sub}' as on 'common'; differences within 0.05 points count as ties")
    si_write_csv("si_fair_endpoints.csv", ["subset", "tool", "metric", "n_determinable", "value", "ci_lo", "ci_hi",
                                           "status"], ep_rows)
    si_write_csv("si_fair_paired.csv", ["subset", "tool", "metric", "n_families", "diff_manta_minus_tool", "ci_lo",
                                        "ci_hi", "ci_lo_familywise", "ci_hi_familywise", "mcnemar_b_manta_only",
                                        "mcnemar_c_tool_only", "mcnemar_p", "status"], pair_rows)
    for t in order:
        if t not in ready:
            print(f"[fair] {t}: pending (no final reading)", flush=True)
        elif reading[t][1] in ("main", "partial"):
            print(f"[fair] {t}: PROVISIONAL (main reading, no re-read yet)", flush=True)
    # further blocks on the same code path: level C and the input-form ablation (data/fair_levels.py)
    import fair_levels as FL
    extra = FL.run_extra_levels({
        "fc": fc, "put": put, "si_write_csv": si_write_csv, "results": results, "ext": ext, "scripts": scripts,
        "cache_dir": cache_dir, "workers": workers, "B": B, "seed": seed, "ids": ids, "idset": idset, "w": w,
        "fam": fam, "mol": mol, "lists": lists, "judgeable": judgeable, "sets": sets, "unread": unread,
        "vals": vals, "reading": reading, "status": status, "ctx": ctx})
    return [os.path.join(tdir, f) for f in ("si_fair_status.csv", "si_fair_endpoints.csv", "si_fair_paired.csv",
                                         "si_fair_types.csv")] + [os.path.join(tdir, f) for f in extra]
