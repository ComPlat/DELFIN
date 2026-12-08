#!/usr/bin/env python3
"""si_analyses.py -- the supplementary analyses, from the inputs named in data/final_inputs.yaml.

    python data/si_analyses.py --inputs data/final_inputs.yaml             # all analyses
    python data/si_analyses.py --inputs data/final_inputs.yaml --only topk cost

Analyses (each: aggregate tables data/tables/si_<name>*.csv, numbers 'si.<name>.*' in
data/si_analysis_numbers.json -> data/numbers.tex, one figure figures/new/si_<name>.{pdf,png,svg}):

  topk         share of systems whose crystal isomer is among the first k frames (k = 1..40), per tool,
               in the order the tool emitted its frames (exact duplicate frames removed, as Weddell reads
               them); MANTA also with the frames reordered clean-first (hard-free frames first, emission
               order kept) and, if a clean-first emission was read (manta.clean_first), as emitted there.
  cost         wall time per system and per clean frame, per tool (MANTA: build-cache hits excluded);
               time limits marked.
  chemspace    metal x ligand class (from the ligand decomposition) with the share of clean systems.
  taxonomy     which hard-finding class dominates in which structural / ligand class.
  xtb          GFN2-xTB relaxation per tool and spin slot: change of hard frames, crystal isomer
               realised, M-L distance against the crystal, bond-graph changes.
  determinism  repeat builds per tool (same machine; cross-machine column pending until given).
  stage1       the competitors on the held-out set (stage 1 of the cluster runs, block `stage1`):
               per tool built / admissible / read, hard frames, clean molecules, crystal isomer, frames,
               wall time, with 95 % bootstrap intervals; plus the subset read for every tool.  One eye
               version for all tools (checked through the eyever stamps); MANTA joins after the freeze
               build.  The held-out set is SMILES-deduplicated, so every entry is one molecule.
  stage1_fair  the FAIR comparison of all tools on the held-out set under the pre-registered rules (block
               `stage1_fair`, module data/fair_heldout.py): denominators common / own / strict, class B, rxembed-
               dative-only, seen / unseen; per molecule best against best, first k frames, first frame defect-free,
               distinct clean frames; paired MANTA - tool with CIs over CSD families and McNemar.
  fair_per_tool  the pool evaluations of the Supplementary data note (hard frames, hard-finding classes, structural
               classes, metal x CN, isomers, frame count; d count from the curated table) for EVERY tool on the
               held-out common set (module data/fair_per_tool.py, figures data/fair_per_tool_figures.py); after
               stage1_fair, whose subset list it reads.
  heldout     is the held-out set representative of the full input set?  Composition from the SMILES graph
               (metal row and element, CN, denticity, ligand class, donor atoms, charge, d count, size): held-out
               as drawn and weighted by its drawing strata against Batch_v2, TVD and largest cell difference
               (block `heldout_repr`; module data/heldout_composition.py).

Definitions shared by all analyses
  * clean frame: frame without a hard finding (Weddell); clean system: >= 1 frame, no hard frame.
  * per molecule: every number weighs each distinct input molecule (canonical SMILES) once
    (data/per_molecule.py): repeat entries of one molecule weigh 1/(entries of that molecule in the
    subset), medians and percentiles are weighted.  This holds for the pool and for the bench set (500
    bench entries describe fewer molecules; the bench set was drawn by entry).  Repeat-run determinism
    is counted per run (a rerun is a run, not a molecule).
  * crystal isomer at frame i: the coordination-isomer fingerprint of frame i (Weddell's detector
    find_isomer_coverage, same switches as the reading, taken from its eyever file) equals the
    crystal's; computed once per system from the eye package (<reading>_ON.xyz = the frames Weddell
    read, in emission order) and cached privately.

Everything that names a refcode stays in the private directory; the licence guard of
build_paper_data.py checks every written table.  Missing inputs never fail the run: the analysis writes
its table skeleton with status 'pending' and a figure with a placeholder panel.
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
import csv
import json
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "figures"))

import numpy as np  # noqa: E402

import paper_inputs as PI  # noqa: E402

TDIR = os.path.join(HERE, "tables")
FDIR = os.path.join(REPO, "figures", "new")
SI_JSON = os.path.join(HERE, "si_analysis_numbers.json")
WEDDELL = _paper_path("MANTA2/weddell", workspace=True)
KMAX = 40
TOOLS = ("manta", "architector", "molsimplify", "mace", "crest", "goat")
TOOL_NAME = {"manta": "MANTA", "architector": "Architector", "molsimplify": "molSimplify", "mace": "MACE",
             "crest": "CREST", "goat": "GOAT"}
TOOL_LABEL = dict(TOOL_NAME, mace="epic-MACE")     # names in the figures (tables keep TOOL_NAME)
TOOL_COLOUR = {"manta": "#0072B2", "architector": "#AA3377", "molsimplify": "#DDAA33", "mace": "#332288",
               "crest": "#117733", "goat": "#88CCEE"}


# ============================================================================ common helpers
class SINumbers:
    """Registry of the supplementary analyses (same entry schema as paper_numbers.json)."""

    def __init__(self, path=SI_JSON):
        self.path = path
        self.d = json.load(open(path)) if os.path.exists(path) else {}

    def drop_prefix(self, prefix):
        for k in [k for k in self.d if k.startswith(prefix)]:
            del self.d[k]

    def put(self, key, value, definition, source, status="preliminary"):
        if isinstance(value, (np.floating,)):
            value = float(value)
        if isinstance(value, (np.integer,)):
            value = int(value)
        if isinstance(value, float):
            value = round(value, 4)
        self.d[key] = {"value": value, "definition": definition, "source": source, "status": status}

    def save(self):
        json.dump(dict(sorted(self.d.items())), open(self.path, "w"), indent=1, ensure_ascii=False)


def si_write_csv(name, header, rows):
    p = os.path.join(TDIR, name)
    with open(p, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for r in rows:
            w.writerow(["" if v is None else (round(v, 4) if isinstance(v, float) else v) for v in r])
    return p


def si_pct(a, b):
    return None if not b else round(100.0 * a / b, 3)


def load_rows_by_refcode(path):
    if not PI.input_exists(path):
        return None
    R = json.load(open(path))
    R = list(R.values()) if isinstance(R, dict) else R
    return {r.get("refcode"): r for r in R}


def read_pool_file(path):
    pool = {}
    if PI.input_exists(path):
        for line in open(path):
            if "|" in line:
                rc, smi = line.strip().split("|", 1)
                pool[rc.strip()] = smi.strip()
    return pool


def eyepkg_of(rows_path):
    """Eye package of a reading: rows_<X>.json -> eyepkg_<X>/ in the same directory."""
    if not rows_path:
        return None
    b = os.path.basename(rows_path)
    if not (b.startswith("rows_") and b.endswith(".json")):
        return None
    p = os.path.join(os.path.dirname(rows_path), "eyepkg_" + b[5:-5])
    return p if os.path.isdir(p) else None


def eyever_of(rows_path):
    if not rows_path:
        return None
    b = os.path.basename(rows_path)
    p = os.path.join(os.path.dirname(rows_path), "eyever_" + b[5:])
    return p if os.path.exists(p) else None


def is_clean_system(r):
    return bool(r) and "n_frames" in r and (r.get("n_frames") or 0) > 0 and r.get("n_hard_frames") == 0


def frame_is_hard_list(r):
    """Per frame: True = hard finding, in Weddell's frame order; None if not recoverable."""
    if not r or "n_frames" not in r:
        return None
    n = r.get("n_frames") or 0
    fv = r.get("fv_frame_types")
    if isinstance(fv, list) and len(fv) == n:
        return [bool(t) for t in fv]
    if r.get("n_hard_frames") == 0:
        return [False] * n
    return None


class Tools:
    """The comparison set and, per tool, its reading, eye package, per-system run metadata."""

    def __init__(self, cfg):
        self.cfg = cfg
        b = cfg.get("bench") or {}
        m = cfg.get("manta") or {}
        self.results = cfg["roots"]["results"]
        self.members = ([r["refcode"] for r in csv.DictReader(open(b["members"]))]
                        if PI.input_exists(b.get("members")) else [])
        self.conversion = ({r["refcode"]: r for r in csv.DictReader(open(b["conversion"]))}
                           if PI.input_exists(b.get("conversion")) else {})
        self.pool = read_pool_file(m.get("pool"))
        self.manta_rows_path = m.get("rows")
        self.manta_rows = load_rows_by_refcode(m.get("rows")) or {}
        self.tool_cfg = {"manta": dict(rows=b.get("manta_rows") or m.get("rows"), archive=b.get("manta_archive"))}
        for t, v in (b.get("tools") or {}).items():
            self.tool_cfg[t] = v or {}
        self.rows = {t: (self.manta_rows if (t == "manta" and not b.get("manta_rows"))
                         else load_rows_by_refcode(self.tool_cfg[t].get("rows")))
                     for t in self.tool_cfg}
        self._meta = {}

    def weights(self, refs):
        """{refcode: 1 / (entries of the same molecule among refs)} -- each distinct molecule weighs 1"""
        import per_molecule as PM
        return PM.molecule_weights(list(refs), getattr(self, "mol_of", {}) or {})

    def has_reading(self, t):
        return bool(self.rows.get(t))

    def meta(self, t):
        """{refcode: {status, n_frames, wall_s, timeout_s}} of one tool's bench run."""
        if t in self._meta:
            return self._meta[t]
        out = {}
        tc = self.tool_cfg.get(t) or {}
        if t == "manta":
            out = manta_run_meta(self.cfg)
        elif t == "mace" and PI.input_exists(tc.get("report")):
            for r in csv.DictReader(open(tc["report"])):
                if r.get("class") == "not_expressible":
                    out[r["refcode"]] = dict(status="not_admissible", n_frames=0, wall_s=None,
                                             timeout_s=float(r.get("timeout_s") or 0) or None)
                    continue
                out[r["refcode"]] = dict(status=r.get("class") or r.get("status"), n_frames=int(r["n_frames"] or 0),
                                         wall_s=float(r["wall_total_s"] or 0), timeout_s=float(r.get("timeout_s") or 0) or None)
        elif PI.input_exists(tc.get("meta")) and os.path.isdir(tc["meta"]):
            for f in os.listdir(tc["meta"]):
                if f.endswith(".json"):
                    d = json.load(open(os.path.join(tc["meta"], f)))
                    out[f[:-5]] = dict(status=d.get("status"), n_frames=int(d.get("n_frames") or 0),
                                       wall_s=d.get("wall_s"), timeout_s=d.get("timeout_s"))
        self._meta[t] = out
        return out


def manta_run_meta(cfg):
    """MANTA per system: build status and wall time of the loop run; build-cache hits (file copies, no
    build) are marked status 'cached' and carry no wall time (build_paper_data.loop_cache_hits)."""
    import build_paper_data as BPD
    BPD.RES = cfg["roots"]["results"]
    run = (cfg.get("manta") or {}).get("run")
    if not run:
        return {}
    bs = os.path.join(BPD.RES, f"build_{run}.json")
    bt = os.path.join(BPD.RES, f"buildtime_{run}.json")
    if not (os.path.exists(bs) and os.path.exists(bt)):
        return {}
    St, T = json.load(open(bs)), json.load(open(bt))
    hits, _ = BPD.loop_cache_hits(run)
    tl = (cfg.get("manta") or {}).get("time_limit_s")
    out = {}
    for rc, s in St.items():
        cached = bool(hits and hits.get(rc))
        out[rc] = dict(status=("cached" if cached else s), wall_s=(None if (cached or hits is None) else T.get(rc)),
                       timeout_s=tl, n_frames=None)
    return out


# ---------------------------------------------------------------------------- figure helpers
def house():
    """Apply the house style of the main figures (figures/style, figures_config.yaml)."""
    import build_paper_data  # noqa: F401  its module-level rcParams (Arial/DejaVu, 7 pt) must come BEFORE the
    # house style: imported later (taxonomy, cost) it replaced the house font and sizes in those SI figures
    import style as ST
    cfgp = os.path.join(REPO, "figures", "figures_config.yaml")
    st = {}
    if os.path.exists(cfgp):
        import yaml
        st = (yaml.safe_load(open(cfgp)) or {}).get("style") or {}
    ST.apply_house_style(st)
    for t in TOOLS:   # one colour per tool in every figure (figures/style tool_colour; MANTA blue as in Fig. 5)
        TOOL_COLOUR[t] = ST.tool_colour(t)
    return ST


def heatmap(ax, A, **kw):
    """Vector heat map (one filled cell per value; imshow would embed a bitmap in the PDF): cell (i, j)
    centred on (j, i), first row on top, as imshow draws it."""
    A = np.ma.masked_invalid(np.asarray(A, float))
    n, m = A.shape
    im = ax.pcolormesh(np.arange(m + 1) - 0.5, np.arange(n + 1) - 0.5, A, shading="flat", edgecolors="face",
                       linewidth=0.0, **kw)
    ax.set_xlim(-0.5, m - 0.5)
    ax.set_ylim(n - 0.5, -0.5)
    return im


def save_si_figure(ST, fig, name):
    return ST.save_all_formats(fig, FDIR, name, formats=("pdf", "png", "svg"), dpi=600)


def status_tag(ST, fig, text=None):
    """Status tag in the figure corner; the default 'preliminary' was dropped on 23.11.2026, when every SI figure
    drawn here moved to the frozen build and the final WEDDELL version (captions carry no preliminary mark)."""
    if text:
        ST.prelim_tag(fig, 0.995, 0.995, text, ha="right", va="top")


# ============================================================================ (a) top-k
_TK = {}


def _topk_init(env):
    """Worker initialiser: Weddell's switches of the reading, then the isomer detector with three
    read-only wrappers that record, per frame, the fingerprint used for the crystal-isomer floor."""
    for k, v in env.items():
        os.environ[k] = v
    sys.path.insert(0, os.path.join(WEDDELL, "detectors"))
    sys.path.insert(0, WEDDELL)
    import find_isomer_coverage as ISO
    _TK["ISO"] = ISO
    orig_parse, orig_rf, orig_cc = ISO.parse_multiframe_xyz, ISO._realized_fingerprint, ISO._isomer_fp_of_frame

    def parse_rec(path, *a, **k):
        fr = list(orig_parse(path, *a, **k))
        if str(path) == _TK.get("file"):
            _TK["ids"] = {id(at): i for i, (_h, at) in enumerate(fr)}
        return fr

    def rf_rec(atoms, mi, donors, groups, geom_key, donor_label=None, *rest, **kw):
        out = orig_rf(atoms, mi, donors, groups, geom_key, donor_label, *rest, **kw)
        nh_call = len(rest) >= 1 or "nb" in kw
        if nh_call == _TK.get("nh") and id(atoms) in _TK.get("ids", {}):
            i = _TK["ids"][id(atoms)]
            if i not in _TK["fp"]:
                _TK["fp"][i] = (out[0], out[1] / max(1, len(donors)))
        return out

    def cc_rec(*a, **k):
        v = orig_cc(*a, **k)
        _TK["cc"] = v
        return v
    ISO.parse_multiframe_xyz, ISO._realized_fingerprint, ISO._isomer_fp_of_frame = parse_rec, rf_rec, cc_rec
    _TK["nh"] = os.environ.get("DELFIN_EYE_NH_STEREO", "0") == "1"
    # 23.11.2026: the final WEDDELL version reads chelate complexes in the chelate-aware orbit space
    # (DELFIN_EYE_THEORY_CHELATE_CHIRAL): frame keys come from _realized_okey and the crystal's key from
    # _crystal_okey, which the three wrappers above never see; record those as well (same rules: the frame's
    # first key of the call variant that matches the N-H setting, the crystal key of the crystal call with the same N-H setting)
    if hasattr(ISO, "_realized_okey") and hasattr(ISO, "_crystal_okey"):
        orig_ro, orig_co = ISO._realized_okey, ISO._crystal_okey

        def ro_rec(atoms, mi, donors, geom_key, units, signs_nb=None, *rest, **kw):
            out = orig_ro(atoms, mi, donors, geom_key, units, signs_nb, *rest, **kw)
            if (signs_nb is not None) == _TK.get("nh") and id(atoms) in _TK.get("ids", {}):
                i = _TK["ids"][id(atoms)]
                if i not in _TK["fp"]:
                    _TK["fp"][i] = (out[0], out[1] / max(1, len(donors)))
            return out

        def co_rec(atoms, geom_key, cn, with_signs, *rest, **kw):
            # the detector calls this twice (with and without N-H signs); keep the call that matches the
            # frame keys recorded above (signed iff DELFIN_EYE_NH_STEREO)
            v = orig_co(atoms, geom_key, cn, with_signs, *rest, **kw)
            if bool(with_signs) == bool(_TK.get("nh")):
                _TK["cc"] = v
            return v
        ISO._realized_okey, ISO._crystal_okey = ro_rec, co_rec


def _topk_one(job):
    rc, onf, ccf, smi = job
    ISO = _TK["ISO"]
    from pathlib import Path
    _TK.update(file=str(onf), ids={}, fp={}, cc=None)
    try:
        rec = ISO.analyse_complex(Path(onf), smi, ccdc_xyz=ccf, valid_fkeys=None)
    except Exception as e:  # noqa: BLE001
        return rc, dict(error=f"{type(e).__name__}: {e}")
    cc = _TK["cc"]
    n = int(rec.get("n_frames") or 0)
    floor = getattr(ISO, "_RESID_FLOOR_PER_DONOR", float("inf"))
    match = sorted(i for i, (fp, rpd) in _TK["fp"].items() if cc is not None and fp is not None and fp == cc
                   and rpd <= floor)
    return rc, dict(n=n, cc_ok=cc is not None, match=match, realized=rec.get("ccdc_isomer_realized"))


def topk_series(tag, rows_path, refs, smiles, cfg, workers, pkg=None):
    """Per system {n, cc_ok, match[], realized} for one reading; cached in the private dir."""
    pkg = pkg or eyepkg_of(rows_path)
    ev = eyever_of(rows_path)
    if not pkg or not ev:
        return None, f"eye package or eyever file of {os.path.basename(rows_path or '?')} missing"
    E = json.load(open(ev))
    env = {k: str(v) for k, v in list(E.items()) + list((E.get("eye_switches") or {}).items())
           if isinstance(v, (str, int)) and (k.startswith("DELFIN_") or k.startswith("EYE_"))}
    cdir = os.path.join(cfg["roots"]["private"], "topk_cache")
    os.makedirs(cdir, exist_ok=True)
    cpath = os.path.join(cdir, f"{tag}.json")
    cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    sig = {"eye_version": E.get("eye_version"), "pkg": pkg}
    if cache.get("_sig") != sig:
        cache = {"_sig": sig}
    jobs = []
    for rc in refs:
        onf, ccf = os.path.join(pkg, f"{rc}_ON.xyz"), os.path.join(pkg, f"{rc}_CCDC.xyz")
        if rc in cache or not os.path.exists(onf) or not os.path.exists(ccf) or not smiles.get(rc):
            continue
        jobs.append((rc, onf, ccf, smiles[rc]))
    if jobs:
        from concurrent.futures import ProcessPoolExecutor
        import multiprocessing as mp
        print(f"  topk {tag}: {len(jobs)} systems to fingerprint ({workers} workers)", flush=True)
        with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("fork"), initializer=_topk_init,
                                 initargs=(env,)) as ex:
            for i, (rc, res) in enumerate(ex.map(_topk_one, jobs, chunksize=2)):
                cache[rc] = res
                if (i + 1) % 250 == 0:
                    json.dump(cache, open(cpath, "w"))
                    print(f"    {i + 1}/{len(jobs)}", flush=True)
        json.dump(cache, open(cpath, "w"))
    return {rc: cache[rc] for rc in refs if rc in cache}, None


def wquant(v, w, q):
    """weighted quantile: smallest value whose cumulative weight reaches q of the total."""
    if not len(v):
        return None
    o = np.argsort(v)
    vv, ww = np.asarray(v, float)[o], np.asarray(w, float)[o]
    c = np.cumsum(ww)
    return float(vv[np.searchsorted(c, q * c[-1] - 1e-9)])


def wn(x):
    """weighted count: integer when it is one, else one decimal"""
    return int(round(x)) if abs(x - round(x)) < 1e-9 else round(float(x), 1)


def topk_curve(first_idx, weights, denom_refs, kmax=KMAX):
    """share (%) of the denominator whose first crystal-isomer frame index < k, k = 1..kmax."""
    W = sum(weights.get(rc, 1.0) for rc in denom_refs)
    out = []
    for k in range(1, kmax + 1):
        hit = sum(weights.get(rc, 1.0) for rc in denom_refs if first_idx.get(rc) is not None and first_idx[rc] < k)
        out.append(si_pct(hit, W))
    return out, W


def first_indices(res, rows, order="emitted", only_clean=False):
    """{refcode: first position (0-based) in the chosen order of a frame that realises the crystal
    isomer (only hard-free frames if only_clean)}; 'unaligned' if the per-frame reading is missing."""
    out = {}
    for rc, d in res.items():
        if "match" not in d:
            continue
        n = d["n"]
        need_hard = only_clean or order == "clean_first"
        hard = frame_is_hard_list(rows.get(rc)) if (rows and need_hard) else None
        if need_hard and (hard is None or len(hard) != n):
            out[rc] = "unaligned"
            continue
        m = set(d["match"])
        idx = list(range(n)) if order == "emitted" else \
            [i for i in range(n) if not hard[i]] + [i for i in range(n) if hard[i]]
        pos = None
        for p, i in enumerate(idx):
            if i in m and (not only_clean or not hard[i]):
                pos = p
                break
        out[rc] = pos
    return out


def analysis_topk(cfg, N, tools, mol_w):
    ST = house()
    workers = int((cfg.get("run") or {}).get("workers") or 16)
    N.drop_prefix("si.topk.")
    ks = list(range(1, KMAX + 1))
    rows_out, series = [], []
    # --- MANTA on the pool (per molecule)
    # 23.11.2026: the pool top-k reads frames in EMITTED order; for the frozen build (md5-sorted canonical archive)
    # manta.topk_rows names a reading re-ordered to the emitted order with its own eye package (topk_pool_inputs.py)
    tk_path = (cfg.get("manta") or {}).get("topk_rows") or tools.manta_rows_path
    mrows = load_rows_by_refcode(tk_path) if tk_path != tools.manta_rows_path else tools.manta_rows
    pool_refs = sorted(rc for rc, r in mrows.items() if "n_frames" in r)
    res, err = topk_series(os.path.basename(tk_path)[:-5], tk_path,
                           pool_refs, tools.pool, cfg, workers)
    src = os.path.basename(tk_path or "")
    if res:
        denom = [rc for rc in pool_refs if res.get(rc, {}).get("cc_ok")]
        comp = [rc for rc in denom if mrows[rc].get("ccdc_isomer_realized") is not None]
        agree = [rc for rc in comp if bool(res[rc].get("match")) == bool(mrows[rc].get("ccdc_isomer_realized"))]
        N.put("si.topk.pool.check_agree_with_reading_pct", si_pct(len(agree), len(comp)),
              "systems where 'crystal isomer on any frame' (this analysis, all frames, no validity gate) equals "
              "Weddell's ccdc_isomer_realized (which counts topology-valid frames only)", src)
        N.put("si.topk.pool.n_errors", sum(1 for rc in pool_refs if "error" in res.get(rc, {})),
              "systems whose fingerprinting failed (counted as not determinable)", src)
        variants = [("emitted order, any frame", first_indices(res, mrows, "emitted")),
                    ("emitted order, hard-free frame", first_indices(res, mrows, "emitted", only_clean=True)),
                    ("clean-first order, any frame", first_indices(res, mrows, "clean_first"))]
        cf = (cfg.get("manta") or {}).get("clean_first") or {}
        if PI.input_exists(cf.get("rows")):
            cr = load_rows_by_refcode(cf["rows"])
            cres, _ = topk_series("pool_cleanfirst_" + os.path.basename(cf["rows"])[:-5], cf["rows"], pool_refs,
                                  tools.pool, cfg, workers)
            if cres:
                variants.append(("clean-first emission (run)", first_indices(cres, cr, "emitted")))
        for name, fi in variants:
            d = [rc for rc in denom if fi.get(rc) != "unaligned"]
            curve, W = topk_curve({rc: fi.get(rc) for rc in d}, mol_w, d)
            series.append(("pool", "manta", name, curve, W))
            rows_out.append(["pool (per molecule)", "MANTA", name, round(W, 1)] + curve)
            key = name.replace(",", "").replace(" ", "_").replace("-", "_").replace("(", "").replace(")", "")
            for k in (1, 3, 5, 10, 20, 40):
                N.put(f"si.topk.pool.manta.{key}.k{k}_pct", curve[k - 1],
                      f"% of distinct molecules (crystal isomer fingerprint computable) whose crystal isomer is "
                      f"among the first {k} frames; {name}", src)
            N.put(f"si.topk.pool.manta.{key}.n_molecules", round(W, 1), "denominator (distinct molecules)", src)
    else:
        rows_out.append(["pool (per molecule)", "MANTA", f"pending: {err}", None] + [None] * KMAX)
    # --- bench, per tool (per entry), emission order
    bench_refs = tools.members
    bres = {}
    for t in TOOLS:
        if not tools.has_reading(t):
            rows_out.append(["bench", TOOL_NAME[t], "pending: no reading", None] + [None] * KMAX)
            continue
        rp = tools.tool_cfg[t].get("rows")
        if t == "manta" and not (cfg.get("bench") or {}).get("manta_rows"):
            rp = tools.manta_rows_path
        r, err = topk_series(os.path.basename(rp)[:-5], rp, bench_refs, tools.pool, cfg, workers)
        if r is None:
            rows_out.append(["bench", TOOL_NAME[t], f"pending: {err}", None] + [None] * KMAX)
            continue
        bres[t] = r
    union = sorted({rc for r in bres.values() for rc, d in r.items() if d.get("cc_ok")})
    built_all = [rc for rc in union if all((bres[t].get(rc) or {}).get("n", 0) > 0 for t in bres)]
    for subset, refs in (("bench, all determinable", union), ("bench, built by every tool", built_all)):
        for t, r in bres.items():
            rows_t = tools.rows[t]
            for name, fi in (("emitted order, any frame", first_indices(r, rows_t, "emitted")),
                             ("emitted order, hard-free frame", first_indices(r, rows_t, "emitted", only_clean=True))):
                fi = {rc: (None if v == "unaligned" else v) for rc, v in fi.items()}
                curve, W = topk_curve(fi, tools.weights(refs), refs)
                W = wn(W)
                series.append((subset, t, name, curve, W))
                rows_out.append([subset + " (per molecule)", TOOL_NAME[t], name, W] + curve)
                if subset == "bench, all determinable":
                    key = name.replace(",", "").replace(" ", "_").replace("-", "_")
                    for k in (1, 5, 10, 40):
                        N.put(f"si.topk.bench.{t}.{key}.k{k}_pct", curve[k - 1],
                              f"% of bench molecules with a determinable crystal isomer whose crystal isomer is among "
                              f"the first {k} frames of {TOOL_NAME[t]} ({name}); not built = not found; each "
                              f"distinct molecule weighs 1", "bench readings")
        N.put(f"si.topk.bench.n_{subset.split(', ')[1].replace(' ', '_')}", wn(sum(tools.weights(refs).values())),
              f"bench molecules in the subset '{subset}' (distinct molecules)", "bench readings")
        N.put(f"si.topk.bench.n_entries_{subset.split(', ')[1].replace(' ', '_')}", len(refs),
              f"bench entries in the subset '{subset}'", "bench readings")
    si_write_csv("si_topk_crystal_isomer.csv", ["set", "tool", "order", "n_denominator"] + [f"k{k}" for k in ks],
                 rows_out)
    # --- figure
    fig = ST.house_figure("double", 68)
    axs = [fig.add_axes(ST.mm_rect(fig, 13 + i * 60, 13, 46, 42)) for i in range(3)]
    styles = {"emitted order, any frame": "-", "emitted order, hard-free frame": "--",
              "clean-first order, any frame": ":", "clean-first emission (run)": "-."}
    titles = ["MANTA, pool", "Comparison set, any frame", "Comparison set, hard-free frame"]
    n_ttl = [None, None, None]                  # molecules in the denominator, shown in the title
    for ax, ttl in zip(axs, titles):
        ax.set_xlim(1, KMAX)
        ax.set_ylim(0, 100)
        ax.set_xlabel("first k frames")
        ST.ygrid(ax)
        ax.set_title(ttl)
    axs[0].set_ylabel("crystal isomer found (%)")
    for subset, t, name, curve, W in series:
        if subset == "pool":
            axs[0].plot(ks, curve, ls=styles.get(name, "-"), color=TOOL_COLOUR["manta"],
                        label=name.replace(" order", "").replace(" emission (run)", ", run"))
            n_ttl[0] = W
        elif subset == "bench, all determinable":
            ax = axs[1] if name.endswith("any frame") else axs[2]
            ax.plot(ks, curve, color=TOOL_COLOUR.get(t, "#555555"), label=TOOL_LABEL[t])
            n_ttl[1 if ax is axs[1] else 2] = W
    if not any(s[0] == "pool" for s in series):
        ST.placeholder_panel(axs[0], "MANTA pool: pending", "eye package missing", tag="pending")
    for ax, ttl, n_ in zip(axs, titles, n_ttl):
        if n_:
            ax.set_title(f"{ttl}\n(n = {n_:.0f} molecules)", linespacing=1.1)
    axs[0].legend(loc="lower right", fontsize=4.8)
    axs[1].legend(loc="lower right", fontsize=4.8)
    axs[2].legend(loc="lower right", fontsize=4.8)
    for i in range(3):
        ST.panel_letter(fig, "abc"[i], 2 + i * 60, 2)
    status_tag(ST, fig)
    return save_si_figure(ST, fig, "si_topk_crystal_isomer")


# ============================================================================ (b) cost
def analysis_cost(cfg, N, tools, mol_w):
    ST = house()
    N.drop_prefix("si.cost.")
    rows_out, vals = [], []
    per_tool = {}
    for scope in ("bench", "pool"):
        for t in TOOLS:
            if scope == "pool" and t != "manta":
                continue
            meta = tools.meta(t)
            # the pool scope reads MANTA's pool reading, also when the bench set has its own MANTA reading
            rows = (tools.manta_rows if scope == "pool" else tools.rows.get(t)) or {}
            if not meta or not rows:
                rows_out.append([scope, TOOL_NAME[t], "pending"] + [None] * 13)
                continue
            refs = tools.members if scope == "bench" else sorted(meta)
            wall, clean_fr, n_to, n_cached, n_na, tl, spcf = [], [], [], 0, [], set(), []
            timed, spcf_rc = [], []
            for rc in refs:
                mt = meta.get(rc) or {}
                if mt.get("timeout_s"):
                    tl.add(float(mt["timeout_s"]))
                st = str(mt.get("status"))
                if st == "cached":
                    n_cached += 1
                    continue
                if st == "not_admissible":
                    n_na.append(rc)
                    continue
                if st == "timeout":
                    n_to.append(rc)
                w = mt.get("wall_s")
                if w is None:
                    continue
                r = rows.get(rc) or {}
                c = (r.get("n_frames", 0) - (r.get("n_hard_frames") or 0)) if "n_frames" in r else 0
                wall.append(float(w))
                clean_fr.append(c)
                timed.append(rc)
                vals.append([scope, TOOL_NAME[t], round(float(w), 2), c, st, rc])
                if c > 0:
                    spcf.append(float(w) / c)
                    spcf_rc.append(rc)
            if not wall:
                rows_out.append([scope, TOOL_NAME[t], "pending (no wall times)"] + [None] * 13)
                continue
            w = np.array(wall)
            mw = tools.weights(timed)                    # every distinct molecule weighs 1
            ww = np.array([mw[rc] for rc in timed])
            tot_c = float(sum(ww * np.array(clean_fr)))
            d = dict(n_timed=wn(ww.sum()), median_s=wquant(w, ww, 0.5), p90_s=wquant(w, ww, 0.9),
                     total_h=float(w.sum() / 3600), clean_frames=wn(tot_c),
                     s_per_clean_frame_pooled=(float((ww * w).sum() / tot_c) if tot_c else None),
                     s_per_clean_frame_median=(wquant(spcf, [mw[rc] for rc in spcf_rc], 0.5) if spcf else None),
                     n_systems_without_clean_frame=wn(sum(mw[rc] for rc, c in zip(timed, clean_fr) if c == 0)),
                     n_timeout=wn(sum(tools.weights(n_to).values())), n_cache_hits_excluded=n_cached,
                     n_not_admissible=wn(sum(tools.weights(n_na).values())),
                     time_limit_s=(max(tl) if tl else None), n_timed_entries=len(w))
            per_tool[(scope, t)] = d
            rows_out.append([scope, TOOL_NAME[t], "measured"] + list(d.values()))
            for k, v in d.items():
                N.put(f"si.cost.{scope}.{t}.{k}", v,
                      f"{TOOL_NAME[t]} on the {scope} set: {k.replace('_', ' ')} (wall time per run as run; every "
                      f"distinct molecule weighs 1 (weighted medians; total_h and n_timed_entries are per run); "
                      f"MANTA build-cache hits excluded; timeouts counted with their wall time)",
                      "run metadata + reading")
    # xTB relaxation cost (all frames, all spin slots) from the spin CSVs
    for t, p in ((cfg.get("xtb") or {}).get("spin_csv") or {}).items():
        if not PI.input_exists(p):
            continue
        per_sys = defaultdict(float)
        for r in csv.DictReader(open(p)):
            try:
                per_sys[r["refcode"]] += float(r["t_s"] or 0)
            except ValueError:
                pass
        if per_sys:
            ks = sorted(per_sys)
            v = np.array([per_sys[k] for k in ks])
            mw = tools.weights(ks)
            ww = [mw[k] for k in ks]
            N.put(f"si.cost.xtb.{t}.median_s_per_system", wquant(v, ww, 0.5),
                  f"GFN2-xTB relaxation of all frames of a {TOOL_NAME.get(t, t)} bench entry, all spin slots, summed "
                  f"single-core wall time (s); weighted median, each distinct molecule weighs 1", os.path.basename(p))
            N.put(f"si.cost.xtb.{t}.total_h", float(v.sum() / 3600), "sum over the bench runs (h)", os.path.basename(p))
            rows_out.append(["bench", f"{TOOL_NAME.get(t, t)} + xTB (all slots)", "measured", wn(sum(ww)),
                             wquant(v, ww, 0.5), wquant(v, ww, 0.9), float(v.sum() / 3600)] + [None] * 8 + [len(v)])
    hdr = ["set", "tool", "status", "n_timed_molecules", "median_s", "p90_s", "total_h", "clean_frames",
           "s_per_clean_frame_pooled", "s_per_clean_frame_median", "n_molecules_without_clean_frame", "n_timeout",
           "n_cache_hits_excluded", "n_not_admissible", "time_limit_s", "n_timed_entries"]
    si_write_csv("si_cost_per_tool.csv", hdr, rows_out)
    wts = {}                                            # refcode -> molecule weight (no identifiers written)
    for v in vals:
        wts.setdefault((v[0], v[1]), []).append(v[5])
    wts = {k: tools.weights(r) for k, r in wts.items()}
    for v in vals:
        v[5] = round(wts[(v[0], v[1])][v[5]], 6)
    vals.sort(key=lambda r: (r[0], r[1], r[2]))
    si_write_csv("si_cost_values.csv", ["set", "tool", "wall_s", "clean_frames", "status", "w_molecule"], vals)
    # --- figure: (a) ECDF of wall time per system (bench), time limits; (b) s per clean frame
    fig = ST.house_figure("double", 64)
    ax1 = fig.add_axes(ST.mm_rect(fig, 14, 9, 74, 42))
    ax2 = fig.add_axes(ST.mm_rect(fig, 110, 9, 68, 38))
    for t in TOOLS:
        d = per_tool.get(("bench", t))
        if not d:
            continue
        sel = sorted((r[2], r[5]) for r in vals if r[0] == "bench" and r[1] == TOOL_NAME[t])
        cw = np.cumsum([b for _, b in sel])
        ax1.step([a for a, _ in sel], cw / cw[-1] * 100, where="post", color=TOOL_COLOUR[t], label=TOOL_LABEL[t])
        if d["time_limit_s"]:
            ax1.axvline(d["time_limit_s"], color=TOOL_COLOUR[t], lw=0.5, ls=(0, (2, 2)))
    ax1.set_xscale("log")
    ax1.set_xlabel("wall time per molecule (s, log)")
    ax1.set_ylabel("molecules (%)")
    ax1.set_ylim(0, 100)
    ax1.set_title("Wall time per molecule (dashed: time limit)")
    ST.ygrid(ax1)
    ax1.legend(loc="upper left", fontsize=4.8)   # lower right ran into the curves and the time-limit lines (24.11.2026)
    for i, t in enumerate(TOOLS):
        d = per_tool.get(("bench", t))
        if d and d["s_per_clean_frame_pooled"]:
            ax2.plot(i, d["s_per_clean_frame_pooled"], "o", ms=3.5, color=TOOL_COLOUR[t], zorder=3)
            ax2.annotate(f"{d['s_per_clean_frame_pooled']:.0f}", (i, d["s_per_clean_frame_pooled"]),
                         xytext=(0, 4), textcoords="offset points", ha="center", va="bottom", fontsize=5)
        else:
            ax2.text(i, 1.5, "pending", rotation=90, ha="center", va="bottom", fontsize=5, color=ST.PALETTE["prelim_ink"])
    ax2.set_yscale("log")
    ax2.set_ylim(1, 1000)
    ax2.set_xlim(-0.6, len(TOOLS) - 0.4)
    ax2.set_xticks(range(len(TOOLS)))
    ax2.set_xticklabels([TOOL_LABEL[t] for t in TOOLS], rotation=30, ha="right")
    ax2.set_ylabel("s per clean frame (pooled, log)")
    ax2.set_title("Cost of one clean frame")
    ST.ygrid(ax2)
    ST.panel_letter(fig, "a", 2, 2)
    ST.panel_letter(fig, "b", 97, 2)
    status_tag(ST, fig)
    return save_si_figure(ST, fig, "si_cost_per_tool")


# ============================================================================ (c) chemical space
LIGAND_CLASSES = ["carbonyl", "cyanide", "halide", "phosphine", "NHC/carbene", "Cp/arene", "pyridine-type",
                  "bipy/phen", "amine", "carboxylate", "O-donor other", "S/Se donor", "macrocycle", "other"]


def ligand_classes_of(lig):
    """Classes of ONE free ligand of the decomposition (smiles + donor indices coordList).
    Ligand-level classes first (NHC/carbene flag, macrocycle, hapto -> Cp/arene, halide, carbonyl,
    cyanide, bipy/phen), then one class per remaining donor atom.  Returns a set."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    smi, don = lig.get("smiles") or "", list(lig.get("coordList") or [])
    m = Chem.MolFromSmiles(smi)
    if m is None:
        m = Chem.MolFromSmiles(smi, sanitize=False)
        if m is None:
            return {"other"}
        m.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(m)
    don = [d for d in don if d < m.GetNumAtoms()]
    heavy = [a for a in m.GetAtoms() if a.GetAtomicNum() > 1]
    sym = [m.GetAtomWithIdx(d).GetSymbol() for d in don]
    rings = [set(r) for r in m.GetRingInfo().AtomRings()]
    out, used = set(), set()
    if "carbene" in (lig.get("flags") or []):
        out.add("NHC/carbene")
        used |= {d for d in don if m.GetAtomWithIdx(d).GetSymbol() == "C"}
    if len(don) >= 3 and any(len(r) >= 9 and len(r & set(don)) >= 3 for r in rings):
        return {"macrocycle"}
    if len(don) >= 4 and rings and all(any(d in r for r in rings) for d in don) \
            and all(s == "N" for s in sym) and Chem.GetShortestPath(m, don[0], don[-1]) and \
            len(set().union(*rings)) >= 16 and all(len(Chem.GetShortestPath(m, a, b)) <= 7 for a in don for b in don if a != b):
        return {"macrocycle"}          # porphyrin / corrole / phthalocyanine: SSSR splits the big ring
    bonded = [(a, b) for i, a in enumerate(don) for b in don[i + 1:] if m.GetBondBetweenAtoms(a, b) is not None]
    if bonded:
        hap = {x for p in bonded for x in p}
        out.add("Cp/arene" if any(len(r & hap) >= 3 for r in rings) else "other")
        used |= hap
    if len(heavy) == 1 and sym and sym[0] in ("F", "Cl", "Br", "I"):
        return out | {"halide"}
    if len(heavy) == 2 and sym == ["C"]:
        other = [a.GetSymbol() for a in heavy if a.GetIdx() != don[0]]
        if other == ["O"]:
            return out | {"carbonyl"}
        if other == ["N"]:
            return out | {"cyanide"}
    arom_n = [d for d in don if d not in used and m.GetAtomWithIdx(d).GetSymbol() == "N"
              and m.GetAtomWithIdx(d).GetIsAromatic()]
    for i, a in enumerate(arom_n):
        for b in arom_n[i + 1:]:
            p = Chem.GetShortestPath(m, a, b)
            in6 = all(any(len(r) == 6 and x in r for r in rings) for x in (a, b))
            if len(p) == 4 and in6:
                out.add("bipy/phen")
                used |= {a, b}
    for d in don:
        if d in used:
            continue
        at = m.GetAtomWithIdx(d)
        s = at.GetSymbol()
        if s == "P":
            out.add("phosphine")
        elif s == "N":
            amide = any(nb.GetSymbol() == "C" and any(b2.GetBondType() == Chem.BondType.DOUBLE and
                                                      b2.GetOtherAtom(nb).GetSymbol() in ("O", "S")
                                                      for b2 in nb.GetBonds()) for nb in at.GetNeighbors())
            if at.GetIsAromatic():
                out.add("pyridine-type")
            elif all(b.GetBondType() == Chem.BondType.SINGLE for b in at.GetBonds()) and not amide:
                out.add("amine")
            else:
                out.add("other")
        elif s == "O":
            carbox = any(nb.GetSymbol() == "C" and nb.GetDegree() == 3 and
                         sum(1 for x in nb.GetNeighbors() if x.GetSymbol() == "O") >= 2 for nb in at.GetNeighbors())
            out.add("carboxylate" if carbox else "O-donor other")
        elif s in ("S", "Se"):
            out.add("S/Se donor")
        else:
            out.add("other")
    return out or {"other"}


def system_ligand_classes(cfg, path=None):
    """{refcode: (metal, set of ligand classes)} from the decomposition file (default: the pool's,
    manta.decomposition; `path`: another file of bench_competitors/delfin_decomp.py); cached privately."""
    p = path or (cfg.get("manta") or {}).get("decomposition")
    if not PI.input_exists(p):
        return None
    cpath = os.path.join(cfg["roots"]["private"], f"ligand_classes_{os.path.basename(p)}.json")
    if os.path.exists(cpath) and os.path.getmtime(cpath) > max(os.path.getmtime(p), os.path.getmtime(__file__)):
        return {k: (v[0], set(v[1])) for k, v in json.load(open(cpath)).items()}
    out = {}
    for line in open(p):
        d = json.loads(line)
        if d.get("status") != "ok":
            out[d["refcode"]] = (d.get("metal"), {"unclassified"})
            continue
        cl = set()
        for L in d.get("ligands") or []:
            try:
                cl |= ligand_classes_of(L)
            except Exception:  # noqa: BLE001
                cl.add("other")
        out[d["refcode"]] = (d.get("metal"), cl)
    json.dump({k: [v[0], sorted(v[1])] for k, v in out.items()}, open(cpath, "w"))
    return out


def analysis_chemspace(cfg, N, tools, mol_w, top_metals=16, min_n=10):
    ST = house()
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    N.drop_prefix("si.chemspace.")
    LC = system_ligand_classes(cfg)
    if LC is None:
        si_write_csv("si_chemspace_metal_ligand.csv", ["status"], [["pending: decomposition missing"]])
        fig = ST.house_figure("double", 60)
        ax = fig.add_axes([0.05, 0.05, 0.9, 0.85])
        ST.placeholder_panel(ax, "Chemical-space map", "ligand decomposition missing", tag="pending")
        return save_si_figure(ST, fig, "si_chemspace_map")
    src = os.path.basename((cfg.get("manta") or {}).get("decomposition"))
    mrows = tools.manta_rows
    cell_w, cell_c, cls_w, cls_c, met_w = Counter(), Counter(), Counter(), Counter(), Counter()
    for rc, r in mrows.items():
        metal, cl = LC.get(rc, (None, {"unclassified"}))
        w = mol_w.get(rc, 1.0)
        c = w if is_clean_system(r) else 0.0
        met_w[metal] += w
        for k in cl:
            cell_w[(metal, k)] += w
            cell_c[(metal, k)] += c
            cls_w[k] += w
            cls_c[k] += c
    metals = [m for m, _ in met_w.most_common() if m][:top_metals]
    classes = [c for c in LIGAND_CLASSES if cls_w[c] > 0]
    rows_out = []
    for m in metals + ["all"]:
        for c in classes:
            w = cls_w[c] if m == "all" else cell_w[(m, c)]
            cc = cls_c[c] if m == "all" else cell_c[(m, c)]
            rows_out.append(["pool (per molecule)", "MANTA", m, c, round(w, 2), round(cc, 2),
                             si_pct(cc, w) if w >= min_n else None])
    for c in classes:
        slug = c.replace("/", "_").replace(" ", "_").replace("-", "_")
        N.put(f"si.chemspace.pool.manta.{slug}.clean_pct", si_pct(cls_c[c], cls_w[c]),
              f"% of built distinct molecules with a '{c}' ligand that are clean (MANTA, pool)", src)
        N.put(f"si.chemspace.pool.manta.{slug}.n_molecules", round(cls_w[c], 1),
              f"built distinct molecules with a '{c}' ligand", src)
    trows, tool_cells = [], {}
    for t in TOOLS:
        rows = tools.rows.get(t)
        if not rows:
            continue
        for c in classes:
            refs = [rc for rc in tools.members if c in LC.get(rc, (None, set()))[1]]
            bw = tools.weights(refs)                 # each distinct bench molecule weighs 1
            n_w = sum(bw.values())
            n_clean = sum(bw[rc] for rc in refs if is_clean_system(rows.get(rc)))
            tool_cells[(t, c)] = (n_w, si_pct(n_clean, n_w) if n_w >= min_n else None)
            trows.append(["bench (per molecule)", TOOL_NAME[t], "all", c, wn(n_w), wn(n_clean), tool_cells[(t, c)][1]])
    si_write_csv("si_chemspace_metal_ligand.csv", ["set", "tool", "metal", "ligand_class", "n_molecules",
                                                   "n_clean", "clean_pct"], rows_out + trows)
    comp = Counter(k for rc in mrows for k in LC.get(rc, (None, {"unclassified"}))[1])
    si_write_csv("si_ligand_class_census.csv", ["ligand_class", "n_pool_entries_with_class"],
                 [[c, comp[c]] for c in LIGAND_CLASSES + ["unclassified"]])
    fig = ST.house_figure("double", 122)
    ax = fig.add_axes(ST.mm_rect(fig, 16, 30, 100, 76))
    M = np.full((len(metals), len(classes)), np.nan)
    for i, m in enumerate(metals):
        for j, c in enumerate(classes):
            if cell_w[(m, c)] >= min_n:
                M[i, j] = 100 * cell_c[(m, c)] / cell_w[(m, c)]
    cmap = plt.get_cmap("Blues").copy()
    cmap.set_bad("#F0F0F0")
    im = heatmap(ax, M, cmap=cmap, norm=Normalize(0, 100))
    for i, m in enumerate(metals):
        for j, c in enumerate(classes):
            n = cell_w[(m, c)]
            if n >= 1:
                ax.text(j, i, f"{n:.0f}", ha="center", va="center", fontsize=3.8,
                        color="white" if (not np.isnan(M[i, j]) and M[i, j] > 60) else "#444444")
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels(classes, rotation=55, ha="left", rotation_mode="anchor")
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(metals)))
    ax.set_yticklabels(metals)
    ax.set_xlabel("MANTA, pool: clean molecules (%); cell text = molecules; grey = fewer than "
                  f"{min_n}")
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cb.solids.set_rasterized(False)
    cb.set_label("clean (%)")
    ax2 = fig.add_axes(ST.mm_rect(fig, 148, 30, 30, 76))
    tl = [t for t in TOOLS if any((t, c) in tool_cells for c in classes)]
    B = np.full((len(classes), len(tl)), np.nan)
    for j, t in enumerate(tl):
        for i, c in enumerate(classes):
            v = tool_cells.get((t, c), (0, None))[1]
            if v is not None:
                B[i, j] = v
    heatmap(ax2, B, cmap=cmap, norm=Normalize(0, 100))
    for j, t in enumerate(tl):
        for i, c in enumerate(classes):
            n, v = tool_cells.get((t, c), (0, None))
            if n:
                ax2.text(j, i, f"{v:.0f}" if v is not None else f"({n:.0f})", ha="center", va="center", fontsize=3.8,
                         color="white" if (v is not None and v > 60) else "#444444")
    ax2.set_xticks(range(len(tl)))
    ax2.set_xticklabels([TOOL_LABEL[t] for t in tl], rotation=55, ha="left", rotation_mode="anchor")
    ax2.xaxis.tick_top()
    ax2.set_yticks(range(len(classes)))
    ax2.set_yticklabels(classes)
    ax2.set_xlabel(f"Comparison set:\nclean molecules (%);\n(n): fewer than {min_n}")
    ST.panel_letter(fig, "a", 2, 2)
    ST.panel_letter(fig, "b", 124, 2)
    status_tag(ST, fig)
    return save_si_figure(ST, fig, "si_chemspace_map")


# ============================================================================ (d) defect taxonomy
def analysis_taxonomy(cfg, N, tools, mol_w, top=10, min_n=20):
    ST = house()
    import build_paper_data as BPD
    N.drop_prefix("si.taxonomy.")
    mrows = tools.manta_rows
    LC = system_ligand_classes(cfg) or {}
    groups = defaultdict(list)
    for rc, r in mrows.items():
        if "n_frames" not in r:
            continue
        smi = tools.pool.get(rc)
        sc = BPD.smiles_class(smi)["cls"] if smi else "not in pool"
        groups[("structural class", sc)].append(rc)
        for c in LC.get(rc, (None, set()))[1]:
            groups[("ligand class", c)].append(rc)
    tot = Counter()
    for rc, r in mrows.items():
        for k, v in (r.get("fv_types") or {}).items():
            tot[k] += mol_w.get(rc, 1.0) * v
    types = [k for k, _ in tot.most_common(top)]
    order = [("structural class", c) for c in BPD.CLASS_ORDER] + [("ligand class", c) for c in LIGAND_CLASSES]
    src = os.path.basename(tools.manta_rows_path or "")
    rows_out, M, ylab = [], [], []
    for g in order:
        refs = groups.get(g, [])
        if not refs:
            continue
        W = sum(mol_w.get(rc, 1.0) for rc in refs)
        fr = sum(mol_w.get(rc, 1.0) * (mrows[rc].get("n_frames") or 0) for rc in refs)
        hard = sum(mol_w.get(rc, 1.0) * (mrows[rc].get("n_hard_frames") or 0) for rc in refs)
        cnt = Counter()
        for rc in refs:
            for k, v in (mrows[rc].get("fv_types") or {}).items():
                cnt[k] += mol_w.get(rc, 1.0) * v
        dom = cnt.most_common(1)[0] if cnt else (None, 0)
        rates = [si_pct(cnt[t], fr) for t in types]
        other = si_pct(sum(v for k, v in cnt.items() if k not in types), fr)
        rows_out.append([g[0], g[1], round(W, 1), round(fr, 1), si_pct(hard, fr), dom[0],
                         si_pct(dom[1], sum(cnt.values()))] + rates + [other])
        if W >= min_n:
            M.append([x if x is not None else 0.0 for x in rates])
            ylab.append(f"{g[1].replace('<=', '≤').replace('>=', '≥').replace('(eta)', '(η)')} ({W:.0f})")
            slug = (g[1].replace(" ", "_").replace("/", "_").replace("<=", "le").replace(">=", "ge")
                    .replace("(", "").replace(")", "").replace("-", "_"))
            N.put(f"si.taxonomy.pool.{slug}.dominant_class", dom[0],
                  f"hard-finding class carried by most frames in the {g[0]} '{g[1]}' (MANTA pool, per molecule)", src)
            N.put(f"si.taxonomy.pool.{slug}.dominant_share_pct", si_pct(dom[1], sum(cnt.values())),
                  "% of all hard findings of the group that belong to the dominant class", src)
            N.put(f"si.taxonomy.pool.{slug}.hard_frame_pct", si_pct(hard, fr), "hard frames (%) of the group", src)
    for t in TOOLS:
        rows = tools.rows.get(t)
        if not rows:
            continue
        cnt, fr = Counter(), 0
        for rc in tools.members:
            r = rows.get(rc) or {}
            fr += r.get("n_frames") or 0
            for k, v in (r.get("fv_types") or {}).items():
                cnt[k] += v
        dom = cnt.most_common(1)[0] if cnt else (None, 0)
        rows_out.append(["bench tool", TOOL_NAME[t], len(tools.members), fr,
                         si_pct(sum((rows.get(rc) or {}).get("n_hard_frames") or 0 for rc in tools.members), fr),
                         dom[0], si_pct(dom[1], sum(cnt.values()))] + [si_pct(cnt[x], fr) for x in types]
                        + [si_pct(sum(v for k, v in cnt.items() if k not in types), fr)])
        N.put(f"si.taxonomy.bench.{t}.dominant_class", dom[0], f"dominant hard-finding class of {TOOL_NAME[t]} on "
              "the bench (frames carrying it)", "bench reading")
    si_write_csv("si_defect_taxonomy.csv", ["grouping", "group", "n_systems", "n_frames", "hard_frame_pct",
                                            "dominant_class", "dominant_share_of_findings_pct"]
                 + [f"{t}_frame_pct" for t in types] + ["other_classes_frame_pct"], rows_out)
    fig = ST.house_figure("double", 124)
    ax = fig.add_axes(ST.mm_rect(fig, 34, 30, 124, 88))
    A = np.array(M, float) if M else np.zeros((1, len(types)))
    im = heatmap(ax, A, cmap="Reds", vmin=0, vmax=max(10.0, float(np.nanmax(A))))
    for i, row in enumerate(M):
        j = int(np.argmax(row)) if any(row) else None
        for jj, v in enumerate(row):
            if v >= 1:
                ax.text(jj, i, f"{v:.0f}", ha="center", va="center", fontsize=3.8,
                        fontweight="bold" if jj == j else "normal", color="white" if v > 25 else "#333333")
    ax.set_xticks(range(len(types)))
    from lib.labels import finding_name
    ax.set_xticklabels([finding_name(t) for t in types], rotation=50, ha="left", rotation_mode="anchor")
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(ylab)))
    ax.set_yticklabels(ylab)
    ax.axhline(sum(1 for g in order if g[0] == "structural class" and
                   sum(mol_w.get(rc, 1.0) for rc in groups.get(g, [])) >= min_n) - 0.5, color="#222222", lw=0.6)
    ax.set_xlabel("MANTA, pool: frames carrying the hard-finding class (%); bold = dominant class of the row; "
                  "(n) = molecules")
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    ST.vector_colorbar(cb)                 # vector colour bar without hairline seams (figures/style)
    cb.set_label("frames (%)")
    status_tag(ST, fig)
    return save_si_figure(ST, fig, "si_defect_taxonomy")


# ============================================================================ (e) xTB / spin
def analysis_xtb(cfg, N, tools, mol_w):
    ST = house()
    N.drop_prefix("si.xtb.")
    X = cfg.get("xtb") or {}
    readings = X.get("readings") or {}
    rows_out, res = [], {}
    for t, rd in readings.items():
        start = load_rows_by_refcode((rd or {}).get("start"))
        for slot in [k for k in (rd or {}) if k != "start"]:
            after = load_rows_by_refcode(rd[slot])
            if not (start and after):
                rows_out.append([TOOL_NAME.get(t, t), slot, "pending"] + [None] * 14)
                continue
            refs = sorted(rc for rc in set(start) & set(after) & set(tools.members or start)
                          if "n_frames" in start[rc] and "n_frames" in after[rc])

            mw = tools.weights(refs)                 # every distinct molecule weighs 1

            def _xtb_agg(R, refs=refs, mw=mw):
                nf = sum(mw[rc] * R[rc]["n_frames"] for rc in refs)
                nh = sum(mw[rc] * (R[rc].get("n_hard_frames") or 0) for rc in refs)
                cl = sum(mw[rc] for rc in refs if is_clean_system(R[rc]))
                det = [rc for rc in refs if R[rc].get("ccdc_isomer_realized") is not None]
                ml = [rc for rc in refs if R[rc].get("ml_len_worst_delta") is not None]
                mlr = [rc for rc in refs if R[rc].get("ml_len_realized") is not None]
                return dict(hard_pct=si_pct(nh, nf), clean_pct=si_pct(cl, sum(mw.values())),
                            xtal_pct=si_pct(sum(mw[rc] for rc in det if R[rc]["ccdc_isomer_realized"]),
                                            sum(mw[rc] for rc in det)),
                            ml_worst_median=wquant([abs(R[rc]["ml_len_worst_delta"]) for rc in ml],
                                                   [mw[rc] for rc in ml], 0.5) if ml else None,
                            ml_ok_pct=si_pct(sum(mw[rc] for rc in mlr if R[rc]["ml_len_realized"]),
                                             sum(mw[rc] for rc in mlr)))
            a, b = _xtb_agg(start), _xtb_agg(after)
            lost = wn(sum(mw[rc] for rc in refs if start[rc].get("ccdc_isomer_realized") is True
                          and after[rc].get("ccdc_isomer_realized") is not True))
            gained = wn(sum(mw[rc] for rc in refs if start[rc].get("ccdc_isomer_realized") is not True
                            and after[rc].get("ccdc_isomer_realized") is True))
            d = dict(n_systems=wn(sum(mw.values())), hard_pct_start=a["hard_pct"], hard_pct_xtb=b["hard_pct"],
                     delta_hard_pp=(None if None in (a["hard_pct"], b["hard_pct"]) else round(b["hard_pct"] - a["hard_pct"], 3)),
                     clean_pct_start=a["clean_pct"], clean_pct_xtb=b["clean_pct"],
                     xtal_pct_start=a["xtal_pct"], xtal_pct_xtb=b["xtal_pct"], xtal_lost=lost, xtal_gained=gained,
                     ml_worst_median_start=a["ml_worst_median"], ml_worst_median_xtb=b["ml_worst_median"],
                     ml_ok_pct_start=a["ml_ok_pct"], ml_ok_pct_xtb=b["ml_ok_pct"])
            res[(t, slot)] = d
            rows_out.append([TOOL_NAME.get(t, t), slot, "measured"] + list(d.values()))
            for k, v in d.items():
                N.put(f"si.xtb.{t}.{slot}.{k}", v,
                      f"{TOOL_NAME.get(t, t)}, GFN2-xTB spin slot {slot} ({(X.get('slots_meaning') or {}).get(slot, '')}): "
                      f"{k.replace('_', ' ')}; start = reading of the unrelaxed frames, same molecules; M-L = |worst "
                      f"metal-ligand distance - crystal| (A) per molecule; each distinct molecule weighs 1 "
                      f"(n_systems = distinct molecules)", f"{os.path.basename(rd['start'])} vs "
                      f"{os.path.basename(rd[slot])}")
    csvrows = []
    for t, p in (X.get("spin_csv") or {}).items():
        if not PI.input_exists(p):
            continue
        by = defaultdict(Counter)
        for r in csv.DictReader(open(p)):
            s = f"s{r['slot']}"
            by[s]["frames"] += 1
            if r["status"] == "converged":
                by[s]["conv"] += 1
                by[s]["graph"] += r["graph_changed"] == "True"
                by[s]["cn"] += (r["cn_start"] != r["cn_end"])
                if r.get("dE_to_min_kcal") not in (None, "") and float(r["dE_to_min_kcal"]) == 0.0:
                    by[s]["emin"] += 1
        for s, c in sorted(by.items()):
            e = dict(conv_pct=si_pct(c["conv"], c["frames"]), graph_changed_pct=si_pct(c["graph"], c["conv"]),
                     cn_changed_pct=si_pct(c["cn"], c["conv"]), lowest_energy_pct=si_pct(c["emin"], c["conv"]))
            csvrows.append([TOOL_NAME.get(t, t), s, c["frames"]] + list(e.values()))
            for k, v in e.items():
                N.put(f"si.xtb.{t}.{s}.{k}", v, f"{TOOL_NAME.get(t, t)} frames, xTB slot {s}: {k.replace('_', ' ')} "
                      "(bond graph at 1.3 x covalent radii against the start frame; % of converged geometries)",
                      os.path.basename(p))
    hdr = ["tool", "slot", "status", "n_molecules", "hard_pct_start", "hard_pct_xtb", "delta_hard_pp", "clean_pct_start",
           "clean_pct_xtb", "xtal_isomer_pct_start", "xtal_isomer_pct_xtb", "xtal_isomer_lost", "xtal_isomer_gained",
           "ml_worst_dev_median_start_A", "ml_worst_dev_median_xtb_A", "ml_ok_pct_start", "ml_ok_pct_xtb"]
    if not rows_out:
        rows_out = [[TOOL_NAME[t], s, "pending"] + [None] * 14 for t in ("manta", "architector", "molsimplify")
                    for s in ("s0", "s1", "s2")]
    si_write_csv("si_xtb_spin_slots.csv", hdr, rows_out)
    si_write_csv("si_xtb_graph_changes.csv", ["tool", "slot", "frames", "converged_pct", "graph_changed_pct",
                                              "cn_changed_pct", "lowest_energy_pct"], csvrows)
    fig = ST.house_figure("double", 70)
    axs = [fig.add_axes(ST.mm_rect(fig, 13 + i * 60, 9, 46, 40)) for i in range(3)]
    slots = ["start"] + sorted({s for _, s in res})
    tl = [t for t in TOOLS if any(k[0] == t for k in res)]
    w = 0.8 / max(1, len(slots))
    import matplotlib.colors as mc
    for ax, (fa, fb, ttl) in zip(axs, (("hard_pct_start", "hard_pct_xtb", "Hard frames (%)"),
                                       ("xtal_pct_start", "xtal_pct_xtb", "Crystal isomer built (%)"),
                                       ("ml_worst_median_start", "ml_worst_median_xtb",
                                        "Worst |M-L - crystal| (Å, median)"))):
        if not res:
            ST.placeholder_panel(ax, ttl, "xTB readings missing", tag="pending")
            continue
        for i, t in enumerate(tl):
            for j, s in enumerate(slots):
                d = res.get((t, "s0" if s == "start" else s))
                if not d:
                    continue
                v = d[fa] if s == "start" else d[fb]
                if v is None:
                    continue
                base = mc.to_rgb(TOOL_COLOUR[t])
                col = tuple(1 - (1 - c) * (1 - 0.2 * j) for c in base)
                ax.bar(i + (j - (len(slots) - 1) / 2) * w, v, width=w * 0.95, color=col, edgecolor="white", lw=0.3)
        ax.set_xticks(range(len(tl)))
        ax.set_xticklabels([f"{TOOL_LABEL[t]}\nn = {(res.get((t, 's0')) or {}).get('n_systems', '')}" for t in tl],
                           rotation=25, ha="right", rotation_mode="anchor")   # upright, neighbouring names touched
        ax.set_title(ttl)
        ST.ygrid(ax)
    if res:
        slot_name = {"start": "as delivered", "s0": "relaxed, lowest multiplicity",
                     "s1": "relaxed, +2 unpaired electrons", "s2": "relaxed, +4 unpaired electrons"}
        axs[0].text(0.0, -0.52, "bars per tool, left to right (darkest first): "
                    + "; ".join(slot_name.get(x, x) for x in slots[:2]) + ";\n"
                    + "; ".join(slot_name.get(x, x) for x in slots[2:]) + "; n = molecules",
                    transform=axs[0].transAxes, fontsize=4.8, color="#555555")
    for i in range(3):
        ST.panel_letter(fig, "abc"[i], 2 + i * 60, 2)
    status_tag(ST, fig)
    return save_si_figure(ST, fig, "si_xtb_spin_slots")


# ============================================================================ (f) determinism
def _compare_archives(a, b, refs=None):
    """(n both present and non-empty, n identical coordinates) over refs (default: common files)."""
    from per_molecule import frame_body
    if not (PI.input_exists(a) and PI.input_exists(b)):
        return None
    fa = {f[:-4] for f in os.listdir(a) if f.endswith(".xyz")}
    fb = {f[:-4] for f in os.listdir(b) if f.endswith(".xyz")}
    common = sorted((set(refs) if refs else fa) & fa & fb)
    both = ident = 0
    for rc in common:
        x, y = frame_body(os.path.join(a, rc + ".xyz")), frame_body(os.path.join(b, rc + ".xyz"))
        if not x or not y:
            continue
        both += 1
        ident += x == y
    return both, ident


DET_CLASSES = ("IDENT_BUILT", "IDENT_FAIL", "CENS_BOTH", "CENS_ONE", "ND_KNOWN", "DIFF_STATUS", "DIFF_FAILMSG",
               "DIFF_NFRAMES", "DIFF_LABELS", "DIFF_ORDER", "DIFF_ATOMS", "DIFF_GEOM", "DIFF_TOL", "COORD_ONLY")


RT_TOOLS = (("manta", "MANTA"), ("architector", "Architector"), ("molsimplify", "molSimplify"), ("mace", "epic-MACE"),
            ("molassembler", "Molassembler"), ("rxembed", "rxembed"), ("mecobi_xtb", "MeCoBi (xTB)"),
            ("mecobi_norelax", "MeCoBi, no relax."))


def _determinism_runtime_panel(cfg, N, ST, ax):
    """Panel b (28.11.2026): the two repetitions of the runtime measurement (block `determinism_runtime`: the
    analysis of LAUFZEIT_MESSUNG, rep_agreement), every tool on the same calibration systems with the code path of
    its comparison run: share of the systems with output in both repetitions whose xyz files are byte-identical.
    Writes si.determinism_runtime.<tool>.* and data/tables/si_determinism_runtime.csv."""
    N.drop_prefix("si.determinism_runtime.")
    src_file = (cfg.get("determinism_runtime") or {}).get("file")
    if not PI.input_exists(src_file):
        ST.placeholder_panel(ax, "Runtime runs", "two repetitions\nof every tool", tag="pending")
        return
    A = json.load(open(src_file))["rep_agreement"]
    src = os.path.basename(src_file)
    rows = []
    for i, (t, lab) in enumerate(RT_TOOLS):
        a = A[t]
        n_out, same = int(a["both_with_output"]), int(a["bytes_same"])
        v = 100.0 * same / n_out if n_out else 0.0
        for k, val in (("n", a["n"]), ("both_with_output", n_out), ("bytes_same", same), ("bytes_same_pct", round(v, 2)),
                       ("frames_same", a["frames_same"]), ("status_same", a["status_same"])):
            N.put(f"si.determinism_runtime.{t}.{k}", val, f"{lab}, runtime measurement, repetition 1 against 2 on the "
                  "same calibration systems: " + k.replace("_", " ") + " (bytes_same: systems with output in both whose "
                  "xyz files are byte-identical)", src)
        rows.append([lab, a["n"], n_out, same, round(v, 2), a["frames_same"], a["status_same"], src])
        ax.barh(i, max(v, 0.8), color=ST.tool_colour(t), height=0.62)
        ax.text(v + 3, i, f"{same} of {n_out}", ha="left", va="center", fontsize=4.8)
    si_write_csv("si_determinism_runtime.csv", ["tool", "n", "both_with_output", "bytes_same", "bytes_same_pct",
                                                "frames_same", "status_same", "source"], rows)
    ax.set_yticks(range(len(RT_TOOLS)))
    ax.set_yticklabels([lab for _t, lab in RT_TOOLS])
    ax.set_ylim(len(RT_TOOLS) - 0.4, -0.6)
    ax.set_xlim(0, 175)
    ax.set_xticks([0, 50, 100])
    ax.set_xlabel("byte-identical (%)")
    ax.set_title("Runtime runs (2 x 144)")
    ST.xgrid(ax)


def _determinism_from_pairs(cfg, N, ST):
    """Repeat runs per tool from the pair classification (block `determinism_pairs`): one definition for
    every tool -- byte-identical xyz files; censored systems (time limit or memory kill in either run) are
    outside the denominator.  Writes si.determinism.<tool>.* and data/tables/si_determinism.csv."""
    dp = cfg.get("determinism_pairs") or {}
    src_file = dp.get("file")
    D = json.load(open(src_file))["pairs"]
    src = os.path.basename(src_file)
    rows_out, have = [], {}
    for t in TOOLS:
        key = (dp.get("tools") or {}).get(t)
        p = D.get(key) if key else None
        if not p:
            rows_out.append([TOOL_NAME[t], "pending"] + [None] * (8 + len(DET_CLASSES)) + [""])
            continue
        c = p["counts"]
        have[t] = p
        diff = sum(v for k, v in c.items() if k.startswith("DIFF") or k in ("ND_KNOWN", "COORD_ONLY"))
        vals = dict(n=p["n_systems"], censored=p["n_censored"], comparable=p["n_comparable"],
                    identical=p["n_identical"], identical_pct=si_pct(p["n_identical"], p["n_comparable"]),
                    built_both=p["n_built_both"], built_both_identical=p["n_built_both_identical"],
                    built_both_identical_pct=si_pct(p["n_built_both_identical"], p["n_built_both"]),
                    not_identical=diff)
        for k, v in vals.items():
            N.put(f"si.determinism.{t}.{k}", v, f"{TOOL_NAME[t]}, two runs of the same inputs ({key}): {k} "
                  "(identical = byte-identical xyz files, or no file in both runs with the same failure status; "
                  "censored = time limit or memory kill in either run, outside the denominator)", src)
        for k in DET_CLASSES:
            N.put(f"si.determinism.{t}.class.{k.lower()}", c.get(k, 0), f"{TOOL_NAME[t]}: systems of class {k} "
                  "(definitions in the source file)", src)
        if p.get("diff_geom_kabsch_rmsd_median_A") is not None:
            N.put(f"si.determinism.{t}.diff_geom_rmsd_median", p["diff_geom_kabsch_rmsd_median_A"],
                  f"{TOOL_NAME[t]}: median over systems with equal labels and atoms but different coordinates of the "
                  "largest per-frame RMSD after optimal superposition (no atom permutation), in Angstrom", src)
        rows_out.append([TOOL_NAME[t], key] + list(vals.values()) + [c.get(k, 0) for k in DET_CLASSES] + [src])
    si_write_csv("si_determinism.csv", ["tool", "pair", "n", "censored", "comparable", "identical", "identical_pct",
                                        "built_both", "built_both_identical", "built_both_identical_pct",
                                        "not_identical"] + [k.lower() for k in DET_CLASSES] + ["source"], rows_out)
    fig = ST.house_figure("onehalf", 56)
    ax = fig.add_axes(ST.mm_rect(fig, 14, 9, 42, 30))
    ax2 = fig.add_axes(ST.mm_rect(fig, 84, 9, 24, 34))
    det_tools = [t for t in TOOLS if (have.get(t) or {}).get("n_built_both")]
    for i, t in enumerate(det_tools):
        p = have.get(t)
        if p and p["n_built_both"]:
            v = 100 * p["n_built_both_identical"] / p["n_built_both"]
            ax.bar(i, max(v, 0.8), color=TOOL_COLOUR[t], width=0.65)
            ax.text(i, v + 2, f"{p['n_built_both_identical']}\nof {p['n_built_both']}", ha="center", va="bottom",
                    fontsize=4.8, linespacing=1.0)
        else:
            ax.text(i, 3, "pending", rotation=90, ha="center", va="bottom", fontsize=5, color=ST.PALETTE["prelim_ink"])
    ax.set_xticks(range(len(det_tools)))
    ax.set_xticklabels([TOOL_LABEL[t] for t in det_tools], rotation=30, ha="right")
    ax.set_ylim(0, 125)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_xlim(-0.6, len(det_tools) - 0.4)
    ax.set_ylabel("byte-identical (%)")   # the title says "two runs"; the long label ran into the panel letter
    ax.set_title("Two runs, same inputs")
    ST.ygrid(ax)
    _determinism_runtime_panel(cfg, N, ST, ax2)
    ST.panel_letter(fig, "a", 2, 2)
    ST.panel_letter(fig, "b", 60, 2)
    status_tag(ST, fig)
    return save_si_figure(ST, fig, "si_determinism")


def analysis_determinism(cfg, N, tools, mol_w):
    ST = house()
    N.drop_prefix("si.determinism.")
    if PI.input_exists((cfg.get("determinism_pairs") or {}).get("file")):
        return _determinism_from_pairs(cfg, N, ST)
    b = (cfg.get("bench") or {}).get("tools") or {}
    n = ident = 0
    files = [p for p in ((cfg.get("manta") or {}).get("determinism_checks") or []) if PI.input_exists(p)]
    for p in files:
        d = json.load(open(p))
        n += int(d.get("n") or 0)
        ident += int(d.get("byte_identical") or 0)
    same = {}
    if files:
        same["manta"] = (n, ident, "loop repeat sample of the shipped run (" + ", ".join(os.path.basename(p) for p in files) + ")")
    for t in ("architector", "molsimplify", "crest", "goat"):
        rep = (b.get(t) or {}).get("repeat") or {}
        if PI.input_exists(rep.get("archive")):
            refs = [ln.strip() for ln in open(rep["refs"]) if ln.strip()] if PI.input_exists(rep.get("refs")) else None
            r = _compare_archives((b.get(t) or {}).get("archive"), rep["archive"], refs)
            if r:
                same[t] = (r[0], r[1], f"second run of {len(refs) if refs else r[0]} bench systems")
    mdet = (b.get("mace") or {}).get("determinism")
    if PI.input_exists(mdet):
        idl = [ln.split() for ln in open(mdet)]
        idl = [x for x in idl if len(x) == 2 and x[1] in ("IDENT", "DIFF")]
        same["mace"] = (len(idl), sum(1 for x in idl if x[1] == "IDENT"), "second run of 10 bench systems")
    cross = {}
    for t, v in (cfg.get("cross_machine") or {}).items():
        r = _compare_archives((v or {}).get("a"), (v or {}).get("b"))
        if r:
            cross[t] = (r[0], r[1], (v or {}).get("label", "cross-machine"))
    rows_out = []
    for t in TOOLS:
        s, c = same.get(t), cross.get(t)
        rows_out.append([TOOL_NAME[t], s[0] if s else None, s[1] if s else None, si_pct(s[1], s[0]) if s else None,
                         s[2] if s else "pending", c[0] if c else None, c[1] if c else None,
                         si_pct(c[1], c[0]) if c else None, c[2] if c else "pending"])
        if s:
            N.put(f"si.determinism.{t}.same_machine_n", s[0], f"{TOOL_NAME[t]}: systems rebuilt on the same machine "
                  f"({s[2]})", "repeat archives")
            N.put(f"si.determinism.{t}.same_machine_identical", s[1], f"{TOOL_NAME[t]}: rebuilds with identical "
                  "coordinates", "repeat archives")
            N.put(f"si.determinism.{t}.same_machine_identical_pct", si_pct(s[1], s[0]),
                  f"{TOOL_NAME[t]}: % of rebuilt systems with identical coordinates (same machine)", "repeat archives")
        if c:
            N.put(f"si.determinism.{t}.cross_machine_identical_pct", si_pct(c[1], c[0]),
                  f"{TOOL_NAME[t]}: % identical coordinates across machines ({c[2]})", "repeat archives")
    si_write_csv("si_determinism.csv", ["tool", "same_machine_n", "same_machine_identical", "same_machine_identical_pct",
                                        "same_machine_source", "cross_machine_n", "cross_machine_identical",
                                        "cross_machine_identical_pct", "cross_machine_source"], rows_out)
    fig = ST.house_figure("onehalf", 56)
    ax = fig.add_axes(ST.mm_rect(fig, 14, 9, 58, 36))
    ax2 = fig.add_axes(ST.mm_rect(fig, 84, 9, 32, 36))
    for i, t in enumerate(TOOLS):
        s = same.get(t)
        if s and s[0]:
            v = 100 * s[1] / s[0]
            ax.bar(i, v, color=TOOL_COLOUR[t], width=0.65)
            ax.text(i, v + 2, f"{s[1]}/{s[0]}", ha="center", fontsize=4.8)
        else:
            ax.text(i, 3, "pending", rotation=90, ha="center", va="bottom", fontsize=5, color=ST.PALETTE["prelim_ink"])
    ax.set_xticks(range(len(TOOLS)))
    ax.set_xticklabels([TOOL_LABEL[t] for t in TOOLS], rotation=30, ha="right")
    ax.set_ylim(0, 112)
    ax.set_ylabel("identical rebuilds (%)")
    ax.set_title("Same machine")
    ST.ygrid(ax)
    if cross:
        for i, t in enumerate(TOOLS):
            c = cross.get(t)
            if c and c[0]:
                ax2.bar(i, 100 * c[1] / c[0], color=TOOL_COLOUR[t], width=0.65)
        ax2.set_xticks(range(len(TOOLS)))
        ax2.set_xticklabels([TOOL_LABEL[t] for t in TOOLS], rotation=30, ha="right")
        ax2.set_title("Across machines")
    else:
        ST.placeholder_panel(ax2, "Across machines", "rebuild on a\nsecond machine", tag="pending")
    ST.panel_letter(fig, "a", 2, 2)
    ST.panel_letter(fig, "b", 77, 2)
    status_tag(ST, fig)
    return save_si_figure(ST, fig, "si_determinism")


# ============================================================================ stage 1 (held-out set)
STAGE1_TOOLS = ("manta", "architector", "molsimplify", "mace")
STAGE1_METRICS = ("n_set", "n_admissible", "n_built", "success_pct", "success_admissible_pct", "n_read",
                  "n_unread_built", "n_unread_formula_mismatch", "n_frames", "n_hard_frames", "hard_frame_pct",
                  "hard_frame_pct_ci_lo",
                  "hard_frame_pct_ci_hi", "n_clean", "clean_system_pct_read", "clean_system_pct_read_ci_lo",
                  "clean_system_pct_read_ci_hi", "clean_system_pct_built", "n_crystal_isomer_determinable",
                  "crystal_isomer_pct_determinable", "frames_per_system_median", "frames_per_system_mean",
                  "wall_median_s", "wall_p90_s", "n_timeout", "n_one_clean", "one_clean_system_pct_read",
                  "n_isomer_theory_systems", "isomer_pooled_coverage_pct")


def stage1_members(path):
    """IDs of the held-out list (one 'ID;SMILES' or 'ID|SMILES' per line, or bare IDs)."""
    out = []
    for line in open(path):
        s = line.strip()
        if s:
            out.append(s.replace("|", ";").split(";", 1)[0].strip())
    return out


def _boot_ratio_ci(num, den, n_boot=2000, seed=12):
    """95 % percentile interval (in %) of sum(num)/sum(den) under resampling molecules with replacement."""
    num, den = np.asarray(num, float), np.asarray(den, float)
    n = len(num)
    if n == 0 or den.sum() == 0:
        return None, None
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(0, n_boot, 100):
        idx = rng.integers(0, n, size=(100, n))
        d = den[idx].sum(axis=1)
        vals.append(np.where(d > 0, num[idx].sum(axis=1) / np.where(d > 0, d, 1), np.nan))
    v = np.concatenate(vals)
    v = v[~np.isnan(v)]
    return round(100 * float(np.percentile(v, 2.5)), 3), round(100 * float(np.percentile(v, 97.5)), 3)


def analysis_stage1(cfg, N, tools, mol_w):
    """The competitors on the held-out set, read by one eye version (block `stage1`)."""
    N.drop_prefix("si.stage1.")
    s1 = cfg.get("stage1") or {}
    hdr = ["subset", "tool"] + list(STAGE1_METRICS)
    if not PI.input_exists(s1.get("members")):
        si_write_csv("si_stage1_competitors.csv", hdr, [["pending", t] + [None] * len(STAGE1_METRICS)
                                                         for t in STAGE1_TOOLS])
        return []
    ids = stage1_members(s1["members"])
    tools.stage1_ids = set(ids)
    tc = s1.get("tools") or {}
    rows, build, btime, arch, evs = {}, {}, {}, {}, {}
    for t in STAGE1_TOOLS:
        c = tc.get(t) or {}
        if not PI.input_exists(c.get("rows")):
            continue
        rows[t] = load_rows_by_refcode(c["rows"]) or {}
        build[t] = json.load(open(c["build"])) if PI.input_exists(c.get("build")) else {}
        btime[t] = json.load(open(c["buildtime"])) if PI.input_exists(c.get("buildtime")) else {}
        arch[t] = c.get("archive") if PI.input_exists(c.get("archive")) else None
        ev = c.get("eyever") or eyever_of(c["rows"])
        evs[t] = json.load(open(ev)).get("eye_version") if PI.input_exists(ev) else None
    same_eye = len(set(evs.values())) == 1 and None not in evs.values()
    src = " + ".join(os.path.basename((tc.get(t) or {}).get("rows") or "") for t in rows)
    label = s1.get("eye_version", "?")
    built_of = {t: ({i for i in ids if os.path.exists(os.path.join(arch[t], i + ".xyz"))} if arch[t]
                    else {i for i in ids if build[t].get(i) == "ok"}) for t in rows}

    def s1_tool_numbers(t, subset):
        R, B, T = rows[t], build[t], btime[t]
        adm = {i for i in subset if B.get(i, "not run") != "not_expressible"}
        rd = [i for i in subset if "n_frames" in (R.get(i) or {})]
        built = [i for i in subset if i in built_of[t]]
        nf = [R[i]["n_frames"] for i in rd]
        nh = [R[i].get("n_hard_frames") or 0 for i in rd]
        cl = [1.0 if (R[i]["n_frames"] > 0 and R[i].get("n_hard_frames") == 0) else 0.0 for i in rd]
        det = [i for i in rd if R[i].get("ccdc_isomer_realized") is not None]
        det_yes = sum(1 for i in det if R[i].get("ccdc_isomer_realized"))
        h_lo, h_hi = _boot_ratio_ci(nh, nf)
        c_lo, c_hi = _boot_ratio_ci(cl, [1.0] * len(cl))
        wt = [float(T[i]) for i in built if T.get(i) is not None]
        fr = [R[i]["n_frames"] for i in rd if R[i]["n_frames"] > 0]
        # at least one frame without a hard finding (the per-system measure that does not reward few frames)
        one = [i for i in rd if (R[i].get("n_hard_frames") or 0) < R[i]["n_frames"]]
        # pooled isomer coverage: 100 * sum min(realised, expected) / sum expected over read systems with an
        # expected set (same definition as isomers.pooled_coverage_pct of the pool reading)
        it = [i for i in rd if isinstance(R[i].get("n_isomers_theory"), int) and R[i]["n_isomers_theory"] > 0
              and isinstance(R[i].get("n_isomers_built"), (int, float))]
        return dict(n_set=len(subset), n_admissible=len(adm), n_built=len(built),
                    success_pct=si_pct(len(built), len(subset)),
                    success_admissible_pct=si_pct(len([i for i in built if i in adm]), len(adm)),
                    n_read=len(rd), n_unread_built=len([i for i in built if "n_frames" not in (R.get(i) or {})]),
                    n_unread_formula_mismatch=len([i for i in built if (R.get(i) or {}).get("status")
                                                   == "formula_mismatch" and "n_frames" not in R[i]]),
                    n_frames=int(sum(nf)), n_hard_frames=int(sum(nh)), hard_frame_pct=si_pct(sum(nh), sum(nf)),
                    hard_frame_pct_ci_lo=h_lo, hard_frame_pct_ci_hi=h_hi,
                    n_clean=int(sum(cl)), clean_system_pct_read=si_pct(sum(cl), len(rd)),
                    clean_system_pct_read_ci_lo=c_lo, clean_system_pct_read_ci_hi=c_hi,
                    clean_system_pct_built=si_pct(sum(cl), len(built)),
                    n_crystal_isomer_determinable=len(det), crystal_isomer_pct_determinable=si_pct(det_yes, len(det)),
                    frames_per_system_median=(float(np.median(fr)) if fr else None),
                    frames_per_system_mean=(round(float(np.mean(fr)), 3) if fr else None),
                    wall_median_s=(round(float(np.median(wt)), 2) if wt else None),
                    wall_p90_s=(round(float(np.percentile(wt, 90)), 2) if wt else None),
                    n_timeout=sum(1 for i in subset if B.get(i) == "timeout"),
                    n_one_clean=len(one), one_clean_system_pct_read=si_pct(len(one), len(rd)),
                    n_isomer_theory_systems=len(it), isomer_pooled_coverage_pct=si_pct(
                        sum(min(R[i]["n_isomers_built"], R[i]["n_isomers_theory"]) for i in it),
                        sum(R[i]["n_isomers_theory"] for i in it)))

    out = []
    for t in rows:
        s = s1_tool_numbers(t, ids)
        out.append(["all", t] + [s[k] for k in STAGE1_METRICS])
        for k, v in s.items():
            N.put(f"si.stage1.{t}.{k}", v, f"{TOOL_NAME[t]} on the held-out set (stage 1, {len(ids)} molecules), "
                  f"WEDDELL version {label}: {k}; built = output file with frames; read = row with n_frames "
                  "(unread built = e.g. formula differs from the crystal); clean = >= 1 frame and no hard frame; "
                  "admissible = input expressible for the tool; CI = 95 % bootstrap over molecules (2000, seed 12)",
                  src)
    # read_by_all: every general-purpose tool with a reading (epic-MACE is restricted to octahedral and
    # square-planar centres, so an intersection with it is a domain subset: own block read_by_all_with_mace)
    gen = [t for t in rows if t != "mace"]
    both = [i for i in ids if all("n_frames" in (rows[t].get(i) or {}) for t in gen)]
    blocks = [("read_by_all", gen, both)]
    if "mace" in rows and gen:
        blocks.append(("read_by_all_with_mace", list(rows),
                       [i for i in ids if all("n_frames" in (rows[t].get(i) or {}) for t in rows)]))
    for bname, btools, bset in blocks:
        for t in btools:
            s = s1_tool_numbers(t, bset)
            out.append([bname, t] + [s[k] for k in STAGE1_METRICS])
            for k in ("n_set", "n_frames", "hard_frame_pct", "hard_frame_pct_ci_lo", "hard_frame_pct_ci_hi",
                      "clean_system_pct_read", "clean_system_pct_read_ci_lo", "clean_system_pct_read_ci_hi",
                      "n_crystal_isomer_determinable", "crystal_isomer_pct_determinable", "frames_per_system_median",
                      "one_clean_system_pct_read", "isomer_pooled_coverage_pct"):
                N.put(f"si.stage1.{bname}.{t}.{k}", s[k], f"{TOOL_NAME[t]} on the held-out molecules read for every "
                      f"one of {', '.join(TOOL_NAME[x] for x in btools)}: {k}", src)
        N.put(f"si.stage1.n_{bname}", len(bset), "held-out molecules read for every one of "
              f"{', '.join(TOOL_NAME[x] for x in btools)}", src)
    N.put("si.stage1.n_set", len(ids), "molecules of the held-out set (stage 1)", os.path.basename(s1["members"]))
    N.put("si.stage1.n_tools_read", len(rows), "tools with a reading of the held-out set", src)
    N.put("si.stage1.same_eye_version", same_eye, "all held-out readings carry one eye-version stamp", src,
          status="meta")
    N.put("si.stage1.eye_version_stamp", next(iter(evs.values()), None) if same_eye else "MIXED",
          "eye-version stamp of the held-out readings", src, status="meta")
    out += [["pending", t] + [None] * len(STAGE1_METRICS) for t in STAGE1_TOOLS if t not in rows]
    si_write_csv("si_stage1_competitors.csv", hdr, out)
    if not same_eye:
        print(f"[si] stage1: WARNING eye versions differ: {evs}", flush=True)
    return [os.path.join(TDIR, "si_stage1_competitors.csv")]


# ============================================================================ stage 1 fair (all tools, one judge)
def analysis_stage1_fair(cfg, N, tools, mol_w):
    """The fair comparison of all tools on the held-out set under the pre-registered rules (block `stage1_fair`,
    module data/fair_heldout.py, keys si.fair.*); a tool without its final reading is pending."""
    import fair_heldout as FH
    return FH.analysis_stage1_fair(cfg, N, tools, si_write_csv, TDIR)


def analysis_fair_per_tool(cfg, N, tools, mol_w):
    """The WEDDELL evaluations of the Supplementary data note for every tool of the fair comparison, on the
    held-out common set (module data/fair_per_tool.py, keys si.ftool.*, figures si_ftool_*; after stage1_fair)."""
    import fair_per_tool as FT
    lc = system_ligand_classes(cfg, (cfg.get("stage1_fair") or {}).get("decomposition"))
    written, data = FT.analysis_fair_per_tool(cfg, N, si_write_csv, TDIR, ligand_classes=lc, ligand_order=LIGAND_CLASSES)
    if data and os.environ.get("FTOOL_NO_FIGURES") != "1":
        import fair_per_tool_figures as FTF
        written += FTF.draw_all(data, house(), save_si_figure, heatmap)
    return written


# ============================================================================ (h) held-out representativeness
HR_FEATURES = (  # key, panel title
    ("row", "Metal row"), ("metal", "Centre metal"), ("cn", "Coordination number"),
    ("dent", "Largest denticity"), ("ligclass", "Ligand class"), ("donor", "Donor atoms (pooled)"),
    ("charge", "Total charge"), ("dcount", "d-electron count"), ("size", "Heavy atoms"))
HR_ORDER = {
    "row": ["3d", "4d", "5d", "f", "main"],
    "cn": ["1-2", "3", "4", "5", "6", "7-8", "9+"],
    "dent": ["1", "2", "3", "4", "5+"],
    "ligclass": ["monodentate only", "chelate", "macrocycle", "hapto", "multinuclear"],
    "donor": ["N", "O", "P", "S", "C", "X", "Ch", "H", "M", "Z"],
    "charge": ["<=-2", "-1", "0", "+1", ">=+2"],
    "dcount": [str(i) for i in range(11)] + ["n.d."],
    "size": ["<=20", "21-30", "31-40", "41-60", "61-80", "81-120", ">120"],
}
HR_DONOR_LABEL = {"X": "halogen", "Ch": "Se, Te", "H": "hydride", "M": "metal", "Z": "other"}
HR_LIG_FLAGS = ("monodentate", "chelating", "macrocycle", "hapto", "multinuclear")


def _hr_size_bin(n):
    for hi, lab in ((20, "<=20"), (30, "21-30"), (40, "31-40"), (60, "41-60"), (80, "61-80"), (120, "81-120")):
        if n <= hi:
            return lab
    return ">120"


def _hr_cats(f, S, top_metals):
    """{feature: {category: count}} of one complex (count 1 except the pooled donor atoms)."""
    if not f.get("ok"):
        return None
    q = f["charge"]
    return {"row": {f["row"]: 1}, "metal": {f["centre"] if f["centre"] in top_metals else "other": 1},
            "cn": {S.cn_bin(f["cn"]): 1}, "dent": {S.dent_bin(f["dent"]): 1}, "ligclass": {f["lig_class"]: 1},
            "donor": dict(f["donor_atoms"]), "charge": {S.charge_bin(q) if q else "0": 1},
            "dcount": {"n.d." if f["d"] is None else str(f["d"]): 1}, "size": {_hr_size_bin(f["n_heavy"]): 1},
            "ligflag": {k: 1 for k in f["lig_flags"]}}


def _hr_dist(feats, weights=None):
    """{feature: {category: share}}; donor atoms pooled over atoms, ligand flags over complexes."""
    acc = defaultdict(Counter)
    tot = Counter()
    for i, c in enumerate(feats):
        w = 1.0 if weights is None else weights[i]
        for k, d in c.items():
            for cat, n in d.items():
                acc[k][cat] += w * n
            tot[k] += w * (sum(d.values()) if k == "donor" else 1)
    return {k: {cat: v / tot[k] for cat, v in acc[k].items()} for k in acc}


def _hr_tex(c):
    """A category name as plain text for the registry (bin bounds in words, labels as in the figure)."""
    c = HR_DONOR_LABEL.get(c, c) if c in ("X", "Ch", "M", "Z") else c
    if c.startswith("<="):
        return c[2:] + " or less"
    if c.startswith(">="):
        return c[2:] + " or more"
    return c


def _hr_tvd(p, q):
    cats = set(p) | set(q)
    diffs = {c: 100 * (q.get(c, 0) - p.get(c, 0)) for c in cats}
    worst = max(diffs, key=lambda c: (abs(diffs[c]), c))
    return 0.5 * sum(abs(v) for v in diffs.values()) / 100, diffs[worst], worst


def analysis_heldout(cfg, N, tools, mol_w):
    """Is the held-out set representative of the full input set?  Composition from the SMILES graph only."""
    import glob
    import gzip
    import heldout_composition as HC
    N.drop_prefix("si.heldout.")
    hb = cfg.get("heldout_repr") or {}
    ST = house()
    need = [hb.get("batch"), hb.get("members"), hb.get("selector")]
    if not all(PI.input_exists(p) for p in need):
        si_write_csv("si_heldout_representativeness.csv", ["status"], [["pending"]])
        return [os.path.join(TDIR, "si_heldout_representativeness.csv")]

    def read_list(path):
        out = []
        for ln in open(path):
            ln = ln.strip()
            if ln:
                r, s = ln.replace("|", ";").split(";", 1)
                out.append((r.strip(), s.strip()))
        return out
    batch = read_list(hb["batch"])
    held = read_list(hb["members"])
    uni_files = sorted(p for pat in (hb.get("universe") or []) for p in glob.glob(pat))
    universe = [x for p in uni_files for x in read_list(p)]
    S = HC.load_selector(hb["selector"])
    cache_p = os.path.join(cfg["roots"]["private"], "heldout_composition_cache.json.gz")
    cache = json.load(gzip.open(cache_p, "rt")) if os.path.exists(cache_p) else {}
    if cache.pop("__version__", None) != HC.CACHE_VERSION:
        cache = {}                                   # feature definitions changed: featurise again
    todo = sorted({s for _, s in batch + held + universe} - set(cache))
    if todo:
        print(f"[si] heldout: featurising {len(todo)} SMILES ({hb.get('workers', 8)} processes)", flush=True)
        cache.update(HC.features_many(todo, hb["selector"], workers=int(hb.get("workers", 8))))
        json.dump(dict(cache, __version__=HC.CACHE_VERSION), gzip.open(cache_p, "wt"))
    fb = [cache[s] for _, s in batch]
    top_metals = [e for e, _ in Counter(f["centre"] for f in fb if f.get("ok")).most_common(14)]
    cb = [c for c in (_hr_cats(f, S, top_metals) for f in fb) if c]
    fh = [cache[s] for _, s in held]
    ch = [_hr_cats(f, S, top_metals) for f in fh]
    fu = [cache[s] for _, s in universe]
    cu = [c for c in (_hr_cats(f, S, top_metals) for f in fu) if c]
    # design weights: universe members of the drawing stratum / held-out members of it
    U = Counter(f["stratum"] for f in fu if f.get("ok"))
    H = Counter(f["stratum"] for f in fh if f.get("ok"))
    w = [U[f["stratum"]] / H[f["stratum"]] for f in fh]
    n_strata_u = len(U)
    n_strata_empty = sum(1 for s in U if not H.get(s))
    uncovered = sum(U[s] for s in U if not H.get(s))
    dB, dH, dW, dU = _hr_dist(cb), _hr_dist(ch), _hr_dist(ch, w), _hr_dist(cu)
    # a simple random draw of the same size from the batch, for scale (200 draws, fixed seed)
    rng = np.random.default_rng(7)
    srs = defaultdict(list)
    for _ in range(200):
        idx = rng.choice(len(cb), size=len(ch), replace=False)
        dS = _hr_dist([cb[i] for i in idx])
        for key, _t in HR_FEATURES:
            srs[key].append(_hr_tvd(dB[key], dS[key])[0])
    src = (f"{os.path.basename(hb['batch'])} ({len(batch)} lines), {os.path.basename(hb['members'])} "
           f"({len(held)}), strata of {os.path.basename(hb['selector'])}")
    N.put("si.heldout.n_batch", len(batch), "entries of the full input set (lines of Batch_v2)", src)
    N.put("si.heldout.n_set", len(held), "molecules of the held-out set (stage 1)", src)
    N.put("si.heldout.n_universe", len(universe), "molecules of the filtered universe the held-out set was drawn from "
          "(stage 1 + stage 2 lists)", src)
    N.put("si.heldout.n_unparsed_batch", len(fb) - len(cb), "batch entries whose SMILES RDKit cannot read "
          "(sanitize=False); outside every share", src)
    N.put("si.heldout.n_strata", n_strata_u, "primary drawing strata (row, topology, CN bin, denticity bin) with "
          "universe members", src)
    N.put("si.heldout.n_strata_empty", n_strata_empty, "drawing strata without a held-out member", src)
    N.put("si.heldout.universe_uncovered_pct", si_pct(uncovered, len(fu)), "share of the universe in strata "
          "without a held-out member (no design weight)", src)
    N.put("si.heldout.weight_max", max(w), "largest design weight (universe / held-out members of a stratum)", src)
    N.put("si.heldout.weight_min", min(w), "smallest design weight", src)
    if PI.input_exists(hb.get("census")):  # the drawing record of the selector (stages_v2_census.txt)
        cen = {}
        for ln in open(hb["census"]):
            p = ln.split()
            if len(p) == 2 and p[1].isdigit():
                cen[p[0]] = int(p[1])
        for k, dfn in (("previous_heldout_20k", "molecules of the earlier held-out draw (previous input set)"),
                       ("previous_still_in_universe", "of them still in the filtered universe of Batch_v2"),
                       ("alloc_total", "target size of the stratified allocation"),
                       ("kept_previous", "earlier held-out molecules kept"),
                       ("refilled", "molecules added to reach every stratum's allocation"),
                       ("kept_above_allocation", "kept molecules above their stratum's allocation"),
                       ("marginal_topups", "marginal top-ups")):
            if k in cen:
                N.put(f"si.heldout.design.{k}", cen[k], dfn, os.path.basename(hb["census"]))
    rows = []
    summ = {}
    for key, title in HR_FEATURES:
        order = HR_ORDER.get(key) or (top_metals + ["other"])
        cats = order + sorted(c for c in set(dB[key]) | set(dH[key]) if c not in order)
        t_raw, d_raw, c_raw = _hr_tvd(dB[key], dH[key])
        t_w, d_w, c_w = _hr_tvd(dB[key], dW[key])
        t_u, d_u, c_u = _hr_tvd(dB[key], dU[key])
        summ[key] = (t_raw, t_w, d_raw, c_raw, d_w, c_w)
        for k2, v, dfn in (("tvd_raw", t_raw, "total-variation distance held-out (unweighted) vs full input set"),
                           ("tvd_weighted", t_w, "total-variation distance held-out (design-weighted) vs full input set"),
                           ("tvd_universe", t_u, "total-variation distance filtered universe vs full input set"),
                           ("tvd_srs_median", float(np.median(srs[key])), "median total-variation distance of 200 simple "
                            "random draws of the held-out size from the full input set"),
                           ("maxdiff_raw_pp", d_raw, "largest category difference held-out (unweighted) minus full "
                            "input set, percentage points"),
                           ("maxdiff_weighted_pp", d_w, "largest category difference held-out (design-weighted) minus "
                            "full input set, percentage points")):
            N.put(f"si.heldout.{key}.{k2}", v, f"{title}: {dfn}", src)
        N.put(f"si.heldout.{key}.maxdiff_raw_cat", _hr_tex(c_raw), f"{title}: category of the largest unweighted difference", src)
        N.put(f"si.heldout.{key}.maxdiff_weighted_cat", _hr_tex(c_w), f"{title}: category of the largest weighted difference", src)
        for c in cats:
            rows.append([key, c, 100 * dB[key].get(c, 0), 100 * dU[key].get(c, 0), 100 * dH[key].get(c, 0),
                         100 * dW[key].get(c, 0), 100 * (dH[key].get(c, 0) - dB[key].get(c, 0)),
                         100 * (dW[key].get(c, 0) - dB[key].get(c, 0))])
    for c in HR_LIG_FLAGS:  # multi-label presence on the centre (not a distribution; no TVD)
        rows.append(["ligand_present", c, 100 * dB["ligflag"].get(c, 0), 100 * dU["ligflag"].get(c, 0),
                     100 * dH["ligflag"].get(c, 0), 100 * dW["ligflag"].get(c, 0),
                     100 * (dH["ligflag"].get(c, 0) - dB["ligflag"].get(c, 0)),
                     100 * (dW["ligflag"].get(c, 0) - dB["ligflag"].get(c, 0))])
    setname = {"batch": "full input set", "heldout": "held-out set, unweighted", "weighted": "held-out set, design-weighted"}
    for key, cat, slug in (("ligclass", "hapto", "hapto"), ("ligclass", "multinuclear", "multinuclear"),
                           ("ligclass", "macrocycle", "macrocycle"), ("ligclass", "chelate", "chelate"),
                           ("ligclass", "monodentate only", "monoonly"), ("cn", "7-8", "cn78"), ("cn", "4", "cn4"),
                           ("cn", "6", "cn6"), ("cn", "9+", "cn9"), ("row", "3d", "row3d"), ("dcount", "n.d.", "d_nd")):
        for lab, d in (("batch", dB), ("heldout", dH), ("weighted", dW)):
            N.put(f"si.heldout.share.{slug}.{lab}_pct", 100 * d[key].get(cat, 0),
                  f"share of {cat} ({key}) in the {setname[lab]}, %", src)
    allr = [summ[k] for k, _ in HR_FEATURES]
    N.put("si.heldout.tvd_raw_max", max(s[0] for s in allr), "largest unweighted TVD over the nine features", src)
    N.put("si.heldout.tvd_weighted_max", max(s[1] for s in allr), "largest design-weighted TVD over the nine features", src)
    N.put("si.heldout.maxdiff_raw_pp_max", max(abs(s[2]) for s in allr), "largest absolute unweighted category "
          "difference over the nine features, percentage points", src)
    N.put("si.heldout.maxdiff_weighted_pp_max", max(abs(s[4]) for s in allr), "largest absolute design-weighted "
          "category difference over the nine features, percentage points", src)
    N.put("si.heldout.tvd_universe_max", max(_hr_tvd(dB[k], dU[k])[0] for k, _ in HR_FEATURES),
          "largest TVD filtered universe vs full input set over the nine features", src)
    N.put("si.heldout.tvd_srs_median_max", max(float(np.median(srs[k])) for k, _ in HR_FEATURES),
          "largest median TVD of simple random draws of the held-out size, over the nine features", src)
    si_write_csv("si_heldout_representativeness.csv",
                 ["feature", "category", "batch_pct", "universe_pct", "heldout_pct", "heldout_weighted_pct",
                  "diff_raw_pp", "diff_weighted_pp"], rows)
    si_write_csv("si_heldout_representativeness_summary.csv",
                 ["feature", "tvd_raw", "tvd_weighted", "tvd_universe", "tvd_srs_median", "maxdiff_raw_pp",
                  "maxdiff_raw_category", "maxdiff_weighted_pp", "maxdiff_weighted_category"],
                 [[t, summ[k][0], summ[k][1], _hr_tvd(dB[k], dU[k])[0], float(np.median(srs[k])), summ[k][2],
                   summ[k][3], summ[k][4], summ[k][5]] for k, t in HR_FEATURES])
    # --- figure: 3 x 3 dot plots, full input set as bars, held-out as dots; TVD (as drawn / weighted) in the title
    fig = ST.house_figure("double", 196)
    colw, x0s, y0s, ph = 35.0, (16.0, 82.0, 146.0), (17.0, 80.0, 143.0), 42.0
    letters = "abcdefghi"
    short = {"monodentate only": "monodentate"}
    handles = None
    for n_, (key, title) in enumerate(HR_FEATURES):
        r_, c_ = divmod(n_, 3)
        ax = fig.add_axes(ST.mm_rect(fig, x0s[c_], y0s[r_], colw, ph))
        order = HR_ORDER.get(key) or (top_metals + ["other"])
        cats = [c for c in order if max(dB[key].get(c, 0), dH[key].get(c, 0)) >= 1e-4]
        ys = np.arange(len(cats))[::-1]
        lab = [HR_DONOR_LABEL.get(c, c) if key == "donor" else short.get(c, c) for c in cats]
        ax.barh(ys, [100 * dB[key].get(c, 0) for c in cats], height=0.72, color=ST.PALETTE["rule"],
                label="full input set", zorder=1)
        ax.plot([100 * dH[key].get(c, 0) for c in cats], ys, "o", ms=ST.TYPO.marker * 1.1, color=ST.PALETTE["weddell"],
                label="held-out set, as drawn", zorder=3, ls="none")
        ax.plot([100 * dW[key].get(c, 0) for c in cats], ys, "D", ms=ST.TYPO.marker * 1.0, mfc="none",
                mec=ST.PALETTE["ink"], mew=0.6, label="held-out set, weighted by stratum", zorder=4, ls="none")
        ax.set_yticks(ys)
        ax.set_yticklabels(lab)
        ax.set_ylim(-0.6, len(cats) - 0.4)
        ax.set_xlabel("share (%)")
        ST.xgrid(ax)
        t_raw, t_w = summ[key][0], summ[key][1]
        ST.panel_head(fig, letters[n_], x0s[c_] - 15.0, y0s[r_] - 9.0, title)
        W, H = (s / ST.MM for s in fig.get_size_inches())
        fig.text((x0s[c_] - 15.0 + ST.title_dx_mm()) / W, 1 - (y0s[r_] - 4.6) / H,
                 f"TVD {t_raw:.3f} as drawn, {t_w:.3f} weighted", fontsize=ST.TYPO.small, color=ST.PALETTE["ink2"],
                 ha="left", va="top")
        if handles is None:
            handles = ax.get_legend_handles_labels()
    fig.legend(*handles, loc="upper left", bbox_to_anchor=(1.0 / 183.0, 1 - 0.5 / 196.0), ncol=3, frameon=False,
               fontsize=ST.TYPO.small, handlelength=1.4, columnspacing=1.6, borderaxespad=0.0)
    status_tag(ST, fig, "SMILES graph only")
    return save_si_figure(ST, fig, "si_heldout_representativeness") + [
        os.path.join(TDIR, "si_heldout_representativeness.csv"),
        os.path.join(TDIR, "si_heldout_representativeness_summary.csv")]


# ============================================================================ main
ANALYSES = {"topk": analysis_topk, "cost": analysis_cost, "chemspace": analysis_chemspace,
            "taxonomy": analysis_taxonomy, "xtb": analysis_xtb, "determinism": analysis_determinism,
            "stage1": analysis_stage1, "stage1_fair": analysis_stage1_fair, "fair_per_tool": analysis_fair_per_tool,
            "heldout": analysis_heldout}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", default=PI.DEFAULT_INPUTS)
    ap.add_argument("--only", nargs="*", default=None, choices=sorted(ANALYSES))
    a = ap.parse_args(argv)
    cfg = PI.load_paper_inputs(a.inputs)
    os.makedirs(cfg["roots"]["private"], exist_ok=True)
    os.makedirs(TDIR, exist_ok=True)
    os.makedirs(FDIR, exist_ok=True)
    which = a.only or (cfg.get("run") or {}).get("si_analyses") or list(ANALYSES)
    tools = Tools(cfg)
    import per_molecule as PM
    mol_of, _g, _m, _c = PM.molecule_map(tools.pool)
    tools.mol_of = mol_of
    mol_w = PM.molecule_weights(list(tools.manta_rows), mol_of)
    N = SINumbers()
    N.put("si.meta.inputs_file", os.path.basename(cfg["_file"]), "input configuration of the supplementary analyses",
          "si_analyses.py", status="meta")
    written = []
    for name in which:
        print(f"[si] {name}", flush=True)
        written += ANALYSES[name](cfg, N, tools, mol_w) or []
    N.save()
    import numbers_tex
    n_keys = numbers_tex.pn_write_tex(numbers_tex.pn_collect())
    import build_paper_data as BPD
    pool_all = set(tools.pool) | set(tools.members) | set(tools.manta_rows) | set(getattr(tools, "stage1_ids", ()))
    BPD.licence_guard([SI_JSON, numbers_tex.OUT_TEX] + [os.path.join(TDIR, f) for f in os.listdir(TDIR)
                                                         if f.startswith("si_")], pool_all)
    print(f"ok: {len(N.d)} si numbers -> {SI_JSON}; {n_keys} keys -> {numbers_tex.OUT_TEX}")
    for p in written:
        print("  ", os.path.relpath(p, REPO))
    return 0


if __name__ == "__main__":
    sys.exit(main())
