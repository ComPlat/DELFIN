"""Candidate draw for the example structures of the main figures.

For every role (F1, F2, F3, F5, EX; see figures_config.yaml) a deterministic, diverse set of
candidate systems is drawn from the built archives and their Weddell reading.  Each candidate
gets a running ID (e.g. F2-07).  The map ID -> database entry is written ONLY to the private
directory (results/paper_data_private/figure_candidates.tsv); the repository receives
figures/selection/candidates.json, which carries descriptions, build paths and finding counts
but no identifiers.  Once written, the private map is reused, so IDs stay stable until
``--refresh-candidates`` is given.

Ordering inside a role is by a hash of (role, entry), not alphabetical, so the draw is
deterministic but not biased to one end of the alphabet; diversity is enforced by metal.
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


import csv
import hashlib
import json
import os
import sys
from collections import Counter

import numpy as np

from render.molrender import (METALS, load_xyz_frames, frame_label, localise_defects, perceive_bonds,
                              sum_formula_hill)
from lib.chem import describe_smiles, geometry_of_frame, short_description
from lib.labels import finding_name

ROW_KEYS = ("refcode", "n_frames", "n_hard_frames", "fv_frame_types", "iso_frame_group", "iso_group_sizes",
            "n_isomers_theory", "n_isomers_built", "ccdc_isomer_realized", "topo_correct_frame", "status")


def _h(role, rc):
    return hashlib.sha1(f"{role}:{rc}".encode()).hexdigest()


def _rows_reduced(path):
    rows = json.load(open(path))
    if isinstance(rows, dict):
        rows = list(rows.values())
    return {r["refcode"]: {k: r.get(k) for k in ROW_KEYS} for r in rows if r.get("refcode")}


class Context:
    def __init__(self, cfg):
        P = cfg["paths"]
        self.res = P["results"]
        self.bench = P["bench_dir"]

        def j(p):
            return p if os.path.isabs(p) else os.path.join(self.res, p)
        self.private = j(P["private_dir"])
        self.archive = j(P["archive"])
        self.source_name = P.get("source_name", "shipped build")
        self.union = j(P["union_archive"])
        self.rows = _rows_reduced(j(P["rows"]))
        B = json.load(open(j(P["builder"])))
        self.builder = {k: v["erst"] for k, v in B.items()}
        self.pool = {}
        for ln in open(j(P["pool"])):
            if "|" in ln:
                rc, smi = ln.strip().split("|", 1)
                self.pool[rc.strip()] = smi.strip()
        self.comp_rows = {t: _rows_reduced(j(p)) for t, p in (P.get("competitor_rows") or {}).items()
                          if os.path.exists(j(p))}
        self.comp_archive = {t: os.path.join(self.bench, f"archive_bench_{t}") for t in self.comp_rows}
        self._desc = {}

    def desc(self, rc):
        if rc not in self._desc:
            smi = self.pool.get(rc)
            self._desc[rc] = describe_smiles(smi) if smi else None
        return self._desc[rc]

    def frame_hard(self, row, k, n_archive):
        """Weddell hard-finding classes of frame k, or None when the reading cannot be aligned."""
        if row is None or row.get("n_frames") != n_archive:
            return None
        ft = row.get("fv_frame_types")
        if ft is None:
            return [] if row.get("n_hard_frames") == 0 else None
        if len(ft) != n_archive:
            return None
        return list(ft[k] or [])


def _poly_probe():
    """Per-frame builder probe of the harness (polyhedron label AND metal at atom index 0)."""
    sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))
    from faltung_pfadanteil_ffree_gegen_legacy import _POLY  # read-only import of the classifier
    return _POLY


def _frame_path(poly, fr):
    lab = frame_label(fr["comment"]).strip()
    a = bool(poly.match(lab))
    b = bool(fr["symbols"]) and fr["symbols"][0] in METALS
    if a and b:
        return "FFFREI"
    if not a and not b:
        return "LEGACY"
    return None


def _meta(ctx, rc, fr, path, row=None, k=None, n_arch=None, extra=None):
    d = ctx.desc(rc) or {}
    geo = geometry_of_frame(fr["symbols"], fr["xyz"], expected_cn=d.get("cn"))
    hard = ctx.frame_hard(row, k, n_arch) if row is not None and k is not None else None
    m = dict(formula=sum_formula_hill(fr["symbols"]), charge=d.get("charge", 0), metal=d.get("metal"),
             cn=d.get("cn"), donors=d.get("donors"), max_dent=d.get("max_dent"), geometry=geo,
             description=short_description(d, geo), n_atoms=len(fr["symbols"]), path=path,
             weddell_hard=None if hard is None else [finding_name(h) for h in hard])
    if row is not None:
        m.update(n_frames=row.get("n_frames"), n_hard_frames=row.get("n_hard_frames"))
    if extra:
        m.update(extra)
    return m


def _diverse(items, key, n, max_per=1):
    out, cnt = [], Counter()
    for rnd in range(1, 4):
        for it in items:
            if len(out) >= n:
                return out
            if any(it is o for o in out):
                continue
            if cnt[key(it)] < max_per * rnd:
                out.append(it)
                cnt[key(it)] += 1
    return out


def _iso_representatives(ctx, frames, row, cap=12):
    """One frame per Weddell isomer group; prefer a frame without hard findings."""
    g = row.get("iso_frame_group")
    if not g or len(g) != len(frames):
        return None
    reps = {}
    for k, gid in enumerate(g):
        if gid is None or gid < 0:
            continue
        clean = ctx.frame_hard(row, k, len(frames)) == []
        if gid not in reps or (clean and not reps[gid][1]):
            reps[gid] = (k, clean)
    return [reps[gid][0] for gid in sorted(reps)][:cap]


# --------------------------------------------------------------------------- roles
def role_f1(ctx, n):
    cand = []
    for rc, r in ctx.rows.items():
        if ctx.builder.get(rc) != "FFFREI" or not r.get("n_frames"):
            continue
        d = ctx.desc(rc)
        nt, nb = r.get("n_isomers_theory"), r.get("n_isomers_built")
        if not d or d["n_metal"] != 1 or d["hapto"] or not nt or not (2 <= nt <= 6) or nb != nt:
            continue
        if r.get("ccdc_isomer_realized") is not True or not (6 <= d["heavy"] <= 40):
            continue
        cand.append(rc)
    # richer isomer spaces and chelates first, then hash order
    cand.sort(key=lambda rc: (-min(ctx.rows[rc]["n_isomers_theory"], 4), ctx.desc(rc)["max_dent"] < 2, _h("F1", rc)))
    out = []
    for rc in cand:
        if len(out) >= 4 * n:
            break
        fr = load_xyz_frames(os.path.join(ctx.archive, rc + ".xyz"))
        reps = _iso_representatives(ctx, fr, ctx.rows[rc])
        if not reps or len(reps) < ctx.rows[rc]["n_isomers_theory"]:
            continue
        m = _meta(ctx, rc, fr[reps[0]], "FFFREI", ctx.rows[rc], reps[0], len(fr),
                  dict(n_isomers_counted=ctx.rows[rc]["n_isomers_theory"],
                       n_isomers_realised=ctx.rows[rc]["n_isomers_built"], crystal_isomer_realised=True))
        out.append(dict(role="F1", refcode=rc, source="shipped build", archive=ctx.archive,
                        frames=dict(main=reps[0], isomers=reps), meta=m))
    return _diverse(out, lambda c: c["meta"]["metal"], n)


def role_f3(ctx, n):
    cand = []
    for rc, r in ctx.rows.items():
        if not r.get("n_frames"):
            continue
        d = ctx.desc(rc)
        nt, nb = r.get("n_isomers_theory"), r.get("n_isomers_built")
        if not d or d["n_metal"] != 1 or d["hapto"] or not nt or not nb or not (4 <= nt <= 12) or nb < 2:
            continue
        if not (8 <= d["heavy"] <= 40):
            continue
        cand.append(rc)
    cand.sort(key=lambda rc: _h("F3", rc))
    out = []
    for rc in cand:
        if len(out) >= 4 * n:
            break
        fr = load_xyz_frames(os.path.join(ctx.archive, rc + ".xyz"))
        r = ctx.rows[rc]
        reps = _iso_representatives(ctx, fr, r)
        if not reps or len(reps) < 2:
            continue
        m = _meta(ctx, rc, fr[reps[0]], ctx.builder.get(rc), r, reps[0], len(fr),
                  dict(n_isomers_counted=r["n_isomers_theory"], n_isomers_realised=r["n_isomers_built"],
                       n_isomer_groups=len(reps), crystal_isomer_realised=r.get("ccdc_isomer_realized")))
        out.append(dict(role="F3", refcode=rc, source="shipped build", archive=ctx.archive,
                        frames=dict(main=reps[0], isomers=reps), meta=m))
    full = [c for c in out if c["meta"]["n_isomers_realised"] >= c["meta"]["n_isomers_counted"]]
    part = [c for c in out if c["meta"]["n_isomers_realised"] < c["meta"]["n_isomers_counted"]]
    mixed = [x for pair in zip(part, full) for x in pair] + part[len(full):] + full[len(part):]
    return _diverse(mixed, lambda c: c["meta"]["metal"], n)


def role_f2(ctx, n, loc):
    if not os.path.isdir(ctx.union):
        return []
    poly = _poly_probe()
    files = sorted((f[:-4] for f in os.listdir(ctx.union) if f.endswith(".xyz")), key=lambda rc: _h("F2", rc))
    out = []
    for rc in files:
        if len(out) >= 3 * n:
            break
        d = ctx.desc(rc)
        if not d or d["n_metal"] != 1 or d["hapto"] or not (8 <= d["heavy"] <= 36):
            continue
        fr = load_xyz_frames(os.path.join(ctx.union, rc + ".xyz"))
        paths = [_frame_path(poly, f) for f in fr]
        ks = {p: [k for k, q in enumerate(paths) if q == p][:24] for p in ("FFFREI", "LEGACY")}
        if not ks["FFFREI"] or not ks["LEGACY"]:
            continue
        score = {}
        for p, kk in ks.items():
            sc = []
            for k in kk:
                b = perceive_bonds(fr[k]["symbols"], fr[k]["xyz"])
                sc.append((len(localise_defects(fr[k]["symbols"], fr[k]["xyz"], b, **loc)["atoms"]), k))
            sc.sort()
            score[p] = sc
        # median frame of each path by the number of localised defect atoms (neither best nor worst)
        kc = score["FFFREI"][len(score["FFFREI"]) // 2][1]
        kl = score["LEGACY"][len(score["LEGACY"]) // 2][1]
        m = _meta(ctx, rc, fr[kc], "both", extra=dict(
            n_frames_constructor=sum(1 for p in paths if p == "FFFREI"),
            n_frames_legacy=sum(1 for p in paths if p == "LEGACY"),
            local_defect_atoms_constructor=[s for s, _ in score["FFFREI"]],
            local_defect_atoms_legacy=[s for s, _ in score["LEGACY"]],
            shipped_path=ctx.builder.get(rc)))
        out.append(dict(role="F2", refcode=rc, source="within-system run", archive=ctx.union,
                        frames=dict(constructor=kc, legacy=kl), meta=m))

    def shows_defect(c):
        v = c["meta"]["local_defect_atoms_legacy"]
        return v[len(v) // 2] > 0
    out.sort(key=lambda c: (not shows_defect(c), _h("F2", c["refcode"])))
    return _diverse(out, lambda c: c["meta"]["metal"], n)


def role_f5(ctx, n):
    tools = [t for t in ("architector", "molsimplify") if t in ctx.comp_rows]
    if len(tools) < 2:
        return []
    bench = set(ctx.comp_rows["architector"]) & set(ctx.comp_rows["molsimplify"])
    cand = []
    for rc in bench:
        r = ctx.rows.get(rc)
        if not r or not r.get("n_frames"):
            continue
        if any(not (ctx.comp_rows[t].get(rc) or {}).get("n_frames") for t in tools):
            continue
        d = ctx.desc(rc)
        if not d or d["n_metal"] != 1 or not (8 <= d["heavy"] <= 36):
            continue
        cand.append(rc)
    cand.sort(key=lambda rc: _h("F5", rc))
    out = []
    for rc in cand[:6 * n]:
        fm = load_xyz_frames(os.path.join(ctx.archive, rc + ".xyz"))
        fa = {t: load_xyz_frames(os.path.join(ctx.comp_archive[t], rc + ".xyz")) for t in tools}
        if not fm or any(not v for v in fa.values()):
            continue
        per = {"manta": dict(frame=0, n_frames=len(fm), n_hard_frames=ctx.rows[rc].get("n_hard_frames"),
                             hard0=ctx.frame_hard(ctx.rows[rc], 0, len(fm)), path=ctx.builder.get(rc))}
        for t in tools:
            rr = ctx.comp_rows[t][rc]
            per[t] = dict(frame=0, n_frames=len(fa[t]), n_hard_frames=rr.get("n_hard_frames"),
                          hard0=ctx.frame_hard(rr, 0, len(fa[t])))
        for v in per.values():
            v["hard0"] = None if v["hard0"] is None else [finding_name(h) for h in v["hard0"]]
        m = _meta(ctx, rc, fm[0], ctx.builder.get(rc), ctx.rows[rc], 0, len(fm), dict(per_tool=per))
        out.append(dict(role="F5", refcode=rc, source="bench set", archive=ctx.archive,
                        frames={"manta": 0, **{t: 0 for t in tools}}, meta=m))
    return _diverse(out, lambda c: c["meta"]["metal"], n)


# d8 centres that are square planar, not tetrahedral: a 'tetrahedral' Pt(II)/Pd(II)/Au(III) frame
# would be a wrong example even when Weddell reads it clean
_SQUARE_PLANAR_D8 = ("Pt", "Pd", "Au", "Rh", "Ir")
EX_CLASSES = (
    ("octahedral chelate", lambda d, g: d["cn"] == 6 and d["max_dent"] >= 2 and g == "octahedral"),
    ("square-planar Pt/Pd", lambda d, g: d["metal"] in ("Pt", "Pd") and g == "square planar"),
    ("tetrahedral", lambda d, g: d["cn"] == 4 and g == "tetrahedral" and d["metal"] not in _SQUARE_PLANAR_D8),
    ("pincer", lambda d, g: d["max_dent"] == 3 and d["cn"] in (4, 5, 6)),
    ("large ligand", lambda d, g: d["max_dent"] >= 4 or d["heavy"] >= 40),
    ("five-coordinate", lambda d, g: d["cn"] == 5),
)
EX_PATHS = ("FFFREI", "LEGACY")      # both build paths are drawn for every class (the figure labels the path)
EX_MAX_HARD_SYSTEM = 0.5             # the system itself must be mostly clean, not one clean frame among wrecks


def role_ex(ctx, n, per_class_path=2):
    """Structural-class examples: for every class AND build path, `per_class_path` systems (diverse by
    metal), each with a frame without hard finding and at most half of its frames hard.  One system
    per distinct SMILES (the pool repeats some inputs under several entries)."""
    out, used_smi = [], set()
    for name, test in EX_CLASSES:
        for path in EX_PATHS:
            cand = []
            for rc, r in ctx.rows.items():
                d = ctx.desc(rc)
                if not d or d["n_metal"] != 1 or d["hapto"] or not r.get("n_frames"):
                    continue
                if ctx.builder.get(rc) != path:
                    continue
                if not (8 <= d["heavy"] <= 60) or r.get("topo_correct_frame") is not True:
                    continue
                if (r.get("n_hard_frames") or 0) > EX_MAX_HARD_SYSTEM * r["n_frames"]:
                    continue
                if name == "large ligand" and d["heavy"] < 30:
                    continue
                cand.append(rc)
            cand.sort(key=lambda rc: _h("EX" + name + path, rc))
            got = []
            for rc in cand:
                if len(got) >= 3 * per_class_path:
                    break
                if ctx.pool.get(rc) in used_smi:
                    continue
                fr = load_xyz_frames(os.path.join(ctx.archive, rc + ".xyz"))
                # 23.11.2026: since the union of both paths a constructor molecule also carries legacy frames, so
                # the shown frame must be one of the example's own path (polyhedron label of the constructor)
                poly = _poly_probe()
                k = next((k for k in range(len(fr)) if ctx.frame_hard(ctx.rows[rc], k, len(fr)) == []
                          and (bool(poly.match(frame_label(fr[k]["comment"]).strip())) == (path == "FFFREI"))), None)
                if k is None:
                    continue
                g = geometry_of_frame(fr[k]["symbols"], fr[k]["xyz"], expected_cn=ctx.desc(rc)["cn"])
                if not test(ctx.desc(rc), g):
                    continue
                got.append(dict(role="EX", refcode=rc, source=ctx.source_name, archive=ctx.archive,
                                frames=dict(main=k), meta=_meta(ctx, rc, fr[k], path, ctx.rows[rc], k,
                                                                len(fr), dict(example_class=name))))
            pick = _diverse(got, lambda c: c["meta"]["metal"], per_class_path)
            used_smi.update(ctx.pool.get(c["refcode"]) for c in pick)
            out += pick
    return out


# --------------------------------------------------------------------------- persistence
def candidate_tsv(cfg):
    P = cfg["paths"]
    d = P["private_dir"] if os.path.isabs(P["private_dir"]) else os.path.join(P["results"], P["private_dir"])
    return os.path.join(d, "figure_candidates.tsv")


def draw_all(ctx, cfg, log=print, only=None, keep=None):
    """Draw the candidates of every role, or with `only` just those roles; the candidates of all
    other roles are taken unchanged from `keep` (IDs stay stable)."""
    n = int(cfg["candidates"].get("per_role", 12))
    loc = cfg["render"].get("defect_localisation") or {}
    makers = [("F1", lambda: role_f1(ctx, n)), ("F2", lambda: role_f2(ctx, n, loc)), ("F3", lambda: role_f3(ctx, n)),
              ("F5", lambda: role_f5(ctx, n)),
              ("EX", lambda: role_ex(ctx, n, int(cfg["candidates"].get("ex_per_class_path", 2))))]
    if only:
        kept = {}
        for c in keep or []:
            kept.setdefault(c["role"], []).append(c)
        roles = [(code, mk() if code in only else kept.get(code, [])) for code, mk in makers]
    else:
        roles = [(code, mk()) for code, mk in makers]
    out = []
    for code, cs in roles:
        if only and code not in only:
            out += cs
            log(f"  role {code}: {len(cs)} candidates (kept)")
            continue
        for i, c in enumerate(cs, 1):
            c["id"] = f"{code}-{i:02d}"
            out.append(c)
        log(f"  role {code}: {len(cs)} candidates")
    return out


def _np_default(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    return str(o)


def save_candidates(cands, cfg, public_json):
    tsv = candidate_tsv(cfg)
    os.makedirs(os.path.dirname(tsv), exist_ok=True)
    with open(tsv, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["id", "role", "refcode", "source", "archive", "frames_json"])
        for c in cands:
            w.writerow([c["id"], c["role"], c["refcode"], c["source"], c["archive"], json.dumps(c["frames"])])
    pub = [dict(id=c["id"], role=c["role"], source=c["source"], frames=c["frames"], meta=c["meta"]) for c in cands]
    os.makedirs(os.path.dirname(public_json), exist_ok=True)
    json.dump(pub, open(public_json, "w"), indent=1, ensure_ascii=False, default=_np_default)


def local_candidate(spec, repo, cfg, key="local"):
    """A candidate from a LOCAL directory instead of the pool: a folder of frames plus a SMILES file.

    ``spec`` (a mapping in the ``selection`` block)::

        local: figures/assets/fig1_ZnBrQ       # directory (relative to the repository root)
        frames_dir: manta_champion             # *.xyz in it, sorted by name = frame indices 0, 1, ...
        smiles: input.smi                      # SMILES file inside ``local``
        id: L-ZnBrQ                            # optional; default 'L-<directory name>'
        main: 1                                # optional; the frame shown as 'the' constructed frame
        isomer_labels: {O-trans: [1, 3], ...}  # optional; label -> frames of that isomer (mirror pair)
        count: graph | shipped | none          # optional; which MANTA count is N (lib/manta_count.py); none: not counted
        meta_json: meta.json                   # optional; public metadata of a pool candidate exported with its frame
        view: {orient: chelate_propeller}      # optional; camera rule for every image of this system
        lewis_svg: lewis.svg                   # optional; own Lewis drawing, placed as vector

    A PAIR entry (Fig. 3: the same system from both build paths) names its two frames instead of a
    frame directory; the counted isomer number is not needed and not computed::

        local: figures/assets/fig3_pairs/P1
        pair: {constructor: constructor.xyz, legacy: forcefield.xyz}
        smiles: input.smi
        name: "Pt(II), trans-P2Se2"            # optional; the system in words (panel title)
        rows: [[what, constructor value, force-field value], ...]   # optional; measured facts
        note: "..."                            # optional; one closing line
        counterexample: true                   # optional; marks the pair as a counterexample

    A TOOLS entry (Fig. 5: one system from several generators) names one frame file per tool::

        local: figures/assets/fig5_X
        tools: {manta: manta.xyz, architector: architector.xyz, molsimplify: molsimplify.xyz, mace: mace.xyz}
        smiles: input.smi

    Frames keep their own atom order; nothing is read from the private pool, so the candidate
    carries no database identifier.  The counted isomer number comes from MANTA's enumerator."""
    base = spec["local"] if os.path.isabs(spec["local"]) else os.path.join(repo, spec["local"])
    fdir = os.path.join(base, spec.get("frames_dir", "."))
    pair = spec.get("pair") or {}
    tools = spec.get("tools") or {}
    if pair:                                    # two named frames: constructor, then force-field path
        files = [os.path.join(base, pair[w]) for w in ("constructor", "legacy")]
    elif tools:                                 # Fig. 5: one frame file per generator (MANTA's first)
        files = [os.path.join(base, tools["manta"])]
    else:
        files = sorted(os.path.join(fdir, f) for f in os.listdir(fdir) if f.endswith(".xyz"))
    smiles = open(os.path.join(base, spec.get("smiles", "input.smi"))).read().split()[0].strip()
    frames = [load_xyz_frames(f)[0] for f in files]
    groups = [(str(lab), [int(k) for k in (ks if isinstance(ks, (list, tuple)) else [ks])])
              for lab, ks in (spec.get("isomer_labels") or {}).items()]
    iso = [ks[0] for _, ks in groups] or list(range(len(frames)))
    main = int(spec.get("main", iso[0]))
    d = describe_smiles(smiles) or {}
    fr = frames[main]
    geo = geometry_of_frame(fr["symbols"], fr["xyz"], expected_cn=d.get("cn"))
    extra = dict(n_frames=len(frames), description=short_description(d, geo))
    try:
        from lib.manta_count import manta_isomer_count
        cnt = None if (pair or tools or spec.get("count") == "none") else manta_isomer_count(smiles, spec.get("delfin_path") or
                                                   (cfg.get("paths") or {}).get("delfin"))
    except Exception as exc:                    # the figure still builds; N is then left empty
        cnt = dict(error=str(exc))
    if cnt:
        extra.update(isomer_count=cnt,
                     n_isomers_counted=cnt.get("n_graph" if spec.get("count", "graph") == "graph" else "n_shipped"))
    meta = dict(formula=sum_formula_hill(fr["symbols"]), charge=d.get("charge", 0), metal=d.get("metal"),
                cn=d.get("cn"), donors=d.get("donors"), max_dent=d.get("max_dent"), geometry=geo,
                n_atoms=len(fr["symbols"]), path="local", **extra)
    cid = spec.get("id") or "L-" + os.path.basename(os.path.normpath(base))
    frames = dict(main=main, isomers=iso, isomer_groups=groups)
    if pair:
        frames.update(constructor=0, legacy=1)
        meta.update(name=spec.get("name"), rows=spec.get("rows") or [], note=spec.get("note"),
                    counterexample=bool(spec.get("counterexample")), tag=spec.get("tag"))
    for k in ("crystal_isomer", "caption", "name", "built_by", "n_hard_frames", "weddell_missed", "build_note", "weddell_note"):
        if spec.get(k) is not None:
            meta[k] = spec[k]
    build_frame = None
    if spec.get("meta_json"):                 # public metadata exported with the frames (Fig. 6a: build path,
        # structural class, frame counts; figures/tools/fig6a_export_class_examples_2026_12_01.py)
        mj = json.load(open(os.path.join(base, spec["meta_json"])))
        meta.update(mj.get("meta") or {})
        build_frame = mj.get("build_frame")   # index of the shown frame in the frozen build (provenance.json)
    tool_files = None
    if tools and spec.get("per_tool"):
        # Fig. 5 TOOLS entry with the tools' own readings (30.11.2026): {tool: {n_frames, n_hard_frames,
        # hard0: [judge types of the shown frame]}}; types are shown by their shared finding names
        from lib.labels import finding_name
        meta["per_tool"] = {t: dict(v, kinds=list(v.get("hard0") or []),
                                    hard0=None if v.get("hard0") is None else [finding_name(h) for h in v["hard0"]])
                            for t, v in spec["per_tool"].items()}
    if tools:
        frames.update({t: 0 for t in tools})
        tool_files = {t: os.path.join(base, f) for t, f in tools.items() if t != "manta"}
    return dict(id=cid, role=key, source="local", refcode=None, archive=base if (pair or tools) else fdir,
                local=True, frame_files=files, tool_files=tool_files, smiles=smiles, view=spec.get("view"),
                build_frame=build_frame,
                lewis_svg=os.path.join(base, spec["lewis_svg"]) if spec.get("lewis_svg") else None,
                frames=frames, meta=meta)


def load_candidates(cfg, public_json):
    """Candidates with their private identifiers (for rendering); None if not drawn yet."""
    tsv = candidate_tsv(cfg)
    if not (os.path.exists(tsv) and os.path.exists(public_json)):
        return None
    priv = {r["id"]: r for r in csv.DictReader(open(tsv), delimiter="\t")}
    out = []
    for c in json.load(open(public_json)):
        p = priv.get(c["id"])
        if p is None:
            return None
        c = dict(c)
        c["refcode"], c["archive"] = p["refcode"], p["archive"]
        out.append(c)
    return out
