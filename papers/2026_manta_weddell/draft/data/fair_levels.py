#!/usr/bin/env python3
"""fair_levels.py -- further blocks of the fair held-out comparison that reuse ITS code path (called at the end of
fair_heldout.analysis_stage1_fair; config block `stage1_fair.extra_levels` of final_inputs.yaml; keys
si.fair.<block>.*, tables data/tables/si_fair_<block>.csv).

Two blocks are defined (24.11.2026):

  level_c      registered level C (addendum 3 of the pre-registration, 13.11.2026, point 1 C): one GFN2-xTB
               protocol (si_xtb.tex, "Final protocol") applied to the level-B frames of every tool on the 1000
               molecules of the conformer-search set; the level-C frames are, per molecule, the k best frames per
               isomer (WEDDELL reading before relaxation), relaxed, in the spin state chosen by the rule
               (agent_workspace/EBENE_C/build_c.py), read by the same chain as levels A and B.
  ablation_rx  the input-form ablation of rxembed (addendum of 15.11.2026, point (i)): the first held-out run
               of rxembed (charge-separated input, no polyhedron list; stopped after 7199 systems) against the
               final run (dative input where its graph equals the common input, every polyhedron of the
               coordination number), on the systems of the first run that were read.

Per block, every tool is either a level-B tool of the main comparison (`level_b: <tool>`: its digest and values
are reused unchanged) or a reading of its own (`label`, `build`: digest by fair_heldout.build_digest, values by
fair_heldout.system_values, distinct counts by load_distinct -- the same functions as levels A and B).  The
molecule set of a block is its id list intersected with a base set:
  base: common   the level-B common set (admissible for every tool, judgeable, not class B, not rxembed-dative-only,
                 read for every level-B tool)
  base: judgeable  judgeable, not class B, not rxembed-dative-only
and then minus the systems left unread by a tool of the block (addendum 6, as for `common`).  A system that a tool
built at level B but for which no level-C frame exists (every frame broke the graph rule, or no relaxed geometry)
scores 0, as a tool that built nothing does at level B.
Statistics: the same family bootstrap (B and seed of the block or of stage1_fair: 2000, 12), paired ref - tool;
with `paired_vs_level_b: true` also, per tool, the paired difference of its level-C value minus its level-B value
on the same molecules.  Extra measures of level C (bond graph or coordination number changed by the relaxation,
heavy-atom displacement) come from EBENE_C/extra_metrics.py (`extra` per tool), reported as given.
"""
from __future__ import annotations

import json
import math
import os

import numpy as np

import fair_heldout as FH
import paired_bootstrap as PB
import paper_inputs as PI


def _ids_from(spec, idset):
    """ids of a block: a list file (ID;SMILES or ID per line) or a build json (keys)."""
    if not PI.input_exists(spec):
        return None
    if spec.endswith(".json"):
        return sorted(set(json.load(open(spec))) & idset)
    out = set()
    for ln in open(spec):
        s = ln.strip()
        if s and not s.startswith("#"):
            out.add(s.replace("|", ";").split(";")[0].split()[0])
    return sorted(out & idset)


def run_extra_levels(X):
    """X: dict with the state of analysis_stage1_fair (see the call there)."""
    fc, put, write_csv = X["fc"], X["put"], X["si_write_csv"]
    blocks = fc.get("extra_levels") or {}
    files = []
    for bname, bc in blocks.items():
        files += _run_block(bname, bc or {}, X, put, write_csv)
    return files


def _run_block(bname, bc, X, put, write_csv):
    idset, w, fam = X["idset"], X["w"], X["fam"]
    results, ext, scripts, cache_dir = X["results"], X["ext"], X["scripts"], X["cache_dir"]
    tc = bc.get("tools") or {}
    ids_b = _ids_from(bc.get("ids"), idset)
    hdr = ["block", "tool", "metric", "n_determinable", "value", "ci_lo", "ci_hi", "status"]
    csvname = f"si_fair_{bname}.csv"
    if ids_b is None or not tc:
        put(f"{bname}.state", "pending", f"block {bname}: inputs missing", st="meta")
        write_csv(csvname, hdr, [])
        return []
    B = int(bc.get("bootstrap_B", X["B"]))
    seed = int(bc.get("bootstrap_seed", X["seed"]))
    ref = bc.get("ref")
    # ---- per tool: values (reused from level B, or a reading of its own)
    vals, read_state, unread, status_of = {}, {}, {}, {}
    pending = []
    for t, c in tc.items():
        c = c or {}
        if c.get("level_b"):
            tb = c["level_b"]
            if tb not in X["vals"]:
                pending.append(t)
                continue
            vals[t] = X["vals"][tb]
            unread[t] = X["unread"].get(tb, set())
            read_state[t] = X["reading"][tb][1]
            status_of[t] = X["status"][tb]
            continue
        L = c.get("label")
        rp, rd = FH.rows_choice(results, L, True, rows_dir=X["fc"].get("rows_dir"))
        bj = c.get("build")
        if rp is None or not PI.input_exists(bj):
            pending.append(t)
            continue
        bs = json.load(open(bj))
        st = {r: bs.get(r, "missing") for r in X["ids"]}
        probe_p = FH.probe_path(ext, L)
        audit_p = os.path.join(ext, f"audit_f0emit_{L}_ccdc_.jsonl")
        emit_p = os.path.join(ext, f"emit_map_{L}.json")
        D = FH.build_digest(L, rp, probe_p, audit_p if PI.input_exists(audit_p) else None, results,
                            set(ids_b), scripts, cache_dir, X["workers"], emit_p=emit_p)
        dist, dstate = FH.load_distinct(FH.distinct_path(ext, L, X["fc"].get("rows_dir")), rp, probe_p)
        ctx = dict(X["ctx"])
        ctx["audit_ready"] = {t: PI.input_exists(audit_p)}
        # determinability is a property of the system: level-B evidence plus this reading
        ctx["k2_det"] = set(ctx["k2_det"]) | {r for r, rec in D.items() if (rec.get("b") or {}).get("all") is not None}
        ctx["iso_det"] = set(ctx["iso_det"]) | {r for r, rec in D.items()
                                                if rec.get("row") == "read" and rec.get("iso") is not None}
        vals[t] = {r: FH.system_values(t, r, D, st[r], dist, ctx) for r in ids_b}
        u = set()
        arch = os.path.join(results, f"archive_{L}")
        for r in ids_b:
            if st[r] not in FH.BUILT or r not in X["judgeable"]:
                continue
            rec = D.get(r) or {}
            if rec.get("row") == "read":
                continue
            p = os.path.join(arch, r + ".xyz")
            if (rec.get("nf") or 0) > 0 or (os.path.exists(p) and os.path.getsize(p) > 0):
                u.add(r)
        unread[t] = u
        read_state[t] = rd if dstate == "ok" or not c.get("need_distinct", True) else rd + "+distinct_" + dstate
        status_of[t] = st
        put(f"{bname}.status.{t}.n_built", sum(1 for r in ids_b if st[r] in FH.BUILT),
            f"{bname}: {t} systems of the block with >= 1 frame", st="preliminary")
        put(f"{bname}.status.{t}.n_unread", len(u), f"{bname}: {t} built, judgeable systems without a judge row",
            st="preliminary")
    if pending:
        put(f"{bname}.state", "pending", f"block {bname}: tools without input: {', '.join(pending)}", st="meta")
        write_csv(csvname, hdr, [[bname, t, "", "", "", "", "", "pending"] for t in pending])
        return []
    tools = list(tc)
    # k of each tool (level C): measured by the k test, or fixed at the registered minimum (marker k_fixed = 1)
    for t in tools:
        c = tc[t] or {}
        if c.get("k") is not None:
            put(f"{bname}.k.{t}", int(c["k"]), f"{bname}: k (frames per isomer) of {t}")
            put(f"{bname}.k_fixed.{t}", 0 if c.get("k_measured", True) else 1,
                f"{bname}: 1 = k of {t} fixed at the registered minimum 3, not measured (all-frame relaxation out of "
                "budget); 0 = k from the k test", st="meta")
    # ---- molecule set of the block
    base = bc.get("base", "common")
    if base == "common":
        bset = set(X["sets"]["common"])
    else:
        bset = X["judgeable"] - X["lists"]["class_b"] - X["lists"]["rx_dative_only"]
    ids_s = sorted((set(ids_b) & bset) - set().union(*[unread[t] for t in tools]))
    put(f"{bname}.n_ids", len(ids_b), f"{bname}: systems of the block's list in the held-out set")
    put(f"{bname}.n", len(ids_s), f"{bname}: systems evaluated (list x base set '{base}' minus systems unread by a "
        "tool of the block)")
    put(f"{bname}.n_molecules", len({X['mol'][r] for r in ids_s}), f"{bname}: distinct molecules evaluated")
    put(f"{bname}.n_families", len({fam[r] for r in ids_s}), f"{bname}: CSD families (bootstrap clusters)")
    metrics = [m for m in (bc.get("metrics") or FH.MAIN) if all(m in vals[t][ids_s[0]] for t in tools)] if ids_s else []
    rows, prow = [], []
    if not ids_s or not metrics:
        write_csv(csvname, hdr, rows)
        return []
    tab, nf = FH.family_table(tools, ids_s, vals, w, fam, metrics)
    M = [PB.Metric(m, num=m + "_n", den=m + "_d", scale=(100.0 if m in FH.PCT else 1.0)) for m in metrics]
    res = PB.compare_tools(tab, tools, M, ref=ref, B=B, seed=seed)
    name = dict(FH.FAIR_NAME, **{t: (tc[t] or {}).get("name", FH.FAIR_NAME.get(t, t)) for t in tools})
    for r in res:
        m, t = r.metric, r.tool
        d0 = f"{name[t]}, block '{bname}' ({len(ids_s)} systems, {nf} families): {FH.METRIC_DEF[m]}"
        if r.kind == "estimate":
            nd = sum(1 for i in ids_s if math.isfinite(vals[t][i][m][1]) and vals[t][i][m][1] > 0)
            kf = "" if (tc[t] or {}).get("k_measured", True) else "; k = 3 fixed, not measured"
            rows.append([bname, t, m, nd, r.est, r.lo, r.hi, read_state[t] + kf])
            if math.isfinite(r.est):
                put(f"{bname}.{t}.{m}", r.est, d0 + (" [%]" if m in FH.PCT else ""))
                if math.isfinite(r.lo):
                    put(f"{bname}.{t}.{m}_lo", r.lo, d0 + ": 95 % CI low (bootstrap over CSD families)")
                    put(f"{bname}.{t}.{m}_hi", r.hi, d0 + ": 95 % CI high")
        elif math.isfinite(r.est):
            k0 = f"{bname}.paired.{t}.{m}"
            dd = (f"{name[ref]} minus {name[t]} on block '{bname}' (paired, same CSD families): {FH.METRIC_DEF[m]}"
                  + (" [percentage points]" if m in FH.PCT else ""))
            put(k0 + ".diff", r.est, dd)
            if math.isfinite(r.lo):
                put(k0 + ".lo", r.lo, dd + ": 95 % CI low")
                put(k0 + ".hi", r.hi, dd + ": 95 % CI high")
            p_ = None
            if m in FH.PCT - {"hard_frame_frac", "isocov", "capped"}:
                nb, nc, p_ = FH.mcnemar(ids_s, vals, ref, t, m)
                put(k0 + ".mcnemar_p", p_ if p_ >= 1e-4 else "< 0.0001", dd + ": exact McNemar p (two-sided)")
            prow.append([bname, f"{ref}-{t}", m, r.n, r.est, r.lo, r.hi, "" if p_ is None else f"{p_:.3g}"])
    for t in tools:
        if "distinct" in metrics:
            put(f"{bname}.{t}.distinct_total", int(sum(vals[t][i]["distinct"][0] for i in ids_s)),
                f"distinct clean frames of {name[t]} on block '{bname}'")
    # ---- level C minus level B per tool, same molecules (descriptive: attributable to the equal relaxation)
    if bc.get("paired_vs_level_b"):
        for t in tools:
            tb = (tc[t] or {}).get("compare_b")
            if not tb or tb not in X["vals"]:
                continue
            vv = {"C": vals[t], "B": X["vals"][tb]}
            tb_tab, _ = FH.family_table(["C", "B"], ids_s, vv, w, fam, metrics)
            for r in PB.compare_tools(tb_tab, ["C", "B"], M, ref="C", B=B, seed=seed):
                if r.kind == "estimate" and r.tool == "B" and math.isfinite(r.est):
                    put(f"{bname}.levelb.{t}.{r.metric}", r.est, f"{name[t]} at level B on the molecules of block "
                        f"'{bname}': {FH.METRIC_DEF[r.metric]}")
                    rows.append([bname + ":level_b", t, r.metric, "", r.est, r.lo, r.hi, "level B"])
                if r.kind != "difference" or not math.isfinite(r.est):
                    continue
                k0 = f"{bname}.c_minus_b.{t}.{r.metric}"
                dd = (f"{name[t]}: level C minus level B on block '{bname}' (paired, same CSD families): "
                      f"{FH.METRIC_DEF[r.metric]}" + (" [percentage points]" if r.metric in FH.PCT else ""))
                put(k0 + ".diff", r.est, dd)
                if math.isfinite(r.lo):
                    put(k0 + ".lo", r.lo, dd + ": 95 % CI low")
                    put(k0 + ".hi", r.hi, dd + ": 95 % CI high")
                prow.append([bname, f"C-B:{t}", r.metric, r.n, r.est, r.lo, r.hi, ""])
    # ---- extra measures (relaxation changed the bond graph or CN; heavy-atom displacement), as computed
    for t in tools:
        ep = (tc[t] or {}).get("extra")
        if not PI.input_exists(ep):
            continue
        ex = json.load(open(ep))
        for scope in ("ebene_c", "all_units"):
            s = (ex.get("scopes") or ex).get(scope) if isinstance(ex, dict) else None
            if not isinstance(s, dict):
                continue
            for k, v in s.items():
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    put(f"{bname}.extra.{t}.{scope}.{k}", v, f"{name[t]}, level-C extra measure ({scope}): {k} "
                        "(EBENE_C/extra_metrics.py)")
    put(f"{bname}.state", "done", f"block {bname}: computed", st="meta")
    write_csv(csvname, hdr, rows)
    write_csv(f"si_fair_{bname}_paired.csv", ["block", "pair", "metric", "n_families", "diff", "ci_lo", "ci_hi",
                                              "mcnemar_p"], prow)
    return [csvname, f"si_fair_{bname}_paired.csv"]
