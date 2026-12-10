"""Curated-number entries for the pending items of 23.11.2026, from the result files of this folder.

Usage: python gen_curated_pendings.py CURATED_JSON [--write]
Without --write: prints the new entries.  With --write: inserts (or replaces) them as text blocks at the end of
the draft's data/curated_numbers.json, leaving every other line of that hand-formatted file untouched.  Each
inserted entry occupies one block that starts with its key line and ends with its status line, so a rerun
replaces exactly that block.
Aggregates only: no refcode, no coordinate.
"""
import json
import os
import re
import sys

H = os.path.dirname(os.path.abspath(__file__))


def r2(x):
    return None if x is None else round(float(x), 3)  # 3 decimals: no double rounding under \\PN[1]


def est(rows, metric, kind="estimate", tool=None):
    for r in rows:
        if r["metric"] == metric and r["kind"] == kind and (tool is None or r["tool"] == tool):
            return r
    raise KeyError((metric, kind, tool))


def head_block(J):
    """headline numbers of one reading (headline_paths.py output)."""
    h = J["headline"]
    v = {}
    for g in ("constructor", "legacy", "all"):
        v[f"{g}_molecules"] = h[g]["n_molecules_built"]
        v[f"{g}_molecules_read"] = h[g]["n_molecules_read"]
        v[f"{g}_frames"] = h[g]["n_frames"]
        for m, key in (("hard_frame_pct", "hard_pct"), ("clean_pct_built", "clean_pct_built")):
            e = est(h[g]["estimates"], m)
            v[f"{g}_{key}"] = r2(e["est"])
            v[f"{g}_{key}_ci95"] = [r2(e["lo"]), r2(e["hi"])]
    e = est(h["constructor"]["estimates"], "hard_frame_pct_constructor_frames")
    v["constructor_own_frames_hard_pct"] = r2(e["est"])
    v["constructor_own_frames_hard_pct_ci95"] = [r2(e["lo"]), r2(e["hi"])]
    v["constructor_own_frames"] = h["constructor"]["n_constructor_frames"]
    v["constructor_molecules_with_legacy_frames"] = h["constructor"]["n_molecules_with_legacy_frames"]
    v["constructor_share_pct"] = r2(J["share_constructor_molecules_pct"])
    v["hyb_angle_constructor_frames_pct"] = r2(J["hyb_angle"]["ff"]["pct"])
    v["hyb_angle_legacy_frames_pct"] = r2(J["hyb_angle"]["lg"]["pct"])
    v["entries_read"] = J["entry_status"]["read"]
    v["entries_rows"] = J["entry_status"]["rows"]
    return v


def within_block(J):
    w = J["within"]
    v = {"n_molecules": w["n_molecules"], "n_entries": w["per_entry"]["n_entries"],
         "constructor_hard_pct_entries": r2(w["per_entry"]["constructor_hard_pct"]),
         "legacy_hard_pct_entries": r2(w["per_entry"]["legacy_hard_pct"]),
         "constructor_frames": w["n_constructor_frames"], "legacy_frames": w["n_legacy_frames"]}
    P = w["paired_all"]
    for tool in ("constructor", "legacy"):
        e = est(P, "hard_frame_pct_pooled", tool=tool)
        v[f"{tool}_hard_pct"] = r2(e["est"])
        v[f"{tool}_hard_pct_ci95"] = [r2(e["lo"]), r2(e["hi"])]
        e = est(P, "hard_frame_pct_mean_of_molecules", tool=tool)
        v[f"{tool}_hard_pct_mean_of_molecules"] = r2(e["est"])
        e = est(P, "one_clean_frame_pct", tool=tool)
        v[f"{tool}_one_clean_frame_pct"] = r2(e["est"])
    for m, key in (("hard_frame_pct_pooled", "diff_pooled"), ("hard_frame_pct_mean_of_molecules", "diff_mean"),
                   ("one_clean_frame_pct", "diff_one_clean")):
        e = est(P, m, kind="difference")
        v[f"{key}_pp"] = r2(e["est"])
        v[f"{key}_pp_ci95"] = [r2(e["lo"]), r2(e["hi"])]
        v[f"{key}_pp_ci_fw"] = [r2(e["lo_fw"]), r2(e["hi_fw"])]
    v.update({f"sign_{k}": n for k, n in w["sign"].items()})
    v["by_class"] = {}
    for c, d in w["by_class"].items():
        e = est(d["paired"], "hard_frame_pct_mean_of_molecules", kind="difference")
        e2 = est(d["paired"], "hard_frame_pct_pooled", kind="difference")
        slug = c.replace(" ", "").replace("(eta)", "").replace("<=", "le").replace(">=", "ge").lower()
        v["by_class"][slug] = {"n": d["n_molecules"], "diff_mean_pp": r2(e["est"]),
                               "diff_mean_pp_ci95": [r2(e["lo"]), r2(e["hi"])],
                               "diff_pooled_pp": r2(e2["est"]), "diff_pooled_pp_ci95": [r2(e2["lo"]), r2(e2["hi"])]}
    v["by_type"] = {}
    for r in P:
        if r["metric"].startswith("type:") and r["kind"] == "difference":
            t = r["metric"][5:]
            c = est(P, r["metric"], tool="constructor")
            lg = est(P, r["metric"], tool="legacy")
            v["by_type"][t.replace("-", "_")] = {"constructor_pct": r2(c["est"]), "legacy_pct": r2(lg["est"]),
                                                 "diff_pp": r2(r["est"]), "diff_pp_ci95": [r2(r["lo"]), r2(r["hi"])],
                                                 "excl0_fw": int(bool(r["excl0_fw"]))}
    return v


def iso_block(J):
    v = {"n_molecules_read": J["n_molecules_read"], "n_molecules_with_theory": J["n_molecules_with_theory"],
         "sum_theory": int(J["sum_theory"]), "sum_realised": int(J["sum_realised"]),
         "n_crystal_determinable": J["n_crystal_determinable"]}
    for m, key in (("pooled_coverage_pct", "pooled_coverage_pct"), ("full_coverage_pct", "full_coverage_pct"),
                   ("crystal_isomer_pct_of_determinable", "crystal_isomer_pct"),
                   ("crystal_isomer_in_expected_pct", "crystal_in_expected_pct")):
        e = est(J["results"], m, tool="this")
        v[key] = r2(e["est"])
        v[key + "_ci95"] = [r2(e["lo"]), r2(e["hi"])]
        if J.get("ref"):
            d = est(J["results"], m, kind="difference")
            v[key + "_minus_v24_pp"] = r2(d["est"])
            v[key + "_minus_v24_pp_ci95"] = [r2(d["lo"]), r2(d["hi"])]
    return v


def poly_block(J):
    v = {"n_common": J["n_common"], "n_d8": J["classes"]["d8"]["n_molecules"], "n_d10": J["classes"]["d10"]["n_molecules"],
         "n_ni_d8": J["classes"]["Ni_d8"]["n_molecules"], "n_d8_d10": J["d8_d10"]["n_molecules"],
         "d8_d10_pct_of_common": r2(J["d8_d10"]["pct_of_common"]),
         "crystal_exceptions_d8": J["classes"]["d8"]["n_crystal_exceptions"],
         "crystal_exceptions_d10": J["classes"]["d10"]["n_crystal_exceptions"], "tools": {}}
    for t in J["tools"]:
        d = {}
        for k in ("d8", "d10"):
            s = J["classes"][k]["tools"][t]
            for i in ("first", "majority", "any"):
                d[f"{k}_{i}_pct"] = r2(s[i + "_pct"])
                d[f"{k}_{i}_pct_ci95"] = [r2(x) for x in s[i + "_pct_ci95"]]
            d[f"{k}_frame_share_pct"] = r2(s["frame_share_pct_mean_built"])
            d[f"{k}_built"] = s["n_built"]
        tt = J["d8_d10"]["tools"][t]
        d["first_pct_of_d8_d10"] = r2(tt["first_pct_of_d8_d10"])
        d["first_pct_of_common"] = r2(tt["first_pct_of_common"])
        d["majority_pct_of_d8_d10"] = r2(tt["majority_pct_of_d8_d10"])
        v["tools"][t] = d
    pm = J["classes"]["d8"]["tools"]["molassembler"]["per_metal"]
    v["molassembler_pt_pd_first_tetrahedral"] = pm["Pt"]["first"] + pm["Pd"]["first"]
    v["molassembler_pt_pd_built"] = pm["Pt"]["built"] + pm["Pd"]["built"]
    pz = J["classes"]["d10"]["tools"]["rxembed"]["per_metal"]
    v["rxembed_zn_first_square_planar"] = pz["Zn"]["first"]
    v["rxembed_zn_built"] = pz["Zn"]["built"]
    return v


def pending_entries():
    E = {}
    fz = json.load(open(os.path.join(H, "headline_freeze2nt6_pool6000_RVF.json")))
    E["fig3_frozen_final"] = dict(
        value=head_block(fz),
        definition=("Fig. 3 headline under the final WEDDELL version F (complete freeze environment "
                    "eye_env_RVF_null6k_b.txt incl. WEDDELL_ML_COLLAPSE=1, DELFIN_EYE_HYB_BUILD_MAP=1, "
                    "DELFIN_EYE_THEORY_CHELATE_CHIRAL=1) on the FROZEN build (c3189ce42; reading of the full build with "
                    "the re-read of unread systems, rows_RVF_canon_manta_freeze2_all_nt6), restricted to the 6000-entry "
                    "development pool, each distinct molecule once (representative = first read entry). Path per frame "
                    "from the harness probe (constructor polyhedron label), aligned with the reading's per-frame hard "
                    "types for every read entry. constructor = molecules with >= 1 constructor frame (at the freeze "
                    "commit all of them also carry appended legacy frames, the union of the ninth landing); legacy = "
                    "the rest. *_hard_pct = hard frames / frames over ALL frames of the group's molecules; "
                    "constructor_own_frames_hard_pct = the constructor's own frames only; clean_pct_built = molecules "
                    "without a hard frame / built molecules (unread = not clean). 95 % per-molecule cluster bootstrap "
                    "(paired_bootstrap.py, B = 10 000, seed 12, percentile). hyb_angle_*: share of frames with the "
                    "hybridisation-angle finding (smiles_hyb-angle), showing that version F reads constructor frames. "
                    "Cross-check: the separate pool build frzdet_a (same commit, server) read by the same eye gives "
                    "the same numbers within 0.5 points"),
        source=("agent_workspace PENDINGS_2026_11_23/headline_paths.py on rows_freeze2nt6_pool6000_ccdc_.json "
                "(subset_rows.py) + archive_canon_manta_freeze2_all; output headline_freeze2nt6_pool6000_RVF.json; "
                "cross-check headline_frzdet_a_RVF.json (23.11.2026)"),
        status="measured")
    E["within_system_final"] = dict(
        value=within_block(fz),
        definition=("same reading as curated.fig3_frozen_final: molecules (and entries) of the 6000-entry pool on "
                    "which the frozen build emitted frames of BOTH paths (constructor frames plus appended legacy "
                    "frames); hard rate of each path's frames. *_entries: pooled per CSD entry, as the earlier "
                    "within-system count (curated.within_system_earlier); *_hard_pct with ci95: per molecule, pooled "
                    "frame rate (ratio of sums); *_mean_of_molecules: mean of per-molecule rates (one molecule, one "
                    "vote); one_clean_frame: >= 1 frame of that path without a hard finding. Paired differences "
                    "constructor minus legacy on the same molecules, paired cluster bootstrap (B = 10 000, seed 12), "
                    "ci_fw = Bonferroni over the metrics of the family (3 + hard-finding types with >= 200 frames). "
                    "sign_*: molecules whose constructor rate is lower / equal / higher than their legacy rate. "
                    "by_class: structural class from the SMILES graph (classes with >= 10 molecules); by_type: share "
                    "of frames carrying the hard type, per path"),
        source="agent_workspace PENDINGS_2026_11_23/headline_paths.py; output headline_freeze2nt6_pool6000_RVF.json (23.11.2026)",
        status="measured")
    iz = json.load(open(os.path.join(H, "iso_freeze2nt6_vs_RV12.json")))
    E["isomers_frozen_final"] = dict(
        value=iso_block(iz),
        definition=("isomer numbers with the definitions of isomers.*_per_molecule (draft build_paper_data.py: "
                    "pooled coverage = sum min(built, expected) / sum expected over read molecules with an expected "
                    "set; crystal isomer built on a valid frame / determinable; crystal isomer inside the expected "
                    "set / determinable), under WEDDELL version F with the chelate-aware expected set "
                    "(DELFIN_EYE_THEORY_CHELATE_CHIRAL=1: chelate enantiomers and chelate-created isomers no longer "
                    "merged), on the FROZEN build restricted to the 6000-entry pool, each molecule once; 95 % "
                    "per-molecule bootstrap (B = 10 000, seed 12); *_minus_v24_pp: paired difference against the "
                    "paper's version-24 reading of the champion build (rows_RV12_pcmbid6k_off), which mixes the change "
                    "of build and of WEDDELL version"),
        source="agent_workspace PENDINGS_2026_11_23/isomers_reading.py; output iso_freeze2nt6_vs_RV12.json (23.11.2026)",
        status="measured")
    fp = os.path.join(H, "fig3_frozen.json")
    if os.path.exists(fp):
        F = json.load(open(fp))
        g, p = F["groups"], F["paired"]
        v = {"n_molecules_built": F["n_molecules_built"], "n_constructor": F["n_constructor"],
             "n_legacy": F["n_legacy"], "n_constructor_read": F["n_constructor_read"],
             "n_legacy_read": F["n_legacy_read"], "n_constructor_with_appended": F["n_constructor_with_appended"],
             "constructor_share_pct": r2(F["constructor_share_pct"])}
        for gk, name in (("constructor_own", "own"), ("constructor_appended", "appended"),
                         ("constructor_all", "constructor_all"), ("legacy_molecules", "legacy"), ("all_molecules", "all")):
            for mk, short in (("hard_mean_of_molecules", "hard"), ("hard_pooled", "hard_pooled"),
                              ("clean_built", "clean")):
                e = g[gk][mk]
                v[f"{name}_{short}_pct"] = r2(e[0])
                v[f"{name}_{short}_pct_ci95"] = [r2(e[1]), r2(e[2])]
        v["own_clean_pct"] = r2(g["constructor_own"]["own_clean_built"][0])
        v["own_clean_pct_ci95"] = [r2(x) for x in g["constructor_own"]["own_clean_built"][1:3]]
        for ck, pk in (("all", "all"), ("cn4", "CN 4"), ("cn5", "CN 5"), ("cn6", "CN 6")):
            q = p[pk]
            v[f"paired_{ck}_n"] = q["n"]
            v[f"paired_{ck}_diff"] = r2(q["diff_hard_mean_of_molecules"][0])
            v[f"paired_{ck}_diff_ci95"] = [r2(x) for x in q["diff_hard_mean_of_molecules"][1:]]
            v[f"paired_{ck}_diff_pooled"] = r2(q["diff_hard_pooled"][0])
            v[f"paired_{ck}_diff_pooled_ci95"] = [r2(x) for x in q["diff_hard_pooled"][1:]]
            v[f"paired_{ck}_own"] = r2(q["own_hard_mean_of_molecules"][0])
            v[f"paired_{ck}_appended"] = r2(q["appended_hard_mean_of_molecules"][0])
        v.update({f"sign_{k}": n for k, n in p["all"]["sign"].items()})
        for row in F["findings"]:
            if row[0] in ("pyramidal_sp2", "smiles_hyb-angle", "bond_too_short", "core_bond"):
                t = row[0].replace("-", "_")
                v[f"find_{t}_own_pct"], v[f"find_{t}_appended_pct"], v[f"find_{t}_legacy_pct"] = (
                    r2(row[1]), r2(row[2]), r2(row[3]))
        E["fig3_permol"] = dict(
            value=v,
            definition=("Fig. 3 b-g as drawn (author decision: the frozen build c3189ce42 read with the final WEDDELL "
                        "version, one vote per molecule): 6000-entry pool, each distinct molecule once. Groups: "
                        "constructor molecules (>= 1 constructor frame; at the freeze commit every one also carries "
                        "appended legacy frames) with their own frames (own), the appended legacy frames (appended) and "
                        "all their frames (constructor_all); legacy molecules (no constructor frame); all. *_hard_pct = "
                        "mean over molecules of the hard-frame fraction (primary); *_hard_pooled_pct = hard frames / "
                        "frames (secondary); *_clean_pct = molecules without a hard frame / built molecules; own_clean = "
                        "no hard frame among the constructor's own frames. paired_*: own minus appended on the same "
                        "molecules (all, and per structural class from the SMILES graph), mean of per-molecule "
                        "differences and pooled difference; sign_*: molecules whose own rate is lower / equal / higher. "
                        "find_*: mean per-molecule share of frames carrying the hard type. 95 % percentile bootstrap "
                        "over molecules (2000 resamples, seed 12)"),
            source=("agent_workspace PENDINGS_2026_11_23/fig3_frozen.py; tables data/tables/fig3_frozen_*.csv; output "
                    "fig3_frozen.json (23.11.2026)"),
            status="measured")
    ap = os.path.join(H, "within_unioniso10k_RVF.json")
    if os.path.exists(ap):
        E["within_system_earlier_final"] = dict(
            value=within_block(json.load(open(ap))),
            definition=("the earlier within-system comparison (curated.within_system_earlier: August build "
                        "archive_unioniso10k_on, the 2280 entries carrying frames of both paths, 2265 with a row) "
                        "RE-READ with the final WEDDELL version F (same environment as curated.fig3_frozen_final; "
                        "sub-archive of symlinks archive_unioniso10k_on_both2280, reading RVF_unioniso10k_on_both2280); "
                        "fields as curated.within_system_final; molecules by canonical SMILES of pool_full_10000.txt. "
                        "Under the earlier version the same entries read 28.3 % (constructor) and 45.8 % (legacy)"),
            source=("agent_workspace PENDINGS_2026_11_23/headline_paths.py; output within_unioniso10k_RVF.json "
                    "(23.11.2026)"),
            status="measured")
    # same build as the paper's current headline, re-read with version F: the final rows file when the reading has
    # ended, otherwise the merged finished chunks (merge_chunks.py; systems of unfinished chunks count as unread)
    part = " PROVISIONAL: reading not finished, rows merged from the finished chunks (merge_chunks.py), the systems of the unfinished chunk count as unread"
    for nm, kind in (("headline_pcmbid6k_off_RVF.json", ""), ("headline_pcmbid6k_off_RVF_partial.json", part)):
        sp = os.path.join(H, nm)
        if os.path.exists(sp):
            E["fig3_samebuild_final"] = dict(
                value=head_block(json.load(open(sp))),
                definition=("as curated.fig3_frozen_final, but on the SAME build as the paper's current headline "
                            "(champion pcmbid6k_off, before the union: every molecule is built by one path only), re-read "
                            "with WEDDELL version F (RVF_pcmbid6k_off, eye_part.sh, complete freeze environment). Isolates "
                            "the change of the WEDDELL version from the change of build." + kind),
                source=f"agent_workspace PENDINGS_2026_11_23/headline_paths.py; output {nm} (23.11.2026)",
                status="provisional" if kind else "measured")
            break
    for nm, kind in (("iso_pcmbid6k_off_RVF_vs_RV12.json", ""), ("iso_pcmbid6k_off_RVF_partial_vs_RV12.json", part)):
        ip = os.path.join(H, nm)
        if os.path.exists(ip):
            E["isomers_samebuild_final"] = dict(
                value=iso_block(json.load(open(ip))),
                definition=("as curated.isomers_frozen_final, on the SAME build as the paper's current isomer numbers "
                            "(pcmbid6k_off) re-read with version F; *_minus_v24_pp = version F minus version 24 on the "
                            "same frames, paired per molecule: the effect of the corrected expected set and the other "
                            "changes of the judge." + kind),
                source=f"agent_workspace PENDINGS_2026_11_23/isomers_reading.py; output {nm} (23.11.2026)",
                status="provisional" if kind else "measured")
            break
    snap = os.path.join(H, "paper_numbers_v24_RV12_snapshot.json")
    if os.path.exists(snap):
        S24 = json.load(open(snap))

        def g24(k):
            return S24[k]["value"]
        E["history_v24"] = dict(
            value={"ffree_hard_frame_pct_per_molecule": r2(g24("ffree.hard_frame_pct_per_molecule")),
                   "legacy_hard_frame_pct_per_molecule": r2(g24("legacy.hard_frame_pct_per_molecule")),
                   "ffree_clean_pct_per_molecule": r2(g24("ffree.clean_system_pct_built_per_molecule")),
                   "legacy_clean_pct_per_molecule": r2(g24("legacy.clean_system_pct_built_per_molecule")),
                   "ffree_system_share_pct_per_molecule": r2(g24("ffree.system_share_pct_per_molecule")),
                   "pooled_coverage_pct_per_molecule": r2(g24("isomers.pooled_coverage_pct_per_molecule")),
                   "crystal_isomer_pct_per_molecule":
                       r2(g24("isomers.crystal_isomer_all_per_molecule")["pct_of_determinable"]),
                   "crystal_in_expected_pct_per_molecule": r2(g24("isomers.crystal_isomer_in_expected_pct_per_molecule")),
                   "n_molecules_built": g24("pool.n_built_molecules")},
            definition=("HISTORICAL: the paper's pool numbers as they stood before 23.11.2026 -- the pre-freeze "
                        "champion build pcmbid6k_off (state of day 89, either-or path per molecule) read with WEDDELL "
                        "version 24 (reading RV12), each molecule once; kept only where the text discusses that "
                        "earlier reading (e.g. the version-24 blind spot of the hybridisation-angle detector)"),
            source="data/paper_numbers.json of draft commit 1c57c3f (snapshot agent_workspace PENDINGS_2026_11_23/paper_numbers_v24_RV12_snapshot.json)",
            status="measured_earlier_weddell")
    pj = json.load(open(os.path.join(H, "polyeder_common.json")))
    E["polyhedron_defaults_common"] = dict(
        value=poly_block(pj),
        definition=("held-out common set (fair_heldout.py subset 'common', 12528 molecules): four-coordinate "
                    "single-metal molecules (crystal coordination number 4) with d8 (Pt, Pd, Au, Rh, Ir) or d10 (Zn, Cd, "
                    "Hg, Cu, Ag) count read by WEDDELL from the input, crystal exceptions (crystal tetrahedral at d8, "
                    "square planar at d10) left out. A frame contradicts the d count when tau4 > 0.7 at d8 or < 0.3 at "
                    "d10 (tau4 from the four nearest non-H atoms; Yang et al. 2007; cut-offs ours, as "
                    "curated.polyhedron_dcount). Per tool: first = the first frame the tool emitted (original archive "
                    "order) contradicts the d count (the tool's default as received); majority = more than half of its "
                    "frames; any = at least one frame (rises with the number of frames); frame_share = mean share of such "
                    "frames over built molecules; a molecule not built counts as not affected. *_of_d8_d10 / "
                    "*_of_common: share of the d8 + d10 molecules / of the whole common set. 95 % percentile bootstrap "
                    "over molecules (2000, seed 12). Ni(II) d8 reported apart in the source file"),
        source=("agent_workspace PENDINGS_2026_11_23/polyhedron_common.py (run_polyhedron_common.sh), class fields from the "
                "frozen MANTA reading (rows_RVF_canon_manta_freeze2_all_nt6) and, for systems MANTA did not build, "
                "the architector/molSimplify/epic-MACE readings; output polyeder_common.json (23.11.2026)"),
        status="measured")
    E["blind_rating_status"] = dict(
        value={"set_v_n": 372, "set_v_finding_frames": 252, "set_v_finding_classes": 12, "set_v_per_class": 21,
               "set_v_clean_frames": 90, "set_v_crystals": 30, "set_v_tools": 9, "set_v_n_16_11": 270,
               "set_v_crystals_with_weddell_hard": 0, "set_v_rated": 0, "set_v_raters": 0,
               "kalib_set_n": 4996, "kalib_rated_koehlet": 550, "kalib_raters": 1},
        definition=("state of the blind rating by eye on 23.11.2026: set V (drawn 16.11.2026 with 270 frames, extended "
                    "23.11.2026 by Molassembler, rxembed and Architector without relaxation in the same design, then "
                    "re-shuffled; no rating had been given): one hard WEDDELL finding per frame, 12 finding classes x "
                    "21, 90 frames WEDDELL reads as clean, 30 COD crystals, held-out molecules, nine tool runs (MANTA "
                    "freeze build, Architector with and without relaxation, molSimplify, epic-MACE two specifications, "
                    "MeCoBi without relaxation, Molassembler, rxembed; MeCoBi with relaxation not included). No rating "
                    "yet; all 30 crystals carry no hard WEDDELL finding, so 'crystal findings confirmed' cannot be "
                    "measured on it. The public calibration set kalib_2026_10 (MANTA versions and COD crystals, frames "
                    "with many findings at once) has 550 ratings by one external rater; it is not the registered set and "
                    "not used for the paper's numbers"),
        source=("agent_workspace BEWERTUNG_SATZ_V_2026_11_16 (README incl. deviations from the registration of "
                "12.10.2026, out/zaehlung_erw.txt; no satz/strukturen/review_*.json); ComPlat/DELFIN origin/main "
                "ratings/kalib_2026_10/review_koehlet.json (#527)"),
        status="measured")
    return E


def fmt_entry(k, e):
    return (f' "{k}": {{\n  "value": {json.dumps(e["value"], separators=(", ", ": "))},\n'
            f'  "definition": {json.dumps(e["definition"])},\n  "source": {json.dumps(e["source"])},\n'
            f'  "status": {json.dumps(e["status"])}}}')


def run():
    cur = sys.argv[1]
    E = pending_entries()
    if "--write" not in sys.argv:
        for k, e in E.items():
            print(fmt_entry(k, e))
        return
    txt = open(cur).read()
    for k, e in E.items():
        blk = fmt_entry(k, e)
        pat = re.compile(r',\n "' + re.escape(k) + r'": \{\n  "value": .*?\n  "status": "[a-z_]+"\}', re.S)
        if pat.search(txt):
            txt = pat.sub(lambda m: ",\n" + blk, txt, count=1)
        else:
            i = txt.rstrip().rfind("}")
            txt = txt[:i].rstrip() + ",\n" + blk + "\n}\n"
    json.loads(txt)  # still valid JSON
    open(cur, "w").write(txt)
    print("written", list(E))


if __name__ == "__main__":
    run()
