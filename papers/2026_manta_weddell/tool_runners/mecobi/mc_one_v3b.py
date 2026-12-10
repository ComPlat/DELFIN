"""mc_one_v3b.py INPUT_JSON OUT_XYZ (derived from mc_one.py / mc_one_v3.py) -- one system through MeCoBi v0.1.1 (1e6b047e) as shipped, CLI behaviour.

Input: one line from mc_convert.py (metal, oxidation state, ligand SMILES, donor atoms from our graph).
Call per geometry exactly like cli.py "mecobi build --all-isomers" (relax=True, xtb_bin, formats=("xyz",), all
other build_complex arguments at their default: xtb_timeout_s=600 per structure, isomer cap 64, MCHammer,
GFN-FF -> GFN2, guards as shipped, spin LOW = the model's default).  The donor atoms enter as the documented
notation "[geometry|]ligIdx(donorAtoms);..." (no sites).
Deviation from the CSV route (reason given): inputs.parse_csv discards ligands that look like counterions (BF4-, OTf-,
ClO4-, PF6-, ...), even when our graph binds them to the metal, and then shifts the ligIdx of the notation.
That is why the complex is built here like inputs._row_to_complex (inputs._make_ligand per ligand), only without
that discarding; counted in "counterion_kept".
Geometries: MeCoBi's own coordination number (sites after hapto summarisation, perception with the pinned donors) ->
geometry.geometries_for_cn(cn), EVERY offered geometry its own build (cn2 linear/bent, cn4 SP/T, cn5 TBP/SPY,
cn8 SAPR/DD).  Two eta caps: build_complex forces a linear/tilted metallocene itself -> one build without a spec.
CN outside 2..9 -> not_expressible.
Output: all frames in ONE multi-XYZ, comment
  "RID frameK geom=<g> iso=<label> xtb=<gfn2|gfn2_dissoc|gfnff|timeout|failed|skipped> conn=<ok|changed> E=<Eh|na> tool=mecobi".
Prints one JSON status line.  The time limit is set by the caller (mc_wrap.sh).
Level B (follow-up 3, 13.11.2026): MECOBI_RELAX=0 calls build_complex with relax=False, otherwise everything the
same (donors, all isomers, every geometry, guards before xtb as shipped); comment then xtb=off, status line with "relax": false.
Without the variable (or MECOBI_RELAX=1) the path is byte-identical to level A.

v3 (15.11.2026, user: "every tool must get the best SMILES input for its construction"), otherwise unchanged:
* Fallback to the default isomer: if build_complex(all_isomers=True) returns NO structure for a geometry (v0.1.1 on
  tridentate ligands, 374 stage1 systems empty; the same input builds with all_isomers=False, KONKURRENZ_FAIRNESS_
  2026_11_15/eingabe_pruefung/mc_empty_results.jsonl), MeCoBi's default call is built for THIS geometry
  (all_isomers=False, otherwise identical; CLI without --all-isomers).  Status line: "fallback_default_isomer":
  [geometries]; comment then "iso=<label>" as MeCoBi sets it plus "fallback=default_isomer".
* Input per rule R1 (mc_convert_v3.py); status line "input": batch_v2 | original:fixed | original:api.
* Status line with versions: mecobi (package version), mecobi_commit, wrapper.

v3b (15.11.2026, user: "unit = one tool call"), otherwise byte-identical to v3 in the result per geometry:
* Each geometry (= one MeCoBi call build_complex, fallback included) runs in its own child process with its own
  process group (xtb children die with it) and gets an equal share of the remaining time -- the same rule as
  mas_one_v3.py (KONKURRENZ_MOLASSEMBLER/runner/fix_v3/MERGE_HINWEIS.txt "time-share rule"): deadline = t0 +
  MC_WALL_S - 60 s (MC_WALL_S = the caller's time limit, 21,600 s), share = (deadline - now) / (number of the
  still open geometries), immediately before the start; above the share -> SIGKILL to the group, geom_errors
  "time share of N s exceeded"; finished geometries count.  The caller's SIGTERM: finished geometries are written,
  status timeout, "partial": true.  Counter geoms_time_share_exceeded.
* Order: MeCoBi's own proposed geometry (geometry.propose_geometry as in pipeline.build_complex) first, then
  the rest of the register; status line "geometry_order".  The frames of a geometry are the same as in v3, only
  the order of the geometries in the file can differ.
"""
import json
import os
import shutil
import signal
import sys
import tempfile
import time
from importlib import metadata

from mecobi import geometry, inputs, pipeline, spin
from mecobi.model import Complex, Metal

XTB = os.path.join(os.path.dirname(sys.executable), "xtb")
RELAX = os.environ.get("MECOBI_RELAX", "1") != "0"
MECOBI_COMMIT = "1e6b047ec3dbb5c826c277ce77f0ef11777098f4"  # tag v0.1.1, env ../env (editable install of ../src)


def make_complex(rec, iso_spec):
    ligs = [inputs._make_ligand(s) for s in rec["ligands"]]
    return Complex(metal=Metal(inputs._resolve_symbol(rec["metal"]), int(rec["ox"])), ligands=ligs,
                   name=rec["rid"], isomer_spec=iso_spec)


def xtb_state(r):
    if not RELAX:
        return "off"
    w = " ".join(r.warnings)
    if "f-block element" in w:
        return "skipped"
    if r.total_energy is not None:
        return "gfn2"
    if "time limit" in w:
        return "timeout"
    if "kept the GFN-FF pre-relaxed" in w:
        return "gfnff"
    if "kept the assembled" in w or "relaxation failed" in w:
        return "failed"
    if "dissociated" in w:
        return "gfn2_dissoc"
    return "gfn2_noE"


WALL_S = float(os.environ.get("MC_WALL_S", "21600"))  # the caller's per-system wall limit (mecobi_wrap_v3b.sh sets it)
WALL_MARGIN_S = 60.0  # the geometries stop this long before it, so that the finished ones are written
_CHILD = {}


class Mc3bTimeout(Exception):
    pass


def mc3b_on_term(signum, _frame):
    """SIGTERM from the caller's wall limit: stop the running geometry (its whole process group, xtb included)."""
    pid = _CHILD.get("pid")
    if pid:
        try:
            os.killpg(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    raise Mc3bTimeout()


def mc3b_one_geometry(rec, g, base, tmp_root):
    """In a forked child (own process group): one MeCoBi call for geometry g exactly as mc_one_v3.py (all isomers,
    fallback to the default-isomer call when empty) -> base.json (written whole, then renamed)."""
    rid = rec["rid"]
    spec = (f"{g}|" if g else "") + rec["notation"]
    gname = g or "auto_metallocene"
    td = tempfile.mkdtemp(prefix=f"mc_{rid}_", dir=tmp_root)
    out = {"geom": gname}
    try:
        results = pipeline.build_complex(make_complex(rec, spec), td, all_isomers=True, relax=RELAX, xtb_bin=XTB,
                                         formats=("xyz",))
        tag = ""
        if not results:  # v3: MeCoBi's default isomer call for this geometry (CLI without --all-isomers)
            shutil.rmtree(td, ignore_errors=True)
            td = tempfile.mkdtemp(prefix=f"mc_{rid}_", dir=tmp_root)
            results = pipeline.build_complex(make_complex(rec, spec), td, all_isomers=False, relax=RELAX,
                                             xtb_bin=XTB, formats=("xyz",))
            out["fallback"] = True
            tag = " fallback=default_isomer"
        frames = []
        for r in results:
            lines = open(r.xyz_path).read().splitlines()
            n = int(lines[0])
            e = f"{r.total_energy:.8f}" if r.total_energy is not None else "na"
            label = (r.isomer_label or "default").replace(" ", "_")
            frames.append((f"geom={gname} iso={label} xtb={xtb_state(r)} "
                           f"conn={'ok' if r.connectivity_ok else 'changed'} E={e}{tag}", lines[2:2 + n]))
        out.update(n=len(results), frames=frames)
    except Exception as e:  # noqa: BLE001 -- every failed geometry is a result
        out["error"] = f"{type(e).__name__}: {str(e)[:200]}"
    finally:
        shutil.rmtree(td, ignore_errors=True)
    with open(base + ".json.part", "w") as fh:
        json.dump(out, fh)
    os.replace(base + ".json.part", base + ".json")


def mc3b_default_first(probe, geoms):
    """MeCoBi's own default geometry for this complex (pipeline: geometry.propose_geometry) first, then the rest of
    its register in register order."""
    try:
        d = geometry.propose_geometry(
            probe.coordination_number,
            spin.d_count_or_none(probe.metal.symbol, probe.metal.oxidation_state),
            denticities=[l.denticity for l in probe.ligands],
            lone_pair=spin.has_stereo_active_lone_pair(probe.metal.symbol, probe.metal.oxidation_state)).value
    except Exception:  # noqa: BLE001
        return geoms
    return ([d] + [g for g in geoms if g != d]) if d in geoms else geoms


def main():
    rec = json.loads(open(sys.argv[1]).read())
    out = sys.argv[2]
    rid = rec["rid"]
    t0 = time.time()
    res = {"rid": rid, "status": "fail"}
    if not RELAX:
        res["relax"] = False
    res.update(wrapper="mc_one_v3b", mecobi=metadata.version("mecobi"), mecobi_commit=MECOBI_COMMIT,
               input=rec.get("input", "batch_v2"))
    fallback, timed_out = [], False
    frames, per_geom, errs, n_share = [], {}, {}, 0
    signal.signal(signal.SIGTERM, mc3b_on_term)
    try:
        n_counter = sum(1 for s in rec["ligands"] if inputs.is_counterion(s))
        probe = make_complex(rec, rec["notation"])
        for i, d in enumerate(rec["donors"]):
            probe.ligands[i].donor_override = list(d)
        pipeline.resolve_perception(probe)
        cn = probe.coordination_number
        caps = sum(1 for l in probe.ligands for s in (l.pi_sites or []) if len(s) >= 3)
        charge_ok = probe.total_charge == rec["total_charge"]
        res.update(cn_mecobi=cn, caps=caps, counterion_kept=n_counter, charge_match=charge_ok)
        if caps == 2:
            geoms = [None]
        else:
            try:
                geoms = mc3b_default_first(probe, [g.value for g in geometry.geometries_for_cn(cn)])
            except geometry.DenticityMismatchError as e:
                res.update(status="not_expressible", reason=f"cn_{cn}_unsupported", error=str(e)[:200])
                res["time_s"] = round(time.time() - t0, 2)
                print(json.dumps(res), flush=True)
                return
        res["geometry_order"] = [g or "auto_metallocene" for g in geoms]
        tmp_root = os.environ.get("MC_TMP") or None
        deadline = t0 + WALL_S - WALL_MARGIN_S
        for idx, g in enumerate(geoms):
            gname = g or "auto_metallocene"
            base = f"{out}.geom{idx}"
            share = (deadline - time.time()) / (len(geoms) - idx)  # equal share of what is left, unused carries over
            ts = time.time()
            pid = os.fork()
            if pid == 0:  # child: one MeCoBi call in its own process group (xtb children die with it)
                os.setpgid(0, 0)
                signal.signal(signal.SIGTERM, signal.SIG_DFL)
                try:
                    mc3b_one_geometry(rec, g, base, tmp_root)
                finally:
                    os._exit(0)
            _CHILD["pid"] = pid
            how = None
            while True:
                done_pid, _ = os.waitpid(pid, os.WNOHANG)
                if done_pid:
                    break
                if time.time() > ts + share:
                    try:
                        os.killpg(pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    os.waitpid(pid, 0)
                    how = "time_share"
                    break
                time.sleep(0.2)
            _CHILD.pop("pid", None)
            try:
                r = json.load(open(base + ".json"))
            except Exception:  # noqa: BLE001
                r = {"error": f"time share of {share:.0f} s exceeded" if how == "time_share"
                     else "geometry process ended without result"}
            if how == "time_share":
                n_share += 1
            if "error" in r:
                errs[gname] = r["error"]
            else:
                per_geom[gname] = r["n"]
                if r.get("fallback"):
                    fallback.append(gname)
                frames.extend(r["frames"])
    except Mc3bTimeout:
        timed_out = True
    except Exception as e:  # noqa: BLE001
        res.update(status="fail", error=f"{type(e).__name__}: {str(e)[:300]}")
    signal.signal(signal.SIGTERM, signal.SIG_DFL)
    d = os.path.dirname(os.path.abspath(out))
    for f in os.listdir(d):
        if f.startswith(os.path.basename(out) + ".geom"):
            os.remove(os.path.join(d, f))
    if "cn_mecobi" in res and res.get("status") != "not_expressible":
        res.update(geoms=per_geom, geom_errors=errs, geoms_time_share_exceeded=n_share)
        if fallback:
            res["fallback_default_isomer"] = fallback
        if frames:
            with open(out + ".part", "w") as fh:
                for k, (label, atoms) in enumerate(frames):
                    fh.write(f"{len(atoms)}\n{rid} frame{k} {label} tool=mecobi\n" + "\n".join(atoms) + "\n")
            os.replace(out + ".part", out)
            res.update(status="timeout" if timed_out else "ok", n_frames=len(frames))
            if timed_out:
                res["partial"] = True
        elif timed_out or (errs and n_share == len(errs)):
            res.update(status="timeout", n_frames=0)
        else:
            res.update(status="empty" if not errs else "fail",
                       error="; ".join(f"{k}: {v}" for k, v in errs.items())[:400])
    elif timed_out:
        res.update(status="timeout", n_frames=0)
    res["time_s"] = round(time.time() - t0, 2)
    print(json.dumps(res), flush=True)


if __name__ == "__main__":
    main()
