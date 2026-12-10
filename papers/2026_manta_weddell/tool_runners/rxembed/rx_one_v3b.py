"""rx_one_v3b.py RID SOURCE GEOMS GEOM_NOTE SMILES OUT_XYZ -- one system through rxembed 0.2.0 (9c0ba5a6), v3b
(15.11.2026, user decision "the unit is one tool call", the same rule as Molassembler v3, mas_one_v3.py).

Same as rx_one_v3.py (input, every polyhedron of rxembed's register for its site count, one call per geometry,
rx.embed with defaults, archive format) except the time rule:
* Order: rxembed's own default polyhedron for this centre first (metal/shape.geometry_for(sites, has_apical): with an
  eta>=3 face the best non-planar one, e.g. TET for a CN4 piano stool), then the others in register order.
* Each geometry runs in its own forked child process.  It gets an equal share of the time left:
      share_i = (deadline - now) / (number of geometries not yet run),  deadline = t0 + RX_WALL_S - 60 s
  (RX_WALL_S = the caller's per-system limit, 21 600 s; 60 s margin to write the result) -- unused time of a finished
  geometry thereby passes on, in equal parts, to the remaining ones (exactly mas_one_v3.py's rule).  A child over its
  share is killed (SIGKILL): geometry status "timeout".  A hang can never eat the other geometries' time.
* Inside a geometry the species of rx.isomers(smiles, geometry=g) are embedded one by one, rx.embed([species]) -- the
  same per-item code path and seed as rx.embed(species_set) in v3 (api.embed loops over the sequence with one
  sampling), so a geometry that finishes gives the same frames as in v3.  Each finished species' frames are flushed
  to the child's file, so a geometry stopped by its share keeps its finished species (as Molassembler keeps the
  finished isomers of a stopped shape); they stay in the xyz and are counted separately.
Status per geometry (geom_status): ok | timeout (share exceeded; geom_frames = finished species) | fail (rxembed
raised, or no species embedded) | empty.  System status: ok (no geometry timed out, frames) | partial (frames, at
least one geometry timed out) | timeout (no frames, a geometry timed out) | fail | empty.  The secondary reading
"timeout = nothing" is computable from the line: n_frames_ok_geoms = frames of geometries with status ok, and
geom_status per code (a geometry with status timeout, or a system with status partial, counted as nothing).
On the caller's SIGTERM (outer limit) the running child is killed and the finished geometries are written.
Comment line "RID frameK <label> geom=<code> tool=rxembed" (as v3).  Prints one JSON line.
"""
import json
import os
import shutil
import signal
import sys
import tempfile
import time

import rxembed as rx

WALL_S = float(os.environ.get("RX_WALL_S", "21600"))
WALL_MARGIN_S = 60.0
_CHILD = {}


class Rx3bTimeout(Exception):
    pass


def rx3b_on_term(_signum, _frame):
    pid = _CHILD.get("pid")
    if pid:
        try:
            os.kill(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    raise Rx3bTimeout()


def rx3b_default_order(smi, geoms):
    """rxembed's own default polyhedron for the (single) centre first, then the rest in register order."""
    from rxembed import api
    from rxembed.graph import metal_indices
    from rxembed.metal.centres import chemical_graph, collapse_haptic
    from rxembed.metal.shape import APICAL_MIN, geometry_for
    from rxembed.metal.polyhedra import POLYHEDRA
    from rxembed.metal.sphere import LigandFacts

    mol = api._mol_from_source(smi, "rx.isomers")
    facts = LigandFacts(chemical_graph(mol))
    metals = metal_indices(mol)
    if len(metals) != 1:
        return geoms, None
    donors = [d for d, mm in facts.donor_bonds if mm == metals[0]]
    col = collapse_haptic(facts.mol, donors)
    apical = any(len(face) >= APICAL_MIN for face in col.haptic.values())
    name = geometry_for(len(col.sites), has_apical=apical)
    code = POLYHEDRA[name].code if name in POLYHEDRA else None
    if code in geoms:
        return [code] + [g for g in geoms if g != code], code
    return geoms, code


def rx3b_child(smi, g, base, td):
    """One geometry: base.xyz (frames, comment '<label> geom=<code>'), base.prog, base.json."""
    ts = time.time()
    prog = open(base + ".prog", "w")
    try:
        sset = rx.isomers(smi) if g == "default" else rx.isomers(smi, geometry=g)
        n_sp = len(sset)
        prog.write(json.dumps({"n_species": n_sp}) + "\n")
        prog.flush()
        k, n_fr, n_failed, first_err = 0, 0, 0, None
        with open(base + ".xyz", "w") as fh:
            for i, sp in enumerate(sset):
                try:
                    res = rx.embed([sp])
                except Exception as e:  # noqa: BLE001 -- one species fails alone, as inside rx.embed(sequence)
                    n_failed += 1
                    first_err = first_err or f"{type(e).__name__}: {str(e)[:300]}"
                    prog.write(json.dumps({"done": i + 1, "frames": n_fr}) + "\n")
                    prog.flush()
                    continue
                n_failed += len(getattr(res, "errors", []) or [])
                block = []
                for m in (list(res) if isinstance(res, list) else [res]):
                    if hasattr(m, "ids") and not m.ids:
                        k += 1
                        continue
                    p = m.dump(os.path.join(td, f"{g}_sp{k}.xyz"))
                    k += 1
                    for path in (p if isinstance(p, list) else [p]):
                        label = os.path.basename(path)[:-4]
                        lines = open(path).read().splitlines()
                        j = 0
                        while j < len(lines):
                            n = int(lines[j])
                            block.append(f"{n}\n{label} geom={g}\n" + "\n".join(lines[j + 2:j + 2 + n]) + "\n")
                            j += 2 + n
                        os.remove(path)
                fh.write("".join(block))
                fh.flush()
                n_fr += len(block)
                prog.write(json.dumps({"done": i + 1, "frames": n_fr}) + "\n")
                prog.flush()
        out = {"n_species": n_sp, "frames": n_fr, "n_species_failed": n_failed, "time_s": round(time.time() - ts, 2)}
        if n_fr == 0:
            out["error"] = (f"EmbeddingError: none of {n_sp} species could be built; first: {first_err}"
                            if first_err else "no species")
        json.dump(out, open(base + ".json", "w"))
    except Exception as e:  # noqa: BLE001
        json.dump({"error": f"{type(e).__name__}: {str(e)[:300]}", "time_s": round(time.time() - ts, 2)},
                  open(base + ".json", "w"))


def rx3b_frames_of(path):
    """Complete frames (comment, atom lines) of a child file; a frame cut by a kill is dropped."""
    if not os.path.exists(path):
        return []
    lines = open(path).read().split("\n")
    out, i = [], 0
    while i < len(lines) and lines[i].strip():
        n = int(lines[i])
        if i + 2 + n > len(lines) - 1:
            break
        out.append((lines[i + 1], lines[i + 2:i + 2 + n]))
        i += 2 + n
    return out


def rx3b_progress(base):
    head, last = None, None
    try:
        for ln in open(base + ".prog"):
            if not ln.strip().endswith("}"):
                continue
            d = json.loads(ln)
            if "n_species" in d:
                head = d
            else:
                last = d
    except Exception:  # noqa: BLE001
        pass
    return head, last


def main():
    rid, source, geoms_arg, note, smi, out = sys.argv[1:7]
    t0 = time.time()
    deadline = t0 + WALL_S - WALL_MARGIN_S
    geoms = ["default"] if geoms_arg == "default" else geoms_arg.split(",")
    rec = {"rid": rid, "status": "fail", "wrapper": "rx_one_v3b", "source": source, "geometry_note": note}
    gstat, gframes, gtime, gshare, gerr, gspecies = {}, {}, {}, {}, {}, {}
    files, n_failed, timed_out = [], 0, False
    td = tempfile.mkdtemp(prefix=f"rx3b_{rid}_")  # $TMPDIR (node-local on the cluster)
    signal.signal(signal.SIGTERM, rx3b_on_term)
    try:
        if geoms != ["default"]:
            try:
                geoms, dflt = rx3b_default_order(smi, geoms)
                rec["default_geometry"] = dflt
            except Exception as e:  # noqa: BLE001 -- reading failed: register order, noted
                rec["default_geometry_error"] = f"{type(e).__name__}: {str(e)[:200]}"
        rec["geometry"] = ",".join(geoms)
        for idx, g in enumerate(geoms):
            base = os.path.join(td, f"g{idx}")
            share = (deadline - time.time()) / (len(geoms) - idx)
            ts = time.time()
            gshare[g] = round(share, 1)
            _CHILD.update(base=base, g=g, ts=ts)
            pid = os.fork()
            if pid == 0:
                signal.signal(signal.SIGTERM, signal.SIG_DFL)
                try:
                    rx3b_child(smi, g, base, td)
                finally:
                    os._exit(0)
            _CHILD["pid"] = pid
            how = None
            while True:
                done, wst = os.waitpid(pid, os.WNOHANG)
                if done:
                    how = wst
                    break
                if time.time() > ts + share:
                    os.kill(pid, signal.SIGKILL)
                    os.waitpid(pid, 0)
                    how = "share"
                    break
                time.sleep(0.2)
            _CHILD.pop("pid", None)
            gtime[g] = round(time.time() - ts, 2)
            files.append((g, base + ".xyz"))
            if how == "share":
                head, last = rx3b_progress(base)
                gstat[g] = "timeout"
                gerr[g] = f"time share of {share:.0f} s exceeded"
                gspecies[g] = [head["n_species"] if head else None, last["done"] if last else 0]
                continue
            try:
                res = json.load(open(base + ".json"))
            except Exception:  # noqa: BLE001
                res = {"error": f"geometry process ended without result (wait status {how})"}
            n_failed += res.get("n_species_failed", 0)
            gspecies[g] = [res.get("n_species"), res.get("n_species")]
            if "error" in res:
                gstat[g] = "fail"
                gerr[g] = res["error"]
            else:
                gstat[g] = "ok" if res["frames"] else "empty"
    except Rx3bTimeout:
        timed_out = True
        g = _CHILD.get("g")
        if g and g not in gstat:
            head, last = rx3b_progress(_CHILD["base"])
            gstat[g] = "timeout"
            gerr[g] = "stopped by the caller's wall limit"
            gtime[g] = round(time.time() - _CHILD["ts"], 2)
            gspecies[g] = [head["n_species"] if head else None, last["done"] if last else 0]
            files.append((g, _CHILD["base"] + ".xyz"))
    except Exception as e:  # noqa: BLE001
        rec["error"] = f"{type(e).__name__}: {str(e)[:300]}"
    signal.signal(signal.SIGTERM, signal.SIG_DFL)
    n_frames, n_ok_frames = 0, 0
    seen = set()
    with open(out + ".part", "w") as fo:
        for g, path in files:
            if g in seen:
                continue
            seen.add(g)
            fr = rx3b_frames_of(path)
            gframes[g] = len(fr)
            if gstat.get(g) == "ok":
                n_ok_frames += len(fr)
            for comment, atoms in fr:
                fo.write(f"{len(atoms)}\n{rid} frame{n_frames} {comment} tool=rxembed\n" + "\n".join(atoms) + "\n")
                n_frames += 1
    if n_frames:
        os.replace(out + ".part", out)
    else:
        os.remove(out + ".part")
    shutil.rmtree(td, ignore_errors=True)
    any_to = timed_out or any(s == "timeout" for s in gstat.values())
    rec.update(geom_status=gstat, per_geom=gframes, geom_time_s=gtime, geom_share_s=gshare, geom_species=gspecies,
               geom_errors=gerr, n_species_failed=n_failed, n_frames=n_frames, n_frames_ok_geoms=n_ok_frames)
    if n_frames:
        rec["status"] = "partial" if any_to else "ok"
    elif any_to:
        rec["status"] = "timeout"
    elif "error" in rec or any(s == "fail" for s in gstat.values()):
        rec["status"] = "fail"
        rec.setdefault("error", "; ".join(f"{k}: {v}" for k, v in gerr.items())[:600])
    else:
        rec["status"] = "empty"
    rec["time_s"] = round(time.time() - t0, 2)
    print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
