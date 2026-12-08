"""mas_one_v3.py RID SMILES OUT_XYZ [SHAPES] -- one system through Molassembler 3.0.1 (pip scine-molassembler), v3
(15.11.2026, user rule "jedes Tool bekommt das fuer seine Konstruktion beste Input" and "every geometry of the
coordination number for every tool").  SHAPES = all (default) | default.

Differences to mas_one.py (v2), nothing else changed (N_PER_ISOMER 10, seed 42 + isomer index, dg.Configuration()
defaults, Bohr -> Angstrom, component with a metal / the largest, one multi-frame XYZ):
1. Input form.  Molassembler's SMILES reader is OpenSMILES (io.experimental.from_smiles_multiple docstring), which
   has no dative bond; its documented metal example writes metal-ligand bonds as plain bonds
   ("Br[Co@OH12](Cl)(I)(F)(S)C").  The 2 511 Batch_v2 SMILES that carry dative arrows (hapto bonds as '->') were a
   "Parsing failure" in v2.  v3 writes every '->' / '<-' as a plain single bond (the form the other 18 608 Batch_v2
   SMILES already have).  Checked on all 2 511 stage1 cases: same elements incl. H and same number of edges as the
   arrow SMILES read by RDKit (2 510; 1 differs only by [2H] read as D), KONKURRENZ_FAIRNESS_2026_11_15/fix_2026_11_15.
2. Stereoisomer enumeration, iterative.  v2 recursed once per assignment and died in 661 stage1 systems with
   RecursionError: Molassembler's ranking can depend on the stereodescriptor being set (e.g. a chelating metal whose
   ring branches are ranked through the metal itself), so assign_stereopermutator(P, k) can return the molecule with P
   unassigned again (it then compares equal to the molecule before), or assigning Q un-assigns P -- v2 re-assigned
   them forever.  v3:
   * explicit stack (depth first, assignments 0..n-1 in order = v2's order), no recursion;
   * each stereopermutator is branched at most ONCE per path (the set of branched placements grows along a path, so
     every path ends); an unassigned stereopermutator that was already branched on this path (it lost its assignment
     through a ranking change), or whose every assignment does not hold, is skipped and the next one is tried; if
     none is left, the state is an isomer as it is, and Molassembler's distance geometry assigns the remaining
     stereopermutators at random for each conformer (dg.generate_ensemble docstring) -- "feedback_leaves" in the
     status line;
   * every state is canonicalised on a copy and kept only if no earlier state with the same set of branched
     placements (mapped through canonicalize()) compares equal (hash bucket, then ==): such states have the same
     completions, so this prunes v2's duplicate leaves early (v2 dropped duplicates only at the leaves and gave up
     after 50 000 leaves in 382 systems).  Without ranking feedback the isomer list is v2's (calibration parity).
   Cap (study design, the same for every system and every shape): at most MAX_ISOMERS = 1000 distinct isomers per
   shape (rxembed refuses > 1000 arrangements per geometry; MeCoBi caps at 64 per geometry).  v2 raised and wrote
   nothing (126 stage1 systems); v3 keeps the first 1000 in enumeration order and marks the shape "capped".
   No other cap (the 50 000-leaf cap of v2 is gone); the per-system wall limit (21 600 s) is the caller's.
3. Every shape of the coordination number.  For each metal centre Molassembler's own shapes of that site count
   (shapes.Shape with shapes.size == number of sites; a haptic group is one site), its inferred default first, then
   the others in Molassembler's order (size 4: tetrahedron, square, seesaw, trigonal pyramid; 6: octahedron, trigonal
   prism, pentagonal pyramid, hexagon; ...), set with the documented Molecule.set_shape_at_atom.  This is the rule
   Architector gets (every geometry of its register for coreCN) and the same as molSimplify/MeCoBi/rxembed v3 (every
   geometry the tool offers for the CN).  Several metal centres: every combination (product, default first).  Each
   shape combination is enumerated and embedded on its own, in a forked child process; a failing combination is
   recorded and does not take the others with it.  SHAPES=default reproduces v2's single inferred shape (parity).
   Time: Molassembler's distance geometry can run without end on some shapes (e.g. a feedback leaf; TMC064373
   octahedron > 15 min for one conformer).  So that one shape cannot use up the wall limit of all shapes, each
   combination gets an equal share of the time left (MAS_WALL_S - 60 s, MAS_WALL_S = the caller's per-system limit,
   21 600 s), unused time carries over to the next; a combination over its share is killed and recorded as "time share
   of N s exceeded" -- the same rule for every system.  The total stays within the per-system limit; on the
   caller's SIGTERM the finished shapes are still written (status timeout, "partial": true).
4. Status line.  Molassembler's C++ notes go to stdout and were interleaved with the JSON line (102 stage1 systems had
   their status line lost, 87 of them with an xyz on disk).  v3 moves file descriptor 1 to stderr before importing
   Molassembler and writes the JSON line to the saved original stdout, so stdout carries exactly one line.
Comment line "RID frameK isoI-confJ shape=<shape[+shape...]> tool=molassembler".
"""
import copy
import itertools
import json
import os
import signal
import sys
import time

_STATUS = os.fdopen(os.dup(1), "w")  # the JSON line goes here; fd 1 (C++ std::cout) goes to stderr
os.dup2(2, 1)

import scine_molassembler as masm  # noqa: E402
from importlib import metadata  # noqa: E402

N_PER_ISOMER = 10
MAX_ISOMERS = 1000
WALL_S = float(os.environ.get("MAS_WALL_S", "21600"))  # the caller's per-system wall limit (wrapper/driver set it)
WALL_MARGIN_S = 60.0  # the shapes stop this long before it, so that the finished ones are written
BOHR = 0.529177210903
METALS = {"Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd",
          "Ag", "Cd", "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg"}
CENTRE_METALS = METALS | {"Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Ac",
                          "Th", "Pa", "U", "Np", "Pu", "Am", "Rf", "Db", "Sg", "Bh", "Hs"}
SHAPES_BY_SIZE = {}
for _s in masm.shapes.Shape.__members__.values():
    SHAPES_BY_SIZE.setdefault(masm.shapes.size(_s), []).append(_s)


def el(m, i):
    return str(m.graph.element_type(i)).split(".")[-1]


def mas3_shape_name(s):
    return str(s).split(".")[-1]


def mas3_unassigned(m):
    """Unassigned stereopermutators with more than one assignment, atoms first, in Molassembler's order (as v2)."""
    out = [p.placement for p in m.stereopermutators.atom_stereopermutators()
           if p.assigned is None and p.num_assignments > 1]
    out += [p.placement for p in m.stereopermutators.bond_stereopermutators()
            if p.assigned is None and p.num_assignments > 1]
    return out


def mas3_num_assignments(m, placement):
    return m.stereopermutators.option(placement).num_assignments


def mas3_pkey(u):
    """Hashable key of a placement (atom index or BondIndex), in the working molecule's indexing."""
    return ("a", u) if isinstance(u, int) else ("b", u.first, u.second)


def mas3_key(m):
    """(canonical copy, signature) of a state.  Signature = Molecule.hash() of the canonical copy plus the number of
    assignments of every unassigned stereopermutator (mapped through canonicalize()'s index map): Molecule == treats
    two states as equal when an unassigned stereopermutator differs only in its latent ranking (e.g. 8 vs 16
    assignments at a chelating metal, calib TMC056684), and those states have different futures."""
    key = copy.copy(m)
    mp = key.canonicalize()
    lat = []
    for u in mas3_unassigned(m):
        k = mas3_pkey(u)
        lat.append(((("a", mp[k[1]]) if k[0] == "a" else ("b",) + tuple(sorted((mp[k[1]], mp[k[2]])))),
                    mas3_num_assignments(m, u)))
    return key, (key.hash(), frozenset(lat))


class Mas3Seen:
    """Distinct states: bucket by signature, then == on the canonical copies (same-graph test for canonical pairs)."""

    def __init__(self):
        self.buckets = {}

    def add(self, key, sig):
        b = self.buckets.setdefault(sig, [])
        if any(key == s for s in b):
            return False
        b.append(key)
        return True


class Mas3Node:
    __slots__ = ("key", "sig", "parent")

    def __init__(self, key, sig, parent):
        self.key, self.sig, self.parent = key, sig, parent

    def on_path(self, key, sig):
        a = self
        while a is not None:
            if a.sig == sig and a.key == key:
                return True
            a = a.parent
        return False


def mas3_enumerate(m0, cap):
    """Distinct stereoisomers of m0, depth first, at most cap.  Returns (isomers, stats).
    Branching as v2: the first unassigned stereopermutator (atoms first), every assignment a child.  An assignment can
    leave the stereopermutator unassigned again with a refined ranking -- that child is branched again, as v2 did.
    A child equal to a state on its own path (same canonical state and latent rankings) closes a ranking feedback loop
    (v2: endless recursion -> RecursionError) and is dropped; its completions are those of that ancestor.  If every
    assignment of every unassigned stereopermutator of a state closes a loop, the state is a feedback leaf (kept as it
    is; distance geometry assigns the rest at random per conformer).  A child equal to a state seen on another path is
    dropped (same completions).  States are finite and a path never repeats one, so every path ends."""
    seen, leaves = Mas3Seen(), Mas3Seen()
    k0, s0 = mas3_key(m0)
    seen.add(k0, s0)
    stack, isomers = [(m0, Mas3Node(k0, s0, None))], []
    st = {"states": 1, "loop_children": 0, "feedback_leaves": 0, "capped": False}
    while stack:
        s, node = stack.pop()
        us = mas3_unassigned(s)
        branch = None
        for u in us:
            kids, n_nonloop = [], 0
            for k in range(mas3_num_assignments(s, u)):
                c = copy.copy(s)
                c.assign_stereopermutator(u, k)
                kc, sc = mas3_key(c)
                if node.on_path(kc, sc):
                    st["loop_children"] += 1
                    continue
                n_nonloop += 1
                if seen.add(kc, sc):
                    kids.append((c, Mas3Node(kc, sc, node)))
            if n_nonloop:
                branch = kids
                break
        if branch is None:  # fully assigned, or every assignment closes a feedback loop
            if not leaves.add(node.key, node.sig):
                continue
            if us:
                st["feedback_leaves"] += 1
            isomers.append(s)
            if len(isomers) >= cap:
                st["capped"] = bool(stack)
                break
            continue
        st["states"] += len(branch)
        stack.extend(reversed(branch))
    return isomers, st


def mas3_shape_combos(m, mode):
    """[(label, {atom: shape or None})]: every shape of each metal centre's site count, default first."""
    centres = []
    for i in range(m.graph.V):
        if el(m, i) not in CENTRE_METALS:
            continue
        p = m.stereopermutators.option(i)
        if p is None:
            continue
        opts = [p.shape] + [s for s in SHAPES_BY_SIZE.get(masm.shapes.size(p.shape), []) if s != p.shape]
        centres.append((i, opts if mode == "all" else [p.shape]))
    if not centres:
        return [("none", {})], []
    combos = []
    for pick in itertools.product(*[o for _, o in centres]):
        label = "+".join(mas3_shape_name(s) for s in pick).replace(" ", "_")
        combos.append((label, {a: s for (a, o), s in zip(centres, pick) if s != o[0]}))
    info = [f"{el(m, a)}{a}:{masm.shapes.size(o[0])}:{mas3_shape_name(o[0]).replace(' ', '_')}" for a, o in centres]
    return combos, info


class Mas3Timeout(Exception):
    pass



def mas3_one_shape(m, setting, label, iso0, base, rid):
    """In a forked child: one shape combination -> base.xyz (frames, comment placeholder FRAME), base.prog (progress,
    one JSON line per step, flushed) and base.json (final stats).  Isomers without unassigned stereopermutators are
    embedded first (enumeration order, = v2's order), feedback leaves last: distance geometry can run without end on a
    feedback leaf, and the frames written before stay usable (the parent salvages them)."""
    ts = time.time()
    prog = open(base + ".prog", "w")

    def note(d):
        prog.write(json.dumps(d) + "\n")
        prog.flush()
    cfg = masm.dg.Configuration()
    ms = copy.copy(m)
    for a, s in setting.items():  # only the centres whose shape differs from the inferred one
        ms.set_shape_at_atom(a, s)
    isomers, st = mas3_enumerate(ms, MAX_ISOMERS)
    note(dict(isomers=len(isomers), **st))
    order = [iso for iso in isomers if not mas3_unassigned(iso)] + [iso for iso in isomers if mas3_unassigned(iso)]
    n_fr, n_err = 0, 0
    with open(base + ".xyz", "w") as fh:
        for i, iso in enumerate(order):
            els = [el(iso, a) for a in range(iso.graph.V)]
            block = []
            for j, pos in enumerate(masm.dg.generate_ensemble(iso, N_PER_ISOMER, 42 + iso0 + i, cfg)):
                if isinstance(pos, masm.dg.Error):
                    n_err += 1
                    continue
                block.append(f"{len(els)}\n{rid} FRAME iso{iso0 + i}-conf{j} shape={label} tool=molassembler\n"
                             + "\n".join(f"{e} {x*BOHR:.6f} {y*BOHR:.6f} {z*BOHR:.6f}"
                                         for e, (x, y, z) in zip(els, pos)) + "\n")
                n_fr += 1
            fh.write("".join(block))
            fh.flush()
            note({"embedded": i + 1, "frames": n_fr, "dg_errors": n_err})
    json.dump(dict(isomers=len(isomers), frames=n_fr, dg_errors=n_err, **st, time_s=round(time.time() - ts, 2)),
              open(base + ".json", "w"))


def mas3_shape_result(base, how, share, t_start):
    """Stats of a finished shape child, or of one stopped by its time share / the caller's SIGTERM (how), from its
    progress file; the complete frames in base.xyz are kept in every case."""
    try:
        res = json.load(open(base + ".json"))
        if "error" not in res:
            return res, None
        return None, res["error"]
    except Exception:  # noqa: BLE001
        pass
    prog = []
    try:
        prog = [json.loads(ln) for ln in open(base + ".prog") if ln.strip().endswith("}")]
    except Exception:  # noqa: BLE001
        pass
    head = prog[0] if prog and "isomers" in prog[0] else None
    last = prog[-1] if prog and "embedded" in prog[-1] else {"embedded": 0, "frames": 0, "dg_errors": 0}
    if how == "time_share":
        why = f"time share of {share:.0f} s exceeded"
    elif how == "sigterm":
        why = "stopped by the caller's wall limit"
    else:
        why = f"shape process ended without result (wait status {how})"
    if head is None:
        return None, why + " (during the enumeration)"
    res = dict(head, frames=last["frames"], dg_errors=last["dg_errors"], embedded=last["embedded"], stopped=why,
               time_s=round(time.time() - t_start, 2))
    return res, why + f" (embedded {last['embedded']} of {head['isomers']} isomers)"


def mas3_on_term(signum, _frame):
    """SIGTERM from the caller's wall limit: stop the running shape child, keep what is finished."""
    pid = _CHILD.get("pid")
    if pid:
        try:
            os.kill(pid, 9)
        except ProcessLookupError:
            pass
    raise Mas3Timeout()


_CHILD = {}


def mas3_frames_of(path):
    """Complete frames of a shape file (a frame cut by a kill is dropped)."""
    if not os.path.exists(path):
        return []
    lines = open(path).read().split("\n")
    out, i = [], 0
    while i < len(lines) and lines[i].strip():
        n = int(lines[i])
        if i + 2 + n > len(lines) - 1 + (1 if lines[-1] else 0):
            break
        out.append((lines[i], lines[i + 1], lines[i + 2:i + 2 + n]))
        i += 2 + n
    return out


def main():
    rid, smi, out = sys.argv[1], sys.argv[2], sys.argv[3]
    mode = sys.argv[4] if len(sys.argv) > 4 else "all"
    t0 = time.time()
    rec = {"rid": rid, "status": "fail", "wrapper": "mas_one_v3", "shapes_mode": mode,
           "molassembler": metadata.version("scine_molassembler"), "utilities": metadata.version("scine_utilities")}
    n_arrows = smi.count("->") + smi.count("<-")
    rec["arrows_as_bonds"] = n_arrows
    signal.signal(signal.SIGTERM, mas3_on_term)
    parts, per_shape, shape_err, n_iso_tot, timed_out = [], {}, {}, 0, False
    try:
        mols = masm.io.experimental.from_smiles_multiple(smi.replace("->", "").replace("<-", ""))
        withm = [m for m in mols if any(el(m, i) in METALS for i in range(m.graph.V))]
        m = max(withm or mols, key=lambda x: x.graph.V)
        combos, info = mas3_shape_combos(m, mode)
        rec.update(centres=info, n_shape_combos=len(combos))
        deadline = t0 + WALL_S - WALL_MARGIN_S
        for idx, (label, setting) in enumerate(combos):
            base = f"{out}.shape{idx}"
            share = (deadline - time.time()) / (len(combos) - idx)  # equal share of what is left, unused carries over
            ts = time.time()
            _CHILD.update(base=base, label=label, share=share, ts=ts)
            pid = os.fork()
            if pid == 0:  # child: one shape; a crash or a hang here never takes the other shapes with it
                signal.signal(signal.SIGTERM, signal.SIG_DFL)
                try:
                    mas3_one_shape(m, setting, label, n_iso_tot, base, rid)
                except Exception as e:  # noqa: BLE001
                    json.dump({"error": f"{type(e).__name__}: {str(e)[:200]}"}, open(base + ".json", "w"))
                finally:
                    os._exit(0)
            _CHILD["pid"] = pid
            t_end, how = ts + share, None
            while True:
                done_pid, wst = os.waitpid(pid, os.WNOHANG)
                if done_pid:
                    how = wst
                    break
                if time.time() > t_end:
                    os.kill(pid, 9)
                    os.waitpid(pid, 0)
                    how = "time_share"
                    break
                time.sleep(0.2)
            _CHILD.pop("pid", None)
            res, err = mas3_shape_result(base, how, share, ts)
            if res is not None:
                per_shape[label] = res
                n_iso_tot += res["isomers"]
                parts.append(base + ".xyz")
            if err is not None:
                shape_err[label] = err
    except Mas3Timeout:
        timed_out = True
        if _CHILD.get("base") and _CHILD.get("label") not in per_shape and _CHILD.get("label") not in shape_err:
            res, err = mas3_shape_result(_CHILD["base"], "sigterm", _CHILD["share"], _CHILD["ts"])
            if res is not None:
                per_shape[_CHILD["label"]] = res
                n_iso_tot += res["isomers"]
                parts.append(_CHILD["base"] + ".xyz")
            shape_err[_CHILD["label"]] = err
    except Exception as e:  # noqa: BLE001
        rec.update(status="fail", error=f"{type(e).__name__}: {str(e)[:300]}")
    signal.signal(signal.SIGTERM, signal.SIG_DFL)
    n_frames = 0
    if parts:
        with open(out + ".part", "w") as fo:
            for p in parts:
                for nline, comment, atoms in mas3_frames_of(p):
                    fo.write(nline + "\n" + comment.replace(" FRAME ", f" frame{n_frames} ", 1) + "\n"
                             + "\n".join(atoms) + "\n")
                    n_frames += 1
        if n_frames:
            os.replace(out + ".part", out)
        else:
            os.remove(out + ".part")
    d = os.path.dirname(os.path.abspath(out))
    for f in os.listdir(d):
        if f.startswith(os.path.basename(out) + ".shape"):
            os.remove(os.path.join(d, f))
    if "centres" in rec:
        n_stop = sum(1 for v in per_shape.values() if v.get("stopped"))
        n_share = sum(1 for v in shape_err.values() if v.startswith("time share"))
        rec.update(per_shape=per_shape, shape_errors=shape_err, n_isomers=n_iso_tot, n_frames=n_frames,
                   shapes_time_share_exceeded=n_share, shapes_stopped_partial=n_stop)
        if timed_out:
            rec.update(status="timeout", partial=n_frames > 0)
        elif n_frames:
            rec["status"] = "ok"
        elif shape_err and n_share == len(shape_err):
            rec["status"] = "timeout"
        elif shape_err and not per_shape:
            rec.update(status="fail", error="; ".join(f"{k}: {v}" for k, v in shape_err.items())[:600])
        else:
            rec["status"] = "empty"
    elif timed_out:
        rec.update(status="timeout", n_frames=0)
    rec["time_s"] = round(time.time() - t0, 2)
    _STATUS.write(json.dumps(rec) + "\n")
    _STATUS.flush()


if __name__ == "__main__":
    main()
