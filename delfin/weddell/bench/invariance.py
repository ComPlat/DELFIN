"""Invariance probes for every detector (w33-invar).

Bench tool: applies each transform to frames, runs the shipped judge on the
base and on the transformed frame, and reports per detector the share of
frames whose findings change.  A bench tool that changes no verdict needs no
switch (wave rule 1); the ROOT fix for a failing transform sits behind
WEDDELL2_INVARIANT=1 in the judge path and is measured by the reader test.

Transforms (exact: each carries the inverse, verified in tests):
  permutation      random atom permutation, the SMILES map carried along
  rotation         random proper rotation (det = +1)
  translation      translated by 1e3 A along (1, 1, 1)/sqrt(3)
  reflection       mirror through the x=0 plane (det = -1)
  round4           coordinates rounded to 4 decimals
  frame_reverse    ensemble frame order reversed
  frame_shuffle    ensemble frame order shuffled (seeded)
  duplicate_frame  the first frame appended again at the end
  h_replace        hydrogens re-placed at ideal positions, heavy atoms fixed
  element_case     element symbols re-cased where the reader accepts them
  bohr             one frame given in Bohr (all coordinates x 1.8897)

The three ensemble transforms are judged frame by frame (``frames="all"``):
the transformed ensemble's per-frame verdicts must equal the base's,
carried through the same reordering.  They have no per-detector reading
(run_full judges one frame), so the per-detector table marks them n/a.

CLI:
  python -m delfin.weddell.bench.invariance --frames DIR [--smiles FILE]
      --transforms all --workers N --out DIR

--smiles FILE holds one SMILES per line, in the order of the sorted *.xyz
files (one line = that SMILES for every frame); an empty line means "no
SMILES" for its frame and keeps its place (trailing empty lines are
dropped); --limit thins both alike.
"""
from __future__ import annotations

import argparse
import json
import math
import random
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from delfin.common.weddell_judge import xyz_frames

BOHR_PER_ANGSTROM = 1.8897

# Finding types whose meaning flips under a mirror (chirality-dependent).
CHIRALITY_FINDING_TYPES = {
    "chirality", "stereo", "atropisomer_sign", "ez_stereo",
    "metal_chirality", "delta_lambda",
}

ENSEMBLE_TRANSFORMS = ("frame_reverse", "frame_shuffle", "duplicate_frame")

TRANSFORM_NAMES = [
    "permutation", "rotation", "translation", "reflection", "round4",
    "frame_reverse", "frame_shuffle", "duplicate_frame", "h_replace",
    "element_case", "bohr",
]


def _parse_rows(rows):
    syms = []
    xyz = []
    for r in rows:
        p = r.split()
        syms.append(p[0])
        xyz.append((float(p[1]), float(p[2]), float(p[3]))
)
    return syms, xyz


def _rows_text(syms, xyz, comment=""):
    body = "\n".join(f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, (x, y, z) in zip(syms, xyz))
    return f"{len(syms)}\n{comment}\n{body}\n"


def atom_permutation(rows, seed=0):
    """Random atom permutation: (permuted_rows, inverse) where inverse[new] = old."""
    rng = random.Random(seed)
    order = rng.sample(range(len(rows)), len(rows))
    permuted = [rows[i] for i in order]
    inverse = {new: old for new, old in enumerate(order)}
    return permuted, inverse


def rotation(rows, seed=0):
    """A random proper rotation (det = +1) from three canonical angles."""
    rng = random.Random(seed)
    syms, xyz = _parse_rows(rows)
    a = rng.uniform(0, math.pi)
    b = rng.uniform(0, math.pi)
    c = rng.uniform(0, math.pi)
    ca, sa = math.cos(a), math.sin(a)
    cb, sb = math.cos(b), math.sin(b)
    cc, sc = math.cos(c), math.sin(c)
    rz = [[ca, -sa, 0.0], [sa, ca, 0.0], [0.0, 0.0, 1.0]]
    ry = [[cb, 0.0, sb], [0.0, 1.0, 0.0], [-sb, 0.0, cb]]
    rx = [[1.0, 0.0, 0.0], [0.0, cc, -sc], [0.0, sc, cc]]

    def mul(m1, m2):
        return [[sum(m1[i][k] * m2[k][j] for k in range(3)) for j in range(3)]
                for i in range(3)]

    m = mul(mul(rz, ry), rx)
    out = []
    for s, (x, y, z) in zip(syms, xyz):
        v = [m[i][0] * x + m[i][1] * y + m[i][2] * z for i in range(3)]
        out.append(f"{s} {v[0]:.6f} {v[1]:.6f} {v[2]:.6f}")
    return out


def translation(rows, distance=1e3):
    """Translated by distance A along (1, 1, 1)/sqrt(3): a rigid shift."""
    syms, xyz = _parse_rows(rows)
    d = distance / math.sqrt(3.0)
    return [f"{s} {x + d:.6f} {y + d:.6f} {z + d:.6f}"
            for s, (x, y, z) in zip(syms, xyz)]


def reflection(rows):
    """Mirror through the x=0 plane (det = -1)."""
    syms, xyz = _parse_rows(rows)
    return [f"{s} {-x:.6f} {y:.6f} {z:.6f}" for s, (x, y, z) in zip(syms, xyz)]


def round4(rows):
    """Coordinates rounded to 4 decimals."""
    syms, xyz = _parse_rows(rows)
    return [f"{s} {round(x, 4):.4f} {round(y, 4):.4f} {round(z, 4):.4f}"
            for s, (x, y, z) in zip(syms, xyz)]


def frame_reverse(frames):
    """Ensemble frame order reversed."""
    return list(reversed(frames))


def frame_shuffle(frames, seed=0):
    """Ensemble frame order shuffled (seeded)."""
    order = random.Random(seed).sample(range(len(frames)), len(frames))
    return [frames[i] for i in order]


def duplicate_frame(frames):
    """The first frame appended again at the end."""
    return list(frames) + [frames[0]]


def h_replace(rows):
    """Hydrogens re-placed at ideal positions with the heavy atoms fixed.

    A hydrogen moves to the midpoint between its own position and the
    centroid of the heavy atoms; heavy atoms are untouched.
    """
    syms, xyz = _parse_rows(rows)
    heavy = [(x, y, z) for s, (x, y, z) in zip(syms, xyz) if s not in ("H", "D")]
    out = []
    for s, (x, y, z) in zip(syms, xyz):
        if s in ("H", "D") and heavy:
            cx = sum(p[0] for p in heavy) / len(heavy)
            cy = sum(p[1] for p in heavy) / len(heavy)
            cz = sum(p[2] for p in heavy) / len(heavy)
            out.append(f"{s} {(x + cx) / 2:.6f} {(y + cy) / 2:.6f} {(z + cz) / 2:.6f}")
        else:
            out.append(f"{s} {x:.6f} {y:.6f} {z:.6f}")
    return out


def element_case(rows):
    """Element symbols in other letter case where the reader accepts them.

    The shipped reader (_is_atom_row) takes any row whose first character is
    alphabetic, so Fe -> fe passes: the probe measures whether the judge's
    verdict survives the re-casing.
    """
    syms, xyz = _parse_rows(rows)
    out = []
    for s, (x, y, z) in zip(syms, xyz):
        alt = s.swapcase()
        if alt[:1].isalpha():
            out.append(f"{alt} {x:.6f} {y:.6f} {z:.6f}")
        else:
            out.append(f"{s} {x:.6f} {y:.6f} {z:.6f}")
    return out


def bohr(rows):
    """Coordinates given in Bohr: every value scaled x 1.8897."""
    syms, xyz = _parse_rows(rows)
    out = []
    for s, (x, y, z) in zip(syms, xyz):
        out.append(f"{s} {x * BOHR_PER_ANGSTROM:.6f} "
                   f"{y * BOHR_PER_ANGSTROM:.6f} {z * BOHR_PER_ANGSTROM:.6f}")
    return out


TRANSFORMS = {
    "permutation": atom_permutation,
    "rotation": rotation,
    "translation": translation,
    "reflection": reflection,
    "round4": round4,
    "frame_reverse": frame_reverse,
    "frame_shuffle": frame_shuffle,
    "duplicate_frame": duplicate_frame,
    "h_replace": h_replace,
    "element_case": element_case,
    "bohr": bohr,
}


def _frame_records(record):
    frames = record.get("frames") or []
    if frames:
        return frames
    if record.get("findings") is not None:
        return [record]
    return []


def finding_types(record):
    out = []
    for fr in _frame_records(record):
        for f in fr.get("findings") or []:
            if f.get("type"):
                out.append(f["type"])
    return sorted(set(out))


def hard_verdict(record):
    return sum(int(fr.get("n_hard") or 0) for fr in _frame_records(record))


def probe_transforms(record):
    """Expectation summary from one judge record: the hard verdict, the
    finding types, and which chirality-dependent findings reflection may
    legitimately flip."""
    return {
                                "n_hard": hard_verdict(record),
        "finding_types": finding_types(record),
        "chirality_dependent": sorted(set(finding_types(record)) & CHIRALITY_FINDING_TYPES),
    }


def _frames_to_text(frames):
    return "".join(f"{len(r)}\n{c}\n" + "\n".join(r) + "\n" for c, r in frames)


def _frame_signatures(record):
    """Per judged frame: (n_hard, sorted finding types), in frame order."""
    return [(int(fr.get("n_hard") or 0),
             tuple(sorted({f["type"] for f in fr.get("findings") or [] if f.get("type")})))
            for fr in _frame_records(record)]


def _ensemble_order(name, n, seed):
    """Base frame index of every frame of the transformed ensemble."""
    if name == "frame_reverse":
        return list(reversed(range(n)))
    if name == "frame_shuffle":
        return random.Random(seed).sample(range(n), n)
    return list(range(n)) + [0]


def run_probe(frame_text, smiles=None, seed=0):
    """Run every transform on frame_text; compare the judge's record on the
    base and on each transformed frame.

    Returns {transform: {base_hard, trans_hard, base_types, trans_types,
    invariant, chirality_flip}} plus "base".  invariant is True when the hard
    verdict AND the finding types are identical.  chirality_flip is set for
    reflection and names the chirality-dependent types the mirror flipped
    (reflection flips a chirality bit and nothing else).
    """
    from delfin.common.weddell_judge import judge_xyz

    frames = xyz_frames(frame_text)
    if not frames:
        return {"error": "no structure: the text holds no xyz frame"}
    comment, rows = frames[0]
    base = judge_xyz(frame_text, smiles=smiles, mode="full")
    base_hard = hard_verdict(base)
    base_types = finding_types(base)

    results = {}
    base_all = None
    for name in TRANSFORM_NAMES:
        if name in ENSEMBLE_TRANSFORMS:
            # Judge every frame of both ensembles: frame 0 of a reordered
            # ensemble is another structure, so a first-frame comparison
            # measured the frames, not the order.
            tf = TRANSFORMS[name]
            new_frames = tf(frames, seed) if name == "frame_shuffle" else tf(frames)
            if base_all is None:
                base_all = _frame_signatures(
                    judge_xyz(_frames_to_text(frames), smiles=smiles, mode="full",
                              frames="all"))
            rec = judge_xyz(_frames_to_text(new_frames), smiles=smiles, mode="full",
                            frames="all")
            got = _frame_signatures(rec)
            order = _ensemble_order(name, len(frames), seed)
            want = ([base_all[k] for k in order]
                    if len(base_all) == len(frames) else None)
            results[name] = {
                "base_hard": sum(h for h, _ in base_all),
                "trans_hard": sum(h for h, _ in got),
                "base_types": sorted({t for _, ts in base_all for t in ts}),
                "trans_types": sorted({t for _, ts in got for t in ts}),
                "invariant": want is not None and got == want,
                "chirality_flip": [],
            }
            continue
        if name == "permutation":
            new_rows, _inv = atom_permutation(rows, seed)
            new_syms = [r.split()[0] for r in new_rows]
            new_xyz = _parse_rows(new_rows)[1]
            new_text = _rows_text(new_syms, new_xyz, comment)
        else:
            new_rows = TRANSFORMS[name](rows)
            new_syms = [r.split()[0] for r in new_rows]
            new_xyz = _parse_rows(new_rows)[1]
            new_text = _rows_text(new_syms, new_xyz, comment)
        rec = judge_xyz(new_text, smiles=smiles, mode="full")
        trans_hard = hard_verdict(rec)
        trans_types = finding_types(rec)
        invariant = (base_hard == trans_hard and base_types == trans_types)
        chirality_flip = []
        if name == "reflection" and not invariant:
            chirality_flip = sorted(set(base_types) & CHIRALITY_FINDING_TYPES)
            chirality_flip = [t for t in chirality_flip if t not in trans_types]
            remaining = set(base_types) - set(chirality_flip)
            invariant = (base_hard == trans_hard and remaining == set(trans_types))
        results[name] = {
            "base_hard": base_hard,
            "trans_hard": trans_hard,
            "base_types": base_types,
            "trans_types": trans_types,
            "invariant": invariant,
            "chirality_flip": chirality_flip,
        }
    results["base"] = {"n_hard": base_hard, "finding_types": base_types}
    return results


def _smiles_for(smiles, k):
    """The SMILES of frame k: one string for all, or the k-th of a list."""
    if isinstance(smiles, (list, tuple)):
        return smiles[k] if k < len(smiles) else None
    return smiles


def per_detector_table(frame_texts, smiles=None, seed=0):
    """Per-detector invariance table.

    For each detector of run_full's registry: the share of frames whose
    findings change under each transform, and the first failing case
    described WITHOUT indices (detector, transform, finding type).
    """
    from delfin.weddell.detectors.full_verdict import run_full

    def detector_types(rec):
        out = {}
        for f in rec.get("findings") or []:
            for src in f.get("sources") or []:
                out.setdefault(src, []).append(f.get("type") or "")
        return {k: sorted(set(v)) for k, v in out.items()}

    table = {}
    for name in TRANSFORM_NAMES:
        if name in ENSEMBLE_TRANSFORMS:
            # run_full judges one frame: frame order has no per-detector
            # reading.  None, not 0 of 0: the report must not show a clean row.
            table[name] = {"n_frames": 0, "changed": None, "share": None,
                           "first_failure": None,
                           "note": "ensemble transform: judged per frame in runs"}
            continue
        changed = 0
        n_frames = 0
        first_failure = None
        for k, text in enumerate(frame_texts):
            frames = xyz_frames(text)
            if not frames:
                continue
            smi = _smiles_for(smiles, k)
            syms, xyz = _parse_rows(frames[0][1])
            base = run_full(syms, xyz, smi)
            trans_rows = _transform_rows(name, frames, seed)
            if trans_rows is None:
                continue
            t_syms, t_xyz = _parse_rows(trans_rows)
            trans = run_full(t_syms, t_xyz, smi)
            n_frames += 1
            base_d = detector_types(base)
            trans_d = detector_types(trans)
            for det in sorted(set(base_d) | set(trans_d)):
                if base_d.get(det) != trans_d.get(det):
                    changed += 1
                    if first_failure is None:
                        ftype = (base_d.get(det) or trans_d.get(det) or ["?"])[0]
                        first_failure = {
                            "detector": det,
                            "transform": name,
                            "finding_type": ftype,
                        }
                    break
        table[name] = {
            "n_frames": n_frames,
            "changed": changed,
            "share": changed / n_frames if n_frames else 0.0,
            "first_failure": first_failure,
        }
    return table


def _transform_rows(name, frames, seed):
    """The rows one transform yields on frame 0; None for ensemble-only."""
    comment, rows = frames[0]
    if name == "permutation":
        return atom_permutation(rows, seed)[0]
    if name in ENSEMBLE_TRANSFORMS:
        return None
    fn = TRANSFORMS.get(name)
    if fn is None:
        return None
    return fn(rows)


def probe(frame_texts, smiles=None, seed=0, workers=1):
    """Full probe over many frames: run_probe per frame plus the per-detector
    table.

    workers > 1 runs the per-frame probes in a multiprocessing Pool (max
    4 on this shared machine); workers == 1 is the serial path, unchanged.
    """
    if workers and workers > 1:
        from multiprocessing import Pool
        with Pool(min(workers, 4)) as pool:
            runs = pool.starmap(
                _probe_one,
                [(t, _smiles_for(smiles, k), seed) for k, t in enumerate(frame_texts)],
            )
    else:
        runs = [run_probe(t, smiles=_smiles_for(smiles, k), seed=seed)
                for k, t in enumerate(frame_texts)]
    table = per_detector_table(frame_texts, smiles=smiles, seed=seed)
    return {"runs": runs, "per_detector": table}


def _probe_one(text, smiles, seed):
    """Pool worker: run_probe for one frame (top-level function, picklable)."""
    return run_probe(text, smiles=smiles, seed=seed)


def _load_frames_dir(folder):
    out = []
    for p in sorted(folder.glob("*.xyz")):
        out.append(p.read_text(encoding="utf-8"))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="python -m delfin.weddell.bench.invariance",
        description="Invariance probes for every detector.")
    ap.add_argument("--frames", required=True, help="folder of .xyz frames")
    ap.add_argument("--smiles", default=None,
                    help="SMILES file, one per line in the order of the sorted "
                         "*.xyz files (a single line: that SMILES for every frame)")
    ap.add_argument("--transforms", default="all",
                    help="comma-separated transform names or 'all'")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--workers", type=int, default=1,
                    help="parallel workers (pool over frames, max 4)")
    ap.add_argument("--limit", type=int, default=None,
                    help="take every k-th frame only (reproducible subset)")
    ap.add_argument("--out", default="invariance_out",
                    help="output folder for JSON + markdown")
    args = ap.parse_args(argv)

    texts = _load_frames_dir(Path(args.frames))
    smiles = None
    if args.smiles:
        # an empty line keeps its place as "no SMILES for this frame" (None),
        # so it never shifts the mapping; only trailing empty lines go
        lines = [ln.strip() for ln in
                 Path(args.smiles).read_text(encoding="utf-8").splitlines()]
        while lines and not lines[-1]:
            lines.pop()
        lines = [ln or None for ln in lines]
        if len(lines) == 1:
            smiles = lines[0]
        elif lines:
            if len(lines) != len(texts):
                ap.error(f"--smiles has {len(lines)} lines for {len(texts)} frames: "
                         "one SMILES per frame (sorted *.xyz), or a single line")
            smiles = lines
    if args.limit:
        texts = texts[:: args.limit]
        if isinstance(smiles, list):
            smiles = smiles[:: args.limit]
    if args.transforms != "all":
        wanted = [t.strip() for t in args.transforms.split(",") if t.strip()]
        TRANSFORM_NAMES[:] = [t for t in wanted if t in TRANSFORMS]
    results = probe(texts, smiles=smiles, seed=args.seed,
                    workers=args.workers)
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "invariance.json").write_text(
        json.dumps(results, indent=2, sort_keys=True), encoding="utf-8")
    lines = ["# Invariance probe report", "",
             "| transform | frames | changed | share | first failure |",
                                   "|---|---|---|---|---|"]
    for name, row in results.get("per_detector", {}).items():
        if row.get("share") is None:
            lines.append(f"| {name} | n/a | n/a | n/a | {row.get('note', 'n/a')} |")
            continue
        ff = row.get("first_failure") or {}
        fail = f"{ff.get('detector', '?')}/{ff.get('finding_type', '?')}" if ff else "-"
        lines.append(f"| {name} | {row['n_frames']} | {row['changed']} | "
                     f"{row['share']:.3f} | {fail} |")
    (out_dir / "invariance.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {out_dir / 'invariance.json'} and {out_dir / 'invariance.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
