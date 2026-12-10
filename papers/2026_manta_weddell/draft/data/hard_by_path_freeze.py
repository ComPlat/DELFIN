"""Hard frames by build path in the frozen full build.

Per entry: the archive gives each frame's build path (harness probe 1: polyhedron label of the
constructor, MANTA2/harness/builder_per_frame_classification), the WEDDELL reading gives each frame's
hard finding types in frame order (row field fv_frame_types; a non-empty list = hard frame, None =
battery failed on that frame).  An entry is used only if the reading's frame count equals the
archive's and its count of non-empty entries equals n_hard_frames; all others are counted and
reported as not aligned.
Frames of the force-field path in an entry that also has constructor frames are the appended
legacy frames (union since the ninth landing).
Usage: python hard_by_path_freeze.py ROWS.json ARCHIVE_DIR OUT.json [WORKERS]
"""
import json
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.expanduser("~/agent_workspace/MANTA2/harness"))
from builder_per_frame_classification import _KOPF, _POLY  # noqa: E402


def paths(path, distinct=True):
    """Per-frame flag: True = constructor frame (probe 1).

    distinct=True keeps only the first occurrence of each exact coordinate block, in archive order:
    the WEDDELL reading of the canonical archive reads distinct frames (checked on TMC007625, 108
    frames, 75 distinct = 75 read), so its per-frame list aligns with this order."""
    out = []
    seen = set()
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            while True:
                h = fh.readline()
                if not h:
                    break
                h = h.strip()
                if not h:
                    continue
                try:
                    n = int(h)
                except ValueError:
                    break
                kopf = fh.readline().strip()
                m = _KOPF.match(kopf)
                lab = m.group(3).strip() if m else kopf
                block = tuple(fh.readline().rstrip("\n") for _ in range(n))
                if distinct:
                    if block in seen:
                        continue
                    seen.add(block)
                out.append(bool(_POLY.match(lab)))
    except OSError:
        return None
    return out


def job(args):
    ref, ft, nh, adir = args
    p = paths(os.path.join(adir, ref + ".xyz"))
    if p is None:
        return ("no_archive", None)
    if ft is None:  # no hard frame at all (field is None when every frame is clean)
        ft = [[] for _ in p]
    if len(ft) != len(p):
        return ("len_mismatch", None)
    hard = [bool(t) for t in ft]
    if nh is not None and sum(hard) != nh:
        return ("hard_mismatch", None)
    battery_failed = sum(1 for t in ft if t is None)
    both = any(p) and not all(p)
    c = {"frames": len(p), "hard": sum(hard), "battery_failed": battery_failed,
         "ff_frames": sum(p), "ff_hard": sum(1 for a, h in zip(p, hard) if a and h),
         "lg_frames": sum(1 for a in p if not a), "lg_hard": sum(1 for a, h in zip(p, hard) if (not a) and h),
         "both": both}
    return ("ok", c)


def main():
    rows_f, adir, dst = sys.argv[1], sys.argv[2], sys.argv[3]
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 16
    rows = json.load(open(rows_f))
    tasks = []
    unread = 0
    for r in rows:
        if r.get("n_frames") is None:
            unread += 1
            continue
        tasks.append((r["refcode"], r.get("fv_frame_types"), r.get("n_hard_frames"), adir))
    del rows
    st = {"no_archive": 0, "len_mismatch": 0, "hard_mismatch": 0, "ok": 0}
    T = {k: 0 for k in ("frames", "hard", "battery_failed", "ff_frames", "ff_hard", "lg_frames", "lg_hard")}
    A = {k: 0 for k in ("entries", "ff_frames", "ff_hard", "lg_frames", "lg_hard")}  # entries with both paths
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for s, c in ex.map(job, tasks, chunksize=200):
            st[s] += 1
            if c is None:
                continue
            for k in T:
                T[k] += c[k]
            if c["both"]:
                A["entries"] += 1
                for k in ("ff_frames", "ff_hard", "lg_frames", "lg_hard"):
                    A[k] += c[k]
    out = {
        "rows": rows_f, "archive": adir,
        "n_rows_unread": unread, "status": st,
        "all": T, "entries_both_paths": A,
        "hard_share_from_appended_legacy_pct": 100.0 * A["lg_hard"] / T["hard"] if T["hard"] else None,
        "hard_frame_pct_constructor_frames": 100.0 * T["ff_hard"] / T["ff_frames"] if T["ff_frames"] else None,
        "hard_frame_pct_legacy_frames": 100.0 * T["lg_hard"] / T["lg_frames"] if T["lg_frames"] else None,
        "hard_frame_pct_appended_legacy": 100.0 * A["lg_hard"] / A["lg_frames"] if A["lg_frames"] else None,
        "hard_frame_pct_constructor_in_both": 100.0 * A["ff_hard"] / A["ff_frames"] if A["ff_frames"] else None,
        "hard_frame_pct_all": 100.0 * T["hard"] / T["frames"] if T["frames"] else None,
    }
    with open(dst, "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
