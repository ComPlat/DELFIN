#!/usr/bin/env python3
"""dk_shard.py -- sharded, exact run of distinct.py for one tool (24.11.2026).

distinct.py clusters every system on its own (dk_system depends only on the system's archive, eye row and probe
row); one big run with 16-32 workers spends most of its time in a long tail.  Here the system list is split into
shards, each shard gets its own rows/probe subset (rows and probe lines copied unchanged, in file order), every
shard is one UNCHANGED distinct.py process (thr 0.40, DK_NUR_ENDPUNKT=1, DK_MAX_FRAMES=1000), heaviest shard
first (dk_shard_run.py), and the per-system results are merged into the json distinct.py writes itself.

    dk_shard.py kosten L ROWS PROBE DIR [--workers N]     per-system cost inputs -> DIR/kosten.tsv, DIR/common.ids
    dk_shard.py plan   DIR --shards N [--only IDS] [--exclude IDS] [--singletons] [--sub NAME]
                                                        shard plan (heaviest first) + rows/probe subsets
    dk_shard.py merge  DIR OUT.json [--sub A,B] [--require-full | --allow-missing]   shard jsons -> one json
                                                        (arms = the ORIGINAL rows/probe)

The system set is distinct.py's own (eye row with n_frames, probe row, archive file).  Cost estimate per system:
est = a * archive_bytes + b * c^2 * h^2, c = min(clean frames, 1000), h = heavy atoms (DIR/fit.json from the
timing sample).  The estimate only orders the shards; it never touches a result."""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path.home() / "agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte"))
import distinct as DK  # noqa: E402

R = DK.R
CAP = 1000


def _shard_probe_offsets(probe_p):
    """rid -> list of (offset, length) of its lines in file order (distinkt keeps the LAST line of a rid)."""
    off, pos = {}, 0
    with open(probe_p, "rb") as f:
        for ln in f:
            off.setdefault(json.loads(ln)["rid"], []).append((pos, len(ln)))
            pos += len(ln)
    return off


def _shard_cost_job(a):
    rid, arch, small, probe_p, o = a
    p = R / f"archive_{arch}" / f"{rid}.xyz"
    with open(probe_p, "rb") as f:
        f.seek(o[0])
        prow = json.loads(f.read(o[1]))
    fr = DK.dk_read_frames(p)
    first, eye_idx = {}, []
    for _l, _e, _X, blk in fr:
        if blk not in first:
            first[blk] = len(first)
        eye_idx.append(first[blk])
    fl = DK.dk_flags(small, prow, len(fr), eye_idx)
    nc = sum(1 for f in fl if f[2])
    h = sum(1 for e in fr[0][1] if e != "H") if fr else 0
    return rid, len(fr), nc, h, p.stat().st_size


def shard_kosten(L, rows_p, probe_p, d, workers):
    d = Path(d)
    d.mkdir(parents=True, exist_ok=True)
    rows = {r["refcode"]: r for r in json.load(open(rows_p)) if isinstance(r, dict) and "n_frames" in r}
    off = _shard_probe_offsets(probe_p)
    common = sorted(r for r in set(rows) & set(off) if (R / f"archive_{L}" / f"{r}.xyz").exists())
    keep = ("fv_frame_types", "n_hard_frames", "n_frames")
    jobs = [(r, L, {k: rows[r][k] for k in keep if k in rows[r]}, probe_p, off[r][-1]) for r in common]
    del rows
    out = {}
    with Pool(workers) as pl:
        for rid, nf, nc, h, sz in pl.imap_unordered(_shard_cost_job, jobs, chunksize=4):
            out[rid] = (nf, nc, h, sz)
    with open(d / "kosten.tsv", "w") as f:
        f.write("rid\tn_frames\tn_clean\theavy\tbytes\n")
        for r in common:
            f.write(r + "\t" + "\t".join(str(x) for x in out[r]) + "\n")
    (d / "common.ids").write_text("".join(r + "\n" for r in common))
    json.dump({"label": L, "rows": str(rows_p), "probe": str(probe_p), "n": len(common)}, open(d / "meta.json", "w"))
    print(f"{L}: {len(common)} systems")


def shard_feats(k):
    """cost features: 1, archive MB, c/1e3, c^2/1e6, c^2*h^2/1e9 (c = min(clean frames, cap), h = heavy atoms)."""
    c = min(k["nc"], CAP)
    return [1.0, k["bytes"] / 1e6, c / 1e3, c * c / 1e6, c * c * k["h"] ** 2 / 1e9]


def shard_read_kosten(d):
    """per system: frames, clean frames, heavy atoms, archive bytes, estimated seconds (DIR/fit.json coef from the
    timing sample; before the fit a rough prior 0.1 s/MB + 1e-9 s * c^2 h^2)."""
    d = Path(d)
    coef = json.load(open(d / "fit.json"))["coef"] if (d / "fit.json").exists() else [0.0, 0.1, 0.0, 3000.0, 0.0]
    K = {}
    for ln in open(d / "kosten.tsv").read().splitlines()[1:]:
        rid, nf, nc, h, sz = ln.split("\t")
        k = {"nf": int(nf), "nc": int(nc), "h": int(h), "bytes": int(sz)}
        k["est"] = max(0.5, sum(x * y for x, y in zip(coef, shard_feats(k))))
        K[rid] = k
    return K


def shard_plan(d, nshards, only=None, singletons=False, sub="shards"):
    """greedy: systems heaviest first; a system whose estimate reaches the target shard size is a shard of its own,
    the others fill shards up to the target.  Writes DIR/SUB/sNNNNN.{ids,rows.json,probe.jsonl} + DIR/SUB/plan.tsv."""
    d = Path(d)
    meta = json.load(open(d / "meta.json"))
    K = shard_read_kosten(d)
    ids = sorted(K) if only is None else sorted(r for r in K if r in only)
    tot = sum(K[r]["est"] for r in ids)
    target = tot / max(1, nshards)
    order = sorted(ids, key=lambda r: (-K[r]["est"], r))
    shards, cur, cs = [], [], 0.0
    for r in order:
        if singletons or K[r]["est"] >= target:
            shards.append(([r], K[r]["est"]))
            continue
        cur.append(r)
        cs += K[r]["est"]
        if cs >= target:
            shards.append((cur, cs))
            cur, cs = [], 0.0
    if cur:
        shards.append((cur, cs))
    shards.sort(key=lambda s: -s[1])
    sd = d / sub
    sd.mkdir(exist_ok=True)
    where = {r: i for i, (rs, _c) in enumerate(shards) for r in rs}
    # rows: every eye row of the shard's systems, file order (as subset.py; distinkt keeps the last per refcode)
    buck = [[] for _ in shards]
    for r in json.load(open(meta["rows"])):
        if isinstance(r, dict) and r.get("refcode") in where:
            buck[where[r["refcode"]]].append(r)
    for i, b in enumerate(buck):
        json.dump(b, open(sd / f"s{i:05d}.rows.json", "w"))
    del buck
    fh = [open(sd / f"s{i:05d}.probe.jsonl", "wb") for i in range(len(shards))]
    with open(meta["probe"], "rb") as f:
        for ln in f:
            i = where.get(json.loads(ln)["rid"])
            if i is not None:
                fh[i].write(ln)
    for h in fh:
        h.close()
    with open(sd / "plan.tsv", "w") as f:
        f.write("shard\tn_sys\test_s\tids\n")
        for i, (rs, c) in enumerate(shards):
            f.write(f"s{i:05d}\t{len(rs)}\t{c:.1f}\t{','.join(sorted(rs))}\n")
    print(f"{len(shards)} shards over {len(ids)} systems, estimate total {tot:.0f} s, target {target:.0f} s, "
          f"largest {shards[0][1]:.0f} s")


def shard_merge(d, out, sub="shards", require_full=False, allow_missing=False):
    """sub may name several plans (comma list, e.g. shards,verify): their system sets must be disjoint."""
    d = Path(d)
    meta = json.load(open(d / "meta.json"))
    plan_rows = [(s, ln.split("\t")) for s in sub.split(",")
                 for ln in open(d / s / "plan.tsv").read().splitlines()[1:]]
    if allow_missing:          # record of a stopped plan: only the shards that finished (never with require_full)
        assert not require_full
        n0 = len(plan_rows)
        plan_rows = [(s, p) for s, p in plan_rows if (d / s / f"{p[0]}.json").exists()]
        print(f"--allow-missing: {len(plan_rows)} of {n0} shards finished")
    want = sorted(r for _s, p in plan_rows for r in p[3].split(","))
    res, thr = {}, None
    for s, p in plan_rows:
        j = json.load(open(d / s / f"{p[0]}.json"))
        assert sorted(j["systems"]) == sorted(p[3].split(",")), p[0]
        thr = j["thr"] if thr is None else thr
        assert j["thr"] == thr
        for rid, v in j["res"]["fair"].items():
            assert rid not in res, rid
            res[rid] = v
    assert sorted(res) == want
    full = (d / "common.ids").read_text().split()
    if want != full:
        print(f"NOTE: merged {len(want)} of {len(full)} systems (partial plan)")
        if require_full:
            sys.exit("REFUSED: --require-full and the plans do not cover the system set")
    json.dump({"thr": thr, "arms": {"fair": f"{meta['label']},{meta['rows']},{meta['probe']}"}, "systems": want,
               "res": {"fair": {r: res[r] for r in want}}}, open(out, "w"))
    print(f"merged {len(want)} systems -> {out}")


def main(a):
    sub = a[a.index("--sub") + 1] if "--sub" in a else "shards"
    if a[1] == "kosten":
        shard_kosten(a[2], a[3], a[4], a[5], int(a[a.index("--workers") + 1]) if "--workers" in a else 16)
    elif a[1] == "plan":
        only = set(open(a[a.index("--only") + 1]).read().split()) if "--only" in a else None
        if "--exclude" in a:
            ex = set(open(a[a.index("--exclude") + 1]).read().split())
            only = (set(shard_read_kosten(a[2])) if only is None else only) - ex
        shard_plan(a[2], int(a[a.index("--shards") + 1]), only, "--singletons" in a, sub)
    elif a[1] == "merge":
        shard_merge(a[2], a[3], sub, "--require-full" in a, "--allow-missing" in a)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv)
