#!/usr/bin/env python3
"""dk_shard_run.py -- run the shards of dk_shard.py plans, heaviest first, one UNCHANGED distinkt.py process per shard
(24.11.2026).

    dk_shard_run.py --slots N [--loadmax 285] [--memmin-gb 300] [--merge-to OUT.json [--merge-subs A,B]] ... DIR:SUB ...

--merge-subs: the plans of that DIR to merge (default SUB), e.g. shards,verify to reuse the verification shards;
the merge refuses (--require-full) unless they cover the whole system set.
--slots-file F: when F exists, its first number replaces --slots (re-read every 5 s; lowering it lets running
shards finish, it never kills one).

All plans share one queue ordered by the shard estimate (heaviest first), at most N shards at once (each shard =
distinkt.py --workers 1, i.e. one busy core).  A new shard starts only while the 1-min load is below --loadmax and
MemAvailable is above --memmin-gb.  Finished shards are skipped on a restart (SUB/sNNNNN.json).  Per shard:
SUB/sNNNNN.log, a line in SUB/times.tsv.  When every shard of a plan is done and --merge-to is given for it (same
position as the plan), dk_shard.py merge writes OUT.json.tmp and moves it onto OUT.json (replacing a placeholder).
Settings exactly as fair_extern.sh: thr 0.40, DK_NUR_ENDPUNKT=1, DK_MAX_FRAMES=1000, nice 15, ionice idle."""
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

H = Path(__file__).resolve().parent
PY = str(Path.home() / "micromamba/envs/delfin/bin/python")
DKPY = str(Path.home() / "agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte/distinkt.py")
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", DK_NUR_ENDPUNKT="1", DK_MAX_FRAMES="1000")


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def log(msg):
    print(f"[{now()}] {msg}", flush=True)


def mem_avail_gb():
    for ln in open("/proc/meminfo"):
        if ln.startswith("MemAvailable:"):
            return int(ln.split()[1]) / 1048576
    return 0.0


def main(a):
    slots = int(a[a.index("--slots") + 1])
    slots_file = a[a.index("--slots-file") + 1] if "--slots-file" in a else None
    loadmax = float(a[a.index("--loadmax") + 1]) if "--loadmax" in a else 285.0
    memmin = float(a[a.index("--memmin-gb") + 1]) if "--memmin-gb" in a else 300.0
    merge_to = [a[i + 1] for i, x in enumerate(a) if x == "--merge-to"]
    merge_subs = [a[i + 1] for i, x in enumerate(a) if x == "--merge-subs"]
    skip = {i + 1 for i, x in enumerate(a) if x in ("--slots", "--loadmax", "--memmin-gb", "--merge-to", "--merge-subs",
                                                   "--slots-file")}
    plans = [x for i, x in enumerate(a[1:], 1) if ":" in x and not x.startswith("--") and i not in skip]
    queue, todo = [], {}
    for pi, spec in enumerate(plans):
        d, sub = spec.split(":")
        d = Path(d)
        label = json.load(open(d / "meta.json"))["label"]
        rows = [ln.split("\t") for ln in open(d / sub / "plan.tsv").read().splitlines()[1:]]
        todo[pi] = set()
        for r in rows:
            if (d / sub / f"{r[0]}.json").exists():
                continue
            todo[pi].add(r[0])
            queue.append((-float(r[2]), pi, d, sub, r[0], label, int(r[1])))
    queue.sort(key=lambda q: (q[0], q[1], q[4]))
    log(f"{len(queue)} shards to run over {len(plans)} plans, slots {slots}, loadmax {loadmax}, memmin {memmin} GB")
    run = {}
    merged = set()
    last = 0.0
    while queue or run:
        for p, (q, t0, fh) in list(run.items()):
            rc = p.poll()
            if rc is None:
                continue
            fh.close()
            _neg, pi, d, sub, sh, label, n = q
            dt = time.time() - t0
            tmp, fin = d / sub / f"{sh}.json.tmp", d / sub / f"{sh}.json"
            if rc == 0 and tmp.exists() and tmp.stat().st_size > 0:
                tmp.rename(fin)
                todo[pi].discard(sh)
                with open(d / sub / "times.tsv", "a") as f:
                    f.write(f"{sh}\t{n}\t{-_neg:.1f}\t{dt:.1f}\t{now()}\n")
            else:
                log(f"FAILED {d.name}/{sub}/{sh} rc={rc} (see {sh}.log); not retried")
            del run[p]
        for pi, spec in enumerate(plans):
            if pi in merged or todo[pi] or any(q[1] == pi for q in queue) or any(v[0][1] == pi for v in run.values()):
                continue
            merged.add(pi)
            d, sub = spec.split(":")
            if pi < len(merge_to):
                out = merge_to[pi]
                ms = merge_subs[pi] if pi < len(merge_subs) else sub
                rc = subprocess.call([PY, str(H / "dk_shard.py"), "merge", d, out + ".tmp", "--sub", ms, "--require-full"])
                if rc == 0:
                    os.replace(out + ".tmp", out)
                    log(f"plan {spec}: all shards done, merged -> {out}")
                else:
                    log(f"plan {spec}: MERGE FAILED rc={rc}; {out} left as it was")
            else:
                log(f"plan {spec}: all shards done")
        if slots_file and os.path.exists(slots_file):
            try:
                slots = int(open(slots_file).read().split()[0])
            except (ValueError, IndexError):
                pass
        while queue and len(run) < slots and os.getloadavg()[0] < loadmax and mem_avail_gb() > memmin:
            q = queue.pop(0)
            _neg, pi, d, sub, sh, label, n = q
            sd = d / sub
            cmd = ["nice", "-n", "15", "ionice", "-c3", PY, DKPY, "--thr", "0.40", "--workers", "1",
                   "--json", str(sd / f"{sh}.json.tmp"),
                   f"fair={label},{sd / (sh + '.rows.json')},{sd / (sh + '.probe.jsonl')}"]
            fh = open(sd / f"{sh}.log", "w")
            run[subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, env=ENV)] = (q, time.time(), fh)
        if time.time() - last >= 600:
            last = time.time()
            log("status: " + "; ".join(f"{Path(s.split(':')[0]).name}: {len(todo[i])} shards open" for i, s in
                                       enumerate(plans)) + f"; running {len(run)}, queued {len(queue)}, "
                f"load {os.getloadavg()[0]:.0f}, MemAvailable {mem_avail_gb():.0f} GB")
        time.sleep(5)
    log("all plans finished" + ("" if not any(todo.values()) else
                                f"; FAILED shards left: {sorted(s for v in todo.values() for s in v)}"))


if __name__ == "__main__":
    main(sys.argv)
