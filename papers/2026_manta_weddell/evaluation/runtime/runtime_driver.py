"""runtime_driver.py -- ONE tool block of the runtime measurement: every system of the id list through ONE tool,
SLOTS systems at a time, each system its own process exactly as in the tool's paper run.

    python runtime_driver.py --tool T --rep R --ids FILE --inputs DIR --envs DIR --pkg DIR --run DIR
                        --status FILE [--noop N] [--slots 48] [--pin 1] [--timeout 21600] [--seed S]
                        [--code DIR --table-ml F --table-real F]   (MANTA)

Measured per system, the same way for every tool (the driver itself never imports a tool):
  wall_s      monotonic clock from fork/exec of the tool's interpreter to its exit (interpreter start and every
              import included, as in every paper run's process wall time)
  user_s/sys_s/cpu_s   os.wait4 rusage of the tool process (includes its waited-for children, e.g. MeCoBi's xtb)
  maxrss_kb   ru_maxrss of that rusage
  rc, status (ok / empty / fail / timeout), tool_status (the tool's own word), n_frames (frames of the
  written xyz, counted here identically for all tools), n_frames_tool (what the tool reported), xyz_sha256,
  load1 at start, slot, cpu (logical CPU the slot is pinned to), host.
Timeout (16.11.2026: each tool as in its paper run, Nachtrag 5): at TIMEOUT s the whole process group gets
  - rxembed / Molassembler / MeCoBi (v3 wrappers): SIGTERM, SIGKILL 30 s later (= GNU timeout -k 30 of rx_wrap_v3b.sh,
    mecobi_wrap_v3b.sh and the cluster drivers rx_v3_driver.py / mas_v3_driver.py); the wrapper writes its finished
    geometries; the same TIMEOUT is handed to the wrapper (RX_WALL_S / MAS_WALL_S / MC_WALL_S), which shares it between
    the geometries (one child process per geometry, the tool's default geometry first, equal share of the time left)
  - MANTA, Architector, molSimplify, MACE: SIGKILL (as manta_shard.py / cluster_bench); no file.
  status timeout, wall/cpu kept.
Order: sorted ids shuffled with random.Random(seed + rep) -- one permutation per rep, the same for all tools.
Pinning (--pin 1): slot k runs on ONE logical CPU of its own physical core (one per core, sockets interleaved);
children inherit it, so a tool can never use more than one core even if it starts threads.
Output: one JSON line per system appended to --status (Lustre; resumable: systems already there are skipped),
xyz + logs under --run (node-local); the caller tars --run once at the end of the block.
--noop N: instead of the block, run the tool's import-only script N times one after another on slot 0
(tools/noop/<tool>_noop.py: the module imports of the tool's one-system script), lines with "kind": "noop".
"""
import argparse
import hashlib
import json
import os
import queue
import random
import shutil
import signal
import socket
import subprocess
import sys
import threading
import time

ENV_OF = {"manta": "manta_env", "architector": "bench_env", "molsimplify": "bench_env", "mace": "mace_env",
          "molassembler": "molassembler_env", "rxembed": "rxembed_env", "mecobi_xtb": "mecobi_env",
          "mecobi_norelax": "mecobi_env"}
THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
               "TMC062651_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "OPENMM_CPU_THREADS")
DROP_KEYS = ("PYTHONPATH", "PYTHONHOME", "PYTHONSTARTUP", "PYTHONHASHSEED", "LD_LIBRARY_PATH",
             "PYTHONPYCACHEPREFIX", "VIRTUAL_ENV", "CONDA_PREFIX")
DROP_PREFIX = ("DELFIN_", "WEDDELL_", "LOOP_", "EYE_", "MECOBI_", "ARCH_", "BENCH_", "MC_", "RX_", "MAS_")
V3_TOOLS = ("rxembed", "molassembler", "mecobi_xtb", "mecobi_norelax")   # paper wrappers with per-geometry time shares
TERM_GRACE_S = 30.0       # SIGTERM -> SIGKILL for V3_TOOLS (timeout -k 30 of their paper runs)


def lz_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def lz_count_frames(path):
    n = 0
    try:
        with open(path) as fh:
            while True:
                ln = fh.readline()
                if not ln:
                    break
                ln = ln.strip()
                if not ln:
                    continue
                k = int(ln.split()[0])
                fh.readline()
                for _ in range(k):
                    fh.readline()
                n += 1
    except FileNotFoundError:
        return 0
    except (ValueError, OSError):
        return -1
    return n


def lz_slot_cpus(n_slots, pin):
    """one logical CPU per physical core, sockets interleaved, within the CPUs this job may use."""
    allowed = sorted(os.sched_getaffinity(0))
    if not pin:
        return [None] * n_slots, {"pin": False, "allowed_cpus": len(allowed)}
    cores = {}
    for c in allowed:
        base = f"/sys/devices/system/cpu/cpu{c}/topology"
        try:
            key = (int(open(f"{base}/physical_package_id").read()), int(open(f"{base}/core_id").read()))
        except OSError:
            key = (0, c)
        cores.setdefault(key, []).append(c)
    by_pkg = {}
    for (pkg, core), cl in sorted(cores.items()):
        by_pkg.setdefault(pkg, []).append(min(cl))
    order, i = [], 0
    pk = sorted(by_pkg)
    while any(by_pkg[p] for p in pk):
        p = pk[i % len(pk)]
        if by_pkg[p]:
            order.append(by_pkg[p].pop(0))
        i += 1
    if len(order) < n_slots:
        sys.exit(f"FATAL: {n_slots} slots wanted, only {len(order)} physical cores available")
    return order[:n_slots], {"pin": True, "allowed_cpus": len(allowed), "physical_cores": len(cores),
                             "packages": len(pk), "slot_cpus": order[:n_slots]}


def lz_base_env(tool, a):
    env = {k: v for k, v in os.environ.items() if k not in DROP_KEYS and not k.startswith(DROP_PREFIX)}
    for v in THREAD_VARS:
        env[v] = "1"
    env["PYTHONNOUSERSITE"] = "1"
    envdir = os.path.join(a.envs, ENV_OF[tool])
    if tool in ("architector", "molsimplify", "mace"):
        env["PYTHONHASHSEED"] = "0"              # delfin.cluster_bench cbatch_tool_child_env
    if tool in ("manta", "mecobi_xtb", "mecobi_norelax"):
        py = lz_python(tool, a)                  # job_env.sh / mecobi_wrap.sh put the env's bin first
        env["PATH"] = os.path.dirname(py) + ":" + env.get("PATH", "")
    if tool == "manta":
        env["LOOP_THREADS_PER_BUILD"] = str(a.manta_threads)
        env["OPENBLAS_CORETYPE"] = "SkylakeX"
        for k, f in (("DELFIN_FFFREE_ML_TARGETS_BV_TABLE", a.table_ml), ("DELFIN_FRAME_REALISM_TABLE", a.table_real)):
            if not os.path.isfile(f):
                sys.exit(f"FATAL: {k}={f} is not a file (MANTA would fall back silently)")
            env[k] = f
        if a.manta_ld_library_path:          # server smoke only: el9 libm of the server build interpreter
            env["LD_LIBRARY_PATH"] = a.manta_ld_library_path
        if a.manta_userbase:                 # server smoke only: the server build interpreter keeps numpy etc.
            env.pop("PYTHONNOUSERSITE", None)  # in its user site (~/.local); HOME stays the job's own
            env["PYTHONUSERBASE"] = a.manta_userbase
    if tool in ("mecobi_xtb", "mecobi_norelax"):
        env["MECOBI_XTB_THREADS"] = "1"
        env["MECOBI_RELAX"] = "1" if tool == "mecobi_xtb" else "0"
        env["MC_WALL_S"] = "%g" % a.timeout        # mecobi_wrap_v3b.sh: MC_WALL_S = TO
    if tool == "rxembed":                          # rx_v3_driver.py: RX_WALL_S + node-local TMPDIR for the children
        env["RX_WALL_S"] = "%g" % a.timeout
        env["TMPDIR"] = os.path.join(a.run, "tmp_children")
        os.makedirs(env["TMPDIR"], exist_ok=True)
    if tool == "molassembler":                     # mas_v3_driver.py
        env["MAS_WALL_S"] = "%g" % a.timeout
    return env


def lz_python(tool, a):
    over = getattr(a, "py_" + ENV_OF[tool], "")
    return over or os.path.join(a.envs, ENV_OF[tool], "bin", "python")


def lz_load_inputs(tool, a):
    d = {}
    if tool == "manta":
        for ln in open(os.path.join(a.inputs, a.in_manta)):
            rid, _, smi = ln.rstrip("\n").partition("|")
            d[rid] = smi
    elif tool == "rxembed":       # rx_input_v3.py: rid, source, geometry_note, geometry list, SMILES
        for ln in open(os.path.join(a.inputs, a.in_rxembed)):
            if ln.strip():
                p = ln.rstrip("\n").split("\t")
                if len(p) != 5:
                    sys.exit(f"FATAL: rxembed input needs 5 columns (v3 form): {p[0]}")
                d[p[0]] = p[1:]
    elif tool == "molassembler":
        for ln in open(os.path.join(a.inputs, a.in_molassembler)):
            rid, _, smi = ln.rstrip("\n").partition("\t")
            d[rid] = smi
    elif tool.startswith("mecobi"):
        for ln in open(os.path.join(a.inputs, a.in_mecobi)):
            if ln.strip():
                d[json.loads(ln)["rid"]] = ln.strip()
    else:
        d = None          # specs file, looked up by the worker
    return d


def lz_command(tool, rid, payload, a, run):
    """argv, cwd, out_xyz, meta_json -- the per-system call of the tool's paper run."""
    W = os.path.join(a.pkg, "tools", "workers")
    py = lz_python(tool, a)
    arc = os.path.join(run, "archive")
    work = os.path.join(run, "work", rid)
    os.makedirs(arc, exist_ok=True)
    os.makedirs(os.path.dirname(work), exist_ok=True)
    xyz = os.path.join(arc, rid + ".xyz")
    meta = None
    cwd = os.path.join(run, "work")
    if tool == "manta":   # tools/manta_shard.py mshard_build_one
        argv = [py, os.path.join(W, "manta_child.py"), a.code, rid, payload, arc, a.manta_config, "", "", "0"]
    elif tool in ("architector", "molsimplify"):   # delfin.cluster_bench cbatch_tool_one
        argv = [py, os.path.join(W, "bench_worker.py"), tool, rid, os.path.join(a.inputs, a.in_specs), arc, work,
                "--mode", "full"]
        meta = os.path.join(arc, "_meta", rid + ".json")
    elif tool == "mace":
        argv = [py, os.path.join(W, "mace_worker.py"), rid, os.path.join(a.inputs, a.in_specs), arc, work,
                "--geoms", "paper"]
        meta = os.path.join(arc, "_meta", rid + ".json")
    elif tool == "rxembed":       # rx_v3_driver.py / rx_wrap_v3b.sh: RID SOURCE GEOMS GEOM_NOTE SMILES OUT
        src, note, geoms, smi = payload
        # LZ_RX_WORKER=rx_one_v3b_t1.py (27.11.2026): the same worker with rxembed's RDKit sampling on one thread
        # (its default threads=0 starts one thread per hardware thread of the machine on the one pinned CPU)
        rxw = os.environ.get("LZ_RX_WORKER", "rx_one_v3b.py")
        if rxw not in ("rx_one_v3b.py", "rx_one_v3b_t1.py"):
            raise SystemExit(f"LZ_RX_WORKER {rxw!r} unknown")
        argv = [py, "-I", os.path.join(W, rxw), rid, src, geoms, note, smi, xyz]
    elif tool == "molassembler":  # mas_v3_driver.py: RID SMILES OUT SHAPES (config MA_SHAPES="all")
        argv = [py, "-I", os.path.join(W, "mas_one_v3.py"), rid, payload, xyz, "all"]
    else:                         # mecobi_wrap_v3b.sh: own tmp dir as cwd and MC_TMP
        ind = os.path.join(run, "in")
        os.makedirs(ind, exist_ok=True)
        jf = os.path.join(ind, rid + ".json")
        with open(jf, "w") as fh:
            fh.write(payload + "\n")
        os.makedirs(work, exist_ok=True)
        cwd = work
        argv = [py, os.path.join(W, "mc_one_v3b.py"), jf, xyz]
    return argv, cwd, xyz, meta


def lz_run_one(argv, cwd, env, cpu, timeout, logbase, grace=0.0):
    def lz_pre():
        if cpu is not None:
            os.sched_setaffinity(0, {cpu})
    killed = {"v": False}
    fo = open(logbase + ".out", "w")
    fe = open(logbase + ".err", "w")
    t0 = time.monotonic()
    p = subprocess.Popen(argv, cwd=cwd, env=env, stdout=fo, stderr=fe, stdin=subprocess.DEVNULL,
                         start_new_session=True, preexec_fn=lz_pre)
    tms = []

    def lz_kill():
        try:
            os.killpg(p.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass

    def lz_on_limit():
        killed["v"] = True
        if grace > 0:         # timeout -k GRACE: TERM to the group, KILL GRACE s later
            try:
                os.killpg(p.pid, signal.SIGTERM)
            except ProcessLookupError:
                return
            t2 = threading.Timer(grace, lz_kill)
            tms.append(t2)
            t2.start()
        else:
            lz_kill()
    tm = threading.Timer(timeout, lz_on_limit)
    tm.start()
    _, status, ru = os.wait4(p.pid, 0)
    wall = time.monotonic() - t0
    tm.cancel()
    for t2 in tms:
        t2.cancel()
    p.returncode = os.waitstatus_to_exitcode(status)
    if killed["v"]:
        try:
            os.killpg(p.pid, signal.SIGKILL)   # stragglers of the group
        except ProcessLookupError:
            pass
    fo.close()
    fe.close()
    return dict(wall_s=round(wall, 3), user_s=round(ru.ru_utime, 3), sys_s=round(ru.ru_stime, 3),
                cpu_s=round(ru.ru_utime + ru.ru_stime, 3), maxrss_kb=int(ru.ru_maxrss),
                rc=p.returncode, killed=killed["v"])


def lz_tool_json(outfile, meta):
    if meta and os.path.exists(meta):
        try:
            return json.load(open(meta))
        except ValueError:
            return {}
    last = None
    try:
        for ln in open(outfile, errors="replace"):
            if ln.startswith("{"):
                last = ln
    except OSError:
        pass
    if last:
        try:
            return json.loads(last)
        except ValueError:
            return {}
    return {}


def lz_main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tool", required=True, choices=sorted(ENV_OF))
    ap.add_argument("--rep", type=int, required=True)
    ap.add_argument("--ids", required=True)
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--envs", required=True)
    ap.add_argument("--pkg", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--status", required=True)
    ap.add_argument("--noop", type=int, default=0)
    ap.add_argument("--slots", type=int, default=48)
    ap.add_argument("--pin", type=int, default=1)
    ap.add_argument("--timeout", type=float, default=21600)
    ap.add_argument("--seed", type=int, default=20261115)
    ap.add_argument("--max-n", type=int, default=0, help="smoke: only the first N ids of the order")
    ap.add_argument("--only", default="", help="smoke: comma list of ids (overrides the order)")
    ap.add_argument("--in-manta", default="manta/pool144.txt")
    ap.add_argument("--in-specs", default="bench/specs_calib.jsonl")
    ap.add_argument("--in-rxembed", default="rxembed/input_v3.tsv")
    ap.add_argument("--in-molassembler", default="molassembler/input_v3.tsv")
    ap.add_argument("--in-mecobi", default="mecobi/input.jsonl")
    ap.add_argument("--code", default="")
    ap.add_argument("--manta-config", default="champion")
    ap.add_argument("--manta-threads", type=int, default=1)
    ap.add_argument("--table-ml", default="")
    ap.add_argument("--table-real", default="")
    ap.add_argument("--manta-ld-library-path", default="")
    ap.add_argument("--manta-userbase", default="")
    for e in sorted(set(ENV_OF.values())):          # server smoke: reference interpreters instead of unpacked envs
        ap.add_argument("--py-" + e.replace("_", "-"), dest="py_" + e, default="")
    a = ap.parse_args()
    for k in ("ids", "inputs", "envs", "pkg", "run", "status", "code", "table_ml", "table_real"):
        if getattr(a, k):                        # children run in their own cwd: every path absolute
            setattr(a, k, os.path.abspath(getattr(a, k)))
    for e in set(ENV_OF.values()):
        if getattr(a, "py_" + e):
            setattr(a, "py_" + e, os.path.abspath(getattr(a, "py_" + e)))

    tool, host = a.tool, socket.gethostname().split(".")[0]
    os.makedirs(os.path.join(a.run, "logs"), exist_ok=True)
    env = lz_base_env(tool, a)
    cpus, cpuinfo = lz_slot_cpus(a.slots, a.pin)
    lock = threading.Lock()
    job = os.environ.get("SLURM_JOB_ID", "")

    def lz_emit(rec):
        line = json.dumps(rec, sort_keys=True)
        with lock:
            with open(a.status, "a") as fh:
                fh.write(line + "\n")
            with open(os.path.join(a.run, "status_local.jsonl"), "a") as fh:
                fh.write(line + "\n")

    common = {"tool": tool, "rep": a.rep, "host": host, "job": job, "timeout_s": a.timeout,
              "env_name": ENV_OF[tool], "python": lz_python(tool, a)}

    if a.noop:
        argv = [lz_python(tool, a), os.path.join(a.pkg, "tools", "noop", f"{tool}_noop.py")]
        if tool == "manta":
            argv.append(a.code)
        if tool in ("architector", "molsimplify", "mace"):
            argv.append(os.path.join(a.pkg, "tools", "workers"))
        os.makedirs(os.path.join(a.run, "work"), exist_ok=True)
        for k in range(a.noop):
            r = lz_run_one(argv, os.path.join(a.run, "work"), env, cpus[0], a.timeout,
                           os.path.join(a.run, "logs", f"noop_{k}"))
            j = lz_tool_json(os.path.join(a.run, "logs", f"noop_{k}.out"), None)
            lz_emit(dict(common, kind="noop", k=k, cpu=cpus[0], status="ok" if r["rc"] == 0 else "fail",
                         t_import_inner_s=j.get("t_import_s"), t_unix=round(time.time(), 1), **r))
            print(f"[noop {tool} {k}] wall {r['wall_s']:.2f} s cpu {r['cpu_s']:.2f} s rc {r['rc']}", flush=True)
        return

    ids = sorted({ln.split()[0] for ln in open(a.ids) if ln.strip()})
    order = list(ids)
    random.Random(a.seed + a.rep).shuffle(order)
    if a.only:
        order = [r for r in a.only.split(",") if r]
    elif a.max_n:
        order = order[:a.max_n]
    done = set()
    if os.path.exists(a.status):
        for ln in open(a.status):
            try:
                j = json.loads(ln)
            except ValueError:
                continue
            if j.get("kind") == "system" and j.get("tool") == tool and j.get("rep") == a.rep:
                done.add(j["rid"])
    inputs = lz_load_inputs(tool, a)
    if inputs is not None:
        miss = [r for r in order if r not in inputs]
        if miss:
            sys.exit(f"FATAL: {len(miss)} ids without input for {tool}: {miss[:5]}")
    q = queue.Queue()
    for i, rid in enumerate(order):
        if rid not in done:
            q.put((i, rid))
    print(f"[{time.strftime('%FT%T')}] {tool} rep {a.rep} on {host}: {len(order)} systems, {q.qsize()} to do, "
          f"{a.slots} slots, pin {cpuinfo}, limit {a.timeout:g} s, seed {a.seed + a.rep}", flush=True)
    lz_emit(dict(common, kind="block_start", n=len(order), todo=q.qsize(), seed=a.seed + a.rep, order=order,
                 slots=a.slots, cpuinfo=cpuinfo, t_unix=round(time.time(), 1),
                 env_delta={k: env[k] for k in sorted(env) if os.environ.get(k) != env[k]},
                 env_removed=sorted(k for k in os.environ if k not in env)))

    def lz_slot_loop(slot):
        while True:
            try:
                i, rid = q.get_nowait()
            except queue.Empty:
                return
            try:
                lz_one_system(slot, i, rid)
            except Exception as e:  # noqa: BLE001 -- never lose a system silently: a status line says why
                lz_emit(dict(common, kind="system", rid=rid, order_idx=i, slot=slot, cpu=cpus[slot], status="fail",
                             tool_status=f"driver_error:{type(e).__name__}:{str(e)[:100]}", n_frames=0,
                             n_frames_tool=None, t_tool_inner_s=None, load1=None, t_unix=round(time.time(), 1),
                             xyz_sha256=None, wall_s=None, user_s=None, sys_s=None, cpu_s=None, maxrss_kb=None,
                             rc=None, killed=False))
                print(f"{rid:10s} DRIVER-FEHLER {type(e).__name__}: {e}", flush=True)

    def lz_one_system(slot, i, rid):
        if True:
            payload = inputs[rid] if inputs is not None else None
            argv, cwd, xyz, meta = lz_command(tool, rid, payload, a, a.run)
            load1 = os.getloadavg()[0]
            t_unix = time.time()
            env_one = env
            if tool.startswith("mecobi"):
                env_one = dict(env, MC_TMP=cwd)      # mecobi_wrap_v3b.sh: MC_TMP = the system's own tmp dir
            v3 = tool in V3_TOOLS
            r = lz_run_one(argv, cwd, env_one, cpus[slot], a.timeout, os.path.join(a.run, "logs", rid),
                           grace=TERM_GRACE_S if v3 else 0.0)
            j = lz_tool_json(os.path.join(a.run, "logs", rid + ".out"), meta)
            tst = str(j.get("status", "no_status"))
            if r["killed"] or (v3 and tst == "timeout"):
                st = "timeout"           # v3 wrappers write their finished geometries on SIGTERM (paper: they count)
                if not v3 and os.path.exists(xyz):
                    os.remove(xyz)
                if os.path.exists(xyz + ".part"):
                    os.remove(xyz + ".part")
            elif tst == "ok" or (v3 and tst == "partial"):   # rx_one_v3b "partial" = frames, a geometry over its share
                st = "ok"
            elif tst == "empty" or tst.startswith("no_structure"):
                st = "empty"
            else:
                st = "fail"
            nf = lz_count_frames(xyz) if (st == "ok" or (st == "timeout" and v3)) and os.path.exists(xyz) else 0
            if st == "ok" and nf <= 0:
                st = "empty"
            share = None                 # geometries/shapes killed at their time share (rule of Nachtrag 5)
            if v3:
                share = j.get("geoms_time_share_exceeded", j.get("shapes_time_share_exceeded"))
                if share is None and isinstance(j.get("geom_status"), dict):    # rx_one_v3b
                    share = sum(1 for s in j["geom_status"].values() if s == "timeout")
            lz_emit(dict(common, kind="system", rid=rid, order_idx=i, slot=slot, cpu=cpus[slot], status=st,
                         tool_status=tst[:120], n_frames=nf, n_frames_tool=j.get("n_frames", j.get("niso")),
                         time_share_exceeded=share,
                         t_tool_inner_s=j.get("time_s", j.get("wall_s")), load1=round(load1, 2),
                         t_unix=round(t_unix, 1), xyz_sha256=lz_sha256(xyz) if nf > 0 else None, **r))
            print(f"{rid:10s} {st:8s} wall {r['wall_s']:9.2f} cpu {r['cpu_s']:9.2f} frames {nf:5d}", flush=True)
            if tool.startswith("mecobi") or st == "ok":
                shutil.rmtree(os.path.join(a.run, "work", rid), ignore_errors=True)

    ths = [threading.Thread(target=lz_slot_loop, args=(s,), daemon=True) for s in range(a.slots)]
    for t in ths:
        t.start()
    for t in ths:
        t.join()
    lz_emit(dict(common, kind="block_end", t_unix=round(time.time(), 1)))
    print(f"[{time.strftime('%FT%T')}] {tool} rep {a.rep} done", flush=True)


if __name__ == "__main__":
    lz_main()
