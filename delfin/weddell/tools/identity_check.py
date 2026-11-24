#!/usr/bin/env python3
"""Identity check: does the packaged copy of Weddell read an archive exactly like the original?

The copy in ``delfin/weddell`` is produced from the development tree by
``tools/weddell_sync.py`` plus clean-up commits that never touch numbers or
logic (``MIGRATION_NOTES.md``).  This script proves that claim on real data:
it takes a completed eye reading of the ORIGINAL (the per-system rows that
``eye.py validate`` wrote for an archive), draws a deterministic stratified
sample of systems, reads the same input files with the COPY
(``python -m delfin.weddell validate``) under the same eye switches, and
compares every field of every row.

Inputs
------
``--rows``        the original's rows (one or more JSON files / globs, e.g. the
                  chunk files ``rows_<label>__chunk*.json``)
``--package``     the eye package the original read (``<id>_ON.xyz`` +
                  ``<id>_CCDC.xyz``); preferred, because it holds the exact
                  frames the original saw.  Alternatively ``--archive`` (flat
                  ``<id>.xyz``) plus ``--crystal-dir``; then the ON files are
                  links to the archive (no distinct-frame filtering).
``--original-eye`` the original Weddell folder; used to check that the copy is
                  not behind it (``weddell_sync.source_status``) and, with
                  ``--frame-check K``, to read frame 0 of K systems with both
                  eyes (``full``) and compare the localized findings.
``--env-from-queue FILE --label L`` take the eye switches from the queue line
                  of that reading (the last `` | `` field, ``K=V`` tokens);
``--stamp FILE``  the instrument stamp of the reading (``eye_switches`` and the
                  top-level knobs); ``--env K=V`` adds or overrides one switch.
``--calibration-dir`` the calibration tables the copy should read
                  (``WEDDELL_CALIBRATION_DIR``); omitted = the shipped tables.
``--crystal-dir``, ``--smiles-pool``, ``--champion-history`` the reference
                  crystals, the SMILES pool and the best-RMSD history the
                  original read (``WEDDELL_CRYSTAL_DIR``, ``WEDDELL_SMILES_POOL``,
                  ``WEDDELL_CHAMPION_HISTORY``).

Output: ``<out>/report.json`` (per-field difference counts, the differing
systems with their differing fields) and a short summary on stdout.  The exit
code is 0 only when every compared system is identical.

Example (the freeze check over the whole pool)::

    python -m delfin.weddell.tools.identity_check \\
        --original-eye /path/to/dev/weddell \\
        --rows '/path/to/results/rows_rows_<label>__chunk*.json' \\
        --package /path/to/results/eyepkg_<label> \\
        --env-from-queue /path/to/QUEUE_DONE.txt --label <label> \\
        --stamp /path/to/results/eyever_<label>.json \\
        --crystal-dir /path/to/crystals --smiles-pool /path/to/pool.txt \\
        --calibration-dir ~/weddell_csd_tables --sample 0 --workers 16 --out /tmp/identity
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)                       # <repo>/delfin/weddell
REPO = os.path.dirname(os.path.dirname(PKG))      # <repo>

# Environment prefixes that configure the eye.  Queue lines also carry harness
# switches (LOOP_*) and construction locations; those never reach the eye.
EYE_PREFIXES = ("DELFIN_EYE_", "EYE_", "WEDDELL_", "DELFIN_CORE_", "DELFIN_TORSION_")
# Keys that are orchestration, not instrument.
NOT_INSTRUMENT = {"EYE_PARALLEL", "EYE_CHUNK_TIMEOUT_S"}
# Data locations are set explicitly from the arguments; an inherited value or
# alias would override them silently.
LOCATION_KEYS = ("EYE_CCDC_DIR", "EYE_SMILES_POOL", "WEDDELL_CALIBRATION_DIR", "WEDDELL_CRYSTAL_DIR",
                 "WEDDELL_SMILES_POOL", "WEDDELL_BATCH", "WEDDELL_DETECTORS", "WEDDELL_CHAMPION_HISTORY")
# One thread per process, as the harness pins it (the numbers do not depend on
# it, the machine load does).
THREAD_PINS = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
               "NUMEXPR_NUM_THREADS": "1", "DELFIN_DETECTOR_JOBS": "1"}


# --------------------------------------------------------------------------- inputs
def load_rows(patterns: list[str]) -> dict[str, dict]:
    rows: dict[str, dict] = {}
    for pat in patterns:
        files = sorted(glob.glob(os.path.expanduser(pat)))
        if not files:
            raise SystemExit(f"no rows file matches {pat}")
        for f in files:
            with open(f, encoding="utf-8") as fh:
                for r in json.load(fh):
                    rid = r.get("refcode")
                    if rid:
                        rows[rid] = r
    return rows


def env_from_queue(path: str, label: str) -> dict[str, str]:
    """Eye switches of the last queue line whose label field is ``label``."""
    env: dict[str, str] = {}
    found = False
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = [p.strip() for p in line.rstrip("\n").split(" | ")]
            if len(parts) >= 3 and parts[1] == label:
                found = True
                env = {}
                for tok in parts[-1].split():
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        env[k] = v
    if not found:
        raise SystemExit(f"label {label} not found in {path}")
    return env


def env_from_stamp(path: str) -> dict[str, str]:
    with open(path, encoding="utf-8") as fh:
        st = json.load(fh)
    env = {k: str(v) for k, v in st.items() if isinstance(v, (str, int, float)) and k.startswith(EYE_PREFIXES)}
    env.update({k: str(v) for k, v in (st.get("eye_switches") or {}).items()})
    return env


def eye_switches(args) -> dict[str, str]:
    sw: dict[str, str] = {}
    if args.env_from_queue:
        if not args.label:
            raise SystemExit("--env-from-queue needs --label")
        sw.update(env_from_queue(args.env_from_queue, args.label))
    if args.stamp:
        sw.update(env_from_stamp(args.stamp))
    for kv in args.env or []:
        k, v = kv.split("=", 1)
        sw[k] = v
    return {k: v for k, v in sw.items()
            if k.startswith(EYE_PREFIXES) and k not in NOT_INSTRUMENT and k not in LOCATION_KEYS}


def copy_process_env(switches: dict[str, str], args) -> dict[str, str]:
    env = {k: v for k, v in os.environ.items() if not k.startswith(EYE_PREFIXES) and k != "PYTHONPATH"}
    env.update(THREAD_PINS)
    env.update(switches)
    env["PYTHONPATH"] = REPO
    if args.crystal_dir:
        env["WEDDELL_CRYSTAL_DIR"] = os.path.abspath(os.path.expanduser(args.crystal_dir))
    if args.smiles_pool:
        env["WEDDELL_SMILES_POOL"] = os.path.abspath(os.path.expanduser(args.smiles_pool))
    if args.calibration_dir:
        env["WEDDELL_CALIBRATION_DIR"] = os.path.abspath(os.path.expanduser(args.calibration_dir))
    if args.champion_history:
        env["WEDDELL_CHAMPION_HISTORY"] = os.path.abspath(os.path.expanduser(args.champion_history))
    return env


# --------------------------------------------------------------------------- sample
def _bucket_frames(n) -> str:
    if not isinstance(n, int):
        return "na"
    for hi, name in ((1, "1"), (5, "2-5"), (20, "6-20"), (100, "21-100")):
        if n <= hi:
            return name
    return ">100"


def stratum(r: dict) -> tuple:
    if "n_frames" not in r:
        return ("unscored",)
    return ("scored", _bucket_frames(r.get("n_frames")), bool(r.get("n_hard_frames")),
            r.get("ccdc_isomer_realized"))


def stratified_sample(ids: list[str], rows: dict[str, dict], n: int, seed: str) -> list[str]:
    """Deterministic stratified sample: proportional allocation with largest
    remainders (at least one per stratum when n allows), order inside a stratum
    by sha256(seed + id)."""
    if n <= 0 or n >= len(ids):
        return sorted(ids)
    strata: dict[tuple, list[str]] = {}
    for rid in ids:
        strata.setdefault(stratum(rows[rid]), []).append(rid)
    for k in strata:
        strata[k].sort(key=lambda r: hashlib.sha256((seed + r).encode()).hexdigest())
    total = len(ids)
    quota = {k: n * len(v) / total for k, v in strata.items()}
    alloc = {k: int(q) for k, q in quota.items()}
    if n >= len(strata):
        for k in alloc:
            alloc[k] = max(alloc[k], 1)
    rest = n - sum(alloc.values())
    for k in sorted(quota, key=lambda k: (-(quota[k] - int(quota[k])), str(k))):
        if rest <= 0:
            break
        if alloc[k] < len(strata[k]):
            alloc[k] += 1
            rest -= 1
    while sum(alloc.values()) > n:                 # minimum-one overshoot: trim the largest
        k = max(alloc, key=lambda k: (alloc[k], str(k)))
        alloc[k] -= 1
    out: list[str] = []
    for k, v in strata.items():
        out.extend(v[: min(alloc[k], len(v))])
    return sorted(out)


# --------------------------------------------------------------------------- run
def _input_files(rid: str, args) -> list[tuple[str, str]]:
    """(link name, target) pairs of one system's input."""
    if args.package:
        pairs = []
        for suf in ("_ON.xyz", "_CCDC.xyz"):
            p = os.path.join(args.package, rid + suf)
            if os.path.exists(p):
                pairs.append((rid + suf, os.path.realpath(p)))
        return pairs
    on = os.path.join(args.archive, rid + ".xyz")
    if not os.path.exists(on):
        return []
    pairs = [(rid + "_ON.xyz", os.path.realpath(on))]
    if args.crystal_dir:
        c = os.path.join(os.path.expanduser(args.crystal_dir), rid + ".xyz")
        if os.path.exists(c):
            pairs.append((rid + "_CCDC.xyz", os.path.realpath(c)))
    return pairs


def read_with_copy(sample: list[str], args, env: dict[str, str], work: str) -> dict[str, dict]:
    """Read the sample with the copy in ``args.workers`` chunk processes."""
    sizes = {rid: sum(os.path.getsize(t) for _, t in _input_files(rid, args)) for rid in sample}
    nw = max(1, min(args.workers, len(sample)))
    chunks: list[list[str]] = [[] for _ in range(nw)]
    load = [0] * nw
    for rid in sorted(sample, key=lambda r: (-sizes[r], r)):     # greedy balance by input size
        i = load.index(min(load))
        chunks[i].append(rid)
        load[i] += sizes[rid]
    jobs = []
    for i, ch in enumerate(chunks):
        d = os.path.join(work, f"chunk_{i}")
        os.makedirs(d, exist_ok=True)
        for rid in ch:
            for name, target in _input_files(rid, args):
                link = os.path.join(d, name)
                if not os.path.lexists(link):
                    os.symlink(target, link)
        jobs.append((d, os.path.join(work, f"rows_copy_{i}.json"), os.path.join(work, f"log_{i}.txt")))

    def one(job):
        d, out, log = job
        if os.path.exists(out) and not args.force:
            return 0
        cmd = ["nice", "-n", str(args.nice), sys.executable, "-m", "delfin.weddell",
               "validate", d, "ON", "--json", out]
        with open(log, "w") as lf:
            return subprocess.run(cmd, env=env, cwd=work, stdout=lf, stderr=subprocess.STDOUT,
                                  timeout=args.timeout or None).returncode

    t0 = time.time()
    with ThreadPoolExecutor(max_workers=nw) as ex:
        rcs = list(ex.map(one, jobs))
    print(f"copy read {len(sample)} systems in {nw} processes, {time.time() - t0:.0f} s, "
          f"return codes {sorted(set(rcs))}")
    rows: dict[str, dict] = {}
    for _, out, _ in jobs:
        if os.path.exists(out):
            with open(out, encoding="utf-8") as fh:
                for r in json.load(fh):
                    if r.get("refcode"):
                        rows[r["refcode"]] = r
    return rows


# --------------------------------------------------------------------------- compare
def compare_rows(orig: dict[str, dict], copy: dict[str, dict], sample: list[str], ignore: set[str]) -> dict:
    field_counts: dict[str, int] = {}
    differing: dict[str, dict] = {}
    missing = []
    for rid in sample:
        a, b = orig.get(rid), copy.get(rid)
        if b is None:
            missing.append(rid)
            continue
        diff = {}
        for k in sorted(set(a) | set(b)):
            if k in ignore:
                continue
            va, vb = a.get(k, "<absent>"), b.get(k, "<absent>")
            if va != vb:
                diff[k] = {"original": va, "copy": vb}
                field_counts[k] = field_counts.get(k, 0) + 1
        if diff:
            differing[rid] = diff
    return {
        "n_sample": len(sample),
        "n_read_by_copy": len(sample) - len(missing),
        "n_identical": len(sample) - len(missing) - len(differing),
        "n_different": len(differing),
        "missing_in_copy": missing,
        "field_counts": dict(sorted(field_counts.items(), key=lambda kv: -kv[1])),
        "differing": differing,
    }


def frame_findings_check(sample: list[str], args, env: dict[str, str], k: int) -> dict:
    """Frame 0 of k systems through ``full`` with both eyes; compares the localized findings.
    The original reads its own tables and locations (its process gets no location
    variables), the copy the ones given on the command line."""
    out = {"n": 0, "identical": 0, "different": []}
    orig_eye = os.path.join(args.original_eye, "eye.py")
    orig_env = {kk: v for kk, v in env.items() if kk not in LOCATION_KEYS and kk != "PYTHONPATH"}
    for rid in sample[:k]:
        on = dict(_input_files(rid, args)).get(rid + "_ON.xyz")
        if not on:
            continue
        res = []
        for cmd, e in (([sys.executable, orig_eye, "full", on, rid], orig_env),
                       ([sys.executable, "-m", "delfin.weddell", "full", on, rid], env)):
            p = subprocess.run(["nice", "-n", str(args.nice), *cmd], env=e, cwd=args.out,
                               capture_output=True, text=True, timeout=args.timeout or None)
            try:
                j = json.loads(p.stdout)
                j.pop("xyz", None)
            except ValueError:
                j = {"_unparsed": p.stdout[-2000:], "_stderr": p.stderr[-2000:]}
            res.append(j)
        out["n"] += 1
        if res[0] == res[1]:
            out["identical"] += 1
        else:
            keys = sorted(kk for kk in set(res[0]) | set(res[1]) if res[0].get(kk) != res[1].get(kk))
            out["different"].append({"refcode": rid, "keys": keys})
    return out


# --------------------------------------------------------------------------- main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", nargs="+", required=True, help="original rows JSON files or globs")
    ap.add_argument("--package", help="eye package the original read (<id>_ON.xyz + <id>_CCDC.xyz)")
    ap.add_argument("--archive", help="flat archive of <id>.xyz (when no package is available)")
    ap.add_argument("--original-eye", help="the original Weddell folder (staleness check, --frame-check)")
    ap.add_argument("--env-from-queue", help="queue file with the reading's line")
    ap.add_argument("--label", help="label of the reading in the queue file")
    ap.add_argument("--stamp", help="instrument stamp JSON of the reading")
    ap.add_argument("--env", action="append", help="extra eye switch K=V (repeatable)")
    ap.add_argument("--crystal-dir", help="reference crystals the original read (WEDDELL_CRYSTAL_DIR)")
    ap.add_argument("--smiles-pool", help="SMILES pool the original read (WEDDELL_SMILES_POOL)")
    ap.add_argument("--calibration-dir", help="calibration tables for the copy (omit = shipped tables)")
    ap.add_argument("--champion-history", help="best-RMSD history the original read (WEDDELL_CHAMPION_HISTORY; "
                                               "feeds the champion / beats_champion fields)")
    ap.add_argument("--sample", type=int, default=500, help="systems to compare (0 = all)")
    ap.add_argument("--seed", default="weddell-identity")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--nice", type=int, default=15)
    ap.add_argument("--timeout", type=int, default=0, help="seconds per chunk process (0 = none)")
    ap.add_argument("--frame-check", type=int, default=0, help="also compare 'full' on frame 0 of K systems")
    ap.add_argument("--ignore", nargs="*", default=[], help="row fields not compared")
    ap.add_argument("--out", required=True, help="work and report folder")
    ap.add_argument("--force", action="store_true", help="re-read chunks that already have rows")
    args = ap.parse_args(argv)
    if not (args.package or args.archive):
        ap.error("--package or --archive is required")
    args.out = os.path.abspath(os.path.expanduser(args.out))

    if args.original_eye:
        sys.path.insert(0, HERE)
        import weddell_sync
        st = weddell_sync.source_status(args.original_eye, PKG)
        weddell_sync.print_source_status(st)
        if not st["up_to_date"]:
            print("WARNING: differences below may be the copy being stale, not a port defect")

    orig = load_rows(args.rows)
    ids = [rid for rid in orig if _input_files(rid, args)]
    sample = stratified_sample(ids, orig, args.sample, args.seed)
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "sample.txt"), "w") as fh:
        fh.write("\n".join(sample) + "\n")
    switches = eye_switches(args)
    env = copy_process_env(switches, args)
    with open(os.path.join(args.out, "eye_env.json"), "w") as fh:
        json.dump({k: env[k] for k in sorted(env) if k.startswith(EYE_PREFIXES)}, fh, indent=1)
    print(f"{len(orig)} original rows, {len(ids)} with input, sample {len(sample)}, "
          f"{len(switches)} eye switches, calibration "
          f"{env.get('WEDDELL_CALIBRATION_DIR', 'shipped tables')}")

    copy = read_with_copy(sample, args, env, args.out)
    rep = compare_rows(orig, copy, sample, set(args.ignore))
    rep["calibration"] = env.get("WEDDELL_CALIBRATION_DIR", "shipped")
    rep["strata"] = {}
    for rid in sample:
        key = "/".join(map(str, stratum(orig[rid])))
        rep["strata"][key] = rep["strata"].get(key, 0) + 1
    if args.frame_check and args.original_eye:
        rep["frame_check"] = frame_findings_check(sample, args, env, args.frame_check)
    with open(os.path.join(args.out, "report.json"), "w") as fh:
        json.dump(rep, fh, indent=1, default=str)
    print(f"identical {rep['n_identical']} / different {rep['n_different']} / "
          f"not read {len(rep['missing_in_copy'])} (of {rep['n_sample']})")
    for k, v in list(rep["field_counts"].items())[:25]:
        print(f"   {v:5d}  {k}")
    if "frame_check" in rep:
        fc = rep["frame_check"]
        print(f"frame 0 'full' findings: identical {fc['identical']} of {fc['n']}")
    print(f"report: {os.path.join(args.out, 'report.json')}")
    return 0 if rep["n_different"] == 0 and not rep["missing_in_copy"] else 1


if __name__ == "__main__":
    sys.exit(main())
