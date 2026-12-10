"""runtime_versions.py [OUT.json] -- every installed distribution (name, version) of THIS interpreter's environment plus
interpreter, libc, CPU and the version line of the env's xtb binary if it has one.  Python 3.7 compatible (the
epic-MACE env); reads dist-info/egg-info names, imports nothing of the tools.  Run once per env and job."""
import glob
import json
import os
import platform
import subprocess
import sys


def lz_dists():
    out = {}
    for sp in sorted(set(p for p in sys.path if p and os.path.isdir(p))):
        for d in glob.glob(os.path.join(sp, "*.dist-info")) + glob.glob(os.path.join(sp, "*.egg-info")):
            name = ver = None
            meta = os.path.join(d, "METADATA") if d.endswith(".dist-info") else os.path.join(d, "PKG-INFO")
            if not os.path.isfile(meta) and os.path.isfile(d):
                meta = d
            try:
                for ln in open(meta, errors="replace"):
                    if ln.startswith("Name:") and name is None:
                        name = ln.split(":", 1)[1].strip()
                    elif ln.startswith("Version:") and ver is None:
                        ver = ln.split(":", 1)[1].strip()
                    if name and ver:
                        break
            except OSError:
                continue
            if name:
                out.setdefault(name.lower(), {"version": ver, "where": os.path.relpath(d, sys.prefix)})
        for pth in glob.glob(os.path.join(sp, "*.pth")):
            try:
                out.setdefault("_pth:" + os.path.basename(pth), {"content": open(pth).read()[:300]})
            except OSError:
                pass
    return out


def lz_cpu():
    model = ""
    try:
        for ln in open("/proc/cpuinfo"):
            if ln.startswith("model name"):
                model = ln.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    return {"model": model, "os_cpu_count": os.cpu_count(), "affinity": len(os.sched_getaffinity(0))}


def lz_conda_meta():
    out = {}
    for f in glob.glob(os.path.join(sys.prefix, "conda-meta", "*.json")):
        b = os.path.basename(f)[:-5]
        n, v, build = b.rsplit("-", 2) if b.count("-") >= 2 else (b, "", "")
        out[n] = v + "=" + build
    return out


if __name__ == "__main__":
    rec = {"executable": sys.executable, "prefix": sys.prefix, "python": sys.version,
           "implementation": platform.python_implementation(), "libc": list(platform.libc_ver()),
           "platform": platform.platform(), "node": platform.node(), "cpu": lz_cpu(),
           "distributions": lz_dists(), "conda": lz_conda_meta()}
    xtb = os.path.join(os.path.dirname(sys.executable), "xtb")
    if os.path.exists(xtb):
        try:
            o = subprocess.run([xtb, "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)
            rec["xtb_version"] = [ln for ln in o.stdout.decode(errors="replace").splitlines() if "version" in ln][:3]
        except Exception as e:  # noqa: BLE001
            rec["xtb_version"] = "error: %s" % e
    s = json.dumps(rec, indent=1, sort_keys=True)
    if len(sys.argv) > 1:
        open(sys.argv[1], "w").write(s + "\n")
    else:
        print(s)
