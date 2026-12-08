#!/usr/bin/env python3
"""Freeze-Augensatz (freeze_eye_env.txt) lesen, ausgeben und vergleichen.  Liest nur.

    eye_env.py line [--file F]                      Leerzeichen-Liste K=V (EXTRA_ENV-Spalte einer QUEUE-Zeile)
    eye_env.py diff-queue [--queue Q] [--label L]   gegen die EXTRA_ENV der letzten (oder benannten) Queue-Zeile
    eye_env.py diff-script SKRIPT                   gegen alle K=V-Token eines rv_*.sh-Skripts
    eye_env.py diff-stamp EYEVER.json               gegen eye_switches eines Augenstempels (nur DELFIN_EYE_/WEDDELL_)
    eye_env.py dark [--tree WEDDELL]                Augenschalter im Code, die weder im Satz noch als
                                                    loop.py-setdefault stehen (Lehre #488: bewiesene Schalter
                                                    ausserhalb jedes Satzes)
Exit 0 = gleich / nichts dunkel, 1 = Unterschiede.
"""
import argparse
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
M2 = os.path.dirname(os.path.dirname(HERE))
DEFAULT_FILE = os.path.join(HERE, "freeze_eye_env.txt")
ORCH = {"EYE_PARALLEL", "DELFIN_SRC", "LOOP_MANTA2_ROOT", "LOOP_REACH_PROBE", "PATH"}
TOKEN = re.compile(r"(?<![\w$])([A-Z][A-Z0-9_]+)=([^\s\\]+)")


def load_set(path):
    env = {}
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            ln = ln.split("#", 1)[0].strip()
            if "=" in ln:
                k, v = ln.split("=", 1)
                env[k.strip()] = v.strip()
    return env


def queue_env(path, label=None):
    last = None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            parts = [p.strip() for p in ln.rstrip("\n").split(" | ")]
            if len(parts) < 5 or ln.lstrip().startswith("#"):
                continue
            # QUEUE_DONE: "<zeit> | LABEL | ..."; QUEUE: "LABEL | ..."
            lab = parts[1] if re.match(r"\d{4}-\d\d-\d\d", parts[0]) else parts[0]
            if label is None or lab == label:
                last = (lab, parts[-1])
    if not last:
        raise SystemExit(f"keine Zeile{' fuer ' + label if label else ''} in {path}")
    return last[0], {k: v for k, v in TOKEN.findall(last[1])}


def script_env(path):
    with open(path, encoding="utf-8") as fh:
        txt = fh.read()
    return {k: v for k, v in TOKEN.findall(txt) if not k.startswith(("TIER", "PAR", "MEM", "SRC", "DST"))
            and k not in ("E", "M")}


def show_diff(a, b, name_a, name_b, keys=None):
    ks = sorted((set(a) | set(b)) - ORCH)
    if keys:
        ks = [k for k in ks if k.startswith(keys)]
    only_a = [k for k in ks if k in a and k not in b]
    only_b = [k for k in ks if k in b and k not in a]
    diff = [k for k in ks if k in a and k in b and a[k] != b[k]]
    for k in only_a:
        print(f"  nur {name_a:<14} {k}={a[k]}")
    for k in only_b:
        print(f"  nur {name_b:<14} {k}={b[k]}")
    for k in diff:
        print(f"  verschieden      {k}: {name_a} {a[k]} / {name_b} {b[k]}")
    n = len(only_a) + len(only_b) + len(diff)
    print(f"{n} Unterschied(e) ({len(only_a)} nur {name_a}, {len(only_b)} nur {name_b}, {len(diff)} Wert)")
    return 1 if n else 0


def dark(tree, s):
    names = {}
    pat = re.compile(r"""(?:environ\.get|getenv|environ\[)\(?\s*["'](DELFIN_EYE_[A-Z0-9_]+|WEDDELL_[A-Z0-9_]+)["']"""
                     r"""(?:\s*,\s*["']?([^"')]*)["']?)?""")
    for root, _d, files in os.walk(tree):
        if "__pycache__" in root or os.sep + "tools" in root:
            continue
        for f in files:
            if f.endswith(".py"):
                p = os.path.join(root, f)
                with open(p, encoding="utf-8", errors="replace") as fh:
                    for k, dflt in pat.findall(fh.read()):
                        names.setdefault(k, (os.path.relpath(p, tree), dflt))
    loop = os.path.join(M2, "harness", "loop.py")
    with open(loop, encoding="utf-8") as fh:
        sd = set(re.findall(r"""setdefault\(\s*["']([A-Z0-9_]+)["']""", fh.read()))
    out = [(k, v) for k, v in sorted(names.items()) if k not in s and k not in sd]
    for k, (f, dflt) in out:
        print(f"  {k:<44} Vorgabe {dflt or '?':<6} {f}")
    print(f"{len(out)} Augenschalter im Code weder im Satz noch loop.py-setdefault "
          f"(viele davon bewusst aus: Diagnose, Pfade, verworfene Varianten -- jeden einmal ansehen)")
    return 1 if out else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("line", "diff-queue", "diff-script", "diff-stamp", "dark"))
    ap.add_argument("arg", nargs="?")
    ap.add_argument("--file", default=DEFAULT_FILE)
    ap.add_argument("--queue", default=os.path.join(M2, "harness", "QUEUE_DONE.txt"))
    ap.add_argument("--label")
    ap.add_argument("--tree", default=os.path.join(M2, "weddell"))
    a = ap.parse_args()
    s = load_set(a.file)
    if a.cmd == "line":
        print(" ".join(f"{k}={v}" for k, v in s.items()))
        return 0
    if a.cmd == "diff-queue":
        lab, q = queue_env(a.queue, a.label)
        print(f"Freeze-Satz ({len(s)}) gegen Queue-Zeile {lab} ({len(q)}) aus {a.queue}")
        return show_diff(s, q, "Freeze-Satz", "Queue")
    if a.cmd == "diff-script":
        sc = script_env(a.arg)
        print(f"Freeze-Satz ({len(s)}) gegen {a.arg} ({len(sc)})")
        return show_diff(s, sc, "Freeze-Satz", "Skript")
    if a.cmd == "diff-stamp":
        with open(a.arg, encoding="utf-8") as fh:
            st = json.load(fh)
        sw = {k: str(v) for k, v in (st.get("eye_switches") or {}).items()}
        print(f"Freeze-Satz gegen eye_switches von {a.arg} ({len(sw)}; nur DELFIN_EYE_/WEDDELL_)")
        return show_diff(s, sw, "Freeze-Satz", "Stempel", keys=("DELFIN_EYE_", "WEDDELL_"))
    return dark(a.tree, s)


if __name__ == "__main__":
    sys.exit(main())
