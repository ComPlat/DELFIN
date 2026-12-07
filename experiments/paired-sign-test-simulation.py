"""Offline simulation behind the bench ab acceptance rule (exact paired sign test).

False-positive rate on unchanged code (two noise models, with head-side stalls)
and power on real effects, through the product's own ABReport.decision; and a
check that exact_sign_p matches the brute-force binomial tail. Run:

    python experiments/paired-sign-test-simulation.py [trials]

Measured 2026-12-05 at 2000 trials: false better at most 4.3% and false worse
at most 4.3% per direction; power 62% for +0.5 on 20% of tasks at N=100.
"""
import math
import random
import sys

from delfin.agent import bench_ab as AB
R = 3

def rep(tasks, repeat=R, noise=True):
    return AB.ABReport(base=AB.Side(name="base", ref="a", commit="a"*40),
                       head=AB.Side(name="head", ref="b", commit="b"*40),
                       tasks=tasks, repeat=repeat, model="m1",
                       noise=({"flip_rate": 0.1, "n_tasks": 10, "drift_p": 1.0}
                              if noise else {}))

def draw(rng, n, eff_frac=0.0, eff=0.0, model="mix", stall=0.0, repeat=R):
    tasks = []
    for i in range(n):
        if model == "mix":
            u = rng.random(); p = 1.0 if u < .4 else (0.0 if u < .7 else .5)
        else:  # heterogeneous uniform p: every task noisy
            p = rng.random()
        ph = min(1.0, p + eff) if i < int(eff_frac*n) else p
        b = [rng.random() < p for _ in range(repeat)]
        h = [rng.random() < ph for _ in range(repeat)]
        # stall: drop an attempt (unmeasured) on head with prob stall
        if stall and rng.random() < stall:
            h = h[:-1]
        tasks.append(AB.TaskAB(task_id=f"t{i}", base=AB.SideResult(passes=b),
                               head=AB.SideResult(passes=h)))
    return tasks

def rate(fn, trials, seed):
    rng = random.Random(seed); c = {"better":0,"worse":0,"not shown":0}
    for _ in range(trials):
        c[rep(fn(rng)).decision["verdict"]] += 1
    return {k: v/trials for k, v in c.items()}

T = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
print(f"trials={T}")
for model in ("mix", "uniform"):
    for n in (10, 20, 40, 100, 200):
        r = rate(lambda g: draw(g, n, model=model), T, 1+n)
        print(f"NULL {model:7s} N={n:3d}: false better {r['better']:.3f}  false worse {r['worse']:.3f}  either {r['better']+r['worse']:.3f}")
for model in ("mix", "uniform"):
  for n in (20, 40, 100):
    r = rate(lambda g: draw(g, n, model=model, stall=0.3), T, 7+n)
    print(f"NULL+head stalls 30% {model} N={n}: better {r['better']:.3f} worse {r['worse']:.3f}")
for (ef, e) in ((0.2, 0.5), (0.3, 0.25), (0.5, 0.2)):
    for model in ("mix", "uniform"):
        for n in (20, 40, 100, 200):
            r = rate(lambda g: draw(g, n, ef, e, model=model), T, 100+n)
            print(f"POWER +{e} on {int(ef*100)}% {model:7s} N={n:3d}: better {r['better']:.3f} (worse {r['worse']:.3f})")
# exact p sanity vs brute force
for n in range(1, 12):
    for k in range(0, n+1):
        bf = sum(math.comb(n, i) for i in range(k, n+1))/2**n if k>0 else 1.0
        assert abs(AB.exact_sign_p(k, n) - bf) < 1e-12, (k, n)
print("exact_sign_p matches brute-force binomial tail")
