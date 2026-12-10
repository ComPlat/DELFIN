"""mogul_components.py -- Mogul sample by component: share of unusual bonds, angles, torsions per tool (pooled
over frames), realism without torsions, and the reasons for unscorable frames.  Diagnostic for mogul_summary.py."""
import collections
import json
import os
import statistics as st

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "mogul_sample")
last = {}
for ln in open(os.path.join(D, "results.jsonl")):
    r = json.loads(ln)
    last[(r["tool"], r["rid"])] = r
by = collections.defaultdict(list)
for r in last.values():
    by[r["tool"]].append(r)
print(f"{'tool':22s}{'bond%':>7s}{'ang%':>7s}{'tor%':>7s}{'nB':>6s}{'nA':>6s}{'nT':>6s}{'real_noT':>9s}  unscorable reasons")
for t, rs in sorted(by.items()):
    ok = [r for r in rs if r["status"] == "ok"]
    s = {k: [sum(r[k][0] for r in ok), sum(r[k][1] for r in ok)] for k in ("bonds", "angles", "torsions")}
    pct = {k: 100 * v[1] / v[0] if v[0] else 0 for k, v in s.items()}
    nt = [((r["bonds"][0] + r["angles"][0]) - (r["bonds"][1] + r["angles"][1])) / (r["bonds"][0] + r["angles"][0])
          for r in ok if r["bonds"][0] + r["angles"][0]]
    why = collections.Counter(str(r.get("err"))[:50] for r in rs if r["status"] != "ok")
    print(f"{t:22s}{pct['bonds']:7.1f}{pct['angles']:7.1f}{pct['torsions']:7.1f}"
          f"{s['bonds'][0] / len(ok):6.1f}{s['angles'][0] / len(ok):6.1f}{s['torsions'][0] / len(ok):6.1f}"
          f"{st.fmean(nt):9.3f}  {dict(why.most_common(3))}")
