"""provisional_fair.py -- PROVISIONAL fair held-out comparison with Molassembler (main reading) and rxembed
(chunks read so far), 22.11.2026.  Runs the draft's own data/fair_heldout.analysis_stage1_fair in a sandbox:

  out/vorlaeufig/results/   symlinks to the real readings/archives/builds + one MERGED partial rxembed rows file
  out/vorlaeufig/private/   copies of the existing digest caches (reused by stamp), new digests, fair_sets.json
  out/vorlaeufig/tables/    the si_fair_*.csv tables
  out/vorlaeufig/numbers.json  every si.fair.* number the analysis would write (NOT into the draft)

Nothing in the draft, in the real results or in the real fair_cache is written.  Systems a tool built but whose
reading is not there yet are 'unread' and leave the common set (the analysis' own rule), so the common set here
is SMALLER than the final one and the numbers move when the readings finish.  Molassembler and rxembed have no
emit map and no frame-0 audit yet: their first-frame endpoints are not determinable here."""
import csv
import glob
import json
import os
import re
import shutil
import sys

import yaml

H = os.path.dirname(os.path.abspath(__file__))
V = os.path.join(H, "out", "vorlaeufig")
R = os.path.expanduser("~/agent_workspace/MANTA2/results")
DRAFT = os.path.expanduser("~/draft_SMILES2xyz/data")
RX = "canon_cmp_rxembed_s1_v3b"


def merge_rx(dst):
    pat = re.compile(r"rows_rows_RVF_%s__chunk(\d+)(_r\d+)?\.json$" % RX)
    files = sorted(f for f in glob.glob(os.path.join(R, f"rows_rows_RVF_{RX}__chunk*.json")) if pat.search(f))
    stamp = [[os.path.basename(f), os.path.getsize(f)] for f in files]
    sp = dst + ".stamp"
    if os.path.exists(dst) and os.path.exists(sp) and json.load(open(sp)) == stamp:
        return
    rows = {}
    for f in files:
        try:
            d = json.load(open(f))
        except Exception:
            continue
        for r in (d.values() if isinstance(d, dict) else d):
            if isinstance(r, dict) and r.get("refcode"):
                rows[r["refcode"]] = r
    json.dump(list(rows.values()), open(dst + ".tmp", "w"))
    os.replace(dst + ".tmp", dst)
    json.dump(stamp, open(sp, "w"))
    print(f"[vorl] rxembed: {len(rows)} rows from {len(files)} chunk files", flush=True)


def link(name, rs):
    s, d = os.path.join(R, name), os.path.join(rs, name)
    if os.path.lexists(s) and not os.path.lexists(d):
        os.symlink(s, d)


class Numbers:
    def __init__(self):
        self.d = {}

    def drop_prefix(self, p):
        self.d = {k: v for k, v in self.d.items() if not k.startswith(p)}

    def put(self, key, value, definition, src=None, status=None, **kw):
        self.d[key] = {"value": value, "status": status, "definition": definition}


def main():
    rs, pv, td = (os.path.join(V, x) for x in ("results", "private", "tables"))
    for d in (rs, pv, os.path.join(pv, "fair_cache"), td):
        os.makedirs(d, exist_ok=True)
    cfg_raw = yaml.safe_load(open(os.path.join(DRAFT, "final_inputs.yaml")))
    tools = cfg_raw["stage1_fair"]["tools"]
    for t in ("molassembler", "rxembed"):
        tools[t]["provisional"] = True
    for t, c in tools.items():
        L = c["label"]
        for n in (f"rows_RVF_{L}_nt6.json", f"archive_{L}"):
            link(n, rs)
        if L != RX:
            link(f"rows_RVF_{L}.json", rs)
        link(os.path.basename(c["build"]), rs)
    for p in cfg_raw["stage1_fair"].get("seen_pools") or []:
        link(os.path.basename(p), rs)
    link(os.path.basename(cfg_raw["stage1_fair"]["class_b_admissible_ref"]), rs)
    merge_rx(os.path.join(rs, f"rows_RVF_{RX}.json"))
    real_cache = os.path.join(R, "paper_data_private", "fair_cache")
    for f in glob.glob(os.path.join(real_cache, "fair_digest_*.json")) + [os.path.join(real_cache, "stage1_molecules.json")]:
        d = os.path.join(pv, "fair_cache", os.path.basename(f))
        if not os.path.exists(d):
            shutil.copy2(f, d)
    cfg_raw["roots"]["results"] = rs
    cfg_raw["roots"]["private"] = pv
    yp = os.path.join(V, "inputs_vorlaeufig.yaml")
    yaml.safe_dump(cfg_raw, open(yp, "w"), sort_keys=False)

    sys.path.insert(0, DRAFT)
    import paper_inputs as PI
    import fair_heldout as FH
    cfg = PI.load_paper_inputs(yp)

    def table_out(name, header, rows):
        p = os.path.join(td, name)
        with open(p, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(header)
            for r in rows:
                w.writerow(["" if v is None else (round(v, 4) if isinstance(v, float) else v) for v in r])
        return p

    class T:
        pass

    N = Numbers()
    FH.analysis_stage1_fair(cfg, N, T(), table_out, td)
    json.dump(N.d, open(os.path.join(V, "numbers.json"), "w"), indent=1, sort_keys=True)
    print(f"[vorl] {len(N.d)} numbers -> {V}/numbers.json", flush=True)


if __name__ == "__main__":
    main()
