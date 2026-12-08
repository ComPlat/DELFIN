#!/usr/bin/env python3
"""make_paper_data.py -- ONE command: every number, table and figure of the paper from data/final_inputs.yaml.

    make data                                        # = this script with data/final_inputs.yaml
    make data FINAL=data/final_inputs_final.yaml     # another input file
    ~/micromamba/bin/python data/make_paper_data.py --inputs data/final_inputs.yaml [--skip-main-figures]

Steps (each a separate process, stops at the first failure):
  1. data/build_paper_data.py --inputs ...   paper_numbers.json, data/tables/*.csv, figures/new/fig_*,
                                             per-molecule numbers, numbers.tex
  2. data/si_analyses.py --inputs ...        supplementary analyses: data/tables/si_*.csv,
                                             si_analysis_numbers.json, figures/new/si_*, numbers.tex
  3. figures/make_main_figures.py            main figures 1-6 (if run.main_figures; reads data/tables and
                                             figures/figures_config.yaml -- its `paths` block must name
                                             the same reading; a mismatch is reported)
  4. data/check_numbers.py                   every \\PN key defined, numbers.tex fresh
Then `make` builds the PDF.
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import paper_inputs as PI  # noqa: E402


def step(name, cmd):
    t = time.time()
    print(f"== {name}: {' '.join(os.path.relpath(c, REPO) if c.startswith(REPO) else c for c in cmd)}", flush=True)
    r = subprocess.run(cmd, cwd=REPO)
    print(f"== {name}: exit {r.returncode} ({time.time() - t:.0f} s)", flush=True)
    if r.returncode:
        sys.exit(r.returncode)


def check_figure_config(cfg):
    """The main figures read their own reading from figures_config.yaml: warn if it differs."""
    p = os.path.join(REPO, "figures", "figures_config.yaml")
    if not os.path.exists(p):
        return
    import yaml
    fp = (yaml.safe_load(open(p)) or {}).get("paths") or {}
    want = os.path.basename((cfg.get("manta") or {}).get("rows") or "")
    if fp.get("rows") and os.path.basename(fp["rows"]) != want:
        print(f"WARNING: figures/figures_config.yaml paths.rows = {fp['rows']} but final_inputs manta.rows = {want};"
              " point the figure config at the same reading before the final build", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", default=PI.DEFAULT_INPUTS)
    ap.add_argument("--skip-main-figures", action="store_true")
    ap.add_argument("--only-si", nargs="*", default=None, help="restrict the supplementary analyses")
    a = ap.parse_args()
    inputs = os.path.abspath(a.inputs)
    cfg = PI.load_paper_inputs(inputs)
    py = sys.executable
    step("paper data", [py, os.path.join(HERE, "build_paper_data.py"), "--inputs", inputs])
    si = [py, os.path.join(HERE, "si_analyses.py"), "--inputs", inputs]
    if a.only_si:
        si += ["--only"] + a.only_si
    step("supplementary analyses", si)
    if (cfg.get("run") or {}).get("main_figures", True) and not a.skip_main_figures:
        check_figure_config(cfg)
        step("main figures", [py, os.path.join(REPO, "figures", "make_main_figures.py")])
    step("check numbers", [py, os.path.join(HERE, "check_numbers.py")])
    print("done; now `make` builds the PDF")


if __name__ == "__main__":
    main()
