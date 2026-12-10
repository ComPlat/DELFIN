#!/usr/bin/env python3
"""paper_inputs.py -- read data/final_inputs.yaml, the ONE file that names the input data of the paper.

Every path in the file may use the placeholders {results}, {bench}, {ccdc} and {private}, which are
taken from its `roots` block; a relative path (contains '/' or ends in a data-file extension) without
a placeholder is relative to `roots.results`.  `null` (or a missing key) means "not measured yet":
the analysis that needs it writes its table skeleton and marks it pending instead of failing.

Used by data/build_paper_data.py (--inputs), data/si_analyses.py and data/make_paper_data.py.
"""
from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import os

DEFAULT_INPUTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "final_inputs.yaml")
_PATH_EXT = (".json", ".jsonl", ".txt", ".csv", ".tsv", ".yaml", ".xyz", ".log")


def _expand_input_value(v, roots):
    if isinstance(v, str):
        s = v.format(**roots) if "{" in v else v
        if s and not os.path.isabs(s) and ("/" in s or s.endswith(_PATH_EXT)):
            s = os.path.join(roots["results"], s)
        return s
    if isinstance(v, list):
        return [_expand_input_value(x, roots) for x in v]
    if isinstance(v, dict):
        return {k: _expand_input_value(x, roots) for k, x in v.items()}
    return v


def load_paper_inputs(path=None):
    """The resolved configuration dict (placeholders expanded, relative paths made absolute)."""
    import yaml
    path = path or DEFAULT_INPUTS
    cfg = yaml.safe_load(open(path)) or {}
    roots = {k: os.path.expanduser(str(v)) for k, v in (cfg.get("roots") or {}).items()}
    roots.setdefault("results", _paper_path("MANTA2/results", workspace=True))
    roots.setdefault("bench", _paper_path("MANTA2/bench_competitors", workspace=True))
    roots.setdefault("ccdc", _paper_path("quality_framework/CCDC_all/clean_v2", workspace=True))
    roots.setdefault("private", os.path.join(roots["results"], "paper_data_private"))
    out = {k: _expand_input_value(v, roots) for k, v in cfg.items() if k != "roots"}
    out["roots"] = roots
    out["_file"] = os.path.abspath(path)
    return out


def input_exists(p):
    """True if p is a non-empty path that exists."""
    return bool(p) and isinstance(p, str) and os.path.exists(p)


def get_in(cfg, *keys, default=None):
    """cfg[k1][k2]... or default if any level is missing or null."""
    d = cfg
    for k in keys:
        if not isinstance(d, dict) or d.get(k) is None:
            return default
        d = d[k]
    return d
