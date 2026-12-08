#!/usr/bin/env python
"""Nightly-Klasse #353 Nr. 1/2: warum baut TMC123565 (Pd, zwei Distibin-Liganden) auf dem FF-freien Pfad
kein Frame?  Dieselben Flags wie der Test, Logger auf DEBUG, nur die Bail-/Fallback-Zeilen.
Gebrauch: DELFIN_SRC=<baum> python harness/distibin_probe.py"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import os, sys, logging, io
root = os.environ.get("DELFIN_SRC", _paper_path("DELFIN_slowfix"))
sys.path.insert(0, root); sys.path.insert(0, os.path.join(root, "tests"))
for k, v in {"DELFIN_FFFREE_BUILDER": "1", "DELFIN_FFFREE_METALLOID_DONOR": "1",
             "DELFIN_FFFREE_XH_COLLAPSE": "1", "PYTHONHASHSEED": "0", "LOOP_FIRE_TRACE": "1"}.items():
    os.environ[k] = v
buf = io.StringIO()
logging.basicConfig(stream=buf, level=logging.DEBUG, format="%(name)s: %(message)s")
import test_fffree_metalloid_donor as T  # noqa: E402
iso = T._fffree_isomers(T.TMC123565_PD)
print("Ergebnis:", None if iso is None else f"{len(iso)} Frames")
keys = ("bail", "BAIL", "TOO_LARGE", "refus", "REFUS", "fallback", "legacy", "metalloid", "Metalloid", "decompose", "no frame", "kein", "abort", "FEHL", "fail")
seen = 0
for ln in buf.getvalue().splitlines():
    if any(k in ln for k in keys):
        print("  ", ln[:180]); seen += 1
        if seen > 30: break
print(f"({len(buf.getvalue().splitlines())} Logzeilen gesamt)")
