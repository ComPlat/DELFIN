"""env_check.py -- which interpreter is this, and does it import what WEDDELL's full battery needs (PIL, stk, rdkit,
networkx, numpy, scipy, openbabel)?  Prints one line per module with version or the error.  Run with each python
whose WEDDELL readings are compared (base ~/micromamba/bin/python and ~/micromamba/envs/delfin/bin/python)."""
import importlib
import sys

print("python", sys.executable, sys.version.split()[0])
for mod in ("PIL", "stk", "rdkit", "networkx", "numpy", "scipy", "openbabel", "sklearn", "torch"):
    try:
        m = importlib.import_module(mod)
        print(f"  {mod:10s} ok {getattr(m, '__version__', '?')}")
    except Exception as e:  # noqa: BLE001 -- the point is to see the error
        print(f"  {mod:10s} FAIL {type(e).__name__}: {str(e)[:120]}")
