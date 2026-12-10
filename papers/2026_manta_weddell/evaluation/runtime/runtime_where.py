"""runtime_where.py MODULE PREFIX -- import MODULE and fail (exit 1) unless its file lies under PREFIX (relocated env).
Python 3.7 compatible; used once per job and env, never per system."""
import importlib
import os
import sys

m = importlib.import_module(sys.argv[1])
f = os.path.realpath(getattr(m, "__file__", "") or "")
p = os.path.realpath(sys.argv[2])
print("%s -> %s" % (sys.argv[1], f))
sys.exit(0 if f.startswith(p + os.sep) else 1)
