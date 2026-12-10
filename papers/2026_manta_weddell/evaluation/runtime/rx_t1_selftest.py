#!/usr/bin/env python3
"""rx_t1_selftest.py -- the threads default of rx_one_v3b_t1.py is applied (run with the rxembed env python)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "workers"))
import rx_one_v3b_t1 as T  # noqa: E402

T._set_threads_default()
s = T.B.Sampling()
p = T.B.embed_parameters(5)
print("Sampling.threads", s.threads, "embed_parameters.numThreads", p.numThreads)
sys.exit(0 if s.threads == 1 and p.numThreads == 1 else 1)
