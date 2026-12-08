"""Direct nested measurements; categories overlap and must not be added."""

import time
from contextlib import contextmanager
from functools import wraps


class Timings:
    def __init__(self, backend="cpu"):
        self.backend = backend
        self.seconds = {}
        self.calls = {}
        self.depth = {}

    def sync(self):
        if self.backend == "gpu":
            import cupy

            cupy.cuda.get_current_stream().synchronize()

    @contextmanager
    def measure(self, name):
        outer = self.depth.get(name, 0) == 0
        self.depth[name] = self.depth.get(name, 0) + 1
        if outer:
            self.sync()
            start = time.perf_counter()
        try:
            yield
        finally:
            if outer:
                self.sync()
                self.seconds[name] = (
                    self.seconds.get(name, 0.0) + time.perf_counter() - start
                )
                self.calls[name] = self.calls.get(name, 0) + 1
            self.depth[name] -= 1

    def wrap(self, obj, method, name):
        original = getattr(obj, method, None)
        if original is None:
            return

        @wraps(original)
        def measured(*args, **kwargs):
            with self.measure(name):
                return original(*args, **kwargs)

        setattr(obj, method, measured)

    def attach(self, mf):
        for method in ("get_j", "get_k", "get_jk"):
            self.wrap(mf, method, "jk")
        self.wrap(mf, "get_veff", "effective_potential")
        for method in ("nr_rks", "nr_uks"):
            self.wrap(mf._numint, method, "quadrature")
        # Includes conversion to density-variable derivatives, if the backend
        # does it here; explicitly not a bare arithmetic operation count.
        self.wrap(mf._numint, "eval_xc_eff", "xc")

    def record(self):
        return {
            "seconds": dict(self.seconds),
            "calls": dict(self.calls),
            "scope": "Nested inclusive timings; do not sum. XC includes derivative transformation; GPU synchronized instrumentation adds overhead.",
        }
