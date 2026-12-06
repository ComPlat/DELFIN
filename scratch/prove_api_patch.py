"""Prove scratch/api_client.py.patch's own code, without editing delfin/.

api_client.py is on the self-modification guard, so this session may not write
it. The patch's code is measured on a copy: the committed module with the patch
applied, loaded as a module, and its new functions exercised directly. A person
applies the real patch in review.

Run: ``PYTHONPATH=. python3 scratch/prove_api_patch.py``
"""
from __future__ import annotations

import importlib.util
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
TARGET = "delfin/agent/api_client.py"
PATCH = ROOT / "scratch" / "api_client.py.patch"
STAGE = ROOT / "scratch" / "_patched_api"


def stage() -> pathlib.Path:
    dst = STAGE / "delfin" / "agent" / "api_client.py"
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text((ROOT / TARGET).read_text())
    r = subprocess.run(["patch", "-p1", "--no-backup-if-mismatch", "-i", str(PATCH)],
                       cwd=STAGE, capture_output=True, text=True)
    if r.returncode != 0:
        print("PATCH DID NOT APPLY:", r.stdout, r.stderr)
        raise SystemExit(2)
    return dst


def load(path: pathlib.Path):
    """Load the patched copy as ``delfin.agent.api_client`` for this process.

    The module's own imports are relative, so the package it belongs to must
    be the real one: the copy is executed with the real package as its parent,
    which is exactly what a person's applied patch would be.
    """
    import delfin.agent as pkg
    spec = importlib.util.spec_from_file_location(
        "delfin.agent.api_client", path,
        submodule_search_locations=None)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["delfin.agent.api_client"] = mod
    pkg.api_client = mod
    spec.loader.exec_module(mod)
    return mod


class Perms:
    classifier_runner = staticmethod(lambda prompt, model: "ALLOW")

    def __init__(self):
        self.classifier_health = {}


def main() -> int:
    A = load(stage())
    print("loaded:", A.__file__)
    bad = 0

    def check(label, got, want):
        nonlocal bad
        ok = got == want
        bad += 0 if ok else 1
        print(f"  {'OK  ' if ok else 'FAIL'} {label:44} -> {got!r}")

    p = Perms()
    for shape in ("timeout", "timeout", "latched", "429", "empty"):
        A._watcher_outage(p, shape)
    check("counts by shape", A.watcher_outage_counts(p),
          {"timeout": 2, "latched": 1, "429": 1, "empty": 1})
    check("fresh session counts nothing", A.watcher_outage_counts(Perms()), {})

    q = Perms()
    A._watcher_outage(q, "something-new")
    check("unknown shape still counted",
          A.watcher_outage_counts(q).get("something-new"), 1)

    class RateLimited(Exception):
        status_code = 429

    check("429 shape", A._watcher_failure_shape(RateLimited("slow")), "429")
    check("429 still retried",
          A._classifier_retry_delay(RateLimited("slow")) is not None, True)

    class Timeout(Exception):
        pass

    check("timeout shape", A._watcher_failure_shape(Timeout("no verdict")),
          "timeout")
    check("latched shape", A._watcher_failure_shape(Timeout("latched")),
          "latched")

    from delfin.agent import security_events
    check("kind is labelled",
          "classifier_outage" in security_events.known_kinds(), True)
    security_events.clear()
    A._watcher_outage(Perms(), "429")
    check("event recorded",
          "classifier_outage" in [e.kind for e in security_events.recent(5)],
          True)

    line = A.watcher_status_line(p)
    print("  status line:", line)
    check("status line names the counts", "OUTAGE" in line, True)
    check("status line names the shapes",
          "timeout 2" in line.replace("=", " "), True)
    check("no outage -> no OUTAGE", "OUTAGE" in A.watcher_status_line(Perms()),
          False)
    a, b = Perms(), Perms()
    A._watcher_outage(a, "timeout")
    check("sessions do not share counts", A.watcher_outage_counts(b), {})

    print("\nfailures:", bad)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
