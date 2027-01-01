"""Every test gets its own DELFIN_RUNTIME_DIR, so no 429 leaks to the host.

``rundir.runtime_dir()`` resolves to ``/tmp/delfin-<uid>`` when
``DELFIN_RUNTIME_DIR`` is unset, and the endpoint gate keeps its adaptive
state there (``endpoint_gates/<key>/state.json``) shared by every DELFIN
process of the user.  A test that scripts a 429 without its own runtime dir
wrote into that host directory; the next test in the shard then saw the
halved limit (issue #1323).

Two guards:
* the fixture gives every test a runtime dir inside pytest's own tmp_path;
* a real endpoint-gate write (through ``report_result``) lands under it and
  leaves the host directory as it was.
"""

from __future__ import annotations

from pathlib import Path

from delfin.agent import endpoint_gate as G
from delfin.agent.service import rundir


def test_the_runtime_dir_is_private_and_outside_the_tests_tmp_path(
        tmp_path, tmp_path_factory):
    resolved = rundir.runtime_dir().resolve()
    assert resolved.is_relative_to(tmp_path_factory.getbasetemp().resolve()), (
        f"rundir.runtime_dir() is {resolved}, not under pytest's base temp "
        f"-- a 429 would leak into the host's shared endpoint-gate state")
    assert not resolved.is_relative_to(tmp_path.resolve()), (
        "the runtime dir sits inside the test's own tmp_path, where tests "
        "that list their tmp_path find it")
    assert list(tmp_path.iterdir()) == [], list(tmp_path.iterdir())


def test_a_429_through_report_result_writes_only_under_the_tests_runtime(tmp_path):
    import os

    host = Path("/tmp") / f"delfin-{os.getuid()}" / "endpoint_gates"
    before = sorted(str(p.relative_to(host)) for p in host.rglob("*")) if host.is_dir() else None

    class RateLimitError(Exception):
        status_code = 429

    gate = G.EndpointGate("https://gate.example.org/api/v1", "m")
    assert gate.enabled, "the gate is disabled in this test's private runtime"
    dirpath = gate._dir()
    assert dirpath is not None, "no gate directory under the private runtime"
    assert not dirpath.resolve().is_relative_to(
        (Path("/tmp") / f"delfin-{os.getuid()}").resolve())
    G.report_result(gate, base_url="https://gate.example.org/api/v1", model="m",
                    exception=RateLimitError("429"), first_byte_s=None)

    after = sorted(str(p.relative_to(host)) for p in host.rglob("*")) if host.is_dir() else None
    assert after == before, "the test wrote into the host's shared gate state"
