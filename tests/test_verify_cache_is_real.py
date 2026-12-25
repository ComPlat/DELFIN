"""B2: the verify cache must actually cache.

require() on the same binary twice must call verify_binary once --
the memo in _VERIFIED short-circuits the probe on the second call.
"""
from delfin import gxtb


def test_require_caches_the_verified_binary(monkeypatch, tmp_path):
    calls = {"n": 0}
    real_verify = gxtb.verify_binary

    def counting_verify(binary, timeout=60.0):
        calls["n"] += 1
        return real_verify(binary, timeout)

    monkeypatch.setattr(gxtb, "verify_binary", counting_verify)
    monkeypatch.setattr(gxtb, "discover", lambda: str(tmp_path / "stub.sh"))
    stub = tmp_path / "stub.sh"
    stub.write_text("#!/bin/sh\ncase \"$*\" in\n  *--gfn\\ 2*) echo \"TOTAL ENERGY -1.0\";;\n  *) echo \"TOTAL ENERGY -2.0\";;\nesac\n")
    stub.chmod(0o755)

    monkeypatch.setenv("DELFIN_GXTB_BINARY", str(stub))
    first = gxtb.require()
    second = gxtb.require()
    assert first == second
    assert calls["n"] == 1
    assert gxtb._VERIFIED.get(str(stub)) is True
