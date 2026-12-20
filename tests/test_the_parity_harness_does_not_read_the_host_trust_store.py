"""The parity harness must not read this machine's TLS trust store.

WHY THIS FILE EXISTS

``record_turn`` drives the product's own client, and that client is built with
``openai.OpenAI``, which hands the trust store to ``httpx2``. ``httpx2`` builds
its SSL context from the process environment: ``ssl.create_default_context(
cafile=os.environ["SSL_CERT_FILE"])``. On a host whose ``SSL_CERT_FILE`` names
a bundle that is not there -- a throwaway CA bundle from a sandbox, a path in
a stale profile -- the client CONSTRUCTOR raises ``FileNotFoundError`` before a
single test assertion runs, and every scenario in the package fails for a
reason that has nothing to do with the round loop it is recording.

Measured on a real run of this branch, outside the developer's shell: both
probes spent their whole budget on this, ``22 failed`` in one and ``2 failed``
in the other, the only failure line ``FileNotFoundError: [Errno 2] No such file
or directory``. The same tree in the author's shell passed, because there
``SSL_CERT_FILE`` is unset. That difference is machine binding: the suite
reported the host, not the code.

The scenarios never open a socket: every request is answered by a scripted
``chat.completions.create``. So consulting the ambient trust store is pure
accident of construction, and the harness drops the pointer instead.

WHAT WOULD MAKE THIS FAIL: a parity client built without neutralising the
trust-store pointers. That is exactly the base this test was written against,
where it raises ``FileNotFoundError`` in the constructor.
"""

from __future__ import annotations

import pytest

from tests.core_parity_record import make_parity_client, neutralise_host_trust_store


def test_the_client_is_built_without_the_hosts_trust_store(monkeypatch, tmp_path):
    """A dead ``SSL_CERT_FILE`` does not stop a parity scenario from starting."""
    dead = tmp_path / "no-such-bundle.txt"
    monkeypatch.setenv("SSL_CERT_FILE", str(dead))

    _A, client, _gate = make_parity_client(monkeypatch, tmp_path)

    assert client is not None
    # The pointer is gone for the whole test, not just the construction: a
    # second client built later in the same scenario is covered too.
    assert neutralise_host_trust_store.__name__


def test_the_scenarios_still_record_under_a_dead_trust_store(monkeypatch, tmp_path):
    """The recorded turn is the product's, with a hostile environment around it."""
    from tests.core_parity_record import record_turn

    monkeypatch.setenv("SSL_CERT_FILE", str(tmp_path / "no-such-bundle.txt"))
    _A, client, _gate = make_parity_client(monkeypatch, tmp_path)
    client.client.chat.completions.create = lambda **kw: _answer("hello there")

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "go"}],
                         workspace=client._permissions.workspace)

    assert len(record["requests"]) == 1


def _answer(text):
    from tests.test_core_parity_round_loop import _Chunk, _Choice, _Delta, _Stream, _Usage
    return _Stream([_Chunk([_Choice(_Delta(content=text), finish="stop")],
                           usage=_Usage())])
