"""The parity recorder must leave the tool executor exactly as it found it.

WHY THIS FILE EXISTS

Two harnesses record the same round loop, and both wrap the one door every
tool call enters, ``_DocToolExecutor.execute``. Arm a2's recorder
(``tests/core_parity_record.py``) took the method off the executor SINGLETON
and put its spy there with a plain assignment. Its "restore" assigned the
original back -- which is not a restore: ``execute`` lives on the executor's
CLASS, so the assignment left an INSTANCE attribute that shadows the class
method permanently, and the next harness to run in the same process
(``tests/_core_parity_support.py``, which wraps the CLASS method) was never
called at all. Its snapshot recorded zero tool calls while the product
dispatched them happily, so the failure looked like a behaviour change in the
loop rather than a recorder that had colonised the object it was watching.

Measured on the merged branch before the fix: with
``tests/test_core_parity_round_loop.py`` run first, six of arm a1's eleven
tests went red, the diff being ``-`` the whole ``tool_calls`` list against
``+[]``. Each of those six passes on its own -- an order dependency is exactly
the thing a per-file run cannot see.

WHAT WOULD MAKE THIS FAIL: a recorder that assigns the class method onto the
instance and puts it back by assignment instead of deleting what it added.
That is the input this test names, and it is the bug this test was written
after.
"""

from __future__ import annotations

from tests.core_parity_record import record_turn
from tests.test_core_parity_round_loop import _Script
from tests.test_the_round_loop_releases_the_endpoint_gate_on_every_exit_path import (
    _make_client)


def test_recording_a_turn_leaves_no_instance_execute_on_the_executor(
        monkeypatch, tmp_path):
    """After a recorded turn, ``execute`` is found on the CLASS, not the object.

    A spy that wants to watch dispatch may wrap the method, but it has to put
    back WHAT IT TOOK: the singleton never owned the attribute, so owning it
    afterwards is a change to the product that outlives the test. Checked on
    the instance dict, which is what attribute lookup consults first.
    """
    import delfin.agent.api_client as ac

    executor = ac._doc_executor
    assert "execute" not in executor.__dict__, (
        "precondition broken: the executor already owns an instance 'execute' "
        "before this test ran, so the leak this test guards would be "
        "invisible here. Find who leaked it instead of trusting the result.")

    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    monkeypatch.setattr(ac._doc_executor, "_ensure_loaded", lambda: True)
    client.client.chat.completions.create = (
        _Script().calls(("read_file", {"path": "a.txt"})).answer("done"))

    doc = record_turn(client=client, system="sys",
                      messages=[{"role": "user", "content": "go"}],
                      workspace=client._permissions.workspace,
                      spy_dispatch=True)

    # The spy really watched: the guard below would pass on a recorder that
    # never wrapped anything at all.
    assert [d["name"] for d in doc["dispatches"]] == ["read_file"], doc
    assert "execute" not in executor.__dict__, (
        "the recorder left an instance attribute 'execute' on the singleton "
        "executor. It shadows the class method for every later test in the "
        "process, so a class-level wrapper is bypassed and records nothing.")


def test_a_later_class_level_wrapper_still_sees_the_dispatch(
        monkeypatch, tmp_path):
    """The behaviour the leak broke, stated directly: wrap the CLASS method
    after a recorded turn and it must still be the one the loop calls.

    This is the second harness's technique, isolated. Red with the leak: the
    stale instance attribute wins the lookup and the class wrapper is skipped,
    so ``seen`` stays empty even though the call was dispatched.
    """
    import delfin.agent.api_client as ac

    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    monkeypatch.setattr(ac._doc_executor, "_ensure_loaded", lambda: True)
    # A RECORDED turn that calls no tool: it still runs the recorder's wrap
    # and restore of execute -- the leak happens whether or not a call goes
    # through -- but it cannot pollute ``seen`` below with its own dispatch.
    client.client.chat.completions.create = _Script().answer("nothing yet")
    record_turn(client=client, system="sys",
                messages=[{"role": "user", "content": "go"}],
                workspace=client._permissions.workspace, spy_dispatch=True)

    seen: list[str] = []
    real_execute = ac._DocToolExecutor.execute

    def _spy(self, name, arguments, *a, **k):
        seen.append(str(name))
        return real_execute(self, name, arguments, *a, **k)

    ac._DocToolExecutor.execute = _spy
    try:
        client.client.chat.completions.create = (
            _Script().calls(("read_file", {"path": "a.txt"})).answer("done"))
        for _ in client.stream_message("sys",
                                       [{"role": "user", "content": "more"}]):
            pass
        assert seen == ["read_file"], (
            f"a class-level wrapper recorded {seen!r} after a recorded turn; "
            "an instance attribute left behind by the recorder shadowed it, "
            "so the harness saw no dispatch while the product dispatched one")
    finally:
        ac._DocToolExecutor.execute = real_execute
