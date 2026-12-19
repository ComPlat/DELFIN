# SPDX-License-Identifier: MIT
"""A long-running process re-reads a rotated key before counting a failure.

The field case: a long-lived process read its provider key once at start,
the operator rotated the key in the store, and every probe after that was
refused (HTTP 401) -- the loop acted on the refusals as if the provider
were down and lowered its cap twice. A 401 after a rotation says "the key
YOU sent is refused", not "the provider is down", so a caller must re-read
the store once before counting the failure.

Two sites, each driven through its product entry point, with fake keys
only (nothing here ever prints or logs a value):

1. ``doctor.check_kit_toolbox_key_live`` -- the probe that answers "is the
   stored key accepted". Store: key A at the moment the long-lived process
   read it, key B now. The fake endpoint accepts ONLY B. On the base the
   check 401s and reports the stored key refused forever; after the change
   it FORGETS the process's copy through the store module's own
   ``reset_keyring_state`` (a function main already ships), re-reads on
   the 401 and passes on B.

The unchanged-value case and the unreachable/500 cases pass on both base
and branch: the refusal semantics a key that truly died must still get.

The second half of the defect -- the store module answering every process
forever from ``_KR_CACHE`` -- is fixed by ``scratch/key_store_reread.patch``
(the file is on the write deny-list; a person applies it). The forget step
this test pins is exactly what makes that cache stop answering a re-read.
"""
from __future__ import annotations

import importlib
import sys
import types
import urllib.error
import urllib.request

from delfin import doctor

KEY_A = "sk-old-" + "A" * 24
KEY_B = "sk-new-" + "B" * 24


class _Endpoint:
    """``/models`` stand-in that accepts ONLY key B (post-rotation)."""

    def __init__(self):
        self.sent: list[str] = []

    def urlopen(self, request, timeout=None):
        auth = request.get_header("Authorization") or ""
        self.sent.append(auth)
        if auth != f"Bearer {KEY_B}":
            raise urllib.error.HTTPError("u", 401, "Unauthorized", {}, None)

        class _Answer:
            def __enter__(self):
                return self

            def __exit__(self, *a):
                return False

            def read(self):
                return b'{"data": [{"id": "m1"}]}'

        return _Answer()


def _store_stub(monkeypatch, *, rotate: bool = True):
    """Install a stand-in STORE MODULE before doctor reaches for it.

    The real store module is never imported by this suite: the fake keys
    here are then the only key values in play (nothing real can be read
    or logged), and the test runs on any machine -- a read-deny path or a
    locked store cannot make the import itself fail the claim. ``rotate``
    models the operator's action: forgetting the process copy reveals the
    rotated value B (True) or the same refused key (False).
    """
    state = {"stale": True, "forget_ran": False}
    mod = types.ModuleType("delfin.agent.credentials")

    def load(name, *a, **k):
        return KEY_A if state["stale"] else KEY_B

    def reset():
        state["forget_ran"] = True
        if rotate:
            state["stale"] = False   # forgetting the copy reveals the store

    mod.load_credential = load
    mod.reset_keyring_state = reset
    monkeypatch.setitem(sys.modules, "delfin.agent.credentials", mod)
    pkg = importlib.import_module("delfin.agent")
    monkeypatch.setattr(pkg, "credentials", mod, raising=False)
    return state


def test_a_refused_key_is_re_read_from_the_store_before_it_is_counted(monkeypatch):
    """Store rotated A->B, endpoint accepts only B: OK, not 'refused'.

    Input that would make this fail on the base: the base's _key_live
    reports 'the stored key is refused' after ONE 401 and never re-reads
    the store, so the result is MISSING and sent holds exactly one header.
    """
    state = _store_stub(monkeypatch)
    ep = _Endpoint()
    monkeypatch.setattr("urllib.request.urlopen", ep.urlopen)
    out = doctor.check_kit_toolbox_key_live()
    assert state["forget_ran"], (
        "the process kept answering from its own copy: the store's forget "
        "step never ran, so no re-read reached the store")
    assert out.status == doctor.OK, (
        f"the rotated key was not re-read: {out.detail}")
    assert "after re-reading the store" in out.detail
    assert ep.sent == [f"Bearer {KEY_A}", f"Bearer {KEY_B}"], (
        "expected exactly the stale send then the fresh one")
    assert KEY_A not in out.detail and KEY_B not in out.detail


def test_a_key_refused_and_not_rotated_stays_refused(monkeypatch):
    """Nothing was rotated: re-reading gives the same refused key back.

    The retry must not re-send an unchanged value, and the answer stays
    the refusal with its fix hint. This passes on the base too -- it is
    the 'unchanged semantics' half, not the new behaviour.
    """
    _store_stub(monkeypatch, rotate=False)
    ep = _Endpoint()                  # accepts only B; A stays refused
    monkeypatch.setattr("urllib.request.urlopen", ep.urlopen)
    out = doctor.check_kit_toolbox_key_live()
    assert out.status != doctor.OK
    assert "401" in out.detail and "refused" in out.detail
    assert ep.sent == [f"Bearer {KEY_A}"], "an unchanged key was re-sent"


def test_unreachable_is_still_not_reported_as_refused(monkeypatch):
    """CONTROL, green on base and branch: unreachable != refused.

    A 401-retry that swallowed OSErrors too would flip this; it must not.
    """
    _store_stub(monkeypatch, rotate=False)

    def _down(*a, **k):
        raise OSError("network unreachable")

    monkeypatch.setattr("urllib.request.urlopen", _down)
    out = doctor.check_kit_toolbox_key_live()
    assert "refused" not in out.detail
    assert "says nothing about the key" in (out.fix_hint or "")


def test_a_rotated_key_is_picked_up_through_the_doctors_own_reader(monkeypatch):
    """Rotation driven through doctor._stored_key alone (no store import).

    This is the site every long-lived loop shares: doctor reads its key
    through ``_stored_key``. Here the reader answers A on the first pass
    (what the process read at start) and B afterwards (the rotated store).
    On the base the probe sends A once, 401s, and reports the stored key
    REFUSED -- exactly counting a healthy provider down -- so this is red
    there for that reason; after the change it re-reads and passes on B.
    """
    reads = {"n": 0}

    def fake_reader(name):
        reads["n"] += 1
        return KEY_A if reads["n"] == 1 else KEY_B

    monkeypatch.setattr(doctor, "_stored_key", fake_reader)
    ep = _Endpoint()                      # accepts only B
    monkeypatch.setattr("urllib.request.urlopen", ep.urlopen)
    out = doctor.check_kit_toolbox_key_live()
    assert out.status == doctor.OK, out.detail
    assert ep.sent == [f"Bearer {KEY_A}", f"Bearer {KEY_B}"]


def test_the_refusal_path_forgets_the_process_copy_before_re_reading(monkeypatch):
    """The re-read must go through the store module's forget step.

    Without it a real store answers again from ``_KR_CACHE`` and the
    retry re-sends the same refused key. On the base no forget step runs
    at all after a 401 (there is no retry), so ``forget_ran`` stays False
    and this is red there; the doctor calls the function the store module
    already ships (``reset_keyring_state``), so no patch is needed here.
    """
    state = _store_stub(monkeypatch)
    ep = _Endpoint()
    monkeypatch.setattr("urllib.request.urlopen", ep.urlopen)
    doctor.check_kit_toolbox_key_live()
    assert state["forget_ran"], (
        "the 401 path never forgot the process's copy: the re-read could "
        "not have reached the store")


def test_the_model_answer_probe_also_rereads_a_rotated_key(monkeypatch):
    """Second 401 site: check_model_answers_live sends one prompt.

    Same rotation, same fake endpoint accepting only B, driven through the
    public check. On the base this check returns "the stored key is
    refused" after one request with A; after the change it re-reads and
    the model answers. The endpoint here must answer like a chat endpoint
    (usage.prompt_tokens > 0), or the test would prove the fake works
    instead of the product.
    """
    state = _store_stub(monkeypatch)
    sent = []

    class _ChatAnswer:
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def read(self):
            return (b'{"choices": [{"message": {"content": "OK"}}],'
                    b' "usage": {"prompt_tokens": 7}}')

    def urlopen(request, timeout=None):
        auth = request.get_header("Authorization")
        sent.append(auth)
        if auth == f"Bearer {KEY_B}":
            return _ChatAnswer()
        raise urllib.error.HTTPError("u", 401, "Unauthorized", {}, None)

    monkeypatch.setattr("urllib.request.urlopen", urlopen)
    out = doctor.check_model_answers_live("blablador", "some-model")
    assert out.status == doctor.OK, out.detail
    assert "answers" in out.detail
    assert sent == [f"Bearer {KEY_A}", f"Bearer {KEY_B}"]
    assert state["forget_ran"]


def test_a_non_401_answer_never_touches_the_store(monkeypatch):
    """Only an AUTH refusal earns a re-read: a 500 stays a 500.

    A mutant that retried every HTTPError would flip the detail or call
    the forget step here; neither may happen.
    """
    state = _store_stub(monkeypatch, rotate=False)
    sent = []

    def _500(request, timeout=None):
        sent.append(request.get_header("Authorization"))
        raise urllib.error.HTTPError("u", 500, "Server Error", {}, None)

    monkeypatch.setattr("urllib.request.urlopen", _500)
    out = doctor.check_kit_toolbox_key_live()
    assert "HTTP 500" in out.detail
    assert not state["forget_ran"] and len(sent) == 1


def test_the_model_answer_probe_reports_a_non_auth_failure_as_itself(monkeypatch):
    """A 500 from the chat endpoint is a server answer, not a refused key.

    On the base this check returns "the server answered HTTP 500" -- pinning
    that answer is the regression guard: the rotation change once let the
    HTTPError escape the 401 branch unhandled (UnboundLocalError on data).
    """
    _store_stub(monkeypatch, rotate=False)
    sent = []

    def _500(request, timeout=None):
        sent.append(request.get_header("Authorization"))
        raise urllib.error.HTTPError("u", 500, "Server Error", {}, None)

    monkeypatch.setattr("urllib.request.urlopen", _500)
    out = doctor.check_model_answers_live("blablador", "some-model")
    assert out.status == doctor.MISSING
    assert "the server answered HTTP 500" in out.detail
    assert "refused" not in out.detail
    assert len(sent) == 1


def test_a_rotated_key_that_then_answers_500_is_not_reported_as_refused(monkeypatch):
    """The retry after a rotation can fail with another HTTP status.

    Store rotated A->B; the endpoint 401s on A and 500s on B. The answer must
    be the 500 the server sent -- not "the stored key is refused" and not an
    escaping HTTPError. On the base the first 401 is reported as refused
    after one request, so this is red there for that reason.
    """
    _store_stub(monkeypatch)
    sent = []

    def urlopen(request, timeout=None):
        auth = request.get_header("Authorization")
        sent.append(auth)
        if auth == f"Bearer {KEY_A}":
            raise urllib.error.HTTPError("u", 401, "Unauthorized", {}, None)
        raise urllib.error.HTTPError("u", 500, "Server Error", {}, None)

    monkeypatch.setattr("urllib.request.urlopen", urlopen)
    out = doctor.check_model_answers_live("blablador", "some-model")
    assert out.status == doctor.MISSING
    assert "the server answered HTTP 500" in out.detail
    assert "refused" not in out.detail
    assert sent == [f"Bearer {KEY_A}", f"Bearer {KEY_B}"]


def test_a_retry_that_hits_500_reports_the_servers_status(monkeypatch):
    """The retry's own HTTP status is what the answer reports.

    Review item 2: the fresh-key retry in ``_key_live`` raised into a bare
    ``except Exception: pass``, and the answer fell through to the ORIGINAL
    401 wording -- a fresh-key HTTP 500 was reported as "the stored key is
    refused by the server (HTTP 401)". A 500 on the rotated key says the
    server is failing, not that the stored key is refused; the answer must
    carry the status the server sent. Driven through the public check
    ``check_kit_toolbox_key_live`` (the wrapper ``delfin-agent doctor
    --live`` calls). On the pre-fix tree this is red: the answer names the
    stored key refused with the original 401 instead of the server's 500.
    """
    _store_stub(monkeypatch, rotate=True)
    sent = []

    def urlopen(request, timeout=None):
        auth = request.get_header("Authorization")
        sent.append(auth)
        if auth == f"Bearer {KEY_A}":
            raise urllib.error.HTTPError("u", 401, "Unauthorized", {}, None)
        raise urllib.error.HTTPError("u", 500, "Server Error", {}, None)

    monkeypatch.setattr("urllib.request.urlopen", urlopen)
    out = doctor.check_kit_toolbox_key_live()
    assert out.status == doctor.MISSING
    assert "the server answered HTTP 500" in out.detail, out.detail
    assert "refused" not in out.detail
    assert sent == [f"Bearer {KEY_A}", f"Bearer {KEY_B}"], (
        "expected the stale send then the fresh one")
