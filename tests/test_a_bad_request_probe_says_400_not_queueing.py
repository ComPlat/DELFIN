"""A probe that died on a 400 said "queueing" -- so the user waited it out.

Bug archive P4: the endpoint probe reported 'queueing' for a 400
BadRequestError ("Model not found, Connection closed").
``_REASONS`` in ``delfin/agent/endpoint_probe.py`` had no
``BadRequestError`` entry, and the module's fallback branch -- written for
genuine waits (a timeout, a silent stream) -- announced every unmapped
error as a queue with a ten-minute first-token budget. A 400 is a refusal
of the REQUEST: nothing is queued, and waiting cannot change the answer.
OpenAI-compatible gateways spell model-not-found as a 400 (litellm answers
400 "Model not found" for a name it does not route), so this reading sent
the user waiting on a request the endpoint would never take.

This drives the REAL probe: ``probe_first_token`` against a fake SDK whose
``create`` raises an exception named exactly like the SDK's
``BadRequestError`` (the probe records ``type(exc).__name__``, so the class
NAME is the whole payload ``describe`` sees), then asks ``describe`` what
the dashboard would say.

RED on the base: the base maps no BadRequestError, so the line the base
writes contains "queueing" -- which is the reported bug, asserted by name.
"""

from __future__ import annotations

from delfin.agent import endpoint_probe as ep


class BadRequestError(Exception):
    """Stands in for openai.BadRequestError: the probe stores only the
    class name (``f"{type(exc).__name__}"``), which is all describe reads."""


def _sdk_raising(exc):
    class _Completions:
        def create(self, **kwargs):
            raise exc

    class _Chat:
        completions = _Completions()

    class _SDK:
        chat = _Chat()

    return _SDK()


def test_a_400_bad_request_probe_names_the_rejection_not_a_queue():
    """The reported shape, through the real probe entry point.

    The probe catches every exception and keeps only its class name, so
    this is exactly what the dashboard had to work with on the reported
    run: 'BadRequestError' from a 'Model not found, Connection closed'
    400. The line must say the endpoint REJECTED the request (400 /
    model name) and must not send the user off waiting.
    """
    res = ep.probe_first_token(
        _sdk_raising(BadRequestError(
            "Error code: 400 - {'error': {'message': 'Model not found, "
            "Connection closed'}}")),
        "kit.glm-5.3", timeout_s=5.0)
    assert not res.answered and res.error == "BadRequestError"
    line = ep.describe(res)
    assert "queueing" not in line, (
        f"a 400 was announced as a queue -- the reported bug: {line}")
    low = line.lower()
    assert "400" in line or "rejected" in low, line
    assert "waiting does not help" in low or "pick another" in low, line


def test_an_api_timeout_still_reads_as_a_queue():
    """Control, green on both trees: a real wait keeps the queue reading."""
    line = ep.describe(ep.ProbeResult("m", 60.0, False, "APITimeoutError"))
    assert "queueing" in line


def test_an_unreachable_endpoint_is_still_named_as_one():
    """Control, green on both trees: other mapped reasons are untouched."""
    line = ep.describe(ep.ProbeResult("m", 3.0, False, "APIConnectionError"))
    assert "queueing" not in line and "could not be reached" in line
