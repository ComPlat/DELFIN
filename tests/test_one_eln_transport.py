"""The ELN has ONE transport: the client's, and nothing else sends.

Two halves of one guarantee, each measured on the tree rather than promised
in a docstring:

1. ``delfin/lab/chemotion.py`` -- the exporter that turns a finished run
   record into ELN requests -- DEFINES NO SENDER AND HOLDS NO TRANSPORT. It
   used to carry ``upload()``, ``_urlopen()``, ``_is_loopback()`` and
   ``_multipart_body()`` beside the request sequence: a second HTTP sender,
   with a ``confirm=True`` flag standing where an approval belongs. The
   product's own route (``delfin-agent lab upload`` -> ``delfin.lab.eln_upload``
   -> ``eln_api.Client.send_approved``) never reached it, and the two
   sequences disagreed: of the 18 requests ``upload()`` would have sent for one
   finished run, the approved route refuses 17 -- the reaction, the samples and
   every attachment step -- because no capture established their bodies
   (``eln_api.UNVERIFIED``).

2. Inside ``delfin/lab``, the ONLY function that puts an ELN request on the
   wire is ``eln_api._urlopen_send``. So every property of that one transport
   -- the ``http_proxy``-honouring split for remote hosts against a proxy-free
   opener for a loopback fake, the per-request timeout the client passes, an
   ``HTTPError`` answered with the server's own status instead of a raise, and
   an address shown only through ``display_url`` so a credential pasted into a
   URL cannot reach a message -- is inherited by construction: there is no
   second copy of them that could drift.

``delfin/lab/drivers/`` is out of scope and named as such: those are device
transports (a lab module's HTTP or MQTT endpoint), a different boundary from
the ELN's API, and they are not what this package is about.

RED on the base (measured there, scratch/PR.md): the scan finds TWO transports,
``chemotion._urlopen`` and ``eln_api._urlopen_send``, the exporter-definition
test names the four definitions above, and driving both transports with a URL
carrying a credential shows the exporter's copy putting that credential into its
error message while the client's does not.
"""

from __future__ import annotations

import ast
import inspect
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
LAB = ROOT / "delfin" / "lab"

#: The exporter whose sequence the product builds its upload from. It says what
#: would be sent; it must not be able to send it.
EXPORTER = LAB / "chemotion.py"

#: Names a sender has worn in this module. A reappearance under one of them is
#: the second transport coming back, which is what this file exists to catch.
SENDER_NAMES = ("upload", "_urlopen", "_is_loopback", "_multipart_body")

#: The one transport an ELN request may travel on: (file, function).
THE_TRANSPORT = ("eln_api.py", "_urlopen_send")


def _eln_modules() -> list[Path]:
    """Top-level ``delfin/lab`` modules -- the ELN side, not the drivers."""
    return sorted(p for p in LAB.glob("*.py") if p.name != "__init__.py")


def _network_calls(node: ast.AST) -> list[str]:
    """The connection-opening calls ``node``'s own body makes, by name.

    A CALL, not an import: ``urllib.parse`` is a URL parser and importing it
    is not sending anything, so counting imports would call every function
    that splits a URL a transport (measured: it did, and ``_is_loopback`` came
    out as one on the base tree).
    """
    found = []
    for sub in ast.walk(node):
        if not isinstance(sub, ast.Call):
            continue
        func = sub.func
        if isinstance(func, ast.Name):
            if func.id in ("urlopen", "build_opener", "HTTPConnection",
                           "HTTPSConnection", "create_connection"):
                found.append(func.id)
            continue
        if not isinstance(func, ast.Attribute):
            continue
        if func.attr in ("urlopen", "build_opener", "HTTPConnection",
                         "HTTPSConnection", "create_connection"):
            found.append(func.attr)
        elif func.attr == "open":
            # Only an opendir-style opener: ``(opener or urllib.request).open``.
            # A file's ``open`` is a bare name and never counted -- measured on
            # the base tree, where counting every ``open`` called
            # ``_load_workflow`` a transport.
            receiver = ast.unparse(func.value).lower()
            if "opener" in receiver or "urllib" in receiver:
                found.append(func.attr)
    return found


def _transports() -> list[tuple[str, str, object]]:
    """``(file, function, callable)`` for every function that sends a request.

    Read from the source, so a NEW transport in any module here is found even
    though nothing in this file names it.
    """
    import importlib

    out = []
    for path in _eln_modules():
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in tree.body:
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            if not _network_calls(node):
                continue
            module = importlib.import_module(f"delfin.lab.{path.stem}")
            out.append((path.name, node.name, getattr(module, node.name)))
    return out


# ---------------------------------------------------------------------------
# 1. The exporter says what would be sent; it cannot send
# ---------------------------------------------------------------------------

def test_the_exporter_defines_no_sender_and_no_transport():
    """No sender, no transport and no loopback split in ``chemotion.py``.

    Fails, naming them, while any of ``SENDER_NAMES`` is still defined there or
    while the module reaches for ``urllib.request`` itself: either one is a
    second transport, and a second copy of the proxy split, the timeout and the
    address redaction drifts from the one the client keeps.
    """
    source = EXPORTER.read_text(encoding="utf-8")
    tree = ast.parse(source)

    defined = [n.name for n in ast.walk(tree)
               if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))
               and n.name in SENDER_NAMES]
    assert not defined, (
        "delfin/lab/chemotion.py sends ELN requests itself again "
        f"({sorted(defined)}); the one transport is "
        f"{THE_TRANSPORT[0]}.{THE_TRANSPORT[1]}")

    network = _network_calls(tree)
    assert not network, (
        "delfin/lab/chemotion.py reaches for the network itself again "
        f"({sorted(set(network))}); it must only describe what WOULD be sent")

    # And the shape it does keep: a sequence of requests and a dry run.
    for kept in ("request_sequence", "dry_run"):
        assert kept in source, f"{kept} is gone, not just the sender"


def test_the_eln_packages_only_transport_is_the_clients():
    """One function in ``delfin/lab`` puts an ELN request on the wire.

    The set is compared exactly, so a second transport fails here by its
    module and name rather than by a count.
    """
    found = sorted((f, n) for f, n, _ in _transports())
    assert found == [THE_TRANSPORT], (
        "the ELN modules must have exactly one transport, "
        f"{THE_TRANSPORT[0]}.{THE_TRANSPORT[1]}: a second one is a second "
        "copy of the proxy split, the timeout and the address redaction, and "
        f"it drifts. Measured {found}")

    # The transport the client actually uses is that function, not a copy.
    from delfin.lab import eln_api
    client = eln_api.Client("http://127.0.0.1:9", lambda name: "")
    assert client._transport is eln_api._urlopen_send


# ---------------------------------------------------------------------------
# 2. The one transport keeps the address's credential out of its messages
# ---------------------------------------------------------------------------

class _Refused(OSError):
    """What a closed local port raises: a URLError with no URL in it."""


def _drive(fn, url):
    """Call one transport with the arguments its own signature declares.

    The kwargs are looked up BY NAME from the parameters the function lists, so
    a transport with a different arity is still driven rather than skipped;
    what the transports agree on is the request, not the signature.
    """
    kwargs = {"method": "GET", "url": url, "body": None, "headers": {},
              "timeout": 5.0}
    params = inspect.signature(fn).parameters
    args = {name: kwargs[name] for name in params
            if name in kwargs and params[name].kind
            is not inspect.Parameter.KEYWORD_ONLY}
    if not args:
        pytest.fail(f"{fn.__qualname__} takes no request arguments: {list(params)}")
    return fn(**args)


def test_no_eln_transport_puts_a_urls_credential_in_its_message(monkeypatch):
    """A credential pasted into the address must not reach an error message.

    Driven for EVERY transport the scan above finds, with the same loopback URL
    and no socket opened: ``urlopen`` and ``build_opener`` are replaced by a
    refusal, because the question is what the transport does with the URL while
    it fails, not whether this machine has a network.

    The control is in the same run: the client's own transport is one of the
    driven set and passes both before and after the exporter's copy is gone, so
    a red result points at the copy rather than at the test.
    """
    import urllib.error
    import urllib.request

    def refuse(*_a, **_k):
        raise urllib.error.URLError(_Refused("connection refused"))

    monkeypatch.setattr(urllib.request, "urlopen", refuse)
    monkeypatch.setattr(urllib.request, "build_opener", refuse)

    marker = "pw_marker_do_not_print"
    url = f"http://user:{marker}@127.0.0.1:9/api/v1/samples"

    leaked = []
    for filename, name, fn in _transports():
        try:
            _drive(fn, url)
        except Exception as exc:                       # noqa: BLE001 - the message IS the subject
            if marker in str(exc):
                leaked.append(f"{filename}.{name}: {str(exc)[:120]}")
        else:
            pytest.fail(f"{filename}.{name} did not fail on a closed port")

    assert not leaked, (
        "an ELN transport puts the address's credential into its error "
        f"message: {leaked}. eln_api.display_url is the only way an address "
        "may reach a message")

    # The control: the client's transport was in the driven set, and clean.
    assert ("eln_api.py", "_urlopen_send") in {(f, n) for f, n, _ in _transports()}
