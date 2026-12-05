"""The OPC UA driver's production ``asyncua`` transport runs.

``delfin/lab/drivers/opcua_lads.py`` has two paths to a device: an injected
transport (what every existing test uses, because it needs no server) and
``_AsyncUaTransport``, the production one. Measured with coverage over
``tests/test_lab_opcua_lads.py`` alone, lines 325-410 of the module -- the
whole session, read, write and watchdog implementation -- were never executed:
84 statements, and only the refusal ``connect`` makes without the extra was
reachable.

The transport needs ``asyncua``, which is an optional extra and absent here.
This file supplies a stand-in module at the lowest level the transport uses
(``asyncua.Client`` and ``asyncua.ua``), so the production code between
``Client(...)`` and the device's nodes executes without the library, a server
or a network. A skip would measure the host; the stand-in measures the code.

The security settings are the part worth measuring: the transport must refuse
an unsigned mode, must send the client's certificate and pin the device's, and
must use the application URI from that certificate. A stand-in ``Client``
records exactly what it was told.
"""

from __future__ import annotations

import datetime
import sys
import types

import pytest

from delfin.lab.drivers import opcua_lads as _opcua
from delfin.lab.drivers.base import DriverError


class _Variant:
    def __init__(self, value, vtype=None):
        self.Value = value
        self.VariantType = vtype


class _DataValue:
    def __init__(self, variant):
        self.Value = variant
        self.SourceTimestamp = datetime.datetime(2026, 12, 4, 12, 0, 0)
        self.ServerTimestamp = None


class _VariantType:
    Double = "Double"
    Float = "Float"
    String = "String"


class _NodeClass:
    Method = "Method"
    Variable = "Variable"


class _Ua:
    VariantType = _VariantType
    NodeClass = _NodeClass
    Variant = _Variant
    DataValue = _DataValue


class _Node:
    """One device node: a variable with a type, or a callable method."""

    def __init__(self, name, value="on", vtype="String", is_method=False,
                 call_result="ok"):
        self.name = name
        self.value = value
        self.vtype = vtype
        self.is_method = is_method
        self.call_result = call_result
        self.written = []

    async def read_data_value(self):
        return _DataValue(_Variant(self.value, self.vtype))

    async def read_node_class(self):
        return _NodeClass.Method if self.is_method else _NodeClass.Variable

    async def read_data_type_as_variant_type(self):
        return self.vtype

    async def write_value(self, data_value):
        self.written.append(data_value.Value.Value)
        self.value = data_value.Value.Value


class _Objects:
    """The device's Objects folder, addressed by ``<ns>:<name>`` browse paths.

    The transport resolves a functional unit with a one-element browse path
    and a channel with a two-element one, both from ``nodes.objects``; the
    stand-in answers both, so a wrong path in the production code fails here
    instead of being papered over.
    """

    def __init__(self, children):
        self._children = children

    async def get_child(self, path):
        names = [part.split(":", 1)[-1] for part in path]
        if len(names) == 1:
            return _FunctionalUnit(names[0], self._children)
        if len(names) == 2:
            return self._children[names[1]]
        raise KeyError(path)


class _FunctionalUnit:
    def __init__(self, name, children):
        self.name = name
        self._children = children

    async def call_method(self, node, value):
        return node.call_result


class _Client:
    """Records the security settings the transport applies."""

    instances: list = []

    def __init__(self, endpoint, timeout=None):
        self.endpoint = endpoint
        self.timeout = timeout
        self.application_uri = None
        self.security_strings = []
        self.user = None
        self.password = None
        self.connected = False
        self.nodes = types.SimpleNamespace(
            objects=_Objects(_Client.children))
        _Client.instances.append(self)

    # the transport calls these synchronously before entering the context
    async def set_security_string(self, value):
        self.security_strings.append(value)

    def set_user(self, name):
        self.user = name

    def set_password(self, value):
        self.password = value

    async def get_namespace_index(self, uri):
        return 3

    async def __aenter__(self):
        self.connected = True
        return self

    async def __aexit__(self, *exc):
        self.connected = False
        return False


def _install_asyncua(monkeypatch, children):
    """Put a stand-in ``asyncua`` in ``sys.modules`` for the transport to import."""
    _Client.children = children
    _Client.instances = []
    module = types.ModuleType("asyncua")
    module.Client = _Client
    module.ua = _Ua
    monkeypatch.setitem(sys.modules, "asyncua", module)
    return module


@pytest.fixture(name="cert_files")
def cert_files_fixture(tmp_path):
    """The client certificate, its key and the device's pinned certificate."""
    cert = tmp_path / "client.pem"
    key = tmp_path / "client.key"
    server = tmp_path / "server.pem"
    cert.write_text("client cert", encoding="utf-8")
    key.write_text("client key", encoding="utf-8")
    server.write_text("server cert", encoding="utf-8")
    import json
    return {"cert": str(cert), "key": str(key), "server_cert": str(server),
            "_json": json.dumps({"cert": str(cert), "key": str(key),
                                 "server_cert": str(server)})}


def test_the_session_applies_the_pinned_secured_connection(cert_files, monkeypatch):
    """``connect`` then any operation really builds a secured ``Client``.

    This is the assertion the existing suite cannot make: with an injected
    transport ``_AsyncUaTransport`` is never constructed, so nothing checks
    that the security string carries the policy, the mode, the client's
    certificate and key, and the device's pinned certificate.
    """
    _install_asyncua(monkeypatch, {"V": _Node("V")})
    transport = _opcua._AsyncUaTransport()
    transport.connect("opc.tcp://192.0.2.20:4840", cert_files["_json"],
                      "SignAndEncrypt", 5.0)

    transport.read("Unit", "V", 5.0)

    assert _Client.instances, "the production transport never built a Client"
    client = _Client.instances[0]
    assert client.endpoint == "opc.tcp://192.0.2.20:4840"
    assert client.timeout == 5.0
    security = client.security_strings[0]
    assert security.startswith("Basic256Sha256,SignAndEncrypt,")
    assert cert_files["cert"] in security and cert_files["key"] in security
    assert cert_files["server_cert"] in security
    assert client.connected is False, "the session was not closed"


def test_a_read_returns_the_devices_value_and_its_timestamp(cert_files, monkeypatch):
    """The value the driver reports is the one the node returned."""
    node = _Node("V", value="42.5", vtype="Double")
    _install_asyncua(monkeypatch, {"V": node})
    transport = _opcua._AsyncUaTransport()
    transport.connect("opc.tcp://192.0.2.20:4840", cert_files["_json"], "Sign", 5.0)

    value, ts = transport.read("Unit", "V", 5.0)

    assert value == "42.5"
    assert ts == datetime.datetime(2026, 12, 4, 12, 0, 0).timestamp()


def test_a_write_converts_to_the_nodes_declared_type(cert_files, monkeypatch):
    """A float setpoint is written as a float, not as the string it came in as."""
    node = _Node("SP", value=0.0, vtype="Double")
    _install_asyncua(monkeypatch, {"SP": node})
    transport = _opcua._AsyncUaTransport()
    transport.connect("opc.tcp://192.0.2.20:4840", cert_files["_json"], "Sign", 5.0)

    receipt = transport.write("Unit", "SP", "150.5", 5.0)

    assert node.written == [150.5]
    assert receipt == "opcua-write-Unit.SP"


def test_a_method_node_is_called_rather_than_written(cert_files, monkeypatch):
    """A method channel goes through ``call_method`` before ``write_value``."""
    node = _Node("Reset", is_method=True, call_result="acknowledged")
    _install_asyncua(monkeypatch, {"Reset": node})
    transport = _opcua._AsyncUaTransport()
    transport.connect("opc.tcp://192.0.2.20:4840", cert_files["_json"], "Sign", 5.0)

    receipt = transport.write("Unit", "Reset", "1", 5.0)

    assert receipt == "acknowledged"
    assert node.written == [], "a method node was written as a variable"


def test_an_unsigned_mode_is_refused_before_any_client_is_built(
        cert_files, monkeypatch):
    """``None`` (no signature, no encryption) never reaches the network."""
    _install_asyncua(monkeypatch, {"V": _Node("V")})
    transport = _opcua._AsyncUaTransport()

    with pytest.raises(DriverError, match="refused"):
        transport.connect("opc.tcp://192.0.2.20:4840", cert_files["_json"], "None", 5.0)

    assert _Client.instances == [], "an unsigned connection was attempted"


def test_a_missing_certificate_field_is_refused(cert_files, monkeypatch):
    """A credential without the device's certificate cannot pin it."""
    _install_asyncua(monkeypatch, {"V": _Node("V")})
    import json
    broken = json.dumps({"cert": cert_files["cert"], "key": cert_files["key"]})
    transport = _opcua._AsyncUaTransport()

    with pytest.raises(DriverError, match="server_cert"):
        transport.connect("opc.tcp://192.0.2.20:4840", broken, "Sign", 5.0)

    assert _Client.instances == []


def test_an_operation_before_connect_is_refused():
    """The transport has no endpoint until ``connect`` sets one."""
    transport = _opcua._AsyncUaTransport()

    with pytest.raises(DriverError, match="before connect"):
        transport.read("Unit", "V", 5.0)


def test_a_failing_operation_is_reported_as_a_driver_error(cert_files, monkeypatch):
    """An exception inside the session must not escape as itself.

    The kernel fails closed on ``DriverError``; anything else would look like
    a bug in DELFIN rather than a device that did not answer.
    """
    class _Broken(_Node):
        async def read_data_value(self):
            raise RuntimeError("device refused the read")

    _install_asyncua(monkeypatch, {"V": _Broken("V")})
    transport = _opcua._AsyncUaTransport()
    transport.connect("opc.tcp://192.0.2.20:4840", cert_files["_json"], "Sign", 5.0)

    with pytest.raises(DriverError, match="RuntimeError"):
        transport.read("Unit", "V", 5.0)


def test_the_driver_reaches_the_transport_without_one_injected(
        cert_files, monkeypatch, tmp_path):
    """The driver, not the test, builds the production transport.

    Every existing case passes ``transport=...`` into ``OpcUaLadsDriver``, so
    ``_default_transport`` is never called on the write path. Here it is, and
    the stand-in client proves the request travelled through it.
    """
    _install_asyncua(monkeypatch, {"V": _Node("V", value="on")})
    from delfin.agent import credentials as _cred
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    import json
    _cred.set_credential(
        "lads", json.dumps({**cert_files, "username": "op",
                            "password": "secret"}), store="file")

    driver = _opcua.OpcUaLadsDriver()
    device = types.SimpleNamespace(
        id="lads1",
        model="Unit",
        address={"endpoint": "opc.tcp://192.0.2.20:4840",
                 "secret_ref": "cred:lads",
                 "functional_unit": "Unit",
                 "security": "Sign",
                 "timeout_s": 5.0},
        reads={},
        writes={},
    )

    class _Channel:
        name = "V"
        unit = None

    device.reads = {"V": _Channel()}
    out = driver.read(device)

    assert _Client.instances, "the driver did not build the production transport"
    client = _Client.instances[0]
    assert client.user == "op", "the credential's username was not applied"
    assert client.password == "secret"
    assert out["V"].value == "on"


def test_the_kernel_builds_the_production_transport_from_the_manifest(
        cert_files, monkeypatch, tmp_path):
    """The product path: a manifest naming ``opcua_lads`` reaches asyncua.

    ``tests/test_lab_opcua_lads.py`` replaces the registry entry with a
    lambda that injects a fake (line 143), so the real driver -- the one the
    kernel builds from a manifest -- is never constructed there. This test
    keeps the registry as the product has it, seeds the credential by
    reference, and drives the kernel: ``Kernel.driver`` ->
    ``drivers.make("opcua_lads")`` -> ``OpcUaLadsDriver()`` ->
    ``_AsyncUaTransport``.
    """
    _install_asyncua(monkeypatch, {"flow": _Node("flow", value=4.5,
                                                 vtype="Double")})
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    monkeypatch.delenv("DELFIN_LAB_MANIFEST", raising=False)
    from delfin.agent import trust_store
    from delfin.agent import credentials as _cred
    trust_store.forget_cached_keys()
    _cred.set_credential("opcua_test", cert_files["_json"], store="file")

    from delfin.lab import manifest, store
    from delfin.lab import safety as _safety
    path = store.manifest_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    from tests.test_lab_opcua_lads import MANIFEST
    path.write_text(MANIFEST, encoding="utf-8")
    _safety.pin(manifest.load(path), by="alice")

    kernel = _safety.Kernel.load()
    reading = kernel.read("pump")

    assert reading["ok"], reading
    assert _Client.instances, "the kernel never built the production transport"
    client = _Client.instances[0]
    assert client.endpoint == "opc.tcp://127.0.0.1:4840"
    assert client.security_strings
    assert "SignAndEncrypt" in client.security_strings[0]
    assert reading["readings"]["flow"]["value"] == 4.5
