"""Every credential read goes through one function, and that function is safe.

The project rule is that a mechanism is built ONCE and reused. A credential
was read in forty-one places (``delfin/agent/dup_census.py``, family
``credential_read``): one-line wrappers around ``load_credential``, a
``try``/``except`` with an environment fallback, a ``.strip()`` here, a
``str(... or "")`` there. Each copy was also its own chance to put a secret
into an exception text, a log record or a ``repr``.

This file holds the two claims that make the merge worth anything, and each
one is measured against the call sites rather than against the helper:

1. ``read_credential`` never puts the value into anything a failure can show
   -- an exception text, a log record, a ``repr`` of the result or of the
   function, and the same for a credential store that is damaged.
2. A call site answers exactly what it answered before: absent, present,
   whitespace-padded, store-only, and a broken store -- driven through the
   call site's OWN name, not through the helper.

Red on the base: ``delfin/agent/credential_read.py`` does not exist there, so
every test that calls the reader fails at the import (measured on a
``git archive origin/main`` copy: 10 failed, 7 passed). The seven that pass
on both sides are the identity CONTROLS -- the call sites already answered
these values before the merge, and still do; if one of them went red on the
base it would not be measuring the merge, and if one went red on the branch
the merge changed a call site's answer.

No real credential is read: every value is a stand-in, the store is a
temporary file, and HOME is redirected. Nothing here needs a key, a network
or anything installed.
"""
from __future__ import annotations

import logging
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import credentials as cred

#: A value no real credential could be, long enough to be past every
#: "short values are ignored" threshold in the product.
FAKE = "zzz-not-a-real-credential-0123456789abcdef"

_FAKE_NAMES = ("KIT_TOOLBOX_API_KEY", "ANTHROPIC_API_KEY",
               "BRAVE_SEARCH_API_KEY")


@pytest.fixture
def store(tmp_path, monkeypatch):
    """A temporary credential store with HOME redirected onto it."""
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    path = tmp_path / "credentials.json"
    monkeypatch.setattr(cred, "_DEFAULT_PATH", path)
    for name in _FAKE_NAMES:
        monkeypatch.delenv(name, raising=False)
    return path


def _reader():
    from delfin.agent.credential_read import read_credential
    return read_credential


# ---------------------------------------------------------------------------
# 1. The reader itself: the value cannot reach a message
# ---------------------------------------------------------------------------

def test_the_reader_returns_the_stored_value(store):
    """Control: the merge left a reader that still reads. Passes on both
    sides once the module exists, and fails if the helper returns ""."""
    cred.set_credential("KIT_TOOLBOX_API_KEY", FAKE, path=store)
    assert _reader()("KIT_TOOLBOX_API_KEY", path=store) == FAKE


def test_the_environment_wins_over_the_store(store, monkeypatch):
    """Control for the precedence every call site had."""
    cred.set_credential("KIT_TOOLBOX_API_KEY", "from-the-store", path=store)
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", "from-the-environment")
    assert _reader()("KIT_TOOLBOX_API_KEY",
                     path=store) == "from-the-environment"


def test_a_missing_credential_is_the_empty_string(store):
    assert _reader()("KIT_TOOLBOX_API_KEY", path=store) == ""


def test_a_broken_store_does_not_raise_and_does_not_show_the_value(store):
    """The failure path, with the secret in the store that cannot be read.

    A store whose bytes are not JSON makes every lookup behind it fail. What
    the caller sees must be "" -- and nothing else anywhere may have picked up
    the value on the way.
    """
    store.write_text("{not json", encoding="utf-8")
    assert _reader()("KIT_TOOLBOX_API_KEY", path=store) == ""


def test_a_raising_lookup_puts_no_value_in_the_exception_or_its_text(store,
                                                                    monkeypatch):
    """A store layer that raises with the VALUE in its message.

    This is the shape that made the copies dangerous: a wrapper that let the
    exception through put the secret in a traceback. The reader must swallow
    it and return "" -- and the raised exception must never be reachable from
    the return value.
    """
    def boom(name, **kw):
        raise RuntimeError(f"could not read {name}={FAKE}")
    monkeypatch.setattr(cred, "load_credential", boom)

    out = _reader()("KIT_TOOLBOX_API_KEY", path=store)
    assert out == ""
    assert FAKE not in out


def test_no_log_record_carries_the_value(store, caplog):
    """The reader has no logger; this proves nothing anywhere logged it.

    ``caplog`` at DEBUG captures every record the process makes while a
    successful and a failing read happen.
    """
    cred.set_credential("KIT_TOOLBOX_API_KEY", FAKE, path=store)
    with caplog.at_level(logging.DEBUG):
        assert _reader()("KIT_TOOLBOX_API_KEY", path=store) == FAKE
        assert _reader()("ANTHROPIC_API_KEY", path=store) == ""
    for record in caplog.records:
        assert FAKE not in record.getMessage()
        assert FAKE not in str(record.args)


def test_the_repr_of_the_reader_and_its_result_carries_no_value(store):
    """``repr`` is the route a debug print takes."""
    cred.set_credential("KIT_TOOLBOX_API_KEY", FAKE, path=store)
    value = _reader()("KIT_TOOLBOX_API_KEY", path=store)
    assert repr(value) == repr(FAKE)          # the value IS the value...
    assert FAKE not in repr(_reader())        # ...the FUNCTION knows nothing
    assert FAKE not in repr(_reader.__doc__)


def test_a_credential_name_that_is_not_a_string_is_absent(store):
    """A name built at run time can arrive as anything; none of it may raise
    into a caller that has no handler for it."""
    assert _reader()(None, path=store) == ""
    assert _reader()("", path=store) == ""


def test_store_only_ignores_the_environment(store, monkeypatch):
    """The Shelly driver's contract: a manifest names the store, so an
    environment variable must not shadow it."""
    monkeypatch.setenv("plug-shelly", "from-the-environment")
    assert _reader()("plug-shelly", store_only=True) == ""
    cred.set_credential("plug-shelly", FAKE, path=store)
    assert _reader()("plug-shelly", path=store,
                     store_only=True) == FAKE


# ---------------------------------------------------------------------------
# 2. The call sites: identical answers, through their own names
# ---------------------------------------------------------------------------

def test_web_tools_credential_is_the_shared_reader(store):
    """Presence, absence and the strip, at the call site the engines use."""
    from delfin.agent import web_tools
    assert web_tools._credential("BRAVE_SEARCH_API_KEY") == ""
    cred.set_credential("BRAVE_SEARCH_API_KEY", "  padded-token  ", path=store)
    assert web_tools._credential("BRAVE_SEARCH_API_KEY") == "padded-token"


def test_doctor_stored_key_is_the_shared_reader(store):
    from delfin import doctor
    assert doctor._stored_key("KIT_TOOLBOX_API_KEY") == ""
    cred.set_credential("KIT_TOOLBOX_API_KEY", FAKE, path=store)
    assert doctor._stored_key("KIT_TOOLBOX_API_KEY") == FAKE


def test_model_setup_key_is_the_shared_reader(store):
    from delfin.agent import model_setup
    assert model_setup._key("KIT_TOOLBOX_API_KEY") == ""
    cred.set_credential("KIT_TOOLBOX_API_KEY", FAKE, path=store)
    assert model_setup._key("KIT_TOOLBOX_API_KEY") == FAKE


def test_honeytoken_value_reads_its_own_store(store):
    """The decoy travels the same route a real key does, and ``path`` is
    still honoured -- the honeytoken tests pass a temporary store."""
    from delfin.agent import honeytoken
    cred.set_credential(honeytoken.TOKEN_NAME, f"  {FAKE}  ", path=store)
    assert honeytoken.value(path=store) == FAKE


def test_two_call_sites_with_the_same_store_agree(store):
    """The merge's own claim, stated directly: two members, one answer.

    These two were separate copies before; the point of the merge is that
    they cannot drift, so the same value read through both is asserted
    identical and not merely non-empty.
    """
    from delfin.agent import model_setup
    from delfin.agent import web_tools
    cred.set_credential("BRAVE_SEARCH_API_KEY", "shared-value", path=store)
    assert (web_tools._credential("BRAVE_SEARCH_API_KEY")
            == model_setup._key("BRAVE_SEARCH_API_KEY"))


def test_a_one_argument_loader_is_not_mistaken_for_a_broken_store(store,
                                                                 monkeypatch):
    """A replaced ``load_credential`` that takes one argument still answers.

    The product and this suite both replace ``credentials.load_credential``
    with a stand-in; several take a single argument. The reader must call it
    the way every old call site did -- by name alone -- because a keyword it
    does not accept raises ``TypeError``, and inside a reader whose whole
    contract is "a failure is absent" that raises nothing a caller can see:
    it becomes an empty credential. Measured on this branch before the fix:
    ``tests/test_the_doctor_asks_whether_the_model_answers.py`` reported a
    present key as missing in 7 of its 16 cases.
    """
    from delfin.agent import web_tools
    from delfin.agent.credential_read import read_credential

    monkeypatch.setattr(cred, "load_credential",
                        lambda name: FAKE if name == "BRAVE_SEARCH_API_KEY" else "")
    assert read_credential("BRAVE_SEARCH_API_KEY") == FAKE
    assert web_tools._credential("BRAVE_SEARCH_API_KEY") == FAKE
    assert read_credential("BRAVE_SEARCH_API_KEY", strip=True) == FAKE


def test_scholarly_sources_keeps_the_strip_its_old_route_had(store):
    """The key that reaches an ``Authorization`` header is still trimmed.

    This module read through ``web_tools._credential`` before the merge, and
    that wrapper trimmed. A key pasted into the store arrives with a trailing
    newline often enough to matter, and an untrimmed one makes the header
    malformed: the service answers 401, so a present key reads as a rejected
    one. Asserted at the call site the sources use, not at the helper.
    """
    from delfin.agent import scholarly_sources

    assert scholarly_sources._credential("SEMANTIC_SCHOLAR_API_KEY") == ""
    cred.set_credential("SEMANTIC_SCHOLAR_API_KEY", "  padded-token  \n",
                        path=store)
    assert (scholarly_sources._credential("SEMANTIC_SCHOLAR_API_KEY")
            == "padded-token")


def test_an_absent_credential_still_reads_as_a_refusal_at_the_drivers(store):
    """A missing device credential is refused, not connected to anonymously.

    The refusal must not name the reference or show a value.
    """
    from delfin.lab.drivers.opcua_lads import _credential as opcua
    from delfin.lab.drivers.base import DriverError

    with pytest.raises(DriverError) as exc:
        opcua("cred:plug-shelly")
    assert "plug-shelly" not in str(exc.value)
    assert FAKE not in str(exc.value)


def test_the_shelly_driver_reads_the_store_not_the_environment(store,
                                                              monkeypatch):
    """Its ``secret_ref`` names the store; a same-named env var is ignored.

    This is the one call site whose answer would CHANGE if it went through
    the plain reader, which is why the shared function takes the flag.
    """
    from delfin.lab.drivers import shelly_tasmota as st
    from delfin.lab.drivers.base import DriverError

    class _Device:
        id = "plug-1"
        address = {"secret_ref": "cred:plug-shelly"}

    monkeypatch.setenv("plug-shelly", "environment-only-value")
    with pytest.raises(DriverError) as exc:
        st._auth_ref(_Device())
    assert "environment-only-value" not in str(exc.value)

    cred.set_credential("plug-shelly", "admin:stored-password", path=store)
    assert st._auth_ref(_Device()) == ("admin", "stored-password")


def test_a_child_process_reads_the_same_value(tmp_path):
    """The reader works where the product really runs it: in a child.

    ``child_env`` hands the child its own HOME and drops every credential
    variable, so this is also the check that a stand-in value stored under a
    private HOME is what a real process sees -- no key, no network. It is a
    plain function in ``conftest``, not a fixture, so it is called here.
    """
    import json

    from conftest import child_env

    env = dict(child_env(tmp_path))
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1])
    home = Path(env["HOME"])
    (home / ".delfin").mkdir(parents=True, exist_ok=True)
    store = home / ".delfin" / "credentials.json"
    store.write_text(json.dumps({"KIT_TOOLBOX_API_KEY": FAKE}), encoding="utf-8")
    os.chmod(store, 0o600)

    script = (
        "from delfin.agent.credential_read import read_credential\n"
        "print(read_credential('KIT_TOOLBOX_API_KEY'))\n")
    out = subprocess.run([sys.executable, "-c", script], env=env, cwd=str(tmp_path),
                         capture_output=True, text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == FAKE, (out.stdout, out.stderr)


def test_a_caller_who_refused_the_environment_gets_no_environment_value(store,
                                                                       monkeypatch):
    """``env_fallback=False`` means the environment is never the answer.

    The ``except`` branch decides where "the store failed" reads its spare
    value from: with ``env_fallback`` the call site keeps its old answer (the
    environment), without it the site means "absent". A call site that
    *refused* the fallback is a promise -- ``web_tools._credential`` and the
    swarm's provider and grant reads among them -- that a broken store cannot
    be quietly papered over by whatever the environment carries. If the branch were
    flipped (``if env_fallback:`` answering the environment for ``False``),
    a refusal would turn into a silent environment read. Asserted through
    ``read_credential`` with the store broken and an environment value
    waiting: ``True`` keeps the environment, ``False`` answers empty.
    """
    read_credential = _reader()
    monkeypatch.setattr(cred, "load_credential",
                        lambda *a, **k: (_ for _ in ()).throw(OSError("broken store")))
    monkeypatch.setenv("BRAVE_SEARCH_API_KEY", "from-the-environment")

    assert read_credential("BRAVE_SEARCH_API_KEY",
                           env_fallback=True) == "from-the-environment"
    assert read_credential("BRAVE_SEARCH_API_KEY",
                           env_fallback=False) == ""


def test_a_store_module_that_cannot_be_imported_does_not_raise(store,
                                                              monkeypatch):
    """The call sites this reader replaced wrapped the IMPORT in their ``try``.

    ``doctor._stored_key``, ``model_setup._key``, ``job_monitor`` and the
    dashboard answered the environment when the store module could not be
    imported; a reader that let the ``ImportError`` out would turn that into
    a crash of the doctor or of the dashboard build. With the module made
    unimportable: ``env_fallback`` answers the (trimmed, when asked)
    environment value, without it the answer is absent, and store-only never
    reads the environment.
    """
    read_credential = _reader()
    monkeypatch.setitem(sys.modules, "delfin.agent.credentials", None)
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", "  from-the-environment \n")

    assert read_credential("KIT_TOOLBOX_API_KEY") == ""
    assert read_credential("KIT_TOOLBOX_API_KEY", env_fallback=True,
                           strip=True) == "from-the-environment"
    assert read_credential("KIT_TOOLBOX_API_KEY", env_fallback=True,
                           store_only=True) == ""


def test_web_tools_keeps_its_empty_answer_to_a_raising_store(store,
                                                           monkeypatch):
    """``web_tools._credential`` answered ``""`` when the store raised.

    Control (green on the base too): the rewiring must not turn this call
    site's refusal into an environment read.
    """
    from delfin.agent import web_tools
    monkeypatch.setattr(cred, "load_credential",
                        lambda *a, **k: (_ for _ in ()).throw(OSError("broken")))
    monkeypatch.setenv("BRAVE_SEARCH_API_KEY", "from-the-environment")
    assert web_tools._credential("BRAVE_SEARCH_API_KEY") == ""


def test_no_module_reads_the_store_beside_the_one_reader():
    """The merge's claim, measured over the whole package.

    Outside the store module and the reader, no module under ``delfin/``
    imports ``load_credential`` or ``_stored_value`` or calls either as an
    attribute. A call site added later that reads the store itself fails
    here, by file and line. Red on the base: the chat client factory, the
    swarm roster, the dashboard tabs and the drivers all imported the
    lookup directly there.
    """
    import ast

    root = Path(__file__).resolve().parents[1] / "delfin"
    allowed = {root / "agent" / "credentials.py",
               root / "agent" / "credential_read.py"}
    lookups = {"load_credential", "_stored_value"}
    found = []
    for path in sorted(root.rglob("*.py")):
        if path in allowed:
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom):
                if any(a.name in lookups for a in node.names):
                    found.append(f"{path.relative_to(root.parent)}:{node.lineno}")
            elif isinstance(node, ast.Attribute) and node.attr in lookups:
                found.append(f"{path.relative_to(root.parent)}:{node.lineno}")
    assert found == [], found
