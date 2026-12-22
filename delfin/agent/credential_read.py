"""The one way a credential is read out of its store, by NAME.

Every module that needs a key used to read it itself: a one-line wrapper in
one place, a ``try``/``except`` with an environment fallback in another, a
``.strip()`` or a ``str(... or "")`` in a third. ``delfin/agent/dup_census.py``
counts forty-one such places under the family ``credential_read``
(``tests/fixtures/duplication_census.txt``), and the copies were not only
redundant: each one was its own chance to put the value into a message, a log
record or a ``repr``.

:func:`read_credential` is that one place. It is deliberately small and
deliberately boring:

* the lookup is :func:`delfin.agent.credentials.load_credential`, so the
  precedence is the product's own -- environment, then keyring, then
  ``~/.delfin/credentials.json``, then ``""``;
* it never raises and never logs. A credential that cannot be read is the
  empty string, so no exception text and no log record can carry the value,
  and a caller decides what "absent" means for it -- a refusal, a skipped
  engine, a ``FAIL`` row;
* the value is only ever the RETURN value. Nothing in this module formats it
  into a message: not the name, not a prefix of it, not a length.

Why a module of its own rather than a function in ``credentials.py``: the
store module is where the function belongs, but its path is refused by the
writing guard as a secrets file, so the reader lives beside it and imports
it. The store module keeps its own public surface unchanged: ``load_credential``
is still the lookup underneath, and every old name at every call site still
exists and still returns what it returned. Every caller imports the reader
from here; none needs it re-exported out of the store module.

What is NOT here, by measurement rather than by omission: a reader that also
enumerates values (``web_tools._known_secret_values``), a token this process
GENERATES (``cli_voila._launch_token``), and the places that read a
credential-shaped variable from the environment and only from the
environment. Those are different mechanisms and stay where they are.
"""
from __future__ import annotations

from pathlib import Path


def read_credential(name: str, *, path: Path | None = None,
                    store_only: bool = False, strip: bool = False,
                    env_fallback: bool = False) -> str:
    """One credential, by *name*, as text. ``""`` when it is not configured.

    *path* names the store file (tests and per-person calls); ``None`` is
    ``~/.delfin/credentials.json``, the product's own answer.

    *store_only* skips the environment. A device manifest that says
    ``secret_ref: cred:<name>`` names the store, and there the environment
    must not shadow what the manifest asked for -- the Shelly driver read the
    store alone before this function existed and still does.

    *strip* trims surrounding whitespace, which the call sites that
    hand-verified the text already did (a key pasted into a store arrives
    with a newline often enough to matter).

    *env_fallback* says what this call site did when the store raised: some
    answered the environment variable instead, some answered ``""``. Both
    keep their answer, because it is part of what the call site promises --
    ``doctor._stored_key`` and ``web_tools._credential`` do not mean the same
    thing by "no value" and must not start meaning the same thing. In
    practice ``load_credential`` reads the environment first, so the fallback
    only fires when the store call itself is broken.

    Never raises, never logs, and never puts the value in a message: a
    lookup that fails is *absent*, which is the empty string. The distinction
    between "absent" and "unreadable" belongs to the writer
    (``credentials.set_credential``, which quarantines instead of
    overwriting) and to the audit paths that ask for it explicitly; a reader
    that turned a damaged store into an exception would give every one of
    these forty call sites a new failure mode to handle, and several of them
    are the paths that must keep working while the store is broken.
    """
    if not name or not isinstance(name, str):
        return ""
    # Imported here rather than at module import: ``credentials`` resolves
    # its store path from ``Path.home()`` at import time, and both the
    # suites and ``conftest.child_env`` redirect it by patching the module
    # attribute. A call-time lookup is what honours that patch -- and it is
    # what lets a test replace ``credential_read.read_credential`` itself
    # and have every member see the replacement. The import sits INSIDE the
    # guarded block: the call sites this reader replaced wrapped the import
    # in their ``try`` too, so a store module that cannot be imported is a
    # broken store (absent, or the environment where the call site asked
    # for it), never an ``ImportError`` out of a "never raises" reader.
    #
    # The store path is passed only when this call site named one. Every
    # reader here used to be called as ``load_credential(name)``, and sixteen
    # places in the suites replace that name with a stand-in -- three of them
    # one-argument. Spelling it ``path=None`` unconditionally would hand those
    # stand-ins a keyword they do not take. The ``TypeError`` then looked
    # like a broken store and the reader answered "absent" -- measured:
    # `tests/test_the_doctor_asks_whether_the_model_answers.py` went from
    # green to 7 failed, every one reporting a key that was missing.
    try:
        import delfin.agent.credentials as credentials

        load_credential = getattr(credentials, "load_credential", None)
        # ``_stored_value`` is the store-only half of the private surface; a
        # stand-in store module (the doctor suite's seam) carries only the
        # public ``load_credential``, so the store-only path falls back to it.
        stored_value = getattr(credentials, "_stored_value", None)
        if stored_value is None:
            stored_value = load_credential
        if store_only:
            value = (stored_value(name) if path is None
                     else stored_value(name, path))
        else:
            value = (load_credential(name) if path is None
                     else load_credential(name, path=path))
    except Exception:  # noqa: BLE001 -- any failure is "absent"; a raise here could carry the value
        if not env_fallback or store_only:
            return ""
        import os
        value = os.environ.get(name, "")
    if not isinstance(value, str):
        return ""
    return value.strip() if strip else value


__all__ = ["read_credential"]
