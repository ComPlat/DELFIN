"""A store that cannot be scrubbed REFUSES the write instead of losing the fact.

The defect this file exists for was found by a real run, not by the tests the
package came with. On a host whose credential store exists but cannot be read
-- a locked keyring on a headless node, the state the sandbox run itself was
in -- ``output_guard.scrub_secrets_certified`` answers ``certified=False`` and
withholds for **any** text, because the exact values in that unreadable store
are unknown and a KIT key has no shape for a pattern pass to catch.

The write path answered that by storing the placeholder in place of every
string. Measured on the branch, in the sandbox run:

    store:  "I am a computational chemist"  ->  "[redaction could not be
            certified -- text withheld]"
    returned_equals_disk=True

So the person's whole user model is replaced by one placeholder, the reader
cannot tell a withheld fact from a real one, and the caller is told the write
succeeded -- ``note_typed_message`` compared the stored form against the old
one, saw a change, and reported it. Nothing was leaked; everything was lost,
silently, and a store write is for good.

The rule this pins is the one ``credentials.CredentialStoreUnreadable`` already
states for its own writer -- "the store exists but cannot be read, so a writer
must not replace it". A writer refuses and says why; the callers all survive a
raise (the panel and the tool return the message, the dashboard's typed-message
hook wraps the call).

RED on the base: ``update_from_user_message`` wrote the message unscrubbed, so
no refusal was possible and the file holds the whole fact plus the token. RED
on the branch as it stood before this fix: no refusal either -- the file holds
the placeholder and ``chemist_kept=False``.
"""

from __future__ import annotations

import json
import subprocess
import sys
import textwrap

import pytest

from delfin.agent import knowledge_private as kp
from delfin.agent import state_paths, user_model

# Assembled from parts: no literal here matches a secret shape, so the
# repository's secret guard stays green.
GH_TOKEN = "ghp_" + "Ab1" * 12


def _an_unreadable_store(monkeypatch, tmp_path):
    """Make the held-credential store exist and be unreadable.

    ``held_secret_values_complete`` reports ``complete=False`` when a store
    EXISTS and cannot be read -- the one state in which the certified scrub
    withholds for text holding no credential at all. Faked at the seam the
    module itself names for tests (``_read_store``), so nothing here depends
    on file modes, a keyring, or what this host happens to have installed.
    """
    from delfin.agent import credentials as cred

    store = tmp_path / "home" / ".delfin" / "credentials.json"
    store.parent.mkdir(parents=True, exist_ok=True)
    store.write_text("{}", encoding="utf-8")
    monkeypatch.setattr(cred, "_DEFAULT_PATH", store)

    def _unreadable(path=None, *, strict=False):
        if strict:
            raise cred.CredentialStoreUnreadable(f"{store}: damaged")
        return {}

    monkeypatch.setattr(cred, "_read_store", _unreadable)
    monkeypatch.setattr(cred, "_index_names", lambda *_a, **_k: [])
    cred.reset_keyring_state()
    return cred


@pytest.fixture
def state(tmp_path, monkeypatch):
    root = tmp_path / "state"
    monkeypatch.setenv("DELFIN_STATE", str(root))
    return root


def test_the_premise_an_unreadable_store_withholds_anything(
        monkeypatch, tmp_path, state):
    """CONTROL for the premise -- green on both trees, and the reason for the
    refusal.

    Without this, a refusal test would pass for the wrong reason (a scrub that
    redacted normally would leave the fact intact and no raise would happen).
    The input that would make this fail: a credential store that reads
    completely, where the certified scrub returns ``certified=True``.
    """
    import delfin.agent.output_guard as og

    _an_unreadable_store(monkeypatch, tmp_path)

    value, certified = og.scrub_secrets_certified("I am a computational chemist")

    assert certified is False, "the store was made unreadable; the scrub certified anyway"
    assert value == og.WITHHELD
    assert "computational chemist" not in value


def test_the_user_model_refuses_rather_than_storing_a_placeholder(
        monkeypatch, tmp_path, state):
    """The fact is either stored or refused -- never replaced by a placeholder.

    The input that would make this fail: a write path that answers an
    uncertified scrub by storing ``WITHHELD`` in place of the string. That is
    what the branch did; the file then holds no fact and the caller is told it
    succeeded.
    """
    import delfin.agent.output_guard as og

    _an_unreadable_store(monkeypatch, tmp_path)
    path = state / "user_model.json"
    model = user_model.UserModel(path=path)

    with pytest.raises(user_model.SecretsUnscannable):
        model.update_from_user_message("I am a computational chemist")

    if path.exists():
        raw = path.read_text(encoding="utf-8")
        assert og.WITHHELD not in raw, (
            "the write stored the withheld placeholder in place of the fact")
        assert "computational chemist" in raw, (
            "the store was replaced by something that is not the fact")


def test_a_refused_write_leaves_what_was_already_stored(state, monkeypatch,
                                                        tmp_path):
    """A refusal must not cost the entries the store already held.

    The input that would make this fail: a write path that clears or truncates
    the file before it learns the scrub cannot be certified.
    """
    _an_unreadable_store(monkeypatch, tmp_path)
    path = state / "user_model.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"schema": 1, "fields": {"role": [
        {"value": "I am a physicist", "source_role": "user",
         "source_message": "I am a physicist", "date": "2026-01-01"}]}}),
        encoding="utf-8")

    with pytest.raises(user_model.SecretsUnscannable):
        user_model.UserModel(path=path).update_from_user_message(
            f"I am a computational chemist and my key is {GH_TOKEN}")

    stored = json.loads(path.read_text(encoding="utf-8"))["fields"]["role"]
    assert [e["value"] for e in stored] == ["I am a physicist"]


def test_the_private_lesson_store_refuses_too(monkeypatch, tmp_path, state):
    """The second writer meets the same gate: a lesson is not replaced by a
    placeholder either.

    The input that would make this fail: a ``_write`` that stores the withheld
    text as the lesson body -- the lesson is then lost and ``propose`` returns
    an id for it as if it had been kept.
    """
    import delfin.agent.output_guard as og

    _an_unreadable_store(monkeypatch, tmp_path)

    with pytest.raises(user_model.SecretsUnscannable):
        kp.propose(
            "Situation: a run printed a token. Lesson: the key was in the log. "
            "Why: it was pasted into a command.",
            evidence=["test:tests/test_x.py::t"], source="agent")

    store = state / "knowledge" / "private" / "lessons.json"
    if store.exists():
        assert og.WITHHELD not in store.read_text(encoding="utf-8")


def test_a_clean_store_still_stores_the_fact(monkeypatch, tmp_path, state):
    """CONTROL -- the refusal is not a blanket refusal to store anything.

    The input that would make this fail: a gate that raises whenever it cannot
    prove a negative, i.e. that refuses every write.
    """
    from delfin.agent import credentials as cred

    store = tmp_path / "home" / ".delfin" / "credentials.json"
    store.parent.mkdir(parents=True, exist_ok=True)
    store.write_text("{}", encoding="utf-8")
    monkeypatch.setattr(cred, "_DEFAULT_PATH", store)
    monkeypatch.setattr(cred, "_index_names", lambda *_a, **_k: [])
    cred.reset_keyring_state()

    path = state / "user_model.json"
    user_model.UserModel(path=path).update_from_user_message(
        "I am a computational chemist")

    stored = json.loads(path.read_text(encoding="utf-8"))["fields"]["role"]
    assert stored[0]["value"] == "I am a computational chemist"


def test_the_refusal_names_the_store_and_never_the_text(state, monkeypatch,
                                                        tmp_path):
    """The message a person sees says why, and carries no fact and no secret.

    The input that would make this fail: a message built from the text being
    written, which would put the credential into a log and into the panel's
    error string.
    """
    _an_unreadable_store(monkeypatch, tmp_path)

    with pytest.raises(user_model.SecretsUnscannable) as caught:
        user_model.UserModel(path=state / "um.json").update_from_user_message(
            f"I am a computational chemist and my key is {GH_TOKEN}")

    message = str(caught.value)
    assert GH_TOKEN not in message
    assert "computational chemist" not in message
    assert "credential" in message.lower()


# ---------------------------------------------------------------------------
# The refusal reaches the PRODUCT entry points, and does not end the turn
# ---------------------------------------------------------------------------


def test_the_remember_tool_answers_the_refusal_instead_of_crashing(
        monkeypatch, tmp_path, state):
    """Driven through the tool dispatch, not the helper.

    ``_execute_remember`` is what a turn calls for a ``remember`` tool call. Its
    ``lesson`` branch catches ``ValueError`` and answers "lesson not stored:
    <reason>"; the type matters, because a refusal typed as ``RuntimeError``
    would escape that handler and end the turn. The input that would make this
    fail: an exception class that is not a ``ValueError``.

    Green on the base too -- the base never raised here, because it had no
    gate. It is the CONTROL that the refusal is answered rather than fatal.
    """
    import json as _json

    _an_unreadable_store(monkeypatch, tmp_path)

    from delfin.agent.api_client import _DocToolExecutor

    out = _json.loads(_DocToolExecutor()._execute_remember(
        {"text": "a lesson about a run", "type": "lesson",
         "evidence": "test:tests/test_x.py::t"}, None))

    assert "error" in out, out
    assert "not stored" in out["error"], out
    assert "credential" in out["error"].lower(), out


def test_the_dashboard_panel_answers_the_refusal_too(monkeypatch, tmp_path,
                                                     state):
    """The other product surface: the panel returns its error, does not raise.

    The input that would make this fail: a refusal that escapes the panel's
    handler, which would take the whole Add button down.
    """
    _an_unreadable_store(monkeypatch, tmp_path)

    from delfin.dashboard import user_model_panel as panel

    out = panel.add_entry("I am a computational chemist",
                          path=str(state / "um_panel_refuse.json"))

    assert out.get("added") is False, out
    assert "credential" in str(out.get("error", "")).lower(), out
