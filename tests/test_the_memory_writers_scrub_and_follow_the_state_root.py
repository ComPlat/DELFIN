"""The memory writers scrub fail-closed, and three memory paths follow the state root.

Two defects in one place, both measured on the base tree before this file
existed.

**A credential reached a user's store.** ``user_model`` and
``knowledge_private`` keep free text a person or a model wrote, and both wrote
their JSON straight to disk. The user model is loaded into every later prompt;
a private lesson is kept until its person shares it. Neither met the scrub
every other memory writer uses, so a key typed into a message that was also a
fact about oneself ("I am a chemist and my key is ...") was written to the
file and read back into every session.

**Three memory paths ignored ``DELFIN_STATE``.** ``state_paths.state_root()``
is the one function that decides where DELFIN's state lives; these three
spelled ``Path.home() / ".delfin"`` themselves, so a run with the variable set
still wrote the real home -- the user's own files, not a run's copy -- and
none of them was in ``USER_STATE_RESOLVERS``, the table the suite and a
benchmark attempt redirect.

The token is assembled from parts at run time: no literal here matches a
secret shape, so the repository's secret guard stays green.

Every test names the input that makes it fail. The store tests assert on the
FILE (not on a return value), and the path tests run in a CHILD process,
because the suite redirects every registered resolver in-process and the
product's own answer is what a real run gets from a fresh interpreter.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent import knowledge as kn
from delfin.agent import knowledge_private as kp
from delfin.agent import state_paths, user_model

# The GitHub-token shape the scrubber closes on, and one provider-key shape.
# Neither is a real credential, and the first is deliberately one no host's
# environment can be holding: the exact-value pass must not be what removes
# it, or these tests would pass on a machine that happened to hold it.
GH_TOKEN = "ghp_" + "Ab1" * 12
PROVIDER_TOKEN = "sk-ant-api03-" + "Q" * 40


@pytest.fixture
def state(tmp_path, monkeypatch):
    """A state root of this test's own, and no inherited override."""
    root = tmp_path / "state"
    monkeypatch.setenv("DELFIN_STATE", str(root))
    return root


@pytest.fixture
def home(monkeypatch, tmp_path):
    """HOME at a fixture root, DELFIN_STATE out of the way."""
    root = tmp_path / "home"
    root.mkdir()
    monkeypatch.setenv("HOME", str(root))
    monkeypatch.delenv("DELFIN_STATE", raising=False)
    return root


def _values(entries):
    return [e.get("value", "") for bucket in entries.values() for e in bucket]


# ---------------------------------------------------------------------------
# The user model
# ---------------------------------------------------------------------------


def test_a_token_in_a_typed_message_never_reaches_the_user_model_file(state):
    """RED on the base: the file held the token verbatim."""
    path = state / "user_model.json"
    message = f"I am a computational chemist and my API key is {PROVIDER_TOKEN}"

    user_model.UserModel(path=path).update_from_user_message(message)

    written = path.read_text(encoding="utf-8")
    assert PROVIDER_TOKEN not in written, (
        "the credential was written to the user model, which is loaded into "
        "every later prompt")
    # And it is not simply dropped: the fact itself is kept, in its place.
    stored = json.loads(written)["fields"]["role"][0]["value"]
    assert "computational chemist" in stored
    assert "redacted" in stored


def test_what_the_write_hands_back_is_what_the_file_holds(state):
    """RED on the base: the return value carried the token the file did not.

    The writer's answer is compared against in the next call (``note_typed_
    message`` asks whether the model changed) and rendered by the panel, so an
    answer that differs from the file is a second copy of the secret in a
    place nobody scrubbed.
    """
    path = state / "user_model.json"
    model = user_model.UserModel(path=path)

    returned = model.update_from_user_message(
        f"I prefer PBE0; my api_key = {GH_TOKEN}")

    on_disk = json.loads(path.read_text(encoding="utf-8"))["fields"]
    assert not any(GH_TOKEN in v for v in _values(returned)), (
        "the write path handed back the credential it did not write")
    assert _values(returned) == _values(on_disk), (
        "the return value and the file disagree, so a caller cannot tell "
        "what was stored")


def test_a_repeated_fact_is_not_stored_twice(state):
    """REGRESSION GUARD for the combination -- green on the base, RED on arm a1.

    Two identical typed sentences are one entry ("said again is not a second
    fact"). Base stores one. Arm a1 scrubbed the value on the way in but kept
    comparing the RAW text against the now-redacted store, so nothing ever
    matched and the same sentence landed twice -- measured on a1's own tree:
    ``the same fact was stored 2 times``. This test is what makes the union of
    the two arms correct rather than merely larger.
    """
    path = state / "user_model.json"
    model = user_model.UserModel(path=path)
    message = f"I prefer PBE0; my api_key = {GH_TOKEN}"

    model.update_from_user_message(message)
    model.update_from_user_message(message)

    stored = json.loads(path.read_text(encoding="utf-8"))["fields"]
    prefs = [e for e in stored["preferences"] if "PBE0" in e["value"]]
    assert len(prefs) == 1, (
        f"the same fact was stored {len(prefs)} times, so the dedup compared "
        "the raw text against a redacted store")


def test_the_panel_add_path_scrubs_too(state):
    """The panel is a second caller of the same store: same gate."""
    from delfin.dashboard import user_model_panel as panel

    path = state / "um_panel.json"
    out = panel.add_entry(f"I like B3LYP; token = {GH_TOKEN}", path=str(path))

    assert out.get("added") is True, out
    assert GH_TOKEN not in path.read_text(encoding="utf-8")


def test_a_raising_redactor_refuses_rather_than_writing_the_text(
        state, monkeypatch):
    """FAIL CLOSED, at the write point -- by refusing, not by substituting.

    The input that would make this fail: a redactor that raises. The house
    plain scrubber returns its input in that case -- right for text passed on
    in a turn, wrong for a value written to a store for good -- so the stores
    ask for the certified verdict, and an uncertified one is a REFUSAL.

    Why a refusal and not a withheld placeholder: a real run on a host whose
    credential store could not be read showed the placeholder replacing EVERY
    fact -- a plain sentence with no credential in it included -- while the
    caller was told the write had succeeded. Nothing leaked and everything was
    lost, silently. See ``test_the_memory_writers_refuse_rather_than_lose_the_
    fact.py``; the neighbouring writer has the same rule
    (``credentials.CredentialStoreUnreadable``: "a writer must not replace it").
    """
    import delfin.agent.output_guard as og

    def _boom(*a, **k):
        raise RuntimeError("redactor down")

    monkeypatch.setattr(og, "_redact_secrets", _boom)
    model = user_model.UserModel(path=state / "um_fail.json")

    with pytest.raises(state_paths.SecretsUnscannable):
        model.update_from_user_message(f"I prefer PBE0; key = {GH_TOKEN}")

    if (state / "um_fail.json").exists():
        raw = (state / "um_fail.json").read_text(encoding="utf-8")
        assert GH_TOKEN not in raw, "a raising redactor let the text through"
        assert og.WITHHELD not in raw, (
            "the write stored the placeholder in place of the fact")


def test_an_ordinary_message_is_stored_untouched(state):
    """CONTROL -- passes on both trees: the scrub is not a refusal."""
    path = state / "user_model.json"

    user_model.UserModel(path=path).update_from_user_message("I am a physicist")

    assert json.loads(path.read_text())["fields"]["role"][0]["value"] == (
        "I am a physicist")


# ---------------------------------------------------------------------------
# The private lesson store
# ---------------------------------------------------------------------------


def _lesson(token: str) -> str:
    return (f"Situation: a run printed a token. Lesson: the key {token} was "
            "in the log. Why: it was pasted into a command.")


def test_a_token_in_a_lesson_never_reaches_the_private_store(state):
    """RED on the base: the store held the token verbatim."""
    lesson = kp.propose(
        _lesson(GH_TOKEN), evidence=["test:tests/test_x.py::t"], source="agent",
        title="A token in a log")

    written = kp.store_path().read_text(encoding="utf-8")
    assert GH_TOKEN not in written, (
        "the credential was written to the private-lesson store, where it "
        "stays until somebody shares the lesson")
    assert "redacted" in written
    # The lesson itself survives -- scrubbed, not discarded.
    assert "in the log" in kp.get(lesson.id).lesson


def test_a_token_already_in_the_store_is_scrubbed_on_the_next_write(state):
    """The gate is at the write point, so a hand-edited token goes too."""
    kp.propose("Situation: s. Lesson: first lesson. Why: it helps.",
               evidence=["test:a"], source="agent")
    path = kp.store_path()
    data = json.loads(path.read_text(encoding="utf-8"))
    row = data["lessons"]["1"]
    row["lesson"] = row["lesson"] + " keep api_key = " + GH_TOKEN
    path.write_text(json.dumps(data), encoding="utf-8")

    kp.propose("Situation: s2. Lesson: second lesson. Why: it helps.",
               evidence=["test:b"], source="agent")

    assert GH_TOKEN not in path.read_text(encoding="utf-8"), (
        "the hand-planted token survived a later write: the scrub is not on "
        "the write path after all")


def test_the_private_store_still_keeps_an_ordinary_lesson(state):
    """CONTROL -- passes on both trees."""
    lesson = kp.propose(
        "Situation: a parallel run failed. Lesson: re-run it serially. "
        "Why: xdist shares state.",
        evidence=["test:tests/test_y.py::t"], source="agent",
        title="Serial before believing")

    kept = kp.get(lesson.id)
    assert kept.lesson == "re-run it serially."
    assert kept.title == "Serial before believing"


# ---------------------------------------------------------------------------
# The three paths follow the state root
# ---------------------------------------------------------------------------
#
# Measured in a CHILD process, and that is the point rather than a detail.
# The suite redirects every resolver in ``USER_STATE_RESOLVERS`` by swapping
# the module attribute in the pytest process; once these three are in that
# table, the parent's own resolver answers with the suite's tmp path and says
# nothing about what the product resolves. A real run is a fresh interpreter
# that reads ``DELFIN_STATE`` itself, so the child -- started with
# ``conftest.child_env(tmp_path)`` so its HOME is private too -- is the
# process where this question has an answer.

_PATH_PROBE = """
import sys
from delfin.agent import knowledge, knowledge_private, user_model
paths = {
    "user_model": user_model._default_path(),
    "knowledge_private": knowledge_private.store_path(),
    "knowledge_usage": knowledge._usage_path(),
}
if len(sys.argv) > 1:
    print(paths[sys.argv[1]])
else:
    for value in paths.values():
        print(value)
"""


@pytest.mark.parametrize("which, leaf", [
    ("user_model", "user_model.json"),
    ("knowledge_private", "knowledge/private/lessons.json"),
    ("knowledge_usage", "knowledge/usage.json"),
])
def test_each_path_follows_the_state_root(which, leaf, tmp_path):
    """RED on the base: each resolved under the real home, not the override."""
    import os
    import subprocess
    import sys

    from conftest import child_env

    target = tmp_path / "state"
    env = {**child_env(tmp_path), "DELFIN_STATE": str(target),
           "PYTHONPATH": os.getcwd()}
    out = subprocess.run([sys.executable, "-c", _PATH_PROBE, which],
                         cwd=os.getcwd(), env=env, capture_output=True,
                         text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == str(target / leaf)


def test_without_the_override_each_path_is_byte_identical_to_the_old_one(
        tmp_path):
    """CONTROL -- passes on both trees, and pins the default.

    ``DELFIN_STATE`` unset means ``<home>/.delfin``. If the conversion had
    moved any of these to a different leaf, a user's existing store would be
    abandoned on upgrade; this assertion is what would catch it.
    """
    import os
    import subprocess
    import sys

    from conftest import child_env

    home = tmp_path / "home"
    home.mkdir()
    env = {**child_env(tmp_path), "HOME": str(home),
           "PYTHONPATH": os.getcwd()}
    env.pop("DELFIN_STATE", None)
    out = subprocess.run([sys.executable, "-c", _PATH_PROBE],
                         cwd=os.getcwd(), env=env, capture_output=True,
                         text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip().splitlines() == [
        str(home / ".delfin" / "user_model.json"),
        str(home / ".delfin" / "knowledge" / "private" / "lessons.json"),
        str(home / ".delfin" / "knowledge" / "usage.json"),
    ]


@pytest.mark.parametrize("module, attr", [
    ("delfin.agent.user_model", "_default_path"),
    ("delfin.agent.knowledge_private", "store_path"),
    ("delfin.agent.knowledge", "_usage_path"),
])
def test_each_path_is_registered_as_a_resolver(module, attr):
    """RED on the base for the two that were not registered at all.

    A resolver the product's table does not name is one the suite and a
    benchmark attempt cannot point at their own directory, which is how a
    run's fixture store reaches the person's real one.
    """
    assert (module, attr) in {(m, a) for m, a, _ in
                              state_paths.USER_STATE_RESOLVERS}


def test_the_shared_redirect_moves_all_three(tmp_path):
    """Driven, not table-read: the mechanism itself moves them.

    ``RedirectedUserState`` is what the suite's fixture and a live scratch run
    share. On the base the two knowledge stores are not in the table, so the
    redirect leaves them pointing at the operator's home.
    """
    with state_paths.RedirectedUserState(tmp_path / "moved"):
        assert user_model._default_path() == (
            tmp_path / "moved" / ".delfin" / "user_model.json")
        assert kp.store_path() == (
            tmp_path / "moved" / ".delfin" / "knowledge" / "private"
            / "lessons.json")
        assert kn._usage_path() == (
            tmp_path / "moved" / ".delfin" / "knowledge" / "usage.json")


# ---------------------------------------------------------------------------
# The primitive the two stores share
# ---------------------------------------------------------------------------


def test_the_scrub_primitive_fails_closed_where_the_plain_one_fails_open():
    """CONTROL for the premise -- green on both trees, and the reason for a1's shape.

    This is why the stores do not simply call ``memory_store._without_
    secrets``: that gate returns its INPUT when a pass fails, which is right
    for text passed on in a turn and wrong for a value written to a store for
    good. Both gates are measured here, in one process, against the same
    failure, so the choice is pinned to evidence rather than to a comment.
    Green on the base too -- ``_without_secrets`` and ``scrub_secrets_
    certified`` both exist there; what the branch adds is a caller that uses
    the certified one.
    """
    import delfin.agent.output_guard as og
    from delfin.agent import memory_store as ms

    text = f"I am a chemist and my key is {PROVIDER_TOKEN}"

    def _boom(*a, **k):
        raise RuntimeError("shape pass down")

    original = og._redact_secrets
    monkeypatch_ok = og.scrub_secrets  # noqa: F841 -- named for the reader
    og._redact_secrets = _boom
    try:
        plain = ms._without_secrets(text)
        certified, ok = og.scrub_secrets_certified(text)
    finally:
        og._redact_secrets = original

    assert plain == text, (
        "the plain gate was expected to fail OPEN here; if it now fails "
        "closed this test's premise changed and the primitive may be "
        "unnecessary")
    assert ok is False
    assert certified == og.WITHHELD
    assert PROVIDER_TOKEN not in certified


def test_a_scrubber_that_raises_is_a_refusal_rather_than_a_write(monkeypatch):
    """A scrubber that RAISES is the same refusal, not a value to store.

    Distinct from the uncertified case beside it: ``scrub_secrets_certified``
    answering ``(WITHHELD, False)`` takes the ``if not certified`` branch,
    while a scrubber that RAISES reaches the ``except`` that turns any error
    into the same refusal. Measured on this bundle: replacing that ``raise``
    with ``pass`` left all thirty tests in this file and its sibling green,
    so the handler was reachable by no test.

    The input that makes this fail: ``scrub_secrets_certified`` raising
    anything at all -- a redactor that is down, not one that answered.
    """
    import delfin.agent.output_guard as og

    def _boom(*_a, **_k):
        raise RuntimeError("scrubber down")

    monkeypatch.setattr(og, "scrub_secrets_certified", _boom)

    with pytest.raises(state_paths.SecretsUnscannable):
        state_paths.without_secrets_in({"fields": {"role": [{"value": "x"}]}})


def test_the_primitive_scrubs_every_string_at_any_depth():
    """A top-level-only scrub is the defect this walks around."""
    value = {"outer": [{"value": f"key = {GH_TOKEN}"}], "n": 3, "flag": None}

    out = state_paths.without_secrets_in(value)

    assert GH_TOKEN not in json.dumps(out)
    assert "key = " in out["outer"][0]["value"]
    assert out["n"] == 3 and out["flag"] is None


def test_an_ordinary_structure_passes_through_unchanged():
    """CONTROL: the primitive is not a universal rewrite."""
    value = {"fields": {"role": [{"value": "I am a physicist"}]}}

    assert state_paths.without_secrets_in(value) == value


def test_a_structure_nested_past_the_bound_is_refused_not_recursed():
    """The depth bound REFUSES; it does not quietly stop scrubbing.

    A tree nested past the bound is not scrubbed to the bottom, so walking it
    would hand back a value whose deepest strings were never scanned -- the
    fail-open shape this primitive exists to close. The refusal is what makes
    the bound a bound.

    The input that would make this fail: dropping the ``raise``, or moving the
    bound so a 34-deep structure is walked (``RecursionError``, a scrub that
    ran and is reported as one).
    """
    too_deep = value_at(state_paths._MAX_DEPTH + 2)

    with pytest.raises(state_paths.SecretsUnscannable):
        state_paths.without_secrets_in(too_deep)


def test_a_structure_at_the_bound_is_scrubbed_to_its_bottom_string():
    """The bound is where the walk stops working, and one below it still walks.

    Without this, a bound shrunk to nothing (``_depth > 0``) would raise for
    every store on the disk and the refusal above would still pass -- the same
    mutation, read from the other side.

    The input that would make this fail: a bound so tight that an ordinary
    store's own depth is refused.
    """
    at_bound = value_at(state_paths._MAX_DEPTH)

    out = state_paths.without_secrets_in(at_bound)

    assert GH_TOKEN not in json.dumps(out)
    assert "key = " in _bottom_of(out)


def value_at(depth: int) -> object:
    """A JSON tree whose one string sits ``depth`` levels below the top.

    ``depth`` counts the ``_depth`` the walk has reached when it meets the
    string, so ``value_at(0)`` is the bare string and ``value_at(n)`` is that
    string inside ``n`` dicts.
    """
    leaf: object = f"key = {GH_TOKEN}"
    for _ in range(depth):
        leaf = {"value": leaf}
    return leaf


def _bottom_of(value: object) -> str:
    """The string at the bottom of a tree built by :func:`value_at`."""
    node = value
    while isinstance(node, dict):
        node = node["value"]
    return node
