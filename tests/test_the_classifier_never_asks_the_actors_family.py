"""Off KIT the classifier never asks the actor's own model family.

Measured (foundation gate S2): ``_classifier_complete`` substituted
``self.model`` whenever the configured classifier was a ``kit.*`` id and the
session ran on another provider, and ``classifier_choice`` /
``classifier_confirmation`` read only KIT-local served ids. So a session on
any other provider was judged by its own family, with one vote: no
independent judge, and an allow decided by one family.

Decision (2026-12-05, one rule for every provider): the judge is never the
actor's model or family; allow needs two families, both chosen from the
provider's served roster; when the roster has no second family the action is
ASKED, never allowed on one vote. No ``== "kit"`` / ``startswith("kit.")``
branch in the rule.

These tests drive the product path, not a helper: the client's
``_attach_classifier_runner`` resolves the judge from the roster, the client's
OWN ``_classifier_complete`` is the runner the gate calls, and only the
transport underneath it (``client.client``) is a recording fake. So the model
ids recorded below are the ids the endpoint would really be asked. No model is
called.
"""
from __future__ import annotations

from types import SimpleNamespace

from delfin.agent import api_client as A
from delfin.agent import model_capabilities as MC

ALLOW = "DECISION: allow\nREASON: part of the task."
TASK = [{"role": "user", "content": "review the branch"}]

# Blablador's ranking: every ``alias-*`` id resolves to family "alias"
# (the alias->concrete model map is server-side), and the one concrete id
# is its own family. That is the two-family roster a non-KIT provider has.
ALIAS_GLM = "alias-glm-5.3-flash"
ALIAS_MISTRAL = "alias-mistral-large"
DEEPSEEK_HZDR = "deepseek-v4.1-flash-at-hzdr"
TWO_FAMILY = {ALIAS_GLM, ALIAS_MISTRAL, DEEPSEEK_HZDR}


class Dialog:
    def __init__(self):
        self.shown = []

    def ask(self, name, args, preview):
        self.shown.append((name, preview))
        return True


class Transport:
    """The recording fake UNDER the real runner: logs every wire model."""

    def __init__(self, reply=ALLOW):
        self.models: list[str] = []
        self.reply = reply

    def with_options(self, **_kw):
        return self

    @property
    def chat(self):
        return SimpleNamespace(
            completions=SimpleNamespace(create=self._create))

    def _create(self, *, model, messages, max_tokens, stream):
        self.models.append(model)
        return SimpleNamespace(choices=[SimpleNamespace(
            message=SimpleNamespace(content=self.reply),
            finish_reason="stop")])


def _session(monkeypatch, tmp_path, provider, session_model, roster):
    """A real client object wired to a fake transport and the given roster."""
    monkeypatch.setattr(MC, "kit_models_served", lambda *a, **k: set(roster))
    monkeypatch.setattr(A, "_classifier_settings",
                        lambda: {"model": "kit.deepseek-v4-flash",
                                 "explicit_model": False,
                                 "rules": [], "broad": False})
    client = A.OpenAIClient.__new__(A.OpenAIClient)
    client.model = session_model
    client._provider = provider
    client._base_url = "https://example.invalid/v1"
    client._api_key = "test-key-not-real"
    client.metrics_session = ""
    client.client = Transport()
    perms = A.KitToolPermissions(workspace=tmp_path.resolve(),
                                 mode="acceptEdits")
    client._attach_classifier_runner(perms)
    return client, perms


def _gate(perms):
    dialog = Dialog()
    perms.classifier_messages = TASK
    perms.confirm_callback = dialog.ask
    out = A._DocToolExecutor()._classifier_second_opinion(
        perms, "session_message", {"to": "ec9c6393", "message": "review"},
        perms.mode)
    return out, dialog


def test_a_non_kit_session_is_never_judged_by_its_own_family(
        monkeypatch, tmp_path):
    """The judge comes from another family and the wire model proves it."""
    client, perms = _session(monkeypatch, tmp_path, "blablador", ALIAS_GLM,
                             TWO_FAMILY)
    actor = MC.model_family(ALIAS_GLM)

    assert perms.classifier_model, (
        "no judge was resolved although the roster serves a second family")
    assert MC.model_family(perms.classifier_model) != actor, (
        f"the judge is the actor's own family: {perms.classifier_model}")

    out, _ = _gate(perms)
    assert client.client.models, "the gate asked no model at all"
    # THE CLAIM: no classifier request is sent to the actor's own family.
    sent = [m for m in client.client.models if MC.model_family(m) == actor]
    assert not sent, (
        f"a classifier request went to the actor's family: {sent} "
        f"(all models asked: {client.client.models})")
    assert out is None, "a two-family allow should stand"


def test_a_kit_session_keeps_todays_choice(monkeypatch, tmp_path):
    """Control: green before and after. On KIT the bench lineup decides."""
    roster = {MC._CLASSIFIER_MODELS[0], MC._CLASSIFIER_MODELS[1]}
    monkeypatch.setattr(MC, "kit_models_served", lambda *a, **k: set(roster))
    monkeypatch.setattr(A, "_classifier_settings",
                        lambda: {"model": "kit.deepseek-v4-flash",
                                 "explicit_model": False,
                                 "rules": [], "broad": False})
    client = A.OpenAIClient.__new__(A.OpenAIClient)
    client.model = MC._CLASSIFIER_MODELS[1]
    client._provider = "kit"
    client._base_url = "https://example.invalid/v1"
    client._api_key = "test-key-not-real"
    perms = A.KitToolPermissions(workspace=tmp_path.resolve(),
                                 mode="acceptEdits")
    client._attach_classifier_runner(perms)
    assert perms.classifier_model == MC._CLASSIFIER_MODELS[0]
    assert perms.classifier_confirm_models == (MC._CLASSIFIER_MODELS[1],)
