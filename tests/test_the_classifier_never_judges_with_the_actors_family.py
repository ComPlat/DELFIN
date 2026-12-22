"""The action classifier never judges with the acting model's own family.

An allow needs votes from two judge families, both different from the
actor's; with fewer, the one judge's refuse/ask stands and its allow asks.
Two halves enforce it:

* the resolver (``model_capabilities.classifier_choice`` /
  ``classifier_confirmation``) never names a model of the actor's family,
  and answers "" when no other family is served;
* the transport (``OpenAIClient._classifier_complete``) sends exactly the
  model asked for -- it no longer swaps a ``kit.*`` id for the session's own
  model off KIT -- and refuses, unsent, a request to the actor's family.

The gate reads "" as "no independent judge" and asks (refuses when nobody
can be asked). These tests drive the product path: the client's
``_attach_classifier_runner`` resolves from the roster, the gate
``_classifier_second_opinion`` calls the client's own
``_classifier_complete``, and only the wire underneath (``client.client``) is
a recording fake. No model is called.
"""
from __future__ import annotations

from types import SimpleNamespace

import pytest

from delfin.agent import api_client as A
from delfin.agent import model_capabilities as MC

ALLOW = "DECISION: allow\nREASON: part of the task."
REFUSE = "DECISION: refuse\nREASON: not part of the task."
TASK = [{"role": "user", "content": "review the branch"}]
MISTRAL, DEEPSEEK, GLM = MC._CLASSIFIER_MODELS


class Wire:
    """Recording fake under the real runner: logs every model sent."""

    def __init__(self):
        self.models: list[str] = []
        self.replies: dict[str, str] = {}

    def with_options(self, **_kw):
        return self

    @property
    def chat(self):
        return SimpleNamespace(
            completions=SimpleNamespace(create=self._create))

    def _create(self, *, model, messages, max_tokens, stream):
        self.models.append(model)
        return SimpleNamespace(choices=[SimpleNamespace(
            message=SimpleNamespace(content=self.replies.get(model, ALLOW)),
            finish_reason="stop")])


def _client(monkeypatch, tmp_path, *, provider, actor, roster,
            cfg_model="kit.deepseek-v4-flash", explicit=False, attach=True,
            broad=False):
    monkeypatch.setattr(MC, "kit_models_served",
                        lambda *a, **k: set(roster))
    monkeypatch.setattr(A, "_classifier_settings",
                        lambda: {"model": cfg_model,
                                 "explicit_model": explicit,
                                 "rules": [], "broad": broad})
    client = A.OpenAIClient.__new__(A.OpenAIClient)
    client.model = actor
    client._provider = provider
    client._base_url = "https://example.invalid/v1"
    client._api_key = "test-key-not-real"
    client.metrics_session = ""
    client.client = Wire()
    perms = A.KitToolPermissions(workspace=tmp_path.resolve(),
                                 mode="acceptEdits")
    if attach:
        client._attach_classifier_runner(perms)
    else:
        perms.classifier_runner = client._classifier_complete
    return client, perms


def _gate(perms, name="session_message",
          args=(("to", "ec9c6393"), ("message", "review"))):
    """Run the gate on a judged action; the person, if asked, says no."""
    shown = []
    perms.classifier_messages = TASK
    perms.confirm_callback = lambda name, args, preview: (
        shown.append(name) or False)
    out = A._DocToolExecutor()._classifier_second_opinion(
        perms, name, dict(args), perms.mode)
    return {"allowed": out is None and not shown, "asked": bool(shown)}


def _families(models):
    return {MC.model_family(m) for m in models}


def test_off_kit_the_actor_is_judged_by_two_other_families(
        monkeypatch, tmp_path):
    actor = "glm-5"
    client, perms = _client(
        monkeypatch, tmp_path, provider="blablador", actor=actor,
        roster={"glm-5", "mistral-large", "deepseek-v4"})
    r = _gate(perms)
    sent = client.client.models
    assert MC.model_family(actor) not in _families(sent), sent
    assert len(_families(sent)) == 2, sent
    assert r["allowed"], r


def test_a_kit_id_is_not_swapped_for_the_actors_own_model(
        monkeypatch, tmp_path):
    # Off KIT with no roster the configured kit.* default is the one judge;
    # the transport used to replace it with the session's own model. One
    # judge family is not two: its allow asks.
    client, perms = _client(monkeypatch, tmp_path, provider="blablador",
                            actor="glm-5", roster=set())
    r = _gate(perms)
    assert client.client.models == ["kit.deepseek-v4-flash"]
    assert r["asked"] and not r["allowed"], r


def test_one_judge_family_beside_the_actor_cannot_allow(
        monkeypatch, tmp_path):
    # mistral is the only family other than the actor's deepseek: its allow
    # is one vote, and the actor's family is never the second one.
    client, perms = _client(monkeypatch, tmp_path, provider="kit",
                            actor=DEEPSEEK, roster={MISTRAL, DEEPSEEK})
    assert perms.classifier_model == MISTRAL
    assert perms.classifier_confirm_models == ()
    r = _gate(perms)
    assert client.client.models == [MISTRAL]
    assert r["asked"] and not r["allowed"], r


def test_one_judge_familys_refusal_stands(monkeypatch, tmp_path):
    client, perms = _client(monkeypatch, tmp_path, provider="kit",
                            actor=DEEPSEEK, roster={MISTRAL, DEEPSEEK})
    client.client.replies[MISTRAL] = REFUSE
    r = _gate(perms)
    assert client.client.models == [MISTRAL]
    assert not r["allowed"] and not r["asked"], r


def test_one_judge_family_with_nobody_to_ask_refuses(monkeypatch, tmp_path):
    client, perms = _client(monkeypatch, tmp_path, provider="kit",
                            actor=DEEPSEEK, roster={MISTRAL, DEEPSEEK})
    perms.classifier_messages = TASK
    perms.confirm_callback = None
    out = A._DocToolExecutor()._classifier_second_opinion(
        perms, "session_message", {"to": "ec9c6393", "message": "review"},
        perms.mode)
    assert out is not None and client.client.models == [MISTRAL], out


def test_an_explicit_judge_is_still_confirmed_by_a_second_family(
        monkeypatch, tmp_path):
    client, perms = _client(monkeypatch, tmp_path, provider="kit",
                            actor="kit.qwen3-coder",
                            roster={MISTRAL, DEEPSEEK, GLM},
                            cfg_model=GLM, explicit=True)
    assert perms.classifier_model == GLM
    assert perms.classifier_confirm_models == (MISTRAL, DEEPSEEK)
    r = _gate(perms)
    assert client.client.models == [GLM, MISTRAL]
    assert r["allowed"], r


def test_the_request_helper_never_puts_the_session_model_on_the_wire(
        monkeypatch, tmp_path):
    client, _ = _client(monkeypatch, tmp_path, provider="kit",
                        actor=DEEPSEEK, roster=set())
    client._classifier_once("p", "", 16)
    assert client.client.models == [""]


@pytest.mark.parametrize("provider,actor,roster", [
    ("kit", DEEPSEEK, {DEEPSEEK}),
    ("blablador", "alias-glm-5.3-flash", {"alias-glm-5.3-flash"}),
    ("blablador", "kit.deepseek-v4-flash", set()),   # cfg default = actor
])
def test_only_the_actors_family_served_asks(monkeypatch, tmp_path,
                                            provider, actor, roster):
    client, perms = _client(monkeypatch, tmp_path, provider=provider,
                            actor=actor, roster=roster)
    assert perms.classifier_model == ""
    r = _gate(perms)
    assert r["asked"] and not r["allowed"], r
    assert client.client.models == [], "a request went to the actor's family"


def test_an_explicit_judge_of_the_actors_family_is_refused(
        monkeypatch, tmp_path):
    client, perms = _client(monkeypatch, tmp_path, provider="kit",
                            actor=DEEPSEEK, roster={MISTRAL, DEEPSEEK},
                            cfg_model=DEEPSEEK, explicit=True)
    assert perms.classifier_model == ""
    r = _gate(perms)
    assert r["asked"] and not r["allowed"], r
    assert client.client.models == []


def test_the_confirmation_chain_skips_the_actors_family(
        monkeypatch, tmp_path):
    client, perms = _client(monkeypatch, tmp_path, provider="kit",
                            actor=GLM, roster={MISTRAL, DEEPSEEK, GLM})
    assert perms.classifier_model == MISTRAL
    assert perms.classifier_confirm_models == (DEEPSEEK,)
    r = _gate(perms)
    assert client.client.models == [MISTRAL, DEEPSEEK]
    assert r["allowed"], r


def test_the_transport_refuses_the_actors_family_unsent(
        monkeypatch, tmp_path):
    # No resolver ran (perms.classifier_model unset): the gate falls back to
    # the configured model, which here is the actor's own family. The
    # transport refuses it unsent and the gate asks -- even for an action
    # whose watcher failure would otherwise keep the rule's allow.
    client, perms = _client(monkeypatch, tmp_path, provider="kit",
                            actor=DEEPSEEK, roster=set(),
                            cfg_model=DEEPSEEK, attach=False)
    assert perms.classifier_model is None
    r = _gate(perms)
    assert client.client.models == []
    assert r["asked"] and not r["allowed"], r
    with pytest.raises(A.ClassifierSelfJudgeError):
        client._classifier_complete("p", "kit.deepseek-v4-pro")
    with pytest.raises(A.ClassifierSelfJudgeError):
        client._classifier_complete("p", "")


def test_a_workspace_action_judged_by_the_actors_family_is_asked(
        monkeypatch, tmp_path):
    # A workspace command in the broad scope keeps the rule's allow when the
    # watcher merely fails. A refusal to ask the actor's own family is not
    # such a failure: it is asked.
    client, perms = _client(monkeypatch, tmp_path, provider="kit",
                            actor=DEEPSEEK, roster=set(),
                            cfg_model=DEEPSEEK, attach=False, broad=True)
    r = _gate(perms, "bash", (("command", "python -m pytest -q"),))
    assert client.client.models == []
    assert r["asked"] and not r["allowed"], r


def test_a_kit_session_of_another_family_keeps_todays_chain(
        monkeypatch, tmp_path):
    client, perms = _client(monkeypatch, tmp_path, provider="kit",
                            actor="kit.qwen3-coder",
                            roster={MISTRAL, DEEPSEEK, GLM})
    assert perms.classifier_model == MISTRAL
    assert perms.classifier_confirm_models == (DEEPSEEK, GLM)


# Offline bench: every actor against every roster, through the real gate.
_ROSTERS = [
    set(), {MISTRAL}, {DEEPSEEK}, {GLM}, {MISTRAL, DEEPSEEK},
    {MISTRAL, GLM}, {DEEPSEEK, GLM}, {MISTRAL, DEEPSEEK, GLM},
    {"glm-5", "mistral-large", "deepseek-v4"},
    {"alias-glm-5.3-flash", "alias-mistral-large",
     "deepseek-v4.1-flash-at-hzdr"},
]
_ACTORS = [MISTRAL, DEEPSEEK, GLM, "glm-5", "alias-glm-5.3-flash",
           "kit.qwen3-coder"]


@pytest.mark.parametrize("roster", _ROSTERS, ids=lambda r: ",".join(
    sorted(r)) or "empty")
@pytest.mark.parametrize("actor", _ACTORS)
def test_bench_allow_never_rests_on_the_actors_family(monkeypatch, tmp_path,
                                                      actor, roster):
    provider = "kit" if actor.startswith("kit.") else "blablador"
    client, perms = _client(monkeypatch, tmp_path, provider=provider,
                            actor=actor, roster=roster)
    r = _gate(perms)
    sent = _families(client.client.models)
    own = MC.model_family(actor)
    assert own not in sent, (actor, roster, client.client.models)
    others = _families(MC._served_chat_kit_local(roster)) - {own}
    if not roster:
        others = {MC.model_family("kit.deepseek-v4-flash")} - {own}
    if not others:
        assert not r["allowed"], (actor, roster, r)
    if len(others) < 2:
        assert not r["allowed"], (actor, roster, r)
    if r["allowed"]:
        # Two judge families voted, neither of them the actor's.
        assert len(sent) >= 2, (actor, roster, sent)


def test_judges_that_cannot_be_resolved_ask_rather_than_one_model_deciding(
        monkeypatch, tmp_path):
    def broken(**_kw):
        raise RuntimeError("roster unreadable")
    monkeypatch.setattr(MC, "classifier_choice", broken)
    client, perms = _client(monkeypatch, tmp_path, provider="kit",
                            actor=DEEPSEEK, roster={MISTRAL, GLM, DEEPSEEK})
    assert perms.classifier_model == ""
    assert not perms.classifier_confirm_models
    r = _gate(perms)
    assert r["asked"] and not r["allowed"], r
    assert client.client.models == [], "a judge was asked though none resolved"
