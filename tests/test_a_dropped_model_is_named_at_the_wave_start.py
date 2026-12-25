"""A dropped model is named at the start, and alias ids carry real families.

Two halves of one 2026-12-18/19 log item, both driven through product paths:

* ``model_family`` collapsed every hyphen-spelled ``alias-*`` id to the
  family ``alias`` (it stripped only the DOTTED gateway prefixes), so the
  classifier gate could not tell two vendors apart and refused independent
  judges it should have accepted. The curated table in
  ``delfin/agent/model_families`` answers first now; the fallback heuristic
  is unchanged for ids it has never seen.
* the roster gate asked only "may I start THIS model"; a model the endpoint
  dropped from its listing stayed invisible until a member died on its 404.
  ``wave.start`` now runs ``roster.self_check`` once per start: the
  provider's ranked roster against the same listing, with the gap named in
  the start's own return, in ``events.jsonl`` (once per CHANGE), and in
  ``wave.status`` until the endpoint lists the model again.

The endpoint is a real local ``http.server`` (no network, no model, no key),
the member a stand-in script -- the same harness as the roster-gate suite, so
a fake that behaves unlike the adapter cannot pass it.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer
from types import SimpleNamespace

import pytest

from delfin.agent import api_client as A
from delfin.agent import model_capabilities as MC

ALLOW = "DECISION: allow\nREASON: part of the task."

#: What a listing says serves each alias (the ``root`` field a vLLM listing
#: carries), as the family table records it today.
TRUE_TARGETS = {
    "alias-fast": "openai/gpt-oss-120b",
    "alias-large": "Qwen/Qwen3.8-Flash",
    "alias-code": "Qwen/Qwen3.8-27B",
    "alias-huge": "XiaomiMiMo/MiMo-V2.6-Pro",
    "alias-glm-5.3-flash": "zai-org/GLM-5.3-Flash",
    "alias-mistral-large": "mistralai/Mistral-Large-3",
    "alias-kimi-k3-1m": "moonshotai/Kimi-K3",
}


#: The endpoint the client under test asks (``_client``), and so the one
#: whose listing vouches for its aliases.
BLAB = "https://example.invalid/v1"


def _fam(model: str) -> str:
    """The classifier gate's family of ``model`` as seen from ``BLAB``."""
    try:
        return MC.model_family(model, BLAB)
    except TypeError:            # a tree whose model_family takes no endpoint
        return MC.model_family(model)


def _listing(targets: dict) -> list:
    return [{"id": a, "object": "model", "root": r} for a, r in targets.items()]


@pytest.fixture(autouse=True)
def listed(monkeypatch):
    """A fresh per-process alias check, seeded the way the product seeds it:
    a ``/v1/models`` answer through the one listing writer. Tests that need
    a repointed, silent or stale endpoint re-seed or clear it."""
    try:
        from delfin.agent import model_families as F
    except ImportError:          # main: no check exists, nothing to seed
        return None
    monkeypatch.setattr(F, "_alias_seen", {}, raising=False)
    MC._remember_served(BLAB, _listing(TRUE_TARGETS))
    return F

# ------------------------------------------------------------- family table


def test_alias_ids_carry_their_real_families_not_one_collapse():
    """RED on main: model_family('alias-fast') == 'alias' there -- the
    hyphen-spelled alias ids matched none of the stripped prefixes, so ALL
    of them returned the single token 'alias' and two vendors looked like
    one. Here the curated table answers with what actually serves them."""
    assert _fam("alias-fast") == "gpt-oss"
    assert _fam("alias-large") == "qwen"
    assert _fam("alias-glm-5.3-flash") == "glm"
    assert _fam("alias-fast") != _fam("alias-large")
    assert _fam("alias-glm-5.3-flash") != _fam("alias-large")


def test_an_unknown_id_still_falls_back_to_a_sane_token():
    """An id the table has never seen keeps the OLD heuristic -- kit.*
    stripped, leading alphabetic run -- so a new vendor is never 'unknown'
    where the old code returned a usable first token. Red on base for the
    contrast folded in: an id the table DOES know answers from the table,
    which is NOT what the heuristic gives -- on base ``alias-fast`` fell
    through to the heuristic and collapsed to ``alias``."""
    assert _fam("kit.deepseek-v4-flash") == "deepseek"
    assert _fam("brandnewvendor-7-max") == "brandnewvendor"
    assert _fam("standard-local") == "local"
    assert _fam("") == ""
    # The table-first half: known ids do NOT take the heuristic path.
    assert _fam("alias-fast") == "gpt-oss"
    assert _fam("alias-large") == "qwen"


def test_every_gateway_prefix_still_decorates_not_collapses():
    """The shared table's prefix list is read through the heuristic path:
    kit./azure./google. decorate an id without changing what serves it, so
    all three answers must survive -- an id whose prefix was dropped from
    the list starts a NEW family named after the gateway ("azure", "kit",
    "google") instead of the vendor's. This pins the whole tuple, one
    element per assert, so any slip in _PROVIDER_PREFIXES shows as the
    wrong family. The kit case uses an id the TABLE does not know, so the
    heuristic path is what answers it -- a curated id would answer from
    the table and prove nothing about the tuple. (Green on base and
    branch alike: the list moved with its semantics, and this is the
    counter-case the move must not break.)"""
    assert _fam("kit.deepseek-v4-flash") == "deepseek"   # table
    assert _fam("kit.brandnewvendor-7-max") == "brandnewvendor"
    assert _fam("azure.deepseek-v4-flash") == "deepseek"
    assert _fam("google.gemini-3-flash") == "gemini"
    assert _fam("Kimi.notaprefix-x") == "kimi"  # case shown once


def test_both_gates_read_the_one_table():
    """RED on main as a file (the module does not exist there); here it
    pins WHY the table moved: one dict, both gates. The landing gate keeps
    its refuse-unknown semantics ('' for an id not in the table); the
    classifier gate gets the curated families through the same table."""
    from delfin.agent import model_families
    from delfin.agent.swarm import land
    assert land.MODEL_FAMILY is model_families.MODEL_FAMILY
    assert land.model_family("kit.glm-5.3-flash") == "glm"
    assert land.model_family("brand-new-model") == ""


def _land_listing(monkeypatch, roots: dict):
    """The landing process's view: the start gate's listing reader answers,
    and the Blablador endpoint's listing names ``roots``."""
    from delfin.agent import model_families as F
    from delfin.agent.swarm import roster
    monkeypatch.setattr(F, "_alias_seen", {}, raising=False)
    monkeypatch.setattr(MC, "_SERVED_CACHE", {})
    monkeypatch.setattr(roster, "_listing", lambda provider, fetched: {"listed"})
    MC._remember_served(roster.endpoint_for("blablador"), _listing(roots))


def test_the_landing_gate_counts_an_alias_only_when_its_listing_agrees(
        monkeypatch):
    """land.model_family uses the same check as the classifier gate: the
    table's family while the endpoint's listing agrees, unknown otherwise."""
    from delfin.agent.swarm import land
    _land_listing(monkeypatch, TRUE_TARGETS)
    assert land.model_family("alias-fast") == "gpt-oss"
    _land_listing(monkeypatch, {})
    assert land.model_family("alias-fast") == ""


def test_a_repointed_author_alias_cannot_make_a_same_family_reviewer_independent(
        monkeypatch):
    """alias-large is qwen in the table, but its listing now says GLM serves
    it. A kit.glm reviewer must not count as independent of that author: the
    author's family is unknown, and the review is refused, not passed."""
    from delfin.agent.swarm import land
    _land_listing(monkeypatch, dict(TRUE_TARGETS, **{"alias-large": "zai-org/GLM-5.3"}))
    monkeypatch.setattr(land, "kit_reviewer_models",
                        lambda: ("kit.glm-5.3-flash", "kit.mistral-small-4-119b-a8b"))
    cands, why = land.independent_candidates(["alias-large"])
    assert cands == [] and "unknown family" in why, (cands, why)
    _land_listing(monkeypatch, TRUE_TARGETS)            # the honest listing
    cands, why = land.independent_candidates(["alias-large"])
    assert "kit.glm-5.3-flash" in cands, (cands, why)


# ---------------------------------------------------------------- gate path


class Wire:
    """Recording fake under the real classifier runner: logs every model."""

    def __init__(self):
        self.models = []
        self.replies = {}

    def __getattr__(self, _name):
        return self

    def __call__(self, **_kw):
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


def _client(monkeypatch, tmp_path, *, provider, actor, roster):
    """The real client + real gate, only the wire faked (harness copied
    from the classifier suite, whose bench this change must not move)."""
    monkeypatch.setattr(MC, "kit_models_served", lambda *a, **k: set(roster))
    monkeypatch.setattr(A, "_classifier_settings",
                        lambda: {"model": "kit.deepseek-v4-flash",
                                 "explicit_model": False,
                                 "rules": [], "broad": False})
    client = A.OpenAIClient.__new__(A.OpenAIClient)
    client.model = actor
    client._provider = provider
    client._base_url = "https://example.invalid/v1"
    client._api_key = "test-key-not-real"
    client.metrics_session = ""
    client.client = Wire()
    perms = A.KitToolPermissions(workspace=tmp_path.resolve(),
                                 mode="acceptEdits")
    client._attach_classifier_runner(perms)
    return client, perms


def _gate(perms, name="session_message",
          args=(("to", "ec9c6393"), ("message", "review"))):
    shown = []
    perms.classifier_messages = [{"role": "user", "content": "do it"}]
    perms.confirm_callback = lambda *a, **k: (shown.append(1) or False)
    out = A._DocToolExecutor()._classifier_second_opinion(
        perms, name, dict(args), perms.mode)
    return {"allowed": out is None and not shown, "asked": bool(shown)}


def test_two_alias_vendors_are_two_families_to_the_classifier_gate(
        monkeypatch, tmp_path):
    """RED on main: with every alias collapsed to 'alias', a qwen-alias
    actor had no served model of ANOTHER family at all -- the resolver
    answered "" and the gate asked a person instead of allowing. Here
    alias-fast (GPT-OSS) and alias-glm (GLM) are two judge families, and
    neither is the actor's (alias-large -> qwen)."""
    roster = {"alias-large", "alias-fast", "alias-glm-5.3-flash",
              "alias-mistral-large"}
    client, perms = _client(monkeypatch, tmp_path, provider="blablador",
                            actor="alias-large", roster=roster)
    r = _gate(perms)
    assert r["allowed"], r
    sent = client.client.models
    assert sent and all(_fam(m) != "qwen" for m in sent), sent
    assert "alias-large" not in sent


def test_the_classifier_never_gains_the_actors_family_from_the_fix(
        monkeypatch, tmp_path):
    """An alias actor of a KNOWN family still gets judges only from other
    families -- the table must not smuggle the actor's own model in as a
    judge once names resolve correctly. Red on base for the premise itself:
    the actor's family resolves to its real family (base collapsed every
    alias to one ``alias`` family, so this independence test could not be
    stated there)."""
    assert _fam("alias-large") == "qwen", (
        "the actor's family must resolve before the judge rule means anything")
    roster = {"alias-large", "alias-code", "alias-fast"}
    client, perms = _client(monkeypatch, tmp_path, provider="blablador",
                            actor="alias-large", roster=roster)
    r = _gate(perms)
    assert all(_fam(m) != "qwen" for m in client.client.models), \
        client.client.models
    if r["allowed"]:
        assert len({_fam(m) for m in client.client.models}) >= 2


def test_an_unknown_alias_is_an_unknown_family_not_alias():
    """An alias the table does not list has NO family (""), never the
    pseudo-family "alias" that would differ from every real one. The two
    ids of one GLM deployment stay one family."""
    assert _fam("alias-qwen4-new") == ""
    assert _fam("alias.qwen4-new") == ""
    assert _fam("alias-glm-5.3-flash") == _fam("kit.glm-5.3-flash")


def test_an_unknown_alias_actor_gets_no_judge_and_a_person_is_asked(
        monkeypatch, tmp_path):
    """Review round 1: an actor whose alias the table does not know might be
    served by any vendor -- also by the one a candidate judge belongs to. It
    cannot be shown independent of anyone, so no judge is sent and the gate
    asks. On main (every alias one family) it asks too; the earlier head of
    this branch allowed it with alias-code (qwen) as the judge."""
    roster = {"alias-code", "alias-large", "alias-fast", "alias-glm-5.3-flash",
              "alias-huge", "alias-qwen4-new"}
    client, perms = _client(monkeypatch, tmp_path, provider="blablador",
                            actor="alias-qwen4-new", roster=roster)
    r = _gate(perms)
    assert client.client.models == [], client.client.models
    assert r["asked"] and not r["allowed"], r


def test_an_unknown_alias_is_never_chosen_as_a_judge():
    """An unknown candidate is skipped as primary and as confirmation: with
    only the actor's own family and an unknown alias served, there is no
    judge at all."""
    served = {"alias-fast", "alias-oss-next"}
    assert MC.classifier_choice(served=served, session_model="alias-fast",
                                cfg_model="", cfg_explicit=False) == ""
    assert MC.classifier_confirmation(served=served | {"alias-glm-5.3-flash"},
                                      primary="alias-glm-5.3-flash",
                                      session_model="alias-fast",
                                      cfg_model="") == ()


def test_the_transport_refuses_an_unknown_family_on_either_side(
        monkeypatch, tmp_path):
    """The last check before the wire: an unknown judge, or an unknown actor,
    raises ClassifierSelfJudgeError unsent, whatever path chose the model."""
    client, _ = _client(monkeypatch, tmp_path, provider="blablador",
                        actor="alias-fast", roster={"alias-fast"})
    with pytest.raises(A.ClassifierSelfJudgeError):
        client._classifier_complete("p", "alias-oss-next")
    client.model = "alias-qwen4-new"
    with pytest.raises(A.ClassifierSelfJudgeError):
        client._classifier_complete("p", "alias-glm-5.3-flash")


def test_an_alias_counts_only_when_the_listing_agrees(listed):
    """The startup check: the table's family holds while a fresh listing
    names it; the same alias with no listing read is unknown."""
    assert _fam("alias-fast") == "gpt-oss"
    listed._alias_seen.clear()                       # no check in this process
    assert _fam("alias-fast") == ""
    assert _fam("kit.glm-5.3-flash") == "glm"   # not an alias: unchanged


def test_a_repointed_alias_is_an_unknown_family(listed, monkeypatch, tmp_path):
    """The listing says alias-fast is now served by a Qwen model: the table's
    gpt-oss no longer holds, so a qwen actor (alias-large) must not get it
    as an "independent" judge -- the gate asks or uses a CHECKED family."""
    MC._remember_served(BLAB, _listing(
        dict(TRUE_TARGETS, **{"alias-fast": "Qwen/Qwen3.9-Next"})))
    assert _fam("alias-fast") == ""
    roster = {"alias-large", "alias-fast"}
    client, perms = _client(monkeypatch, tmp_path, provider="blablador",
                            actor="alias-large", roster=roster)
    r = _gate(perms)
    assert "alias-fast" not in client.client.models, client.client.models
    assert r["asked"] and not r["allowed"], r


def test_a_silent_endpoint_leaves_every_alias_unknown(listed, monkeypatch,
                                                       tmp_path):
    """No listing answered (or it never named the targets): no alias is a
    second family, and an alias actor's action is asked."""
    listed._alias_seen.clear()
    MC._remember_served(BLAB,
                        [{"id": a} for a in TRUE_TARGETS])   # ids, no word on targets
    assert all(_fam(a) == "" for a in TRUE_TARGETS)
    client, perms = _client(monkeypatch, tmp_path, provider="blablador",
                            actor="alias-large", roster=set(TRUE_TARGETS))
    r = _gate(perms)
    assert client.client.models == [] and r["asked"] and not r["allowed"], r


def test_an_old_check_expires(listed, monkeypatch):
    """The check is cached per process for as long as the served-model cache
    keeps the listing it came with, on the monotonic clock: past it the alias
    is unknown again until a listing is read anew."""
    assert listed._ALIAS_CHECK_TTL_S == MC._SERVED_TTL_S
    import time as _clock
    now = _clock.monotonic()
    monkeypatch.setattr(_clock, "monotonic",
                        lambda: now + listed._ALIAS_CHECK_TTL_S + 1)
    assert _fam("alias-fast") == ""


def test_a_wall_clock_step_back_does_not_extend_the_check(listed, monkeypatch):
    """The age is monotonic: a wall clock set back an hour changes nothing."""
    import time as _clock
    real = _clock.time()
    monkeypatch.setattr(_clock, "time", lambda: real - 7200.0)
    assert _fam("alias-fast") == "gpt-oss"


def test_another_endpoints_listing_does_not_vouch(listed):
    """Evidence is keyed by (endpoint, alias): a listing from another host
    that names ``alias-fast`` says nothing about the endpoint the judge
    request goes to."""
    listed._alias_seen.clear()
    MC._remember_served("http://127.0.0.1:9/v1",
                        [{"id": "alias-fast", "root": "gpt-oss"}])
    assert _fam("alias-fast") == ""
    assert MC.model_family("alias-fast", "http://127.0.0.1:9/v1") == "gpt-oss"


# The review's probe cases (round 2): a repointed alias must not pass the
# check through free text, a squashed word, or evidence naming two families.

def _seed(listed, entries):
    listed._alias_seen.clear()
    MC._remember_served(BLAB, entries)


def test_free_text_never_vouches_for_an_alias(listed):
    """Case 4/5: a repointed alias-fast whose description still says GPT-OSS,
    and a Qwen-served alias-glm whose description says "compare glm" -- only
    machine fields count, so both are unknown."""
    _seed(listed, [
        {"id": "alias-large", "root": "Qwen/Qwen3.8-Flash"},
        {"id": "alias-fast", "info": {"id": "alias-fast", "name": "Fast model",
            "meta": {"description": "Qwen3.8-27B (formerly GPT-OSS-120b)"}}},
        {"id": "alias-glm-5.3-flash", "info": {"id": "alias-glm-5.3-flash",
            "meta": {"description": "Qwen3.8 model, not qwen? compare glm"}}},
    ])
    assert _fam("alias-large") == "qwen"
    assert _fam("alias-fast") == ""
    assert _fam("alias-glm-5.3-flash") == ""


def test_a_family_is_matched_as_a_whole_word(listed):
    """Case 6: "big LM" squashed would contain "glm"; the word match does not.
    A version digit after the family still names it (qwen3.8)."""
    _seed(listed, [
        {"id": "alias-glm-5.3-flash", "root": "org/Qwen-big-LM"},
        {"id": "alias-glm-5.3-flash-b", "root": "x"},
        {"id": "alias-large", "root": "qwen3.8-flash"},
    ])
    assert _fam("alias-glm-5.3-flash") == ""
    assert _fam("alias-large") == "qwen"


def test_evidence_naming_two_families_is_unknown(listed):
    """Case 7: a root naming qwen AND gpt-oss cannot prove gpt-oss."""
    _seed(listed, [{"id": "alias-fast", "root": "Qwen/Qwen3.8-gpt-oss-distill"}])
    assert _fam("alias-fast") == ""


def test_a_listing_without_machine_fields_leaves_aliases_unknown(listed):
    """No root/parent/base_model_id at all (an Open-WebUI listing with only
    a name and a description): every alias is unknown -- fail closed."""
    _seed(listed, [{"id": a, "info": {"id": a, "name": r,
                                      "meta": {"description": r}}}
                   for a, r in TRUE_TARGETS.items()])
    assert all(_fam(a) == "" for a in TRUE_TARGETS)


def test_two_qwen_aliases_never_make_a_two_family_allow(listed, monkeypatch,
                                                         tmp_path):
    """Case 10: alias-fast and alias-glm both really served by Qwen, their
    free text still naming the old models, actor alias-large (Qwen). Neither
    may be a judge, so there is no primary and no confirmation: asked."""
    _seed(listed, [
        {"id": "alias-large", "root": "Qwen/Qwen3.8-Flash"},
        {"id": "alias-fast", "info": {"id": "alias-fast",
            "meta": {"description": "Qwen3.8-27B (formerly GPT-OSS-120b)"}}},
        {"id": "alias-glm-5.3-flash", "info": {"id": "alias-glm-5.3-flash",
                                               "name": "Qwen big LM"}},
    ])
    served = {"alias-large", "alias-fast", "alias-glm-5.3-flash"}
    primary = MC.classifier_choice(served=served, session_model="alias-large",
                                   cfg_model="kit.mistral-small-4-119b-a8b",
                                   cfg_explicit=False, base_url=BLAB)
    assert primary == ""
    client, perms = _client(monkeypatch, tmp_path, provider="blablador",
                            actor="alias-large", roster=served)
    r = _gate(perms)
    assert client.client.models == [] and r["asked"] and not r["allowed"], r


def test_the_check_is_fed_by_the_listing_fetch_itself(listed, monkeypatch):
    """One place: the real ``/v1/models`` fetch records the evidence, so the
    roster gate's and the classifier's fetches both refresh the check."""
    listed._alias_seen.clear()
    monkeypatch.setattr(MC, "_http_get_json",
                        lambda *a, **k: {"data": _listing(TRUE_TARGETS)})
    monkeypatch.setattr(MC, "_SERVED_CACHE", {})
    assert MC.kit_models_served(BLAB, "", fetch=True)
    assert _fam("alias-glm-5.3-flash") == "glm"


# ------------------------------------------------------------- roster check

_MEMBER = r'''import json, sys
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(__import__("os").getpid()),
                  "tool_calls": [], "text": "ok"}))
'''


class _Models(BaseHTTPRequestHandler):
    path_hits = 0
    answer: dict = {}

    def do_GET(self):                      # noqa: N802 (http.server's spelling)
        type(self).path_hits += 1
        if not self.path.rstrip("/").endswith("/models"):
            self.send_response(404)
            self.end_headers()
            return
        body = json.dumps(type(self).answer).encode()
        self.send_response(200)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, *a):
        pass


@pytest.fixture
def endpoint(monkeypatch):
    from delfin.agent.swarm import roster
    _Models.path_hits = 0
    _Models.answer = {"data": [{"id": "alias-served-flash"}]}
    srv = HTTPServer(("127.0.0.1", 0), _Models)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_port}/v1"
    monkeypatch.setattr(roster, "endpoint_for",
                        lambda provider: base if provider == "kit" else "")
    monkeypatch.setattr(roster, "_failed_at", {})
    monkeypatch.setattr(MC, "_SERVED_CACHE", {})
    # The credential lookup would reach a real store; a listed model needs
    # none, and the refusal path must not depend on one being present. The
    # patch sits on credential_read (the one function roster calls), not on
    # the store module: the archive copy of the base tree extracts the store
    # module as a 0-byte file (its name matches the harness secret deny-glob),
    # and credential_read is what roster.py imports by name anyway.
    monkeypatch.setattr("delfin.agent.credential_read.read_credential",
                        lambda *a, **k: "")
    yield srv
    srv.shutdown()
    srv.server_close()


@pytest.fixture
def waves(tmp_path, monkeypatch):
    from delfin.agent.swarm import wave
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member)])
    return {"root": root, "repo": repo}


def _task(tid="m1", model="alias-served-flash", provider="kit"):
    return {"id": tid, "brief": "write a report", "provider": provider,
            "model": model, "base": "main", "no_realrun": True}


def _events(run):
    from delfin.agent.swarm import wave
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]


def test_a_start_names_the_models_the_endpoint_dropped(endpoint, waves):
    """RED on main: the start's return has no such key, no roster_gap event
    exists, and ``wave status`` shows nothing -- the provider's whole
    ranked roster had vanished from the listing and nobody said so until a
    member died on the 404. Here all three name the dropped models."""
    from delfin.agent.swarm import wave
    out = wave.start("r1", [_task()], str(waves["repo"]), wait=False)
    assert out["started"] == ["m1"], out          # the member's own model is served
    wanted = MC.MODEL_PREFERENCE_BY_PROVIDER["kit"]
    gaps = out["roster_gaps"]                      # KeyError on main
    named = gaps["kit"]
    assert all(m in named for m in wanted), (named, wanted)
    ev = [e for e in _events("r1") if e["kind"] == "roster_gap"]
    assert len(ev) == 1 and ev[0]["provider"] == "kit", ev
    assert sorted(ev[0]["dropped"]) == sorted(wanted), ev
    st = wave.status("r1")
    assert all(m in st["roster_gaps"]["kit"] for m in wanted), st["roster_gaps"]


def test_the_same_gap_is_recorded_once_however_often_start_runs(endpoint, waves):
    """RED on main (no events at all). The tick drives ``start`` every few
    seconds: the sentence may be refreshed in the state, but the event log
    gets ONE roster_gap per change -- refuse_start's rule, or the log drowns."""
    from delfin.agent.swarm import wave
    wave.start("r2", [_task()], str(waves["repo"]), wait=False)
    wave.start("r2", [_task()], str(waves["repo"]), wait=False)
    wave.start("r2", [_task()], str(waves["repo"]), wait=False)
    assert len([e for e in _events("r2")
                if e["kind"] == "roster_gap"]) == 1


def test_a_recovered_listing_clears_the_gap_from_status(endpoint, waves):
    """RED on main (no key to clear). The state row is the CURRENT answer,
    written whole by each check: list every roster model again and the
    next start clears it -- a stale gap is worse than none."""
    from delfin.agent.swarm import wave
    wave.start("r3", [_task()], str(waves["repo"]), wait=False)
    assert wave.status("r3")["roster_gaps"]
    wanted = MC.MODEL_PREFERENCE_BY_PROVIDER["kit"]
    _Models.answer = {"data": [{"id": m} for m in wanted]
                      + [{"id": "alias-served-flash"}]}
    MC._SERVED_CACHE.clear()
    monkey_out = wave.start("r3", [_task()], str(waves["repo"]), wait=False)
    assert monkey_out["roster_gaps"] == {}, monkey_out
    assert wave.status("r3")["roster_gaps"] == {}


def test_an_unreadable_listing_names_nothing_and_starts_anyway(endpoint, waves):
    """A listing that cannot be read proves nothing, so the self-check names
    no dropped model and the member starts as it always did. Red on base for
    the START-SIDE half: the key is on the start's own return even when it
    is empty -- a caller can tell "checked, nothing lost" from "never
    checked", which base's dict cannot say."""
    from delfin.agent.swarm import wave
    _Models.answer = {}                     # nothing read
    out = wave.start("r4", [_task()], str(waves["repo"]), wait=False)
    assert out["started"] == ["m1"], out
    assert "roster_gaps" in out, out        # key present, value empty
    assert not out["roster_gaps"]
    assert not [e for e in _events("r4") if e["kind"] == "roster_gap"]


def test_a_full_listing_never_reports_a_gap(endpoint, waves):
    """The check only fires on a REAL loss -- with every roster model
    served, the start's ``roster_gaps`` stays empty and the event log names
    nothing (drop any served id and the named test above fails). Red on
    base for the key itself: with the check in place the key is always on
    the return -- empty means "checked, nothing lost", which base's dict
    could not distinguish from "never checked"."""
    from delfin.agent.swarm import wave
    wanted = MC.MODEL_PREFERENCE_BY_PROVIDER["kit"]
    _Models.answer = {"data": [{"id": m} for m in wanted]
                      + [{"id": "alias-served-flash"}]}
    out = wave.start("r5", [_task()], str(waves["repo"]), wait=False)
    assert out["started"] == ["m1"], out
    assert "roster_gaps" in out, out        # key present, value empty
    assert not out["roster_gaps"]
    assert not [e for e in _events("r5") if e["kind"] == "roster_gap"]
