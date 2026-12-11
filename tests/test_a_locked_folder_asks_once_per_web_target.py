"""A locked folder asks once per web target and session, not once per call.

Measured 2026-12-09: a research turn in an office folder (a locked scope)
put 20 approval dialogs in front of the person -- 12 web searches and 8
fetches of one host the person had named ("aus PubChem") -- and the person
said yes to every one. The protection stays where it bites: a payload in a
query, a host nobody named, a call a person refused.
"""
from __future__ import annotations

import pathlib
import tempfile
import threading
import time

import pytest

from delfin.agent import api_client as A
from delfin.agent import egress_proxy as EP
from delfin.agent import subagents as SA
from delfin.agent import tainted_turn as T


def _perms(asked: list):
    ws = pathlib.Path(tempfile.mkdtemp(prefix="ws_"))
    p = A.KitToolPermissions(workspace=ws, agent_role="office_agent")
    p.mode = "acceptEdits"
    p.confirm_callback = lambda n, a, prev: (asked.append((n, prev)), True)[1]
    return p


def _gate(name, args, perms):
    ex = A._DocToolExecutor.__new__(A._DocToolExecutor)
    return ex._run_permission_gate(name, args, perms)


def test_web_searches_are_asked_once_per_session():
    asked: list = []
    perms = _perms(asked)
    for q in ("sodium borohydride benzaldehyde", "benzyl alcohol density",
              "NaBH4 reduction methanol yield"):
        assert _gate("web_search", {"query": q}, perms) is None
    assert len(asked) == 1


def test_fetches_are_asked_once_per_host():
    asked: list = []
    perms = _perms(asked)
    for path in ("a", "b", "c"):
        assert _gate("web_fetch", {"url": f"https://github.com/{path}"},
                     perms) is None
    assert len(asked) == 1
    _gate("web_fetch", {"url": "https://pypi.org/project/x"}, perms)
    assert len(asked) == 2          # another host is its own question


def test_a_no_is_not_remembered_as_a_yes():
    asked: list = []
    perms = _perms(asked)
    perms.confirm_callback = lambda n, a, prev: (asked.append(n), False)[1]
    assert _gate("web_search", {"query": "first"}, perms) is not None
    assert _gate("web_search", {"query": "second"}, perms) is not None
    assert len(asked) == 2


def test_a_query_carrying_encoded_data_is_still_judged_after_a_yes():
    asked: list = []
    perms = _perms(asked)
    assert _gate("web_search", {"query": "benzaldehyde"}, perms) is None
    n = len(asked)
    _gate("web_search", {"query": "q8ZpX3kLmN2vB7cR9tY4wQ1eH6jU0sFdGaPo"},
          perms)
    assert len(asked) > n           # the payload check asked again


def test_naming_the_service_covers_its_official_host():
    said = "Hol die Stoffdaten aus PubChem und die DOIs"
    assert T.host_named("pubchem.ncbi.nlm.nih.gov", said)
    assert T.host_named("doi.org", said)
    assert not T.host_named("pubchem.example.com", said)
    assert not T.host_named("r.jina.ai", said)
    out = T.classify_call("web_fetch", {
        "url": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
               "benzaldehyde/property/MolecularWeight/JSON"})
    assert T.covered(out, said)


def test_a_call_the_tainted_gate_just_approved_is_not_asked_again():
    """The same fetch came to the person twice in a row: once from the
    tainted-turn gate, once from the folder lock (2026-12-09)."""
    asked: list = []
    perms = _perms(asked)
    args = {"url": "https://github.com/x"}
    perms._tainted_approved = {A._tool_action_signature("web_fetch", args)}
    assert _gate("web_fetch", args, perms) is None
    assert asked == []


PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{}/JSON"


@pytest.fixture
def proxy(monkeypatch):
    """The host decision in force, as on the Pi (network mode proxy)."""
    px = EP.EgressProxy(allowed_domains=["docs.allowed.test"],
                        allowed_ports=[80, 443],
                        upload_ask_bytes=1024 * 1024)
    monkeypatch.setattr(EP, "_PROXY", px)
    monkeypatch.setattr(EP, "network_mode", lambda: "proxy")
    yield px
    px.close()


def test_the_folder_lock_and_the_host_decision_ask_once(proxy):
    """One host came to the person twice: the folder lock asked, then the
    host decision asked again for the next URL (2026-12-09)."""
    asked: list = []
    perms = _perms(asked)
    for cid in (240, 244, 4311764):
        assert _gate("web_fetch", {"url": PUBCHEM.format(cid)}, perms) is None
    assert len(asked) == 1


def test_a_sub_agent_keeps_the_sessions_yes(proxy):
    """Three research sub-agents asked for the same host, each twice."""
    asked: list = []
    parent = _perms(asked)
    assert _gate("web_fetch", {"url": PUBCHEM.format(240)}, parent) is None
    for _ in range(3):
        child = SA._derive_perms(parent, "acceptEdits")
        assert child is not parent
        assert _gate("web_fetch", {"url": PUBCHEM.format(244)}, child) is None
    assert len(asked) == 1


def test_a_sub_agent_yes_also_covers_the_parent(proxy):
    asked: list = []
    parent = _perms(asked)
    child = SA._derive_perms(parent, "acceptEdits")
    assert _gate("web_fetch", {"url": PUBCHEM.format(240)}, child) is None
    assert _gate("web_fetch", {"url": PUBCHEM.format(244)}, parent) is None
    assert len(asked) == 1


def test_parallel_calls_wait_for_the_first_answer(proxy):
    """Three calls at once opened three dialogs for one host."""
    asked: list = []
    release = threading.Event()
    perms = _perms(asked)

    def slow_yes(n, a, prev):
        asked.append(n)
        release.wait(5)
        return True

    perms.confirm_callback = slow_yes
    results: list = []
    threads = [threading.Thread(target=lambda c=cid: results.append(
        _gate("web_fetch", {"url": PUBCHEM.format(c)},
              SA._derive_perms(perms, "acceptEdits"))))
        for cid in (240, 244, 4311764)]
    for t in threads:
        t.start()
    time.sleep(0.3)
    release.set()
    for t in threads:
        t.join(10)
    assert results == [None, None, None]
    assert len(asked) == 1


def test_a_refusal_still_refuses_the_waiting_calls_ask(proxy):
    asked: list = []
    perms = _perms(asked)
    perms.confirm_callback = lambda n, a, prev: (asked.append(n), False)[1]
    assert _gate("web_fetch", {"url": PUBCHEM.format(240)}, perms) is not None
    child = SA._derive_perms(perms, "acceptEdits")
    assert _gate("web_fetch", {"url": PUBCHEM.format(244)}, child) is not None


def test_naming_pubchem_in_a_message_lets_it_be_read_unasked(proxy):
    asked: list = []
    perms = _perms(asked)
    A._note_user_named_urls(perms, "Prüf die Stoffdaten an PubChem.")
    assert "pubchem.ncbi.nlm.nih.gov" in EP.user_named_hosts(perms)
    assert _gate("web_fetch", {"url": PUBCHEM.format(240)}, perms) is None
    child = SA._derive_perms(perms, "acceptEdits")
    assert _gate("web_fetch", {"url": PUBCHEM.format(244)}, child) is None
    assert asked == []
    # A host the message did not name is still asked.
    _gate("web_fetch", {"url": "https://example.org/x"}, perms)
    assert len(asked) >= 1


INVENTED = ("https://routify-file-proxy-sg.oss-ap-southeast-1.aliyuncs.com/"
            "proxy_temp_file/production/2026-07-30/"
            "trace_21010ca817853770368612023e0bee/"
            "requestId_0d2394c8a1f04e5b9c7d2e6f1a3b5c7d/f6055c46"
            "?Expires=1816481041&OSSAccessKeyId=LTAIexampleQ8ZpX3kLmN"
            "&Signature=q8ZpX3kLmN2vB7cR9tY4wQ1eH6jU0sFdGaPo")


def test_a_composed_url_with_data_on_an_unknown_host_is_refused_unasked(proxy):
    """The model meant PubChem and produced file-proxy links instead; each
    became two dialogs the person could not judge (2026-12-09)."""
    asked: list = []
    perms = _perms(asked)
    why = A._web_egress_refusal("web_fetch", {"url": INVENTED}, perms)
    assert why and "without asking" in why and "verify_source" in why
    assert asked == []


def test_the_same_url_typed_by_the_person_is_read(proxy):
    asked: list = []
    perms = _perms(asked)
    A._note_user_named_urls(perms, f"Lies bitte {INVENTED}")
    assert A._web_egress_refusal("web_fetch", {"url": INVENTED}, perms) is None


def test_a_plain_url_on_an_unknown_host_is_still_a_question(proxy):
    asked: list = []
    perms = _perms(asked)
    assert A._web_egress_refusal(
        "web_fetch", {"url": "https://www.example.org/page"}, perms) is None
    assert len(asked) == 1


def test_a_yes_after_untrusted_text_is_not_asked_again_by_the_host_check(
        proxy):
    """After a page was read, one fetch of a new host came as two dialogs:
    the untrusted-text gate, then the host decision (2026-12-09)."""
    asked: list = []
    perms = _perms(asked)
    perms.turn_untrusted_sources = ("web_fetch",)
    url = "https://chemicalsafety.ilo.org/dyn/icsc/showcard.display"
    assert _gate("web_fetch", {"url": url}, perms) is None
    assert len(asked) == 1


ICSC = "https://chemicalsafety.ilo.org/dyn/icsc/showcard.display?p_card_id={}&p_version=2&p_lang=en"


def test_pages_of_a_host_allowed_after_untrusted_text_are_asked_once(proxy):
    """One safety-data site came as ten dialogs in one turn, one per card."""
    asked: list = []
    perms = _perms(asked)
    perms.turn_untrusted_sources = ("web_fetch",)
    for card in ("0102", "1670", "0103", "0044", "0563"):
        assert _gate("web_fetch", {"url": ICSC.format(card)}, perms) is None
    assert len(asked) == 1


def test_after_untrusted_text_a_data_carrying_url_to_an_allowed_host_is_asked(
        proxy):
    asked: list = []
    perms = _perms(asked)
    perms.turn_untrusted_sources = ("web_fetch",)
    assert _gate("web_fetch", {"url": ICSC.format("0102")}, perms) is None
    n = len(asked)
    _gate("web_fetch", {"url": "https://chemicalsafety.ilo.org/x?"
                               "d=q8ZpX3kLmN2vB7cR9tY4wQ1eH6jU0sFdGaPo"},
          perms)
    assert len(asked) > n


# --- The yes covers exactly one host of one session -------------------------
# Review pins: a host-shaped string that is not the host allowed must be its
# own question, and a new session starts with no answers.


@pytest.mark.parametrize("other", [
    "https://github.com@evil.example/x",        # userinfo names github.com
    "https://github.com.evil.example/x",        # github.com as a label prefix
    "https://evil.example/github.com",          # github.com in the path
    "https://evilgithub.com/x",                 # github.com as a suffix
])
def test_a_yes_for_one_host_does_not_cover_a_lookalike(other):
    asked: list = []
    perms = _perms(asked)
    assert _gate("web_fetch", {"url": "https://github.com/a"}, perms) is None
    assert len(asked) == 1
    _gate("web_fetch", {"url": other}, perms)
    assert len(asked) == 2, f"{other} rode on the yes for github.com"


def test_case_and_a_trailing_dot_are_the_same_host_not_a_new_one():
    asked: list = []
    perms = _perms(asked)
    assert _gate("web_fetch", {"url": "https://GitHub.COM./a"}, perms) is None
    assert _network_key("https://github.com/b") in perms.network_answers


def _network_key(url):
    return A._network_session_key("web_fetch", {"url": url})


def test_a_new_session_asks_again():
    asked: list = []
    first = _perms(asked)
    assert _gate("web_fetch", {"url": "https://github.com/a"}, first) is None
    second = _perms(asked)
    _gate("web_fetch", {"url": "https://github.com/a"}, second)
    assert len(asked) == 2
