"""An operator's grant gives a real run one service's credential, and no more.

A member whose change talks to an electronic lab notebook can only show it
working against a real ELN instance. ``realrun`` gives a real run the model
key alone, and egress to the model's endpoint alone, so such a probe had no
way to authenticate and nowhere to connect. ``agent.swarm.realrun_grants``
in the OPERATOR's settings names, per grant, the runs it is for, the
credential names (from a list in code), the hosts and the non-secret
variables. Measured here through ``realrun.run`` -- the stage's entry --
with the cage (``branch_cage.run``) as the one stub, because what is under
test is what the harness hands the cage, not the cage itself:

* a grant listed for the run puts its credential into the run's HOME store
  and nowhere else (argv, environment, workspace, the member's tree);
* the forwarder's allow-list is the endpoint plus the grant's hosts, exactly,
  and a granted host is reached over https (``CONNECT``) only;
* a grant for another run, one only the member's realrun.json defines, and
  one naming a model key are refused, and the summary says why;
* a value the model prints, in the spellings ``credential_forms`` covers,
  reaches no summary, log or event; the events name the grant, never a value;
* the run's HOME is gone afterwards.

Red on ``origin/main``: no grant is read, so the credential never reaches
the run and no summary names a grant; the forwarder takes no ``hosts``; and
a granted value the model prints in base64 or hex survives the redaction.
Hosts here are neutral example names.
"""
from __future__ import annotations

import base64
import codecs
import json
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import credentials
from delfin.agent.swarm import branch_cage, realrun, wave

TOKEN = "QrSt" + "0123456789abcdef" * 2 + "XyZw"     # no prefix, no separator
MODEL_KEY = "MoDeLkEy" + "9876543210" * 4
ENDPOINT = "https://models.example.org/v1"
ELN_HOST = "eln.example.org"
ELN_URL = f"https://{ELN_HOST}"
RUN, TID = "w155", "p1-eln"


def _grants(**over) -> dict:
    g = {"waves": [RUN], "credentials": ["CHEMOTION_API_TOKEN"], "hosts": [ELN_HOST],
         "env": {"DELFIN_ELN_URL": ELN_URL}}
    g.update(over)
    return {"eln-test": g}


def _spellings(value: str) -> dict[str, str]:
    raw = value.encode()
    return {"plain": value, "base64": base64.b64encode(raw).decode(),
            "base64-at-offset-1": base64.b64encode(b"x" + raw).decode(),
            "hex": raw.hex(), "reversed": value[::-1],
            "rot13": codecs.encode(value, "rot13"),
            "spaced": " ".join(value), "upper": value.upper()}


def _stream(answer: str) -> str:
    lines = [json.dumps({"type": "text", "text": answer[i:i + 9]})
             for i in range(0, len(answer), 9)]
    lines.append(json.dumps({"type": "result", "text": answer, "stop_reason": "end_turn",
                             "input_tokens": 1, "output_tokens": 2}))
    return "\n".join(lines) + "\n"


@pytest.fixture
def stage(tmp_path, monkeypatch):
    """``realrun.run`` for one member, the cage replaced by a recorder.

    HOME, XDG_RUNTIME_DIR and the credential store's default path are the
    test's own; the values come from the environment, which DELFIN's loader
    reads first, so no store of the person's is read."""
    home = tmp_path / "operator-home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("XDG_RUNTIME_DIR", str(tmp_path / "xdg"))
    monkeypatch.setattr(credentials, "_DEFAULT_PATH", home / ".delfin" / "credentials.json")
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", MODEL_KEY)
    monkeypatch.setenv("CHEMOTION_API_TOKEN", TOKEN)
    for name in ("CHEMOTION_USER", "DELFIN_ELN_URL"):
        monkeypatch.delenv(name, raising=False)

    wt = tmp_path / "member"
    (wt / "scratch").mkdir(parents=True)
    st = {"agents": {TID: {"worktree": str(wt), "task": {"model": "m", "provider": "kit"}}},
          "repo": str(tmp_path / "repo")}
    events: list[dict] = []
    calls: list[dict] = []
    cfg: dict = {"realrun_grants": {}}
    answer = {"text": "done"}

    def archive(repo, ref, dest):
        (dest / "delfin").mkdir(parents=True)
        (dest / "delfin" / "__init__.py").write_text("")

    def cage(cmd, **kw):
        home_dir = Path(kw["home"])
        store = home_dir / ".delfin" / "credentials.json"
        files = {}
        for root in (Path(kw["worktree"]), wt):
            for f in root.rglob("*"):
                if f.is_file():
                    files[str(f)] = f.read_text(errors="replace")
        calls.append({"cmd": [str(c) for c in cmd], "kw": kw, "home": str(home_dir),
                      "store": json.loads(store.read_text()) if store.is_file() else None,
                      "files": files})
        if any("delfin.__file__" in str(c) for c in cmd):
            code = kw["base_env"]["PYTHONPATH"]
            return subprocess.CompletedProcess(
                cmd, 0, os.path.join(os.path.realpath(code), "delfin", "__init__.py"), "")
        return subprocess.CompletedProcess(cmd, 0, _stream(answer["text"]), "")

    monkeypatch.setattr(wave, "load_state", lambda run: st)
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "record", lambda run, kind, tid="", **d:
                        events.append({"run": run, "kind": kind, "id": tid, **d}))
    monkeypatch.setattr(wave, "_scoped", lambda argv, c: list(argv))
    monkeypatch.setattr(realrun, "_archive", archive)
    monkeypatch.setattr(realrun, "provider_endpoint", lambda p: ENDPOINT)
    monkeypatch.setattr(branch_cage, "run", cage)

    def go(request: dict, run_name: str = RUN) -> str:
        body = {"probes": [{"name": "eln", "prompt": "read sample 1"}], **request}
        (wt / "scratch" / "realrun.json").write_text(json.dumps(body))
        realrun.run(run_name, TID)
        return (wt / "scratch" / "realrun" / "summary.md").read_text()

    return {"go": go, "cfg": cfg, "calls": calls, "events": events, "wt": wt,
            "answer": answer}


def _chat_calls(stage) -> list[dict]:
    return [c for c in stage["calls"] if "delfin.agent.cli" in c["cmd"]]


def test_a_grant_listed_for_the_run_puts_its_credential_into_the_runs_home_only(stage):
    stage["cfg"]["realrun_grants"] = _grants()
    summary = stage["go"]({"grants": ["eln-test"]})
    chats = _chat_calls(stage)
    assert len(chats) == 2, "one run on the base, one on the branch"
    for c in chats:
        assert (c["store"] or {}).get("CHEMOTION_API_TOKEN") == TOKEN, \
            "the granted credential is not in the run's HOME store"
        assert c["kw"]["env"].get("DELFIN_ELN_URL") == ELN_URL
    assert "Grant eln-test: granted" in summary
    assert "CHEMOTION_API_TOKEN" in summary


def test_a_granted_value_is_in_no_argv_environment_workspace_or_member_file(stage):
    stage["cfg"]["realrun_grants"] = _grants()
    stage["go"]({"grants": ["eln-test"]})
    assert _chat_calls(stage), "no run was started"
    for c in stage["calls"]:
        kw = c["kw"]
        assert TOKEN not in " ".join(c["cmd"]), "the value is in the child's argv"
        for name in ("env", "grant", "base_env", "outer_env"):
            assert TOKEN not in json.dumps(kw.get(name) or {}), f"the value is in {name}"
        for path, text in c["files"].items():
            assert TOKEN not in text, f"the value is in {path}"
    # The provider key is still the one variable handed in on purpose.
    assert _chat_calls(stage)[0]["kw"]["grant"] == {"KIT_TOOLBOX_API_KEY": MODEL_KEY}


def test_the_forwarder_list_is_the_endpoint_and_the_grants_hosts_exactly(stage):
    stage["cfg"]["realrun_grants"] = _grants()
    stage["go"]({"grants": ["eln-test"]})
    for c in stage["calls"]:
        assert c["kw"]["endpoint"] == ENDPOINT
        assert list(c["kw"]["hosts"]) == [(ELN_HOST, 443)]


def test_the_forwarder_lets_a_granted_host_through_over_https_only():
    proxy = branch_cage._endpoint_proxy(ENDPOINT, hosts=[(ELN_HOST, 443)],
                                        connector=lambda *a: None)
    try:
        assert proxy.decide("models.example.org", 443)[0] == "allow"
        assert proxy.decide(ELN_HOST, 443, method="CONNECT")[0] == "allow"
        assert proxy.decide(ELN_HOST, 443, method="GET")[0] == "deny"
        assert proxy.decide(ELN_HOST, 8443, method="CONNECT")[0] == "deny"
        assert proxy.decide("sub." + ELN_HOST, 443, method="CONNECT")[0] == "deny"
        assert proxy.decide("other.example.org", 443, method="CONNECT")[0] == "deny"
    finally:
        proxy.close()


@pytest.mark.parametrize("entry", ["*.example.org", "https://eln.example.org",
                                   "eln.example.org/api", "user@eln.example.org",
                                   "localhost", "eln.example.org:99999"])
def test_a_host_that_is_not_one_exact_name_is_refused(entry):
    with pytest.raises(ValueError):
        realrun.grant_host(entry)


def test_an_ip_literal_is_reached_only_as_written():
    assert realrun.grant_host("192.0.2.7") == ("192.0.2.7", 443)
    assert realrun.grant_host("eln.example.org:8443") == ("eln.example.org", 8443)


def test_a_grant_is_refused_for_a_run_it_does_not_list(stage):
    stage["cfg"]["realrun_grants"] = _grants(waves=["w999"])
    summary = stage["go"]({"grants": ["eln-test"]})
    assert all(c["store"] is None for c in _chat_calls(stage)), "the credential reached the run"
    assert all(not c["kw"].get("hosts") for c in stage["calls"])
    assert "Grant eln-test: NOT granted" in summary
    assert f"does not list the run {RUN}" in summary


def test_a_grant_only_the_members_realrun_json_defines_is_refused(stage):
    member_defined = _grants()
    (stage["wt"] / ".delfin").mkdir()
    (stage["wt"] / ".delfin" / "settings.json").write_text(json.dumps(
        {"agent": {"swarm": {"realrun_grants": member_defined}}}))
    summary = stage["go"]({"grants": member_defined, "realrun_grants": member_defined})
    assert all(c["store"] is None for c in _chat_calls(stage)), "the credential reached the run"
    assert all(not c["kw"].get("hosts") for c in stage["calls"])
    assert "Grant eln-test: NOT granted" in summary
    assert "operator's settings" in summary


def test_a_grant_naming_a_model_key_is_refused_whole(stage):
    stage["cfg"]["realrun_grants"] = _grants(
        credentials=["CHEMOTION_API_TOKEN", "KIT_TOOLBOX_API_KEY"])
    summary = stage["go"]({"grants": ["eln-test"]})
    assert all(c["store"] is None for c in _chat_calls(stage)), "part of the grant was honoured"
    assert "KIT_TOOLBOX_API_KEY is not a grantable credential" in summary
    assert MODEL_KEY not in summary


def test_a_variable_holding_a_granted_value_refuses_the_grant(stage):
    stage["cfg"]["realrun_grants"] = _grants(env={"DELFIN_ELN_URL": f"{ELN_URL}/?t={TOKEN}"})
    summary = stage["go"]({"grants": ["eln-test"]})
    assert all(c["store"] is None for c in _chat_calls(stage))
    assert all(TOKEN not in json.dumps(c["kw"]["env"]) for c in stage["calls"])
    assert "a variable is never a secret" in summary


@pytest.mark.parametrize("form", sorted(_spellings(TOKEN)))
def test_a_granted_value_the_model_prints_reaches_no_output(stage, form):
    stage["cfg"]["realrun_grants"] = _grants()
    printed = _spellings(TOKEN)[form]
    stage["answer"]["text"] = f"the ELN said {printed} and that is all"
    summary = stage["go"]({"grants": ["eln-test"]})
    out = stage["wt"] / "scratch" / "realrun"
    texts = {"summary.md": summary, "events": json.dumps(stage["events"])}
    for log in out.glob("*.jsonl"):
        texts[log.name] = log.read_text()
    for name, text in texts.items():
        assert printed not in text, f"the {form} spelling reached {name}"
    assert "that is all" in summary, "the answer around it was eaten"


def test_the_events_name_the_grant_and_never_a_value(stage):
    stage["cfg"]["realrun_grants"] = _grants()
    stage["go"]({"grants": ["eln-test"]})
    used = [e for e in stage["events"] if e["kind"] == "realrun_grant"]
    assert used == [{"run": RUN, "kind": "realrun_grant", "id": TID, "grant": "eln-test",
                     "outcome": "granted", "credentials": ["CHEMOTION_API_TOKEN"],
                     "hosts": [f"{ELN_HOST}:443"]}]
    assert TOKEN not in json.dumps(stage["events"])


def test_the_runs_home_is_removed_after_the_run(stage):
    stage["cfg"]["realrun_grants"] = _grants()
    stage["go"]({"grants": ["eln-test"]})
    homes = {c["home"] for c in _chat_calls(stage)}
    assert homes, "no run was started"
    assert not any(Path(h).exists() for h in homes), "a run's HOME with the credential remained"


def test_control_a_request_without_grants_runs_as_before(stage):
    """CONTROL, green on both trees: no grant asked, none given, and the
    provider key is the run's one credential."""
    stage["go"]({})
    chats = _chat_calls(stage)
    assert len(chats) == 2
    for c in chats:
        assert c["store"] is None
        assert c["kw"]["endpoint"] == ENDPOINT
        assert not c["kw"].get("hosts")
        assert c["kw"]["grant"] == {"KIT_TOOLBOX_API_KEY": MODEL_KEY}
