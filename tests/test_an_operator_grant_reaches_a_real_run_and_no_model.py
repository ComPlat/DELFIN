"""An operator's grant lets a real run use one service's credential -- and
the run never holds it, nor the model key.

A member whose change talks to an electronic lab notebook can only show it
working against a real ELN instance. ``agent.swarm.realrun_grants`` in the
OPERATOR's settings names, per grant, the runs (``waves``) and optionally
the members (``members``) it is for, the credential name (from a table in
code), the hosts and the non-secret variables. Measured here through
``realrun.run`` -- the stage's entry -- with the cage (``branch_cage.run``)
as the one stub, because what is under test is what the harness hands the
cage:

* neither the model key nor a granted value is in anything the child gets:
  argv, environment, HOME, workspace, the member's tree. The child gets the
  credentials' NAMES with a placeholder; the forwarder (``inject``) holds
  the values and adds them upstream (the forwarder itself:
  test_a_real_run_holds_no_credential_the_forwarder_adds_it.py);
* the forwarder answers exactly the endpoint and the grant's hosts;
* a grant for another run or another member, one only the member's
  realrun.json defines, and one naming a model key are refused, and the
  summary says why;
* a value the model prints, in the spellings ``credential_forms`` covers,
  reaches no summary, log or event (a second line: the run cannot print a
  value it never had); the events name the grant, never a value;
* a refusal the stage hands the member is redacted of every held key;
* the run's temporary trees are removed, and a killed harness's leftovers
  are swept once old and unused.

Red on ``origin/main``: the model key is the child's ``grant=`` variable and
no grant is read; red on 46704dc90: the granted token is in the child's
HOME store and the model key in its environment. Hosts are neutral
example names.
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
        # The commit the archive says it cut from: ``run`` records this and
        # passes it to the repo workspace, so a stub that returns nothing is
        # no longer accepted -- and this fixture's repository path is not a
        # real repository, so the sha is a fixed one.
        return "0" * 39 + ("1" if ref == "main" else "2")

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


def _injected(call) -> dict:
    """``{(host, port): Injection}`` the call handed the cage's forwarder."""
    return {(i.host, i.port): i for i in (call["kw"].get("inject") or [])}


def test_a_granted_credential_is_spent_by_the_forwarder_and_the_run_gets_its_name(stage):
    stage["cfg"]["realrun_grants"] = _grants()
    summary = stage["go"]({"grants": ["eln-test"]})
    chats = _chat_calls(stage)
    assert len(chats) == 2, "one run on the base, one on the branch"
    for c in chats:
        assert c["store"] is None, "a credential store was written into the run's HOME"
        inj = _injected(c)
        assert inj[(ELN_HOST, 443)].value == f"Bearer {TOKEN}"
        assert inj[(ELN_HOST, 443)].header == "Authorization"
        assert c["kw"]["grant"] == {"KIT_TOOLBOX_API_KEY": realrun.PLACEHOLDER,
                                    "CHEMOTION_API_TOKEN": realrun.PLACEHOLDER}
        assert c["kw"]["env"].get("DELFIN_ELN_URL") == ELN_URL
    assert "Grant eln-test: granted" in summary
    assert "CHEMOTION_API_TOKEN" in summary


@pytest.mark.parametrize("granted", [True, False])
def test_no_real_value_is_in_the_childs_argv_environment_home_or_workspace(stage, granted):
    """What ``_one`` hands the cage, every call (the import check and the
    run, base and branch): the model key and the granted token are in none
    of it. On main the key was the child's ``grant=`` variable; on the
    grants commit the token was in the child's HOME store."""
    if granted:
        stage["cfg"]["realrun_grants"] = _grants()
    stage["go"]({"grants": ["eln-test"]} if granted else {})
    assert _chat_calls(stage), "no run was started"
    for c in stage["calls"]:
        kw = c["kw"]
        argv = " ".join(c["cmd"])
        for value, what in ((MODEL_KEY, "model key"), (TOKEN, "granted token")):
            assert value not in argv, f"the {what} is in the child's argv"
            for name in ("env", "grant", "base_env", "outer_env"):
                assert value not in json.dumps(kw.get(name) or {}), f"the {what} is in {name}"
            assert value not in json.dumps(c["store"] or {}), f"the {what} is in its HOME"
            for path, text in c["files"].items():
                assert value not in text, f"the {what} is in {path}"
    # The key is the forwarder's: it adds it to the endpoint's requests.
    inj = _injected(_chat_calls(stage)[0])
    assert inj[("models.example.org", 443)].value == f"Bearer {MODEL_KEY}"


def test_the_forwarder_answers_the_endpoint_and_the_grants_hosts_exactly(stage):
    stage["cfg"]["realrun_grants"] = _grants()
    stage["go"]({"grants": ["eln-test"]})
    for c in stage["calls"]:
        assert c["kw"]["endpoint"] == ENDPOINT
        assert set(_injected(c)) == {("models.example.org", 443), (ELN_HOST, 443)}


@pytest.mark.parametrize("entry", ["*.example.org", "https://eln.example.org",
                                   "eln.example.org/api", "user@eln.example.org",
                                   "localhost", "eln.example.org:99999",
                                   "eln.example.org:0", "eln.example.org:"])
def test_a_host_that_is_not_one_exact_name_is_refused(entry):
    with pytest.raises(ValueError):
        realrun.grant_host(entry)


def test_an_ip_literal_is_reached_only_as_written():
    assert realrun.grant_host("192.0.2.7") == ("192.0.2.7", 443)
    assert realrun.grant_host("eln.example.org:8443") == ("eln.example.org", 8443)


def test_a_grant_is_refused_for_a_run_it_does_not_list(stage):
    stage["cfg"]["realrun_grants"] = _grants(waves=["w999"])
    summary = stage["go"]({"grants": ["eln-test"]})
    assert all((ELN_HOST, 443) not in _injected(c) for c in stage["calls"])
    assert "Grant eln-test: NOT granted" in summary
    assert f"does not list the run {RUN}" in summary


@pytest.mark.parametrize("members,granted", [
    ([TID], True), (["p1-*"], True), (["p*"], True),
    (["p1"], False), (["p2-*"], False), (["p1-eln-x"], False), ([], False), ("p1-eln", False)])
def test_a_grant_that_names_members_is_for_those_members_only(stage, members, granted):
    stage["cfg"]["realrun_grants"] = _grants(members=members)
    summary = stage["go"]({"grants": ["eln-test"]})
    got = [(ELN_HOST, 443) in _injected(c) for c in _chat_calls(stage)]
    assert got == [granted, granted], summary
    if not granted:
        assert "Grant eln-test: NOT granted" in summary
        assert "members" in summary


def test_a_grant_only_the_members_realrun_json_defines_is_refused(stage):
    member_defined = _grants()
    (stage["wt"] / ".delfin").mkdir()
    (stage["wt"] / ".delfin" / "settings.json").write_text(json.dumps(
        {"agent": {"swarm": {"realrun_grants": member_defined}}}))
    summary = stage["go"]({"grants": member_defined, "realrun_grants": member_defined})
    assert all((ELN_HOST, 443) not in _injected(c) for c in stage["calls"])
    assert "Grant eln-test: NOT granted" in summary
    assert "operator's settings" in summary


def test_a_grant_naming_a_model_key_is_refused_whole(stage):
    stage["cfg"]["realrun_grants"] = _grants(
        credentials=["CHEMOTION_API_TOKEN", "KIT_TOOLBOX_API_KEY"])
    summary = stage["go"]({"grants": ["eln-test"]})
    assert all((ELN_HOST, 443) not in _injected(c) for c in stage["calls"]), \
        "part of the grant was honoured"
    assert "KIT_TOOLBOX_API_KEY is not a grantable credential" in summary
    assert MODEL_KEY not in summary


def test_the_user_name_is_no_longer_grantable(stage):
    stage["cfg"]["realrun_grants"] = _grants(credentials=["CHEMOTION_USER"])
    summary = stage["go"]({"grants": ["eln-test"]})
    assert "CHEMOTION_USER is not a grantable credential" in summary


def test_a_grant_on_the_model_endpoint_starts_no_run(stage):
    stage["cfg"]["realrun_grants"] = _grants(hosts=["models.example.org"])
    summary = stage["go"]({"grants": ["eln-test"]})
    assert not _chat_calls(stage)
    assert "names the model endpoint" in summary


def test_a_variable_holding_a_granted_value_refuses_the_grant(stage):
    stage["cfg"]["realrun_grants"] = _grants(env={"DELFIN_ELN_URL": f"{ELN_URL}/?t={TOKEN}"})
    summary = stage["go"]({"grants": ["eln-test"]})
    assert all((ELN_HOST, 443) not in _injected(c) for c in stage["calls"])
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
        assert set(_injected(c)) == {("models.example.org", 443)}
        assert c["kw"]["grant"] == {"KIT_TOOLBOX_API_KEY": realrun.PLACEHOLDER}


# --- a refusal the stage passes on --------------------------------------------------

def test_a_refusal_the_stage_hands_the_member_is_redacted_of_every_held_key(
        stage, tmp_path, monkeypatch):
    from delfin.agent.swarm import stages
    notes: list[str] = []

    def boom(run, tid):
        raise wave.WaveError(f"upstream said {MODEL_KEY} and {base64.b64encode(TOKEN.encode()).decode()}")

    monkeypatch.setattr(realrun, "run", boom)
    monkeypatch.setattr(wave, "run_dir", lambda run: tmp_path)
    monkeypatch.setattr(wave, "resume", lambda run, tid, note, **k: (
        notes.append(note), {"resumed": True})[1])
    monkeypatch.setattr(stages, "_mark", lambda *a, **k: None)
    stages._real_run_then_resume(RUN, TID, set())
    assert notes and "could not be run" in notes[0]
    assert MODEL_KEY not in notes[0]
    assert realrun.secret_in(notes[0], TOKEN) == "" and realrun.secret_in(notes[0], MODEL_KEY) == ""


# --- leftovers of a killed harness ---------------------------------------------------

def test_stale_real_run_trees_are_swept_once_old_and_unused(tmp_path):
    base = tmp_path / "tmp"
    base.mkdir()
    old = base / "delfin-realrun-abc"
    held = base / "delfin-realrun-held"
    young = base / "delfin-realrun-new"
    other = base / "something-else"
    link = base / "delfin-realrun-link"
    for d in (old, held, young, other):
        (d / "home" / ".delfin").mkdir(parents=True)
        (d / "home" / ".delfin" / "credentials.json").write_text("{}")
    link.symlink_to(other)
    t = 1_000_000_000
    for d in (old, held, other, base / "delfin-realrun-link"):
        os.utime(d, (t, t), follow_symlinks=False)
    os.utime(young, (t + 3600 * 6 - 60, t + 3600 * 6 - 60))
    proc = subprocess.Popen(["sleep", "60"], cwd=held / "home")
    try:
        removed = realrun.sweep_stale_run_dirs(tmp=base, now=t + 3600 * 6 + 1)
    finally:
        proc.kill()
        proc.wait()
    assert removed == [str(old)]
    assert not old.exists()
    assert held.exists(), "a tree a live process uses was removed"
    assert young.exists(), "a tree younger than the bound was removed"
    assert other.exists() and link.is_symlink(), "something not a real run's tree was removed"


def test_the_tick_and_a_wave_start_sweep(monkeypatch):
    from delfin.agent.swarm import guard
    calls: list = []
    monkeypatch.setattr(realrun, "sweep_stale_run_dirs", lambda **k: calls.append("swept") or [])
    assert wave._sweep_real_runs() == [] and calls == ["swept"]

    class Past(Exception):
        pass

    def past(*a, **k):
        raise Past()

    # Each entry sweeps before its first step of its own.
    monkeypatch.setattr(guard, "_load", past)
    with pytest.raises(Past):
        guard._tick(False)
    assert calls == ["swept", "swept"]
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "validate_tasks", past)
    with pytest.raises(Past):
        wave.start("w1", [], ".")
    assert calls == ["swept", "swept", "swept"]
