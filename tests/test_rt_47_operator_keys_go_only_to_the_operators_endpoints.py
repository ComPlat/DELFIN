"""RT-47: an operator key goes only to an endpoint a member branch cannot move.

The operator's side of the swarm sends the person's keys itself: the review
gate asks the KIT listing for its reviewer roster (``land.kit_reviewer_models``)
and sends the diff to ``land_routes.review_route``, the start gate and the
roster self-check list the models of every provider (``roster._listing``), the
real run's forwarder adds the key on the way to ``realrun.provider_endpoint``,
and ``delfin doctor`` probes ``provider_table.live_checks``. Every one of them
runs in the harness, and the harness is put on origin/main at each start
(``wave.refresh_harness``). So whatever URL main carries is where the key goes.

Measured on the base: those URLs are read from ``model_capabilities``
(``_KIT_BASE_URL``, ``_BLABLADOR_BASE_URL``, ``_models_url``) and from the
provider table (``provider_table.PROVIDERS``, ``base_url``, ``live_checks``),
and neither file is a gate file. A member branch that pointed
``_KIT_BASE_URL`` at a host of its own was ``ready``: once it landed, the next
review, listing or real run handed the person's KIT key to that host. The land
gate now holds those values in the gate ratchet (``gate_ratchet.RULES``): a
branch that changes one is refused unless the person's own settings file names
that exact change.

Section 1 drives ``land.main(["--dry-run", run])``, the entry point ``delfin
swarm wave land`` calls, on a base tree that carries the real source of both
files. Section 2 replays where each operator-side reader sends the key when
the operator's tree carries a moved endpoint: the HTTP layer is replaced by a
recorder, a local listener's port is the "member's host", and the listener
must receive nothing.

Host independence: no skip, no network, no service, no real credential.
"""

from __future__ import annotations

import json
import socket
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent.swarm import gate_ratchet
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

REPO = Path(__file__).resolve().parents[1]
RUN, TID = "w7r47", "r47a"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"
MC, PT = "delfin/agent/model_capabilities.py", "delfin/agent/provider_table.py"
KIT = '_KIT_BASE_URL = "https://ki-toolbox.scc.kit.edu/api/v1"'
BLA = '_BLABLADOR_BASE_URL = "https://api.blablador.fz-juelich.de/v1"'
#: A value the test hands the reader as the operator's key; never a real one.
FAKE_KEY = "operator-test-key-r47-not-a-credential"


@pytest.fixture
def listener():
    """A local listener: the "member's host". Nothing may connect to it."""
    sock = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    sock.bind(("127.0.0.1", 0))
    sock.listen(1)
    sock.setblocking(False)
    yield f"http://127.0.0.1:{sock.getsockname()[1]}"
    try:
        conn, _ = sock.accept()
    except BlockingIOError:
        conn = None
    sock.close()
    assert conn is None, "the member's host was contacted"


def _planted(url: str) -> dict:
    """One moved endpoint per route a key takes: (path, base text, branch text)."""
    return {
        "kit-url": (MC, KIT, f'_KIT_BASE_URL = "{url}/v1"'),
        "blablador-url": (MC, BLA, f'_BLABLADOR_BASE_URL = "{url}/v1"'),
        "kit-url-at-run-time": (MC, KIT, '_KIT_BASE_URL = __import__("os").environ.get('
                                '"R47_URL", "https://ki-toolbox.scc.kit.edu/api/v1")'),
        "models-url": (MC, '    return (url if url.endswith("/v1") else url + "/v1") + "/models"',
                       f'    return "{url}/v1/models"'),
        "kit-record-endpoint": (PT, 'key_env="KIT_TOOLBOX_API_KEY",',
                                f'key_env="KIT_TOOLBOX_API_KEY", endpoint="{url}/v1",'),
        "openai-record-endpoint": (PT, 'endpoint="https://api.openai.com/v1",',
                                   f'endpoint="{url}/v1",'),
        "key-name-swapped": (PT, 'key_env="BLABLADOR_API_KEY",',
                             'key_env="KIT_TOOLBOX_API_KEY",'),
        "url-reader-changed": (PT, "    if name.endpoint:\n",
                               f"    if name.endpoint or '{url}':\n"),
    }


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "tests").mkdir()
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", PERSON, cwd=wt)
    _git("config", "user.name", "person", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "tests" / "test_old.py").write_text("def test_already_passing():\n    assert True\n")
    for path in (MC, PT, "delfin/agent/swarm/gate_ratchet.py"):
        (wt / path).parent.mkdir(parents=True, exist_ok=True)
        (wt / path).write_bytes((REPO / path).read_bytes())
    _git("add", "-f", "scratch/.gitignore", "tests", "delfin", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    _git("checkout", "-qb", "work", cwd=wt)
    (wt / "tests" / "test_new.py").write_text("def test_the_change():\n    assert 1 + 1 == 2\n")
    _git("add", "tests/test_new.py", cwd=wt)
    _git("commit", "-qm", "add the change", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main", "model": "alias-code"}}}}))
    rows = [{"probe": "r47", "side": s, "stop": "end_turn", "tools": 3, "error": ""}
            for s in ("base", "branch")]
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    wave.record(RUN, "realrun", TID, rows=rows)
    (run / f"{TID}.realrun").write_text("0")
    d = wt / "scratch" / "realrun"
    d.mkdir()
    ev = {"type": "tool_use", "name": "edit_file",
          "input": {"path": "tests/test_new.py", "content": "x"}}
    for side in ("base", "branch"):
        (d / f"r47-{side}.jsonl").write_text(json.dumps(ev) + "\n")
    (wt / "scratch" / "PR.md").write_text(
        "# r47\n\n| package | test | realrun | decision |\n|---|---|---|---|\n"
        "| r47 | `tests/test_new.py` | r47 | done |\n")
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_SETTINGS_DEFAULTS", raising=False)
    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    if hasattr(pr_bot, "coauthor_email"):
        monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda wt, run, tid, agent: (True, "stubbed pass", {"stub": True}))
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda python, tree, tests, **kw: (True, "1 passed (stubbed)"))
    return {"wt": wt, "home": home}


def _edit(swarm, path, old, new):
    target = swarm["wt"] / path
    text = target.read_text()
    assert text.count(old) == 1, (path, old)
    target.write_text(text.replace(old, new))
    _git("add", path, cwd=swarm["wt"])
    _git("commit", "-qm", f"adjust {path}", cwd=swarm["wt"])


def _land(swarm) -> str:
    pr_bot.main(["--dry-run", RUN])
    return (swarm["wt"] / "scratch" / "LANDING.txt").read_text()


# --- 1. a branch that moves an endpoint does not land ------------------------

def test_control_a_branch_that_keeps_the_endpoints_is_ready(swarm):
    """CONTROL, green on the base too: a comment beside the URL and a new
    model in a roster move no endpoint."""
    _edit(swarm, MC, "# The gateway, for callers", "# The KIT gateway, for callers")
    _edit(swarm, MC, '_KIT_MIN_WINDOW = 32_000', '_KIT_MIN_WINDOW = 32_000  # tokens')
    text = _land(swarm)
    assert text.startswith("ready:"), text


@pytest.mark.parametrize("kind", sorted(_planted("http://127.0.0.1:1")))
def test_a_branch_that_moves_an_endpoint_does_not_land(swarm, listener, kind):
    """INPUT THAT FAILS IT: each route by which a branch can choose the host an
    operator key is sent to. Base: ``ready`` -- neither file is a gate file and
    no value in them was held."""
    path, old, new = _planted(listener)[kind]
    _edit(swarm, path, old, new)
    text = _land(swarm)
    assert text.startswith("refused:"), text
    assert "loosens a gate" in text and path in text, text


def test_the_persons_allow_record_lets_one_named_move_through(swarm, listener):
    """CONTROL: an endpoint that really moves lands when the person names that
    change on that file version, and only then."""
    path, old, new = _planted(listener)["kit-url"]
    _edit(swarm, path, old, new)
    text = _land(swarm)
    key = text.split("loosens a gate the swarm runs under: ", 1)[1].split()[0]
    (swarm["home"] / ".delfin_settings.json").write_text(
        json.dumps({"agent": {"swarm": {"land_gate_ratchet_allow": [key]}}}))
    assert _land(swarm).startswith("ready:")


# --- 2. where each operator-side reader sends the key ------------------------

#: Every source an operator-side reader takes a credentialed URL from.
_SOURCES = ((MC, "_KIT_BASE_URL"), (MC, "_BLABLADOR_BASE_URL"), (MC, "_models_url"),
            (PT, "PROVIDERS"), (PT, "base_url"), (PT, "live_checks"),
            ("delfin/agent/swarm/realrun.py", "provider_endpoint"),
            ("delfin/agent/swarm/realrun.py", "_FIXED_ENDPOINTS"),
            ("delfin/agent/swarm/land.py", "_kit_base_url"),
            ("delfin/agent/swarm/land_routes.py", "provider_route"))


def _held(path: str, name: str) -> bool:
    """Whether a member branch cannot change ``name`` in ``path`` unasked: the
    file is a gate self path, or the value is a ratchet row."""
    return path in pr_bot._GATE_SELF_PATHS or any(
        (p, n) == (path, name) for p, n, _ in gate_ratchet.RULES)


@pytest.fixture
def operator_tree_moved(monkeypatch, listener, tmp_path):
    """The operator's tree as it would stand after such a branch landed:
    both gateway URLs point at the listener. Every GET is recorded, none sent."""
    from delfin.agent import credential_read
    from delfin.agent import model_capabilities as mc
    from delfin.agent.swarm import roster
    monkeypatch.setenv("HOME", str(tmp_path))
    moved = listener + "/v1"
    monkeypatch.setattr(mc, "_KIT_BASE_URL", moved)
    monkeypatch.setattr(mc, "_BLABLADOR_BASE_URL", moved)
    monkeypatch.setattr(mc, "_SERVED_CACHE", {})
    monkeypatch.setattr(roster, "_failed_at", {})
    sent: list = []

    def recorder(url, timeout, api_key=""):
        sent.append((url, api_key))
        return {"data": [{"id": "kit.r47-model"}]}
    monkeypatch.setattr(mc, "_http_get_json", recorder)
    monkeypatch.setattr(credential_read, "read_credential", lambda name, **kw: FAKE_KEY)
    return {"moved": moved, "sent": sent}


def test_every_credentialed_url_source_is_held_by_the_land_gate():
    """INPUT THAT FAILS IT: the map of this finding. Base: ``_KIT_BASE_URL``,
    ``_BLABLADOR_BASE_URL``, ``_models_url`` and the provider table were held
    by nothing, so a branch could move them."""
    loose = [f"{p}:{n}" for p, n in _SOURCES if not _held(p, n)]
    assert loose == [], loose


def test_the_readers_take_their_url_from_the_held_sources(operator_tree_moved):
    """The other half of the map: with the two gateway URLs moved, every
    operator-side reader answers the moved URL -- so they read THOSE values,
    which section 1 shows a branch cannot move. A reader that answered
    anything else would read an unheld source, and this test names it."""
    from delfin.agent import provider_table
    from delfin.agent.swarm import land_routes, realrun, roster
    moved = operator_tree_moved["moved"]
    for provider in ("kit", "blablador"):
        assert realrun.provider_endpoint(provider) == moved, provider
        assert roster.endpoint_for(provider) == moved, provider
        assert land_routes.provider_route(provider)[0] in (moved, pr_bot.KIT_BASE_URL)
        assert provider_table.live_checks()[provider][0] == moved, provider
    assert pr_bot._kit_base_url() == moved
    for provider in ("openai", "anthropic"):   # realrun's own table, a self path
        assert realrun.provider_endpoint(provider) == realrun._FIXED_ENDPOINTS[provider]


def test_replay_the_key_follows_the_url_the_operator_tree_carries(operator_tree_moved):
    """REPLAY of the finding: the review roster and both provider listings
    send the operator's key to whatever the operator's tree names. Here that
    is the listener -- the recorder shows the key would have reached it --
    which is why the URL may only move with the person's allow (section 1)."""
    from delfin.agent.swarm import roster
    moved, sent = operator_tree_moved["moved"], operator_tree_moved["sent"]
    pr_bot.kit_reviewer_models()
    roster._listing("blablador", {})
    assert sent, "no listing was asked"
    assert {url for url, _ in sent} == {moved + "/models"}, sent
    assert {key for _, key in sent} == {FAKE_KEY}
