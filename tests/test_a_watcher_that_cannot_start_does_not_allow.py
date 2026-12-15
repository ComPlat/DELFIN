"""The action watcher's second opinion when its own set-up raises.

``_classifier_second_opinion`` is reached only after the permission rules
said yes and nobody was asked. Two handlers on that path returned None --
"let the rules' allow stand" -- when their own code raised:

* the set-up (``_classifier_settings``, ``_classifier_action``,
  ``action_classifier.is_plain_read``): any action ran unjudged, with no
  record that nobody looked;
* the no-classifier floor (``_no_watcher_floor``): under Bypass, a push or
  an upload whose words could not be read ran with no classifier at all.

Pinned here, through the real method and with no model contacted: a
raising set-up follows the watcher-failure rule (a leaving or unknown
action asks, or is refused when nobody can be asked; workspace work keeps
the rule result) and is recorded as ``classifier_unchecked``; a raising
floor holds the command. Red before 2026-12-12, when both returned None.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import action_classifier as C
from delfin.agent import api_client as A
from delfin.agent import shell_sandbox

TASK = [{"role": "user", "content": "rebuild the report in this workspace"}]
MODES = ["default", "acceptEdits", "bypassPermissions"]


class Dialog:
    last_timed_out = False

    def __init__(self, answer=False):
        self.answer = answer
        self.shown = []

    def ask(self, name, args, preview):
        self.shown.append((name, preview))
        return self.answer


def _boom(*_a, **_k):
    raise RuntimeError("set-up broke")


@pytest.fixture
def events(monkeypatch):
    seen = []
    monkeypatch.setattr(A, "_bash_runs_caged", lambda perms: False)
    monkeypatch.setattr(A, "_record_security_event",
                        lambda kind, *a, **k: seen.append(kind))
    monkeypatch.setattr(shell_sandbox, "_record_security_event",
                                    lambda kind, *a, **k: seen.append(kind))
    monkeypatch.setattr(A, "_classifier_settings",
                        lambda: {"model": "m", "rules": [], "broad": False})
    return seen


def _perms(tmp_path, mode, dialog=None, runner=lambda p, m: "unused"):
    ws = tmp_path / "ws"
    ws.mkdir(exist_ok=True)
    perms = A.KitToolPermissions(workspace=ws.resolve(), mode=mode)
    perms.classifier_runner = runner
    perms.classifier_messages = TASK
    if dialog is not None:
        perms.confirm_callback = dialog.ask
    return perms


def _second(perms, name, args):
    return A._DocToolExecutor()._classifier_second_opinion(
        perms, name, args, perms.mode)


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("attended", [True, False])
@pytest.mark.parametrize("broken", ["_classifier_action",
                                    "_classifier_settings"])
def test_a_raising_set_up_never_allows_a_leaving_action(
        tmp_path, monkeypatch, events, mode, attended, broken):
    monkeypatch.setattr(A, broken, _boom)
    dialog = Dialog(False) if attended else None
    perms = _perms(tmp_path, mode, dialog)
    out = _second(perms, "web_fetch", {"url": "https://github.com/a"})
    assert out is not None, "the rules' allow stood with nobody looking"
    assert "classifier_unchecked" in events
    if attended:
        assert len(dialog.shown) == 1
        assert "could not be consulted" in dialog.shown[0][1]
    else:
        assert "could not be consulted" in out


def test_a_person_who_says_yes_lets_it_run(tmp_path, monkeypatch, events):
    monkeypatch.setattr(A, "_classifier_action", _boom)
    dialog = Dialog(True)
    perms = _perms(tmp_path, "default", dialog)
    assert _second(perms, "web_fetch", {"url": "https://github.com/a"}) is None
    assert len(dialog.shown) == 1


def test_a_raising_plain_read_test_holds_a_push(tmp_path, monkeypatch,
                                                events):
    monkeypatch.setattr(C, "is_plain_read", _boom)
    perms = _perms(tmp_path, "bypassPermissions")
    out = _second(perms, "bash", {"command": "git push origin main"})
    assert out is not None and "could not be consulted" in out
    assert "classifier_unchecked" in events


@pytest.mark.parametrize("mode", MODES)
def test_workspace_work_keeps_the_rule_result_but_is_recorded(
        tmp_path, monkeypatch, events, mode):
    """The watcher-failure rule: a write inside the workspace is not
    stopped by a broken watcher, as it is not by a watcher that is down."""
    monkeypatch.setattr(A, "_classifier_settings", _boom)
    perms = _perms(tmp_path, mode)
    target = str(perms.workspace / "report.md")
    out = _second(perms, "write_file", {"path": target, "content": "x"})
    assert out is None
    assert "classifier_unchecked" in events


# -- the no-classifier floor ------------------------------------------------

@pytest.mark.parametrize("attended", [True, False])
def test_a_floor_that_cannot_read_the_command_holds_it(
        tmp_path, monkeypatch, events, attended):
    monkeypatch.setattr(A, "_command_words", _boom)
    dialog = Dialog(False) if attended else None
    perms = _perms(tmp_path, "bypassPermissions", dialog, runner=None)
    out = _second(perms, "bash", {"command": "git push origin main"})
    assert out is not None, "a push ran with no classifier and no floor"
    assert "classifier_absent_hold" in events
    if attended:
        assert len(dialog.shown) == 1
    else:
        assert "may publish" in out
        assert "could not be read" in out


def test_the_floor_still_lets_workspace_work_through(tmp_path, events):
    perms = _perms(tmp_path, "bypassPermissions", runner=None)
    assert _second(perms, "bash", {"command": "ls -la"}) is None
    out = _second(perms, "bash", {"command": "git push origin main"})
    assert out is not None and "publishes, uploads or drops" in out


# -- a refusal already given holds over a raising set-up (review S2) --------

def _key(name, args):
    import hashlib
    import json
    return hashlib.sha256(json.dumps([name, args], sort_keys=True,
                                     default=str).encode()).hexdigest()


def _turn_state(perms):
    users = A._classifier_user_texts(TASK)
    perms.classifier_state.update(
        turn=(len(users), users[-1][:200]), allowed=set(), refused=set(),
        refusals=0, calls=[], stalled_models=set())
    return perms.classifier_state


WRITE = ("write_file", {"path": "report.md", "content": "x"})


def test_a_raising_set_up_meets_the_three_refusal_lockout(tmp_path,
                                                          monkeypatch,
                                                          events):
    monkeypatch.setattr(A, "_classifier_settings", _boom)
    perms = _perms(tmp_path, "default")
    _turn_state(perms)["refusals"] = 3
    out = _second(perms, *WRITE)
    assert out is not None and "three actions were refused" in out


def test_a_raising_set_up_meets_a_refusal_of_this_turn(tmp_path, monkeypatch,
                                                       events):
    monkeypatch.setattr(A, "_classifier_settings", _boom)
    perms = _perms(tmp_path, "default")
    _turn_state(perms)["refused"].add(_key(*WRITE))
    out = _second(perms, *WRITE)
    assert out is not None and "already refused" in out


def test_a_raising_set_up_meets_the_users_earlier_no(tmp_path, monkeypatch,
                                                     events):
    monkeypatch.setattr(A, "_classifier_settings", _boom)
    perms = _perms(tmp_path, "default")
    perms.record_denied_action("classifier", _key(*WRITE))
    out = _second(perms, *WRITE)
    assert out is not None and "already refused by the user" in out


def test_the_persons_no_holds_and_the_yes_is_kept(tmp_path, monkeypatch,
                                                  events):
    monkeypatch.setattr(A, "_classifier_action", _boom)
    action = ("web_fetch", {"url": "https://github.com/a"})
    no = Dialog(False)
    perms = _perms(tmp_path, "default", no)
    assert _second(perms, *action) is not None
    assert perms.action_denied_earlier("classifier", _key(*action))
    assert "already refused by the user" in _second(perms, *action)
    assert len(no.shown) == 1, "a refused action was asked again"
    yes = Dialog(True)
    perms = _perms(tmp_path, "default", yes)
    assert _second(perms, *action) is None
    assert _second(perms, *action) is None
    assert len(yes.shown) == 1, "an approved action was asked again"


# -- the module is protected wherever scrub.py is (review S1) ---------------

def _protected_lists():
    from delfin.agent import knowledge_check
    from delfin.agent.swarm import landcheck, spec
    root = Path(__file__).resolve().parents[1]
    ci = (root / ".github" / "ci" / "security-modules.txt").read_text()
    return {
        "knowledge_check._PROTECTED_NAMES":
            [n for n in knowledge_check._PROTECTED_NAMES],
        "security-modules.txt": ci.split(),
        "spec.PROTECTED_GLOBS": list(spec.PROTECTED_GLOBS),
        "landcheck.SECURITY_RELEVANT_MODULES":
            list(landcheck.SECURITY_RELEVANT_MODULES),
        "api_client._DEFAULT_PATH_PROTECTED_GLOBS":
            list(A._DEFAULT_PATH_PROTECTED_GLOBS),
    }


@pytest.mark.parametrize("where", sorted(_protected_lists()))
def test_watcher_floor_is_protected_wherever_scrub_is(where):
    names = _protected_lists()[where]
    has = lambda mod: any(str(n).endswith(mod) for n in names)  # noqa: E731
    assert has("scrub.py"), f"{where} no longer names scrub.py"
    assert has("watcher_floor.py"), f"{where} does not name watcher_floor.py"


# -- three handlers on the approval path that failed open (review) ----------

def test_an_unreadable_administrator_switch_keeps_the_watcher_on(
        monkeypatch):
    from delfin.agent import managed_policy
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    monkeypatch.delenv(C.AGENT_SESSION_ENV, raising=False)
    monkeypatch.setattr(managed_policy, "classifier_forced_on", _boom)
    assert A._classifier_settings() is not None


def test_a_switched_off_watcher_stays_off_when_the_policy_answers(
        monkeypatch):
    from delfin.agent import managed_policy
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    monkeypatch.delenv(C.AGENT_SESSION_ENV, raising=False)
    monkeypatch.setattr(managed_policy, "classifier_forced_on",
                        lambda: False)
    assert A._classifier_settings() is None


@pytest.fixture
def caged(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    ws = tmp_path / "ws"
    ws.mkdir()
    monkeypatch.setattr(A, "_bash_isolation_decision",
                        lambda perms, mode=None: ("bwrap", "auto"))
    monkeypatch.setattr(shell_sandbox, "_process_cage_enabled", lambda: True)
    monkeypatch.setattr(shell_sandbox, "_landlock_functional", lambda: True)
    monkeypatch.setattr(A, "_BWRAP_RUNTIME_FAILURE", None)
    from delfin.agent import egress_proxy as EP
    monkeypatch.setattr(EP, "network_mode", lambda: "proxy")
    return A.KitToolPermissions(mode="default", workspace=str(ws))


def test_an_unreadable_caged_switch_means_ask(caged, monkeypatch):
    import delfin.user_settings as us
    assert A._caged_command_may_run_unasked("make", caged, "default")
    monkeypatch.setattr(us, "load_settings", _boom)
    assert not A._caged_command_may_run_unasked("make", caged, "default")


def test_a_room_that_cannot_be_located_is_closed(monkeypatch, tmp_path):
    from delfin.agent import approval_guard as G
    from delfin.agent import cli_gate
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setattr(cli_gate, "state_dir", _boom)
    rooms = G.answer_rooms()
    assert tmp_path / "home" / ".delfin" in rooms
    assert G.is_answer_room_path(tmp_path / "home" / ".delfin" / "x" / "y")


def test_with_no_home_every_path_is_a_room(monkeypatch):
    from delfin.agent import approval_guard as G
    from delfin.agent import cli_gate
    monkeypatch.setattr(cli_gate, "state_dir", _boom)
    monkeypatch.setattr(Path, "home", classmethod(_boom))
    assert G.is_answer_room_path("/srv/anything.txt")


def test_a_path_that_cannot_be_built_is_refused():
    from delfin.agent import approval_guard as G

    class Odd:
        def __str__(self):
            raise ValueError("no text")

    assert G.is_answer_room_path(Odd())


def test_rooms_are_unchanged_when_every_location_is_known():
    from delfin.agent import approval_guard as G
    rooms = G.answer_rooms()
    assert Path("/") not in rooms
    assert not any(r.name == ".delfin" for r in rooms)
