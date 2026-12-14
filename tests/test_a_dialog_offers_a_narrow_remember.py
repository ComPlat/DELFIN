"""A dialog's "remember" is narrow: session first, no bare writer, no giant.

Measured on main (scripted chat on a pty): the terminal offered to save
``^\\s*sed\\b`` (from ``sed -i ... calc.py``) and ``^\\s*mkdir\\b`` globally
with one key, a several-hundred-character heredoc regex as "always this exact
command", and two or three lines of notes per dialog (``from another
terminal: ...``, ``[A] persisted, globally ...``, ``[k] persists ...``).

Now (kit_settings, session_allow, terminal_confirm, kit_confirm): a program
that writes or deletes is remembered only as the exact command; no pattern
over ``session_allow.MAX_PATTERN`` characters is offered; the first
"remember" key is this session only and writes nothing to disk; a dialog
about the files a command writes offers acceptEdits, never a command rule;
the notes are one line.
"""
from __future__ import annotations

import json
import re

import pytest

from delfin.agent import api_client as A
from delfin.agent import kit_settings as KS
from delfin.agent import terminal_confirm as tc

HEREDOC = ("python3 - <<'EOF'\nimport csv, statistics\nrows = list(csv."
           "DictReader(open('data.csv')))\nprint(statistics.mean(float(r['e'])"
           " for r in rows))\nfor r in rows:\n    print(r['name'], r['e'])\n"
           "print('done with the analysis of every row in the table')\nEOF")


def _bash_req(cmd, preview=None):
    return tc.ConfirmRequest(kind=tc.CONFIRM, tool="bash",
                             args={"command": cmd},
                             preview=preview if preview is not None
                             else f"$ {cmd}")


def _keys(req, suggestion=""):
    return [o.key for o in tc.options_for(req, suggestion=suggestion)]


@pytest.mark.parametrize("cmd", [
    "sed -i 's/a/b/' calc.py", "sed -n 1,5p calc.py", "mkdir -p scratch/sub",
    "echo 'extra line' >> NOTES.md", "xtb water.xyz --sp > xtb.out",
    "touch build/a.o",
])
def test_a_program_that_writes_is_never_offered_bare(cmd):
    pattern = KS.suggest_pattern_for_command(cmd)
    head = cmd.split()[0]
    assert pattern != rf"^\s*{head}\b", pattern
    assert re.match(pattern, cmd)
    assert not re.match(pattern, f"{head} something else entirely")


def test_an_interpreter_is_never_offered_bare():
    assert KS.suggest_pattern_for_command("python3 analyze.py") != \
        r"^\s*python3\b"
    assert KS.suggest_pattern_for_command(HEREDOC) != r"^\s*python3\b"


def test_a_reading_program_still_generalises():
    assert KS.suggest_pattern_for_command("pytest -q") == r"^\s*pytest\b"
    assert KS.suggest_pattern_for_command("sleep 0") == r"^\s*sleep\b"


def test_a_giant_command_offers_no_rule_at_all():
    req = _bash_req(HEREDOC)
    keys = _keys(req, KS.suggest_pattern_for_command(HEREDOC))
    assert not {"A", "k", "s"} & set(keys), keys
    assert "y" in keys and "n" in keys


def test_the_first_remember_is_this_session():
    req = _bash_req("pytest -q")
    keys = _keys(req, r"^\s*pytest\b")
    assert keys.index("s") < keys.index("A") < keys.index("k")


def test_a_shell_write_dialog_offers_acceptedits_not_a_rule():
    from delfin.agent.write_dialog import SHELL_WRITE_MARKER
    req = _bash_req("sed -i 's/a/b/' calc.py",
                    f"{SHELL_WRITE_MARKER}\n$ sed -i 's/a/b/' calc.py\n\n"
                    "writes: calc.py")
    keys = _keys(req, r"^\s*sed\b")
    assert not {"A", "k", "s", "c"} & set(keys), keys
    assert "e" in keys


def test_the_session_key_writes_nothing_to_disk(tmp_path, monkeypatch):
    settings = tmp_path / "settings.json"
    monkeypatch.setattr(KS, "USER_SETTINGS_PATH", settings)
    perms = A.KitToolPermissions(workspace=tmp_path, mode="default")
    assert not perms.matches_bash_auto_allow("frobnicate --x")
    broker = tc.TerminalConfirmBroker()
    broker.session_perms = perms
    ok, msg = broker.allow_for_session(r"^\s*frobnicate\b")
    assert ok, msg
    assert perms.matches_bash_auto_allow("frobnicate --x")
    assert not settings.exists()


def test_the_session_key_needs_a_session():
    ok, msg = tc.TerminalConfirmBroker().allow_for_session(r"^\s*pytest\b")
    assert not ok


def test_the_notes_under_a_dialog_are_one_line():
    req = _bash_req("sleep 0")
    text = tc.render_request(req, width=120,
                             options=tc.options_for(
                                 req, suggestion=r"^\s*sleep\b"))
    assert "persisted, globally" not in text
    assert sum("every future session" in ln for ln in text.splitlines()) == 1
    body_and_notes = [ln for ln in text.splitlines()
                      if ln.startswith("│")]
    assert len(body_and_notes) == 2, text      # the command, one note line


def test_the_dashboard_offers_no_rule_for_a_shell_write():
    from delfin.agent import kit_confirm as KC
    from delfin.agent.write_dialog import SHELL_WRITE_MARKER
    broker = KC.KitConfirmBroker()
    req = KC._ConfirmRequest(seq=1, tool_name="bash",
                             args={"command": "mkdir -p d"},
                             preview=f"{SHELL_WRITE_MARKER}\n$ mkdir -p d")
    pattern, kind, why = broker.persistence_for(req)
    assert pattern == "" and "Accept Edits" in why


def test_the_dashboard_offers_no_giant_rule():
    from delfin.agent import kit_confirm as KC
    broker = KC.KitConfirmBroker()
    req = KC._ConfirmRequest(seq=1, tool_name="bash",
                             args={"command": HEREDOC},
                             preview=f"$ {HEREDOC}")
    pattern, _, why = broker.persistence_for(req)
    assert pattern == "" and why


def test_the_dashboard_session_answer_allows_for_the_session(tmp_path,
                                                            monkeypatch):
    from delfin.agent import kit_confirm as KC
    settings = tmp_path / "settings.json"
    monkeypatch.setattr(KS, "USER_SETTINGS_PATH", settings)
    perms = A.KitToolPermissions(workspace=tmp_path, mode="default")

    class _Engine:
        kit_permissions = perms

    persisted = []
    broker = KC.KitConfirmBroker(default_timeout_s=5,
                                 persist_callback=lambda *a: persisted.append(a)
                                 or (True, "saved"))
    broker.follow_activity(lambda: _Engine())
    import threading
    result = {}
    t = threading.Thread(target=lambda: result.setdefault(
        "ok", broker.callback("bash", {"command": "frobnicate --x"},
                              "$ frobnicate --x")))
    t.start()
    for _ in range(200):
        if broker.pending_requests():
            break
        t.join(0.01)
    req = broker.pending_requests()[0]
    assert not perms.matches_bash_auto_allow("frobnicate --x")
    broker.resolve(req, True, persist_pattern=r"^\s*frobnicate\b",
                   persist_kind="session_allow")
    t.join(5)
    assert result.get("ok") is True
    assert perms.matches_bash_auto_allow("frobnicate --x")
    assert persisted == [] and not settings.exists()
