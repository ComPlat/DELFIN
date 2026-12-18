"""Exported provider keys are moved and shell files edited only with consent.

The hunt (12.11., finding 17): any chat/run with an exported key moved it
into the store and commented out the export line in the shell file, without
asking. gh, aws and kubectl only advise. Then it was asked at every start,
and the question took the task typed ahead as its answer. Now: a start says
it in one line and changes nothing; the person's own command
(``delfin-agent credentials take-exported``) is the consent.
"""
from delfin.agent import process_guard as pg


def test_a_start_never_moves_a_key():
    assert pg._may_put_keys_away(["KIT_TOOLBOX_API_KEY"]) is False


def test_the_command_is_the_consent():
    assert pg._may_put_keys_away(["K"], asked=True) is True
    assert pg._may_put_keys_away([], asked=True) is False


def test_a_start_gives_the_notice_and_changes_nothing(monkeypatch):
    called = []
    from delfin.agent import credentials as cred
    monkeypatch.setattr(cred, "secure_exported_keys",
                        lambda *a, **k: called.append(a) or [])
    said = pg.put_exported_keys_away(["KIT_TOOLBOX_API_KEY"])
    assert called == [] and said.startswith("Note:")
    assert pg.TAKE_COMMAND in said
