"""The worker's window sends each message whole: a trailing backslash or a
line of three quotes must not make the session wait for input nobody sends."""
from delfin.agent import repl_shell
from delfin.agent.service import worker


def test_a_message_ending_in_a_backslash_is_read_whole(monkeypatch):
    monkeypatch.setattr(repl_shell, "_read_block_tail", repl_shell._read_block_tail)
    worker._read_whole_messages()

    lines = iter(["path C:\\dir\\"])

    def one_line(_prompt):
        try:
            return next(lines)
        except StopIteration:
            raise AssertionError("asked for a continuation line") from None

    text, from_wake = repl_shell.read_block_wakeable(
        one_line, lambda: "", ready=lambda: True, tick=0.0)
    assert (text, from_wake) == ("path C:\\dir\\", False)
    lines = iter(["a \\"])
    assert repl_shell.read_block(one_line) == "a \\"
