"""The Windows launcher's Keep checkbox and the dashboard's Keep dashboard
switch are one setting: the checkbox is the starting value, the switch
decides afterwards. A disconnect with the checkbox off used to kill the
tmux session outright -- a dashboard switched to Keep in the browser went
with it, a second connection on the same dashboard lost it, and agent
sessions with Keep session on never reached the agent service. And with
the checkbox on, every new window armed itself, so dashboards piled up."""
import importlib.util
import signal
from pathlib import Path
from types import SimpleNamespace

import pytest

spec = importlib.util.spec_from_file_location(
    'windows_remote_launcher_keep',
    Path(__file__).resolve().parents[1] / 'tools/windows-launcher/remote_launcher.py',
)
launcher = importlib.util.module_from_spec(spec)
spec.loader.exec_module(launcher)

OWN_TTY = '/dev/pts/7'


def _disconnect(monkeypatch, *, clients='', kept=(), keep=False):
    """One connection that starts a dashboard, then hangs up. Returns what
    the launcher did: the tmux commands and the signals it sent."""
    from delfin.agent import where
    from delfin.dashboard import server_record

    state = {'note': {}}
    calls = []
    monkeypatch.setattr(where, 'dashboard', lambda: dict(state['note']))
    monkeypatch.setattr(server_record, 'running', lambda: {'port': 8866, 'pid': 4242})
    monkeypatch.setattr(server_record, 'kernels', lambda record, timeout=5.0: [])
    monkeypatch.setattr(server_record, 'kept_dashboards', lambda record, kernels: list(kept))
    monkeypatch.setattr(launcher.shutil, 'which', lambda name: '/usr/bin/tmux')
    monkeypatch.setattr(launcher, 'select_port', lambda preferred: 8866)
    monkeypatch.setattr(launcher.os, 'isatty', lambda fd: True)
    monkeypatch.setattr(launcher.os, 'ttyname', lambda fd: OWN_TTY)
    monkeypatch.setattr(launcher.signal, 'signal', lambda *a: None)
    monkeypatch.setattr(launcher.time, 'sleep', lambda s: None)

    def run(command, **kwargs):
        calls.append(('tmux', command[1]))
        if command[1] == 'new-session':
            state['note'] = {'running': True, 'tmux': command[command.index('-s') + 1], 'pid': 4242}
        if command[1] == 'list-clients':
            return SimpleNamespace(returncode=0, stdout=clients)
        return SimpleNamespace(returncode=0, stdout='')
    monkeypatch.setattr(launcher.subprocess, 'run', run)

    def kill(pid, sig):
        calls.append(('kill', pid, sig))
        state['note'] = {}                  # the dashboard ended, its note with it
    monkeypatch.setattr(launcher.os, 'kill', kill)

    def hang_up(*args):
        raise KeyboardInterrupt()
    monkeypatch.setattr(launcher, 'run_dashboard_connection', hang_up)
    monkeypatch.setattr(launcher.sys, 'argv', ['helper', '0', '/work', '/env/bin/python',
                                               '/tmp/delfin-win-tunnel-test/dashboard.sock',
                                               str(int(keep)), '0'])
    with pytest.raises(KeyboardInterrupt):
        launcher.main()
    return calls


def test_keep_off_ends_the_dashboard_like_ctrl_c_before_the_tmux_session(monkeypatch, capsys):
    calls = _disconnect(monkeypatch)
    assert ('kill', 4242, signal.SIGTERM) in calls
    assert calls.index(('kill', 4242, signal.SIGTERM)) < calls.index(('tmux', 'kill-session'))
    assert 'ending the dashboard this connection started' in capsys.readouterr().out


def test_keep_dashboard_switched_on_in_the_browser_outlives_a_keep_off_connection(monkeypatch, capsys):
    calls = _disconnect(monkeypatch, kept=[{'name': 'x', 'state': 'running'}])
    assert ('tmux', 'kill-session') not in calls
    assert not any(c[0] == 'kill' for c in calls)
    assert 'Keep dashboard is switched on in it' in capsys.readouterr().out


def test_a_kept_record_whose_kernel_is_gone_does_not_hold_the_dashboard(monkeypatch):
    calls = _disconnect(monkeypatch, kept=[{'name': 'x', 'state': 'gone'}])
    assert ('tmux', 'kill-session') in calls


def test_another_attached_connection_keeps_the_dashboard(monkeypatch, capsys):
    calls = _disconnect(monkeypatch, clients=OWN_TTY + '\n/dev/pts/9\n')
    assert ('tmux', 'kill-session') not in calls
    assert 'another connection is still attached' in capsys.readouterr().out


def test_this_connections_own_client_does_not_count_as_another(monkeypatch):
    calls = _disconnect(monkeypatch, clients=OWN_TTY + '\n')
    assert ('tmux', 'kill-session') in calls


def test_keep_on_leaves_the_dashboard_alone(monkeypatch):
    calls = _disconnect(monkeypatch, keep=True)
    assert ('tmux', 'kill-session') not in calls
    assert not any(c[0] == 'kill' for c in calls)


@pytest.mark.parametrize('others, armed', [([], True), ([{'host': ''}], False)])
def test_keep_arms_the_first_dashboard_only(monkeypatch, others, armed):
    from delfin.dashboard import session
    monkeypatch.setenv('DELFIN_KEEP_SESSIONS', '1')
    monkeypatch.setattr(session, 'other_sessions', lambda **kw: list(others))
    switched = []
    monkeypatch.setattr(session, 'keep_alive', lambda on, session_name='': switched.append(on))
    monkeypatch.setattr(session, 'write_record', lambda name: True)
    monkeypatch.setattr(session, 'announce', lambda name='': '')
    strip = session.build_status_strip()
    toggle = strip.children[1]
    assert toggle.value is armed
    assert switched == ([True] if armed else [])


def test_a_kept_dashboard_on_another_machine_does_not_disarm_this_one(monkeypatch):
    from delfin.dashboard import session
    monkeypatch.setattr(session, 'other_sessions', lambda **kw: [{'host': 'elsewhere-node'}])
    assert session._another_kept_here() is False


def _start(monkeypatch, sessions):
    """A start with no running dashboard; *sessions* maps tmux session -> its
    window names. Returns the tmux commands up to the dashboard's start."""
    from delfin.agent import where
    monkeypatch.setenv('DELFIN_PERSON', 'anna')
    monkeypatch.setattr(where, 'dashboard', lambda: {})
    monkeypatch.setattr(launcher.shutil, 'which', lambda name: '/usr/bin/tmux')
    monkeypatch.setattr(launcher, 'select_port', lambda preferred: 8866)
    commands = []

    def run(command, **kwargs):
        commands.append(command)
        if command[1] == 'list-sessions':
            return SimpleNamespace(returncode=0, stdout='\n'.join(sessions))
        if command[1] == 'list-windows':
            return SimpleNamespace(returncode=0, stdout='\n'.join(sessions[command[3][1:]]))
        return SimpleNamespace(returncode=0, stdout='')
    monkeypatch.setattr(launcher.subprocess, 'run', run)

    def stop(*args):
        raise RuntimeError('stop here')
    monkeypatch.setattr(launcher, 'run_dashboard_connection', stop)
    monkeypatch.setattr(launcher.sys, 'argv', ['helper', '0', '/work', '/env/bin/python', '', '1', '0'])
    with pytest.raises(RuntimeError, match='stop here'):
        launcher.main()
    return commands


def test_a_session_left_with_only_its_working_shell_takes_the_new_dashboard(monkeypatch):
    left = 'delfin-win-anna-0-' + 'a' * 32
    commands = _start(monkeypatch, {left: ['DELFIN-work']})
    assert not any(c[1] == 'new-session' for c in commands)
    window = next(c for c in commands if c[1] == 'new-window')
    assert window[window.index('-t') + 1] == '=' + left
    assert window[window.index('-n') + 1] == 'DELFIN-dashboard'


@pytest.mark.parametrize('sessions', [
    {'delfin-win-anna-0-' + 'b' * 32: ['DELFIN-dashboard', 'DELFIN-work']},   # its dashboard still runs
    {'delfin-win-anna-0-' + 'c' * 32: ['bash']},                              # not a window of ours
    {'delfin-win-bert-0-' + 'd' * 32: ['DELFIN-work']},                       # another person's
    {'delfin-win-anna-0-mine': ['DELFIN-work']},                              # not a launcher name
])
def test_any_other_session_is_left_alone_and_a_new_one_is_made(monkeypatch, sessions):
    commands = _start(monkeypatch, sessions)
    assert not any(c[1] == 'new-window' for c in commands)
    created = next(c for c in commands if c[1] == 'new-session')
    assert created[created.index('-n') + 1] == 'DELFIN-dashboard'
    assert created[created.index('-s') + 1] not in sessions
