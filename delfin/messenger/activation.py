"""Session opt-in owned by the DELFIN user, never by the phone gateway.

One record per session under ``~/.delfin/messenger_sessions`` (masked from
agent file tools and shells). ``directory`` names another person's records
(people mode: ``~/people/<name>/.delfin/messenger_sessions``); the bridge
passes it, everything run in a person's own session uses the default.

A record says whether the session is enabled, who switched it last
(``by``: ``session`` -- typed in the session -- or ``phone`` -- ``hol`` /
``weg`` on the person's verified phone) and the phone's label. A session
switched off in the session itself cannot be switched on from the phone.
The session's display name is not kept here: it is the agent service's
session title (session.setTitle), the one field every window and the phone
show; ``/sync NAME`` sets it where the session runs in the service.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import secrets
from pathlib import Path

_DIR = Path.home() / '.delfin' / 'messenger_sessions'


def _base(directory=None):
    return Path(directory) if directory is not None else _DIR


def _path(sid, directory=None):
    return _base(directory) / (hashlib.sha256(sid.encode()).hexdigest() + '.json')


def record(sid, *, directory=None):
    try:
        value = json.loads(_path(sid, directory).read_text())
        return value if value.get('session_id') == sid else {}
    except (OSError, ValueError, AttributeError):
        return {}


def _record_strict(sid, *, directory=None):
    """The stored record, or {} where absent; raises StateFileUnreadable
    when the file exists but cannot be parsed.

    One read answering two questions (agent/state_file.py): a READER may
    conflate "nothing was recorded" with "what was recorded cannot be read",
    a WRITER may not -- it builds the next record from that answer, and a
    {}-shaped answer after damage destroys the person's decision with no
    copy anywhere.
    """
    from delfin.agent import state_file
    data = state_file.read_json(_path(sid, directory), default=None, strict=True)
    if data is None:
        return {}
    if not isinstance(data, dict):
        raise state_file.StateFileUnreadable(
            f"{_path(sid, directory)} is not a JSON object")
    return data if data.get('session_id') == sid else {}


def enabled(sid, *, directory=None):
    return record(sid, directory=directory).get('enabled') is True


def switched_off_in_session(sid, *, directory=None):
    """True when the session itself said /sync off: the phone may not undo it.

    Fails closed. An unreadable record is not 'no restriction recorded':
    the file may exist exactly to withhold the phone, so when it cannot be
    read the phone is refused the re-enable (the person fixes it at the
    computer), never silently granted.
    """
    from delfin.agent import state_file
    try:
        value = _record_strict(sid, directory=directory)
    except state_file.StateFileUnreadable:
        return True
    return value.get('enabled') is False and value.get('by', 'session') != 'phone'


def _policy_path(directory=None):
    return _base(directory) / 'policy.json'


def pull_allowed(*, directory=None):
    """Whether this person's verified phones may pull a running session
    (``hol``): the person's own switch, ``/sync policy pull on|off`` at a
    window. Default on; an unreadable setting counts as off."""
    path = _policy_path(directory)
    if not path.exists():
        return True
    try:
        return json.loads(path.read_text()).get('pull') is True
    except (OSError, ValueError, AttributeError):
        return False


def set_pull(on, *, directory=None):
    from delfin.agent.state_paths import write_text_atomic
    write_text_atomic(_policy_path(directory), json.dumps({'pull': bool(on)}))


def records(*, directory=None):
    result = []
    for path in _base(directory).glob('*.json'):
        try:
            value = json.loads(path.read_text())
            if value.get('enabled') is True and value.get('session_id'):
                result.append(value)
        except (OSError, ValueError, AttributeError):
            continue
    return result


#: The longest session display name a phone chat shows.
NAME_MAX = 50


def clean_name(text):
    """A display name: one line, no control characters, trimmed, at most
    NAME_MAX characters ("" means the default: folder name and short id)."""
    try:
        from delfin.agent.service.protocol import clean_title
        return clean_title(text)[:NAME_MAX].strip()
    except Exception:  # noqa: BLE001 - a fallback with the same effect
        return ' '.join(''.join(c if c.isprintable() else ' ' for c in str(text or '')).split())[:NAME_MAX].strip()


#: What /sync understands (German matchers for what the user types).
SYNC_ON = frozenset({'', 'on', 'an', 'ein', 'enable'})
SYNC_OFF = frozenset({'off', 'aus', 'ausschalten', 'disable', 'stop'})
SYNC_USAGE = ('Usage: /sync [on|off|status] or /sync NAME (one word names '
              'the session); /sync policy pull on|off for pulling from the '
              'phone. Anything else changes nothing.')


#: Words a person types to stop, to answer or to ask for help (German
#: matchers for what the user types). Never a session name: '/sync nein'
#: or a typo like '/sync of' switching the phone ON would publish the
#: session against the person's intent.
_NOT_A_NAME = frozenset({
    'of', 'no', 'nein', 'nicht', 'nie', 'never', 'ende', 'beenden',
    'abschalten', 'stopp', 'halt', 'pause', 'exit', 'quit', 'cancel',
    'abbrechen', 'help', 'hilfe', 'ja', 'yes', 'true', 'false', 'name',
    'status', 'policy'})

#: A name word: starts with a letter, then letters, digits, '_' or '-',
#: 2 to 40 characters. Punctuation ('off!', 'status?') is no name.
_NAME_WORD = re.compile(r"[^\W\d_][\w-]{1,39}")


def _one_word(raw):
    """One word that can name a session, or ''."""
    text = str(raw or '').strip()
    if (not text or not _NAME_WORD.fullmatch(text)
            or text.lower() in _NOT_A_NAME):
        return ''
    return clean_name(text)


def parse_sync(args):
    """``/sync`` arguments as (action, name): action on | off | status |
    usage; a name after ``name``, in quotes, or as ONE word -- ``/sync
    OFFICE`` means "on, named OFFICE" (the person's wording, seen
    2026-11-12). What is not one clean word -- several words, a bare
    ``name``, unknown ``policy`` arguments -- is ``usage``: it changes
    nothing (the guard from review finding 2 stays for those)."""
    raw = str(args or '').strip()
    word = raw.lower()
    if word in SYNC_ON:
        return 'on', ''
    if word in SYNC_OFF:
        return 'off', ''
    if word == 'status':
        return 'status', ''
    head, _, rest = raw.partition(' ')
    if head.lower() == 'policy':
        setting = ' '.join(rest.lower().split())
        return ('policy', setting) if setting in {'pull on', 'pull off'} else ('usage', '')
    if head.lower() == 'name' and clean_name(rest):
        return 'on', clean_name(rest)
    if len(raw) >= 2 and raw[0] == raw[-1] and raw[0] in '"\'' and clean_name(raw[1:-1]):
        return 'on', clean_name(raw[1:-1])
    one = _one_word(raw)
    if one and word not in SYNC_ON and word not in SYNC_OFF and word != 'name':
        return 'on', one
    return 'usage', ''


#: Where the Pi provisioning (scripts/pi/pi_messenger.sh) puts the bridge's
#: socket; a session process has no DELFIN_MESSENGER_SOCKET of its own.
PROVISIONED_SOCKET = '/run/delfin-messenger-bridge/messenger.sock'

NOT_RUNNING = (' But the messenger is not running on this machine (no bridge socket): '
               'nothing reaches the phone until it runs.')


#: The bridge's unit of the root install (scripts/pi/pi_messenger.sh, UNIT_DIR).
PROVISIONED_UNIT = '/etc/systemd/system/delfin-messenger-bridge.service'

#: The template of every account person's own bridge (one Linux account per
#: person: delfin-messenger-bridge@<name>, run with that person's uid).
ACCOUNT_UNIT = '/etc/systemd/system/delfin-messenger-bridge@.service'

UNAVAILABLE = ('The phone messenger is not available on this machine: no SimpleX messenger '
               '(bridge and gateway) is set up here, as on an HPC cluster. Pair your phone '
               'on a machine where the messenger runs, or set it up here without root: '
               'delfin-agent messenger setup --user --accept-loopback-risk')
STOPPED = ('The phone messenger is set up on this machine but not running (no bridge socket), '
           'so /pair cannot reach it. Start it again (systemctl status delfin-messenger-bridge '
           'delfin-messenger-gateway; without root: delfin-agent messenger setup --user), '
           'then /pair.')
ACCOUNT_STOPPED = ('Your own phone messenger bridge is not running on this machine '
                   '(delfin-messenger-bridge@{name}), so /pair cannot reach it. It runs once the '
                   'admin enables it: sudo delfin-accounts bridges (or sudo systemctl enable --now '
                   'delfin-messenger-bridge@{name}); then /pair.')
NOT_YOURS = ('The phone messenger on this machine runs for another account, not for yours '
             '({name}), so /pair cannot reach it from here. The admin enables your own: '
             'sudo delfin-accounts bridges; then /pair.')


def _own_account_socket():
    """This account's own bridge socket (one Linux account per person),
    or None where that cannot be told."""
    try:
        from delfin.messenger.accounts import own_socket
        return own_socket()
    except Exception:
        return None


def _account_name() -> str:
    try:
        import pwd
        return pwd.getpwuid(os.getuid()).pw_name
    except Exception:
        return str(os.getuid())


def _bridge_sockets() -> list:
    """Every place a bridge socket of this host can be: the explicit
    DELFIN_MESSENGER_SOCKET, the provisioned path, the per-user default and
    the rootless setup's (its units set DELFIN_MESSENGER_SOCKET for
    themselves only, so a session process does not see it)."""
    candidates = [os.environ.get('DELFIN_MESSENGER_SOCKET', ''), PROVISIONED_SOCKET]
    # A person with a Linux account of their own: their own bridge (the
    # provisioned one is the service account's, closed to them).
    own = _own_account_socket()
    if own is not None:
        candidates.append(str(own))
    try:
        from delfin.messenger.bridge_client import default_socket_path
        candidates.append(str(default_socket_path()))
    except Exception:
        pass
    try:
        from delfin.messenger.rootless import state_dir
        candidates.append(str(state_dir() / 'run' / 'bridge.sock'))
    except Exception:
        pass
    return candidates


def messenger_installed() -> bool:
    """Whether a messenger is set up on this machine, running or not: the
    root install's bridge unit, the rootless setup's state directory, or
    its user units. Never raises."""
    try:
        from delfin.messenger.rootless import UNITS, state_dir, unit_dir
        traces = [Path(PROVISIONED_UNIT), Path(ACCOUNT_UNIT), state_dir() / 'gateway'] + [unit_dir() / u for u in UNITS]
    except Exception:
        traces = [Path(PROVISIONED_UNIT), Path(ACCOUNT_UNIT)]
    for path in traces:
        try:
            if path.exists():
                return True
        except OSError:
            continue
    return False


def messenger_here() -> bool:
    """Whether a phone can be paired from this machine at all: a bridge
    runs, or a messenger is set up that is stopped for now. The agent tab
    shows its Phone button only then; a host without one (an HPC login
    node) has nothing a phone could reach."""
    return messenger_running() or messenger_installed()


def pairing_unavailable() -> str:
    """Why /pair cannot reach a messenger from here, or '' when a bridge
    runs. Checked before a pairing request is written: without a bridge
    nobody collects it, and the person waited 30 s for 'No answer'."""
    if messenger_running():
        return ''
    if not messenger_installed():
        return UNAVAILABLE
    name = _account_name()
    try:
        account_template = Path(ACCOUNT_UNIT).exists()
    except OSError:
        account_template = False
    if account_template and _own_account_socket() is not None:
        # One account per person: this person's own bridge is what /pair
        # needs, whatever runs for the service account.
        return ACCOUNT_STOPPED.format(name=name)
    if _closed_to_us(Path(PROVISIONED_SOCKET).parent):
        # The service account's bridge may well run: it is just not ours.
        return NOT_YOURS.format(name=name)
    return STOPPED


def _closed_to_us(directory: Path) -> bool:
    """Whether ``directory`` exists but this process may not look into it
    (another account's bridge directory)."""
    try:
        os.stat(directory)
    except OSError:
        return False
    return not os.access(directory, os.X_OK)


def _listening() -> set | None:
    """The paths of this host's listening Unix sockets, or None where
    /proc/net/unix does not say. Read, not tried: a connection to a bridge
    from a process it does not serve is an event it may record."""
    try:
        with open('/proc/net/unix', encoding='utf-8', errors='replace') as table:
            rows = [line.split(None, 7) for line in table]
    except OSError:
        return None
    # Num RefCount Protocol Flags Type St Inode Path; 00010000: listening.
    return {row[7].rstrip('\n') for row in rows[1:] if len(row) == 8 and row[3] == '00010000'}


def messenger_running() -> bool:
    """Whether a messenger bridge serves on this machine: its socket exists
    (_bridge_sockets) and a process listens on it. The root install's unit
    removes the socket's directory when the bridge stops; one that was
    killed elsewhere (the rootless setup, a bridge started by hand) leaves
    its socket file behind, and /pair would wait for nobody. Never raises."""
    listening = _listening()
    candidates = _bridge_sockets()
    import stat
    for path in filter(None, candidates):
        try:
            if stat.S_ISSOCK(os.stat(path).st_mode) and (listening is None or str(path) in listening):
                return True
        except OSError:
            continue
    return False


def configure(sid, args='', *, endpoint=None, directory=None, by='session', phone=''):
    """``/sync`` [on | off | status | NAME]: switch or report. ``NAME``
    switches on like ``on``; naming the session is the caller's (the
    service worker sets its title). ``by``/``phone``: who switched (the
    bridge passes ``phone`` and the phone's label for ``hol`` and ``weg``)."""
    if not sid:
        return 'No session yet. Start a session first.'
    args, _name = parse_sync(args)
    if args == 'usage':
        return SYNC_USAGE
    if args == 'policy':
        on = _name == 'pull on'
        set_pull(on, directory=directory)
        return 'Pulling sessions from the phone (get): ' + ('on.' if on else 'off. /sync policy pull on allows it '
                                                                             'again.')
    if args == 'status':
        old = record(sid, directory=directory)
        text = 'SimpleX for this session: ' + ('on' if old.get('enabled') is True else 'off')
        if old.get('by') == 'phone' and old.get('phone'):
            text += ' (from the phone ' + str(old['phone'])[:40] + ')'
        return text + '.' + ('' if old.get('enabled') is not True or messenger_running()
                             else NOT_RUNNING)
    from delfin.agent import state_file
    from delfin.agent.state_paths import write_text_atomic
    damaged = None
    try:
        old = _record_strict(sid, directory=directory)
    except state_file.StateFileUnreadable as exc:
        # The record exists but cannot be read. A phone turning the session
        # ON is refused and the file is LEFT WHERE IT IS: quarantining it
        # here would move the only thing that still withholds the phone out
        # of the way, and the next pull -- a retry a second later -- would
        # read "nothing was recorded" and be granted. Measured: the refusal
        # held for exactly one attempt before this order was fixed.
        #
        # For everyone else the new state is stored, the old bytes are kept
        # aside (quarantined) and the person is told, never silently lost.
        # Switching OFF from the phone is not withheld by anything, so it
        # takes that path too.
        if by == 'phone' and args != 'off':
            return ("the session record could not be read, so it is not "
                    "switched on from the phone: what that record withheld "
                    "cannot be read, and it is kept exactly as it is. "
                    "Switch it on at the computer with /sync instead.")
        try:
            moved = state_file.quarantine(_path(sid, directory))
        except OSError:
            moved = None
        damaged = (moved, str(exc))
        old = {}
    on = args != 'off'
    same_endpoint = endpoint is None or (old.get('endpoint') or '') == endpoint
    value = {'session_id': sid, 'enabled': on,
             'generation': old.get('generation') if old.get('enabled') is on and same_endpoint else secrets.token_hex(12),
             'by': 'phone' if by == 'phone' else 'session'}
    if by == 'phone' and phone:
        value['phone'] = str(phone)[:40]
    if endpoint:
        value['endpoint'] = endpoint
    elif endpoint is None and old.get('endpoint'):
        value['endpoint'] = old['endpoint']
    write_text_atomic(_path(sid, directory), json.dumps(value))
    if damaged is not None:
        # The write landed; what could not be carried over is what the
        # damaged file held. The loss is never silent.
        moved, _exc = damaged
        where = f" ({moved.name})" if moved else ""
        note = (" Note: the session record could not be read and was moved "
                f"aside{where}; anything it held is in that file.")
    else:
        note = ""
    if not on:
        return 'SimpleX switched off for this session. No more messages or phone approvals.' + note
    if by != 'phone' and not messenger_running():
        # Said, not refused: the record stands and the session reaches the
        # phone as soon as the messenger runs (a bridge that crash-looped
        # left /sync saying "on" while nothing arrived).
        return 'SimpleX switched on for this session.' + NOT_RUNNING + note
    return 'SimpleX switched on for this session. The messenger invites you to its chat.' + note


#: A session's deliberate notes to the phone (push_notification): at most
#: one per NOTE_EVERY seconds, the last NOTE_KEEP kept.
NOTE_EVERY = 60.0
NOTE_KEEP = 5


def _notes_path(sid, directory=None):
    return _base(directory) / (hashlib.sha256(sid.encode()).hexdigest() + '.notes')


def notes(sid, *, directory=None):
    """The session's recent notes to the phone, oldest first:
    ``[{"id", "ts", "title", "body"}]``."""
    try:
        value = json.loads(_notes_path(sid, directory).read_text())
        return [n for n in value if isinstance(n, dict)] if isinstance(value, list) else []
    except (OSError, ValueError):
        return []


def post_note(sid, title, body='', *, directory=None, now=None):
    """Queue a note for the session's phone (the gateway sends it with its
    next look). Output: True, ``'rate_limited'`` (one per NOTE_EVERY s),
    or False when the session is not on the phone."""
    import time
    if not sid or not enabled(sid, directory=directory):
        return False
    now = time.time() if now is None else now
    kept = notes(sid, directory=directory)
    if kept and now - float(kept[-1].get('ts') or 0) < NOTE_EVERY:
        return 'rate_limited'
    from delfin.agent.state_paths import write_text_atomic
    kept.append({'id': secrets.token_hex(6), 'ts': now,
                 'title': ' '.join(str(title or '').split())[:80],
                 'body': str(body or '').strip()[:300]})
    write_text_atomic(_notes_path(sid, directory), json.dumps(kept[-NOTE_KEEP:]))
    return True


class LocalSession:
    """Dashboard adapter in the existing private per-user socket directory.

    Same peer check as the service: agent children cannot use this user door.
    The callback returns the same narrow pending/request shapes as the service.
    """
    def __init__(self, sid, callback):
        import socketserver
        import threading
        from delfin.agent.service import rundir
        from delfin.agent.service.supervisor import Supervisor, _peer_pid
        from types import SimpleNamespace
        self.sid = sid
        directory = rundir.ensure_runtime_dir()
        self.path = directory / ('msg-' + secrets.token_hex(8) + '.sock')
        class Handler(socketserver.StreamRequestHandler):
            def handle(self):
                if rundir.peer_uid(self.request) != os.getuid():
                    return
                identity = SimpleNamespace(sessions={}, starting=[SimpleNamespace(proc=SimpleNamespace(pid=os.getpid()))])
                if Supervisor._from_an_agent(identity, _peer_pid(self.request)):
                    return
                line = self.rfile.readline(16385)
                if len(line) > 16384:
                    return
                try:
                    command = json.loads(line)
                    if not enabled(sid) or command.get('sessionId') != sid:
                        reply = {'error': 'SimpleX is switched off for this session.'}
                    else:
                        reply = callback(command)
                    self.wfile.write((json.dumps(reply) + '\n').encode())
                except Exception:
                    self.wfile.write(b'{"error":"Dashboard-Anfrage fehlgeschlagen."}\n')
        self.server = socketserver.ThreadingUnixStreamServer(str(self.path), Handler)
        self.server.daemon_threads = True
        os.chmod(self.path, 0o600)
        self.thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        self.thread.start()

    def close(self):
        self.server.shutdown()
        self.server.server_close()
        self.path.unlink(missing_ok=True)


def ask_dashboard(sid, method, params, *, directory=None, within=None):
    """One request to a live dashboard tab's adapter. ``within``: the
    runtime directory the endpoint must lie in (a person's own); an
    endpoint elsewhere is refused, never connected."""
    import socket
    path = record(sid, directory=directory).get('endpoint')
    if not path:
        raise ValueError('No dashboard endpoint')
    if within is not None:
        try:
            Path(path).resolve().relative_to(Path(within).resolve())
        except (OSError, ValueError):
            raise ValueError('Dashboard endpoint outside the person\'s runtime directory') from None
    with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as sock:
        sock.settimeout(10)
        sock.connect(path)
        sock.sendall((json.dumps({'method': method, **params, 'sessionId': sid}) + '\n').encode())
        with sock.makefile('rb') as stream:
            data = stream.readline(65537)
        if len(data) > 65536:
            raise ValueError('Dashboard response too long')
        return json.loads(data)
