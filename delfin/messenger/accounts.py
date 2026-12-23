"""The gateway's bridges: the service account's, and one per account person.

A host with one Linux account per person (scripts/pi/delfin_accounts.sh)
runs, beside the service account's bridge, a bridge for every person with
that person's own uid (``delfin-messenger-bridge@<name>``). Its socket is
``<root>/delfin-messenger-bridge-<name>/messenger.sock``, its directory
``<name>:delfin-gw 2750`` -- the gateway's group reaches it, no other
person does (the directory is closed to them), and the bridge admits the
gateway's uid only (bridge.peer_uid_allowed).

This module routes the gateway's commands (gateway.Rooms calls ``ask``):

* a command for an account person (``person`` = ``acct:<name>``) goes to
  that person's bridge ONLY, with ``person`` taken off -- in their bridge
  they are the owner, their own home, service and records;
* everything else (the service account's owner, a person of people mode)
  goes to the service account's bridge, as before;
* a pairing poll asks every bridge and tags what an account bridge found
  with its account's key; whatever else an account bridge reports (another
  person's name) is dropped.

Before a command is sent, the account's bridge must prove who it is: its
directory a real directory (no link) owned by the account's uid, not open to
others, and the process listening on its socket running AS THAT UID
(SO_PEERCRED, checked after connect). An account that is not an active
member of the people group (people.active_account) has no bridge here. No
TCP port is involved anywhere: Unix sockets only.
"""
from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

from . import people
from .bridge_client import BridgeClient, BridgeDown

#: Where the account bridges' socket directories are (the gateway unit sets
#: it; unset: no account bridges, the single-bridge behaviour of before).
ROOT_ENV = "DELFIN_MESSENGER_ACCOUNT_BRIDGES"

#: An account bridge's socket directory, under ROOT_ENV.
DIR_PREFIX = "delfin-messenger-bridge-"
SOCKET_NAME = "messenger.sock"


def root() -> Path | None:
    raw = os.environ.get(ROOT_ENV, "").strip()
    return Path(raw) if raw else None


def socket_of(name: str, base: Path | None = None) -> Path | None:
    """Where account ``name``'s bridge serves (its path only, unchecked)."""
    base = base or root()
    if base is None or people.account_of(people.ACCOUNT_PREFIX + name) is None:
        return None
    return base / f"{DIR_PREFIX}{name}" / SOCKET_NAME


def own_socket(base: Path | None = None) -> Path | None:
    """This process's own account bridge socket (a person's dashboard asks:
    is MY bridge running?). Default root: /run, where the Pi puts them."""
    import pwd
    try:
        name = pwd.getpwuid(os.getuid()).pw_name
    except KeyError:
        return None
    return socket_of(name, base or root() or Path("/run"))


class PeerCheckedClient(BridgeClient):
    """A BridgeClient that refuses a socket whose listener is not ``uid``."""

    def __init__(self, path: Path, uid: int):
        super().__init__(path)
        self.uid = uid

    def connect(self):
        from delfin.agent.service import rundir
        sock = super().connect()
        try:
            peer = rundir.peer_uid(sock)
        except Exception:  # noqa: BLE001 - who listens cannot be told: refused
            peer = None
        if peer is None or peer != self.uid:
            sock.close()
            raise BridgeDown(f"{self.path}: the listener is not the account's own uid; not used")
        return sock


class Bridges:
    """The gateway's bridge: the service account's (``legacy``) plus one per
    active account person, found under ``base`` on every call."""

    def __init__(self, legacy, base: Path | None = None, *, active=None, client=None,
                 group: str | None = None):
        self.legacy = legacy
        self.base = base
        self._active = active
        self._client = client or PeerCheckedClient
        self.group = group or os.environ.get("DELFIN_MESSENGER_PEOPLE_GROUP", "").strip() or people.PEOPLE_GROUP
        self.path = getattr(legacy, "path", None)
        #: bridge name -> why its last poll was left out ("" none).
        self._left_out: dict[str, str] = {}

    def _note(self, name: str, why: str) -> None:
        """Say once in the gateway's log when a bridge is left out of the
        pairing poll, and once when it answers again: that person's /pair
        finds nobody meanwhile."""
        if self._left_out.get(name, "") == why:
            return
        self._left_out[name] = why
        print(f"[gateway] pairing requests of {name}: "
              + (f"not read, {why}" if why else "read again"), file=sys.stderr, flush=True)

    # -- which account bridges exist -------------------------------------------------

    def _uid_of(self, name: str) -> int | None:
        if self._active is not None:
            return self._active(name)
        # The gateway cannot read /etc/shadow: a locked person's bridge is
        # stopped by delfin-accounts lock, and their phones unpaired.
        return people.active_account(name, group=self.group, shadow=None)

    def _directory_ok(self, directory: Path, uid: int) -> bool:
        try:
            info = os.lstat(directory)
        except OSError:
            return False
        return (stat.S_ISDIR(info.st_mode) and info.st_uid == uid
                and not stat.S_IMODE(info.st_mode) & 0o007)

    def bridge_of(self, name: str):
        """Account ``name``'s bridge client, or None: no such active person,
        no bridge running, or a directory that is not the person's own."""
        if self.base is None:
            return None
        uid = self._uid_of(name)
        if uid is None or uid == os.getuid():
            return None
        path = socket_of(name, self.base)
        if path is None or not self._directory_ok(path.parent, uid):
            return None
        return self._client(path, uid)

    def accounts(self) -> list[str]:
        """Every account whose bridge directory is there, sorted."""
        if self.base is None:
            return []
        try:
            entries = sorted(os.listdir(self.base))
        except OSError:
            return []
        names = []
        for entry in entries:
            if entry.startswith(DIR_PREFIX):
                name = entry[len(DIR_PREFIX):]
                if people.account_of(people.ACCOUNT_PREFIX + name) is not None:
                    names.append(name)
        return names

    # -- the gateway's one entry point -----------------------------------------------

    def ask(self, command: dict) -> dict:
        if command.get("cmd") == "pairing" and command.get("action") == "poll":
            return self._poll(command)
        name = people.account_of(command.get("person"))
        if name is None:
            if command.get("person") and str(command.get("person")).startswith(people.ACCOUNT_PREFIX):
                raise BridgeDown("not an account person")
            if self.legacy is None:
                raise BridgeDown("no service account bridge on this host")
            return self.legacy.ask(command)
        client = self.bridge_of(name)
        if client is None:
            raise BridgeDown(f"the messenger bridge of {name} is not running")
        own = {k: v for k, v in command.items() if k != "person"}
        return client.ask(own)

    def _poll(self, command: dict) -> dict:
        found, errors, answered = [], [], 0
        if self.legacy is not None:
            try:
                reply = self.legacy.ask(command) or {}
                self._note("the service account", "its bridge answered with an error"
                           if reply.get("error") else "")
                # The service account's bridge never speaks for an account
                # person: only their own bridge (below) does.
                found += [item for item in reply.get("requests") or []
                          if not (isinstance(item, dict)
                                  and str(item.get("person") or "").startswith(people.ACCOUNT_PREFIX))]
                answered += 1
            except (BridgeDown, OSError, ValueError) as exc:
                self._note("the service account", f"its bridge does not answer ({type(exc).__name__})")
                errors.append(exc)
        for name in self.accounts():
            client = self.bridge_of(name)
            if client is None:
                self._note(name, "no active person of that name, or their bridge directory is "
                                 "not theirs alone")
                continue
            try:
                reply = client.ask(command) or {}
            except (BridgeDown, OSError, ValueError) as exc:
                # one bridge down never stops the others
                self._note(name, f"their bridge does not answer ({type(exc).__name__})")
                continue
            self._note(name, "their bridge answered with an error" if reply.get("error") else "")
            answered += 1
            for item in reply.get("requests") or []:
                # In their own bridge the person is its owner; anything
                # else that bridge names is not theirs to pair.
                if isinstance(item, dict) and str(item.get("person") or "") == people.OWNER:
                    found.append({**item, "person": people.account_key(name)})
        if not answered and errors:
            raise errors[0]
        return {"requests": found}


def router(legacy=None) -> Bridges:
    """The gateway's bridge for this host: the service account's at its
    configured path, the account bridges under ROOT_ENV (none when unset)."""
    from .bridge_client import default_socket_path
    return Bridges(legacy if legacy is not None else BridgeClient(default_socket_path()), root())
