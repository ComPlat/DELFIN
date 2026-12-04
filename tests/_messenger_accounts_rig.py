"""A host with one Linux account per person, for the messenger tests.

Beside the service account of tests/_messenger_people_rig.py (people mode,
persons anna and ben in ~/people), two account persons with homes of their
own: ``anna`` -- the same name as a people-mode person, on purpose -- and
``dirk``. Each account has the REAL bridge (delfin.agent.service.bridge.
Bridge, the owner's context of that account: their HOME, their runtime
directory, their activation and pairing records) with a fake agent service
of its own. The REAL gateway (Rooms) talks to all of them through the REAL
router (delfin.messenger.accounts.Bridges).

What is simulated: each account bridge runs in this process, and its HOME
(people.account_home, the activation default, the phone folder) is switched
to that account's for the duration of one command -- what a bridge running
as that uid sees. The uids are fake (the router's ``active``), and the
directory owner check is the test's (the real check has a test of its own
with real files). Nothing reaches a daemon, another process or a network.
"""
from __future__ import annotations

import asyncio
import json
import os
import shutil
import tempfile
import weakref
from pathlib import Path

from _messenger_people_rig import Account, FakeService
from delfin.agent.service.bridge import WORKSPACES_ENV, Bridge
from delfin.agent.service.redact import Redactor
from delfin.messenger import accounts, activation, people
from delfin.messenger import pairing as _pairing
from delfin.messenger.gateway import Rooms

UIDS = {"anna": 50001, "dirk": 50002}


class AccountBridgeClient:
    """The gateway's connection to ONE account's bridge, answered by that
    account's real bridge in-process, inside that account's HOME."""

    def __init__(self, box, name):
        self.box, self.name = box, name
        self.commands: list[dict] = []

    def ask(self, command):
        self.commands.append(dict(command))
        if self.name in self.box.down:
            from delfin.messenger.bridge_client import BridgeDown
            raise BridgeDown("no socket")
        acct = self.box.accounts[self.name]
        saved = (people.account_home, people.door_root, activation._DIR, os.environ.get(WORKSPACES_ENV))
        people.account_home = lambda: acct["home"]
        people.door_root = lambda name, account=None: acct["runtime"] if name == people.OWNER else None
        activation._DIR = acct["home"] / ".delfin" / "messenger_sessions"
        os.environ[WORKSPACES_ENV] = str(acct["home"] / "DELFIN-Handy")
        try:
            return asyncio.run(acct["bridge"]._run_command(json.loads(json.dumps(command))))
        finally:
            people.account_home, people.door_root, activation._DIR = saved[:3]
            if saved[3] is None:
                os.environ.pop(WORKSPACES_ENV, None)
            else:
                os.environ[WORKSPACES_ENV] = saved[3]


class TestBridges(accounts.Bridges):
    """The real router; the directory's owner is the test's to say."""

    def _directory_ok(self, directory, uid):
        return Path(directory).is_dir()


class Box:
    def __init__(self, tmp_path: Path, monkeypatch):
        self.legacy = Account(tmp_path, monkeypatch)
        self.daemon = self.legacy.daemon
        self.down: set[str] = set()
        self.active = dict(UIDS)
        self.run = tmp_path / "run"
        self.accounts: dict[str, dict] = {}
        self.clients: dict[str, AccountBridgeClient] = {}
        redactor = Redactor()
        redactor._known = []
        redactor._loaded = float("inf")
        for name in UIDS:
            home = tmp_path / "homes" / name
            (home / ".delfin").mkdir(parents=True, mode=0o700)
            (home / "DELFIN-Handy").mkdir()
            runtime = Path(tempfile.mkdtemp(prefix="dacct-", dir="/tmp"))
            weakref.finalize(self, shutil.rmtree, str(runtime), True)
            work = home / "work" / "own"
            work.mkdir(parents=True)
            service = FakeService(f"acct-{name}", [{"sessionId": f"s-{name}-acct", "title": f"Konto {name}",
                                                    "workspace": str(work), "state": "idle"}])
            bridge = Bridge(allowed_uid=os.getuid() + 1, redactor=redactor,
                            activation_dir=home / ".delfin" / "messenger_sessions", runtime_dir=runtime)
            bridge._service = service
            self.accounts[name] = {"home": home, "runtime": runtime, "service": service, "bridge": bridge}
            self.clients[name] = AccountBridgeClient(self, name)
            (self.run / f"{accounts.DIR_PREFIX}{name}").mkdir(parents=True)
        # The session side of /pair: an account's pairing directory opens
        # its door in that account's runtime directory.
        doors = {self.pairing_dir(n): a["runtime"] for n, a in self.accounts.items()}
        legacy_door = _pairing._door_dir
        monkeypatch.setattr(_pairing, "_door_dir", lambda directory=None: doors.get(
            Path(directory) if directory is not None else None) or legacy_door(directory))
        self.router = TestBridges(self.legacy.client, self.run,
                                  active=lambda n: self.active.get(n),
                                  client=lambda path, uid: self.clients[path.parent.name[len(accounts.DIR_PREFIX):]])
        self.rooms = Rooms(self.daemon, self.router)

    # -- an account person's side ------------------------------------------------------

    def home(self, name):
        return self.accounts[name]["home"]

    def service(self, name):
        return self.accounts[name]["service"]

    def pairing_dir(self, name):
        return self.accounts[name]["home"] / ".delfin" / "messenger_pairing"

    def enable(self, name, sid):
        return activation.configure(sid, directory=self.home(name) / ".delfin" / "messenger_sessions")

    # -- the phone's side -------------------------------------------------------------

    def say(self, sender, chat, text, quote=None):
        self._mid = getattr(self, "_mid", 0) + 1
        message = {"chat": chat, "sender": sender, "text": text, "id": str(self._mid)}
        if quote is not None:
            message["quote_id"] = str(quote)
        asyncio.run(self.rooms.handle(message))

    def connect(self, cid, conn, name="Phone"):
        asyncio.run(self.rooms.contact_connected({
            "type": "contactConnected",
            "contact": {"contactId": int(cid), "activeConn": {"connId": int(conn)},
                        "profile": {"displayName": name}}}))

    def round(self):
        asyncio.run(self.rooms.pairing_round())

    def code(self, cid):
        text = self.daemon.to("@" + cid)[0]
        return text.split("Code ")[1].split(".")[0]
