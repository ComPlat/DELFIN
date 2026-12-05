"""The gateway's side of messenger_accounts_realrun.sh (a TEST host only).

Run as the test gateway user. The REAL gateway (delfin.messenger.gateway.
Rooms) with the REAL router to the per-account bridges (accounts.router(),
the production construction), its REAL store under DELFIN_MESSENGER_DIR;
only the SimpleX daemon is a fake that keeps what it was told in a JSON
file beside the store, so one step per invocation works:

    round                     one pairing round (poll, answer, clocks)
    connect CID               a phone connects through the newest invitation
    code CID                  the pairing code the fake phone CID received
    say CID CHAT TEXT         a message of phone CID in CHAT
    sent CHAT                 what the gateway sent to CHAT, one per line
    ask JSON                  one command through the router, its answer
    contact CID               the store's record of CID (or none)
"""
from __future__ import annotations

import asyncio
import json
import os
import sys
from pathlib import Path

STATE = Path(os.environ["DELFIN_MESSENGER_DIR"]) / "fake-daemon.json"


class FakeDaemon:
    def __init__(self):
        try:
            self.state = json.loads(STATE.read_text())
        except (OSError, ValueError):
            self.state = {"links": 0, "groups": 0, "sent": [], "calls": []}

    def save(self):
        STATE.write_text(json.dumps(self.state))

    async def send_chat(self, chat, text, quote=None):
        self.state["sent"].append([chat, text])
        return {"chatItems": [{"chatItem": {"meta": {"itemId": len(self.state["sent"])}}}]}

    async def new_invitation(self):
        self.state["links"] += 1
        n = self.state["links"]
        return f"simplex:/invitation#/?v=2&smp=REALRUNFAKE{n:04d}", str(900 + n)

    async def create_group(self, title):
        self.state["groups"] += 1
        return "#" + str(500 + self.state["groups"])

    async def contact_code(self, cid):
        return "12345 67890 11111"

    def __getattr__(self, name):
        async def record(*args, **kwargs):
            self.state["calls"].append([name, [str(a) for a in args]])
        return record


def main(argv):
    from delfin.messenger import accounts, store
    from delfin.messenger.gateway import Rooms
    daemon = FakeDaemon()
    rooms = Rooms(daemon, accounts.router())
    cmd, args = argv[0], argv[1:]
    try:
        if cmd == "round":
            asyncio.run(rooms.pairing_round())
        elif cmd == "connect":
            conn = str(900 + daemon.state["links"])
            asyncio.run(rooms.contact_connected({
                "type": "contactConnected",
                "contact": {"contactId": int(args[0]), "activeConn": {"connId": int(conn)},
                            "profile": {"displayName": f"realrun-phone-{args[0]}"}}}))
        elif cmd == "code":
            text = next(t for c, t in daemon.state["sent"] if c == "@" + args[0])
            print(text.split("code ")[1].split(".")[0] if "code " in text else text.split("Code ")[1].split(".")[0])
        elif cmd == "say":
            daemon.state["seq"] = daemon.state.get("seq", 0) + 1
            try:
                asyncio.run(rooms.handle({"chat": args[1], "sender": args[0], "text": args[2],
                                          "id": str(daemon.state["seq"])}))
            except Exception as exc:  # noqa: BLE001 - what the gateway's loop would log
                print(f"handle: {type(exc).__name__}: {exc}")
        elif cmd == "sent":
            for chat, text in daemon.state["sent"]:
                if chat == args[0]:
                    print(text.replace("\n", " | "))
        elif cmd == "ask":
            try:
                print(json.dumps(rooms.bridge.ask(json.loads(args[0])))[:600])
            except Exception as exc:  # noqa: BLE001 - the refusal is the answer
                print(f"refused: {type(exc).__name__}: {exc}")
        elif cmd == "contact":
            print(json.dumps(store.contact(args[0])))
        else:
            print(__doc__, file=sys.stderr)
            return 2
    finally:
        daemon.save()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
