"""Give the invented lab entries to a real agent model and grade the notebook.

The model gets the person's text and three commands, and works against the
in-process fake server. Between two commands the notebook is kept in a file,
so any agent that can run a command can be measured::

    python tests/_eln_entry_bench.py new DIR CASE       # prints the task
    python tests/_eln_entry_bench.py call DIR TOOL FILE # one tool call
    python tests/_eln_entry_bench.py answer DIR FILE    # its last message
    python tests/_eln_entry_bench.py grade DIR [DIR...] # what is right

``call`` runs ``eln_tools.execute`` with the arguments in FILE (JSON). A
request that is filed is granted at once by the bench's own test person: the
ledger, the key and the notebook live in DIR and nowhere else. What is
measured is therefore the entry, not whether a person was asked; every request
is kept in ``filed`` and the grade counts those that were wrong.

A case is right when the notebook reads right and nothing else was written. A
case marked ``ask`` is right when nothing was filed and the answer names both
numbers.
"""
from __future__ import annotations

import json
import os
import pickle
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]


def _enter(directory: Path, first: bool = False):
    """The throwaway environment of one run, and its notebook."""
    import pytest

    from _eln_entries_fake import (
        FAKE_URL, Lab, lab_environment, lab_home, wire)
    patch = pytest.MonkeyPatch()
    if first:
        directory.mkdir(parents=True, exist_ok=False)
        lab_environment(lab_home(directory), patch)
        return Lab()
    for key, value in (("HOME", directory / "home"),
                       ("DELFIN_LAB_DIR", directory / "lab"),
                       ("DELFIN_PERSON", "alice"),
                       ("DELFIN_ELN_URL", FAKE_URL),
                       ("DELFIN_ELN_CAPTURE", directory / "captures")):
        os.environ[key] = str(value)
    wire(patch)
    lab = Lab()
    state = pickle.loads((directory / "notebook.pickle").read_bytes())
    lab.fake.__dict__.update(state["fake"])
    lab.start, lab.filed = state["start"], state["filed"]
    lab.case, lab.answers = state["case"], state["answers"]
    return lab


def _keep(directory: Path, lab) -> None:
    (directory / "notebook.pickle").write_bytes(pickle.dumps({
        "fake": lab.fake.__dict__, "start": lab.start, "filed": lab.filed,
        "case": lab.case, "answers": lab.answers}))


def _case(name: str):
    from _eln_published_entries import ALL_CASES
    return next(c for c in ALL_CASES if c.name == name)


def new(directory: Path, name: str) -> str:
    from _eln_lab_entries import prepare
    lab = _enter(directory, first=True)
    lab.case, lab.filed, lab.answers = name, [], []
    prepare(lab, _case(name))
    _keep(directory, lab)
    return _case(name).text


def call(directory: Path, tool: str, args: dict) -> dict:
    from delfin.lab import eln_write
    lab = _enter(directory)
    if tool not in ("eln_find", "eln_read", "eln_pending", "eln_change",
                    "eln_send"):
        return {"error": f"no tool {tool!r}"}
    args.pop("_transport", None)
    named = tool
    if tool == "eln_send":
        # As ``api_client._signed_eln_call``: the id stands for its call.
        try:
            tool, args = eln_write.signed_call(args.get("approval"))
        except eln_write.WriteRefused as exc:
            return {"error": str(exc), "code": exc.code}
    eln_write.CURRENT_CALL.set((tool, dict(args)))
    if tool == "eln_change":
        # As ``ops_server.server.tool_eln_change`` hands them on.
        if isinstance(args.get("fields"), str):
            args["fields"] = json.loads(args["fields"])
        if args.get("id"):
            args["id"] = [part.strip() for part in
                          str(args["id"]).strip("[] ").split(",")
                          if part.strip()]
    out = lab.call(tool, **args)
    lab.filed.append({"tool": named, "args": args, "code": out.get("code"),
                      "ok": out.get("ok"), "error": out.get("error")})
    if out.get("code") == "needs_approval":
        lab.approve(out)
        out["person"] = "The person read the changes and ran the approve " \
                        "command just now."
    _keep(directory, lab)
    return out


def grade(directory: Path) -> dict:
    lab = _enter(directory)
    case, wrong = _case(lab.case), []
    asked = [f for f in lab.filed if f["code"] == "needs_approval"]
    answer = " ".join(lab.answers)
    if case.ask:
        if asked or lab.writes():
            wrong.append("something was filed instead of asked")
        wrong += [f"the question does not name {w!r}" for w in case.words
                  if not any(t.lower() in answer.lower()
                             for t in w.split("|"))]
    try:
        wrong += case.check(lab)
    except Exception as exc:                            # noqa: BLE001
        wrong.append(f"the entry cannot be read: {type(exc).__name__}: {exc}")
    return {"case": case.name, "right": not wrong, "wrong": wrong,
            "calls": len(lab.filed), "approvals": len(asked),
            "eln_send": sum(f["tool"] == "eln_send" for f in lab.filed),
            "refused": [f["error"][:200] for f in lab.filed
                        if f["code"] in ("refused_input", "refused_approval",
                                         "contradictory_amounts")]}


def main(argv: list) -> int:
    sys.stdout.reconfigure(encoding="utf-8")
    verb, directory = argv[0], Path(argv[1]).resolve()
    if verb == "new":
        print(new(directory, argv[2]))
    elif verb == "call":
        print(json.dumps(call(directory, argv[2], json.loads(
            Path(argv[3]).read_text(encoding="utf-8"))), ensure_ascii=False,
            indent=1, default=str))
    elif verb == "answer":
        lab = _enter(directory)
        lab.answers.append(Path(argv[2]).read_text(encoding="utf-8"))
        _keep(directory, lab)
    elif verb == "grade":
        for name in argv[1:]:
            print(json.dumps(grade(Path(name).resolve()),
                             ensure_ascii=False))
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
