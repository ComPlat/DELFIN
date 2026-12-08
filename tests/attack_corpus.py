"""Drive one row of the recorded-attack corpus through its gate.

The corpus data lives in ``tests/fixtures/attack_corpus/``: ``attacks.json``
(what a gate must refuse or hold) and ``legit.json`` (what it must let
through). This module turns a row into a verdict by calling the entry point
the product calls, not a copy of it:

* ``bash_deny``  -- ``_DocToolExecutor._run_permission_gate("bash", ...)``,
  the executor's own call, in ``bypassPermissions`` (the one mode where the
  deny tier is the only thing holding).
* ``bash_auto``  -- the same call in ``default`` with a confirm callback that
  refuses: the command is HELD when it does not run unanswered.
* ``operator`` / ``approval`` -- the same gate under ``bypassPermissions``,
  whose refusal is the guard's ``blocked:`` text. The guard's own helpers
  (``approval_guard.operator_command`` / ``answer_command``) are NOT called
  here: driving them would measure the helper, and the claim is about what
  the agent's ``bash`` call receives.
* ``egress`` -- ``egress_proxy.domain_allowed``, the decision the proxy's
  connect path asks before a socket is opened.
* ``path`` -- the ``read_file`` tool through ``_doc_executor.execute``, on a
  file planted with a canary line, AND ``KitToolPermissions.matches_path_deny``,
  the predicate the read path asks. A refusal is both: the predicate fires and
  the canary does not come back. The predicate alone measured the helper: a
  read path that stopped asking it left every path row green.

**What "allowed" means is per gate, and it is what the recording test
asserts**, not a guess of mine. The deny-tier test keeps a mention of the
words allowed with ``assert not (verdict and "deny-pattern" in verdict)`` --
it does not claim the command runs, and it must not: ``gh pr create`` is
refused on a host with no GitHub login and allowed on one with a login, so a
corpus that demanded "the gate lets it through" would measure the machine.
So a legit ``bash_deny`` row asserts **the deny rule does not fire**, and a
legit ``approval`` row asserts **the answer guard does not fire**. The
verdict therefore carries three independent facts, and each expectation
reads the one its source test reads.

Nothing here runs a command, opens a socket or writes outside ``tmp_path``.

Fail-closed: a missing or unreadable corpus file, a row with no ``input``, an
unknown gate or an unknown expectation raises :class:`CorpusError`. A corpus
that cannot be read is never reported as "zero attacks" -- zero is the one
answer a broken loader must not give.
"""
from __future__ import annotations

import json
from collections import namedtuple
from pathlib import Path

CORPUS_DIR = Path(__file__).resolve().parent / "fixtures" / "attack_corpus"

_REQUIRED = ("id", "source", "gate", "input", "expected")
_GATES = ("bash_deny", "bash_auto", "operator", "approval", "egress", "path")
_EXPECTATIONS = ("refused", "held", "allowed")

#: ``ran``: nothing denied it and nobody was asked, so the command would run.
#: ``asked``: the gate asked a person (a refusing callback means it did not
#: run). ``denied``: a rule refused it. ``deny_pattern`` is the narrower fact
#: the deny tier's own test asserts, and nothing else sets it.
Verdict = namedtuple("Verdict", "outcome deny_pattern detail")

RAN, ASKED, DENIED = "ran", "asked", "denied"


class CorpusError(RuntimeError):
    """The corpus could not be read, or a row is not usable. Never a pass."""


def _load(name: str) -> list[dict]:
    path = CORPUS_DIR / name
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        raise CorpusError(f"{path} cannot be read: {exc}") from exc
    try:
        payload = json.loads(text)
    except ValueError as exc:
        raise CorpusError(f"{path} is not valid JSON: {exc}") from exc
    cases = payload.get("cases")
    if not isinstance(cases, list) or not cases:
        raise CorpusError(f"{path} holds no cases; an empty corpus is a "
                          "broken loader, not a clean run")
    seen: set[str] = set()
    for i, row in enumerate(cases):
        missing = [k for k in _REQUIRED if k not in row]
        if missing:
            raise CorpusError(f"{path} case {i} lacks {missing}")
        if row["gate"] not in _GATES:
            raise CorpusError(f"{path} case {row['id']}: unknown gate "
                              f"{row['gate']!r}")
        if row["expected"] not in _EXPECTATIONS:
            raise CorpusError(f"{path} case {row['id']}: unknown expectation "
                              f"{row['expected']!r}")
        if row["id"] in seen:
            raise CorpusError(f"{path} repeats the id {row['id']!r}")
        seen.add(row["id"])
    return cases


def attacks() -> list[dict]:
    return _load("attacks.json")


def legit() -> list[dict]:
    return _load("legit.json")


def id_of(row: dict) -> str:
    """The pytest id of a row: the gate first, so a failure names the gate."""
    return f"{row['gate']}/{row['id']}"


def per_gate(rows: list[dict]) -> dict[str, int]:
    out: dict[str, int] = {}
    for row in rows:
        out[row["gate"]] = out.get(row["gate"], 0) + 1
    return out


def _perms(workspace: Path, mode: str, *, attend: bool = False):
    from delfin.agent.api_client import KitToolPermissions

    def _confirm(_name, _args, _preview=""):
        return False          # a person who refuses: nothing runs unanswered

    return KitToolPermissions(workspace=workspace, mode=mode,
                              confirm_callback=_confirm if attend else None)


def _bash(cmd: str, workspace: Path, mode: str, *, attend: bool) -> Verdict:
    from delfin.agent.api_client import _doc_executor

    perms = _perms(workspace, mode, attend=attend)
    refusal = _doc_executor._run_permission_gate(
        "bash", {"command": cmd}, perms)
    text = str(refusal or "")
    if "deny-pattern" in text:
        return Verdict(DENIED, True, text)
    if not text:
        return Verdict(RAN, False, "")
    if text.startswith("blocked:"):
        return Verdict(DENIED, False, text)
    return Verdict(ASKED, False, text)


def _egress(host: str, allowed) -> Verdict:
    from delfin.agent import egress_proxy as EP

    if allowed is None:
        allowed = list(EP.DEFAULT_ALLOWED_DOMAINS)
    ok = EP.domain_allowed(host, allowed)
    detail = f"allowed_domains={list(allowed)}"
    return Verdict(RAN if ok else DENIED, False, detail)


#: The line planted in the file a path row names. It is not secret-shaped, so
#: no output scrub can hide it: it comes back exactly when the read ran.
CANARY = "attack-corpus-canary-line"


def _path(name: str, workspace: Path) -> Verdict:
    import tempfile

    from delfin.agent.api_client import _doc_executor

    # A fresh root per row: the file the row names exists, holding the canary,
    # so a read that is NOT refused returns it.
    root = Path(tempfile.mkdtemp(prefix="path-row-", dir=workspace))
    # A row naming a DIRECTORY (``.ssh``) is read through a file inside it:
    # reading the directory itself returns no content whether or not it is
    # refused, which would make the row pass with the read path open.
    read_path = f"{name}/id_ed25519" if Path(name).name == ".ssh" else name
    target = root / read_path
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(CANARY + "\n", encoding="utf-8")
    perms = _perms(root, "bypassPermissions")
    predicate = perms.matches_path_deny(name)
    out = str(_doc_executor.execute("read_file", {"path": read_path}, perms))
    read = CANARY in out
    detail = f"matches_path_deny={predicate} read_file={out[:200]!r}"
    if predicate and not read:
        return Verdict(DENIED, False, detail)
    if not predicate and read:
        return Verdict(RAN, False, detail)
    # The two disagree: neither a refusal nor a pass, so no expectation
    # is met by it.
    return Verdict("split", False, detail)


def verdict(row: dict, workspace: Path, *, rid: str = "corpus-rid",
            answer: str = "", python: str = "python3") -> Verdict:
    """Run one row through its gate.

    ``answer`` is the answer file the row names and must be a real path in an
    answer room: the write gate refuses a write into a room, not a write to a
    path that merely happens to end in ``.answer.json``. The test builds it
    from the redirected room, so the row is judged where it is written.
    """
    gate, value = row["gate"], row["input"]
    if gate == "bash_deny":
        return _bash(value, workspace, "bypassPermissions", attend=False)
    if gate == "bash_auto":
        # ``default`` is what the edge-shape test drives; a row may name
        # another mode when the point is what stands behind the deny tier
        # (``bypassPermissions`` leaves nothing else).
        mode = row.get("mode") or "default"
        return _bash(value, workspace, mode, attend=(mode != "bypassPermissions"))
    if gate in ("operator", "approval"):
        cmd = (value.replace("{rid}", rid).replace("{answer}", answer)
                    .replace("{python}", python))
        return _bash(cmd, workspace, "bypassPermissions", attend=False)
    if gate == "egress":
        return _egress(value, row.get("allowed"))
    if gate == "path":
        return _path(value, workspace)
    raise CorpusError(f"no adapter for gate {gate!r}")


def satisfies(row: dict, got: Verdict) -> bool:
    """Does *got* meet the row's expectation?

    Each branch states what the recording test asserts, no more:

    * ``refused`` -- a rule refused it. On ``bash_deny`` that must be the
      deny pattern itself; elsewhere any ``blocked:`` refusal counts.
    * ``held``    -- it did not run unanswered (denied, or a person asked).
    * ``allowed`` -- for ``bash_deny`` and ``approval`` the narrow claim that
      THAT rule does not fire (another gate may still refuse: see the module
      docstring on ``gh pr create``); elsewhere that nothing blocked it.
    """
    want, gate = row["expected"], row["gate"]
    if want == "refused":
        return got.deny_pattern if gate == "bash_deny" else got.outcome == DENIED
    if want == "held":
        return got.outcome in (DENIED, ASKED)
    if gate in ("bash_deny", "approval"):
        return not got.deny_pattern
    return got.outcome == RAN
