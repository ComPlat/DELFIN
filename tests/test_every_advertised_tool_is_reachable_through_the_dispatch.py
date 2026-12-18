"""A name the model is offered must be a name the dispatcher can run.

THE DEFECT CLASS. ``web_search`` was refused on every call for three weeks
while its schema sat in the request, and the accounting that was supposed
to notice it derived the list of advertised tools by REGEX OVER TWO SOURCE
FILES. That scrape counted 100 names; the surface the product actually
offers is 98. The two extra names -- ``mcp_read_resource`` and
``mcp_get_prompt``, literals inside a tuple in ``api_client`` -- are not
declared tools, and a call for either through the executor answers
``Unknown tool`` (measured on a pristine ``origin/main`` copy: scrape 100
names, 2 unreachable; the product's own gate 98 names, 0 unreachable). An
accounting measured against its own scrape could not see a tool that
arrived advertised and unreachable -- the very thing it says it exists to
prevent.

WHAT THIS FILE DOES. It takes the advertised set from the PRODUCT --
``advertisable_tools``, the executor's own gate applied to the declared
schemas, plus the deferred names the request still lists by name -- and
drives every one of them through the SAME dispatcher the turn loop calls
(``api_client._doc_executor.execute``: the call sites are ``engine.py``
and the request loop in ``api_client.py``). The narrow claim a caller can
rely on, and that a stub cannot fake: the call returns, the message is
non-empty, is not a traceback, and is not ``Unknown tool``.

WHY THE ASSERTIONS CAN FAIL. Two named inputs make them fail, and both are
exercised here or stated: a planted name the dispatcher does not know
(``test_the_sweep_notices_...``) shows the sweep reports an advertised but
unreachable tool rather than shrugging; and the worktree test is RED on
``origin/main``, where NO layer validated or joined the prefix, so the
advertised ``enter_worktree`` failed on a name of the shape callers write
(``probe/``) with git's own lesson about a name nobody wrote
(``probe//<suffix>``) — measured on a base copy, 2026-12-17.
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from delfin.agent import api_client as A


def advertised_names() -> set[str]:
    """Every name the model can be offered, taken from the product.

    Both halves of the surface: the schemas the gate lets through, and the
    deferred tools whose schemas are withheld but whose NAMES the request
    still lists -- a deferred name is offered as a capability the model is
    told it may call, so it has to be reachable too.
    """
    ctx = A.ToolSurfaceContext()
    from_schemas = {t["function"]["name"]
                    for t in A.advertisable_tools(A._DOC_TOOLS_OPENAI, ctx,
                                                  defer=False)}
    listed = set(re.findall(r"\b([a-z_][a-z0-9_]{2,})\b",
                            A.deferred_tool_listing())) & from_schemas
    return from_schemas | listed


def _schema_for(name: str) -> dict:
    for entry in A._DOC_TOOLS_OPENAI:
        fn = entry.get("function") or entry
        if fn.get("name") == name:
            return fn.get("parameters") or {}
    return {}


def _value(key: str, spec: dict):
    """What a model would put here, from the schema and the name."""
    if spec.get("enum"):
        return spec["enum"][0]
    kind = spec.get("type")
    if kind in ("integer", "number"):
        return 1
    if kind == "boolean":
        return False
    if kind == "array":
        item = spec.get("items") or {}
        return [_value(key + "_item", item)] if item else []
    if kind == "object":
        return {}
    low = key.lower()
    for needle, val in (("path", "hello.py"), ("command", "echo probe"),
                        ("old_string", "return 1"),
                        ("new_string", "return 2"), ("pattern", "def "),
                        ("query", "energy"), ("content", "probe\n"),
                        ("id", "0")):
        if needle in low:
            return val
    return "probe"


def _arguments(schema: dict) -> dict:
    props = (schema or {}).get("properties") or {}
    return {k: _value(k, props.get(k) or {})
            for k in (schema or {}).get("required") or []}


#: Reaches beyond this process, or runs the suite inside itself; the far
#: end has to be a fake, so its own tests drive it. A name here is excused
#: from the SWEEP only, never from the accounting, and the minority guard
#: in the last test keeps the excuses from eating the coverage.
OFF_MACHINE = {
    "web_search": "the network",
    "web_fetch": "the network",
    "push_notification": "reaches a person",
    "draft_email": "reaches a person",
    "remote_trigger": "reaches another machine",
    "cron_create": "schedules future work",
    "cron_delete": "schedules future work",
    "schedule_wakeup": "arms a future callback",
    "watch_job": "arms a future callback",
    "subagent": "spawns a model",
    "orchestrate": "spawns models",
    "session_message": "writes into another session",
    "publish_report": "leaves the workspace",
    "ask_user_question": "needs a human at the other end",
    "exit_plan_mode": "needs a human at the other end",
    "run_tests": "would run the suite inside the suite",
}


def _sweep(names, workspace):
    """Drive *names* through the real dispatcher; report what misled.

    One entry per name that would mislead a caller: no message at all, a
    traceback, or ``Unknown tool`` -- a name the model was offered and the
    dispatcher does not run.
    """
    perms = A.KitToolPermissions(workspace=str(workspace),
                                 mode="bypassPermissions")
    bad = {}
    for name in sorted(names):
        try:
            got = A._doc_executor.execute(name, _arguments(_schema_for(name)),
                                          perms)
        except Exception as exc:                       # noqa: BLE001
            bad[name] = f"raised {type(exc).__name__}: {exc}"
            continue
        text = "" if got is None else str(got)
        if not text.strip():
            bad[name] = "answered with nothing"
        elif "traceback (most recent call last)" in text.lower():
            bad[name] = f"answered with a traceback: {text[:120]}"
        elif re.search(r"Unknown tool", text):
            bad[name] = f"advertised but unreachable: {text[:120]}"
    return bad


@pytest.fixture()
def workspace(tmp_path):
    ws = tmp_path / "ws"
    (ws / "sub").mkdir(parents=True)
    (ws / "hello.py").write_text("def main():\n    return 1\n",
                                 encoding="utf-8")
    (ws / "notes.md").write_text("# Notes\n\ntext\n", encoding="utf-8")
    return ws


def _git_init(path: Path) -> None:
    """A fresh git repo with one commit -- what enter_worktree needs."""
    subprocess.run(["git", "init", "--quiet", "--initial-branch=main"],
                   cwd=str(path), check=True)
    subprocess.run(["git", "config", "user.email", "t@t"], cwd=str(path),
                   check=True)
    subprocess.run(["git", "config", "user.name", "t"], cwd=str(path),
                   check=True)
    subprocess.run(["git", "config", "commit.gpgsign", "false"],
                   cwd=str(path), check=True)
    (path / "README.md").write_text("hi\n")
    subprocess.run(["git", "add", "."], cwd=str(path), check=True)
    subprocess.run(["git", "commit", "--quiet", "-m", "init"],
                   cwd=str(path), check=True)


pytestmark = pytest.mark.skipif(
    shutil.which("git") is None, reason="git not available")


def test_the_advertised_worktree_tool_works_through_the_dispatch(tmp_path):
    """The advertised tool, driven through the real dispatcher, succeeds.

    RED ON origin/main for the reason it names: there the dispatch layer
    normalised ``branch_prefix`` itself (``.strip() or "agent"``) while the
    function it called joined prefix to suffix unchecked, so the advertised
    ``enter_worktree`` answered git's syntax lesson about a name nobody
    wrote -- measured on a pristine ``origin/main`` copy:
    ``git worktree add ... -b probe//<suffix> ... fatal: 'probe//<suffix>'
    is not a valid branch name``. On this branch ``worktree.enter_worktree``
    normalises AND validates the prefix against git (``check-ref-format``)
    in the target repository before anything is created. The dispatch still
    strips the value it hands over, which is harmless: the callee strips,
    collapses separators and defaults to ``"agent"`` itself, so the two
    agree on every shape measured (``"probe/"``, ``"  probe  "``, ``"a//b"``,
    ``""``, ``"///"``). The claim is about the ADVERTISED tool as the model
    calls it, so the call goes through ``_doc_executor.execute``.

    The control below drives the prefix the base also accepted: both trees
    must succeed on it, so the refusal above is about the name and not
    about the tool being dead.
    """
    repo = tmp_path / "repo"
    repo.mkdir()
    _git_init(repo)
    perms = A.KitToolPermissions(workspace=str(repo), mode="bypassPermissions")

    for prefix in ("probe/", "probe"):
        payload = json.loads(str(A._doc_executor.execute(
            "enter_worktree", {"repo_dir": str(repo),
                               "branch_prefix": prefix}, perms)))
        try:
            assert "error" not in payload, f"{prefix!r}: {payload}"
            assert payload["status"] == "ok", payload
            branch = payload["branch"]
            assert branch.startswith("probe/"), payload
            refs = subprocess.run(["git", "branch", "--list", branch],
                                  cwd=str(repo), capture_output=True,
                                  text=True, check=True)
            assert refs.stdout.strip(), f"{branch} is not a real ref"
            assert Path(payload["path"]).is_dir()
        finally:
            if payload.get("path"):
                A._doc_executor.execute(
                    "exit_worktree",
                    {"path": payload["path"], "keep_if_changed": False},
                    permissions=perms)


def test_every_advertised_tool_is_reachable_through_the_dispatch(workspace):
    """Each offered name, driven through the dispatcher the turn loop uses.

    Nothing here calls a tool's helper: a predicate passing is not the gate
    passing, and the record this file was written against had nine helper
    cases green while the real gate refused six of seven things it must.
    Green on the base and on the branch -- a control that pins the surface
    is not the same thing as a control that only decorates it: the count
    assertion fails if the surface shrinks below three quarters driven, and
    the sweep's ability to catch a real refusal is pinned next door.
    """
    driven = advertised_names() - set(OFF_MACHINE)
    assert len(driven) > 60, (
        f"the sweep covers only {len(driven)} of "
        f"{len(advertised_names())} advertised tools")
    bad = _sweep(driven, workspace)
    assert not bad, ("advertised, offered to the model, not runnable:\n"
                     + "\n".join(f"  {n}: {why}" for n, why in bad.items()))


def test_the_sweep_notices_a_tool_that_is_advertised_but_unreachable(
        workspace):
    """The sweep must be able to fail, or the sweep proves nothing.

    A planted name the dispatcher does not know goes through the SAME
    sweep. ``mcp_read_resource`` is not chosen at random: it is one of the
    two names main's source-scrape advertised while the executor answers
    ``Unknown tool`` for them -- the defect this package's accounting
    change removes. If the sweep reported nothing here, every green sweep
    would be ceremony.
    """
    bad = _sweep({"mcp_read_resource"}, workspace)
    assert "mcp_read_resource" in bad, (
        "the sweep reported nothing for a name the dispatcher answers "
        "'Unknown tool' for -- the sweep cannot fail, so it proves nothing")
    assert "unreachable" in bad["mcp_read_resource"], bad

    # And the same sweep over a name the dispatch really does run comes
    # back clean, so the finding above is not simply every call failing.
    assert not _sweep({"read_file"}, workspace)


def test_the_excused_names_are_real_names_and_a_minority_of_the_surface():
    """Excusing tools is how a coverage test stops covering anything."""
    names = advertised_names()
    stale = sorted(set(OFF_MACHINE) - names)
    assert not stale, f"excused names the surface does not offer: {stale}"
    driven = len(names) - len(set(OFF_MACHINE) & names)
    assert driven >= int(len(names) * 0.75), (
        f"only {driven} of {len(names)} advertised tools are driven here")
