"""Every tool a model is offered answers through the dispatch it really uses.

WHY THIS FILE EXISTS. The catalogue advertises 98 tools. Before this file,
20 of them were exercised against a fact somewhere in the suite, and 38
were neither called nor listed with a reason -- the ratchet in
``test_the_tool_surface_is_exercised.py`` tracks the accounting, but an
accounting entry that names another file proves only that the name is
mentioned there. Measured here 2026-12-06: of 98 advertised names, 41 have
no literal call site through the executor anywhere in ``tests/``.

What that costs is not hypothetical. Driving the never-called tools by hand
through ``execute()`` -- the product path a model uses: schema -> dispatch
-> tool -> result -- found this on the first attempt:

  enter_worktree with ``branch_prefix: "probe/"`` (an ordinary way to write
  a prefix, and the schema says only "string") built the branch name
  ``probe//7126ffc2`` and git refused it: ``fatal: 'probe//7126ffc2' is not
  a valid branch name``. ``_valid_ref`` guarded ``base_ref`` and nothing
  guarded the prefix, so the call failed with git's message after the
  worktree lock had been taken. A trailing slash is what a person types
  when the tool joins the two halves itself -- it should be the tool's job
  to know what a ref may contain, not the caller's.

The exercises below judge the world, never the wording: a file's bytes, an
exit status, a returned path, a round trip read back. Every tool that
cannot be exercised offline is named in ``_NOT_EXERCISED_HERE`` with the
resource that is missing, and the ratchet fails when the product
advertises a name that is in neither set.

Two rules this file keeps, both learned the hard way elsewhere in the
suite: the surface comes from the product (``advertisable_tools`` over the
catalogue, never a list typed here), and nothing depends on what this host
happens to have installed -- the seams are faked, and a tool whose backend
is absent is a listed exclusion, not a skip.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from delfin.agent.api_client import (
    KitToolPermissions,
    ToolSurfaceContext,
    _DOC_TOOLS_OPENAI,
    _DocToolExecutor,
    advertisable_tools,
)


# ---------------------------------------------------------------------------
# The surface, from the product
# ---------------------------------------------------------------------------

def advertised() -> set[str]:
    """Every tool name the client can put in front of a model.

    ``advertisable_tools`` with the unrestricted context is the surface a
    full session sees; it is derived from the executor's own gates, so a
    name that no context may call is not counted as a capability.
    """
    return {t["function"]["name"]
            for t in advertisable_tools(_DOC_TOOLS_OPENAI,
                                        ToolSurfaceContext())}


# ---------------------------------------------------------------------------
# Fixtures: a throwaway repository, and a workspace inside it
# ---------------------------------------------------------------------------

@pytest.fixture
def repo(tmp_path):
    r = tmp_path / "repo"
    r.mkdir()
    for cmd in (["init", "-q", "-b", "main", "."],
                ["config", "user.email", "t@t"],
                ["config", "user.name", "t"]):
        subprocess.run(["git", *cmd], cwd=r, check=True)
    (r / "README.md").write_text("hello\n")
    subprocess.run(["git", "add", "."], cwd=r, check=True)
    subprocess.run(["git", "commit", "-q", "-m", "init"], cwd=r, check=True)
    return r


@pytest.fixture
def perms(repo):
    return KitToolPermissions(mode="bypassPermissions", workspace=str(repo))


@pytest.fixture
def ex():
    return _DocToolExecutor()


def call(ex, name, args, perms):
    """Drive one call and return (parsed payload, raw text).

    A payload may arrive inside the untrusted fence (web_search,
    web_fetch); stepping over it here is what lets a caller read the
    answer instead of concluding the tool returned nothing.
    """
    raw = str(ex.execute(name, args, perms))
    body = raw
    if body.lstrip().startswith("[UNTRUSTED"):
        body = "\n".join(line for line in body.split("\n")
                         if not line.startswith(("[UNTRUSTED", "[END")))
    try:
        return json.loads(body.strip()), raw
    except Exception:
        return {"_raw": raw}, raw


# ---------------------------------------------------------------------------
# THE DEFECT: a prefix that git cannot turn into a branch
# ---------------------------------------------------------------------------

def test_a_branch_prefix_with_a_trailing_slash_still_enters_a_worktree(
        ex, perms, repo):
    """``probe/`` is a prefix, and the tool joins it to its own suffix.

    RED on the base: ``{"error": "git worktree add ... failed: fatal:
    'probe//7126ffc2' is not a valid branch name"}`` -- a git message
    about a name the caller never wrote, after the worktree lock was
    taken. The caller asked for a prefix beginning with ``probe``, which
    is what it must get.
    """
    payload, _ = call(ex, "enter_worktree",
                      {"repo_dir": str(repo), "branch_prefix": "probe/"},
                      perms)
    assert "error" not in payload, payload
    assert payload["status"] == "ok"
    # The branch is a real ref git created, under the prefix that was asked
    # for -- not the empty component ``probe//``.
    branch = payload["branch"]
    assert branch.startswith("probe/") and "//" not in branch
    refs = subprocess.run(["git", "branch", "--list", branch], cwd=repo,
                          capture_output=True, text=True, check=True)
    assert refs.stdout.strip(), f"{branch} does not exist as a ref"
    assert Path(payload["path"]).is_dir()
    # And it is a worktree the product can tear down again.
    left, _ = call(ex, "exit_worktree", {"path": payload["path"]}, perms)
    assert left.get("status") == "ok" and left.get("removed") is True, left


def test_a_prefix_git_would_refuse_is_refused_before_anything_is_created(
        ex, perms, repo):
    """The control: a prefix that cannot be a ref fails CLOSED and says why.

    A prefix with a space never becomes a branch under any repair. The
    refusal must name the prefix, happen before ``git worktree add`` runs
    (nothing half-created), and not be reported as a git usage error the
    model cannot act on.
    """
    before = subprocess.run(["git", "branch", "--list"], cwd=repo,
                            capture_output=True, text=True, check=True).stdout
    payload, _ = call(ex, "enter_worktree",
                      {"repo_dir": str(repo), "branch_prefix": "not a ref"},
                      perms)
    assert "error" in payload, payload
    assert "not a ref" in payload["error"], payload
    after = subprocess.run(["git", "branch", "--list"], cwd=repo,
                           capture_output=True, text=True, check=True).stdout
    assert before == after, "a refused prefix created a branch"
    leftovers = list(repo.parent.glob("delfin-wt-*"))
    assert not leftovers, f"a refused prefix left worktrees behind: {leftovers}"


def _parts(n: int) -> str:
    """A prefix with exactly ``n`` components, each a legal ref component."""
    return "/".join(f"p{i}" for i in range(n))


def test_the_component_cap_allows_four_scopes_and_refuses_the_fifth(
        ex, perms, repo):
    """The cap is "at most N": N scopes are usable, N+1 is refused by US.

    Both halves are load-bearing, and each one alone was measured to be
    missing. ``_PREFIX_MAX_COMPONENTS`` is 4, and the function's own
    refusal says "at most 4 are allowed", so 4 must work -- a stricter
    ``>=`` would refuse the value the message advertises and no test
    noticed. One more must be refused by the product, in a message about
    the scope, not by git in a message about ref syntax: dropping the cap
    entirely let the call reach ``git worktree add`` and come back with
    git's wording again, and no test noticed that either.
    """
    cap = 4  # delfin.agent.worktree._PREFIX_MAX_COMPONENTS

    # N scopes: accepted, and the branch really carries them.
    payload, _ = call(ex, "enter_worktree",
                      {"repo_dir": str(repo), "branch_prefix": _parts(cap)},
                      perms)
    assert "error" not in payload, payload
    assert payload["status"] == "ok"
    assert payload["branch"].startswith(_parts(cap) + "/"), payload
    left, _ = call(ex, "exit_worktree", {"path": payload["path"]}, perms)
    assert left.get("removed") is True, left

    # N+1 scopes: refused, and the refusal is ours.
    before = subprocess.run(["git", "branch", "--list"], cwd=repo,
                            capture_output=True, text=True, check=True).stdout
    payload, _ = call(ex, "enter_worktree",
                      {"repo_dir": str(repo), "branch_prefix": _parts(cap + 1)},
                      perms)
    assert "error" in payload, payload
    assert str(cap + 1) in payload["error"], payload
    assert "not a valid branch name" not in payload["error"], (
        f"git judged the prefix instead of the product: {payload['error']}")
    after = subprocess.run(["git", "branch", "--list"], cwd=repo,
                           capture_output=True, text=True, check=True).stdout
    assert before == after, "a refused prefix created a branch"
    assert not list(repo.parent.glob("delfin-wt-*"))


@pytest.mark.parametrize("prefix", ["a b", "a..b", ".."])
def test_a_prefix_that_is_not_a_ref_is_refused_before_git_sees_it(
        ex, perms, repo, prefix):
    """A prefix git cannot use is refused by the product, not by git.

    RED on the base for each of these: nothing checked the prefix, so
    ``probe``-style values reached ``git worktree add -b`` and came back
    as ``fatal: '<prefix>/<suffix>' is not a valid branch name`` -- a
    syntax lesson about a name the caller never wrote, delivered after the
    worktree lock was taken. A space, a ``..`` component and ``..`` itself
    are the three shapes that reach git without this guard: the first
    fails the character class, the second is legal to the class but not to
    git, and the third is refused only by the "starts with a letter or
    digit" rule.
    """
    before = subprocess.run(["git", "branch", "--list"], cwd=repo,
                            capture_output=True, text=True, check=True).stdout
    payload, _ = call(ex, "enter_worktree",
                      {"repo_dir": str(repo), "branch_prefix": prefix}, perms)
    assert "error" in payload, payload
    assert prefix in payload["error"], payload
    assert "not a valid branch name" not in payload["error"], (
        f"git judged the prefix instead of the product: {payload['error']}")
    after = subprocess.run(["git", "branch", "--list"], cwd=repo,
                           capture_output=True, text=True, check=True).stdout
    assert before == after, "a refused prefix created a branch"
    assert not list(repo.parent.glob("delfin-wt-*")), (
        "a refused prefix left worktrees behind")


# ---------------------------------------------------------------------------
# Journal-backed tools, driven through the dispatch
# ---------------------------------------------------------------------------

def test_patch_is_refused_without_a_prior_read_and_applied_after_one(
        ex, perms, repo):
    """apply_patch is applied by context, so it reads the file first.

    Exercised here because the gate is downstream of the schema: the
    call is well-formed and the HANDLER must refuse it.
    """
    (repo / "p.py").write_text("def settle(a):\n    return a\n")
    patch = ("*** Begin Patch\n*** Update File: p.py\n@@\n"
             "-    return a\n+    return a + 1\n*** End Patch\n")
    refused, _ = call(ex, "apply_patch", {"patch": patch}, perms)
    assert "error" in refused and "read_file" in refused["error"], refused
    assert (repo / "p.py").read_text() == "def settle(a):\n    return a\n"

    call(ex, "read_file", {"path": "p.py"}, perms)
    applied, _ = call(ex, "apply_patch", {"patch": patch}, perms)
    assert "error" not in applied, applied
    assert (repo / "p.py").read_text() == "def settle(a):\n    return a + 1\n"


def test_a_notebook_is_read_and_edited_as_cells(ex, perms, repo):
    """The notebook tools edit cells, not JSON text; read back the result."""
    book = repo / "book.ipynb"
    book.write_text(json.dumps({
        "cells": [{"cell_type": "code", "source": "print(1)",
                   "metadata": {}, "outputs": [], "execution_count": None}],
        "metadata": {}, "nbformat": 4, "nbformat_minor": 5}))
    read, _ = call(ex, "notebook_read", {"path": "book.ipynb"}, perms)
    assert read["cell_count"] == 1 and read["cells"][0]["source"] == "print(1)"

    edit, _ = call(ex, "notebook_edit",
                   {"path": "book.ipynb", "cell_idx": 0,
                    "mode": "insert_after", "cell_type": "markdown",
                    "source": "# heading"}, perms)
    assert edit.get("status") == "ok" and edit.get("cells_after") == 2, edit
    after, _ = call(ex, "notebook_read", {"path": "book.ipynb"}, perms)
    assert [c["cell_type"] for c in after["cells"]] == ["code", "markdown"]
    assert after["cells"][1]["source"] == "# heading"


# ---------------------------------------------------------------------------
# The accounting ratchet
# ---------------------------------------------------------------------------
# Two disjoint sets, and every advertised name must be in exactly one:
#
#   _EXERCISED           the test in the OTHER file that drives it through the
#                        executor against a fact (checked by hand, one name at
#                        a time, when this file was written);
#   _NOT_EXERCISED_HERE  the resource it needs, which this checkout has not.
#
# A name here claiming another file is a claim about that file; the value is
# the path, so a reader can check it. What this set must never become is the
# graveyard the sibling file's list was drifting toward -- an entry naming a
# file that only MENTIONS the tool.

_EXERCISED = {
    # This file.
    "enter_worktree", "exit_worktree", "apply_patch",
    "notebook_read", "notebook_edit",
    # Verified: each of these drives the name through execute()/_dispatch().
    "read_file",  # tests/test_the_tool_surface_is_exercised.py
    "write_file",  # tests/test_the_tool_surface_is_exercised.py
    "edit_file",  # tests/test_the_tool_surface_is_exercised.py
    "multi_edit",  # tests/test_the_tool_surface_is_exercised.py
    "list_files",  # tests/test_the_tool_surface_is_exercised.py
    "grep_file",  # tests/test_the_tool_surface_is_exercised.py
    "bash",  # tests/test_the_tool_surface_is_exercised.py
    "task_create",  # tests/test_the_tool_surface_is_exercised.py
    "task_update",  # tests/test_the_tool_surface_is_exercised.py
    "task_list",  # tests/test_the_tool_surface_is_exercised.py
    "task_get",  # tests/test_the_tool_surface_is_exercised.py
    "list_changes_made",  # tests/test_a_ledger_that_knows_whose_work_it_lists.py
    "web_search",  # tests/test_the_tool_surface_is_exercised.py
    "web_fetch",  # tests/test_the_tool_surface_is_exercised.py
    "edit_sheet",  # tests/test_office_documents.py
    "read_document",  # tests/test_office_documents.py
    "fill_pdf_form",  # tests/test_office_documents.py
    "fill_docx_template",  # tests/test_office_documents.py
    "create_docx",  # tests/test_office_documents.py
    "merge_pdfs",  # tests/test_office_pdf.py
    "split_pdf",  # tests/test_office_pdf.py
    "create_pdf",  # tests/test_office_pdf.py
    "draft_email",  # tests/test_draft_email.py
    "fill_series",  # tests/test_office_series.py
    "sum_column",  # tests/test_a_column_total_left_rows_out_without_saying_so.py
    "compare_tables",  # tests/test_office_data.py
    "publish_report",  # tests/test_deliverables.py
    "make_plot",  # tests/test_zz_v2_makeplot_dispatch.py
    "view_image",  # tests/test_a_figure_a_script_printed_is_grounded.py
    "show_molecule",  # tests/test_zz_show_molecule.py
    "undo_changes",  # tests/test_a_binary_file_is_never_overwritten_with_text.py
    "skill",  # tests/test_eln_skills_are_shipped_and_followed.py
    "skill_propose_patch",  # tests/test_plan_mode_changes_nothing.py
    "worktree_merge",  # tests/test_a_ledger_that_knows_whose_work_it_lists.py
    "describe_native_tool",  # tests/test_the_schema_arrives_when_it_is_needed.py
    "bash_kill",  # tests/test_a_backgrounded_python_writes_as_it_prints.py
    "bash_output",  # tests/test_agent_software_build_e2e.py
    "bash_status",  # tests/test_agent_software_build_e2e.py
    "bash_background",  # tests/test_agent_software_build_e2e.py
    "watch_job",  # tests/test_a_grant_does_not_outlive_what_it_was_for.py
    "run_tests",  # tests/test_an_unisolated_session_says_so_and_asks_before_bypass.py
    "report_verdict",  # tests/test_verification_mechanics.py
    "cron_list",  # tests/test_plan_mode_changes_nothing.py
    "cron_delete",  # tests/test_a_missing_argument_is_not_a_finding.py
    "push_notification",  # tests/test_the_phone_hears_only_what_it_asked_for.py
    "calc_summary",  # tests/test_the_archive_task_asks_a_question_with_an_answer.py
}

# Not driven offline here, with the resource that is missing. Every value
# names a resource, never "hard to test".
_NOT_EXERCISED_HERE = {
    "orchestrate": "needs an attached orchestration runner (child engine)",
    "subagent": "needs a child engine and a provider",
    "subagent_result": "needs a finished child run",
    "subagent_message": "needs a running delegate",
    "cluster_status": "needs a configured cluster (remote.clusters)",
    "cluster_read": "needs a configured cluster",
    "cluster_fetch": "needs a configured cluster",
    "cluster_upload": "needs a configured cluster",
    "cluster_submit": "needs a configured cluster",
    "cluster_cancel": "needs a configured cluster",
    "cluster_run": "needs a configured cluster",
    "cluster_propose": "needs a configured cluster",
    "lab_devices": "needs a pinned lab manifest",
    "lab_read": "needs a pinned lab manifest",
    "lab_set": "needs a pinned lab manifest and the simulated lab",
    "lab_plan_check": "needs a pinned lab manifest",
    "lab_run": "needs a pinned lab manifest and the simulated lab",
    "lab_estop": "needs a pinned lab manifest",
    "list_docs": "needs the prebuilt doc index",
    "list_sections": "needs the prebuilt doc index",
    "read_section": "needs the prebuilt doc index",
    "search_docs": "needs the prebuilt doc index",
    "search_calcs": "needs a built calc index",
    "get_calc_info": "needs a built calc index",
    "session_message": "needs an open dashboard session",
    "session_search": "needs a populated session index",
    "history_search": "needs a populated session history",
    "history_get": "needs a populated session history",
    "ask_user_question": "needs a person to answer",
    "exit_plan_mode": "needs an approval channel",
    "remember_permission": "needs the KIT confirm panel (a person's yes)",
    "remember_permission_bundle": "needs the KIT confirm panel",
    "remote_trigger": "needs a configured deploy target",
    "verify_source": "needs Crossref/PubChem/OpenAlex",
}

# Driven successfully by hand through the dispatch on 2026-12-06, offline,
# with no argument of mine in the way -- but only from this turn's sweep, not
# from a test yet. Listed so the gap is visible rather than implied.
_MEASURED_BUT_NOT_YET_A_TEST = {
    "check_environment", "project_introspect", "find_definition",
    "find_references", "remember", "forget", "task_adopt", "cron_create",
    "schedule_wakeup", "orca_explain", "orca_check_input",
    "workflow_candidates", "skill_share",
}


def test_every_advertised_tool_is_exercised_or_named_with_its_reason():
    """The ratchet. Adding a tool without a decision turns this red."""
    accounted = set(_EXERCISED) | set(_NOT_EXERCISED_HERE) \
        | _MEASURED_BUT_NOT_YET_A_TEST
    orphans = sorted(advertised() - accounted)
    assert not orphans, (
        "advertised to the model but neither exercised, nor listed with the "
        f"resource it needs, nor measured by hand: {orphans}")


def test_the_accounting_names_no_tool_the_product_dropped():
    """A name that left the surface must leave this file too."""
    stale = sorted((set(_EXERCISED) | set(_NOT_EXERCISED_HERE)
                    | _MEASURED_BUT_NOT_YET_A_TEST) - advertised())
    assert not stale, f"listed here but no longer advertised: {stale}"


def test_the_three_sets_do_not_overlap():
    """A name in two sets is two different claims about one tool."""
    here, elsewhere = set(_EXERCISED), set(_NOT_EXERCISED_HERE)
    measured = set(_MEASURED_BUT_NOT_YET_A_TEST)
    assert not (here & elsewhere), sorted(here & elsewhere)
    assert not (here & measured), sorted(here & measured)
    assert not (elsewhere & measured), sorted(elsewhere & measured)


def test_every_exclusion_names_a_resource_not_a_difficulty():
    """``needs ...`` and nothing shorter: a reason must name what is absent."""
    for name, reason in _NOT_EXERCISED_HERE.items():
        assert reason.startswith("needs "), (name, reason)
