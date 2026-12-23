"""The lab specialist enters its runs in the ELN, and approves nothing.

Also holds ``docs/design/eln-coverage.md`` to the route table: every route
of a row that says "Works" is one the client may use, every route of a row
that says "Closed" is absent, person-only or named as kept shut, and every
other row says "Possible".
"""
import re
from pathlib import Path

import pytest

from delfin.agent import api_client as ac
from delfin.lab import eln_routes

DOC = Path(__file__).resolve().parents[1] / "docs/design/eln-coverage.md"
ROLE = "lab-specialist"


@pytest.mark.parametrize("tool", [
    "eln_find", "eln_search", "eln_read", "eln_files", "eln_pending",
    "eln_change", "eln_attach", "eln_send", "eln_upload_run"])
def test_the_lab_role_has_the_notebook_tool(tool):
    from delfin.ops_server import server
    assert not ac._tool_denied_for_role(ROLE, f"mcp__delfin-ops__{tool}")
    assert callable(getattr(server, f"tool_{tool}"))


@pytest.mark.parametrize("tool", ["mcp__delfin-ops__eln_approve",
                                  "mcp__delfin-ops__eln_download", "bash",
                                  "write_file", "lab_set"])
def test_the_lab_role_got_nothing_else(tool):
    assert ac._tool_denied_for_role(ROLE, tool)


def test_a_write_of_the_lab_role_is_still_asked_about(tmp_path):
    perms = ac.KitToolPermissions(workspace=tmp_path, mode="default")
    perms.agent_role = ROLE
    perms.confirm_callback = None
    for tool in ("eln_change", "eln_attach", "eln_upload_run"):
        assert ac._mcp_call_refusal(f"mcp__delfin-ops__{tool}", {}, perms)


def _rows():
    for line in DOC.read_text(encoding="utf-8").splitlines():
        cells = [c.strip() for c in line.strip("| ").split(" | ")]
        if line.startswith("| ") and len(cells) == 3 and cells[1] != "State":
            yield cells[0], cells[1], re.findall(
                r"`(GET|POST|PUT|PATCH|DELETE) ([^`]+)`", cells[2])


def _row(verb, path):
    return eln_routes.match_route(
        verb, "/api/v1" + re.sub(r":\w+", "7", path))


def test_the_coverage_table_agrees_with_the_route_table():
    rows = list(_rows())
    assert len(rows) > 30
    for what, state, routes in rows:
        if state in ("Works", "Works, not yet on a server"):
            for verb, path in routes:
                got = _row(verb, path)
                assert got is not None and not got.person_only, (what, path)
        elif state.startswith("Closed"):
            for verb, path in routes:
                got = _row(verb, path)
                assert (got is None or got.person_only
                        or path == "/reactions/:id"), (what, path)
        else:
            assert state == "Possible", (what, state)
