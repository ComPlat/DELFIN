"""A third-party MCP package is checked against known-bad releases BEFORE it spawns.

Input: the real launch path — ``MCPServer.list_tools()`` (which reaches
``initialize`` → ``start`` → the spawn) — for a server whose command is
an executable named ``npx`` (a local stand-in that answers JSON-RPC and
marks its own start in a file), configured to load a fixture package.
The OSV endpoint and the registry date lookups are a local HTTP server
on 127.0.0.1 that only this test talks to: the real network is never
used, and the OSV answer is whatever the test plants.

Output: whether a process was spawned at all (the stand-in writes a
marker when it runs — a refusal must leave no marker), what
``last_error`` the server recorded, and the record written to the audit
log.

Semantics under test. On ``origin/main`` the refusal tests are RED
BEHAVIOURALLY — the preflight exists nowhere on that tree, so the
malicious fixture is spawned, answers with its tool, and no audit line
is written; the failure message is the behaviour, not an import error.
The spawn tests (clean answer, floor 0, off switch) are the
control-pair and pass on both trees — together they say the check
fires where it should and stays out where it should not.

* an OSV answer with ``MAL-2025-0001`` refuses: no process is spawned,
  the refusal names the advisory id, and an audit record is written
  under decision ``denied``;
* a clean answer spawns;
* an OSV outage on a launch with no digest pin refuses (fail closed);
  the same outage for a server the digest-pin store already vouches for
  spawns with a warning that names the outage;
* a release younger than the age floor refuses; an older one spawns;
* a launch naming no version, or a range, cannot be checked and refuses;
* only an ``agent.mcp_preflight_allow`` entry in the person's settings
  lets a known-bad package start, and that too is audited;
* the only bytes that leave DELFIN are the package coordinates.

The control — a ``python -c`` server with no registry package, which
spawns on both trees — lives in
``tests/test_a_registry_free_mcp_server_still_spawns.py``, in a file
that imports only ``mcp_client``, so it runs unchanged on a base tree
with no preflight.
"""
from __future__ import annotations

import json

import pytest

from _mcp_preflight_support import (
    PKG_MAL, PKG_OLD, PKG_YOUNG, audit_lines, make_npx, private_home,
    serve_registries,
)
from delfin.agent import mcp_client as M

#: ``mcp_preflight`` is imported inside the two unit tests that name it
#: directly, so THIS file also runs on a tree without it: there the
#: refusal tests fail on behaviour (the package spawns), which is the
#: red that names the reason, not a collection error.


@pytest.fixture
def fake_registries():
    yield from serve_registries()


@pytest.fixture
def home(tmp_path, monkeypatch, fake_registries):
    """This file pins the ENFORCE mode: every refusal below is what
    ``mcp_preflight = "enforce"`` does. The default (``"warn"``) and its
    always-refused advisories are pinned in
    ``tests/test_the_mcp_preflight_warns_by_default.py``."""
    ctx = private_home(tmp_path, monkeypatch, fake_registries)
    base = ctx.configure

    def configure(**agent) -> None:
        agent.setdefault("mcp_preflight", "enforce")
        base(**agent)

    ctx.configure = configure
    configure()
    return ctx


@pytest.fixture
def npx(tmp_path, home):
    return make_npx(tmp_path, home.marker)


def _server(npx_cmd: str, args: list[str], name: str = "fixture"):
    return M.MCPServer(name=name, command=npx_cmd, args=args)


def test_a_malicious_release_is_refused_and_never_spawns(home, npx):
    """The acceptance case: MAL-2025-0001 means no process, named id, audit."""
    home.answers.vulns[PKG_MAL] = [{"id": "MAL-2025-0001",
                                    "affected": [{"versions": ["1.0.0"]}]}]
    srv = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"])

    tools = srv.list_tools()          # the product path that used to spawn

    assert tools == [], "the malicious package answered with tools"
    assert srv.proc is None, "a process handle exists"
    assert not home.marker.exists(), "the package was spawned anyway"
    assert "MAL-2025-0001" in srv.last_error
    assert "known-malicious" in srv.last_error, \
        "the refusal did not name the malicious series"
    assert "delfin-preflight-fixture-mal" in srv.last_error
    records = audit_lines(home.home)
    assert records, "no audit record was written"
    assert records[-1]["decision"] == "denied"
    assert records[-1]["kind"] == "malicious"
    assert "MAL-2025-0001" in json.dumps(records[-1])


def test_a_non_malicious_advisory_on_the_version_is_also_refused(home, npx):
    """A query by version answers "which advisories affect THIS release";
    a GHSA (not a MAL-) covering the pinned version is still refused
    before spawn, naming its id — malware is the worst case, not the
    only case.
    """
    home.answers.vulns[PKG_OLD] = [{"id": "GHSA-xxxx-yyyy-zzzz",
                                    "affected": [{"versions": ["1.0.0"]}]}]
    home.answers.ages[PKG_OLD] = 48.0
    srv = _server(npx, ["-y", f"{PKG_OLD}@1.0.0"])

    tools = srv.list_tools()

    assert tools == []
    assert not home.marker.exists()
    assert "GHSA-xxxx-yyyy-zzzz" in srv.last_error
    assert audit_lines(home.home)[-1]["kind"] == "advisory"


def test_a_clean_answer_spawns_and_lists_its_tools(home, npx):
    home.answers.ages[PKG_OLD] = 48.0
    srv = _server(npx, ["-y", f"{PKG_OLD}@1.0.0"])

    tools = srv.list_tools()

    assert [t.name for t in tools] == ["echo"], srv.last_error
    assert home.marker.exists(), "the clean package never started"
    assert srv.last_error == ""
    assert audit_lines(home.home) == [], "a clean spawn wrote a refusal"


def test_an_osv_outage_refuses_an_unpinned_launch(home, npx):
    """Fail closed: an unreachable reputation service is not a way past."""
    home.answers.ages[PKG_OLD] = 48.0
    home.answers.osv_dead = True
    srv = _server(npx, ["-y", f"{PKG_OLD}@1.0.0"])

    tools = srv.list_tools()

    assert tools == []
    assert not home.marker.exists()
    assert "refus" in srv.last_error.lower()
    assert audit_lines(home.home)[-1]["decision"] == "denied"


def test_an_osv_outage_warns_for_a_digest_pinned_server(home, npx):
    """The pin the person already accepted downgrades the outage to a
    warning that names the outage — and the warning is recorded."""
    home.answers.ages[PKG_OLD] = 48.0
    srv = _server(npx, ["-y", f"{PKG_OLD}@1.0.0"], name="pinned-one")
    # The person has used this server before: its tool digests are pinned.
    key = M.server_key("pinned-one", srv)
    M.pin_accept(key, "echo", "0" * 64)
    assert (M._pins_now().get(key) or {}).get("tools"), "pin not recorded"
    home.answers.osv_dead = True

    tools = srv.list_tools()

    assert [t.name for t in tools] == ["echo"], srv.last_error
    assert home.marker.exists(), "a pinned server was withheld by the outage"
    records = audit_lines(home.home)
    assert records and records[-1]["kind"] == "outage", json.dumps(records)
    reason = records[-1]["reason"].lower()
    assert "could not reach" in reason or "unreachable" in reason, reason


def test_a_release_younger_than_the_floor_is_refused(home, npx):
    home.answers.ages[PKG_YOUNG] = 1.0     # one hour old, floor is 24
    srv = _server(npx, ["-y", f"{PKG_YOUNG}@1.0.0"])

    tools = srv.list_tools()

    assert tools == []
    assert not home.marker.exists()
    assert "age" in srv.last_error or "too new" in srv.last_error


def test_the_age_floor_is_the_persons_setting(home, npx):
    """A 1-hour-old release spawns when the person set the floor to 0:
    the floor read is the setting, not a hard-coded verdict."""
    home.configure(**{"mcp_preflight_min_age_hours": 0})
    home.answers.ages[PKG_YOUNG] = 1.0
    srv = _server(npx, ["-y", f"{PKG_YOUNG}@1.0.0"])

    tools = srv.list_tools()

    assert [t.name for t in tools] == ["echo"], srv.last_error


def test_a_launch_naming_no_version_is_refused_without_a_query(home, npx):
    """"npx -y pkg" tracks the newest release: unchecked, so refused, and
    nothing is asked of the registries for a token that names no release."""
    home.answers.ages[PKG_OLD] = 48.0
    before = len(home.answers.seen)
    srv = _server(npx, ["-y", PKG_OLD])

    tools = srv.list_tools()

    assert tools == []
    assert not home.marker.exists()
    assert "version" in srv.last_error
    assert len(home.answers.seen) == before, "a versionless launch was queried"


def test_a_version_range_is_refused_as_unpinned(home, npx):
    home.answers.ages[PKG_OLD] = 48.0
    srv = _server(npx, ["-y", f"{PKG_OLD}@^1.0.0"])

    tools = srv.list_tools()

    assert tools == []
    assert not home.marker.exists()
    assert "unpinned" in srv.last_error or "range" in srv.last_error


def test_only_a_person_written_allow_entry_lets_it_through(home, npx):
    """The settings allow-list admits the known-bad fixture, audited as
    the person's decision; an entry naming a different package does not."""
    home.answers.vulns[PKG_MAL] = [{"id": "MAL-2025-0001",
                                    "affected": [{"versions": ["1.0.0"]}]}]
    home.configure(**{"mcp_preflight_allow": [f"npm:{PKG_MAL}"]})
    srv = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"])

    tools = srv.list_tools()

    assert [t.name for t in tools] == ["echo"], srv.last_error
    records = audit_lines(home.home)
    assert records and records[-1]["decision"] == "allowed_by_person"

    home.configure(**{"mcp_preflight_allow": ["npm:some-other-package"]})
    other = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"], name="second")
    assert other.list_tools() == [], "an entry for another package admitted it"


def test_no_package_is_allowed_without_a_written_entry(home, npx):
    """A known-bad release of an ordinary-named package is refused when
    the settings carry no allow-list at all: the module ships no default
    entry, and no name is admitted by anything but a line the person
    wrote. (Guards against an allow-list widened by a default.)"""
    home.answers.vulns["pkg"] = [{"id": "MAL-2025-0009",
                                  "affected": [{"versions": ["1.0.0"]}]}]
    srv = _server(npx, ["-y", "pkg@1.0.0"])

    tools = srv.list_tools()

    assert tools == []
    assert not home.marker.exists()
    assert "MAL-2025-0009" in srv.last_error


def test_a_query_carries_only_the_package_coordinates(home, npx):
    """Nothing about the user or the machine is sent: the body names the
    ecosystem, the package and the version, and no path of this HOME or
    workspace appears anywhere in what the fake services received."""
    home.answers.ages[PKG_OLD] = 48.0
    srv = _server(npx, ["-y", f"{PKG_OLD}@1.0.0"])
    assert srv.list_tools()

    bodies = [text for _kind, text in home.answers.seen]
    assert bodies, "the fake services saw no request at all"
    osvs = [b for b in bodies if b.startswith("{")]
    assert osvs, "no OSV query was sent"
    payload = json.loads(osvs[0])
    assert payload == {"package": {"name": PKG_OLD, "ecosystem": "npm"},
                       "version": "1.0.0"}
    joined = "\n".join(bodies)
    for leak in (str(home.home), str(home.marker), "spawned.marker"):
        assert leak not in joined, f"{leak} left DELFIN in a query"


def test_a_verdict_is_cached_for_its_ttl(home, npx):
    """The second launch does not pay the network again — and the cached
    refusal keeps refusing after the fake would answer differently."""
    home.answers.vulns[PKG_MAL] = [{"id": "MAL-2025-0001",
                                    "affected": [{"versions": ["1.0.0"]}]}]
    first = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"])
    assert first.list_tools() == []
    asked = len(home.answers.seen)
    assert asked >= 1

    home.answers.vulns[PKG_MAL] = []      # the service "cleans up"
    second = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"], name="again")
    assert second.list_tools() == [], "the cached refusal was forgotten"
    assert len(home.answers.seen) == asked, "the cached verdict was re-queried"


def test_the_off_switch_is_the_persons(home, npx, monkeypatch):
    """agent.mcp_preflight = "off" (here: its per-process form) is the one
    switch that starts a known-bad package — and the refusal path
    otherwise holds, which the mutation of this line would show."""
    home.answers.vulns[PKG_MAL] = [{"id": "MAL-2025-0001",
                                    "affected": [{"versions": ["1.0.0"]}]}]
    monkeypatch.setenv("DELFIN_MCP_PREFLIGHT", "off")
    srv = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"])

    assert [t.name for t in srv.list_tools()] == ["echo"]
    assert not audit_lines(home.home), "a disabled check wrote a refusal"


@pytest.mark.parametrize("command,args,eco,name,version", [
    ("npx", ["-y", "@scope/pkg@2.3.4"], "npm", "@scope/pkg", "2.3.4"),
    ("npx", ["-p", "pkg-a@1.2.3", "mcp-server"], "npm", "pkg-a", "1.2.3"),
    ("uvx", ["mcp-server@0.9.1"], "PyPI", "mcp-server", "0.9.1"),
    ("uvx", ["--from", "mcp-server[extra]==0.9.1", "mcp-server"],
     "PyPI", "mcp-server", "0.9.1"),
    ("pipx", ["run", "mcp-server==0.9.1"], "PyPI", "mcp-server", "0.9.1"),
    ("npx.cmd", ["-y", "pkg@1.0.0"], "npm", "pkg", "1.0.0"),
    ("/usr/bin/uvx.exe", ["pkg@0.1.0"], "PyPI", "pkg", "0.1.0"),
    # One-token carriers: the package after ``=``, not the next positional.
    ("npx", ["--package=evil-pkg@6.6.6", "tool"], "npm", "evil-pkg", "6.6.6"),
    ("npx", ["-y", "--package=@scope/srv@1.2.3"], "npm", "@scope/srv", "1.2.3"),
    ("npx", ["-p=evil@6.6.6"], "npm", "evil", "6.6.6"),
    ("uvx", ["--from=evil@1.0.0", "evil-cli"], "PyPI", "evil", "1.0.0"),
    ("uvx", ["--from=mcp-server[extra]==0.9.1", "mcp-server"],
     "PyPI", "mcp-server", "0.9.1"),
    ("pipx", ["run", "--from=pkg==2.0.0", "app"], "PyPI", "pkg", "2.0.0"),
])
def test_the_package_the_launch_names_is_the_package_checked(
        command, args, eco, name, version):
    """The coordinates sent are the ones the launch line carries — a
    scoped name, a -p/--from carrier, a pipx subcommand."""
    from delfin.agent import mcp_preflight as PF
    ref = PF.package_ref(command, args)
    assert ref is not None
    assert (ref.ecosystem, ref.name, ref.version) == (eco, name, version)


@pytest.mark.parametrize("command,args", [
    ("uvx", []),
    ("pipx", ["install", "pkg"]),
    ("npx", ["--package="]),
])
def test_a_runner_naming_no_package_is_no_package(command, args):
    from delfin.agent import mcp_preflight as PF
    assert PF.package_ref(command, args) is None

def test_an_explicit_settings_section_is_read_not_the_home_file(home):
    """``preflight_enabled`` reads the section it is handed, and reads the
    person's settings file only when handed none."""
    from delfin.agent import mcp_preflight as PF
    home.configure(mcp_preflight="on")
    assert PF.preflight_enabled({"mcp_preflight": "off"}) is False
    assert PF.preflight_enabled({}) is True
    home.configure(mcp_preflight="off")
    assert PF.preflight_enabled() is False
    assert PF.preflight_enabled({"mcp_preflight": "on"}) is True

def test_an_empty_version_is_not_a_pin():
    """A release named with no version text is unpinned, never a pin."""
    from delfin.agent import mcp_preflight as PF
    assert PF.PackageRef("npm", "pkg", "").pinned is False

def test_a_digest_version_is_a_pin():
    """A commit digest names immutable bytes, so it counts as a pin."""
    from delfin.agent import mcp_preflight as PF
    assert PF.PackageRef("npm", "pkg", "0" * 40).pinned is True

def test_pipx_with_no_tokens_names_no_package():
    """A bare ``pipx`` names no registry package and does not raise."""
    from delfin.agent import mcp_preflight as PF
    assert PF.package_ref("pipx", []) is None

def test_pipx_with_only_a_flag_names_no_package():
    """``pipx -v`` has no subcommand and no package; it must not raise."""
    from delfin.agent import mcp_preflight as PF
    assert PF.package_ref("pipx", ["-v"]) is None

@pytest.mark.parametrize("command,args", [
    ("npx", ["-p"]),
    ("uvx", ["--from"]),
])
def test_a_carry_flag_with_no_package_names_no_package(command, args):
    """A carrier flag with no value after it names nothing and must not
    read past the end of the argument list."""
    from delfin.agent import mcp_preflight as PF
    assert PF.package_ref(command, args) is None

@pytest.mark.parametrize("command,args", [
    ("npx", ["-y", "--package"]),
    ("uvx", ["-p"]),
])
def test_a_carry_flag_at_the_end_of_the_args_is_read_bounded(command, args):
    """The same carrier flag at the very end of the argument list is bounded
    by ``idx + 1 < len(tokens)``, not ``<=``."""
    from delfin.agent import mcp_preflight as PF
    assert PF.package_ref(command, args) is None
