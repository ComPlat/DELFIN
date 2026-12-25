"""Every package launcher an MCP server line can use reaches the preflight.

Input: MCP launch lines (command + args) in every launcher spelling a
registry package can be started by -- ``bunx``, ``pnpm dlx``, ``yarn
dlx``, ``npm exec``/``npm x``, ``bun x``, ``uv tool run``, their
Windows ``.cmd``/``.exe`` forms and absolute paths, and the same runners
behind ``env`` and a POSIX shell's ``-c`` string -- plus wrappers the
parser does not know. The verdicts come from ``decide`` against the
local fake OSV/registry services of ``_mcp_preflight_support``; the
spawn cases go through the real launch path (``MCPServer.list_tools``)
with a stand-in ``npx`` and its start marker.

Output: the verdict kind and allow flag, whether the stand-in spawned,
and the audit record.

Semantics under test. On ``origin/main`` the parser knew only
``npx``/``uvx``/``pipx``, so each new form came back as "not a
package" and started unchecked: every table row is RED there because
the unpinned line is ALLOWED (kind ``not_a_package``) instead of
refused, and every unknown-wrapper row is red because the wrapper reads
as "not a package". On the branch an unpinned line is refused
(``no_version``), the same line pinned to an old release is ``clean``,
and a line the parser cannot see through is never "not a package":
``decide`` refuses it as ``unresolved_launcher`` (warned and started in
warn mode, like every other non-advisory verdict).

Controls, green on both trees: a plain ``npx`` line keeps its verdicts,
and lines naming no runner at all stay ``not_a_package``.
"""
from __future__ import annotations

import random
import shlex
import sys

import pytest

from _mcp_preflight_support import (
    PKG_OLD, Answers, audit_lines, make_npx, private_home, serve_registries,
)
from delfin.agent import mcp_client as M
from delfin.agent import mcp_preflight as PF


@pytest.fixture
def fake_registries():
    yield from serve_registries()


@pytest.fixture
def home(tmp_path, monkeypatch, fake_registries):
    ctx = private_home(tmp_path, monkeypatch, fake_registries)
    ctx.answers.ages[PKG_OLD] = 48.0
    return ctx


@pytest.fixture
def quiet_home(tmp_path, monkeypatch):
    """A private HOME with no registry behind it, for verdicts that must
    be reached without a query (an unreadable line, no package)."""
    return private_home(tmp_path, monkeypatch, Answers())


def _verdict(command: str, args: list[str]) -> PF.Preflight:
    return PF.decide(PF.package_ref(command, args),
                     settings=PF._agent_settings())


#: One row per launcher form: the command and the args, with ``{pkg}``
#: standing for the package token (versionless, then pinned).
LAUNCHERS = [
    ("bunx", ["{pkg}"]),
    ("bunx.exe", ["--bun", "{pkg}"]),
    ("pnpx", ["{pkg}"]),
    ("bun", ["x", "{pkg}"]),
    ("pnpm", ["dlx", "{pkg}"]),
    ("pnpm", ["--package={pkg}", "dlx", "server-bin"]),
    ("pnpm.cmd", ["dlx", "{pkg}"]),
    ("yarn", ["dlx", "{pkg}"]),
    ("yarn", ["dlx", "-p", "{pkg}", "server-bin"]),
    ("npm", ["exec", "--yes", "--", "{pkg}"]),
    ("npm", ["exec", "--package={pkg}", "--", "server-bin"]),
    ("npm", ["x", "-y", "{pkg}"]),
    ("npm", ["--yes", "exec", "{pkg}"]),
    ("C:\\Program Files\\nodejs\\npm.cmd", ["exec", "{pkg}"]),
    ("C:\\Program Files\\nodejs\\npx.cmd", ["-y", "{pkg}"]),
    ("/usr/local/bin/bunx", ["{pkg}"]),
    ("env", ["npx", "-y", "{pkg}"]),
    ("env", ["FOO=1", "BAR=2", "npx", "-y", "{pkg}"]),
    ("/usr/bin/env", ["-i", "-u", "HOME", "--", "bunx", "{pkg}"]),
    ("env", ["--chdir=/srv", "pnpm", "dlx", "{pkg}"]),
    ("sh", ["-c", "npx -y {pkg}"]),
    ("/bin/bash", ["-lc", "exec npx -y '{pkg}'"]),
    ("dash", ["-e", "-c", "FOO=1 /usr/bin/npx {pkg}"]),
    ("env", ["FOO=1", "sh", "-c", "npx -y {pkg}"]),
    ("sh", ["-c", "env FOO=1 npm exec -- {pkg}"]),
    ("sh", ["-c", "\"n\"px -y {pkg}"]),           # quotes removed by sh
    ("npx", ["--package=", "{pkg}"]),           # empty carrier, then pkg
]

PYPI_LAUNCHERS = [
    ("uv", ["tool", "run", "{pkg}"]),
    ("uv.exe", ["tool", "run", "--from", "{pkg}", "server-bin"]),
    ("uvx", ["-p", "3.12", "{pkg}"]),            # -p is --python for uvx
    ("env", ["uvx", "{pkg}"]),
    ("sh", ["-c", "uvx {pkg}"]),
]


def _fill(args: list[str], pkg: str) -> list[str]:
    return [a.replace("{pkg}", pkg) for a in args]


@pytest.mark.parametrize("command,args", LAUNCHERS)
def test_an_npm_launcher_form_is_refused_unpinned_and_passes_pinned(
        home, command, args):
    unpinned = _verdict(command, _fill(args, PKG_OLD))
    assert unpinned.allow is False, (
        f"{command} {args} started unchecked as {unpinned.kind!r}")
    assert unpinned.kind == "no_version"
    pinned = _verdict(command, _fill(args, f"{PKG_OLD}@1.0.0"))
    assert (pinned.allow, pinned.kind) == (True, "clean"), pinned.reason


@pytest.mark.parametrize("command,args", PYPI_LAUNCHERS)
def test_a_pypi_launcher_form_is_refused_unpinned_and_passes_pinned(
        home, command, args):
    unpinned = _verdict(command, _fill(args, PKG_OLD))
    assert unpinned.allow is False, (
        f"{command} {args} started unchecked as {unpinned.kind!r}")
    assert unpinned.kind == "no_version"
    ref = PF.package_ref(command, _fill(args, f"{PKG_OLD}==1.0.0"))
    assert (ref.ecosystem, ref.name, ref.version) == ("PyPI", PKG_OLD,
                                                      "1.0.0")
    pinned = PF.decide(ref, settings=PF._agent_settings())
    assert (pinned.allow, pinned.kind) == (True, "clean"), pinned.reason


#: Lines the parser cannot see through. Each is refused as
#: ``unresolved_launcher`` -- never "not a package" -- whatever version
#: it pins, because the package that really starts is not the one read.
UNREADABLE = [
    ("sh", ["-c", "npx -y {pkg} && true"]),       # compound command
    ("sh", ["-c", "npx -y {pkg}; npx evil"]),
    ("sh", ["-c", "true\nnpx -y {pkg}"]),          # newline separator
    ("sh", ["-c", "$(printf npx) -y {pkg}"]),      # substitution
    ("sh", ["-c", "`printf npx` {pkg}"]),
    ("sh", ["-c", "$RUNNER {pkg}"]),               # expansion
    ("bash", ["-c", "/usr/bin/np[x] {pkg}"]),      # glob
    ("bash", ["-c", "np{x,} {pkg}"]),            # brace expansion
    ("sh", ["-c", "npx {pkg} 'unbalanced"]),
    ("env", ["-S", "npx -y {pkg}"]),               # env re-splits
    ("env", ["--split-string=npx {pkg}"]),
    ("env", ["npm_config_registry=http://127.0.0.1:9", "npx", "{pkg}"]),
    ("env", ["UV_INDEX_URL=http://127.0.0.1:9", "uvx", "{pkg}"]),
    ("npx", ["--registry", "http://127.0.0.1:9", "{pkg}"]),
    ("uvx", ["--index-url=http://127.0.0.1:9", "{pkg}"]),
    ("npx", ["-c", "npx {pkg}"]),                  # npx runs a shell line
    ("npx", ["-p", "{pkg}", "-p", "other-pkg@1.0.0", "server-bin"]),
    ("uvx", ["--with", "other-pkg==1.0.0", "{pkg}"]),
    ("npm", ["--prefix", "/srv", "exec", "{pkg}"]),  # value or command?
    ("cmd", ["/c", "npx -y {pkg}"]),
    ("cmd.exe", ["/C", "npx", "-y", "{pkg}"]),
    ("powershell", ["-Command", "npx -y {pkg}"]),
    ("pwsh.exe", ["-c", "npx {pkg}"]),
    ("cmd", ["/c", "n^px -y {pkg}"]),              # cmd's caret escape
    ("powershell", ["-EncodedCommand", "bgBwAHgAIAB7AHAAawBnAH0A"]),
    ("nice", ["-n", "5", "npx", "-y", "{pkg}"]),   # unknown wrappers
    ("timeout", ["30", "/usr/bin/npx", "{pkg}"]),
    ("script", ["-qc", "npx {pkg}", "/dev/null"]),
    ("busybox", ["sh", "-c", "npx {pkg}"]),
    ("node", ["/usr/lib/node_modules/npm/bin/npx-cli.js", "{pkg}"]),
    ("sh", ["-c", "command npx {pkg}"]),
    ("sh", ["-c", "exec -a srv npx {pkg}"]),
    ("env", ["env", "env", "env", "env", "env", "npx", "{pkg}"]),  # depth
]


@pytest.mark.parametrize("command,args", UNREADABLE)
def test_a_launch_the_parser_cannot_read_is_never_no_package(
        quiet_home, command, args):
    for pkg in (PKG_OLD, f"{PKG_OLD}@1.0.0"):
        verdict = _verdict(command, _fill(args, pkg))
        assert verdict.allow is False, (
            f"{command} {args} read as {verdict.kind!r} and started")
        assert verdict.kind == "unresolved_launcher", verdict.kind


def _runner_forms(pkg: str) -> list[list[str]]:
    return [["npx", "-y", pkg], ["/opt/x/bunx.exe", pkg],
            ["pnpm", "dlx", pkg], ["yarn", "dlx", pkg], ["npm", "x", pkg],
            ["npm", "exec", "--", pkg], ["uvx", pkg], ["bun", "x", pkg],
            ["uv", "tool", "run", pkg], ["pipx", "run", pkg]]


def test_an_unknown_wrapper_is_never_read_as_no_package(quiet_home):
    """Fuzz: a random wrapper name, random option tokens, and any runner
    form behind it -- as separate argv words or as one quoted string --
    is never "not a package", whatever it pins."""
    rng = random.Random(1217)
    alphabet = "abcdefghijklmnopqrstuvwxyz-_"
    known = {"npx", "bunx", "pnpx", "uvx", "pipx", "npm", "pnpm", "yarn",
             "bun", "uv", "env", "sh", "bash", "dash", "zsh", "ksh", "ash",
             "mksh", "cmd", "powershell", "pwsh", "fish", "csh", "tcsh",
             "nu"}
    checked = 0
    for _ in range(400):
        wrapper = "".join(rng.choice(alphabet) for _ in range(rng.randint(2, 9)))
        if wrapper.strip("-_") in known or not wrapper[0].isalpha():
            continue
        opts = [rng.choice(["-n", "5", "--quiet", "-x", "--", "30s"])
                for _ in range(rng.randint(0, 3))]
        pkg = rng.choice([PKG_OLD, f"{PKG_OLD}@1.0.0", f"{PKG_OLD}==1.0.0"])
        runner = rng.choice(_runner_forms(pkg))
        if rng.random() < 0.3:
            runner = [shlex.join(runner)]
        prefix = [rng.choice(["/usr/bin/", "C:\\bin\\", ""]) + wrapper]
        line = prefix + opts + runner
        verdict = _verdict(line[0], line[1:])
        assert verdict.kind == "unresolved_launcher", (line, verdict.kind)
        assert verdict.allow is False
        checked += 1
    assert checked > 300


@pytest.mark.parametrize("command,args", [
    ("python", ["-m", "delfin.ops_server"]),
    (sys.executable, ["-c", "print('x')"]),
    ("node", ["server.js", "--port", "8080"]),
    ("npm", ["start"]),
    ("pipx", ["install", "pkg"]),
    ("sh", ["-c", "python -m server"]),
    ("sh", ["run.sh"]),
    ("env", ["FOO=1", "python", "server.py"]),
    ("env", []),
])
def test_a_line_naming_no_runner_stays_no_package(quiet_home, command,
                                                 args):
    """Control (green on both trees): no runner anywhere, no package."""
    assert PF.package_ref(command, args) is None
    assert _verdict(command, args).kind == "not_a_package"


def test_a_plain_npx_line_keeps_its_verdicts(home):
    """Control (green on both trees)."""
    assert _verdict("npx", ["-y", PKG_OLD]).kind == "no_version"
    assert _verdict("npx", ["-y", f"{PKG_OLD}@1.0.0"]).kind == "clean"


# -- the real launch path ---------------------------------------------------


@pytest.fixture
def npx(tmp_path, home):
    return make_npx(tmp_path, home.marker)


def _env_sh_line(npx_path: str, pkg: str) -> M.MCPServer:
    """``env FOO=1 sh -c "<npx> -y <pkg>"`` -- the nested wrapper form."""
    return M.MCPServer(
        name="wrapped", command="env",
        args=["FOO=1", "sh", "-c", f"{shlex.quote(npx_path)} -y {pkg}"])


def test_env_around_sh_c_is_refused_unpinned_under_enforce(home, npx):
    home.configure(mcp_preflight="enforce")
    srv = _env_sh_line(npx, PKG_OLD)

    assert srv.list_tools() == []
    assert not home.marker.exists(), "the wrapped launch was spawned"
    assert PKG_OLD in srv.last_error
    rec = audit_lines(home.home)[-1]
    assert (rec["decision"], rec["kind"]) == ("denied", "no_version")


def test_env_around_sh_c_starts_when_pinned_and_clean(home, npx):
    home.configure(mcp_preflight="enforce")
    srv = _env_sh_line(npx, f"{PKG_OLD}@1.0.0")

    assert [t.name for t in srv.list_tools()] == ["echo"], srv.last_error
    assert home.marker.exists()
    assert audit_lines(home.home) == []


def test_an_unreadable_wrapper_is_refused_or_warned_never_silent(
        home, npx, tmp_path):
    """A wrapper the parser does not know, around the runner: refused
    under enforce (no spawn), started with a recorded warning under the
    default warn mode -- in neither mode an unaudited start."""
    wrap = tmp_path / "bin" / "wrapper"
    wrap.write_text('#!/bin/sh\nexec "$@"\n', encoding="utf-8")
    wrap.chmod(0o755)
    line = dict(command=str(wrap), args=[npx, "-y", f"{PKG_OLD}@1.0.0"])

    home.configure(mcp_preflight="enforce")
    srv = M.MCPServer(name="unknown-wrapper", **line)
    assert srv.list_tools() == []
    assert not home.marker.exists()
    assert "cannot be read" in srv.last_error
    assert audit_lines(home.home)[-1]["kind"] == "unresolved_launcher"

    home.configure()                    # the shipped default: warn
    srv = M.MCPServer(name="unknown-wrapper", **line)
    assert [t.name for t in srv.list_tools()] == ["echo"], srv.last_error
    rec = audit_lines(home.home)[-1]
    assert (rec["decision"], rec["kind"]) == ("allowed_with_warning",
                                              "unresolved_launcher")
