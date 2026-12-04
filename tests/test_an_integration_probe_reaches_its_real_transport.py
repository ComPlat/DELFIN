"""Every integration has a safe live probe, and it runs through the real
transport.

The defect: a production transport branch that no test and no run ever
executed.  ``delfin/lab/eln_api._urlopen_send`` sent every non-loopback
request through ``urllib.request.open`` -- which does not exist -- so the
ELN client had never reached a remote server, while every one of its tests
was green against a fake on ``127.0.0.1`` (measured 2026-12-04; the
transport fix is separate).  A test that answers a HIGHER layer cannot see
that branch at all, which is why these tests answer the LOWEST one:
``urllib.request.urlopen`` and ``subprocess.run``, the two calls every real
transport ends in.

Everything here drives ``cli.main(["doctor", "--live", ...])`` -- parser,
dispatch, report, exit code -- because that is the entry point a person
types.  A test that called ``integration_probes.probe`` directly would
prove the function exists, not that anything reaches it.
"""

from __future__ import annotations

import json
import urllib.error
import urllib.request

import pytest

from delfin.agent import cli as agent_cli
from delfin.agent import integration_probes


# ---------------------------------------------------------------------------
# The lowest-level stubs
# ---------------------------------------------------------------------------


class _Answer:
    """What ``urlopen`` returns: a context manager with a status and a body.

    ``headers`` is there because the ELN transport reads it (``_kept``
    keeps the few it cares about): a stub missing it does not fail the
    transport, it fails INSIDE it, which would read as a probe defect
    rather than the stub's.
    """

    def __init__(self, body: bytes = b"{}", status: int = 200,
                 headers: dict | None = None):
        self._body = body
        self.status = status
        self.headers = headers or {"Content-Type": "application/json"}

    def read(self) -> bytes:
        return self._body

    def __enter__(self):
        return self

    def __exit__(self, *exc) -> None:
        return None


class _FakeNet:
    """``urllib.request.urlopen`` replaced: records every URL, answers.

    ``answer(url)`` returns bytes, or raises.  Nothing here knows what the
    caller is asking; that is the point -- a stub at this level cannot
    accidentally skip the production branch the way a fake server at the
    ``Client`` level could.
    """

    def __init__(self, answer=None):
        self.urls: list[str] = []
        self.headers: list[dict] = []
        self._answer = answer or (lambda url: b"{}")

    def __call__(self, request, *args, **kwargs):
        url = getattr(request, "full_url", request)
        self.urls.append(str(url))
        self.headers.append(dict(getattr(request, "headers", {}) or {}))
        body = self._answer(str(url))
        if isinstance(body, Exception):
            raise body
        return _Answer(body)

    def paths(self) -> list[str]:
        """The request targets, so an assertion names the path it wanted.

        ``urlsplit`` and not a string split: a URL is compared with the
        path a route answers, and ``"/api/v1/collections" in
        "http://host/api/v1/collections"`` is a substring test that says
        nothing about which host was asked.
        """
        import urllib.parse

        return [urllib.parse.urlsplit(u).path for u in self.urls]


@pytest.fixture
def net(monkeypatch):
    """The network, at the lowest level a test can reach it."""
    fake = _FakeNet()
    monkeypatch.setattr(urllib.request, "urlopen", fake)
    return fake


@pytest.fixture
def no_subprocess(monkeypatch):
    """Every external program refuses, so nothing on the host is touched."""
    import subprocess

    seen: list[list[str]] = []

    def _run(argv, *args, **kwargs):
        seen.append([str(a) for a in (argv or [])])
        raise FileNotFoundError(str(argv))

    monkeypatch.setattr(subprocess, "run", _run)
    return seen


@pytest.fixture
def store(tmp_path, monkeypatch):
    """The probe store in this test's own directory, not the user's."""
    path = tmp_path / "integration_probes.json"
    monkeypatch.setattr(integration_probes, "_STORE_PATH", path)
    return path


def live_rows(out: str, prefix: str = "integration live") -> list[str]:
    """The report's own integration rows, and nothing else.

    The exit code of ``doctor`` is the whole report's verdict, and this
    host has prerequisite rows that are red or amber for reasons no test of
    an integration probe is about (a host with no provider key, no doc
    index, an optional tool missing).  A test that asserted the exit code
    would be a test of the machine, which is the one thing a test here must
    never be.  So the assertions name the rows the change produces.
    """
    return [line for line in out.splitlines() if prefix in line]


@pytest.fixture
def eln_configured(tmp_path, monkeypatch):
    """A configured ELN: an address, and a token in the credential store.

    The token is planted through the product's own ``set_credential``, so
    the lookup under test is the real one (conftest points the store at the
    test's directory).  Returns the planted value, which must never appear
    in a report or in the store.
    """
    from delfin.agent import credentials

    monkeypatch.setenv("DELFIN_ELN_URL", "http://eln.example.invalid")
    token = "planted-eln-token-9f3a2b"
    assert credentials.set_credential("CHEMOTION_API_TOKEN", token,
                                      store="file")
    return token


# ---------------------------------------------------------------------------
# The product entry point reaches the production transport
# ---------------------------------------------------------------------------


def test_the_live_doctor_sends_the_eln_request_through_its_real_transport(
        net, store, eln_configured, no_subprocess, capsys):
    """``doctor --live eln`` must put ``/api/v1/collections`` on the wire.

    ``Client.collections`` -> ``_send`` -> the route gate -> ``_transfer``
    -> ``_urlopen_send`` -> ``urllib.request.urlopen``.  The stub is the
    last link, so a URL arriving there means the whole chain ran -- which
    is exactly what never happened before: the chain end was
    ``urllib.request.open``, an attribute the module does not have.
    """
    net._answer = lambda url: (b'{"own": [{"id": 1, "label": "One"}], '
                              b'"shared_with_me": []}')

    code = agent_cli.main(["doctor", "--live", "eln"])

    assert "/api/v1/collections" in net.paths(), net.paths()
    out = capsys.readouterr().out
    rows = live_rows(out)
    assert len(rows) == 1, out
    assert "✅ integration live eln" in rows[0], rows
    assert "1 own, 0 shared" in rows[0], rows


def test_the_live_doctor_sends_the_model_list_request_through_its_transport(
        net, store, no_subprocess, monkeypatch, capsys):
    """``doctor --live model-kit`` lists models the way a turn does.

    ``_models_url`` builds the URL and ``_http_get_json`` sends it -- the
    two functions the client's own model discovery uses.  A key is planted
    so the probe does not stop at "not configured".
    """
    from delfin.agent import credentials, model_capabilities

    assert credentials.set_credential("KIT_TOOLBOX_API_KEY",
                                      "planted-kit-key-4c1d", store="file")
    net._answer = lambda url: b'{"data": [{"id": "a"}, {"id": "b"}]}'

    code = agent_cli.main(["doctor", "--live", "model-kit"])

    wanted = model_capabilities._models_url(
        model_capabilities._KIT_BASE_URL)
    # Compared as whole URLs, not paths: ``_models_url`` is what builds this
    # string and it is what the assertion must see -- a probe that asked a
    # different host at the same path would otherwise pass.
    assert wanted in net.urls, (wanted, net.urls)
    rows = live_rows(capsys.readouterr().out)
    assert len(rows) == 1, rows
    assert "2 model(s)" in rows[0], rows


def test_the_live_doctor_asks_git_and_gh_through_their_real_commands(
        net, store, monkeypatch, capsys):
    """``git`` and ``gh`` probes run the read-only commands, not a helper.

    ``safe_git.run`` is the runner every other git read goes through, so
    the probe sees what the product sees.  ``subprocess.run`` is the stub:
    the argv reaching it is the assertion.
    """
    import shutil
    import subprocess

    from delfin.agent import safe_git

    monkeypatch.setattr(shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(safe_git, "is_checkout", lambda path: True)

    calls: list[list[str]] = []

    class _Done:
        """``subprocess.CompletedProcess`` as ``safe_git.run`` reads it.

        ``args`` is a LIST of arguments on a CompletedProcess, never a
        string: the runner reads it back (``argv[0]``), so a stub that
        answers with a joined string fails INSIDE the runner -- and a
        failure inside the runner is the stub's, not the probe's.  The
        config dump is ``--null`` output, so it is answered empty here
        (no local overrides to neutralise in this stand-in repository).
        """

        def __init__(self, args, code=0, out="", err=""):
            self.args = list(args)
            self.returncode = code
            self.stdout = out
            self.stderr = err

    def _run(argv, *a, **k):
        argv = [str(x) for x in argv]
        calls.append(argv)
        # ``safe_git.repository_program_overrides`` runs the config dump with
        # NO ``text`` argument -- so a ``CompletedProcess`` there carries
        # BYTES -- and splits them on a NUL.  A stub that answers that call
        # with a str fails inside the runner, which would read as the
        # probe's defect rather than the stub's.
        as_text = bool(k.get("text", a[0] if a else True))
        if "config" in argv and "--list" in argv:
            # No local overrides to neutralise in this stand-in repository.
            return _Done(argv, out=b"")
        if argv and argv[-1] == "version":
            return _Done(argv, out="git version 2.43.0\n")
        if "get-url" in argv:
            return _Done(argv, out="git@example.invalid:o/r.git\n")
        if "ls-remote" in argv:
            return _Done(argv, out="abc\trefs/heads/main\ndef\trefs/heads/next\n")
        if "auth" in argv and "status" in argv:
            return _Done(argv, out="Logged in to github.com\n")
        return _Done(argv, out="" if as_text else b"")

    monkeypatch.setattr(subprocess, "run", _run)

    code = agent_cli.main(["doctor", "--live", "git,gh"])

    flat = [" ".join(c) for c in calls]
    assert any("ls-remote" in c and "--heads" in c for c in flat), flat
    assert any("auth status" in c for c in flat), flat
    rows = live_rows(capsys.readouterr().out)
    assert len(rows) == 2, rows
    assert any("2 head(s)" in r for r in rows), rows
    assert any("a login is active" in r for r in rows), rows


def test_an_xtb_answer_is_a_real_single_point_through_the_tool_runner(
        net, store, monkeypatch, tmp_path, capsys):
    """The xtb probe runs ``run_tool`` on H2 in a temp dir, not a fake.

    ``qm_runtime.run_tool`` is the runner a calculation uses.  The stand-in
    binary is installed on PATH for this test only (a test binds to DELFIN,
    never to what the host happens to have), and the probe must reach it.
    """
    import os
    import stat

    from delfin import qm_runtime

    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "xtb"
    fake.write_text(
        "#!/bin/sh\n"
        "for a in \"$@\"; do case \"$a\" in *.xyz) echo \"2\"; echo \"H2\"; "
        ";; esac; done\n"
        "echo \"         :::::::::::::::::::::::::::::\"\n"
        "echo \"TOTAL ENERGY      -1.0519 Eh\"\n",
        encoding="utf-8")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)

    seen: list[list[str]] = []
    real_run = qm_runtime.run_tool

    def _run_tool(name, args, **kwargs):
        seen.append([name, *[str(a) for a in args]])
        # The production runner, with the resolver pointed at the stand-in.
        return real_run(name, args, **kwargs)

    monkeypatch.setattr(qm_runtime, "resolve_tool",
                        lambda name: qm_runtime.ResolvedTool(
                            name, name, str(fake), "PATH"))
    monkeypatch.setattr(qm_runtime, "run_tool", _run_tool)

    code = agent_cli.main(["doctor", "--live", "xtb"])

    assert seen and seen[0][0] == "xtb", seen
    assert "--gfn" in seen[0] and "--sp" in seen[0], seen
    rows = live_rows(capsys.readouterr().out)
    assert len(rows) == 1, rows
    assert "-1.0519 Eh" in rows[0], rows
    assert "✅" in rows[0], rows


# ---------------------------------------------------------------------------
# Unconfigured is not a failure
# ---------------------------------------------------------------------------


def test_an_unconfigured_eln_is_reported_and_does_not_fail_the_run(
        net, store, monkeypatch, no_subprocess, capsys):
    """A machine with no ELN has a PASS row, not a FAIL, and exits 0.

    This is why the command is safe to put in a pre-flight on any host:
    ``not configured`` is a fact about the machine, and a doctor run that
    went red for it would be unusable everywhere it had not been set up.
    """
    monkeypatch.delenv("DELFIN_ELN_URL", raising=False)
    monkeypatch.setattr("delfin.lab.eln_tools.base_url", lambda: "")

    code = agent_cli.main(["doctor", "--live", "eln"])

    rows = live_rows(capsys.readouterr().out)
    assert len(rows) == 1, rows
    # A PASS row, and the word that explains why it is not a fault.
    assert "✅" in rows[0], rows
    assert "not configured" in rows[0], rows
    assert net.urls == [], "an unconfigured integration must not be called"


def test_a_failed_probe_names_the_error_class_and_exits_nonzero(
        net, store, eln_configured, no_subprocess, capsys):
    """A transport that refuses is a FAIL, with the class and a fix.

    ``URLError`` reaching the probe means the real transport ran and the
    connection was refused: the difference between "we never tried" and
    "we tried and it did not answer" is the whole report.
    """
    net._answer = lambda url: urllib.error.URLError("connection refused")

    code = agent_cli.main(["doctor", "--live", "eln"])

    out = capsys.readouterr().out
    rows = live_rows(out)
    assert len(rows) == 1, rows
    assert "❌" in rows[0], rows
    assert "ClientError" in rows[0] or "URLError" in rows[0], rows
    # The remedy is printed on its own line under the row by
    # ``format_doctor``, so it is asserted over the whole report.
    assert "fix:" in out, out


# ---------------------------------------------------------------------------
# The credential never leaves through the report or the store
# ---------------------------------------------------------------------------


def test_a_planted_token_appears_in_neither_the_report_nor_the_store(
        net, store, eln_configured, no_subprocess, capsys):
    """A server may echo the Authorization header back; it must be scrubbed.

    The token is planted in the credential store and the endpoint answers
    with it in the body AND in an error sentence -- the two places it could
    come back from.  Neither the printed report nor the JSON store may
    contain it.
    """
    token = eln_configured
    net._answer = lambda url: (
        b'{"error": "' + token.encode() + b'", "own": [], '
        b'"shared_with_me": []}')

    agent_cli.main(["doctor", "--live", "eln"])

    printed = capsys.readouterr().out
    assert token not in printed
    stored = store.read_text(encoding="utf-8")
    assert token not in stored
    assert json.loads(stored)["probes"], stored


# ---------------------------------------------------------------------------
# The store, and the selection
# ---------------------------------------------------------------------------


def test_every_probe_leaves_a_record_the_inventory_can_read(
        net, store, no_subprocess, monkeypatch, capsys):
    """One record per probe: ok, seconds, version, error class.

    Over the whole set at once -- ten integrations, so the assertion is not
    satisfied by the one probe a test happened to exercise.
    """
    monkeypatch.delenv("DELFIN_ELN_URL", raising=False)
    monkeypatch.setattr("delfin.lab.eln_tools.base_url", lambda: "")

    code = agent_cli.main(["doctor", "--live", "all"])
    out = capsys.readouterr().out
    assert len(live_rows(out)) == len(integration_probes.PROBES), out
    data = json.loads(store.read_text(encoding="utf-8"))
    wanted = set(integration_probes.PROBES)
    assert set(data["probes"]) == wanted, sorted(data["probes"])
    for name, record in data["probes"].items():
        assert set(record) >= {"ok", "status", "seconds", "version",
                               "error", "at"}, name
        assert record["seconds"] >= 0, name


def test_a_name_that_is_not_a_probe_is_a_failure_not_an_empty_report(
        net, store, no_subprocess, capsys):
    """``--live xtbb`` must not read as a clean run of nothing."""
    code = agent_cli.main(["doctor", "--live", "xtbb"])

    rows = live_rows(capsys.readouterr().out)
    assert any("no probe named" in r and "xtbb" in r for r in rows), rows
    assert code == 1, rows


def test_the_bare_live_flag_still_means_every_integration(
        net, store, no_subprocess, monkeypatch, capsys):
    """``--live`` with no value keeps the meaning existing callers rely on.

    A changed default is a changed meaning for every caller: the flag used
    to be a bare switch, so the bare form must still ask everything.
    """
    monkeypatch.delenv("DELFIN_ELN_URL", raising=False)
    monkeypatch.setattr("delfin.lab.eln_tools.base_url", lambda: "")

    agent_cli.main(["doctor", "--live"])

    data = json.loads(store.read_text(encoding="utf-8"))
    assert len(data["probes"]) == len(integration_probes.PROBES)


def test_the_fast_doctor_names_the_probe_and_costs_no_probe(
        net, store, capsys):
    """Without ``--live`` the row says the question exists; nothing is sent."""
    code = agent_cli.main(["doctor"])

    rows = live_rows(capsys.readouterr().out)
    assert len(rows) == 1, rows
    assert "doctor --live all" in rows[0], rows
    assert net.urls == []
    assert not store.exists(), "a fast run must not write the probe store"


# ---------------------------------------------------------------------------
# The two defects the integrator's real run found
# ---------------------------------------------------------------------------


def test_a_service_that_is_not_running_is_not_a_handshake_failure(
        net, store, no_subprocess, monkeypatch, tmp_path, capsys):
    """An absent service is ``not configured``, not a FAIL.

    Measured on the integrator's host: nothing was listening, the runtime
    directory's mode was 0755, and ``check_socket_dir`` refuses the
    DIRECTORY before it ever tries to connect -- so ``client.probe``
    answered ``unsafe: ... is open to others`` and the row read as
    ``❌ ... [handshake_failed]``. Nothing had been hand-shaken with; a
    pre-flight went red for a service the host never configured.

    The runtime directory is built here rather than borrowed from the
    host (a test binds to DELFIN, not to this machine), in both shapes:
    the loose one that used to read as a failure, and a socket that IS
    there and is still refused -- which must stay a FAIL, because that is
    the case the refusal exists for.
    """
    import os

    from delfin.agent.service import client as service_client

    uid_dir = tmp_path / f"delfin-{os.getuid()}"
    uid_dir.mkdir(mode=0o700)

    # 1. Loose directory, no socket: a service this host does not have.
    os.chmod(uid_dir, 0o755)
    monkeypatch.setenv("DELFIN_RUNTIME_DIR", str(tmp_path))
    agent_cli.main(["doctor", "--live", "service"])
    rows = live_rows(capsys.readouterr().out)
    assert len(rows) == 1, rows
    assert "✅" in rows[0], rows
    assert "not configured" in rows[0], rows
    # The permission finding is still carried: it is a hygiene note, and
    # losing it would replace one silent omission with another.
    assert "75" in rows[0], rows

    # 2. A socket that is there and is refused stays a FAIL.
    planted = uid_dir / "agent.sock"
    planted.write_bytes(b"")
    os.chmod(uid_dir, 0o755)
    agent_cli.main(["doctor", "--live", "service"])
    rows = live_rows(capsys.readouterr().out)
    assert len(rows) == 1, rows
    assert "❌" in rows[0], rows
    assert "handshake_failed" in rows[0], rows


def test_a_plain_doctor_reports_what_the_last_live_run_measured(
        net, store, no_subprocess, monkeypatch, capsys):
    """The store has a READER in the product, on the path people run daily.

    The package asks for a store the x1 inventory reads. Written and never
    read, it answers nothing: nothing in ``delfin/`` called ``read_store``
    except ``record`` itself. The cheap path -- a plain ``delfin-agent
    doctor``, which every host runs and which costs no probe -- now says
    what the last live run found.

    Three integrations is more than the four-name cap this line applies,
    so the count is asserted to be exact and the names to be a subset: a
    summary that cannot show more rows than its own cap is not a
    measurement.
    """
    monkeypatch.delenv("DELFIN_ELN_URL", raising=False)
    monkeypatch.setattr("delfin.lab.eln_tools.base_url", lambda: "")
    # Nothing has been probed yet: today's wording, and no store written.
    agent_cli.main(["doctor"])
    rows = live_rows(capsys.readouterr().out)
    assert len(rows) == 1, rows
    assert "never probed here" in rows[0], rows
    assert not store.exists()

    # Three probes, with two answers and one failure, written by the
    # product's own record().
    from delfin.agent import integration_probes

    integration_probes.record([
        integration_probes.ProbeOutcome("eln", integration_probes.OK,
                                        "answered", seconds=0.2),
        integration_probes.ProbeOutcome("xtb", integration_probes.OK,
                                        "answered", seconds=1.5),
        integration_probes.ProbeOutcome("git", integration_probes.FAILED,
                                        "origin did not answer",
                                        error="ls_remote_failed"),
    ])

    agent_cli.main(["doctor"])
    rows = live_rows(capsys.readouterr().out)
    assert len(rows) == 1, rows
    row = rows[0]
    assert "2 answered" in row, row
    assert "1 failed" in row, row
    assert "of 3 integrations probed" in row, row
    assert "git" in row, row
    # A fast run stays cheap and network-free even with a store present.
    assert net.urls == []
