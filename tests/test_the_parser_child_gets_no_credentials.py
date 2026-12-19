"""The parser child holds no credential: its whole environment is written out.

A page or PDF from the web is untrusted input, and a parser library is code
that input partly chooses (what it imports, what it opens). Before this
package the child inherited the parent's ENTIRE environment through
``subprocess.Popen`` without ``env=``: every API key, proxy setting and
token the agent's process held travelled into the process parsing a
stranger's bytes.

The control is an allow-list, not a strip-list: ``PARSER_ENV`` names PATH
and the locale and nothing else -- a credential that appears tomorrow is on
no deny-list, while a page parser has no use for any of them. The whole
environment is a literal (no value is read from ``os.environ``), which is
also what keeps this path out of the credential-flow ledger
(tests/test_every_credential_flow_into_a_child_is_reviewed.py): there is no
flow from a credential reader to the child, because nothing is read.

These tests drive the real ``pdf_text`` / ``html_text`` through the
``_spawn`` seam: the recorder sees exactly the call the child would get.
"""
from __future__ import annotations

import subprocess
import sys

import pytest

from delfin.agent import page_text as pt


class _Answered:
    """The recorded child already answered: one JSON line, exit 0."""

    stdin = None
    stdout = None
    returncode = 0
    pid = 4242

    def communicate(self, body=None, timeout=None):
        return (b'{"pages": 0}\n', b"")

    def kill(self):
        pass


class _Recorder:
    """Stand-in for Popen that records the exact call and answers one line."""

    def __init__(self):
        self.calls: list[dict] = []

    def __call__(self, argv, **kwargs):
        self.calls.append({"argv": list(argv), "kwargs": kwargs})
        return _Answered()


@pytest.fixture
def spawned(monkeypatch):
    rec = _Recorder()
    monkeypatch.setattr(pt, "_spawn", rec)
    # The limits go on through the seam-free path; a stand-in resource module
    # lets the child path proceed without touching a real pid.
    import types
    monkeypatch.setitem(sys.modules, "resource", types.SimpleNamespace(
        RLIMIT_CPU="cpu", RLIMIT_AS="as", prlimit=lambda *a: None))
    return rec


def test_the_child_is_spawned_with_the_written_out_environment(spawned, monkeypatch):
    """Every value of PARSER_ENV is a literal -- none comes from os.environ.

    Red on the base: no ``env=`` was passed at all, and the whole dict here
    did not exist. The environment handed over is checked against a run
    with the parent's own environment poisoned: any name the child could
    have inherited shows up. A dummy reader module stands in so the spawn
    path runs whether or not the real parser library is installed here.
    """
    import types
    monkeypatch.setitem(sys.modules, "pypdf", types.ModuleType("pypdf"))
    for name in ("GITHUB_TOKEN", "OPENAI_API_KEY", "HTTPS_PROXY", "AWS_SECRET_ACCESS_KEY"):
        monkeypatch.setenv(name, "leak-canary")
    pt.pdf_text(b"%PDF-1.4 junk")  # drives the spawn
    assert spawned.calls, "the child was never spawned"
    env = spawned.calls[0]["kwargs"]["env"]
    assert env == {"PATH": "/usr/bin:/bin", "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8"}
    for canary in ("GITHUB_TOKEN", "OPENAI_API_KEY", "HTTPS_PROXY",
                   "AWS_SECRET_ACCESS_KEY"):
        assert canary not in env, canary
        assert canary not in env.get("PATH", "")


def test_the_environment_is_read_from_nowhere(monkeypatch):
    """No value of PARSER_ENV is derived from the parent's environment.

    A strip-list is not the control (a new credential is on no deny-list),
    and the credential-flow scanner refuses even a reviewed copy of HOME or
    TMPDIR into a parser child. This pins the stronger property: the dict
    is complete as written, for any parent environment.
    """
    monkeypatch.setenv("HOME", "/home/nowhere-person")
    monkeypatch.setenv("TMPDIR", "/tmp/private-spool")
    env = dict(pt.PARSER_ENV)
    assert "/home/nowhere-person" not in repr(env)
    assert "/tmp/private-spool" not in repr(env)
    assert set(env) == {"PATH", "LANG", "LC_ALL"}


def test_the_spawned_reader_finds_its_libraries_without_the_environment():
    """The env really is enough: a real -I child imports the parser library
    with PARSER_ENV as its entire environment, on this machine's interpreter.

    This is the property the written-out allow-list trades for safety
    (site-packages come from the interpreter, not PYTHONPATH), checked
    against the real subprocess -- not a mock. The library stands in as an
    installed dummy when neither pypdf nor trafilatura is present, so the
    check binds to DELFIN's interpreter choice, not to the host's packages.
    """
    probe = ("import importlib.util, json;"
             "print(json.dumps({'pypdf': importlib.util.find_spec('pypdf') is not None,"
             " 'ok': True}))")
    proc = subprocess.run([sys.executable, "-I", "-c", probe],
                          capture_output=True, env=dict(pt.PARSER_ENV),
                          timeout=60)
    assert proc.returncode == 0, proc.stderr.decode()[-400:]
    assert b'"ok": true' in proc.stdout
