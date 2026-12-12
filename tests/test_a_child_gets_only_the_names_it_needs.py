"""The environment of an agent's child process is an allow-list.

Every process an agent session starts (shell tool, background job, test
run, MCP server, hook) runs on ``scrub.scrubbed_child_env``. That used to
drop only names spelt like a secret (``*_TOKEN``, ``*_API_KEY``, ...), so a
credential under any other spelling -- ``FOO_PAT``, ``LAB_DB_KEY`` -- reached
the child, and ``printenv`` put it into the transcript. Now a name reaches
a child only when it is on the list (or the person names it), and a
credential spelling is dropped even inside an allowed family.

Measured before the change: every ``os.environ`` read with a literal name
in ``delfin/`` (786 names) is admitted, a credential, or one of the two
names pinned in ``_NOT_FOR_CHILDREN``; the last test keeps it so.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import scrub

ROOT = Path(__file__).resolve().parents[1]

#: Credentials under spellings the old deny-list did not know, an unknown
#: plain name, and a credential inside an allowed family.
_DROPPED = {
    "FOO_PAT": "pat-value-must-not-appear",
    "BAR_KEY": "key-value-must-not-appear",
    "LAB_DB_PASSWD": "passwd-value-must-not-appear",
    "SVC_AUTH": "auth-value-must-not-appear",
    "DELFIN_LAB_KEY": "family-key-must-not-appear",
    "ACME_SERVICE_URL": "unknown-name-must-not-appear",
    # already dropped before; kept so the list stays one place
    "X_API_SECRET": "secret-value-must-not-appear",
    "MY_SERVICE_TOKEN": "token-value-must-not-appear",
}

#: What a calculation, a build or a test run needs keeps reaching it.
_KEPT = {
    "PATH": None, "HOME": None,
    "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8", "TERM": "xterm",
    "OMP_STACKSIZE": "1G", "MKL_DYNAMIC": "FALSE",
    "XTBPATH": "/opt/xtb/share", "ORCA_PATH": "/opt/orca",
    "SLURM_JOB_ID": "4711", "CONDA_PREFIX": "/opt/conda/envs/x",
    "MAMBA_ROOT_PREFIX": "/opt/mamba", "LD_LIBRARY_PATH": "/opt/orca/lib",
    "MODULEPATH": "/etc/modules", "OMPI_MCA_btl": "self,vader",
    "PYTHONPATH": "/opt/lib", "PYTEST_ADDOPTS": "-q",
    "DELFIN_SCRUB_PROBE_PLAIN": "plain-value-survives",
    "DELFIN_RUNTIME_KEY": "editable-home-fallback",
}


@pytest.mark.parametrize("name", sorted(_DROPPED))
def test_an_unknown_or_secret_name_does_not_reach_a_child(monkeypatch, name):
    monkeypatch.setenv(name, _DROPPED[name])
    env = A._scrubbed_bash_env()
    assert name not in env, f"{name} reached the child environment"
    assert _DROPPED[name] not in "".join(env.values())


@pytest.mark.parametrize("name", sorted(_KEPT))
def test_a_name_a_calculation_needs_still_reaches_it(monkeypatch, name):
    if _KEPT[name] is not None:
        monkeypatch.setenv(name, _KEPT[name])
    assert name in A._scrubbed_bash_env(), f"{name} was dropped"


def test_a_shell_command_the_model_runs_sees_none_of_them(tmp_path,
                                                          monkeypatch):
    """Observed where the model reads it: the tool result of ``printenv``."""
    from test_secrets_do_not_reach_the_model import _messages_after_a_tool_call
    for name, value in _DROPPED.items():
        monkeypatch.setenv(name, value)
    monkeypatch.setenv("DELFIN_SCRUB_PROBE_PLAIN", "plain-value-survives")
    messages = _messages_after_a_tool_call(
        tmp_path, "bash", {"command": "printenv DELFIN_SCRUB_PROBE_PLAIN "
                           + " ".join(_DROPPED) + "; true"})
    body = "\n".join(str(m.get("content") or "") for m in messages
                     if m.get("role") == "tool")
    assert "plain-value-survives" in body, (
        f"the command printed nothing, so the absence proves nothing: "
        f"{body[:600]!r}")
    for name, value in _DROPPED.items():
        assert value not in body, f"{name} reached the shell"


def test_the_person_can_pass_a_name_but_not_a_credential(monkeypatch):
    monkeypatch.setenv("ACME_DATA_DIR", "/data/acme")
    monkeypatch.setenv("LABX_ROOT", "/data/labx")
    monkeypatch.setenv("ACME_TOKEN", "token-value-must-not-appear")
    monkeypatch.setenv("DELFIN_CHILD_ENV_PASS",
                       "ACME_DATA_DIR, LABX_*, ACME_TOKEN")
    env = A._scrubbed_bash_env()
    assert env.get("ACME_DATA_DIR") == "/data/acme"
    assert env.get("LABX_ROOT") == "/data/labx"
    assert "ACME_TOKEN" not in env
    # A nested DELFIN hands the same names on.
    assert "DELFIN_CHILD_ENV_PASS" in env


def test_an_mcp_server_entry_still_passes_what_it_names(monkeypatch):
    monkeypatch.setenv("ACME_SERVICE_URL", "https://acme.invalid")
    env = A._configured_child_env(["ACME_SERVICE_URL"])
    assert env.get("ACME_SERVICE_URL") == "https://acme.invalid"


#: Names DELFIN reads that deliberately stay with the parent: the
#: dashboard's own shell history and a debug switch.
_NOT_FOR_CHILDREN = frozenset({"HISTFILE", "_PI_DEBUG"})


def _env_names_read(root: Path) -> set:
    names = set()
    for path in root.rglob("*.py"):
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError):
            continue
        for node in ast.walk(tree):
            if (isinstance(node, ast.Call) and node.args
                    and isinstance(node.args[0], ast.Constant)
                    and isinstance(node.args[0].value, str)
                    and ast.unparse(node.func) in (
                        "os.environ.get", "os.getenv", "environ.get",
                        "os.environ.setdefault")):
                names.add(node.args[0].value)
            elif (isinstance(node, ast.Subscript)
                  and ast.unparse(node.value) == "os.environ"
                  and isinstance(node.slice, ast.Constant)
                  and isinstance(node.slice.value, str)):
                names.add(node.slice.value)
    return names


def test_every_name_delfin_reads_is_admitted_or_a_credential():
    """A new ``os.environ`` read in the product must be on the list (or a
    credential), or a calculation the agent starts would lose it."""
    read = _env_names_read(ROOT / "delfin")
    assert len(read) > 300, "the scan found too few reads to mean anything"
    none = (frozenset(), ())
    missing = sorted(n for n in read
                     if not scrub.child_env_admits(n, none)
                     and not scrub.is_secret_env_name(n)
                     and n not in _NOT_FOR_CHILDREN)
    assert not missing, (
        "read by DELFIN but dropped from every agent child; add them to "
        f"scrub._CHILD_ENV_NAMES/_CHILD_ENV_PREFIXES: {missing}")
