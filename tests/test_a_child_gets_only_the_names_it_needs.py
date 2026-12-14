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
#: dashboard's own shell history, a debug switch, and the dashboard's
#: request URL (it can carry ``?token=``), and CDPATH: the bypass and
#: patch-target gates read it to judge the parent's shell, and
#: ``scrubbed_child_env`` removes it so no relative ``cd`` in a child is
#: redirected past what the gates read.
_NOT_FOR_CHILDREN = frozenset({"HISTFILE", "_PI_DEBUG", "VOILA_REQUEST_URL",
                               "CDPATH"})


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
    from delfin import qm_runtime
    read = _env_names_read(ROOT / "delfin")
    # Names read through the QM resolver's spec tuples, not a literal call.
    for spec in qm_runtime._TOOL_SPECS:
        read |= set(spec.env_vars) | set(spec.module_env_hints)
    assert len(read) > 300, "the scan found too few reads to mean anything"
    none = (frozenset(), ())
    missing = sorted(n for n in read
                     if not scrub.child_env_admits(n, none)
                     and not scrub.is_secret_env_name(n)
                     and n not in _NOT_FOR_CHILDREN)
    assert not missing, (
        "read by DELFIN but dropped from every agent child; add them to "
        f"scrub._CHILD_ENV_NAMES/_CHILD_ENV_PREFIXES: {missing}")


# -- review follow-ups ------------------------------------------------------

@pytest.mark.parametrize("name", [
    "SLURM_JWT", "LAB_JWT_FILE", "ACME_APIKEY", "AWS_ACCESSKEY",
    "GPG_PASSPHRASE", "SVC_BEARER", "PROXY_AUTHORIZATION", "DB_PASSWORT",
    "DELFIN_LAB_PW", "DELFIN_SVC_CREDS", "DELFIN_KEY_FILE",
    "DELFIN_AUTH_HEADER", "GIT_CONFIG_PARAMETERS", "GIT_CONFIG_COUNT",
    "GIT_CONFIG_KEY_0", "GIT_CONFIG_VALUE_0", "VOILA_REQUEST_URL",
    "PIP_INDEX_PASSWORD", "NPM_CONFIG__AUTH", "NPM_CONFIG_EMAIL",
    "CONDA_SMUGGLED", "CCDC_LICENSING_CONFIGURATION",
    "LC_SMUGGLED", "MPIX_UNKNOWN",
])
def test_a_secret_or_smuggled_name_in_an_allowed_family_is_dropped(
        monkeypatch, name):
    monkeypatch.setenv(name, "value-must-not-appear")
    assert name not in A._scrubbed_bash_env(), name


@pytest.mark.parametrize("name", [
    # QM resolver names, EasyBuild roots, Gaussian, Amber
    "DFTBPLUS_ROOT", "EBROOTORCA", "EBROOTXTB", "EBVERSIONORCA",
    "GAUSSIAN_HOME", "GAUSS_SCRDIR", "g16root", "TURBOMOLE_HOME",
    "STDAHOME", "AMBERHOME",
    # module systems and process placement
    "_ModuleTable001_", "__LMOD_REF_COUNT_PATH", "__MODULES_SHARE_PATH",
    "PRTE_MCA_x", "HWLOC_HIDE_ERRORS", "GOMP_SPINCOUNT",
    # desktop, signing, Kerberos, catalogs; git's client key PATH
    "GNUPGHOME", "GPG_TTY", "EMAIL", "KRB5CCNAME",
    "DBUS_SESSION_BUS_ADDRESS", "XML_CATALOG_FILES", "GSETTINGS_SCHEMA_DIR",
    "GIT_SSL_KEY", "SSH_AUTH_SOCK",
    # the names left after the families were narrowed
    "PIP_INDEX_URL", "PIP_CONFIG_FILE", "NPM_CONFIG_PREFIX", "CONDA_PREFIX",
    "CONDA_PREFIX_1", "CONDA_DEFAULT_ENV", "CCDC_ROOT", "MPICC",
    "MPI_HOME", "LC_CTYPE",
])
def test_a_name_a_program_needs_is_admitted(monkeypatch, name):
    monkeypatch.setenv(name, "x")
    assert name in A._scrubbed_bash_env(), name


@pytest.mark.parametrize("name", ["http_proxy", "HTTPS_PROXY", "all_proxy",
                                  "PIP_INDEX_URL"])
def test_a_proxy_or_index_url_loses_its_password(monkeypatch, name):
    monkeypatch.setenv(name, "http://alice:pw-must-not-appear@proxy.lab:3128")
    env = A._scrubbed_bash_env()
    assert env[name] == "http://proxy.lab:3128"


def test_a_url_without_a_password_is_passed_as_it_is(monkeypatch):
    monkeypatch.setenv("https_proxy", "http://proxy.lab:3128/")
    assert A._scrubbed_bash_env()["https_proxy"] == "http://proxy.lab:3128/"


def test_a_pass_prefix_needs_three_characters(monkeypatch):
    monkeypatch.setenv("AB_SETTING", "x")
    monkeypatch.setenv("ABC_SETTING", "x")
    monkeypatch.setenv("DELFIN_CHILD_ENV_PASS", "A*, ABC*")
    env = A._scrubbed_bash_env()
    assert "AB_SETTING" not in env
    assert "ABC_SETTING" in env


@pytest.mark.parametrize("name", ["SLURM_JWT", "SVC_PAT", "LAB_DB_KEY"])
def test_the_cage_and_the_forge_watcher_use_the_same_rule(name):
    """One rule: the swarm cage's env filter and the forge watcher's ask
    scrub.is_secret_env_name, so a spelling the scrubber knows they know."""
    from delfin.agent import forge_watch
    from delfin.agent.swarm import branch_cage
    assert scrub.is_secret_env_name(name)
    assert forge_watch._secret_env_name(name)
    env = branch_cage.scrub_env(extra={name: "v", "PLAIN": "kept"},
                                base={})
    assert name not in env and env.get("PLAIN") == "kept"


def test_an_external_cli_keeps_its_own_endpoint_and_config(monkeypatch):
    for name in ("ANTHROPIC_BASE_URL", "ANTHROPIC_MODEL", "CLAUDE_CONFIG_DIR",
                 "CLAUDE_CODE_USE_BEDROCK", "AWS_REGION", "AWS_PROFILE"):
        monkeypatch.setenv(name, "x")
    env = A._cli_backend_env(A._CLAUDE_CLI_KEYS)
    assert env.get("ANTHROPIC_BASE_URL") == "x" and env.get("AWS_PROFILE")
    for name in ("CODEX_HOME", "OPENAI_BASE_URL", "OPENAI_ORG_ID"):
        monkeypatch.setenv(name, "y")
    env = A._cli_backend_env(A._CODEX_CLI_KEYS)
    assert all(env.get(n) == "y" for n in ("CODEX_HOME", "OPENAI_BASE_URL",
                                           "OPENAI_ORG_ID"))
