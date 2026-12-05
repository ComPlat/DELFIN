"""The attempt's shell runs in the instance's image, not the operator's.

The setup script writes ``<attempt home>/.delfin_settings.json``, and the
engine that runs the attempt must read THAT file: ``container_exec`` resolves
the image from ``ATTEMPT_SETTINGS_ENV``, and ``_AttemptContext`` sets the
session's bash-isolation mode to ``ATTEMPT_BASH_ISOLATION`` for the attempt's
duration. On the base, neither half existed: the mode stayed at the operator's
``auto``, ``_bash_isolation_argv`` never entered its ``container`` branch, and
the DELFIN arm's bash argv was ``bwrap --ro-bind / / ...`` with the instance's
image nowhere in it.

Driven through the product's own attempt context and the bash gate's real
executor, with a stand-in runtime logging the argv it is handed. The control
case is the same bash call OUTSIDE the attempt context: it must NOT reach the
container runtime, so the assertion can fail in both directions.
"""

import json
import os
import stat
import tempfile
from pathlib import Path

import pytest

from delfin.agent import container_exec as ce
from delfin.agent import cli_bench_public as cbp


def _write_runtime_shim(tmp: Path, log: Path) -> Path:
    """A stand-in ``docker`` first in RUNTIMES: logs the argv it is given."""
    bin_dir = tmp / "bin"
    bin_dir.mkdir(exist_ok=True)
    shim = bin_dir / "docker"
    shim.write_text(
        "#!/bin/sh\n"
        'printf \'%s\\n\' "$@" >> "$DELFIN_PROBE_ARGV_LOG"\n'
        "exit 0\n",
        encoding="utf-8")
    shim.chmod(stat.S_IRWXU)
    log.parent.mkdir(exist_ok=True)
    log.write_text("")
    return bin_dir


@pytest.fixture()
def operator_home(tmp_path, monkeypatch):
    """The operator's HOME: no settings file, the default isolation."""
    home = tmp_path / "operator_home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("PATH", str(tmp_path / "bin") + os.pathsep +
                        os.environ.get("PATH", ""))
    monkeypatch.setenv("DELFIN_PROBE_ARGV_LOG", str(tmp_path / "argv.log"))
    monkeypatch.delenv("DELFIN_SETTINGS_DEFAULTS", raising=False)
    # Pin the runtime family to the stand-in on PATH: which runtimes the host
    # happens to have installed is not the question, and the shim answers
    # `docker image inspect` (exit 0) so _image_present succeeds.
    monkeypatch.setattr(ce, "RUNTIMES", ("docker",))
    _write_runtime_shim(tmp_path, tmp_path / "argv.log")
    ce.reset()
    yield home
    ce.reset()


def _attempt_settings(attempt: Path) -> None:
    """What the setup script writes for an attempt: the literal mode.

    The literal, not ``cbp.ATTEMPT_BASH_ISOLATION``: the setup script writes
    the string ``container``, and on the base neither the constant nor the
    wiring exists, so this test fails there on the BEHAVIOR (the mode stays
    the operator's ``auto``, the argv carries no image) rather than on a
    missing attribute.
    """
    attempt.mkdir(exist_ok=True)
    (attempt / ".delfin_settings.json").write_text(json.dumps({
        "agent": {"bash_isolation": "container",
                  "container": {"image": "registry.invalid/present:1"}},
    }, indent=2) + "\n", encoding="utf-8")


def _bash_argv_log(tmp: Path) -> list[str]:
    log = tmp / "argv.log"
    if not log.exists():
        return []
    return [ln for ln in log.read_text(encoding="utf-8").splitlines() if ln]


def test_attempt_bash_argv_names_the_instance_image(tmp_path, monkeypatch,
                                                    operator_home):
    """Inside the attempt, the bash argv is the container's: it names the
    instance image. Red on the base (argv carried no image), green here.
    """
    attempt = tmp_path / "attempt_home"
    _attempt_settings(attempt)
    env = cbp.export_attempt_env(dict(os.environ), task_id="public_issue_inst-a",
                                 home=attempt, predictions=tmp_path / "p.jsonl",
                                 model="m", cache_dir=str(tmp_path / "cache"))
    assert env[cbp.ATTEMPT_SETTINGS_ENV] == str(attempt / ".delfin_settings.json")

    ce.reset()
    with cbp._AttemptContext(env):
        from delfin.agent import api_client as A
        mode, _source = A._bash_isolation_setting()
        assert mode == cbp.ATTEMPT_BASH_ISOLATION
        assert ce.choose().image == "registry.invalid/present:1"
        ws = tmp_path / "ws"
        ws.mkdir(exist_ok=True)
        perms = A.KitToolPermissions(workspace=ws, mode="acceptEdits")
        raw = A._doc_executor.execute("bash", {"command": "echo hi"}, perms)
        assert raw is not None

    argv = _bash_argv_log(tmp_path)
    assert argv, "the runtime shim was never invoked: the bash call did not reach the container path"
    assert any("registry.invalid/present:1" in ln for ln in argv), (
        "the instance image is not in the container argv: " + repr(argv))


def test_bash_outside_an_attempt_does_not_reach_the_runtime(tmp_path,
                                                            monkeypatch,
                                                            operator_home):
    """Control: the same bash call, no attempt context, no attempt settings.

    It must NOT be containerised and the runtime shim must stay silent, so the
    first test's assertion can fail in the other direction too.
    """
    attempt = tmp_path / "attempt_home_unused"
    _attempt_settings(attempt)
    ce.reset()
    from delfin.agent import api_client as A
    mode, _source = A._bash_isolation_setting()
    assert mode != cbp.ATTEMPT_BASH_ISOLATION, (
        "outside an attempt the operator's mode is in force, not the attempt's")
    ws = tmp_path / "ws"
    ws.mkdir(exist_ok=True)
    perms = A.KitToolPermissions(workspace=ws, mode="acceptEdits")
    A._doc_executor.execute("bash", {"command": "echo hi"}, perms)
    assert _bash_argv_log(tmp_path) == [], (
        "the runtime was invoked outside an attempt; the control case cannot "
        "tell the attempt's argv apart from the operator's")


def test_setup_script_writes_the_mode_the_cli_sets():
    """Drift pin: the setup script's written mode IS the CLI's constant.

    ``cli_bench_public`` sets ``ATTEMPT_BASH_ISOLATION`` for the attempt and
    ``_write_settings`` writes the same mode into the attempt's settings file;
    if one changes without the other, an attempt runs under a mode no one
    stated. Both spellings must stay one value.
    """
    from delfin.agent.pack.benchmark.setup import public_issue_patch as setup
    written = setup._write_settings(Path(tempfile.mkdtemp()),
                                    {"image": "registry.invalid/present:1"})
    on_disk = json.loads(written.read_text(encoding="utf-8"))
    assert on_disk["agent"]["bash_isolation"] == cbp.ATTEMPT_BASH_ISOLATION
