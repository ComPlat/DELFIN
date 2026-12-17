"""The Submit tab updates the structure builders and MLIP backends to DELFIN's pins.

First use installs a missing tool (tool_install); the Tools row of step ②
shows, per tool, the version installed in the environment it runs from and
the one DELFIN pins in install_ai_tools.sh, and its Update button runs
DELFIN's installer again for that tool -- to the pin, never to an unpinned
latest. A newer upstream release is only reported. Licensed tools are refused
as on first use, a tool in the person's own environment is not rebuilt, and
an update shares the first-use install's lock. No test here touches the
network or a real environment: the envs are directories under tmp_path, the
installer and the PyPI lookup are injected.
"""

from __future__ import annotations

import json
import types
from pathlib import Path

import pytest

from delfin.dashboard import tool_install, tool_updates

PINS = tool_updates.pins()


def _modules_of(env: str):
    """Every module DELFIN's installer looks for in the environment *env*."""
    from delfin import installer
    from delfin.common import external_builders

    return [module for tool in installer.TOOLS if tool.own_env
            and external_builders.own_env(tool.own_env).get("managed_env") == f".mamba_env/{env}"
            for module in tool.modules]


def _env(root: Path, env: str, dist: str, version: str, *, sha: str = "", url: str = "",
         python: str = "3.12", complete: bool = True) -> Path:
    """A fake mamba environment holding *dist* at *version*, as pip leaves it, and
    (*complete*) every module DELFIN looks for there."""
    prefix = root / ".mamba_env" / env
    if complete:
        for module in _modules_of(env):
            package = prefix / "lib" / f"python{python}" / "site-packages" / Path(*module.split("."))
            package.mkdir(parents=True, exist_ok=True)
            (package / "__init__.py").write_text("")
    (prefix / "bin").mkdir(parents=True, exist_ok=True)
    exe = prefix / "bin" / "python"
    exe.write_text("#!/bin/sh\nexit 1\n")
    exe.chmod(0o755)
    site = prefix / "lib" / f"python{python}" / "site-packages"
    for old in site.glob(f"{dist}-*.dist-info") if site.is_dir() else ():
        for f in old.iterdir():
            f.unlink()
        old.rmdir()
    info = site / f"{dist}-{version}.dist-info"
    info.mkdir(parents=True)
    if sha or url:
        direct = {"url": url or f"file://{prefix}/{dist}.tar.gz"}
        if sha:
            direct["archive_info"] = {"hashes": {"sha256": sha}}
        (info / "direct_url.json").write_text(json.dumps(direct))
    short = prefix / "lib" / "python3.1"       # micromamba's alias of the same directory
    if not short.exists() and python == "3.12":
        short.symlink_to(prefix / "lib" / "python3.12")
    return prefix


@pytest.fixture()
def root(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_AI_TOOLS_ROOT", str(tmp_path))
    for builder in ("RXEMBED", "MOLASSEMBLER", "METALLOGEN", "MECOBI", "MACE", "ARCHITECTOR",
                    "MOLSIMPLIFY", "ORCA_MLIPS", "ORCA_MLIPS_UMA"):
        monkeypatch.delenv(f"DELFIN_{builder}_PYTHON", raising=False)
    from delfin import hpc_guard

    monkeypatch.setattr(hpc_guard, "login_build_env", lambda env=None: {})
    return tmp_path


@pytest.fixture()
def fake_installer(root, monkeypatch):
    """installer.install that 'installs' the pin into the fake env, recording
    the call and whether the shared lock was held during it."""
    from delfin import installer

    calls = []

    def fake_install(names, on_line=None, update=False, env=None, **_kw):
        calls.append({"names": list(names), "update": update, "env": env,
                      "locked": tool_install._LOCK.locked()})
        if on_line:
            on_line("[delfin-install] ok")
        for name in names:
            if name == "rxembed":
                _env(root, "rxembed", "rxembed", "0.2.0", sha=PINS["rxembed"].sha)
        return {"ok": True, "results": []}

    monkeypatch.setattr(installer, "install", fake_install)
    return calls


# ---- pins and versions --------------------------------------------------------

def test_the_pins_come_from_delfins_installer_script():
    for name in ("rxembed", "molassembler", "metallogen", "mecobi", "epic_mace",
                 "orca_mlips", "orca_mlips_mace", "orca_mlips_uma"):
        assert PINS[name].text(), name
    assert "architector" not in PINS and "molsimplify" not in PINS
    assert len(PINS["rxembed"].sha) == 64 and len(PINS["molassembler"].sha) == 64
    assert PINS["molassembler"].version[0].isdigit()
    text = ('ORCA_MLIPS_SPEC="${ORCA_MLIPS_SPEC:-orca-mlips==9.8.7}"\n'
            'MOLASSEMBLER_URL="${MOLASSEMBLER_URL:-https://x/scine_molassembler-4.5.6-cp311-none.whl}"\n'
            'ORCA_MLIPS_MACE_PIP_DEPS="${ORCA_MLIPS_MACE_PIP_DEPS:-mace-torch==1.2.3 e3nn==0.4.4}"\n')
    table = tool_updates.pins(text)
    assert table["orca_mlips"].version == "9.8.7"
    assert table["molassembler"].version == "4.5.6"
    assert table["orca_mlips_mace"].version == "1.2.3"


def test_the_installed_version_is_read_from_the_environment(root):
    prefix = _env(root, "rxembed", "rxembed", "0.2.0", sha="ab" * 32)
    found = tool_updates.read_installed(prefix, "rxembed")
    assert found.version == "0.2.0" and found.sha == "ab" * 32
    assert tool_updates.read_installed(prefix, "metallogen") is None
    mol = _env(root, "molassembler", "scine_molassembler", "3.0.1", python="3.11")
    assert tool_updates.read_installed(mol, "scine-molassembler").version == "3.0.1"


def test_the_pinned_archive_is_up_to_date_another_is_an_update(root):
    _env(root, "rxembed", "rxembed", "0.2.0", sha=PINS["rxembed"].sha)
    assert tool_updates.row("rxembed").state == "up_to_date"
    _env(root, "rxembed", "rxembed", "0.1.0", sha="cd" * 32)
    row = tool_updates.row("rxembed")
    assert row.state == "update" and row.pinned == PINS["rxembed"].ref[:8]
    assert row.installed.startswith("0.1.0") and "environment" in row.note


def test_a_commit_pin_is_matched_by_the_url_it_came_from(root):
    ref = PINS["epic_mace"].ref
    _env(root, "epic_mace", "epic_mace", "0.5.0", python="3.7",
         url=f"https://github.com/EPiCs-group/epic-mace/archive/{ref}.tar.gz")
    assert tool_updates.row("epic_mace").state == "up_to_date"
    _env(root, "epic_mace", "epic_mace", "0.4.0", python="3.7",
         url="https://github.com/EPiCs-group/epic-mace/archive/0123456789abcdef.tar.gz")
    assert tool_updates.row("epic_mace").state == "update"


def test_a_version_pin_newer_than_the_installed_one_is_offered(root):
    pin = PINS["orca_mlips"].version
    _env(root, "orca_mlips", "orca_mlips", "0.0.1")
    row = tool_updates.row("orca_mlips")
    assert row.state == "update"
    assert tool_updates.button(row.state, row.pinned) == (f"Update to {pin}", False)
    _env(root, "orca_mlips", "orca_mlips", pin)
    assert tool_updates.row("orca_mlips").state == "up_to_date"
    _env(root, "orca_mlips", "orca_mlips", "999.0")
    row = tool_updates.row("orca_mlips")
    assert row.state == "update" and "newer than DELFIN's pin" in row.note


def test_a_missing_tool_is_left_to_the_first_use_install(root):
    row = tool_updates.row("metallogen")
    assert row.state == "missing" and row.note == "installed on first use"
    assert tool_updates.button(row.state) == ("Not installed", True)


def test_the_pinned_archive_without_what_it_needs_is_not_up_to_date(root):
    """The right archive in an environment that misses a module DELFIN looks for there
    (MeCoBi's own package without stk): a repair, not "Up to date"."""
    _env(root, "rxembed", "rxembed", "0.2.0", sha=PINS["rxembed"].sha, complete=False)
    row = tool_updates.row("rxembed")
    assert row.state == "repair" and "missing" in row.note
    assert tool_updates.button(row.state, row.pinned) == (f"Repair {row.pinned}", False)
    assert "repair" in tool_updates.UPDATABLE
    _env(root, "rxembed", "rxembed", "0.2.0", sha=PINS["rxembed"].sha)
    assert tool_updates.row("rxembed").state == "up_to_date"


def test_mecobi_without_stk_is_a_repair_not_up_to_date(root):
    """The case B1 was found on: MeCoBi's pinned archive installed, its own package
    importable, and stk, mchammer and torch missing (built before #1268)."""
    pin = PINS["mecobi"]
    prefix = _env(root, "mecobi", "mecobi", "0.1.1", sha=pin.sha, complete=False)
    package = prefix / "lib" / "python3.12" / "site-packages" / "mecobi"
    package.mkdir(parents=True, exist_ok=True)
    (package / "__init__.py").write_text("")
    (package / "pipeline.py").write_text("")
    row = tool_updates.row("mecobi")
    assert row.state == "repair", row
    assert tool_updates.button(row.state, row.pinned) == (f"Repair {pin.text()}", False)
    _env(root, "mecobi", "mecobi", "0.1.1", sha=pin.sha)          # stk, mchammer, torch there
    assert tool_updates.row("mecobi").state == "up_to_date"


def test_changed_conda_or_pip_pins_are_an_update(root):
    """install_ai_tools.sh records the pins an environment was built with (.delfin-pins)."""
    pin = PINS["rxembed"]
    assert pin.conda.startswith("python=") and "==" in pin.deps
    prefix = _env(root, "rxembed", "rxembed", "0.2.0", sha=pin.sha)
    (prefix / ".delfin-pins").write_text(f"conda={pin.conda}\npip={pin.deps}\n")
    assert tool_updates.row("rxembed").state == "up_to_date"
    (prefix / ".delfin-pins").write_text(f"conda=python=3.11.0 pip\npip={pin.deps}\n")
    row = tool_updates.row("rxembed")
    assert row.state == "update" and "conda" in row.note
    (prefix / ".delfin-pins").write_text(f"conda={pin.conda}\npip=numpy==1.0\n")
    assert tool_updates.row("rxembed").state == "update"


def test_a_pin_stamp_that_is_not_utf8_counts_as_unrecorded(root):
    """A stamp that cannot be decoded is no record of the pins: the row is read
    from the archive and what is there, as for an environment built before
    stamps, not 'missing / cannot read'."""
    pin = PINS["rxembed"]
    prefix = _env(root, "rxembed", "rxembed", "0.2.0", sha=pin.sha)
    (prefix / ".delfin-pins").write_bytes(b"conda=\xff\xfe python\npip=\x80\n")
    assert tool_updates.built_with(prefix, "rxembed") is None
    assert tool_updates.row("rxembed").state == "up_to_date"
    assert [r.state for r in tool_updates.rows() if r.name == "rxembed"] == ["up_to_date"]
    _env(root, "rxembed", "rxembed", "0.1.0", sha="cd" * 32)
    assert tool_updates.row("rxembed").state == "update"


def test_a_pin_naming_another_variable_is_read_expanded():
    text = ('MECOBI_REF="${MECOBI_REF:-abc123}"\n'
            'MECOBI_CONDA_SPECS="${MECOBI_CONDA_SPECS:-python=3.12.16   xtb pip}"\n'
            'MECOBI_PIP_DEPS="${MECOBI_PIP_DEPS:-https://x/${MECOBI_REF}.tar.gz}"\n')
    pin = tool_updates.pins(text)["mecobi"]
    assert pin.conda == "python=3.12.16 xtb pip" and pin.deps == "https://x/abc123.tar.gz"


def test_an_unpinned_tool_is_shown_and_not_updated(root, monkeypatch, fake_installer):
    monkeypatch.setattr(tool_updates, "_in_delfin_env",
                        lambda dist: tool_updates.Installed("1.9") if dist == "architector" else None)
    row = tool_updates.row("architector")
    assert (row.state, row.installed, row.pinned) == ("unpinned", "1.9", "")
    assert tool_updates.button(row.state) == ("Not pinned", True)
    ok, message = tool_updates.update(["architector"])
    assert not ok and "does not pin" in message and fake_installer == []


def test_a_tool_in_the_persons_own_environment_is_not_rebuilt(root, tmp_path, monkeypatch,
                                                              fake_installer):
    own = _env(tmp_path / "mine", "rx", "rxembed", "0.1.0", sha="ef" * 32)
    monkeypatch.setenv("DELFIN_RXEMBED_PYTHON", str(own / "bin" / "python"))
    row = tool_updates.row("rxembed")
    assert row.state == "external" and row.installed == "0.1.0"
    ok, message = tool_updates.update(["rxembed"])
    assert not ok and "your own environment" in message and fake_installer == []


def test_the_button_says_what_pressing_it_does():
    assert tool_updates.button("up_to_date", "1.0") == ("Up to date", True)
    assert tool_updates.button("update", "1.3.0") == ("Update to 1.3.0", False)
    assert tool_updates.button("update", "1.3.0", running=True) == ("Updating ...", True)
    assert tool_updates.button("update", "1.3.0", failed=True) == ("Retry", False)
    assert tool_updates.button("licensed", "0.3.17") == ("Licensed", True)
    assert tool_updates.button("builtin") == ("Built in", True)


# ---- updating -----------------------------------------------------------------

def test_update_runs_delfins_installer_to_the_pin_under_the_shared_lock(root, fake_installer):
    _env(root, "rxembed", "rxembed", "0.1.0", sha="cd" * 32)
    lines = []
    ok, message = tool_updates.update(["rxembed"], on_line=lines.append)
    assert ok and message == "Updated rxembed."
    assert fake_installer == [{"names": ["rxembed"], "update": True, "env": None, "locked": True}]
    assert lines[0].startswith("Updating rxembed to DELFIN's pins")
    assert not tool_install._LOCK.locked()
    assert tool_updates.row("rxembed").state == "up_to_date"


def test_an_update_does_not_start_while_a_first_use_install_runs(root, fake_installer):
    _env(root, "rxembed", "rxembed", "0.1.0", sha="cd" * 32)
    with tool_install._LOCK:
        ok, message = tool_updates.update(["rxembed"])
    assert not ok and "running" in message and fake_installer == []


def test_a_licensed_tool_is_refused_with_the_first_use_message(root, fake_installer):
    _env(root, "orca_mlips", "mace_torch", "0.0.1")
    row = tool_updates.row("orca_mlips_mace")
    assert row.state == "licensed" and tool_updates.button(row.state) == ("Licensed", True)
    ok, message = tool_updates.update(["orca_mlips_mace"])
    assert not ok and fake_installer == []
    assert message == tool_install.licence_note("orca_mlips_mace")


def test_orca_mlips_is_not_rebuilt_under_its_licensed_mace_plugin(root, monkeypatch, fake_installer):
    from delfin import installer

    _env(root, "orca_mlips", "orca_mlips", "0.0.1")
    monkeypatch.setattr(installer, "present", lambda tool: tool.name == "orca_mlips_mace")
    ok, message = tool_updates.update(["orca_mlips"])
    assert not ok and "MACE plugin" in message and fake_installer == []


def test_a_failed_update_says_how_to_see_why(root, monkeypatch):
    from delfin import installer

    _env(root, "rxembed", "rxembed", "0.1.0", sha="cd" * 32)
    monkeypatch.setattr(installer, "install", lambda names, **_kw: {"ok": False})
    ok, message = tool_updates.update(["rxembed"])
    assert not ok and "python -m delfin.installer --update rxembed" in message


def test_on_a_login_node_the_installer_gets_the_one_core_environment(root, monkeypatch,
                                                                     fake_installer):
    from delfin import hpc_guard

    monkeypatch.setattr(hpc_guard, "login_build_env", lambda env=None: {"OMP_NUM_THREADS": "1"})
    _env(root, "rxembed", "rxembed", "0.1.0", sha="cd" * 32)
    assert tool_updates.update(["rxembed"])[0]
    assert fake_installer[0]["env"] == {"OMP_NUM_THREADS": "1"}


def test_newer_releases_are_only_reported(root):
    table = [tool_updates.Row("orca_mlips", "orca-mlips", "1.0", "1.3.0", "up_to_date"),
             tool_updates.Row("architector", "architector", "0.9", "", "unpinned"),
             tool_updates.Row("rxembed", "rxembed", "0.2.0", "9c0ba5a6", "up_to_date")]
    asked = []

    def fake_pypi(name):
        asked.append(name)
        return {"orca-mlips": "1.4.0", "architector": "0.9"}[name]

    lines = tool_updates.check_upstream(table, lookup=fake_pypi)
    assert asked == ["orca-mlips", "architector"]          # a commit pin is not asked
    assert lines == ["orca-mlips: PyPI has 1.4.0 (DELFIN pins 1.3.0); "
                     "not installed here, DELFIN moves its pin after testing it"]

    def offline(_name):
        raise OSError("no network")

    assert tool_updates.check_upstream(table[:1], lookup=offline) == [
        "orca-mlips: PyPI could not be reached"]


# ---- the panel ----------------------------------------------------------------

def test_the_panel_is_filled_when_opened_and_shows_the_running_update(monkeypatch):
    pytest.importorskip("ipywidgets")
    table = [tool_updates.Row("manta", "MANTA", "1.3.3", "1.3.3", "builtin"),
             tool_updates.Row("rxembed", "rxembed", "0.1.0", "9c0ba5a6", "update"),
             tool_updates.Row("molassembler", "Molassembler", "3.0.1", "3.0.1", "up_to_date")]
    asked = []
    monkeypatch.setattr(tool_updates, "rows", lambda: asked.append(1) or table)
    box = tool_updates.panel()
    assert asked == []                                     # nothing read while the tab is built
    box.selected_index = 0
    tools = box.delfin_tools
    caps = {n: (b.description, b.disabled) for n, b in tools["seen"]["buttons"].items()}
    assert caps == {"manta": ("Built in", True), "rxembed": ("Update to 9c0ba5a6", False),
                    "molassembler": ("Up to date", True)}
    assert tools["update_all"].disabled is False

    during = {}

    def fake_update(names, on_line=None):
        buttons = tools["seen"]["buttons"]
        during.update(rx=(buttons["rxembed"].description, buttons["rxembed"].disabled),
                      all=tools["update_all"].disabled)
        return False, "Updating rxembed did not finish"

    monkeypatch.setattr(tool_updates, "update", fake_update)
    # The worker thread runs at once, in this thread.
    monkeypatch.setattr(tool_updates.threading, "Thread",
                        lambda target, daemon=None: types.SimpleNamespace(start=target))
    tools["start"](["rxembed"])
    assert during == {"rx": ("Updating ...", True), "all": True}
    assert "did not finish" in tools["status"].value
    assert tools["seen"]["buttons"]["rxembed"].description == "Retry"


def test_the_submit_tab_shows_the_tools_row_in_step_two(tmp_path):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit
    from delfin.dashboard.constants import DEFAULT_CONTROL
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.default_control = DEFAULT_CONTROL
    ctx.run_js = lambda _script: None
    tab_widget, _refs = tab_submit.create_tab(ctx)

    def widgets_under(node):
        yield node
        for child in getattr(node, "children", ()) or ():
            yield from widgets_under(child)

    panels = [node for node in widgets_under(tab_widget) if hasattr(node, "delfin_tools")]
    assert len(panels) == 1 and panels[0].selected_index is None


def test_update_all_leaves_a_tool_of_unknown_source_to_its_own_button(monkeypatch):
    pytest.importorskip("ipywidgets")
    table = [tool_updates.Row("rxembed", "rxembed", "0.1.0", "9c0ba5a6", "update"),
             tool_updates.Row("mecobi", "MeCoBi", "0.1.1", "1e6b047e", "unknown"),
             tool_updates.Row("molassembler", "Molassembler", "3.0.1", "3.0.1", "up_to_date")]
    monkeypatch.setattr(tool_updates, "rows", lambda: table)
    started = []
    monkeypatch.setattr(tool_updates, "update",
                        lambda names, on_line=None: started.append(list(names)) or (True, "ok"))
    monkeypatch.setattr(tool_updates.threading, "Thread",
                        lambda target, daemon=None: types.SimpleNamespace(start=target))
    box = tool_updates.panel()
    box.selected_index = 0
    tools = box.delfin_tools
    assert tools["seen"]["buttons"]["mecobi"].description == "Reinstall 1e6b047e"
    tools["update_all"].click()
    assert started == [["rxembed"]]


def test_update_all_repairs_an_incomplete_tool_too(monkeypatch):
    pytest.importorskip("ipywidgets")
    table = [tool_updates.Row("rxembed", "rxembed", "0.1.0", "9c0ba5a6", "update"),
             tool_updates.Row("mecobi", "MeCoBi", "0.1.1", "1e6b047e", "repair")]
    monkeypatch.setattr(tool_updates, "rows", lambda: table)
    started = []
    monkeypatch.setattr(tool_updates, "update",
                        lambda names, on_line=None: started.append(list(names)) or (True, "ok"))
    monkeypatch.setattr(tool_updates.threading, "Thread",
                        lambda target, daemon=None: types.SimpleNamespace(start=target))
    box = tool_updates.panel()
    box.selected_index = 0
    tools = box.delfin_tools
    assert tools["seen"]["buttons"]["mecobi"].description == "Repair 1e6b047e"
    tools["update_all"].click()
    assert started == [["rxembed", "mecobi"]]


def test_a_second_press_while_an_update_runs_starts_nothing(monkeypatch):
    """The worker of the first press is still running: a second press (another
    button, or the same one twice) neither starts an update nor redraws the
    buttons as if the first had finished."""
    pytest.importorskip("ipywidgets")
    table = [tool_updates.Row("rxembed", "rxembed", "0.1.0", "9c0ba5a6", "update"),
             tool_updates.Row("molassembler", "Molassembler", "3.0.0", "3.0.1", "update")]
    monkeypatch.setattr(tool_updates, "rows", lambda: table)
    started, workers = [], []
    monkeypatch.setattr(tool_updates, "update",
                        lambda names, on_line=None: started.append(list(names)) or (True, "ok"))
    # Threads are held, not run: the first update is still going.
    monkeypatch.setattr(tool_updates.threading, "Thread",
                        lambda target, daemon=None: types.SimpleNamespace(
                            start=lambda: workers.append(target)))
    box = tool_updates.panel()
    box.selected_index = 0
    tools = box.delfin_tools
    tools["start"](["rxembed"])
    tools["start"](["molassembler"])
    tools["start"](["rxembed"])

    assert len(workers) == 1 and tools["seen"]["running"] == {"rxembed"}
    buttons = tools["seen"]["buttons"]
    assert buttons["rxembed"].description == "Updating ..."
    assert buttons["molassembler"].description == "Update to 3.0.1" and buttons["molassembler"].disabled
    assert "running" in tools["status"].value
    workers[0]()
    assert started == [["rxembed"]] and tools["seen"]["running"] == set()
