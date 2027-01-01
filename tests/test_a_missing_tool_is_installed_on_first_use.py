"""A converter or GOAT MLIP that is not installed is installed on first use.

The constructor buttons and SUBMIT JOB used to stop with "install it with
python -m delfin.installer --install ...". Now they install what is missing
first; a licensed tool (MACE, UMA plugins) is never installed without the
person, so for it the answer stays the command.
"""

from __future__ import annotations

import pytest

from delfin.dashboard import tool_install

CONTROL = "NAME=x\nsmiles_converter=RXEMBED\nglobal_optimizer=GOAT\nglobal_opt_method=mlip:aimnet2\n"


@pytest.fixture()
def fake_installer(monkeypatch):
    from delfin import installer

    there: set = set()
    calls: list = []

    def install(names, on_line=None, **_kw):
        calls.append(list(names))
        if on_line:
            on_line("[delfin-install] ok")
        there.update(names)
        return {"ok": True, "results": []}

    monkeypatch.setattr(installer, "present", lambda tool: tool.name in there)
    monkeypatch.setattr(installer, "install", install)
    # The suite switches automatic installs off; these tests are about them.
    monkeypatch.setenv("DELFIN_AUTO_INSTALL_QM_TOOLS", "1")
    tool_install._PRESENT.clear()
    yield there, calls
    tool_install._PRESENT.clear()


def test_with_automatic_installs_off_nothing_is_installed_or_refused(fake_installer, monkeypatch):
    """The suite runs with DELFIN_AUTO_INSTALL_QM_TOOLS=0: a stubbed build
    must not fetch a real environment, and a person who switched installs off
    gets the build as before, whose own message names what is missing."""
    there, calls = fake_installer
    monkeypatch.setenv("DELFIN_AUTO_INSTALL_QM_TOOLS", "0")
    assert tool_install.ensure(["rxembed"]) == (True, "")
    assert calls == [] and not there


def test_a_control_names_its_converter_and_its_goat_mlip():
    assert tool_install.needed_for_control(CONTROL, input_is_smiles=True) == ["rxembed", "orca_mlips"]
    assert tool_install.needed_for_control(CONTROL, input_is_smiles=False) == ["orca_mlips"]
    plain = "smiles_converter=MANTA\nglobal_opt_method=\n"
    assert tool_install.needed_for_control(plain, input_is_smiles=True) == []


def test_every_converter_mode_maps_to_an_installer_tool():
    from delfin import installer
    from delfin.common.control_validator import SMILES_CONVERTER_MODES

    for mode in SMILES_CONVERTER_MODES:
        name = tool_install.converter_tool(mode)
        if mode in ("QUICK", "NORMAL", "MANTA", "ETKDG"):   # DELFIN itself (ETKDG: RDKit, in-process)
            assert name is None
        else:
            assert installer.find(name) is not None, mode
    for name in list(tool_install.BUILDER_TOOLS.values()) + list(tool_install.MLIP_TOOLS.values()):
        assert installer.find(name) is not None, name


def test_what_is_missing_is_installed_once_and_then_found(fake_installer):
    there, calls = fake_installer
    lines = []
    ok, message = tool_install.ensure(["rxembed", "orca_mlips"], on_line=lines.append)
    assert ok and calls == [["rxembed", "orca_mlips"]]
    assert lines[0].startswith("Installing rxembed")
    ok, message = tool_install.ensure(["rxembed"])
    assert ok and message == "" and len(calls) == 1


def test_a_licensed_tool_is_not_installed_without_the_person(fake_installer):
    _there, calls = fake_installer
    ok, message = tool_install.ensure(["orca_mlips_mace"])
    assert not ok and calls == []
    assert "licensed" in message and "--install orca_mlips_mace" in message


def test_a_builder_with_its_own_python_counts_as_there(fake_installer, monkeypatch):
    _there, calls = fake_installer
    monkeypatch.setenv("DELFIN_RXEMBED_PYTHON", "/opt/rx/bin/python")
    assert tool_install.ensure(["rxembed"], builder="rxembed") == (True, "")
    assert calls == []


def test_a_failed_install_says_how_to_see_why(fake_installer, monkeypatch):
    from delfin import installer

    monkeypatch.setattr(installer, "install", lambda names, **_kw: {"ok": False})
    ok, message = tool_install.ensure(["mecobi"])
    assert not ok and "python -m delfin.installer --install mecobi" in message


def test_the_status_note_is_short_and_says_what_happens(fake_installer):
    assert "SUBMIT installs it first" in tool_install.missing_note(CONTROL)
    there, _calls = fake_installer
    there.update({"rxembed", "orca_mlips"})
    assert tool_install.missing_note(CONTROL) == ""


def test_the_template_shows_the_goat_method_choices_and_validates():
    from delfin.config import validate_control_text
    from delfin.dashboard import goat_method
    from delfin.define import OLD_TEMPLATE, TEMPLATE

    # Both heads: the one shipped before 23.12.2026 and the shipped one.
    old_list = "[xtb|mlip:aimnet2|mlip:orb|mlip:mace|mlip:uma]"
    new_list = "[XTB2|GXTB|XTB1|XTB0|XTBFF|mlip:aimnet2|mlip:orb|mlip:mace|mlip:uma]"
    assert "global_opt_method=" + old_list in OLD_TEMPLATE
    assert "global_opt_mlip_model=" in OLD_TEMPLATE and "global_opt_time_limit=" in OLD_TEMPLATE
    assert "global_opt_method=" + new_list in TEMPLATE
    for head, choices in ((OLD_TEMPLATE, old_list), (TEMPLATE, new_list)):
        assert goat_method.read_method(head) == (goat_method.XTB, choices)
        assert not [e for e in validate_control_text(head, converts_smiles=True) if "global_opt" in e]
        assert tool_install.needed_for_control(head, input_is_smiles=False) == []


def test_the_line_under_the_control_names_a_missing_tool(tmp_path, monkeypatch):
    # No VALIDATE button any more (user, 24.12.2026): the live line under
    # the CONTROL names the tool SUBMIT installs first.
    pytest.importorskip("ipywidgets")
    import types

    from delfin.dashboard import tab_submit
    from delfin.dashboard.context import DashboardContext

    monkeypatch.setattr(tool_install, "is_present", lambda name: False)
    monkeypatch.setenv("DELFIN_AUTO_INSTALL_QM_TOOLS", "1")
    monkeypatch.setattr(tab_submit.threading, "Timer", lambda _d, function: types.SimpleNamespace(
        start=function, cancel=lambda: None, daemon=False))
    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda _s: None
    _tab, refs = tab_submit.create_tab(ctx)
    refs["coords_widget"].value = "CCO"
    refs["control_widget"].value = CONTROL
    text = refs["control_check"].value
    assert "rxembed: not installed, SUBMIT installs it first" in text
