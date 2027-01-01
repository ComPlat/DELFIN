"""A caller-supplied name joined under a fixed directory stays inside it.

Four places joined a name into a path with no containment check:

* ``platform.save_application`` wrote ``<app.name>.json`` under the
  applications directory; the name arrives from the tools server as a model
  dict, so ``"../x"`` or an absolute name overwrote any file the account can
  write (for instance the user settings next to the applications folder);
* ``ChampionSpecialist._archive_lookup`` read ``<name>.xyz`` under the
  structure archive; the name is the first field of a pool-file line, so
  ``"../x"`` fed an outside geometry into the structure pipeline as the
  archived one;
* the TURBOMOLE tab joined the Job Name under the calc dir for Start define,
  Save and Submit (``"../x"`` created the folder, wrote ``coord`` and
  ``delfin_import.json`` and ran define outside it);
* the same tab's Load accepted any absolute path.

Each test below replays the escape with ``..``, an absolute path and a
symlink planted inside the directory; all of them read or wrote outside the
directory before :func:`delfin.common.paths.contained_path` was applied.
"""
from __future__ import annotations

import json
import sys
from types import SimpleNamespace

import pytest

from delfin.common.paths import contained_path


# -- the shared helper -------------------------------------------------------

def test_the_helper_refuses_every_way_out(tmp_path):
    root = tmp_path / "root"
    root.mkdir()
    outside = tmp_path / "outside"
    outside.mkdir()
    (root / "link").symlink_to(outside)

    assert contained_path(root, "job") == root / "job"
    assert contained_path(root, "group/job") == root / "group" / "job"
    assert contained_path(root, str(root / "job")) == root / "job"
    for escape in ("../outside", str(outside), "link", "link/x", "a/../../x",
                   "", "   ", ".", "bad\x00name"):
        assert contained_path(root, escape) is None, escape


def test_a_link_loop_is_outside_on_every_python(tmp_path):
    # Python 3.13+ Path.resolve() returns a loop lexically (inside) where
    # 3.10-3.12 raised; the helper must refuse it on both.
    root = tmp_path / "root"
    root.mkdir()
    (root / "loop").symlink_to(root / "loop")
    for name in ("loop", "loop/x", "loop/../job"):
        assert contained_path(root, name) is None, name
    assert contained_path(root, "job") == root / "job"


# -- save_application --------------------------------------------------------

def _app_dict(name):
    from delfin.tools import Application, OutputSpec, Pipeline

    pipe = Pipeline("containment_pipe")
    pipe.add("fake_energy_step", label="calc")
    app = Application.from_pipeline(
        pipe, name="containment_app",
        outputs=(OutputSpec("energy_Eh", step="calc", key="energy_Eh"),))
    data = app.to_dict()
    data["name"] = name
    return data


@pytest.mark.parametrize("kind", ["dotdot", "absolute", "symlink"])
def test_save_application_does_not_write_outside_its_directory(
        tmp_path, monkeypatch, kind):
    from delfin.tools import platform

    apps = tmp_path / "applications"
    apps.mkdir()
    victim = tmp_path / "settings.json"
    victim.write_text("{\"keep\": true}", encoding="utf-8")
    monkeypatch.setenv("DELFIN_APPLICATIONS_DIR", str(apps))
    if kind == "dotdot":
        name = "../settings"
    elif kind == "absolute":
        name = str(tmp_path / "settings")
    else:
        (apps / "planted.json").symlink_to(victim)
        name = "planted"

    with pytest.raises(ValueError, match="refused application name"):
        platform.save_application(_app_dict(name))
    assert victim.read_text(encoding="utf-8") == "{\"keep\": true}"
    assert name not in platform.list_applications()


def test_save_application_keeps_a_plain_name_working(tmp_path, monkeypatch):
    from delfin.tools import platform

    monkeypatch.setenv("DELFIN_APPLICATIONS_DIR", str(tmp_path))
    path = platform.save_application(_app_dict("plain-name_1"))
    assert path == str(tmp_path / "plain-name_1.json")
    assert json.loads((tmp_path / "plain-name_1.json").read_text())["name"] == "plain-name_1"


# -- the structure archive ---------------------------------------------------

@pytest.mark.parametrize("kind", ["dotdot", "absolute", "symlink"])
def test_the_archive_lookup_does_not_read_outside_the_archive(tmp_path, kind):
    from delfin.class_modules.champion_specialist import ChampionSpecialist

    sub = tmp_path / "arch" / "sub"
    sub.mkdir(parents=True)
    (sub / "GOOD.xyz").write_text("1\ninside\nFe 0 0 0\n")
    outside = tmp_path / "outside.xyz"
    outside.write_text("1\noutside\nCu 0 0 0\n")
    if kind == "dotdot":
        name = "../../outside"
    elif kind == "absolute":
        name = str(tmp_path / "outside")
    else:
        (sub / "planted.xyz").symlink_to(outside)
        name = "planted"

    spec = ChampionSpecialist(id="t", source_commit="abc1234",
                              archive_subdir="sub",
                              archive_base=tmp_path / "arch")
    assert spec._archive_lookup(name) is None
    assert "inside" in spec._archive_lookup("GOOD")


# -- the TURBOMOLE tab -------------------------------------------------------

def _walk(widget):
    yield widget
    for child in getattr(widget, "children", ()) or ():
        yield from _walk(child)


def _tab(calc_dir):
    from delfin.dashboard import tab_turbomole_builder as TTB

    submitted = []

    def submit_turbomole(**kwargs):
        submitted.append(kwargs["job_dir"])
        return SimpleNamespace(returncode=1, stdout="", stderr="recorded")

    ctx = SimpleNamespace(calc_dir=calc_dir, run_js=lambda *a, **k: None,
                          backend=SimpleNamespace(submit_turbomole=submit_turbomole))
    tab, _ = TTB.create_tab(ctx)
    found = {"_all": list(_walk(tab)), "_submitted": submitted}
    for w in found["_all"]:
        desc = getattr(w, "description", None)
        if desc:
            found.setdefault(desc, w)
    return found


def _said(found):
    return [w.value for w in found["_all"]
            if isinstance(getattr(w, "value", None), str)]


@pytest.mark.parametrize("button", ["Start define", "Save to Folder", "SUBMIT JOB"])
@pytest.mark.parametrize("kind", ["dotdot", "symlink"])
def test_the_job_name_cannot_leave_the_calc_dir(tmp_path, monkeypatch,
                                                button, kind):
    monkeypatch.setitem(sys.modules, "pexpect", None)  # define never spawns
    calc = tmp_path / "calc"
    calc.mkdir()
    neighbour = tmp_path / "neighbour"
    neighbour.mkdir()
    (neighbour / "control").write_text("$end\n")
    (neighbour / "coord").write_text("$coord\n$end\n")
    if kind == "symlink":
        (calc / "planted").symlink_to(neighbour)
        name = "planted"
    else:
        name = "../neighbour"

    w = _tab(calc)
    w["Job Name:"].value = name
    w["Coordinates:"].value = "1\nx\nH 0 0 0\n"
    before = sorted(p.name for p in neighbour.iterdir())
    w[button].click()

    assert sorted(p.name for p in neighbour.iterdir()) == before
    assert (neighbour / "control").read_text() == "$end\n"
    assert not w["_submitted"], "a job outside the calc dir was submitted"
    said = _said(w)
    assert any("folder inside the calculations directory" in x for x in said), said


def test_start_define_still_creates_a_folder_inside(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "pexpect", None)
    calc = tmp_path / "calc"
    calc.mkdir()
    w = _tab(calc)
    w["Job Name:"].value = "group/job1"
    w["Coordinates:"].value = "1\nx\nH 0 0 0\n"
    w["Start define"].click()
    assert (calc / "group" / "job1" / "delfin_import.json").is_file()


@pytest.mark.parametrize("kind", ["dotdot", "absolute", "symlink"])
def test_load_does_not_read_outside_the_calc_dir(tmp_path, kind):
    calc = tmp_path / "calc"
    calc.mkdir()
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (elsewhere / "delfin_import.json").write_text(json.dumps(
        {"define_commands": ["secret"], "settings": {"nprocs": 7}}))
    if kind == "dotdot":
        path = "../elsewhere"
    elif kind == "absolute":
        path = str(elsewhere)
    else:
        (calc / "planted").symlink_to(elsewhere)
        path = "planted"

    w = _tab(calc)
    w["Job Name:"].value = "job"
    w["Coordinates:"].value = "1\nx\nH 0 0 0\n"
    w["Load from:"].value = path
    w["Load"].click()
    said = _said(w)
    assert not [x for x in said if "Loaded from" in x], said
    assert any("folder inside the calculations directory" in x for x in said), said


def test_load_still_reads_a_job_inside(tmp_path):
    calc = tmp_path / "calc"
    (calc / "job").mkdir(parents=True)
    (calc / "job" / "delfin_import.json").write_text(json.dumps(
        {"define_commands": ["a"], "settings": {}}))
    w = _tab(calc)
    w["Job Name:"].value = "job"
    w["Coordinates:"].value = "1\nx\nH 0 0 0\n"
    for path in ("job", str(calc / "job")):
        w["Load from:"].value = path
        w["Load"].click()
        assert any("Loaded from" in x for x in _said(w)), path

