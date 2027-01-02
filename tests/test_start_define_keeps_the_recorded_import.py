"""Starting Define must not reset the job's recorded delfin_import.json.

``handle_start_define`` wrote ``{'define_commands': [], 'settings': {}}``
unconditionally, so pressing START DEFINE on a job that already carried
recorded Define commands wiped them — the file is the only record of what
was typed into Define, and the replay button plays exactly what it holds.

The fix keeps an existing file's content and only seeds the empty shape
when no file exists yet. The test builds the real ``create_tab`` tab, sets
the real Job Name and Coordinates widgets, finds the real START DEFINE
button in the widget tree (the one ``tm_start_define_btn.on_click`` binds
to) and clicks it on a temporary job directory — no pexpect, no Turbomole,
no network.
"""
import json

import ipywidgets

from delfin.dashboard import tab_turbomole_builder as TTB


def _walk(widget):
    """Every widget in the tab's tree, in the click handler's own order."""
    seen, stack = [], [widget]
    while stack:
        w = stack.pop()
        seen.append(w)
        stack.extend(getattr(w, "children", []))
    return seen


def _find_start_define_button(widget):
    for w in _walk(widget):
        if isinstance(w, ipywidgets.Button) and w.description and \
                w.description.upper().startswith("START DEFINE"):
            return w
    raise AssertionError("START DEFINE button not in the tab tree")


def _set_job_name(widget, name):
    """The Job Name field the handler resolves with _folder_inside."""
    for w in _walk(widget):
        if isinstance(w, ipywidgets.Text) and "Job Name" in w.description:
            w.value = name
            return
    raise AssertionError("Job Name widget not in the tab tree")


def _set_coordinates(widget, text):
    """The Coordinates field the handler requires non-empty."""
    for w in _walk(widget):
        if isinstance(w, ipywidgets.Textarea) and "Coordinates" in w.description:
            w.value = text
            return
    raise AssertionError("Coordinates widget not in the tab tree")


def _click(widget):
    widget.click()


def test_start_define_keeps_a_recorded_import_file(tmp_path, monkeypatch):
    """START DEFINE with a recorded import file: content survives."""
    monkeypatch.setattr(TTB, "_xyz_to_coord",
                        lambda text, cache: (text, None))
    widget = TTB.create_tab(_Ctx(tmp_path))[0]
    job_dir = tmp_path / "job-with-history"
    job_dir.mkdir()
    recorded = {"define_commands": ["a coord", "scf"],
                "settings": {"pardg": "1"}}
    (job_dir / "delfin_import.json").write_text(
        json.dumps(recorded, indent=2), encoding="utf-8")

    _set_job_name(widget, "job-with-history")
    _set_coordinates(widget, "$coord\n  0.0 0.0 0.0 c\n")
    _find_start_define_button(widget).click()

    after = json.loads(
        (job_dir / "delfin_import.json").read_text(encoding="utf-8"))
    assert after["define_commands"] == ["a coord", "scf"], after
    assert after["settings"] == {"pardg": "1"}, after


def test_start_define_seeds_the_empty_shape_when_no_file(tmp_path, monkeypatch):
    """START DEFINE with no import file: the empty shape is written."""
    monkeypatch.setattr(TTB, "_xyz_to_coord",
                        lambda text, cache: (text, None))
    widget = TTB.create_tab(_Ctx(tmp_path))[0]
    job_dir = tmp_path / "fresh-job"
    job_dir.mkdir()

    _set_job_name(widget, "fresh-job")
    _set_coordinates(widget, "$coord\n  0.0 0.0 0.0 c\n")
    _find_start_define_button(widget).click()

    after = json.loads(
        (job_dir / "delfin_import.json").read_text(encoding="utf-8"))
    assert after["define_commands"] == [], after
    assert after["settings"] == {}, after


class _Ctx:
    """The tab reads only the calc root off the context."""

    def __init__(self, calc_dir):
        self.calc_dir = calc_dir
