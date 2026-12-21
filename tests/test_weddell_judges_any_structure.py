"""WEDDELL in the dashboard judges any structure, with one click, in plain words.

Whatever way a structure reaches the structure editor -- a MANTA build, another
builder, a pasted or uploaded XYZ (one frame or many), coordinates after an
edit, a geometry handed over from a finished calculation -- it ends up as text
in the editor's box, and WEDDELL CHECK judges that text with the best judge
configuration DELFIN ships (``weddell_judge.best_config``). Without a SMILES
the geometry is judged alone and the panel says, in a sentence, what a SMILES
would add. Charged, open-shell, polynuclear and hapto systems are read without
an error; a case that cannot be judged says so in words.

The structures are the shipped MANTA examples (examples/manta_constructions,
built from SMILES, no crystal data) and a dinuclear complex written out here.
The real judge runs, in its child process, every time.
"""

from __future__ import annotations

import re
import time
from pathlib import Path

import pytest

from delfin.common import weddell_judge as wj
from delfin.dashboard import weddell_check as wc

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples" / "manta_constructions"
SMILES_OF = {row.split("\t")[0]: row.split("\t")[1] for row in
             (EXAMPLES / "index.tsv").read_text(encoding="utf-8").splitlines()[1:]}
CISPLATIN = "[Pt](Cl)(Cl)([NH3])[NH3]"
#: [Pt2Cl6] with two bridging chlorides, planar, written out by hand.
DIPLATINUM = ("8\ndinuclear\nPt 1.750 0.000 0.000\nPt -1.750 0.000 0.000\n"
              "Cl 0.000 1.650 0.000\nCl 0.000 -1.650 0.000\nCl 3.380 1.630 0.000\n"
              "Cl 3.380 -1.630 0.000\nCl -3.380 1.630 0.000\nCl -3.380 -1.630 0.000\n")


def _example_frame_text(example, k=0, comment=None):
    """Frame *k* of a shipped example as a one-frame XYZ text."""
    text = (EXAMPLES / "structures" / f"{example}.xyz").read_text(encoding="utf-8")
    label, rows = wj.xyz_frames(text)[k]
    return f"{len(rows)}\n{label if comment is None else comment}\n" + "\n".join(rows) + "\n"


def _panel_words_of(page):
    """The panel as a person reads it: tags and the style sheet gone."""
    text = re.sub(r"<style.*?</style>|<[^>]+>", " ", page, flags=re.S)
    return re.sub(r"\s+", " ", text)


def _frames_judged_in(out):
    full = out["full"]
    assert not full.get("error"), full.get("error")
    frames = full["frames"]
    assert frames and not any(f.get("error") for f in frames), frames
    return frames


# ---------------------------------------------------------------------------
# Every kind of text the box can hold
# ---------------------------------------------------------------------------

def test_a_pasted_xyz_of_a_charged_open_shell_complex_without_smiles():
    """ex_0343: an iron nitrosyl anion with an odd electron count, pasted as XYZ."""
    out = wc.run_check(_example_frame_text("ex_0343"))
    frame = _frames_judged_in(out)[0]
    assert out["smiles"] is None and wc.NO_SMILES_NOTE in out["notes"]
    assert frame["findings"] and all(f["atom_names"] for f in frame["findings"])
    words = _panel_words_of(wc.check_html(out))
    assert "judged on the geometry alone" in words and "type it beside WEDDELL CHECK" in words
    assert any(v in words for v in ("Not realistic yet", "Realistic, with", "Looks realistic"))
    # Every finding the best judge reports here is said in words, not in its code.
    for finding in frame["findings"]:
        assert wc.plain_words(finding["type"]) in wc._PLAIN.values(), finding["type"]


def test_coordinates_after_an_edit_are_judged():
    """Bare atom rows, as the box holds them after a drag or a paste of rows only."""
    rows = _example_frame_text("ex_0001").split("\n", 2)[2]
    _frames_judged_in(wc.run_check(rows))


def test_a_geometry_from_a_finished_calculation_is_judged():
    """The hand-over of the reaction graph: count, '<name> at <level>, from the
    reaction graph', the atoms -- no SMILES known."""
    text = _example_frame_text("ex_0001", comment="ts1 at r2scan-3c, from the reaction graph")
    out = wc.run_check(text)
    _frames_judged_in(out)
    assert wc.NO_SMILES_NOTE in out["notes"]


def test_every_frame_of_a_multi_frame_file_is_judged():
    text = (EXAMPLES / "structures" / "ex_0001.xyz").read_text(encoding="utf-8")
    out = wc.run_check(text, typed_smiles=SMILES_OF["ex_0001"])
    frames = _frames_judged_in(out)
    assert len(frames) == len(wj.xyz_frames(text)) == 2
    assert out["coverage"] and not out["coverage"].get("error")
    words = _panel_words_of(wc.check_html(out))
    assert "2 different structures (2 frames)" in words and "possible isomers built" in words
    assert "INCOMPLETE-MANIFOLD" not in words


def test_a_hapto_complex_is_read():
    """ex_0327: a Pd complex with an eta-bound C=C."""
    _frames_judged_in(wc.run_check(_example_frame_text("ex_0327"),
                                   built_from=SMILES_OF["ex_0327"]))


@pytest.mark.parametrize("smiles", ["", "Cl[Pt]1(Cl)Cl[Pt](Cl)(Cl)Cl1"])
def test_a_dinuclear_complex_is_read(smiles):
    out = wc.run_check(DIPLATINUM, typed_smiles=smiles)
    _frames_judged_in(out)
    assert (out["smiles"] or "") == smiles


def test_what_cannot_be_judged_is_said_in_words():
    nothing = wc.check_html(wc.run_check("no coordinates here"))
    assert "judge error" in nothing and "no xyz frame" in nothing
    stopped = wc.check_html(wc.run_check(_example_frame_text("ex_0001"), timeout=0.001))
    assert "judge error: the judge was stopped after" in stopped


def test_the_best_judge_is_named_in_one_place(monkeypatch):
    assert wc.JUDGE_CONFIG == "best"
    assert wj.resolve_config("best") == wj.best_config() == "best_2026_12"
    assert wj.config_env("best") == wj.config_env("best_2026_12")
    # A better judge reaches the dashboard and the agent tool by that one definition.
    monkeypatch.setattr(wj, "best_config", lambda: "default")
    assert wj.config_env("best") == {}
    record = wj.judge_xyz("1\nx\nHe 0 0 0\n", None, config="best", timeout=0.001)
    assert record["config"] == "default"


# ---------------------------------------------------------------------------
# The two tabs that hold the editor, end to end
# ---------------------------------------------------------------------------

def _a_real_tab_of(tab, tmp_path):
    from delfin.dashboard import tab_orca_builder, tab_submit
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir(exist_ok=True)
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda _script: None
    maker = tab_submit if tab == "submit" else tab_orca_builder
    _widget, refs = maker.create_tab(ctx)
    box = refs["coords_widget"] if tab == "submit" else refs["orca_coords"]
    return refs, box


def _wait_within(predicate, budget=900.0):
    began = time.time()
    while time.time() - began < budget:
        if predicate():
            return True
        time.sleep(0.2)
    return False


def _rows_on_screen_of(refs, tab):
    box = refs["coords_widget"] if tab == "submit" else refs["editor_coords"]
    return wc._rounded_rows(box.value)


def _structures_of(refs, tab):
    if tab == "submit":
        return list(refs["editor_state"].get("isomers") or [])
    return list(refs["list_structures"]())


@pytest.mark.parametrize("tab", ["submit", "orca_builder"])
def test_build_check_sort_in_the_tab(tab, tmp_path):
    """MANTA build, then CHECK with nothing typed, then SORT FRAMES: the best frame
    first, on screen, and -- in the ORCA Builder -- the one the input reads."""
    refs, box = _a_real_tab_of(tab, tmp_path)
    state = refs["editor_state"]
    box.value = CISPLATIN
    refs["manta_button"].click()
    assert _wait_within(lambda: len(_structures_of(refs, tab)) > 1), "MANTA built no ensemble"
    assert _wait_within(lambda: not state.get("smiles_busy"))
    # The row and the button follow the structure list in a later callback;
    # under a loaded runner that can trail the list (CI shard 2, 21.12.2026).
    assert _wait_within(lambda: refs["weddell_check_row"].layout.display == "", 60)
    # The SMILES it was built from is known: nothing to type.
    assert refs["weddell_smiles"].layout.display == "none"
    assert _wait_within(lambda: refs["weddell_sort_button"].layout.display == "", 60)

    refs["weddell_check_button"].click()
    output = refs["weddell_output"]
    assert _wait_within(lambda: "checked against SMILES" in output.value, 300)
    words = _panel_words_of(output.value)
    assert f"checked against SMILES {CISPLATIN}" in words
    # By barcode "N of M possible isomers built"; without barcodes the
    # structures are counted by geometry and the line says it is an upper bound.
    assert "Ensemble" in words and ("possible isomers built" in words
                                    or "upper bound" in words)
    assert ("the settings validated in the MANTA/WEDDELL paper and the checks "
            "measured better since") in words

    refs["weddell_sort_button"].click()
    assert _wait_within(lambda: "different structures" in output.value, 300)
    frames = state["weddell_last"]["full"]["frames"]
    best = frames[0]
    assert [f["index"] for f in frames] == list(range(len(frames)))
    # The most realistic first: no later frame has fewer hard problems.
    assert all(int(best.get("n_hard") or 0) <= int(f.get("n_hard") or 0) for f in frames)
    first = _structures_of(refs, tab)[0][0]
    if tab == "submit":
        assert state["isomer_index"] == 0
    else:
        # The ORCA input reads the first block: the most realistic one.
        assert state["xyz_view_idx"] == 0
        name = state["xyz_blocks"][0][0]
        assert f"xyzfile 0 1 {name}" in refs["generate_orca_input"]()
    assert _rows_on_screen_of(refs, tab) == wc._rounded_rows(first)
    assert "◀ on screen" in output.value

    # Another structure in the box: the answer about the old one goes.
    box.value = DIPLATINUM
    assert _wait_within(lambda: output.value == "", 10)


@pytest.mark.parametrize("tab", ["submit", "orca_builder"])
def test_a_pasted_structure_is_checked_with_one_click(tab, tmp_path):
    refs, box = _a_real_tab_of(tab, tmp_path)
    box.value = DIPLATINUM
    assert _wait_within(lambda: refs["weddell_check_row"].layout.display == "", 10)
    # No SMILES known: the field for one is offered, the check runs without it.
    assert refs["weddell_smiles"].layout.display == ""
    refs["weddell_check_button"].click()
    output = refs["weddell_output"]
    assert _wait_within(lambda: "checked against SMILES" in output.value, 300)
    words = _panel_words_of(output.value)
    assert "judged on the geometry alone" in words and "checked against SMILES (none)" in words
    refs["weddell_smiles"].value = "Cl[Pt]1(Cl)Cl[Pt](Cl)(Cl)Cl1"
    refs["weddell_check_button"].click()
    assert _wait_within(lambda: "checked against SMILES Cl[Pt]" in output.value, 300)


def test_a_structure_from_another_builder_needs_no_smiles_typed(tmp_path):
    """The quick conversion (RDKit) in the Submit tab: the SMILES is known after it."""
    refs, box = _a_real_tab_of("submit", tmp_path)
    box.value = "CCO"
    refs["convert_smiles_quick_button"].click()
    assert _wait_within(lambda: bool(wj.xyz_frames(box.value)), 300)
    assert _wait_within(lambda: refs["weddell_check_row"].layout.display == "", 10)
    assert refs["weddell_smiles"].layout.display == "none"
    refs["weddell_check_button"].click()
    output = refs["weddell_output"]
    assert _wait_within(lambda: "checked against SMILES CCO" in output.value, 300)
