"""WEDDELL is usable inside DELFIN: the dashboard check and the agent tool.

Three layers, each tested without a browser:

* ``delfin.common.weddell_judge`` -- xyz text in, the compact record out,
  the judge in a child process. On the shipped example ``ex_0001`` with the
  SMILES of the README quick start, the record says what ``delfin weddell
  full`` says (realism_score, n_findings, n_hard, the finding types);
* ``delfin.dashboard.weddell_check`` -- what the WEDDELL CHECK button
  judges (the structure on screen, its ensemble), which SMILES it takes and
  the HTML it shows, plus the button itself on a real editor;
* the ``weddell_judge`` tool of the ``delfin-ops`` server -- registered in
  the read-only block, passed by the gate, in the tool catalogue, and
  answering on ``ex_0001``.

The error paths are part of each: no structure, a bad mode or configuration,
a judge that is stopped at its time limit, a judge that dies.
"""

from __future__ import annotations

import json
import re
import subprocess
import sys
import time
from pathlib import Path

import pytest
from conftest import child_env

from delfin.common import weddell_judge as wj
from delfin.dashboard import weddell_check as wc

ROOT = Path(__file__).resolve().parents[1]
EX1 = ROOT / "examples" / "manta_constructions" / "structures" / "ex_0001.xyz"
EX2 = ROOT / "examples" / "manta_constructions" / "structures" / "ex_0002.xyz"
# The SMILES of ex_0001 and ex_0002, as delfin/weddell/README.md's quick start gives them.
SMI1 = "C1=CC2=CC=CC3=C2[N+](=C1)[Pd-2]1([Se]3)[Se]C2=C3C(=CC=C2)C=CC=[N+]31"
SMI2 = ("C1=CC2=CC=C3C=CC=[N+]4C3=C2[N+](=C1)[Cu-4]412([N+]3=CC=CC4=CC=C5C=CC=[N+]1C5=C43)"
        "[N+]1=CC=CC3=CC=C4C=CC=[N+]2C4=C31")
WATER = "3\nwater\nO 0.000 0.000 0.000\nH 0.757 0.586 0.000\nH -0.757 0.586 0.000\n"


def test_the_quick_start_smiles_are_the_readmes():
    readme = (ROOT / "delfin" / "weddell" / "README.md").read_text(encoding="utf-8")
    assert SMI1 in readme and SMI2.replace('"', "") in readme.replace("\n    ", "").replace('"', "")


# ---------------------------------------------------------------------------
# delfin.common.weddell_judge
# ---------------------------------------------------------------------------

def test_frames_are_read_with_and_without_a_header():
    assert wj.xyz_frames("O 0 0 0\nH 0.9 0 0") == [("", ["O 0 0 0", "H 0.9 0 0"])]
    two = WATER + WATER.replace("water", "second")
    frames = wj.xyz_frames(two)
    assert [c for c, _r in frames] == ["water", "second"]
    assert all(len(rows) == 3 for _c, rows in frames)
    assert wj.xyz_frames("") == [] and wj.xyz_frames("CCO") == []
    # A block whose rows do not match its count is not a frame.
    assert wj.xyz_frames("4\nshort\nO 0 0 0\nH 1 0 0\n") == []


def test_the_judge_configurations():
    assert wj.config_env("default") == {}
    paper = wj.config_env("paper_2026")
    assert paper["DELFIN_EYE_CORE_CHEM"] == "1" and paper["WEDDELL_ML_COLLAPSE"] == "1"
    assert all(v for v in paper.values())        # the commented, empty table path is skipped
    with pytest.raises(ValueError):
        wj.config_env("nope")


def test_the_compact_record_names_the_atoms_and_puts_hard_first():
    raw = {"realism_score": 1.5, "n_findings": 3, "n_hard": 1, "n_atoms": 3,
           "findings": [
               {"type": "soft", "where": "H1", "detail": "a", "severity": 2.0,
                "atoms": [1], "hard": False},
               {"type": "worse", "where": "H2", "detail": "b", "severity": 5.0,
                "atoms": [2], "hard": False},
               {"type": "hard_one", "where": "O0/H1", "detail": "c", "severity": 0.5,
                "atoms": [0, 1], "hard": True}],
           "group_theoretic": {"verdict": "single-structure", "n_theory": 7, "x": 1}}
    rec = wj.compact_record(raw, "full", ["O", "H", "H"], max_findings=2)
    assert [f["type"] for f in rec["findings"]] == ["hard_one", "worse"]
    assert rec["findings"][0]["atom_names"] == ["O0", "H1"]
    assert rec["findings_not_shown"] == 1
    assert rec["isomers"] == {"verdict": "single-structure", "n_theory": 7}
    assert wj.compact_record({"error": "boom"}, "full") == {"error": "boom"}


def _cli_full(path, smiles, tmp_path):
    # The private HOME of conftest.child_env, plus what the judge child gets (PYTHONPATH, hash seed).
    env = child_env(tmp_path)
    judge = wj._judge_child_env("default")
    env.update({k: judge[k] for k in ("PYTHONPATH", "PYTHONHASHSEED")})
    for k in wj._CRYSTAL_ENV:
        env.pop(k, None)
    out = subprocess.run([sys.executable, "-m", "delfin.weddell", "full", str(path), smiles],
                         capture_output=True, text=True, check=True, timeout=600,
                         env=env).stdout
    return json.loads(out)


def test_ex_0001_reads_as_the_command_line_does(tmp_path):
    rec = wj.judge_xyz(EX1.read_text(), SMI1)
    assert "error" not in rec, rec.get("error")
    assert rec["smiles_given"] is True and rec["notes"] == [] and rec["n_frames"] == 2
    frame = rec["frames"][0]
    assert frame["label"].startswith("ex_0001")
    cli = _cli_full(EX1, SMI1, tmp_path)
    assert frame["realism_score"] == cli["realism_score"]
    assert frame["n_findings"] == cli["n_findings"]
    assert frame["n_hard"] == cli["n_hard"]
    assert sorted(f["type"] for f in frame["findings"]) == sorted(f["type"] for f in cli["findings"])
    # The atoms are named in the convention of "where": symbol + zero-based index.
    for f in frame["findings"]:
        assert len(f["atom_names"]) == len(f["atoms"])
        assert all(re.fullmatch(r"[A-Z][a-z]?\d+", n) for n in f["atom_names"])
    assert frame["isomers"]["metal"] == "Pd" and frame["isomers"]["n_theory"] == 7


def test_without_a_smiles_the_graph_checks_are_skipped_and_it_says_so():
    rec = wj.judge_xyz(EX1.read_text(), "")
    assert rec["smiles_given"] is False
    assert any("no SMILES" in n and "skipped" in n for n in rec["notes"])
    assert "frames" in rec and "error" not in rec


def test_coverage_counts_the_built_isomers_against_polya():
    rec = wj.judge_xyz(EX2.read_text(), SMI2, mode="coverage")
    assert "error" not in rec, rec.get("error")
    iso = rec["coverage"]["isomers"]
    assert rec["coverage"]["n_frames"] == 16
    assert iso["metal"] == "Cu" and iso["n_theory"] is not None and "gap" in iso
    blind = wj.judge_xyz(EX2.read_text(), None, mode="coverage")
    assert blind["coverage"]["isomers"]["verdict"] == "no-theory"
    assert any("Polya" in n for n in blind["notes"])


def test_a_plain_smiles_reaches_the_judge_through_its_own_pool(monkeypatch):
    seen = {}

    def fake_child(request, env, timeout, **_kw):
        seen["request"] = request
        seen["pool"] = Path(env["EYE_SMILES_POOL"]).read_text()
        seen["env"] = env
        return [{"realism_score": 0.0, "n_findings": 0, "n_hard": 0, "findings": []}], None

    monkeypatch.setattr(wj, "_run_judge_child", fake_child)
    monkeypatch.setenv("WEDDELL_CRYSTAL_DIR", "/nowhere/crystals")
    monkeypatch.setenv("EYE_CCDC_DIR", "/nowhere/crystals")
    rec = wj.judge_xyz(WATER, "O")
    assert rec["frames"][0]["n_findings"] == 0
    # "O" has none of =#()[] and the eye would read it as a reference id;
    # handed over through the child's own pool it arrives as the SMILES.
    assert seen["request"]["smiles"] == wj._INPUT_ID
    assert seen["pool"].strip() == f"{wj._INPUT_ID}|O"
    # Reference-free: no crystal folder reaches the child.
    assert "WEDDELL_CRYSTAL_DIR" not in seen["env"] and "EYE_CCDC_DIR" not in seen["env"]
    assert seen["env"]["PYTHONHASHSEED"] == "0"


def test_no_key_or_token_reaches_the_judge_child(monkeypatch):
    """The child gets the system basics and the judge's own knobs, nothing else."""
    planted = {"ANTHROPIC_API_KEY": "sk-planted", "OPENAI_API_KEY": "sk-planted",
               "GH_TOKEN": "ghp-planted", "DELFIN_API_KEY": "planted",
               "WEDDELL_AUTH_TOKEN": "planted", "AWS_SECRET_ACCESS_KEY": "planted",
               "SOME_UNRELATED_SETTING": "planted", "CSD_HOME": "/nowhere"}
    for name, value in planted.items():
        monkeypatch.setenv(name, value)
    monkeypatch.setenv("WEDDELL2_SHORT_BOND", "1")
    monkeypatch.setenv("DELFIN_OXSTATE_CUT", "0.5")
    env = wj._judge_child_env("default")
    leaked = sorted(set(planted) & set(env))
    assert not leaked, leaked
    assert not [v for v in env.values() if "planted" in v]
    # The judge's own switches and the basics still arrive.
    assert env["WEDDELL2_SHORT_BOND"] == "1" and env["DELFIN_OXSTATE_CUT"] == "0.5"
    assert "PATH" in env and env["PYTHONHASHSEED"] == "0"
    paper = wj._judge_child_env("paper_2026")
    assert set(wj.config_env("paper_2026")) <= set(paper)


def test_the_paper_configuration_reaches_only_the_child(monkeypatch):
    seen = {}

    def fake_child(request, env, timeout, **_kw):
        seen["env"] = env
        return [{"findings": []}], None

    monkeypatch.setattr(wj, "_run_judge_child", fake_child)
    monkeypatch.delenv("DELFIN_EYE_CORE_CHEM", raising=False)
    wj.judge_xyz(WATER, "O", config="paper_2026")
    assert seen["env"]["DELFIN_EYE_CORE_CHEM"] == "1"
    import os
    assert "DELFIN_EYE_CORE_CHEM" not in os.environ


def test_error_paths_answer_and_never_raise(monkeypatch):
    assert "unknown mode" in wj.judge_xyz(WATER, "O", mode="measure")["error"]
    assert "unknown judge configuration" in wj.judge_xyz(WATER, "O", config="x")["error"]
    assert "no structure" in wj.judge_xyz("not an xyz", "O")["error"]
    assert "stopped after" in wj.judge_xyz(EX1.read_text(), SMI1, timeout=0.2)["error"]

    def dying_child(request, env, timeout, **_kw):
        return [], "the judge ended without an answer (exit 1): Traceback"

    monkeypatch.setattr(wj, "_run_judge_child", dying_child)
    assert "without an answer" in wj.judge_xyz(WATER, "O")["error"]

    def raising_child(request, env, timeout, **_kw):
        raise OSError("no interpreter")

    monkeypatch.setattr(wj, "_run_judge_child", raising_child)
    assert "OSError: no interpreter" in wj.judge_xyz(WATER, "O")["error"]


# ---------------------------------------------------------------------------
# delfin.dashboard.weddell_check
# ---------------------------------------------------------------------------

def _isomers_of(path):
    return [("\n".join(rows), len(rows), comment)
            for comment, rows in wj.xyz_frames(path.read_text())]


def test_the_ensemble_is_the_steppers_only_when_it_belongs_to_the_shown_structure():
    isomers = _isomers_of(EX2)
    shown = f"{isomers[0][1]}\nshown\n{isomers[3][0]}"
    text = wc.ensemble_text(shown, isomers)
    assert len(wj.xyz_frames(text)) == 16
    assert wc.ensemble_text(WATER, isomers) is None          # a structure pasted since
    assert wc.ensemble_text(shown, isomers[:1]) is None      # one frame is no ensemble


def test_the_smiles_is_the_typed_one_or_the_fitting_build():
    assert wc.choose_smiles("  O ", None, WATER) == ("O", [])
    smi, notes = wc.choose_smiles("CCO", None, WATER)
    assert smi == "CCO" and "does not have the heavy atoms" in notes[0]
    assert wc.choose_smiles("", "O", WATER) == ("O", [])
    smi, notes = wc.choose_smiles("", SMI1, WATER)
    assert smi is None and "was not used" in notes[0]
    assert wc.choose_smiles("", None, WATER) == (None, [])


def test_run_check_judges_the_shown_frame_and_the_ensemble(monkeypatch):
    calls = []

    def fake_judge(text, smiles, **kw):
        calls.append((len(wj.xyz_frames(text)), smiles, kw["mode"], kw.get("frames", "first"),
                      kw["config"]))
        return {"mode": kw["mode"], "config": kw["config"], "notes": [], "frames": [],
                "coverage": {"isomers": {}}}

    monkeypatch.setattr(wc._wj, "judge_xyz", fake_judge)
    isomers = _isomers_of(EX2)
    shown = f"{isomers[0][1]}\nshown\n{isomers[0][0]}"
    out = wc.run_check(shown, isomers=isomers, built_from=SMI2, config="paper_2026")
    assert out["smiles"] == SMI2
    assert calls == [(1, SMI2, "full", "first", "paper_2026"),
                     (16, SMI2, "coverage", "first", "paper_2026")]
    calls.clear()
    wc.run_check(shown, isomers=isomers, built_from=SMI2, scope="all")
    assert calls[0][:4] == (16, SMI2, "full", "all")
    calls.clear()
    out = wc.run_check(shown, isomers=isomers)               # no SMILES: no coverage
    assert [c[2] for c in calls] == ["full"] and out["coverage"] is None
    assert any("geometry alone" in n and "type it beside WEDDELL CHECK" in n
               for n in out["notes"])


def test_the_panel_shows_scores_findings_atoms_and_the_isomer_axis():
    result = {"smiles": "O<script>", "notes": ["a note"], "coverage": {
        "n_frames": 16, "coverage": {"isomers": {
            "verdict": "complete", "n_built_distinct": 2, "n_theory": 2, "gap": 0,
            "metal": "Cu", "cn": 6, "dedup_method": "molbar"}}},
        "full": {"config": "default", "notes": [], "frames": [{
            "index": 0, "label": "ex_0001", "realism_score": 0.0, "n_findings": 1,
            "n_hard": 0, "findings": [{
                "type": "aromatic_bla", "where": "C1/C2", "detail": "BLA <0.27A>",
                "severity": 1.092, "hard": False, "atoms": [1, 9],
                "atom_names": ["C1", "N9"]}]}]}}
    page = wc.check_html(result)
    for text in ("score 0.0", "1 point to check", "aromatic bla",
                 "Aromatic ring with alternating bond lengths", "Worth a look",
                 "C1, N9", "1.092", "a note",
                 "2 of 2 possible isomers built", "gap 0", "complete"):
        assert text in page, text
    assert "Must be fixed" not in page          # no empty group heading
    assert "<script>" not in page and "BLA &lt;0.27A&gt;" in page
    failed = wc.check_html({"error": "no structure on screen"})
    assert "no structure on screen" in failed
    judged_wrong = wc.check_html({"full": {"error": "the judge was stopped after 600 s"}})
    assert "judge error: the judge was stopped" in judged_wrong


def test_the_whole_check_on_ex_0001_as_the_dashboard_runs_it(tmp_path):
    isomers = _isomers_of(EX1)
    shown = f"{isomers[0][1]}\nConverted from SMILES\n{isomers[0][0]}"
    # As installed, the check reads what the command line reads.
    out = wc.run_check(shown, isomers=isomers, built_from=SMI1, config="default")
    frame = out["full"]["frames"][0]
    assert frame["n_findings"] == _cli_full(EX1, SMI1, tmp_path)["n_findings"]
    assert out["coverage"]["coverage"]["isomers"]["metal"] == "Pd"
    page = wc.check_html(out)
    assert "score " in page and "Ensemble" in page


def _an_editor(text):
    pytest.importorskip("ipywidgets")
    import tempfile
    import ipywidgets as widgets
    from delfin.dashboard import structure_editor
    from delfin.dashboard.context import DashboardContext

    room = Path(tempfile.mkdtemp())
    for name in ("calc", "archive", "office"):
        (room / name).mkdir()
    ctx = DashboardContext(calc_dir=room / "calc", archive_dir=room / "archive",
                           office_dir=room / "office")
    ctx.run_js = lambda _script: None
    state = {}
    part = structure_editor.build(
        ctx, state=state, coords_widget=widgets.Textarea(value=text),
        viewer_height=560,
        schedule_ui_update=lambda func, *a, **k: func(*a, **k),
        update_view=lambda *a, **k: None,
        get_smiles_charge=lambda *a, **k: None)
    return part, state


def _wait_for(widget, needle, timeout=60.0):
    end = time.time() + timeout
    while time.time() < end:
        if needle in widget.value:
            return True
        time.sleep(0.05)
    return False


def test_the_button_on_a_real_editor(monkeypatch):
    part, state = _an_editor("")
    assert "weddell_check_row" in part.exported
    part.weddell_check_button.click()
    assert "no structure on screen" in part.weddell_output.value

    seen = {}

    def fake_run_check(shown, **request):
        seen.update(request, shown=shown)
        return {"smiles": request["typed_smiles"], "notes": [], "coverage": None,
                "full": {"config": request["config"], "notes": [], "frames": [{
                    "index": 0, "label": "", "realism_score": 0.25, "n_findings": 0,
                    "n_hard": 0, "findings": []}]}}

    monkeypatch.setattr(wc, "run_check", fake_run_check)
    part, state = _an_editor(WATER)
    # Nothing was built from a SMILES: the field for one is offered.
    assert part.weddell_smiles.layout.display == ""
    part.weddell_smiles.value = "O"
    part.weddell_check_button.click()
    assert _wait_for(part.weddell_output, "score 0.25")
    # Always the best judge configuration DELFIN ships; there is no choice to make.
    assert seen["shown"] == WATER and seen["config"] == "best"
    assert seen["typed_smiles"] == "O" and seen["scope"] == "shown"

    def broken_run_check(shown, **request):
        raise RuntimeError("judge exploded")

    monkeypatch.setattr(wc, "run_check", broken_run_check)
    part.weddell_check_button.click()
    assert _wait_for(part.weddell_output, "RuntimeError: judge exploded")


def test_both_tabs_place_the_row():
    for tab in ("tab_submit.py", "tab_orca_builder.py"):
        source = (ROOT / "delfin" / "dashboard" / tab).read_text(encoding="utf-8")
        assert "weddell_check_row" in source, tab


# ---------------------------------------------------------------------------
# The agent tool
# ---------------------------------------------------------------------------

def test_the_tool_is_registered_read_only_and_catalogued():
    from delfin import api
    from delfin.agent.api_client import _MCP_READONLY_TOOL_BASES
    server = (ROOT / "delfin" / "ops_server" / "server.py").read_text(encoding="utf-8")
    start = server.index("# Read-only — register module functions directly")
    end = server.index("# P1 — statistical plots", start)
    assert 'mcp.tool(name="weddell_judge")' in server[start:end]
    assert "weddell_judge" in _MCP_READONLY_TOOL_BASES
    entry = next(e for e in api._TOOL_CATALOG if e["name"] == "weddell_judge")
    assert entry["category"] == "geometry"
    described = api.describe_tool("weddell_judge")
    assert "read-only" in described["docstring"]


def test_the_tool_schema():
    import inspect
    from delfin.ops_server import server as ops
    params = inspect.signature(ops.tool_weddell_judge).parameters
    assert list(params) == ["path", "xyz", "smiles", "mode", "config", "max_findings"]
    assert all(p.default is not inspect.Parameter.empty for p in params.values())
    assert params["mode"].default == "full" and params["config"].default == "best"


@pytest.mark.parametrize("mode", ["default", "acceptEdits", "bypassPermissions", "plan"])
def test_the_gate_lets_the_tool_through_in_every_mode(tmp_path, mode):
    from delfin.agent.api_client import KitToolPermissions, _doc_executor
    perms = KitToolPermissions(workspace=tmp_path, mode=mode)
    verdict = _doc_executor._gate_mcp_tool("mcp__delfin-ops__weddell_judge",
                                           {"path": str(EX1), "smiles": SMI1}, perms)
    assert verdict is None


def test_the_gate_still_refuses_a_secret_path(tmp_path):
    from delfin.agent.api_client import KitToolPermissions, _doc_executor
    perms = KitToolPermissions(workspace=tmp_path, mode="default")
    verdict = _doc_executor._gate_mcp_tool("mcp__delfin-ops__weddell_judge",
                                           {"path": str(tmp_path / ".env")}, perms)
    assert verdict is not None and "secret" in verdict


def test_the_tool_answers_on_ex_0001_and_writes_nothing(tmp_path, tmp_path_factory):
    from delfin.ops_server import server as ops
    cli_home = tmp_path_factory.mktemp("cli_home")
    copy = tmp_path / "ex_0001.xyz"
    copy.write_text(EX1.read_text())
    before = sorted(p.name for p in tmp_path.iterdir())
    out = json.loads(ops.tool_weddell_judge(path=str(copy), smiles=SMI1))
    assert "error" not in out, out
    frame = out["frames"][0]
    assert frame["n_findings"] == _cli_full(EX1, SMI1, cli_home)["n_findings"]
    assert {"realism_score", "n_hard", "findings", "isomers"} <= set(frame)
    assert sorted(p.name for p in tmp_path.iterdir()) == before
    assert copy.read_text() == EX1.read_text()
    by_text = json.loads(ops.tool_weddell_judge(xyz=EX2.read_text(), smiles=SMI2,
                                                mode="coverage"))
    assert by_text["coverage"]["isomers"]["metal"] == "Cu"


def test_the_tool_error_paths():
    from delfin.ops_server import server as ops
    both = json.loads(ops.tool_weddell_judge(path=str(EX1), xyz=WATER))
    assert "exactly one" in both["error"]
    neither = json.loads(ops.tool_weddell_judge())
    assert "exactly one" in neither["error"]
    missing = json.loads(ops.tool_weddell_judge(path="/nowhere/at/all.xyz"))
    assert "no such file" in missing["error"]
    bad_mode = json.loads(ops.tool_weddell_judge(xyz=WATER, mode="inspect"))
    assert "unknown mode" in bad_mode["error"]


def test_a_finding_reads_in_plain_words_and_says_what_to_do():
    """What is wrong, in words; must it be fixed or is it worth a look; where."""
    result = {"smiles": "CC(=O)O", "notes": [], "coverage": None, "full": {
        "config": "default", "notes": [], "frames": [{
            "index": 0, "gate_score": 4.168, "n_findings": 2, "n_hard": 1,
            "findings": [
                {"type": "topodiag_missing", "hard": True, "severity": 3.0123456,
                 "atoms": [1, 2], "atom_names": ["C1", "O2"],
                 "detail": "SMILES organic bond C-O missing"},
                {"type": "smiles_hyb-angle", "hard": False, "severity": 0.91923956399,
                 "atoms": [1], "atom_names": ["C1"], "detail": "SP2 angle off"}]}]}}
    page = wc.check_html(result, scope_id="s1")
    assert "Not realistic yet: 1 problem to fix, 1 point to check" in page
    assert page.index("Must be fixed") < page.index("Bond from the SMILES is missing") \
        < page.index("Worth a look") < page.index("Angle does not fit")
    assert "0.91923956399" not in page and "0.919" in page     # rounded, in the tooltip
    assert "score 4.17" in page and "lower is better" in page
    assert "click it to keep them marked" in page
    assert wc.plain_words("some_new_kind") == "Some new kind"   # unknown: its own name
    assert wc.plain_words("core_bond") == "Bond length outside the usual range"


def test_a_click_keeps_the_atoms_marked_and_a_second_click_lets_go():
    page = wc.check_html({"smiles": None, "notes": [], "coverage": None, "full": {
        "config": "default", "notes": [], "frames": [{
            "index": 0, "n_findings": 1, "n_hard": 1, "findings": [{
                "type": "severe_overlap", "hard": True, "severity": 2,
                "atoms": [0, 2], "atom_names": ["O0", "H2"]}]}]}}, scope_id="s1")
    assert "onclick=" in page and "__delfinWeddellPin" in page
    assert "[&quot;O0&quot;, &quot;H2&quot;]" in page          # names for the labels
    js = wc.mark_js()
    for part in ("__delfinWeddellPin=function", "addLabel", "addCylinder",
                 "W.__delfinWeddellPins[scope]=null"):
        assert part in js, part
