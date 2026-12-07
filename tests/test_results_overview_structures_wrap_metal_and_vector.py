"""Results-Overview structures: wrapping, metals kept, vector PDFs.

Three behaviours the overview tab / exports must show:
- a long SMILES wraps inside its table cell instead of running off;
- the 2D drawing keeps the coordination metal (fresh draw beats the
  stale, metal-stripped SMILES.png of older runs);
- the LaTeX 3D images are vector PDFs, not rasters.
"""

import pathlib
import sys

from delfin.analysis import results_overview as ro
from delfin.dashboard import tab_results_overview as tab


def test_a_long_smiles_wraps_in_the_table_cell():
    col = [{"id": "smiles", "label": "SMILES"}]
    rows = [{"label": "c", "path": None, "values": {"smiles": "C" * 500}}]
    html = tab.rows_to_markdownish(col, rows)
    assert "overflow-wrap:anywhere" in html
    assert "word-break:break-all" in html
    # the SMILES VALUE cell must wrap; the label cell keeps nowrap on
    # purpose -- so assert on the value-cell style, not the whole body
    body = html.split("<tbody>")[1]
    value_cell = body.split("CCCC", 1)[0]
    assert "white-space:normal;overflow-wrap:anywhere" in value_cell
    assert "C" * 500 in html  # nothing cut


def test_the_2d_draw_keeps_the_coordination_metal():
    smi = "[Fe](C)(C)(n1ccccc1)"
    png = ro.smiles_png_bytes(smi)
    assert png and png[:4] == b"\x89PNG"
    svg = ro.smiles_svg_bytes(smi)
    assert svg and b"atom-0" in svg  # the metal atom glyph is drawn


def test_metal_parse_fallback_never_loses_the_metal():
    mol = ro._parse_smiles_keep_metals("[Fe](C)(C)(n1ccccc1)")
    assert mol is not None
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    assert "Fe" in syms
    # organic regression: unchanged parsing
    m2 = ro._parse_smiles_keep_metals("CCOc1ccccc1")
    assert m2 is not None and m2.GetNumAtoms() == 9


def test_the_latex_3d_images_are_vector_pdfs(tmp_path):
    calc = _fixture_calc(tmp_path)
    for fn in (ro.initial_xyz_png_bytes, ro.optimized_3d_png_bytes):
        pdf = fn(calc, fmt="pdf")
        assert pdf[:5] == b"%PDF-", f"{fn.__name__} ignored fmt=pdf"
        assert b"/Subtype /Image" not in pdf  # no raster XObject


def _fixture_calc(tmp_path):
    """An anonymised run with a metal, built per test.

    This used to search a colleague's cluster home and skip when it was not
    mounted, so the vector-PDF check ran on exactly one machine in the
    world. ``DELFIN_TEST_CALC_DIR`` is still honoured for a developer with
    real data.
    """
    import os
    import sys

    override = os.environ.get("DELFIN_TEST_CALC_DIR")
    if override and os.path.isdir(override):
        for name in sorted(os.listdir(override)):
            path = os.path.join(override, name)
            if os.path.isdir(path) and os.path.exists(
                    os.path.join(path, "initial.xyz")):
                return path
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "fixtures",
                                    "results_overview"))
    import stand_in_run as fixture
    return fixture.build_run(str(tmp_path / "run"))


import os
import shutil
import subprocess
import tempfile

import pytest


def test_a_long_smiles_wraps_in_the_latex_details_page():
    r"""\texttt never breaks: the block must split it into real lines.

    Regression: the emitted source joined 60-char pieces with ``\\``,
    which is illegal inside \texttt ("there is no line here to end"),
    and \allowbreak did not break either (measured: two Overfull \hbox
    of 91 pt on a real export). Splitting on the RAW smiles also keeps a
    TeX escape such as ``\#`` in one piece.
    """
    smiles = "C" * 180
    block = tab.latex_smiles_block(
        smiles, tab.ResultsOverviewPanel._tex_escape)

    assert block.count(r"\texttt{") == 4          # 180 / 50 -> 4 lines
    for part in block.split(r"\texttt{")[1:]:
        body = part.split("}")[0]
        assert "\\\\" not in body, "a \\ inside \\texttt is illegal"
    assert block.count("C") == 180                # nothing lost, doubled


def test_a_tex_escape_sequence_is_not_cut_in_half():
    """A SMILES with a TeX special keeps the escape in one piece."""
    smiles = "C" * 49 + "#" + "C" * 20
    block = tab.latex_smiles_block(
        smiles, tab.ResultsOverviewPanel._tex_escape)
    assert r"\#" in block
    assert "\\\n#" not in block


def test_a_long_smiles_leaves_no_overfull_line(tmp_path):
    """The arbiter: pdflatex must report no Overfull \hbox."""
    if shutil.which("pdflatex") is None:
        pytest.skip("pdflatex not available in this environment")

    block = tab.latex_smiles_block(
        "C" * 180, tab.ResultsOverviewPanel._tex_escape)
    tex = "\n".join([
        r"\documentclass[a4paper]{article}",
        r"\usepackage[margin=2cm]{geometry}",
        r"\begin{document}",
        r"\textbf{SMILES:}\\",
        block,
        r"\end{document}",
    ])
    env = dict(os.environ)
    texmf = tempfile.mkdtemp(prefix="texmf_")
    os.makedirs(os.path.join(texmf, "web2c"), exist_ok=True)
    for var in ("TEXMFHOME", "TEXMFVAR", "VARTEXMF"):
        env[var] = texmf
    with tempfile.TemporaryDirectory() as td:
        with open(os.path.join(td, "doc.tex"), "w", encoding="utf-8") as fh:
            fh.write(tex)
        proc = subprocess.run(
            ["pdflatex", "-interaction=nonstopmode", "doc.tex"],
            cwd=td, capture_output=True, timeout=300, env=env)
        log_path = os.path.join(td, "doc.log")
        log = (open(log_path, errors="replace").read()
               if os.path.exists(log_path) else "")
    assert proc.returncode == 0, log[-800:]
    assert "Overfull \\hbox" not in log, log[-800:]
