"""A vector structure card in the agent chat reserves its box, like a PNG did.

Input: a real RDKit SVG and a real PNG, base64-encoded the way the chat
cards embed them, and a ``.smi`` artifact rendered as a card.

Output: ``_img_box_b64`` returns the ``width``/``height`` attributes for
both formats, and the card's ``<img>`` carries them.

Why: the browser reserves an image's box only when the tag names its size;
without it the image is 0 px tall until decoded and the chat jumps on
every update. The PNG cards had the box. The SVG cards that replaced them
lost it: RDKit's SVG puts an XML prolog and four namespace attributes in
front of ``width=``, and the 192-byte head that was decoded ended before
it -- so the box came back empty.
"""

from __future__ import annotations

import base64
import re

import pytest

pytest.importorskip("rdkit")

from delfin.dashboard import tab_agent  # noqa: E402


def _rdkit_svg(width=560, height=400):
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D
    mol = Chem.MolFromSmiles("c1ccccc1CCO")
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText().encode("utf-8")


def _rdkit_png(width=320, height=240):
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D
    mol = Chem.MolFromSmiles("c1ccccc1CCO")
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def test_an_rdkit_svg_gets_its_box():
    svg = _rdkit_svg(560, 400)
    # The premise: the size really sits beyond the old 192-byte head.
    assert svg.index(b"width=") > 192
    b64 = base64.b64encode(svg).decode("ascii")
    assert tab_agent._img_box_b64(b64) == ' width="560" height="400"'


def test_a_png_keeps_its_box():
    b64 = base64.b64encode(_rdkit_png(320, 240)).decode("ascii")
    assert tab_agent._img_box_b64(b64) == ' width="320" height="240"'


def test_the_smiles_card_image_names_its_size(tmp_path):
    path = tmp_path / "structure.smi"
    path.write_text("c1ccccc1CCO\n", encoding="utf-8")
    html = tab_agent._render_artifact_body(path)
    tag = re.search(r'<img src="data:image/svg\+xml;base64,[^"]+"([^>]*)>',
                    html)
    assert tag, html[:300]
    assert re.search(r'width="\d+" height="\d+"', tag.group(1)), tag.group(1)
