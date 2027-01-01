"""The ORCA Builder's Copy button hands the coordinates to the page as a
string, never as markup.

The copy sends a script that holds the XYZ text. That text was written with
``json.dumps``, which leaves ``<`` and ``>`` alone: coordinates whose text
holds ``</script>`` closed the script element early wherever the script is
parsed as HTML, and what followed was read as markup. The Calculations
browser and the Remote Archive copy through ``helpers.js_string_literal``;
the Builder now does too.

Driven through the real tab: the text is typed into the coordinate box and
the Copy button is clicked.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from types import SimpleNamespace

import pytest

pytest.importorskip("ipywidgets")

from delfin.dashboard import tab_orca_builder  # noqa: E402

HOSTILE_TAIL = "</script><img src=x onerror=alert(1)>&amp;"
COORDS = f"H 0 0 0 {HOSTILE_TAIL}\nH 0 0 0.74\n"


def _copy_script(tmp_path, coords):
    scripts = []
    ctx = SimpleNamespace(
        backend=SimpleNamespace(), calc_dir=Path(tmp_path),
        run_js=lambda script, *a, **k: scripts.append(str(script)),
        add_init_js=lambda *_: None)
    _tab, refs = tab_orca_builder.create_tab(ctx)
    refs["orca_coords"].value = coords
    scripts.clear()
    refs["orca_copy_coords_btn"].click()
    copies = [s for s in scripts if "const text=" in s]
    assert copies, "no copy script was sent"
    return copies[-1]


def _copied_literal(script):
    """The literal the copy script assigns to ``text``."""
    match = re.search(r'const text=("(?:[^"\\]|\\.)*");', script)
    assert match, script[:200]
    return match.group(1)


def test_the_builder_copies_coordinates_as_a_string(tmp_path):
    literal = _copied_literal(_copy_script(tmp_path, COORDS))
    for forbidden in ("<", ">", "&"):
        assert forbidden not in literal, literal
    # JSON string syntax is a subset of JavaScript's: this is what the page
    # reads back -- the whole text, the hostile part included.
    text = json.loads(literal)
    assert HOSTILE_TAIL in text, text
    assert text.splitlines()[-1] == "H 0 0 0.74", text


def test_ordinary_coordinates_are_copied_unchanged(tmp_path):
    """The control: plain coordinates reach the page as they were typed."""
    literal = _copied_literal(_copy_script(tmp_path, "O 0 0 0\nH 0.96 0 0\n"))
    text = json.loads(literal)
    assert text.splitlines()[-2:] == ["O 0 0 0", "H 0.96 0 0"], text
