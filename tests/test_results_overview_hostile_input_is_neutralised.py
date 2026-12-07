"""A coordinate file is data from outside: it cannot become HTML or LaTeX.

Input: a calculation directory whose ``initial.xyz`` and ``<stage>.inp``
carry hostile first-column tokens -- ``<img src=x onerror=...>``,
``\\input{/etc/hostname}``, ``\\end{verbatim}``, ``$...$``, ``{}``.

Output: the three places that turn a coordinate file into rendered text --
``molecular_formula`` -> ``formula_to_html`` (the results table) and
``formula_to_latex`` (the LaTeX/PDF export), and ``_parse_orca_inp_xyz``
(stage geometry, whose symbols reach the same two formatters) -- must not
pass a tag through, must not pass a TeX command through unescaped, and must
not read a file the token names.

Why this file exists: the parser used ``str.capitalize()`` on the first
column and the formatters interpolated the result unescaped, so a hostile
``initial.xyz`` was a cross-site-scripting and a LaTeX-injection primitive.
The allow-list in ``atom_mapping.is_element_symbol`` is the first line and
this file is the second: it checks the rendered output, not the parser's
return value, because a parser that rejects later can still leave one bad
row rendered.

A test that only asserts "no exception" would pass on the broken code. Each
assertion below names a string that must be ABSENT (or present escaped)
from the rendered output, and the same test asserts the benign formula
still renders with its subscripts -- so a formatter that returned "" for
everything fails here too.
"""

from __future__ import annotations

import os

import pytest

from delfin.analysis import results_overview as ro

# ``atom_mapping.is_element_symbol`` is imported inside the one test that
# names it, not at module level: on the base tree it does not exist yet, and
# a module-level import would turn all five tests into a collection error.
# Each security test below must fail on the base for the reason it states --
# a live tag, a live ``\\input`` -- not because a name was missing.

# The tokens a hostile file carries. Each is a real attack on a different
# layer: a tag, a file read, a verbatim-block escape, and a math break.
# The tag has NO SPACES on purpose: the coordinate parser splits on
# whitespace, so a spaced tag is dropped by the split and never reached the
# formatter -- only a single token can get through, and that is the vector
# that has to be closed. Measured on the base tree: a spaced tag left
# `html has live tag: False` while the no-space tag left `True`.
HOSTILE = [
    "<img/src=x/onerror=alert(1)>",
    "\\input{/etc/hostname}",
    "\\end{verbatim}",
    "$x$",
    "{}\\",
]


def _calc_dir(tmp_path, atoms):
    """A calc dir whose initial.xyz holds ``atoms`` as (symbol, x, y, z)."""
    d = tmp_path / "calc"
    d.mkdir()
    lines = [str(len(atoms)), "hostile"]
    for sym, x, y, z in atoms:
        lines.append(f"{sym} {x} {y} {z}")
    (d / "initial.xyz").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(d)


def test_the_allow_list_rejects_a_token_and_keeps_a_real_element():
    """``is_element_symbol`` is the one gate both parsers call.

    Both directions in one test: ``Si`` passes (the duplicate-key bug that
    made ruff F601 fire was the same table), and every hostile token fails.
    """
    from delfin.atom_mapping import is_element_symbol

    for good in ("C", "H", "Fe", "Si", "Zn", "Og", "I"):
        assert is_element_symbol(good), good
    for bad in HOSTILE + ["Xx", "cl", "FE", "", " ", "C1"]:
        assert not is_element_symbol(bad), bad


def test_a_hostile_first_column_never_reaches_the_html_table(tmp_path):
    """No tag survives into the table; the benign atoms still render.

    The formula is built from ``initial.xyz`` by the product function
    (``molecular_formula``), not assembled in the test, so this measures the
    path the dashboard takes.
    """
    atoms = [("C", 0.0, 0.0, 0.0), ("H", 1.0, 0.0, 0.0)]
    atoms += [(tok, float(i), 1.0, 0.0) for i, tok in enumerate(HOSTILE)]
    formula = ro.molecular_formula(_calc_dir(tmp_path, atoms))
    assert formula == "CH", f"only the two real atoms may count, got {formula!r}"

    html = ro.formula_to_html(formula)
    assert "<img" not in html.lower()
    assert "onerror" not in html.lower()
    # The benign case still renders: a formatter that emptied itself fails.
    assert ro.formula_to_html("C33H22N4NiO") == "C<sub>33</sub>H<sub>22</sub>N<sub>4</sub>NiO"


def test_a_hostile_first_column_never_reaches_the_latex_export(tmp_path):
    """No TeX command, no file read, no verbatim escape in the .tex output."""
    atoms = [(tok, float(i), 0.0, 0.0) for i, tok in enumerate(HOSTILE)]
    formula = ro.molecular_formula(_calc_dir(tmp_path, atoms))
    assert formula is None, f"a file of hostile tokens has no formula, got {formula!r}"

    for bad in HOSTILE:
        out = ro.formula_to_latex(bad)
        # The command must arrive escaped: `\textbackslash{}input`, never a
        # live `\input` that TeX would execute.
        assert "\\input{" not in out, out
        assert "\\end{" not in out, out
        # `$` and the braces are escaped too, so the math mode cannot be
        # broken out of.
        assert out.count("$") == 0 or "\\$" in out, out

    # And the benign formula still gets its subscripts.
    assert ro.formula_to_latex("C33H22N4NiO") == "C$_{33}$H$_{22}$N$_{4}$NiO"


def test_the_orca_input_parser_rejects_a_hostile_atom_line(tmp_path):
    """``_parse_orca_inp_xyz`` reads stage geometry and feeds the same exporters.

    A hostile line is dropped rather than carried into the atom list, and
    the real atoms around it are kept -- so the rejection is per line, not a
    file-level bail that would silently lose a whole stage.
    """
    inp = tmp_path / "red_step_1.inp"
    inp.write_text(
        "! PBE def2-SVP\n"
        "* xyz 0 1\n"
        "C 0.0 0.0 0.0\n"
        "<img src=x onerror=alert(1)> 1.0 0.0 0.0\n"
        "\\input{/etc/hostname} 2.0 0.0 0.0\n"
        "H 3.0 0.0 0.0\n"
        "*\n",
        encoding="utf-8",
    )
    atoms = ro._parse_orca_inp_xyz(str(inp))
    syms = [a[0] for a in atoms]
    assert syms == ["C", "H"], syms


def test_the_hostile_token_is_not_a_path_the_parser_opens(tmp_path):
    """``\\input{/etc/hostname}`` is a token, never a path this code reads.

    The LaTeX route read a file only because the token was interpolated into
    the .tex source; asserting that the token stays data is the point. The
    path is named in the token, never opened here, so the test does not care
    whether this host has that file -- and it must not skip on one that
    does not, because a skipped test proves nothing.
    """
    target = "/etc/hostname"
    atoms = [("C", 0.0, 0.0, 0.0), (f"\\input{{{target}}}", 1.0, 0.0, 0.0)]
    formula = ro.molecular_formula(_calc_dir(tmp_path, atoms))
    assert formula == "C"
    assert "hostname" not in ro.formula_to_latex("\n" + formula)
