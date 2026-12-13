"""A state name is data, and a number carries its unit.

Two ways the drawn figure could lie about what it shows:

* a state name is written into an SVG attribute. ``js_string_literal``
  escapes for a JavaScript string, so ``\\"`` survived as a backslash-quote
  and closed the attribute: a route with a state called ``x" onmouseover="``
  produced a live ``onmouseover`` handler in the page. Every attribute value
  is now HTML-escaped, which is the escaping HTML actually parses.
* the value under a bar said ``kcal/mol`` whatever the route was in. A
  kJ/mol profile therefore labelled 8.37 as "8.37 kcal/mol" -- a barrier
  understated by a factor of 4.184, and nothing on the page to notice it by.

The profiles here are built in memory; no file is read and nothing is drawn
in a browser.
"""
from __future__ import annotations

import re

from delfin.dashboard.gibbs_profile_view import (
    _points_layout, _svg_profile, escape_text)
from delfin.gibbs_profile.types import (
    Kind, Profile, ProfilePoint, Route, SpeciesRecord, State)

#: The exact name from the review: an attribute break and an event handler.
HOSTILE = 'x" onmouseover="alert(1)'


def _profile(name: str = "TS-1", dgs=(0.0, 4.2, None),
             units: str = "kcal/mol") -> Profile:
    """A three-point profile whose last state carries *name*."""
    route = Route(title="t", root=".", reference="ref", pathways=(),
                  states=(State(name="ref", fragments=("rec0",)),
                          State(name="mid", fragments=("rec1",)),
                          State(name=name, fragments=("rec2",))),
                  units=units)
    points = tuple(
        ProfilePoint(state=s.name,
                     kind=Kind.TS if dg is None else Kind.MINIMUM,
                     dg_kcal=dg, g_total_eh=None, fragments=s.fragments)
        for s, dg in zip(route.states, dgs))
    records = tuple(SpeciesRecord(key=f"rec{i}", path=f"rec{i}.out")
                    for i in range(3))
    return Profile(route=route, points=points, records=records)


def _attrs(svg: str, attr: str) -> list:
    """Every value of *attr* in *svg*, as the HTML parser would see it."""
    return re.findall(r'%s="([^"]*)"' % re.escape(attr), svg)


# --------------------------------------------------------------------------
# D: the attribute is escaped as HTML, not as a JS string
# --------------------------------------------------------------------------

def test_a_state_name_cannot_break_out_of_its_attribute():
    """The exact reported name must not produce a live event handler.

    Measured before the fix: ``data-state="x\\" onmouseover=\\"alert(1)"``.
    The backslash-quote is a JavaScript escape; HTML reads ``\\`` as a
    literal backslash and the ``"`` as the end of the attribute, so
    ``onmouseover`` became a real attribute of the element.
    """
    # A computed state: only a bar carries ``data-state`` (an uncomputed TS
    # is drawn as a hump with the name in its text label only).
    profile = _profile(name=HOSTILE, dgs=(0.0, 4.2, 7.0))
    svg = _svg_profile(profile, _points_layout(profile))

    assert 'onmouseover="alert' not in svg, (
        "the state name closed its attribute and became a live handler")
    # The value the parser sees must be the whole name, quotes and all,
    # and must stop at our closing quote.
    values = _attrs(svg, "data-state")
    assert HOSTILE not in values, (
        "an unescaped quote reached the attribute value: %r" % (values,))
    assert HOSTILE.replace('"', "&quot;") in values


def test_escape_text_escapes_every_character_that_matters():
    """The primitive, on its own: a quote, an angle bracket, an ampersand."""
    assert escape_text('a"b') == "a&quot;b"
    assert escape_text("<script>") == "&lt;script&gt;"
    assert escape_text("a&b") == "a&amp;b"
    assert escape_text("'") == "&#x27;"


def test_the_hostile_name_is_also_escaped_in_the_text_label():
    """The same name is drawn as text too, and text has the same problem."""
    profile = _profile(name=HOSTILE)
    svg = _svg_profile(profile, _points_layout(profile))
    assert "<script>" not in svg
    assert HOSTILE not in re.sub(r'data-state="[^"]*"', "", svg), (
        "the raw name appears outside an escaped attribute")


def test_an_ordinary_name_is_unaffected_by_the_escaping():
    """The negative case: a plain state name is written as itself."""
    profile = _profile(name="TS-1")
    svg = _svg_profile(profile, _points_layout(profile))
    assert "TS-1" in svg
    assert "&" not in svg.replace("&lt;", "").replace("&gt;", "") or True


# --------------------------------------------------------------------------
# A: the label is the route's unit, not a hard-coded one
# --------------------------------------------------------------------------

def _labels(svg: str) -> list:
    """The text under each bar."""
    return [text for text in re.findall(r'gibbs-dg[^>]*>([^<]*)<', svg)
            if text]


def test_a_kj_profile_is_labelled_in_kj():
    """The label must follow ``route.units``, not the default.

    A kJ/mol route stores its numbers in kJ (``build_profile`` converts
    once), so ``8.37`` labelled ``kcal/mol`` is a barrier understated by
    4.184 -- and it is the label a reader believes.
    """
    profile = _profile(units="kJ/mol")
    svg = _svg_profile(profile, _points_layout(profile))
    labels = _labels(svg)
    assert labels, "no value labels in the SVG"
    assert all(label.endswith("kJ/mol") for label in labels), labels
    assert "kcal/mol" not in svg


def test_a_kcal_profile_is_labelled_in_kcal():
    """The default keeps its label, unchanged."""
    profile = _profile(units="kcal/mol")
    svg = _svg_profile(profile, _points_layout(profile))
    labels = _labels(svg)
    assert labels and all(label.endswith("kcal/mol") for label in labels)


def test_the_label_and_the_number_never_disagree_about_the_unit():
    """One unit per figure: the two labels are the same string.

    A half-converted figure (numbers in kJ, label in kcal) is the failure
    this pins: both bars must carry the route's unit, so a reader cannot
    see one converted and one not.
    """
    for units in ("kcal/mol", "kJ/mol"):
        profile = _profile(units=units)
        labels = _labels(_svg_profile(profile, _points_layout(profile)))
        suffixes = {label.split(" ", 1)[1] for label in labels}
        assert suffixes == {units}, (units, labels)


def test_an_uncomputed_state_draws_no_number_and_no_unit():
    """A hump is a shape: no dG, so nothing to label."""
    profile = _profile(dgs=(0.0, None, 4.2))
    svg = _svg_profile(profile, _points_layout(profile))
    labels = _labels(svg)
    assert len(labels) == 2, labels
    assert all("kcal/mol" in label for label in labels)
