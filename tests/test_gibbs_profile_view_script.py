"""The inline script carries the four gestures and the payload contract.

RED before this branch's view rework for the reason this file names: the
base has no ``gibbs_profile_js`` module at all, so the import fails. Green
afterwards. The assertions are on the produced STRING -- no browser, no
network -- so they run on every machine, including the login node's CI.
"""
import json

from delfin.dashboard.gibbs_profile_js import (
    PROFILE_CSS, pathway_mode_js, profile_js, reset_js, zoom_js)

from delfin.dashboard.gibbs_profile_view import SYNC_CSS, ProfileView


def js():
    return profile_js(SYNC_CSS)


def test_the_script_binds_wheel_zoom():
    assert 'addEventListener("wheel"' in js()
    assert 'viewBox' in js()
    assert 'setBox' in js()


def test_the_script_binds_drag_to_pan():
    text = js()
    assert 'pointerdown' in text and 'pointermove' in text
    assert 'pointerup' in text
    assert '"pan"' in text
    assert 'gibbs-panning' in PROFILE_CSS


def test_the_script_binds_drag_to_order_a_bar():
    text = js()
    assert '"order"' in text
    assert 'gibbs-bar' in text
    assert 'data-state' in text


def test_the_script_binds_click_to_select_and_to_pathway():
    text = js()
    assert '"select"' in text
    assert '"pathway"' in text
    assert 'gibbs-pathway-mode' in text
    assert 'gibbs-pathway-live' in PROFILE_CSS


def test_the_sync_payload_is_kind_colon_json_with_a_seq():
    """The format ``ProfileView._on_sync`` parses: ``kind:{json}`` + a seq."""
    text = js()
    assert '__SYNC_CSS__' not in text
    assert SYNC_CSS in text
    # push() builds "kind:" + JSON.stringify({... seq ...}).
    assert 'JSON.stringify' in text
    assert 'payload.seq' in text
    assert 'kind + ":" + JSON.stringify(payload)' in text


def test_the_script_writes_through_the_property_setter_and_input_event():
    """The molecule_viewer pattern: a plain ``input.value =`` is ignored."""
    text = js()
    assert 'getOwnPropertyDescriptor' in text
    assert "new Event(\"input\"" in text or "new Event('input'" in text


def test_the_script_has_no_foreign_source_and_no_url():
    text = js()
    for bad in ('http://', 'https://', '<script', 'import(', 'fetch(',
                'XMLHttpRequest', 'cdn.', 'iframe'):
        assert bad not in text, bad


def test_the_script_exposes_the_buttons_handles():
    text = js()
    assert '__delfinProfile' in text
    for name in ('setMode', 'commitPathway', 'zoom', 'reset'):
        assert name in text, name


def test_the_button_helpers_target_the_bound_object():
    assert '__delfinProfile' in zoom_js(1.25) and '1.25' in zoom_js(1.25)
    assert '__delfinProfile' in reset_js()
    on = pathway_mode_js(True, 'A')
    assert 'true' in on and '"A"' in on
    assert 'false' in pathway_mode_js(False, '')


def test_a_label_with_a_quote_cannot_break_out_of_the_helper():
    """A pathway label is user text: it reaches JS only as a JSON literal."""
    script = pathway_mode_js(True, 'A"b</script>')
    assert '</script>' not in script, script
    assert '\\"b<\\/script>' in script, script
    literal = script.split('setMode(true,', 1)[1][:-len(');}})();')].rstrip()
    assert json.loads(literal) == 'A"b</script>', literal


def sent(payload):
    """The sync value the script would write for one payload."""
    return 'order:' + json.dumps(payload)


def test_on_sync_accepts_the_payload_the_script_writes():
    got = []
    view = ProfileView(on_order=got.append, run_js=lambda s: None)
    view.sync.value = sent({'seq': 7, 'order': ['b', 'a']})
    assert got == [['b', 'a']], got


def _html_values(widget):
    import ipywidgets as widgets
    if isinstance(widget, widgets.HTML):
        yield widget.value
    for child in getattr(widget, 'children', ()) or ():
        yield from _html_values(child)


def test_the_view_puts_its_stylesheet_on_the_page():
    """The dashes, cursors and the selection outline are CSS rules.

    RED before: ``PROFILE_CSS`` had no caller outside tests, so on the page
    the connectors were solid lines and a selected bar was not outlined.
    """
    from tests.test_gibbs_profile_view_gestures import make_view
    view = make_view(run_js=lambda s: None)
    styles = [v for v in _html_values(view.widget) if '<style>' in v]
    assert styles, 'no stylesheet in the widget tree'
    css = styles[0]
    assert '.gibbs-connector' in css and 'stroke-dasharray' in css, css
    # every class the stylesheet styles for the axis is one the SVG draws
    assert 'gibbs-y-label' in css, css
