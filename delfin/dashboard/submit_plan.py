"""The Run plan row: toggles <-> the CONTROL text, and the plain sentence.

Everything here is wiring to existing pieces: the key
writer is ``delfin.config.set_control_value`` (the one place that rewrites a
CONTROL line in text form), the builders come from
``submit_form.BUILD_METHODS`` / ``converter_for`` (what the tab already
offers), "unset" is ``control_validator._unset_control_value`` (absent, empty
or a ``[placeholder]``). No new CONTROL keys; no hidden state: the toggles are
a function of the text in the CONTROL box, never of a private variable.
"""
from __future__ import annotations

import html
import types
from typing import Dict

import ipywidgets as widgets

from delfin.common.control_validator import _unset_control_value
from delfin.config import parse_control_text, set_control_value
from delfin.dashboard.constants import COMMON_STYLE
from delfin.dashboard.submit_form import BUILD_METHODS, converter_for

#: The keys the four toggles may write — the row touches nothing else.
PLAN_KEYS = ("smiles_converter", "PRESET", "SELECTION", "SELECTION_TOP_K",
             "global_optimizer")

#: The Calculation dropdown value the row exists for (submit_form.CALCULATIONS).
DELFIN_ENTRY = "delfin"

#: The builders the row offers: what the tab already offers (step ②).
BUILD_VALUES = [value for _label, value, _button, _converter in BUILD_METHODS]

#: The CONTROL's ``smiles_converter`` value -> the builder the row shows:
#: ``NORMAL`` is CONVERT's converter, ``AUTO`` its own builder, and a builder
#: without a converter (UFF) never reaches the CONTROL (submit_form.py:352 —
#: "None where none does"), so it is absent here and reads back as custom.
_CONVERTER_TO_BUILD: Dict[str, str] = {
    converter_for(value): value for value in BUILD_VALUES
    if converter_for(value)
}

#: The CSS class the jump link scrolls to: the Calculation dropdown of step ③
#: (or the ``step3_row`` the tab passes), so the link jumps where step 3 lives.
_JUMP_CLASS = "delfin-run-plan-step3"

#: Legal PRESET values (the WEDDELL funnel), straight from the validator's
#: own table — the row never invents a fourth one.
_PRESETS = ("FAST", "STANDARD", "THOROUGH")


def row_visible_for(calculation: str) -> bool:
    """The row exists only for the DELFIN workflow entry."""
    return calculation == DELFIN_ENTRY


def parse(control_text: str) -> Dict[str, str]:
    """The CONTROL text as a dict of key -> value, unknown keys included."""
    return dict(parse_control_text(control_text))


def value_of(control_text: str, key: str) -> str:
    """One key's value as the text states it; '' where it is unset."""
    config = parse(control_text)
    value = config.get(key, "")
    if _unset_control_value(value):
        return ""
    return str(value).strip()


def set_key(control_text: str, key: str, value: str) -> str:
    """One key set through ``set_control_value``, the tab's own writer."""
    return set_control_value(str(control_text or ""), key, value)


def remove_key(control_text: str, key: str) -> str:
    """The text without *key*'s line (test helper for write tests)."""
    text = str(control_text or "")
    return "\n".join(line for line in text.splitlines()
                     if not line.lstrip().startswith(f"{key}="))


def read_toggles(control_text: str) -> Dict[str, str]:
    """What the four toggles show for *control_text* — 'custom' where the
    text holds a value the toggle cannot express.

    Reads only; never rewrites. The CONTROL holds the *converter* vocabulary
    (``smiles_converter=NORMAL``, AUTO, BEST, MANTA, ...); the toggle shows
    the *builder* it stands for (NORMAL is CONVERT), so a legal CONTROL value
    reaches the right option instead of a value the dropdown must reject.
    ``SELECTION_TOP_K`` stays raw — the sentence names the count the text
    holds. The shipped head (define.TEMPLATE, the new one since 23.12.2026)
    writes PRESET=STANDARD, so the selection toggle starts on STANDARD. The
    old head (define.OLD_TEMPLATE) carries no PRESET/SELECTION keys at all,
    so there the selection toggle starts custom-and-willing: a first write
    appends the keys via ``set_control_value``, and the byte-identical
    default is the row not writing on show.
    """
    text = str(control_text or "")
    build = value_of(text, "smiles_converter")
    # A placeholder or empty line is no choice: custom, change nothing.
    build_state = _CONVERTER_TO_BUILD.get(build, "custom")
    preset = value_of(text, "PRESET").upper()
    selection = value_of(text, "SELECTION").upper()
    if preset in _PRESETS and selection in ("", "WEDDELL"):
        selection_state = preset
    elif selection == "NONE" and preset == "":
        selection_state = "off"       # the round trip of toggle (b) off
    else:
        selection_state = "custom"
    optimizer = value_of(text, "global_optimizer").upper()
    if optimizer == "NONE":           # explicit none: the round trip of "off"
        goat_state = "off"
    elif optimizer == "GOAT":
        goat_state = "on"
    else:
        goat_state = "custom"         # placeholder, CREST, ... — not expressible
    top_k = value_of(text, "SELECTION_TOP_K")
    return {"build": build_state, "selection": selection_state,
            "goat": goat_state, "top_k": top_k}


def apply_toggle(control_text: str, toggle: str, value: str) -> str:
    """*control_text* with exactly one toggle's keys written.

    ``build``  -> ``smiles_converter`` (the builder's converter); a builder
                  without a converter writes NOTHING — the tab's own writer
                  refuses the same way (``handle_build_in_job``,
                  ``if not converter: return``), and the validator rejects a
                  ``smiles_converter`` the converter vocabulary does not hold.
    ``selection`` -> ``PRESET`` and ``SELECTION``.
    ``goat``   -> ``global_optimizer`` ONLY. No CONTROL key means "GOAT on
                  the top k selected frames": ``SELECTION_TOP_K`` is the
                  funnel's keep count (control_validator.py:2698), and
                  ``GUPPY_GOAT``/``MANTA_REFINE_TOPK`` are the refinement
                  top-k inside MANTA (control_validator.py:2571). GOAT
                  refines the one structure the selection wrote to
                  start.txt — so no top-k is written, and the sentence
                  says one frame.
    The toggle's own keys only — every other line stands byte for byte.
    """
    text = str(control_text or "")
    if toggle == "build":
        converter = converter_for(value)
        if not converter:
            return text
        return set_key(text, "smiles_converter", converter)
    if toggle == "selection":
        if value == "off":
            text = set_key(text, "PRESET", "")
            return set_key(text, "SELECTION", "NONE")
        text = set_key(text, "PRESET", value)
        return set_key(text, "SELECTION", "WEDDELL")
    if toggle == "goat":
        if value == "off":
            return set_key(text, "global_optimizer", "none")
        if value in ("on", "on:1", "on:3"):
            # The optimizer only: no CONTROL key means "GOAT on the top k
            # selected frames" (SELECTION_TOP_K is the funnel's keep count;
            # GUPPY_GOAT/MANTA_REFINE_TOPK are MANTA's stage), so the
            # on:1/on:3 spellings carry no top-k write — GOAT refines the
            # one structure start.txt holds.
            return set_key(text, "global_optimizer", "GOAT")
        raise ValueError(f"unknown goat value: {value!r}")
    raise ValueError(f"unknown toggle: {toggle!r}")


def row_control_text(control_text: str) -> str:
    """What the CONTROL box holds once the row is shown and untouched:
    byte for byte the text it started with — the row writes nothing on show.
    """
    return str(control_text or "")


def plan_sentence(toggles: Dict[str, str]) -> str:
    """ONE plain sentence, plain words, no key names.

    e.g. "Builds with AUTO, keeps the best frames by WEDDELL (STANDARD),
    refines the top isomer with GOAT, then runs the calculation of step 3."
    A toggle on 'custom' never claims a choice the text does not hold: the
    untouched old-head CONTROL runs no funnel, so the sentence says the frames are
    chosen as the CONTROL holds it instead of naming a preset.
    """
    build = toggles.get("build", "custom")
    selection = toggles.get("selection", "custom")
    goat = toggles.get("goat", "custom")
    if goat.startswith("on:"):        # the spelled value still means GOAT on
        goat = "on"

    builder = build if build != "custom" else "the chosen builder"
    if goat == "on":
        # Truthful to today's code path: the selection writes start.txt and
        # global_optimizer=GOAT refines that ONE structure downstream
        # (the MANTA_REFINE_TOPK help, control_validator.py:2656).
        goat_part = ", refines the one frame it chose with GOAT"
    elif goat == "off":
        goat_part = ", no GOAT refinement"
    else:
        goat_part = ""
    if selection == "off":
        return ("Builds with " + builder + ", no WEDDELL funnel"
                + goat_part + ", then runs the calculation of step 3.")
    if selection == "custom":
        return ("Builds with " + builder
                + ", the frames are chosen as the CONTROL holds it"
                + goat_part + ", then runs the calculation of step 3.")
    return ("Builds with " + builder
            + ", keeps the best frames by WEDDELL (" + selection + ")"
            + goat_part + ", then runs the calculation of step 3.")


def build_row(calculation_widget, control_widget, build_method,
              step3_row=None):
    """The Run plan row under the molecule step, for the DELFIN workflow only.

    Toggles are a function of the CONTROL text: a user edit of the keys in
    the text updates the toggles (two-way), unknown or conflicting values
    show the toggle as 'custom' and change nothing, and the row writes
    NOTHING until the user moves one — the untouched CONTROL is byte for
    byte the text the tab started with (see tests/test_submit_plan_row.py).

    One move writes that toggle's keys only: the observers know which widget
    moved, so turning GOAT on never rewrites the funnel's own lines.
    """
    build_choice = widgets.Dropdown(
        options=['custom'] + BUILD_VALUES,
        description='Build:', style=COMMON_STYLE,
        layout=widgets.Layout(width='330px'))
    selection_choice = widgets.Dropdown(
        options=['custom', 'off', 'FAST', 'STANDARD', 'THOROUGH'],
        description='Selection:', style=COMMON_STYLE,
        layout=widgets.Layout(width='160px'))
    goat_choice = widgets.Dropdown(
        options=['custom', 'off', 'on'], description='GOAT:',
        style=COMMON_STYLE, layout=widgets.Layout(width='120px'))
    sentence = widgets.HTML(value='')
    summary = widgets.HTML(value='', layout=widgets.Layout(width='100%'))
    step3_link = widgets.HTML(
        "<a href='#' onclick='var e=document.querySelector(\"."
        + _JUMP_CLASS + "\");"
        "if(e){e.scrollIntoView({behavior:\"smooth\",block:\"center\"});}"
        "return false;'>Jump to step ③ Calculation</a>")
    row = widgets.VBox([
        widgets.HBox([build_choice, selection_choice, goat_choice],
                     layout=widgets.Layout(gap='8px', align_items='center',
                                           flex_flow='row wrap')),
        sentence,
        summary,
        step3_link,
    ], layout=widgets.Layout(width='100%'))

    # The programmatic echo: _read_and_show assigns the toggles, and each
    # assignment would fire _write — the guard keeps the echo from writing
    # (a text holding SELECTION_TOP_K=10 must survive being read).
    state = {'syncing': False}

    def _show_summary():
        calculation = calculation_widget.value
        method = value_of(control_widget.value, "method")
        method_word = f"method {method}" if method else \
            "method as the CONTROL holds it"
        summary.value = html.escape(
            "Builds with: " + str(build_method.value)
            + " · Step ③ calculation: " + str(calculation)
            + " · " + method_word)

    def _read_and_show(change=None):
        state['syncing'] = True
        toggles = read_toggles(control_widget.value)
        build_choice.value = toggles['build']
        selection_choice.value = toggles['selection']
        goat_choice.value = toggles['goat']
        sentence.value = html.escape(plan_sentence(toggles))
        _show_summary()
        state['syncing'] = False

    def _write(change=None):
        if state['syncing']:
            return
        owner = getattr(change, 'owner', None)
        text = control_widget.value
        if owner is build_choice and build_choice.value != 'custom':
            text = apply_toggle(text, 'build', build_choice.value)
        elif owner is selection_choice and selection_choice.value != 'custom':
            text = apply_toggle(text, 'selection', selection_choice.value)
        elif owner is goat_choice and goat_choice.value in ('on', 'off'):
            # GOAT alone: the optimizer only — no CONTROL key means "GOAT on
            # the top k selected frames", so no top-k is ever written.
            text = apply_toggle(text, 'goat', goat_choice.value)
        control_widget.value = text
        _read_and_show()

    for widget in (build_choice, selection_choice, goat_choice):
        widget.observe(_write, names='value')
    control_widget.observe(_read_and_show, names='value')

    def _on_calculation(change=None):
        row.layout.display = (
            '' if calculation_widget.value == DELFIN_ENTRY else 'none')
        _show_summary()

    calculation_widget.observe(_on_calculation, names='value')
    # The row exists only for the DELFIN workflow entry of the Calculation
    # dropdown: hidden for every other entry — set at build, not only after
    # the first switch — and it owns its own visibility afterwards.
    if step3_row is not None:
        step3_row.add_class(_JUMP_CLASS)
    else:
        calculation_widget.add_class(_JUMP_CLASS)
    _read_and_show()
    _on_calculation()

    return types.SimpleNamespace(
        row=row, build_choice=build_choice,
        selection_choice=selection_choice, goat_choice=goat_choice,
        sentence=sentence, summary=summary,
        step3_link=step3_link)
