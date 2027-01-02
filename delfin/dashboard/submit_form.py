"""The Submit tab's rules, without a widget.

The tab is four steps -- the molecule, its 3D structure, the CONTROL.txt and
the run -- and what each step decides is here, as functions a test can call:

* which CONTROL keys the field does not show (the tab fills them itself),
* the run's resources, which stand in a form of their own above SUBMIT and
  are written into the job's CONTROL.txt when it is submitted,
* the CONTROL of a run that is only the global optimisation,
* the job name the tab suggests for a molecule,
* the build methods behind the one BUILD button.

Nothing here is a second copy of a DELFIN rule: CONTROL lines are rewritten
with :func:`delfin.config.set_control_value`, as everywhere else.
"""

from __future__ import annotations

import re
from collections import Counter
from typing import Callable, Dict, Iterable, List, Optional, Tuple

from delfin.common.control_validator import SMILES_CONVERTER_MODES, SMILES_CONVERTER_ROUTES
from delfin.config import set_control_value

# ---------------------------------------------------------------------------
# The CONTROL field
# ---------------------------------------------------------------------------

#: Keys the field does not show. input_file, NAME and SMILES are written by
#: the tab from the input it is given; PAL and maxcore stand in the resource
#: form. A CONTROL that names any of them still works: the tab reads PAL and
#: maxcore into the form, and the rest are overwritten at submit as before.
KEYS_THE_TAB_FILLS: Tuple[str, ...] = ("input_file", "NAME", "SMILES", "PAL", "maxcore")


def _key_line(key: str) -> "re.Pattern[str]":
    return re.compile(rf"^\s*{re.escape(key)}\s*=.*(?:\n|$)", re.MULTILINE)


def control_for_the_field(control_text: str) -> str:
    """*control_text* without the lines the tab fills itself.

    Only for the text the field starts with: what a person types or pastes
    is never rewritten under them.
    """
    text = str(control_text or "")
    for key in KEYS_THE_TAB_FILLS:
        text = _key_line(key).sub("", text)
    return text


# ---------------------------------------------------------------------------
# Resources
# ---------------------------------------------------------------------------

#: What each kind of run asks for when nothing else says so: (PAL, maxcore in
#: MB, time limit). A DELFIN workflow keeps the template's 48 cores and
#: 4500 MB; a bare global optimisation and a Fukui run keep what their own
#: forms asked for before they were merged into this one.
RESOURCE_DEFAULTS: Dict[str, Tuple[int, int, str]] = {
    "delfin": (48, 4500, "48:00:00"),
    "goat": (12, 600, "24:00:00"),
    "fukui": (4, 3000, "04:00:00"),
    # The xTB runs are small standalone jobs (docs/CALC_TYPES_MAP.md):
    # few cores, modest memory, and CO2 rides the full OCCUPIER chain.
    "hyperpol_xtb": (4, 2000, "12:00:00"),
    "tadf_xtb": (4, 2000, "12:00:00"),
    # Thermodynamics runs the classic chain (initial OPT + FREQ) and then its
    # own ORCA jobs: the workflow's resources.
    "thermodynamics": (48, 4500, "48:00:00"),
    "co2": (48, 4500, "48:00:00"),
}

#: The CONTROL each calculation kind's field starts from: the big template
#: for the DELFIN workflow (ctx.default_control), only what a person decides
#: for the global optimisation, Fukui and the two xTB runs (their *_FIELD;
#: the rest is completed at submit, completed_for_the_run), and the full
#: template with the CO2 block for CO2 coordination. Live values, so the
#: NEW_TEMPLATE_READY switch selects the head the CO2 entry shows.
def calculation_templates() -> Dict[str, str]:
    from delfin.define import (
        GOAT_ONLY_FIELD, FUKUI_FIELD, HYPERPOL_XTB_FIELD, TADF_XTB_FIELD, THERMODYNAMICS_FIELD,
        CO2_COORDINATION_TEMPLATE)
    return {
        "goat": GOAT_ONLY_FIELD,
        "fukui": FUKUI_FIELD,
        "hyperpol_xtb": HYPERPOL_XTB_FIELD,
        "tadf_xtb": TADF_XTB_FIELD,
        "thermodynamics": THERMODYNAMICS_FIELD,
        "co2": CO2_COORDINATION_TEMPLATE,
    }


#: The whole CONTROL a job of each short-field entry is sent with: every key
#: its run reads (delfin/define.py, docs/CALC_TYPES_MAP.md section 0).
def job_templates() -> Dict[str, str]:
    from delfin.define import (
        GOAT_ONLY_TEMPLATE, FUKUI_TEMPLATE, HYPERPOL_XTB_TEMPLATE, TADF_XTB_TEMPLATE,
        THERMODYNAMICS_TEMPLATE)
    return {"goat": GOAT_ONLY_TEMPLATE, "fukui": FUKUI_TEMPLATE,
            "hyperpol_xtb": HYPERPOL_XTB_TEMPLATE, "tadf_xtb": TADF_XTB_TEMPLATE,
            "thermodynamics": THERMODYNAMICS_TEMPLATE}


_KEY_VALUE_LINE = re.compile(r"^[ \t]*([A-Za-z_]\w*)[ \t]*=[ \t]*(.*?)[ \t\r]*$", re.MULTILINE)


def _keys_named_in(control_text: str) -> set:
    return {key for key, _value in _KEY_VALUE_LINE.findall(str(control_text or ""))}


def is_a_control_of_its_own(calculation: str, field_text: str) -> bool:
    """Whether the field holds a CONTROL of its own, not the entry's short field.

    A short field names what a person decides there and the few lines they
    add, ``method=`` among them; a CONTROL of its own -- the big template,
    an older job's CONTROL.txt, the entry's whole template -- names most of
    what the template would fill in. So: the text names at least half as
    many keys the field does not show as the template holds beyond the
    field (a key the template lacks counts too). No single key decides: a
    ``method`` line said "full CONTROL" before, and switched the completion
    off for a short field that only named the method.
    """
    template = job_templates().get(calculation)
    if template is None:
        return True
    field_keys = _keys_named_in(calculation_templates()[calculation]) | set(KEYS_THE_TAB_FILLS)
    left_to_the_template = _keys_named_in(template) - field_keys
    named_beyond_the_field = _keys_named_in(field_text) - field_keys
    return 2 * len(named_beyond_the_field) >= len(left_to_the_template)


#: The runs that read the CONTROL without template defaults: cli_fukui
#: (parse_control_text, delfin/cli_fukui.py), so a key its CONTROL lacks is
#: a key the run does not have, never the template's value.
RUNS_THAT_READ_NO_TEMPLATE_DEFAULTS: tuple[str, ...] = ("fukui",)


def _new_head_only_keys() -> set:
    """The keys NEW_TEMPLATE's head added to the old one (PRESET, SELECTION,
    GUPPY: the funnel behind a SMILES build). read_control_file fills no
    missing key with them (its defaults are OLD_TEMPLATE's), so an older
    CONTROL runs without the funnel (#1456)."""
    from delfin.define import NEW_TEMPLATE, OLD_TEMPLATE
    return _keys_named_in(NEW_TEMPLATE) - _keys_named_in(OLD_TEMPLATE)


def completed_for_the_run(calculation: str, field_text: str) -> str:
    """The CONTROL a job of *calculation* is sent with, from the field.

    A short field becomes the entry's whole template (job_templates) with
    every line of the field written over it -- the field wins, and a key the
    template lacks is added at the end. A CONTROL of its own
    (is_a_control_of_its_own) is sent as it stands, as before the short
    fields; for a run that reads no template defaults
    (RUNS_THAT_READ_NO_TEMPLATE_DEFAULTS) the keys it lacks are added at the
    end, at the template's value, and no line of it changes. A text that
    names none of the new head's funnel keys gets none of them. The DELFIN
    workflow and CO2 entries show their whole template: their field is sent
    as it stands too.
    """
    text = str(field_text or "")
    template = job_templates().get(calculation)
    if template is None:
        return text
    named = _keys_named_in(text)
    # OCCUPIER_candidates is a new-head key but no funnel key (the head writes it
    # in place of OCCUPIER_method, 30.12.2026): a text that names it gets no
    # funnel for it, and an older text does not get its choice list.
    funnel = _new_head_only_keys() - {"OCCUPIER_candidates"}
    left_out = set() if named & funnel else _new_head_only_keys()
    pairs = [(key, value) for key, value in _KEY_VALUE_LINE.findall(control_for_the_field(template))
             if key not in left_out]
    if is_a_control_of_its_own(calculation, text):
        if calculation not in RUNS_THAT_READ_NO_TEMPLATE_DEFAULTS:
            return text
        for key, value in pairs:
            if key not in named:
                text = set_control_value(text, key, value)
        return text
    completed = control_for_the_field(template)
    for key in left_out:
        completed = _key_line(key).sub("", completed)
    for key, value in _KEY_VALUE_LINE.findall(text):
        completed = set_control_value(completed, key, value)
    return completed


#: The line the tab writes into the field itself: step 2's builder
#: (submit_plan.couple_builder) and the builder SUBMIT fills into an open
#: line (submit_plan.builder_into). A field that differs from a template only
#: there is still that template, untouched by the person.
LINES_THE_TAB_WRITES: tuple[str, ...] = ("smiles_converter",)


def _without_the_lines_the_tab_writes(text: str) -> str:
    for key in LINES_THE_TAB_WRITES:
        text = _key_line(key).sub("", text)
    return text.strip()


def template_for_the_switch(calculation: str, field_text: str,
                            default_control: str) -> Optional[str]:
    """What the CONTROL field shows when the entry becomes *calculation*.

    The entry's template -- the big one for the DELFIN workflow -- while the
    field is empty or still holds one of the templates untouched, up to the
    lines the tab writes itself (LINES_THE_TAB_WRITES), so goat -> delfin
    does not leave a GOAT-only CONTROL to be sent as the workflow. A builder
    on that line which is not the template's own goes with the switch.
    ``None`` when the field holds text of the person's own, which is never
    replaced.
    """
    templates = {**calculation_templates(), "delfin": default_control}
    if calculation not in templates:
        return None
    shown = control_for_the_field(templates[calculation])
    typed = str(field_text or "")
    if not typed.strip():
        return shown
    bare = _without_the_lines_the_tab_writes(typed)
    source = next((control_for_the_field(text) for text in templates.values()
                   if _without_the_lines_the_tab_writes(control_for_the_field(text)) == bare),
                  None)
    if source is None:
        return None
    for key in LINES_THE_TAB_WRITES:
        value = (_value_of(typed, key) or "").strip()
        if value and not _is_a_choice_list(value) and value != (_value_of(source, key) or "").strip():
            shown = set_control_value(shown, key, value)
    return shown

#: The kinds of run, as the Calculation dropdown offers them. Every entry
#: but the DELFIN workflow has its own template (calculation_templates;
#: delfin/define.py: GOAT_ONLY_TEMPLATE, FUKUI_TEMPLATE,
#: HYPERPOL_XTB_TEMPLATE, TADF_XTB_TEMPLATE, CO2_COORDINATION_TEMPLATE).
CALCULATIONS: Tuple[Tuple[str, str], ...] = (
    ("DELFIN workflow (CONTROL.txt)", "delfin"),
    ("Global optimisation only (GOAT / CREST)", "goat"),
    ("Fukui indices", "fukui"),
    ("xTB hyperpolarizability (sTD-DFT-xTB)", "hyperpol_xtb"),
    ("xTB TADF screening (sTDA / sTD-DFT)", "tadf_xtb"),
    ("Thermodynamics (stability constant)", "thermodynamics"),
    ("CO2 coordination", "co2"),
)

_PAL_LINE = re.compile(r"^[ \t]*PAL[ \t]*=[ \t]*(\d+)[ \t\r]*$", re.MULTILINE)
_MAXCORE_LINE = re.compile(r"^[ \t]*maxcore[ \t]*=[ \t]*(\d+)[ \t\r]*$", re.MULTILINE)


def resources_in_control(control_text: str) -> Tuple[Optional[int], Optional[int]]:
    """PAL and maxcore as a CONTROL states them, ``None`` where it does not."""
    text = str(control_text or "")
    pal = _PAL_LINE.search(text)
    maxcore = _MAXCORE_LINE.search(text)
    return (int(pal.group(1)) if pal else None,
            int(maxcore.group(1)) if maxcore else None)


def resources_a_reader_of_the_control_sees(control_text: str) -> Tuple[int, int]:
    """What a reader of the CONTROL text alone takes the request to be.

    The template's 48 cores and 4500 MB where the text names none -- the rule
    the Submit tab used before the resource form, and the one a check that
    reads only the CONTROL still applies.
    """
    pal, maxcore = resources_in_control(control_text)
    default_pal, default_maxcore, _ = RESOURCE_DEFAULTS["delfin"]
    return (pal or default_pal, maxcore or default_maxcore)


def with_resources(control_text: str, pal: int, maxcore: int) -> str:
    """*control_text* stating *pal* and *maxcore*: the job's CONTROL says what it got."""
    text = set_control_value(str(control_text or ""), "PAL", int(pal))
    return set_control_value(text, "maxcore", int(maxcore))


def resource_problems(pal, maxcore) -> List[str]:
    problems = []
    try:
        if int(pal) <= 0:
            problems.append("PAL must be at least 1.")
    except (TypeError, ValueError):
        problems.append("PAL must be a whole number.")
    try:
        if int(maxcore) <= 0:
            problems.append("MaxCore must be at least 1 MB.")
    except (TypeError, ValueError):
        problems.append("MaxCore must be a whole number of MB.")
    return problems


def asks_for_more_than_was_checked(control_text: str, pal: int, maxcore: int) -> bool:
    """Whether the form asks for more than a check of the CONTROL text saw.

    The agent's ``/submit`` judges the job from the CONTROL text alone. A
    request larger than that text implies is not the request that was judged,
    so a submit that nobody pressed in the tab must not send it.
    """
    seen_pal, seen_maxcore = resources_a_reader_of_the_control_sees(control_text)
    return int(pal) > seen_pal or int(maxcore) > seen_maxcore


# ---------------------------------------------------------------------------
# Global optimisation only
# ---------------------------------------------------------------------------

#: Taken from the CONTROL in the field into a site's own only-GOAT template:
#: what the GOAT form used to ask for (charge, solvent, converter), and the
#: global-optimisation keys the CONTROL now holds.
_CARRIED_INTO_A_SITE_TEMPLATE: Tuple[str, ...] = (
    "charge", "solvent", "implicit_solvation_model", "smiles_converter",
    "global_opt_method", "global_opt_mlip_model", "global_opt_time_limit",
    "multiplicity_global_opt", "xTB_method",
)

#: One ``key=value`` line. Blanks, not ``\s``: ``\s`` matches the line end,
#: so an empty ``multiplicity_global_opt=`` read the template's next line
#: (its row of dashes) as its value.
_VALUE_LINE = r"^[ \t]*{key}[ \t]*=[ \t]*(.*?)[ \t\r]*$"


def _value_of(control_text: str, key: str) -> Optional[str]:
    match = re.search(_VALUE_LINE.format(key=re.escape(key)), control_text, re.MULTILINE)
    return match.group(1) if match else None


def _is_a_choice_list(value: str) -> bool:
    return value.startswith("[") and value.endswith("]")


#: What the check line under the CONTROL names for a short-field entry: keys
#: of its field (define.py *_FIELD) -- the DELFIN workflow and CO2 read the
#: whole CONTROL. Key, the word the line shows, and whether the run needs it
#: set (else an empty value means its default).
SETTINGS_FROM_CONTROL: Dict[str, Tuple[Tuple[str, str, bool], ...]] = {
    "goat": (("charge", "charge", True),
             ("multiplicity_global_opt", "multiplicity", False),
             ("implicit_solvation_model", "solvation", False),
             ("solvent", "solvent", False),
             ("global_opt_method", "method", False)),
    "fukui": (("charge", "charge", True),
              ("multiplicity_global_opt", "multiplicity", False),
              ("functional", "functional", True),
              ("main_basisset", "basis", True),
              ("disp_corr", "dispersion", False),
              ("implicit_solvation_model", "solvation", False),
              ("solvent", "solvent", False)),
    "hyperpol_xtb": (("charge", "charge", True),
                     ("multiplicity_global_opt", "multiplicity", False),
                     ("implicit_solvation_model", "solvation", False),
                     ("solvent", "solvent", False),
                     ("hyperpol_xTB_engine", "engine", False),
                     ("hyperpol_xTB_wavelengths", "wavelengths", False)),
    "tadf_xtb": (("charge", "charge", True),
                 ("multiplicity_global_opt", "multiplicity", False),
                 ("implicit_solvation_model", "solvation", False),
                 ("solvent", "solvent", False),
                 ("tadf_xTB_excited_method", "excited states", False)),
    "thermodynamics": (("charge", "charge", True),
                       ("multiplicity_global_opt", "multiplicity", False),
                       ("implicit_solvation_model", "solvation", False),
                       ("solvent", "solvent", False),
                       ("thermodynamics_mode", "mode", True),
                       ("functional", "functional", True),
                       ("main_basisset", "basis", True)),
}


def settings_from_control(calculation: str, control_text: str) -> List[Tuple[str, str, str]]:
    """``(word, value, state)`` for each key *calculation* takes from the CONTROL.

    *state* is ``set``; ``open`` for a choice list still to be picked, or an
    empty key the run needs; ``default`` for an empty one it does not.
    """
    text = str(control_text or "")
    rows = []
    for key, word, needed in SETTINGS_FROM_CONTROL.get(calculation, ()):
        value = (_value_of(text, key) or "").strip()
        if value and not _is_a_choice_list(value):
            rows.append((word, value, "set"))
        else:
            rows.append((word, value, "open" if value or needed else "default"))
    return rows


#: The modules a run that is only the global optimisation switches off, at
#: the template's own off value: each would start work after it -- the CO2
#: chain (its own submit mode), excited states, properties, the xTB screens
#: and the thermodynamics.
MODULES_OFF_FOR_ONLY_GLOBAL_OPTIMISATION: Tuple[Tuple[str, str], ...] = (
    ("co2_coordination", "off"), ("ESD_modul", "no"), ("calc_prop_of_interest", "no"),
    ("hyperpol_xTB", "no"), ("tadf_xTB", "no"), ("thermodynamics", "no"),
)


def only_global_optimisation(control_text: str, site_template: Optional[str] = None) -> str:
    """The CONTROL of a run that is only the global optimisation.

    From the CONTROL in the field: no redox steps, the classic workflow so
    nothing waits on an OCCUPIER tree, every other module off
    (:data:`MODULES_OFF_FOR_ONLY_GLOBAL_OPTIMISATION`), and the optimiser it
    names -- GOAT unless it names CREST. A site that keeps its own
    ``only_GOAT.txt`` keeps it: that file is the base, and the field's
    charge, solvent, converter and global-optimisation keys are carried into
    it where the person set them. A value the untouched GOAT field already
    holds (its AUTO builder, its CPCM) is nobody's choice and leaves the
    site's own; so is a value only the completion adds, which is why the
    caller hands the field here, not the completed text.
    """
    text = str(control_text or "")
    if site_template:
        base = str(site_template)
        untouched = calculation_templates()["goat"]
        for key in _CARRIED_INTO_A_SITE_TEMPLATE:
            value = (_value_of(text, key) or "").strip()
            if (value and not _is_a_choice_list(value)
                    and value != (_value_of(untouched, key) or "").strip()):
                base = set_control_value(base, key, value)
        return base
    named = (_value_of(text, "global_optimizer") or "").strip().upper()
    optimiser = "CREST" if named == "CREST" else "GOAT"
    for key, value in (("global_optimizer", optimiser),
                       ("calc_initial", "no"),
                       ("method", "classic"),
                       ("oxidation_steps", ""),
                       ("reduction_steps", ""),
                       *MODULES_OFF_FOR_ONLY_GLOBAL_OPTIMISATION):
        text = set_control_value(text, key, value)
    return text


#: The switch each entry runs by, as (the key the run reads, the line the
#: tab writes where none is there): the thermodynamics phase gates on
#: stability_constant (thermodynamics= is its alias), the xTB screens on
#: their own block switch. Like the GOAT rewrite, a CONTROL of its own in
#: the entry runs the entry's calculation, never a plain workflow.
SWITCH_OF_THE_ENTRY: dict[str, tuple[str, str]] = {
    "thermodynamics": ("stability_constant", "thermodynamics"),
    "hyperpol_xtb": ("hyperpol_xTB", "hyperpol_xTB"),
    "tadf_xtb": ("tadf_xTB", "tadf_xTB"),
}


def _with_the_switch_on(control_text: str, read_as: str, written_as: str) -> str:
    """*control_text* with every line the run reads as *read_as* (the key or
    an alias, config._CONTROL_KEY_ALIASES) saying yes, ``written_as=yes``
    where none is there."""
    from delfin.config import _canonicalize_control_key
    text = str(control_text or "")
    keys = {key for key in _keys_named_in(text)
            if _canonicalize_control_key(key) == read_as} or {written_as}
    for key in sorted(keys):
        text = set_control_value(text, key, "yes")
    return text


def entry_problems(calculation: str, control_text: str) -> list[str]:
    """What keeps the CONTROL SUBMIT sends (control_as_submitted) from
    running as the entry: a thermodynamics run with method=none, where the
    phase needs the complex's free energy from initial.out -- auto mode, or
    a reaction naming {input} -- and only a method phase writes that file
    (stability_constant._find_initial_output)."""
    if calculation != "thermodynamics":
        return []
    from delfin.config import parse_control_text
    config = parse_control_text(str(control_text or ""))
    method = str(config.get("method") or "").strip().lower()
    mode = str(config.get("stability_constant_mode") or "").strip().lower()
    reaction = str(config.get("stability_reaction") or "")
    if method not in ("", "none") or (mode == "reaction" and "{input}" not in reaction):
        return []
    return [f"Thermodynamics with method={method or 'none'}: the phase takes the complex's "
            "free energy from initial.out (auto mode, or a reaction naming {input}), and only "
            "a method phase writes it. Set method=classic, manually or OCCUPIER."]


def control_as_submitted(calculation: str, field_text: str,
                         site_goat_template: Callable[[], Optional[str]] = lambda: None) -> str:
    """The CONTROL a job of *calculation* gets from the field, before the
    input and the resources go in: the field completed (completed_for_the_run),
    a global optimisation only rewritten (only_global_optimisation; a site's
    only_GOAT.txt -- *site_goat_template()* -- as its base takes what the
    person set in the field), and the thermodynamics and xTB entries with
    their switch on, whatever the CONTROL says (SWITCH_OF_THE_ENTRY). Every
    other entry is sent as completed."""
    text = completed_for_the_run(calculation, field_text)
    if calculation == "goat":
        site = site_goat_template()
        text = only_global_optimisation(field_text if site else text, site)
    elif calculation in SWITCH_OF_THE_ENTRY:
        text = _with_the_switch_on(text, *SWITCH_OF_THE_ENTRY[calculation])
    return text


# ---------------------------------------------------------------------------
# The job name
# ---------------------------------------------------------------------------

def _hill_formula(counts: Counter) -> str:
    if not counts:
        return ""
    order: List[str] = []
    if "C" in counts:
        order.append("C")
        if "H" in counts:
            order.append("H")
    order += sorted(k for k in counts if k not in order)
    return "".join(f"{el}{counts[el] if counts[el] > 1 else ''}" for el in order)


def _formula_of_smiles(smiles: str) -> str:
    try:
        from rdkit import Chem
    except Exception:                                   # noqa: BLE001
        return ""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        if mol is None:
            return ""
        try:
            mol.UpdatePropertyCache(strict=False)
        except Exception:                               # noqa: BLE001
            pass
    counts: Counter = Counter()
    for atom in mol.GetAtoms():
        counts[atom.GetSymbol()] += 1
        try:
            hydrogens = atom.GetTotalNumHs()
        except Exception:                               # noqa: BLE001
            hydrogens = 0
        if hydrogens:
            counts["H"] += hydrogens
    counts.pop("*", None)
    return _hill_formula(counts)


_ELEMENT = re.compile(r"^[A-Z][a-z]?$")


def _formula_of_xyz_rows(rows: Iterable[str]) -> str:
    counts: Counter = Counter()
    for row in rows:
        parts = row.split()
        if len(parts) < 4:
            continue
        symbol = re.sub(r"\d+$", "", parts[0])
        symbol = symbol[:1].upper() + symbol[1:].lower()
        if _ELEMENT.match(symbol):
            counts[symbol] += 1
    return _hill_formula(counts)


def formula_of(input_text: str, kind: str, cleaned: str) -> str:
    """The molecular formula of the input (Hill order), or ``""``.

    *kind* and *cleaned* are what ``input_processing.clean_input_data`` made
    of *input_text*: ``smiles`` or ``xyz``, and the SMILES or atom lines.
    """
    if kind == "smiles":
        return _formula_of_smiles(cleaned.strip())
    if kind == "xyz":
        return _formula_of_xyz_rows(cleaned.splitlines())
    return ""


def suggest_job_name(formula: str, taken: Callable[[str], bool] = lambda _n: False) -> str:
    """A job name for *formula* that no job folder has yet.

    The formula itself when it is free, else ``<formula>_2``, ``_3`` ...:
    two redox states of one molecule have one formula and two folders.
    """
    base = re.sub(r"[^A-Za-z0-9_-]", "", str(formula or ""))
    if not base:
        return ""
    if not taken(base):
        return base
    for n in range(2, 1000):
        name = f"{base}_{n}"
        if not taken(name):
            return name
    return base


# ---------------------------------------------------------------------------
# Building the 3D structure
# ---------------------------------------------------------------------------

#: The build methods behind the one BUILD button: (label, value, the editor
#: button it presses, the CONTROL smiles_converter that builds the same way
#: in a submitted job -- None where none does).  Convert and Convert + UFF are
#: previews only (user, 31.12.2026): no job converter builds what they show
#: (Convert's NORMAL built a different single frame, 0 of 5 equal), so they
#: write nothing into the builder line and the job builds with the CONTROL's
#: builder (submit_plan.builder_into).
BUILD_METHODS: Tuple[Tuple[str, str, str, Optional[str]], ...] = (
    ("AUTO - best of several builders (recommended)", "AUTO", "auto_button", "AUTO"),
    ("Quick - one structure, fast", "QUICK", "convert_smiles_quick_button", "QUICK"),
    ("Convert - isomer search (preview only)", "CONVERT", "convert_smiles_button", None),
    ("Convert + UFF (preview only)", "UFF", "convert_smiles_uff_button", None),
    ("BEST - best MANTA", "BEST", "best_button", "BEST"),
    ("MANTA - metal-complex ensemble", "MANTA", "manta_button", "MANTA"),
    ("Architector", "ARCHITECTOR", "architector_button", "ARCHITECTOR"),
    ("molSimplify", "MOLSIMPLIFY", "molsimplify_button", "MOLSIMPLIFY"),
    ("MACE (epic-MACE)", "MACE", "mace_button", "MACE"),
    ("rxembed", "RXEMBED", "rxembed_button", "RXEMBED"),
    ("Molassembler", "MOLASSEMBLER", "molassembler_button", "MOLASSEMBLER"),
    ("MetalloGen", "METALLOGEN", "metallogen_button", "METALLOGEN"),
    ("MeCoBi", "MECOBI", "mecobi_button", "MECOBI"),
    # Metal-free organic SMILES as a conformer ensemble, built here in this
    # interpreter; smiles_converter=ETKDG builds the same ensemble in a job.
    ("ETKDG - organic conformer ensemble", "ETKDG", "etkdg_button", "ETKDG"),
)

#: The tool the constructor preview line knows a method by, where it is not
#: the method's job converter.
_PREVIEW_TOOLS = {"ETKDG": "etkdg"}

#: Methods worth handing to the cluster when the dashboard runs on a login
#: node: the metal-complex constructors -- every converter of the one list
#: but the two plain builders and ETKDG, which builds in this interpreter as
#: it did before it had a converter -- plus the two routes, which build the
#: heaviest ensembles of all (AUTO picks the builder pair, BEST the best
#: MANTA).  A route is not a constructor, so it is unioned in from
#: SMILES_CONVERTER_ROUTES rather than listed here twice.
_HEAVY_METHODS = frozenset(mode for mode in SMILES_CONVERTER_MODES
                           if mode not in ("QUICK", "NORMAL") and mode != "ETKDG") | set(SMILES_CONVERTER_ROUTES)


def build_methods() -> Tuple[Tuple[str, str, str, Optional[str]], ...]:
    """The rows of :data:`BUILD_METHODS` this interpreter can build with:
    ETKDG only where :func:`delfin.common.etkdg_builder.can_run` says so."""
    from delfin.common.etkdg_builder import can_run
    return tuple(row for row in BUILD_METHODS
                 if row[1] != "ETKDG" or can_run())


def build_button_name(method: str) -> str:
    for _label, value, button, _converter in BUILD_METHODS:
        if value == method:
            return button
    raise KeyError(method)


def converter_for(method: str) -> Optional[str]:
    """The CONTROL smiles_converter that builds like *method* in a job."""
    for _label, value, _button, converter in BUILD_METHODS:
        if value == method:
            return converter
    return None


def preview_tool(method: str) -> str:
    """The tool name the constructor preview line knows *method* by."""
    if method in _PREVIEW_TOOLS:
        return _PREVIEW_TOOLS[method]
    return (converter_for(method) or "NORMAL").lower()


def offers_the_cluster(method: str, on_login_node: bool) -> bool:
    """Whether to offer building in the job instead of here."""
    return bool(on_login_node) and method in _HEAVY_METHODS


# ---------------------------------------------------------------------------
# The input: what the box holds, what input.txt gets, the charge of a SMILES
# (moved out of tab_submit unchanged; the tab keeps the names)
# ---------------------------------------------------------------------------

def _input_processing():
    """Import .input_processing on first use.

    That module pulls in delfin.smiles_converter and, through it,
    delfin.manta.ml_tables, whose module level ``import stk`` costs seconds
    of every process start. The Submit tab is built before the first paint,
    so its module load must not pay for a SMILES engine the reader may not
    use in the whole session.
    """
    from . import input_processing
    return input_processing


def _get_smiles_charge(smi):
    """Total formal charge of a SMILES, via the constructor funnel's routine.

    Delegates to ``_derive_charge_from_smiles`` (delfin/guppy_sampling.py)
    so the Submit tab and the constructor funnel never drift into two
    charge rules.  Returns None when the SMILES cannot be parsed, so the
    tab leaves the placeholder -- the existing message explains what to
    enter -- instead of a 0 that would read as a neutral system.
    """
    try:
        from rdkit import Chem
        mol = Chem.MolFromSmiles(str(smi or ''), sanitize=False)
    except Exception:  # noqa: BLE001 - no RDKit, or a string the parser rejects
        return None
    if mol is None:
        return None
    # Imported lazily: guppy_sampling pulls the ORCA runtime, which the
    # dashboard should not load just to show the tab.
    from delfin.guppy_sampling import _derive_charge_from_smiles
    return _derive_charge_from_smiles(smi)


def _needs_smiles_charge(control_content, extras):
    """Return True if charge should be auto-extracted from SMILES.

    Triggers when:
    - extras['charge'] is empty or '[CHARGE]'
    - charge is not in extras AND CONTROL.txt has no charge, charge=, or charge=[CHARGE]
    """
    charge_extra = extras.get('charge', None)
    if charge_extra is not None:
        v = charge_extra.strip()
        return not v or v == '[CHARGE]'
    m = re.search(_VALUE_LINE.format(key='charge'), control_content, re.IGNORECASE | re.MULTILINE)
    if not m:
        return True
    val = m.group(1).strip()
    return not val or val == '[CHARGE]'


def _input_is_a_smiles(raw_input):
    """Whether the tab's own input box holds a SMILES rather than an XYZ block.

    The core validator cannot see it — the box is only written into
    CONTROL.txt further down, after validation — so the tab answers for it.
    """
    raw_input = str(raw_input or '').strip()
    if not raw_input:
        return False
    try:
        cleaned_data, input_type = _input_processing().clean_input_data(raw_input)
    except Exception:  # noqa: BLE001
        return False
    return input_type == 'smiles' and bool(cleaned_data.strip())


def _prepare_delfin_submit_input(raw_input, cache):
    """Return the exact payload DELFIN should receive in input.txt.

    Any XYZ visible in the textarea (preview isomer, manual paste, or
    Manipulate-edited geometry) is submitted verbatim. The cached SMILES
    from a previous conversion is still returned so CONTROL.txt can be
    annotated with it for charge auto-fill, but input.txt carries the
    XYZ coordinates the user is actually looking at.
    """
    input_content, input_type = _input_processing().clean_input_data(raw_input)
    cached_smiles = str((cache or {}).get('smiles') or '').strip() or None

    if input_type == 'smiles':
        submit_smiles = input_content.strip()
        return submit_smiles + '\n', 'smiles', submit_smiles

    return input_content, input_type, cached_smiles
