"""One request of every shape in :data:`delfin.lab.eln_element_io.SHAPES`.

For the probe a PERSON starts against a test instance. Input: a client, the
probe's own collection, a sample in it, and ``send(step)``, which sends one
step and returns the parsed answer (``None`` when the server refused it) --
``_Run.call`` in :mod:`delfin.lab.eln_probe`. Output: what was made, which
shapes the read-back contradicts, and which could not be tried and why.

The requests come from the builders a later write uses, with every field
those can set, so a capture covers the keys a write may carry. Three kinds
stay on the server afterwards and are named in ``leftovers``: screens, cell
lines and generic elements, for which the API has no delete. The protein
record a protein sample needs stays as well.
"""

from __future__ import annotations

from typing import Any, Callable

from . import eln_api
from . import eln_element_io as io
from . import eln_elements as elements
from . import eln_elements_more as more
from .eln_work import WorkError

#: Human haemoglobin subunit alpha, a protein every UniProt release has.
PROBE_ACCESSION = "P69905"

_WHY_LEFT = {
    "screen": "the API has no delete for one screen",
    "cell_line": "the API has no delete for a cell line",
    "generic_element": "the API has no delete for a generic element",
}


def probe(client: Any, home: dict, sample_id: int,
          send: Callable[[Any], Any]) -> dict:
    """``{"created", "contradicted", "skipped", "leftovers"}``.

    ``created`` is ``[(element, id, delete path or "")]`` in the order made.
    ``contradicted`` maps a shape to what the read-back did not show as sent:
    such a shape is not established, whatever status the server answered.
    """
    out: dict = {"created": [], "contradicted": {}, "skipped": {}}

    def run(build: Callable[[], Any]) -> Any:
        """Build one plan, send it, read back; the element's id or None."""
        plan = build()
        step = plan.steps[0]
        answer = send(step)
        if answer is None:
            return None                      # the refusal is in the capture
        wanted = plan.element_id
        if wanted is None:
            wanted = elements.made_id(plan.element, answer)
            if wanted is not None:
                kind = io.KINDS[plan.element]
                out["created"].append((
                    plan.element, wanted, "" if plan.element in _WHY_LEFT
                    else f"/api/v1/{kind.plural}/{wanted}"))
        problems = ["the answer named no new id"] if wanted is None else \
            plan.verify(io.load(client, plan.element, wanted))
        if problems:
            out["contradicted"][step.shape] = problems
        return wanted

    def attempt(element: str, make: Callable, change: Callable,
                *others: Callable) -> Any:
        """Create one element, then every change of it."""
        made = None
        shapes = [f"{element}.create", f"{element}.update"]
        try:
            made = run(make)
            if made is None:
                out["skipped"][shapes[1]] = "nothing was created to change"
                return None
            for step in (change, *others):
                run(lambda step=step: step(made))
        except (WorkError, eln_api.ClientError) as exc:
            out["skipped"][shapes[1] if made else shapes[0]] = str(exc)
        return made

    name = f"{home['label']}-"
    plate = attempt(
        "wellplate",
        lambda: elements.create_wellplate(client, {
            "name": name + "plate", "description": "delfin probe",
            "size": "4x3", "readout_titles": ["absorbance"],
            "wells": {"A1": {"sample_id": sample_id, "color": "#ff0000",
                             "readouts": {"absorbance": "0.5 AU"}}}}, home),
        lambda made: elements.update_wellplate(client, made, {
            "name": name + "plate 2", "append_description": "second line",
            "add_readouts": ["mass"],
            "wells": {"B2": {"additive": "buffer", "label": "blank",
                             "readouts": {"mass": "1.5 mg"}}}}),
        lambda made: elements.resize_wellplate(client, made, {"size": "6x4"}))
    if plate:
        # Deleting a plate leaves the samples in its wells.
        row = _try(lambda: io.load(client, "wellplate", plate)) or {}
        out["created"] += [
            ("sample", w["sample"]["id"], f"/api/v1/samples/{w['sample']['id']}")
            for w in row.get("wells") or [] if w.get("sample")]
    texts = {k: "delfin probe" for k in elements._SCREEN_TEXT}
    attempt(
        "screen",
        lambda: elements.create_screen(client, {
            "name": name + "screen", "description": "delfin probe", **texts,
            "wellplates": [plate] if plate else []}, home),
        lambda made: elements.update_screen(client, made, {
            "name": name + "screen 2", "append_description": "second line",
            **texts}))
    line = {"line_name": name + "line", "source": "delfin probe"}
    listed = _try(lambda: io.get(client, "/api/v1/cell_lines/names/all"))
    if isinstance(listed, list) and listed and listed[0].get("name") \
            and listed[0].get("source"):
        # A record stays for good, so an existing one is used if there is one.
        line = {"line_name": listed[0]["name"], "source": listed[0]["source"]}
    attempt(
        "cell_line",
        lambda: more.create_cell_line(client, {
            **line, "amount": "1000 units/cm²", "passage": 1,
            "short_label": name + "cells"}, home),
        lambda made: more.update_cell_line(client, made, {
            "passage": 2, "append_description": "delfin probe"}))
    device = {k: "delfin probe" for k in more._DEVICE_TEXT}
    entries = {
        what: {k: {"costs": 1.5, "number": 2, "date": "2026-01-02"}.get(
            k, "delfin probe") for k in keys}
        for what, keys in more._DEVICE_LISTS.items()}
    attempt(
        "device_description",
        lambda: more.create_device_description(client, {
            **device, **entries, "general_tags": ["probe"],
            "name": name + "device"}, home),
        lambda made: more.update_device_description(client, made, {
            **device, **{f"add_{k}": v for k, v in entries.items()},
            "add_general_tags": ["second"], "name": name + "device 2"}))
    templates = _try(lambda: io.get(client, "/api/v1/vessels/names/all"))
    if isinstance(templates, list) and templates:
        attempt(
            "vessel",
            lambda: more.create_vessel(client, {
                "template": templates[0]["id"], "name": name + "vessel",
                "description": "delfin probe", "short_label": name + "v",
                "weight": "12.5 g"}, home),
            lambda made: more.update_vessel(client, made, {
                "name": name + "vessel 2", "qr_code": "delfin probe",
                "append_description": "second line", "weight": "13 g"}))
    else:
        out["skipped"]["vessel.create"] = out["skipped"]["vessel.update"] = \
            "this ELN has no vessel template"
    protein: dict = {k: "delfin probe" for k in more._PROTEIN_TEXT}
    protein.update({k: v[0] for k, v in more._PROTEIN_CHOICES.items()})
    protein.update({k: f"1.5 {v[0]}"
                    for k, v in more._PROTEIN_AMOUNTS.items()})
    protein.update(purity=0.9, name=name + "protein")
    attempt(
        "macromolecule_sample",
        lambda: more.create_macromolecule_sample(
            client, {**protein, "accession": PROBE_ACCESSION}, home),
        lambda made: more.update_macromolecule_sample(
            client, made, {"supplier": "delfin probe 2"}))
    klass = next(iter(_try(lambda: more.classes(client)) or []), None)
    if klass:
        attempt(
            "generic_element",
            lambda: more.create_generic_element(client, {
                "class": klass["name"], "name": name + "generic"}, home),
            lambda made: more.update_generic_element(
                client, made, {"name": name + "generic 2"}))
    else:
        out["skipped"]["generic_element.create"] = \
            out["skipped"]["generic_element.update"] = \
            "this ELN defines no generic element class"
    out["leftovers"] = [(element, made, _WHY_LEFT[element])
                        for element, made, path in out["created"] if not path]
    return out


def _try(read: Callable[[], Any]) -> Any:
    """A read whose refusal only means there is nothing to build on."""
    try:
        return read()
    except eln_api.ClientError:
        return None
