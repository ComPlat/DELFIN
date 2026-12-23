"""Wellplates, screens and the rarer element types, as approved requests.

Driven against ``_eln_elements_fake``, which destroys, unlinks or empties
what a body leaves out wherever the server's source does. So a sample lost
from a plate, a wellplate lost from a screen or a field reset by an update is
a failure here.
"""
import copy

import pytest
from _eln_elements_fake import KLASS, ElementsELN, register, seed_element_captures
from _eln_fake import FAKE_URL

HOME = "Synthesis 2026"


def _client(fake):
    from delfin.lab import eln_api
    return eln_api.Client(FAKE_URL, lambda name: fake.token,
                          transport=fake.send)


@pytest.fixture
def bare(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.setenv("DELFIN_ELN_CAPTURE", str(tmp_path / "captures"))
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    yield Bench(ElementsELN())
    trust_store.forget_cached_keys()


@pytest.fixture
def lab(bare, tmp_path, monkeypatch):
    register(monkeypatch)
    probed = seed_element_captures(_client(ElementsELN()),
                                   tmp_path / "captures")
    assert probed["contradicted"] == {} and probed["skipped"] == {}
    bare.probed = probed
    return bare


class Bench:
    def __init__(self, fake):
        self.fake = fake
        self.client = _client(fake)

    def writes(self):
        return [c for c in self.fake.calls if c["method"] != "GET"]

    def submit(self, approval="", **args):
        from delfin.lab import eln_elements
        return eln_elements.submit(
            self.client, eln_elements.build(self.client, args),
            approval=approval)

    def refused(self, **args):
        """The refusal of a call that must not send or file anything."""
        from delfin.lab.eln_work import WorkError
        before = len(self.writes())
        with pytest.raises(WorkError) as got:
            self.submit(**args)
        assert len(self.writes()) == before
        return str(got.value)

    def file(self, **args):
        from delfin.lab import eln_write
        before = len(self.writes())
        with pytest.raises(eln_write.WriteRefused) as got:
            self.submit(**args)
        assert got.value.code == "needs_approval", got.value
        assert len(self.writes()) == before
        return got.value

    def do(self, confirmed=True, **args):
        """File, let the person approve, send once, read back."""
        from delfin.lab import eln_write
        filed = self.file(**args)
        eln_write.grant(filed.request_id, approver="alice")
        before = len(self.writes())
        out = self.submit(approval=filed.request_id, **args)
        assert len(self.writes()) == before + 1
        assert out["ok"] is True
        if confirmed:
            assert out["not_confirmed"] == [], out
        return out, " | ".join(out["changes"])

    def sample(self, sid):
        return next((s for s in self.fake.samples if s["id"] == sid), None)


def _well(plate, name):
    from delfin.lab.eln_elements import well_name
    return next(w for w in plate["wells"]
                if well_name(w["position"]["x"], w["position"]["y"]) == name)


# -- the gate ---------------------------------------------------------------

def test_a_shape_nobody_registered_is_refused_not_sent(bare, monkeypatch):
    # Before the shared tables list these, submit names what is missing.
    from delfin.lab import eln_api, eln_elements, eln_write
    monkeypatch.delitem(eln_api.UNVERIFIED, "screen.create", raising=False)
    plan = eln_elements.create_screen(
        bare.client, {"name": "s"}, {"id": 3, "label": HOME})
    with pytest.raises(eln_write.WriteRefused) as got:
        eln_elements.submit(bare.client, plan)
    assert got.value.code == "refused_shape_unregistered"
    assert bare.writes() == []


def test_a_registered_shape_still_waits_for_a_capture(bare, monkeypatch):
    from delfin.lab import eln_write
    register(monkeypatch)
    with pytest.raises(eln_write.WriteRefused) as got:
        bare.submit(action="create_screen", collection=HOME,
                    fields={"name": "s"})
    assert got.value.code == "refused_shape_unverified"
    assert bare.writes() == []


def test_the_probe_covers_every_shape_and_names_what_stays(lab):
    from delfin.lab import eln_element_io, eln_probe
    for shape in eln_element_io.SHAPES:
        assert eln_probe.verified(shape), shape
    assert {row[0] for row in lab.probed["leftovers"]} == {
        "screen", "cell_line", "generic_element"}
    assert [r[0] for r in lab.probed["created"]].count("sample") == 1


def test_every_route_is_listed_once_and_no_delete_is(lab):
    from delfin.lab import eln_element_io, eln_routes
    rows = [(r.verb, r.path) for r in eln_routes.ELN_ROUTES]
    assert len(rows) == len(set(rows))
    assert not any(r.verb == "DELETE" for r in eln_element_io.ROUTES)
    for verb, path, _ in eln_element_io.SHAPES.values():
        route = eln_routes.match_route(verb, path.replace(":id", "1"))
        assert route.writes and not route.person_only, path


# -- wellplates ---------------------------------------------------------------

@pytest.fixture
def plate(lab):
    out, said = lab.do(
        action="create_wellplate", collection=HOME,
        fields={"name": "screen 1", "size": 24, "description": "first",
                "readout_titles": ["absorbance", "mass"],
                "wells": {"A1": {"sample_id": 11, "color": "#ff0000",
                                 "readouts": {"absorbance": "0.52 AU"}},
                          "D6": {"sample_id": 12, "additive": "buffer"}}})
    return lab, lab.fake.plates[-1], said


def test_a_plate_arrives_with_samples_and_readouts(plate):
    lab, row, said = plate
    assert (row["width"], row["height"], len(row["wells"])) == (6, 4, 24)
    first, last = _well(row, "A1"), _well(row, "D6")
    assert first["readouts"] == [{"value": "0.52", "unit": "AU"},
                                 {"value": "", "unit": ""}]
    assert last["position"] == {"x": 6, "y": 4}
    assert last["additive"] == "buffer"
    # A portion of its own per well; the bottle stays.
    assert first["sample"]["ancestor_ids"] == [11]
    assert first["sample"]["id"] != 11 and lab.sample(11)
    assert "S-001" in said and "2 new samples are split off" in said


def test_writing_readouts_loses_no_sample_and_no_label(plate):
    lab, row, _ = plate
    row["user_labels"] = [5]
    held = {w["sample"]["id"] for w in row["wells"] if w["sample"]}
    row["wells"][0]["sample"].update(molarity_value=1.5, density=0.9)
    before = copy.deepcopy(row)
    _, said = lab.do(
        action="update_wellplate", id=row["id"],
        fields={"append_description": "second", "add_readouts": ["pH"],
                "wells": {"A1": {"readouts": {"absorbance": 0.61}},
                          "B2": {"readouts": {"pH": "7.4"}}}})
    assert {w["sample"]["id"] for w in row["wells"] if w["sample"]} == held
    assert all(lab.sample(i) for i in held)
    assert row["wells"][0]["sample"]["density"] == 0.9
    assert row["user_labels"] == [5]
    assert row["readout_titles"] == ["absorbance", "mass", "pH"]
    assert _well(row, "A1")["readouts"][0]["value"] == "0.61"
    assert _well(row, "B2")["readouts"][2]["value"] == "7.4"
    assert _well(row, "A1")["color_code"] == "#ff0000"
    for name in ("C3", "D6"):
        old, new = _well(before, name), _well(row, name)
        assert (old["id"], old["additive"], old["label"]) == (
            new["id"], new["additive"], new["label"])
    assert "0.52 AU" in said and "the 2 samples on it stay" in said


def test_a_sample_goes_into_a_free_well_only(plate):
    lab, row, _ = plate
    why = lab.refused(action="update_wellplate", id=row["id"],
                      fields={"wells": {"A1": {"sample_id": 13}}})
    assert "would delete it" in why
    lab.do(action="update_wellplate", id=row["id"],
           fields={"wells": {"B1": {"sample_id": 13}}})
    assert _well(row, "B1")["sample"]["ancestor_ids"] == [13]
    assert _well(row, "A1")["sample"]


def test_a_plate_grows_and_does_not_shrink(plate):
    lab, row, _ = plate
    assert "deletes wells" in lab.refused(
        action="resize_wellplate", id=row["id"], fields={"size": "5x8"})
    lab.do(action="resize_wellplate", id=row["id"], fields={"size": "12x8"})
    assert (row["width"], row["height"]) == (12, 8)
    # The new wells have no rows yet; an update makes the ones it fills.
    lab.do(action="update_wellplate", id=row["id"],
           fields={"wells": {"H12": {"additive": "blank"}}})
    assert _well(row, "H12")["additive"] == "blank"
    assert _well(row, "D6")["sample"]


@pytest.mark.parametrize("fields, why", [
    ({"wells": {"Z9": {"additive": "x"}}}, "outside a plate"),
    ({"wells": {"A1": {"readouts": {"colour": 1}}}}, "not on this plate"),
    ({"wells": {"A1": {"readouts": 1}}}, "name the readout"),
    ({"wells": {"A1": {"color": "red"}}}, "#rrggbb"),
    ({"wells": {"A1": {"amount": "1 g"}}}, "no field amount"),
    ({"wells": {"A2": {"additive": "x"}, "a02": {"label": "y"}}}, "twice"),
    ({"add_readouts": ["mass"]}, "different"),
    ({}, "nothing to change"),
])
def test_a_plate_change_the_server_would_drop_is_refused(plate, fields, why):
    lab, row, _ = plate
    assert why in lab.refused(action="update_wellplate", id=row["id"],
                              fields=fields)


def test_a_plate_seen_in_part_is_not_written_back(plate):
    lab, row, _ = plate
    change = {"action": "update_wellplate", "id": row["id"],
              "fields": {"name": "x"}}
    row["wells"][3]["is_restricted"] = True
    assert "only in part" in lab.refused(**change)
    row["wells"][3]["is_restricted"] = False
    row["can_update"] = False
    assert "only a part" in lab.refused(**change)


def test_a_change_in_between_voids_the_approval(plate):
    from delfin.lab import eln_write
    lab, row, _ = plate
    args = {"action": "update_wellplate", "id": row["id"],
            "fields": {"name": "x"}}
    filed = lab.file(**args)
    eln_write.grant(filed.request_id, approver="alice")
    row["wells"][5]["additive"] = "someone else's entry"
    before = len(lab.writes())
    with pytest.raises(eln_write.WriteRefused):
        lab.submit(approval=filed.request_id, **args)
    assert len(lab.writes()) == before
    assert row["wells"][5]["additive"] == "someone else's entry"


def test_what_the_server_did_not_keep_is_reported(plate, monkeypatch):
    lab, row, _ = plate
    real = lab.fake._wells
    monkeypatch.setattr(lab.fake, "_wells", lambda plate_, given: real(
        plate_, [w for w in given if (w.get("sample") or {}).get("id")
                 != _well(row, "D6")["sample"]["id"]]))
    lost = _well(row, "D6")["sample"]["id"]
    out, _ = lab.do(confirmed=False, action="update_wellplate", id=row["id"],
                    fields={"wells": {"B2": {"additive": "x"}}})
    assert f"sample {lost} is no longer on the plate" in out["not_confirmed"]


def test_a_plate_reads_as_its_used_wells(plate):
    from delfin.lab import eln_element_io, eln_elements
    lab, row, _ = plate
    seen = eln_elements.view("wellplate", eln_element_io.load(
        lab.client, "wellplate", row["id"]))
    assert list(seen["wells"]) == ["A1", "D6"]
    assert seen["wells"]["A1"]["readouts"] == {"absorbance": "0.52 AU"}


def test_well_names_go_both_ways():
    from delfin.lab.eln_elements import well_name, well_position
    for at in ((1, 1), (12, 8), (3, 26), (7, 27), (100, 100)):
        assert well_position(well_name(*at), 100, 100) == at
    assert well_name(1, 27) == "AA1"


# -- screens ------------------------------------------------------------------

def test_a_screen_groups_plates_and_an_update_keeps_them(plate):
    lab, row, _ = plate
    second, _ = lab.do(action="create_wellplate", collection=HOME,
                       fields={"name": "screen 2", "size": "4x3"})
    lab.do(action="create_screen", collection=HOME,
           fields={"name": "solvents", "conditions": "25 °C",
                   "wellplates": [row["id"]]})
    screen = lab.fake.screens[-1]
    screen.update(user_labels=[5], component_graph_data={"nodes": [1]})
    _, said = lab.do(action="update_screen", id=screen["id"],
                     fields={"result": "A1 best",
                             "add_wellplates": [second["id"]]})
    assert [p["id"] for p in screen["wellplates"]] == [row["id"], second["id"]]
    assert screen["conditions"] == "25 °C" and screen["result"] == "A1 best"
    assert screen["user_labels"] == [5]
    assert screen["component_graph_data"] == {"nodes": [1]}
    assert "its wellplates (1) and research plans (0) stay" in said


def test_a_screen_names_only_plates_that_exist(lab):
    from delfin.lab import eln_api
    with pytest.raises(eln_api.ClientError):
        lab.submit(action="create_screen", collection=HOME,
                   fields={"name": "x", "wellplates": [9999]})
    assert lab.writes() == []


# -- cell lines -----------------------------------------------------------------

@pytest.fixture
def cells(lab):
    lab.do(action="create_cell_line", collection=HOME,
           fields={"line_name": "HeLa", "source": "ATCC", "passage": 4,
                   "amount": "20000 units/cm²", "organism": "human",
                   "biosafety_level": "S1", "optimal_growth_temp": 37,
                   "contamination": "none", "short_label": "HE-1"})
    return lab, lab.fake.cells[-1]


def test_a_new_passage_empties_no_field(cells):
    lab, row = cells
    before = copy.deepcopy(row)
    lab.do(action="update_cell_line", id=row["id"], fields={"passage": 5})
    assert row["passage"] == 5
    assert {**row, "passage": 4} == before


@pytest.mark.parametrize("field", [
    "organism", "tissue", "disease", "cell_type", "mutation", "variant",
    "biosafety_level", "growth_medium", "optimal_growth_temp",
    "cryo_pres_medium", "gender", "line_description", "line_name", "source"])
def test_the_record_all_users_share_is_not_changed(cells, field):
    lab, row = cells
    before = copy.deepcopy(row["cellline_material"])
    # Beside a change that is allowed, too: nothing of the call is filed.
    why = lab.refused(action="update_cell_line", id=row["id"],
                      fields={"passage": 5, field: "S2"})
    assert field in why and "every user of this server shares" in why
    lab.do(action="update_cell_line", id=row["id"], fields={"passage": 5})
    assert row["cellline_material"] == before


def test_an_existing_record_is_used_and_not_overruled(cells):
    lab, _ = cells
    args = {"action": "create_cell_line", "collection": HOME}
    new = {"line_name": "HeLa", "source": "ATCC", "passage": 1,
           "amount": "5 g"}
    assert "would ignore organism" in lab.refused(
        **args, fields={**new, "organism": "mouse"})
    lab.do(**args, fields=new)
    assert len(lab.fake.materials) == 1


def test_a_cell_line_only_shared_with_this_account_stays(cells):
    # The server checks read access only, so the refusal has to be ours.
    lab, row = cells
    lab.fake.shared.append({"id": 77, "label": "shared",
                            "permission_level": 0})
    row["collection_id"] = 77
    assert "not in a collection of this account" in lab.refused(
        action="update_cell_line", id=row["id"], fields={"passage": 9})


# -- devices ----------------------------------------------------------------------

def test_a_device_gains_an_operator_and_keeps_the_first(lab):
    lab.do(action="create_device_description", collection=HOME,
           fields={"name": "HPLC", "room": "1.01", "operators": [
               {"name": "first", "phone": "1"}]})
    row = lab.fake.devices[-1]
    lab.do(action="update_device_description", id=row["id"],
           fields={"add_operators": {"name": "second"},
                   "add_planned_maintenance": [{"date": "2027-01-15",
                                                "costs": 120}],
                   "append_description": "new column"})
    assert [o["name"] for o in row["operators"]] == ["first", "second"]
    assert row["room"] == "1.01" and row["description"] == "new column"
    assert "ontologies" not in lab.writes()[-1]["body"]
    row["operators"][0]["pager"] = "2"
    assert "cannot send back" in lab.refused(
        action="update_device_description", id=row["id"],
        fields={"add_operators": {"name": "third"}})


def test_an_error_answered_with_200_is_an_error(lab):
    from delfin.lab import eln_write
    args = {"action": "create_device_description", "collection": HOME,
            "fields": {"name": "refused by a validation"}}
    filed = lab.file(**args)
    eln_write.grant(filed.request_id, approver="alice")
    with pytest.raises(eln_write.WriteRefused) as got:
        lab.submit(approval=filed.request_id, **args)
    assert got.value.code == "refused_by_server"


# -- vessels ------------------------------------------------------------------------

def test_a_vessel_comes_from_a_template_and_is_weighed(lab):
    lab.do(action="create_vessel", collection=HOME,
           fields={"template": "Schlenk 50", "name": "flask 7"})
    row = lab.fake.vessels[-1]
    lab.do(action="update_vessel", id=row["id"], fields={"weight": "81.5 g"})
    assert (row["weight_amount"], row["weight_unit"]) == (81.5, "g")
    assert row["name"] == "flask 7"
    row["collection_id"] = 999                 # the server would let it pass
    assert "not in a collection of this account" in lab.refused(
        action="update_vessel", id=row["id"], fields={"weight": "1 g"})
    assert "Schlenk 50" in lab.refused(
        action="create_vessel", collection=HOME,
        fields={"template": "none", "name": "x"})


# -- protein samples -----------------------------------------------------------------

def test_a_protein_sample_keeps_its_other_values(lab):
    lab.do(action="create_macromolecule_sample", collection=HOME,
           fields={"accession": "p69905", "name": "Hb", "purity": "95 %",
                   "concentration": "2 mg/L", "obtained_by": "purchased"})
    row = lab.fake.protein_samples[-1]
    row["inventory_sample"] = True
    before = copy.deepcopy(row)
    # Both spellings of micro are the one the server takes.
    lab.do(action="update_macromolecule_sample", id=row["id"],
           fields={"volume_as_used": "5 \u03bcL"})
    assert row["volume_as_used_unit"] == "\u00b5L"
    assert {**row, "volume_as_used_value": None,
            "volume_as_used_unit": "L"} == before
    row["sequence_based_macromolecule"]["uniprot_derivation"] = \
        "uniprot_modified"
    assert "modified or own protein" in lab.refused(
        action="update_macromolecule_sample", id=row["id"],
        fields={"name": "x"})


def test_a_protein_is_not_created_outside_every_collection(lab):
    lab.fake.shared.append({"id": 77, "label": "read only",
                            "permission_level": 0})
    assert "only shared" in lab.refused(
        action="create_macromolecule_sample", collection="read only",
        fields={"accession": "P69905", "name": "Hb"})


# -- generic elements ------------------------------------------------------------------

@pytest.fixture
def mof(lab):
    _, said = lab.do(
        action="create_generic_element", collection=HOME,
        fields={"class": "MOF", "name": "UiO-66", "values": {"Synthesis": {
            "Linker": "BDC", "Steps": 2, "Solvent": "DMF", "Dry": True,
            "temp": 120}}})
    return lab, lab.fake.generics[-1], said


def _fields(row):
    return {f["field"]: f.get("value")
            for f in row["properties"]["layers"]["synthesis"]["fields"]}


def test_a_generic_element_is_filled_by_its_labels(mof):
    _, row, said = mof
    assert _fields(row) == {"linker": "BDC", "steps": 2, "solvent": "dmf",
                            "dry": True, "temp": 120.0, "start": None}
    assert "temp: 120 C" in said and "Solvent: DMF" in said
    assert row["properties"]["klass"] == "Element"


def test_changing_one_field_keeps_the_rest_and_the_linked_sample(mof):
    lab, row, _ = mof
    link = {"el_id": 11, "el_label": "S-001", "is_new": False}
    row["properties"]["layers"]["synthesis"]["fields"][-1]["value"] = link
    lab.fake.links = [(row["id"], 11)]
    row["user_labels"] = [5]
    lab.do(action="update_generic_element", id=row["id"],
           fields={"values": {"synthesis": {"solvent": "Water"}}})
    assert _fields(row) == {"linker": "BDC", "steps": 2, "solvent": "h2o",
                            "dry": True, "temp": 120.0, "start": link}
    assert lab.fake.links == [(row["id"], 11)]
    assert row["user_labels"] == [5]
    row["properties"]["layers"]["synthesis"]["fields"][-1]["value"][
        "is_new"] = True
    assert "split another sample" in lab.refused(
        action="update_generic_element", id=row["id"], fields={"name": "x"})


@pytest.mark.parametrize("values, why", [
    ({"Synthesis": {"Start": 11}}, "drag_sample field"),
    ({"Synthesis": {"Solvent": "THF"}}, "DMF, Water"),
    ({"Synthesis": {"Steps": 1.5}}, "whole number"),
    ({"Synthesis": {"temp": {"value": 1, "unit": "K"}}}, "entered in 'C'"),
    ({"Workup": {"x": 1}}, "Synthesis"),
])
def test_a_value_the_form_has_no_place_for_is_refused(lab, values, why):
    assert why in lab.refused(
        action="create_generic_element", collection=HOME,
        fields={"class": "mof", "name": "x", "values": values})


def test_an_unknown_class_lists_the_ones_there_are(lab):
    assert KLASS["label"] in lab.refused(
        action="create_generic_element", collection=HOME,
        fields={"class": "polymer", "name": "x"})


# -- every type ---------------------------------------------------------------------------

@pytest.mark.parametrize("says_total", [True, False])
def test_a_long_list_is_read_to_its_end_and_not_round_again(
        lab, monkeypatch, says_total):
    from delfin.lab import eln_element_io
    for _ in range(100):
        lab.fake.new(lab.fake.devices, collection_id=3, name="d")
    if not says_total:                 # then only the repeated page ends it
        real = lab.fake._list
        monkeypatch.setattr(lab.fake, "_list", lambda *a: [
            x if not isinstance(x, dict) else {**x, "x-total": ""}
            for x in real(*a)])
    rows, complete = eln_element_io.listing(lab.client, "device_description")
    assert complete and len({r["id"] for r in rows}) == len(rows) == 100


def test_nothing_is_created_in_all_or_deleted_by_any_action(lab):
    from delfin.lab import eln_elements
    assert "'All'" in lab.refused(action="create_screen", collection="All",
                                  fields={"name": "x"})
    assert not any(word in action for action in eln_elements.ACTIONS
                   for word in ("delete", "remove", "share"))


def test_analyses_and_collections_need_one_entry_in_the_shared_table(
        lab, monkeypatch):
    # What the wiring note asks for: these three types answer in the envelope
    # `Client.element` reads, so `eln_work` serves them once it names them.
    from delfin.lab import eln_work
    home = {"id": 3, "label": HOME}
    for element, action in (("wellplate", "create_wellplate"),
                            ("screen", "create_screen"),
                            ("device_description",
                             "create_device_description")):
        monkeypatch.setitem(eln_work._PLURAL, element, f"{element}s")
        made, _ = lab.do(action=action, collection=HOME, fields={"name": "x"})
        plan = eln_work.add_analysis(lab.client, element, made["id"],
                                     {"name": "a", "kind": "IR"}, [])
        assert plan.steps[0].path == "/api/v1/containers/container"
        plan = eln_work.to_collection(lab.client, element, [made["id"]],
                                      {"id": 4, "label": "Analysis"}, home)
        assert plan.steps[0].body["ui_state"][element]["checkedIds"] == [
            made["id"]]
