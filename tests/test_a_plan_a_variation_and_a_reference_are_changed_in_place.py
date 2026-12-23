"""Changes inside an element: nothing that is not named is touched."""
import copy

import pytest

pytest.importorskip("rdkit")

from _eln_entries_fake import Lab, lab_environment, lab_home       # noqa: E402
from _eln_lab_entries import seed_plan, seed_suzuki      # noqa: E402


@pytest.fixture(scope="module")
def _shared(tmp_path_factory):
    return lab_home(tmp_path_factory.mktemp("eln"))


@pytest.fixture
def lab(_shared, tmp_path, monkeypatch):
    lab_environment(_shared, monkeypatch)
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "ledger"))
    return Lab()


@pytest.fixture
def plan(lab):
    seed_plan(lab)
    row = lab.fake.research_plans[-1]
    row["body"].insert(1, {"id": "img", "type": "image", "value": {
        "file_name": "a.png", "public_name": "x.png", "zoom": None}})
    row["body"][0]["value"] = {"ops": [
        {"insert": "The acid melts at "},
        {"insert": "112", "attributes": {"bold": True}},
        {"insert": " °C, "}, {"insert": {"image": "x"}},
        {"insert": "see the table.\n"}]}
    lab.fake.calls.clear()
    return row


def edit(lab, plan, *edits, ok=True):
    args = {"action": "edit_research_plan", "id": plan["id"],
            "fields": {"edits": list(edits)}}
    return lab.do(**args)[1] if ok else lab.call(**args)


# -- research plan ----------------------------------------------------------

def test_a_passage_is_replaced_and_its_formatting_and_the_rest_stay(lab,
                                                                    plan):
    before = copy.deepcopy(plan["body"])
    said = edit(lab, plan, {"block": before[0]["id"], "find": "at 112 °C",
                            "replace": "at 122 °C"})
    assert any("'at 112 °C' becomes 'at 122 °C'" in line for line in said)
    ops = plan["body"][0]["value"]["ops"]
    assert "".join(o["insert"] for o in ops if isinstance(o["insert"], str)) \
        == "The acid melts at 122 °C, see the table.\n"
    assert {"insert": {"image": "x"}} in ops
    assert plan["body"][1:] == before[1:]


def test_only_the_formatted_word_keeps_its_format(lab, plan):
    edit(lab, plan, {"block": plan["body"][0]["id"], "find": "112",
                     "replace": "122"})
    assert plan["body"][0]["value"]["ops"][1] == {
        "insert": "122", "attributes": {"bold": True}}


def test_a_cell_a_row_and_a_block_in_between(lab, plan):
    text, image, table = (b["id"] for b in plan["body"])
    said = " | ".join(edit(
        lab, plan,
        {"block": table, "cell": {"row": 2, "column": "Ausbeute"},
         "value": "71 %"},
        {"block": table, "add_rows": [["4", "Butanol", None]]},
        {"after": text, "text": "New paragraph."}))
    assert "row 2, Ausbeute: empty becomes 71 %" in said
    assert "Butanol" in said and "New paragraph." in said
    kinds = [b["type"] for b in plan["body"]]
    assert kinds == ["richtext", "richtext", "image", "table"]
    rows = plan["body"][3]["value"]["rows"]
    assert [r["c2"] for r in rows] == ["82 %", "71 %", "", ""]


@pytest.mark.parametrize("change, why", [
    ({"block": 0, "find": "acid", "replace": ""}, "in the notebook itself"),
    ({"block": 0, "find": "e", "replace": "x"}, "exactly once"),
    ({"block": 0, "find": "°C, see", "replace": "x"}, "0 times"),
    ({"block": 2, "cell": {"row": 9, "column": "Ausbeute"}, "value": 1},
     "3 rows"),
    ({"block": 2, "cell": {"row": 1, "column": "Yield"}, "value": 1},
     "fits 0 columns"),
    ({"block": 2, "add_rows": [["1"]]}, "one value for each column"),
    ({"block": "nope", "find": "a", "replace": "b"}, "no block 'nope'"),
    ({"text": "x"}, "names the block"),
])
def test_an_edit_that_fits_nowhere_is_refused(lab, plan, change, why):
    if isinstance(change.get("block"), int):
        change = {**change, "block": plan["body"][change["block"]]["id"]}
    out = edit(lab, plan, change, ok=False)
    assert out["code"] == "refused_input" and why in out["error"], out


def test_a_plan_changed_after_the_approval_is_not_overwritten(lab, plan):
    args = {"action": "edit_research_plan", "id": plan["id"], "fields": {
        "edits": [{"block": plan["body"][0]["id"], "find": "112",
                   "replace": "122"}]}}
    approval = lab.approve(lab.file(**args))
    plan["body"][2]["value"]["rows"][0]["c2"] = "83 %"
    assert lab.call(**args, approval=approval)["code"] == "refused_approval"
    assert lab.writes() == []


# -- variations -------------------------------------------------------------

@pytest.fixture
def suzuki(lab):
    seed_suzuki(lab)
    lab.fake.calls.clear()
    return lab.fake.reactions[-1]


def vary(lab, row, *variations):
    return lab.do(action="add_variations", id=row["id"],
                  fields={"variations": list(variations)})[1]


def test_a_repeat_with_other_conditions_leaves_the_reaction_alone(lab,
                                                                  suzuki):
    before = copy.deepcopy(suzuki)
    boronic = suzuki["starting_materials"][1]
    product = suzuki["products"][0]
    said = " | ".join(vary(lab, suzuki, {
        "temperature": "353.15 K", "duration": "2 h", "notes": "new batch",
        "materials": [{"sample_id": boronic["id"], "equivalent": 1.5},
                      {"sample_id": product["id"], "amount": "152 mg"}]}))
    for key in before:
        if key not in ("variations", "container"):
            assert suzuki[key] == before[key], key
    row = suzuki["variations"][0]
    assert row["id"] == 1 and row["uuid"]
    assert row["properties"] == {
        "temperature": {"value": 80.0, "unit": "°C"},
        "duration": {"value": 7200.0, "unit": "Second(s)"}}
    changed = row["startingMaterials"][str(boronic["id"])]
    assert changed["equivalent"]["value"] == pytest.approx(1.5)
    assert changed["mass"]["value"] == pytest.approx(0.18287, rel=1e-3)
    made = row["products"][str(product["id"])]
    assert made["yield"]["value"] == pytest.approx(82.5, abs=0.2)
    assert made["aux"]["materialType"] == "products"
    assert "yield of" in said and "1.5 equiv" in said


def test_a_new_row_claims_no_result_that_was_not_given(lab, suzuki):
    vary(lab, suzuki, {"temperature": "90 °C"})
    made = next(iter(suzuki["variations"][0]["products"].values()))
    assert made["mass"]["value"] is None and made["yield"]["value"] is None


def test_a_result_is_added_to_a_row_and_the_others_stay(lab, suzuki):
    vary(lab, suzuki, {"temperature": "50 °C", "notes": "first"},
         {"temperature": "90 °C"})
    before = copy.deepcopy(suzuki["variations"])
    product = suzuki["products"][0]["id"]
    vary(lab, suzuki, {"variation": 1, "notes": "isolated on Monday",
                       "materials": [{"sample_id": product,
                                      "amount": "90 mg"}]})
    first, second = suzuki["variations"]
    assert second == before[1] and first["uuid"] == before[0]["uuid"]
    assert first["metadata"]["notes"] == "first\nisolated on Monday"
    assert first["properties"] == before[0]["properties"]
    assert first["products"][str(product)]["mass"]["value"] == 0.09


@pytest.mark.parametrize("variation, why", [
    ({"temperature": "RT"}, "go into notes"),
    ({"duration": "overnight"}, "go into notes"),
    ({"variation": 7, "notes": "x"}, "no variation 7"),
    ({"materials": [{"sample_id": 11, "amount": "1 g"}]},
     "not a material of this reaction"),
    ({}, "say what differs"),
])
def test_a_variation_that_cannot_be_entered_is_refused(lab, suzuki,
                                                       variation, why):
    out = lab.call(action="add_variations", id=suzuki["id"],
                   fields={"variations": [variation]})
    assert out["code"] == "refused_input" and why in out["error"], out


def test_a_reaction_that_hides_its_variations_is_not_changed(lab, suzuki):
    suzuki.pop("variations", None)
    send = lab.fake.send

    def without(*args):
        status, headers, body = send(*args)
        return status, headers, body.replace(b'"variations": []',
                                             b'"variations": null')
    lab.fake.send = without
    out = lab.call(action="add_variations", id=suzuki["id"], fields={
        "variations": [{"temperature": "90 °C"}]})
    assert "no list of variations" in out["error"], out


# -- literature -------------------------------------------------------------

def refer(row, **fields) -> dict:
    return {"action": "add_literature", "element": "reaction",
            "id": row["id"], "fields": fields}


def test_a_reference_is_added_once(lab, suzuki):
    lab.do(**refer(suzuki, doi="https://doi.org/10.9999/abc",
                   kind="citedRef"))
    assert lab.fake.literals[0]["ref"] == {
        "doi": "10.9999/abc", "url": None, "title": None, "isbn": None,
        "litype": "citedRef"}
    out = lab.call(**refer(suzuki, doi="doi:10.9999/ABC"))
    assert "already" in out["error"]


@pytest.mark.parametrize("fields, why", [
    ({"doi": "see SI"}, "not a DOI"), ({"isbn": "1"}, "needs a DOI"),
    ({"url": "javascript:x"}, "not a web address"),
    ({"title": "t", "kind": "cited"}, "not one the notebook offers"),
])
def test_a_reference_that_is_none_is_refused(lab, suzuki, fields, why):
    out = lab.call(**refer(suzuki, **fields))
    assert out["code"] == "refused_input" and why in out["error"], out


# -- the gates --------------------------------------------------------------

@pytest.mark.parametrize("named", [True, False])
def test_the_new_shapes_need_a_name_and_a_capture(
        lab, suzuki, tmp_path, monkeypatch, named):
    from delfin.lab import eln_api, eln_details
    if named:
        monkeypatch.setenv("DELFIN_ELN_CAPTURE", str(tmp_path / "none"))
    else:
        for shape in eln_details.SHAPES:
            monkeypatch.delitem(eln_api.UNVERIFIED, shape)
    for args in (refer(suzuki, doi="10.9999/abc"),
                 {"action": "add_variations", "id": suzuki["id"],
                  "fields": {"variations": [{"temperature": "90 °C"}]}}):
        out = lab.call(**args)
        assert out["code"] == "refused_shape_unverified", out
    assert lab.writes() == []


def test_a_server_without_these_routes_does_not_stop_the_probe(tmp_path):
    from types import SimpleNamespace

    from _eln_fake import FAKE_URL, FakeELN

    from delfin.lab import eln_api
    from delfin.lab.eln_details import SHAPES, probe_shapes
    fake = FakeELN()
    run_ = SimpleNamespace(record={"shapes": {}}, client=eln_api.Client(
        FAKE_URL, lambda name: fake.token, transport=fake.send))
    probe_shapes(run_, 1)
    assert set(run_.record["shapes"]) == set(SHAPES)
    assert not any(s["verified"] for s in run_.record["shapes"].values())


def test_a_key_the_capture_never_sent_is_refused(lab):
    from delfin.lab.eln_details import gate
    from delfin.lab.eln_work import Step
    step = Step("POST", "/api/v1/literatures",
                {"element_type": "reaction", "element_id": 1, "ref": {},
                 "share_with": 3}, "literature.add")
    assert "share_with" in gate(step)


# -- labels -----------------------------------------------------------------

def test_a_variation_keeps_the_labels_of_the_reaction(lab, suzuki):
    suzuki["user_labels"] = [7, 9]
    vary(lab, suzuki, {"temperature": "77,5 °C", "duration": "1,5 h"})
    assert suzuki["user_labels"] == [7, 9]
    assert suzuki["variations"][0]["properties"] == {
        "temperature": {"value": 77.5, "unit": "°C"},
        "duration": {"value": 5400.0, "unit": "Second(s)"}}


def test_an_edited_plan_keeps_its_labels(lab, plan):
    plan["user_labels"] = [7]
    edit(lab, plan, {"block": plan["body"][0]["id"], "find": "112",
                     "replace": "122"})
    assert plan["user_labels"] == [7]


def test_a_reference_leaves_the_labels_alone(lab, suzuki):
    suzuki["user_labels"] = [7]
    lab.do(**refer(suzuki, doi="10.9999/abc"))
    assert suzuki["user_labels"] == [7]
    assert not [w for w in lab.writes() if w[0] == "PUT"]


def test_a_changed_text_is_shown_in_full_and_with_hidden_characters(
        lab, plan, suzuki):
    long = "melts at 121 °C, " * 20 + "THE END\x1b[1A"
    out = lab.file(action="edit_research_plan", id=plan["id"], fields={
        "edits": [{"block": plan["body"][0]["id"], "find": "112",
                   "replace": long}]})
    said = "\n".join(out["draft"]["changes"])
    assert "THE END<U+001B>[1A" in said and "\x1b" not in said
    out = lab.file(action="add_variations", id=suzuki["id"], fields={
        "variations": [{"temperature": "90 °C", "notes": long}]})
    assert "THE END<U+001B>[1A" in "\n".join(out["draft"]["changes"])


def test_a_number_with_two_readings_is_refused(lab, suzuki):
    out = lab.call(action="add_variations", id=suzuki["id"], fields={
        "variations": [{"duration": "1,500 h"}]})
    assert out["code"] == "refused_input" and "1,500" in out["error"]
