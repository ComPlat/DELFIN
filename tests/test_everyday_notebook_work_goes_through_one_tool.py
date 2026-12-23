"""A chemist's everyday entries, made by the agent and approved by a person.

Every test drives ``eln_tools.execute("eln_change", ...)`` against the fake
server, which behaves as the real one was read to behave: an update resets
what the body leaves out, a reaction update destroys the materials it does
not name, an upload is refused with HTTP 200, and an unknown upload key is
dropped without a word. So a lost value or a lost material is a failure here.
"""
import copy
import json

import pytest

from _eln_fake import FAKE_URL, FakeELN, seed_captures


@pytest.fixture
def lab(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.setenv("DELFIN_ELN_URL", FAKE_URL)
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    from delfin.agent import credentials, trust_store
    trust_store.forget_cached_keys()
    credentials.set_credential("CHEMOTION_API_TOKEN", "chemtoken_secret_XYZ",
                               store="file")
    monkeypatch.setenv("DELFIN_ELN_CAPTURE",
                       seed_captures(tmp_path / "captures"))
    yield Lab(FakeELN())
    trust_store.forget_cached_keys()


class Lab:
    def __init__(self, fake):
        self.fake = fake

    def call(self, tool="eln_change", **args):
        from delfin.lab import eln_tools
        return json.loads(eln_tools.execute(
            tool, {**args, "_transport": self.fake.send}, None))

    def writes(self):
        return [c for c in self.fake.calls
                if c["method"] != "GET" and "/search/" not in c["path"]]

    def do(self, **args):
        """File, let the person approve, send. Nothing goes out before."""
        from delfin.lab import eln_write
        before = len(self.writes())
        filed = self.call(**args)
        assert filed.get("code") == "needs_approval", filed
        assert len(self.writes()) == before
        eln_write.grant(filed["request_id"], approver="alice")
        sent = self.call(**args, approval=filed["request_id"])
        assert sent.get("ok") is True, sent
        assert sent.get("not_confirmed", []) == [], sent
        return sent, filed["draft"]["changes"]

    def sample(self, sid):
        return next(s for s in self.fake.samples if s["id"] == sid)

    def reaction(self, rid):
        return next(r for r in self.fake.reactions if r["id"] == rid)


HOME = "Synthesis 2026"


def test_a_sample_arrives_with_structure_amount_and_properties(lab):
    sent, changes = lab.do(
        action="create_sample", collection=HOME,
        fields={"name": "benzoic acid", "smiles": "OC(=O)c1ccccc1",
                "amount": "250 mg", "purity": "98 %", "location": "shelf 2",
                "melting_point": [121, 123]})
    row = lab.sample(sent["id"])
    assert (row["target_amount_value"], row["target_amount_unit"]) == (0.25, "g")
    assert row["purity"] == 0.98 and row["location"] == "shelf 2"
    assert row["melting_point"] == "121.0..123.0"
    assert "V2000" in row["molfile"] and row["decoupled"] is False
    assert row["collection_id"] == 3
    said = " | ".join(changes)
    assert "C7H6O2" in said and "250 mg" in said and HOME in said


def test_changing_one_field_of_a_sample_loses_no_other(lab):
    row = lab.sample(11)
    row.update(solvent=[{"label": "THF", "smiles": "C1CCOC1", "ratio": 1}],
               dry_solvent=True, decoupled=True, boiling_point="65.0..68.0",
               description="first line")
    before = copy.deepcopy(row)
    lab.do(action="update_sample", id=11,
           fields={"append_description": "second line", "location": "B4"})
    after = lab.sample(11)
    assert after["description"] == "first line\nsecond line"
    assert after["location"] == "B4"
    for key in ("solvent", "dry_solvent", "decoupled", "boiling_point",
                "name", "container"):
        assert after[key] == before[key], key


@pytest.mark.parametrize("element, fields", [
    ("sample", {"location": "B4"}),
    ("reaction", {"append_observation": "turned yellow"}),
    ("research_plan", {"text": "one more line"})])
def test_an_update_keeps_the_labels_of_the_element(lab, element, fields):
    """The server drops the account's own labels when the body names none."""
    made, _ = lab.do(action=f"create_{element}", collection=HOME,
                     fields={"name": "labelled"})
    row = next(r for r in getattr(lab.fake, f"{element}s")
               if r["id"] == made["id"])
    row["user_labels"] = [4, 9]
    lab.do(action=f"update_{element}", id=row["id"], fields=fields)
    assert row["user_labels"] == [4, 9]


def test_a_reaction_is_set_up_with_amounts_from_equivalents(lab):
    bottle = copy.deepcopy(lab.sample(11))
    sent, changes = lab.do(
        action="create_reaction", collection=HOME,
        fields={"name": "esterification", "temperature": "80 °C",
                "duration": "16 h", "description": "stirred",
                "materials": {
                    "starting_materials": [{"sample_id": 11,
                                            "amount": "164.2 mg"}],
                    "reactants": [{"smiles": "CCO", "name": "ethanol",
                                   "equivalent": 5}],
                    "products": [{"smiles": "CCOC(C)=O", "name": "ester",
                                  "real_amount": "44.05 mg"}]}})
    row = lab.reaction(sent["id"])
    (start,), (ethanol,), (ester,) = (
        row[g] for g in ("starting_materials", "reactants", "products"))
    # 1 mmol of the reference; the portion is a sample of its own.
    assert start["reference"] is True and start["id"] != 11
    assert lab.sample(11) == bottle
    assert ethanol["target_amount_unit"] == "g"
    assert ethanol["target_amount_value"] == pytest.approx(0.23035, rel=1e-3)
    assert ester["equivalent"] == pytest.approx(0.5, rel=1e-3)
    assert row["temperature"]["userText"] == "80"
    assert row["duration"] == "16 Hour(s)"
    said = " | ".join(changes)
    assert "the reference" in said and "yield 50.0 % (calculated)" in said


@pytest.fixture
def running(lab):
    sent, _ = lab.do(
        action="create_reaction", collection=HOME,
        fields={"name": "esterification", "observation": "clear",
                "materials": {
                    "starting_materials": [{"sample_id": 11,
                                            "amount": "164.2 mg"}],
                    "reactants": [{"smiles": "CCO", "equivalent": 5}],
                    "products": [{"sample_id": 12}]}})
    return lab, sent["id"]


def test_recording_the_result_keeps_every_material(running):
    lab, rid = running
    before = copy.deepcopy(lab.reaction(rid))
    product = before["products"][0]["id"]
    _, changes = lab.do(
        action="update_reaction", id=rid,
        fields={"status": "Done", "append_observation": "turned yellow",
                "change_materials": [{"sample_id": product,
                                      "real_amount": "82.1 mg"}]})
    after = lab.reaction(rid)
    for group in ("starting_materials", "reactants", "solvents", "products"):
        assert [m["id"] for m in after[group]] == \
            [m["id"] for m in before[group]], group
    assert after["starting_materials"][0]["target_amount_value"] == \
        pytest.approx(0.1642)
    assert after["reactants"][0]["equivalent"] == 5
    assert after["products"][0]["real_amount_value"] == pytest.approx(0.0821)
    # The yield is worked out again for the new amount.
    assert after["products"][0]["equivalent"] == pytest.approx(0.5)
    assert after["status"] == "Done"
    text = "".join(op["insert"] for op in after["observation"]["ops"])
    assert "clear" in text and "turned yellow" in text
    assert "3 materials stay" in changes[0]
    # Every material still exists as a sample.
    for group in ("starting_materials", "reactants", "products"):
        for material in after[group]:
            lab.sample(material["id"])


def test_a_forgotten_solvent_is_added_beside_the_others(running):
    lab, rid = running
    lab.do(action="update_reaction", id=rid, fields={"add_materials": {
        "solvents": [{"smiles": "Cc1ccccc1", "name": "toluene",
                      "amount": "5 mL"}]}})
    row = lab.reaction(rid)
    assert [len(row[g]) for g in ("starting_materials", "reactants",
                                  "solvents", "products")] == [1, 1, 1, 1]
    assert row["solvents"][0]["target_amount_unit"] == "l"


def test_an_analysis_arrives_with_its_files_beside_the_old_ones(lab, tmp_path):
    from delfin.lab import eln_work
    old = eln_work.analyses(lab.sample(11))
    assert old, "the fake sample ships an analysis"
    files = []
    for name, size in (("nmr.jdx", 12_000), ("nmr.txt", 10)):
        path = tmp_path / name
        path.write_bytes(bytes(range(256)) * (size // 256) + b"\r\n--x\r\n")
        files.append(str(path))
    lab.do(action="add_analysis", element="sample", id=11, files=files,
           fields={"kind": "1H NMR", "text": "7.26 (s)",
                   "status": "Confirmed"})
    now = eln_work.analyses(lab.sample(11))
    assert now[:len(old)] == old and len(now) == len(old) + 1
    assert [f["name"] for f in now[-1]["files"]] == ["nmr.jdx", "nmr.txt"]
    assert now[-1]["text"] == "7.26 (s)" and "1H" in now[-1]["kind"]
    assert lab.fake.uploaded[0]["data"] == (tmp_path / "nmr.jdx").read_bytes()
    # What the agent reads afterwards shows it too.
    read = lab.call("eln_read", element="samples", id=11)
    assert read["analysis_details"][-1]["files"][0]["name"] == "nmr.jdx"


def test_an_upload_the_server_refuses_is_not_reported_as_done(lab, tmp_path):
    from delfin.lab import eln_write
    path = tmp_path / "ir.csv"
    path.write_text("1,2\n")
    args = dict(action="add_analysis", element="sample", id=11,
                files=[str(path)])
    filed = lab.call(**args)
    eln_write.grant(filed["request_id"], approver="alice")
    real = lab.fake.send

    def damaged(method, url, body, headers, timeout):
        if url.endswith("/upload_chunk"):
            body = body.replace(b"1,2", b"1,3")
        return real(method, url, body, headers, timeout)

    lab.fake.send = damaged
    out = lab.call(**args, approval=filed["request_id"])
    assert out["code"] == "refused_by_server", out
    assert "did not take the file" in out["error"]
    assert not [c for c in lab.fake.calls if "containers" in c["path"]]


def test_elements_are_added_to_and_moved_between_collections(lab):
    found = lab.call("eln_find", element="collections")
    labels = [c["label"] for c in found["collections"] if c["id"] != 3
              and c["label"] != "All"]
    other = next(c for c in found["collections"] if c["label"] == labels[0])
    lab.do(action="add_to_collection", element="sample", id=[11, 12],
           collection=other["label"])
    assert lab.sample(11)["collections"] == [3, other["id"]]
    _, changes = lab.do(action="move_to_collection", element="sample", id=12,
                        collection=HOME, from_collection=other["label"])
    assert other["id"] not in lab.sample(12)["collections"]
    assert "take it out of" in changes[0]


def test_a_collection_is_made_and_filled(lab):
    sent, changes = lab.do(action="create_collection",
                           fields={"name": "Esterification"})
    assert changes == ["new collection 'Esterification'"]
    lab.do(action="add_to_collection", element="sample", id=11,
           collection="Esterification")
    assert sent["id"] in lab.sample(11)["collections"]
    _, changes = lab.do(action="create_collection", collection=HOME,
                        fields={"name": "Batch 2"})
    assert changes == [f"new collection 'Batch 2' inside {HOME!r}"]
    made = [c for c in lab.writes() if c["path"] == "/api/v1/collections"]
    assert made[-1]["body"]["parent_id"] == 3


def test_a_research_plan_is_written_extended_and_found(lab):
    sent, _ = lab.do(action="create_research_plan", collection=HOME,
                     fields={"name": "screening", "text": "three solvents",
                             "table": {"columns": ["solvent", "yield"],
                                       "rows": [["THF", 40], ["DMF", 71]]},
                             "link_samples": [11]})
    first = copy.deepcopy(lab.fake.research_plans[-1]["body"])
    assert [b["type"] for b in first] == ["richtext", "table", "sample"]
    lab.do(action="update_research_plan", id=sent["id"],
           fields={"text": "DMF is best"})
    body = lab.fake.research_plans[-1]["body"]
    assert body[:3] == first and len(body) == 4
    found = lab.call("eln_find", element="research_plans", collection=HOME)
    assert [r["name"] for r in found["rows"]] == ["screening"]


def test_a_change_made_in_between_voids_the_approval(running):
    from delfin.lab import eln_write
    lab, rid = running
    args = dict(action="update_reaction", id=rid, fields={"status": "Done"})
    filed = lab.call(**args)
    eln_write.grant(filed["request_id"], approver="alice")
    lab.reaction(rid)["reactants"][0]["equivalent"] = 7
    before = len(lab.writes())
    out = lab.call(**args, approval=filed["request_id"])
    assert out["code"] == "refused_approval", out
    assert len(lab.writes()) == before


def test_an_element_seen_only_in_part_is_not_changed(lab):
    lab.sample(11)["is_restricted"] = True
    out = lab.call(action="update_sample", id=11, fields={"location": "B4"})
    assert out["code"] == "refused_input", out
    assert lab.writes() == []


@pytest.mark.parametrize("args", [
    dict(action="delete_sample", id=11),
    dict(action="update_reaction", id=21, fields={"remove_materials": [1]}),
    dict(action="update_sample", id=11, fields={"smiles": "CCO"}),
    dict(action="create_sample", collection=HOME,
         fields={"name": "x", "amount": "250"}),
    dict(action="create_sample", collection=HOME,
         fields={"name": "x", "amount": "1,500 g"}),
    dict(action="create_sample", collection=HOME,
         fields={"name": "x", "smiles": "C1CC"}),
    dict(action="move_to_collection", element="sample", id=11,
         collection=HOME, from_collection="All"),
    dict(action="create_collection", fields={"name": HOME}),
    dict(action="create_collection", fields={"name": " "}),
    dict(action="create_collection", collection="All", fields={"name": "x"}),
])
def test_what_is_not_done_from_here_is_refused_before_filing(lab, args):
    from delfin.lab import eln_write
    out = lab.call(**args)
    assert out["code"] == "refused_input", out
    assert eln_write.pending() == [] and lab.writes() == []


def test_nothing_is_filed_before_the_shape_was_seen(lab, tmp_path,
                                                    monkeypatch):
    from delfin.lab import eln_write
    monkeypatch.setenv("DELFIN_ELN_CAPTURE", str(tmp_path / "none"))
    out = lab.call(action="update_sample", id=11, fields={"location": "B4"})
    assert out["code"] == "refused_shape_unverified", out
    assert eln_write.pending() == [] and lab.writes() == []


def test_a_list_does_not_pass_for_an_empty_reaction(running):
    """A list answers every material list as empty; that is not a reading."""
    lab, rid = running
    found = lab.call("eln_find", element="reactions", collection=HOME)
    row = next(r for r in found["rows"] if r["id"] == rid)
    assert "reactants" not in row and "in_full" in found["note"]
    full = lab.call("eln_find", element="reactions", collection=HOME,
                    in_full=True)
    row = next(r for r in full["rows"] if r["id"] == rid)
    assert len(row["reactants"]) == 1 and len(row["products"]) == 1


def test_the_server_tool_takes_text_arguments(lab, monkeypatch):
    """What a model sends: every argument as a string."""
    from delfin.lab import eln_api, eln_tools
    from delfin.ops_server import server
    monkeypatch.setattr(eln_tools, "_client", lambda transport=None:
                        eln_api.Client(FAKE_URL, eln_tools._credential,
                                       transport=lab.fake.send))
    out = json.loads(server.tool_eln_change(
        action="update_sample", id="11", fields='{"location": "B4"}'))
    assert out["code"] == "needs_approval", out
    assert "location: B4" in out["draft"]["changes"]
    out = json.loads(server.tool_eln_change(action="update_sample", id="11",
                                            fields="location=B4"))
    assert out["code"] == "bad_fields"


def _filed(lab, **args):
    """The sentences a person reads before approving."""
    out = lab.call(**args)
    assert out.get("request_id"), out
    return out["draft"]["changes"] if "draft" in out else out["changes"]


def test_a_person_reads_every_word_that_will_be_written(lab):
    text = "stirred. " * 60 + "THE END"
    rows = [["0", "white"], ["30", "LAST CELL"]]
    said = " || ".join(_filed(
        lab, action="create_research_plan", collection=HOME,
        fields={"name": "plan", "text": text,
                "table": {"columns": ["min", "colour"], "rows": rows}}))
    assert "THE END" in said and "LAST CELL" in said and "colour" in said
    said = " || ".join(_filed(
        lab, action="update_sample", id=11,
        fields={"append_description": text}))
    assert "THE END" in said


def test_a_text_cannot_hide_itself_from_the_person(lab):
    said = " ".join(_filed(
        lab, action="update_sample", id=11,
        fields={"location": "B4\x1b[2K\x1b[1Ashelf \u202e2"}))
    assert "\x1b" not in said and "\u202e" not in said
    assert "<U+001B>" in said and "<U+202E>" in said


@pytest.mark.parametrize("written, grams", [
    ("8,1 mg", 0.0081), ("0,500 g", 0.5), ("8.1 mg", 0.0081)])
def test_a_decimal_comma_is_read_when_it_can_mean_one_thing(written, grams):
    from delfin.lab import eln_work
    assert eln_work.amount(written) == (pytest.approx(grams), "g")
    with pytest.raises(eln_work.WorkError):
        eln_work.amount("1,234 mg")


def _coupling(lab, **second):
    return dict(action="create_reaction", collection=HOME, fields={
        "name": "ester", "materials": {
            "starting_materials": [{"smiles": "OC(=O)c1ccccc1",
                                    "amount": "1 mmol"}], **second}})


def test_two_numbers_for_one_amount_have_to_agree(lab):
    ethanol = {"smiles": "CCO", "equivalent": 5}
    good = _coupling(lab, reactants=[{**ethanol, "amount": "230 mg"}])
    assert _filed(lab, **good)
    bad = _coupling(lab, reactants=[{**ethanol, "amount": "23 mg"}])
    assert "contradict" in lab.call(**bad)["error"]
    # A yield that does not fit the weighed product.
    bad = _coupling(lab, products=[{"smiles": "CCOC(=O)c1ccccc1",
                                    "real_amount": "75 mg",
                                    "equivalent": 0.9}])
    assert "contradict" in lab.call(**bad)["error"]


def test_what_is_odd_or_missing_is_said_before_the_approval(lab):
    said = " | ".join(_filed(lab, **_coupling(
        lab, reactants=[{"smiles": "CCO"}],
        products=[{"smiles": "CCOC(=O)c1ccccc1", "real_amount": "300 mg"}])))
    assert "no amount given" in said and "ABOVE 100 %" in said


@pytest.mark.parametrize("answer, granted", [
    ("yes", True), ("ja", True), ("", False), ("no", False), (None, False)])
def test_the_person_reads_the_changes_before_the_grant(
        lab, monkeypatch, capsys, answer, granted):
    """``None``: nobody is there to answer."""
    from delfin.lab import eln_cli, store
    rid = lab.call(action="update_sample", id=11,
                   fields={"location": "shelf B4"})["request_id"]

    def status():
        return store.snapshot()["eln_writes"][rid]["status"]

    def typed(*_):
        seen = capsys.readouterr().out
        assert "shelf B4" in seen and FAKE_URL in seen
        assert status() == "pending"
        if answer is None:
            raise EOFError
        return answer

    monkeypatch.setattr("builtins.input", typed)
    assert eln_cli.main(["approve", rid]) == (0 if granted else 1)
    assert status() == ("granted" if granted else "pending")
