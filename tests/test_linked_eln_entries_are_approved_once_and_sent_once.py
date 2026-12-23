"""Several related entries: one approval, every part sent once, in order."""
import copy

import pytest

pytest.importorskip("rdkit")

from _eln_entries_fake import Lab, lab_environment, lab_home       # noqa: E402

HOME = "Synthesis 2026"
ACID, ALCOHOL = "OC(=O)c1ccccc1", "CCO"


@pytest.fixture(scope="module")
def _shared(tmp_path_factory):
    return lab_home(tmp_path_factory.mktemp("eln"))


@pytest.fixture
def lab(_shared, tmp_path, monkeypatch):
    lab_environment(_shared, monkeypatch)
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "ledger"))
    return Lab()


def entries(**changes) -> dict:
    acid = {"name": "acid A", "smiles": ACID, "amount": "500 mg"}
    acid.update(changes.pop("acid", {}))
    rxn = {"name": "ester A", "materials": {
        "starting_materials": [{"sample_id": "@acid", "amount": "122.12 mg"},
                               {"sample_id": "@alcohol", "equivalent": 5}],
        "products": [{"smiles": "CCOC(=O)c1ccccc1", "name": "ester"}]}}
    rxn.update(changes.pop("rxn", {}))
    assert not changes
    return {"action": "create_entries", "collection": HOME, "fields": {
        "entries": [
            {"ref": "acid", "action": "create_sample", "fields": acid},
            {"ref": "alcohol", "action": "create_sample", "fields": {
                "name": "alcohol A", "smiles": ALCOHOL, "amount": "10 mL",
                "density": 0.789}},
            {"ref": "rxn", "action": "create_reaction", "fields": rxn},
            {"ref": "paper", "action": "add_literature", "id": "@rxn",
             "fields": {"doi": "10.9999/x", "kind": "referTo"}},
            {"ref": "plan", "action": "create_research_plan", "fields": {
                "name": "plan A", "text": "see @rxn",
                "link_samples": ["@acid"], "link_reactions": ["@rxn"]}}]}}


ALL = [("POST", "/api/v1/samples")] * 2 + [
    ("POST", "/api/v1/reactions"), ("POST", "/api/v1/literatures"),
    ("POST", "/api/v1/research_plans")]


def send(lab, args):
    """File, approve and send, whatever comes of it."""
    return lab.call(**args, approval=lab.approve(lab.file(**args)))


def named(lab, name):
    return [r for rows in (lab.fake.samples, lab.fake.reactions,
                           lab.fake.research_plans)
            for r in rows if r["name"] == name]


def test_one_approval_writes_all_of_them_linked_to_each_other(lab):
    sent, lines = lab.do(**entries())
    assert lab.writes() == ALL
    ids = {e["ref"]: e["id"] for e in sent["entries"]}
    reaction = lab.row("reaction", ids["rxn"])
    used = reaction["starting_materials"]
    assert [m["name"] for m in used] == ["acid A", "alcohol A"]
    assert used[0]["id"] != ids["acid"], "a portion, not the bottle itself"
    assert lab.row("sample", ids["acid"])["target_amount_value"] == 0.5
    plan = lab.row("plan", ids["plan"])
    assert [b["value"] for b in plan["body"][1:]] == [
        {"sample_id": ids["acid"]}, {"reaction_id": ids["rxn"]}]
    assert "see @rxn" in str(plan["body"][0]), "a text is left as written"
    assert lab.fake.literals[0]["on"] == ("reaction", ids["rxn"])


def test_the_person_sees_every_entry_and_no_stand_in_number(lab):
    lines = lab.file(**entries())["draft"]["changes"]
    said = "\n".join(lines)
    for text in ("5 linked entries", "acid A", "C7H6O2", "500 mg",
                 "alcohol A", "122.12 mg", "5 equiv", "10.9999/x", "plan A",
                 "see @rxn", "(new, entry 'acid')", "(new, entry 'rxn')"):
        assert text in said, text
    assert "10000000000" not in said
    # 5 equivalents of ethanol, calculated from the planned bottle.
    assert "230.3 mg (calculated)" in said, said


def test_no_stand_in_number_ever_reaches_the_server(lab):
    lab.do(**entries())
    for call in lab.fake.calls:
        assert "10000000000" not in str(call["body"]) + call["path"]


def test_an_approval_covers_only_what_was_shown(lab):
    args = entries()
    approval = lab.approve(lab.file(**args))
    out = lab.call(**entries(acid={"amount": "50 mg"}), approval=approval)
    assert out["code"] == "refused_approval" and lab.writes() == []


def test_a_used_approval_sends_nothing_again(lab):
    args = entries()
    approval = lab.approve(lab.file(**args))
    assert lab.call(**args, approval=approval)["ok"]
    again = lab.call(**args, approval=approval)
    assert again["code"] == "already_sent", again
    assert lab.writes() == ALL


# -- a part fails -----------------------------------------------------------

def test_a_refused_part_ends_the_run_and_only_the_rest_is_filed_again(lab):
    lab.fake.faults = [("refuse", "POST", "/api/v1/reactions")]
    out = send(lab, entries())
    assert out["code"] == "partly_sent"
    assert "Name is not allowed" in out["error"]
    for text in ("'acid A' (id ", "Not sent: '10.9999/x', 'plan A'"):
        assert text in out["error"], out["error"]
    assert lab.writes() == ALL[:3]

    # The refused part is corrected; the bottles are linked, not made anew.
    args = entries(rxn={"name": "ester B"})
    filed = lab.file(**args)
    said = "\n".join(filed["draft"]["changes"])
    assert "3 linked entries" in said
    assert "'acid A' is in the notebook already as id" in said
    done = lab.call(**args, approval=lab.approve(filed))
    assert done["ok"] and done["not_confirmed"] == []
    assert lab.writes()[3:] == ALL[2:]
    assert [e["sent_now"] for e in done["entries"]] == [
        False, False, True, True, True]
    assert len(named(lab, "acid A")) == 2, "the bottle and its portion"


@pytest.mark.parametrize("at, part", [
    ("/api/v1/samples", "acid A"), ("/api/v1/reactions", "ester A"),
    ("/api/v1/research_plans", "plan A")])
def test_a_part_that_arrived_without_an_answer_is_not_sent_again(lab, at,
                                                                 part):
    lab.fake.faults = [("lost_after", "POST", at)]
    out = send(lab, entries())
    assert "may or may not be in the notebook" in out["error"], out
    made = [r["id"] for r in named(lab, part)]
    args = entries()
    if part == "plan A":
        # It was the last one: there is nothing left to approve.
        done = lab.call(**args)
        assert done["ok"] and done["nothing_to_send"]
    else:
        filed = lab.file(**args)
        assert any(f"as id {made[0]}; not sent again" in line
                   for line in filed["draft"]["changes"])
        done = lab.call(**args, approval=lab.approve(filed))
        assert done["ok"], done
    assert lab.writes().count(("POST", at)) == ALL.count(("POST", at))
    assert made[0] in [e["id"] for e in done["entries"]]


def test_a_part_that_never_arrived_is_sent_again_after_a_look(lab):
    lab.fake.faults = [("lost_before", "POST", "/api/v1/reactions")]
    send(lab, entries())
    filed = lab.file(**entries())
    assert any("was looked for just now and is not in the notebook" in line
               for line in filed["draft"]["changes"])
    assert lab.call(**entries(), approval=lab.approve(filed))["ok"]
    assert len(named(lab, "ester A")) == 1


def test_an_element_of_that_name_from_before_is_not_taken_for_the_part(lab):
    lab.do(action="create_sample", collection=HOME,
           fields={"name": "acid A"})
    old = named(lab, "acid A")[0]["id"]
    lab.fake.faults = [("lost_before", "POST", "/api/v1/samples")]
    send(lab, entries())
    done = send(lab, entries())
    assert done["ok"] and done["entries"][0]["id"] != old


def test_two_candidates_for_a_lost_part_are_the_persons_question(lab):
    lab.fake.faults = [("lost_after", "POST", "/api/v1/samples")]
    send(lab, entries())
    lab.fake.samples.append({**copy.deepcopy(named(lab, "acid A")[0]),
                             "id": 9001})
    out = lab.call(**entries())
    assert out["code"] == "refused_input" and "9001" in out["error"]


def test_renaming_a_lost_part_does_not_hide_that_it_arrived(lab):
    lab.fake.faults = [("lost_after", "POST", "/api/v1/samples")]
    send(lab, entries())
    made = named(lab, "acid A")[0]["id"]
    filed = lab.call(**entries(acid={"name": "acid B"}),
                     allow_duplicate=True)
    said = "\n".join(filed["draft"]["changes"])
    assert "NOTE: 'acid A'" in said and f"as id {made}" in said


def test_a_written_part_is_not_changed_by_repeating_the_call(lab):
    lab.fake.faults = [("refuse", "POST", "/api/v1/reactions")]
    send(lab, entries())
    out = lab.call(**entries(acid={"amount": "600 mg"}))
    assert out["code"] == "refused_input"
    assert "change it afterwards with an update" in out["error"]


def test_a_run_that_is_still_going_is_left_alone(lab):
    from delfin.lab import store
    lab.fake.faults = [("refuse", "POST", "/api/v1/reactions")]
    send(lab, entries())
    with store.state() as doc:
        rec = next(iter(doc["eln_batches"].values()))
        rec["status"] = "running"
    assert lab.call(**entries())["code"] == "in_progress"
    with store.state() as doc:
        next(iter(doc["eln_batches"].values()))["touched"] -= 1000
    lab.file(**entries())


# -- the same entries a second time -----------------------------------------

def test_a_repeat_is_refused_and_starting_over_says_so(lab):
    lab.do(**entries())
    out = lab.call(**entries())
    assert out["code"] == "already_sent" and "'acid A' (id" in out["error"]
    args = entries()
    args["fields"]["start_over"] = True
    args["allow_duplicate"] = True
    filed = lab.file(**args)
    assert "SENT BEFORE" in filed["draft"]["changes"][1]

    # A failure in the second round is continued, not begun a third time.
    lab.fake.faults = [("refuse", "POST", "/api/v1/reactions")]
    lab.call(**args, approval=lab.approve(filed))
    done = send(lab, args)
    assert done["ok"], done
    assert lab.writes().count(("POST", "/api/v1/samples")) == 4


def test_a_structure_that_is_there_is_asked_about_first(lab):
    lab.do(action="create_sample", collection=HOME,
           fields={"name": "old bottle", "smiles": ACID})
    out = lab.call(**entries())
    assert out["code"] == "duplicate_found"
    assert out["duplicates"][0]["name"] == "old bottle"
    lab.file(**entries(), allow_duplicate=True)


# -- what is refused --------------------------------------------------------

@pytest.mark.parametrize("change, why", [
    (lambda e: e.reverse(), "names no entry before this one"),
    (lambda e: e[4]["fields"].update(link_samples=["@rxn"]),
     "is a reaction, not a sample"),
    (lambda e: e[1].update(ref="acid"), "two entries are called"),
    (lambda e: e[1]["fields"].update(name="acid A"), "named 'acid A'"),
    (lambda e: e[0].update(action="update_sample"), "is not one of"),
    (lambda e: e[0].update(action="delete_sample"), "is not one of"),
    (lambda e: e[4]["fields"].update(link_samples=[10 ** 15 + 1]),
     "is not an id of this notebook"),
    (lambda e: e[2]["fields"].update(duration="über Nacht"),
     "names no number of hours"),
    (lambda e: e[0]["fields"].update(amount="1,234 g"), "decimal point"),
])
def test_an_unclear_set_files_nothing(lab, change, why):
    from delfin.lab import eln_write
    args = entries()
    change(args["fields"]["entries"])
    out = lab.call(**args)
    assert out["code"] == "refused_input" and why in out["error"], out
    assert eln_write.pending() == [] and lab.writes() == []


def test_a_shape_nobody_captured_is_not_sent(lab, tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_ELN_CAPTURE", str(tmp_path / "none"))
    out = lab.call(**entries())
    assert out["code"] == "refused_shape_unverified" and lab.writes() == []


# -- numbers ----------------------------------------------------------------

def reaction(*materials, **fields) -> dict:
    return {"action": "create_entries", "collection": HOME, "fields": {
        "entries": [{"action": "create_reaction", "fields": {
            "name": "r", **fields, "materials": {
                "starting_materials": list(materials)}}}]}}


@pytest.mark.parametrize("first, second, right", [
    ({"amount": ["122 mg", "1,0 mmol"]}, {}, True),
    ({"amount": ["122 mg", "1,5 mmol"]}, {}, False),
    ({"amount": "122 mg"}, {"amount": "46 mg", "equivalent": 1}, True),
    ({"amount": "122 mg"}, {"amount": "46 mg", "equivalent": 5}, False),
    ({"amount": "122 mg"}, {"amount": ["0,29 ml", "5 mmol"],
                            "density": "0,789"}, True),
    ({"amount": "122 mg"}, {"amount": ["2,9 ml", "5 mmol"],
                            "density": "0,789"}, False),
])
def test_statements_that_contradict_each_other_are_not_entered(
        lab, first, second, right):
    out = lab.call(**reaction({"smiles": ACID, **first},
                              {"smiles": ALCOHOL, **second}))
    assert out["code"] == ("needs_approval" if right
                           else "contradictory_amounts"), out


def test_what_nobody_gave_is_listed_as_empty(lab):
    said = "\n".join(lab.file(**reaction(
        {"smiles": ACID, "amount": "122 mg"},
        {"smiles": ALCOHOL, "name": "ethanol"}))["draft"]["changes"])
    assert "no amount for 'ethanol'; it stays empty" in said


def test_a_yield_above_100_percent_is_pointed_out(lab):
    args = reaction({"smiles": ACID, "amount": "122 mg"})
    args["fields"]["entries"][0]["fields"]["materials"]["products"] = [
        {"smiles": "CCOC(=O)c1ccccc1", "name": "ester",
         "real_amount": "300 mg"}]
    assert "above 100 % yield" in "\n".join(
        lab.file(**args)["draft"]["changes"])


@pytest.mark.parametrize("given, read", [
    ("8,1 ml", "8.1 ml"), ("0,125 g", "0.125 g"), ("1,234 g", "1,234 g"),
    ("1.234,5 g", "1.234,5 g"), ("12,5", "12.5"), (3, 3)])
def test_a_decimal_comma_is_read_only_where_it_can_be_nothing_else(given,
                                                                   read):
    from delfin.lab import eln_entries
    assert eln_entries._point(given) == read
