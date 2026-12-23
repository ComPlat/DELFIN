"""Searching the notebook: the question reaches the server as its source wants
it, and the answer is short and says what it leaves out."""
import json

import pytest

from _eln_read_fake import eln_fixture  # noqa: F401  (the fixture "eln")

pytest.importorskip("rdkit")

from delfin.lab import eln_api, eln_routes, eln_search  # noqa: E402


def ask(eln, **args):
    return eln_search.run(eln[0], args)


@pytest.fixture
def book(eln):
    fake = eln[1]
    fake.molecule(31, "phenol", "Oc1ccccc1")
    fake.molecule(32, "anisole", "COc1ccccc1")
    fake.molecule(33, "hexane", "CCCCCC")
    fake.molecule(34, "phenol elsewhere", "Oc1ccccc1", collection=4)
    fake.reactions[0]["products"] = [{"id": 32, "name": "anisole"}]
    return eln


def test_a_substructure_finds_the_samples_that_contain_it(book):
    out = ask(book, mode="substructure", smiles="Oc1ccccc1",
              collection="Synthesis 2026")
    assert [r["name"] for r in out["rows"]] == ["phenol", "anisole"]
    assert out["total"] == 2 and "more" not in out
    assert out["also_found"] == {"reactions": 1}
    sent = book[1].calls[-1]["body"]
    assert sent["selection"]["search_type"] == "sub"
    assert "V2000" in sent["selection"]["molfile"]


def test_a_structure_search_for_reactions_gives_reactions(book):
    out = ask(book, mode="substructure", smiles="COc1ccccc1",
              element="reactions")
    assert [r["id"] for r in out["rows"]] == [21]
    assert "contain a sample" in out["meaning"]


def test_a_similarity_search_says_that_it_is_not_ranked(book):
    out = ask(book, mode="similar", smiles="Oc1ccccc1", threshold=0.99,
              collection="Synthesis 2026")
    assert [r["name"] for r in out["rows"]] == ["phenol"]
    assert out["query"]["threshold"] == 0.99
    assert "no similarity value" in out["order"]


@pytest.mark.parametrize("threshold", [0, 0.05, 1.5, "x", float("nan")])
def test_a_threshold_the_server_would_divide_by_is_refused(book, threshold):
    before = len(book[1].calls)
    out = ask(book, mode="similar", smiles="CCO", threshold=threshold)
    assert out["code"] == "refused_input"
    assert not [c for c in book[1].calls[before:] if "search" in c["path"]]


def test_exact_compares_each_candidate_itself(book):
    fake = book[1]
    # The server's word search also returns the other isomer.
    fake.molecule(41, "R-carvone", "CC1=CC[C@H](CC1=O)C(C)=C")
    fake.molecule(42, "S-carvone", "CC1=CC[C@@H](CC1=O)C(C)=C")
    fake.molecule(43, "hidden", "CC1=CC[C@@H](CC1=O)C(C)=C")
    fake.hide_molecule(43)
    out = ask(book, mode="exact", smiles="C=C(C)[C@@H]1CC=C(C)C(=O)C1")
    assert len(out["rows"]) == 1 and out["candidates"] == 3
    assert out["rows"][0]["name"] in ("R-carvone", "S-carvone")
    assert out["not_comparable"] == 1


def test_a_smiles_that_is_none_is_not_searched(book):
    before = len(book[1].calls)
    for mode in ("exact", "substructure", "similar"):
        assert ask(book, mode=mode, smiles="C1CC")["code"] == "refused_input"
        assert ask(book, mode=mode)["code"] == "refused_input"
    assert len(book[1].calls) == before


def test_text_is_searched_in_the_field_asked_for(book):
    out = ask(book, mode="text", text="phenol", field="name")
    assert {r["id"] for r in out["rows"]} == {31, 34}
    assert book[1].calls[-1]["body"]["selection"]["search_by_method"] \
        == "sample_name"
    assert "loose" in ask(book, mode="text", text="phenol")["match"]
    assert ask(book, mode="text", text="x", element="research_plans")[
        "code"] == "refused_input"


def test_every_offered_method_is_one_the_server_knows():
    """``search_elements`` calls ``start_with?`` on any other name and
    answers nothing, which would read as "not in the notebook"."""
    known = set("""substring sample_name sample_short_label
        sample_external_label sum_formula iupac_name molecule_name inchikey
        inchistring cano_smiles cas reaction_name reaction_short_label
        reaction_status reaction_rinchi_string wellplate_name screen_name
        cell_line_sample_name cell_line_material_name device_description_name
        device_description_short_label device_description_serial_number
        sbmm_sample_name sbmm_sample_short_label""".split())
    used = {m for f in eln_search.TEXT_FIELDS.values() for m in f.values()}
    assert used == known


def test_pages_and_counts_are_stated(book):
    fake = book[1]
    for n in range(60):
        fake.molecule(100 + n, f"batch {n}", "CCO")
    out = ask(book, mode="text", text="batch", field="name", per_page=500)
    assert out["count"] == eln_search.MAX_ROWS and out["total"] == 60
    assert "page=2" in out["more"]
    out = ask(book, mode="text", text="batch", field="name", per_page=50,
              page=2)
    assert out["count"] == 10 and "more" not in out
    assert "xxxx" not in json.dumps(out), "a molfile reached the answer"
    out = ask(book, mode="text", text="batch", field="name", per_page=50,
              page=9)
    assert out["count"] == 0 and "only 2 pages" in out["more"]


def test_a_filter_is_sent_as_the_web_page_sends_it(book):
    out = ask(book, mode="filter", element="reactions", combine="or", filters=[
        {"field": "name", "value": "oxidation"},
        {"field": "temperature", "is": "at_least", "value": 80},
        {"field": "duration", "is": "at_most", "value": "2",
         "unit": "Hour(s)"}])
    assert [r["id"] for r in out["rows"]] == [21]
    params = book[1].calls[-1]["body"]["selection"]["advanced_params"]
    assert [p["link"] for p in params] == ["", "OR", "OR"]
    assert [p["match"] for p in params] == ["ILIKE", ">=", "<="]
    assert params[1]["value"] == "80.0" and params[1]["unit"] == "°C"
    assert out["query"].startswith("name contains oxidation or temperature")


def test_every_filter_field_is_one_the_server_allows(book):
    """The fake holds the server's own column list and its operator rules."""
    for element, fields in eln_search.FILTER_FIELDS.items():
        for name, (kind, _column, _unit) in fields.items():
            for how in eln_search._MATCH[kind]:
                value = [60, 70] if kind == "range" \
                    else 3 if kind == "number" else "word"
                out = ask(book, mode="filter", element=element, filters=[
                    {"field": name, "is": how, "value": value}])
                assert "error" not in out, (element, name, how, out)


def test_a_range_keeps_its_minus_signs(book):
    ask(book, mode="filter", filters=[
        {"field": "melting_point", "value": [-20, -5.5]}])
    sent = book[1].calls[-1]["body"]["selection"]["advanced_params"][0]
    # The server: value.split.split('-').flatten, then first and last.
    assert sent["value"].split() == ["-20.0", "-", "-5.5"]


@pytest.mark.parametrize("bad", [
    {"field": "name); DROP TABLE samples", "value": "x"},
    {"field": "name", "is": "@>", "value": "x"},
    {"field": "name", "is": "at_least", "value": "x"},
    {"field": "purity", "value": "high"},
    {"field": "amount", "value": 1, "unit": "kg"},
    {"field": "name", "value": "x", "table": "users"},
    {"field": "name", "value": ""},
    {"field": "name", "value": "x" * 201},
    {"field": "melting_point", "value": [80, 60]},
])
def test_a_filter_outside_the_list_never_leaves(book, bad):
    before = len(book[1].calls)
    assert ask(book, mode="filter", filters=[bad])["code"] == "refused_input"
    assert len(book[1].calls) == before


def test_a_refused_filter_is_not_read_as_nothing_found(book):
    """The server answers it with HTTP 201 and an empty block."""
    book[1].search_error = "Your search for name is not allowed"
    with pytest.raises(eln_api.ClientError, match="not allowed"):
        ask(book, mode="filter", filters=[{"field": "name", "value": "x"}])


def test_dates_filter_a_search_and_a_list(book):
    ask(book, mode="text", text="phenol", created_from="2026-12-01",
        created_to="2026-12-20", product_only=True)
    sent = book[1].calls[-1]["body"]["selection"]["list_filter_params"]
    assert sent["filter_created_at"] is True and sent["product_only"] is True
    assert sent["to_date"] - sent["from_date"] == 19 * 86400
    out = ask(book, mode="list", element="reactions",
              changed_from="2026-12-01", collection="Synthesis 2026",
              per_page=1)
    query = book[1].calls[-1]["query"]
    assert query["filter_created_at"] == "false"
    assert query["sort_column"] == "updated_at"
    assert out["total"] == 2 and "page=2" in out["more"]
    for bad in ({"created_from": "yesterday"},
                {"created_from": "2026-12-01", "changed_to": "2026-12-02"},
                {"created_from": "2026-12-05", "created_to": "2026-12-02"}):
        assert ask(book, mode="list", **bad)["code"] == "refused_input"


def test_comments_and_references_are_read_and_cut(book):
    fake = book[1]
    fake.comments = [{"id": 1, "commentable_id": 11,
                      "commentable_type": "Sample", "section": "sample_header",
                      "status": "Pending", "submitter": "A B",
                      "content": "long " * 500, "created_at": "x"}]
    out = ask(book, mode="comments", element="samples", id=11)
    assert out["count"] == 1 and "[cut, 2499 characters]" \
        in out["rows"][0]["text"]
    fake.literature = [
        {"id": 9, "title": "A paper", "doi": "10.1/x", "litype": "citedOwn"},
        {"id": 8, "title": None, "refs": {"bibtex": "@article{x}"}}]
    out = ask(book, mode="literature", element="research_plans", id=4)
    assert out["rows"][0]["doi"] == "10.1/x"
    assert out["rows"][1]["citation"] == "@article{x}"
    out = ask(book, mode="literature", collection="Analysis")
    assert out["rows"][0]["cited_in"] == "samples"


def test_a_question_that_makes_no_sense_is_refused(book):
    before = len(book[1].calls)
    for args in ({"mode": "delete"}, {"mode": "text", "text": ""},
                 {"mode": "text", "text": "x", "page": 0},
                 {"mode": "text", "text": "x", "page": True},
                 {"mode": "comments", "id": "11; x"},
                 {"mode": "list", "element": "users"},
                 {"mode": "text", "text": "x", "url": "http://other"}):
        assert ask(book, **args)["code"] == "refused_input", args
    assert len(book[1].calls) == before


def test_the_rows_only_read_and_nothing_is_sent_without_them(monkeypatch):
    from _eln_read_fake import ReadELN
    assert not [r for r in eln_search.ROUTES if r.writes or r.verb != "GET"]
    known = tuple(r for r in eln_routes.ELN_ROUTES if (r.verb, r.path)
                  not in {(n.verb, n.path) for n in eln_search.ROUTES})
    monkeypatch.setattr(eln_routes, "ELN_ROUTES", known)
    fake = ReadELN()
    client = eln_api.Client("http://127.0.0.1:8080", lambda n: fake.token,
                            transport=fake.send)
    with pytest.raises(eln_api.ClientError, match="refused before sending"):
        eln_search.run(client, {"mode": "comments", "id": 11})
    assert fake.calls == []
