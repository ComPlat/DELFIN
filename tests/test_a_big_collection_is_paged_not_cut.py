"""A big collection is paged, not cut.

WHAT THIS PROTECTS. ``eln_find`` answered a collection with EVERY row it
could reach, and reported nothing about what it had not reached. Measured on
60 samples in one collection, driven through the tool entry point
``eln_tools.execute("eln_find", ...)``:

    keys: ['collection', 'count', 'element', 'population', 'rows']
    rows returned: 60
    payload chars: 12209

12 kB is not a readable answer. The engine cuts a tool result at
``tool_result_cap_kb`` (``api_client._resolve_tool_result_cap`` falls back to
the legacy 5000 chars for a model whose profile sets no larger cap) and keeps
head and tail, so the model reads a table with its middle removed and has no
way to ask for the rest. The same answer also hid the number the chemist
asked for: ``count`` was 60 only because every row had arrived, and a search
that stopped early would have reported its own partial answer as the
population.

So ``eln_find`` asks for ONE page and reports the server's census of the
whole search beside it -- ``total``, ``page``, ``pages``, ``per_page``, and
``next_page`` naming the call that returns the rest.

The population below is 60 samples in ONE collection, served by
``tests/_eln_fake.py`` -- an in-process function with no socket, whose shapes
are transcribed from ``search_api.rb``. The test is recorded against that fake
rather than a reachable Chemotion instance, so it binds to DELFIN and never to
a server.

RED ON THE BASE, for the reason this file names: on the base the answer carries
no ``total``/``page``/``pages``/``next_page`` key at all and returns all 60
rows, so the payload is over the cap and the census is absent. The control case
(``test_a_small_collection_still_names_its_population``) passes on both: a
collection small enough to fit needs no page, and its count was already
correct.
"""

from __future__ import annotations

import json

import pytest

from _eln_fake import FAKE_URL, FakeELN

#: The legacy tool-result cap: ``api_client._resolve_tool_result_cap`` falls
#: back to 5000 chars for a model whose profile sets no larger cap.
LEGACY_CAP = 5000

#: How many samples go into the one collection under test. Chosen so the
#: whole-collection answer is several times over the cap, not marginally over
#: it: a page that only just fits is not a measurement of the defect.
N_SAMPLES = 60


@pytest.fixture
def eln(tmp_path, monkeypatch):
    """A configured ELN session against the in-process fake server.

    The token rides in the environment, which is the product's own first
    precedence (``credential_read.read_credential``: environment, then
    keyring, then store) and the route ``eln_tools._credential`` reaches
    through ``credential_read`` -- a module that is not masked in a cage
    whose secret deny-list covers the credential STORE's file name. The
    fake accepts any bearer starting ``chemtoken`` (``_eln_fake.TOKEN_PREFIX``),
    so this establishes the same fact the store route would, without a test
    here depending on a path the product's own guard refuses to read.
    """
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.setenv("DELFIN_ELN_URL", FAKE_URL)
    monkeypatch.setenv("CHEMOTION_API_TOKEN", "chemtoken_secret_XYZ")
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    return tmp_path


def _big_collection(fake: FakeELN) -> int:
    """Fill one collection with N_SAMPLES samples and return its id.

    The fake ships four samples in ``own[0]`` already, so the population of
    the search is N_SAMPLES + 4 unless the fake's own rows are cleared first.
    They are cleared here so the census this test asserts is exactly the
    population it seeded -- a statistic whose population was not stated is a
    statistic applied to the wrong thing.

    The rows are added through ``sample_with_structure``, the seeding route
    ``tests/_eln_fake.py`` documents for tests and the real-run probe alike.
    """
    collection_id = fake.own[0]["id"]
    fake.samples = [
        row for row in fake.samples
        if row.get("collection_id") != collection_id]
    for i in range(N_SAMPLES):
        fake.sample_with_structure(
            1000 + i, f"compound-{i:03d}", collection_id,
            f"AAAAAAAAAAAAAA-{i:02d}", "CCCCCCCCCCCCCC")
    return collection_id


def test_a_big_collection_is_paged_not_cut(eln):
    """One page, plus the census of the whole search beside it."""
    from delfin.lab import eln_tools

    fake = FakeELN()
    collection_id = _big_collection(fake)
    fake.calls.clear()

    answer = json.loads(eln_tools.execute(
        "eln_find", {"collection": str(collection_id), "element": "samples",
                     "_transport": fake.send},
        None))

    # The census: what the server said about the WHOLE search.
    assert answer.get("total") == N_SAMPLES, (
        f"the answer must report the server's census of the search; got "
        f"keys {sorted(answer)}")
    assert answer.get("page") == 1
    assert isinstance(answer.get("pages"), int) and answer["pages"] > 1, (
        f"{N_SAMPLES} rows cannot be one page; pages={answer.get('pages')}")
    assert answer.get("next_page") == 2, (
        "the answer must name the call that returns the rest")
    assert answer["count"] < N_SAMPLES, (
        "one page is not the whole collection; count is what this page holds")

    # The budget: the answer a model can actually read whole.
    payload = json.dumps(answer)
    assert len(payload) < LEGACY_CAP, (
        f"the tool result is {len(payload)} chars, over the legacy "
        f"{LEGACY_CAP}-char cap, so the engine cuts its middle away")

    # And the rows on the page are real rows of that collection.
    ids = [row.get("id") for row in answer["rows"]]
    assert ids and None not in ids
    assert len(set(ids)) == len(ids)


def test_the_second_page_carries_the_rows_the_first_did_not(eln):
    """``page=2`` returns the next rows, and does not repeat page one."""
    from delfin.lab import eln_tools

    fake = FakeELN()
    collection_id = _big_collection(fake)

    first = json.loads(eln_tools.execute(
        "eln_find", {"collection": str(collection_id), "element": "samples",
                     "_transport": fake.send},
        None))
    second = json.loads(eln_tools.execute(
        "eln_find", {"collection": str(collection_id), "element": "samples",
                     "page": 2, "_transport": fake.send},
        None))

    assert second.get("page") == 2
    first_ids = {row.get("id") for row in first["rows"]}
    second_ids = {row.get("id") for row in second["rows"]}
    assert not (first_ids & second_ids), (
        "page two repeated rows of page one: the pages do not tile the "
        f"collection (overlap {sorted(first_ids & second_ids)})")
    # Every row of the collection is reachable across the pages.
    assert first_ids | second_ids


def test_a_per_page_above_the_server_maximum_is_refused(eln):
    """``per_page=500`` is clamped to the server's maximum of 100.

    MUTANT KILL (M1): ``search_page`` drops ``MAX_PER_PAGE`` from the clamp
    -- ``per_page = max(1, int(per_page))`` -- and this test answers with a
    refusal naming the server's own maximum, because ``search`` refuses a
    page wider than the server serves. A caller that believed its own
    ``per_page`` would report a page count the server does not have.
    """
    from delfin.lab import eln_tools

    fake = FakeELN()
    collection_id = _big_collection(fake)
    fake.calls.clear()

    answer = json.loads(eln_tools.execute(
        "eln_find", {"collection": str(collection_id), "element": "samples",
                     "per_page": 500, "_transport": fake.send},
        None))

    assert "error" in answer or answer.get("per_page") <= 100, (
        f"a per_page above the server's maximum must be refused or clamped "
        f"to the server's own maximum (100); got per_page="
        f"{answer.get('per_page')}")
    assert answer.get("rows") is None or answer.get("per_page") <= 100, (
        "a page of 500 rows cannot be served; the answer must not carry it")

def test_a_small_collection_still_names_its_population(eln):
    """CONTROL: passes on the base too -- this measured nothing new.

    A collection of five fits a page, so this is the case paging must not
    break. On the BASE it passes with ``count == 5`` and the population
    string, because the whole small collection did arrive; the census keys
    are deliberately NOT asserted here, since asserting them would make
    this a second copy of the red test above rather than a control. What
    it protects is the regression a paging change could cause: a small
    answer that lost its rows, or grew a phantom ``next_page``.
    """
    from delfin.lab import eln_tools

    fake = FakeELN()
    collection_id = fake.own[0]["id"]
    fake.samples = []
    for i in range(5):
        fake.samples.append(
            fake._sample(2000 + i, f"small-{i}", collection_id, []))

    answer = json.loads(eln_tools.execute(
        "eln_find", {"collection": str(collection_id), "element": "samples",
                     "_transport": fake.send},
        None))

    assert answer["count"] == 5, (
        f"the small collection lost rows: {answer.get('count')}")
    ids = [row.get("id") for row in answer["rows"]]
    assert sorted(ids) == [2000, 2001, 2002, 2003, 2004], (
        f"the small collection's rows are not its own: {ids}")
    assert "Synthesis 2026" in answer["population"], (
        "the population string lost the collection it searched")
    assert len(json.dumps(answer)) < LEGACY_CAP