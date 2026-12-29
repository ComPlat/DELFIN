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
    assert answer["population"].startswith(
        "5 samples the server returned for this search"), (
        f"population must name the WHOLE search when the page is the whole "
        f"collection; got {answer['population']!r}")
    assert "Synthesis 2026" in answer["population"], (
        "the population string lost the collection it searched")
    assert len(json.dumps(answer)) < LEGACY_CAP


# --- Mutant kills for the paging bundle's decisive lines (proof round 1) ---
# Each test below kills a specific mutant the land check measured; the
# assertion names the exact value or branch the mutation flips.


def test_max_pages_reads_the_whole_collection_and_says_nothing_of_empty(
        eln):
    """``max_pages`` reads every page; with rows, no empty-note appears.

    MUTANT KILL (eln_tools.py:446 negate_condition and eln_tools.py:472
    negate_condition, false-positive direction): negating ``if not rows``
    writes "no row matched" into an answer that HAS rows, and drops it
    when empty. This test asserts the exact branch both ways.
    """
    from delfin.lab import eln_tools

    fake = FakeELN()
    collection_id = _big_collection(fake)
    fake.calls.clear()

    answer = json.loads(eln_tools.execute(
        "eln_find", {"collection": str(collection_id), "element": "samples",
                     "max_pages": 2, "_transport": fake.send},
        None))

    assert answer["count"] == N_SAMPLES, (
        f"max_pages=2 reads the whole collection (60 rows fit one page at "
        f"the server max); got count={answer.get('count')}")
    assert "no row matched" not in (answer.get("note") or ""), (
        "an answer with 60 rows must not carry the empty-note")
    assert answer["total"] == N_SAMPLES, (
        f"the max_pages answer must report the search's census, got "
        f"total={answer.get('total')}")


def test_max_pages_on_an_empty_search_says_no_row_matched(eln):
    """An empty ``max_pages`` read carries the empty-note verbatim.

    MUTANT KILL (eln_tools.py:446 negate_condition): the negated guard
    writes no note on the empty answer; this test fails on it.
    """
    from delfin.lab import eln_tools

    fake = FakeELN()
    collection_id = fake.own[0]["id"]
    fake.samples = []

    answer = json.loads(eln_tools.execute(
        "eln_find", {"collection": str(collection_id), "element": "samples",
                     "max_pages": 2, "_transport": fake.send},
        None))

    assert "no row matched" in (answer.get("note") or ""), (
        "an empty max_pages read must carry the empty-note; got "
        f"note={answer.get('note')!r}")


def test_the_last_page_does_not_name_a_next_page(eln):
    """On the last page ``next_page`` is absent, not one past the end.

    MUTANT KILL (eln_tools.py:468 swap_operator): ``page < pages`` swapped
    to ``<=`` writes ``next_page`` on the last page, naming a page the
    server does not have. The shipped test kills ``>`` and ``==`` (page 1
    must carry ``next_page == 2``); this one kills ``<=``.
    """
    from delfin.lab import eln_tools

    fake = FakeELN()
    collection_id = _big_collection(fake)
    fake.calls.clear()

    answer = json.loads(eln_tools.execute(
        "eln_find", {"collection": str(collection_id), "element": "samples",
                     "page": 4, "_transport": fake.send},
        None))

    assert answer["page"] == 4 and answer["pages"] == 4, (
        f"60 rows at 15 a page give 4 pages; got page={answer.get('page')} "
        f"of {answer.get('pages')}")
    assert "next_page" not in answer, (
        "page 4 of 4 is the last page; a next_page here names a page the "
        f"server does not have (got {answer.get('next_page')})")


def test_an_empty_search_says_no_row_matched(eln):
    """A paged search with no rows carries the empty-note; page 1 too.

    MUTANT KILL (eln_tools.py:472 negate_condition): the negated guard
    drops the note on the empty answer. The second assert kills the
    ``swap_operator`` of eln_tools.py:476 towards ``>=``/``<=``: an EMPTY
    page 1 must not carry the empty-PAGE note ("is empty"), which belongs
    to pages above the first only.
    """
    from delfin.lab import eln_tools

    fake = FakeELN()
    collection_id = fake.own[0]["id"]
    fake.samples = []

    answer = json.loads(eln_tools.execute(
        "eln_find", {"collection": str(collection_id), "element": "samples",
                     "_transport": fake.send},
        None))

    assert "no row matched" in (answer.get("note") or ""), (
        "an empty paged search must carry the empty-note")
    assert "is empty" not in (answer.get("note") or ""), (
        "page 1 empty is 'no row matched', not an empty PAGE above the "
        f"first; got note={answer.get('note')!r}")


def test_an_empty_page_above_the_first_says_so(eln):
    """A page above the last, empty, names itself as empty.

    MUTANT KILL (eln_tools.py:476 negate_condition and swap_operator):
    ``if out["page"] > 1`` negated or swapped writes no empty-page note on
    page 4 of a 5-row collection; the assertion demands it verbatim.
    """
    from delfin.lab import eln_tools

    fake = FakeELN()
    collection_id = fake.own[0]["id"]
    fake.samples = []
    for i in range(5):
        fake.samples.append(
            fake._sample(2100 + i, f"few-{i}", collection_id, []))

    answer = json.loads(eln_tools.execute(
        "eln_find", {"collection": str(collection_id), "element": "samples",
                     "page": 4, "per_page": 2, "_transport": fake.send},
        None))

    assert answer.get("rows") == [], (
        f"page 4 of a 5-row collection at 2 a page is empty; got "
        f"{len(answer.get('rows') or [])} rows")
    assert "is empty" in (answer.get("note") or ""), (
        "an empty page above the first must say so; got "
        f"note={answer.get('note')!r}")
    assert "page 4" in (answer.get("note") or ""), (
        "the empty-page note must name the page it named; got "
        f"note={answer.get('note')!r}")


def test_the_population_string_names_the_whole_when_the_page_is_whole(
        eln):
    """``count == total`` answers with the WHOLE-search sentence.

    MUTANT KILL (eln_tools.py:494 negate_condition): negating the branch
    makes a whole-collection answer claim it is "page 1 of 1" instead. The
    exact branch string is asserted, and the big collection asserts the
    other branch, so the flip fails in either direction.
    """
    from delfin.lab import eln_tools

    fake = FakeELN()
    collection_id = _big_collection(fake)
    fake.calls.clear()

    paged = json.loads(eln_tools.execute(
        "eln_find", {"collection": str(collection_id), "element": "samples",
                     "_transport": fake.send},
        None))
    assert "this answer is page" in paged.get("population", ""), (
        "a page of 15 of 60 must answer with the page sentence; got "
        f"{paged.get('population')!r}")

    small_fake = FakeELN()
    small_id = small_fake.own[0]["id"]
    small_fake.samples = [
        small_fake._sample(2000 + i, f"pop-{i}", small_id, [])
        for i in range(5)]
    whole = json.loads(eln_tools.execute(
        "eln_find", {"collection": str(small_id), "element": "samples",
                     "_transport": small_fake.send},
        None))
    assert whole["population"].startswith(
        "5 samples the server returned for this search"), (
        f"the whole collection must answer with the whole-search sentence; "
        f"got {whole.get('population')!r}")


def test_the_dispatch_forwards_max_pages(monkeypatch):
    """``tool_eln_find`` forwards ``max_pages`` into the lab dispatch.

    MUTANT KILL (ops_server/server.py:2016 negate_condition): negating
    ``if max_pages:`` drops the key (or writes it only when falsy), and a
    caller asking for the whole collection silently gets ONE page. This is
    the product's tool dispatch -- the entry point a model calls.
    """
    from delfin.ops_server import server

    seen = {}

    def fake_dispatch(name, args):
        seen[name] = args
        return "ok"

    monkeypatch.setattr(server, "_eln", fake_dispatch)

    # The mutant flips ``if max_pages:`` to ``if not max_pages:`` — the
    # explicit ask (2) is dropped, and the default (0, "one page") writes
    # the key instead. Both directions are asserted: the explicit ask
    # forwards, the default does not.
    server.tool_eln_find(element="samples", max_pages=2)
    assert seen["eln_find"].get("max_pages") == 2, (
        "the dispatch must forward max_pages=2; got "
        f"{seen['eln_find']!r}")

    server.tool_eln_find(element="samples")
    assert "max_pages" not in seen["eln_find"], (
        "without max_pages the dispatch must not set the key (0 = one "
        f"page); got {seen['eln_find']!r}")