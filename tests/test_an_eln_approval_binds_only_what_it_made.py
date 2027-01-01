"""An approval's stand-in ids bind only to entries the approved writes made.

A stand-in (an id at or above ``STAND_IN``) in an approved request stands
for an entry a step before it creates. The release bound it to ANY id in the
server's answers -- also a starting material the reaction named, its
collection or its tag -- so a mis-mapped stand-in released a change of an
entry that was there before and that nobody approved. And the token route
was a write an approval could cover.
"""
from __future__ import annotations

import json

from delfin.lab import eln_release, eln_routes

P = eln_release.STAND_IN + 1
POST = ["POST", "/api/v1/reactions",
        {"collection_id": 3, "starting_materials": [{"id": 42}],
         "products": [{"id": eln_release.STAND_IN + 2}]}]
ANSWER = {"reaction": {"id": 7, "collections": [{"id": 5}],
                       "tag": {"id": 55},
                       "starting_materials": [{"id": 42}],
                       "products": [{"id": 8}]}}


def _release():
    text = json.dumps(["http://127.0.0.1:9",
                       [POST, ["PUT", f"/api/v1/samples/{P}", {}]]])
    release = eln_release.Release("A1", text)
    release.gave(POST[2])
    release.answered(ANSWER)
    return release


def _binds(release, path):
    return release._path(f"/api/v1/samples/{P}", path, {})


def test_a_stand_in_binds_to_the_entry_the_write_made():
    assert _binds(_release(), "/api/v1/samples/8")
    assert _binds(_release(), "/api/v1/samples/7")


def test_a_stand_in_never_binds_to_what_was_there_before():
    release = _release()
    for old in (42, 3, 5, 55):
        assert not _binds(release, f"/api/v1/samples/{old}"), old


def test_a_read_of_a_made_entry_adds_no_starting_material():
    release = _release()
    release.read("/api/v1/reactions/7", ANSWER)
    assert not _binds(release, "/api/v1/samples/42")


def test_no_approval_covers_the_token_route():
    route = eln_routes.match_route("POST", "/api/v1/authentication/token")
    assert route.writes and route.person_only


def test_an_approved_file_is_uploaded_as_one_stream_only():
    """One approved file: a second chunk stream under a new key is refused."""
    text = json.dumps(["http://127.0.0.1:9", "plan", [],
                       [["a.txt", 3, "0" * 64]]])
    release = eln_release.Release("A2", text)
    chunk = eln_release._CHUNK
    assert release._file(chunk, None, {"key": "k1"}, [("f", "a.txt", b"abc")]) == ""
    assert release._file(chunk, None, {"key": "k2"}, [("f", "a.txt", b"abc")])
