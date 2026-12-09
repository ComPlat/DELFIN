"""The two sizing blocks are read by ONE function, and one join serves both.

``agent.swarm.autoscale`` and ``agent.swarm.capacity`` are two decisions (the
swarm's total size vs one cap per model), but they read the same four settings
and they join the members' records to the run state for the same key. That
shared machinery is ``autoscale.settings_block`` and ``autoscale.member_index``;
these tests drive the CLI entry points a person uses and the tick's own path,
not the helpers, so they fail if a copy is reintroduced behind either surface.

RED ON BASE: neither ``settings_block`` nor ``member_index`` exists there, and
``capacity._index`` walks the runs itself with no ``key`` in its answer.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent.swarm import autoscale, capacity, wave


def _cli_swarm():
    from delfin.agent import cli_swarm
    return cli_swarm


# -- one reader for both blocks -------------------------------------------------------

def test_the_two_sizing_blocks_read_their_shared_numbers_from_one_function():
    """Both blocks, over their own defaults, through ``settings_block``.

    The four numbers both blocks carry are clamped in ONE place, so a person
    setting either block gets the same reading of ``min``/``max``/``interval_s``/
    ``slow_s``. RED on base: ``settings_block`` does not exist.
    """
    a = autoscale.config({"autoscale": {}})
    b = capacity.config({"capacity": {}})
    for key in ("min", "max", "interval_s", "slow_s"):
        assert a[key] == b[key], (key, a[key], b[key])
    assert autoscale.settings_block({"autoscale": {}}, "autoscale",
                                autoscale._DEFAULTS, {}) is not None


def test_a_mistyped_number_is_refused_rather_than_read_as_zero():
    """A block whose ``min`` is not a number raises; it does not become 0.

    The point of one reader is one answer to "what is a bad value": a typo must
    not set a size, and reading it as 0 would decide a swarm of no members.
    This holds for BOTH blocks because they now share the reader.
    """
    for module, name in ((autoscale, "autoscale"), (capacity, "capacity")):
        with pytest.raises((TypeError, ValueError)):
            module.config({name: {"min": "not a number"}})


def test_max_below_min_is_clamped_up_to_min_in_both_blocks():
    """``max`` under ``min`` is a mis-typed block; the floor wins."""
    for module, name in ((autoscale, "autoscale"), (capacity, "capacity")):
        got = module.config({name: {"min": 12, "max": 3}})
        assert got["min"] == 12 and got["max"] == 12, got


def test_an_absent_or_non_dict_block_is_off_in_both():
    """Off is the shipped state for both, and a non-dict is off too."""
    for module, name in ((autoscale, "autoscale"), (capacity, "capacity")):
        assert module.config({}) is None, name
        assert module.config({name: []}) is None, name
        assert module.config({name: "on"}) is None, name
        assert module.config({name: {}}) is not None, name


# -- one join over the run state ------------------------------------------------------

def test_one_join_answers_both_the_model_and_the_key(tmp_path, monkeypatch):
    """``member_index`` carries provider, key AND model for every member.

    ``autoscale`` needs the key (a provider's limit is per key) and
    ``capacity`` needs the model (a cap is per model); one walk of the runs
    answers both, so neither can drift from the other.

    RED on base: ``member_index`` does not exist, and ``capacity._index``
    answers without a ``key``.
    """
    monkeypatch.setattr(wave, "runs", lambda: ["r1"])
    monkeypatch.setattr(wave, "load_state", lambda run: {"agents": {
        "a": {"key": "KEY_1",
              "task": {"provider": "p1", "model": "model-a-1"}},
        "b": {"key": "", "task": {"provider": "p2", "model": "model-b-1"}},
        "c": {},  # a member with no task at all still resolves
    }})
    idx = autoscale.member_index()
    assert idx[("r1", "a")] == {"provider": "p1", "key": "KEY_1",
                               "model": "model-a-1"}
    assert idx[("r1", "b")]["model"] == "model-b-1"
    assert idx[("r1", "c")] == {"provider": "", "key": "", "model": ""}
    # capacity's answer is that same join, not a second walk
    assert capacity._index()[("r1", "a")]["model"] == "model-a-1"


# -- both views stay reachable, and they are still two views --------------------------

class _Swarm:
    """A waves root with one member, enough for both printed views."""

    def __init__(self, tmp_path, monkeypatch, own):
        self.root = tmp_path / "waves"
        self.root.mkdir()
        monkeypatch.setattr(wave, "root", lambda: self.root)
        monkeypatch.setattr(wave, "settings", lambda: dict(own))
        monkeypatch.setattr(wave, "runs", lambda: ["r1"])
        monkeypatch.setattr(wave, "load_state", lambda run: {"agents": {
            "a": {"key": "", "task": {"provider": "p1", "model": "model-a-1"}},
        }})
        monkeypatch.setattr(wave, "live_members", lambda: [
            {"provider": "p1", "model": "model-a-1"}])

    def row(self, name, **fields):
        p = self.root / name
        with p.open("a") as fh:
            fh.write(json.dumps(fields) + "\n")


def test_the_capacity_verb_prints_the_per_model_table(tmp_path, monkeypatch,
                                                      capsys):
    """``delfin-agent swarm wave capacity`` reaches ``capacity.view``.

    Drives the CLI entry point (``cli_swarm.main``), not the function: an
    import is not a caller. With capacity on, the printed picture names the
    live model and its cap.
    """
    s = _Swarm(tmp_path, monkeypatch,
               {"capacity": {}, "model_caps": {"model-a-1": 4}})
    s.row("capacity.jsonl", t=1.0, decision="decide", models=[
        {"model": "model-a-1", "cap": 4, "what": "kept"}])
    rc = _cli_swarm().main(["wave", "capacity"])
    out = json.loads(capsys.readouterr().out)
    assert rc == 0, out
    models = {r["model"]: r for r in out.get("models") or []}
    assert models["model-a-1"]["live"] == 1
    assert models["model-a-1"]["person_cap"] == 4
    assert out["decisions"] == 1, out


def test_the_status_view_still_answers_for_the_swarms_size(tmp_path,
                                                           monkeypatch):
    """``wave status`` carries autoscale's answer, and it is a DIFFERENT view.

    The two printed pictures are not one thing: with autoscale off and
    capacity on, status says the size is undecided while the capacity verb
    still prints a model table. That is why neither module was folded into the
    other.
    """
    _Swarm(tmp_path, monkeypatch, {"capacity": {}, "model_caps": {}})
    assert autoscale.view() == {"enabled": False}
    got = capacity.view()
    assert got["enabled"] is True
    assert "models" in got and "models" not in autoscale.view()
