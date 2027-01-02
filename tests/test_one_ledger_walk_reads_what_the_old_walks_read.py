"""``capacity.ledger_window`` replaced two walks of the friction ledger
(``_ledger_rows`` behind ``_ledger_count``, and ``stall_witnesses``' own). The
answers must be identical to the old walks on every ledger shape: probe rows
about the model and about another one, rows with no model, no ``t`` or a bad
one, the window's two edges, and repeats. The old walks are kept here verbatim
(main, dc0de0e20) as the oracle.
"""
from __future__ import annotations

import random

import pytest

from delfin.agent.swarm import capacity, friction

_SRC_REALRUN = friction._SRC_REALRUN


def _old_ledger_rows(rows, since, until, kind, code, probe_model):
    out: dict = {}
    probes: dict = {}
    for r in rows:
        if str(r.get("kind") or "") != kind:
            continue
        if code is not None and str(r.get("code") or "") != code:
            continue
        try:
            t = float(r.get("t"))
        except (TypeError, ValueError):
            continue
        model = str(r.get("model") or "")
        if not model or not (since < t <= until):
            continue
        pair = (str(r.get("run") or ""), str(r.get("id") or ""))
        if str(r.get("src") or "").startswith(_SRC_REALRUN):
            if kind not in capacity._PROBE_COUNTS:
                continue
            if pair not in probes:
                probes[pair] = probe_model(*pair)
            if probes[pair] not in ("", model):
                continue
        out.setdefault(model, []).append(pair)
    return out


def _old_stall_witnesses(rows, since, until):
    out: dict = {}
    for r in rows:
        if str(r.get("kind") or "") != "no_first_byte":
            continue
        if str(r.get("src") or "").startswith(_SRC_REALRUN):
            continue
        try:
            t = float(r.get("t"))
        except (TypeError, ValueError):
            continue
        if not (since < t <= until):
            continue
        pair = (str(r.get("run") or ""), str(r.get("id") or ""))
        out.setdefault(pair, str(r.get("model") or ""))
    return out


KINDS = ["api_retry", "giveup", "no_first_byte", "slot_wait", "slot_timeout", "stall", "denial", ""]
CODES = ["RateLimitError", "APITimeoutError", "last_attempt", "endpoint_slot", None]
MODELS = ["m-a", "m-b", "", None]


def _ledger(rng, n=400):
    rows = []
    for _ in range(n):
        t = rng.choice([100.0, 200.0, 150.5, 99.999, 200.001, None, "x", "150"])
        r = {"kind": rng.choice(KINDS), "code": rng.choice(CODES), "model": rng.choice(MODELS),
             "run": rng.choice(["r1", "r2"]), "id": rng.choice(["a", "b", "c"]),
             "src": rng.choice(["member:r1/a", _SRC_REALRUN + "p1", ""]), "t": t}
        if rng.random() < 0.05:
            r.pop("t")
        rows.append(r)
    return rows


@pytest.mark.parametrize("seed", range(25))
def test_the_one_walk_answers_as_the_two_old_walks(monkeypatch, seed):
    rng = random.Random(seed)
    rows = _ledger(rng)
    probe_of = {("r1", "a"): "m-a", ("r1", "b"): "m-b", ("r2", "a"): "",
                ("r2", "b"): "m-other", ("r1", "c"): "m-a", ("r2", "c"): "m-b"}
    monkeypatch.setattr(friction, "read_ledger", lambda: [dict(r) for r in rows])
    monkeypatch.setattr(capacity, "_probe_model", lambda run, tid: probe_of[(run, tid)])
    since, until = 100.0, 200.0
    window = capacity.ledger_window(since, until)
    for kind, code in [("api_retry", "RateLimitError"), ("giveup", None),
                       ("api_retry", None), ("no_first_byte", None), ("slot_wait", None)]:
        old = {m: len(v) for m, v in _old_ledger_rows(
            rows, since, until, kind, code, probe_of.__getitem__ and (lambda a, b: probe_of[(a, b)])).items()}
        assert capacity._ledger_count(since, until, kind, code) == old, (kind, code)
        assert capacity._ledger_count(since, until, kind, code, window) == old, (kind, code)
    old_sw = _old_stall_witnesses(rows, since, until)
    assert capacity.stall_witnesses(since, until) == old_sw
    assert capacity.stall_witnesses(since, until, window) == old_sw
    assert list(capacity.stall_witnesses(since, until, window)) == list(old_sw)   # order too


def test_an_unreadable_ledger_is_no_rows_for_every_reader(monkeypatch):
    def boom():
        raise OSError("EIO")
    monkeypatch.setattr(friction, "read_ledger", boom)
    assert capacity.ledger_window(0, 1) == []
    assert capacity._ledger_count(0, 1, "giveup") == {}
    assert capacity.stall_witnesses(0, 1) == {}
    assert capacity.gate_witnesses(0, 1) == {"slot_wait": {}, "slot_timeout": {}, "rate_limit_retry": {}}
