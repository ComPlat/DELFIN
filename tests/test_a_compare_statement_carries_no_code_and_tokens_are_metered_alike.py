"""A comparison task's statement carries the intent, not the fix; every arm's
tokens are read the same way; a chemistry task row is checked.

* ``tasks.statement`` keeps a pull request's summary and drops fenced code,
  diff lines and line references (a path stays, without its line), and names the test file the
  checker runs and the names the hidden tests need that do not exist yet;
* ``meter.Meter`` reads a JSON answer and an event stream alike, uses the
  endpoint's ``usage`` when every request carried one and the character
  estimate for all requests otherwise, and counts requests by model;
* ``tasks.check_chem_task`` names what a chemistry row lacks.
"""
from __future__ import annotations

import json

from delfin.agent.bench_compare import meter, tasks

BODY = """## Summary

The help named scheme 2 wrongly (see `delfin/common/x.py:12-30`). The
`validate` function now says which values it accepts.

```python
-    "2 (Yamaguchi)"
+    "2 (Ruiz)"
```

## Test plan

- added tests/test_x.py
"""


def test_the_statement_keeps_the_intent_and_drops_the_code():
    text = tasks.statement("fix: name the schemes right", BODY,
                           ["tests/test_x.py"], ["delfin.common.x.SCHEMES"])
    assert text.startswith("name the schemes right\n")
    assert "The help named scheme 2 wrongly" in text and "validate function" in text
    assert "```" not in text and "+    " not in text and ":12-30" not in text
    assert "delfin/common/x.py)" in text
    assert "Test plan" not in text and "added tests/test_x.py" not in text
    assert "tests/test_x.py." in text and "delfin.common.x.SCHEMES" in text


def _answer_json(content: str, usage=None) -> bytes:
    obj = {"choices": [{"message": {"content": content}}]}
    if usage:
        obj["usage"] = {"prompt_tokens": usage[0], "completion_tokens": usage[1]}
    return json.dumps(obj).encode()


def _answer_stream(parts) -> bytes:
    lines = [f"data: {json.dumps({'choices': [{'delta': {'content': p}}]})}" for p in parts]
    return ("\n\n".join(lines) + "\n\ndata: [DONE]\n\n").encode()


def _request(model: str, text: str) -> bytes:
    return json.dumps({"model": model, "messages": [{"role": "user", "content": text}]}).encode()


def test_reported_usage_is_used_when_every_request_has_it():
    m = meter.Meter()
    for _ in range(2):
        m({"path": "/v1/chat/completions", "status": 200, "request": _request("a", "x" * 40),
           "response": _answer_json("hi", (10, 5)), "response_bytes": 10})
    s = m.summary()
    assert s["tokens"] == 30 and s["tokens_method"] == "usage"
    assert s["requests"] == 2 and s["requests_by_model"] == {"a": 2}


def test_one_request_without_usage_makes_the_whole_run_an_estimate():
    m = meter.Meter()
    m({"path": "/v1/chat/completions", "status": 200, "request": _request("a", "x" * 40),
       "response": _answer_json("hi", (10, 5)), "response_bytes": 10})
    m({"path": "/v1/chat/completions", "status": 200, "request": _request("b", "y" * 80),
       "response": _answer_stream(["ab", "cd"]), "response_bytes": 10})
    s = m.summary()
    assert s["tokens_method"] == "estimate"
    assert s["tokens"] == (40 + 2) // 4 + (80 + 4) // 4
    assert s["requests_by_model"] == {"a": 1, "b": 1}


def test_a_model_list_request_is_not_a_chat_request():
    m = meter.Meter()
    m({"path": "/v1/models", "status": 200, "request": b"", "response": b"{}",
       "response_bytes": 2})
    assert m.summary()["requests"] == 0


def test_a_chemistry_row_names_what_it_lacks():
    good = {"id": "chem-redox-1", "kind": "chemistry", "statement": "s", "workspace": "empty",
            "parent": "", "inputs": [], "checker": "check.py", "expected": {"E": 1.0},
            "tolerance": {"E": 0.1}, "difficulty": "easy"}
    assert tasks.check_chem_task(good) == []
    bad = dict(good, tolerance={"G": 0.1}, workspace="somewhere")
    del bad["checker"]
    got = tasks.check_chem_task(bad)
    assert "missing checker" in got
    assert any("same quantities" in x for x in got) and any("workspace" in x for x in got)
