"""A pair of arms that used different models is refused, not read.

The public-issue benchmark compares two arms -- the four-tool control and
DELFIN's own agent. Both are supposed to put the SAME model on the SAME
endpoint; the only thing that may differ is the scaffold. Nothing enforced
that before this test: each run's provenance header describes only its own
file, and no code ever compared the two headers' models, so two run files
written from two different models compared as ``neutral`` -- a number with
no question behind it.

The refusal now lives in ``paired_compare.compare``, which is what
``delfin-agent compare-arms`` calls, so it applies to every pair of arms and
not only to this benchmark's.

Red on origin/main: ``compare`` had no identity check at all, so the
different-model pair below came back ``needs_human_check`` (and, with one
arm's rows identical, ``neutral``) instead of refused.
"""

from __future__ import annotations

import json


def _rows(model: str, *, quality: int = 70, n: int = 3,
          endpoint: str = "") -> list[dict]:
    out = []
    for i in range(n):
        row = {"task_id": f"task_{i}", "model": model,
               "success": True, "quality_0_100": quality,
               "cost_usd": 0.0, "duration_s": 1.0, "tool_calls": 1}
        if endpoint:
            row["endpoint"] = endpoint
        out.append(row)
    return out


def _verdict(a, b, axis=("model",)):
    from delfin.agent import paired_compare as pc
    return pc.compare(
        a, b, axis=list(axis), key="task_id", ok="success",
        quality="quality_0_100", min_n=1)


def test_two_models_in_one_pair_are_refused():
    """The measurement this refusal exists for."""
    v = _verdict(_rows("model-A"), _rows("model-B"))
    assert v["state"] == "skewed_pair", (
        f"a pair of two models must be refused, got {v['state']}: "
        f"{v['reasons']}")
    assert any("model differs" in r for r in v["reasons"]), v["reasons"]
    from delfin.agent import paired_compare as pc
    assert pc.exit_code(v) == 3, "a refused pair must not exit 0"


def test_the_same_model_is_not_refused_by_this_rule():
    """The control: the rule must not refuse a sound pair.

    Without this case the refusal above would also "pass" if ``compare``
    refused everything, which would be a worse defect than the one fixed.
    """
    v = _verdict(_rows("model-A"), _rows("model-A", quality=80))
    assert v["state"] != "skewed_pair", (
        f"one model on both arms was refused: {v['reasons']}")
    assert not any("model differs" in r for r in v["reasons"]), v["reasons"]


def test_two_endpoints_are_refused_even_under_one_model_name():
    """Same model name on two endpoints is two instruments, not one.

    A model name is not an endpoint: two providers can serve the same name
    from checkpoints that differ, and the pair would still read as "the
    same model".
    """
    v = _verdict(_rows("model-A", endpoint="http://one/v1"),
                 _rows("model-A", endpoint="http://two/v1"))
    assert v["state"] == "skewed_pair", (
        f"two endpoints under one model name were not refused: {v['state']}")
    assert any("endpoint differs" in r for r in v["reasons"]), v["reasons"]


def test_silence_about_a_field_is_not_a_difference():
    """An older run file with no ``endpoint`` must still compare.

    The rule catches two DIFFERENT values, not one value and one absence:
    refusing a sound pair because a field was added later is how a check
    starts teaching people to work around it.
    """
    v = _verdict(_rows("model-A"), _rows("model-A", endpoint="http://one/v1"))
    assert v["state"] != "skewed_pair", (
        f"an absent field was read as a difference: {v['reasons']}")


# --- and it is reachable from the command a person runs -------------------

def test_compare_arms_refuses_the_pair_from_the_real_command(tmp_path,
                                                             capsys):
    """The refusal must hold through ``delfin-agent compare-arms``.

    A rule that only exists inside ``compare`` is not a rule anyone is
    protected by: the CLI is what a person runs.
    """
    from delfin.agent import cli

    a = tmp_path / "arm_a.jsonl"
    b = tmp_path / "arm_b.jsonl"
    for path, model in ((a, "model-A"), (b, "model-B")):
        path.write_text("\n".join(json.dumps(r) for r in _rows(model)) + "\n",
                        encoding="utf-8")
    rc = cli.main([
        "compare-arms", str(a), str(b),
        "--axis", "model", "--key", "task_id", "--ok", "success",
        "--quality", "quality_0_100", "--min-n", "1",
    ])
    out = capsys.readouterr()
    assert rc == 3, (
        f"compare-arms must refuse the pair (exit 3), got {rc}. "
        f"stdout={out.out!r} stderr={out.err!r}")
    assert "model differs" in out.out, (
        f"the refusal does not say why: {out.out!r}")
