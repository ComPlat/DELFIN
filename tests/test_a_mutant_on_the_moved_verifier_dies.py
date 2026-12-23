"""Each surviving mutant on the moved verifier dies by an exact assertion.

The land duty applied 25 one-line mutants to ``delfin/agent/subagent_verify.py``
and 11 survived: no assertion in the bundle looked at the exact answer the
mutated line changes. Each test here pins ONE line's observable answer — a
status, a dropped reason, a notice — so applying the mutation changes what
the test sees and the proof stands.

Every call goes through ``delfin.agent.subagents``, the module callers
import; the real bodies live in ``subagent_verify``, which ``subagents``
re-exports as the same objects.
"""
from __future__ import annotations

from delfin.agent import subagents as SA

REVIEW_NOTICE = (
    "[review-findings] 1 finding(s) withheld: they could not be verified "
    "against the workspace and are not reported. Ask the reviewer to check "
    "them again if they matter."
)


def _finding(file: str = "src/main.py", line: int = 1) -> dict:
    return {
        "file": file,
        "line": line,
        "what": "the check is missing",
        "failure_scenario": "the input is never validated",
        "verified": True,
        "severity": "major",
    }


def _workspace_with_source(tmp_path, text: str = "one\ntwo\nthree\n") -> str:
    (tmp_path / "src").mkdir(parents=True, exist_ok=True)
    (tmp_path / "src" / "main.py").write_text(text, encoding="utf-8")
    return str(tmp_path)


# ---------------------------------------------------------------------------
# line 122 — ``_inside_workspace``'s except-path return
# ---------------------------------------------------------------------------

def test_a_file_ref_that_cannot_be_resolved_is_dropped_as_outside_the_workspace(
    tmp_path,
):
    """A ``file`` whose path cannot even be resolved is OUTSIDE, not missing.

    ``_inside_workspace`` answers False from its ``except`` — the finding is
    refused with the outside-the-workspace reason. A mutant that flips that
    ``return False`` lets the candidate through to the file read, and the
    same finding is then dropped as "does not exist" — a different verdict,
    so the exact reason is what kills it.
    """
    payload = {"findings": [_finding(file="bad\x00path.py")]}
    result = SA.verify_review_findings(payload, repo_root=str(tmp_path))
    assert result["dropped"][0]["reason"] == (
        "bad\x00path.py is outside the workspace"), result["dropped"]
    assert result["findings"] == []


# ---------------------------------------------------------------------------
# line 160 — ``if isinstance(payload, dict):`` (review extraction)
# ---------------------------------------------------------------------------

def test_a_review_key_on_the_payload_is_the_thing_that_gets_verified(tmp_path):
    """``{"review": {...}}`` is unpacked: the inner findings are verified.

    A mutant that negates the ``isinstance`` guard skips the unpacking, and
    the outer payload — no ``findings`` key of its own — comes back
    ``unreadable`` instead of ``ok``.
    """
    payload = {"review": {"findings": [_finding()]}}
    result = SA.verify_review_findings(payload, repo_root=_workspace_with_source(tmp_path))
    assert result["status"] == "ok", result
    assert [f["file"] for f in result["findings"]] == ["src/main.py"]
    assert result["counts"]["kept"] == 1


# ---------------------------------------------------------------------------
# line 165 — ``elif isinstance(raw, list):`` (bare-list payload)
# ---------------------------------------------------------------------------

def test_a_bare_list_payload_is_the_findings(tmp_path):
    """A bare list as the payload IS the finding list, and it is verified.

    A mutant that negates the ``elif`` leaves ``items`` unset for a list
    payload, and the whole review comes back ``unreadable``.
    """
    payload = [_finding()]
    result = SA.verify_review_findings(payload, repo_root=_workspace_with_source(tmp_path))
    assert result["status"] == "ok", result
    assert result["counts"]["kept"] == 1
    assert result["findings"][0]["line"] == 1


# ---------------------------------------------------------------------------
# line 214 — ``if not (1 <= line <= len(lines)):`` (both comparisons)
# ---------------------------------------------------------------------------

def test_line_one_is_a_real_line(tmp_path):
    """Line 1 cites the first line, and is KEPT.

    A mutant that swaps ``<=`` past the low bound drops line 1 as past the
    end — the exact ``kept`` verdict here is what kills it.
    """
    payload = {"findings": [_finding(line=1)]}
    result = SA.verify_review_findings(payload, repo_root=_workspace_with_source(tmp_path))
    assert result["counts"]["kept"] == 1, result
    assert result["findings"][0]["line"] == 1
    assert result["dropped"] == []


def test_the_last_line_of_the_file_is_a_real_line(tmp_path):
    """Line 3 of a 3-line file is the last real line, and is KEPT.

    A mutant that swaps ``<=`` past the high bound drops the last line as
    past the end; the exact kept verdict kills it. Line 4 is past the end
    and is the control that still drops, with its reason.
    """
    root = _workspace_with_source(tmp_path)
    kept = SA.verify_review_findings(
        {"findings": [_finding(line=3)]}, repo_root=root)
    assert kept["counts"]["kept"] == 1, kept
    assert kept["findings"][0]["source_line"] == "three"
    dropped = SA.verify_review_findings(
        {"findings": [_finding(line=4)]}, repo_root=root)
    assert dropped["findings"] == []
    assert dropped["dropped"][0]["reason"] == (
        "src/main.py:4 is past the end of the file (3 lines)"), dropped["dropped"]


# ---------------------------------------------------------------------------
# lines 278, 280, 286, 292 — ``attach_review_findings``
# ---------------------------------------------------------------------------

def test_a_code_reviewer_payload_gets_its_review(tmp_path):
    """A REVIEW delegate's payload carries the verification away with it.

    Kills three negations at once: the dict guard (278), the already-has-
    review guard (280) and the structured-output guard (286) each return the
    payload unchanged when their condition is flipped — all three leave
    ``review`` off, so the exact presence-and-shape assertion bites each.
    """
    payload = {
        "subagent_type": "code-reviewer",
        "structured_output": {"findings": [_finding()]},
    }
    out = SA.attach_review_findings(
        payload, repo_root=_workspace_with_source(tmp_path))
    assert "review" in out, out
    assert out["review"]["status"] == "ok"
    assert out["review"]["counts"]["kept"] == 1
    assert out["review"]["findings"][0]["file"] == "src/main.py"


def test_an_attached_review_is_not_verified_a_second_time():
    """``attach_review_findings`` is idempotent: a payload already carrying
    ``review`` is returned untouched.

    A mutant that negates the ``"review" in payload`` guard falls through and
    re-verifies ``structured_output``, replacing the carried review — the
    carried status is what kills it.
    """
    carried = {"status": "no_findings", "findings": [], "dropped": [],
               "counts": {"kept": 0, "dropped": 0, "by_severity": {}}}
    payload = {
        "subagent_type": "code-reviewer",
        "structured_output": {"findings": [_finding()]},
        "review": carried,
    }
    out = SA.attach_review_findings(payload)
    assert out["review"] is carried, out


def test_an_explore_payload_acquires_no_review():
    """``attach_review_findings`` touches only REVIEW delegates.

    A mutant that negates the ``not in REVIEW_PRESETS`` guard lets an explore
    payload grow a ``review`` — a second shape on a non-review answer.
    """
    explore = {
        "subagent_type": "explore",
        "structured_output": {"findings": [_finding()]},
    }
    out = SA.attach_review_findings(explore)
    assert "review" not in out, out
    reviewer = {
        "subagent_type": "code-reviewer",
        "structured_output": {"findings": [_finding()]},
    }
    out = SA.attach_review_findings(reviewer, repo_root="/tmp")
    assert "review" in out, out


def test_a_payload_without_structured_output_is_returned_unchanged():
    """No ``structured_output`` — nothing to verify, payload returned as-is.

    A mutant that negates the ``isinstance`` guard on ``source`` proceeds
    with ``None`` and attaches an ``unreadable`` review — the absence of the
    ``review`` key is what kills it.
    """
    payload = {"subagent_type": "code-reviewer", "final_text": "looks fine"}
    out = SA.attach_review_findings(payload)
    assert "review" not in out, out


def test_a_withheld_finding_sets_the_review_notice():
    """A withheld finding sets ``review_notice`` on the payload.

    A mutant that negates ``if notice:`` loses the headline — the parent
    reads no line at all — so the exact text is what kills it.
    """
    payload = {
        "subagent_type": "code-reviewer",
        "structured_output": {"findings": [{
            "file": "src/main.py",
            "line": 1,
            "what": "the check is missing",
            "failure_scenario": "the input is never validated",
            "verified": False,
            "severity": "major",
        }]},
    }
    out = SA.attach_review_findings(payload, repo_root="/nonexistent-ws")
    assert out.get("review_notice") == REVIEW_NOTICE, out


# ---------------------------------------------------------------------------
# line 341 — ``if not text:`` in ``_paths_in_grep_hits``
# ---------------------------------------------------------------------------

def test_a_real_grep_output_is_what_the_extractor_reads():
    """Real grep output goes through the shared extractor, paths out.

    A mutant that negates ``if not text: return []`` answers ``[]`` for the
    text that IS there — the exact path list is what kills it. A non-string
    output is the control: the same empty answer on both.
    """
    result = SA._paths_in_grep_hits(
        "src/main.py:12: import os\nsrc/other.py:3: x = 1\n")
    assert result == ["src/main.py", "src/other.py"], result
    assert SA._paths_in_grep_hits(None) == []
    assert SA._paths_in_grep_hits({"trace": "not a string"}) == []
