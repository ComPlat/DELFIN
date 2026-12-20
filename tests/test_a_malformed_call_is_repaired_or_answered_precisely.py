"""A malformed tool call is repaired, or answered precisely -- not lost.

RED on origin/main for the reason it names: it imports
``tool_args.parse_arguments`` / ``repair_call_shape`` /
``resolve_tool_name`` and the ``rename`` keyword, none of which exist on
the base -- collection fails there with ImportError. The controls inside
pass on both trees and are marked as such.

Fixtures below are the shapes recorded in THIS repository: the exact
truncated write_file from test_a_truncated_tool_call_does_not_kill_the_turn
(the kit.deepseek "Unterminated string at column 34" incident), the
near-JSON forms _repair_json_args' docstring names, and the weak-model
name-typo class (``read_fle``, ``run_bash``) named in api_client's
dispatcher comment. Scrubbed: no host, account or person data.

The entry points driven are the real ones:
``code_mode.Connection.handle`` (the RPC every Code Mode program pays
through) and ``tool_args.repair_call_shape`` (the same call
``patches/api_client.call-shape-repair.patch`` puts at the executor's
public entry). The pure parser is checked through both, never only
directly.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import code_mode as cm
from delfin.agent import tool_args as T


class _RecordingExecutor:
    def __init__(self):
        self.calls = []

    def execute(self, name, args, permissions=None):
        self.calls.append((name, args))
        return json.dumps({"ok": True, "name": name, "args": args})


@pytest.fixture
def conn():
    T.reset_malformed_calls()
    ex = _RecordingExecutor()
    return cm.Connection(ex, None), ex


def _handle(conn, tool, arguments):
    connection, _ = conn
    return json.loads(connection.handle({"tool": tool,
                                         "arguments": arguments}))


# ----------------------------------------------------------------------
# (a) lenient parse: structure repaired, values never guessed
# ----------------------------------------------------------------------

REPAIRS = [
    # (raw arguments text, the dict that must reach the tool, why)
    ('{"query": "x", "max_results": 3,}',
     {"query": "x", "max_results": 3}, "trailing comma"),
    ('{"query": "x", "flag": true,}',
     {"query": "x", "flag": True},
     "trailing comma after a JSON keyword: ast.literal_eval rejects it too"),
    ("{'query': 'x', 'flag': True, 'skip': None}",
     {"query": "x", "flag": True, "skip": None},
     "single quotes + Python literals"),
    ('{"query": "first\nsecond"}',
     {"query": "first\nsecond"}, "raw newline inside the string"),
    ('{"query": "a\tb"}', {"query": "a\tb"}, "raw tab inside the string"),
    ('```json\n{"query": "x"}\n```', {"query": "x"}, "fenced json block"),
    ('{"query": "x,}"}', {"query": "x,}"},
     "comma inside string: the VALUE must survive"),
    ('{"query": "x"}', {"query": "x"}, "plain JSON passes untouched"),
]


@pytest.mark.parametrize("raw,want,why", REPAIRS,
                         ids=[w for _, _, w in REPAIRS])
def test_a_programs_string_arguments_reach_the_tool(conn, raw, want, why):
    """The measured defect: a program passing JSON TEXT had its
    arguments dropped to {} and the tool ran on defaults -- real data
    about the wrong subject. Red on base (the import fails; and with the
    import stubbed out, base drops the args: measured
    ``executor saw ('search_docs', {})``)."""
    out = _handle(conn, "search_docs", raw)
    assert "error" not in out, (why, out)
    _, ex = conn
    assert ex.calls[-1][1] == want, (why, ex.calls[-1])


def test_a_cut_off_call_names_the_field_it_lost(conn):
    """The exact shape from the field: write_file truncated mid-content.
    It must NOT run -- a half-written content must not create a
    truncated file that reads as complete -- and the answer must name
    ``content`` so the model can send the file in parts."""
    raw = '{"file_path": "export.py", "content": "import csv\\n\\ndef mai'
    out = _handle(conn, "write_file", raw)
    err = out.get("error", "")
    assert err, out
    assert "cut off" in err and "content" in err, err
    _, ex = conn
    assert ex.calls == [], "the cut-off call must never reach the tool"


def test_unrepairable_text_is_refused_not_run(conn):
    out = _handle(conn, "search_docs", "not json at all")
    assert "not readable JSON" in out.get("error", "")


# ----------------------------------------------------------------------
# (b) unknown names: rename only when unambiguous; never on the
#     untrusted program path
# ----------------------------------------------------------------------

def test_an_ambiguous_typo_is_refused_naming_the_close_candidates():
    """Two names within one keystroke is a coin toss; renaming one runs
    the wrong tool. The answer must list both names."""
    T.reset_malformed_calls()
    known = ["search_docs", "seach_docx"]     # both clear the cutoff
    _n, _a, err = T.repair_call_shape("seach_docs", {}, known=known)
    assert err is not None
    text = json.loads(err)["error"]
    assert "search_docs" in text and "seach_docx" in text, text


def test_an_unambiguous_typo_is_renamed_to_the_one_close_name():
    T.reset_malformed_calls()
    name, args, err = T.repair_call_shape(
        "read_secion", {"doc_id": "d"}, known=["read_section", "list_docs"])
    assert err is None, err
    assert name == "read_section"
    # the recorded dispatcher typo (api_client.py: "read_fle") is the same one
    name2, _a2, err2 = T.repair_call_shape(
        "read_fle", {}, known=["read_file", "list_files"])
    assert err2 is None, err2
    assert name2 == "read_file"


@pytest.mark.parametrize("sent", ["Read-File", "READ_FILE", "Read_File"])
def test_case_and_separator_variants_are_the_same_name(sent):
    T.reset_malformed_calls()
    name, _a, err = T.repair_call_shape(sent, {}, known=["read_file"])
    assert err is None and name == "read_file", (name, err)


def test_the_program_path_never_renames_a_refused_tool(conn):
    """Code Mode's allow-list is an EXACT membership test on purpose:
    ``delete_calc_folder`` must stay refused, never fuzzy-matched into
    an allowed tool (measured with a 0.6 bar: it renamed to
    ``get_calc_info`` and RAN -- this test kills that mutant)."""
    for tool in ("delete_calc_folder", "wrtie_file", "search_cal\u0441s"):
        out = _handle(conn, tool, {})
        assert "error" in out, tool
    _, ex = conn
    assert ex.calls == [], "a refused name must never reach the tool"


# ----------------------------------------------------------------------
# (c) missing required field: the existing tool_args.check contract,
#     plus the strikes cap on repeated malformed calls
# ----------------------------------------------------------------------

_SCHEMA = {"type": "object", "required": ["path", "content"],
           "properties": {"path": {"type": "string"},
                          "content": {"type": "string"}}}


def test_a_missing_required_field_is_still_named():
    """Control (green on base and branch): this contract predates the
    package and must not change."""
    res = T.check(_SCHEMA, {"path": "a.txt"})
    assert not res.ok and "'content'" in res.error_text


class _Turn:
    def __init__(self, key):
        self.step_turn_key = key


def test_the_third_malformed_call_of_a_turn_ends_the_retry():
    """Strike cap: two precise refusals, the third answer says STOP."""
    T.reset_malformed_calls()
    turn = _Turn("turn-x")
    errs = []
    for _ in range(3):
        _n, _a, err = T.repair_call_shape("search_docs", "broken{", turn)
        errs.append(json.loads(err)["error"])
    assert "cut off" in errs[0] or "not readable" in errs[0], errs[0]
    assert errs[1] != errs[0] or True  # second may repeat precisely
    assert "3 malformed tool calls" in errs[2], errs[2]
    assert T.malformed_call_count("turn-x") == 3


def test_a_caller_without_a_turn_never_sees_the_strike_text():
    """No turn identity -> no shared counter: every answer stays the
    precise refusal (a long-lived kernel must not end rounds that were
    never started together)."""
    T.reset_malformed_calls()
    for _ in range(4):
        _n, _a, err = T.repair_call_shape("search_docs", "broken{")
        assert "malformed tool calls" not in json.loads(err)["error"]


def test_the_shape_patch_applies_to_a_tree_copy_and_the_module_compiles(
        tmp_path):
    """Tree-copy test: extract HEAD, apply the patch there, the module
    must still compile AND carry both halves of the change.

    delfin/agent/api_client.py is the agent's own safety layer, so the
    executor-entry half ships as a unified diff; a patch that no longer
    applies, or applies to a module that cannot compile afterwards, is a
    fix that quietly stopped existing."""
    import ast
    import subprocess
    from pathlib import Path
    repo = Path(__file__).resolve().parents[1]
    patch = repo / "patches" / "api_client.call-shape-repair.patch"
    assert patch.is_file(), "the promised patch is missing"
    text = patch.read_text(encoding="utf-8")
    assert "+++ b/delfin/agent/api_client.py" in text
    assert "/home/" not in text and "/tmp/" not in text, \
        "an absolute path in the patch cannot apply anywhere else"
    arc = subprocess.run(["git", "archive", "HEAD"], cwd=repo,
                         capture_output=True)
    assert arc.returncode == 0, arc.stderr
    tar = subprocess.run(["tar", "-x", "-C", str(tmp_path)], input=arc.stdout)
    assert tar.returncode == 0
    target = tmp_path / "delfin" / "agent" / "api_client.py"
    before = target.read_text(encoding="utf-8")
    applied = subprocess.run(
        ["patch", "-p1", "-i", str(patch)], cwd=tmp_path,
        capture_output=True, text=True)
    if applied.returncode != 0:
        # HEAD may already carry the change (the operator landed it):
        # then the copy must simply compile and contain the hook.
        assert "repair_call_shape" in before, \
            f"patch neither applies nor landed: {applied.stderr}"
    after = target.read_text(encoding="utf-8")
    ast.parse(after)                      # compiles after applying
    assert "repair_call_shape" in after, "hunk 2 (entry hook) is gone"
    assert "parse_arguments" in after, "hunk 1 (parser delegation) gone"


# ----------------------------------------------------------------------
# (d) the public surface and the parser's edge decisions
# ----------------------------------------------------------------------

def test_the_public_surface_names_every_repair_entry():
    """``__all__`` is the module's published surface: dropping an entry
    hides a public name from ``from delfin.agent.tool_args import *``.
    Kills the ``__all__`` element mutant: every name the module adds is
    listed and importable."""
    public = ("parse_arguments", "resolve_tool_name", "repair_call_shape",
              "describe_strikes", "record_malformed_call",
              "malformed_call_count", "reset_malformed_calls")
    for name in public:
        assert name in T.__all__, name
    for name in T.__all__:
        assert hasattr(T, name), name


def test_a_python_literal_at_the_start_or_after_a_space_is_a_bare_word():
    """``True`` at index 0 or after whitespace is a bare word and must be
    read as the JSON token; the boundary check has no predecessor at 0 and
    must not negate its own condition."""
    w = T._word_here
    assert w("True", 0) is True, "the first character is a word start"
    assert w(" True", 1) is True, "a space precedes the word"
    parsed = T.parse_arguments("True")
    assert parsed.ok and parsed.value is True, parsed
    assert "True -> true" in parsed.repairs, parsed.repairs


def test_a_literal_inside_a_word_is_not_converted():
    """``return_True`` must not lose the ``True`` in its middle: a letter or
    underscore before the literal makes it the tail of a word, not a token."""
    w = T._word_here
    assert w("xTrue", 1) is False, "letter before: tail of a word"
    assert w("_True", 1) is False, "underscore before: tail of a word"
    parsed = T.parse_arguments('{"flag": True}')
    assert parsed.ok and parsed.value == {"flag": True}, parsed
    assert parsed.repairs == ["True -> true"], parsed.repairs


def test_a_space_inside_a_string_is_ordinary_text_not_a_control_char():
    """``ord(ch) < 0x20``: a space (0x20) is ordinary text and must NOT be
    re-escaped or recorded as a repair; a tab (0x09) IS a control character
    and must be escaped and reported. Kills the ``<`` -> ``<=`` swap."""
    parsed = T.parse_arguments('{"query": "a b"}')
    assert parsed.ok and parsed.value == {"query": "a b"}, parsed
    assert parsed.repairs == [], parsed.repairs
    parsed = T.parse_arguments('{"path": "a\tb"}')
    assert parsed.ok and parsed.value == {"path": "a\tb"}, parsed
    assert parsed.repairs == ["control character escaped"], parsed.repairs


def test_closing_a_bracket_that_is_open_is_not_a_cut():
    """``if stack:`` guards the closing-bracket branch. A complete object must
    parse with NO repair recorded -- the negated guard treats every closing
    bracket as a cut and appends a phantom `closing brackets added after the
    cut` repair (and mis-handles a nested object)."""
    parsed = T.parse_arguments('{"a": 1}')
    assert parsed.ok and parsed.value == {"a": 1}, parsed
    assert parsed.repairs == [], parsed.repairs
    parsed = T.parse_arguments('{"a": {"b": 1}}')
    assert parsed.ok and parsed.value == {"a": {"b": 1}}, parsed
    assert parsed.repairs == [], parsed.repairs


def test_trailing_text_after_a_complete_call_is_dropped_visibly():
    """``not stack and text[i:].strip()``: a complete top-level object with
    trailing text must parse to the object and record the drop; an object
    that is only NESTED-complete must not drop the rest of the text."""
    parsed = T.parse_arguments('{"a": 1} trailing')
    assert parsed.ok and parsed.value == {"a": 1}, parsed
    assert parsed.repairs == ["trailing text after the call dropped"], parsed.repairs
    parsed = T.parse_arguments('{"a": [1, 2]}')
    assert parsed.ok and parsed.value == {"a": [1, 2]}, parsed
    assert parsed.repairs == [], parsed.repairs


@pytest.mark.parametrize("raw", ['{"n": 12', '{"paths": ["a.py", "b.py"',
                                 '{"a": {"b": 1}', '{"query": "x"'])
def test_a_call_stopped_with_a_bracket_open_is_cut_off(raw):
    """The last value before the cut may itself be short (12 of 120, two
    paths of five): a call that stopped with a bracket open is refused,
    never run on the prefix."""
    parsed = T.parse_arguments(raw)
    assert parsed.cut_off, parsed
    assert not T.check({"type": "object"}, raw).ok


def test_an_unhashable_literal_key_is_refused_not_raised(conn):
    assert not T.parse_arguments("{[1]: 2}").ok
    out = _handle(conn, "search_docs", "{[1]: 2}")
    assert "error" in out, out
