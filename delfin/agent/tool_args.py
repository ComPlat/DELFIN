"""Validate tool-call arguments against the tool's JSON schema.

A model calling a tool with bad arguments (missing required field,
wrong name, wrong type, unknown extra field, arguments cut off by the
output limit) used to fail wherever the executor happened to notice --
usually as a Python-flavoured message the model cannot learn from.
This module answers those calls with a short, schema-derived error that
names the field, its type, and the correct shape.

Design rules (from the task that introduced it):

- Pure: no I/O, no imports beyond the standard library. jsonschema is
  NOT a dependency of this project, so the supported subset of JSON
  Schema (type, enum, required, properties, items, minItems/maxItems,
  minimum/maximum -- exactly what the tool schemas in
  ``delfin.agent.api_client`` use) is validated here by hand.
- Safe repairs only, each recorded in the result: a JSON *string* that
  holds an object/array where the schema demands one, and a quoted
  integer ("3") where the schema says integer. Nothing else is guessed.
- Confusions are a HINT, never a silent rename: "unknown field
  ``file_path`` -- did you mean ``path``?" The suggestion comes from
  the schema's own field names (difflib similarity), not from a
  hand-maintained list, so it stays correct when tools change.
- Truncated JSON is named as such: a string that starts like an object
  or array but cannot parse, failing at its very end, is reported as
  cut off by the output limit -- with the advice to send a smaller
  edit, which is the only thing that helps in that situation.
"""

from __future__ import annotations

import difflib
import json
import re
from dataclasses import dataclass, field
from typing import Any, Optional

__all__ = ["Result", "check", "NameRepair", "ParsedArgs",
           "parse_arguments", "resolve_tool_name",
           "MAX_MALFORMED_CALLS", "describe_strikes",
           "record_malformed_call", "malformed_call_count",
           "reset_malformed_calls", "repair_call_shape"]


@dataclass
class Result:
    """Outcome of checking one call's arguments.

    ``ok`` True means ``args`` (after any safe repairs) satisfies the
    schema. ``error_text`` is None then. ``repairs`` lists every value
    that was changed, as "field: JSON string -> object", so a caller
    can log what the checker did -- a repair is a change to what the
    model sent, and changes must be visible.
    """

    ok: bool
    args: Any
    error_text: Optional[str] = None
    repairs: list[str] = field(default_factory=list)
    numeric_flags: list[str] = field(default_factory=list)


_TYPE_NAMES = {
    str: "string", bool: "boolean", int: "integer",
    float: "number", list: "array", dict: "object",
}


def _type_name(value: Any) -> str:
    # bool is a subclass of int in Python; name it before int sees it.
    return _TYPE_NAMES.get(type(value), type(value).__name__)


def _matches_type(value: Any, want: str) -> bool:
    if want == "string":
        return isinstance(value, str)
    if want == "integer":
        return isinstance(value, int) and not isinstance(value, bool)
    if want == "number":
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    if want == "boolean":
        return isinstance(value, bool)
    if want == "array":
        return isinstance(value, list)
    if want == "object":
        return isinstance(value, dict)
    return True  # unknown keyword: nothing to check


def _describe(schema: dict) -> str:
    """One-line shape of a property schema, for error messages."""
    parts = []
    types = schema.get("type")
    if isinstance(types, list):
        parts.append("|".join(types))
    elif types:
        parts.append(str(types))
    if "enum" in schema and schema["enum"]:
        parts.append("one of " + json.dumps(schema["enum"]))
    if schema.get("type") == "array" and isinstance(schema.get("items"), dict):
        parts.append("of " + _describe(schema["items"]))
    return " ".join(parts)


def _suggestion(name: str, known: list[str]) -> Optional[str]:
    """The closest schema field name, from similarity alone."""
    if not known:
        return None
    best = max(known, key=lambda k: difflib.SequenceMatcher(
        None, name.lower(), k.lower()).ratio())
    ratio = difflib.SequenceMatcher(
        None, name.lower(), best.lower()).ratio()
    return best if ratio >= 0.6 else None


def _looks_truncated(text: str) -> bool:
    """A string that begins an object/array but dies mid-way.

    Heuristic, stated: only a JSONDecodeError whose position sits at
    (or one past) the end of the stripped text counts -- a parse that
    fails long before the end is malformed JSON, not cut off. The cut
    by an output limit always lands at the very end.
    """
    t = text.strip()
    if not (t.startswith("{") or t.startswith("[")):
        return False
    try:
        json.loads(t)
    except json.JSONDecodeError as exc:
        # An unterminated string always means the text simply stops;
        # other errors count only when the parser ran out of text at
        # the very end.
        if exc.msg.startswith("Unterminated string"):
            return True
        return exc.pos >= max(len(t) - 2, 0)
    return False


def _repair(value: Any, schema: dict, path: str, repairs: list[str]) -> Any:
    """Apply the two safe repairs, in place on the caller's structure.

    Repairs are conservative on purpose: a JSON string that parses to
    the object/array the schema demands, and a quoted integer. A quoted
    float, a "true"/"false" string, a number-as-string where the schema
    says string -- none of these are repaired, because each of them is
    also a plausible intentional value and guessing wrong here turns a
    readable error into a wrong execution.
    """
    want = schema.get("type")
    if isinstance(want, list):
        want = want[0] if want else None
    if isinstance(value, str):
        if want in ("object", "array") or (
                not want and ("properties" in schema or "items" in schema)):
            try:
                parsed = json.loads(value)
            except json.JSONDecodeError:
                return value
            if _matches_type(parsed, want or (
                    "object" if "properties" in schema else "array")):
                repairs.append(f"{path}: JSON string -> {want}")
                return parsed
        elif want == "integer" and value.strip().lstrip("-").isdigit():
            repairs.append(f"{path}: '{value}' -> integer")
            return int(value)
    return value


#: Fields a tool reads although its schema does not advertise them, kept out
#: of the catalogue because every request pays for an advertised knob
#: (notebook_read's output cap, see tool_catalog.py). Such a field is a real
#: argument, never a stray standing in for another property, so the
#: stand-in refusal below must not fire on it.
_ACCEPTED_UNADVERTISED: frozenset[str] = frozenset({"max_output_chars"})


def _check_object(obj: dict, schema: dict, path: str,
                  repairs: list[str], unknown: str = "refuse") -> Optional[str]:
    props = schema.get("properties") or {}
    required = schema.get("required") or []
    strays: list[str] = []
    # Unknown fields FIRST: when a required field is missing and an
    # unknown one is present, the confusion hint is the message that
    # teaches the model something -- "missing path" alone hides the
    # actual mistake (it sent `file_path`).
    for key, value in obj.items():
        here = f"{path}.{key}" if path else key
        if key not in props:
            hint = _suggestion(key, list(props))
            stray = (f"unknown field '{key}'"
                     + (f" -- did you mean '{hint}'?" if hint else ""))
            if unknown == "hint":
                # A stray field BESIDE a complete call is noise and
                # passes; a stray field STANDING IN for a property the
                # call does not carry is not noise -- it is the whole
                # request, and passing it over runs the tool on its
                # defaults. Measured 2026-11-26 over the 97-tool
                # surface: `list_files(glob="*.py")` (a stray whose
                # suggestion is `pattern`, absent here) listed the
                # WHOLE workspace; `grep_file(pattern=..., pth="calc")`
                # searched everything. Both answered with real data
                # about a subject nobody asked about -- the failure
                # _missing_required_argument's docstring calls the
                # worst thing a scientific tool can hand back.
                #
                # Only the RECOGNIZED case can be refused, because only
                # there is there a field name to offer instead: a stray
                # that suggests nothing (`chunks`, `note`, `extra`)
                # keeps passing, which is the tolerance this mode
                # exists for. And it is NOT auto-repaired into the
                # named field: measured, similarity does not separate a
                # typo from a synonym -- `limit_results`->`max_results`
                # scores 0.750, the same as the true typo
                # `paht`->`path` -- so repairing on it would silently
                # answer a different question, which is the defect
                # itself, moved. Naming it is the safe half.
                if (hint and hint in props and hint not in obj
                        and key not in _ACCEPTED_UNADVERTISED):
                    return (f"unknown field '{key}' -- did you mean "
                            f"'{hint}'? The call was not run: it named "
                            f"no '{hint}', so it would have run as if "
                            f"'{hint}' were left out. Re-send it with "
                            f"'{hint}' set.")
                strays.append(stray)
                continue
            return stray + "; known fields: " + ", ".join(sorted(props))
        # repair in place so the caller's dict carries the fixed value
        obj[key] = repaired = _repair(value, props[key], here, repairs)
        err = _check_value(repaired, props[key], here, repairs, unknown)
        if err:
            return err
    for key in required:
        if key not in obj:
            shape = _describe(props[key]) if key in props else "required"
            where = f"{path}: " if path else ""
            return (f"{where}missing required field '{key}'"
                    + (f" ({shape})" if shape != "required" else "")
                    + "; required: " + ", ".join(
                        f"{k}" + (f" ({_describe(props[k])})"
                                  if k in props else "")
                        for k in required)
                    + ("; " + "; ".join(strays) if strays else ""))
    return None


def _check_array(arr: list, schema: dict, path: str,
                 repairs: list, unknown: str = "refuse") -> Optional[str]:
    items = schema.get("items") or {}
    if "minItems" in schema and len(arr) < schema["minItems"]:
        return (f"{path}: needs at least {schema['minItems']} items, "
                f"got {len(arr)}")
    if "maxItems" in schema and len(arr) > schema["maxItems"]:
        return (f"{path}: allows at most {schema['maxItems']} items, "
                f"got {len(arr)}")
    for i, item in enumerate(arr):
        # repair array items too: a JSON string holding the object the
        # items schema demands is as safe here as at the property level
        item = _repair(item, items, f"{path}[{i}]", repairs)
        arr[i] = item
        err = _check_value(item, items, f"{path}[{i}]", repairs, unknown)
        if err:
            return err
    return None


def _check_value(value: Any, schema: dict, path: str,
                 repairs: list[str], unknown: str = "refuse") -> Optional[str]:
    # "hint" is the executor's lenient mode (see check()): value limits
    # -- enum, minimum/maximum -- stay with the tools, which clamp or
    # answer with their own, richer message.
    lenient = unknown == "hint"
    if not lenient and isinstance(schema.get("enum"), list) and schema["enum"]:
        if value not in schema["enum"]:
            return (f"{path}: must be one of "
                    f"{json.dumps(schema['enum'])}, got "
                    f"{json.dumps(value, default=str)}")
    want = schema.get("type")
    want_list = isinstance(want, list)
    # A string that begins the object/array the schema demands but dies
    # mid-way is a call cut off by the output limit, not a type mistake:
    # the cut lands wherever the limit bites, so this is checked below the
    # root too (the root has its own, earlier check in check()). Reporting
    # a bare type error here invited an identical resend (field reports
    # 2026-11-02: 'options: expected array (array of object), got string').
    if isinstance(value, str) and not want_list \
            and want in ("object", "array") and _looks_truncated(value):
        return (f"{path}: the JSON for this field was cut off -- likely the "
                "output limit; send a smaller call or a shorter value for "
                "this field")
    if want_list:
        if not any(_matches_type(value, w) for w in want):
            return (f"{path}: expected {'|'.join(want)} "
                    f"({_describe(schema)}), got {_type_name(value)}")
    elif want and not _matches_type(value, want):
        return (f"{path}: expected {want} ({_describe(schema)}), "
                f"got {_type_name(value)}: "
                f"{json.dumps(value, default=str)[:120]}")
    if isinstance(value, dict):
        return _check_object(value, schema, path, repairs, unknown)
    if isinstance(value, list):
        return _check_array(value, schema, path, repairs, unknown)
    for bound, op in (() if lenient else (("minimum", ">="), ("maximum", "<="))):
        if bound in schema and isinstance(value, (int, float)) \
                and not isinstance(value, bool):
            if op == ">=" and value < schema[bound]:
                return f"{path}: must be >= {schema[bound]}, got {value}"
            if op == "<=" and value > schema[bound]:
                return f"{path}: must be <= {schema[bound]}, got {value}"
    return None


#: How many calls one turn may answer with a malformed-call error before
#: the round ends with what the turn has already produced. Three is the
#: number the loop's own identical-error abort uses
#: (``api_client._CONSECUTIVE_FAIL_LIMIT``), so a malformed call and an
#: identical refusal cost the same.
MAX_MALFORMED_CALLS = 3


@dataclass
class ParsedArgs:
    """A lenient read of one call's argument TEXT.

    ``ok`` says the text could be read as a JSON value at all. ``repairs``
    names every structural change made (never a value: see
    :func:`parse_arguments`), ``cut_off`` says the text stopped mid-value
    and the incomplete tail was dropped, and ``detail`` names the field
    whose value was lost so the answer can say which one.
    """

    ok: bool
    value: Any = None
    repairs: list[str] = field(default_factory=list)
    cut_off: bool = False
    detail: str = ""


_ESCAPES = {
    "\n": "\\n", "\r": "\\r", "\t": "\\t", "\b": "\\b", "\f": "\\f",
}

#: Python spellings a model writes inside tool arguments (it is a Python
#: model, after all). Each maps to the JSON token for the SAME value.
_PY_LITERALS = {"True": "true", "False": "false", "None": "null"}


def _word_here(text: str, i: int) -> bool:
    """True when ``text[i:]`` starts a bare word, not the tail of one.

    ``{"ok": True}`` yes; a ``True`` inside a string never reaches here,
    and ``return_value`` must not lose the ``True`` in its middle.
    """
    if i and (text[i - 1].isalnum() or text[i - 1] == "_"):
        return False
    return True


def parse_arguments(text: str) -> ParsedArgs:
    """Read a weak model's argument text, repairing STRUCTURE only.

    Three shapes are repaired, each recorded in ``repairs``:

    * a raw control character inside a string (a real newline where the
      model wrote multi-line content) becomes its JSON escape;
    * a trailing comma before a closing ``}``/``]`` is dropped;
    * an object or array that stops mid-way is closed, string-aware: the
      scanner knows whether the cursor sits inside a string, so a brace in
      the content never closes the call.

    Nothing else is touched, and NO VALUE IS GUESSED. An incomplete value
    at the cut is DROPPED, not finished -- guessing that ``"content": "im``
    meant ``"import csv"`` would run the call with content nobody sent,
    which is the defect this module exists to stop. Dropping is visible
    instead: ``cut_off`` and ``detail`` tell the caller which field lost
    its tail, and the call is then answered with the missing-field error
    naming that field rather than executed.

    A naive regex for the trailing comma is not safe: on
    ``{"a": "x,}"}`` it edits the VALUE. Hence one scanner with a string
    state, and no second copy of this logic anywhere else.
    """
    if not isinstance(text, str) or not text.strip():
        return ParsedArgs(False)
    text = text.strip()
    if text.startswith("```"):
        # A fenced block: the model wrapped its JSON the way chat answers
        # wrap code. Only the envelope goes; the content is untouched.
        text = text.strip("`").strip()
        if text[:4].lower() == "json":
            text = text[4:].strip()
    stack: list[str] = []          # open "{" / "["
    buf: list[str] = []
    repairs: list[str] = []
    i = 0
    quote = ""
    escaped = False
    while i < len(text):
        ch = text[i]
        if quote:
            if escaped:
                buf.append(ch)
                escaped = False
            elif ch == "\\":
                buf.append(ch)
                escaped = True
            elif ch == quote:
                buf.append('"')
                quote = ""
            elif ch == '"' and quote == "'":
                buf.append("\\\"")   # a double quote inside '...' 
            elif ord(ch) < 0x20:
                buf.append(_ESCAPES.get(ch, "\\u%04x" % ord(ch)))
                repairs.append("control character escaped")
            else:
                buf.append(ch)
            i += 1
            continue
        if ch in "\"'":
            quote = ch
            buf.append('"')          # 'text' -> "text": same value, parses
            i += 1
            continue
        if ch in "{[":
            stack.append(ch)
        elif ch in "}]":
            if stack:
                stack.pop()
                buf.append(ch)
                i += 1
                if not stack and text[i:].strip():
                    # The top-level call is COMPLETE and text follows:
                    # trailing junk ("} of the file is below") or a second
                    # call in one blob. The first complete object is what
                    # the model started to send, so the rest is dropped --
                    # visibly, as a recorded repair.
                    repairs.append("trailing text after the call dropped")
                    break
                continue
        elif ch in "TFN" and _word_here(text, i):
            for word, canon in _PY_LITERALS.items():
                if text.startswith(word, i):
                    buf.append(canon)
                    repairs.append(f"{word} -> {canon}")
                    i += len(word)
                    break
            else:
                buf.append(ch)
                i += 1
            continue
        elif ch == ",":
            j = i + 1
            while j < len(text) and text[j] in " \t\r\n":
                j += 1
            if j < len(text) and text[j] in "}]":
                repairs.append("trailing comma dropped")
                i += 1
                continue
        buf.append(ch)
        i += 1

    cut_off = False
    detail = ""
    if quote or stack:
        # The text stopped mid-value. Recover by cutting at the last point
        # where every value was complete and closing what is still open:
        # a half-written value is DROPPED, never completed, so no field
        # carries content the model did not send.
        recovered, _dropped, detail = _recover_truncated(
            "".join(buf), quote, stack)
        if recovered is None:
            return ParsedArgs(False, detail="arguments were cut off")
        # Any text that stopped with a bracket still open is cut off: the
        # last value before the cut may itself be short (``{"n": 12`` of
        # 120, ``["a.py", "b.py"`` of a longer list), and nothing in the
        # text says it is not.
        cut_off = True
        repairs.append("closing brackets added after the cut")
        try:
            value = json.loads(recovered)
        except (json.JSONDecodeError, ValueError) as exc:
            return ParsedArgs(False, detail=str(exc)[:160])
        return ParsedArgs(True, value, repairs, cut_off, detail)

    try:
        value = json.loads("".join(buf))
    except (json.JSONDecodeError, ValueError):
        value = _literal_fallback("".join(buf))
        if value is None:
            return ParsedArgs(False, detail="unreadable arguments")
    return ParsedArgs(True, value, repairs)


def _literal_fallback(text: str) -> Any:
    """Python's own literal grammar, the LAST reading of a repaired blob.

    Covers what JSON syntax cannot express but a model writes anyway:
    ``{"note": "it's fine"}`` -- an apostrophe whose escape is valid
    Python, invalid JSON. Exact syntax, not a guess: ast.literal_eval
    only accepts literals, never a name or a call. This is the fallback
    ``api_client._repair_json_args`` already had; keeping it here is what
    lets that parser be removed rather than maintained beside this one.
    """
    import ast
    try:
        val = ast.literal_eval(text)
    except (ValueError, TypeError, SyntaxError, MemoryError,
            RecursionError):
        return None
    if isinstance(val, dict):
        return {str(k): v for k, v in val.items()}
    return val if isinstance(val, list) else None


#: How many cut points a recovery tries before giving up. Deeply nested
#: calls rarely need more than two, and the bound keeps a pathological
#: blob from costing O(n^2) on every round of a turn.
_MAX_CUT_TRIES = 12


def _scan_cuts(text: str) -> list[tuple[int, str]]:
    """Cut points where every value so far is complete, earliest first.

    Each entry is ``(index, brackets_to_close)``: the text up to ``index``
    plus those closing brackets is valid JSON. A point is recorded at
    every comma and every closing bracket outside a string, so a cut there
    always lands between complete values -- never inside one.
    """
    cuts: list[tuple[int, str]] = []
    open_stack: list[str] = []
    in_str = ""
    esc = False
    for k, ch in enumerate(text):
        if in_str:
            if esc:
                esc = False
            elif ch == "\\":
                esc = True
            elif ch == in_str:
                in_str = ""
            continue
        if ch in "\"'":
            in_str = ch
            continue
        if ch in "{[":
            open_stack.append("}" if ch == "{" else "]")
        elif ch in "}]":
            if open_stack:
                open_stack.pop()
            cuts.append((k, "".join(reversed(open_stack))))
        elif ch == ",":
            cuts.append((k, "".join(reversed(open_stack))))
    # Cuts are recorded only outside strings, so a text that ends inside
    # an open string simply has no usable point after the string began --
    # the recovery drops the unfinished value by choosing an earlier cut.
    cuts.append((len(text), "".join(reversed(open_stack))))
    return cuts


def _lost_key(text: str, start: int) -> str:
    """The field whose value sits after the cut, if the suffix names one.

    ``{"a": 1, "content": "imp`` cut before the comma leaves
    ``"content": "imp`` behind: naming ``content`` is what turns a
    "malformed JSON" shrug into "re-send content in smaller parts".
    """
    tail = text[start:]
    m = re.search(r"['\"]([^'\"]{1,80})['\"]\s*:", tail)
    return m.group(1) if m else ""


def _recover_truncated(text: str, quote: str,
                       stack: list[str]) -> tuple[Optional[str], bool, str]:
    # ``quote``/``stack`` document the caller's state; the cut scan
    # re-derives the structure itself, string-aware, so it stands alone.
    """Close a truncated call at the last complete-value boundary.

    Returns ``(json_text_or_None, dropped_anything, lost_field)``. Tries
    the latest cut first so the most arguments survive; an empty result
    (nothing complete at all) reports failure instead of handing back
    ``{}`` -- dispatching on defaults after a cut is the failure this
    module names as the worst a scientific tool can produce.
    """
    del quote, stack
    cuts = _scan_cuts(text)
    lost = ""
    for index, closers in reversed(cuts[-_MAX_CUT_TRIES:]):
        head = text[:index].rstrip().rstrip(",").rstrip()
        if not head:
            continue
        candidate = head + closers
        try:
            parsed = json.loads(candidate)
        except (json.JSONDecodeError, ValueError):
            continue
        if isinstance(parsed, dict) and not parsed:
            continue
        if isinstance(parsed, list) and not parsed:
            continue
        lost = _lost_key(text, index)
        return candidate, index < len(text), lost
    return None, True, ""


@dataclass
class NameRepair:
    """The outcome of matching a call's tool name against a known set.

    ``name`` is the name to run (equal to the one sent when nothing
    matched), ``renamed`` says a rename happened, ``reason`` is the
    tool-role error to answer with instead, and ``close`` lists the names
    that were nearly there -- what the model needs to re-send.
    """

    name: str
    renamed: bool = False
    reason: str = ""
    close: list[str] = field(default_factory=list)


def _name_key(name: str) -> str:
    """A name compared without namespace, case or separator spelling."""
    bare = str(name or "").strip().rsplit("__", 1)[-1].strip()
    return re.sub(r"[-\s]+", "_", bare.lower())


def _ratio(a: str, b: str) -> float:
    return difflib.SequenceMatcher(None, a, b).ratio()


#: How close a name must be to the one on the surface before this module
#: will RUN under the surface name instead of the sent one. Deliberately
#: far above the 0.5-0.6 bar the advisory hinters use (``action_grounding
#: ._TOOL_CUTOFF``, ``_suggestion``): those only print a suggestion, this
#: one executes. Measured against the real 107-name surface, a 0.6 bar
#: renames ``delete_calc_folder`` to ``get_calc_info`` -- a refusal
#: laundered into a different tool -- while a genuine single-character
#: typo (``read_secion`` 0.909, ``bash_kil`` 0.941) clears 0.8 with room
#: over the runner-up. 0.8 + a 0.1 margin keeps the typo and kills the
#: synonym.
_NAME_CUTOFF = 0.8
_NAME_MARGIN = 0.1


def resolve_tool_name(name: str, known: Any) -> NameRepair:
    """Map an unknown tool name to the nearest advertised one, or refuse.

    ``known`` is the set of names the caller may actually run -- the
    advertised surface, never a superset: resolving within it cannot widen
    what a call is allowed to do, so this runs BEFORE the permission gate
    and the gate still sees the name that will be executed.

    A rename happens ONLY when it is unambiguous: the winner clears
    ``_NAME_CUTOFF`` and is clearly ahead of the runner-up. Two names in
    one keystroke of what was sent (``edit_sheet`` / ``edit_file``, or
    ``bash`` vs ``bash_kill`` for ``bash_kil``) is a coin toss, and the
    coin toss is refused with both close names in the error -- the model
    picks in one round, instead of the wrong tool running.

    Case and separator variants (``Read-File``, ``READ_FILE``,
    ``mcp__ns__read_file``) are exact matches after normalisation, not
    guesses, so they are renamed.
    """
    sent = str(name or "")
    if not sent.strip():
        return NameRepair(sent, reason="the tool name is empty")
    pool = {n: _name_key(n) for n in (known or ()) if isinstance(n, str) and n}
    key = _name_key(sent)
    exact = sorted(n for n, k in pool.items() if k == key)
    if exact:
        # The SAME name in another spelling (case, separator, namespace
        # prefix) -- an exact match after normalisation, not a guess. A
        # canonical known name lands here too and is returned unchanged.
        winner = exact[0]
        return NameRepair(winner, renamed=(winner != sent),
                          close=sorted(exact))
    ranked = sorted(pool, key=lambda n: (-_ratio(key, pool[n]), n))
    close = [n for n in ranked if _ratio(key, pool[n]) >= _NAME_CUTOFF]
    if not close:
        # Nothing clears the cutoff: naming the three least-distant names
        # would present UNRELATED tools as candidates -- a guess wearing a
        # list. The reason says what it knows: this name is not one.
        return NameRepair(sent, reason=(f"no tool named '{sent}' is "
                                        "advertised; the call was not run"))
    best = _ratio(key, pool[close[0]])
    runner = _ratio(key, pool[close[1]]) if len(close) > 1 else 0.0
    if len(close) > 1 and runner >= best - _NAME_MARGIN:
        return NameRepair(
            sent, reason=(f"no tool named '{sent}' matches one name "
                          f"unambiguously -- the call could mean "
                          f"{', '.join(repr(n) for n in close[:3])}. Name "
                          "one of them exactly; the call was not run."),
            close=close[:3])
    winner = close[0]
    return NameRepair(winner, renamed=(winner != sent), close=close[:3])


def describe_strikes(count: int, last_reason: str) -> str:
    """The text ending a round that keeps receiving malformed calls.

    After ``MAX_MALFORMED_CALLS`` the turn stops retrying and hands back
    what it has: the model is told the count and the last reason, so the
    partial result is explainable rather than a silent give-up.
    """
    return (f"{count} malformed tool calls in this turn (the limit is "
            f"{MAX_MALFORMED_CALLS}); the round ends here with the results "
            f"already produced instead of another retry. Last reason: "
            f"{(last_reason or '')[:200]}")


#: Per-turn malformed-call counters, keyed by the turn key the caller
#: already carries (``permissions.step_turn_key``). Bounded: the oldest
#: entry leaves when a new turn would exceed ``_STRIKE_ROOM``, so a
#: long-lived dashboard kernel cannot accumulate one entry per session.
_strikes: "dict[str, int]" = {}
_STRIKE_ROOM = 64


def record_malformed_call(turn_key: str, reason: str) -> int:
    """Count one malformed call for this turn; return the new count.

    The count is what the caller turns into the strike error: at
    ``MAX_MALFORMED_CALLS`` the answer stops being "fix this call" and
    becomes :func:`describe_strikes`. An empty turn key counts against a
    shared bucket -- a caller with no turn identity still gets the cap,
    never the silence of an untracked call.
    """
    key = str(turn_key or "")
    if key not in _strikes and len(_strikes) >= _STRIKE_ROOM:
        oldest = next(iter(_strikes))
        _strikes.pop(oldest, None)
    _strikes[key] = _strikes.get(key, 0) + 1
    return _strikes[key]


def malformed_call_count(turn_key: str) -> int:
    """How many malformed calls this turn has answered so far."""
    return _strikes.get(str(turn_key or ""), 0)


def reset_malformed_calls(turn_key: str = "") -> None:
    """Clear one turn's strikes (empty key: every turn's)."""
    if turn_key:
        _strikes.pop(str(turn_key), None)
    else:
        _strikes.clear()


def _advertised_names() -> list[str]:
    """The tool names this agent can actually run, read from the product.

    Imported lazily: api_client imports this module at its top, so the
    reverse import here must stay inside the function (a module-level one
    would be an import-time cycle). Nothing is copied -- a second list
    would drift from the one the gate applies. On any failure the answer
    is the empty list, and an empty known-set means NO rename happens
    (fail closed, exactly like action_grounding.check's None handling).
    """
    try:
        from . import api_client as _ac
    except Exception:
        return []
    names: set[str] = set()
    for attr in ("_WRITE_TOOL_NAMES", "_DELFIN_ONLY_TOOL_NAMES",
                 "_SWARM_LEAD_TOOL_NAMES"):
        names |= {str(n) for n in getattr(_ac, attr, ()) or ()}
    for t in getattr(_ac, "_DOC_TOOLS_OPENAI", ()) or ():
        n = t.get("name") or (t.get("function") or {}).get("name") or ""
        if n:
            names.add(str(n))
    names.discard("")
    return sorted(names)


def repair_call_shape(name: object, arguments: object, permissions: Any = None,
                      known: Optional[list[str]] = None, *,
                      rename: bool = True
                      ) -> tuple[object, object, Optional[str]]:
    """Bring one incoming call to the shape the dispatcher can read.

    Returns ``(name, arguments, error_json_or_None)``. The executor's
    public entry calls this BEFORE the permission gate, so a repaired
    call still passes every gate below it -- under the name that will
    actually run, never a name a gate has not seen -- and an unresolved
    call is answered with a tool-role error that reaches no gate at all.

    Three things happen here, and only here:

    * arguments that arrived as one string are read by
      :func:`parse_arguments`: near-JSON becomes a dict, a call that
      lost its tail names the field it lost;
    * a tool name no gate knows is renamed by :func:`resolve_tool_name`
      only when exactly one advertised name is unambiguously closest.
      ``mcp__`` names are never renamed: their prefix IS their routing,
      and rewriting one would send an MCP call down the native path;
    * every refusal counts against the turn: at
      ``MAX_MALFORMED_CALLS`` the answer becomes :func:`describe_strikes`
      -- "stop retrying, finish with what you have" -- instead of a
      fourth nitpick of the same kind.

    A call whose arguments are already a dict and whose name is known
    passes through untouched: this is a repair, not a toll.
    """
    sent_name = name if isinstance(name, str) else str(name or "")
    turn_key = str(getattr(permissions, "step_turn_key", "") or "")
    if isinstance(arguments, str):
        parsed = parse_arguments(arguments)
        if parsed.ok and parsed.cut_off:
            # A call that lost a value is refused even though the rest
            # parsed: executing {"path": ...} for a write_file whose
            # content was cut away would create a truncated file that
            # reads as complete. cut_off BEFORE the dict check on
            # purpose -- the repaired prefix is not permission to run.
            return sent_name, arguments, _shape_refusal(
                turn_key,
                f"the arguments for '{sent_name}' were cut off at the "
                f"output limit"
                + (f": the field '{parsed.detail}' lost its value"
                   if parsed.detail else "")
                + "; send a smaller call")
        elif parsed.ok and isinstance(parsed.value, dict):
            arguments = parsed.value
        elif parsed.ok:
            # Readable JSON, just not a call: "[1,2]" or "\"text\"" as
            # the whole arguments blob.
            return sent_name, arguments, _shape_refusal(
                turn_key,
                f"the arguments for '{sent_name}' must be a JSON object "
                f"of fields, not {type(parsed.value).__name__}")
        else:
            return sent_name, arguments, _shape_refusal(
                turn_key,
                f"the arguments for '{sent_name}' are not readable JSON; "
                "send the fields as one JSON object")
    if not isinstance(arguments, dict):
        return sent_name, arguments, _shape_refusal(
            turn_key,
            f"the arguments for '{sent_name}' must be a JSON object of "
            f"fields, not {type(arguments).__name__}")
    if sent_name.startswith("mcp__") or not rename:
        # ``rename=False`` is the untrusted-program path (Code Mode): its
        # allow-list is an EXACT membership test on purpose, and a fuzzy
        # rename would launder a refused name into an allowed one. The
        # name passes through byte for byte; only the arguments were
        # repaired, and the caller's own list decides what may run.
        return sent_name, arguments, None
    repair = resolve_tool_name(sent_name, known if known is not None
                               else _advertised_names())
    if repair.reason and repair.close:
        # Names were CLOSE but not choosable: refusing names them, and
        # no tool would have run under the sent name anyway -- the
        # dispatcher's own answer for an unknown name is an error too.
        return sent_name, arguments, _shape_refusal(turn_key, repair.reason)
    # Nothing was close at all (or the name is known): pass through
    # unchanged. Whether the name resolves is the dispatcher's question
    # to answer, not this repair's -- refusing names an incomplete
    # collection knows nothing about would refuse calls that work today.
    return repair.name, arguments, None


def _shape_refusal(turn_key: str, reason: str) -> str:
    """A tool-role error for one malformed call, strike-counted.

    The count comes FIRST in the text at the cap on purpose: an answer
    that keeps repeating "fix your JSON" is what the model keeps doing;
    the strike text is the only message that ends the retry loop.

    Counting requires a real turn key. A caller with no turn identity
    (a direct execute with no permissions) gets the precise refusal
    every time and never the strike text -- without a turn there is no
    round to end, and a shared counter in a long-lived kernel would end
    rounds that were never started together.
    """
    if turn_key:
        count = record_malformed_call(turn_key, reason)
        if count >= MAX_MALFORMED_CALLS:
            reason = describe_strikes(count, reason)
    return json.dumps({"error": reason + ". The call was not run."},
                      ensure_ascii=False)


def check(schema: dict, args: Any, *, unknown: str = "refuse") -> Result:
    """Check ``args`` against a tool's parameter ``schema``.

    ``unknown="refuse"`` rejects any field the schema does not name.
    ``unknown="hint"`` is the executor's lenient mode: extra fields pass
    (named only when a required field is missing -- where "did you mean
    'path'?" is the useful half of the message), and value limits (enum,
    minimum/maximum) are left to the tools, which clamp or answer with
    their own, richer message. What stays: required fields, types and
    shapes, the safe repairs, cut-off JSON. Refusing a call that works
    today would be a regression, not a check.

    ``args`` is the arguments object as the caller received it -- a
    dict for every tool here, but a non-dict is reported, not crashed
    on. The returned ``args`` carries every applied repair; when ``ok``
    is False the caller must NOT execute the tool but answer with
    ``error_text``.
    """
    if isinstance(args, str):
        # The whole argument blob arrived as one JSON string: repair it
        # leniently (fences, trailing commas, control characters, cut-off
        # tails -- see parse_arguments), but a call that lost its tail
        # stays refused: it carries less than the model meant to send.
        parsed = parse_arguments(args)
        if parsed.ok and parsed.cut_off:
            return Result(
                False, args,
                "arguments were cut off -- likely the output limit"
                + (f"; the field '{parsed.detail}' lost its value"
                   if parsed.detail else "")
                + "; send a smaller edit")
        if not parsed.ok:
            if _looks_truncated(args):
                return Result(
                    False, args,
                    "arguments were cut off -- likely the output limit; "
                    "send a smaller edit")
            return Result(False, args,
                          "arguments must be a JSON object, not a bare "
                          "string; send the fields as a JSON object")
        args = parsed.value
        if not isinstance(args, dict):
            return Result(False, args,
                          "arguments must be a JSON object of fields, "
                          f"got {_type_name(args)}")
    repairs: list[str] = []
    if not isinstance(args, dict):
        return Result(False, args,
                      "arguments must be a JSON object of fields, got "
                      f"{_type_name(args)}")
    root = schema if schema.get("type") == "object" or "properties" in schema \
        else {"type": "object", "properties": {}}
    err = _check_object(args, root, "", repairs, unknown)
    if err:
        return Result(False, args, err)
    # Pre-run numeric provenance trace (BEFORE the tool runs): every
    # numeric argument is traced to an observed or registered value --
    # a tool result this turn, or a registered setting. A value no
    # witness answers for is FLAGGED (default), or refused when the
    # mode setting says so. The post-hoc answer scan is unchanged.
    flags = _numeric_trace_flags(args)
    if flags and _trace_mode() == "refuse":
        return Result(False, args,
                      "untraced numeric arguments -- " + "; ".join(flags)
                      + ". The call was not run: trace each value to a "
                      "tool result, the person's request or a setting.")
    return Result(True, args, None, repairs, numeric_flags=flags)


def _numeric_trace_flags(args: Any) -> list[str]:
    """Flag lines for every numeric argument no witness answers for."""
    try:
        from .numeric_trace import trace_value, walk_numeric_args
    except Exception:  # FAIL CLOSED: an unavailable trace flags, not passes
        return ["(trace unavailable; numeric values untraced)"]
    flags: list[str] = []
    try:
        for path in walk_numeric_args(args):
            witness = trace_value(path, _leaf_value(args, path))
            if witness is None:
                flags.append(f"{path}: untraced numeric value")
    except Exception:
        flags.append("(trace failed; numeric values untraced)")
    return flags


def _trace_mode() -> str:
    """FLAG (default) or REFUSE, from DELFIN_NUMERIC_TRACE_MODE."""
    try:
        import os
        from .numeric_trace import _TRACE_MODE_ENV
        return os.environ.get(_TRACE_MODE_ENV, "flag").strip().lower()
    except Exception:
        return "flag"


def _leaf_value(args: Any, path: str) -> Any:
    """The value at a dotted ``walk_numeric_args`` path (never raises)."""
    try:
        node: Any = args
        for part in path.replace("]", "").replace("[", ".").split("."):
            if isinstance(node, list):
                node = node[int(part)]
            elif isinstance(node, dict):
                node = node[part]
            else:
                return None
        return node
    except Exception:
        return None

