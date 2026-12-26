"""The dispatch surface of the numeric trace: flags ride the Result.

``tool_args.check`` computes the numeric provenance flags and attaches
them to the ``Result`` it returns (``Result.numeric_flags``) -- the same
object the dispatcher already reads for ``ok`` and ``error_text``. This
test drives ``check`` itself, the component the bundle changes, so it
measures the bundle's own surface: on a tree without the trace the
``Result`` carries no ``numeric_flags`` field and the assertions below
fail for that reason (RED on the base), and on the bundle they pass.
No patch, no line positions: the file reads nothing on disk.
"""

import json

from delfin.agent.tool_args import check, Result

SCHEMA = {"type": "object",
          "properties": {"path": {"type": "string"},
                         "content": {"type": "string"},
                         "retry": {"type": "integer"}}}


def test_dispatch_surfaces_numeric_flags_to_the_call_record():
    arguments = {"path": "settings.dat", "content": "multiplicity=6\n",
                 "retry": 3}
    # A shape-clean call under the executor's lenient mode: the extra
    # numeric field passes shape (hint) and the pre-run trace flags it
    # on the Result -- the record the dispatch already reads.
    result = check(SCHEMA, arguments, unknown="hint")
    assert isinstance(result, Result), "check returns the Result record"
    assert result.ok, "shape-clean call must not be refused"
    # The bundle's change: the flags reach the Result the dispatch reads.
    assert result.numeric_flags, (
        "numeric flags were computed by the trace but dropped: the "
        "Result must carry them where the dispatch reads them")
    assert any("retry" in f for f in result.numeric_flags)
    # And they are JSON-safe: the journal reads them from the record.
    json.dumps(result.numeric_flags)
