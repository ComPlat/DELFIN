"""The dispatch surfacing patch (scratch/api_client.patch) reaches the
model: numeric flags computed by ``tool_args.check`` ride on the call's
arguments, where the journal and the model read them.

RED until a person applies scratch/api_client.patch -- the self-mod
guard protects delfin/agent/api_client.py (at its size ratchet, 38540
lines), so the patch is applied by hand and this test proves the
surfacing afterwards. On the unpatched tree the assertion below fails
for exactly this reason: the flags are computed and then dropped.
"""

import json

from delfin.agent.api_client import _malformed_arguments


def test_dispatch_surfaces_numeric_flags_to_the_call_record():
    arguments = {"path": "settings.dat", "content": "multiplicity=6\n",
                 "retry": 3}
    # A shape-clean call under the executor's lenient mode: the extra
    # numeric field passes shape (hint) and the pre-run trace flags it.
    error = _malformed_arguments("write_file", arguments)
    assert error is None, "shape-clean call must not be refused"
    # The patch's own change: the flags reach the call record.
    assert "numeric_flags" in arguments, (
        "numeric flags were computed by the trace but dropped: the "
        "dispatch never surfaced them -- apply scratch/api_client.patch")
    assert any("retry" in f for f in arguments["numeric_flags"])
    # And they are JSON-safe: the journal reads them from the record.
    json.dumps(arguments["numeric_flags"])
