"""Publish complete JSON artifacts without replacing an earlier result."""

import json
import os
import tempfile
from pathlib import Path


def write_report(path, report):
    path = Path(path)
    payload = json.dumps(report, indent=2, allow_nan=False) + "\n"
    fd, temporary = tempfile.mkstemp(prefix=".xcfit-", dir=path.parent)
    try:
        with os.fdopen(fd, "w") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        # Atomic publication, with exclusive creation even if two workers race.
        os.link(temporary, path)
    finally:
        os.unlink(temporary)
