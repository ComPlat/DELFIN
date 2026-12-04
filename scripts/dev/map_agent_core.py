#!/usr/bin/env python3
"""Historical entry point: forwards to ``delfin-dev map``.

The mapper lives in :mod:`delfin.agent.dev_map` so that the document it
generates and the test that guards that document can reach the same
measurement; a test cannot import a file under ``scripts/``. This file is
kept because it is the path people and notes already use, and it does
nothing but hand its arguments over.

    delfin-dev map --json map.json --markdown map.md
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from delfin.agent.dev_map import main  # noqa: E402  (path set above)

if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
