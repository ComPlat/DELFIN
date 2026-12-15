"""``python -m delfin.weddell <command> ...`` runs the Weddell command line (see delfin.weddell.eye)."""
from __future__ import annotations

import sys

from delfin.weddell.eye import main

if __name__ == "__main__":
    sys.exit(main())
