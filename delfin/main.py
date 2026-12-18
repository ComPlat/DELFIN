"""DELFIN main entry point."""
# noinspection PyUnresolvedReferences
from .cli import main

"""
Please start this file only as a module with:
python -m delfin
or install delfin via "pip install -e ." and run:
delfin
"""

if __name__ == "__main__":
    import sys

    sys.exit(main())