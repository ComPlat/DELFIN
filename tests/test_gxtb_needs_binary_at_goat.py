"""GXTB at GOAT run time: a clear error when g-xTB is not available.

The validator accepts global_opt_method=GXTB (point 2), but the run needs
the separate g-xTB build -- an ordinary xtb accepts ``--gxtb`` and silently
runs GFN2, so DELFIN looks for ``xtb-gxtb`` (find_gxtb).  When the keyword
asks for GXTB and no g-xTB binary is there, XTB_GOAT must stop with a
clear error naming the missing thing before ORCA starts.
"""
import sys

sys.path.insert(0, ".")
import pytest

from delfin.xtb_crest import XTB_GOAT


def test_gxtb_without_binary_raises(monkeypatch):
    import delfin.xtb_crest as xc
    monkeypatch.setattr(xc, "_find_gxtb_for_goat", lambda: None)
    with pytest.raises(RuntimeError, match="g-xTB"):
        XTB_GOAT(1, 0, {
            "xTB_method": "XTB2",
            "global_opt_method": "GXTB",
        })
