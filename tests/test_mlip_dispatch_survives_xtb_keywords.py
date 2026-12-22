"""The mlip GOAT dispatch survives the new ORCA xTB keywords.

global_opt_method=XTB2/XTB1/XTB0/XTBFF/GXTB swaps the Hamiltonian in the
GOAT input line -- it is still the classic xTB GOAT, so the mlip dispatch
must leave it alone (return None).  Only ``mlip:<plugin>`` is an MLIP GOAT.
"""
import sys

sys.path.insert(0, ".")
from delfin.xtb_crest import _global_opt_mlip_choice


def test_xtb_keywords_are_not_mlip():
    for keyword in ("XTB2", "XTB1", "XTB0", "XTBFF", "GXTB"):
        assert _global_opt_mlip_choice({"global_opt_method": keyword}) is None, keyword


def test_classic_values_stay_none():
    for keyword in ("", "xtb", "none"):
        assert _global_opt_mlip_choice({"global_opt_method": keyword}) is None, keyword


def test_mlip_choice_still_dispatches():
    choice = _global_opt_mlip_choice({"global_opt_method": "mlip:uma"})
    assert choice["backend"] == "uma"
    assert choice["global_opt_method"] == "mlip:uma"


def test_unknown_backend_is_refused():
    import pytest

    with pytest.raises(ValueError):
                                _global_opt_mlip_choice({"global_opt_method": "mlip:not-a-backend"})
