"""The docx report names the GOAT method from the keyword per value."""

import sys

sys.path.insert(0, ".")

from delfin.reporting.delfin_docx_report import _global_opt_method_label


def test_keyword_methods_get_their_own_names():
    assert _global_opt_method_label({"global_opt_method": "XTB2"}) == "GFN2-xTB"
    assert _global_opt_method_label({"global_opt_method": "XTB1"}) == "GFN1-xTB"
    assert _global_opt_method_label({"global_opt_method": "XTB0"}) == "GFN0-xTB"
    assert _global_opt_method_label({"global_opt_method": "XTBFF"}) == "GFN-FF"
    assert _global_opt_method_label({"global_opt_method": "GXTB"}) == "g-xTB"


def test_empty_still_reads_xTB_method():
    assert _global_opt_method_label({"global_opt_method": "",
        "xTB_method": "XTB1"}) == "GFN1-xTB"


def test_mlip_label_unchanged():
    assert "UMA" in _global_opt_method_label({"global_opt_method": "mlip:uma"})
