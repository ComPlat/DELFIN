"""The Submit tab reads the ORCA xTB keywords as GOAT methods."""

import sys

sys.path.insert(0, ".")

from delfin.dashboard.goat_method import UNKNOWN, read_method


def _control(text):
    return "global_opt_method=" + text + "\n"


def test_validator_keywords_read_as_known_methods():
    for keyword in ("XTB2", "XTB1", "XTB0", "XTBFF", "GXTB"):
        value, raw = read_method(_control(keyword))
        assert value == keyword, keyword
        assert value != UNKNOWN
        # a known method never reaches status_html: the tab renders the
        # red line only for UNKNOWN, so read_method's value is the check.
