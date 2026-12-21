"""The GOAT input keyword per global_opt_method value, and the alias maps.

The classic values (empty, xtb, none, the template's [..|..] list) keep
today's byte-identical input with xTB_method; the ORCA keywords come
back verbatim and replace xTB_method in the GOAT magic line.
"""
from delfin.common.control_validator import (
    _as_global_opt_method,
    _as_guppy_method,
    _as_guppy_opt,
)


def test_empty_keeps_xTB_method():
    assert _as_global_opt_method("") == ""


def test_xtb_none_off_keep_xTB_method():
    for v in ("xtb", "none", "no", "off", "false", "0"):
        assert _as_global_opt_method(v) == "", v


def test_template_list_keeps_xTB_method():
    assert _as_global_opt_method("[XTB2|XTB1|XTBFF]") == ""


def test_mlip_value_unchanged():
    assert _as_global_opt_method("mlip:uma") == "mlip:uma"


def test_orca_keywords_returned_verbatim():
    for kw in ("XTB2", "XTB1", "XTB0", "XTBFF", "GXTB"):
        assert _as_global_opt_method(kw) == kw
    assert _as_global_opt_method("xtb2") == "XTB2"


def test_guppy_opt_mapping():
    assert _as_guppy_opt("held_shell") == "xtb_held_shell"
    assert _as_guppy_opt("free") == "xtb"
    assert _as_guppy_opt("none") == "none"
    assert _as_guppy_opt("") == "xtb"
    assert _as_guppy_opt("xtb_held_shell") == "xtb_held_shell"


def test_guppy_method_mapping():
    for orca, hamiltonian in [("XTB2", "gfn2"), ("XTB1", "gfn1"),
                              ("XTB0", "gfn0"), ("XTBFF", "gfnff"),
                              ("GXTB", "gxtb")]:
        assert _as_guppy_method(orca) == hamiltonian
    assert _as_guppy_method("clash") == "clash"
    assert _as_guppy_method("gfn2") == "gfn2"
    assert _as_guppy_method("") == "gfn2"
