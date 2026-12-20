"""Mutation-killing tests for the refusal branches of
``delfin/agent/egress_keys.provision`` — one test per refusal, asserting the
exact branch (message fragment) the mutant would flip.

The land gate measures the change by mutating the decisive lines one at a
time: a mutant survives when no test fails. These tests exist so that
removing any ``raise`` in ``provision``, flipping its comparisons or
negating its conditions is noticed. They drive the real component (the
registered module state is inspected through its public helpers after the
call), and each is red on origin/main for the reason that ``egress_keys``
does not exist there (module absent)."""

import pytest

try:
    from delfin.agent import egress_keys as EK
except ImportError:  # origin/main: the module does not exist there.
    EK = None


@pytest.fixture(autouse=True)
def _clean_registry():
    """A fresh registry per test: no test sees another test's stand-ins."""
    if EK is None:
        yield
        return
    EK._BY_STANDIN.clear()
    EK._STANDIN_BY_NAME.clear()
    EK._UNAVAILABLE_NOTED.clear()
    yield
    EK._BY_STANDIN.clear()
    EK._STANDIN_BY_NAME.clear()
    EK._UNAVAILABLE_NOTED.clear()


GOOD_URL = "https://acme.example.internal/v1"


def test_a_bad_credential_name_is_refused():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    with pytest.raises(ValueError, match="not a credential name"):
        EK.provision("1-BAD-NAME", "avalue-of-8b", GOOD_URL)
    with pytest.raises(ValueError, match="not a credential name"):
        EK.provision("", "avalue-of-8b", GOOD_URL)


def test_a_short_value_is_refused():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on "
                          "origin/main; the refusal is untestable there")
    for short in ("", "short", "1234567"):
        with pytest.raises(ValueError, match="empty or too short"):
            EK.provision("ACME_TOKEN", short, GOOD_URL)
    # The boundary both sides: exactly 8 stands in, exactly 7 is refused —
    # flipping the comparison (< to >=, or < to >) is noticed.
    eight = EK.provision("ACME_TOKEN", "12345678", GOOD_URL)
    assert EK._BY_STANDIN[eight].value == "12345678"
    with pytest.raises(ValueError, match="empty or too short"):
        EK.provision("ACME_TOKEN_2", "1234567", GOOD_URL)


def test_a_form_that_splices_more_than_once_is_refused():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    with pytest.raises(ValueError, match="exactly once"):
        EK.provision("ACME_TOKEN", "avalue-of-8b", GOOD_URL,
                     form="Bearer {} {}")
    with pytest.raises(ValueError, match="exactly once"):
        EK.provision("ACME_TOKEN", "avalue-of-8b", GOOD_URL, form="{}{}")


def test_a_form_with_an_unbalanced_brace_is_refused():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    # "Bearer {}}" is legal (the trailing brace is a literal); an escaped
    # field like "Bearer {{}}" splices nothing, which the brace check refuses.
    with pytest.raises(ValueError, match="brace"):
        EK.provision("ACME_TOKEN", "avalue-of-8b", GOOD_URL,
                     form="Bearer {{}}")


def test_a_url_without_a_bindable_host_is_refused():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    for bad in ("", "not a url", "https:///path"):
        with pytest.raises(ValueError, match="names no host"):
            EK.provision("ACME_TOKEN", "avalue-of-8b", bad)


def test_a_localhost_binding_is_refused():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    for bad in ("https://localhost/v1", "https://api.localhost/v1"):
        with pytest.raises(ValueError, match="bound to the machine itself"):
            EK.provision("ACME_TOKEN", "avalue-of-8b", bad)


def test_an_address_host_is_refused():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    for bad in ("https://127.0.0.1/v1", "https://10.0.0.7/v1"):
        with pytest.raises(ValueError, match="bound to the address"):
            EK.provision("ACME_TOKEN", "avalue-of-8b", bad)
    # "::1" carries colons, which the host grammar refuses first — a
    # different refusal, still a refusal.
    with pytest.raises(ValueError, match="names no host"):
        EK.provision("ACME_TOKEN", "avalue-of-8b", "https://[::1]/v1")


def test_an_empty_header_name_takes_the_default():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    rec = EK.provision("ACME_TOKEN", "avalue-of-8b", GOOD_URL, header="   ")
    assert EK._BY_STANDIN[rec].header == "Authorization"


def test_an_unusable_header_name_is_refused():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    for bad in ("bad/header", "header,name", "header;name"):
        with pytest.raises(ValueError, match="not a header name"):
            EK.provision("ACME_TOKEN", "avalue-of-8b", GOOD_URL,
                         header=bad)


def test_reregistering_a_name_for_another_value_is_refused():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    first = EK.provision("ACME_TOKEN", "avalue-of-8b", GOOD_URL)
    with pytest.raises(ValueError, match="already stands for another value"):
        EK.provision("ACME_TOKEN", "another-value-8b", GOOD_URL)
    assert EK._STANDIN_BY_NAME["ACME_TOKEN"] == first


def test_reregistering_a_name_for_the_same_value_returns_the_standin():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    first = EK.provision("ACME_TOKEN", "avalue-of-8b", GOOD_URL)
    again = EK.provision("ACME_TOKEN", "avalue-of-8b", GOOD_URL)
    assert again == first


def test_the_registry_cap_is_refused_not_silent():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    EK._BY_STANDIN.clear()
    EK._STANDIN_BY_NAME.clear()
    EK._MAX_SUBSTITUTED = 2
    try:
        a = EK.provision("A_TOKEN", "avalue-of-8b", GOOD_URL)
        b = EK.provision("B_TOKEN", "avalue-of-8b", GOOD_URL)
        assert a != b
        with pytest.raises(ValueError, match="registry is full"):
            EK.provision("C_TOKEN", "avalue-of-8b", GOOD_URL)
    finally:
        EK._MAX_SUBSTITUTED = 64


def test_a_standin_is_bound_to_the_host_it_was_registered_for():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    rec_standin = EK.provision("ACME_TOKEN", "avalue-of-8b",
                               "https://acme.example.internal/v1")
    rec = EK.credential_for(rec_standin, "acme.example.internal")
    assert rec is not None
    assert rec.host == "acme.example.internal"
    assert EK.credential_for(rec_standin, "other.example.internal") is None


def test_a_standin_string_is_recognised_without_a_registry():
    if EK is None:
        raise ImportError("delfin.agent.egress_keys does not exist on origin/main; the refusal is untestable there")
    assert EK.is_standin_value("DELFIN_KEY_" + "0" * 16)
    assert not EK.is_standin_value("bearer basic 12345678")
    assert not EK.is_standin_value("")
