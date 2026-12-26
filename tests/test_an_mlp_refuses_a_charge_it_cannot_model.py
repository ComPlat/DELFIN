"""The legacy MLP factory refuses a charge or multiplicity it would drop.

Every backend factory but aimnet2 takes ``device`` + ``**kwargs``, so a
charge/mult handed to it vanished and the neutral singlet was computed.
"""

import pytest

pytest.importorskip("ase")

from delfin.mlp_tools import calculators


class _Fake:
    def __init__(self, **kw):
        self.kw = kw


@pytest.mark.parametrize("backend", ["ani2x", "mace_off", "chgnet", "m3gnet", "alignn"])
@pytest.mark.parametrize("charge,mult", [(1, 2), (-1, 1), (0, 3)])
def test_a_charge_blind_backend_refuses(backend, charge, mult):
    with pytest.raises(ValueError, match="charge or spin"):
        calculators.create_calculator(
            backend, charge=charge, mult=mult, _factory_override=_Fake)


def test_single_point_refuses_before_any_energy():
    with pytest.raises(ValueError, match="charge or spin"):
        calculators.single_point(object(), backend="ani2x", charge=1, mult=2)


@pytest.mark.parametrize("backend", ["ani2x", "mace_off", "aimnet2"])
def test_the_neutral_singlet_is_unchanged(backend):
    calc = calculators.create_calculator(backend, _factory_override=_Fake)
    assert calc.kw["charge"] == 0 and calc.kw["mult"] == 1


def test_aimnet2_receives_charge_and_mult():
    calc = calculators.create_calculator(
        "aimnet", charge=1, mult=2, _factory_override=_Fake)
    assert calc.kw["charge"] == 1 and calc.kw["mult"] == 2


def test_the_api_reports_the_refusal_not_an_energy():
    from delfin import api

    xyz = "2\n\nH 0 0 0\nH 0 0 0.74\n"
    out = api.mlp_single_point(xyz, backend="ani2x", charge=1, mult=2)
    assert out["ok"] is False
    assert "charge" in str(out)
