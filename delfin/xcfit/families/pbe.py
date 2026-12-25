"""PBE reproduction control, not a discovered functional."""

from . import Family


def validate(parameters):
    from ..schema import fields, number

    fields(parameters, ("mu", "kappa"))
    mu = number(parameters["mu"], "mu", positive=True)
    kappa = number(parameters["kappa"], "kappa", positive=True)
    if mu > 1 or kappa > 0.804:
        raise ValueError("Draft search bounds: 0 < mu <= 1, 0 < kappa <= 0.804")
    return {"mu": mu, "kappa": kappa}


def callback(candidate):
    from ..functionals import callback as build

    return build(candidate)


FAMILY = Family(
    name="pbe_x",
    ingredients=("rho [bohr^-3]", "sigma [bohr^-8]"),
    spin=(0,),
    derivative_order=2,
    backends=("cpu",),
    constraints=(
        "uniform-density exchange limit",
        "exchange coordinate scaling",
        "1 <= F_x <= 1 + kappa for nonnegative sigma",
        "fixed PBE correlation; varying mu does not preserve all PBE conditions",
    ),
    parameter_names=("mu", "kappa"),
    expression_cost={
        "known": True,
        "parameters": 2,
        "scaling": "O(grid points)",
        "exact_exchange": False,
        "nonlocal_correlation": False,
        "exchange_divisions": 2,
        "exchange_fractional_powers": 2,
    },
    validate=validate,
    callback=callback,
)
