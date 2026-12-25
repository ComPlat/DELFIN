import pytest

from delfin.xcfit.physical import check_exchange
from delfin.xcfit.schema import Candidate


def test_unsupported_family_is_not_reported_as_passed():
    with pytest.raises(ValueError, match="pbe_x"):
        check_exchange(Candidate("pbe", "libxc"))


@pytest.mark.parametrize(
    "mu,kappa", [(0.2195149727645171, 0.804), (0.1, 0.5), (1.0, 0.804)]
)
def test_exchange_physical_probe(mu, kappa):
    pytest.importorskip("jax")
    report = check_exchange(Candidate("control", "pbe_x", mu=mu, kappa=kappa))
    assert report["status"] == "passed", report
    assert all(report["checks"].values())
