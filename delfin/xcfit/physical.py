"""Bounded numerical acceptance for the restricted PBE exchange control.

This checks exchange only, not correlation, molecular accuracy or SCF stability.
Optional JAX is imported only when the check is explicitly requested.
"""

import argparse
import json

import numpy as np

from .schema import Candidate, digest, read_json


def check_exchange(candidate):
    candidate = Candidate.parse(candidate.record())
    if candidate.family != "pbe_x":
        raise ValueError("Physical probe currently supports pbe_x only")
    from .functionals import DENSITY_CUTOFF, pbe_exchange

    evaluate = pbe_exchange(candidate.mu, candidate.kappa, order=2)
    rho = np.logspace(-10, 3, 32)
    reduced = np.array([0.0, 1e-8, 0.1, 1.0, 10.0, 1e4])
    rho = np.repeat(rho, len(reduced))
    sigma = 4 * (3 * np.pi**2) ** (2 / 3) * rho ** (8 / 3) * np.tile(reduced, 32)
    values = evaluate(rho, sigma)
    lda = -0.75 * (3 / np.pi) ** (1 / 3) * rho ** (4 / 3)
    enhancement = values[0] / lda
    uniform = evaluate(rho, np.zeros_like(rho))[0]
    scale = 2.0
    scaled = evaluate(scale**3 * rho, scale**8 * sigma)[0]
    # Central finite differences away from the density cutoff and sigma=0.
    positive = (np.tile(reduced, 32) >= 0.1) & (np.tile(reduced, 32) <= 10)
    r, s = rho[positive], sigma[positive]
    dr, ds = r * 1e-5, s * 1e-4
    vr = (evaluate(r + dr, s)[0] - evaluate(r - dr, s)[0]) / (2 * dr)
    vs = (evaluate(r, s + ds)[0] - evaluate(r, s - ds)[0]) / (2 * ds)
    inactive = evaluate(np.array([0.0, DENSITY_CUTOFF]), np.zeros(2))
    checks = {
        "finite_energy_and_first_second_derivatives": all(
            np.isfinite(v).all() for v in values
        ),
        "uniform_density_limit": np.allclose(uniform, lda, rtol=1e-12, atol=0),
        "enhancement_bounds": np.all(
            (enhancement >= 1 - 1e-12) & (enhancement <= 1 + candidate.kappa + 1e-12)
        ),
        "exchange_coordinate_scaling": np.allclose(
            scaled, scale**4 * values[0], rtol=1e-11, atol=0
        ),
        "density_derivative": np.allclose(
            vr, values[1][positive], rtol=2e-5, atol=1e-9
        ),
        "gradient_derivative": np.allclose(
            vs, values[2][positive], rtol=2e-3, atol=1e-9
        ),
        "inactive_density_finite_zero": all(
            np.array_equal(v, np.zeros(2)) for v in inactive
        ),
    }
    checks = {name: bool(value) for name, value in checks.items()}
    return {
        "schema_version": 1,
        "candidate_sha256": digest(candidate.record()),
        "status": "passed" if all(checks.values()) else "failed",
        "checks": checks,
        "sample_count": len(rho),
        "density_cutoff": DENSITY_CUTOFF,
        "scope": "Restricted PBE exchange numerical probes; not proof of exact constraints or molecular accuracy",
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate", required=True)
    args = parser.parse_args(argv)
    report = check_exchange(Candidate.parse(read_json(args.candidate)))
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if report["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
