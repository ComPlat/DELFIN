"""JAX PBE exchange proof-of-plumbing; this is NOT a new functional.

Spin-unpolarized GGA only. Differentiate energy per volume, then return
energy per electron and derivatives with respect to rho and sigma to PySCF.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

DENSITY_CUTOFF = 1e-14


@lru_cache(maxsize=64)
def pbe_exchange(mu, kappa, order=1):
    import jax
    import jax.numpy as jnp

    # Must be set before tracing: float32 is unsuitable for XC derivatives.
    jax.config.update("jax_enable_x64", True)

    def energy(rho, sigma):
        s2 = sigma / (4 * (3 * jnp.pi**2) ** (2 / 3) * rho ** (8 / 3))
        enhancement = 1 + kappa - kappa / (1 + mu * s2 / kappa)
        return -0.75 * (3 / jnp.pi) ** (1 / 3) * rho ** (4 / 3) * enhancement

    if order not in (1, 2):
        raise ValueError("Only first and second derivatives are implemented")
    hessian = jax.jit(jax.vmap(jax.hessian(energy, argnums=(0, 1))))
    evaluate = jax.jit(jax.vmap(jax.value_and_grad(energy, argnums=(0, 1))))

    def batch(rho, sigma):
        rho, sigma = np.asarray(rho, dtype=float), np.asarray(sigma, dtype=float)
        if rho.shape != sigma.shape or rho.ndim != 1:
            raise ValueError("rho and sigma must be equally sized 1D arrays")
        if not np.all(np.isfinite(rho)) or not np.all(np.isfinite(sigma)):
            raise ValueError("Nonfinite density descriptors")
        if np.any(sigma < 0):
            raise ValueError("sigma must be nonnegative")
        active = rho > DENSITY_CUTOFF
        # Do not evaluate singular expressions even on inactive branches.
        safe_rho = np.where(active, rho, 1.0)
        safe_sigma = np.where(active, sigma, 0.0)
        e, (vrho, vsigma) = evaluate(safe_rho, safe_sigma)
        values = (e, vrho, vsigma)
        if order == 2:
            h = hessian(safe_rho, safe_sigma)
            values += (h[0][0], h[0][1], h[1][1])
        return tuple(np.where(active, np.asarray(x), 0.0) for x in values)

    return batch


def callback(candidate):
    from pyscf.dft import libxc

    exchange = pbe_exchange(candidate.mu, candidate.kappa)
    second = pbe_exchange(candidate.mu, candidate.kappa, order=2)

    def eval_xc(xc_code, rho, spin=0, relativity=0, deriv=1, omega=None, verbose=None):
        if spin != 0:
            raise NotImplementedError(
                "Draft pbe_x supports restricted, closed-shell GGA only"
            )
        if deriv not in (0, 1, 2):
            raise NotImplementedError("pbe_x provides derivatives through second order")
        density = np.asarray(rho)
        sigma = np.sum(density[1:4] ** 2, axis=0)
        values = (second if deriv == 2 else exchange)(density[0], sigma)
        e, vrho, vsigma = values[:3]
        exc_c, vxc_c, fxc_c, _ = libxc.eval_xc(
            "GGA_C_PBE", rho, spin=0, deriv=max(1, deriv)
        )
        fxc = tuple(values[3 + i] + fxc_c[i] for i in range(3)) if deriv == 2 else None
        exc_x = np.divide(
            e, density[0], out=np.zeros_like(e), where=density[0] > DENSITY_CUTOFF
        )
        return (
            exc_x + exc_c,
            (vrho + vxc_c[0], vsigma + vxc_c[1], None, None) if deriv else None,
            fxc,
            None,
        )

    return eval_xc
