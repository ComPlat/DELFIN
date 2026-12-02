"""CPU PySCF evaluator. Fresh calculation per species; no hidden cache."""

from __future__ import annotations

import math
import time

from .schema import Candidate


def _mean_field(mol, candidate, settings):
    from pyscf import dft

    mf = dft.UKS(mol) if mol.spin else dft.RKS(mol)
    mf.grids.level = settings.grid_level
    mf.conv_tol = settings.conv_tol
    mf.max_cycle = settings.max_cycle
    if candidate.family == "libxc":
        mf.xc = candidate.xc
    else:
        if mol.spin:
            raise ValueError("pbe_x currently supports closed-shell species only")
        from .functionals import callback

        mf.define_xc_(callback(candidate), xctype="GGA")
    return mf


def evaluate_species(species, candidate, settings):
    from pyscf import gto, lib

    previous_threads = lib.num_threads()
    start = time.perf_counter()
    try:
        lib.num_threads(settings.threads)
        mol = gto.M(
            atom=[(a[0], a[1:]) for a in species["atoms"]],
            unit="Angstrom",
            basis=settings.basis,
            charge=species["charge"],
            spin=species["spin"],
            verbose=0,
        )
        mf = _mean_field(mol, candidate, settings)
        reference_seconds = 0.0
        cycles = 0

        def count_cycle(env):
            nonlocal cycles
            cycles += 1

        if settings.mode == "scf":
            mf.callback = count_cycle
            energy = float(mf.kernel())
            converged = bool(mf.converged)
        else:
            reference = _mean_field(
                mol, Candidate("reference", "libxc", settings.reference_xc), settings
            )
            reference.callback = count_cycle
            ref_start = time.perf_counter()
            reference.kernel()
            reference_seconds = time.perf_counter() - ref_start
            if not reference.converged:
                raise RuntimeError(
                    "Reference SCF did not converge; frozen evaluation refused"
                )
            energy = float(mf.energy_tot(dm=reference.make_rdm1()))
            # A frozen evaluation does not establish candidate SCF convergence.
            converged = None
        if not math.isfinite(energy):
            raise RuntimeError("Nonfinite total energy")
        if converged is False:
            raise RuntimeError("Candidate SCF did not converge")
        return {
            "status": "ok",
            "energy_hartree": energy,
            "candidate_scf_converged": converged,
            "scf_cycles": cycles,
            "scf_cycles_for": "candidate" if settings.mode == "scf" else "reference",
            "wall_seconds": time.perf_counter() - start,
            "reference_seconds": reference_seconds,
        }
    finally:
        lib.num_threads(previous_threads)
