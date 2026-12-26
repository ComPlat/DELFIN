"""A candidate single point from an OptTS input must not keep ``OptTS``.

IMAG displaces the saddle geometry along its imaginary mode and prices each
displaced structure at a SINGLE POINT (the default,
``IMAG_optimize_candidates = no``). Stripping the optimisation keyword from
the input's ``!`` line is done by ``_OPT_TOKEN`` — which on main matched
``OPT``, ``TIGHTOPT``, ``COPT``... but NOT ``OPTTS``. A candidate built from
the TS optimisation input — the very input IMAG is handed — therefore kept
``OptTS`` in its ``!`` line, and every "single point" whose energy drives the
downhill/window decision was actually a fresh transition-state optimisation:
the reported candidate energies no longer compared two displaced geometries
at one level.

Driven through ``eliminate_imaginary_modes`` (the product entry) with ORCA
and the displacement replaced, as in the sibling test; the assertion is on
the candidate ``.inp`` text the product path hands to ORCA.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin import imag
from delfin.imag import eliminate_imaginary_modes

_SADDLE = [0.0] * 6 + [-831.0, 1000.0, 1600.0, 1600.0, 3400.0, 3500.0]
_MINIMUM = [0.0] * 6 + [1000.0, 1100.0, 1600.0, 1600.0, 3400.0, 3500.0]
_SADDLE_ENERGY = -56.4320

# The TS-optimisation input IMAG is handed: note OptTS, not OPT.
_INPUT = """! PBE0 def2-SVP D4 RIJCOSX def2/J TightSCF OPTTS FREQ
%maxcore 1000
%pal nprocs 4 end
* xyz 0 1
N  0.000000  0.000000  0.000000
H  0.000000  0.940000  0.000000
H  0.814064 -0.470000  0.000000
H -0.814064 -0.470000  0.000000
*
"""

_ATOMS_BOHR = ("$atoms\n4\nN 14.007 0 0 0\nH 1.008 0 1.78 0\n"
               "H 1.008 1.54 -0.89 0\nH 1.008 -1.54 -0.89 0\n")


def _hess(path: Path, freqs) -> None:
    rows = "\n".join(f"{i:5d} {f:24.10f}" for i, f in enumerate(freqs))
    path.write_text(f"\n$vibrational_frequencies\n{len(freqs)}\n{rows}\n\n"
                    f"$normal_modes\n\n{_ATOMS_BOHR}")


def _out(path: Path, energy: float) -> None:
    path.write_text(f"FINAL SINGLE POINT ENERGY {energy}\n"
                    "****ORCA TERMINATED NORMALLY****\n")


class _Orca:
    """Candidate energies come from ``energy(side, attempt)``."""

    def __init__(self, home: Path, energy, rerun_freqs=_MINIMUM):
        self.home, self.energy, self.rerun_freqs = home, energy, rerun_freqs
        self.calls = []

    def __call__(self, inp, out, *, working_dir, copy_files=None, config=None):
        inp, out = Path(inp), Path(out)
        self.calls.append((inp.name, inp.read_text()))
        if inp.stem.endswith("_ref"):
            _out(out, _SADDLE_ENERGY)
            return True
        if "_imag" in inp.stem:
            side = "neg" if "_neg_" in inp.stem else "pos"
            attempt = int(inp.stem.rsplit("_a", 1)[1])
            _out(out, self.energy(side, attempt))
            return True
        _out(out, _SADDLE_ENERGY - 0.009)
        _hess(self.home / "initial.hess", self.rerun_freqs)
        (self.home / "initial.gbw").write_bytes(b"new orbitals")
        (self.home / "initial.xyz").write_text(
            "4\nnew\nN 0 0 0.1\nH 0 0.94 -0.3\nH 0.81 -0.47 -0.3\n"
            "H -0.81 -0.47 -0.3\n")
        return True


def _home(tmp_path: Path, input_text: str) -> Path:
    home = tmp_path / "calc"
    home.mkdir(parents=True)
    (home / "initial.inp").write_text(input_text)
    _out(home / "initial.out", _SADDLE_ENERGY)
    _hess(home / "initial.hess", _SADDLE)
    (home / "initial.xyz").write_text(
        "4\nsaddle\nN 0 0 0\nH 0 0.94 0\nH 0.81 -0.47 0\nH -0.81 -0.47 0\n")
    return home


@pytest.fixture
def nh3(tmp_path, monkeypatch):
    home = _home(tmp_path, _INPUT)

    def displace(hess_path, mode, max_shift):
        return {side: [("N", 0.0, 0.0, -sign * max_shift / 4),
                       ("H", 0.0, 0.94, sign * max_shift),
                       ("H", 0.814064, -0.47, sign * max_shift),
                       ("H", -0.814064, -0.47, sign * max_shift)]
                for side, sign in (("pos", 1.0), ("neg", -1.0))}

    monkeypatch.setattr(imag, "displaced_geometries", displace)
    return home


def _candidates(calls):
    """Only the displaced candidate inputs. Names look like
    ``initial_imag1_m6_neg_a0.inp``; the reference (``_ref``) and the round
    rerun (``initial.imag1.inp``, which keeps OPT FREQ on purpose) are not
    candidates."""
    return [(name, text) for name, text in calls
            if "_imag" in name and "_ref" not in name]


def _bang_lines(text: str):
    return [ln for ln in text.splitlines() if ln.lstrip().startswith("!")]


def test_a_candidate_single_point_from_an_optts_input_strips_optts(nh3):
    """The defect: with the default (no candidate optimisation) the ``.inp``
    files IMAG hands ORCA kept ``OPTTS``, so each 'single point' ran a TS
    search instead of pricing the displaced geometry where it stands."""
    energies = {("pos", 0): -56.4300, ("neg", 0): -56.4380}
    orca = _Orca(nh3, lambda side, attempt: energies[(side, 0)])
    eliminate_imaginary_modes(
        label="initial", input_path=nh3 / "initial.inp",
        output_path=nh3 / "initial.out", config={}, run_orca=orca)
    candidates = _candidates(orca.calls)
    assert candidates, "IMAG wrote no candidate input at all"
    for name, text in candidates:
        bang = _bang_lines(text)
        assert bang, f"{name}: candidate input has no ! line"
        for line in bang:
            tokens = [t.upper() for t in line.lstrip()[1:].split()]
            assert "OPTTS" not in tokens, (
                f"{name} kept OptTS: the candidate runs a TS optimisation, "
                f"not the single point the energy decision assumes: {line!r}")


def test_a_candidate_from_an_optts_input_keeps_opt_when_optimising(tmp_path,
                                                                   monkeypatch):
    """Control on the SAME input shape (red-safe both sides): with
    IMAG_optimize_candidates=yes an OptTS candidate keeps an optimisation —
    the strip must not be a blanket keyword removal."""
    home = _home(tmp_path / "opt", _INPUT)

    def displace(hess_path, mode, max_shift):
        return {side: [("N", 0.0, 0.0, -sign * max_shift / 4),
                       ("H", 0.0, 0.94, sign * max_shift),
                       ("H", 0.814064, -0.47, sign * max_shift),
                       ("H", -0.814064, -0.47, sign * max_shift)]
                for side, sign in (("pos", 1.0), ("neg", -1.0))}

    monkeypatch.setattr(imag, "displaced_geometries", displace)
    orca = _Orca(home, lambda side, attempt: -60.0)
    eliminate_imaginary_modes(
        label="initial", input_path=home / "initial.inp",
        output_path=home / "initial.out",
        config={"IMAG_optimize_candidates": "yes"}, run_orca=orca)
    candidates = _candidates(orca.calls)
    assert candidates
    for name, text in candidates:
        line = _bang_lines(text)[0]
        tokens = [t.upper() for t in line.lstrip()[1:].split()]
        assert "OPTTS" in tokens, (
            f"{name}: optimising candidates lost the OptTS keyword: {line!r}")


def test_a_plain_opt_input_still_strips_opt_for_single_points(tmp_path,
                                                              monkeypatch):
    """Control (green on main and on the branch): with a plain OPT input the
    stripping already worked — candidates carry neither OPT nor FREQ."""
    home = _home(tmp_path / "plain", _INPUT.replace("OPTTS", "OPT"))

    def displace(hess_path, mode, max_shift):
        return {side: [("N", 0.0, 0.0, -sign * max_shift / 4),
                       ("H", 0.0, 0.94, sign * max_shift),
                       ("H", 0.814064, -0.47, sign * max_shift),
                       ("H", -0.814064, -0.47, sign * max_shift)]
                for side, sign in (("pos", 1.0), ("neg", -1.0))}

    monkeypatch.setattr(imag, "displaced_geometries", displace)
    energies = {("pos", 0): -56.4300, ("neg", 0): -56.4380}
    orca = _Orca(home, lambda side, attempt: energies[(side, 0)])
    eliminate_imaginary_modes(
        label="initial", input_path=home / "initial.inp",
        output_path=home / "initial.out", config={}, run_orca=orca)
    candidates = _candidates(orca.calls)
    assert candidates
    for name, text in candidates:
        line = _bang_lines(text)[0]
        tokens = [t.upper() for t in line.lstrip()[1:].split()]
        assert "OPT" not in tokens and "FREQ" not in tokens, (
            f"{name}: single-point line kept an opt/freq token: {line!r}")
