"""The ESP of a TDDFT-optimised excited state is drawn from its relaxed density.

User decision 2026-12-26.  Under ESD_modus=TDDFT the S1/T1 .gbw holds the
ground-state orbitals at the excited-state geometry, so ``S1.scfp`` is the
ground-state density there.  Every TDDFT gradient of ORCA 6.1.1 also stores
the relaxed excited-state density as ``<base>.cispre.<singlet|triplet>.iroot<N>``
("RELAXED CIS/TDA DENSITY POPULATION ANALYSIS ... Input electron density ...
S1.cispre.singlet.iroot1").  Measured on formaldehyde (PBE0/def2-SVP, S0,
S1 and T1 at one geometry): the S1.scfp ESP cube differs from S0's by at most
4e-4 au (SCF noise), the S1 relaxed-density cube by 0.20 au.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import delfin.reporting.esp_report as esp


def _job(folder: Path, stem: str, densities: list[str]) -> Path:
    gbw = folder / f"{stem}.gbw"
    gbw.write_bytes(b"gbw")
    # densitiesinfo is binary; the names sit in it as printable runs
    blob = b"\x00\x07".join(name.encode() for name in densities)
    (folder / f"{stem}.densitiesinfo").write_bytes(b"\x01\x00" + blob + b"\x00\xff")
    return gbw


@pytest.mark.parametrize(
    "state, densities, expected",
    [
        ("S0", ["S0.scfp", "S0.P0.tmp"], "S0.scfp"),
        ("S1", ["S1.cispre.singlet.iroot1", "S1.P0.tmp", "S1.scfp"], "S1.cispre.singlet.iroot1"),
        ("T1", ["T1.cispre.triplet.iroot1", "T1.P0.tmp", "T1.scfp"], "T1.cispre.triplet.iroot1"),
        ("S2", ["S2.cispre.singlet.iroot2", "S2.scfp"], "S2.cispre.singlet.iroot2"),
        # deltaSCF / UKS states: the orbitals are the state's own
        ("S1", ["S1.scfp", "S1.scfr"], "S1.scfp"),
        ("T1", ["T1.scfp", "T1.scfr"], "T1.scfp"),
    ],
)
def test_the_state_density_is_the_relaxed_tddft_density_when_the_job_stored_one(
        tmp_path: Path, state, densities, expected):
    gbw = _job(tmp_path, state, densities)
    assert esp._state_density_name(gbw, state) == expected


def test_s0_never_takes_an_excited_state_density(tmp_path: Path):
    gbw = _job(tmp_path, "S0", ["S0.cispre.singlet.iroot1", "S0.scfp"])
    assert esp._state_density_name(gbw, "S0") == "S0.scfp"


def test_the_cube_is_requested_for_and_named_after_that_density(tmp_path: Path, monkeypatch):
    gbw = _job(tmp_path, "S1", ["S1.cispre.singlet.iroot1", "S1.scfp"])
    (tmp_path / "S1.scfp.esp.cube").write_text("ground-state density cube", encoding="utf-8")
    sent = []

    def fake_orca_plot(gbw_path: Path, stdin: str) -> bool:
        sent.append(stdin)
        density = stdin.split("\n")[2]
        (gbw_path.parent / f"{density}.esp.cube").write_text(density, encoding="utf-8")
        return True

    monkeypatch.setattr(esp, "_orca_plot_run", fake_orca_plot)
    cube = esp._state_esp_cube(gbw, "S1")
    assert sent == ["1\n43\nS1.cispre.singlet.iroot1\n"]
    assert cube == tmp_path / "S1.cispre.singlet.iroot1.esp.cube"


@pytest.mark.parametrize(
    "state, densities, expected",
    [
        # a root switch under followiroot: two relaxed densities, which one
        # belongs to the final geometry is not known -> never guessed
        ("S1", ["S1.cispre.singlet.iroot1", "S1.cispre.singlet.iroot2", "S1.scfp"], "S1.scfp"),
        # the one relaxed density of the right multiplicity under another root
        # number is the root ORCA followed
        ("S1", ["S1.cispre.singlet.iroot2", "S1.scfp"], "S1.cispre.singlet.iroot2"),
        # the only relaxed density is of the other multiplicity -> not this state
        ("S1", ["S1.cispre.triplet.iroot1", "S1.scfp"], "S1.scfp"),
        ("T1", ["T1.cispre.singlet.iroot1", "T1.scfp"], "T1.scfp"),
    ],
)
def test_a_relaxed_density_is_never_guessed(tmp_path: Path, caplog, state, densities, expected):
    gbw = _job(tmp_path, state, densities)
    with caplog.at_level("WARNING"):
        assert esp._state_density_name(gbw, state) == expected
    assert any("ESP of" in r.getMessage() for r in caplog.records)
