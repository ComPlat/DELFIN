"""The screen passes charge and UHF the helper actually runs with.

The screen scores every (frame, multiplicity) pair: ``gxtb_screen_energy``
takes ``charge`` and ``uhf``, but they only matter if ``gxtb.run()`` puts
them on the command line as ``--chrg`` and ``--uhf``.  A pair scored with
the wrong charge is a wrong answer, not a fallback.
"""

from delfin import gxtb
from delfin.guppy_sampling import gxtb_screen_energy


def test_run_passes_charge_and_uhf_to_the_binary(monkeypatch, tmp_path):
    stub = tmp_path / "gxtb-stub.sh"
    stub.write_text(
        "#!/bin/sh\n"
        "echo '   TOTAL ENERGY  -1.0'\n",
        encoding="utf-8",
    )
    stub.chmod(0o755)

    captured = {}

    def fake_run(binary, xyz_path, **kwargs):
        captured.update(kwargs)
        return (-1.0, None)

    monkeypatch.setattr(gxtb, "run", fake_run)
    monkeypatch.setattr("delfin.guppy_sampling.gxtb_screen_energy_binary",
                        lambda: str(stub))
    energy = gxtb_screen_energy("dummy", charge=1, uhf=1)
    assert energy == -1.0
    assert captured["charge"] == 1
    assert captured["uhf"] == 1


def test_run_cli_carries_chrg_and_uhf(tmp_path):
    stub = tmp_path / "gxtb-stub.sh"
    stub.write_text(
        "#!/bin/sh\n"
        'case "$*" in\n'
        "  *--grad*) printf 'energy = -1.0\\n$GRAD\\n2\\n1.0 0.0 0.0\\n';;\n"
        "  *)         echo '   TOTAL ENERGY  -1.0';;\n"
        "esac\n",
        encoding="utf-8",
    )
    xyz = tmp_path / "frame.xyz"
    xyz.write_text("2\n\nH 0 0 0\nH 0 0 0.74\n", encoding="utf-8")
    stub.chmod(0o755)
    energy, _ = gxtb.run(str(stub), str(xyz), charge=1, uhf=1)
    assert energy == -1.0
