"""Each ESD state's ESP picture is drawn from that state's own potential.

The ESD folder holds S0.gbw, S1.gbw, T1.gbw side by side.  Two things made
the S1/T1 picture show S0's potential under the S1/T1 label:

* the cube lookup took the newest ``*.esp.cube`` of the folder, any state's;
* the generator answered orca_plot's density prompt with ``0``, which is no
  density name: orca_plot then reads (or first writes) a density file
  literally called ``0`` and names the cube ``0.esp.cube`` -- one file for
  every state.  Measured with ORCA 6.1.1 on water (S0 neutral, S1 cation in
  one folder): the S1 cube came out byte-identical to the S0 cube.  With the
  state's density named (``S1.scfp``) the S1 cube equals the one generated
  for S1 alone, and the S0 cube is unchanged.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import delfin.reporting.esp_report as esp


@pytest.fixture
def esd(tmp_path: Path, monkeypatch):
    folder = tmp_path / "ESD"
    folder.mkdir()
    for state in ("S0", "S1"):
        (folder / f"{state}.gbw").write_text(state, encoding="utf-8")
        (folder / f"{state}.xyz").write_text("1\n\nH 0 0 0\n", encoding="utf-8")
    calls = []

    def fake_orca_plot(gbw_path: Path, stdin: str) -> bool:
        """orca_plot as measured: the density name becomes the cube name; an
        unknown name reuses (or writes) a density file of that name."""
        calls.append((gbw_path.name, stdin))
        density = stdin.split("\n")[2]
        density_file = gbw_path.parent / density
        known = {f"{gbw_path.stem}.scfp"}
        if density in known:
            source = gbw_path.stem
        else:
            if not density_file.exists():
                density_file.write_text(gbw_path.stem, encoding="utf-8")
            source = density_file.read_text(encoding="utf-8")
        (gbw_path.parent / f"{density}.esp.cube").write_text(
            f"potential of {source}", encoding="utf-8")
        return True

    rendered = {}

    def fake_render(xyz, cube, out, *args, **kwargs):
        rendered[Path(out).name] = Path(cube).read_text(encoding="utf-8")
        return Path(out)

    monkeypatch.setattr(esp, "_orca_plot_run", fake_orca_plot)
    monkeypatch.setattr(esp, "create_esp_molecular_surface_png", fake_render)
    return tmp_path, folder, calls, rendered


def test_every_state_is_drawn_from_its_own_potential(esd):
    root, _folder, calls, rendered = esd
    for state in ("S0", "S1"):
        esp.generate_esp_png_for_state(root, state)
    assert rendered["Electrostatic_Potential_S0.png"] == "potential of S0"
    assert rendered["Electrostatic_Potential_S1.png"] == "potential of S1"
    assert [stdin.split("\n")[2] for _gbw, stdin in calls] == ["S0.scfp", "S1.scfp"]


def test_another_states_cube_in_the_folder_is_not_taken(esd):
    root, folder, _calls, rendered = esd
    (folder / "0.esp.cube").write_text("potential of S0", encoding="utf-8")
    esp.generate_esp_png_for_state(root, "S1")
    assert rendered["Electrostatic_Potential_S1.png"] == "potential of S1"


def test_a_states_existing_cube_is_reused(esd):
    root, folder, calls, rendered = esd
    (folder / "S1.scfp.esp.cube").write_text("potential of S1 (earlier)", encoding="utf-8")
    esp.generate_esp_png_for_state(root, "S1")
    assert rendered["Electrostatic_Potential_S1.png"] == "potential of S1 (earlier)"
    assert calls == []
