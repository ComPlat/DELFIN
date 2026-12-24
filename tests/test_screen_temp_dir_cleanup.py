"""R4: the screen temp dir is cleaned up, success or failure.

``gxtb_screen_energy`` mkdtemps one directory per (frame, multiplicity)
pair.  A screen that scores hundreds of frames must not leave hundreds
of ``guppy-screen-gxtb-*`` directories behind, so the scoring runs
inside try/finally and ``shutil.rmtree`` removes the directory both on
success and when the build fails.
"""
import os

from delfin import guppy_sampling

XYZ = "2\\nframe\\nH 0 0 0\\nH 0 0 0.74\\n"


def test_temp_dir_removed_after_a_successful_call(tmp_path, monkeypatch):
    binary = tmp_path / "stub.sh"
    binary.write_text(
        "#!/bin/sh\n"
                                 "case \"$*\" in\n"
        "  *--gfn\\ 2*) echo \"TOTAL ENERGY -2.0\";;\n"
        "  *) echo \"TOTAL ENERGY -1.0\";;\n"
        "esac\n")
    binary.chmod(0o755)
    monkeypatch.setattr(
        guppy_sampling, "gxtb_screen_energy_binary", lambda: str(binary))
    energy = guppy_sampling.gxtb_screen_energy(XYZ, charge=0, uhf=0)
    assert energy < 0
    leftovers = [d for d in _snapshot()
        if d.startswith("guppy-screen-gxtb-")]
    assert leftovers == [], (
        "the scratch dir must be removed after the call returns")


def test_temp_dir_removed_when_the_build_fails(tmp_path, monkeypatch):
    binary = tmp_path / "stub.sh"
    binary.write_text("#!/bin/sh\nexit 3\n")
    binary.chmod(0o755)
    monkeypatch.setattr(
        guppy_sampling, "gxtb_screen_energy_binary",
        lambda: str(binary))
    dirs_before = _snapshot()
    try:
        guppy_sampling.gxtb_screen_energy(XYZ, charge=0, uhf=0)
    except RuntimeError:
        pass
    dirs_after = _snapshot()
    new = [d for d in dirs_after if d not in dirs_before]
    assert all(not os.path.exists(d) for d in new)


def _snapshot():
    return set(
        os.listdir(os.environ.get("TMPDIR", "/tmp")))
