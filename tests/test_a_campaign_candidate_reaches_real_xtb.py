"""A campaign candidate's geometry file is one xtb can read.

The converter returns coordinate lines without the XYZ count and comment
lines; real xtb refuses such a file ("Could not read number of atoms"), so
every real campaign candidate failed while the fake adapter of the other
campaign tests, which never reads the file, stayed green.

Here a stand-in ``xtb`` on PATH reads the file the way xtb does: it refuses
a file whose first line is not the atom count matching the coordinate lines,
and otherwise prints the lines the adapter parses. The real-xtb run of the
fixed code (ethanol, gap returned) is recorded in the pull request.
"""
import os
import stat
import sys
import textwrap

from delfin.agent import campaign

_STAND_IN = textwrap.dedent('''\
    #!{python}
    import sys
    lines = open(sys.argv[1]).read().splitlines()
    coords = [l for l in lines[2:] if l.split()]
    if not lines or not lines[0].strip().isdigit() or int(lines[0]) != len(coords):
        print("[ERROR] Could not read number of atoms")
        sys.exit(1)
    print("          | TOTAL ENERGY              -11.0000000 Eh   |")
    print("          | HOMO-LUMO GAP               7.1230000 eV   |")
    ''')


def _xtb_on_path(tmp_path, monkeypatch):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    exe = bindir / "xtb"
    exe.write_text(_STAND_IN.format(python=sys.executable))
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ.get('PATH', '')}")


def test_a_headerless_block_gets_its_count_and_comment_lines():
    body = "C 0.0 0.0 0.0\nH 0.0 0.0 1.09\n"
    lines = campaign._with_xyz_header(body).splitlines()
    assert lines[0] == "2"
    assert lines[2:] == ["C 0.0 0.0 0.0", "H 0.0 0.0 1.09"]


def test_a_block_with_its_header_is_left_as_it_is():
    full = "1\nsome comment\nHe 0.0 0.0 0.0\n"
    assert campaign._with_xyz_header(full) == full


def test_a_candidate_reaches_an_xtb_that_reads_its_file(tmp_path, monkeypatch):
    _xtb_on_path(tmp_path, monkeypatch)
    out = campaign._evaluate_candidate("CCO", tmp_path / "c0", cores=1)
    assert out["error"] is None, out["error"]
    assert out["value"] == 7.123
