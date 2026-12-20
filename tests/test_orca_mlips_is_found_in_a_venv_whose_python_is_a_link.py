"""orca-mlips is found in its own venv although that venv's python is a link.

A venv's ``bin/python`` is a symlink to the base interpreter somewhere else.
Resolving it lands at the base interpreter's prefix, whose site-packages do
not hold orca-mlips, so the ORCA builder greyed the MLIP checkbox out with
'orca-mlips not found' while it was installed. The prefix must come from the
path as given (``bin/..``), not from where the link points.
"""
import os

from delfin.mlp_tools import orca_mlips


def _executable(path, text='#!/bin/sh\nexit 0\n'):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    path.chmod(0o755)
    return path


def _venv_with_linked_python(tmp_path):
    """A synthetic venv: bin/python links OUT to a base interpreter elsewhere."""
    base_python = _executable(tmp_path / 'base' / 'bin' / 'python3.11')
    venv = tmp_path / 'mlip-venv'
    (venv / 'bin').mkdir(parents=True)
    os.symlink(base_python, venv / 'bin' / 'python')
    (venv / 'pyvenv.cfg').write_text(f'home = {base_python.parent}\n')
    dist_info = venv / 'lib' / 'python3.11' / 'site-packages' / 'orca_mlips-1.3.0.dist-info'
    dist_info.mkdir(parents=True)
    (dist_info / 'METADATA').write_text(
        'Metadata-Version: 2.1\nName: orca-mlips\nVersion: 1.3.0\n')
    (dist_info / 'entry_points.txt').write_text(
        '[console_scripts]\norca-mlips-aimnet2 = orca_mlips_plugins.aimnet2:main\n')
    progext = _executable(venv / 'bin' / 'orca-mlips-aimnet2')
    return venv, progext


def test_a_linked_venv_python_still_finds_orca_mlips(tmp_path):
    venv, progext = _venv_with_linked_python(tmp_path)
    python = str(venv / 'bin' / 'python')
    found = orca_mlips.detect_orca_mlips({'DELFIN_ORCA_MLIPS_PYTHON': python})
    assert found['available'] is True
    assert found['version'] == '1.3.0'
    assert found['python'] == python
    assert found['progext_paths'].get('aimnet2') == str(progext)

