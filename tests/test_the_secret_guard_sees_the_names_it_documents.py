"""The secret guard sees the names and shapes SECRET_GUARD.md promises.

Each test drives ``scripts/secret_guard.py`` through its public entry points
(``main(argv)`` for the CLI verbs, ``run_tree``/``run_all`` for the scans)
and is red on origin/main for the reason named in its docstring.

Synthetic values are assembled at run time from harmless pieces so this file
never carries a matching literal itself.
"""
from __future__ import annotations

import contextlib
import importlib.util
import io
import pathlib
import sys

_ROOT = pathlib.Path(__file__).resolve().parents[1]

_spec = importlib.util.spec_from_file_location(
    "secret_guard_under_test", _ROOT / "scripts" / "secret_guard.py")
secret_guard = importlib.util.module_from_spec(_spec)
sys.modules["secret_guard_under_test"] = secret_guard
_spec.loader.exec_module(secret_guard)

_SCRIPT = _ROOT / "scripts" / "secret_guard.py"
_PLAIN = "plain" + "secretvalue"  # 16 chars, no shape rule fires on it


def _plant(tree: pathlib.Path, relpath: str, text: str) -> pathlib.Path:
    path = tree / relpath
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _cli(argv: list[str]) -> tuple[int, str]:
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = secret_guard.main(argv)
    return rc, out.getvalue()


# F1: a config name with more than one dot is still config-like.
def test_a_multi_dot_config_name_is_still_config_like(tmp_path):
    """deploy.prod.yaml must be treated as a config: origin/main's
    _is_config used partition('.') so the 'extension' was 'prod.yaml' and
    the credential_assignment rule was silently disabled for it."""
    _plant(tmp_path, "deploy.prod.yaml", f'password = "{_PLAIN}"\n')
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "deploy.prod.yaml" in out
    assert "credential_assignment" in out


def test_a_single_dot_config_stays_refused_control(tmp_path):
    """Control: the simple name keeps working on both base and branch."""
    _plant(tmp_path, "foo.yaml", f'password = "{_PLAIN}"\n')
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "credential_assignment" in out
